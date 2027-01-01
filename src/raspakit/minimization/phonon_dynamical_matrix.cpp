module;

module phonon_dynamical_matrix;

import std;
import interactions_reciprocal_gram;

import finite_value;

import archive;
import units;
import int3;
import double3;
import double3x3;
import atom;
import molecule;
import component;
import intra_molecular_exclusions;
import framework;
import forcefield;
import simulationbox;
import system;
import phonon_force_constants;
import phonon_kpath;
import hermitian_eigensolver;
import symmetric_eigensolver;
import threadpool;
import generalized_hessian;
import minimization_cell_layout;
import minimization_dof_layout;
import minimization_rigid_kinematics;
import minimization_mass_metric;
import minimization_evaluate_derivatives;
import interactions_bond_dipole;
import interactions_hessian_bond_dipole;
import interactions_polarization_derivatives;

namespace
{
double checkedInverseSqrtMass(double mass, std::string_view what)
{
  if (!(mass > 0.0) || !isFiniteValue(mass))
  {
    throw std::runtime_error(std::format("Phonon analysis requires positive masses, but {} has mass {}", what, mass));
  }
  return 1.0 / std::sqrt(mass);
}

/**
 * Evaluate `modeAt(index)` for every k-point and store the result at `output[index]`. The k-points are
 * independent, so the loop is parallelized according to the configured threading type:
 *   - ThreadPool: fine-grained self-scheduling over k-points. The pool is created with
 *     `NumberOfThreads - 1` workers (the calling thread is the remaining slot); one drain task is
 *     enqueued per worker and the calling thread runs the same drain, so `NumberOfThreads: N` means
 *     N cores do useful work. A shared atomic cursor hands out the next k-index, which dynamically
 *     balances uneven eigensolve costs. The first exception is captured under a mutex and rethrown
 *     after the join. Falls back to serial if the pool has no workers.
 *   - Serial / no pool: a plain sequential loop.
 * Each worker builds its own dynamical matrix and LAPACK workspace; the shared inputs (`system`, force
 * constants, masses) are only read. For best scaling keep the BLAS/LAPACK backend single-threaded so
 * the parallelism lives here rather than inside each eigensolve.
 */
template <typename ModeFunction>
  requires std::invocable<ModeFunction, std::size_t> &&
           std::is_same_v<PhononModes, std::invoke_result_t<ModeFunction, std::size_t>>
std::vector<PhononModes> evaluateModesAlongPath(std::size_t numberOfKPoints, ModeFunction&& modeAt)
{
  std::vector<PhononModes> modes(numberOfKPoints);

  auto& pool = ThreadPool::ThreadPool<ThreadPool::details::default_function_type, std::jthread>::instance();
  const ThreadPool::ThreadingType threadingType = pool.getThreadingType();

  // Fine-grained self-scheduling: getThreadCount() workers + the calling thread = NumberOfThreads
  // busy cores. Each executor pulls the next k-index from a shared atomic until the path is done.
  if (threadingType == ThreadPool::ThreadingType::ThreadPool && pool.getThreadCount() > 0)
  {
    const std::size_t numberOfHelperThreads = pool.getThreadCount();

    std::atomic<std::size_t> nextIndex{0};
    std::exception_ptr firstError{};
    std::mutex errorMutex;

    auto drain = [&]()
    {
      for (;;)
      {
        const std::size_t index = nextIndex.fetch_add(1, std::memory_order_relaxed);
        if (index >= numberOfKPoints) return;

        try
        {
          modes[index] = modeAt(index);
        }
        catch (...)
        {
          const std::scoped_lock lock(errorMutex);
          if (!firstError) firstError = std::current_exception();
        }
      }
    };

    std::vector<std::future<void>> pending(numberOfHelperThreads);
    for (std::size_t i = 0; i != numberOfHelperThreads; ++i) pending[i] = pool.enqueue(drain);
    drain();

    for (std::future<void>& task : pending) task.get();
    if (firstError) std::rethrow_exception(firstError);
    return modes;
  }

  for (std::size_t index = 0; index < numberOfKPoints; ++index) modes[index] = modeAt(index);
  return modes;
}

/** A charged site participating in the reciprocal sum, in force-constant site order. */
struct ChargedSite
{
  double3 position{};
  double charge{};  // scalingCoulomb * charge
};

/**
 * Collect the charged force-constant sites in the same order as computeRealSpaceForceConstants
 * (flexible framework atoms first, then molecule atoms). Atoms of a rigid framework carry no degrees
 * of freedom and are therefore not sites; their (fixed) charges are returned separately by
 * gatherStaticFrameworkCharges and enter only the molecule self term.
 */
// A framework with fixed atoms or rigid groups has no Cartesian site per atom, as 'computeRealSpaceForceConstants'
// says of it: every atom of it was made a site, the fixed ones among them.
void refuseMixedFramework(const System& system)
{
  if (system.framework && system.framework->isMixed())
  {
    throw std::runtime_error(
        "computeEwaldReciprocalDynamicalMatrix: a framework with fixed atoms or rigid groups carries generalized "
        "degrees of freedom; use computePhononDispersion (generalized route)");
  }
}

std::vector<ChargedSite> gatherReciprocalSites(const System& system)
{
  refuseMixedFramework(system);
  std::vector<ChargedSite> sites;

  const bool flexibleFramework = system.framework.has_value() && !system.framework->rigid;
  if (flexibleFramework)
  {
    for (const Atom& atom : system.spanOfFrameworkAtoms())
    {
      sites.push_back(ChargedSite{.position = atom.position, .charge = atom.scalingCoulomb * atom.charge});
    }
  }

  const std::span<const Atom> moleculeAtoms = system.spanOfMoleculeAtoms();
  for (std::size_t moleculeIndex = 0; moleculeIndex < system.moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = system.moleculeData[moleculeIndex];
    const Component& component = system.components[molecule.componentId];
    if (component.rigid || component.isSemiFlexible())
    {
      throw std::runtime_error(
          "computeEwaldReciprocalDynamicalMatrix: rigid molecules and rigid groups are not Cartesian sites; use "
          "computePhononDispersion (generalized route)");
    }

    // Charged multi-atom molecules are handled: the intramolecular exclusion correction is folded into
    // the real-space force constants by computeRealSpaceForceConstants.
    for (std::size_t localAtom = 0; localAtom < molecule.numberOfAtoms; ++localAtom)
    {
      const Atom& atom = moleculeAtoms[molecule.atomIndex + localAtom];
      sites.push_back(ChargedSite{.position = atom.position, .charge = atom.scalingCoulomb * atom.charge});
    }
  }
  return sites;
}

/**
 * Fixed charges of a rigid framework. They do not move, so they contribute no matrix rows/columns, but
 * they add a static structure factor S_fixed(G) that shifts every molecule self term (each molecule
 * atom still interacts with all framework images). Empty for a flexible or uncharged framework.
 */
std::vector<ChargedSite> gatherStaticFrameworkCharges(const System& system)
{
  std::vector<ChargedSite> staticCharges;
  if (!system.framework.has_value() || !system.framework->rigid) return staticCharges;
  for (const Atom& atom : system.spanOfFrameworkAtoms())
  {
    const double charge = atom.scalingCoulomb * atom.charge;
    if (charge != 0.0) staticCharges.push_back(ChargedSite{.position = atom.position, .charge = charge});
  }
  return staticCharges;
}

namespace DH = Interactions::DipoleHessian;
namespace BD = Interactions::BondDipoles;

// The equilibrium sum Re[S*(G) d²S(G)] is independent of k. Build it once
// and share it read-only across the path. A dipole couples *both* endpoints
// even in this term, so a per-atom diagonal is insufficient.
struct ReciprocalPhonons
{
  using Complex = std::complex<double>;
  const System& system;
  std::vector<ChargedSite> sites;
  std::vector<DH::Site> dipoles;
  std::vector<Interactions::PolarizationProbe> ownedProbes;
  std::span<const Interactions::PolarizationProbe> probes;
  // Store only the local 3x3 and 6x6 blocks, linear in the number of sites.
  std::vector<std::array<double, 9>> chargeCurvature;
  std::vector<std::array<double, 36>> dipoleCurvature;

  // Apply both cutoffs to the shifted indices, preserving D(k+b) = D(k).
  // The G = 0 term at nonzero k gives the long-wavelength macroscopic field.
  template <typename Visit>
  void waves(double3 k, Visit visit) const
  {
    const auto& ff = system.forceField;
    const auto& box = system.simulationBox;
    const auto& inv = box.inverseCell;
    const double3 a(inv.ax, inv.bx, inv.cx), b(inv.ay, inv.by, inv.cy), c(inv.az, inv.bz, inv.cz);
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double prefactor = 2.0 * Units::CoulombicConversionFactor * twoPi / box.volume;
    const double alphaSquared = ff.EwaldAlpha * ff.EwaldAlpha;
    const double limit = static_cast<double>(ff.reciprocalIntegerCutOffSquared) * (1.0 + 1.e-12);
    const auto maximum = ff.numberOfWaveVectors;
    const auto first = [](int m, double shift) { return static_cast<int>(std::ceil(-m - shift)); };
    const auto last = [](int m, double shift) { return static_cast<int>(std::floor(m - shift)); };
    for (int x = first(maximum.x, k.x); x <= last(maximum.x, k.x); ++x)
      for (int y = first(maximum.y, k.y); y <= last(maximum.y, k.y); ++y)
        for (int z = first(maximum.z, k.z); z <= last(maximum.z, k.z); ++z)
        {
          const double3 index(x + k.x, y + k.y, z + k.z);
          const double norm = index.length_squared();
          if (norm < 1.e-24 || norm > limit) continue;
          const double3 q = twoPi * (index.x * a + index.y * b + index.z * c);
          const double qq = q.length_squared();
          if (!(qq > 0.0) || qq >= ff.reciprocalCutOffSquared) continue;
          visit(q, prefactor * std::exp(-0.25 * qq / alphaSquared) / qq);
        }
  }

  explicit ReciprocalPhonons(const System& input, const ForceConstants* real = nullptr) : system(input)
  {
    system.validateBondDipoles();
    // Asked before anything else. It was asked where the sites are gathered, which a system without charges or
    // without the Ewald sum does not come to: of such a system with a mixed framework the matrix came back, all
    // zeros, for sites the framework does not have. (The generalized route comes here with the framework made
    // flexible throughout.)
    refuseMixedFramework(system);
    // (nor does it hold the electrostatics of an MBX system: 'computeRealSpaceForceConstants', to which the caller
    // may have given another system or none)
    if (system.usesMBX())
    {
      throw std::runtime_error(
          "computeEwaldReciprocalDynamicalMatrix: an MBX system is not supported: the matrix has no MBX term; use "
          "computeNormalModes, which has the MBX forces, for the vibrations at the Gamma point");
    }
    const auto& ff = system.forceField;
    if (!ff.useCharge || !ff.usesEwaldFourier()) return;
    if (system.framework && !system.framework->rigid && ff.omitInterInteractions)
      throw std::runtime_error("Phonons with omitInterInteractions require a rigid framework or box");

    sites = gatherReciprocalSites(system);
    if (sites.empty()) return;
    const auto fixed = gatherStaticFrameworkCharges(system);
    const std::size_t n = 3 * sites.size();
    chargeCurvature.resize(sites.size());
    if (BD::enabled(system.components))
    {
      std::vector<BD::Site> bonds;
      const auto atoms = system.spanOfMoleculeAtoms();
      BD::append(bonds, system.components, atoms);
      auto metadata = DH::cartesianMetadata(system.moleculeData, atoms.size());
      for (auto& site : metadata) *site.positionBase += 3 * (sites.size() - atoms.size());
      dipoles = DH::buildSites(bonds, false, atoms, metadata, {}, n);
    }
    if (system.framework && !system.framework->mobileBondDipoles.empty())
    {
      const auto host = system.spanOfFrameworkAtoms();
      const auto bonds = BD::mobileSites(*system.framework, system.simulationBox, host);
      std::vector<DH::EwaldSite> metadata(host.size());
      for (std::size_t i = 0; i < host.size(); ++i) metadata[i].positionBase = 3 * i;
      auto live = DH::buildSites(bonds, false, host, metadata, {}, n, false, true);
      dipoles.insert(dipoles.end(), std::make_move_iterator(live.begin()), std::make_move_iterator(live.end()));
    }
    if (system.usesLivePolarization())
    {
      if (real)
        probes = real->polarizationProbes;
      else
      {
        std::vector<std::uint8_t> movable(system.spanOfFrameworkAtoms().size() + system.spanOfMoleculeAtoms().size());
        std::fill_n(movable.rbegin(), sites.size(), 1);
        ownedProbes = Interactions::computePolarizationDerivatives(system, movable, {}, true, false, true).probes;
        probes = ownedProbes;
      }
    }
    dipoleCurvature.resize(dipoles.size());
    std::vector<Complex> chargePhase(sites.size());
    std::vector<DH::FourierDerivative> derivatives(dipoles.size());
    waves({},
          [&](double3 g, double weight)
          {
            Complex total{};
            for (const auto& charge : fixed) total += std::polar(1.0, double3::dot(g, charge.position)) * charge.charge;
            if (system.framework)
              for (const auto& d : system.framework->bondDipoles)
                total +=
                    Complex(0, d.scaling * double3::dot(g, d.moment)) * std::polar(1.0, double3::dot(g, d.position));

            // When guest interactions are omitted only the fixed field acts on each guest.
            for (std::size_t i = 0; i < sites.size(); ++i)
            {
              chargePhase[i] = sites[i].charge * std::polar(1.0, double3::dot(g, sites[i].position));
              if (!ff.omitInterInteractions) total += chargePhase[i];
            }
            for (std::size_t i = 0; i < dipoles.size(); ++i)
            {
              const auto& s = dipoles[i];
              derivatives[i] = {g, std::polar(1.0, double3::dot(g, s.r)), double3::dot(g, s.mu)};
              if (!ff.omitInterInteractions) total += Complex(0, derivatives[i].t) * derivatives[i].phase;
            }
            const Complex field = weight * std::conj(total);
            for (std::size_t i = 0; i < sites.size(); ++i)
            {
              const double scalar = (field * chargePhase[i]).real();
              for (std::size_t x = 0; x < 3; ++x)
                for (std::size_t y = 0; y <= x; ++y) chargeCurvature[i][3 * x + y] -= scalar * g[x] * g[y];
            }
            for (std::size_t i = 0; i < dipoles.size(); ++i)
            {
              const auto& s = dipoles[i];
              for (std::size_t x = 0; x < 6; ++x)
                for (std::size_t y = 0; y <= x; ++y)
                {
                  const auto dd = derivatives[i].second(s.first[x], s.first[y], s.second[6 * x + y]);
                  dipoleCurvature[i][6 * x + y] += (field * dd).real();
                }
            }
          });
  }

  // The pair contribution is a Hermitian outer product of the combined
  // charge and dipole derivatives at q = G + k. Only one triangle is needed.
  std::vector<Complex> cartesian(double3 k) const
  {
    const std::size_t n = 3 * sites.size();
    std::vector<Complex> matrix(n * n);
    if (n == 0) return matrix;
    for (std::size_t i = 0; i < sites.size(); ++i)
      for (std::size_t x = 0; x < 3; ++x)
        for (std::size_t y = 0; y <= x; ++y) matrix[(3 * i + x) * n + 3 * i + y] = chargeCurvature[i][3 * x + y];
    // A framework bond may end in a translated cell. Move the derivative
    // of endpoint B back to the home cell in both reciprocal contributions.
    std::vector<Complex> endpointPhase(dipoles.size(), 1.0);
    for (std::size_t i = 0; i < dipoles.size(); ++i)
    {
      const auto translation = system.simulationBox.inverseCell * dipoles[i].imageShift;
      endpointPhase[i] = std::polar(1.0, -2.0 * std::numbers::pi * double3::dot(k, translation));
      for (std::size_t x = 0; x < 6; ++x)
        for (std::size_t y = 0; y <= x; ++y)
        {
          // A bond may be specified in either atom order.
          const auto a = dipoles[i].first[x].index, b = dipoles[i].first[y].index;
          const auto phase = x >= 3 && y < 3 ? endpointPhase[i] : Complex(1.0);
          matrix[std::max(a, b) * n + std::min(a, b)] +=
              (a >= b ? phase : std::conj(phase)) * dipoleCurvature[i][6 * x + y];
        }
    }
    // Each probe needs three complex field derivatives per coordinate. Start with the short-range
    // columns and the field-point derivative at G, then add moving sources at G+k in the same
    // traversal as the permanent charges and dipoles.
    // The derivative indices include rigid framework atoms, which have no dynamical coordinates.
    const auto fixed = system.framework && system.framework->rigid ? system.spanOfFrameworkAtoms().size() : 0uz;
    using Column = std::array<Complex, 3>;
    std::vector<Column> columns(probes.size() * n);
    for (std::size_t p = 0; p < probes.size(); ++p)
      for (const auto& [key, derivative] : probes[p].columns)
      {
        const auto& [index, cell] = key;
        const auto phase = std::polar(1.0, 2.0 * std::numbers::pi * (k.x * cell.x + k.y * cell.y + k.z * cell.z));
        for (std::size_t axis = 0; axis < 3; ++axis) columns[p * n + index - 3 * fixed][axis] += phase * derivative[axis];
      }
    const auto sourceDofs = system.forceField.useEwaldGuestPolarization && !system.forceField.omitInterPolarization
                                ? n : (fixed ? 0uz : 3 * system.spanOfFrameworkAtoms().size());
    ReciprocalGram gram(system.forceField.omitInterInteractions ? 0 : n, true);
    std::vector<Complex> v(n);
    if (!system.forceField.omitInterInteractions)
      waves(k,
            [&](double3 q, double weight)
            {
              for (std::size_t i = 0; i < sites.size(); ++i)
              {
                const Complex e = sites[i].charge * std::polar(1.0, double3::dot(q, sites[i].position));
                for (std::size_t axis = 0; axis < 3; ++axis) v[3 * i + axis] = q[axis] * e;
              }
              for (std::size_t i = 0; i < dipoles.size(); ++i)
              {
                const auto& s = dipoles[i];
                const DH::FourierDerivative d{q, std::polar(1.0, double3::dot(q, s.r)), double3::dot(q, s.mu)};
                for (std::size_t x = 0; x < 6; ++x)
                  v[s.first[x].index] += (x < 3 ? Complex(1.0) : endpointPhase[i]) * d.first(s.first[x]);
              }
              for (std::size_t p = 0; p < probes.size(); ++p)
              {
                const auto& probe = probes[p];
                const auto phase = std::polar(weight, double3::dot(q, sites[probe.atom - fixed].position));
                const Complex moment(0, double3::dot(q, probe.moment));
                for (std::size_t j = 0; j < sourceDofs; ++j)
                {
                  const auto response = phase * std::conj(v[j]);
                  for (std::size_t axis = 0; axis < 3; ++axis)
                  {
                    columns[p * n + j][axis] -= q[axis] * response;
                    // A guest coordinate can be both source and probe. Include both orders on the diagonal.
                    const auto row = 3 * (probe.atom - fixed) + axis;
                    const auto cross = q[axis] * moment * response;
                    if (row >= j) matrix[row * n + j] += cross;
                    if (row <= j) matrix[j * n + row] += std::conj(cross);
                  }
                }
              }
              if (gram)
              {
                gram.append(v, weight);
                return;
              }
              for (std::size_t i = 0; i < n; ++i)
              {
                const Complex w = weight * v[i];
                matrix[i * n + i] += weight * std::norm(v[i]);
                for (std::size_t j = 0; j < i; ++j) matrix[i * n + j] += w * std::conj(v[j]);
              }
            });
    if (gram) gram.finish([&](std::size_t i, std::size_t j, Complex value) { matrix[i * n + j] += value; });
    for (std::size_t p = 0; p < probes.size(); ++p)
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j <= i; ++j)
          for (std::size_t axis = 0; axis < 3; ++axis)
            matrix[i * n + j] -= probes[p].alpha * std::conj(columns[p * n + i][axis]) * columns[p * n + j][axis];
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < i; ++j) matrix[j * n + i] = std::conj(matrix[i * n + j]);
    return matrix;
  }

  std::vector<Complex> weighted(std::span<const double> inverseSqrtMass, double3 k) const
  {
    const std::size_t n = 3 * inverseSqrtMass.size();
    auto matrix = cartesian(k);
    if (matrix.empty()) return std::vector<Complex>(n * n);
    if (matrix.size() != n * n)
      throw std::invalid_argument(
          "computeEwaldReciprocalDynamicalMatrix: mass vector length does not match the number of charged sites");
    for (std::size_t row = 0; row < n; ++row)
      for (std::size_t col = 0; col < n; ++col)
        matrix[row * n + col] *= inverseSqrtMass[row / 3] * inverseSqrtMass[col / 3];
    return matrix;
  }
};

PhononModes modesAt(const ReciprocalPhonons& ewald, const ForceConstants& forceConstants,
                    std::span<const double> inverseSqrtMass, double3 kFractional)
{
  auto matrix = computeDynamicalMatrix(forceConstants, inverseSqrtMass, kFractional);
  if (!ewald.sites.empty())
  {
    const auto reciprocal = ewald.weighted(inverseSqrtMass, kFractional);
    for (std::size_t i = 0; i < matrix.size(); ++i) matrix[i] += reciprocal[i];
  }
  const auto eigensystem = diagonalizeHermitian(matrix, forceConstants.dimension(), /*computeEigenvectors=*/false);
  return PhononModes{.kFractional = kFractional, .eigenvalues = eigensystem.eigenvalues};
}

/**
 * Maps a Cartesian force-constant site displacement to the generalized DOFs that drive it: a single
 * contribution `direction * dq` per generalized DOF. Flexible atoms and rigid center-of-mass DOFs use
 * unit directions; rigid orientation DOFs use the rotation Jacobian dVec = e_axis x (r - r_com).
 */
struct SiteDofContribution
{
  std::size_t dof{};
  double3 direction{};
};

/**
 * Generalized dynamical matrix along a k-path for systems containing rigid bodies: fully rigid
 * molecules and/or rigid groups inside semi-flexible molecules. Each rigid body contributes six
 * generalized DOFs (center of mass + orientation); flexible atoms keep their Cartesian DOFs.
 *
 * The energy Hessian in generalized (center-of-mass + orientation) coordinates is H_gen = J^T H_cart J +
 * Sum_i grad_i . ddVec_i, where J is the rigid-body kinematic Jacobian (columns dVec) and the second term
 * is the geometric (gradient-curvature) contribution that RASPA's orientation-orientation scatter folds
 * into each rigid body's own block. Applying this relation image by image gives
 *
 *   D_gen(k) = J^T [ Sum_R Phi_cart(R) e^{2 pi i k.R} + D_recip_cart(k) ] J + Xi,
 *
 * with Xi (the gradient-curvature term) k-independent because it is on-site. The reciprocal-space Ewald
 * term D_recip_cart(k) is a position-dependent potential like any other, so it enters the projection the
 * same way (and its force is already included in the Cartesian gradient that drives Xi). After mass
 * weighting with the generalized metric (mass for translations, inertia tensor for rotations) the
 * Hermitian matrix is diagonalized. At k = 0 this reproduces computeNormalModes exactly.
 */
// The rotations the metric discards: about the axis of a linear rigid body, which has no inertia there (and
// about every axis of a body that is a point). The metric block is the pseudo-inverse square root of the inertia
// tensor, so these are its null directions. Returned as (first orientation DOF, unit vector).
std::vector<std::pair<std::size_t, std::array<double, 3>>> discardedRotations(const MassMetric& metric)
{
  std::vector<std::pair<std::size_t, std::array<double, 3>>> directions;
  for (const auto& [base, block] : metric.blocks)
  {
    const SymmetricEigenSystem eigensystem = diagonalizeSymmetric(block, 3);
    const double largest = std::max({std::abs(eigensystem.eigenvalues[0]), std::abs(eigensystem.eigenvalues[1]),
                                     std::abs(eigensystem.eigenvalues[2])});
    for (std::size_t mode = 0; mode < 3; ++mode)
    {
      // a retained rotation has a weight of 1/sqrt(I) with I above the threshold of the metric: far from zero
      if (std::abs(eigensystem.eigenvalues[mode]) > 1.0e-8 * largest) continue;
      directions.push_back(
          {base, {eigensystem.eigenvector(0, mode), eigensystem.eigenvector(1, mode), eigensystem.eigenvector(2, mode)}});
    }
  }
  return directions;
}

std::vector<PhononModes> computeGeneralizedDispersion(const System& system, std::span<const double3> kPath,
                                                      bool withoutDiscardedRotations)
{
  // Polarization is supported here at every k: the image-resolved Cartesian force constants and the
  // Cartesian gradient of the fully-flexible copy already include the polarization contribution, so the
  // rigid-body identity D_gen(k) = J^T D_cart(k) J + Xi carries it through the projection unchanged.

  // Fully-flexible copy: rigid-body atoms become independent Cartesian sites, which is what the
  // Cartesian force constants and Cartesian gradients require. Rigid internal geometry is a
  // constraint, not a stiffness, so fully rigid molecules lose their (inactive) intramolecular
  // potentials. Semi-flexible molecules keep theirs: the junction bonds/bends/torsions between the
  // groups are real stiffness (the intra-rigid-group terms were already dropped at parse time); only
  // the group structure is removed so that every atom carries Cartesian DOFs. Flexible components
  // are left untouched.
  System cartesianSystem = system;
  cartesianSystem.cellMinimizationType = CellMinimizationType::Fixed;
  for (Component& component : cartesianSystem.components)
  {
    if (component.rigid)
    {
      component.rigid = false;
      // The bonded terms go, but the atom pairs stay excluded: a rigid molecule has no intramolecular pair terms, and
      // the Ewald exclusion correction has to remove their reciprocal-space energy.
      IntraMolecularExclusions exclusions = std::move(component.intraMolecularPotentials.exclusions);
      component.intraMolecularPotentials = {};
      component.intraMolecularPotentials.exclusions = std::move(exclusions);
    }
    // Flatten to a fully-flexible Cartesian molecule: every atom becomes its own single-atom
    // fragment (no rigid bodies), so there is no rigid-body constraint left to project out here.
    component.buildFragmentGraph({});
  }
  cartesianSystem.groupData.clear();

  // Mixed Fixed/Rigid/Flexible framework: flatten it to a fully-flexible framework so every atom
  // becomes an independent Cartesian site. The reduced framework potentials already omit intra-
  // rigid-group terms (rigid internal geometry is a constraint, not a stiffness); the junction and
  // flexible terms are kept. The generalized projection below maps the Fixed/Rigid atoms back onto
  // their true degrees of freedom (none for Fixed, six for each Rigid group). The Ewald exclusion of the
  // pairs inside a Rigid group is dropped with the groups, from the force constants and from the Cartesian
  // gradients alike: such a pair keeps its distance under every rigid-body motion, so its Hessian and
  // gradient-curvature contributions cancel in the projection.
  const bool mixedFramework = system.framework && system.framework->isMixed();
  if (mixedFramework)
  {
    cartesianSystem.framework->groups.clear();
    cartesianSystem.framework->atomGroupIds.clear();
    cartesianSystem.framework->mixed = false;
    cartesianSystem.framework->flattenedFixedAtomCount = system.framework->numberOfFixedAtoms();
    cartesianSystem.framework->fixedAtomCount = 0;
    cartesianSystem.frameworkGroupData.clear();
    cartesianSystem.numberOfRigidFrameworkAtoms = 0;
  }

  const ForceConstants forceConstants = computeRealSpaceForceConstants(cartesianSystem);
  const std::size_t numberOfSites = forceConstants.numberOfAtoms();
  const std::size_t cartesianDimension = forceConstants.dimension();

  // For a mixed framework this counts every framework atom (all become Cartesian sites in the copy).
  const std::size_t numberOfFlexibleFrameworkAtoms =
      (system.framework && !system.framework->rigid) ? system.spanOfFrameworkAtoms().size() : 0;

  // Cartesian atomic gradients: with an all-flexible layout the generalized gradient equals the Cartesian
  // per-atom gradient dU/dr (RASPA convention grad_A = f1 dr), ordered as the force-constant sites.
  const MinimizationDofLayout cartesianLayout = buildMinimizationDofLayout(
      cartesianSystem.moleculeData, cartesianSystem.components, numberOfFlexibleFrameworkAtoms, 0);
  if (cartesianLayout.numDofs() != cartesianDimension)
  {
    throw std::runtime_error("computeGeneralizedDispersion: Cartesian DOF layout does not match the force constants");
  }
  std::vector<double> cartesianGradient(cartesianDimension, 0.0);
  {
    // The intermolecular / framework-molecule gradient is only accumulated alongside the Hessian, so the
    // Hessian capability must be enabled for the Cartesian atomic gradient to be complete. The Hessian
    // itself is discarded here; the image-resolved force constants provide the k-dependent matrix.
    GeneralizedHessian scratchHessian(cartesianDimension, 0);
    DerivativeCapabilities capabilities{.energy = true, .gradient = true, .hessianPositionPosition = true};
    DerivativeResults results{.gradient = cartesianGradient, .hessian = scratchHessian};
    evaluateDerivatives(cartesianSystem, cartesianLayout, capabilities, results);
  }

  // Generalized (rigid-aware) layout and rigid-body kinematics for the projection. The framework
  // pointer is required so a mixed framework's Fixed atoms get zero DOFs and Rigid groups get six.
  const MinimizationDofLayout generalizedLayout = buildMinimizationDofLayout(
      system.moleculeData, system.components, numberOfFlexibleFrameworkAtoms, 0,
      system.framework.has_value() ? &*system.framework : nullptr);
  const std::size_t numberOfGeneralizedDofs = generalizedLayout.numDofs();

  const Minimization::RigidDerivativeCache rigidCache = Minimization::RigidDerivativeCache::build(
      system.moleculeData, system.components, system.spanOfMoleculeAtoms(),
      mixedFramework ? &*system.framework : nullptr, system.spanOfFrameworkAtoms());

  const std::array<double3, 3> unit = {double3(1.0, 0.0, 0.0), double3(0.0, 1.0, 0.0), double3(0.0, 0.0, 1.0)};

  // Columns of the kinematic Jacobian J: per Cartesian site, the generalized DOFs that move it.
  // Framework atoms: Fixed -> no columns, Flexible -> Cartesian, Rigid -> center-of-mass + orientation.
  std::vector<std::vector<SiteDofContribution>> siteContributions(numberOfSites);
  for (std::size_t atom = 0; atom < numberOfFlexibleFrameworkAtoms; ++atom)
  {
    if (const auto comBase = generalizedLayout.frameworkAtomRigidComDof(atom))
    {
      for (std::size_t axis = 0; axis < 3; ++axis) siteContributions[atom].push_back({*comBase + axis, unit[axis]});
      const Minimization::RigidAtomDerivatives& derivatives = rigidCache.frameworkAtom(atom);
      siteContributions[atom].push_back({*comBase + 3, derivatives.dVecX});
      siteContributions[atom].push_back({*comBase + 4, derivatives.dVecY});
      siteContributions[atom].push_back({*comBase + 5, derivatives.dVecZ});
    }
    else if (const auto base = generalizedLayout.frameworkAtomDof(atom, MinimizationDofAxis::X))
    {
      for (std::size_t axis = 0; axis < 3; ++axis) siteContributions[atom].push_back({*base + axis, unit[axis]});
    }
    // Fixed framework atoms have no generalized DOFs: leave the contribution list empty.
  }
  for (std::size_t moleculeIndex = 0; moleculeIndex < system.moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = system.moleculeData[moleculeIndex];
    for (std::size_t localAtom = 0; localAtom < molecule.numberOfAtoms; ++localAtom)
    {
      const std::size_t site = numberOfFlexibleFrameworkAtoms + molecule.atomIndex + localAtom;
      // An atom driven by a rigid body (whole rigid molecule or rigid group of a semi-flexible
      // molecule) maps to that body's center-of-mass and orientation DOFs; other atoms carry their
      // own Cartesian DOFs.
      if (const auto comBase = generalizedLayout.atomRigidComDof(moleculeIndex, localAtom))
      {
        for (std::size_t axis = 0; axis < 3; ++axis) siteContributions[site].push_back({*comBase + axis, unit[axis]});
        const std::size_t orientationBase = *generalizedLayout.atomRigidOrientationDof(moleculeIndex, localAtom);
        const Minimization::RigidAtomDerivatives& derivatives = rigidCache.atom(moleculeIndex, localAtom);
        siteContributions[site].push_back({orientationBase + 0, derivatives.dVecX});
        siteContributions[site].push_back({orientationBase + 1, derivatives.dVecY});
        siteContributions[site].push_back({orientationBase + 2, derivatives.dVecZ});
      }
      else
      {
        for (std::size_t axis = 0; axis < 3; ++axis)
        {
          siteContributions[site].push_back(
              {*generalizedLayout.flexibleAtomDof(moleculeIndex, localAtom, static_cast<MinimizationDofAxis>(axis)),
               unit[axis]});
        }
      }
    }
  }

  // Gradient-curvature term Xi (real, k-independent): only rigid-body orientation blocks receive it,
  // one block per body (whole rigid molecule, rigid group of a semi-flexible molecule, or rigid
  // group of a mixed framework).
  std::vector<double> gradientCurvature(numberOfGeneralizedDofs * numberOfGeneralizedDofs, 0.0);
  for (std::size_t atom = 0; atom < numberOfFlexibleFrameworkAtoms; ++atom)
  {
    const auto comBase = generalizedLayout.frameworkAtomRigidComDof(atom);
    if (!comBase) continue;
    const std::size_t orientationBase = *comBase + 3;
    const double3 gradient(cartesianGradient[3 * atom + 0], cartesianGradient[3 * atom + 1],
                           cartesianGradient[3 * atom + 2]);
    const Minimization::RigidAtomDerivatives& derivatives = rigidCache.frameworkAtom(atom);
    const std::array<std::array<double3, 3>, 3> ddVec = {
        {{derivatives.ddVecAX, derivatives.ddVecAY, derivatives.ddVecAZ},
         {derivatives.ddVecAY, derivatives.ddVecBY, derivatives.ddVecBZ},
         {derivatives.ddVecAZ, derivatives.ddVecBZ, derivatives.ddVecCZ}}};
    for (std::size_t alpha = 0; alpha < 3; ++alpha)
    {
      for (std::size_t beta = 0; beta < 3; ++beta)
      {
        gradientCurvature[(orientationBase + alpha) * numberOfGeneralizedDofs + (orientationBase + beta)] +=
            double3::dot(gradient, ddVec[alpha][beta]);
      }
    }
  }
  for (std::size_t moleculeIndex = 0; moleculeIndex < system.moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = system.moleculeData[moleculeIndex];
    for (std::size_t localAtom = 0; localAtom < molecule.numberOfAtoms; ++localAtom)
    {
      const auto orientationDof = generalizedLayout.atomRigidOrientationDof(moleculeIndex, localAtom);
      if (!orientationDof) continue;
      const std::size_t orientationBase = *orientationDof;
      const std::size_t site = numberOfFlexibleFrameworkAtoms + molecule.atomIndex + localAtom;
      const double3 gradient(cartesianGradient[3 * site + 0], cartesianGradient[3 * site + 1],
                             cartesianGradient[3 * site + 2]);
      const Minimization::RigidAtomDerivatives& derivatives = rigidCache.atom(moleculeIndex, localAtom);
      const std::array<std::array<double3, 3>, 3> ddVec = {
          {{derivatives.ddVecAX, derivatives.ddVecAY, derivatives.ddVecAZ},
           {derivatives.ddVecAY, derivatives.ddVecBY, derivatives.ddVecBZ},
           {derivatives.ddVecAZ, derivatives.ddVecBZ, derivatives.ddVecCZ}}};
      for (std::size_t alpha = 0; alpha < 3; ++alpha)
      {
        for (std::size_t beta = 0; beta < 3; ++beta)
        {
          gradientCurvature[(orientationBase + alpha) * numberOfGeneralizedDofs + (orientationBase + beta)] +=
              double3::dot(gradient, ddVec[alpha][beta]);
        }
      }
    }
  }

  const MassMetric metric = buildMassMetric(system, generalizedLayout);
  const std::vector<std::pair<std::size_t, std::array<double, 3>>> discarded =
      withoutDiscardedRotations ? discardedRotations(metric)
                                : std::vector<std::pair<std::size_t, std::array<double, 3>>>{};
  constexpr double twoPi = 2.0 * std::numbers::pi;

  // Charged rigid molecules: the long-ranged reciprocal-space Ewald term is a function of the atomic
  // positions like any other pair potential, so the rigid-body identity D_gen = J^T D_cart J + Xi holds
  // for it as well. Its unweighted Cartesian matrix is added to the short-ranged force constants before
  // projection; the intramolecular exclusion is already folded into the force constants and the total
  // Cartesian gradient (which drives Xi) already includes the reciprocal force.
  const ReciprocalPhonons ewald(cartesianSystem, &forceConstants);

  return evaluateModesAlongPath(
      kPath.size(),
      [&](std::size_t kIndex)
      {
        const double3 kFractional = kPath[kIndex];
        // Un-weighted Cartesian dynamical matrix D_cart(k) = Sum_R Phi(R) exp(2 pi i k.R).
        std::vector<std::complex<double>> cartesian(cartesianDimension * cartesianDimension, std::complex<double>{});
        for (const auto& [latticeVector, block] : forceConstants.blocks())
        {
          const double argument = twoPi * (kFractional.x * static_cast<double>(latticeVector.x) +
                                           kFractional.y * static_cast<double>(latticeVector.y) +
                                           kFractional.z * static_cast<double>(latticeVector.z));
          const std::complex<double> phase = std::polar(1.0, argument);
          for (std::size_t index = 0; index < cartesian.size(); ++index) cartesian[index] += block[index] * phase;
        }

        if (!ewald.sites.empty())
        {
          const std::vector<std::complex<double>> reciprocal =
              ewald.cartesian(kFractional);
          if (reciprocal.size() != cartesian.size())
          {
            throw std::runtime_error(
                "computeGeneralizedDispersion: reciprocal-space matrix extent does not match the Cartesian force "
                "constants");
          }
          for (std::size_t index = 0; index < cartesian.size(); ++index) cartesian[index] += reciprocal[index];
        }

        // Project onto generalized coordinates: D_gen = J^T D_cart J.
        std::vector<std::complex<double>> generalized(numberOfGeneralizedDofs * numberOfGeneralizedDofs,
                                                      std::complex<double>{});
        for (std::size_t rowSite = 0; rowSite < numberOfSites; ++rowSite)
        {
          if (siteContributions[rowSite].empty()) continue;
          for (std::size_t columnSite = 0; columnSite < numberOfSites; ++columnSite)
          {
            if (siteContributions[columnSite].empty()) continue;
            std::array<std::complex<double>, 9> pairBlock{};
            for (std::size_t alpha = 0; alpha < 3; ++alpha)
            {
              for (std::size_t beta = 0; beta < 3; ++beta)
              {
                pairBlock[alpha * 3 + beta] =
                    cartesian[(3 * rowSite + alpha) * cartesianDimension + (3 * columnSite + beta)];
              }
            }
            for (const SiteDofContribution& rowContribution : siteContributions[rowSite])
            {
              const double3 u = rowContribution.direction;
              std::array<std::complex<double>, 3> uTimesBlock{};
              for (std::size_t beta = 0; beta < 3; ++beta)
              {
                uTimesBlock[beta] =
                    u.x * pairBlock[0 * 3 + beta] + u.y * pairBlock[1 * 3 + beta] + u.z * pairBlock[2 * 3 + beta];
              }
              for (const SiteDofContribution& columnContribution : siteContributions[columnSite])
              {
                const double3 v = columnContribution.direction;
                const std::complex<double> value = uTimesBlock[0] * v.x + uTimesBlock[1] * v.y + uTimesBlock[2] * v.z;
                generalized[rowContribution.dof * numberOfGeneralizedDofs + columnContribution.dof] += value;
              }
            }
          }
        }

        for (std::size_t index = 0; index < generalized.size(); ++index) generalized[index] += gradientCurvature[index];

        // Mass weighting D <- W D W with the real symmetric metric, applied to real and imaginary parts.
        std::vector<double> realPart(generalized.size());
        std::vector<double> imaginaryPart(generalized.size());
        for (std::size_t index = 0; index < generalized.size(); ++index)
        {
          realPart[index] = generalized[index].real();
          imaginaryPart[index] = generalized[index].imag();
        }
        const std::vector<double> weightedReal = applyMassMetric(realPart, numberOfGeneralizedDofs, metric);
        const std::vector<double> weightedImaginary = applyMassMetric(imaginaryPart, numberOfGeneralizedDofs, metric);
        std::vector<std::complex<double>> weighted(generalized.size());
        for (std::size_t index = 0; index < generalized.size(); ++index)
        {
          weighted[index] = std::complex<double>(weightedReal[index], weightedImaginary[index]);
        }

        // A discarded rotation is a null vector of the weighted matrix at every k: a branch of zero frequency
        // that is no vibration, flat across the zone and a peak at zero in the density of states. For the
        // dispersion and the density of states it is taken out: lifted above every other eigenvalue (which
        // leaves those as they are, the lifted vector being an eigenvector) and dropped from the top.
        if (!discarded.empty())
        {
          double norm = 0.0;
          for (const std::complex<double>& element : weighted) norm += std::norm(element);
          const double lift = 2.0 * std::sqrt(norm) + 1.0;
          for (const auto& [base, direction] : discarded)
          {
            for (std::size_t alpha = 0; alpha < 3; ++alpha)
            {
              for (std::size_t beta = 0; beta < 3; ++beta)
              {
                weighted[(base + alpha) * numberOfGeneralizedDofs + (base + beta)] +=
                    lift * direction[alpha] * direction[beta];
              }
            }
          }
        }

        HermitianEigenSystem eigensystem =
            diagonalizeHermitian(weighted, numberOfGeneralizedDofs, /*computeEigenvectors=*/false);
        eigensystem.eigenvalues.resize(numberOfGeneralizedDofs - discarded.size());
        return PhononModes{.kFractional = kFractional, .eigenvalues = std::move(eigensystem.eigenvalues)};
      });
}
}  // namespace

std::vector<double> phononInverseSqrtMasses(const System& system)
{
  // (as for the rigid molecules below: the fixed atoms and the atoms of the rigid groups of a framework were
  // given a mass of their own each, for degrees of freedom they do not have)
  if (system.framework && system.framework->isMixed())
  {
    throw std::runtime_error(
        "phononInverseSqrtMasses: a framework with fixed atoms or rigid groups carries generalized (not per-atom "
        "Cartesian) degrees of freedom; use computePhononDispersion (generalized route)");
  }
  std::vector<double> weights;

  const bool flexibleFramework = system.framework.has_value() && !system.framework->rigid;
  if (flexibleFramework)
  {
    const std::span<const Atom> frameworkAtoms = system.spanOfFrameworkAtoms();
    for (std::size_t atom = 0; atom < frameworkAtoms.size(); ++atom)
    {
      const std::size_t type = static_cast<std::size_t>(frameworkAtoms[atom].type);
      weights.push_back(checkedInverseSqrtMass(
          system.forceField.pseudoAtoms[type].mass,
          std::format("framework atom {} ({})", atom, system.forceField.pseudoAtoms[type].name)));
    }
  }

  const std::span<const Atom> moleculeAtoms = system.spanOfMoleculeAtoms();
  for (std::size_t moleculeIndex = 0; moleculeIndex < system.moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = system.moleculeData[moleculeIndex];
    const Component& component = system.components[molecule.componentId];
    if (component.rigid || component.isSemiFlexible())
    {
      throw std::runtime_error(
          "phononInverseSqrtMasses: rigid molecules and rigid groups carry generalized (not per-atom Cartesian) "
          "degrees of freedom; use computePhononDispersion (generalized route)");
    }
    for (std::size_t localAtom = 0; localAtom < molecule.numberOfAtoms; ++localAtom)
    {
      const std::size_t type = static_cast<std::size_t>(moleculeAtoms[molecule.atomIndex + localAtom].type);
      weights.push_back(
          checkedInverseSqrtMass(system.forceField.pseudoAtoms[type].mass,
                                 std::format("atom {} of molecule {} ({})", localAtom, moleculeIndex, component.name)));
    }
  }
  return weights;
}

std::vector<std::complex<double>> computeDynamicalMatrix(const ForceConstants& forceConstants,
                                                         std::span<const double> inverseSqrtMass, double3 kFractional)
{
  const std::size_t dimension = forceConstants.dimension();
  if (inverseSqrtMass.size() != forceConstants.numberOfAtoms())
  {
    throw std::invalid_argument("computeDynamicalMatrix: mass vector length does not match the number of atoms");
  }

  std::vector<std::complex<double>> matrix(dimension * dimension, std::complex<double>{});
  constexpr double twoPi = 2.0 * std::numbers::pi;
  for (const auto& [latticeVector, block] : forceConstants.blocks())
  {
    const double phaseArgument = twoPi * (kFractional.x * static_cast<double>(latticeVector.x) +
                                          kFractional.y * static_cast<double>(latticeVector.y) +
                                          kFractional.z * static_cast<double>(latticeVector.z));
    const std::complex<double> phase = std::polar(1.0, phaseArgument);
    for (std::size_t index = 0; index < matrix.size(); ++index)
    {
      matrix[index] += block[index] * phase;
    }
  }

  // Symmetric mass weighting D <- M^{-1/2} D M^{-1/2}; each atom carries a scalar 1/sqrt(m).
  for (std::size_t row = 0; row < dimension; ++row)
  {
    const double rowWeight = inverseSqrtMass[row / 3];
    for (std::size_t column = 0; column < dimension; ++column)
    {
      matrix[row * dimension + column] *= rowWeight * inverseSqrtMass[column / 3];
    }
  }
  return matrix;
}

std::vector<std::complex<double>> computeEwaldReciprocalDynamicalMatrix(const System& system,
                                                                        std::span<const double> inverseSqrtMass,
                                                                        double3 kFractional)
{
  return ReciprocalPhonons(system).weighted(inverseSqrtMass, kFractional);
}

PhononModes computePhononModes(const ForceConstants& forceConstants, std::span<const double> inverseSqrtMass,
                               double3 kFractional)
{
  const std::vector<std::complex<double>> dynamicalMatrix =
      computeDynamicalMatrix(forceConstants, inverseSqrtMass, kFractional);
  const HermitianEigenSystem eigensystem =
      diagonalizeHermitian(dynamicalMatrix, forceConstants.dimension(), /*computeEigenvectors=*/false);
  return PhononModes{.kFractional = kFractional, .eigenvalues = eigensystem.eigenvalues};
}

PhononModes computePhononModes(const System& system, const ForceConstants& forceConstants,
                               std::span<const double> inverseSqrtMass, double3 kFractional)
{
  return modesAt(ReciprocalPhonons(system, &forceConstants), forceConstants, inverseSqrtMass, kFractional);
}

std::vector<PhononModes> computePhononDispersion(const System& system, std::span<const double3> kPath,
                                                 bool withoutDiscardedRotations)
{
  if (systemHasRigidBodies(system))
  {
    return computeGeneralizedDispersion(system, kPath, withoutDiscardedRotations);
  }

  const ForceConstants forceConstants = computeRealSpaceForceConstants(system);
  const std::vector<double> inverseSqrtMass = phononInverseSqrtMasses(system);

  const ReciprocalPhonons ewald(system, &forceConstants);
  return evaluateModesAlongPath(kPath.size(), [&](std::size_t index)
                                { return modesAt(ewald, forceConstants, inverseSqrtMass, kPath[index]); });
}

std::vector<double> phononFrequenciesWavenumber(std::span<const double> eigenvalues)
{
  const bool reduced = Units::unitSystem == Units::System::ReducedUnits;
  // Internal angular frequency (per internal time unit) to cm^-1.
  const double conversion =
      reduced ? 1.0 : 1.0 / (2.0 * std::numbers::pi * 100.0 * Units::SpeedOfLight * Units::TimeConversionFactor);

  std::vector<double> frequencies;
  frequencies.reserve(eigenvalues.size());
  for (const double eigenvalue : eigenvalues)
  {
    const double magnitude = std::sqrt(std::abs(eigenvalue)) * conversion;
    frequencies.push_back(eigenvalue < 0.0 ? -magnitude : magnitude);
  }
  return frequencies;
}

PhononDispersionResult computePhononDispersionAlongPath(const System& system, std::span<const PhononPathNode> nodes,
                                                        std::size_t pointsPerSegment)
{
  PhononDispersionResult result;
  result.path = buildPhononKPath(nodes, pointsPerSegment, system.simulationBox);

  std::vector<double3> kFractionalPoints;
  kFractionalPoints.reserve(result.path.size());
  for (const PhononKPoint& point : result.path) kFractionalPoints.push_back(point.kFractional);

  result.modes = computePhononDispersion(system, kFractionalPoints, /*withoutDiscardedRotations=*/true);
  return result;
}

std::string writePhononDispersion(const PhononDispersionResult& result)
{
  const bool reduced = Units::unitSystem == Units::System::ReducedUnits;
  const std::size_t numberOfBands = result.modes.empty() ? 0 : result.modes.front().eigenvalues.size();

  std::string output = std::format(
      "\nPhonon dispersion\n"
      "Number of k-points: {}\n"
      "Number of bands:    {}\n"
      "Frequencies are wavenumbers [{}]; negative values denote imaginary (unstable) modes.\n\n",
      result.path.size(), numberOfBands, reduced ? "reduced" : "cm^-1");

  for (std::size_t index = 0; index < result.path.size(); ++index)
  {
    const PhononKPoint& point = result.path[index];
    output += std::format("k-point {:5d}  {:<4}  ({: .5f}, {: .5f}, {: .5f})  path={: .6f}\n", index,
                          point.label.empty() ? "-" : point.label, point.kFractional.x, point.kFractional.y,
                          point.kFractional.z, point.pathCoordinate);
    const std::vector<double> frequencies = phononFrequenciesWavenumber(result.modes[index].eigenvalues);
    for (std::size_t band = 0; band < frequencies.size(); ++band)
    {
      output += std::format("    band {:5d}: {: 18.8f}\n", band, frequencies[band]);
    }
  }
  return output;
}

PhononDensityOfStates computePhononDensityOfStates(const System& system, int3 mesh, std::size_t numberOfBins,
                                                   double broadening)
{
  // (a broadening that is not a number or infinite gave a frequency axis of NaN without a word; nought or a negative
  // one stands for the width of a bin, as before)
  if (!isFiniteValue(broadening))
  {
    throw std::invalid_argument("computePhononDensityOfStates: the broadening must be finite");
  }

  PhononDensityOfStates result;
  const int n1 = std::max(1, mesh.x);
  const int n2 = std::max(1, mesh.y);
  const int n3 = std::max(1, mesh.z);
  result.mesh = int3(n1, n2, n3);

  // Gamma-centered uniform grid over the reciprocal unit cell: k = (i/n1, j/n2, l/n3). A uniform grid over
  // the reciprocal unit cell samples the Brillouin zone without bias (same measure), so averaging over it
  // integrates over the BZ.
  std::vector<double3> qPoints;
  qPoints.reserve(static_cast<std::size_t>(n1) * static_cast<std::size_t>(n2) * static_cast<std::size_t>(n3));
  for (int i = 0; i < n1; ++i)
  {
    for (int j = 0; j < n2; ++j)
    {
      for (int l = 0; l < n3; ++l)
      {
        qPoints.emplace_back(static_cast<double>(i) / static_cast<double>(n1),
                             static_cast<double>(j) / static_cast<double>(n2),
                             static_cast<double>(l) / static_cast<double>(n3));
      }
    }
  }
  result.numberOfQPoints = qPoints.size();

  const std::vector<PhononModes> modes =
      computePhononDispersion(system, qPoints, /*withoutDiscardedRotations=*/true);

  std::vector<double> frequencies;
  for (const PhononModes& mode : modes)
  {
    const std::vector<double> wavenumbers = phononFrequenciesWavenumber(mode.eigenvalues);
    frequencies.insert(frequencies.end(), wavenumbers.begin(), wavenumbers.end());
  }
  if (frequencies.empty() || result.numberOfQPoints == 0) return result;
  // (a frequency that is not finite, from a dynamical matrix that is not, would set the range of the histogram)
  if (!std::ranges::all_of(frequencies, [](double frequency) { return isFiniteValue(frequency); }))
  {
    throw std::runtime_error("computePhononDensityOfStates: a phonon frequency is not finite");
  }

  const std::size_t bins = std::max<std::size_t>(1, numberOfBins);
  double minimumFrequency = *std::ranges::min_element(frequencies);
  double maximumFrequency = *std::ranges::max_element(frequencies);

  // Pad the range by a few broadenings so the Gaussian tails at the extreme modes are captured.
  // Without a broadening the width is that of a bin, which follows from the padded range itself:
  // bins * width = span + 6 width. (Padded by nothing then, half of the Gaussian of the lowest and of the highest
  // mode fell outside the range, and the density integrated to less than its 3 N modes.)
  // With six bins or fewer that equation has no width: the padding of three widths on either side is the whole
  // range and more. The width is then that of a bin of the range of the frequencies themselves, span / bins, and
  // the padding three of those, so that a bin is wider than the Gaussian (which each bin integrates between its
  // edges, below). The width was taken as that of a bin of the padded range all the same, against a padding of
  // 3 span / bins: 1.5 widths for six bins and 3/7 of a width for one, and the lowest and the highest mode lost
  // 7 to 62 percent of their weight beyond the range.
  double padding = 3.0 * std::max(broadening, 0.0);
  double widthForFewBins = 0.0;
  if (!(broadening > 0.0))
  {
    const double span = maximumFrequency - minimumFrequency;
    if (bins > 6)
    {
      padding = 3.0 * (span > 0.0 ? span : 1.0) / static_cast<double>(bins - 6);
    }
    else
    {
      widthForFewBins = (span > 0.0 ? span : 1.0) / static_cast<double>(bins);
      padding = 3.0 * widthForFewBins;
    }
  }
  minimumFrequency -= padding;
  maximumFrequency += padding;
  if (!(maximumFrequency > minimumFrequency)) maximumFrequency = minimumFrequency + 1.0;

  const double binWidth = (maximumFrequency - minimumFrequency) / static_cast<double>(bins);
  const double sigma = broadening > 0.0 ? broadening : (widthForFewBins > 0.0 ? widthForFewBins : binWidth);
  const double rootTwoSigma = sigma * std::numbers::sqrt2;
  const double inverseNumberOfQPoints = 1.0 / static_cast<double>(result.numberOfQPoints);
  const double tailCutoff = 5.0 * sigma;

  result.frequency.resize(bins);
  result.dos.assign(bins, 0.0);
  for (std::size_t bin = 0; bin < bins; ++bin)
  {
    result.frequency[bin] = minimumFrequency + (static_cast<double>(bin) + 0.5) * binWidth;
  }

  // Accumulate each mode frequency as a normalized Gaussian; dividing by the number of q-points makes the
  // integral of the DOS equal to the number of branches (the degrees of freedom, less the rotations a linear
  // rigid molecule does not have).
  // Each bin takes the mean of the Gaussian over its width, from the error function at its two edges. The value at
  // the centre of the bin stood in for it, which is the mean only for a Gaussian much wider than a bin: with a
  // broadening below the bin width a mode at a centre counted for more than one (1 / (sqrt(2 pi) sigma) times the
  // width) and a mode between two centres for less, down to nothing, so that the density no longer integrated to
  // the number of branches.
  for (const double frequency : frequencies)
  {
    const int firstBin =
        std::max<int>(0, static_cast<int>(std::floor((frequency - tailCutoff - minimumFrequency) / binWidth)));
    const int lastBin = std::min<int>(static_cast<int>(bins) - 1,
                                      static_cast<int>(std::ceil((frequency + tailCutoff - minimumFrequency) / binWidth)));
    for (int bin = firstBin; bin <= lastBin; ++bin)
    {
      const double lowerEdge = minimumFrequency + static_cast<double>(bin) * binWidth;
      const double upperEdge = lowerEdge + binWidth;
      // (divided, not multiplied by an inverse: a mode on the edge of a bin stays at erf(0) for any broadening)
      const double mass = 0.5 * (std::erf((upperEdge - frequency) / rootTwoSigma) -
                                 std::erf((lowerEdge - frequency) / rootTwoSigma));
      result.dos[static_cast<std::size_t>(bin)] += inverseNumberOfQPoints * mass / binWidth;
    }
  }
  return result;
}

std::string writePhononDensityOfStates(const PhononDensityOfStates& result)
{
  const bool reduced = Units::unitSystem == Units::System::ReducedUnits;
  std::string output = std::format(
      "\nPhonon density of states\n"
      "Q-mesh: {} x {} x {} ({} q-points)\n"
      "Frequencies are wavenumbers [{}]; negative values denote imaginary (unstable) modes.\n"
      "The DOS integrates to the number of branches.\n\n",
      result.mesh.x, result.mesh.y, result.mesh.z, result.numberOfQPoints, reduced ? "reduced" : "cm^-1");
  output += std::format("    {:>18}  {:>18}\n", reduced ? "frequency" : "frequency [cm^-1]", "DOS");
  for (std::size_t index = 0; index < result.frequency.size(); ++index)
  {
    output += std::format("    {: 18.8f}  {: 18.8e}\n", result.frequency[index], result.dos[index]);
  }
  return output;
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const PhononModes& m)
{
  archive << m.kFractional;
  archive << m.eigenvalues;
  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, PhononModes& m)
{
  archive >> m.kFractional;
  archive >> m.eigenvalues;
  return archive;
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const PhononDispersionResult& r)
{
  archive << r.path;
  archive << r.modes;
  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, PhononDispersionResult& r)
{
  archive >> r.path;
  archive >> r.modes;
  return archive;
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const PhononDensityOfStates& r)
{
  archive << r.mesh;
  archive << r.numberOfQPoints;
  archive << r.frequency;
  archive << r.dos;
  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, PhononDensityOfStates& r)
{
  archive >> r.mesh;
  archive >> r.numberOfQPoints;
  archive >> r.frequency;
  archive >> r.dos;
  return archive;
}
