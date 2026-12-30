module;

#include <fftw3.h>

module spatial_decomposition_pppm;

import std;

import finite_value;

import int3;
import double3;
import double3x3;
import simulationbox;
import atom;
import bond_dipole_definition;

namespace
{
std::once_flag fftwThreadsOnce;
std::mutex fftwPlannerMutex;

inline bool sameMatrix(const double3x3& a, const double3x3& b)
{
  return a.ax == b.ax && a.ay == b.ay && a.az == b.az && a.bx == b.bx && a.by == b.by && a.bz == b.bz && a.cx == b.cx &&
         a.cy == b.cy && a.cz == b.cz;
}
}  // namespace

void PPPM::FftwState::release()
{
  // Destroying a plan changes the planner's tables as making one does, and FFTW lets only the execution of a
  // plan run next to anything else. The plans were made under the lock and destroyed without it: with a mesh
  // per replica (parallel tempering, the parallel transition-matrix runs) the reset of one replica's mesh ran
  // into the planning of another's. Taken only where there is a plan, so that the many states that hold none
  // (moved from, or never initialized) do not wait for one that is being measured.
  if (forwardPlan || backwardPlan)
  {
    std::scoped_lock lock(fftwPlannerMutex);
    if (forwardPlan) fftw_destroy_plan(static_cast<fftw_plan>(forwardPlan));
    if (backwardPlan) fftw_destroy_plan(static_cast<fftw_plan>(backwardPlan));
    forwardPlan = nullptr;
    backwardPlan = nullptr;
  }
  if (chargeMesh)
  {
    fftw_free(chargeMesh);
    chargeMesh = nullptr;
  }
  if (potential)
  {
    fftw_free(potential);
    potential = nullptr;
  }
  if (spectrum)
  {
    fftw_free(spectrum);
    spectrum = nullptr;
  }
}

std::size_t PPPM::realSize() const
{
  return static_cast<std::size_t>(mesh.x) * static_cast<std::size_t>(mesh.y) * static_cast<std::size_t>(mesh.z);
}

std::size_t PPPM::complexSize() const
{
  return static_cast<std::size_t>(mesh.x) * static_cast<std::size_t>(mesh.y) *
         (static_cast<std::size_t>(mesh.z) / 2 + 1);
}

std::size_t PPPM::nextFFTFriendly(std::size_t n)
{
  std::size_t candidate = std::max<std::size_t>(1, n);
  while (true)
  {
    std::size_t remainder = candidate;
    for (const std::size_t prime : {2uz, 3uz, 5uz})
    {
      while (remainder % prime == 0) remainder /= prime;
    }
    if (remainder == 1) return candidate;
    ++candidate;
  }
}

void PPPM::bsplineWeights(std::size_t p, double w, std::span<double> weights, std::span<double> derivatives)
{
  // M_2(w + j): j = 0 -> w, j = 1 -> 1 - w
  for (std::size_t j = 0; j < p; ++j)
  {
    weights[j] = 0.0;
    derivatives[j] = 0.0;
  }
  weights[0] = w;
  weights[1] = 1.0 - w;
  for (std::size_t k = 3; k <= p; ++k)
  {
    if (k == p)
    {
      // M_p'(u) = M_{p-1}(u) - M_{p-1}(u - 1), evaluated before the last recursion step overwrites M_{p-1}
      derivatives[0] = weights[0];
      for (std::size_t j = 1; j < p; ++j) derivatives[j] = weights[j] - weights[j - 1];
    }
    const double inverse = 1.0 / static_cast<double>(k - 1);
    for (std::size_t j = k - 1; j > 0; --j)
    {
      const double u = w + static_cast<double>(j);
      weights[j] = (u * weights[j] + (static_cast<double>(k) - u) * weights[j - 1]) * inverse;
    }
    weights[0] = w * weights[0] * inverse;
  }
}

void PPPM::initialize(const SimulationBox& box, double alphaValue, double meshSpacing, std::size_t orderValue,
                      std::size_t numberOfThreads, double coulombConversionFactor)
{
  initializeMesh(box, alphaValue, chooseMesh(box, meshSpacing, orderValue), orderValue, numberOfThreads,
                 coulombConversionFactor);
}

void PPPM::initializeMesh(const SimulationBox& box, double alphaValue, int3 size, std::size_t orderValue,
                          std::size_t numberOfThreads, double coulombConversionFactor, bool measurePlans)
{
  fft.release();
  threadBuffers.clear();

  alpha = alphaValue;
  order = std::clamp<std::size_t>(orderValue, 3, 7);
  conversionFactor = coulombConversionFactor;

  mesh = size;

  const std::size_t threads = std::max<std::size_t>(1, numberOfThreads);
  const std::size_t n = realSize();
  // fftw_malloc and not fftw_alloc_real / fftw_alloc_complex: those came with FFTW 3.3, and CentOS 6 has 3.2
  fft.chargeMesh = static_cast<double*>(fftw_malloc(sizeof(double) * n));
  std::fill_n(fft.chargeMesh, n, 0.0);
  fft.potential = static_cast<double*>(fftw_malloc(sizeof(double) * n));
  std::fill_n(fft.potential, n, 0.0);
  fft.spectrum = static_cast<fftw_complex*>(fftw_malloc(sizeof(fftw_complex) * complexSize()));

  threadBuffers.assign(threads, ThreadBuffer{});
  partialEnergy.assign(threads, 0.0);
  partialStrain.assign(threads, double3x3{});
  for (ThreadBuffer& buffer : threadBuffers)
  {
    buffer.histogramX.assign(static_cast<std::size_t>(mesh.x), 0u);
    buffer.histogramY.assign(static_cast<std::size_t>(mesh.y), 0u);
    buffer.histogramZ.assign(static_cast<std::size_t>(mesh.z), 0u);
  }

  {
    std::scoped_lock lock(fftwPlannerMutex);
    std::call_once(fftwThreadsOnce, [] { fftw_init_threads(); });
    fftw_plan_with_nthreads(static_cast<int>(threads));
    // A one-off host sample of a device trajectory should not benchmark FFT algorithms at the first reaction.
    const unsigned flags = measurePlans ? FFTW_MEASURE : FFTW_ESTIMATE;
    fft.forwardPlan = fftw_plan_dft_r2c_3d(mesh.x, mesh.y, mesh.z, fft.chargeMesh,
                                           static_cast<fftw_complex*>(fft.spectrum), flags);
    fft.backwardPlan = fftw_plan_dft_c2r_3d(mesh.x, mesh.y, mesh.z, static_cast<fftw_complex*>(fft.spectrum),
                                            fft.potential, flags);
  }
  std::fill_n(fft.chargeMesh, n, 0.0);

  computeBsplineModuli();
  computeInfluenceFunction(box);
}

std::vector<std::array<float, 8>> PPPM::frameworkPotential(const SimulationBox& box, double alpha, int3 size,
    std::size_t order, double conversion, std::span<const Atom> atoms, std::span<const BondDipoleSite> sites)
{
  PPPM p;
  p.mesh = size;
  p.influenceDerivative.resize(p.complexSize());
  auto bonds = p.spreadFramework(box, alpha, size, order, conversion, atoms, sites);
  const double3 dims(size);
  p.forwardTransform(true);
  p.applyInfluence(0, 1, false);
  p.backwardTransform(1);
  std::vector<std::array<float, 8>> result(p.realSize());
  for (std::size_t i = 0; i < result.size(); ++i) result[i][0] = static_cast<float>(2.0 * p.fft.potential[i]);

  // A fixed bond follows the affine cell. Only normalization changes its fractional moment.
  // Differentiate G*S as G*dS + dG*S, retaining the Nyquist averages of the ordinary mesh.
  auto* spectrum = static_cast<fftw_complex*>(p.fft.spectrum);
  std::size_t axis = 0;
  for (std::size_t a = 0; a < 3; ++a)
    for (std::size_t b = a; b < 3; ++b, ++axis)
    {
      std::fill_n(p.fft.chargeMesh, p.realSize(), 0.0);
      for (std::size_t i = 0; i < sites.size(); ++i)
      {
        const auto m = sites[i].moment;
        const double mm = m.length_squared();
        const double factor = mm > 0.0 ? -m[a] * m[b] / mm : 0.0;
        bonds[i].moment = dims * (box.inverseCell * ((factor * sites[i].scaling) * m));
      }
      p.spreadDipoles(bonds);
      p.forwardTransform();
      for (std::size_t i = 0; i < p.complexSize(); ++i)
        for (std::size_t j = 0; j < 2; ++j)
          spectrum[i][j] = p.influence[i] * spectrum[i][j] + p.influenceDerivative[i][axis] * p.permanentSpectrum[i][j];
      p.backwardTransform(1);
      for (std::size_t i = 0; i < result.size(); ++i)
        result[i][axis + 1] = static_cast<float>(2.0 * p.fft.potential[i]);
    }
  return result;
}

std::pair<double, double3x3> PPPM::fixedContribution(const SimulationBox& box, double alpha, int3 size,
    std::size_t order, double conversion, std::span<const Atom> atoms, std::span<const BondDipoleSite> sites)
{
  PPPM p;
  const auto bonds = p.spreadFramework(box, alpha, size, order, conversion, atoms, sites);
  const double energy = p.solve(true);
  auto strain = p.reciprocalStrainTensor();
  for (std::size_t i = 0; i < bonds.size(); ++i)
  {
    const auto m = sites[i].moment;
    const double mm = m.length_squared();
    if (mm == 0.0) continue;
    const auto h = p.interpolateDipole(bonds[i]).moment;
    const double factor = double3::dot(bonds[i].moment, h) / mm;
    for (std::size_t j = 0; j < 3; ++j) strain[j] += (factor * m[j]) * m;
  }
  return {energy, strain};
}

void PPPM::spreadCharges(std::span<const Atom> atoms, WorkerTeam* team)
{
  // Component order is not spatial order. Bucket anchors by x slab to bound the private grids
  // to a slab plus the spline halo, even for chains crossing the box.
  const std::size_t workers = team && atoms.size() >= 1024 ? team->size() : 1;
  for (std::size_t i = 0; i < workers; ++i) clearAnchors(threadBuffers[i]);
  for (const Atom& atom : atoms)
  {
    const double q = atom.scalingCoulomb * atom.charge;
    if (q == 0.0) continue;
    const auto u = meshPosition(atom.position);
    const auto slab = static_cast<std::size_t>(u.x) * workers / static_cast<std::size_t>(mesh.x);
    addAnchor(threadBuffers[slab], q, u);
  }
  if (workers == 1) return spreadAnchors(threadBuffers[0], true);
  team->run([&](std::size_t worker)
  {
    team->phase([&] { spreadAnchors(threadBuffers[worker], false); });
    if (!team->failed()) reduceMeshes(worker, workers);
  });
}

std::vector<double> PPPM::componentEnergies(std::span<const std::span<const Atom>> components,
                                             std::span<const std::vector<BondDipoleSite>> sites,
                                             std::span<std::vector<double3>> fields, WorkerTeam* team)
{
  // Reuse the FFT plans and two real grids. The inverse transform holds G Q_i, so its dot product
  // with Q_j gives the symmetric share of the cross energy, without storing a spectrum per species.
  if (team && (team->size() != numberOfThreads() || team->size() == 1)) team = nullptr;
  const auto n = components.size();
  std::vector<double> matrix(n * n);
  for (std::size_t i = 0; i < n; ++i)
  {
    if (components[i].empty()) continue;
    spreadCharges(components[i], team);
    spreadSites(sites[i]);
    if (team)
    {
      forwardTransform();
      team->run([&](std::size_t worker) { applyInfluence(worker, team->size(), false); });
      matrix[i * n + i] = backwardTransform(team->size());
    }
    else
      matrix[i * n + i] = solve(false);
    if (!fields.empty())
    {
      // Reuse the current source potential before the next component overwrites it.
      const double3 dims(mesh);
      const auto back = (double3x3(dims) * inverseCell).transpose();
      std::size_t a = 0;
      for (const auto& range : components)
        for (const auto& atom : range)
        {
          const auto r = dims * double3::fract(inverseCell * atom.position);
          fields[i][a++] -= back * interpolateDipole({r, {}}).moment;
        }
    }
    for (std::size_t j = 0; j < i; ++j)
    {
      if (components[j].empty()) continue;
      spreadCharges(components[j], team);
      spreadSites(sites[j]);
      matrix[i * n + j] = matrix[j * n + i] =
          std::inner_product(fft.chargeMesh, fft.chargeMesh + realSize(), fft.potential, 0.0);
    }
  }
  return matrix;
}

std::vector<PPPM::Dipole> PPPM::spreadFramework(const SimulationBox& box, double alphaValue, int3 size, std::size_t orderValue,
    double conversion, std::span<const Atom> atoms, std::span<const BondDipoleSite> sites)
{
  // The framework potential and fixed contribution each use a temporary mesh.
  initializeMesh(box, alphaValue, size, orderValue, 1, conversion, false);
  spreadCharges(atoms);
  return spreadSites(sites);
}

std::vector<PPPM::Dipole> PPPM::spreadSites(std::span<const BondDipoleSite> sites)
{
  std::vector<Dipole> bonds;
  bonds.reserve(sites.size());
  const double3 dims(mesh);
  for (const auto& d : sites)
    bonds.push_back({dims * double3::fract(inverseCell * d.position),
                     dims * (inverseCell * (d.scaling * d.moment))});
  spreadDipoles(bonds);
  return bonds;
}

int3 PPPM::chooseMesh(const SimulationBox& box, double meshSpacing, std::size_t order)
{
  const std::size_t p = std::clamp<std::size_t>(order, 3, 7);
  auto size = [&](double length) -> std::int32_t
  {
    const std::size_t minimum = std::max<std::size_t>(2 * p, static_cast<std::size_t>(std::ceil(length / meshSpacing)));
    return static_cast<std::int32_t>(nextFFTFriendly(minimum));
  };
  return int3(size(box.cell[0].length()), size(box.cell[1].length()), size(box.cell[2].length()));
}

std::vector<double> PPPM::bsplineModuli(std::size_t order, std::int32_t K)
{
  std::array<double, 8> weights{};
  std::array<double, 8> derivatives{};
  bsplineWeights(order, 0.0, std::span<double>(weights.data(), order), std::span<double>(derivatives.data(), order));
  // weights[j] = M_p(j); the denominator uses M_p(k + 1), k = 0..p-2

  std::vector<double> result(static_cast<std::size_t>(K));
  for (std::int32_t m = 0; m < K; ++m)
  {
    std::complex<double> denominator{0.0, 0.0};
    for (std::size_t k = 0; k + 2 <= order; ++k)
    {
      const double angle =
          2.0 * std::numbers::pi * static_cast<double>(m) * static_cast<double>(k) / static_cast<double>(K);
      denominator += weights[k + 1] * std::complex<double>(std::cos(angle), std::sin(angle));
    }
    const double normSquared = std::norm(denominator);
    result[static_cast<std::size_t>(m)] = normSquared > 1e-14 ? 1.0 / normSquared : 0.0;
  }
  // odd orders have a zero at the Nyquist frequency; interpolate the modulus from the neighbours there
  for (std::int32_t m = 0; m < K; ++m)
  {
    if (result[static_cast<std::size_t>(m)] == 0.0)
    {
      const std::size_t previous = static_cast<std::size_t>((m - 1 + K) % K);
      const std::size_t next = static_cast<std::size_t>((m + 1) % K);
      result[static_cast<std::size_t>(m)] = 0.5 * (result[previous] + result[next]);
    }
  }
  return result;
}

void PPPM::computeBsplineModuli()
{
  bsplineModulusX = bsplineModuli(order, mesh.x);
  bsplineModulusY = bsplineModuli(order, mesh.y);
  bsplineModulusZ = bsplineModuli(order, mesh.z);
}

bool PPPM::influenceFunctionOutdated(const SimulationBox& box, double alphaValue) const
{
  return !sameMatrix(box.inverseCell, inverseCellAtBuild) || box.volume != volume || alphaValue != alpha;
}

void PPPM::beginInfluenceFunction(const SimulationBox& box, double alphaValue, std::size_t numberOfThreads)
{
  alpha = alphaValue;
  inverseCell = box.inverseCell;
  volume = box.volume;
  if (influence.size() != complexSize()) influence.assign(complexSize(), 0.0);
  const std::size_t threads = std::max<std::size_t>(1, numberOfThreads);
  partialIonSum.assign(threads, 0.0);
  partialIonStrain.assign(threads, double3x3{});
}

void PPPM::computeInfluenceSlab(std::size_t thread, std::size_t numberOfThreads)
{
  const std::size_t threads = std::max<std::size_t>(1, numberOfThreads);
  if (thread >= threads) return;
  const std::int32_t planes = mesh.x;
  const std::int32_t first = static_cast<std::int32_t>((static_cast<std::size_t>(planes) * thread) / threads);
  const std::int32_t last = static_cast<std::int32_t>((static_cast<std::size_t>(planes) * (thread + 1)) / threads);

  const double3 rowX(inverseCell.ax, inverseCell.bx, inverseCell.cx);
  const double3 rowY(inverseCell.ay, inverseCell.by, inverseCell.cy);
  const double3 rowZ(inverseCell.az, inverseCell.bz, inverseCell.cz);
  const double prefactor = conversionFactor * 2.0 * std::numbers::pi / volume;
  const double alphaFactor = -0.25 / (alpha * alpha);
  const std::size_t halfZ = static_cast<std::size_t>(mesh.z) / 2 + 1;

  double ionSum = 0.0;
  double3x3 ionTensor{};
  for (std::int32_t mx = first; mx < last; ++mx)
  {
    const std::int32_t sx = (mx > mesh.x / 2) ? mx - mesh.x : mx;
    for (std::int32_t my = 0; my < mesh.y; ++my)
    {
      const std::int32_t sy = (my > mesh.y / 2) ? my - mesh.y : my;
      for (std::int32_t mz = 0; mz < static_cast<std::int32_t>(halfZ); ++mz)
      {
        const std::size_t index =
            (static_cast<std::size_t>(mx) * static_cast<std::size_t>(mesh.y) + static_cast<std::size_t>(my)) * halfZ +
            static_cast<std::size_t>(mz);
        if (mx == 0 && my == 0 && mz == 0)
        {
          influence[index] = 0.0;
          continue;
        }
        // A Nyquist component (m = K/2 of an even axis) stands for +K/2 and -K/2 alike. In a triclinic cell the two
        // give different |k|, and a conjugate pair on a self-conjugate plane of the half spectrum would get two
        // values of G: the spectrum would no longer be Hermitian after the multiplication. The mean over the sign
        // choices of every Nyquist component is Hermitian, and is what a full complex transform with its real part
        // taken computes; in an orthogonal cell the choices coincide.
        const bool nyquistX = (mesh.x % 2 == 0) && mx == mesh.x / 2;
        const bool nyquistY = (mesh.y % 2 == 0) && my == mesh.y / 2;
        const bool nyquistZ = (mesh.z % 2 == 0) && mz == mesh.z / 2;
        const double weight = (mz == 0 || nyquistZ) ? 1.0 : 2.0;
        double bare = 0.0;
        double3x3 strain{};
        std::size_t variants = 0;
        for (std::size_t vx = 0; vx != (nyquistX ? 2uz : 1uz); ++vx)
        {
          for (std::size_t vy = 0; vy != (nyquistY ? 2uz : 1uz); ++vy)
          {
            for (std::size_t vz = 0; vz != (nyquistZ ? 2uz : 1uz); ++vz)
            {
              const double3 k = 2.0 * std::numbers::pi *
                                ((vx == 0 ? 1.0 : -1.0) * static_cast<double>(sx) * rowX +
                                 (vy == 0 ? 1.0 : -1.0) * static_cast<double>(sy) * rowY +
                                 (vz == 0 ? 1.0 : -1.0) * static_cast<double>(mz) * rowZ);
              const double ksq = double3::dot(k, k);
              const double bareVariant = prefactor * std::exp(alphaFactor * ksq) / ksq;
              // strain response of one wave vector: bare [I - 2 (1/k^2 + 1/(4 alpha^2)) k k^T]
              const double fac = 2.0 * (1.0 / ksq + 0.25 / (alpha * alpha)) * bareVariant;
              bare += bareVariant;
              strain.ax += bareVariant - fac * k.x * k.x;
              strain.bx += -fac * k.x * k.y;
              strain.cx += -fac * k.x * k.z;
              strain.ay += -fac * k.y * k.x;
              strain.by += bareVariant - fac * k.y * k.y;
              strain.cy += -fac * k.y * k.z;
              strain.az += -fac * k.z * k.x;
              strain.bz += -fac * k.z * k.y;
              strain.cz += bareVariant - fac * k.z * k.z;
              ++variants;
            }
          }
        }
        bare /= static_cast<double>(variants);
        ionSum += weight * bare;
        influence[index] = bare * bsplineModulusX[static_cast<std::size_t>(mx)] *
                           bsplineModulusY[static_cast<std::size_t>(my)] *
                           bsplineModulusZ[static_cast<std::size_t>(mz)];
        ionTensor += (weight / static_cast<double>(variants)) * strain;
        if (!influenceDerivative.empty() && bare > 0.0)
        {
          const auto dg = (-influence[index] / (bare * static_cast<double>(variants))) * strain;
          influenceDerivative[index] = {dg.ax, dg.bx, dg.cx, dg.by, dg.cy, dg.cz};
        }
      }
    }
  }
  partialIonSum[thread] = ionSum;
  partialIonStrain[thread] = ionTensor;
}

void PPPM::finishInfluenceFunction()
{
  singleIonSum = 0.0;
  ionStrain = double3x3{};
  for (std::size_t t = 0; t < partialIonSum.size(); ++t)
  {
    singleIonSum += partialIonSum[t];
    ionStrain += partialIonStrain[t];
  }
  inverseCellAtBuild = inverseCell;
}

void PPPM::computeInfluenceFunction(const SimulationBox& box)
{
  beginInfluenceFunction(box, alpha, 1);
  computeInfluenceSlab(0, 1);
  finishInfluenceFunction();
}

void PPPM::updateBox(const SimulationBox& box, double alphaValue)
{
  if (influenceFunctionOutdated(box, alphaValue))
  {
    alpha = alphaValue;
    computeInfluenceFunction(box);
  }
}

namespace
{
// The smallest periodic arc of mesh planes (start, length) that holds every plane with a non-zero count, extended
// by `halo` planes below the first one (the B-spline support of an anchor reaches the planes anchor - order + 1
// .. anchor). The arc is the complement of the largest circular run of empty planes; it degenerates to the whole
// axis when the extended arc would cover it. Returns length 0 when no plane is occupied.
std::pair<std::int32_t, std::int32_t> coveringArc(std::span<const std::uint32_t> histogram, std::int32_t halo)
{
  const std::int32_t K = static_cast<std::int32_t>(histogram.size());
  std::int32_t first = -1;
  for (std::int32_t k = 0; k < K; ++k)
  {
    if (histogram[static_cast<std::size_t>(k)] != 0)
    {
      first = k;
      break;
    }
  }
  if (first < 0) return {0, 0};

  // longest run of empty planes, scanned circularly from an occupied plane so that no run is split
  std::int32_t longestGap = 0;
  std::int32_t longestGapEnd = first;  // the occupied plane that follows the longest gap
  std::int32_t gap = 0;
  for (std::int32_t step = 1; step <= K; ++step)
  {
    const std::int32_t k = (first + step) % K;
    if (histogram[static_cast<std::size_t>(k)] == 0)
    {
      ++gap;
    }
    else
    {
      if (gap > longestGap)
      {
        longestGap = gap;
        longestGapEnd = k;
      }
      gap = 0;
    }
  }
  std::int32_t start = longestGapEnd;
  std::int32_t length = K - longestGap;

  length += halo;
  if (length >= K) return {0, K};
  start = ((start - halo) % K + K) % K;
  return {start, length};
}
}  // namespace

namespace
{
struct DipoleAxis
{
  std::array<double, 8> w{}, d{}, dd{};
  std::array<std::size_t, 8> index{};

  DipoleAxis(double u, std::size_t n, std::size_t p)
  {
    if (!isFiniteValue(u)) throw std::runtime_error("Non-finite dipole or polarization probe position in PPPM");
    const auto anchor = static_cast<std::size_t>(std::clamp(u, 0.0, static_cast<double>(n - 1)));
    const double t = u - static_cast<double>(anchor);
    PPPM::bsplineWeights(p, t, w, d);
    // M''_p(x) = M'_{p-1}(x) - M'_{p-1}(x-1). The linear spline has slopes +1 and -1.
    std::array<double, 8> lower{}, slopes{1.0, -1.0};
    if (p > 3) PPPM::bsplineWeights(p - 1, t, lower, slopes);
    for (std::size_t j = 0; j < p; ++j)
    {
      dd[j] = slopes[j] - (j ? slopes[j - 1] : 0.0);
      index[j] = anchor >= j ? anchor - j : anchor + n - j;
    }
  }
};

// Use exactly the same stencil for assignment and differentiation, including across mesh faces.
template <bool gather>
PPPM::Dipole dipoleStencil(const PPPM::Dipole& site, int3 mesh, std::size_t p, double* values)
{
  const auto nx = static_cast<std::size_t>(mesh.x), ny = static_cast<std::size_t>(mesh.y),
             nz = static_cast<std::size_t>(mesh.z);
  const DipoleAxis x(site.position.x, nx, p), y(site.position.y, ny, p), z(site.position.z, nz, p);
  const auto mu = site.moment;
  PPPM::Dipole g{};
  for (std::size_t i = 0; i < p; ++i)
    for (std::size_t j = 0; j < p; ++j)
    {
      double* row = values + (x.index[i] * ny + y.index[j]) * nz;
      const double w = x.w[i] * y.w[j], dx = x.d[i] * y.w[j], dy = x.w[i] * y.d[j];
      const double xy = mu.x * dx + mu.y * dy;
      double phi = 0.0, dz = 0.0, ddz = 0.0;
      for (std::size_t k = 0; k < p; ++k)
      {
        if constexpr (gather)
        {
          const double v = 2.0 * row[z.index[k]];
          phi += v * z.w[k];
          dz += v * z.d[k];
          ddz += v * z.dd[k];
        }
        else
          row[z.index[k]] += xy * z.w[k] + mu.z * w * z.d[k];
      }
      if constexpr (gather)
      {
        g.moment += double3(dx * phi, dy * phi, w * dz);
        const double dxy = x.d[i] * y.d[j];
        g.position.x += (mu.x * x.dd[i] * y.w[j] + mu.y * dxy) * phi + mu.z * dx * dz;
        g.position.y += (mu.x * dxy + mu.y * x.w[i] * y.dd[j]) * phi + mu.z * dy * dz;
        g.position.z += xy * dz + mu.z * w * ddz;
      }
    }
  return g;
}
}  // namespace

void PPPM::spreadDipoles(std::span<const Dipole> dipoles)
{
  for (const auto& d : dipoles) dipoleStencil<false>(d, mesh, order, fft.chargeMesh);
}

PPPM::Dipole PPPM::interpolateDipole(const Dipole& dipole) const
{
  return dipoleStencil<true>(dipole, mesh, order, fft.potential);
}

void PPPM::spread(std::size_t thread, std::span<const std::uint32_t> atoms, const double* x, const double* y,
                  const double* z, const double* charge, const double* scalingCoulomb, bool serial)
{
  ThreadBuffer& buffer = threadBuffers[thread];
  clearAnchors(buffer);
  for (const std::uint32_t i : atoms)
  {
    const double q = scalingCoulomb[i] * charge[i];
    if (q != 0.0) addAnchor(buffer, q, meshPosition({x[i], y[i], z[i]}));
  }
  spreadAnchors(buffer, serial || threadBuffers.size() == 1);
}

void PPPM::clearAnchors(ThreadBuffer& buffer)
{
  buffer.anchors.clear();
  std::ranges::fill(buffer.histogramX, 0u);
  std::ranges::fill(buffer.histogramY, 0u);
  std::ranges::fill(buffer.histogramZ, 0u);
}

double3 PPPM::meshPosition(const double3& position) const
{
  const auto s = inverseCell * position;
  // Validate before the conversion to an integer histogram index.
  if (!isFiniteValue(s.x) || !isFiniteValue(s.y) || !isFiniteValue(s.z))
    throw std::runtime_error("[Spatial decomposition]: an atom position is not a number; reduce the time step\n");
  const auto axis = [](double x, double n) { return std::min((x - std::floor(x)) * n, std::nextafter(n, 0.0)); };
  return {axis(s.x, mesh.x), axis(s.y, mesh.y), axis(s.z, mesh.z)};
}

void PPPM::addAnchor(ThreadBuffer& buffer, double q, const double3& u)
{
  buffer.anchors.insert(buffer.anchors.end(), {q, u.x, u.y, u.z});
  ++buffer.histogramX[static_cast<std::size_t>(u.x)];
  ++buffer.histogramY[static_cast<std::size_t>(u.y)];
  ++buffer.histogramZ[static_cast<std::size_t>(u.z)];
}

void PPPM::spreadAnchors(ThreadBuffer& buffer, bool direct)
{
  const std::size_t p = order;
  const std::int32_t Kx = mesh.x;
  const std::int32_t Ky = mesh.y;
  const std::int32_t Kz = mesh.z;
  // the sub-box of the mesh touched by these atoms: the anchors' arcs plus the order - 1 planes of the spline
  // support below them; with one thread the FFT input itself is the target
  double* grid = nullptr;
  if (direct)
  {
    buffer.start = int3(0, 0, 0);
    buffer.length = mesh;
    grid = fft.chargeMesh;
    std::fill_n(fft.chargeMesh, realSize(), 0.0);
  }
  else
  {
    const std::int32_t halo = static_cast<std::int32_t>(p) - 1;
    const auto [sx, lx] = coveringArc(buffer.histogramX, halo);
    const auto [sy, ly] = coveringArc(buffer.histogramY, halo);
    const auto [sz, lz] = coveringArc(buffer.histogramZ, halo);
    buffer.start = int3(sx, sy, sz);
    buffer.length = int3(lx, ly, lz);
    if (buffer.anchors.empty())
    {
      buffer.length = int3(0, 0, 0);
      return;
    }
    const std::size_t size = static_cast<std::size_t>(lx) * static_cast<std::size_t>(ly) * static_cast<std::size_t>(lz);
    buffer.values.assign(size, 0.0);
    grid = buffer.values.data();
  }

  const std::int32_t Ly = buffer.length.y;
  const std::int32_t Lz = buffer.length.z;
  const std::int32_t startX = buffer.start.x;
  const std::int32_t startY = buffer.start.y;
  const std::int32_t startZ = buffer.start.z;

  // pass 2: spread into the buffer with local (sub-box) indices
  std::array<double, 8> wx{}, wy{}, wz{}, dummy{};
  std::array<std::size_t, 8> ix{}, iy{}, iz{};
  const double* anchor = buffer.anchors.data();
  const std::size_t count = buffer.anchors.size() / 4;
  for (std::size_t n = 0; n < count; ++n, anchor += 4)
  {
    const double q = anchor[0];
    const double ux = anchor[1];
    const double uy = anchor[2];
    const double uz = anchor[3];
    const std::int32_t kx0 = static_cast<std::int32_t>(ux);
    const std::int32_t ky0 = static_cast<std::int32_t>(uy);
    const std::int32_t kz0 = static_cast<std::int32_t>(uz);
    bsplineWeights(p, ux - static_cast<double>(kx0), std::span<double>(wx.data(), p),
                   std::span<double>(dummy.data(), p));
    bsplineWeights(p, uy - static_cast<double>(ky0), std::span<double>(wy.data(), p),
                   std::span<double>(dummy.data(), p));
    bsplineWeights(p, uz - static_cast<double>(kz0), std::span<double>(wz.data(), p),
                   std::span<double>(dummy.data(), p));
    for (std::size_t j = 0; j < p; ++j)
    {
      // mesh index (k0 - j) mod K, relative to the start of the arc; inside the arc by construction
      const std::int32_t dj = static_cast<std::int32_t>(j);
      ix[j] = static_cast<std::size_t>(((kx0 - dj - startX) % Kx + Kx) % Kx);
      iy[j] = static_cast<std::size_t>(((ky0 - dj - startY) % Ky + Ky) % Ky);
      iz[j] = static_cast<std::size_t>(((kz0 - dj - startZ) % Kz + Kz) % Kz);
    }
    for (std::size_t a = 0; a < p; ++a)
    {
      const double qx = q * wx[a];
      const std::size_t offsetX = ix[a] * static_cast<std::size_t>(Ly);
      for (std::size_t b = 0; b < p; ++b)
      {
        const double qxy = qx * wy[b];
        double* row = grid + (offsetX + iy[b]) * static_cast<std::size_t>(Lz);
        for (std::size_t c = 0; c < p; ++c)
        {
          row[iz[c]] += qxy * wz[c];
        }
      }
    }
  }
}

void PPPM::reduceMeshes(std::size_t thread, std::size_t numberOfThreads)
{
  if (threadBuffers.size() <= 1) return;
  const std::int32_t Kx = mesh.x;
  const std::int32_t Ky = mesh.y;
  const std::int32_t Kz = mesh.z;
  const std::size_t planeSize = static_cast<std::size_t>(Ky) * static_cast<std::size_t>(Kz);
  const std::int32_t firstPlane = static_cast<std::int32_t>((static_cast<std::size_t>(Kx) * thread) / numberOfThreads);
  const std::int32_t lastPlane =
      static_cast<std::int32_t>((static_cast<std::size_t>(Kx) * (thread + 1)) / numberOfThreads);

  for (std::int32_t kx = firstPlane; kx < lastPlane; ++kx)
  {
    double* plane = fft.chargeMesh + static_cast<std::size_t>(kx) * planeSize;
    std::fill_n(plane, planeSize, 0.0);

    for (const ThreadBuffer& buffer : threadBuffers)
    {
      if (buffer.length.x == 0) continue;
      const std::int32_t lx = ((kx - buffer.start.x) % Kx + Kx) % Kx;
      if (lx >= buffer.length.x) continue;
      const std::int32_t Ly = buffer.length.y;
      const std::int32_t Lz = buffer.length.z;
      // the z-arc of the buffer as at most two contiguous runs of the mesh axis
      const std::int32_t firstRun = std::min(Lz, Kz - buffer.start.z);
      const std::int32_t secondRun = Lz - firstRun;
      const double* slab = buffer.values.data() +
                           static_cast<std::size_t>(lx) * static_cast<std::size_t>(Ly) * static_cast<std::size_t>(Lz);
      for (std::int32_t ly = 0; ly < Ly; ++ly)
      {
        const std::int32_t ky = (buffer.start.y + ly) % Ky;
        double* destination = plane + static_cast<std::size_t>(ky) * static_cast<std::size_t>(Kz);
        const double* source = slab + static_cast<std::size_t>(ly) * static_cast<std::size_t>(Lz);
        double* firstDestination = destination + buffer.start.z;
        for (std::int32_t lz = 0; lz < firstRun; ++lz) firstDestination[lz] += source[lz];
        const double* wrapped = source + firstRun;
        for (std::int32_t lz = 0; lz < secondRun; ++lz) destination[lz] += wrapped[lz];
      }
    }
  }
}

double PPPM::solve(bool withVirial)
{
  forwardTransform();
  applyInfluence(0, 1, withVirial);
  return backwardTransform(1);
}

void PPPM::forwardTransform(bool savePermanent)
{
  fftw_execute(static_cast<fftw_plan>(fft.forwardPlan));
  if (savePermanent)
  {
    permanentSpectrum.resize(complexSize());
    std::memcpy(permanentSpectrum.data(), fft.spectrum, complexSize() * sizeof(fftw_complex));
  }
}

void PPPM::solveInduced(std::span<const Dipole> induced, bool withVirial)
{
  std::fill_n(fft.chargeMesh, realSize(), 0.0);
  spreadDipoles(induced);
  forwardTransform();
  const auto permanentStrain = reciprocalStrain;
  applyInfluence(0, 1, withVirial, true);
  backwardTransform(1);
  reciprocalStrain += permanentStrain;
}

void PPPM::applyInfluence(std::size_t thread, std::size_t numberOfThreads, bool withVirial, bool response)
{
  const std::size_t threads = std::min(std::max<std::size_t>(1, numberOfThreads), partialEnergy.size());
  if (thread >= threads) return;
  const std::int32_t first = static_cast<std::int32_t>((static_cast<std::size_t>(mesh.x) * thread) / threads);
  const std::int32_t last = static_cast<std::int32_t>((static_cast<std::size_t>(mesh.x) * (thread + 1)) / threads);

  fftw_complex* F = static_cast<fftw_complex*>(fft.spectrum);
  const std::size_t halfZ = static_cast<std::size_t>(mesh.z) / 2 + 1;
  const std::size_t nyquistZ = (mesh.z % 2 == 0) ? static_cast<std::size_t>(mesh.z) / 2 : halfZ;  // never hit if odd
  double energy = 0.0;
  double3x3 tensor{};

  if (!withVirial)
  {
    const std::size_t begin = static_cast<std::size_t>(first) * static_cast<std::size_t>(mesh.y) * halfZ;
    const std::size_t end = static_cast<std::size_t>(last) * static_cast<std::size_t>(mesh.y) * halfZ;
    for (std::size_t index = begin; index < end; ++index)
    {
      const std::size_t mz = index % halfZ;
      const double g = influence[index];
      const double re = F[index][0];
      const double im = F[index][1];
      const double weight = (mz == 0 || mz == nyquistZ) ? 1.0 : 2.0;
      energy += weight * g * (re * re + im * im);
      F[index][0] = g * re;
      F[index][1] = g * im;
    }
  }
  else
  {
    const double3 rowX(inverseCell.ax, inverseCell.bx, inverseCell.cx);
    const double3 rowY(inverseCell.ay, inverseCell.by, inverseCell.cy);
    const double3 rowZ(inverseCell.az, inverseCell.bz, inverseCell.cz);
    const double inverseFourAlphaSquared = 0.25 / (alpha * alpha);
    std::size_t index = static_cast<std::size_t>(first) * static_cast<std::size_t>(mesh.y) * halfZ;
    for (std::int32_t mx = first; mx < last; ++mx)
    {
      const std::int32_t sx = (mx > mesh.x / 2) ? mx - mesh.x : mx;
      const double3 kx = 2.0 * std::numbers::pi * static_cast<double>(sx) * rowX;
      for (std::int32_t my = 0; my < mesh.y; ++my)
      {
        const std::int32_t sy = (my > mesh.y / 2) ? my - mesh.y : my;
        const double3 kxy = kx + 2.0 * std::numbers::pi * static_cast<double>(sy) * rowY;
        for (std::size_t mz = 0; mz < halfZ; ++mz, ++index)
        {
          const double g = influence[index];
          const double re = F[index][0];
          const double im = F[index][1];
          F[index][0] = g * re;
          F[index][1] = g * im;
          if (g == 0.0) continue;
          const double weight = (mz == 0 || mz == nyquistZ) ? 1.0 : 2.0;
          const double product = response ? 2.0 * (re * permanentSpectrum[index][0] + im * permanentSpectrum[index][1])
                                          : re * re + im * im;
          const double e = weight * g * product;
          energy += e;
          const bool nyquistX = (mesh.x % 2 == 0) && mx == mesh.x / 2;
          const bool nyquistY = (mesh.y % 2 == 0) && my == mesh.y / 2;
          if (!nyquistX && !nyquistY && mz != nyquistZ)
          {
            const double3 k = kxy + 2.0 * std::numbers::pi * static_cast<double>(mz) * rowZ;
            const double ksq = double3::dot(k, k);
            const double fac = 2.0 * (1.0 / ksq + inverseFourAlphaSquared) * e;
            tensor.ax += e - fac * k.x * k.x;
            tensor.bx += -fac * k.x * k.y;
            tensor.cx += -fac * k.x * k.z;
            tensor.ay += -fac * k.y * k.x;
            tensor.by += e - fac * k.y * k.y;
            tensor.cy += -fac * k.y * k.z;
            tensor.az += -fac * k.z * k.x;
            tensor.bz += -fac * k.z * k.y;
            tensor.cz += e - fac * k.z * k.z;
            continue;
          }
          // a Nyquist mode: G is the mean over the sign choices of its Nyquist components (computeInfluenceSlab);
          // its strain response is the mean of theirs, each weighted by its share of the bare Green's function
          std::array<double3, 8> ks{};
          std::array<double, 8> bares{};
          std::size_t variants = 0;
          double bareSum = 0.0;
          for (std::size_t vx = 0; vx != (nyquistX ? 2uz : 1uz); ++vx)
          {
            for (std::size_t vy = 0; vy != (nyquistY ? 2uz : 1uz); ++vy)
            {
              for (std::size_t vz = 0; vz != (mz == nyquistZ ? 2uz : 1uz); ++vz)
              {
                const double3 k = 2.0 * std::numbers::pi *
                                  ((vx == 0 ? 1.0 : -1.0) * static_cast<double>(sx) * rowX +
                                   (vy == 0 ? 1.0 : -1.0) * static_cast<double>(sy) * rowY +
                                   (vz == 0 ? 1.0 : -1.0) * static_cast<double>(mz) * rowZ);
                const double ksq = double3::dot(k, k);
                ks[variants] = k;
                bares[variants] = std::exp(-inverseFourAlphaSquared * ksq) / ksq;
                bareSum += bares[variants];
                ++variants;
              }
            }
          }
          for (std::size_t v = 0; v != variants && bareSum > 0.0; ++v)
          {
            const double3& k = ks[v];
            const double ksq = double3::dot(k, k);
            const double share = e * bares[v] / bareSum;
            const double fac = 2.0 * (1.0 / ksq + inverseFourAlphaSquared) * share;
            tensor.ax += share - fac * k.x * k.x;
            tensor.bx += -fac * k.x * k.y;
            tensor.cx += -fac * k.x * k.z;
            tensor.ay += -fac * k.y * k.x;
            tensor.by += share - fac * k.y * k.y;
            tensor.cy += -fac * k.y * k.z;
            tensor.az += -fac * k.z * k.x;
            tensor.bz += -fac * k.z * k.y;
            tensor.cz += share - fac * k.z * k.z;
          }
        }
      }
    }
  }
  partialEnergy[thread] = energy;
  partialStrain[thread] = tensor;
}

double PPPM::backwardTransform(std::size_t numberOfThreads)
{
  double energy = 0.0;
  reciprocalStrain = double3x3{};
  const std::size_t threads = std::min(std::max<std::size_t>(1, numberOfThreads), partialEnergy.size());
  for (std::size_t t = 0; t < threads; ++t)
  {
    energy += partialEnergy[t];
    reciprocalStrain += partialStrain[t];
  }
  fftw_execute(static_cast<fftw_plan>(fft.backwardPlan));
  return energy;
}

void PPPM::interpolate(std::span<const std::uint32_t> atoms, const double* x, const double* y, const double* z,
                       const double* charge, const double* scalingCoulomb, double* fx, double* fy, double* fz) const
{
  const std::size_t p = order;
  const std::size_t Kx = static_cast<std::size_t>(mesh.x);
  const std::size_t Ky = static_cast<std::size_t>(mesh.y);
  const std::size_t Kz = static_cast<std::size_t>(mesh.z);
  const double3 rowX(inverseCell.ax, inverseCell.bx, inverseCell.cx);
  const double3 rowY(inverseCell.ay, inverseCell.by, inverseCell.cy);
  const double3 rowZ(inverseCell.az, inverseCell.bz, inverseCell.cz);
  const double3 scaledRowX = static_cast<double>(Kx) * rowX;
  const double3 scaledRowY = static_cast<double>(Ky) * rowY;
  const double3 scaledRowZ = static_cast<double>(Kz) * rowZ;
  std::array<double, 8> wx{}, wy{}, wz{}, dx{}, dy{}, dz{};
  std::array<std::size_t, 8> ix{}, iy{}, iz{};

  for (const std::uint32_t i : atoms)
  {
    const double q = scalingCoulomb[i] * charge[i];
    if (q == 0.0) continue;
    const double3 r(x[i], y[i], z[i]);
    double3 s = inverseCell * r;
    if (!isFiniteValue(s.x) || !isFiniteValue(s.y) || !isFiniteValue(s.z))
    {
      throw std::runtime_error("[Spatial decomposition]: an atom position is not a number; reduce the time step\n");
    }
    s.x -= std::floor(s.x);
    s.y -= std::floor(s.y);
    s.z -= std::floor(s.z);
    const double ux = s.x * static_cast<double>(Kx);
    const double uy = s.y * static_cast<double>(Ky);
    const double uz = s.z * static_cast<double>(Kz);
    const std::size_t kx0 = std::min(static_cast<std::size_t>(ux), Kx - 1);
    const std::size_t ky0 = std::min(static_cast<std::size_t>(uy), Ky - 1);
    const std::size_t kz0 = std::min(static_cast<std::size_t>(uz), Kz - 1);
    bsplineWeights(p, ux - static_cast<double>(kx0), std::span<double>(wx.data(), p), std::span<double>(dx.data(), p));
    bsplineWeights(p, uy - static_cast<double>(ky0), std::span<double>(wy.data(), p), std::span<double>(dy.data(), p));
    bsplineWeights(p, uz - static_cast<double>(kz0), std::span<double>(wz.data(), p), std::span<double>(dz.data(), p));
    for (std::size_t j = 0; j < p; ++j)
    {
      ix[j] = (kx0 + Kx - j) % Kx;
      iy[j] = (ky0 + Ky - j) % Ky;
      iz[j] = (kz0 + Kz - j) % Kz;
    }

    // dE/du_alpha = 2 q sum_nodes phi * d(Mx My Mz)/du_alpha
    double gx = 0.0, gy = 0.0, gz = 0.0;
    for (std::size_t a = 0; a < p; ++a)
    {
      const std::size_t offsetX = ix[a] * Ky;
      for (std::size_t b = 0; b < p; ++b)
      {
        const double* row = fft.potential + (offsetX + iy[b]) * Kz;
        double sumW = 0.0, sumD = 0.0;
        for (std::size_t c = 0; c < p; ++c)
        {
          const double phi = row[iz[c]];
          sumW += phi * wz[c];
          sumD += phi * dz[c];
        }
        gx += dx[a] * wy[b] * sumW;
        gy += wx[a] * dy[b] * sumW;
        gz += wx[a] * wy[b] * sumD;
      }
    }
    const double factor = 2.0 * q;
    const double3 gradient = factor * (gx * scaledRowX + gy * scaledRowY + gz * scaledRowZ);
    fx[i] += gradient.x;
    fy[i] += gradient.y;
    fz[i] += gradient.z;
  }
}

std::string PPPM::status() const
{
  std::string result = std::format("    particle-mesh Ewald: mesh {} x {} x {}, B-spline order {}, alpha {:.6f} A^-1\n",
                                   mesh.x, mesh.y, mesh.z, order, alpha);
  if (threadBuffers.size() > 1)
  {
    std::size_t bufferPoints = 0;
    for (const ThreadBuffer& buffer : threadBuffers)
    {
      bufferPoints += static_cast<std::size_t>(buffer.length.x) * static_cast<std::size_t>(buffer.length.y) *
                      static_cast<std::size_t>(buffer.length.z);
    }
    result += std::format("    charge assignment: {} per-thread sub-box buffers, together {:.2f} x the mesh\n",
                          threadBuffers.size(),
                          realSize() > 0 ? static_cast<double>(bufferPoints) / static_cast<double>(realSize()) : 0.0);
  }
  return result;
}
