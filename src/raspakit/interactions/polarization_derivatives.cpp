module;

module interactions_polarization_derivatives;

import std;

import int3;
import double3;
import double3x3;
import atom;
import molecule;
import component;
import forcefield;
import interactions_polarization_damping;
import interactions_polarization_energy;
import interactions_mutual_polarization;
import framework;
import simulationbox;
import units;
import system;
import interactions_bond_dipole;
import interactions_ewald;
import interactions_ewald_kvector;
import interactions_hessian_bond_dipole;
import minimization_cell_layout;
import potential_pair_derivatives;
import potential_pair_coulomb;

namespace
{
// Row-major 3x3 helpers.
using Mat3 = std::array<double, 9>;

Mat3 identityScaled(double s)
{
  return Mat3{s, 0.0, 0.0, 0.0, s, 0.0, 0.0, 0.0, s};
}

Mat3 outer(const double3& u, const double3& v)
{
  const std::array<double, 3> a = {u.x, u.y, u.z};
  const std::array<double, 3> b = {v.x, v.y, v.z};
  Mat3 m{};
  for (std::size_t i = 0; i < 3; ++i)
    for (std::size_t j = 0; j < 3; ++j) m[i * 3 + j] = a[i] * b[j];
  return m;
}

Mat3 matmul(const Mat3& a, const Mat3& b)
{
  Mat3 c{};
  for (std::size_t i = 0; i < 3; ++i)
    for (std::size_t j = 0; j < 3; ++j)
    {
      double sum = 0.0;
      for (std::size_t k = 0; k < 3; ++k) sum += a[i * 3 + k] * b[k * 3 + j];
      c[i * 3 + j] = sum;
    }
  return c;
}

// Field-point separation from a source, d = r_field - r_source (minimum image).
struct RealSource
{
  std::size_t globalIndex{};
  double3 d{};
  int3 latticeVector{};  // image cell of the source relative to the (home-cell) field point
  double3 offset{};      // sigma = r_source - COM_source (nonzero only for rigid-molecule sources)
  double charge{};       // scalingCoulomb * charge of the source
  double firstDerivativeFactor{};
  double secondDerivativeFactor{};
  double thirdDerivativeFactor{};
};

// One reciprocal wave vector contribution needed for the on-site (A,A) blocks.
struct ReciprocalTerm
{
  double3 k{};
  double weight{};  // 2 * temp
  double f{};       // Im[e^{i k.r_A}] Re[S] - Re[e^{i k.r_A}] Im[S]
  double hValue{};  // Re[e^{i k.r_A}] Re[S] + Im[e^{i k.r_A}] Im[S] = d f / d(k.r_A)
};

// Unit Cartesian axis vector.
double3 unitAxis(std::size_t axis)
{
  double3 e(0.0, 0.0, 0.0);
  e[axis] = 1.0;
  return e;
}

using Interactions::PolarizationWave;
using Interactions::polarizationWaves;

// The framework atoms whose Ewald reciprocal field the derivatives include, as 'computeEwaldFourierElectricField'
// builds it: every atom of a framework without mobile atoms (the stored structure factor), the lab-fixed atoms of
// one with mobile atoms (the mobile ones are live hosts there). The derivatives of a field that moves with the mobile
// hosts are not implemented: a charged mobile framework atom is refused (it was dropped together with the fixed ones,
// leaving the polarization energy without its reciprocal field, inconsistent with the total energy).
std::span<const Atom> reciprocalHostAtoms(const System& system, std::span<const Atom> frameworkAtoms)
{
  if (!system.framework.has_value() || frameworkAtoms.empty()) return {};
  if (!system.framework->hasMobileAtoms()) return frameworkAtoms;
  // (in the flattened copy of a mixed framework its former Fixed atoms: see Framework::flattenedFixedAtomCount)
  const std::size_t numberOfFixedAtoms =
      std::min(frameworkAtoms.size(),
               std::max(system.framework->numberOfFixedAtoms(), system.framework->flattenedFixedAtomCount));
  for (const Atom& atom : frameworkAtoms.subspan(numberOfFixedAtoms))
  {
    if (atom.scalingCoulomb * atom.charge != 0.0)
    {
      throw std::runtime_error(
          "[Polarization]: the derivatives of the Ewald reciprocal field of charged mobile framework atoms are not "
          "implemented; use a rigid framework, uncharged mobile atoms, or a real-space charge method\n");
    }
  }
  return frameworkAtoms.first(numberOfFixedAtoms);
}

namespace DH = Interactions::DipoleHessian;
namespace BD = Interactions::BondDipoles;
using Complex = std::complex<double>;

// Source sums traverse sites within a wave, while each probe traverses all waves.
// Reuse the same separable phase tables for both orders without a sites-by-waves matrix.
struct PhaseTable
{
  std::vector<Complex> x, y, z, xy;
  std::size_t count{};
  int3 row{};

  void prepare(const ForceField& ff, const SimulationBox& box, std::size_t size, auto position)
  {
    count = size;
    row.x = -1;
    const auto k = ff.numberOfWaveVectors;
    Interactions::Ewald::buildEikTables(x, y, z, xy, count, static_cast<std::size_t>(k.x),
                                        static_cast<std::size_t>(k.y), static_cast<std::size_t>(k.z),
                                        box.inverseCell, position);
  }

  void beginWave(int3 index)
  {
    if (row.x != index.x || row.y != index.y)
      Interactions::Ewald::fillEikXYRow(xy, x, y, count, index.x, index.y);
    row = index;
  }

  Complex phase(std::size_t i) const { return Interactions::Ewald::eikPhase(z, xy, count, i, row.z); }
};

// Differentiate the source amplitude in the inverse-deformed frame. This includes the
// phase of a moving midpoint and the change of its normalized, signed moment.
struct SourceAmplitude
{
  DH::FourierDerivative dipole;
  Complex charge;
  SourceAmplitude(double3 k, const DH::Site& d, Complex phase)
      : dipole{k, phase, double3::dot(k, d.mu)},
        charge(d.charge * dipole.phase)
  {
  }

  Complex first(const DH::Direction& x) const
  {
    return Complex(0, 1) * (dipole.first(x) + double3::dot(dipole.k, x.center) * charge);
  }

  Complex second(const DH::Direction& x, const DH::Direction& y, const DH::Second& xy) const
  {
    const auto k = dipole.k;
    return dipole.second(x, y, xy) +
           Complex(-double3::dot(k, x.center) * double3::dot(k, y.center), double3::dot(k, xy.center)) * charge;
  }
};

struct SourceResponse
{
  Complex sum{};
  std::span<Complex> first, second;
};

// The wave already contains framework charges. Add guest charges and all signed dipoles.
SourceResponse sourceResponse(const PolarizationWave& wave, std::span<const DH::Site> sources,
                              std::size_t n, std::size_t nb, std::span<Complex> storage, PhaseTable& phases)
{
  phases.beginWave(wave.index);
  SourceResponse result{{wave.structureReal, wave.structureImaginary}, storage.first(nb), storage.subspan(nb)};
  for (std::size_t site = 0; site < sources.size(); ++site)
  {
    const auto& d = sources[site];
    if (d.framework && !d.dipole && d.offset.length_squared() == 0.0) continue;
    const SourceAmplitude amplitude(wave.k, d, phases.phase(site));
    if (!d.framework) result.sum += amplitude.charge;
    result.sum += Complex(0, amplitude.dipole.t) * amplitude.dipole.phase;
    const auto count = d.first.size();
    for (std::size_t i = count - nb; i < count; ++i)
    {
      const auto& x = d.first[i];
      result.first[x.index - n] += amplitude.first(x);
      if (result.second.empty()) continue;
      for (std::size_t j = count - nb; j < count; ++j)
      {
        const auto& y = d.first[j];
        result.second[(x.index - n) * nb + y.index - n] += amplitude.second(x, y, d.second[i * count + j]);
      }
    }
  }
  return result;
}

// For pressure we only need -mu.dE. Reduce the probes before differentiating the
// wave weight and the source sum. The two terms in probeDerivative account for
// the field direction k and the phase of a probe displaced from its molecular COM.
struct StrainResponse
{
  Complex induced{};
  double3 probeDerivative{};

  void gather(double3 k, Complex phase, Complex source, double3 mu, double3 offset)
  {
    const auto z = phase * std::conj(source);
    const double projection = double3::dot(mu, k);
    induced += projection * phase;
    probeDerivative += z.imag() * mu + (projection * z.real()) * offset;
  }

  void contract(const PolarizationWave& wave, Complex source, double alpha,
                std::span<const double3x3> bases, std::span<double> gradient) const
  {
    const auto k = wave.k;
    const double phi = 0.25 / (alpha * alpha) + 1.0 / k.length_squared();
    const double value = std::imag(induced * std::conj(source));
    for (std::size_t i = 0; i < bases.size(); ++i)
    {
      // Reciprocal vectors transform with the inverse transpose of the deformation.
      const auto bk = bases[i].transpose() * k;
      const double weightDerivative = -bases[i].trace() + 2.0 * phi * double3::dot(k, bk);
      gradient[i] += wave.weight * (double3::dot(probeDerivative, bk) - weightDerivative * value);
    }
  }
};

// Differentiate the source part of -weight Im(induced conj(S)) with respect to
// each center and moment. Project onto the strain bases once per site after the
// wave sum, so pressure needs no per-wave or per-site strain derivative tables.
void contractSourceStrain(std::span<const PolarizationWave> waves, std::span<const StrainResponse> strain,
                          std::span<const DH::Site> sites, PhaseTable& table,
                          std::span<const double3x3> bases, std::span<double> gradient)
{
  struct Derivative
  {
    double3 center{}, moment{};
  };
  std::vector<Derivative> derivatives(sites.size());
  for (std::size_t w = 0; w < waves.size(); ++w)
  {
    table.beginWave(waves[w].index);
    const auto k = waves[w].k;
    const auto factor = waves[w].weight * strain[w].induced;
    for (std::size_t i = 0; i < sites.size(); ++i)
    {
      const auto z = factor * std::conj(table.phase(i));
      const auto& site = sites[i];
      derivatives[i].center += (site.charge * z.real() + double3::dot(k, site.mu) * z.imag()) * k;
      if (site.dipole) derivatives[i].moment += z.real() * k;
    }
  }
  for (std::size_t i = 0; i < sites.size(); ++i)
  {
    const auto& site = sites[i];
    const auto& [center, moment] = derivatives[i];
    // In the inverse-deformed frame the COM follows the cell, leaving only
    // the internal offset and the response of the normalized bond direction.
    for (std::size_t j = 0; j < bases.size(); ++j)
    {
      gradient[j] -= double3::dot(center, bases[j] * site.offset);
      if (site.dipole)
        gradient[j] += double3::dot(moment, site.project(bases[j] * site.affineArm) - bases[j] * site.mu);
    }
  }
}

// A framework source on a rotor translates with its center under strain.
void forEachFrameworkRigidOffset(const System& system, auto setOffset)
{
  const auto atoms = system.spanOfFrameworkAtoms();
  for (const auto& group : system.framework->groups)
  {
    if (!group.isRigidBody() || group.atoms.empty()) continue;
    double3 center{};
    for (std::size_t j = 0; j < group.atoms.size(); ++j)
      center += (group.mass > 0 ? group.atomMasses[j] : 1.0) * atoms[group.atoms[j]].position;
    center = center / (group.mass > 0 ? group.mass : static_cast<double>(group.atoms.size()));
    for (auto i : group.atoms) setOffset(i, atoms[i].position - center);
  }
}

// Each column is a derivative of the field at one polarizable atom. Keep
// individual images until forming the outer product, including source-source
// couplings whose lattice vector is the difference of the two source images.
void permanentFieldDerivatives(const System& system, std::span<const std::uint8_t> movable,
                                   std::span<const double3x3> bases, std::span<const double3> offsets, bool hessian,
                                   Interactions::PolarizationDerivatives& result, bool splitMobilePhonons)
{
  const auto& ff = system.forceField;
  const auto& box = system.simulationBox;
  const auto atoms = system.spanOfMoleculeAtoms();
  const auto framework = system.spanOfFrameworkAtoms();
  const auto nf = framework.size(), n = 3 * (nf + atoms.size()), nb = bases.size();
  const bool strainOnly = !hessian && !splitMobilePhonons;
  CellMinimizationLayout cell;
  if (!strainOnly) cell.bases.assign(bases.begin(), bases.end());
  auto metadata = DH::cartesianMetadata(system.moleculeData, atoms.size());
  for (std::size_t i = 0; i < atoms.size(); ++i)
  {
    if (nb) metadata[i].internalOffset = offsets[i];
    if (hessian && movable[nf + i])
      metadata[i].positionBase = 3 * (nf + i);
    else
      metadata[i].positionBase.reset();
  }
  std::vector<DH::EwaldSite> hostMetadata(nf);
  if (system.framework && system.framework->hasMobileAtoms())
  {
    for (std::size_t i = system.framework->numberOfFixedAtoms(); i < nf; ++i)
      if (hessian && movable[i]) hostMetadata[i].positionBase = 3 * i;
    if (nb)
      forEachFrameworkRigidOffset(system, [&](std::size_t i, double3 offset) { hostMetadata[i].internalOffset = offset; });
  }
  std::vector<BD::Site> bonds;
  const bool inter = !ff.omitInterInteractions && !ff.omitInterPolarization;
  if (inter) BD::append(bonds, system.components, atoms);
  auto sources = DH::buildSites(bonds, false, atoms, metadata, cell, n, true, false, hessian);
  sources.reserve(sources.size() + (inter ? atoms.size() : 0) + nf +
                  (system.framework ? system.framework->bondDipoles.size() + system.framework->mobileBondDipoles.size() : 0));
  const auto charges = [&](std::span<const Atom> group, bool host)
  {
    for (std::size_t i = 0; i < group.size(); ++i)
    {
      const double q = group[i].charge * group[i].scalingCoulomb;
      if (q == 0) continue;
      auto& s = sources.emplace_back();
      s.a = i;
      s.framework = host;
      s.fixed = host && system.framework->isFixedAtom(i);
      s.r = group[i].position;
      s.charge = q;
      s.build(cell, n, host ? hostMetadata : metadata, {}, true, hessian);
    }
  };
  if (inter) charges(atoms, false);
  const auto guestCount = sources.size();
  if (auto* f = system.frameworkWithBondDipoles())
  {
    sources.append_range(DH::buildSites(f->bondDipoles, true, {}, {}, cell, n, true, false, hessian));
    const auto live = BD::mobileSites(*f, box, framework);
    sources.append_range(DH::buildSites(live, false, framework, hostMetadata, cell, n, true, true, hessian));
  }
  charges(framework, true);
  auto waves =
      framework.empty() && !ff.useEwaldGuestPolarization ? std::vector<PolarizationWave>{}
                                                        : polarizationWaves(ff, box, framework);
  std::vector<DH::Site> reciprocal;
  for (const auto& source : std::span(sources).subspan(ff.useEwaldGuestPolarization ? 0uz : guestCount))
  {
    if (source.framework && !source.dipole && source.first.size() == cell.size() && source.offset.length_squared() == 0.0) continue;
    reciprocal.push_back(source);
    if (cell.size()) reciprocal.back().reciprocalFrame(cell, n);
  }
  std::vector<SourceResponse> responses;
  responses.reserve(waves.size());
  // One backing store for all wave derivatives, including the optional strain Hessian.
  const auto stride = cell.size() + (hessian ? nb * nb : 0);
  std::vector<Complex> storage(waves.size() * stride);
  PhaseTable table;
  if (!waves.empty()) table.prepare(ff, box, reciprocal.size(), [&](std::size_t i) { return reciprocal[i].r; });
  for (std::size_t w = 0; w < waves.size(); ++w)
    responses.push_back(sourceResponse(waves[w], reciprocal, n, cell.size(),
                                       std::span(storage).subspan(w * stride, stride), table));
  if (!strainOnly) std::erase_if(reciprocal, [nb](const auto& site) { return site.first.size() == nb; });
  const auto add = [&](std::size_t x, std::size_t y, int3 image, double h)
  {
    if (x < n && y < n)
    {
      const std::array<std::size_t, 2> key{x / 3, y / 3};
      const auto entry = 3 * (x % 3) + y % 3;
      result.hessianBlocks[key][entry] += h;
      result.imageHessianBlocks[image][key][entry] += h;
    }
    else if (x < n)
      result.positionStrain[(x / 3) * nb + y - n][x % 3] += h;
    else if (y >= n)
      result.strainStrain[(x - n) * nb + y - n] += h;
  };
  const auto endpointImage = [&](const DH::Site& site, std::size_t dof)
  {
    if (!site.framework || !site.dipole || dof >= n || dof / 3 != site.b) return int3{};
    const auto f = box.inverseCell * site.imageShift;
    return int3(int(std::round(f.x)), int(std::round(f.y)), int(std::round(f.z)));
  };
  struct Pair
  {
    const DH::Site* source;
    double3 r;
    std::array<double, 5> factors;
  };
  std::vector<Pair> pairs;
  PhaseTable probe;
  std::vector<Complex> phases(waves.size());
  std::vector<StrainResponse> strain(strainOnly && nb ? waves.size() : 0);
  std::map<std::pair<std::size_t, int3>, double3> columns;
  const auto gatherPermanent = [&](std::size_t a, const DH::Site& point, bool collectPairs, bool collectField)
  {
    double3 field{};
    pairs.clear();
    columns.clear();
    for (const auto& s : sources)
    {
      const bool same = !s.framework && s.molecule == point.molecule;
      if (same && (!ff.useEwaldGuestPolarization || (!s.dipole && s.a == a))) continue;
      const double3 r = same ? point.r - s.r : box.applyPeriodicBoundaryConditions(point.r - s.r);
      if (!same && r.length_squared() >= ff.cutOffCoulomb * ff.cutOffCoulomb) continue;
      const auto group = s.framework ? framework : atoms;
      const auto f = !same && ff.dampPermanentField()
          ? Interactions::Polarization::permanentRadial(ff, r.length_squared(), atoms[a], group[s.a],
                                                       group[s.dipole ? s.b : s.a])
          : DH::radial(ff.EwaldAlpha, r.length_squared(), same);
      if (collectField) field -= s.dipole ? BD::chargeGradient(f[1], f[2], 1.0, s.mu, r) : s.charge * f[1] * r;
      if (collectPairs && (!strainOnly || nb)) pairs.push_back({&s, r, f});
    }
    if (!waves.empty()) probe.prepare(ff, box, 1, [&](std::size_t) { return point.r; });
    for (std::size_t w = 0; w < waves.size(); ++w)
    {
      const auto& wave = waves[w];
      probe.beginWave(wave.index);
      phases[w] = probe.phase(0);
      if (collectField) field += wave.weight * std::imag(phases[w] * std::conj(responses[w].sum)) * wave.k;
    }
    return field;
  };
  std::span<const double3> moments;
  if (ff.mutualPolarization())
  {
    if (!strainOnly) throw std::runtime_error("Mutual polarization Hessians and phonons are not supported");
    std::vector<double3> field(atoms.size());
    for (std::size_t a = 0; a < atoms.size(); ++a)
    {
      if (Interactions::scaledPolarizability(ff, atoms[a]) == 0.0) continue;
      DH::Site point;
      point.a = a;
      point.r = atoms[a].position;
      point.build(cell, n, metadata, {}, true, false);
      field[a] = gatherPermanent(a, point, false, true);
    }
    const auto solution = Interactions::Polarization::solve(ff, box, atoms, field, system.components, {}, bases, offsets,
                                                             result.cellGradient);
    result.energy = solution.energy;
    moments = solution.moments;
  }
  for (std::size_t a = 0; a < atoms.size(); ++a)
  {
    const auto& atom = atoms[a];
    const double alpha = Interactions::scaledPolarizability(ff, atom);
    if (alpha == 0.0) continue;
    DH::Site point;
    point.a = a;
    point.r = atom.position;
    point.build(cell, n, metadata, {}, true, hessian);
    const auto field = gatherPermanent(a, point, true, moments.empty());
    point.mu = moments.empty() ? alpha * field : moments[a];
    if (moments.empty()) result.energy -= 0.5 * double3::dot(point.mu, field);
    for (const auto& [source, r, factors] : pairs)
    {
      const auto& s = *source;
      if (strainOnly)
      {
        // The probe moment is held fixed in -mu.dE. Differentiate the imaged
        // COM separation and the signed source moment, including rigid offsets.
        const auto arm = r - offsets[a] + s.offset;
        const auto g = s.dipole ? BD::pairGradient(factors[1], factors[2], factors[3],
                                                   BD::Site{point.r, point.mu, a, a}, BD::Site{s.r, s.mu, s.a, s.b},
                                                   r, {}, {})
                                : -BD::chargeGradient(factors[1], factors[2], s.charge, point.mu, r);
        const auto torque = s.project(BD::chargeGradient(factors[1], factors[2], 1.0, point.mu, r));
        for (std::size_t i = 0; i < nb; ++i)
        {
          result.cellGradient[i] += double3::dot(g, bases[i] * arm);
          if (s.dipole) result.cellGradient[i] += double3::dot(torque, bases[i] * s.affineArm);
        }
        continue;
      }
      const auto u = DH::pairEnergy(point, s, r, factors);
      const auto shift = r - (point.r - s.r);
      const auto fractional = box.inverseCell * (-shift);
      const int3 image(int(std::round(fractional.x)), int(std::round(fractional.y)), int(std::round(fractional.z)));
      if (hessian)
        DH::projectPair(cell, n, point, s, u, r,
                        [&](auto x, auto y, bool rowRight, bool colRight, double value)
                        {
                          const auto left = rowRight ? image + endpointImage(s, x) : int3{};
                          const auto right = colRight ? image + endpointImage(s, y) : int3{};
                          add(x, y, right - left, value);
                        });
      const auto gather = [&](const DH::Site& site, bool left)
      {
        for (const auto& x : site.first)
        {
          if (!hessian && x.index < n) continue;
          auto dr = left ? x.center : -x.center;
          if (left && x.index >= n) dr += bases[x.index - n] * shift;
          const auto shiftImage = left || x.index >= n ? int3{} : image + endpointImage(site, x.index);
          auto& column = columns[{x.index, shiftImage}];
          for (std::size_t k = 0; k < 3; ++k)
            for (std::size_t l = 0; l < 3; ++l) column[k] -= u.h[k + 3][l] * dr[l] + u.h[k + 3][l + 6] * x.moment[l];
        }
      };
      gather(point, true);
      gather(s, false);
    }
    if (strainOnly)
    {
      for (std::size_t w = 0; w < strain.size(); ++w)
        strain[w].gather(waves[w].k, phases[w], responses[w].sum, point.mu, offsets[a]);
      continue;
    }
    for (std::size_t w = 0; w < waves.size(); ++w)
    {
      const auto& wave = waves[w];
      const auto& response = responses[w];
      const auto k = wave.k;
      const double weight = wave.weight;
      const auto phase = phases[w];
      const auto z = phase * std::conj(response.sum);
      if (hessian && movable[nf + a])
        for (std::size_t x = 0; x < 3; ++x)
        {
          columns[{3 * (nf + a) + x, {}}] += weight * z.real() * k[x] * k;
          for (std::size_t y = 0; y < 3; ++y)
            add(3 * (nf + a) + x, 3 * (nf + a) + y, {}, weight * z.imag() * double3::dot(point.mu, k) * k[x] * k[y]);
        }
      // Source columns also enter the outer product with every real-space field derivative.
      // Contract the local second derivatives here, without storing a dense per-wave Hessian.
      for (const auto& source : reciprocal)
      {
        const SourceAmplitude amplitude(k, source, std::polar(1.0, double3::dot(k, source.r)));
        const auto count = source.first.size();
        for (std::size_t i = 0; i < count - nb; ++i)
        {
          const auto& x = source.first[i];
          const auto zx = phase * std::conj(amplitude.first(x));
          if (!splitMobilePhonons) columns[{x.index, {}}] += weight * zx.imag() * k;
          if (!splitMobilePhonons && movable[nf + a])
            for (std::size_t axis = 0; axis < 3; ++axis)
            {
              const auto y = 3 * (nf + a) + axis;
              const double h = -weight * zx.real() * k[axis] * double3::dot(point.mu, k);
              add(x.index, y, {}, h);
              add(y, x.index, {}, h);
            }
          for (std::size_t j = 0; j < count; ++j)
          {
            const auto& y = source.first[j];
            auto zxy = phase * std::conj(amplitude.second(x, y, source.second[i * count + j]));
            double3 ky{};
            if (y.index >= n)
            {
              // (the wave vector goes with the inverse transpose of the deformation: see the note at the strain
              // derivatives below)
              const auto& basis = bases[y.index - n];
              ky = -(basis.transpose() * k);
              const double phi = 0.25 / (ff.EwaldAlpha * ff.EwaldAlpha) + 1.0 / k.length_squared();
              zxy += Complex(-basis.trace() - 2 * phi * double3::dot(k, ky), double3::dot(ky, offsets[a])) * zx;
            }
            const auto relative = endpointImage(source, y.index) - endpointImage(source, x.index);
            add(x.index, y.index, relative, -weight * double3::dot(point.mu, zxy.imag() * k + zx.imag() * ky));
          }
        }
      }
      if (!nb) continue;
      const double kk = k.length_squared();
      const double phi = 0.25 / (ff.EwaldAlpha * ff.EwaldAlpha) + 1.0 / kk;
      const Complex I{0, 1};
      const auto sigma = offsets[a];
      // The wave vector goes with the inverse transpose of the deformation, k -> F^-T k: its derivatives to the
      // strain are -B^T k and C^T k, as 'StrainResponse::contract' takes them. They were -B k and C k here, the
      // same for the symmetric generators of a cell minimization, which are the only ones that reach these
      // branches (the one-sided generators of the molecular pressure take the branch of the strain alone); for a
      // generator that is not symmetric the phase k . sigma and the direction of the field would have been those
      // of the transposed strain. (k . B k, in the weights, is the same either way.)
      for (std::size_t i = 0; i < nb; ++i)
      {
        const auto ki = -(bases[i].transpose() * k);
        const double pi = double3::dot(ki, sigma);
        const auto si = phase * std::conj(response.first[i]);
        const auto zi = si + I * pi * z;
        const double bi = -bases[i].trace() - 2 * phi * double3::dot(k, ki);
        const auto ti = zi + bi * z;
        columns[{n + i, {}}] += weight * (ti.imag() * k + z.imag() * ki);
        if (!hessian) continue;
        if (movable[nf + a])
          for (std::size_t x = 0; x < 3; ++x)
            add(3 * (nf + a) + x, n + i, {},
                -weight * double3::dot(point.mu, ti.real() * k[x] * k + z.real() * (ki[x] * k + k[x] * ki)));
        for (std::size_t j = 0; j < nb; ++j)
        {
          const auto kj = -(bases[j].transpose() * k);
          const auto kij = cellStrainSecondDerivative(cell, i, j).transpose() * k;
          const double pj = double3::dot(kj, sigma);
          const auto sj = phase * std::conj(response.first[j]);
          const auto zj = sj + I * pj * z;
          const auto zij = phase * std::conj(response.second[i * nb + j]) + I * (pi * sj + pj * si) +
                           (I * double3::dot(kij, sigma) - pi * pj) * z;
          const double bj = -bases[j].trace() - 2 * phi * double3::dot(k, kj);
          // The derivative of b_i to the strain j is that of -2 phi k . k_i: next to the derivative of phi it is
          // -2 phi (k_i . k_j + k . k_ij). It was -4 phi k . k_ij, which is the same number for symmetric
          // generators only (k^T B_i B_j k either way); for a rotation, k_i . k_j = -k . k_ij and the term is
          // nought, where it was counted twice.
          const double bij = bi * bj + 4 * double3::dot(k, ki) * double3::dot(k, kj) / (kk * kk) -
                             2 * phi * (double3::dot(ki, kj) + double3::dot(k, kij));
          const auto tij = zij + bi * zj + bj * zi + bij * z;
          const auto d2 = tij.imag() * k + ti.imag() * kj + (zj + bj * z).imag() * ki + z.imag() * kij;
          add(n + i, n + j, {}, -weight * double3::dot(point.mu, d2));
        }
      }
    }
    if (splitMobilePhonons)
    {
      result.probes.push_back({nf + a, alpha, point.mu, std::move(columns)});
      continue;
    }
    for (const auto& [x, dx] : columns)
    {
      const double g = -double3::dot(point.mu, dx);
      if (x.first < n)
        result.gradient[x.first / 3][x.first % 3] += g;
      else
        result.cellGradient[x.first - n] += g;
      if (hessian)
        for (const auto& [y, dy] : columns) add(x.first, y.first, y.second - x.second, -alpha * double3::dot(dx, dy));
    }
  }
  for (std::size_t w = 0; w < strain.size(); ++w)
    strain[w].contract(waves[w], responses[w].sum, ff.EwaldAlpha, bases, result.cellGradient);
  if (!strain.empty()) contractSourceStrain(waves, strain, reciprocal, table, bases, result.cellGradient);
}
}  // namespace

Interactions::PolarizationDerivatives Interactions::computePolarizationDerivatives(
    const System& system, std::span<const std::uint8_t> movable, std::span<const double3x3> strainBases,
    bool computeHessian, bool molecularCenterOfMassStrain, bool splitMobilePhonons)
{
  const ForceField& forceField = system.forceField;
  const SimulationBox& box = system.simulationBox;
  const std::span<const Atom> frameworkAtoms = system.spanOfFrameworkAtoms();
  const std::span<const Atom> moleculeAtoms = system.spanOfMoleculeAtoms();

  const std::size_t numberOfFrameworkAtoms = frameworkAtoms.size();
  const std::size_t numberOfMoleculeAtoms = moleculeAtoms.size();
  const std::size_t numberOfAtoms = numberOfFrameworkAtoms + numberOfMoleculeAtoms;

  const std::size_t numberOfStrainBases = strainBases.size();
  const bool computeStrain = numberOfStrainBases > 0;
  const bool wantHessian = computeHessian;
  const bool wantGradient = computeHessian;
  const bool wantStrainSecond = computeStrain && computeHessian;

  PolarizationDerivatives result;
  result.numberOfFrameworkAtoms = numberOfFrameworkAtoms;
  result.numberOfMoleculeAtoms = numberOfMoleculeAtoms;
  result.gradient.assign(numberOfAtoms, double3(0.0, 0.0, 0.0));
  result.numberOfStrainBases = numberOfStrainBases;
  if (computeStrain)
  {
    result.cellGradient.assign(numberOfStrainBases, 0.0);
    if (wantStrainSecond)
    {
      result.positionStrain.assign(numberOfAtoms * numberOfStrainBases, double3(0.0, 0.0, 0.0));
      result.strainStrain.assign(numberOfStrainBases * numberOfStrainBases, 0.0);
    }
  }

  if (movable.size() != numberOfAtoms)
  {
    throw std::runtime_error("computePolarizationDerivatives: movable mask size does not match the number of atoms");
  }
  if (!forceField.computePolarization || !forceField.useCharge || numberOfMoleculeAtoms == 0) return result;

  // Under cell strain, molecule atoms deform via their center of mass (y_i = F COM + sigma_i, with the
  // body offset sigma_i strain-independent). Precompute sigma_i so the affine separation-arm can be
  // corrected from the atom-atom vector to the COM-COM vector, and so the reciprocal structure-factor
  // phase (which is only invariant for the COM part) carries the extra body-offset terms.
  // Minimization uses stored rigid-molecule COMs; molecular-pressure sampling recomputes a mass-weighted
  // COM from current atom positions for every molecule (matching the COM-scaling volume move).
  std::vector<double3> moleculeAtomOffset;
  if (computeStrain)
  {
    moleculeAtomOffset.assign(numberOfMoleculeAtoms, double3(0.0, 0.0, 0.0));
    for (const Molecule& molecule : system.moleculeData)
    {
      if (molecularCenterOfMassStrain)
      {
        double totalMass = 0.0;
        double3 com(0.0, 0.0, 0.0);
        for (std::size_t localAtom = 0; localAtom < molecule.numberOfAtoms; ++localAtom)
        {
          const std::size_t index = molecule.atomIndex + localAtom;
          const double mass = forceField.pseudoAtoms[static_cast<std::size_t>(moleculeAtoms[index].type)].mass;
          com += mass * moleculeAtoms[index].position;
          totalMass += mass;
        }
        if (totalMass > 0.0)
        {
          com = com / totalMass;
        }
        else if (molecule.numberOfAtoms > 0)
        {
          // Volume moves translate a massless molecule by its geometric center.
          com = double3{};
          for (const Atom& atom : moleculeAtoms.subspan(molecule.atomIndex, molecule.numberOfAtoms))
            com += atom.position;
          com = com / static_cast<double>(molecule.numberOfAtoms);
        }
        for (std::size_t localAtom = 0; localAtom < molecule.numberOfAtoms; ++localAtom)
        {
          const std::size_t index = molecule.atomIndex + localAtom;
          moleculeAtomOffset[index] = moleculeAtoms[index].position - com;
        }
      }
      else if (const Component& component = system.components[molecule.componentId]; component.rigid)
      {
        for (std::size_t localAtom = 0; localAtom < molecule.numberOfAtoms; ++localAtom)
        {
          const std::size_t index = molecule.atomIndex + localAtom;
          moleculeAtomOffset[index] = moleculeAtoms[index].position - molecule.centerOfMassPosition;
        }
      }
      else if (component.isSemiFlexible())
      {
        // the atoms of a rigid group of a semi-flexible molecule move with the group's center of mass
        // (matching Minimization::RigidDerivativeCache)
        for (const auto& group : component.fragmentGraph.fragments)
        {
          if (!group.isRigidBody()) continue;
          double3 centerOfMass{};
          for (const std::size_t localAtom : group.atoms)
          {
            centerOfMass +=
                component.definedAtoms[localAtom].second * moleculeAtoms[molecule.atomIndex + localAtom].position;
          }
          if (group.mass > 0.0)
          {
            centerOfMass = centerOfMass / group.mass;
          }
          else if (!group.atoms.empty())
          {
            // (a massless group at its geometric centre, as Minimization::RigidDerivativeCache)
            centerOfMass = double3{};
            for (const std::size_t localAtom : group.atoms)
            {
              centerOfMass += moleculeAtoms[molecule.atomIndex + localAtom].position;
            }
            centerOfMass = centerOfMass / static_cast<double>(group.atoms.size());
          }
          for (const std::size_t localAtom : group.atoms)
          {
            const std::size_t index = molecule.atomIndex + localAtom;
            moleculeAtomOffset[index] = moleculeAtoms[index].position - centerOfMass;
          }
        }
      }
    }
  }

  if (system.hasBondDipoles() || system.usesLivePolarization())
  {
    permanentFieldDerivatives(system, movable, strainBases, moleculeAtomOffset, computeHessian, result,
                                  splitMobilePhonons);
    return result;
  }

  std::vector<double3> frameworkAtomOffset;
  if (computeStrain && system.framework && system.framework->numberOfRigidGroups())
  {
    frameworkAtomOffset.resize(numberOfFrameworkAtoms);
    forEachFrameworkRigidOffset(system, [&](std::size_t i, double3 offset) { frameworkAtomOffset[i] = offset; });
  }

  // Precompute the (symmetric) strain generators B_a, their traces, and the second-order log-strain
  // generators C_ab = 1/2 (B_a B_b + B_b B_a) = d^2 F / ds_a ds_b (matching cellStrainSecondDerivative).
  std::vector<double3x3> strainGenerator(strainBases.begin(), strainBases.end());
  std::vector<double> strainTrace(numberOfStrainBases, 0.0);
  std::vector<double3x3> strainSecond(numberOfStrainBases * numberOfStrainBases);
  for (std::size_t a = 0; a < numberOfStrainBases; ++a)
  {
    strainTrace[a] = strainGenerator[a].trace();
    for (std::size_t b = 0; b < numberOfStrainBases; ++b)
    {
      strainSecond[a * numberOfStrainBases + b] =
          0.5 * (strainGenerator[a] * strainGenerator[b] + strainGenerator[b] * strainGenerator[a]);
    }
  }

  const double cutOffChargeSquared = forceField.cutOffCoulomb * forceField.cutOffCoulomb;
  const bool includeInter = !forceField.omitInterInteractions && !forceField.omitInterPolarization;

  // Fixed-framework reciprocal structure factor sources (rigid framework only, matching the model's
  // computeEwaldFourierElectricField which uses the fixed framework structure factor).
  const std::span<const Atom> reciprocalHosts =
      forceField.usesEwaldFourier() ? reciprocalHostAtoms(system, frameworkAtoms) : std::span<const Atom>{};
  const bool useReciprocal = !reciprocalHosts.empty();

  const double alpha = forceField.EwaldAlpha;
  const double alphaSquared = alpha * alpha;

  // Accumulate a Cartesian block into both the minimum-image-folded Hessian (Gamma / normal modes) and
  // the image-resolved Hessian (phonon force constants). The field point sits in the home cell, so the
  // lattice vector is the source image relative to it: block(field, source) carries +R, block(source,
  // field) carries -R, and on-site / same-image blocks carry R = 0.
  auto addBlock = [&](std::size_t i, std::size_t j, const int3& latticeVector, const Mat3& contribution)
  {
    Mat3& destination = result.hessianBlocks[{i, j}];
    for (std::size_t index = 0; index < 9; ++index) destination[index] += contribution[index];

    Mat3& imageDestination = result.imageHessianBlocks[latticeVector][{i, j}];
    for (std::size_t index = 0; index < 9; ++index) imageDestination[index] += contribution[index];
  };

  const std::vector<PolarizationWave> precomputedReciprocal =
      useReciprocal ? polarizationWaves(forceField, box, reciprocalHosts)
                    : std::vector<PolarizationWave>{};

  std::vector<RealSource> sources;
  std::vector<ReciprocalTerm> reciprocalTerms;

  for (std::size_t probe = 0; probe < numberOfMoleculeAtoms; ++probe)
  {
    const std::size_t globalA = numberOfFrameworkAtoms + probe;
    const double alphaA = Interactions::scaledPolarizability(forceField, moleculeAtoms[probe]);
    if (alphaA == 0.0) continue;
    if (!movable[globalA])
    {
      throw std::runtime_error("computePolarizationDerivatives: a polarizable atom must be movable");
    }

    const double3 positionA = moleculeAtoms[probe].position;
    const std::size_t moleculeIdA = static_cast<std::size_t>(moleculeAtoms[probe].moleculeId);
    // Rigid body offset of the field point (zero for flexible molecules); used by the strain derivatives.
    const double3 sigmaA = computeStrain ? moleculeAtomOffset[probe] : double3(0.0, 0.0, 0.0);

    sources.clear();
    reciprocalTerms.clear();
    double3 field(0.0, 0.0, 0.0);
    Mat3 fieldGradientAA{};  // dE_A/dr_A (row = field component, column = displacement component)

    const auto gatherRealSource = [&](std::size_t globalIndex, const double3& sourcePosition, double sourceCharge)
    {
      const double3 rawSeparation = positionA - sourcePosition;
      double3 d = box.applyPeriodicBoundaryConditions(rawSeparation);
      const double rr = double3::dot(d, d);
      if (rr >= cutOffChargeSquared) return;
      const double r = std::sqrt(rr);
      // The third-derivative factor is only consumed by the Hessian / second-strain blocks; the
      // molecular-pressure path (computeHessian == false) needs derivative orders <= 2 only.
      double firstDerivativeFactor;
      double secondDerivativeFactor;
      double thirdDerivativeFactor;
      if (wantHessian)
      {
        const Potentials::PairDerivatives<3> factors =
            Potentials::potentialCoulomb<3>(forceField, 1.0, 1.0, r, 1.0, 1.0);
        firstDerivativeFactor = factors.firstDerivativeFactor;
        secondDerivativeFactor = factors.secondDerivativeFactor;
        thirdDerivativeFactor = factors.thirdDerivativeFactor;
      }
      else
      {
        const Potentials::PairDerivatives<2> factors =
            Potentials::potentialCoulomb<2>(forceField, 1.0, 1.0, r, 1.0, 1.0);
        firstDerivativeFactor = factors.firstDerivativeFactor;
        secondDerivativeFactor = factors.secondDerivativeFactor;
        thirdDerivativeFactor = 0.0;
      }

      // Lattice vector of the source image nearest the (home-cell) field point: R = round((raw - d) / cell).
      const double3 latticeCartesian = rawSeparation - d;
      const double3 fractional = box.inverseCell * latticeCartesian;
      const int3 latticeVector(static_cast<std::int32_t>(std::llround(fractional.x)),
                               static_cast<std::int32_t>(std::llround(fractional.y)),
                               static_cast<std::int32_t>(std::llround(fractional.z)));

      // E_A += -q_source * firstDerivativeFactor * d.
      field -= sourceCharge * firstDerivativeFactor * d;

      // T = q_source * (firstDerivativeFactor * I + secondDerivativeFactor * d (x) d) = q_source * H_phi.
      if (wantHessian || wantGradient)
      {
        Mat3 tensor = identityScaled(sourceCharge * firstDerivativeFactor);
        const Mat3 dd = outer(d, d);
        for (std::size_t index = 0; index < 9; ++index)
          tensor[index] += sourceCharge * secondDerivativeFactor * dd[index];

        // dE_A/dr_A gets -T from every source.
        for (std::size_t index = 0; index < 9; ++index) fieldGradientAA[index] -= tensor[index];
      }

      double3 sourceOffset{};
      if (computeStrain && globalIndex >= numberOfFrameworkAtoms)
        sourceOffset = moleculeAtomOffset[globalIndex - numberOfFrameworkAtoms];
      else if (!frameworkAtomOffset.empty())
        sourceOffset = frameworkAtomOffset[globalIndex];

      sources.push_back(RealSource{.globalIndex = globalIndex,
                                   .d = d,
                                   .latticeVector = latticeVector,
                                   .offset = sourceOffset,
                                   .charge = sourceCharge,
                                   .firstDerivativeFactor = firstDerivativeFactor,
                                   .secondDerivativeFactor = secondDerivativeFactor,
                                   .thirdDerivativeFactor = thirdDerivativeFactor});
    };

    if (includeInter)
    {
      for (std::size_t b = 0; b < numberOfMoleculeAtoms; ++b)
      {
        if (b == probe) continue;
        if (static_cast<std::size_t>(moleculeAtoms[b].moleculeId) == moleculeIdA) continue;
        gatherRealSource(numberOfFrameworkAtoms + b, moleculeAtoms[b].position,
                         moleculeAtoms[b].scalingCoulomb * moleculeAtoms[b].charge);
      }
    }
    for (std::size_t f = 0; f < numberOfFrameworkAtoms; ++f)
    {
      gatherRealSource(f, frameworkAtoms[f].position, frameworkAtoms[f].scalingCoulomb * frameworkAtoms[f].charge);
    }

    if (useReciprocal)
    {
      for (const PolarizationWave& entry : precomputedReciprocal)
      {
        const double argumentA = double3::dot(entry.k, positionA);
        const double cosA = std::cos(argumentA);
        const double sinA = std::sin(argumentA);
        const double fValue = sinA * entry.structureReal - cosA * entry.structureImaginary;
        const double hValue = cosA * entry.structureReal + sinA * entry.structureImaginary;

        field += entry.weight * fValue * entry.k;
        if (wantHessian || wantGradient)
        {
          const Mat3 kk = outer(entry.k, entry.k);
          for (std::size_t index = 0; index < 9; ++index) fieldGradientAA[index] += entry.weight * hValue * kk[index];
        }

        reciprocalTerms.push_back(ReciprocalTerm{.k = entry.k, .weight = entry.weight, .f = fValue, .hValue = hValue});
      }
    }

    result.energy -= 0.5 * alphaA * double3::dot(field, field);

    if (wantHessian || wantGradient)
    {
      // Term A on-site: -alpha_A (dE_A/dr_A)^T (dE_A/dr_A). fieldGradientAA is symmetric.
      Mat3 blockAA{};
      {
        const Mat3 product = matmul(fieldGradientAA, fieldGradientAA);
        for (std::size_t index = 0; index < 9; ++index) blockAA[index] += -alphaA * product[index];
      }

      // Reciprocal Term B (on-site): +alpha_A sum_k weight f (E.k) (k (x) k).
      for (const ReciprocalTerm& term : reciprocalTerms)
      {
        const double eDotK = double3::dot(field, term.k);
        const Mat3 kk = outer(term.k, term.k);
        const double scalar = alphaA * term.weight * term.f * eDotK;
        for (std::size_t index = 0; index < 9; ++index) blockAA[index] += scalar * kk[index];
      }

      // gradient contribution for the field point itself: -alpha_A E_A^T (dE_A/dr_A).
      {
        double3 g(0.0, 0.0, 0.0);
        for (std::size_t column = 0; column < 3; ++column)
        {
          const double value = field.x * fieldGradientAA[0 * 3 + column] + field.y * fieldGradientAA[1 * 3 + column] +
                               field.z * fieldGradientAA[2 * 3 + column];
          (&g.x)[column] = -alphaA * value;
        }
        result.gradient[globalA] += g;
      }

      // Per-source contributions (Term B on-site over all sources; cross/off-diagonal only for movable sources).
      const double3 fieldVector = field;
      for (const RealSource& source : sources)
      {
        // T = q (f1 I + f2 d(x)d); D_A(source) = +T.
        Mat3 tensor = identityScaled(source.charge * source.firstDerivativeFactor);
        const Mat3 dd = outer(source.d, source.d);
        for (std::size_t index = 0; index < 9; ++index)
          tensor[index] += source.charge * source.secondDerivativeFactor * dd[index];

        // W(a,b) = -q [ f2 (E_a d_b + E_b d_a + delta_ab (E.d)) + f3 (E.d) d_a d_b ]  (field-Hessian contracted E).
        const double eDotD = double3::dot(fieldVector, source.d);
        const std::array<double, 3> e = {fieldVector.x, fieldVector.y, fieldVector.z};
        const std::array<double, 3> d = {source.d.x, source.d.y, source.d.z};
        Mat3 w{};
        for (std::size_t i = 0; i < 3; ++i)
          for (std::size_t j = 0; j < 3; ++j)
          {
            double value = source.secondDerivativeFactor * (e[i] * d[j] + e[j] * d[i] + (i == j ? eDotD : 0.0));
            value += source.thirdDerivativeFactor * eDotD * d[i] * d[j];
            w[i * 3 + j] = -source.charge * value;
          }

        // Term B on-site (all sources contribute to d^2E_A/dr_A dr_A).
        for (std::size_t index = 0; index < 9; ++index) blockAA[index] += -alphaA * w[index];

        if (!movable[source.globalIndex]) continue;

        // Term A cross: block(A,src) = -alpha_A D_AA^T T ; block(src,A) transpose.
        const Mat3 crossAsrcTermA = matmul(fieldGradientAA, tensor);
        Mat3 blockAsrc{};
        Mat3 blockSrcA{};
        for (std::size_t index = 0; index < 9; ++index)
        {
          blockAsrc[index] += -alphaA * crossAsrcTermA[index];
        }
        const Mat3 crossSrcATermA = matmul(tensor, fieldGradientAA);
        for (std::size_t index = 0; index < 9; ++index)
        {
          blockSrcA[index] += -alphaA * crossSrcATermA[index];
        }

        // Term B cross (+alpha_A W on both off-diagonal blocks) and on-site source block (-alpha_A W).
        for (std::size_t index = 0; index < 9; ++index)
        {
          blockAsrc[index] += alphaA * w[index];
          blockSrcA[index] += alphaA * w[index];
        }
        // block(field, source) sits at +R (source image), block(source, field) at -R; the source self-block
        // couples the same image to itself, so it stays in the home image R = 0.
        addBlock(globalA, source.globalIndex, source.latticeVector, blockAsrc);
        addBlock(source.globalIndex, globalA, -source.latticeVector, blockSrcA);

        Mat3 blockSrcSrcTermB{};
        for (std::size_t index = 0; index < 9; ++index) blockSrcSrcTermB[index] += -alphaA * w[index];
        addBlock(source.globalIndex, source.globalIndex, int3(0, 0, 0), blockSrcSrcTermB);

        // gradient for the source atom: -alpha_A E_A^T T.
        double3 g(0.0, 0.0, 0.0);
        for (std::size_t column = 0; column < 3; ++column)
        {
          const double value =
              fieldVector.x * tensor[0 * 3 + column] + fieldVector.y * tensor[1 * 3 + column] +
              fieldVector.z * tensor[2 * 3 + column];
          (&g.x)[column] = -alphaA * value;
        }
        result.gradient[source.globalIndex] += g;
      }

      addBlock(globalA, globalA, int3(0, 0, 0), blockAA);

      // Term A three-center: block(B,C) += -alpha_A T_AB^T T_AC over movable source pairs (including B == C).
      for (std::size_t bIndex = 0; bIndex < sources.size(); ++bIndex)
      {
        if (!movable[sources[bIndex].globalIndex]) continue;
        Mat3 tensorB = identityScaled(sources[bIndex].charge * sources[bIndex].firstDerivativeFactor);
        const Mat3 ddB = outer(sources[bIndex].d, sources[bIndex].d);
        for (std::size_t index = 0; index < 9; ++index)
          tensorB[index] += sources[bIndex].charge * sources[bIndex].secondDerivativeFactor * ddB[index];

        for (std::size_t cIndex = 0; cIndex < sources.size(); ++cIndex)
        {
          if (!movable[sources[cIndex].globalIndex]) continue;
          Mat3 tensorC = identityScaled(sources[cIndex].charge * sources[cIndex].firstDerivativeFactor);
          const Mat3 ddC = outer(sources[cIndex].d, sources[cIndex].d);
          for (std::size_t index = 0; index < 9; ++index)
            tensorC[index] += sources[cIndex].charge * sources[cIndex].secondDerivativeFactor * ddC[index];

          const Mat3 product = matmul(tensorB, tensorC);
          Mat3 contribution{};
          for (std::size_t index = 0; index < 9; ++index) contribution[index] = -alphaA * product[index];
          // Both sources are referenced to the same home-cell field point, so their relative image is
          // R_C - R_B (the field-point cell cancels); B == C then lands in the home image R = 0.
          const int3 latticeVector = sources[cIndex].latticeVector - sources[bIndex].latticeVector;
          addBlock(sources[bIndex].globalIndex, sources[cIndex].globalIndex, latticeVector, contribution);
        }
      }
    }

    if (!computeStrain) continue;

    // Cell-strain derivatives via homogeneous deformation. All derivatives follow from
    //   U_A = -1/2 alpha_A |E_A|^2,   dU/dm = -alpha_A E_A . dE_A/dm,
    //   d^2U/dm dm' = -alpha_A [ (dE_A/dm) . (dE_A/dm') + E_A . (d^2 E_A/dm dm') ],
    // where a strain mode s_a deforms the cell as F = exp(sum_a s_a B_a). Rigid-molecule atoms move via
    // their center of mass, so a separation d = r_A - r_s deforms with the COM-COM arm
    //   delta = d - sigma_A + sigma_s      (sigma = r - COM, zero for flexible/framework atoms),
    //   dd/ds_a = B_a delta,   d^2 d/ds_a ds_b = C_ab delta   with C_ab = 1/2 (B_a B_b + B_b B_a).
    // Reciprocal k -> F^{-T} k and volume -> det F as usual, but for a rigid field point the phase
    // arg_A = k.r_A is no longer strain invariant: only the COM part deforms, giving
    //   d(arg_A)/ds_a = -(B_a^T k).sigma_A,   d^2(arg_A)/ds_a ds_b = (C_ab^T k).sigma_A.
    // (The transposes were left out, here and in the code below: B_a k and C_ab k, which are the same for the
    // symmetric generators that the cell minimization passes, the only ones in use with this branch. With a
    // generator that is not symmetric they are the derivatives of F^-1 k, the wave vector of the transposed
    // strain. 'Bk' and 'Cabk' below stand for the transposed products.)
    //
    // The position-strain block below is the *pure* force change d(grad_j)/ds_a (atoms move via their COM
    // under strain). The kinematic term Sum_j grad_j . d^2 y_j/dq ds_a (nonzero only for translational
    // degrees of freedom, i.e. B_a . grad projected onto the center-of-mass / Cartesian DOF) is added by
    // the caller so that rigid-orientation DOFs, which have no such term, stay correct.

    // (de/dd)(v) = -T_s v.
    const auto firstFieldApply = [](const RealSource& s, const double3& v) -> double3
    {
      return -s.charge * (s.firstDerivativeFactor * v + s.secondDerivativeFactor * double3::dot(s.d, v) * s.d);
    };
    // (d^2 e/dd^2)(u, v).
    const auto secondFieldApply = [](const RealSource& s, const double3& u, const double3& v) -> double3
    {
      const double du = double3::dot(s.d, u);
      const double dv = double3::dot(s.d, v);
      const double uv = double3::dot(u, v);
      return -s.charge *
             (s.secondDerivativeFactor * (dv * u + du * v + uv * s.d) + s.thirdDerivativeFactor * du * dv * s.d);
    };

    // First strain derivative of the field, dE_A/ds_a, and the stress dU/ds_a.
    std::vector<double3> dFieldStrain(numberOfStrainBases, double3(0.0, 0.0, 0.0));
    for (std::size_t a = 0; a < numberOfStrainBases; ++a)
    {
      double3 accumulated(0.0, 0.0, 0.0);
      for (const RealSource& source : sources)
      {
        // dd/ds_a = B_a delta; dE contribution = (de/dd)(B_a delta).
        const double3 delta = source.d - sigmaA + source.offset;
        accumulated += firstFieldApply(source, strainGenerator[a] * delta);
      }
      for (const ReciprocalTerm& term : reciprocalTerms)
      {
        const double kSquared = double3::dot(term.k, term.k);
        const double3 Bk = strainGenerator[a].transpose() * term.k;
        const double kBk = double3::dot(term.k, Bk);
        const double beta = -strainTrace[a] + (0.25 / alphaSquared + 1.0 / kSquared) * (2.0 * kBk);
        const double phaseVel = -double3::dot(Bk, sigmaA);  // d(arg_A)/ds_a
        accumulated += term.weight * ((beta * term.f + term.hValue * phaseVel) * term.k - term.f * Bk);
      }
      dFieldStrain[a] = accumulated;
      result.cellGradient[a] += -alphaA * double3::dot(field, accumulated);
    }

    if (!wantStrainSecond) continue;

    // Strain-strain block, d^2U/ds_a ds_b.
    for (std::size_t a = 0; a < numberOfStrainBases; ++a)
    {
      for (std::size_t b = 0; b < numberOfStrainBases; ++b)
      {
        const double3x3& secondGenerator = strainSecond[a * numberOfStrainBases + b];
        double3 secondField(0.0, 0.0, 0.0);
        for (const RealSource& source : sources)
        {
          const double3 delta = source.d - sigmaA + source.offset;
          const double3 Bad = strainGenerator[a] * delta;
          const double3 Bbd = strainGenerator[b] * delta;
          // (d^2 e/dd^2)(B_a delta, B_b delta) + (de/dd)(C_ab delta).
          secondField += secondFieldApply(source, Bad, Bbd);
          secondField += firstFieldApply(source, secondGenerator * delta);
        }
        for (const ReciprocalTerm& term : reciprocalTerms)
        {
          const double kSquared = double3::dot(term.k, term.k);
          const double phi = 0.25 / alphaSquared + 1.0 / kSquared;
          const double3 Bak = strainGenerator[a].transpose() * term.k;
          const double3 Bbk = strainGenerator[b].transpose() * term.k;
          const double3 Cabk = secondGenerator.transpose() * term.k;
          const double kBak = double3::dot(term.k, Bak);
          const double kBbk = double3::dot(term.k, Bbk);
          const double kCabk = double3::dot(term.k, Cabk);
          const double betaA = -strainTrace[a] + 2.0 * phi * kBak;
          const double betaB = -strainTrace[b] + 2.0 * phi * kBbk;
          // (the derivative of beta_a to the strain b: -2 phi (B_a^T k . B_b^T k + k . C_ab^T k) next to the
          // derivative of phi. It was -4 phi k . C_ab^T k, the same for symmetric generators only.)
          const double dBetaAB =
              4.0 * kBak * kBbk / (kSquared * kSquared) - 2.0 * phi * (double3::dot(Bak, Bbk) + kCabk);
          const double weightSecond = betaA * betaB + dBetaAB;  // d^2 weight / ds_a ds_b / weight
          // Phase (rigid field point only; sigma_A = 0 otherwise). f'' = -f, so f_ab picks up -f phaseVel^2.
          const double phaseVelA = -double3::dot(Bak, sigmaA);
          const double phaseVelB = -double3::dot(Bbk, sigmaA);
          const double phaseAccAB = double3::dot(Cabk, sigmaA);
          const double fa = term.hValue * phaseVelA;
          const double fb = term.hValue * phaseVelB;
          const double fab = -term.f * phaseVelA * phaseVelB + term.hValue * phaseAccAB;
          const double3 ga = -Bak;   // dg/ds_a
          const double3 gb = -Bbk;   // dg/ds_b
          const double3 gab = Cabk;  // d^2 g/ds_a ds_b
          secondField += term.weight * (weightSecond * term.f * term.k + fab * term.k + term.f * gab +
                                        betaA * fb * term.k + betaB * fa * term.k + betaA * term.f * gb +
                                        betaB * term.f * ga + fa * gb + fb * ga);
        }
        result.strainStrain[a * numberOfStrainBases + b] +=
            -alphaA * (double3::dot(dFieldStrain[a], dFieldStrain[b]) + double3::dot(field, secondField));
      }
    }

    // Position-strain block for the field point A (pure force change): d(grad_A)/ds_a per axis c.
    for (std::size_t a = 0; a < numberOfStrainBases; ++a)
    {
      double3 positionStrainA(0.0, 0.0, 0.0);
      for (std::size_t c = 0; c < 3; ++c)
      {
        const double3 axis = unitAxis(c);
        // dE_A/dr_{A,c} is column c of dE_A/dr_A (includes the reciprocal on-site term).
        const double3 dFieldPositionA(fieldGradientAA[0 * 3 + c], fieldGradientAA[1 * 3 + c], fieldGradientAA[2 * 3 + c]);
        double3 secondField(0.0, 0.0, 0.0);
        for (const RealSource& source : sources)
        {
          // d(dE_A/dr_{A,c})/ds_a = (d^2 e/dd^2)(e_c, B_a delta)  (D_AA = -sum_s T_s).
          const double3 delta = source.d - sigmaA + source.offset;
          secondField += secondFieldApply(source, axis, strainGenerator[a] * delta);
        }
        for (const ReciprocalTerm& term : reciprocalTerms)
        {
          const double kSquared = double3::dot(term.k, term.k);
          const double3 Bak = strainGenerator[a].transpose() * term.k;
          const double kBak = double3::dot(term.k, Bak);
          const double betaA = -strainTrace[a] + (0.25 / alphaSquared + 1.0 / kSquared) * 2.0 * kBak;
          const double phaseVelA = -double3::dot(Bak, sigmaA);
          // d(D_AA^recip column c)/ds_a = weight[ (beta hValue - f phaseVel) k_c k - hValue (B_a k)_c k
          //                                       - hValue k_c (B_a k) ].
          secondField += term.weight * ((betaA * term.hValue - term.f * phaseVelA) * term.k[c] * term.k -
                                        term.hValue * Bak[c] * term.k - term.hValue * term.k[c] * Bak);
        }
        positionStrainA[c] = -alphaA * (double3::dot(dFieldPositionA, dFieldStrain[a]) + double3::dot(field, secondField));
      }
      result.positionStrain[globalA * numberOfStrainBases + a] += positionStrainA;
    }

    // Position-strain block for each movable real-space source (pure force change): d(grad_source)/ds_a.
    for (const RealSource& source : sources)
    {
      if (!movable[source.globalIndex]) continue;
      const double3 delta = source.d - sigmaA + source.offset;
      for (std::size_t a = 0; a < numberOfStrainBases; ++a)
      {
        double3 positionStrainSource(0.0, 0.0, 0.0);
        for (std::size_t c = 0; c < 3; ++c)
        {
          const double3 axis = unitAxis(c);
          // dE_A/dr_{source,c} = column c of T_s.
          const double3 dFieldPositionSource =
              source.charge * (source.firstDerivativeFactor * axis + source.secondDerivativeFactor * source.d[c] * source.d);
          // d(T_s e_c)/ds_a = -(d^2 e/dd^2)(e_c, B_a delta).
          const double3 secondField = -secondFieldApply(source, axis, strainGenerator[a] * delta);
          positionStrainSource[c] =
              -alphaA * (double3::dot(dFieldPositionSource, dFieldStrain[a]) + double3::dot(field, secondField));
        }
        result.positionStrain[source.globalIndex * numberOfStrainBases + a] += positionStrainSource;
      }
    }
  }

  return result;
}

std::pair<double, double3x3> Interactions::computePolarizationMolecularPressureStrain(
    const System& system, std::span<double3> field, std::span<std::array<double3, 9>> fieldStrain,
    std::span<const double3> centerOfMassOffset, std::span<const double> polarizability)
{
  const ForceField& forceField = system.forceField;
  const SimulationBox& box = system.simulationBox;
  const std::span<const Atom> frameworkAtoms = system.spanOfFrameworkAtoms();
  const std::span<const Atom> moleculeAtoms = system.spanOfMoleculeAtoms();
  const std::size_t numberOfMoleculeAtoms = moleculeAtoms.size();

  double energy = 0.0;
  double3x3 strainDerivative{};

  if (!forceField.computePolarization || !forceField.useCharge || numberOfMoleculeAtoms == 0)
  {
    return {energy, strainDerivative};
  }

  // Ewald reciprocal field of the rigid fixed framework (matching computeEwaldFourierElectricField and the
  // reciprocal part of computePolarizationDerivatives). The real-space contributions were already gathered
  // by the Coulomb strain loops.
  const std::span<const Atom> reciprocalHosts =
      forceField.usesEwaldFourier() ? reciprocalHostAtoms(system, frameworkAtoms) : std::span<const Atom>{};
  if (!reciprocalHosts.empty())
  {
    const double alphaSquared = forceField.EwaldAlpha * forceField.EwaldAlpha;
    const std::vector<PolarizationWave> precomputedReciprocal =
        polarizationWaves(forceField, box, reciprocalHosts);

    for (std::size_t a = 0; a < numberOfMoleculeAtoms; ++a)
    {
      if (polarizability[a] == 0.0) continue;
      const double3 positionA = moleculeAtoms[a].position;
      const double3 sigmaA = centerOfMassOffset[a];
      std::array<double3, 9>& tensor = fieldStrain[a];

      for (const PolarizationWave& entry : precomputedReciprocal)
      {
        const double argumentA = double3::dot(entry.k, positionA);
        const double cosA = std::cos(argumentA);
        const double sinA = std::sin(argumentA);
        const double fValue = sinA * entry.structureReal - cosA * entry.structureImaginary;
        const double hValue = cosA * entry.structureReal + sinA * entry.structureImaginary;

        field[a] += entry.weight * fValue * entry.k;

        // Strain response of the reciprocal field under F = exp(s B), r' = (1 + B) r: the weight carries
        // beta = -tr B + (1/(4 alpha^2) + 1/k^2) 2 k.Bk, the wave vector deforms as -B^T k (the reciprocal vectors
        // go with the inverse transpose of the cell), and the phase of a COM-scaled field point, whose arm sigma_A
        // does not deform, moves by -(B^T k).sigma_A = -k.(B sigma_A). Linearized in B this gives
        //   dE_A[i]/dF[j][m] += w [ f (2 phi k_j k_m - delta_jm) k_i - h k_i k_j sigma_m - f delta_im k_j ].
        // The last two terms were written for a wave vector that deforms as -B k, with j and m the other way
        // round (-h k_i sigma_j k_m and -f delta_ij k_m). For a symmetric B that is the same; for a rotation the
        // reciprocal field then turned against the real-space one, and the tensor that is not symmetrized (the
        // cell modes of an upper-triangular barostat) was wrong.
        const double kSquared = double3::dot(entry.k, entry.k);
        const double twoPhi = 2.0 * (0.25 / alphaSquared + 1.0 / kSquared);
        const std::array<double, 3> kComponents = {entry.k.x, entry.k.y, entry.k.z};
        for (std::size_t i = 0; i < 3; ++i)
        {
          for (std::size_t j = 0; j < 3; ++j)
          {
            double3 contribution = (fValue * twoPhi * kComponents[i] * kComponents[j]) * entry.k -
                                   (hValue * kComponents[i] * kComponents[j]) * sigmaA;
            contribution[i] -= fValue * kComponents[j];
            contribution[j] -= fValue * kComponents[i];
            tensor[3 * i + j] += entry.weight * contribution;
          }
        }
      }
    }
  }

  // Contract the completed field and its strain response:
  //   U = -1/2 sum_A alpha_A |E_A|^2,   dU/dF[j][m] = -sum_A alpha_A sum_i E_A[i] dE_A[i]/dF[j][m].
  for (std::size_t a = 0; a < numberOfMoleculeAtoms; ++a)
  {
    const double alphaA = polarizability[a];
    if (alphaA == 0.0) continue;

    const double3 electricField = field[a];
    energy -= 0.5 * alphaA * double3::dot(electricField, electricField);

    const std::array<double3, 9>& tensor = fieldStrain[a];
    const double3 row0 =
        -alphaA * (electricField.x * tensor[0] + electricField.y * tensor[3] + electricField.z * tensor[6]);
    const double3 row1 =
        -alphaA * (electricField.x * tensor[1] + electricField.y * tensor[4] + electricField.z * tensor[7]);
    const double3 row2 =
        -alphaA * (electricField.x * tensor[2] + electricField.y * tensor[5] + electricField.z * tensor[8]);

    strainDerivative.ax += row0.x;
    strainDerivative.ay += row0.y;
    strainDerivative.az += row0.z;

    strainDerivative.bx += row1.x;
    strainDerivative.by += row1.y;
    strainDerivative.bz += row1.z;

    strainDerivative.cx += row2.x;
    strainDerivative.cy += row2.y;
    strainDerivative.cz += row2.z;
  }

  return {energy, strainDerivative};
}
