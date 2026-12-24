module;

#include "bond_dipole_pair.inc"

export module interactions_bond_dipole;

import std;
import bond_dipole_definition;
import atom;
import atom_dynamics;
import component;
import double3;
import double3x3;
import forcefield;
import interactions_polarization_energy;
import framework;
import simulationbox;
import units;
import running_energy;
import energy_status;
import energy_dudlambda;
import energy_status_inter;
import potential_pair_coulomb;
import potential_coulomb_real_space;
import interactions_ewald_kvector;
import interactions_pair_kernel;
import mc_cell_list;

export namespace Interactions::BondDipoles
{
using Site = BondDipoleSite;

inline bool enabled(std::span<const Component> components)
{
  return std::ranges::any_of(components, [](const Component& c) { return !c.bondDipoles.empty(); });
}

// Only a single molecule with unchanged sources can drop the stationary terms.
// Identity switches, simultaneous replacements and lambda steps need the full difference.
inline bool partialDisplacement(std::span<const Atom> trial, std::span<const Atom> old)
{
  if (trial.empty() || trial.size() != old.size() || trial.front().moleculeId != trial.back().moleculeId)
    return false;
  bool stationary = false;
  for (std::size_t i = 0; i < trial.size(); ++i)
  {
    const auto& a = trial[i];
    const auto& b = old[i];
    if (a.moleculeId != b.moleculeId || a.componentId != b.componentId || a.type != b.type ||
        a.charge != b.charge || a.scalingCoulomb != b.scalingCoulomb || a.groupId != b.groupId)
      return false;
    stationary |= a.position == b.position;
  }
  return stationary;
}

inline Site site(std::span<const Atom> atoms, std::size_t start, const Component::BondDipole& bond)
{
  const std::size_t a = start + bond.A, b = start + bond.B;
  const double3 delta = atoms[b].position - atoms[a].position;
  const double length = delta.length();
  if (!(length > 0.0))
  {
    // An inactive fractional slot can still contain the placeholder coordinates of a flexible molecule.
    if (atoms[a].scalingCoulomb == 0.0 && !atoms[a].groupId) return {atoms[a].position, {}, a, b, 0.0, 0};
    throw std::runtime_error("Coincident BondDipoles endpoints");
  }
  return {atoms[a].position + 0.5 * delta,
          (bond.magnitude / length) * delta,
          a,
          b,
          atoms[a].scalingCoulomb,
          atoms[a].groupId};
}

// Whole molecules are stored unwrapped. Never minimum-image the bond or an intramolecular exclusion.
inline void append(std::vector<Site>& sites, std::span<const Component> components, std::span<const Atom> atoms)
{
  for (std::size_t start = 0; start < atoms.size();)
  {
    const Component& component = components[atoms[start].componentId];
    const std::size_t count = component.definedAtoms.size();
    if (count == 0 || count > atoms.size() - start) throw std::runtime_error("BondDipoles needs whole molecules");
    for (const auto& bond : component.bondDipoles) sites.push_back(site(atoms, start, bond));
    start += count;
  }
}

RASPA_DIPOLE_PAIRS(inline, double, double3, double3::dot)

// For the molecular virial only translations of the midpoint enter. The moment is held fixed
// and its orientation torque cancels against the intramolecular part of the virial.
inline void addCenterGradient(std::span<AtomDynamics> dynamics, const Site& d, double3 gradient)
{
  if (dynamics.empty()) return;
  dynamics[d.a].gradient += 0.5 * gradient;
  dynamics[d.b].gradient += 0.5 * gradient;
}

// Chain rule for mu = magnitude * bond / |bond|. Project dU/dmu perpendicular to the
// bond and apply opposite gradients at its ends. This also works for negative or zero moments.
inline double3 orientationGradient(double3 arm, double3 moment, double3 derivative)
{
  const double length = arm.length();
  if (!(length > 0.0)) throw std::runtime_error("Coincident BondDipoles endpoints");
  const auto axis = (1.0 / length) * arm;
  return (double3::dot(axis, moment) / length) * dipoleTransverse(axis, derivative, 1.0);
}

inline void addMomentGradient(std::span<const Atom> atoms, std::span<AtomDynamics> dynamics, const Site& d,
                              const double3& derivative)
{
  // A point induced moment is contracted at fixed orientation.
  if (d.a == d.b || d.scaling == 0.0) return;
  const double3 bond = atoms[d.b].position - atoms[d.a].position;
  const double3 g = orientationGradient(bond, d.moment, derivative);
  dynamics[d.a].gradient -= g;
  dynamics[d.b].gradient += g;
}

// (1/r d/dr)^3 erf(alpha r)/r. Near zero use the power series of the integral
// -16 alpha^7 / sqrt(pi) integral_0^1 t^6 exp(-x^2 t^2) dt to avoid cancellation.
inline double exclusionThird(double alpha, double rr, double second)
{
  const double aa = alpha * alpha;
  const double x2 = aa * rr;
  const double prefactor = 8.0 * aa * aa * alpha * std::numbers::inv_sqrtpi;
  if (x2 < 0.0625)
  {
    double sum = 1.0 / 7.0;
    double term = 1.0;
    for (int j = 1; j <= 8; ++j)
    {
      term *= -x2 / j;
      sum += term / (7 + 2 * j);
    }
    return -2.0 * aa * prefactor * sum;
  }
  return (prefactor * std::exp(-x2) - 5.0 * second) / rr;
}

// Gradient at the first centre and, for atomic forces, the two orientation derivatives.
inline double3 pairGradient(double f1, double f2, double f3, const Site& d, const Site& e, double3 dr,
                            std::span<const Atom> atoms, std::span<AtomDynamics> dynamics, bool fixedSecond = false)
{
  const double3 mu = d.moment, nu = e.moment;
  if (!dynamics.empty())
  {
    addMomentGradient(atoms, dynamics, d, -momentField(f1, f2, nu, dr));
    if (!fixedSecond) addMomentGradient(atoms, dynamics, e, -momentField(f1, f2, mu, dr));
  }
  return dipolePairGradient(f2, f3, mu, nu, dr);
}

// Exclude all intramolecular charge-dipole and distinct dipole-dipole pairs. These corrections
// are invariant under centre-of-mass strain, even for flexible molecules. The erf kernel has no real-space cutoff.
inline void corrections(RunningEnergy& energy, const ForceField& ff, std::span<const Component> components,
                        std::span<const Atom> atoms, std::span<const Site> sites, double sign,
                        EnergyStatus* status = nullptr, std::span<AtomDynamics> dynamics = {},
                        std::span<const std::uint8_t> moved = {}, std::span<const std::size_t> movedIndices = {})
{
  if (ff.omitInterInteractions || sites.empty()) return;
  const double alpha = ff.EwaldAlpha;
  const double factor = sign * Units::CoulombicConversionFactor;
  std::size_t first = 0;
  for (std::size_t start = 0; start < atoms.size();)
  {
    const auto id = atoms[start].componentId;
    const auto& component = components[id];
    const auto molecule = atoms.subspan(start, component.definedAtoms.size());
    const auto local = sites.subspan(first, component.bondDipoles.size());
    // All sites in a molecule share the same Coulomb coupling, so every correction is quadratic.
    const double scale = molecule.front().scalingCoulomb;
    const double gradientFactor = factor * scale * scale;
    double self = 0.0, exclusion = 0.0;
    for (std::size_t i = 0; i < local.size(); ++i)
    {
      const Site& d = local[i];
      const bool changed = moved.empty() || moved[d.a] || moved[d.b];
      if (moved.empty())
        self += sign * selfEnergy(alpha, d.moment.length_squared());
      // For a stationary dipole only moved charges contribute. A changed dipole
      // sees every charge and every stationary dipole, plus earlier changed dipoles.
      const bool sparse = !changed && !movedIndices.empty();
      const auto count = sparse ? movedIndices.size() : molecule.size();
      for (std::size_t n = 0; n < count; ++n)
      {
        const auto j = sparse ? movedIndices[n] : n;
        const Atom& atom = molecule[j];
        if (atom.charge == 0.0 || (!changed && !moved[start + j])) continue;
        const double3 dr = atom.position - d.position;
        const auto f = Potentials::ewaldExclusionFactors(alpha, 1.0, dr.length());
        exclusion -= factor * chargeDipole(f.firstDerivativeFactor, atom.charge, d.moment, dr);
        if (!dynamics.empty())
        {
          const double q = -gradientFactor * atom.charge;
          const double3 g = chargeGradient(f.firstDerivativeFactor, f.secondDerivativeFactor, q, d.moment, dr);
          dynamics[start + j].gradient += g;
          addCenterGradient(dynamics, d, -g);
          addMomentGradient(atoms, dynamics, d, -q * f.firstDerivativeFactor * dr);
        }
      }
      if (!changed) continue;
      for (std::size_t j = 0; j < (moved.empty() ? i : local.size()); ++j)
      {
        const Site& other = local[j];
        if (!moved.empty() && j >= i && (moved[other.a] || moved[other.b])) continue;
        const double3 dr = d.position - other.position;
        const auto f = Potentials::ewaldExclusionFactors(alpha, 1.0, dr.length());
        exclusion -=
            factor * dipoleDipole(f.firstDerivativeFactor, f.secondDerivativeFactor, d.moment, other.moment, dr);
        if (!dynamics.empty())
        {
          const double third = exclusionThird(alpha, dr.length_squared(), f.secondDerivativeFactor);
          const double3 g =
              pairGradient(-gradientFactor * f.firstDerivativeFactor, -gradientFactor * f.secondDerivativeFactor,
                           -gradientFactor * third, d, other, dr, atoms, dynamics);
          addCenterGradient(dynamics, d, g);
          addCenterGradient(dynamics, other, -g);
        }
      }
    }
    if (molecule.front().groupId)
      energy.dudlambdaEwald[molecule.front().groupId - 1] += 2.0 * scale * (self + exclusion);
    self *= scale * scale;
    exclusion *= scale * scale;
    energy.ewald_self += self;
    energy.ewald_exclusion += exclusion;
    if (status) status->componentEnergy(id, id).CoulombicFourier += EnergyDuDlambda(self + exclusion, 0.0);
    first += local.size();
    start += molecule.size();
  }
}

// f[n] = (1/r d/dr)^n C erfc(alpha r)/r, or -C erf(alpha r)/r for exclusions.
// Expand the latter at small r, including coincident charge and dipole centers.
inline std::array<double, 5> radial(double alpha, double rr, bool exclusion)
{
  const double c = Units::CoulombicConversionFactor;
  const double aa = alpha * alpha, x2 = aa * rr;
  double z = 2.0 * c * alpha * std::numbers::inv_sqrtpi;
  std::array<double, 5> f{};
  if (exclusion && x2 < 1.0)
  {
    double term = -z;
    for (int j = 0; j <= 18; ++j)
    {
      double value = term;
      for (int i = 0; i <= 4; ++i)
      {
        f[static_cast<std::size_t>(i)] += value / (2 * (i + j) + 1);
        value *= -2.0 * aa;
      }
      term *= -x2 / (j + 1);
    }
  }
  else
  {
    const double r = std::sqrt(rr);
    f[0] = c * (exclusion ? -std::erf(alpha * r) : std::erfc(alpha * r)) / r;
    z *= std::exp(-x2);
    for (int i = 1; i <= 4; ++i)
    {
      const auto n = static_cast<std::size_t>(i);
      f[n] = (-(2 * i - 1) * f[n - 1] - z) / rr;
      z *= -2.0 * aa;
    }
  }
  return f;
}

// Remove the smooth primary-cell field of the probe's molecule, retaining periodic images.
// All endpoints are unwrapped. The series in radial also covers probes at a bond midpoint.
// With dynamics present the field is complete and we differentiate at fixed induced moments.
inline void directPolarizationExclusions(const ForceField& ff, std::span<const Component> components,
                                         std::span<const Atom> atoms, std::span<double3> field,
                                         std::optional<double> sourceScale = {}, std::span<AtomDynamics> dynamics = {})
{
  for (std::size_t first = 0; first < atoms.size();)
  {
    const auto& component = components[atoms[first].componentId];
    const auto end = first + component.definedAtoms.size();
    const double scale = sourceScale.value_or(atoms[first].scalingCoulomb);
    if (scale != 0.0)
    {
      for (std::size_t i = first; i < end; ++i)
      {
        const auto& probe = atoms[i];
        const double3 mu = dynamics.empty() ? double3{} : scaledPolarizability(ff, probe) * field[i];
        for (std::size_t j = first; j < end; ++j)
        {
          if (j == i || atoms[j].charge == 0.0) continue;
          const auto r = probe.position - atoms[j].position;
          const auto f = radial(ff.EwaldAlpha, r.length_squared(), true);
          const double q = scale * atoms[j].charge;
          if (dynamics.empty())
            field[i] -= q * f[1] * r;
          else
          {
            const auto g = -chargeGradient(f[1], f[2], q, mu, r);
            dynamics[i].gradient += g;
            dynamics[j].gradient -= g;
          }
        }
        for (const auto& bond : component.bondDipoles)
        {
          const auto d = site(atoms, first, bond);
          const auto r = probe.position - d.position;
          const auto f = radial(ff.EwaldAlpha, r.length_squared(), true);
          if (dynamics.empty())
            field[i] += scale * momentField(f[1], f[2], d.moment, r);
          else
          {
            const auto g = scale * pairGradient(f[1], f[2], f[3], Site{probe.position, mu, i, i}, d, r, {}, {});
            dynamics[i].gradient += g;
            addCenterGradient(dynamics, d, -g);
            addMomentGradient(atoms, dynamics, d, chargeGradient(f[1], f[2], scale, mu, r));
          }
        }
      }
    }
    first = end;
  }
}

inline void appendMobile(std::vector<Site>& sites, const Framework& framework, const SimulationBox& box,
                         std::span<const Atom> atoms)
{
  sites.reserve(sites.size() + framework.mobileBondDipoles.size());
  for (const auto& d : framework.mobileBondDipoles)
  {
    const auto arm = box.applyPeriodicBoundaryConditions(atoms[d.B].position - atoms[d.A].position);
    if (!(arm.length_squared() > 0.0)) throw std::runtime_error("Coincident mobile framework BondDipoles endpoints");
    sites.push_back({atoms[d.A].position + 0.5 * arm, (d.magnitude / arm.length()) * arm, d.A, d.B});
  }
}

inline std::vector<Site> mobileSites(const Framework& framework, const SimulationBox& box, std::span<const Atom> atoms)
{
  std::vector<Site> sites;
  appendMobile(sites, framework, box, atoms);
  return sites;
}

// Use the imaged arm, including for a bond between two replicas.
inline void hostGradient(std::span<const Atom> atoms, std::span<AtomDynamics> dynamics, const Site& d, double3 center,
                         double3 moment, std::size_t fixedCount, double3x3* strain = nullptr)
{
  const auto arm = 2.0 * (d.position - atoms[d.a].position);
  const auto g = orientationGradient(arm, d.moment, moment);
  if (!dynamics.empty())
  {
    if (d.a >= fixedCount) dynamics[d.a].gradient += 0.5 * center - g;
    if (d.b >= fixedCount) dynamics[d.b].gradient += 0.5 * center + g;
  }
  if (strain) accumulateStrainDerivative(*strain, arm, g);
}

// Host-only terms accompany the live framework Ewald energy, so the pressure
// decomposition can evaluate them with an empty guest span. Exclude the two
// endpoint charges and bond pairs sharing an endpoint in the primary image.
inline void hostInternal(RunningEnergy& energy, const ForceField& ff, const SimulationBox& box,
                         const Framework& framework, std::span<const Atom> atoms, std::span<const Site> mobile,
                         std::span<AtomDynamics> dynamics = {}, double3x3* strain = nullptr)
{
  const auto fixed = framework.numberOfFixedAtoms();
  const double alpha = ff.EwaldAlpha;
  const double cutoff = ff.cutOffCoulomb * ff.cutOffCoulomb;
  const auto process = [&](const Site& d, bool live, std::span<const Site> others)
  {
    if (live) energy.ewald_self += selfEnergy(alpha, d.moment.length_squared());
    for (std::size_t i = live ? 0 : fixed; i < atoms.size(); ++i)
    {
      const auto q = atoms[i].charge * atoms[i].scalingCoulomb;
      if (q == 0.0) continue;
      const auto r = box.applyPeriodicBoundaryConditions(atoms[i].position - d.position);
      const bool excluded = endpoint(d, i);
      if (!excluded && r.length_squared() >= cutoff) continue;
      const auto f = radial(alpha, r.length_squared(), excluded);
      (excluded ? energy.ewald_exclusion : energy.intraCoul) += chargeDipole(f[1], q, d.moment, r);
      if (dynamics.empty() && !strain) continue;
      const auto g = chargeGradient(f[1], f[2], q, d.moment, r);
      if (!dynamics.empty() && i >= fixed) dynamics[i].gradient += g;
      hostGradient(atoms, dynamics, d, -g, -q * f[1] * r, fixed, strain);
      if (strain) accumulateStrainDerivative(*strain, r, g);
    }
    for (const auto& e : others)
    {
      const auto r = box.applyPeriodicBoundaryConditions(d.position - e.position);
      const bool excluded = sharesEndpoint(d, e);
      if (!excluded && r.length_squared() >= cutoff) continue;
      const auto f = radial(alpha, r.length_squared(), excluded);
      (excluded ? energy.ewald_exclusion : energy.intraCoul) += dipoleDipole(f[1], f[2], d.moment, e.moment, r);
      if (dynamics.empty() && !strain) continue;
      const auto g = pairGradient(f[1], f[2], f[3], d, e, r, {}, {});
      hostGradient(atoms, dynamics, d, g, chargeGradient(f[1], f[2], 1.0, e.moment, r), fixed, strain);
      hostGradient(atoms, dynamics, e, -g, chargeGradient(f[1], f[2], 1.0, d.moment, r), fixed, strain);
      if (strain) accumulateStrainDerivative(*strain, r, g);
    }
  };
  for (const auto& d : framework.bondDipoles) process(d, false, mobile);
  for (std::size_t i = 0; i < mobile.size(); ++i) process(mobile[i], true, mobile.first(i));
}

// Scratch for i (k.mu) exp(i k.r). No additional per-wave-vector storage. During a move the old
// sites carry negative moments. A single pass for |kz| gives both signs even for triclinic cells.
struct Fourier
{
  using Complex = std::complex<double>;
  using Index = std::ptrdiff_t;
  std::vector<Site> sites;
  std::vector<Complex> x, y, z, xy;
  struct Tracked
  {
    std::size_t index, group;
    double3 projection;
    double row;
  };
  std::vector<Tracked> tracked;
  std::vector<double3> projections;
  std::vector<double> row;
  std::vector<std::array<Complex, 2>> sums;
  std::vector<unsigned char> computed;

  void prepare(const ForceField& ff, const double3x3& inverseCell, std::size_t oldCount = 0)
  {
    const auto k = ff.numberOfWaveVectors;
    Ewald::buildEikTables(x, y, z, xy, sites.size(), static_cast<std::size_t>(k.x), static_cast<std::size_t>(k.y),
                          static_cast<std::size_t>(k.z), inverseCell, [&](std::size_t i) { return sites[i].position; });
    tracked.clear();
    projections.resize(sites.size());
    row.resize(sites.size());
    for (std::size_t i = 0; i < sites.size(); ++i)
    {
      const auto& d = sites[i];
      const double3 unscaled = (i < oldCount ? -2.0 : 2.0) * std::numbers::pi * (inverseCell * d.moment);
      projections[i] = d.scaling * unscaled;
      if (d.groupId) tracked.push_back({i, d.groupId - 1uz, unscaled, 0.0});
    }
    sums.resize(static_cast<std::size_t>(k.z) + 1);
    computed.resize(static_cast<std::size_t>(k.z) + 1);
  }

  void beginRow(Index kx, Index ky, bool cache = true)
  {
    Ewald::fillEikXYRow(xy, x, y, sites.size(), kx, ky);
    for (std::size_t i = 0; i < sites.size(); ++i)
      row[i] = static_cast<double>(kx) * projections[i].x + static_cast<double>(ky) * projections[i].y;
    for (auto& t : tracked) t.row = static_cast<double>(kx) * t.projection.x + static_cast<double>(ky) * t.projection.y;
    if (cache) std::ranges::fill(computed, 0);
  }

  // For component energies and partial source sums. The full MC sum below
  // evaluates both signs of kz together and includes the old/new sign.
  Complex source(std::size_t i, double3 k, Index kz) const
  {
    const auto phase = Ewald::eikPhase(z, xy, sites.size(), i, kz);
    return sites[i].scaling * double3::dot(k, sites[i].moment) * Complex(-phase.imag(), phase.real());
  }

  // Add directly to the four charge reductions used in the MC kernel. For sign s of kz,
  // (u + s v) i exp(i xy) (zr + i s zi) contributes (a - s b) + i (d + s c).
  inline void addPartials(std::size_t m, double& a, double& b, double& c, double& d) const
  {
    for (std::size_t i = 0; i < sites.size(); ++i)
    {
      const double xr = -xy[i].imag(), xi = xy[i].real();
      const Complex phase = z[m * sites.size() + i];
      const double ar = xr * phase.real(), br = xi * phase.imag();
      const double cr = xr * phase.imag(), dr = xi * phase.real();
      const double u = row[i], v = static_cast<double>(m) * projections[i].z;
      a += u * ar - v * br;
      b += u * br - v * ar;
      c += u * cr + v * dr;
      d += u * dr + v * cr;
    }
  }

  // Only sites belonging to a thermodynamic integration group contribute to the derivative.
  // Reuse their phases and the signs of the old/new projections, including at zero scaling.
  template <typename Sums>
  void accumulate(Index kz, Sums& result)
  {
    result.first += sum(kz);
    for (const auto& t : tracked)
    {
      const auto phase = Ewald::eikPhase(z, xy, sites.size(), t.index, kz);
      result.second[t.group] +=
          (t.row + static_cast<double>(kz) * t.projection.z) * Complex(-phase.imag(), phase.real());
    }
  }

  Complex sum(Index kz)
  {
    const auto m = static_cast<std::size_t>(std::abs(kz));
    if (!computed[m])
    {
      double a = 0.0, b = 0.0, c = 0.0, d = 0.0;
      addPartials(m, a, b, c, d);
      sums[m] = {Complex(a - b, d + c), Complex(a + b, d - c)};
      computed[m] = 1;
    }
    return sums[m][kz < 0];
  }
};

struct Pressure
{
  EnergyStatus& energy;
  double3x3& strain;
  std::span<AtomDynamics> dynamics;
};

// Spatial dynamics needs the molecular strain and the full atomic gradients in one traversal.
struct MolecularVirial
{
  double3x3& strain;
  std::span<const double3> com;
};

// Storage belongs to a worker, not to an accepted MC configuration. The
// driver resets the whole set on exit, including a run that throws.
struct RealScratch
{
  struct Pair
  {
    double3 r;
    double f1, f2, f3;
    std::size_t index;
    const Site* bond;
    bool fixed;
  };
  std::vector<Pair> pairs;
  std::vector<Site> mobile, sites, trialSites, others;
  std::vector<AtomDynamics> selectedDynamics;
  std::vector<std::size_t> first, next, slots;
  std::vector<Atom> centers, probes, movedCharges;
  std::vector<std::uint8_t> replaced;
  std::vector<double3> incoming, reciprocal, exchangeDelta;
  MCCellList guestGrid, hostGrid, guests, hosts;
};

inline RealScratch& realScratch()
{
  static thread_local RealScratch buffers;
  return buffers;
}

// With m = alpha E held fixed, the differential of -alpha E.E/2 is -m.dE.
// Cache the radial factors only for the current field point. The reciprocal
// field and its Jacobian were gathered alongside the permanent forces.
inline double directPolarizationGradient(const ForceField& ff, const SimulationBox& box, std::span<const Atom> atoms,
                                         std::span<AtomDynamics> dynamics, std::span<const Atom> host,
                                         std::span<const Site> bonds, std::span<const Site> fixed,
                                         std::span<double3> field, std::span<const double3x3> jacobian,
                                         MolecularVirial* virial = nullptr, std::span<AtomDynamics> hostDynamics = {},
                                         std::size_t fixedCount = 0)
{
  // Rebuild at the current centers every time. Keep only the storage across calls.
  // Never query a previous grid if this system is small or the cell has changed.
  struct Sources
  {
    std::span<const Atom> atoms;
    std::span<const Site> sites;
    MCCellList& grid;
    void index(const SimulationBox& box, double cutoff)
    {
      if (atoms.size() + sites.size() < 128 || !MCCellList::wouldBeEnabled(box, cutoff))
      {
        if (grid.valid) grid.invalidate();
        return;
      }
      if (sites.empty()) return grid.build(atoms, box, cutoff);
      auto& centers = realScratch().centers;
      centers.clear();
      centers.reserve(atoms.size() + sites.size());
      centers.append_range(atoms);
      for (const auto& d : sites)
      {
        centers.push_back(atoms[d.a]);
        centers.back().position = d.position;
      }
      grid.build(centers, box, cutoff);
    }
  };
  const bool inter = !ff.omitInterInteractions && !ff.omitInterPolarization;
  auto& scratch = realScratch();
  Sources guests{atoms, bonds, scratch.guestGrid}, framework{host, fixed, scratch.hostGrid};
  if (inter) guests.index(box, ff.cutOffCoulomb);
  framework.index(box, ff.cutOffCoulomb);
  auto& pairs = realScratch().pairs;
  double energy{};
  for (std::size_t a = 0; a < atoms.size(); ++a)
  {
    const auto& atom = atoms[a];
    const double alpha = Interactions::scaledPolarizability(ff, atom);
    if (alpha == 0.0) continue;
    pairs.clear();
    const auto gather = [&](const Sources& sources, bool rigid)
    {
      const auto add = [&](std::size_t index, const double3* image)
      {
        const auto* d = index < sources.atoms.size() ? nullptr : &sources.sites[index - sources.atoms.size()];
        const auto i = d ? d->a : index;
        const auto& source = sources.atoms[i];
        if (!rigid && source.componentId == atom.componentId && source.moleculeId == atom.moleculeId) return;
        const double scale = d ? d->scaling : source.scalingCoulomb * source.charge;
        if (scale == 0.0) return;
        const double3 r = image ? atom.position - *image
                                : box.applyPeriodicBoundaryConditions(atom.position - (d ? d->position : source.position));
        if (r.length_squared() >= ff.cutOffCoulomb * ff.cutOffCoulomb) return;
        const auto f = Potentials::potentialCoulomb<3>(ff, 1.0, 1.0, r.length(), 1.0, 1.0);
        const auto& p = pairs.emplace_back(r, scale * f.firstDerivativeFactor, scale * f.secondDerivativeFactor,
                                           scale * f.thirdDerivativeFactor, i, d, rigid);
        field[a] += d ? momentField(p.f1, p.f2, d->moment, r) : -p.f1 * r;
      };
      if (sources.grid.enabled && sources.grid.valid)
        sources.grid.forEachRecordWithin(box, atom.position, ff.cutOffCoulomb,
                                         [&](const auto& entry, const auto& image) { add(entry.atomIndex, &image); });
      else
        for (std::size_t i = 0; i < sources.atoms.size() + sources.sites.size(); ++i) add(i, nullptr);
    };
    gather(framework, true);
    if (inter) gather(guests, false);
    const double3 m = alpha * field[a];
    energy -= 0.5 * double3::dot(m, field[a]);
    if (!jacobian.empty()) dynamics[a].gradient -= jacobian[a] * m;
    for (const auto& p : pairs)
    {
      const double3 g = p.bond ? pairGradient(p.f1, p.f2, p.f3, Site{atom.position, m, a, a}, *p.bond, p.r, {}, {})
                               : momentField(p.f1, p.f2, m, p.r);
      dynamics[a].gradient += g;
      if (p.fixed)
      {
        if (!hostDynamics.empty())
        {
          if (p.bond)
            hostGradient(host, hostDynamics, *p.bond, -g, chargeGradient(p.f1, p.f2, 1.0, m, p.r), fixedCount);
          else if (p.index >= fixedCount)
            hostDynamics[p.index].gradient -= g;
        }
        continue;
      }
      if (virial)
      {
        const auto center = p.bond ? p.bond->position : atoms[p.index].position;
        const auto arm = p.r - (atom.position - virial->com[a]) + (center - virial->com[p.index]);
        accumulateStrainDerivative(virial->strain, arm, g);
      }
      if (p.bond)
      {
        addCenterGradient(dynamics, *p.bond, -g);
        addMomentGradient(atoms, dynamics, *p.bond, chargeGradient(p.f1, p.f2, 1.0, m, p.r));
      }
      else
        dynamics[p.index].gradient -= g;
    }
  }
  return energy;
}

// The MC energy and field require only f1 and f2. Interpolate the smooth
// screening function G(x) = erfc(x) + 2 x exp(-x^2) / sqrt(pi), x = alpha r.
// Keep the singular powers of r exact. One dimensionless table serves all
// cells and Ewald parameters. Forces and full recomputations remain analytic.
struct TrialFactors
{
  double firstDerivativeFactor, secondDerivativeFactor;
};

inline constexpr std::size_t screeningResolution = 128;
inline constexpr std::size_t screeningLimit = 6;

inline const auto& screeningTable()
{
  static const auto table = []
  {
    std::array<std::array<double, 8>, screeningLimit * screeningResolution + 1> values{};
    for (std::size_t i = 0; i < values.size(); ++i)
    {
      const double x = static_cast<double>(i) / screeningResolution;
      // Taylor coefficients of 2 exp(-x^2) / sqrt(pi) from q' = -2 x q.
      // Integrating -q gives erfc, then adding x q gives G.
      double previous = 0.0, q = 2.0 * std::numbers::inv_sqrtpi * std::exp(-x * x);
      auto& c = values[i];
      c[0] = std::erfc(x) + x * q;
      for (std::size_t n = 1; n < c.size(); ++n)
      {
        const double order = static_cast<double>(n);
        const double next = -2.0 * (x * q + previous) / order;
        c[n] = x * next + (1.0 - 1.0 / order) * q;
        previous = q;
        q = next;
      }
    }
    return values;
  }();
  return table;
}

template <bool second>
inline TrialFactors trialFactors(const ForceField& ff, double r)
{
  const double x = ff.EwaldAlpha * r;
  if (ff.chargeMethod != ForceField::ChargeMethod::Ewald || r < 1.e-10 || x < 0.0 || x >= screeningLimit) [[unlikely]]
  {
    const auto f = Potentials::potentialCoulomb<2>(ff, 1.0, 1.0, r, 1.0, 1.0);
    return {f.firstDerivativeFactor, f.secondDerivativeFactor};
  }
  const auto& table = screeningTable();
  const auto i = static_cast<std::size_t>(x * screeningResolution + 0.5);
  const double h = x - static_cast<double>(i) / screeningResolution;
  const auto& c = table[i];
  double g = c.back(), derivative = 0.0;
  for (std::size_t n = c.size() - 1; n > 0; --n)
  {
    if constexpr (second) derivative = h * derivative + g;
    g = h * g + c[n - 1];
  }
  const double inverse = 1.0 / r;
  const double rr = inverse * inverse;
  const double scale = Units::CoulombicConversionFactor * inverse * rr;
  return {-scale * g, second ? scale * rr * (3.0 * g - x * derivative) : 0.0};
}

// A rigid, fully coupled framework has no lambda derivative. Gather directly from
// the cell list's charge and coordinate arrays without loading an Atom for each hit.
inline double frameworkTrialEnergy(const ForceField& ff, const MCCellList& cells, const Site& d)
{
  const auto whole = cells.wholeAxes(ff.cutOffCoulomb);
  const double cutoff2 = ff.cutOffCoulomb * ff.cutOffCoulomb;
  double energy = 0.0;
  cells.forEachCellWithin(d.position, ff.cutOffCoulomb, [&](std::size_t cell, double3 shift)
  {
    const double3 origin = d.position - shift;
    const auto start = cell * cells.capacity;
    const auto end = start + cells.counts[cell];
    for (auto k = start; k < end; ++k)
    {
      const double q = cells.slotCharge[k];
      if (q == 0.0) continue;
      double3 dr(cells.slotX[k] - origin.x, cells.slotY[k] - origin.y, cells.slotZ[k] - origin.z);
      if (whole[0]) dr.x -= std::round(dr.x * cells.inverseCellMatrix.ax) * cells.cellMatrix.ax;
      if (whole[1]) dr.y -= std::round(dr.y * cells.inverseCellMatrix.by) * cells.cellMatrix.by;
      if (whole[2]) dr.z -= std::round(dr.z * cells.inverseCellMatrix.cz) * cells.cellMatrix.cz;
      const double rr = dr.length_squared();
      if (rr >= cutoff2) continue;
      energy += chargeDipole(trialFactors<false>(ff, std::sqrt(rr)).firstDerivativeFactor, q, d.moment, dr);
    }
  });
  return d.scaling * energy;
}

// Full sum when 'moving' is false. Otherwise evaluate one whole molecule against the unchanged
// environment, including both orders of the charge-dipole pairs. Test the cutoff at the midpoint.
template <bool moving>
RunningEnergy real(const ForceField& ff, const SimulationBox& box, std::span<const Atom> host,
                   std::span<const Atom> atoms, std::span<const Site> sites, std::span<const Atom> environment,
                   std::span<const Site> others, Pressure* pressure = nullptr, const MCCellList* hostList = nullptr,
                   const MCCellList* guestList = nullptr, std::span<AtomDynamics> dynamics = {},
                   const Framework* fixed = nullptr, MolecularVirial* virial = nullptr, std::span<double3> field = {},
                   std::span<AtomDynamics> hostDynamics = {}, std::size_t fixedCount = 0, const Atom* displaced = nullptr,
                   std::span<const Atom> movedCharges = {}, std::span<double3> neighborDelta = {}, double sign = 1.0)
{
  const auto centers = pressure ? pressure->dynamics : dynamics;
  const auto chargeFactors = [&](double r, bool needField)
  {
    if constexpr (moving)
      if (centers.empty()) return needField ? trialFactors<true>(ff, r) : trialFactors<false>(ff, r);
    const auto f = Potentials::potentialCoulomb<2>(ff, 1.0, 1.0, r, 1.0, 1.0);
    return TrialFactors{f.firstDerivativeFactor, f.secondDerivativeFactor};
  };
  RunningEnergy energy;
  if (atoms.empty()) return energy;
  const double cutoff2 = ff.cutOffCoulomb * ff.cutOffCoulomb;
  const auto same = [displaced](const Atom& a, const Atom& b)
  {
    if (moving && displaced && (a.moleculeId == displaced->moleculeId || b.moleculeId == displaced->moleculeId))
      return true;
    return a.componentId == b.componentId && a.moleculeId == b.moleculeId;
  };
  const auto record = [&](const Atom& a, const Atom& b, bool framework, double bare, double3 dr, double3 g)
  {
    // A SmartMC drift requests only derivatives. The energy belongs to the field trial.
    if constexpr (moving)
      if (!dynamics.empty() && !pressure) return;
    // Scale permanent moments like charges. The derivative here is w.r.t. the Coulomb
    // scaling, with the schedule derivative applied once by RunningEnergy::dudlambda.
    const double u = a.scalingCoulomb * b.scalingCoulomb * bare;
    energy.addDudlambdaCharge(a.groupId, b.groupId, a.scalingCoulomb, b.scalingCoulomb, bare);
    if (framework)
      energy.frameworkMoleculeCharge += u;
    else
      energy.moleculeMoleculeCharge += u;
    if (!pressure) return;
    if (framework)
      pressure->energy.frameworkComponentEnergy(0, a.componentId).CoulombicReal += EnergyDuDlambda(u, 0.0);
    else
    {
      pressure->energy.componentEnergy(a.componentId, b.componentId).CoulombicReal += EnergyDuDlambda(0.5 * u, 0.0);
      pressure->energy.componentEnergy(b.componentId, a.componentId).CoulombicReal += EnergyDuDlambda(0.5 * u, 0.0);
    }
    accumulateStrainDerivative(pressure->strain, dr, g);
  };
  // A fixed dipole follows its framework bond under applied cell strain. Its magnitude stays fixed.
  const auto hostStrain = [&](const Site& d, double3 derivative)
  {
    const double mm = d.moment.length_squared();
    if (mm > 0.0)
      accumulateStrainDerivative(pressure->strain, d.moment, dipoleTransverse(d.moment, derivative, mm));
  };
  // These scratch buffers never escape this evaluation. Clear even when switching to
  // a host-free box or a disabled list on the same worker.
  auto& mobile = realScratch().mobile;
  mobile.clear();
  if (fixed) appendMobile(mobile, *fixed, box, host);
  const auto hostSites = [&](double3 position, const auto& visit)
  {
    for (const Site& d : mobile) visit(d);
    if (hostList && hostList->enabled && hostList->valid)
      hostList->forEachRecordWithin(box, position, ff.cutOffCoulomb + fixed->dipoleReach,
                                    [&](const auto& entry, const auto&)
                                    {
                                      const auto a = entry.atomIndex;
                                      for (auto k = fixed->dipoleOffsets[a]; k < fixed->dipoleOffsets[a + 1]; ++k)
                                        visit(fixed->bondDipoles[k]);
                                    });
    else
      for (const Site& d : fixed->bondDipoles) visit(d);
  };
  // Dipole endpoints keep their original indices. The reverse charge-dipole
  // pass needs only the displaced charge probes for a partial MC move.
  const auto probes = moving && !movedCharges.empty() ? movedCharges : atoms;
  if (fixed)
    for (std::size_t i = 0; i < probes.size(); ++i)
    {
      const auto& atom = probes[i];
      if (atom.charge == 0.0 && field.empty()) continue;
      hostSites(
          atom.position,
          [&](const Site& d)
          {
            const double3 dr = box.applyPeriodicBoundaryConditions(atom.position - d.position);
            if (dr.length_squared() >= cutoff2) return;
            const auto f = chargeFactors(dr.length(), !field.empty());
            if (!field.empty())
              field[i] +=
                  (sign * d.scaling) * momentField(f.firstDerivativeFactor, f.secondDerivativeFactor, d.moment, dr);
            if (atom.charge == 0.0) return;
            const double q = atom.scalingCoulomb * atom.charge;
            double3 g{};
            if (!centers.empty())
            {
              g = chargeGradient(f.firstDerivativeFactor, f.secondDerivativeFactor, q, d.moment, dr);
              centers[i].gradient += g;
              if (!hostDynamics.empty()) hostGradient(host, hostDynamics, d, -g, -q * f.firstDerivativeFactor * dr, fixedCount);
              if (pressure) hostStrain(d, -q * f.firstDerivativeFactor * dr);
            }
            record(atom, host[d.a], true, chargeDipole(f.firstDerivativeFactor, atom.charge, d.moment, dr), dr, g);
          });
    }
  const auto charges =
      [&](const Site& d, const Atom& owner, std::span<const Atom> partners, bool framework, const MCCellList* cells,
          std::span<double3> targets, bool reverse = false)
  {
    const auto charge = [&](std::size_t index, const double3* image)
    {
      const Atom& atom = partners[index];
      const bool polarize = !targets.empty() && !ff.omitInterPolarization;
      if ((!polarize && atom.charge == 0.0) || (!framework && same(owner, atom))) return;
      const double3 dr = image ? *image - d.position : box.applyPeriodicBoundaryConditions(atom.position - d.position);
      if (dr.length_squared() >= cutoff2) return;
      const auto f = chargeFactors(dr.length(), polarize);
      // E = -dU/d r for a unit probe. Scale the source only. The target's
      // coupling enters its polarizability when the field is contracted.
      if (polarize)
        targets[index] +=
            (sign * d.scaling) * momentField(f.firstDerivativeFactor, f.secondDerivativeFactor, d.moment, dr);
      if (atom.charge == 0.0) return;
      const double q = d.scaling * atom.scalingCoulomb * atom.charge;
      const double u = chargeDipole(f.firstDerivativeFactor, atom.charge, d.moment, dr);
      double3 g{};
      if (!centers.empty())
      {
        g = chargeGradient(f.firstDerivativeFactor, f.secondDerivativeFactor, q, d.moment, dr);
        // A displacement differentiates just the selected molecule. In the
        // reverse pass only the charge belongs to that molecule.
        if (!reverse)
        {
          addCenterGradient(centers, d, -g);
          if (!dynamics.empty()) addMomentGradient(atoms, dynamics, d, -q * f.firstDerivativeFactor * dr);
        }
        if (!framework && (!moving || reverse)) centers[index].gradient += g;
        if (framework && !hostDynamics.empty() && index >= fixedCount) hostDynamics[index].gradient += g;
      }
      if (virial)
        accumulateStrainDerivative(virial->strain,
                                   dr - (atom.position - virial->com[index]) + (d.position - virial->com[d.a]), g);
      record(owner, atom, framework, u, dr, g);
    };
    if (cells && cells->enabled && cells->valid)
      cells->forEachRecordWithin(box, d.position, ff.cutOffCoulomb,
                                 [&](const auto& entry, const auto& image) { charge(entry.atomIndex, &image); });
    else
      for (std::size_t j = 0; j < partners.size(); ++j) charge(j, nullptr);
  };
  // For a full sum reuse the atom list for dipole pairs too. An atom may start several
  // dipoles, so link all its site indices and visit only predecessors of the current site.
  auto& first = realScratch().first;
  auto& next = realScratch().next;
  first.clear();
  double reach = ff.cutOffCoulomb;
  if constexpr (!moving)
  {
    if (!ff.omitInterInteractions && guestList && guestList->enabled && guestList->valid && !sites.empty())
    {
      first.assign(atoms.size(), sites.size());
      next.resize(sites.size());
      double longestSquared = 0.0;
      for (std::size_t i = 0; i < sites.size(); ++i)
      {
        const auto& d = sites[i];
        next[i] = std::exchange(first[d.a], i);
        longestSquared = std::max(longestSquared, (atoms[d.b].position - atoms[d.a].position).length_squared());
      }
      reach += 0.5 * std::sqrt(longestSquared);
    }
  }
  // SmartMC places the induced probes after all permanent sources. An induced
  // probe couples only to permanent sources, so avoid scanning the induced tail.
  auto permanent = others;
  if constexpr (moving)
    if (!centers.empty())
      permanent = others.first(static_cast<std::size_t>(std::ranges::find_if(others, [](const Site& d)
          { return d.a == d.b; }) - others.begin()));
  for (std::size_t i = 0; i < sites.size(); ++i)
  {
    const Site& d = sites[i];
    const Atom& owner = atoms[d.a];
    if (moving && hostList && hostList->enabled && hostList->valid && hostList->orthorhombic &&
        hostList->numberOfPartiallyCoupledAtoms == 0 && !owner.groupId && !pressure && centers.empty())
      energy.frameworkMoleculeCharge += frameworkTrialEnergy(ff, *hostList, d);
    else
      charges(d, owner, host, true, hostList, {});
    const auto pair = [&](const Site& e, bool framework)
    {
      if (!framework && same(owner, environment[e.a])) return;
      const double3 dr = box.applyPeriodicBoundaryConditions(d.position - e.position);
      if (dr.length_squared() >= cutoff2) return;
      const double3 mu = d.moment, nu = e.moment;
      if constexpr (moving)
      {
        if (centers.empty())
        {
          const auto f = trialFactors<true>(ff, dr.length());
          record(owner, framework ? host[e.a] : environment[e.a], framework,
                 dipoleDipole(f.firstDerivativeFactor, f.secondDerivativeFactor, mu, nu, dr), dr, {});
          return;
        }
      }
      const auto f = Potentials::potentialCoulomb<3>(ff, 1.0, 1.0, dr.length(), 1.0, 1.0);
      const double u = dipoleDipole(f.firstDerivativeFactor, f.secondDerivativeFactor, mu, nu, dr);
      double3 g{};
      if (!centers.empty())
      {
        const double scale = d.scaling * e.scaling;
        g = pairGradient(scale * f.firstDerivativeFactor, scale * f.secondDerivativeFactor,
                         scale * f.thirdDerivativeFactor, d, e, dr, atoms, dynamics, framework || moving);
        addCenterGradient(centers, d, g);
        if (!framework && !moving) addCenterGradient(centers, e, -g);
        if (framework)
        {
          const auto h = chargeGradient(f.firstDerivativeFactor, f.secondDerivativeFactor, scale, mu, dr);
          if (!hostDynamics.empty()) hostGradient(host, hostDynamics, e, -g, h, fixedCount);
          if (pressure) hostStrain(e, h);
        }
      }
      if (virial)
        accumulateStrainDerivative(virial->strain,
                                   dr - (d.position - virial->com[d.a]) + (e.position - virial->com[e.a]), g);
      record(owner, framework ? host[e.a] : environment[e.a], framework, u, dr, g);
    };
    if (fixed) hostSites(d.position, [&](const Site& e) { pair(e, true); });
    if (ff.omitInterInteractions || (moving && ff.omitInterPolarization && d.a == d.b)) continue;
    charges(d, owner, environment, false, guestList, moving ? neighborDelta : field);
    if (!first.empty())
      guestList->forEachRecordWithin(box, d.position, reach,
                                     [&](const auto& entry, const auto&)
                                     {
                                       for (std::size_t j = first[entry.atomIndex]; j < sites.size(); j = next[j])
                                         if (j < i) pair(sites[j], false);
                                     });
    else if constexpr (moving)
    {
      for (const auto& e : d.a == d.b ? permanent : others) pair(e, false);
    }
    else
      for (const auto& e : others.first(i)) pair(e, false);
  }
  if constexpr (moving)
  {
    if (!ff.omitInterInteractions && (!field.empty() || std::ranges::any_of(probes, [](const Atom& atom)
        { return atom.charge != 0.0; })))
      for (const Site& d : others) charges(d, environment[d.a], probes, false, nullptr, field, true);
  }
  return energy;
}

inline RunningEnergy fullReal(const ForceField& ff, const SimulationBox& box, std::span<const Component> components,
                              std::span<const Atom> host, std::span<const Atom> atoms, Pressure* pressure = nullptr,
                              std::span<AtomDynamics> dynamics = {}, const MCCellList* hostList = nullptr,
                              const MCCellList* guestList = nullptr, const Framework* framework = nullptr,
                              std::span<double3> field = {}, std::span<AtomDynamics> hostDynamics = {})
{
  // Guest dipoles also act on fixed host charges in frameworks with no dipoles of their own.
  const auto fixedCount = framework ? framework->numberOfFixedAtoms() : 0uz;
  const auto* fixed = framework && !framework->bondDipoleDefinitions.empty() ? framework : nullptr;
  auto& sites = realScratch().sites;
  sites.clear();
  append(sites, components, atoms);
  // MD positions change every step. Reuse storage, but never trust a list from the previous step.
  // Small systems and boxes spanning a single neighbourhood use the direct kernel.
  if (!dynamics.empty() && MCCellList::wouldBeEnabled(box, ff.cutOffCoulomb))
  {
    auto& guests = realScratch().guests;
    auto& hosts = realScratch().hosts;
    if (!guestList && !ff.omitInterInteractions && !sites.empty() && atoms.size() >= 128)
    {
      guests.build(atoms, box, ff.cutOffCoulomb);
      guestList = &guests;
    }
    if (!hostList && host.size() >= 128 && (fixed || !sites.empty()))
    {
      hosts.build(host, box, ff.cutOffCoulomb);
      hostList = &hosts;
    }
  }
  return real<false>(ff, box, host, atoms, sites, atoms, sites, pressure, hostList, guestList, dynamics, fixed, nullptr,
                     field, hostDynamics, fixedCount);
}
}  // namespace Interactions::BondDipoles
