module;

export module interactions_direct_polarization;

import std;
import atom;
import atom_dynamics;
import component;
import double3;
import double3x3;
import forcefield;
import interactions_polarization_damping;
import simulationbox;
import interactions_bond_dipole;
import interactions_polarization_energy;
import interactions_pair_kernel;
import potential_coulomb_real_space;
import potential_pair_coulomb;
import mc_cell_list;

export namespace Interactions::Polarization
{
using BondDipoles::Site;

struct Scratch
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
  std::vector<Atom> centers;
  MCCellList guestGrid, hostGrid;
};

inline Scratch& scratchBuffers()
{
  static thread_local Scratch buffers;
  return buffers;
}

// Remove the smooth primary-cell field of the probe's molecule, retaining periodic images.
// All endpoints are unwrapped. The series in radial also covers probes at a bond midpoint.
// With dynamics present the field is complete and we differentiate at fixed induced moments.
inline void permanentExclusions(const ForceField& ff, std::span<const Component> components,
                                std::span<const Atom> atoms, std::span<double3> field,
                                std::optional<double> sourceScale = {}, std::span<AtomDynamics> dynamics = {},
                                std::span<const double3> moments = {})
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
        // (a site without polarizability has no moment, whatever its field is: as in 'polarizationEnergy')
        const double polarizability = scaledPolarizability(ff, probe);
        const double3 mu = dynamics.empty() || (moments.empty() && polarizability == 0.0) ? double3{}
                           : moments.empty() ? polarizability * field[i]
                                             : moments[i];
        for (std::size_t j = first; j < end; ++j)
        {
          if (j == i || atoms[j].charge == 0.0) continue;
          const auto r = probe.position - atoms[j].position;
          const auto f = BondDipoles::radial(ff.EwaldAlpha, r.length_squared(), true);
          const double q = scale * atoms[j].charge;
          if (dynamics.empty())
            field[i] -= q * f[1] * r;
          else
          {
            const auto g = -BondDipoles::chargeGradient(f[1], f[2], q, mu, r);
            dynamics[i].gradient += g;
            dynamics[j].gradient -= g;
          }
        }
        for (const auto& bond : component.bondDipoles)
        {
          const auto d = BondDipoles::site(atoms, first, bond);
          const auto r = probe.position - d.position;
          const auto f = BondDipoles::radial(ff.EwaldAlpha, r.length_squared(), true);
          if (dynamics.empty())
            field[i] += scale * BondDipoles::momentField(f[1], f[2], d.moment, r);
          else
          {
            const auto g =
                scale * BondDipoles::pairGradient(f[1], f[2], f[3], Site{probe.position, mu, i, i}, d, r, {}, {});
            dynamics[i].gradient += g;
            BondDipoles::addCenterGradient(dynamics, d, -g);
            BondDipoles::addMomentGradient(atoms, dynamics, d, BondDipoles::chargeGradient(f[1], f[2], scale, mu, r));
          }
        }
      }
    }
    first = end;
  }
}

// Both models need -mu.dE_perm. Direct response can gather E and contract
// alpha E in a single traversal. Mutual response needs a complete field
// before solving, then contracts the converged moments in a second pass.
enum class Response
{
  Direct,
  GatherField,
  FixedMoments
};

template <Response mode = Response::Direct>
inline double permanentGradient(const ForceField& ff, const SimulationBox& box, std::span<const Atom> atoms,
                                std::span<AtomDynamics> dynamics, std::span<const Atom> host,
                                std::span<const Site> bonds, std::span<const Site> fixed, std::span<double3> field,
                                std::span<const double3x3> jacobian, BondDipoles::MolecularVirial* virial = nullptr,
                                std::span<AtomDynamics> hostDynamics = {}, std::size_t fixedCount = 0,
                                std::span<const double3> moments = {})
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
      auto& centers = scratchBuffers().centers;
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
  auto& scratch = scratchBuffers();
  Sources guests{atoms, bonds, scratch.guestGrid}, framework{host, fixed, scratch.hostGrid};
  if (inter) guests.index(box, ff.cutOffCoulomb);
  framework.index(box, ff.cutOffCoulomb);
  auto& pairs = scratchBuffers().pairs;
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
        const double3 r =
            image ? atom.position - *image
                  : box.applyPeriodicBoundaryConditions(atom.position - (d ? d->position : source.position));
        if (r.length_squared() >= ff.cutOffCoulomb * ff.cutOffCoulomb) return;
        constexpr int order = mode == Response::GatherField ? 2 : 3;
        const auto f = fieldFactors<order>(ff, r.length_squared(), atom, source, d ? sources.atoms[d->b] : source);
        const double f1 = scale * f.firstDerivativeFactor, f2 = scale * f.secondDerivativeFactor;
        if constexpr (mode != Response::GatherField)
          pairs.emplace_back(r, f1, f2, scale * f.thirdDerivativeFactor, i, d, rigid);
        if constexpr (mode != Response::FixedMoments)
          field[a] += d ? BondDipoles::momentField(f1, f2, d->moment, r) : -f1 * r;
      };
      if (sources.grid.enabled && sources.grid.valid)
        sources.grid.forEachRecordWithin(box, atom.position, ff.cutOffCoulomb,
                                         [&](const auto& entry, const auto& image) { add(entry.atomIndex, &image); });
      else
        for (std::size_t i = 0; i < sources.atoms.size() + sources.sites.size(); ++i) add(i, nullptr);
    };
    gather(framework, true);
    if (inter) gather(guests, false);
    if constexpr (mode == Response::GatherField) continue;
    const double3 m = mode == Response::Direct ? alpha * field[a] : moments[a];
    if constexpr (mode == Response::Direct) energy -= 0.5 * double3::dot(m, field[a]);
    if (!jacobian.empty()) dynamics[a].gradient -= jacobian[a] * m;
    for (const auto& p : pairs)
    {
      const double3 g =
          p.bond ? BondDipoles::pairGradient(p.f1, p.f2, p.f3, Site{atom.position, m, a, a}, *p.bond, p.r, {}, {})
                 : BondDipoles::momentField(p.f1, p.f2, m, p.r);
      dynamics[a].gradient += g;
      if (p.fixed)
      {
        if (!hostDynamics.empty())
        {
          if (p.bond)
            BondDipoles::hostGradient(host, hostDynamics, *p.bond, -g,
                                      BondDipoles::chargeGradient(p.f1, p.f2, 1.0, m, p.r), fixedCount);
          else if (p.index >= fixedCount)
            hostDynamics[p.index].gradient -= g;
        }
        // A site of the framework follows the cell, and its bond dipole turns with the bond at a fixed magnitude, as
        // in 'BondDipoles::real'. These terms were left out. (The callers that ask for a virial have no framework.)
        if (virial)
        {
          accumulateStrainDerivative(virial->strain, p.r - (atom.position - virial->com[a]), g);
          const double mm = p.bond ? p.bond->moment.length_squared() : 0.0;
          if (mm > 0.0)
            accumulateStrainDerivative(virial->strain, p.bond->moment,
                                       BondDipoles::dipoleTransverse(
                                           p.bond->moment, BondDipoles::chargeGradient(p.f1, p.f2, 1.0, m, p.r), mm));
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
        BondDipoles::addCenterGradient(dynamics, *p.bond, -g);
        BondDipoles::addMomentGradient(atoms, dynamics, *p.bond, BondDipoles::chargeGradient(p.f1, p.f2, 1.0, m, p.r));
      }
      else
        dynamics[p.index].gradient -= g;
    }
  }
  return energy;
}
}  // namespace Interactions::Polarization
