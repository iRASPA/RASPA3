// Whole-molecule correction to target energies, never the classical reference.
// Supply a full triatomic molecule ordered center, terminal, terminal.
// The HMC radial guide omits this force; the exact endpoint includes this term.
#define ORIENTATION_KERNEL_IMPORT_STD
#include "orientation_kernel.hpp"
#undef ORIENTATION_KERNEL_IMPORT_STD
namespace
{
double frameworkOrientation(const ForceField& ff, const SimulationBox& box, std::span<const Atom> host,
                            std::span<const Atom> gas, std::span<AtomDynamics> derivatives = {},
                            double3x3* strain = nullptr, RunningEnergy::HGValues* parts = nullptr)
{
  if (ff.orientationRows.empty() || gas.empty()) return 0.0;
  if (gas.size()%3 || (strain && derivatives.size()!=gas.size()))
    throw std::runtime_error("Incomplete guest in framework orientation calculation");
  using namespace OrientationKernel;
  struct Basis
  {
    std::optional<AngularMorse> morse;
    std::vector<Gaussian> radial;
    double rmax2{};
  };
  struct CachedOrientationTable
  {
    std::size_t numPseudoAtoms{};
    std::vector<ForceField::OrientationRow> rows{};
    std::vector<Basis> byType{};
    std::vector<std::uint8_t> active{};
  };
  thread_local CachedOrientationTable cache{};
  if (cache.numPseudoAtoms != ff.pseudoAtoms.size() || cache.rows != ff.orientationRows)
  {
    cache.numPseudoAtoms = ff.pseudoAtoms.size();
    cache.rows = ff.orientationRows;
    cache.byType.assign(cache.numPseudoAtoms, Basis{});
    cache.active.assign(cache.numPseudoAtoms, 0u);
    for (const auto& row : ff.orientationRows)
    {
      const auto& p = row.p;
      auto& table = cache.byType.at(row.host);
      cache.active.at(row.host) = 1u;
      if (row.angular)
        table.morse = AngularMorse{p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], p[9],
                                   p[10], p[11], p[10] == 0.0 ? 1.0 : p[12], row.switchOn};
      else
      {
        table.radial.push_back({p[0], p[1], p[2], p[3], p[4]});
        table.rmax2 = std::max(table.rmax2, p[4] * p[4]);
      }
    }
  }
  double energy = 0.0;
  // A pair without a defined axis (a site on an atom of the guest, or a coordinate that is not a number) has no
  // energy of its own. It counts as an overlap, with the energy the classical terms give one (see the external
  // field): finite, and large enough that every acceptance rule rejects the trial that holds it.
  const double overlapEnergy = 10.0 * ff.energyOverlapCriteria;
  const auto& order = ff.orientationRows.front();
  for (std::size_t i=0; i<gas.size(); i+=3)
  {
    std::size_t ic = 3, it1 = 3, it2 = 3;
    for (std::size_t s = 0; s < 3; ++s)
    {
      if (gas[i + s].type == order.center && ic == 3)
        ic = s;
      else if (gas[i + s].type == order.terminal && it1 == 3)
        it1 = s;
      else if (gas[i + s].type == order.terminal && it2 == 3)
        it2 = s;
    }
    if (ic == 3 || it1 == 3 || it2 == 3)
      throw std::runtime_error("Framework orientation requires one center and two terminal sites per guest");
    const std::size_t idxC = i + ic;
    const std::size_t terms[2] = {i + it1, i + it2};
    const Atom& center = gas[idxC];
    const auto co1 = box.applyPeriodicBoundaryConditions(center.position - gas[terms[0]].position);
    const auto co2 = box.applyPeriodicBoundaryConditions(center.position - gas[terms[1]].position);
    const auto axis = co2-co1;
    for (const auto& site : host)
    {
      if (!cache.active[site.type]) continue;
      const auto& t = cache.byType[site.type];
      if (t.morse)
        for (std::size_t k=0; k<2; ++k)
        {
          const auto d = box.applyPeriodicBoundaryConditions(site.position - gas[terms[k]].position);
          const auto b = k==0 ? co1 : co2;
          auto term = angular(d, b, *t.morse, parts ? &(*parts)[RunningEnergy::XMorse] : nullptr,
                              parts ? &(*parts)[RunningEnergy::XLocal] : nullptr);
          energy += term.overlap ? overlapEnergy : term.energy;
          if (strain)
          {
            derivatives[idxC].gradient += term.second;
            derivatives[terms[k]].gradient -= term.first+term.second;
            // (the vector first, then the gradient to it: neither gradient is along its vector. The two together
            // are symmetric, the term being invariant under a rotation of both vectors, so the order did not show.)
            Interactions::accumulateStrainDerivative(*strain,d,term.first);
            Interactions::accumulateStrainDerivative(*strain,b,term.second);
          }
        }
      if (t.radial.empty()) continue;
      const auto r = box.applyPeriodicBoundaryConditions(site.position-center.position);
      const double r2 = double3::dot(r,r);
      // (one that is not finite is not beyond the cut-off: the kernel makes an overlap of it)
      if (Detail::finiteNumber(r2) && r2>=t.rmax2) continue;
      for (const auto& g : t.radial)
      {
        const auto term = orient(r, axis, g, parts ? &(*parts)[RunningEnergy::LinkRadial] : nullptr,
                                 parts ? &(*parts)[RunningEnergy::LinkP2] : nullptr);
        energy += term.overlap ? overlapEnergy : term.energy;
        if (strain)
        {
          derivatives[idxC].gradient -= term.first;
          derivatives[terms[0]].gradient += term.second;
          derivatives[terms[1]].gradient -= term.second;
          Interactions::accumulateStrainDerivative(*strain,r,term.first);
          Interactions::accumulateStrainDerivative(*strain,axis,term.second);
        }
      }
    }
  }
  return energy;
}
} // namespace
