module;

export module interactions_phast;

import std;
import atom;
import double3x3;
import forcefield;
import simulationbox;

export namespace Interactions
{
// Rigid charged framework, neutral monatomic guests. The returned energy excludes
// the empty framework. If requested, strain receives dU/dF at fixed fractional positions.
double phastInduction(const ForceField& ff, const SimulationBox& box, std::span<const Atom> host,
                      std::span<const Atom> guests, double3x3* strain = nullptr);

// A trial outside the positive definite domain is rejected. Old must be a subspan of guests.
std::optional<double> phastInductionDifference(const ForceField& ff, const SimulationBox& box,
                                               std::span<const Atom> host, std::span<const Atom> guests,
                                               std::span<const Atom> added, std::span<const Atom> old,
                                               double currentEnergy);
}  // namespace Interactions
