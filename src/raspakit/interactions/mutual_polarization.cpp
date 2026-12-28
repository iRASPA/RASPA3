module;

module interactions_mutual_polarization;

import std;
import atom;
import component;
import atom_dynamics;
import double3;
import double3x3;
import forcefield;
import simulationbox;
import interactions_polarization_operator;
import interactions_polarization_solver;

namespace Interactions::Polarization
{
namespace
{
thread_local Operator interaction;
thread_local Solver solver;
}  // namespace

void Statistics::addLastSolve() noexcept
{
  add(solver.iterations, solver.relativeResidual);
}

void releaseWorkspace() noexcept
{
  interaction = {};
  solver = {};
}

Solution solve(const ForceField& ff, const SimulationBox& box, std::span<const Atom> atoms,
               std::span<const double3> field, std::span<const Component> components,
               std::span<AtomDynamics> dynamics, std::span<const double3x3> bases,
               std::span<const double3> offsets, std::span<double> strain)
{
  ff.validatePolarization();
  if (!ff.mutualPolarization() || field.size() != atoms.size() ||
      (!dynamics.empty() && dynamics.size() != atoms.size()) || (!bases.empty() && offsets.size() != atoms.size()) ||
      bases.size() != strain.size())
    throw std::invalid_argument("Invalid mutual polarization model or array dimensions");
  interaction.prepare(ff, box, atoms, components);
  const auto& p = ff.settings.polarization;
  solver.solve(interaction, field, p.tolerance, p.maximumIterations);
  double energy{};
  for (auto i : interaction.active) energy -= 0.5 * double3::dot(solver.moments[i], field[i]);
  if (!dynamics.empty() || !bases.empty()) interaction.derivatives(solver.moments, dynamics, bases, offsets, strain);
  return {solver.moments, energy, solver.iterations, solver.relativeResidual};
}
}  // namespace Interactions::Polarization
