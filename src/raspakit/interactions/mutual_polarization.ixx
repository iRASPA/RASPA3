module;

export module interactions_mutual_polarization;

import std;
import double3;
import double3x3;
import atom;
import component;
import atom_dynamics;
import forcefield;
import simulationbox;

export namespace Interactions::Polarization
{
struct Solution
{
  // Worker-local view, valid until the next solve or release on this thread.
  std::span<const double3> moments;
  double energy{};
  std::size_t iterations{};
  double relativeResidual{};
};

// The caller supplies the complete permanent field. Only the induced-induced
// part of the variational functional contributes derivatives here.
Solution solve(const ForceField& ff, const SimulationBox& box, std::span<const Atom> atoms,
               std::span<const double3> field, std::span<const Component> components = {},
               std::span<AtomDynamics> dynamics = {},
               std::span<const double3x3> bases = {}, std::span<const double3> offsets = {},
               std::span<double> strain = {});

// Sample the last completed solve on the calling thread immediately after a step.
struct Statistics
{
  std::size_t solves{}, iterations{}, maximumIterations{};
  double lastRelativeResidual{};

  void addLastSolve() noexcept;
  void add(std::size_t count, double residual) noexcept
  {
    ++solves;
    iterations += count;
    maximumIterations = std::max(maximumIterations, count);
    lastRelativeResidual = residual;
  }
  double averageIterations() const
  {
    return solves ? static_cast<double>(iterations) / static_cast<double>(solves) : 0.0;
  }
};

void releaseWorkspace() noexcept;
}  // namespace Interactions::Polarization
