module;

export module run_simulation;

import std;

import input_reader;
import system;
import energy_bias_grid;

/**
 * \brief Runs the simulation described by a parsed input file.
 *
 * Constructs the driver belonging to the simulation type in the input, restores it from the binary
 * restart file when the input asks for it, and runs it to completion. Which drivers have to reopen
 * their output files and rebuild their interpolation grids after such a restart is a property of the
 * drivers themselves, so that knowledge lives here rather than in each program that starts a run.
 *
 * The thread pool is initialized from the number of threads and the threading type in the input, so
 * callers do not have to do so themselves.
 *
 * \param inputReader The parsed input file. The driver takes over its systems.
 */
export void runSimulation(InputReader& inputReader);

/// What the input of a continued run says about the energy bias of one of its systems. The settings of the input
/// replace those of the checkpoint where the input has an energy-bias key ('specified'), and the choice of a
/// component where the component of the input makes one.
export struct EnergyBiasRestartOverride
{
  EnergyBiasSettings settings{};
  bool specified{false};
  std::vector<std::optional<bool>> componentEnabled{};
};

/// Gives the systems read from a binary restart the energy-bias settings of the input of the continued run.
/// 'replicasOfOneInput': the systems are the replicas (walkers, windows) that a driver made of the one system of
/// the input, which then stands for all of them; otherwise a system takes the settings of the input system of its
/// own index.
export void applyEnergyBiasRestartOverrides(std::span<System> systems,
                                            std::span<const EnergyBiasRestartOverride> overrides,
                                            bool replicasOfOneInput);
