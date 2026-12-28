module;

module mc_moves_multi_trial_common;

import std;

import atom;
import running_energy;
import system;
import forcefield;
import mc_moves_electrostatics;
import interactions_intermolecular;
import interactions_framework_molecule;
import cbmc_multi_trial;
import cbmc_multi_trial_cpu;
import cbmc_multi_trial_device;
import spatial_decomposition_settings;

const CBMC::MultiTrialGrower& MC_Moves::multiTrialGrower(const System& system)
{
  // The device grower proposes rigid molecules on the system's CBMC device and forwards everything else to the
  // CPU grower itself; a system without a device uses the CPU grower directly.
  if (system.cbmcDevice != PairDevice::CPU) return CBMC::deviceMultiTrialGrower(system.cbmcDevice);
  return CBMC::cpuMultiTrialGrower();
}

MC_Moves::MultiTrialCorrection::MultiTrialCorrection(System& box, Mode mode, std::span<const Atom> old)
    : system(box), removed(old)
{
  // Deletion references are grown in the box without the old molecule. All other
  // trial weights use the current configuration as their common zero of energy.
  if (mode == Mode::Deletion)
  {
    evaluate({});
    baseline = difference.potentialEnergy();
  }
}

void MC_Moves::MultiTrialCorrection::evaluate(std::span<const Atom> trial)
{
  ++evaluations;
  difference = electrostatics.replace(system, trial, removed);
  // Regrowth and deletion references replace the same molecule, so their
  // tail change vanishes. All insertion candidates share one tail change,
  // as do the deletion baseline and the eventual committed deletion.
  if (trial.empty() == removed.empty()) return;
  if (!tail)
  {
    tail = Interactions::computeInterMolecularTailEnergyDifference(
               system.forceField, system.simulationBox, system.spanOfMoleculeAtoms(), trial, removed) +
           Interactions::computeFrameworkMoleculeTailEnergyDifference(
               system.forceField, system.simulationBox, system.spanOfFrameworkAtoms(), trial, removed);
  }
  difference += *tail;
}

CBMC::LongRangeCorrection MC_Moves::MultiTrialCorrection::weights()
{
  return [this](std::span<const Atom> trial)
  {
    if (!removed.empty() && trial.data() == removed.data() && trial.size() == removed.size()) return -baseline;
    evaluate(trial);
    return difference.potentialEnergy() - baseline;
  };
}

RunningEnergy MC_Moves::MultiTrialCorrection::accept(std::span<const Atom> selected)
{
  // A single evaluation already holds the chosen grow or the deletion baseline.
  // Otherwise the last candidate (possibly a reverse reference) owns the scratch arrays.
  if (evaluations != 1) evaluate(selected);
  electrostatics.accept(system);
  return difference;
}

void MC_Moves::MultiTrialCorrection::insertField(std::size_t component)
{
  electrostatics.insertField(system, component);
}

void MC_Moves::checkMultiTrialSupported(const System& system, std::string_view moveName)
{
  if (system.forceField.computePolarization && !system.forceField.usesEwaldFourier())
  {
    throw std::runtime_error(
        std::format("[{}]: multiple-try polarization requires full Ewald\n", moveName));
  }
}
