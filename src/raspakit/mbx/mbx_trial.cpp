module;

module mbx_trial;

import std;

import atom;
import component;
import randomnumbers;
import running_energy;
import system;
import units;
import mc_moves_acceptance;
import mc_moves_cputime;
import mc_moves_move_types;
import mbx_proposal_performance;
import mbx_state;

MBXTrial::MBXTrial(System& system, Move::Types move, std::size_t component, SwapBranch branch)
    : singleTest(system.mbxSingleTest(move, component)),
      system(system),
      move(move),
      component(component),
      stageOne(
          &system, move, [&] { return system.usesMBX() && !system.mbx.blockClassicalActive && !singleTest; },
          static_cast<int>(branch))
{
}

RunningEnergy MBXTrial::singleDifference(std::optional<std::size_t> replacedMolecule, std::span<const Atom> trial,
                                         const RunningEnergy& shortRange)
{
  return MC_Moves::timed(system, system.components[component], move, Move::Timing::MBX,
                         [&]
                         {
                           return system.mbxTrialDifference(component, replacedMolecule, trial, shortRange,
                                                            system.writeEnergyLog ? &terms : nullptr);
                         });
}

bool MBXTrial::accept(bool passed, RandomNumber& random, std::optional<std::size_t> replacedMolecule,
                      std::span<const Atom> trial, const RunningEnergy& shortRange, double classicalEnergyDifference,
                      RunningEnergy& energyDifference, double& acceptanceProbability)
{
  return stageOne.decision(passed) &&
         stageOne.secondDecision(system.acceptMBX(random, move, component, replacedMolecule, trial, shortRange,
                                                  classicalEnergyDifference, energyDifference,
                                                  system.writeEnergyLog ? &terms : nullptr, &acceptanceProbability));
}

std::span<const double> MBXTrial::logTerms() const
{
  return system.usesMBX() ? std::span<const double>(terms) : std::span<const double>{};
}

MBXVolumeTrial::MBXVolumeTrial(System& system, Move::Types move)
    : delayedAcceptance(system.usesMBX() && system.mbx.delayedAcceptance &&
                        system.mbx.volumeDelayedAcceptance.value_or(false)),
      system(system),
      move(move),
      stageOne(&system, move, [&] { return delayedAcceptance; })
{
  if (system.usesMBX() && (system.framework || system.hasExternalField))
    throw std::runtime_error("MBX volume moves require a framework-free box without an external field");
}

bool MBXVolumeTrial::accept(RandomNumber& random, double firstDraw, double energyDifference,
                            const RunningEnergy& oldEnergy, RunningEnergy& newEnergy, double& probability)
{
  MBXMCAcceleration& probe = system.mbx.acceleration;
  bool accepted = stageOne.decision(firstDraw < probability);
  if (probe.probing && !delayedAcceptance)
  {
    probe.probeDelta = energyDifference * Units::EnergyToKCalPerMol;
    probe.probeAcceptance = std::min(1.0, probability);
    probe.probeDraw = firstDraw;
  }
  if (accepted && delayedAcceptance)
  {
    // The first ratio already includes pressure work and the log-volume proposal Jacobian.
    newEnergy = MC_Moves::timed(system, move, Move::Timing::MBX,
                                [&] { return system.computeMBXEnergies(nullptr, logTerms()); });
    const double sampledDifference = newEnergy.potentialEnergy() - oldEnergy.potentialEnergy();
    const double correction = MC_Moves::boundedExp(-system.beta * (sampledDifference - energyDifference));
    std::array<std::size_t, 2>& counts = system.mbx.acceptance[std::to_underlying(move)];
    ++counts[0];
    const double secondDraw = random.uniform();
    accepted = stageOne.secondDecision(secondDraw < correction);
    if (accepted) ++counts[1];
    probability = std::min(1.0, probability) * std::min(1.0, correction);
    if (probe.probing)
    {
      probe.probeDelta = sampledDifference * Units::EnergyToKCalPerMol;
      probe.probeAcceptance = std::min(1.0, correction);
      probe.probeDraw = secondDraw;
    }
  }
  return accepted;
}

std::span<double> MBXVolumeTrial::logTerms()
{
  return system.writeEnergyLog && system.usesMBX() ? std::span<double>(terms) : std::span<double>{};
}
