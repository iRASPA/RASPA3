module;

module reweighted_histogram;

import std;

import stringutils;
import finite_value;
import hardware_info;
import archive;
import graceful_shutdown;
import system;
import walker_ewald_workspace;
import interactions_ewald;
import framework;
import randomnumbers;
import input_reader;
import component;
import averages;
import property_loading;
import units;
import simulationbox;
import forcefield;
import vdwparameters;
import equation_of_states;
import energy_status;
import running_energy;
import atom;
import int3;
import double3;
import double3x3;
import property_lambda_probability_histogram;
import simulation_schedule;
import mc_moves;
import mc_moves_acceptance;
import mc_moves_cputime;
import mc_moves_statistics;
import mc_moves_parallel_tempering_swap;
import system_preparation;
import json;
import isotherm_bet;
import nitrogen_bet_setup;
import molecule;
import interactions_internal;
import mc_moves_move_types;

#include "internal/walker_barrier.inc"

// The analysis-property writers (RDFs, density grid, histograms, molecule properties) gate
// themselves on their own 'writeEvery'; a cycle argument of 0 forces the write (used for the
// final flush at the end of the run). The replica id keys the output filenames, so every replica
// writes its own set of files.
static void writeReplicaAnalysisOutputs(System& system, std::size_t replicaId, std::size_t cycle)
{
  if (system.propertyConventionalRadialDistributionFunction.has_value())
  {
    system.propertyConventionalRadialDistributionFunction->writeOutput(
        system.forceField, replicaId, system.simulationBox.volume, system.totalNumberOfPseudoAtoms, cycle);
  }
  if (system.propertyRadialDistributionFunction.has_value())
  {
    system.propertyRadialDistributionFunction->writeOutput(system.forceField, replicaId, system.simulationBox.volume,
                                                           system.totalNumberOfPseudoAtoms, cycle);
  }
  if (system.propertyDensityGrid.has_value())
  {
    system.propertyDensityGrid->writeOutput(replicaId, system.simulationBox, system.forceField, system.framework,
                                            system.components, cycle,
                                            system.spanOfFrameworkAtoms());
  }
  if (system.averageEnergyHistogram.has_value())
  {
    system.averageEnergyHistogram->writeOutput(replicaId, cycle);
  }
  if (system.averageNumberOfMoleculesHistogram.has_value())
  {
    system.averageNumberOfMoleculesHistogram->writeOutput(replicaId, system.components, cycle);
  }
  if (system.propertyMoleculeProperties.has_value())
  {
    system.propertyMoleculeProperties->writeOutput(replicaId, system.components, cycle);
  }
  // (sampled with the other properties of the replica, and written by the parallel-tempering driver only)
  if (system.propertyEndToEndACF.has_value())
  {
    system.propertyEndToEndACF->writeOutput(replicaId, system.components, cycle);
  }
  if (system.propertyMoleculeShape.has_value())
  {
    system.propertyMoleculeShape->writeOutput(replicaId, system.components, cycle);
  }
  if (system.propertyMoleculeBackbone.has_value())
  {
    system.propertyMoleculeBackbone->writeOutput(replicaId, system.components, cycle);
  }
  // sampled every cycle (System::sampleProperties) as in MonteCarlo, which writes it in writeSampledPropertiesMC
  if (system.propertyMSD.has_value())
  {
    system.propertyMSD->writeOutput(replicaId, system.components, cycle);
  }
}

// The template system must be one the reweighting analysis can describe. The sample of a replica is (N, U) with
// N the count of a single adsorbate and U the potential energy, and the reduced potential of a state is
// u_i = beta_i U - N ln(beta_i f_i); everything that this pair or that reduced potential does not carry is
// refused here, for the input reader and for the programmatic constructor alike.
//
// 'reweightsBeyondTheSample': a single state point that is reweighted to another temperature or pressure. Only a
// single state point whose results are written at that very state point needs no reduced potential at all.
static void validateReweightingTemplate(const System& system, std::span<const double> temperatures,
                                        std::size_t numberOfPressures, bool reweightsBeyondTheSample = false)
{
  if (system.components.empty())
  {
    throw std::runtime_error(
        "[ReweightedHistogram]: an adsorbate component is required (the reweighting histograms are collected over "
        "the molecule count of the first adsorbate)\n");
  }
  // the state points are (temperature, pressure) pairs: a chemical potential on a component would be
  // overwritten by the fugacity of each (the input reader refuses the keyword for this driver)
  for (const Component& component : system.components)
  {
    if (component.chemicalPotential.has_value())
    {
      throw std::runtime_error(std::format(
          "[ReweightedHistogram]: component '{}' has a chemical potential; the state points are given by "
          "pressures\n",
          component.name));
    }
  }
  // The replicas sample the grand-canonical Boltzmann distribution of their own state point. A transition-matrix
  // bias, or its macrostate bounds, makes it another distribution, which the reduced potential does not carry.
  if (system.tmmc.doTMMC)
  {
    throw std::runtime_error(
        "[ReweightedHistogram]: transition-matrix Monte Carlo ('UseBiasOnMacrostate', 'doTMMC') can not be combined "
        "with histogram reweighting: the samples have to be drawn from the unbiased grand-canonical ensemble\n");
  }
  // A reaction or an identity change turns molecules of the counted component into another one. The sample has
  // one count and one fugacity, and a reaction's own fractional molecules (their lambda is not looked at when a
  // sample is taken) would be binned at partial coupling as if they were whole.
  {
    auto probability = [&](Move::Types move)
    {
      double total = system.mc_moves_probabilities.getProbability(move);
      for (const Component& component : system.components)
      {
        total += component.mc_moves_probabilities.getProbability(move);
      }
      return total;
    };
    for (const Move::Types move :
         {Move::Types::ReactionCBMC, Move::Types::ReactionConventionalCFCMC, Move::Types::ReactionConventionalCBCFCMC,
          Move::Types::ReactionCFCMC, Move::Types::ReactionCBCFCMC, Move::Types::IdentityChangeCBMC})
    {
      if (probability(move) > 0.0)
      {
        throw std::runtime_error(std::format(
            "[ReweightedHistogram]: the move '{}' is not supported: the (N, U) samples carry the molecule count of "
            "one adsorbate at one fugacity, which a reaction or an identity change does not conserve\n",
            Move::moveNames[std::to_underlying(move)]));
      }
    }
    if (!system.reactions.list.empty())
    {
      throw std::runtime_error(
          "[ReweightedHistogram]: reactions are not supported: the (N, U) samples carry the molecule count of one "
          "adsorbate at one fugacity\n");
    }
  }
  // Across state points the reduced potential carries the molecule count of the adsorbate only: a second
  // swappable component would need its own -N_1 ln(beta f_1), whose fugacity changes along the ladder.
  // The same holds for one state point that is reweighted to another: a programmatic run of a single state with
  // a reweighting range passed these checks, and a binary mixture, or a system without an insertion move, was
  // then reweighted along the pressure with N_0 ln(beta f_0) alone.
  const bool severalStatePoints = temperatures.size() * numberOfPressures > 1uz || reweightsBeyondTheSample;
  const std::size_t numberOfSwappable = static_cast<std::size_t>(
      std::ranges::count_if(system.components, [](const Component& component) { return component.swappable; }));
  if (severalStatePoints && numberOfSwappable > 1uz)
  {
    throw std::runtime_error(std::format(
        "[ReweightedHistogram]: {} swappable components were given; the (N, U) samples record the molecule count of "
        "the first adsorbate only, so a ladder of state points can only be reweighted for a single adsorbate\n",
        numberOfSwappable));
  }
  // A pair or a group swap inserts the counted molecule together with others, at the activity of the pair or
  // the group: the sample has one count and one fugacity. Their fractional molecules are not carried by the
  // configuration swaps either, which refuse every exchange of such a system: a homodimer group
  // ('GroupComponents': [0, 0]) is a single swappable component, passed the checks above, and ran its ladder
  // without one accepted swap.
  for (const Component& component : system.components)
  {
    for (const Move::Types move : {Move::Types::PairSwap, Move::Types::PairSwapCBMC, Move::Types::PairSwapCFCMC,
                                   Move::Types::PairSwapCBCFCMC, Move::Types::GroupSwap, Move::Types::GroupSwapCBMC,
                                   Move::Types::GroupSwapCFCMC, Move::Types::GroupSwapCBCFCMC})
    {
      if (component.mc_moves_probabilities.getProbability(move) > 0.0)
      {
        throw std::runtime_error(std::format(
            "[ReweightedHistogram]: the move '{}' of component '{}' is not supported: the (N, U) samples carry the "
            "molecule count of one adsorbate at its own fugacity, not that of a pair or a group\n",
            Move::moveNames[std::to_underlying(move)], component.name));
      }
    }
  }
  // A fractional molecule pinned at a lambda (thermodynamic integration) is never decoupled, and a sample is
  // taken at lambda = 0 only: the run ended without one.
  for (const Component& component : system.components)
  {
    if (component.fixedLambdaBin.has_value())
    {
      throw std::runtime_error(std::format(
          "[ReweightedHistogram]: component '{}' has a fixed lambda ('LambdaBinIndex', 'ThermodynamicIntegration'); "
          "the (N, U) samples are taken with the fractional molecules decoupled, which a pinned one never is\n",
          component.name));
    }
  }
  for (const VDWParameters& parameter : system.forceField.data)
  {
    if (parameter.type == VDWParameters::Type::FeynmannHibbs)
    {
      throw std::runtime_error(
          std::format("[ReweightedHistogram]: temperature-dependent potentials (Feynman-Hibbs) are not "
                      "compatible with histogram reweighting (a sampled energy U(x) is reused at all "
                      "temperatures)\n"));
    }
  }
  if (system.framework && system.framework->hasMobileAtoms() && !system.hasBondDipoles() && !system.usesLivePolarization())
    throw std::runtime_error("[ReweightedHistogram]: mobile frameworks require BondDipoles or Ewald polarization\n");
  // Volume moves make V a sampled variable: the (N, U) sample does not record it, the reduced potential lacks
  // beta P V - N ln V, and the bulk coexistence analysis would take one replica's final volume for all.
  for (const auto& [move, name] : {std::pair{Move::Types::VolumeChange, "VolumeMoveProbability"},
                                   std::pair{Move::Types::AnisotropicVolumeChange, "AnisotropicVolumeMoveProbability"}})
  {
    if (system.mc_moves_probabilities.getProbability(move) > 0.0)
    {
      throw std::runtime_error(std::format(
          "[ReweightedHistogram]: '{}' is not supported: histogram reweighting is done in the grand-canonical "
          "ensemble at fixed volume\n",
          name));
    }
  }

  // the counted component is the adsorbate, which extra-framework cations of a fixed number may precede
  const Component& component = system.components[system.tmmcComponent()];
  const bool changesTheMoleculeCount = std::ranges::any_of(
      std::array{Move::Types::Swap, Move::Types::SwapCBMC, Move::Types::SwapCFCMC, Move::Types::SwapCBCFCMC,
                 Move::Types::SwapMultiTrialCBMC},
      [&](Move::Types move) { return component.mc_moves_probabilities.getProbability(move) > 0.0; });
  if (severalStatePoints && (!component.swappable || !changesTheMoleculeCount))
  {
    throw std::runtime_error(std::format(
        "[ReweightedHistogram]: component '{}' needs an insertion/deletion move ('SwapProbability', "
        "'CFCMC_SwapProbability' or 'CFCMC_CBMC_SwapProbability'): without one the molecule "
        "count never changes and the pressure ladder has nothing to reweight\n",
        component.name));
  }

  // (A flexible adsorbate across temperatures: the activity it is sampled at contains its intramolecular
  // configuration integral q(beta), which 'Preparation::prepareIdealGasReferences' computes for the sampled and the
  // reweighted temperatures when the replicas are made.)
}

// The numbers of the run itself, for the input reader and the programmatic constructor alike: the block count
// sizes the per-block histograms (zero blocks wrote past the end of an empty one), and a state point enters
// the reduced potentials through ln(beta f) (a zero pressure gave -inf, and 0 * -inf for the empty box).
static void validateReweightingRun(std::size_t numberOfBlocks, std::span<const double> temperatures,
                                   std::span<const double> pressures, std::span<const double> reweightingTemperatures,
                                   std::pair<double, double> reweightingPressureRange,
                                   std::size_t reweightingNumberOfPressures)
{
  if (numberOfBlocks == 0uz)
  {
    throw std::runtime_error("[ReweightedHistogram]: 'NumberOfBlocks' must be at least 1\n");
  }
  // (the input reader checks both for the keywords it reads; a range given the wrong way round was reweighted to
  // its first pressure alone without a word, and no pressures left the isotherms without a point)
  if (reweightingNumberOfPressures == 0uz)
  {
    throw std::runtime_error("[ReweightedHistogram]: the number of reweighting pressures must be at least 1\n");
  }
  if (reweightingPressureRange.second < reweightingPressureRange.first)
  {
    throw std::runtime_error(std::format(
        "[ReweightedHistogram]: the reweighting pressure range [{}, {}] must run from its lowest to its highest "
        "pressure\n",
        reweightingPressureRange.first, reweightingPressureRange.second));
  }
  auto requirePositive = [](std::span<const double> values, std::string_view what)
  {
    for (const double value : values)
    {
      if (!(value > 0.0) || !(value < 1e300))
      {
        throw std::runtime_error(
            std::format("[ReweightedHistogram]: {} must be positive and finite (got {})\n", what, value));
      }
    }
  };
  requirePositive(temperatures, "every temperature of the ladder");
  requirePositive(pressures, "every pressure of the ladder");
  requirePositive(reweightingTemperatures, "every reweighting temperature");
  requirePositive(std::array{reweightingPressureRange.first, reweightingPressureRange.second},
                  "the reweighting pressure range");
}

// The intramolecular energy of the fractional molecules. At lambda = 0 a fractional molecule has no
// intermolecular interactions, but its bonded terms (and its intramolecular pairs) are not scaled by lambda and
// are inside runningEnergies: the configuration is then one of N molecules plus an ideal-gas molecule, whose
// energy does not belong to the N-molecule state the sample is recorded for.
static double fractionalMoleculesIntraEnergy(const System& system)
{
  double energy = 0.0;
  std::size_t index = 0uz;
  for (std::size_t componentId = 0; componentId < system.components.size(); ++componentId)
  {
    const std::size_t numberOfFractional = system.numberOfFractionalMoleculesPerComponent[componentId];
    if (numberOfFractional > 0uz)
    {
      // the fractional molecules occupy the first slots of their component
      const std::span<const Molecule> fractional{&system.moleculeData[index], numberOfFractional};
      energy += Interactions::computeIntraMolecularEnergy(system.forceField, system.simulationBox,
                                                          system.components[componentId].intraMolecularPotentials,
                                                          fractional, system.spanOfMoleculeAtoms())
                    .potentialEnergy();
    }
    index += system.numberOfMoleculesPerComponent[componentId];
  }
  return energy;
}

// the samples of a run with a fractional molecule are merged every so many cycles, in energy cells of this many kT
static constexpr std::size_t mergeSamplesEvery{100uz};
static constexpr double mergeEnergyCellWidth{0.1};

static bool hasAnyFractionalMolecule(const System& system)
{
  return std::ranges::any_of(system.components,
                             [](const Component& component) { return component.hasFractionalMolecule; });
}

// Every lambda coordinate of the component has to be at bin 0: besides the GC fractional molecule a component may
// carry pair-swap, group-swap, or Gibbs fractional molecules with their own lambda histograms (an unused histogram
// stays at bin 0).
static bool fractionalMoleculesAreDecoupled(const System& system)
{
  return std::ranges::all_of(
      system.components,
      [](const Component& component)
      {
        return !component.hasFractionalMolecule ||
               (component.lambdaGC.currentBin == 0uz && component.lambdaPairSwap.currentBin == 0uz &&
                component.lambdaPairSwapCB.currentBin == 0uz && component.lambdaGroupSwap.currentBin == 0uz &&
                component.lambdaGroupSwapCB.currentBin == 0uz && component.lambdaGibbs.currentBin == 0uz);
      });
}

ReweightedHistogram::ReweightedHistogram(InputReader& reader)
    : random(reader.randomSeed),
      numberOfProductionCycles(reader.numberOfProductionCycles),
      numberOfPreInitializationCycles(reader.numberOfPreInitializationCycles),
      numberOfInitializationCycles(reader.numberOfInitializationCycles),
      numberOfEquilibrationCycles(reader.numberOfEquilibrationCycles),
      automaticEquilibration(reader.automaticEquilibration),
      wham(reader.wham),
      printEvery(std::max(1uz, reader.printEvery)),
      optimizeMCMovesEvery(std::max(1uz, reader.optimizeMCMovesEvery)),
      rescaleWangLandauEvery(std::max(1uz, reader.rescaleWangLandauEvery)),
      writeBinaryRestartEvery(reader.writeBinaryRestartEvery),
      numberOfBlocks(reader.numberOfBlocks),
      parallelTemperingSwapEvery(reader.parallelTemperingSwapEvery),
      sampleReweightingEvery(std::max(1uz, reader.sampleReweightingEvery)),
      reweightingTemperatures(reader.reweightingTemperatures),
      reweightingNumberOfPressures(reader.reweightingNumberOfPressures),
      whamTolerance(reader.whamTolerance),
      whamMaximumIterations(reader.whamMaximumIterations),
      betScoutMaximumCycles(reader.betScoutMaximumCycles),
      computeBET(reader.computeBET),
      autoExternalPressures(reader.autoExternalPressures),
      autoReweightingPressureRange(reader.autoReweightingPressureRange),
      autoMacroStateMaximum(reader.autoMacroStateMaximum),
      temperatures(reader.parallelTemperingTemperatures),
      pressures(reader.parallelTemperingPressures),
      numberOfTemperatures(temperatures.size()),
      numberOfPressures(pressures.size()),
      numberOfReplicas(numberOfTemperatures * numberOfPressures)
{
  System templateSystem = std::move(reader.systems.front());
  reader.systems.clear();

  // On a binary restart the restart file carries everything built below: the scouted pressure plan and
  // filling ceiling, the pressure ladder, the reweighting span and the replicas themselves. The Henry and
  // occupancy scouts are minutes of GCMC whose only product the restart file would then overwrite, and a
  // ladder placed by the scout is not there to validate before the file is read.
  if (reader.restartFromBinary)
  {
    systems.push_back(std::move(templateSystem));
    return;
  }

  if (temperatures.empty())
  {
    temperatures.push_back(templateSystem.temperature);
  }
  // an automatic pressure ladder ('ExternalPressures': 'auto') is a ladder of several pressures
  validateReweightingTemplate(templateSystem, temperatures, autoExternalPressures ? 2uz : pressures.size());

  if (autoExternalPressures || autoReweightingPressureRange || autoMacroStateMaximum)
  {
    NitrogenBETAutoSetupResult betSetup =
        applyNitrogenBETAutoSetup(templateSystem, temperatures.front(), random.seed, reader.numberOfThreads,
                                  betScoutMaximumCycles,
                                  autoExternalPressures || autoReweightingPressureRange, autoMacroStateMaximum, false,
                                  wham.vaporRoot, wham.optimizeLambda);
    nitrogenBETPressurePlan = std::move(betSetup.pressurePlan);
    nitrogenBETFillingCeiling = std::move(betSetup.fillingCeiling);
    if (autoExternalPressures && nitrogenBETPressurePlan.has_value())
    {
      if (reader.whamNumberOfPressures)
        nitrogenBETPressurePlan->sizeWHAMLadder(*reader.whamNumberOfPressures, templateSystem.tmmc.maxMacrostate);
      pressures = nitrogenBETPressurePlan->samplingPressures;
    }
    if (autoReweightingPressureRange && nitrogenBETPressurePlan.has_value())
    {
      reweightingPressureRange =
          std::make_pair(nitrogenBETPressurePlan->lowestPressure, nitrogenBETPressurePlan->highestPressure);
      if (!reader.reweightingNumberOfPressuresSpecified)
      {
        reweightingNumberOfPressures = nitrogenBETPressurePlan->whamReweightingNumberOfPressures;
      }
    }
  }

  numberOfTemperatures = temperatures.size();
  numberOfPressures = pressures.size();
  numberOfReplicas = numberOfTemperatures * numberOfPressures;

  if (temperatures.empty() || pressures.empty())
  {
    throw std::runtime_error(
        "[ReweightedHistogram]: a non-empty temperature ladder and pressure ladder are required\n");
  }
  if (numberOfReplicas < 2)
  {
    throw std::runtime_error(
        "[ReweightedHistogram]: at least two (temperature, pressure) grid points are required\n");
  }

  if (reweightingTemperatures.empty())
  {
    reweightingTemperatures = temperatures;
  }
  if (!autoReweightingPressureRange)
  {
    reweightingPressureRange =
        reader.reweightingPressureRange.value_or(std::make_pair(pressures.front(), pressures.back()));
  }

  validateReweightingRun(numberOfBlocks, temperatures, pressures, reweightingTemperatures, reweightingPressureRange,
                         reweightingNumberOfPressures);

  initializeReplicas(std::move(templateSystem));
  numberOfStepsPerCycle = std::max(1uz, systems.front().tmmc.maxMacrostate);
}

ReweightedHistogram::ReweightedHistogram(System templateSystem, std::vector<double> temperatures_,
                                         std::vector<double> pressures_, ReweightedHistogramParameters parameters)
    : random(parameters.randomSeed),
      numberOfProductionCycles(parameters.numberOfProductionCycles),
      numberOfPreInitializationCycles(parameters.numberOfPreInitializationCycles),
      numberOfInitializationCycles(parameters.numberOfInitializationCycles),
      numberOfEquilibrationCycles(parameters.numberOfEquilibrationCycles),
      automaticEquilibration(parameters.automaticEquilibration),
      wham(parameters.wham),
      printEvery(std::max(1uz, parameters.printEvery)),
      optimizeMCMovesEvery(std::max(1uz, parameters.optimizeMCMovesEvery)),
      rescaleWangLandauEvery(std::max(1uz, parameters.rescaleWangLandauEvery)),
      writeBinaryRestartEvery(parameters.writeBinaryRestartEvery),
      numberOfBlocks(parameters.numberOfBlocks),
      parallelTemperingSwapEvery(parameters.parallelTemperingSwapEvery),
      sampleReweightingEvery(std::max(1uz, parameters.sampleReweightingEvery)),
      reweightingTemperatures(std::move(parameters.reweightingTemperatures)),
      reweightingNumberOfPressures(parameters.reweightingNumberOfPressures),
      whamTolerance(parameters.whamTolerance),
      whamMaximumIterations(parameters.whamMaximumIterations),
      betScoutMaximumCycles(parameters.betScoutMaximumCycles),
      computeBET(parameters.computeBET),
      temperatures(std::move(temperatures_)),
      pressures(std::move(pressures_)),
      numberOfTemperatures(temperatures.size()),
      numberOfPressures(pressures.size()),
      numberOfReplicas(numberOfTemperatures * numberOfPressures)
{
  if (temperatures.empty() || pressures.empty())
  {
    throw std::runtime_error(
        "[ReweightedHistogram]: a non-empty temperature ladder and pressure ladder are required\n");
  }

  if (reweightingTemperatures.empty())
  {
    reweightingTemperatures = temperatures;
  }
  reweightingPressureRange =
      parameters.reweightingPressureRange.value_or(std::make_pair(pressures.front(), pressures.back()));
  const bool reweightsBeyondTheSample =
      std::ranges::any_of(reweightingTemperatures, [&](double T) { return T != temperatures.front(); }) ||
      reweightingPressureRange.first != pressures.front() || reweightingPressureRange.second != pressures.front();
  validateReweightingTemplate(templateSystem, temperatures, pressures.size(), reweightsBeyondTheSample);

  validateReweightingRun(numberOfBlocks, temperatures, pressures, reweightingTemperatures, reweightingPressureRange,
                         reweightingNumberOfPressures);

  initializeReplicas(std::move(templateSystem));
  numberOfStepsPerCycle = std::max(1uz, systems.front().tmmc.maxMacrostate);
}

static std::size_t lambdaMatrixBins(const System& system)
{
  const auto id = system.tmmcComponent();
  const auto& component = system.components[id];
  const auto& moves = component.mc_moves_probabilities;
  if (!system.lambdaWangLandauIsActive(id) || component.lambdaGC.numberOfSamplePoints < 2uz ||
      (moves.getProbability(Move::Types::SwapCFCMC) == 0.0 && moves.getProbability(Move::Types::SwapCBCFCMC) == 0.0))
    return 0uz;
  return component.lambdaGC.numberOfSamplePoints;
}

void WHAMLambdaMatrix::record(const MC_Moves::LambdaTrial& trial, std::vector<double>& bias)
{
  if (!trial.direction) return;
  auto& direction = trial.direction > 0 ? links[trial.bin].forward
                                        : links[(trial.bin + links.size() - 1) % links.size()].reverse;
  ++direction.trials;
  direction.sum += trial.probability;
  direction.maximum = std::max(direction.maximum, trial.probability);
  if (++attempts % (16uz * links.size()) == 0uz) update(bias);
}

// The right bias visits the two ends of a link equally often. When one end has more than twice the visits of the
// other, the bias is wrong, and the means of the link are those of a short first contact: a growing fractional
// molecule fits only in rare places, and forty attempts that missed them all gave a mean of 1e-9 where a million gave
// 0.04. The bias that followed held the replica in the one bin for good, where nothing could correct the mean.
bool WHAMLambdaMatrix::measured(std::size_t link, double support) const
{
  const auto n = links.size();
  auto visits = [&](std::size_t i) { return links[i].forward.trials + links[(i + n - 1) % n].reverse.trials; };
  const auto [fewer, more] = std::minmax({visits(link), visits((link + 1) % n)});
  return links[link].support() >= support && more <= 2uz * fewer;
}

// Both proposals have probability 1/2, including at the insertion/deletion seam.
// Conditional directional means therefore give B[j]-B[i] = log(Pji/Pij).
// Project onto a periodic potential by weighted least squares. With a missing
// edge, absorb the closure error there, preserving every measured slope.
void WHAMLambdaMatrix::update(std::vector<double>& bias) const
{
  const auto n = links.size();
  std::vector<double> delta(n);
  double closure = 0.0, resistance = 0.0;
  std::size_t missing = 0;
  auto visits = [&](std::size_t i)
  { return links[i].forward.trials + links[(i + n - 1) % n].reverse.trials; };
  for (std::size_t i = 0; i < n; ++i)
  {
    const auto& link = links[i];
    const auto j = (i + 1) % n;
    if (measured(i, 2.0))
    {
      auto logMean = [](const Direction& d) { return std::log(d.sum) - std::log(static_cast<double>(d.trials)); };
      delta[i] = logMean(link.reverse) - logMean(link.forward) - (bias[j] - bias[i]);
      resistance += 1.0 / link.support();
    }
    else
    {
      // Until measured, favor the less visited side of the edge.
      ++missing;
      delta[i] = std::clamp(std::log((1.0 + static_cast<double>(visits(i))) /
                                     (1.0 + static_cast<double>(visits(j)))), -1.0, 1.0);
    }
    closure += delta[i];
  }

  double change = 0.0;
  for (std::size_t i = 0; i < n; ++i)
  {
    const double share = missing ? (measured(i, 2.0) ? 0.0 : 1.0 / static_cast<double>(missing))
                                 : 1.0 / (links[i].support() * resistance);
    const double step = delta[i] - closure * share;
    delta[i] = change;
    change += step;
  }
  // Limit the change of any barrier in one update, even on first contact.
  const auto [low, high] = std::ranges::minmax(delta);
  const double scale = 2.0 / std::max(2.0, high - low);
  for (std::size_t i = 0; i < n; ++i) bias[i] += scale * delta[i];
  const double minimum = std::ranges::min(bias);
  for (double& value : bias) value -= minimum;
}

void WHAMLambdaMatrix::check(const std::vector<double>& bias)
{
  // A spanning chain suffices. At very low fugacity the wrap can be
  // unobservable even when every interior increment is well determined.
  const auto n = links.size();
  std::vector<std::size_t> visits(n);
  const bool baseline = !previousBias.empty();
  bool covered = true;
  std::size_t added = 0;
  double low = 0.0, high = 0.0;
  std::size_t supported = 0;
  for (std::size_t i = 0; i < n; ++i)
  {
    const auto& link = links[i];
    if (measured(i, 16.0) && std::min(link.forward.trials, link.reverse.trials) >= 32uz) ++supported;
    visits[i] = link.forward.trials + links[(i + n - 1) % n].reverse.trials;
    if (baseline)
    {
      const auto fresh = visits[i] - previousVisits[i];
      added += fresh;
      if (fresh < 4uz) covered = false;
      const auto shift = bias[i] - previousBias[i];
      low = i ? std::min(low, shift) : shift;
      high = i ? std::max(high, shift) : shift;
    }
  }
  drift = high - low;
  const bool stable = baseline && supported >= n - 1 && drift <= 0.25;
  // A short loading interval can contain fewer proposals than one matrix
  // update. Accumulate until there is fresh evidence across the chain.
  if (stable && (!covered || added < 16uz * n))
  {
    if (!added) stableChecks = 0;
    return;
  }
  stableChecks = stable ? stableChecks + 1 : 0uz;
  previousBias = bias;
  previousVisits = std::move(visits);
}

void ReweightedHistogram::initializeReplicas(System templateSystem)
{
  wham.validateTargets(computeBET, templateSystem.framework.has_value(), temperatures, reweightingTemperatures);
  if (wham.automaticProduction && (numberOfBlocks < 3uz || numberOfProductionCycles / numberOfBlocks < 2uz))
    throw std::runtime_error("WHAM automatic production needs at least three blocks and two cycles per block");
  const auto id = templateSystem.tmmcComponent();
  const auto& probe = templateSystem.components[id];
  if (wham.targetRelativeBETAreaError) requireBETProbeProperties(probe);
  if (computeBET && wham.optimizeLambda && probe.hasFractionalMolecule && templateSystem.usesGCLambda(id) &&
      templateSystem.gcFractionalMoleculeIsActive(id) && vdwOnlyProbe(templateSystem))
  {
    initializeVDWProbeGrid(templateSystem);
    auto& matrix = templateSystem.tmmc;
    if (!matrix.lambdaGrid.empty())
    {
      matrix.numberOfLambdaBins = matrix.lambdaGrid.size();
      const auto molecule = templateSystem.indexOfFractionalMoleculeForMove(Move::Types::SwapCBCFCMC, id);
      for (auto& atom : templateSystem.spanOfMolecule(id, molecule))
        atom.setScaling(matrix.lambdaGrid.at(probe.lambdaGC.currentBin));
      templateSystem.computeTailCorrectionCounts();
      templateSystem.invalidateCellList();
    }
  }
  if (numberOfReplicas > 1) templateSystem.fixedFrameworkStoredEik.freezeFramework();
  systems.reserve(numberOfReplicas);
  for (std::size_t replicaId = 0; replicaId + 1 < numberOfReplicas; ++replicaId)
  {
    systems.push_back(templateSystem);
  }
  systems.push_back(std::move(templateSystem));

  if (const auto bins = lambdaMatrixBins(systems.front()); wham.transitionMatrixLambda && bins)
    lambdaMatrices.assign(numberOfReplicas, WHAMLambdaMatrix(bins));

  randoms.reserve(numberOfReplicas);
  for (std::size_t temperatureIndex = 0; temperatureIndex < numberOfTemperatures; ++temperatureIndex)
  {
    for (std::size_t pressureIndex = 0; pressureIndex < numberOfPressures; ++pressureIndex)
    {
      const std::size_t replicaId = replicaIndex(temperatureIndex, pressureIndex);
      System& system = systems[replicaId];
      const double T = temperatures[temperatureIndex];
      const double P = pressures[pressureIndex];

      system.temperature = T;
      system.beta = 1.0 / (Units::KB * T);

      if (system.forceField.temperature != T)
      {
        system.forceField.temperature = T;
        system.forceField.preComputeDerivedParameters();
        system.forceField.preComputePotentialShift();
        system.forceField.preComputeTailCorrection();
      }

      pinSystemPengRobinsonPressure(system, P, wham.vaporRoot);
      // the log partition functions given as species, at the replica temperature
      for (Component& component : system.components) component.updateLnPartitionFunction(T);

      randoms.emplace_back(random.seed + replicaId + 1);
    }
  }

  // What belongs to the temperature of each replica, and of each temperature that is reweighted to: a flexible
  // molecule is sampled at the activity beta f / q(beta), with q its intramolecular configuration integral (see
  // 'Preparation::idealGasReferences'). The reduced potentials and the configuration swaps need it across
  // temperatures. With it, the conformations of the isolated molecules at the temperature of each replica.
  reweightingLogNormalization = Preparation::prepareReplicas(
      systems, {.ladderTemperatures = temperatures,
                .otherTemperatures = reweightingTemperatures})[systems.front().tmmcComponent()];

  reweightingSamples.resize(numberOfReplicas);
  for (std::vector<Sample>& samples : reweightingSamples)
  {
    samples.reserve(numberOfProductionCycles / sampleReweightingEvery + 1uz);
  }

  stepsPerReplica.assign(numberOfReplicas, 0uz);
  swapAttemptsPerTemperaturePair.assign(numberOfTemperatures > 0uz ? numberOfTemperatures - 1uz : 0uz, 0uz);
  swapAcceptedPerTemperaturePair.assign(numberOfTemperatures > 0uz ? numberOfTemperatures - 1uz : 0uz, 0uz);
  swapAttemptsPerPressurePair.assign(numberOfPressures > 0uz ? numberOfPressures - 1uz : 0uz, 0uz);
  swapAcceptedPerPressurePair.assign(numberOfPressures > 0uz ? numberOfPressures - 1uz : 0uz, 0uz);
}

void ReweightedHistogram::run()
{
  Interactions::ElectrostaticScratchScope scratchScope;
  setup();
  runStage(SimulationStage::PreInitialization, numberOfPreInitializationCycles);
  runStage(SimulationStage::Initialization, numberOfInitializationCycles);
  runStage(SimulationStage::Equilibration, numberOfEquilibrationCycles);
  runStage(SimulationStage::Production, numberOfProductionCycles);
  output();
}

namespace
{
constexpr std::size_t loadingSubblocks = 8;
std::size_t loadingInterval(std::size_t rescale) { return std::max(64uz, rescale); }

// The checkpoint already stores the equilibration report and partial sums.
// Older checkpoints always used one overlap interval per loading batch.
std::size_t loadingBatchCycles(const nlohmann::json& report, std::size_t interval)
{
  if (!report.contains("loadingBatchCycles")) return interval;
  const auto cycles = report.at("loadingBatchCycles").get<std::size_t>();
  const auto multiple = cycles / interval;
  if (cycles % interval || !std::has_single_bit(multiple) || multiple > 8uz)
    throw std::runtime_error("Invalid WHAM loading batch duration in restart");
  return cycles;
}

struct LoadingRange
{
  std::size_t low{std::numeric_limits<std::size_t>::max()}, high{0};
  void add(std::size_t n)
  {
    low = std::min(low, n);
    high = std::max(high, n);
  }
  std::size_t gap(const LoadingRange& other) const
  {
    const auto left = std::min(high, other.high);
    const auto right = std::max(low, other.low);
    return right > left ? right - left : 0uz;
  }
};

struct LadderLoading
{
  LoadingRange range;
  double count{}, mean{}, variance{};
  explicit LadderLoading(const std::vector<std::size_t>& histogram)
  {
    for (std::size_t n = 0; n < histogram.size(); ++n)
    {
      if (!histogram[n]) continue;
      range.add(n);
      const double weight = static_cast<double>(histogram[n]);
      count += weight;
      const double delta = static_cast<double>(n) - mean;
      mean += delta * weight / count;
      variance += weight * delta * (static_cast<double>(n) - mean);
    }
    if (count > 0) variance = std::max(0.0, variance / count);
  }
};

std::vector<double> placePressureLadder(const std::vector<double>& pressures, const std::vector<double>& distance)
{
  const auto numberOfPressures = pressures.size();
  auto next = pressures;
  for (std::size_t i = 1; i + 1 < numberOfPressures; ++i)
  {
    const double target = distance.back() * static_cast<double>(i) / static_cast<double>(numberOfPressures - 1);
    const auto j = static_cast<std::size_t>(std::ranges::lower_bound(distance, target) - distance.begin());
    const double fraction = (target - distance[j - 1]) / (distance[j] - distance[j - 1]);
    const double proposed = std::lerp(std::log(pressures[j - 1]), std::log(pressures[j]), fraction);
    // Retain a quarter of the starting log-pressure spacing against noisy rates.
    next[i] = std::exp(std::lerp(std::log(pressures[i]), proposed, 0.75));
  }
  // Preserve the Fisher ladder's spacing bound. Nearly perfect acceptance in
  // a dilute stretch of a short warm-up must not open a new bottleneck there.
  const double maxGap = nitrogenBETMaxLogSpacingMultiplier * (std::log(next.back()) - std::log(next.front())) /
                        static_cast<double>(next.size() - 1);
  for (std::size_t i = 1; i + 1 < next.size(); ++i)
    next[i] = std::exp(std::min(std::log(next[i]), std::log(next[i - 1]) + maxGap));
  for (std::size_t i = next.size() - 2; i > 0; --i)
    next[i] = std::exp(std::max(std::log(next[i]), std::log(next[i + 1]) - maxGap));
  for (std::size_t i = 1; i < next.size(); ++i)
    if (!(next[i] > next[i - 1])) return pressures;
  return next;
}

void recordLoading(std::vector<std::size_t>& histogram, const System& system)
{
  const auto n = system.numberOfIntegerMoleculesPerComponent[system.tmmcComponent()];
  if (histogram.size() <= n) histogram.resize(n + 1uz);
  ++histogram[n];
}

constexpr std::size_t maximumLadderMoves = 8;
// Below this overlap of the loadings of two neighbors, the distance between their means counts as well.
constexpr double separationWeightingThreshold = 0.02;

// Before Wang-Landau sampling starts, intermediate CFCMC replicas can still
// be filling even if the top replica has reached the scout loading.
bool deferInitialLadderAdjustment(const ReweightedHistogram& simulation)
{
  return simulation.automaticEquilibration &&
         std::ranges::any_of(simulation.systems, [](const System& system)
                             { return system.lambdaWangLandauIsActive(system.tmmcComponent()); });
}
}  // namespace

// Called with all workers parked. Cycle zero is the post-warmup estimate.
// Subsequent checks use disjoint intervals, even when the ladder stays fixed.
void ReweightedHistogram::refinePressureLadder(std::size_t cycle)
{
  if (simulationStage == SimulationStage::Production || numberOfTemperatures != 1uz || numberOfPressures < 2uz) return;
  const bool adaptive = wham.adaptiveLadder && autoExternalPressures && numberOfPressures >= 3uz;
  if (!cycle && !adaptive) return;
  if (!numberOfEquilibrationCycles)
  {
    std::print(stream, "Pressure ladder refinement skipped because there are no equilibration cycles.\n");
    return;
  }
  auto attempts = swapAttemptsPerPressurePair;
  auto accepted = swapAcceptedPerPressurePair;
  auto& initialization = outputJson["initialization"];
  auto& equilibration = outputJson["output"]["equilibration"];
  auto& history = initialization["ladderRefinements"];
  if (history.is_null())
  {
    history = nlohmann::json::array();
    // Seed the history with the initial ladder adjustment.
    if (initialization.contains("ladderRefinement"))
    {
      auto first = initialization.at("ladderRefinement");
      first["cycle"] = 0uz;
      first["newPressures"] = first.at("pressures");
      first["pressures"] = first.at("initialPressures");
      history.push_back(std::move(first));
    }
  }
  if (!cycle && !history.empty()) return;
  if (!cycle && deferInitialLadderAdjustment(*this))
  {
    std::print(stream, "Pressure ladder refinement deferred until CFCMC equilibration.\n");
    return;
  }
  std::optional<double> previousTop;
  if (!cycle && initialization.contains("ladderWarmup"))
  {
    const auto& warmup = initialization.at("ladderWarmup");
    if (warmup.contains("topLoading")) previousTop = warmup.at("topLoading").get<double>();
    for (std::size_t i = 0; i < attempts.size(); ++i)
    {
      attempts[i] -= warmup.at("attempts").at(i).get<std::size_t>();
      accepted[i] -= warmup.at("accepted").at(i).get<std::size_t>();
    }
  }
  if (cycle)
  {
    if (equilibration.contains("lastOverlap"))
    {
      const auto& previous = equilibration.at("lastOverlap");
      if (previous.contains("topLoading")) previousTop = previous.at("topLoading").get<double>();
    }
    if (!lastPairAttempts.empty())
      for (std::size_t i = 0; i < attempts.size(); ++i)
      {
        attempts[i] -= lastPairAttempts[i];
        accepted[i] -= lastPairAccepted[i];
      }
    lastPairAttempts = swapAttemptsPerPressurePair;
    lastPairAccepted = swapAcceptedPerPressurePair;
  }

  constexpr std::size_t minimumAttempts = 32;
  constexpr double minimumOverlap = 0.005;
  std::vector<LadderLoading> loading;
  loading.reserve(ladderHistograms.size());
  nlohmann::json report = {{"cycle", cycle}, {"pressures", pressures}, {"attempts", attempts}, {"accepted", accepted}};
  bool sampled = ladderHistograms.size() == numberOfPressures;
  for (const auto& histogram : ladderHistograms)
  {
    const auto& value = loading.emplace_back(histogram);
    sampled &= value.count > 0;
    if (value.count > 0)
      report["loadings"].push_back({{"min", value.range.low},
                                    {"max", value.range.high},
                                    {"mean", value.mean},
                                    {"variance", value.variance},
                                    {"samples", value.count}});
    else
    {
      report["loadings"].push_back(nullptr);
      if (cycle)
        std::print(stream, "WHAM equilibration {}: replica {} has no decoupled samples.\n", cycle, loading.size() - 1);
    }
  }

  bool filling = false;
  if (!loading.empty() && loading.back().count > 0)
  {
    const auto& top = loading.back();
    report["topLoading"] = top.mean;
    filling =
        (autoExternalPressures && nitrogenBETFillingCeiling && nitrogenBETFillingCeiling->converged &&
         top.mean < 0.8 * nitrogenBETFillingCeiling->meanOccupancy) ||
        (previousTop && top.mean - *previousTop > std::max({2.0, 0.05 * top.mean, 3.0 * std::sqrt(top.variance)}));
  }
  bool connected = sampled;
  std::vector<double> distance(numberOfPressures);
  for (std::size_t i = 0; i < attempts.size(); ++i)
  {
    const double acceptance = (static_cast<double>(accepted[i]) + 0.5) / (static_cast<double>(attempts[i]) + 1.0);
    double length = std::sqrt(-std::log(acceptance));
    if (loading.size() == numberOfPressures && loading[i].count > 0 && loading[i + 1].count > 0)
    {
      const auto& a = loading[i];
      const auto& b = loading[i + 1];
      const auto& left = ladderHistograms[i];
      const auto& right = ladderHistograms[i + 1];
      double overlap = 0.0;
      for (std::size_t n = std::max(a.range.low, b.range.low); n <= std::min(a.range.high, b.range.high); ++n)
        overlap += std::min(static_cast<double>(left[n]) / a.count, static_cast<double>(right[n]) / b.count);
      const double separation = std::abs(a.mean - b.mean) / std::sqrt(a.variance + b.variance + 1.0);
      // WHAM connects replicas through shared counts. Correlated swap rejections
      // and widely separated means can coexist with appreciable shared mass.
      const bool weak = overlap < minimumOverlap;
      connected &= !weak;
      if (overlap < separationWeightingThreshold) length = std::max(length, separation);
      report["pairs"].push_back({{"pair", i},
                                 {"overlap", overlap},
                                 {"separation", separation},
                                 {"gap", a.range.gap(b.range)},
                                 {"weak", weak}});
      if (weak && cycle)
        std::print(stream,
                   "WHAM equilibration {}: pair {}-{} ({:.6g}, {:.6g} Pa), N gap {}, overlap {:.4g}, "
                   "swaps {}/{}\n",
                   cycle, i, i + 1, pressures[i], pressures[i + 1], a.range.gap(b.range), overlap, accepted[i],
                   attempts[i]);
    }
    distance[i + 1] = distance[i] + length;
  }
  report["connected"] = connected;
  report["filling"] = filling;
  if (cycle && adaptive && computeBET)
  {
    // The loadings since the last sign of a drift, for 'placeLadderForBETArea' (kept with the checkpoint).
    auto& stored = equilibration["loadingHistograms"];
    auto pooled = ladderHistograms;
    if (stationaryChecks && !stored.is_null())
    {
      const auto previous = stored.get<std::vector<std::vector<std::size_t>>>();
      for (std::size_t i = 0; i < std::min(pooled.size(), previous.size()); ++i)
      {
        pooled[i].resize(std::max(pooled[i].size(), previous[i].size()));
        for (std::size_t n = 0; n < previous[i].size(); ++n) pooled[i][n] += previous[i][n];
      }
    }
    stored = pooled;
  }
  for (auto& histogram : ladderHistograms) histogram.clear();
  if (cycle)
  {
    equilibration["lastOverlap"] = report;
    if (!connected || filling)
    {
      stationaryChecks = 0;
      equilibration["stationaryChecks"] = 0;
    }
    if (!adaptive || !sampled || connected) return;
    const auto interval = loadingInterval(rescaleWangLandauEvery);
    if (history.size() >= maximumLadderMoves || cycle + 3 * interval > numberOfEquilibrationCycles ||
        (!history.empty() && cycle < history.back().at("cycle").get<std::size_t>() + 2 * interval))
      return;
  }
  const auto fewest = std::ranges::min(attempts);
  if (fewest < minimumAttempts)
  {
    if (!cycle)
      std::print(stream,
                 "Pressure ladder refinement skipped. The least sampled pair had {} swap attempts in the "
                 "second half of initialization ({} required).\n",
                 fewest, minimumAttempts);
    return;
  }
  if (filling)
  {
    std::print(stream, "Pressure ladder refinement deferred at cycle {} while the top replica fills.\n", cycle);
    return;
  }
  if (repairBETPlacement(report, cycle)) return;
  auto next = placePressureLadder(pressures, distance);
  if (next == pressures) return;
  if (!cycle)
  {
    auto sweeps = swapSweeps;
    if (initialization.contains("ladderWarmup"))
      sweeps -= initialization.at("ladderWarmup").at("sweeps").get<std::size_t>();
    report["sweeps"] = sweeps;
  }
  movePressureLadder(std::move(next), std::move(report), cycle);
}

void ReweightedHistogram::movePressureLadder(std::vector<double> next, nlohmann::json report, std::size_t cycle)
{
  auto& initialization = outputJson["initialization"];
  auto& equilibration = outputJson["output"]["equilibration"];
  report["newPressures"] = next;
  initialization["ladderRefinements"].push_back(report);
  if (!initialization.contains("ladderRefinement"))
  {
    initialization["ladderRefinement"] = report;
    initialization["ladderRefinement"]["initialPressures"] = pressures;
  }
  initialization["ladderRefinement"]["pressures"] = next;
  std::print(stream, "Pressure ladder at equilibration cycle {} (Pa):\n", cycle);
  for (std::size_t i = 0; i < numberOfPressures; ++i)
  {
    if (next[i] != pressures[i])
    {
      auto& system = systems[i];
      pinSystemPengRobinsonPressure(system, next[i], wham.vaporRoot);
      if (cycle && system.lambdaWangLandauIsActive(system.tmmcComponent()))
      {
        auto& lambda = system.components[system.tmmcComponent()].lambdaGC;
        lambda.clear();
        if (!lambdaMatrices.empty())
          lambdaMatrices[i] = WHAMLambdaMatrix(lambda.numberOfSamplePoints);
        else
          lambda.WangLandauScalingFactor = std::max(lambda.WangLandauScalingFactor, 8.0 * lambdaWangLandauTarget);
      }
    }
    std::print(stream, "    replica {}: {:.8g} -> {:.8g}\n", i, pressures[i], next[i]);
    if (i < replicaJsons.size()) replicaJsons[i]["pressure"] = next[i];
    if (i < replicaStreams.size())
      std::print(replicaStreams[i], "Pressure after ladder refinement: {:.10g} Pa\n", next[i]);
  }
  pressures = std::move(next);
  outputJson["initialization"]["pressures"] = pressures;
  previousLoadingMeans.clear();
  previousLoadingVariances.clear();
  for (auto& sums : loadingBatchSums) std::ranges::fill(sums, 0.0);
  equilibration["loadingBatchCycles"] = loadingInterval(rescaleWangLandauEvery);
  equilibration.erase("loadingHistograms");
  stationaryChecks = 0;
  equilibration["stationaryChecks"] = 0;
  lastPairAttempts.clear();
  lastPairAccepted.clear();
  swapSweeps = swapAttempts = swapAccepted = 0;
  std::ranges::fill(swapAttemptsPerPressurePair, 0uz);
  std::ranges::fill(swapAcceptedPerPressurePair, 0uz);
}

bool ReweightedHistogram::placeLadderForBETArea(std::size_t cycle)
{
  if (!computeBET || !wham.adaptiveLadder || !autoExternalPressures || numberOfTemperatures != 1uz) return false;
  auto& equilibration = outputJson["output"]["equilibration"];
  const auto& history = outputJson["initialization"]["ladderRefinements"];
  if (!equilibration.contains("loadingHistograms") || history.size() >= maximumLadderMoves) return false;

  // The placement does not wait for stationary loadings: a run of SAF still waited for those of the ladder that was to
  // be replaced after 115,000 cycles, where one interval of 5,000 is enough for the placement. The biases have to be
  // ready, the ladder connected and the top replica filled.
  if (!lambdaBiasesAreReady()) return false;
  const auto& last = equilibration.at("lastOverlap");
  if (!last.at("connected").get<bool>() || last.at("filling").get<bool>()) return false;

  // An early placement can be a wrong one, where replicas in between were still filling. The loadings of the converged
  // ladder tell: it is placed again if there is more to gain than it was to have gained itself.
  const bool converged = equilibrationHasConverged();
  const bool placed = !history.empty() && history.back().contains("betPlacement");
  if (placed && !converged) return false;
  const double promised = placed ? history.back().at("betPlacement").at("varianceRatio").get<double>() : 1.0;
  // The moved replicas need a first loading batch and two that agree with it.
  if (cycle + 3uz * loadingInterval(rescaleWangLandauEvery) > numberOfEquilibrationCycles) return false;

  const auto saturationPressure = systems.front().components[systems.front().tmmcComponent()].saturationPressure;
  if (!saturationPressure) return false;
  const auto histograms = equilibration.at("loadingHistograms").get<std::vector<std::vector<std::size_t>>>();
  const auto placement =
      placePressuresForBETArea(pressures, histograms, *saturationPressure, separationWeightingThreshold);
  if (!placement || placement->varianceRatio <= promised)
  {
    if (converged)
      std::print(stream, "Equilibration cycle {}: the pressure ladder stays, no better placement for the BET area.\n",
                 cycle);
    return false;
  }
  std::print(stream,
             "Equilibration cycle {}: {} of {} pressures keep the overlap, the others go to where they lower the\n"
             "    error of the BET area (monolayer point {:.6g} Pa): its variance per cycle becomes {:.2g} times smaller.\n",
             cycle, placement->overlapRungs, numberOfPressures, placement->monolayerPressure, placement->varianceRatio);
  nlohmann::json report = {{"cycle", cycle}, {"pressures", pressures}};
  report["betPlacement"] = {{"monolayerPressure", placement->monolayerPressure},
                            {"overlapRungs", placement->overlapRungs},
                            {"varianceRatio", placement->varianceRatio}};
  movePressureLadder(placement->pressures, std::move(report), cycle);
  return true;
}

// A ladder that was placed for the BET area can get a gap afterwards, where a replica went on to another loading: the
// highest pressure of MRT stayed at 160 molecules for 35,000 cycles and then went to 166. Equal overlap for all rungs
// would undo the placement, and the next placement open the gap again. A new placement with more rungs for the overlap
// closes it, but moves all of them, after which every replica has to equilibrate again. One rung is enough: the one
// that is missed least, where its two neighbors share most of their loadings, goes to the middle of the gap.
bool ReweightedHistogram::repairBETPlacement(const nlohmann::json& overlaps, std::size_t cycle)
{
  const auto& equilibration = outputJson["output"]["equilibration"];
  const auto& history = outputJson["initialization"]["ladderRefinements"];
  if (!cycle || history.empty() || !history.back().contains("betPlacement") ||
      !equilibration.contains("loadingHistograms") || !overlaps.contains("pairs"))
    return false;
  const auto histograms = equilibration.at("loadingHistograms").get<std::vector<std::vector<std::size_t>>>();
  if (histograms.size() != numberOfPressures) return false;

  std::vector<double> next = pressures;
  std::vector<bool> movable(numberOfPressures, true);
  movable.front() = movable.back() = false;
  std::vector<std::size_t> gaps;
  for (const auto& pair : overlaps.at("pairs"))
    if (pair.at("weak").get<bool>())
    {
      const auto i = pair.at("pair").get<std::size_t>();
      gaps.push_back(i);
      movable[i] = movable[i + 1uz] = false;
    }
  auto shared = [&](std::size_t a, std::size_t b)
  {
    const double first = std::accumulate(histograms[a].begin(), histograms[a].end(), 0.0);
    const double second = std::accumulate(histograms[b].begin(), histograms[b].end(), 0.0);
    double sum = 0.0;
    for (std::size_t n = 0; n < std::min(histograms[a].size(), histograms[b].size()); ++n)
      sum += std::min(static_cast<double>(histograms[a][n]) / first, static_cast<double>(histograms[b][n]) / second);
    return sum;
  };
  std::size_t moved = 0;
  for (const std::size_t gap : gaps)
  {
    std::optional<std::size_t> spare;
    double most = separationWeightingThreshold;
    for (std::size_t i = 1; i + 1uz < numberOfPressures; ++i)
    {
      if (!movable[i]) continue;
      if (const double overlap = shared(i - 1uz, i + 1uz); overlap > most)
      {
        most = overlap;
        spare = i;
      }
    }
    if (!spare) break;
    next[*spare] = std::sqrt(pressures[gap] * pressures[gap + 1uz]);
    // (its neighbors are next to one another now: they stay)
    movable[*spare] = movable[*spare - 1uz] = movable[*spare + 1uz] = false;
    ++moved;
  }
  if (!moved) return false;
  std::ranges::sort(next);
  std::print(stream,
             "Equilibration cycle {}: {} of the pressures placed for the BET area moved to a gap in the ladder.\n", cycle,
             moved);
  nlohmann::json report = {{"cycle", cycle}, {"pressures", pressures}};
  report["betPlacement"] = history.back().at("betPlacement");
  report["betPlacement"]["overlapRungs"] = report["betPlacement"].at("overlapRungs").get<std::size_t>() + moved;
  movePressureLadder(std::move(next), std::move(report), cycle);
  return true;
}

// Compare successive disjoint loading batches. Subblock means account for
// correlations within each batch, and avoid a relative test at zero loading.
void ReweightedHistogram::checkLoadingStationarity()
{
  auto& report = outputJson["output"]["equilibration"];
  const auto interval = loadingBatchCycles(report, loadingInterval(rescaleWangLandauEvery));
  report["loadingBatchCycles"] = interval;
  report["lastLoadingBatchCycles"] = interval;
  bool stable = previousLoadingMeans.size() == numberOfReplicas;
  previousLoadingMeans.resize(numberOfReplicas);
  previousLoadingVariances.resize(numberOfReplicas);
  for (std::size_t i = 0; i < numberOfReplicas; ++i)
  {
    auto& sums = loadingBatchSums[i];
    double mean = 0.0;
    for (std::size_t k = 0; k < loadingSubblocks; ++k)
    {
      const auto count = ((k + 1) * interval + loadingSubblocks - 1) / loadingSubblocks -
                         (k * interval + loadingSubblocks - 1) / loadingSubblocks;
      sums[k] /= static_cast<double>(count);
      mean += sums[k];
    }
    mean /= loadingSubblocks;
    // A coexistence replica can stay in one phase across several subblocks.
    // Approximate positive serial correlation by an AR(1) process, with
    // finite-batch pair counts. Never shrink the independent-block error.
    double centered = 0.0, lag = 0.0;
    for (std::size_t k = 0; k < loadingSubblocks; ++k)
    {
      const double deviation = sums[k] - mean;
      centered += deviation * deviation;
      if (k) lag += deviation * (sums[k - 1uz] - mean);
    }
    const double rho = centered > 0.0 ? std::clamp(lag / centered, 0.0, 1.0) : 0.0;
    double inflation = 1.0, power = rho;
    for (std::size_t k = 1; k < loadingSubblocks; ++k)
    {
      inflation += 2.0 * (1.0 - static_cast<double>(k) / loadingSubblocks) * power;
      power *= rho;
    }
    const double variance = inflation * centered / (loadingSubblocks * (loadingSubblocks - 1uz));
    const double limit = std::max({0.25, 0.01 * mean, 3.0 * std::sqrt(variance + previousLoadingVariances[i])});
    if (std::abs(mean - previousLoadingMeans[i]) > limit) stable = false;
    // A chain that has never filled even once gives a spuriously exact zero.
    if ((i + 1) % numberOfPressures == 0uz && mean == 0.0 && previousLoadingMeans[i] == 0.0) stable = false;
    if (i + 1 == numberOfPressures && nitrogenBETFillingCeiling && nitrogenBETFillingCeiling->converged &&
        autoExternalPressures && mean < 0.5 * nitrogenBETFillingCeiling->meanOccupancy)
      stable = false;
    previousLoadingMeans[i] = mean;
    previousLoadingVariances[i] = variance;
    std::ranges::fill(sums, 0.0);
  }
  stationaryChecks = stable ? stationaryChecks + 1 : 0uz;
  report["stationaryChecks"] = stationaryChecks;
  report["lastMeanLoadings"] = previousLoadingMeans;
  report["lastLoadingMeanVariances"] = previousLoadingVariances;
}

bool ReweightedHistogram::equilibrationHasConverged() const
{
  return (!automaticEquilibration || stationaryChecks >= 2uz) && lambdaBiasesAreReady();
}

bool ReweightedHistogram::lambdaBiasesAreReady() const
{
  if (!std::ranges::all_of(lambdaMatrices, &WHAMLambdaMatrix::ready)) return false;
  return std::ranges::all_of(systems, [](const System& system)
                             { return system.largestLambdaWangLandauFactor().value_or(0.0) <= lambdaWangLandauTarget; });
}

void ReweightedHistogram::writeAutomaticEquilibration()
{
  double largest = 0.0;
  std::size_t unconverged = 0uz;
  for (const System& system : systems)
  {
    const double factor = system.largestLambdaWangLandauFactor().value_or(0.0);
    largest = std::max(largest, factor);
    if (factor > lambdaWangLandauTarget) ++unconverged;
  }
  outputJson["output"]["equilibration"].erase("loadingHistograms");
  outputJson["output"]["equilibration"]["converged"] = equilibrationHasConverged();
  outputJson["output"]["equilibration"]["cycles"] = numberOfEquilibrationCycles;
  if (!lambdaMatrices.empty())
  {
    auto& report = outputJson["output"]["equilibration"]["lambdaMatrices"];
    report = nlohmann::json::array();
    std::size_t ready = 0;
    for (const auto& matrix : lambdaMatrices)
    {
      if (matrix.ready()) ++ready;
      std::vector<double> support;
      for (const auto& link : matrix.links) support.push_back(link.support());
      report.push_back({{"attempts", matrix.attempts}, {"stableChecks", matrix.stableChecks},
                        {"biasDrift", matrix.drift}, {"linkSupport", support}, {"ready", matrix.ready()}});
    }
    std::print(stream, "{} after {} cycles, lambda transition matrices ready on {}/{} replicas.\n",
               equilibrationHasConverged() ? "Automatic equilibration converged" : "WARNING: equilibration limit reached",
               numberOfEquilibrationCycles, ready, systems.size());
  }
  else if (stationaryChecks < 2uz)
    std::print(stream,
               "WARNING: loading stationarity or pressure overlap not established after {} equilibration cycles.\n",
               numberOfEquilibrationCycles);
  else if (unconverged == 0uz)
  {
    std::print(stream, "Automatic equilibration converged: {} cycles, largest Wang-Landau factor {:.3e} (target {:.1e})\n",
               numberOfEquilibrationCycles, largest, lambdaWangLandauTarget);
  }
  else
  {
    std::print(stream,
               "WARNING: automatic equilibration reached its limit of {} cycles: the lambda bias of {} of {} replicas has\n"
               "         not converged (largest Wang-Landau factor {:.3e}, target {:.1e})\n",
               numberOfEquilibrationCycles, unconverged, systems.size(), largest, lambdaWangLandauTarget);
  }
  std::flush(stream);
}

void ReweightedHistogram::setup()
{
  System::requireWithoutMBX(systems, "ReweightedHistogram");
  if (!systems.empty())
  {
    numberOfStepsPerCycle = std::max(1uz, systems.front().tmmc.maxMacrostate);
  }

  for (System& system : systems)
  {
    if (const std::optional<std::string> reason = system.timeCorrelationReplicaExchangeReason(systems.size() > 1))
      throw std::runtime_error(std::format("ReweightedHistogram: {}\n", reason.value()));
    system.forceField.initializeAutomaticCutOff(system.simulationBox);
    system.forceField.initializeEwaldParameters(system.simulationBox);
    InputReader::validateElectrostatics(system, InputReader::SimulationType::ReweightedHistogram);
  }

  std::filesystem::create_directories("output");
  std::filesystem::create_directories("wham");
  // On a resume from a binary restart every excess pressure is recomputed before it is sampled: the restart is
  // written right after the replica exchange, which swaps the stored tensors with the configurations and marks
  // them stale, and the marks are not part of the restart. Reset to "fresh", a swapped replica sampled its
  // partner's tensor until its next scheduled recomputation.
  excessPressureIsStale.assign(systems.size(), simulationStage != SimulationStage::Uninitialized ? 1u : 0u);

  // on a binary-restart resume append to the existing output files (and skip re-printing the
  // headers) so each log continues where the interrupted run left off
  const bool resumedFromBinaryRestart = simulationStage != SimulationStage::Uninitialized;
  stream.open("output/output.reweighted_histogram.txt", resumedFromBinaryRestart ? std::ios::app : std::ios::out);
  outputJsonFileName = "output/output.reweighted_histogram.json";

  const System& front = systems.front();
  if (!resumedFromBinaryRestart)
  {
    std::print(stream, "{}", front.writeOutputHeader());
    std::print(stream, "Random seed: {}\n\n", random.seed);
    std::print(stream, "{}\n", HardwareInfo::writeInfo());
    std::print(stream, "{}", Units::printStatus());

    std::print(stream, "Reweighted histogram\n");
    std::print(stream, "========================================================================================================================\n\n");
    std::print(stream, "Number of temperatures:                      {}\n", numberOfTemperatures);
    std::print(stream, "Number of pressures:                         {}\n", numberOfPressures);
    std::print(stream, "Number of replicas / threads:                {} / {}\n", numberOfReplicas, workerCount());
    std::print(stream, "MC steps per cycle:                          {} (filling ceiling N_max)\n",
               numberOfStepsPerCycle);
    std::string temperatureLadder;
    for (double T : temperatures) temperatureLadder += std::format("{} ", T);
    std::print(stream, "{}",
               wrapText(temperatureLadder + "[K]", "Temperature ladder:                          ",
                        std::string(45, ' ')));
    if (parallelTemperingSwapEvery == 0uz)
    {
      std::print(stream, "Configuration swaps:                         disabled\n");
    }
    else
    {
      std::print(stream, "Configuration-swap sweep every:              {} cycles\n", parallelTemperingSwapEvery);
      std::print(stream, "  (sweeps alternate between the temperature and the pressure direction of the grid)\n");
    }
    std::print(stream, "Reweighting (N, U) sample every:             {} cycles\n", sampleReweightingEvery);
    const bool anyCFCMC = std::ranges::any_of(systems, [](const System& system)
    {
      return std::ranges::any_of(system.components, [](const Component& component)
                                 { return component.hasFractionalMolecule; });
    });
    if (anyCFCMC)
    {
      std::print(stream,
                 "  With CFCMC every inner step with every fractional molecule at λ = 0 is sampled;\n"
                 "  SampleReweightingEvery applies only when no fractional molecule is present.\n");
    }
    std::print(stream, "Reweighted-isotherm temperatures:           ");
    for (double T : reweightingTemperatures)
    {
      std::print(stream, " {}", T);
    }
    std::print(stream, " [K]\n");
    std::print(stream, "Reweighted-isotherm pressure range:          {:.5e} - {:.5e} [Pa], {} log-spaced points\n\n",
               reweightingPressureRange.first, reweightingPressureRange.second, reweightingNumberOfPressures);
    if (nitrogenBETPressurePlan.has_value())
    {
      writeNitrogenBETPressurePlan(stream, *nitrogenBETPressurePlan);
    }
    if (nitrogenBETFillingCeiling.has_value())
    {
      writeNitrogenBETFillingCeiling(stream, *nitrogenBETFillingCeiling);
    }

  }

#ifdef VERSION
#define QUOTE(str) #str
#define EXPAND_AND_QUOTE(str) QUOTE(str)
  outputJson["version"] = EXPAND_AND_QUOTE(VERSION);
#endif
  outputJson["seed"] = random.seed;
  outputJson["initialization"]["hardwareInfo"] = HardwareInfo::jsonInfo();
  outputJson["initialization"]["units"] = Units::jsonStatus();
  outputJson["initialization"]["workerThreads"] = workerCount();
  outputJson["initialization"]["numberOfPressures"] = numberOfPressures;
  outputJson["initialization"]["adaptivePressureLadder"] = wham.adaptiveLadder;
  outputJson["initialization"]["optimizeLambda"] = wham.optimizeLambda;
  if (lambdaMatrixBins(systems.front()))
    outputJson["initialization"]["lambdaBiasMethod"] = lambdaMatrices.empty() ? "WangLandau" : "TransitionMatrix";
  outputJson["initialization"]["automaticProduction"] = wham.automaticProduction;
  if (wham.automaticProduction)
  {
    auto& init = outputJson["initialization"];
    init["targetRelativeLoadingError"] = nullptr;
    init["targetRelativeBETAreaError"] = nullptr;
    if (auto target = wham.targetRelativeLoadingError) init["targetRelativeLoadingError"] = *target;
    if (auto target = wham.targetRelativeBETAreaError) init["targetRelativeBETAreaError"] = *target;
  }
  outputJson["initialization"]["lambdaGrid"] = front.tmmc.lambdaGrid;
  outputJson["initialization"]["eosRoot"] = wham.vaporRoot ? "Vapor" : "Stable";
  outputJson["initialization"]["temperatures"] = temperatures;
  outputJson["initialization"]["pressures"] = pressures;
  outputJson["initialization"]["numberOfStepsPerCycle"] = numberOfStepsPerCycle;
  outputJson["initialization"]["parallelTemperingSwapEvery"] = parallelTemperingSwapEvery;
  outputJson["initialization"]["sampleReweightingEvery"] = sampleReweightingEvery;
  outputJson["initialization"]["reweightingTemperatures"] = reweightingTemperatures;
  outputJson["initialization"]["reweightingPressureRange"] =
      std::vector<double>{reweightingPressureRange.first, reweightingPressureRange.second};
  outputJson["initialization"]["reweightingNumberOfPressures"] = reweightingNumberOfPressures;
  outputJson["initialization"]["betScoutMaximumCycles"] = betScoutMaximumCycles;
  if (nitrogenBETPressurePlan.has_value())
  {
    outputJson["initialization"]["nitrogenBETHenryCoefficient"] = nitrogenBETPressurePlan->henryCoefficientPerCell;
    outputJson["initialization"]["autoExternalPressures"] = autoExternalPressures;
    outputJson["initialization"]["autoReweightingPressureRange"] = autoReweightingPressureRange;
  }
  if (nitrogenBETFillingCeiling.has_value())
  {
    outputJson["initialization"]["autoMacroStateMaximum"] = autoMacroStateMaximum;
    outputJson["initialization"]["fillingCeiling"] = nitrogenBETFillingCeiling->maxMacrostate;
    outputJson["initialization"]["fillingCeilingMeanOccupancy"] = nitrogenBETFillingCeiling->meanOccupancy;
  }

  // interpolation grids are computed once and shared (copied) between the replicas
  // (with gradients when a gradient-based move is on: the default polynomial scheme has none, and the hybrid
  // and smart Monte Carlo moves ran without the forces of the framework)
  for (System& system : systems) system.upgradeInterpolationSchemeForGradientMoves();
  systems.front().createExternalFieldInterpolationGrid(stream, 0);
  systems.front().createFrameworkInterpolationGrids(stream);
  for (std::size_t replicaId = 1; replicaId < systems.size(); ++replicaId)
  {
    // (a replica whose temperature-dependent potential differs from that of the first builds its own)
    // The two kinds of interpolation grid were copied here by hand, and the maps of the energy-biased insertion,
    // which the first replica builds with its framework grids, were not: the other replicas proposed their
    // insertions uniformly, without a word, where 'UseEnergyBias' was asked for. A map is shared at the same
    // temperature and with the same settings, and built for the replica otherwise.
    systems[replicaId].shareOrCreateInterpolationGrids(systems.front(), stream);
  }

  if (!resumedFromBinaryRestart && autoExternalPressures && numberOfPressures >= 3uz &&
      nitrogenBETPressurePlan.has_value())
  {
    placeNitrogenBETPressureLadderFromHenryAndSaturation(systems, temperatures, pressures, *nitrogenBETPressurePlan,
                                                         nitrogenBETFillingCeiling, random.seed,
                                                         betScoutMaximumCycles, stream, outputJson, wham.vaporRoot,
                                                         wham.optimizeLambda);
    outputJson["initialization"]["pressures"] = pressures;
  }

  // The initial grid includes the Fisher placement. Warm-up rates can still move interior pressures.
  if (!resumedFromBinaryRestart)
  {
    std::string pressureLadder;
    for (double P : pressures) pressureLadder += std::format("{} ", P);
    pressureLadder += "[Pa]";
    if (autoExternalPressures && numberOfPressures >= 3uz && nitrogenBETPressurePlan.has_value())
    {
      pressureLadder += " (log skeleton + Fisher extras from pre-isotherm fit)";
    }
    std::print(stream, "{}",
               wrapText(pressureLadder, "Pressure ladder:                             ", std::string(45, ' ')));
    std::print(stream, "Replica grid: replica (t, p) = t * {} + p\n", numberOfPressures);
    std::print(stream, "    replica    temperature [K]    pressure [Pa]\n");
    std::print(stream, "    ------------------------------------------------\n");
    for (std::size_t temperatureIndex = 0; temperatureIndex < numberOfTemperatures; ++temperatureIndex)
    {
      for (std::size_t pressureIndex = 0; pressureIndex < numberOfPressures; ++pressureIndex)
      {
        const std::size_t replicaId = replicaIndex(temperatureIndex, pressureIndex);
        std::print(stream, "    {:7d}    {:15.4f}    {:13.5e}\n", replicaId, temperatures[temperatureIndex],
                   pressures[pressureIndex]);
      }
    }
    std::print(stream, "\n");
  }

  std::ofstream json(outputJsonFileName);
  json << outputJson.dump(4);

  // per-replica output files: each worker thread writes exclusively to its own stream
  replicaStreams.reserve(numberOfReplicas);
  replicaJsonFileNames.reserve(numberOfReplicas);
  replicaJsons.resize(numberOfReplicas);
  for (std::size_t replicaId = 0; replicaId < numberOfReplicas; ++replicaId)
  {
    const System& system = systems[replicaId];
    // Keep the original file names across a restart after pressure refinement.
    double filePressure = system.input_pressure;
    if (outputJson["initialization"].contains("ladderRefinement"))
      filePressure = outputJson["initialization"]["ladderRefinement"]["initialPressures"].at(replicaId).get<double>();
    replicaStreams.emplace_back(
        std::format("output/output_{}_{}.reweighted_histogram.r{}.txt", system.temperature, filePressure, replicaId),
        resumedFromBinaryRestart ? std::ios::app : std::ios::out);
    replicaJsonFileNames.emplace_back(
        std::format("output/output_{}_{}.reweighted_histogram.r{}.json", system.temperature, filePressure, replicaId));

    if (!resumedFromBinaryRestart)
    {
      std::ostream replicaStream(replicaStreams[replicaId].rdbuf());
      std::print(replicaStream, "{}", system.writeOutputHeader());
      std::print(replicaStream, "Reweighted histogram: replica {} of {} (temperature {} [K], pressure {} [Pa])\n",
                 replicaId, numberOfReplicas, system.temperature, system.input_pressure);
      std::print(replicaStream, "Random seed of this replica: {}\n\n", randoms[replicaId].seed);
      std::print(replicaStream, "{}\n", HardwareInfo::writeInfo());
      std::print(replicaStream, "{}", Units::printStatus());
      std::print(replicaStream, "{}", system.writeSystemStatus());
      std::print(replicaStream, "{}", system.forceField.printPseudoAtomStatus());
      std::print(replicaStream, "{}", system.forceField.printForceFieldStatus());
      std::print(replicaStream, "{}", system.writeComponentStatus());
      std::print(replicaStream, "{}", system.writeNumberOfPseudoAtoms());
    }

#ifdef VERSION
    replicaJsons[replicaId]["version"] = EXPAND_AND_QUOTE(VERSION);
#endif
    replicaJsons[replicaId]["seed"] = randoms[replicaId].seed;
    replicaJsons[replicaId]["replicaId"] = replicaId;
    replicaJsons[replicaId]["temperature"] = system.temperature;
    replicaJsons[replicaId]["pressure"] = system.input_pressure;
    // a resumed run keeps the initial conditions it restored, not the mid-run state of the restart
    if (!resumedFromBinaryRestart || !replicaJsons[replicaId]["initialization"].contains("initialConditions"))
    {
      replicaJsons[replicaId]["initialization"]["initialConditions"] = system.jsonSystemStatus();
      replicaJsons[replicaId]["initialization"]["components"] = system.jsonComponentStatus();
    }

    std::ofstream replicaJson(replicaJsonFileNames[replicaId]);
    replicaJson << replicaJsons[replicaId].dump(4);
  }
}

void ReweightedHistogram::recordReweightingSample(std::size_t replicaId, std::size_t block, double weight)
{
  const System& system = systems[replicaId];

  // at lambda = 0 the fractional molecule still carries its intramolecular energy
  const double energy = system.runningEnergies.potentialEnergy() -
                        (hasAnyFractionalMolecule(system) ? fractionalMoleculesIntraEnergy(system) : 0.0);
  reweightingSamples[replicaId].push_back(
      Sample{.energy = energy,
             .numberOfMolecules =
                 static_cast<std::uint32_t>(system.numberOfIntegerMoleculesPerComponent[system.tmmcComponent()]),
             .block = static_cast<std::uint32_t>(block),
             .weight = weight});
}

void ReweightedHistogram::mergeSamplesOfLastBlock(std::vector<Sample>& samples, double energyCellWidth)
{
  if (samples.empty()) return;

  // the samples are stored in the order of the production run, and with that in the order of the blocks
  const std::uint32_t block = samples.back().block;
  const auto first = std::ranges::find_if(samples.rbegin(), samples.rend(), [block](const Sample& sample)
                                          { return sample.block != block; }).base();

  auto cell = [energyCellWidth](const Sample& sample)
  { return static_cast<std::int64_t>(std::floor(sample.energy / energyCellWidth)); };
  std::sort(first, samples.end(),
            [](const Sample& a, const Sample& b)
            { return std::tie(a.numberOfMolecules, a.energy) < std::tie(b.numberOfMolecules, b.energy); });

  auto merged = first;
  std::int64_t mergedCell = cell(*first);
  for (auto it = std::next(first); it != samples.end(); ++it)
  {
    const std::int64_t currentCell = cell(*it);
    if (it->numberOfMolecules == merged->numberOfMolecules && currentCell == mergedCell)
    {
      merged->weight += it->weight;
      merged->energy += (it->energy - merged->energy) * it->weight / merged->weight;
    }
    else
    {
      *(++merged) = *it;
      mergedCell = currentCell;
    }
  }
  samples.erase(std::next(merged), samples.end());
}

void ReweightedHistogram::performReplicaCycle(std::size_t replicaId, SimulationStage stage, std::size_t currentBlock,
                                              std::optional<std::size_t> sampleBlock)
{
  System& system = systems[replicaId];
  RandomNumber& rng = randoms[replicaId];

  // every replica is self-contained; the Gibbs-style moves that need a partner system are not
  // supported by this driver
  std::size_t fractionalMoleculeSystem = 0uz;

  const auto tracked = lambdaMatrices.empty() || stage == SimulationStage::Production
                           ? system.components.size() : system.tmmcComponent();
  // filling ceiling (MacroStateMaximumNumberOfMolecules), not the current loading: an empty replica
  // must do as many moves as a full one so cycle-based sampling and swaps compare equal work
  for (std::size_t j = 0uz; j != numberOfStepsPerCycle; ++j)
  {
    if (swapModel)
    {
      swapModel(system, rng);
      if (stage == SimulationStage::Production) ++stepsPerReplica[replicaId];
      continue;
    }
    std::size_t selectedComponent = system.randomComponent(rng);
    MC_Moves::LambdaTrial trial;
    const bool train = selectedComponent == tracked;

    switch (stage)
    {
      case SimulationStage::Uninitialized:
        break;
      case SimulationStage::PreInitialization:
        MC_Moves::performRandomMovePreInitialization(rng, system, system, selectedComponent, fractionalMoleculeSystem);
        break;
      case SimulationStage::Initialization:
        MC_Moves::performRandomMoveInitialization(rng, system, system, selectedComponent, fractionalMoleculeSystem,
                                                  train ? &trial : nullptr);
        if (train) lambdaMatrices[replicaId].record(trial, system.components[selectedComponent].lambdaGC.biasFactor);
        break;
      case SimulationStage::Equilibration:
        MC_Moves::performRandomMoveEquilibration(rng, system, system, selectedComponent, fractionalMoleculeSystem,
                                                 std::nullopt, train ? &trial : nullptr);

        // Match the projected production ensemble, including rejected moves at lambda zero.
        if (!ladderHistograms.empty() && hasAnyFractionalMolecule(system) && fractionalMoleculesAreDecoupled(system))
          recordLoading(ladderHistograms[replicaId], system);

        if (train)
          lambdaMatrices[replicaId].record(trial, system.components[selectedComponent].lambdaGC.biasFactor);
        else
          system.components[selectedComponent].lambdaGC.WangLandauIteration(
              PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample,
              system.lambdaWangLandauIsActive(selectedComponent));
        system.pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);
        system.reactionLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);
        break;
      case SimulationStage::Production:
        MC_Moves::performRandomMoveProduction(rng, system, system, selectedComponent, fractionalMoleculeSystem,
                                              currentBlock);
        ++stepsPerReplica[replicaId];

        // A fractional molecule only counts once it is fully decoupled. Its partial interactions are already inside
        // runningEnergies while it is absent from numberOfIntegerMoleculesPerComponent, so at any intermediate
        // lambda the pair would carry the energy of N molecules plus a fraction against a count of N. At lambda = 0
        // the configuration is an ordinary N-molecule one.
        //
        // Lambda is decoupled on only a small share of the steps, so every step is examined, whether the move was
        // accepted or not: a sample on arrival at lambda = 0 only would select the configurations by the outcome of
        // the move. The steps of one cycle are strongly correlated; together they count for at most one cycle.
        if (hasAnyFractionalMolecule(system) && fractionalMoleculesAreDecoupled(system))
        {
          recordReweightingSample(replicaId, sampleBlock.value_or(currentBlock),
                                  1.0 / static_cast<double>(numberOfStepsPerCycle));
        }
        break;
    }

    system.components[selectedComponent].lambdaGC.sampleOccupancy(system.gcFractionalMoleculeIsActive(selectedComponent));
    system.pairSwapLambdaSampleOccupancy();
    system.reactionLambdaSampleOccupancy();
  }
}

void ReweightedHistogram::performSwapSweep(SimulationStage stage, std::size_t numberOfCycles) noexcept
{
  // the replicas keep their (temperature, pressure) state points; the configurations migrate
  // through the grid. Sweeps alternate between the temperature direction and the pressure
  // direction; within a direction the pairing offset alternates between visits, so a configuration
  // can traverse the whole grid.
  bool temperatureDirection = (swapSweeps % 2uz == 0uz);
  if (temperatureDirection && numberOfTemperatures < 2uz) temperatureDirection = false;
  if (!temperatureDirection && numberOfPressures < 2uz) temperatureDirection = true;
  // A direction of the grid is visited every other sweep, the only direction of a ladder (one temperature or one
  // pressure) at every sweep: there the offset changes with every sweep, as in ParallelTempering. Halved as on the
  // grid, each pairing was used twice in a row, and a configuration moved along the ladder half as often.
  const bool grid = numberOfTemperatures >= 2uz && numberOfPressures >= 2uz;
  // (two state points in the direction of this sweep are one pair, at offset zero: with the offset alternating
  // every second visit of the direction paired nothing)
  const std::size_t offset = (temperatureDirection ? numberOfTemperatures : numberOfPressures) > 2uz
                                 ? (grid ? swapSweeps / 2uz : swapSweeps) % 2uz
                                 : 0uz;

  if (temperatureDirection)
  {
    for (std::size_t pressureIndex = 0; pressureIndex < numberOfPressures; ++pressureIndex)
    {
      for (std::size_t temperatureIndex = offset; temperatureIndex + 1 < numberOfTemperatures; temperatureIndex += 2uz)
      {
        ++swapAttempts;
        ++swapAttemptsPerTemperaturePair[temperatureIndex];
        if (MC_Moves::ParallelTemperingSwap(random, systems[replicaIndex(temperatureIndex, pressureIndex)],
                                            systems[replicaIndex(temperatureIndex + 1, pressureIndex)], true)
                .has_value())
        {
          excessPressureIsStale[replicaIndex(temperatureIndex, pressureIndex)] = 1u;
          excessPressureIsStale[replicaIndex(temperatureIndex + 1, pressureIndex)] = 1u;
          ++swapAccepted;
          ++swapAcceptedPerTemperaturePair[temperatureIndex];
        }
      }
    }
  }
  else
  {
    for (std::size_t temperatureIndex = 0; temperatureIndex < numberOfTemperatures; ++temperatureIndex)
    {
      for (std::size_t pressureIndex = offset; pressureIndex + 1 < numberOfPressures; pressureIndex += 2uz)
      {
        ++swapAttempts;
        ++swapAttemptsPerPressurePair[pressureIndex];
        if (MC_Moves::ParallelTemperingSwap(random, systems[replicaIndex(temperatureIndex, pressureIndex)],
                                            systems[replicaIndex(temperatureIndex, pressureIndex + 1)], true)
                .has_value())
        {
          excessPressureIsStale[replicaIndex(temperatureIndex, pressureIndex)] = 1u;
          excessPressureIsStale[replicaIndex(temperatureIndex, pressureIndex + 1)] = 1u;
          ++swapAccepted;
          ++swapAcceptedPerPressurePair[pressureIndex];
        }
      }
    }
  }
  ++swapSweeps;
  ++sweepsThisStage;

  // progress report: all worker threads are parked on the barrier, so this is race-free
  const std::size_t printSweeps = std::max(1uz, printEvery / std::max(1uz, parallelTemperingSwapEvery));
  if (sweepsThisStage % printSweeps == 0uz)
  {
    const std::string_view stageName = (stage == SimulationStage::PreInitialization)  ? "pre-initialization"
                                       : (stage == SimulationStage::Initialization)   ? "initialization"
                                       : (stage == SimulationStage::Equilibration)    ? "equilibration"
                                                                                      : "production";
    const std::size_t cycle = std::min(sweepsThisStage * parallelTemperingSwapEvery, numberOfCycles);
    {
      std::scoped_lock lock(outputMutex);
      std::print(stream, "Reweighted-histogram sweep {} ({}, cycle {} of {}): accepted {}/{} ({:.2f}%)\n",
                 swapSweeps, stageName, cycle, numberOfCycles, swapAccepted, swapAttempts,
                 100.0 * static_cast<double>(swapAccepted) / static_cast<double>(std::max(1uz, swapAttempts)));
      std::flush(stream);
    }

    // running snapshot of the directly-measured adsorption isotherms: all worker threads are
    // parked on the barrier, so reading the per-replica loading averages is race-free
    if (stage == SimulationStage::Production)
    {
      writeIsothermSnapshot();
    }
  }
}

void ReweightedHistogram::runStage(SimulationStage stage, std::size_t numberOfCycles)
{
  std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();

  // binary restart: stages the restart file was written after are skipped entirely; the stage it
  // was written in resumes from the checkpointed cycle (its per-stage preparation already ran
  // before the checkpoint and must not be repeated)
  if (stage < simulationStage)
  {
    return;
  }
  const std::size_t startCycle = (stage == simulationStage) ? cyclesCompletedThisStage : 0uz;

  simulationStage = stage;

  // serial per-stage preparation
  if (startCycle == 0uz && stage == SimulationStage::Equilibration)
  {
    refinePressureLadder();
    ladderHistograms.clear();
    // Carry the initial bias forward but discard the pore-filling transient.
    for (auto& matrix : lambdaMatrices) matrix = WHAMLambdaMatrix(matrix.links.size());
    for (System& system : systems)
    {
      for (Component& component : system.components)
      {
        if (!lambdaMatrices.empty() && &component == &system.components[system.tmmcComponent()])
          component.lambdaGC.WangLandauScalingFactor = 0.0;
        else
          component.lambdaGC.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize);
        component.lambdaGC.clear();
      }
      system.pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize);
      system.pairSwapLambdaClearBookkeeping();
      system.reactionLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize);
      system.reactionLambdaClearBookkeeping();
    }
  }
  if (startCycle == 0uz && stage == SimulationStage::Production)
  {
    if (autoExternalPressures)
    {
      std::ofstream ladder("wham/production_ladder.reweighted_histogram.txt");
      std::print(ladder, "# replica   temperature [K]   pressure [Pa]   fugacity [Pa]\n");
      for (std::size_t i = 0; i < systems.size(); ++i)
      {
        const auto& system = systems[i];
        const auto& probe = system.components[system.tmmcComponent()];
        std::print(ladder, "{}  {}  {}  {}\n", i, system.temperature, system.input_pressure,
                   system.input_pressure * probe.molFraction * probe.fugacityCoefficient.value_or(1.0));
      }
    }
    for (System& system : systems)
    {
      system.mc_moves_statistics.clearMoveStatistics();
      system.mc_moves_cputime.clearTimingStatistics();

      for (Component& component : system.components)
      {
        component.mc_moves_statistics.clearMoveStatistics();
        component.mc_moves_cputime.clearTimingStatistics();

        component.lambdaGC.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Finalize);
        component.lambdaGC.clear();
      }
      system.pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Finalize);
      system.pairSwapLambdaClearBookkeeping();
      system.reactionLambdaFinalize();
      system.reactionLambdaClearBookkeeping();
      // Wang-Landau only lowers the bias: left as it ended, exp(-bias) in System::weight() overflows and
      // every weighted average of the production run becomes inf / inf
      system.normalizeLambdaBiasFactors();
    }
    std::fill(stepsPerReplica.begin(), stepsPerReplica.end(), 0uz);
  }
  if (startCycle == 0uz)
  {
    sweepsThisStage = 0uz;
  }

  {
    std::scoped_lock lock(outputMutex);
    const std::string_view stageName = (stage == SimulationStage::PreInitialization)  ? "Pre-initialization"
                                       : (stage == SimulationStage::Initialization)   ? "Initialization"
                                       : (stage == SimulationStage::Equilibration)    ? "Equilibration"
                                                                                      : "Production";
    if (startCycle == 0uz)
    {
      std::print(stream, "\n{} stage: {} cycles on {} replicas\n", stageName, numberOfCycles, numberOfReplicas);
    }
    else
    {
      std::print(stream, "\n{} stage: resumed from binary restart at cycle {} of {} on {} replicas\n", stageName,
                 startCycle, numberOfCycles, numberOfReplicas);
    }
    std::flush(stream);
  }

  // Snapshot cumulative swaps after the first half, including any pre-initialization
  // sweeps. The JSON is checkpointed. Subtracting these counts preserves pairing
  // parity and the full exchange statistics when refinement is skipped.
  const bool measureLadder = stage == SimulationStage::Initialization && wham.adaptiveLadder &&
                             autoExternalPressures && numberOfTemperatures == 1uz && numberOfPressures >= 3uz &&
                             numberOfEquilibrationCycles != 0uz && !deferInitialLadderAdjustment(*this);
  const auto warmupCycles = numberOfCycles / 2uz;
  auto saveWarmup = [&]()
  {
    const auto& top = systems.back();
    const auto n = top.numberOfIntegerMoleculesPerComponent[top.tmmcComponent()];
    outputJson["initialization"]["ladderWarmup"] = {{"sweeps", swapSweeps},
                                                    {"topLoading", n},
                                                    {"attempts", swapAttemptsPerPressurePair},
                                                    {"accepted", swapAcceptedPerPressurePair}};
  };
  if (measureLadder && warmupCycles == 0uz && startCycle == 0uz) saveWarmup();

  const bool automatic = automaticEquilibration && stage == SimulationStage::Equilibration;
  const bool autoProduction = wham.automaticProduction && stage == SimulationStage::Production;
  // Even a short run needs two opportunities to meet the precision target.
  const auto epochs = autoProduction ? std::max(2uz, numberOfCycles / numberOfBlocks / 2000uz) : 1uz;
  const auto interval = loadingInterval(rescaleWangLandauEvery);
  auto batchCycles = automatic ? loadingBatchCycles(outputJson["output"]["equilibration"], interval) : interval;
  const bool measureOverlap = automatic && numberOfTemperatures == 1uz && numberOfPressures > 1uz;
  // Without a saved overlap batch, start fresh exchange counts at the resume point.
  if (measureOverlap && (!startCycle || ladderHistograms.empty()))
  {
    lastPairAttempts = swapAttemptsPerPressurePair;
    lastPairAccepted = swapAcceptedPerPressurePair;
    if (startCycle < numberOfCycles) stationaryChecks = 0;
  }
  if (measureOverlap || measureLadder) ladderHistograms.resize(numberOfReplicas);
  if (automatic && loadingBatchSums.empty())
    loadingBatchSums.assign(numberOfReplicas, std::vector<double>(loadingSubblocks));
  bool stageEnded = false;
  std::exception_ptr checkError;

  // the stage wall time is added up to every checkpoint the barrier completion writes, so that a mid-stage or
  // shutdown restart file holds the time spent so far (it was only added once the stage loop had returned)
  std::chrono::steady_clock::time_point stageTimeMark = t1;
  auto accumulateStageTime = [this, stage, &stageTimeMark]() noexcept
  {
    const std::chrono::steady_clock::time_point now = std::chrono::steady_clock::now();
    switch (stage)
    {
      case SimulationStage::PreInitialization:
        totalPreInitializationSimulationTime += (now - stageTimeMark);
        break;
      case SimulationStage::Initialization:
        totalInitializationSimulationTime += (now - stageTimeMark);
        break;
      case SimulationStage::Equilibration:
        totalEquilibrationSimulationTime += (now - stageTimeMark);
        break;
      case SimulationStage::Production:
        totalProductionSimulationTime += (now - stageTimeMark);
        break;
      default:
        break;
    }
    totalSimulationTime += (now - stageTimeMark);
    stageTimeMark = now;
  };

  // The barrier completion performs the swap sweeps and writes the
  // periodic binary restart file (all worker threads are parked, so the state is consistent)
  auto onAllArrived = [&]() noexcept
  {
    const std::size_t completedCycles = checkpointCycle.load(std::memory_order_relaxed);
    if (parallelTemperingSwapEvery != 0uz && completedCycles % parallelTemperingSwapEvery == 0uz)
    {
      performSwapSweep(stage, numberOfCycles);
    }
    // an automatic equilibration ends for all threads at once, before the checkpoint below is written: the number
    // of equilibration cycles becomes the number done
    try
    {
      if (measureLadder && completedCycles == warmupCycles) saveWarmup();
      if (automatic && completedCycles % interval == 0uz)
      {
        for (std::size_t i = 0; i < lambdaMatrices.size(); ++i)
          lambdaMatrices[i].check(systems[i].components[systems[i].tmmcComponent()].lambdaGC.biasFactor);
        const bool loadingDue = completedCycles % batchCycles == 0uz;
        if (loadingDue) checkLoadingStationarity();
        if (measureOverlap) refinePressureLadder(completedCycles);
        // Long-lived phase visits can span an entire batch. Double on
        // aligned boundaries only, leaving room for three full batches.
        // Overlap and lambda checks keep their original, faster cadence.
        if (previousLoadingMeans.empty())
          batchCycles = interval;  // A ladder move discarded any partial batch.
        else if (loadingDue && !stationaryChecks && batchCycles / interval < 8uz &&
                 (completedCycles / batchCycles) % 8uz == 0uz && (numberOfCycles - completedCycles) / batchCycles >= 6uz)
        {
          batchCycles *= 2uz;
          outputJson["output"]["equilibration"]["loadingBatchCycles"] = batchCycles;
          std::print(stream, "Equilibration cycle {}: increased WHAM loading batch to {} cycles.\n",
                     completedCycles, batchCycles);
        }
        if (!lambdaMatrices.empty())
          std::print(stream, "Equilibration cycle {}: lambda matrices ready {}/{}, stationary loading checks {}.\n",
                     completedCycles, std::ranges::count_if(lambdaMatrices, &WHAMLambdaMatrix::ready),
                     lambdaMatrices.size(), stationaryChecks);
        // The last lambda matrix can qualify between loading batches.
        // The overlap check above invalidates the streak on a gap or ladder move.
        if (placeLadderForBETArea(completedCycles))
          batchCycles = interval;
        else if (equilibrationHasConverged())
        {
          numberOfEquilibrationCycles = completedCycles;
          stageEnded = true;
        }
      }
      if (autoProduction && completedCycles * epochs / numberOfCycles > productionEpochs)
      {
        ++productionEpochs;
        if (checkProductionPrecision(completedCycles) || outputJson["output"].contains("terminationReason"))
        {
          numberOfProductionCycles = completedCycles;
          stageEnded = true;
        }
      }
    }
    catch (...)
    {
      checkError = std::current_exception();
      stageEnded = true;
      return;
    }
    const bool stopRequested = GracefulShutdown::requested();
    const bool binaryRestartDue = writeBinaryRestartEvery != 0uz && (completedCycles % writeBinaryRestartEvery == 0uz ||
                                                                     completedCycles == numberOfCycles || stageEnded);
    if (binaryRestartDue || stopRequested)
    {
      accumulateStageTime();
      writeBinaryRestartFile(completedCycles);
    }
    // all worker threads are parked on this barrier, so the checkpoint just written is a
    // consistent snapshot: safe to exit here on a shutdown signal
    if (stopRequested)
    {
      // std::exit skips stack unwinding: flush the text output streams explicitly
      std::flush(stream);
      for (std::ofstream& replicaStream : replicaStreams) std::flush(replicaStream);
      GracefulShutdown::exitAfterCheckpoint();
    }
  };
  WalkerEwaldWorkspace::FrameworkPool frameworks;
  WalkerBarrier synchronizationPoint(workerCount(), onAllArrived);
  // Pressure is the fast index. Alternate the direction of complete rows
  // so a worker with a dense replica also gets a dilute one. An incomplete
  // row contains the lowest pressures. Keep RNGs and samples by replica id.
  const auto stride = workerCount();
  const bool balance = stride < numberOfReplicas && numberOfTemperatures == 1 &&
                       systems.front().forceField.useEwaldGuestPolarization;
  const auto scheduled = [&](std::size_t index)
  {
    if (!balance) return index;
    const auto row = index / stride;
    const auto slot = row % 2 && (row + 1) * stride <= numberOfReplicas
        ? row * stride + stride - 1 - index % stride : index;
    return numberOfReplicas - 1 - slot;
  };

  const std::size_t stageCycleOffset = absoluteCycleOffset;

  {
    std::vector<std::jthread> threads;
    threads.reserve(workerCount());
    for (std::size_t worker = 0; worker < workerCount(); ++worker)
    {
      threads.emplace_back(
          [&, worker]()
          {
            WalkerEwaldWorkspace scratch;
            for (auto index = worker; index < numberOfReplicas; index += stride)
            {
              const auto id = scheduled(index);
              auto& system = systems[id];
              WalkerEwaldWorkspace::Scope scope(scratch, system);
              if (stage == SimulationStage::PreInitialization || stage == SimulationStage::Initialization)
                system.precomputeTotalRigidEnergy();
              if (numberOfReplicas > 1) frameworks.share(system.fixedFrameworkStoredEik);
              system.runningEnergies = system.computeTotalEnergies();
            }
            BlockErrorEstimation estimation(numberOfBlocks, std::max(1uz, numberOfProductionCycles));
            for (std::size_t cycle = startCycle; cycle != numberOfCycles; ++cycle)
            {
              if (stage == SimulationStage::Production) estimation.setCurrentSample(cycle);
              // Keep the WHAM subblocks in time order for regrouping at each check.
              // Ancillary per-system averages use all their bins in each epoch.
              const auto sampleBlock =
                  autoProduction ? cycle * epochs * numberOfBlocks / numberOfCycles : estimation.currentBin;
              if (autoProduction) estimation.currentBin = sampleBlock % numberOfBlocks;
              for (auto index = worker; index < numberOfReplicas; index += stride)
              {
                const auto replicaId = scheduled(index);
                auto& system = systems[replicaId];
                WalkerEwaldWorkspace::Scope scope(scratch, system);
                performReplicaCycle(replicaId, stage, estimation.currentBin, sampleBlock);
                if ((measureLadder && cycle >= warmupCycles) || (measureOverlap && !hasAnyFractionalMolecule(system)))
                  recordLoading(ladderHistograms[replicaId], system);
                if (automatic)
                  loadingBatchSums[replicaId][(cycle % batchCycles) * loadingSubblocks / batchCycles] +=
                      static_cast<double>(system.numberOfIntegerMoleculesPerComponent[system.tmmcComponent()]);

                // time-evolution properties (number of molecules, volume): sampled over all stages,
                // indexed by the absolute cycle number; the writers gate on their own 'writeEvery'
                const std::size_t absoluteCycle = stageCycleOffset + cycle;
                system.samplePropertiesEvolution(absoluteCycle);
                if (system.propertyNumberOfMoleculesEvolution.has_value())
                {
                  system.propertyNumberOfMoleculesEvolution->writeOutput(replicaId, absoluteCycle);
                }
                if (system.propertyVolumeEvolution.has_value())
                {
                  system.propertyVolumeEvolution->writeOutput(replicaId, absoluteCycle);
                }

                if (stage == SimulationStage::Production)
                {
                  // the virial of this configuration before it is sampled: sampleProperties adds the current excess
                  // pressure to the pressure averages, and computed after it the first cycle sampled no virial and the
                  // others an earlier one. It is recomputed every tenth cycle and is a lagged sample of the same chain
                  // in between; after an accepted swap it is not (the replica holds a new configuration and the tensor
                  // of the one it gave away), so the first cycle after the swap recomputes it as well.
                  std::optional<std::pair<EnergyStatus, double3x3>> freshPressure{};
                  std::chrono::steady_clock::duration freshPressureTime{};
                  if (cycle % 10uz == 0uz || cycle % printEvery == 0uz || excessPressureIsStale[replicaId] != 0u)
                  {
                    excessPressureIsStale[replicaId] = 0u;
                    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
                    freshPressure = system.computeMolecularPressure();
                    system.currentEnergyStatus = freshPressure->first;
                    system.currentExcessPressureTensor = freshPressure->second / system.simulationBox.volume;
                    freshPressureTime = std::chrono::steady_clock::now() - start;
                  }
                  system.mc_moves_cputime.energyPressureComputation += freshPressureTime;
                  // The pressure is sampled on the schedule, whose cycles the tensor is computed for. The tensor
                  // recomputed after an accepted swap is not a sample: taken as one, the pressure average held an
                  // extra sample for every accepted swap and none for a rejected one, a selection of the
                  // configurations by the outcome of the swap.
                  const bool scheduledPressureSample = cycle % 10uz == 0uz || cycle % printEvery == 0uz;
                  system.sampleProperties(replicaId, estimation.currentBin, cycle, false, scheduledPressureSample);
                  // the force-based RDF needs the full gradients, which the moves leave out: sampled as in MonteCarlo
                  if (system.forceBasedRDFSampleDue(cycle))
                    system.sampleForceBasedRDFWithFullGradients(cycle, estimation.currentBin);

                  // the raw (N, U) reweighting sample of this replica. With a fractional molecule the samples are
                  // taken at every inner step (see performReplicaCycle).
                  if (!hasAnyFractionalMolecule(system))
                  {
                    if (cycle % sampleReweightingEvery == 0uz)
                    {
                      recordReweightingSample(replicaId, sampleBlock, 1.0);
                    }
                  }
                  else if ((cycle + 1uz) % mergeSamplesEvery == 0uz)
                  {
                    mergeSamplesOfLastBlock(reweightingSamples[replicaId], mergeEnergyCellWidth / system.beta);
                  }

                  // analysis-property files (RDFs, density grid, histograms, molecule properties);
                  // the writers gate on their own 'writeEvery'
                  writeReplicaAnalysisOutputs(system, replicaId, cycle);

                  // energy/pressure averages for the per-replica final report
                  if (cycle % 10uz == 0uz || cycle % printEvery == 0uz)
                  {
                    const std::pair<EnergyStatus, double3x3> molecularPressure = *freshPressure;
                    system.averageEnergies.addSample(estimation.currentBin, molecularPressure.first, system.weight());
                  }
                }

                // the step sizes are tuned while the system equilibrates only: an adaptive kernel during production
                // makes the chain depend on its history and breaks detailed balance
                if (stage != SimulationStage::Production && (cycle + 1uz) % optimizeMCMovesEvery == 0uz)
                {
                  system.optimizeMCMoves();
                }

                // Wang-Landau biasing-factor adjustment (all state is owned by this replica)
                if (stage == SimulationStage::Equilibration && (cycle + 1uz) % rescaleWangLandauEvery == 0uz)
                {
                  const PropertyLambdaProbabilityHistogram::WangLandauPhase adjust =
                      automatic ? PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactorsWhenFlat
                                : PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors;
                  for (Component& component : system.components)
                  {
                    if (lambdaMatrices.empty() || &component != &system.components[system.tmmcComponent()])
                      component.lambdaGC.WangLandauIteration(adjust);
                  }
                  system.pairSwapLambdaWangLandauIteration(adjust);
                  system.reactionLambdaWangLandauIteration(adjust);
                }

                if (cycle % printEvery == 0uz)
                {
                  // Each replica stream has a single writer.
                  system.loadings = LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent,
                                                system.simulationBox);

                  std::ostream replicaStream(replicaStreams[replicaId].rdbuf());
                  switch (stage)
                  {
                    case SimulationStage::PreInitialization:
                      std::print(replicaStream, "{}", system.writePreInitializationStatusReport(cycle, numberOfCycles));
                      break;
                    case SimulationStage::Initialization:
                      std::print(replicaStream, "{}", system.writeInitializationStatusReport(cycle, numberOfCycles));
                      break;
                    case SimulationStage::Equilibration:
                      std::print(replicaStream, "{}", system.writeEquilibrationStatusReportMC(cycle, numberOfCycles));
                      break;
                    case SimulationStage::Production:
                    {
                      std::string status_line = std::format("Current cycle: {} out of {}\n", cycle, numberOfCycles);
                      std::print(
                          replicaStream, "{}",
                          system.writeProductionStatusReportMC(status_line, std::make_pair(cycle, numberOfCycles)));
                      break;
                    }
                    default:
                      break;
                  }
                  std::flush(replicaStream);
                }
              }
              // the only synchronization point between the threads: the configuration-swap sweep
              // and the periodic binary-restart checkpoint, both performed by the barrier completion, and a
              // regular check for a shutdown signal (a run without swaps and without binary restarts never
              // reached the barrier and ignored the signal until the stage was over)
              const bool swapDue =
                  parallelTemperingSwapEvery != 0uz && (cycle + 1uz) % parallelTemperingSwapEvery == 0uz;
              const bool binaryRestartDue =
                  writeBinaryRestartEvery != 0uz &&
                  ((cycle + 1uz) % writeBinaryRestartEvery == 0uz || cycle + 1uz == numberOfCycles);
              const bool shutdownCheckDue = (cycle + 1uz) % GracefulShutdown::checkEvery == 0uz;
              const bool convergenceCheckDue =
                  (measureLadder && cycle + 1uz == warmupCycles) ||
                  (automatic && (cycle + 1uz) % interval == 0uz) ||
                  (autoProduction && (cycle + 1uz) * epochs / numberOfCycles != cycle * epochs / numberOfCycles);
              if (swapDue || binaryRestartDue || shutdownCheckDue || convergenceCheckDue)
              {
                if (worker == 0uz)
                {
                  checkpointCycle.store(cycle + 1uz, std::memory_order_relaxed);
                }
                synchronizationPoint.wait(worker);
                // (written by the barrier completion only, while the threads are parked)
                if (stageEnded) break;
              }
            }
          });
    }
    // jthreads join on scope exit
  }

  if (checkError) std::rethrow_exception(checkError);
  absoluteCycleOffset += automatic        ? numberOfEquilibrationCycles
                         : autoProduction ? numberOfProductionCycles
                                          : numberOfCycles;
  if (automatic) writeAutomaticEquilibration();
  if (autoProduction && outputJson["output"].contains("terminationReason"))
    std::print(stream, "{}",
               noBETAreaConclusion("WHAM", numberOfProductionCycles, outputJson["output"]["productionChecks"].back()));
  else if (autoProduction && successfulChecks < 2uz)
    std::print(stream,
               "WARNING: WHAM reached the production limit of {} cycles without two consecutive precision passes.\n",
               numberOfProductionCycles);

  accumulateStageTime();
}

void ReweightedHistogram::output()
{
  std::size_t numberOfSteps = std::accumulate(stepsPerReplica.begin(), stepsPerReplica.end(), 0uz);

  MCMoveCpuTime total;
  MCMoveStatistics countTotal;
  for (const System& system : systems)
  {
    total += system.mc_moves_cputime;
    countTotal += system.mc_moves_statistics;
    for (const Component& component : system.components)
    {
      countTotal += component.mc_moves_statistics;
    }
  }

  std::print(stream, "\n");
  std::print(stream, "========================================================================================================================\n");
  std::print(stream, "                             Simulation finished!\n");
  std::print(stream, "========================================================================================================================\n");
  std::print(stream, "\n");

  // energy drift check of every replica (energies recomputed in parallel, capped at the worker count);
  // the final state used by the per-replica reports is refreshed in the same pass
  std::vector<RunningEnergy> recomputed(systems.size());
  {
    std::vector<std::jthread> threads;
    threads.reserve(workerCount());
    for (std::size_t worker = 0; worker < workerCount(); ++worker)
    {
      threads.emplace_back(
          [this, worker, &recomputed]()
          {
            WalkerEwaldWorkspace scratch;
            for (auto replicaId = worker; replicaId < systems.size(); replicaId += workerCount())
            {
              System& system = systems[replicaId];
              WalkerEwaldWorkspace::Scope scope(scratch, system);
              recomputed[replicaId] = system.computeTotalEnergies();

              std::pair<EnergyStatus, double3x3> molecularPressure = system.computeMolecularPressure();
              system.currentEnergyStatus = molecularPressure.first;
              system.currentExcessPressureTensor = molecularPressure.second / system.simulationBox.volume;
              system.loadings = LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent,
                                            system.simulationBox);
            }
          });
    }
  }

  writeReplicaFinalReports(recomputed);

  // final directly-measured adsorption isotherms (also covers runs with the swaps disabled)
  writeIsothermSnapshot();

  std::print(stream, "Energy drift per replica\n");
  std::print(stream, "========================================================================================================================\n\n");
  for (std::size_t replicaId = 0; replicaId < systems.size(); ++replicaId)
  {
    const RunningEnergy drift = systems[replicaId].runningEnergies - recomputed[replicaId];
    std::print(stream, "    replica {:4d} (temperature {:10.4f} [K], pressure {:13.5e} [Pa]): drift {: .6e} [K]\n",
               replicaId, systems[replicaId].temperature, systems[replicaId].input_pressure,
               Units::EnergyToKelvin * drift.potentialEnergy());
  }
  std::print(stream, "\n\n");

  std::print(stream, "Production run counting of the MC moves summed over replicas and components\n");
  std::print(stream, "========================================================================================================================\n\n");
  std::print(stream, "{}", countTotal.writeMCMoveStatistics(numberOfSteps));
  std::print(stream, "\n\n");

  std::print(stream, "Replica-exchange swap statistics\n");
  std::print(stream, "========================================================================================================================\n\n");
  std::print(stream, "    sweeps:    {}\n", swapSweeps);
  std::print(stream, "    attempts:  {}\n", swapAttempts);
  std::print(stream, "    accepted:  {} ({:.4f} %)\n\n", swapAccepted,
             100.0 * static_cast<double>(swapAccepted) / static_cast<double>(std::max(1uz, swapAttempts)));

  // low acceptance for a particular pair marks a bottleneck in the grid (configurations cannot
  // migrate past it); consider a denser ladder around such a pair
  if (numberOfTemperatures > 1uz)
  {
    std::print(stream, "    temperature direction (aggregated over the pressures)\n");
    std::print(stream, "    pair (indices)     temperature [K]           attempts    accepted    acceptance\n");
    std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    for (std::size_t temperatureIndex = 0; temperatureIndex + 1 < numberOfTemperatures; ++temperatureIndex)
    {
      std::print(stream, "    {:4d} - {:<4d}   {:10.4f} - {:<10.4f}   {:9d}   {:9d}    {:8.4f} %\n", temperatureIndex,
                 temperatureIndex + 1, temperatures[temperatureIndex], temperatures[temperatureIndex + 1],
                 swapAttemptsPerTemperaturePair[temperatureIndex], swapAcceptedPerTemperaturePair[temperatureIndex],
                 100.0 * static_cast<double>(swapAcceptedPerTemperaturePair[temperatureIndex]) /
                     static_cast<double>(std::max(1uz, swapAttemptsPerTemperaturePair[temperatureIndex])));
    }
    std::print(stream, "\n");
  }
  if (numberOfPressures > 1uz)
  {
    std::print(stream, "    pressure direction (aggregated over the temperatures)\n");
    std::print(stream, "    pair (indices)     pressure [Pa]                 attempts    accepted    acceptance\n");
    std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    for (std::size_t pressureIndex = 0; pressureIndex + 1 < numberOfPressures; ++pressureIndex)
    {
      std::print(stream, "    {:4d} - {:<4d}   {:12.5e} - {:<12.5e}   {:9d}   {:9d}    {:8.4f} %\n", pressureIndex,
                 pressureIndex + 1, pressures[pressureIndex], pressures[pressureIndex + 1],
                 swapAttemptsPerPressurePair[pressureIndex], swapAcceptedPerPressurePair[pressureIndex],
                 100.0 * static_cast<double>(swapAcceptedPerPressurePair[pressureIndex]) /
                     static_cast<double>(std::max(1uz, swapAttemptsPerPressurePair[pressureIndex])));
    }
    std::print(stream, "\n");
  }
  std::print(stream, "\n");

  // the multiple-histogram reweighting analysis: combines the pooled (N, U) samples of all
  // replicas and writes the reweighted isotherms and free energies
  performReweightingAnalysis();

  std::print(stream, "Production run CPU timings of the MC moves summed over replicas and components\n");
  std::print(stream, "========================================================================================================================\n\n");
  std::print(stream, "{}", total.writeMCMoveCPUTimeStatistics(totalProductionSimulationTime));
  std::print(stream, "Pre-initialization simulation time: {:14f} [s]\n", totalPreInitializationSimulationTime.count());
  std::print(stream, "Initalization simulation time:  {:14f} [s]\n", totalInitializationSimulationTime.count());
  std::print(stream, "Equilibration simulation time:  {:14f} [s]\n", totalEquilibrationSimulationTime.count());
  std::print(stream, "Production simulation time:     {:14f} [s]\n", totalProductionSimulationTime.count());
  std::print(stream, "Reweighting analysis time:      {:14f} [s]\n", totalReweightingAnalysisTime.count());
  std::print(stream, "Total simulation time:          {:14f} [s]\n",
             (totalSimulationTime + totalReweightingAnalysisTime).count());
  std::print(stream, "\n\n");
  std::flush(stream);

  outputJson["output"]["numberOfSteps"] = numberOfSteps;
  outputJson["output"]["replicaExchange"]["sweeps"] = swapSweeps;
  outputJson["output"]["replicaExchange"]["attempts"] = swapAttempts;
  outputJson["output"]["replicaExchange"]["accepted"] = swapAccepted;
  outputJson["output"]["replicaExchange"]["attemptsPerTemperaturePair"] = swapAttemptsPerTemperaturePair;
  outputJson["output"]["replicaExchange"]["acceptedPerTemperaturePair"] = swapAcceptedPerTemperaturePair;
  outputJson["output"]["replicaExchange"]["attemptsPerPressurePair"] = swapAttemptsPerPressurePair;
  outputJson["output"]["replicaExchange"]["acceptedPerPressurePair"] = swapAcceptedPerPressurePair;
  outputJson["output"]["cpuTimings"]["preInitialization"] = totalPreInitializationSimulationTime.count();
  outputJson["output"]["cpuTimings"]["initialization"] = totalInitializationSimulationTime.count();
  outputJson["output"]["cpuTimings"]["equilibration"] = totalEquilibrationSimulationTime.count();
  outputJson["output"]["cpuTimings"]["production"] = totalProductionSimulationTime.count();
  outputJson["output"]["cpuTimings"]["reweightingAnalysis"] = totalReweightingAnalysisTime.count();
  outputJson["output"]["cpuTimings"]["total"] = (totalSimulationTime + totalReweightingAnalysisTime).count();

  std::ofstream json(outputJsonFileName);
  json << outputJson.dump(4);
}

void ReweightedHistogram::writeIsothermSnapshot() const
{
  // one isotherm file per temperature: every replica along the pressure ladder contributes one
  // directly-measured point, assembled from the per-replica block averages
  for (std::size_t temperatureIndex = 0; temperatureIndex < numberOfTemperatures; ++temperatureIndex)
  {
    std::ofstream isotherm(std::format("wham/isotherm_{}.reweighted_histogram.txt",
                                       temperatures[temperatureIndex]),
                           std::ios::trunc);

    std::print(isotherm, "# Reweighted histogram: directly-measured adsorption isotherm at {} [K]\n",
               temperatures[temperatureIndex]);
    std::print(isotherm, "# one block per component (gnuplot 'index'), rows ordered by increasing pressure\n");
    std::print(isotherm, "# errors are the block confidence-interval errors (zero until three blocks are filled)\n");
    std::print(isotherm, "# column 1: fugacity [Pa]\n");
    std::print(isotherm, "# column 2, 3: absolute loading, error [molecules / simulation supercell]\n");
    std::print(isotherm, "# column 4, 5: absolute loading, error [molecules / unit cell]\n");
    std::print(isotherm, "# column 6, 7: absolute loading, error [mol/kg-framework]\n");
    std::print(isotherm, "# column 8, 9: absolute loading, error [mg/g-framework]\n");
    std::print(isotherm, "# column 10: pressure [Pa]\n");

    const System& front = systems[replicaIndex(temperatureIndex, 0)];
    for (std::size_t componentId = 0; componentId < front.components.size(); ++componentId)
    {
      std::print(isotherm, "\n\n# component {} ({})\n", componentId, front.components[componentId].name);

      for (std::size_t pressureIndex = 0; pressureIndex < numberOfPressures; ++pressureIndex)
      {
        const System& system = systems[replicaIndex(temperatureIndex, pressureIndex)];
        const Component& component = system.components[componentId];

        const double fugacity =
            component.molFraction * component.fugacityCoefficient.value_or(1.0) * system.input_pressure;

        const auto [loadingAverage, loadingError] = system.averageLoadings.average();
        const double moleculesInSupercell = loadingAverage.numberOfMolecules[componentId];
        const double moleculesInSupercellError = loadingError.numberOfMolecules[componentId];

        // without a framework the per-unit-cell and per-framework-mass units are not defined
        double toMoleculesPerUnitCell = 1.0;
        double toMolePerKg = 0.0;
        double toMgPerG = 0.0;
        if (system.framework.has_value())
        {
          const int3 numberOfUnitCells = system.framework->numberOfUnitCells;
          toMoleculesPerUnitCell =
              1.0 / static_cast<double>(numberOfUnitCells.x * numberOfUnitCells.y * numberOfUnitCells.z);
          // (a framework without mass has no loading per kg, see System::frameworkMass)
          if (const std::optional<double> frameworkMass = system.frameworkMass(); frameworkMass.has_value())
          {
            toMolePerKg = 1000.0 / frameworkMass.value();
            toMgPerG = 1000.0 * component.totalMass / frameworkMass.value();
          }
        }

        std::print(isotherm,
                   "{: .6e}   {: .6e} {: .6e}   {: .6e} {: .6e}   {: .6e} {: .6e}   {: .6e} {: .6e}   {: .6e}\n",
                   fugacity, moleculesInSupercell, moleculesInSupercellError,
                   toMoleculesPerUnitCell * moleculesInSupercell, toMoleculesPerUnitCell * moleculesInSupercellError,
                   toMolePerKg * moleculesInSupercell, toMolePerKg * moleculesInSupercellError,
                   toMgPerG * moleculesInSupercell, toMgPerG * moleculesInSupercellError, system.input_pressure);
      }
    }
  }
}

bool ReweightedHistogram::checkProductionPrecision(std::size_t cycles)
{
  const auto previous = outputJson["output"]["productionChecks"].size();
  performReweightingAnalysis(cycles);
  auto& history = outputJson["output"]["productionChecks"];
  if (history.size() == previous) history.push_back({{"cycles", cycles}, {"complete", false}});
  auto& check = history.back();
  const bool complete = check.at("complete").get<bool>();
  const bool eligible = complete && (!automaticEquilibration || equilibrationHasConverged());
  const auto loadingTarget = wham.targetRelativeLoadingError;
  const auto betTarget = wham.targetRelativeBETAreaError;
  check["targetRelativeLoadingError"] = nullptr;
  check["targetRelativeBETAreaError"] = nullptr;
  check["loadingConverged"] = nullptr;
  bool precise = eligible;
  if (loadingTarget)
  {
    const bool loadingPass = eligible && check.at("maxRelativeLoadingError").get<double>() <= *loadingTarget;
    check["targetRelativeLoadingError"] = *loadingTarget;
    check["loadingConverged"] = loadingPass;
    precise &= loadingPass;
  }

  // A plateau or an incomplete check breaks the streak. A precise but shifted
  // area starts a new streak, even when the fitted window has moved.
  const auto* prior = previous ? &history[previous - 1uz] : nullptr;
  bool confirms = prior && prior->value("cycles", 0uz) < cycles;
  auto& output = outputJson["output"];
  output.erase("terminationReason");
  if (betTarget)
  {
    check["targetRelativeBETAreaError"] = *betTarget;
    check["betRelativeChange"] = nullptr;
    const bool valid = complete && check.value("betStatus", "") == "Valid" && check.contains("betArea");
    const bool persistent = persistentInvalidBET(check, prior, eligible);
    const bool loadingReady = !loadingTarget || (check.at("loadingConverged") == true && confirms &&
                                                 prior->contains("loadingConverged") &&
                                                 prior->at("loadingConverged") == true);
    if (persistent && loadingReady)
    {
      check["terminationReason"] = noBETAreaReason(check);
      output["terminationReason"] = noBETAreaReason(check);
    }
    check["betValid"] = valid;
    // The error of a single check comes from five blocks and scatters by a third itself, and a run that stops where it
    // is low stops at the checks that underestimate it. The variance of the area goes down as one over the length of
    // the production, so that every check so far measures the same product of the two: its mean over the checks gives
    // the error at the present length. Each check counts by its length: the monolayer point jumps between the blocks
    // of a short run, and the first check, with several times the error that is left later on, would keep the mean up.
    double errorEstimate = 0.0;
    if (valid)
    {
      double varianceTimesCycles = 0.0, weights = 0.0;
      std::size_t estimates = 0;
      for (const auto& entry : history)
      {
        if (!entry.contains("betRelativeAreaError") || entry.value("betStatus", "") != "Valid") continue;
        const double relative = entry.at("betRelativeAreaError").get<double>();
        const double length = entry.at("cycles").get<double>();
        varianceTimesCycles += length * relative * relative * length;
        weights += length;
        ++estimates;
      }
      errorEstimate = std::sqrt(varianceTimesCycles / weights / static_cast<double>(cycles));
      check["betPooledRelativeAreaError"] = errorEstimate;
      check["betErrorEstimates"] = estimates;
    }
    const bool areaPass = eligible && valid && errorEstimate <= *betTarget;
    precise &= areaPass;
    confirms = confirms && valid && prior->value("betValid", false) && prior->value("betStatus", "") == "Valid";
    if (confirms)
    {
      const double last = prior->at("betArea").get<double>();
      const double change = std::abs(check.at("betArea").get<double>() - last) / last;
      check["betRelativeChange"] = change;
      confirms = change <= *betTarget;
    }
    const bool stable = areaPass && confirms && prior->value("betConsecutivePasses", 0uz) > 0uz;
    check["betConsecutivePasses"] = stable ? 2uz : areaPass ? 1uz : 0uz;
    check["betConverged"] = stable;
  }
  successfulChecks = !precise ? 0uz : confirms ? successfulChecks + 1uz : 1uz;
  check["precise"] = precise;
  check["consecutive"] = successfulChecks;
  const bool converged = successfulChecks >= 2uz;
  outputJson["output"]["productionConverged"] = converged;
  std::print(stream, "WHAM production check at {} cycles: {} consecutive passes\n", cycles, successfulChecks);
  if (check.contains("betStatus"))
    std::print(stream, "    BET status  {} ({} consecutive stable checks without a BET area)\n",
               check.at("betStatus").get<std::string>(), check.at("invalidBETChecks").get<std::size_t>());
  if (check.contains("betPooledRelativeAreaError"))
    std::print(stream,
               "    BET area    {:.2f} m²/g, error {:.2f} % by this check and {:.2f} % by all {} checks, "
               "target {:.2f} %\n",
               check.at("betArea").get<double>(), 100.0 * check.at("betRelativeAreaError").get<double>(),
               100.0 * check.at("betPooledRelativeAreaError").get<double>(),
               check.at("betErrorEstimates").get<std::size_t>(), 100.0 * *betTarget);
  if (check.contains("disconnectedPairs"))
    for (const auto& pair : check.at("disconnectedPairs"))
    {
      // Leave-one-out details are in JSON. The text log lists the pooled and individual block gaps.
      if (pair.contains("omittedBlock")) continue;
      const auto label =
          pair.contains("block") ? std::format("block {}", pair.at("block").get<std::size_t>()) : "pooled";
      std::print(stream, "    {} disconnected pair {}-{} ({:.6g}, {:.6g} K, {:.6g}, {:.6g} Pa), N ranges {}, gap {}\n",
                 label, pair.at("replicas")[0].get<std::size_t>(), pair.at("replicas")[1].get<std::size_t>(),
                 pair.at("temperatures")[0].get<double>(), pair.at("temperatures")[1].get<double>(),
                 pair.at("pressures")[0].get<double>(), pair.at("pressures")[1].get<double>(), pair.at("ranges").dump(),
                 pair.at("gap").get<std::size_t>());
    }
  return converged;
}

void ReweightedHistogram::performReweightingAnalysis(std::size_t checkCycle)
{
  std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();

  if (!checkCycle)
  {
    std::print(stream, "Multiple-histogram reweighting (WHAM) analysis\n");
    std::print(stream, "========================================================================================================================\n\n");
  }

  double totalNumberOfSamples = 0.0;
  for (const std::vector<Sample>& samples : reweightingSamples)
  {
    for (const Sample& sample : samples) totalNumberOfSamples += sample.weight;
  }
  if (!(totalNumberOfSamples > 0.0))
  {
    whamConverged = false;  // nothing was solved: an empty analysis is not a converged one
    whamResidual = 0.0;
    whamIterations = 0uz;
    whamUnconvergedBlocks = 0uz;
    whamDisconnectedBlocks = 0uz;
    whamUnconvergedBlockDetails.clear();
    if (!checkCycle)
      std::print(stream, "    no (N, U) samples were collected (no production cycles); analysis skipped\n\n\n");
    return;
  }

  if (!checkCycle) reweightedIsotherms.clear();

  // per-state (replica) thermodynamic fields, all in internal units: the reduced potential of a
  // sample (N, U) at state i is u_i = beta_i U - N ln(beta_i f_i)
  std::vector<double> stateBeta(numberOfReplicas);
  std::vector<double> stateLogBetaFugacity(numberOfReplicas);
  for (std::size_t stateId = 0; stateId < numberOfReplicas; ++stateId)
  {
    const System& system = systems[stateId];
    const Component& component = system.components[system.tmmcComponent()];
    const double fugacity = component.molFraction * component.fugacityCoefficient.value_or(1.0) * system.pressure;
    stateBeta[stateId] = system.beta;
    stateLogBetaFugacity[stateId] = std::log(system.beta * fugacity);
  }
  // A flexible adsorbate on a temperature ladder is sampled at the activity beta f e^{-L(beta)}, with L the ln of
  // what its insertions divide beta f by ('Component::logInsertionNormalization'): the sample (N, U) has the
  // weight -N L(beta) next to N ln(beta f). Zero where no reference is needed.
  //
  // The replicas and the state points that are reweighted to have each their own. That of a replica describes how
  // its samples were made and holds the weight the replica was run with. That of a target is the ln of the
  // intramolecular configuration integral, so that the target is at the fugacity it is reported at. The two are
  // the same unless an 'IdealGasRosenbluthWeight' was given that is not the weight of the growth. (One table over
  // the temperatures held both, with the replica's value at the temperature of a replica: the isotherms, heats
  // and coexistence points then jumped at those temperatures.)
  std::vector<double> stateLogNormalization(numberOfReplicas);
  for (std::size_t stateId = 0; stateId < numberOfReplicas; ++stateId)
  {
    const System& system = systems[stateId];
    stateLogNormalization[stateId] =
        system.components[system.tmmcComponent()].logInsertionNormalization.value_or(0.0);
  }
  auto targetLogNormalizationAt = [&](double beta)
  {
    // (within a rounding: a beta computed again as 1 / (k_B T) need not have the bits of the one stored)
    auto matches = [&](double other) { return std::abs(other - beta) <= 1.0e-12 * std::abs(beta); };
    for (std::size_t i = 0; i < reweightingTemperatures.size() && i < reweightingLogNormalization.size(); ++i)
    {
      if (matches(1.0 / (Units::KB * reweightingTemperatures[i]))) return reweightingLogNormalization[i];
    }
    // a temperature that is not in the list of targets has only the value of a replica
    for (std::size_t stateId = 0; stateId < numberOfReplicas; ++stateId)
    {
      if (matches(stateBeta[stateId])) return stateLogNormalization[stateId];
    }
    return 0.0;
  };

  // At a common temperature beta U cancels from every likelihood ratio.
  // Keep the conditional energy means for q_st and the original bins for the DOS file.
  const bool isothermal =
      std::ranges::all_of(systems, [&](const auto& system) { return system.temperature == temperatures.front(); }) &&
      std::ranges::all_of(reweightingTemperatures, [&](double t) { return t == temperatures.front(); });
  struct EnergyCell
  {
    double count{}, energySum{};
  };
  std::map<std::pair<std::uint32_t, std::uint32_t>, EnergyCell> energyCells;
  const auto blocksPerGroup = std::max(1uz, productionEpochs);
  // bin the pooled samples over (N, energy bin); the mean energy of the samples inside a bin is
  // used in the reduced potentials, which removes the leading-order binning error
  double energyMinimum = 1e300;
  double energyMaximum = -1e300;
  for (const std::vector<Sample>& samples : reweightingSamples)
  {
    for (const Sample& sample : samples)
    {
      energyMinimum = std::min(energyMinimum, sample.energy);
      energyMaximum = std::max(energyMaximum, sample.energy);
    }
  }
  constexpr std::size_t numberOfEnergyBins = 512uz;
  const double deltaEnergy =
      std::max((energyMaximum - energyMinimum) / static_cast<double>(numberOfEnergyBins), 1e-10);

  std::map<std::pair<std::uint32_t, std::uint32_t>, std::size_t> binIds;
  std::vector<std::uint32_t> binMoleculeCount;      // N of the bin
  std::vector<double> binEnergySum;                 // sum of the sampled energies in the bin
  std::vector<std::vector<double>> binBlockCounts;  // per-bin sample count per block
  // per bin: whether state i has a sample there in block j (at i * numberOfBlocks + j), for the overlap test
  std::vector<std::vector<bool>> binSampledBy;
  std::vector<std::vector<double>> stateBlockCounts(numberOfReplicas,
                                                    std::vector<double>(numberOfBlocks, 0.0));

  for (std::size_t stateId = 0; stateId < numberOfReplicas; ++stateId)
  {
    for (const Sample& sample : reweightingSamples[stateId])
    {
      const std::uint32_t energyBin = static_cast<std::uint32_t>(std::min(
          numberOfEnergyBins - 1uz,
          static_cast<std::size_t>(std::max(0.0, (sample.energy - energyMinimum) / deltaEnergy))));
      if (isothermal && !checkCycle)
      {
        auto& cell = energyCells[{sample.numberOfMolecules, energyBin}];
        cell.count += sample.weight;
        cell.energySum += sample.weight * sample.energy;
      }
      const auto block = sample.block / blocksPerGroup;
      if (block >= numberOfBlocks) throw std::runtime_error("WHAM sample outside the production blocks");
      const auto [it, inserted] =
          binIds.try_emplace(std::make_pair(sample.numberOfMolecules, isothermal ? 0u : energyBin), binIds.size());
      if (inserted)
      {
        binMoleculeCount.push_back(sample.numberOfMolecules);
        binEnergySum.push_back(0.0);
        binBlockCounts.emplace_back(numberOfBlocks, 0.0);
        binSampledBy.emplace_back(numberOfReplicas * numberOfBlocks, false);
      }
      const std::size_t binId = it->second;
      binEnergySum[binId] += sample.weight * sample.energy;
      binBlockCounts[binId][block] += sample.weight;
      binSampledBy[binId][stateId * numberOfBlocks + block] = true;
      stateBlockCounts[stateId][block] += sample.weight;
    }
  }
  const std::size_t numberOfBins = binIds.size();

  std::vector<double> binTotalCount(numberOfBins, 0.0);
  std::vector<double> binMeanEnergy(numberOfBins);
  for (std::size_t binId = 0; binId < numberOfBins; ++binId)
  {
    binTotalCount[binId] = std::accumulate(binBlockCounts[binId].begin(), binBlockCounts[binId].end(), 0.0);
    binMeanEnergy[binId] = binEnergySum[binId] / binTotalCount[binId];
  }

  // precomputed reduced potentials u_i(b) = beta_i U_b - N_b ln(beta_i f_i)
  std::vector<double> reducedPotential(numberOfBins * numberOfReplicas);
  for (std::size_t binId = 0; binId < numberOfBins; ++binId)
  {
    for (std::size_t stateId = 0; stateId < numberOfReplicas; ++stateId)
    {
      reducedPotential[binId * numberOfReplicas + stateId] =
          (isothermal ? 0.0 : stateBeta[stateId] * binMeanEnergy[binId]) -
          static_cast<double>(binMoleculeCount[binId]) *
              (stateLogBetaFugacity[stateId] - stateLogNormalization[stateId]);
    }
  }

  // the code base is compiled with -ffast-math, so infinities must not occur: empty bins/states
  // carry this finite 'log of zero' sentinel instead and drop out of the sums
    constexpr double logZero = -1e300;
  constexpr double logZeroThreshold = -1e299;

  // Whether the sampled states form one group linked through (N, U) bins in which both of them have samples
  // (of one block, or of all of them). The free-energy difference of two states is measured only there. The share
  // n_k exp(g_k - u_k(b)) of a state in the mixture of a bin is no such evidence: WHAM knows the samples of a bin
  // by their sum only, and two states with disjoint histograms still have a unique fixed point. A replica that
  // stays in the empty box (0, 0) and one that stays condensed at (N_1, U_1), on either side of a nucleation
  // barrier neither crosses, converge on g_1 = -(N_1 / 2) ln(f_1 / f_0), each credited with a share of the
  // samples of the other that is far above any threshold: a condensation step at sqrt(f_0 f_1) was reported as
  // converged, whatever the free energy of the condensed phase.
  //
  // Two states at one temperature are linked by a molecule count both of them sampled, whatever the energies: their
  // reduced potentials differ by -N ln(f_i / f_j) only, the energy drops out of the WHAM equations of the pair, and
  // both draw U at that N from one conditional distribution. Asked for a shared energy bin as well (512 of them,
  // against the few samples of a count in the tail where two pressures overlap), the neighbours of an isothermal
  // pressure ladder were reported as disconnected, and with them the blocks, which have 1/B of the samples each.
  nlohmann::json disconnectedPairs = nlohmann::json::array();
  auto statesAreConnected = [&](const std::vector<double>& logStateCounts,
                                const std::vector<double>& logDensityOfStates, const std::vector<bool>& blocks,
                                std::optional<std::size_t> singleBlock = {}) -> bool
  {
    std::vector<std::size_t> parent(numberOfReplicas);
    std::iota(parent.begin(), parent.end(), 0uz);
    auto find = [&](std::size_t k)
    {
      while (parent[k] != k)
      {
        parent[k] = parent[parent[k]];
        k = parent[k];
      }
      return k;
    };
    auto sampled = [&](std::size_t binId, std::size_t stateId)
    {
      const std::vector<bool>& flags = binSampledBy[binId];
      for (std::size_t j = 0; j < numberOfBlocks; ++j)
      {
        if (blocks[j] && flags[stateId * numberOfBlocks + j]) return true;
      }
      return false;
    };
    for (std::size_t binId = 0; binId < numberOfBins; ++binId)
    {
      if (logDensityOfStates[binId] <= logZeroThreshold) continue;
      std::optional<std::size_t> first;
      for (std::size_t stateId = 0; stateId < numberOfReplicas; ++stateId)
      {
        if (logStateCounts[stateId] <= logZeroThreshold || !sampled(binId, stateId)) continue;
        if (!first.has_value())
        {
          first = stateId;
          continue;
        }
        parent[find(stateId)] = find(first.value());
      }
    }
    std::vector<LoadingRange> ranges(numberOfReplicas);
    std::map<std::pair<std::uint32_t, double>, std::size_t> firstOfMoleculeCount;  // by (N, beta)
    for (std::size_t binId = 0; binId < numberOfBins; ++binId)
    {
      if (logDensityOfStates[binId] <= logZeroThreshold) continue;
      for (std::size_t stateId = 0; stateId < numberOfReplicas; ++stateId)
      {
        if (logStateCounts[stateId] <= logZeroThreshold || !sampled(binId, stateId)) continue;
        ranges[stateId].add(binMoleculeCount[binId]);
        const auto [it, inserted] =
            firstOfMoleculeCount.try_emplace(std::make_pair(binMoleculeCount[binId], stateBeta[stateId]), stateId);
        if (!inserted) parent[find(stateId)] = find(it->second);
      }
    }
    std::optional<std::size_t> root;
    for (std::size_t stateId = 0; stateId < numberOfReplicas; ++stateId)
    {
      if (logStateCounts[stateId] <= logZeroThreshold) continue;
      if (!root.has_value())
      {
        root = find(stateId);
      }
      else if (find(stateId) != root.value())
      {
        // Only report boundaries between distinct connected components. Another
        // sampled replica can bridge a pair whose own loading ranges are disjoint.
        const auto omitted = std::find(blocks.begin(), blocks.end(), false);
        auto recordGap = [&](std::size_t a, std::size_t b)
        {
          if (logStateCounts[a] <= logZeroThreshold || logStateCounts[b] <= logZeroThreshold || find(a) == find(b))
            return;
          nlohmann::json gap = {
              {"replicas", {a, b}},
              {"temperatures", {temperatures[a / numberOfPressures], temperatures[b / numberOfPressures]}},
              {"pressures", {pressures[a % numberOfPressures], pressures[b % numberOfPressures]}},
              {"ranges", {{ranges[a].low, ranges[a].high}, {ranges[b].low, ranges[b].high}}},
              {"gap", ranges[a].gap(ranges[b])}};
          if (singleBlock)
            gap["block"] = *singleBlock;
          else if (omitted != blocks.end())
            gap["omittedBlock"] = omitted - blocks.begin();
          disconnectedPairs.push_back(std::move(gap));
        };
        for (std::size_t i = 0; i < numberOfReplicas; ++i)
        {
          if (i % numberOfPressures) recordGap(i - 1, i);
          if (i >= numberOfPressures) recordGap(i - numberOfPressures, i);
        }
        return false;
      }
    }
    return true;
  };

  // Solve the gauge-fixed WHAM equations in log space. The Picard residual remains the convergence test.
  //     ln Omega_b = ln M_b - ln sum_i n_i exp(g_i - u_i(b))
  //     g_i        = -ln sum_b Omega_b exp(-u_i(b))
  // gauge-fixed on the first state with samples (a replica without samples in a block does not enter Omega, and
  // its g is arbitrary). Returns the number of iterations performed, the final residual, and whether the
  // sampled states overlap as one group.
  struct WhamConvergence
  {
    std::size_t iterations;
    double residual;
    bool connected;
  };
  std::size_t newtonSteps = 0;
  auto solveWham = [&](const std::vector<double>& logStateCounts, const std::vector<double>& logBinCounts,
                       std::vector<double>& freeEnergies, std::vector<double>& logDensityOfStates,
                       std::size_t maximumNumberOfIterations, const std::vector<bool>& blocks) -> WhamConvergence
  {
    const double tolerance = whamTolerance;
    std::vector<double> updatedFreeEnergies(numberOfReplicas);
    std::vector<bool> takesPart(numberOfReplicas, true);
    logDensityOfStates.assign(numberOfBins, logZero);
    std::size_t referenceState = 0uz;
    while (referenceState < numberOfReplicas && logStateCounts[referenceState] <= logZeroThreshold) ++referenceState;
    // no samples at all: nothing was solved, which is not a converged solution of connected states
    if (referenceState == numberOfReplicas || numberOfBins == 0uz) return {0uz, 1e30, false};

    // Omega_b from the current g_i
    auto updateDensity = [&]()
    {
      for (std::size_t binId = 0; binId < numberOfBins; ++binId)
      {
        if (logBinCounts[binId] <= logZeroThreshold)
        {
          logDensityOfStates[binId] = logZero;
          continue;
        }
        double largest = logZero;
        for (std::size_t stateId = 0; stateId < numberOfReplicas; ++stateId)
        {
          if (logStateCounts[stateId] <= logZeroThreshold) continue;
          largest = std::max(largest, logStateCounts[stateId] + freeEnergies[stateId] -
                                          reducedPotential[binId * numberOfReplicas + stateId]);
        }
        // no sampled state contributes to the bin (it can not hold samples then; guarded all the same, the
        // logarithm of an empty sum being undefined under -ffast-math)
        if (largest <= logZeroThreshold)
        {
          logDensityOfStates[binId] = logZero;
          continue;
        }
        double sum = 0.0;
        for (std::size_t stateId = 0; stateId < numberOfReplicas; ++stateId)
        {
          if (logStateCounts[stateId] <= logZeroThreshold) continue;
          sum += std::exp(logStateCounts[stateId] + freeEnergies[stateId] -
                          reducedPotential[binId * numberOfReplicas + stateId] - largest);
        }
        if (!(sum > 0.0))
        {
          logDensityOfStates[binId] = logZero;
          continue;
        }
        logDensityOfStates[binId] = logBinCounts[binId] - largest - std::log(sum);
      }
    };

    // Minimize sum_b M_b log(sum_i n_i exp(g_i-u_ib)) - sum_i n_i g_i.
    // Exclude the gauge and empty states. The Hessian is a sum of categorical
    // covariances. Use a damped Newton step when the reduced system is well
    // conditioned, retaining the fixed-point step as a fallback.
    std::vector<std::size_t> active;
    for (std::size_t i = referenceState + 1; i < numberOfReplicas; ++i)
      if (logStateCounts[i] > logZeroThreshold) active.push_back(i);
    const auto n = active.size();
    const double gaugeShift = freeEnergies[referenceState];
    for (auto& g : freeEnergies) g -= gaugeShift;
    auto newtonStep = [&]() -> bool
    {
      if (n == 0 || n > 128uz) return false;
      std::vector<double> h(n * n), step(n), share(n);
      for (std::size_t i = 0; i < n; ++i) step[i] = std::exp(logStateCounts[active[i]]);
      for (std::size_t b = 0; b < numberOfBins; ++b)
      {
        if (logBinCounts[b] <= logZeroThreshold) continue;
        const double count = std::exp(logBinCounts[b]);
        for (std::size_t i = 0; i < n; ++i)
        {
          const auto k = active[i];
          share[i] = std::exp(logStateCounts[k] + freeEnergies[k] - reducedPotential[b * numberOfReplicas + k] +
                              logDensityOfStates[b] - logBinCounts[b]);
          const double mass = count * share[i];
          step[i] -= mass;
          h[i * n + i] += mass * (1.0 - share[i]);
          for (std::size_t j = 0; j < i; ++j) h[i * n + j] -= mass * share[j];
        }
      }
      const auto negativeGradient = step;
      // Cholesky factorization and forward/back substitution.
      for (std::size_t i = 0; i < n; ++i)
      {
        const double scale = h[i * n + i];
        for (std::size_t j = 0; j <= i; ++j)
        {
          double v = h[i * n + j];
          for (std::size_t k = 0; k < j; ++k) v -= h[i * n + k] * h[j * n + k];
          if (j == i)
          {
            if (!(v > 1.e-13 * std::max(1.0, scale))) return false;
            h[i * n + i] = std::sqrt(v);
          }
          else
            h[i * n + j] = v / h[j * n + j];
        }
        for (std::size_t j = 0; j < i; ++j) step[i] -= h[i * n + j] * step[j];
        step[i] /= h[i * n + i];
      }
      double descent = 0.0, largestStep = 0.0;
      for (std::size_t i = n; i-- > 0;)
      {
        for (std::size_t j = i + 1; j < n; ++j) step[i] -= h[j * n + i] * step[j];
        step[i] /= h[i * n + i];
        if (!isFiniteValue(step[i]) || std::abs(step[i]) > 1.e12) return false;
        largestStep = std::max(largestStep, std::abs(step[i]));
        descent += step[i] * negativeGradient[i];
      }
      if (!(descent > 0.0)) return false;
      const auto old = freeEnergies;
      const auto density = logDensityOfStates;
      double alpha = 32.0 / std::max(32.0, largestStep);
      for (int attempt = 0; attempt < 12; ++attempt, alpha *= 0.5)
      {
        double change = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
          const auto k = active[i];
          freeEnergies[k] = old[k] + alpha * step[i];
          change -= std::exp(logStateCounts[k]) * alpha * step[i];
        }
        if (largestStep < 1.e-5) return true;  // objective differences below numerical resolution
        updateDensity();
        for (std::size_t b = 0; b < numberOfBins; ++b)
          if (logBinCounts[b] > logZeroThreshold)
            change += std::exp(logBinCounts[b]) * (density[b] - logDensityOfStates[b]);
        if (change <= -1.e-4 * alpha * descent) return true;
      }
      freeEnergies = old;
      return false;
    };

    std::size_t iteration = 0uz;
    double residual = 1e30;
    for (; iteration < maximumNumberOfIterations && residual > tolerance; ++iteration)
    {
      updateDensity();

      for (std::size_t stateId = 0; stateId < numberOfReplicas; ++stateId)
      {
        double largest = logZero;
        for (std::size_t binId = 0; binId < numberOfBins; ++binId)
        {
          if (logDensityOfStates[binId] <= logZeroThreshold) continue;
          largest = std::max(largest,
                             logDensityOfStates[binId] - reducedPotential[binId * numberOfReplicas + stateId]);
        }
        takesPart[stateId] = largest > logZeroThreshold;
        if (!takesPart[stateId])
        {
          updatedFreeEnergies[stateId] = 0.0;
          continue;
        }
        double sum = 0.0;
        for (std::size_t binId = 0; binId < numberOfBins; ++binId)
        {
          if (logDensityOfStates[binId] <= logZeroThreshold) continue;
          sum += std::exp(logDensityOfStates[binId] - reducedPotential[binId * numberOfReplicas + stateId] - largest);
        }
        updatedFreeEnergies[stateId] = -(largest + std::log(sum));
      }

      const double gauge = updatedFreeEnergies[referenceState];
      residual = 0.0;
      for (std::size_t stateId = 0; stateId < numberOfReplicas; ++stateId)
      {
        if (takesPart[stateId]) updatedFreeEnergies[stateId] -= gauge;  // the others stay at zero
        if (logStateCounts[stateId] <= logZeroThreshold) continue;  // an unsampled state does not take part
        residual = std::max(residual, std::abs(updatedFreeEnergies[stateId] - freeEnergies[stateId]));
      }
      if (residual <= tolerance || !newtonStep())
        freeEnergies = updatedFreeEnergies;
      else
        ++newtonSteps;
    }
    // the density of states that belongs to the returned free energies (inside the loop it is one iteration and
    // one gauge shift behind them)
    updateDensity();
    return {iteration, residual, statesAreConnected(logStateCounts, logDensityOfStates, blocks)};
  };

  // Reweights the density of states to an arbitrary state point (beta, ln(beta f)): the weight of
  // bin b is w_b ~ Omega_b exp(-beta U_b + N_b ln(beta f)). Returns the average molecule count
  // and the effective number of independent samples supporting the estimate (an overlap
  // diagnostic: small values flag extrapolation beyond the sampled (N, U) region).
  // The isosteric heat at the same state point, from the grand-canonical fluctuation identity
  //
  //   q_st = kT - (<NU> - <N><U>) / (<N^2> - <N>^2),
  //
  // which is the energy an added molecule brings with it, at the loading the state point sits at. It needs
  // no extra sampling: the moments come from the same reweighted bins as the loading, and U is the energy
  // that was stored with every (N, U) sample. Where the pore is empty or full the number fluctuations
  // vanish and the ratio is meaningless, which the caller sees as an empty value.
  //
  // <U_IG> is the mean intramolecular energy of the molecule in the ideal gas: zero for a rigid molecule, and
  // for a flexible one a number the component has to carry ('idealGasEnergy'). Without it the heat is too low by
  // <U_IG>, as the enthalpy of adsorption of a Monte Carlo run is; that was written out without a word.
  const Component& heatComponent = systems.front().components[systems.front().tmmcComponent()];
  // (and the energy a finite-cutoff charge method gives the molecule in isolation, which the sampled energy U holds
  // for every molecule: of the ideal gas too, and no part of the heat. Exact for a molecule of one conformation.)
  const double isolatedChargeEnergyOfAdsorbate =
      -systems.front().logIsolatedChargeWeightOfRigidComponent(systems.front().tmmcComponent()) / systems.front().beta;
  // <U_IG> of a flexible molecule depends on the temperature: at a reweighting temperature it is the one of the
  // replica at that temperature ('IdealGasEnergy' per temperature of the ladder), and none at a temperature that
  // no replica has (one number was used at every temperature). That of a rigid molecule is a constant.
  const bool flexibleHeatComponent = !heatComponent.rigid && heatComponent.atoms.size() > 1uz;
  std::map<double, double> idealGasEnergyOfBeta;
  for (const System& system : systems)
  {
    const Component& component = system.components[system.tmmcComponent()];
    if (component.idealGasEnergy.has_value()) idealGasEnergyOfBeta[system.beta] = component.idealGasEnergy.value();
  }
  auto idealGasEnergyAt = [&](double beta) -> std::optional<double>
  {
    if (!flexibleHeatComponent) return heatComponent.idealGasEnergy.value_or(0.0);
    for (const auto& [replicaBeta, energy] : idealGasEnergyOfBeta)
    {
      // (within a rounding: a beta computed again as 1 / (k_B T) need not have the bits of the one stored)
      if (std::abs(replicaBeta - beta) <= 1.0e-12 * std::abs(beta)) return energy;
    }
    return std::nullopt;
  };
  auto lacksIdealGasEnergyAt = [&](double temperature)
  { return !idealGasEnergyAt(1.0 / (Units::KB * temperature)).has_value(); };
  const bool isostericHeatLacksIdealGasEnergy =
      (flexibleHeatComponent && !heatComponent.idealGasEnergy.has_value()) ||
      std::ranges::any_of(reweightingTemperatures, lacksIdealGasEnergyAt);
  auto reweightIsostericHeat = [&](const std::vector<double>& logDensityOfStates, double beta,
                                   double logActivity) -> std::optional<double>
  {
    double largest = logZero;
    std::vector<double> logWeights(numberOfBins, logZero);
    for (std::size_t binId = 0; binId < numberOfBins; ++binId)
    {
      if (logDensityOfStates[binId] <= logZeroThreshold) continue;
      logWeights[binId] = logDensityOfStates[binId] - (isothermal ? 0.0 : beta * binMeanEnergy[binId]) +
                          static_cast<double>(binMoleculeCount[binId]) * logActivity;
      largest = std::max(largest, logWeights[binId]);
    }
    if (largest <= logZeroThreshold) return std::nullopt;

    double partitionSum = 0.0;
    for (std::size_t binId = 0; binId < numberOfBins; ++binId)
    {
      if (logWeights[binId] <= logZeroThreshold) continue;
      partitionSum += std::exp(logWeights[binId] - largest);
    }
    const double logPartition = largest + std::log(partitionSum);

    // The variance of N and its covariance with U about their means, with the weights divided by their sum as
    // it comes out of this loop. They were <N^2> - <N>^2 and <N U> - <N><U> with weights that add up to one to
    // rounding only: with a sum 1 + d the first is the variance less d <N>^2, and at a loading that does not
    // fluctuate (the pore full, or one bin with all the weight) that remainder, of either sign, was above the
    // limit below for some hundreds of molecules and gave a heat of adsorption where there is none.
    double sumOfWeights = 0.0;
    double averageMolecules = 0.0;
    double averageEnergy = 0.0;
    for (std::size_t binId = 0; binId < numberOfBins; ++binId)
    {
      if (logWeights[binId] <= logZeroThreshold) continue;
      const double weight = std::exp(logWeights[binId] - logPartition);
      sumOfWeights += weight;
      averageMolecules += weight * static_cast<double>(binMoleculeCount[binId]);
      averageEnergy += weight * binMeanEnergy[binId];
    }
    if (!(sumOfWeights > 0.0)) return std::nullopt;
    averageMolecules /= sumOfWeights;
    averageEnergy /= sumOfWeights;

    double varianceOfMolecules = 0.0;
    double covariance = 0.0;
    for (std::size_t binId = 0; binId < numberOfBins; ++binId)
    {
      if (logWeights[binId] <= logZeroThreshold) continue;
      const double weight = std::exp(logWeights[binId] - logPartition) / sumOfWeights;
      const double molecules = static_cast<double>(binMoleculeCount[binId]) - averageMolecules;
      varianceOfMolecules += weight * molecules * molecules;
      covariance += weight * molecules * (binMeanEnergy[binId] - averageEnergy);
    }
    if (!(varianceOfMolecules > 1e-8)) return std::nullopt;

    // q_st = -(Delta H) with the same ideal-gas reference as PropertyEnthalpy: kT + <U_IG> - cov(N, U) / var(N)
    return 1.0 / beta + idealGasEnergyAt(beta).value_or(0.0) + isolatedChargeEnergyOfAdsorbate -
           covariance / varianceOfMolecules;
  };

  // ('logActivity' is ln(beta f) - L, with the L of the replica or of the target the state point belongs to)
  auto reweight = [&](const std::vector<double>& logDensityOfStates, double beta,
                      double logActivity) -> std::pair<double, double>
  {
    double largest = logZero;
    std::vector<double> logWeights(numberOfBins, logZero);
    for (std::size_t binId = 0; binId < numberOfBins; ++binId)
    {
      if (logDensityOfStates[binId] <= logZeroThreshold) continue;
      logWeights[binId] = logDensityOfStates[binId] - (isothermal ? 0.0 : beta * binMeanEnergy[binId]) +
                          static_cast<double>(binMoleculeCount[binId]) * logActivity;
      largest = std::max(largest, logWeights[binId]);
    }
    if (largest <= logZeroThreshold)
    {
      return {0.0, 0.0};
    }
    double partitionSum = 0.0;
    for (std::size_t binId = 0; binId < numberOfBins; ++binId)
    {
      if (logWeights[binId] <= logZeroThreshold) continue;
      partitionSum += std::exp(logWeights[binId] - largest);
    }
    const double logPartition = largest + std::log(partitionSum);

    double averageMolecules = 0.0;
    double inverseEffectiveSamples = 0.0;
    for (std::size_t binId = 0; binId < numberOfBins; ++binId)
    {
      if (logWeights[binId] <= logZeroThreshold) continue;
      const double weight = std::exp(logWeights[binId] - logPartition);
      averageMolecules += weight * static_cast<double>(binMoleculeCount[binId]);
      inverseEffectiveSamples += weight * weight / binTotalCount[binId];
    }
    return {averageMolecules, 1.0 / std::max(inverseEffectiveSamples, 1e-300)};
  };

  // full-data solve
  std::vector<double> logStateCounts(numberOfReplicas);
  std::vector<double> logBinCounts(numberOfBins);
  for (std::size_t stateId = 0; stateId < numberOfReplicas; ++stateId)
  {
    const double count = std::accumulate(stateBlockCounts[stateId].begin(), stateBlockCounts[stateId].end(), 0.0);
    logStateCounts[stateId] = count > 0.0 ? std::log(count) : logZero;
  }
  for (std::size_t binId = 0; binId < numberOfBins; ++binId)
  {
    logBinCounts[binId] = std::log(binTotalCount[binId]);
  }

  // Trapezoidal integration of d g = <U> d beta - <N> d log(activity)
  // keeps the initial mixture away from numerical saturation on long ladders.
  std::vector<double> freeEnergies(numberOfReplicas, 0.0);
  std::optional<std::size_t> previous;
  std::vector<std::optional<std::size_t>> previousAtPressure(numberOfPressures);
  std::vector<double> meanN(numberOfReplicas), meanU(numberOfReplicas);
  for (std::size_t i = 0; i < numberOfReplicas; ++i)
  {
    const auto pressure = i % numberOfPressures;
    if (pressure == 0uz) previous.reset();
    if (logStateCounts[i] <= logZeroThreshold) continue;
    // Start each temperature row at the same pressure in the preceding sampled
    // row, then integrate along pressure. Empty states cannot seed a neighbour.
    if (!previous) previous = previousAtPressure[pressure];
    for (const auto& sample : reweightingSamples[i])
    {
      meanN[i] += sample.weight * sample.numberOfMolecules;
      meanU[i] += sample.weight * sample.energy;
    }
    meanN[i] /= std::exp(logStateCounts[i]);
    meanU[i] /= std::exp(logStateCounts[i]);
    if (previous)
    {
      const auto j = *previous;
      const auto activity = [&](std::size_t k) { return stateLogBetaFugacity[k] - stateLogNormalization[k]; };
      freeEnergies[i] = freeEnergies[j] + 0.5 * (meanU[i] + meanU[j]) * (stateBeta[i] - stateBeta[j]) -
                        0.5 * (meanN[i] + meanN[j]) * (activity(i) - activity(j));
    }
    previous = i;
    previousAtPressure[pressure] = i;
  }
  std::vector<double> logDensityOfStates;
  const WhamConvergence convergence =
      solveWham(logStateCounts, logBinCounts, freeEnergies, logDensityOfStates, whamMaximumIterations,
                std::vector<bool>(numberOfBlocks, true));
  const std::size_t iterations = convergence.iterations;
  const double residual = convergence.residual;
  whamIterations = iterations;
  whamResidual = residual;
  whamConverged = residual <= whamTolerance && convergence.connected;

  if (!checkCycle)
  {
    outputJson["output"]["reweighting"]["newtonSteps"] = newtonSteps;
    outputJson["output"]["reweighting"]["isothermalReduction"] = isothermal;
    std::print(stream, "    pooled samples:          {:.0f}\n", totalNumberOfSamples);
    if (hasAnyFractionalMolecule(systems.front()))
    {
      std::print(stream, "    configurations sampled:  {:.0f} (inner steps at λ = 0; {} steps count as one sample)\n",
                 totalNumberOfSamples * static_cast<double>(numberOfStepsPerCycle), numberOfStepsPerCycle);
    }
    if (isothermal)
      std::print(stream, "    occupied N bins:        {} (isothermal reduction)\n", numberOfBins);
    else
      std::print(stream, "    occupied (N, U) bins:    {} ({} energy bins, deltaU = {:.6e} [K])\n", numberOfBins,
                 numberOfEnergyBins, Units::EnergyToKelvin * deltaEnergy);
    std::print(stream, "    WHAM iterations:         {} (residual {:.3e}, tolerance {:.3e}, max {})\n\n", iterations,
               residual, whamTolerance, whamMaximumIterations);
    // A state point without a sample takes no part in the solution and is skipped by the overlap test: with a
    // fractional molecule that is never decoupled at the higher pressures, the whole ladder was reweighted from the
    // replicas that were left (from a single one the solve 'converges' in one iteration) without a word.
    {
      std::string unsampled;
      for (std::size_t stateId = 0; stateId < numberOfReplicas; ++stateId)
      {
        if (logStateCounts[stateId] > logZeroThreshold) continue;
        unsampled += std::format("{}{}", unsampled.empty() ? "" : ", ", stateId);
      }
      if (!unsampled.empty())
      {
        std::print(stream, "    WARNING: no (N, U) sample was collected at state point(s) {}; the results there are\n",
                   unsampled);
        std::print(stream, "             extrapolated from the other state points (see the effective sample sizes).\n\n");
      }
    }
    if (!convergence.connected)
    {
      std::print(stream, "    WARNING: the sampled state points fall into groups with disconnected histograms.\n");
      std::print(stream, "             the free-energy offsets between the groups, and every reweighted result that spans\n");
      std::print(stream, "             them, are not measured. Densify the ladders across the gap.\n\n");
    }
    else if (!whamConverged)
    {
      std::print(stream, "    WARNING: the WHAM equations did not converge; the reweighted results are unreliable.\n");
      std::print(stream, "             Weak overlap between neighboring state points is the usual cause; use denser\n");
      std::print(stream, "             temperature/pressure ladders or longer production runs.\n\n");
    }
  }

  // solves for the error bars, warm-started from the full solution, from the samples of the given blocks only;
  // nothing is returned when these blocks hold no samples at all
  auto solveBlocks = [&](const std::vector<bool>& blocks,
                         std::vector<double>& partialLogDensityOfStates) -> std::optional<WhamConvergence>
  {
    auto logCount = [&](const std::vector<double>& counts)
    {
      double count = 0.0;
      for (std::size_t block = 0; block < numberOfBlocks; ++block)
      {
        if (blocks[block]) count += counts[block];
      }
      return count > 0.0 ? std::log(count) : logZero;
    };
    std::vector<double> partialLogStateCounts(numberOfReplicas);
    std::vector<double> partialLogBinCounts(numberOfBins);
    std::ranges::transform(stateBlockCounts, partialLogStateCounts.begin(), logCount);
    std::ranges::transform(binBlockCounts, partialLogBinCounts.begin(), logCount);
    if (std::ranges::all_of(partialLogStateCounts, [&](double count) { return count <= logZeroThreshold; }))
    {
      return std::nullopt;
    }
    std::vector<double> partialFreeEnergies = freeEnergies;
    return solveWham(partialLogStateCounts, partialLogBinCounts, partialFreeEnergies, partialLogDensityOfStates,
                     whamMaximumIterations, blocks);
  };

  // The error bars are jackknife estimates, from the solutions with one block left out. With most of the samples in
  // every solve, state points that overlap in the whole run but not within each block are still connected. A block
  // without samples is not left out: without it the result is the full one, which says nothing about the spread.
  std::vector<std::vector<double>> jackknifeLogDensityOfStates(numberOfBlocks);
  std::vector<bool> jackknifeIsValid(numberOfBlocks, false);
  std::size_t numberOfFilledBlocks = 0uz;
  whamUnconvergedBlocks = 0uz;
  whamUnconvergedBlockDetails.clear();
  whamDisconnectedBlocks = 0uz;
  for (std::size_t block = 0; block < numberOfBlocks; ++block)
  {
    std::vector<double> blockLogStateCounts(numberOfReplicas);
    std::ranges::transform(stateBlockCounts, blockLogStateCounts.begin(), [&](const std::vector<double>& counts)
                           { return counts[block] > 0.0 ? std::log(counts[block]) : logZero; });
    if (std::ranges::all_of(blockLogStateCounts, [&](double count) { return count <= logZeroThreshold; })) continue;
    ++numberOfFilledBlocks;

    // whether the block is long enough to connect the state points by itself; nothing is computed from it alone
    std::vector<bool> blocks(numberOfBlocks, false);
    blocks[block] = true;
    if (!statesAreConnected(blockLogStateCounts, logDensityOfStates, blocks, block)) ++whamDisconnectedBlocks;

    blocks.flip();
    const std::optional<WhamConvergence> others = solveBlocks(blocks, jackknifeLogDensityOfStates[block]);
    jackknifeIsValid[block] = others.has_value() && others->residual <= whamTolerance && others->connected;
    if (!jackknifeIsValid[block])
    {
      ++whamUnconvergedBlocks;
      whamUnconvergedBlockDetails.push_back(
          UnconvergedBlock{.index = block,
                           .residual = others.has_value() ? others->residual : 0.0,
                           .iterations = others.has_value() ? others->iterations : 0uz});
    }
  }
  if (!checkCycle)
  {
    std::print(stream, "    error bars:              jackknife, {} of {} solves with one block left out converged\n\n",
               numberOfFilledBlocks - whamUnconvergedBlocks, numberOfFilledBlocks);
    if (whamUnconvergedBlocks > 0uz)
    {
      std::print(stream, "    WARNING: {} of {} WHAM solves with one block left out did not converge, or their state points no\n",
                 whamUnconvergedBlocks, numberOfFilledBlocks);
      std::print(stream, "             longer overlap; error bars may be underestimated{}.\n",
                 numberOfFilledBlocks - whamUnconvergedBlocks < 3uz ? ", and are zero where none could be made" : "");
      for (const UnconvergedBlock& item : whamUnconvergedBlockDetails)
      {
        std::print(stream, "             without production block {}: residual {:.3e} ({} iterations)\n", item.index,
                   item.residual, item.iterations);
      }
      std::print(stream, "\n");
    }
    if (whamDisconnectedBlocks > 0uz)
    {
      std::print(stream, "    NOTE: in {} of {} production blocks the state points do not all overlap: the run is short. The\n",
                 whamDisconnectedBlocks, numberOfFilledBlocks);
      std::print(stream, "          results and the error bars do not use single blocks.\n\n");
    }
  }

  // mean and confidence-interval error of the reweighted molecule count at (beta, ln(beta f) - L);
  // the error is the jackknife estimate from the solutions with one block left out
  auto reweightWithError = [&](double beta, double logActivity) -> std::tuple<double, double, double>
  {
    const auto [mean, effectiveSamples] = reweight(logDensityOfStates, beta, logActivity);
    std::vector<double> leaveOneOutValues;
    leaveOneOutValues.reserve(numberOfBlocks);
    for (std::size_t block = 0; block < numberOfBlocks; ++block)
    {
      if (!jackknifeIsValid[block]) continue;
      leaveOneOutValues.push_back(reweight(jackknifeLogDensityOfStates[block], beta, logActivity).first);
    }
    const double error = jackknifeErrorEstimate(leaveOneOutValues, mean, numberOfFilledBlocks);
    return {mean, error, effectiveSamples};
  };

  // unit conversions shared by all replicas (identical framework)
  const System& front = systems.front();
  const std::size_t adsorbateId = front.tmmcComponent();
  const Component& frontComponent = front.components[adsorbateId];
  double toMoleculesPerUnitCell = 1.0;
  double toMolePerKg = 0.0;
  double toMgPerG = 0.0;
  if (front.framework.has_value())
  {
    const int3 numberOfUnitCells = front.framework->numberOfUnitCells;
    toMoleculesPerUnitCell =
        1.0 / static_cast<double>(numberOfUnitCells.x * numberOfUnitCells.y * numberOfUnitCells.z);
    // (a framework without mass has no loading per kg, see System::frameworkMass)
    if (const std::optional<double> frameworkMass = front.frameworkMass(); frameworkMass.has_value())
    {
      toMolePerKg = 1000.0 / frameworkMass.value();
      toMgPerG = 1000.0 * frontComponent.totalMass / frameworkMass.value();
    }
  }

  // reweighted isotherms: one file per requested temperature, evaluated on a fine log-spaced
  // pressure grid (fugacity coefficients from the Peng-Robinson equation of state at every point)
  // the fluid the walkers ran with: every component at its mole fraction, so that the reweighted fugacity of the
  // adsorbate, y phi(P) P, reproduces the walkers' own y phi P at their pressure
  // (the pair swaps are refused by this driver, so that no component is the partner ion of another, whose fraction
  // the mixture would count twice: see EquationOfState::computeComponentFluidProperties)
  std::vector<EquationOfState::FluidInput> fluidInputs;
  for (const Component& component : front.components)
  {
    fluidInputs.push_back({component.criticalTemperature, component.criticalPressure, component.acentricFactor,
                           component.molFraction, component.swappable});
  }
  // A component without critical constants has no Peng-Robinson: its walkers ran with the fugacity
  // coefficient it was given (or the ideal gas's one), and the reweighting uses that same coefficient at
  // every pressure, so that the two sides of it are one fluid.
  const bool recomputesFugacityCoefficient =
      !frontComponent.fugacityCoefficientGiven &&
      EquationOfState::hasCriticalConstants(frontComponent.criticalTemperature, frontComponent.criticalPressure);
  const double keptFugacityCoefficient = frontComponent.fugacityCoefficient.value_or(1.0);
  const double logPressureMinimum = std::log(reweightingPressureRange.first);
  const double logPressureMaximum = std::log(reweightingPressureRange.second);
  const std::size_t numberOfTargetPressures =
      reweightingPressureRange.second > reweightingPressureRange.first ? reweightingNumberOfPressures : 1uz;

  auto targetState = [&](double targetTemperature, std::size_t pressureIndex)
  {
    const double targetBeta = 1.0 / (Units::KB * targetTemperature);
    const double targetPressure =
        numberOfTargetPressures == 1uz
            ? reweightingPressureRange.first
            : std::exp(logPressureMinimum + static_cast<double>(pressureIndex) *
                                                (logPressureMaximum - logPressureMinimum) /
                                                static_cast<double>(numberOfTargetPressures - 1uz));

    const std::vector<EquationOfState::FluidResult> fluidResults = EquationOfState::computeFluidProperties(
        targetTemperature, targetPressure, fluidInputs, EquationOfState::Type::PengRobinson,
        EquationOfState::MixingRules::VanDerWaals, wham.vaporRoot);
    const double fugacityCoefficient = recomputesFugacityCoefficient
                                           ? fluidResults[adsorbateId].fugacityCoefficient.value_or(1.0)
                                           : keptFugacityCoefficient;
    const double fugacityPa = frontComponent.molFraction * fugacityCoefficient * targetPressure;
    const double logBetaFugacity = std::log(targetBeta * fugacityPa / Units::PressureConversionFactor);

    return std::tuple{targetPressure, fugacityPa, logBetaFugacity};
  };

  if (checkCycle)
  {
    // All replicas must contribute to every block. Connectivity is required
    // for the pooled and leave-one-out estimates, not each isolated block.
    bool valid = whamConverged && whamUnconvergedBlocks == 0uz && numberOfFilledBlocks == numberOfBlocks;
    for (const auto& counts : stateBlockCounts)
      if (std::ranges::any_of(counts, [](double count) { return count <= 0.0; })) valid = false;
    double maxError = 0.0;
    nlohmann::json check = nlohmann::json::object();
    for (const double temperature : reweightingTemperatures)
    {
      if (!valid) break;
      const double beta = 1.0 / (Units::KB * temperature);
      std::vector<SimulatedIsothermPoint> points;
      std::vector<double> activities;
      for (std::size_t i = 0; i < numberOfTargetPressures; ++i)
      {
        const auto [pressure, fugacity, logBetaFugacity] = targetState(temperature, i);
        const double logActivity = logBetaFugacity - targetLogNormalizationAt(beta);
        const auto [mean, error, ess] = reweightWithError(beta, logActivity);
        if (!isFiniteValue(mean) || !isFiniteValue(error) || error < 0.0 || !isFiniteValue(ess) || ess < 1.0)
        {
          valid = false;
          break;
        }
        maxError = std::max(maxError, mean > 0.0 ? error / mean : 1.0);
        points.push_back({pressure, mean * toMoleculesPerUnitCell});
        activities.push_back(logActivity);
      }
      if (points.empty() || !(points.back().moleculesPerCell > 0.0)) valid = false;
      if (!valid || !wham.targetRelativeBETAreaError || !front.framework || temperature != temperatures.front())
        continue;
      const double mass = front.frameworkMass().value_or(front.framework->unitCellMass / toMoleculesPerUnitCell) *
                          toMoleculesPerUnitCell;
      const double volume = front.simulationBox.volume * toMoleculesPerUnitCell;
      const auto probe = requireBETProbeProperties(frontComponent);
      const auto bet = fitNitrogenBET(points, mass, volume, probe);
      std::vector<std::vector<SimulatedIsothermPoint>> leaveOneOutIsotherms;
      for (const auto& density : jackknifeLogDensityOfStates)
      {
        auto& isotherm = leaveOneOutIsotherms.emplace_back(points);
        for (std::size_t i = 0; i < isotherm.size(); ++i)
          isotherm[i].moleculesPerCell = reweight(density, beta, activities[i]).first * toMoleculesPerUnitCell;
      }
      recordBETWindow(check, bet);
      check["noBETWindowWithinError"] = noBETWindowWithinError(bet, points, leaveOneOutIsotherms, mass, volume, probe);
      if (!bet.monolayerPressureConsistent || !isFiniteValue(bet.gravimetricArea) ||
          !(bet.gravimetricArea > 0.0 && bet.windowHigh > bet.windowLow))
        continue;
      std::vector<double> areas;
      for (const auto& isotherm : leaveOneOutIsotherms)
      {
        const auto fit = refitNitrogenBET(isotherm, mass, volume, bet, probe);
        if (fit.plateauReading || !isFiniteValue(fit.gravimetricArea) || !(fit.gravimetricArea > 0.0)) break;
        areas.push_back(fit.gravimetricArea);
      }
      if (areas.size() == numberOfBlocks)
      {
        const double error = jackknifeErrorEstimate(areas, bet.gravimetricArea, numberOfBlocks);
        const double relative = error / bet.gravimetricArea;
        if (!isFiniteValue(relative) || relative < 0.0) continue;
        check["betArea"] = bet.gravimetricArea;
        check["betAreaError"] = error;
        check["betWindow"] = {bet.windowLow, bet.windowHigh};
        check["betRelativeAreaError"] = relative;
      }
    }
    if (valid) check["maxRelativeLoadingError"] = maxError;
    else check.clear();  // A later temperature can invalidate the check after the BET fit succeeded.
    check["disconnectedBlocks"] = whamDisconnectedBlocks;
    check["disconnectedPairs"] = std::move(disconnectedPairs);
    check["cycles"] = checkCycle;
    check["complete"] = valid;
    outputJson["output"]["productionChecks"].push_back(std::move(check));
    return;
  }

  // free energies per state point, with the self-consistency check: the reweighted loading at
  // every simulated state point must agree with the directly-measured average loading
  {
    std::ofstream freeEnergyFile("wham/reweighted_free_energies.reweighted_histogram.txt", std::ios::trunc);
    std::print(freeEnergyFile, "# Reweighted histogram: WHAM free energies per simulated state point\n");
    std::print(freeEnergyFile, "# g_i = -ln Xi_i (dimensionless, gauge: the first sampled state at 0)\n");
    std::print(freeEnergyFile,
               "# the direct column is the block-averaged loading measured by the replica itself;\n");
    std::print(freeEnergyFile,
               "# the reweighted column is the WHAM estimate at the same state point (self-consistency check)\n");
    std::print(freeEnergyFile, "# column 1: replica id\n");
    std::print(freeEnergyFile, "# column 2: temperature [K]\n");
    std::print(freeEnergyFile, "# column 3: pressure [Pa]\n");
    std::print(freeEnergyFile, "# column 4: fugacity [Pa]\n");
    std::print(freeEnergyFile, "# column 5: free energy g_i [-]\n");
    std::print(freeEnergyFile, "# column 6: samples [-]\n");
    std::print(freeEnergyFile, "# column 7, 8: direct loading, error [molecules / unit cell]\n");
    std::print(freeEnergyFile, "# column 9, 10: reweighted loading, error [molecules / unit cell]\n");

    std::print(stream, "    self-consistency check (loading in molecules / unit cell)\n");
    std::print(stream, "    replica    temperature [K]    pressure [Pa]        direct              reweighted\n");
    std::print(stream, "    ---------------------------------------------------------------------------------\n");
    for (std::size_t stateId = 0; stateId < numberOfReplicas; ++stateId)
    {
      const System& system = systems[stateId];
      const Component& component = system.components[adsorbateId];
      const double fugacityPa =
          component.molFraction * component.fugacityCoefficient.value_or(1.0) * system.input_pressure;

      const auto [loadingAverage, loadingError] = system.averageLoadings.average();
      const double directLoading = toMoleculesPerUnitCell * loadingAverage.numberOfMolecules[adsorbateId];
      const double directError = toMoleculesPerUnitCell * loadingError.numberOfMolecules[adsorbateId];

      const auto [reweightedLoadingSupercell, reweightedErrorSupercell, effectiveSamples] =
          reweightWithError(stateBeta[stateId], stateLogBetaFugacity[stateId] - stateLogNormalization[stateId]);
      const double reweightedLoading = toMoleculesPerUnitCell * reweightedLoadingSupercell;
      const double reweightedError = toMoleculesPerUnitCell * reweightedErrorSupercell;
      const double samples = std::accumulate(stateBlockCounts[stateId].begin(), stateBlockCounts[stateId].end(), 0.0);

      std::print(freeEnergyFile, "{:6d}   {:10.4f}   {: .6e}   {: .6e}   {: .10e}   {:10.0f}   "
                                 "{: .6e} {: .6e}   {: .6e} {: .6e}\n",
                 stateId, system.temperature, system.input_pressure, fugacityPa, freeEnergies[stateId], samples,
                 directLoading, directError, reweightedLoading, reweightedError);

      std::print(stream, "    {:7d}    {:15.4f}    {:13.5e}    {:9.4f} ± {:7.4f}   {:9.4f} ± {:7.4f}\n", stateId,
                 system.temperature, system.input_pressure, directLoading, directError, reweightedLoading,
                 reweightedError);

      outputJson["output"]["reweighting"]["states"][stateId] = {
          {"temperature", system.temperature},   {"pressure", system.input_pressure},
          {"fugacity", fugacityPa},              {"freeEnergy", freeEnergies[stateId]},
          {"samples", samples},                  {"directLoading", directLoading},
          {"directLoadingError", directError},   {"reweightedLoading", reweightedLoading},
          {"reweightedLoadingError", reweightedError}, {"effectiveSamples", effectiveSamples}};
    }
    std::print(stream, "\n");
  }

  {
    std::ofstream dosFile("wham/density_of_states.reweighted_histogram.txt", std::ios::trunc);
    std::print(dosFile, "# Reweighted histogram: WHAM density of states Omega(N, U)\n");
    std::print(dosFile, "# column 1: N [molecules]\n");
    std::print(dosFile, "# column 2: mean energy of the bin [internal units]\n");
    std::print(dosFile, "# column 3: sample count in the bin\n");
    std::print(dosFile, "# column 4: ln Omega(N, U) (gauge: the first sampled state at g = 0)\n\n");
    if (isothermal)
    {
      for (const auto& [key, cell] : energyCells)
      {
        const auto index = binIds.at({key.first, 0u});
        const double energy = cell.energySum / cell.count;
        const double logDOS =
            logDensityOfStates[index] + std::log(cell.count / binTotalCount[index]) + front.beta * energy;
        std::print(dosFile, "{:6d}   {: .10e}   {: .6e}   {: .10e}\n", key.first, energy, cell.count, logDOS);
      }
    }
    else
      for (std::size_t binId = 0; binId < numberOfBins; ++binId)
      {
        std::print(dosFile, "{:6d}   {: .10e}   {: .6e}   {: .10e}\n", binMoleculeCount[binId], binMeanEnergy[binId],
                   binTotalCount[binId], logDensityOfStates[binId]);
      }
  }

  outputJson["output"]["reweighting"]["isostericHeatLacksIdealGasEnergy"] = isostericHeatLacksIdealGasEnergy;
  if (isostericHeatLacksIdealGasEnergy)
  {
    std::print(stream,
               "    WARNING: '{}' is flexible and has no ideal-gas energy at some or all reweighting temperatures\n"
               "             (it has one only at the temperature of a replica that was given it): the reweighted\n"
               "             isosteric heats there are kT - cov(N, U) / var(N), to which the mean intramolecular\n"
               "             energy of the ideal-gas molecule, <U_IG>, still has to be added\n\n",
               heatComponent.name);
  }

  // in reduced units there is no kJ/mol (the conversion factor is zero): the heat is written in units of epsilon
  const bool reducedUnits = Units::unitSystem == Units::System::ReducedUnits;
  const double isostericHeatConversion = reducedUnits ? 1.0 : Units::EnergyToKJPerMol;
  for (const double targetTemperature : reweightingTemperatures)
  {
    std::ofstream isotherm(std::format("wham/reweighted_isotherm_{}.reweighted_histogram.txt", targetTemperature),
                           std::ios::trunc);
    std::print(isotherm, "# Reweighted histogram: reweighted adsorption isotherm at {} [K] ({})\n", targetTemperature,
               frontComponent.name);
    std::print(isotherm, "# errors from re-solving the WHAM equations per block\n");
    std::print(isotherm,
               "# the effective sample size (last column) diagnoses the overlap: small values flag\n"
               "# extrapolation beyond the sampled (N, U) region\n");
    std::print(isotherm, "# column 1: fugacity [Pa]\n");
    std::print(isotherm, "# column 2, 3: absolute loading, error [molecules / simulation supercell]\n");
    std::print(isotherm, "# column 4, 5: absolute loading, error [molecules / unit cell]\n");
    std::print(isotherm, "# column 6, 7: absolute loading, error [mol/kg-framework]\n");
    std::print(isotherm, "# column 8, 9: absolute loading, error [mg/g-framework]\n");
    std::print(isotherm, "# column 10: pressure [Pa]\n");
    std::print(isotherm, "# column 11: effective sample size [-]\n");
    std::print(isotherm,
               "# column 12: isosteric heat [{}], kT - cov(N, U) / var(N) over the reweighted\n"
               "#            distribution; 'nan' where the loading is pinned and N does not fluctuate\n{}\n",
               reducedUnits ? "reduced energy units" : "kJ/mol",
               lacksIdealGasEnergyAt(targetTemperature)
                   ? "#            WARNING: the molecule is flexible and has no ideal-gas energy: the mean\n"
                     "#            intramolecular energy of the ideal-gas molecule, <U_IG>, still has to be added\n"
                   : "");

    const double targetBeta = 1.0 / (Units::KB * targetTemperature);
    ReweightedIsotherm stored;
    stored.temperature = targetTemperature;
    stored.points.reserve(numberOfTargetPressures);
    for (std::size_t pressureIndex = 0; pressureIndex < numberOfTargetPressures; ++pressureIndex)
    {
      const auto [targetPressure, fugacityPa, logBetaFugacity] = targetState(targetTemperature, pressureIndex);
      const double logActivity = logBetaFugacity - targetLogNormalizationAt(targetBeta);
      const auto [loading, loadingError, effectiveSamples] = reweightWithError(targetBeta, logActivity);
      const std::optional<double> isostericHeat = reweightIsostericHeat(logDensityOfStates, targetBeta, logActivity);
      const double loadingPerCell = toMoleculesPerUnitCell * loading;
      const double loadingErrorPerCell = toMoleculesPerUnitCell * loadingError;

      stored.points.push_back(ReweightedIsothermPoint{targetPressure, fugacityPa, loadingPerCell,
                                                      loadingErrorPerCell, effectiveSamples, isostericHeat});

      const std::string isostericHeatText =
          isostericHeat.has_value() ? std::format("{: .6e}", isostericHeatConversion * isostericHeat.value())
                                    : std::string(" nan");
      std::print(isotherm,
                 "{: .6e}   {: .6e} {: .6e}   {: .6e} {: .6e}   {: .6e} {: .6e}   {: .6e} {: .6e}   {: .6e}   "
                 "{: .6e}   {}\n",
                 fugacityPa, loading, loadingError, loadingPerCell, loadingErrorPerCell, toMolePerKg * loading,
                 toMolePerKg * loadingError, toMgPerG * loading, toMgPerG * loadingError, targetPressure,
                 effectiveSamples, isostericHeatText);
    }
    reweightedIsotherms.push_back(std::move(stored));
  }

  if (computeBET)
  {
    std::print(stream, "BET extraction\n");
    if (!front.framework.has_value())
    {
      std::print(stream, "    skipped: BET needs a framework (unit-cell mass and volume)\n\n");
    }
    else if (front.components.empty())
    {
      std::print(stream, "    skipped: BET needs an adsorbate component\n\n");
    }
    else
    {
      const BETProbeProperties probe = requireBETProbeProperties(frontComponent);
      const int3 numberOfUnitCells = front.framework->numberOfUnitCells;
      const double cells =
          static_cast<double>(numberOfUnitCells.x * numberOfUnitCells.y * numberOfUnitCells.z);
      const double unitCellVolume = front.simulationBox.volume / cells;
      // (the mass the loadings per kg are counted against: the framework with its cations of a fixed number, see
      // System::frameworkMass. The bare unit cell left the cations out, and the gravimetric area of a
      // cation-exchanged zeolite was too large by their share of the mass.)
      const double unitCellMass = front.frameworkMass().value_or(front.framework->unitCellMass * cells) / cells;
      outputJson["output"]["reweighting"]["bet"] = nlohmann::json::array();
      for (const ReweightedIsotherm& isotherm : reweightedIsotherms)
      {
        // 'SaturationPressure' is P0 at one temperature, the front of the sampled ladder (where the automatic
        // pressure placement put P0 as well): P / P0 means nothing at any other temperature
        if (isotherm.temperature != temperatures.front())
        {
          std::print(stream,
                     "    {} [K]: skipped; 'SaturationPressure' P0 = {:.5e} [Pa] is taken at {} [K], the first "
                     "temperature of the ladder\n\n",
                     isotherm.temperature, probe.saturationPressure, temperatures.front());
          continue;
        }
        std::vector<SimulatedIsothermPoint> points;
        points.reserve(isotherm.points.size());
        for (const ReweightedIsothermPoint& point : isotherm.points)
        {
          points.push_back(SimulatedIsothermPoint{point.pressure, point.moleculesPerCell});
        }
        BETSurfaceArea bet = fitNitrogenBET(points, unitCellMass, unitCellVolume, probe,
                                                     supportsNitrogenTPlot(frontComponent, isotherm.temperature));
        const FiniteLayerBETFit finiteLayer =
            fitNitrogenFiniteLayerBET(points, unitCellMass, unitCellVolume, probe);

        std::optional<double> areaError;
        std::optional<double> monolayerError;
        std::optional<double> cError;
        nlohmann::json blockAreas = nlohmann::json::array();
        nlohmann::json blockMonolayers = nlohmann::json::array();
        nlohmann::json blockCConstants = nlohmann::json::array();
        std::size_t betBlocksUsed = 0uz;
        std::size_t betBlocksFailed = 0uz;

        std::optional<double> finiteLayerAreaError;
        std::optional<double> finiteLayerMonolayerError;
        std::optional<double> finiteLayerCError;
        nlohmann::json finiteLayerBlockAreas = nlohmann::json::array();
        nlohmann::json finiteLayerBlockMonolayers = nlohmann::json::array();
        nlohmann::json finiteLayerBlockCConstants = nlohmann::json::array();
        std::size_t finiteLayerBlocksUsed = 0uz;
        std::size_t finiteLayerBlocksFailed = 0uz;

        // Jackknife errors: the classical BET fit (its monolayer point, or its window) and the finite-layer fit
        // (frozen n and window) repeated with one block left out. Also for an isotherm that has valid windows and
        // no monolayer point: the mean capacity over those windows is reported for it, and its error was worked
        // out only where the finite-layer fit, which has nothing to do with it, happened to succeed.
        if (bet.monolayerPressureConsistent || bet.validWindows || finiteLayer.ok)
        {
          const double targetBeta = 1.0 / (Units::KB * isotherm.temperature);
          std::vector<double> blockAreaValues;
          std::vector<double> blockMonolayerValues;
          std::vector<double> blockCValues;
          std::vector<double> finiteLayerAreaValues;
          std::vector<double> finiteLayerMonolayerValues;
          std::vector<double> finiteLayerCValues;
          blockAreaValues.reserve(numberOfBlocks);
          blockMonolayerValues.reserve(numberOfBlocks);
          blockCValues.reserve(numberOfBlocks);
          finiteLayerAreaValues.reserve(numberOfBlocks);
          finiteLayerMonolayerValues.reserve(numberOfBlocks);
          finiteLayerCValues.reserve(numberOfBlocks);
          std::vector<std::vector<SimulatedIsothermPoint>> blockIsotherms;

          for (std::size_t block = 0; block < numberOfBlocks; ++block)
          {
            if (!jackknifeIsValid[block]) continue;

            std::vector<SimulatedIsothermPoint> blockPoints;
            blockPoints.reserve(isotherm.points.size());
            for (const ReweightedIsothermPoint& point : isotherm.points)
            {
              const double logActivity =
                  std::log(targetBeta * point.fugacity / Units::PressureConversionFactor) -
                  targetLogNormalizationAt(targetBeta);
              const double loading = reweight(jackknifeLogDensityOfStates[block], targetBeta, logActivity).first;
              blockPoints.push_back(
                  SimulatedIsothermPoint{point.pressure, toMoleculesPerUnitCell * loading});
            }

            if (bet.monolayerPressureConsistent)
            {
              const BETSurfaceArea blockBet =
                  refitNitrogenBET(blockPoints, unitCellMass, unitCellVolume, bet, probe);
              if (!(blockBet.monolayerCapacity > 0.0) || !(blockBet.gravimetricArea > 0.0))
              {
                ++betBlocksFailed;
              }
              else
              {
                ++betBlocksUsed;
                blockAreaValues.push_back(blockBet.gravimetricArea);
                blockMonolayerValues.push_back(blockBet.monolayerCapacity);
                blockCValues.push_back(blockBet.cConstant);
                blockAreas.push_back(blockBet.gravimetricArea);
                blockMonolayers.push_back(blockBet.monolayerCapacity);
                blockCConstants.push_back(blockBet.cConstant);
              }
            }

            if (finiteLayer.ok)
            {
              const FiniteLayerBETFit blockFit = fitNitrogenFiniteLayerBETFixedLayers(
                  blockPoints, unitCellMass, unitCellVolume, finiteLayer.numberOfLayers, finiteLayer.windowLow,
                  finiteLayer.windowHigh, probe);
              if (!blockFit.ok || !(blockFit.gravimetricArea > 0.0))
              {
                ++finiteLayerBlocksFailed;
              }
              else
              {
                ++finiteLayerBlocksUsed;
                finiteLayerAreaValues.push_back(blockFit.gravimetricArea);
                finiteLayerMonolayerValues.push_back(blockFit.monolayerCapacity);
                finiteLayerCValues.push_back(blockFit.cConstant);
                finiteLayerBlockAreas.push_back(blockFit.gravimetricArea);
                finiteLayerBlockMonolayers.push_back(blockFit.monolayerCapacity);
                finiteLayerBlockCConstants.push_back(blockFit.cConstant);
              }
            }
            blockIsotherms.push_back(std::move(blockPoints));
          }
          if (bet.validWindows)
            bet.validWindows->meanCapacityError = validWindowsMeanError(bet, blockIsotherms, unitCellMass,
                                                                        unitCellVolume, probe, numberOfFilledBlocks);

          if (betBlocksUsed >= 3uz)
          {
            areaError = jackknifeErrorEstimate(blockAreaValues, bet.gravimetricArea, numberOfFilledBlocks);
            monolayerError = jackknifeErrorEstimate(blockMonolayerValues, bet.monolayerCapacity, numberOfFilledBlocks);
            cError = jackknifeErrorEstimate(blockCValues, bet.cConstant, numberOfFilledBlocks);
          }
          if (finiteLayerBlocksUsed >= 3uz)
          {
            finiteLayerAreaError = jackknifeErrorEstimate(finiteLayerAreaValues, finiteLayer.gravimetricArea, numberOfFilledBlocks);
            finiteLayerMonolayerError =
                jackknifeErrorEstimate(finiteLayerMonolayerValues, finiteLayer.monolayerCapacity, numberOfFilledBlocks);
            finiteLayerCError = jackknifeErrorEstimate(finiteLayerCValues, finiteLayer.cConstant, numberOfFilledBlocks);
          }
        }

        writeNitrogenBETSummary(stream, bet, probe, "    ", areaError, monolayerError, cError);
        if (betBlocksUsed > 0uz || betBlocksFailed > 0uz)
        {
          std::print(stream,
                     "    BET jackknife errors:   {} solutions with one block left out ({}); {} "
                     "refits failed{}\n",
                     betBlocksUsed, bet.monolayerPoint ? "the monolayer point of each" : "fixed Rouquerol window",
                     betBlocksFailed,
                     areaError.has_value() ? "" : " — need ≥ 3 successful solutions for a CI");
        }
        std::print(stream, "\n");
        writeNitrogenFiniteLayerBETSummary(stream, finiteLayer, probe, "    ", finiteLayerAreaError,
                                           finiteLayerMonolayerError, finiteLayerCError);
        if (finiteLayerBlocksUsed > 0uz || finiteLayerBlocksFailed > 0uz)
        {
          std::print(stream,
                     "    Finite-layer jackknife errors: {} solutions with one block left out (frozen n, window); {} "
                     "refits failed{}\n",
                     finiteLayerBlocksUsed, finiteLayerBlocksFailed,
                     finiteLayerAreaError.has_value() ? "" : " — need ≥ 3 successful solutions for a CI");
        }
        std::print(stream, "\n");
        const std::string betFile =
            std::format("wham/bet_{}.reweighted_histogram.txt", isotherm.temperature);
        std::ofstream table(betFile, std::ios::trunc);
        std::print(table, "# Reweighted histogram: BET plot at {} [K] ({})\n", isotherm.temperature,
                   frontComponent.name);
        writeNitrogenBETTable(table, bet, probe);
        nlohmann::json entry = nitrogenBETJson(bet, probe);
        entry["temperature"] = isotherm.temperature;
        entry["file"] = betFile;
        // How the fits with one block left out were made (see 'refitNitrogenBET'): the monolayer point found again
        // in each, or the line through the window of the full fit. The first flag was set for both, also where no
        // window had been held fixed.
        entry["fixedWindowJackknifeErrors"] = bet.monolayerPressureConsistent && !bet.monolayerPoint.has_value();
        entry["monolayerPointJackknifeErrors"] = bet.monolayerPressureConsistent && bet.monolayerPoint.has_value();
        entry["betBlocksUsed"] = betBlocksUsed;
        entry["betBlocksFailed"] = betBlocksFailed;
        entry["leaveOneOutGravimetricAreas"] = std::move(blockAreas);
        entry["leaveOneOutMonolayerCapacities"] = std::move(blockMonolayers);
        entry["leaveOneOutCConstants"] = std::move(blockCConstants);
        if (areaError.has_value())
        {
          entry["gravimetricAreaError"] = *areaError;
          entry["monolayerCapacityError"] = *monolayerError;
          entry["cConstantError"] = *cError;
        }
        nlohmann::json finiteLayerEntry = nitrogenFiniteLayerBETJson(finiteLayer, probe);
        finiteLayerEntry["fixedLayerJackknifeErrors"] = true;
        finiteLayerEntry["betBlocksUsed"] = finiteLayerBlocksUsed;
        finiteLayerEntry["betBlocksFailed"] = finiteLayerBlocksFailed;
        finiteLayerEntry["leaveOneOutGravimetricAreas"] = std::move(finiteLayerBlockAreas);
        finiteLayerEntry["leaveOneOutMonolayerCapacities"] = std::move(finiteLayerBlockMonolayers);
        finiteLayerEntry["leaveOneOutCConstants"] = std::move(finiteLayerBlockCConstants);
        if (finiteLayerAreaError.has_value())
        {
          finiteLayerEntry["gravimetricAreaError"] = *finiteLayerAreaError;
          finiteLayerEntry["monolayerCapacityError"] = *finiteLayerMonolayerError;
          finiteLayerEntry["cConstantError"] = *finiteLayerCError;
        }
        entry["finiteLayer"] = std::move(finiteLayerEntry);
        outputJson["output"]["reweighting"]["bet"].push_back(std::move(entry));
        std::print(stream, "    BET plot written to {}\n\n", betFile);
      }
    }
  }

  // vapor-liquid equilibrium (bulk boxes only): at every requested subcritical temperature the
  // coexistence fugacity is located by the equal-weight criterion (Wilding): the reweighted
  // molecule-number distribution P(N) is bimodal, and the fugacity is bisected until the vapor
  // peak (N < N_cut) and the liquid peak (N >= N_cut) carry equal probability weight. The cut is
  // placed at the deepest valley of ln P(N) between the two peaks.
  // (A bulk box of the counted component alone: see 'System::isBulkFluidOfComponent'. Every box without a framework
  // was taken, one with ions or a solvent of a fixed number, or in an external field, among them.)
  if (!front.framework.has_value() && !front.isBulkFluidOfComponent(front.tmmcComponent()))
  {
    std::print(stream,
               "Vapor-liquid equilibrium\n    skipped: the box holds molecules of another component or lies in an "
               "external field (no bulk fluid of '{}' alone)\n\n",
               front.components[front.tmmcComponent()].name);
  }
  if (front.isBulkFluidOfComponent(front.tmmcComponent()))
  {
    const double volume = front.simulationBox.volume;
    const std::uint32_t maximumMoleculeCount = *std::ranges::max_element(binMoleculeCount);

    std::vector<std::vector<std::size_t>> binsByMoleculeCount(maximumMoleculeCount + 1uz);
    for (std::size_t binId = 0; binId < numberOfBins; ++binId)
    {
      binsByMoleculeCount[binMoleculeCount[binId]].push_back(binId);
    }

    // ln P(N) (unnormalized) at (beta, ln(beta f)): the energy dimension is summed out
    auto moleculeDistribution = [&](const std::vector<double>& logDOS, double beta,
                                    double logBetaFugacity) -> std::vector<double>
    {
      const double logActivity = logBetaFugacity - targetLogNormalizationAt(beta);
      std::vector<double> logProbability(maximumMoleculeCount + 1uz, logZero);
      for (std::size_t n = 0; n <= maximumMoleculeCount; ++n)
      {
        double largest = logZero;
        for (const std::size_t binId : binsByMoleculeCount[n])
        {
          if (logDOS[binId] <= logZeroThreshold) continue;
          largest = std::max(largest, logDOS[binId] - (isothermal ? 0.0 : beta * binMeanEnergy[binId]) +
                                          static_cast<double>(n) * logActivity);
        }
        if (largest <= logZeroThreshold) continue;
        double sum = 0.0;
        for (const std::size_t binId : binsByMoleculeCount[n])
        {
          if (logDOS[binId] <= logZeroThreshold) continue;
          sum += std::exp(logDOS[binId] - (isothermal ? 0.0 : beta * binMeanEnergy[binId]) +
                          static_cast<double>(n) * logActivity - largest);
        }
        logProbability[n] = largest + std::log(sum);
      }
      return logProbability;
    };

    // The phase cut at the deepest valley of ln P(N), or nothing when the distribution is one phase; see
    // findMacrostatePhaseSplit for what an unsampled N counts as.
    constexpr double bimodalDepthThreshold = 0.2;
    auto findPhaseSplit = [&](const std::vector<double>& logProbability)
    { return findMacrostatePhaseSplit(logProbability, logZeroThreshold, bimodalDepthThreshold); };

    auto logSumExpRange = [&](const std::vector<double>& logProbability, std::size_t begin,
                              std::size_t end) -> double
    {
      double largest = logZero;
      for (std::size_t n = begin; n < end; ++n)
      {
        if (logProbability[n] > logZeroThreshold) largest = std::max(largest, logProbability[n]);
      }
      if (largest <= logZeroThreshold) return logZero;
      double sum = 0.0;
      for (std::size_t n = begin; n < end; ++n)
      {
        if (logProbability[n] > logZeroThreshold) sum += std::exp(logProbability[n] - largest);
      }
      return largest + std::log(sum);
    };

    struct CoexistencePoint
    {
      double logBetaFugacity;
      double fugacityPa;
      std::optional<double> saturationPressurePa;  // nothing: the sampled N do not reach a state of known pressure
      bool saturationPressureFromEmptyBox;  // exact normalization (false: ideal-gas reference)
      double vaporDensity;                  // [kg/m^3]
      double liquidDensity;                 // [kg/m^3]
      double vaporMolecules;
      double liquidMolecules;
      double valleyDepth;
      std::size_t cut;
      std::vector<double> logProbability;
    };

    // Scans the pressure range for a bracket where the liquid-vapor weight difference changes
    // sign (both endpoints bimodal), then bisects the fugacity to the equal-weight point.
    auto solveCoexistence = [&](const std::vector<double>& logDOS,
                                double temperature) -> std::optional<CoexistencePoint>
    {
      const double beta = 1.0 / (Units::KB * temperature);

      auto scanPoint = [&](double logBetaFugacity) -> MacrostateScanPoint
      {
        const std::vector<double> logProbability = moleculeDistribution(logDOS, beta, logBetaFugacity);
        const double logTotal = logSumExpRange(logProbability, 0uz, logProbability.size());
        double meanMolecules = 0.0;
        for (std::size_t n = 0; n < logProbability.size(); ++n)
        {
          if (logProbability[n] <= logZeroThreshold) continue;
          meanMolecules += static_cast<double>(n) * std::exp(logProbability[n] - logTotal);
        }
        const std::optional<std::pair<std::size_t, double>> split = findPhaseSplit(logProbability);
        if (!split.has_value()) return {std::nullopt, meanMolecules};
        const double logVaporWeight = logSumExpRange(logProbability, 0uz, split->first);
        const double logLiquidWeight = logSumExpRange(logProbability, split->first, logProbability.size());
        return {logLiquidWeight - logVaporWeight, meanMolecules};
      };

      auto logBetaFugacityOfPressure = [&](double pressure) -> double
      {
        const std::vector<EquationOfState::FluidResult> fluidResults = EquationOfState::computeFluidProperties(
            temperature, pressure, fluidInputs, EquationOfState::Type::PengRobinson,
            EquationOfState::MixingRules::VanDerWaals, wham.vaporRoot);
        const double fugacityPa = frontComponent.molFraction *
                                  (recomputesFugacityCoefficient
                                       ? fluidResults[adsorbateId].fugacityCoefficient.value_or(1.0)
                                       : keptFugacityCoefficient) *
                                  pressure;
        return std::log(beta * fugacityPa / Units::PressureConversionFactor);
      };

      // The search runs over ln(beta f), the variable the density of states is reweighted in. It ran over the
      // pressure, with the fugacity of each from the stable Peng-Robinson root: past the saturation pressure of
      // that equation of state the root is the liquid's, whose fugacity hardly rises with the pressure, so the
      // scan stalled at the Peng-Robinson saturation fugacity and a model that coexists above it was never
      // bracketed, at any pressure range. It runs from the fugacity of the dilute end to the larger of the
      // ideal-gas and the Peng-Robinson fugacity of the upper end.
      constexpr std::size_t numberOfScanPoints = 200uz;
      const double scanLower = logBetaFugacityOfPressure(std::exp(logPressureMinimum));
      const double scanUpper =
          std::max(logBetaFugacityOfPressure(std::exp(logPressureMaximum)),
                   std::log(beta * frontComponent.molFraction * std::exp(logPressureMaximum) /
                            Units::PressureConversionFactor));
      const std::optional<double> located = locateEqualWeightPoint(scanLower, scanUpper, numberOfScanPoints, scanPoint);
      if (!located.has_value()) return std::nullopt;

      const double logBetaFugacity = located.value();
      const std::vector<double> logProbability = moleculeDistribution(logDOS, beta, logBetaFugacity);
      const std::optional<std::pair<std::size_t, double>> split = findPhaseSplit(logProbability);
      if (!split.has_value()) return std::nullopt;
      const std::size_t cut = split->first;

      const double logVaporWeight = logSumExpRange(logProbability, 0uz, cut);
      const double logLiquidWeight = logSumExpRange(logProbability, cut, logProbability.size());
      double vaporMolecules = 0.0;
      double liquidMolecules = 0.0;
      for (std::size_t n = 0; n < logProbability.size(); ++n)
      {
        if (logProbability[n] <= logZeroThreshold) continue;
        if (n < cut)
        {
          vaporMolecules += static_cast<double>(n) * std::exp(logProbability[n] - logVaporWeight);
        }
        else
        {
          liquidMolecules += static_cast<double>(n) * std::exp(logProbability[n] - logLiquidWeight);
        }
      }

      // Saturation pressure from beta p V = ln Xi. The absolute normalization of Xi is fixed by
      // the empty-box state (N = 0, U = 0, weight exactly one) when it was sampled; otherwise it
      // is fixed approximately at the dilute end of the scanned pressure range, where the vapor
      // is nearly ideal and beta p V ~ beta f V.
      std::optional<double> saturationPressurePa;
      // The pressure of the coexisting phases is that of either pure phase: beta p V = ln Xi_vap, the grand
      // partition function restricted to the vapor basin (Errington, J. Chem. Phys. 118, 9915 (2003)). The sum over
      // all N is Xi_vap + Xi_liq = 2 Xi_vap at the equal-weight point and would add k_B T ln 2 / V to p_sat.
      const double logPartitionAtCoexistence = logVaporWeight;
      const bool saturationPressureFromEmptyBox = logProbability[0] > logZeroThreshold;
      if (saturationPressureFromEmptyBox)
      {
        saturationPressurePa =
            ((logPartitionAtCoexistence - logProbability[0]) / (beta * volume)) * Units::PressureConversionFactor;
      }
      else
      {
        // The reference stands in for the full grand partition function only where the states below the
        // lowest sampled N carry no weight. With <N> = beta f V of the reference below that N the sum over the
        // sampled states is its truncated tail, ln Xi ~ N_min ln(beta f V) - ln N_min! in place of beta f V,
        // and the saturation pressure rose without bound as the dilute end of the range was lowered (megapascals
        // for five molecules at 100 Pa). The same holds for the vapor peak at coexistence. Where either
        // distribution still has more than a thousandth of its weight on the lowest sampled N there is no
        // state of known pressure in reach, and no saturation pressure is given.
        const std::size_t lowestSampled = static_cast<std::size_t>(
            std::ranges::find_if(logProbability, [&](double value) { return value > logZeroThreshold; }) -
            logProbability.begin());
        constexpr double logTruncatedShare = -6.907755278982137;  // ln 1e-3
        const double referenceLogBetaFugacity = logBetaFugacityOfPressure(std::exp(logPressureMinimum));
        const std::vector<double> referenceLogProbability =
            moleculeDistribution(logDOS, beta, referenceLogBetaFugacity);
        const double logPartitionAtReference =
            logSumExpRange(referenceLogProbability, 0uz, referenceLogProbability.size());
        const bool truncated =
            lowestSampled >= logProbability.size() ||
            referenceLogProbability[lowestSampled] - logPartitionAtReference > logTruncatedShare ||
            logProbability[lowestSampled] - logPartitionAtCoexistence > logTruncatedShare;
        if (!truncated)
        {
          const double referenceBetaPressureVolume = std::exp(referenceLogBetaFugacity) * volume;
          saturationPressurePa =
              ((logPartitionAtCoexistence - logPartitionAtReference + referenceBetaPressureVolume) /
               (beta * volume)) *
              Units::PressureConversionFactor;
        }
      }

      const double toKgPerCubicMeter = frontComponent.totalMass * Units::DensityConversionFactor / volume;
      return CoexistencePoint{
          .logBetaFugacity = logBetaFugacity,
          .fugacityPa = (std::exp(logBetaFugacity) / beta) * Units::PressureConversionFactor,
          .saturationPressurePa = saturationPressurePa,
          .saturationPressureFromEmptyBox = saturationPressureFromEmptyBox,
          .vaporDensity = vaporMolecules * toKgPerCubicMeter,
          .liquidDensity = liquidMolecules * toKgPerCubicMeter,
          .vaporMolecules = vaporMolecules,
          .liquidMolecules = liquidMolecules,
          .valleyDepth = split->second,
          .cut = cut,
          .logProbability = logProbability};
    };

    std::ofstream coexistence("output/vle_coexistence.reweighted_histogram.txt", std::ios::trunc);
    std::print(coexistence, "# Reweighted histogram: vapor-liquid coexistence of {} (equal-weight criterion)\n",
               frontComponent.name);
    std::print(coexistence, "# box volume {:.4f} [A^3]; errors from re-solving the WHAM equations per block\n",
               volume);
    std::print(coexistence,
               "# the saturation pressure follows from beta p V = ln Xi, normalized by the empty-box\n"
               "# state when sampled (column 13 = 0), otherwise approximately by an ideal-gas reference\n"
               "# at the dilute end of the scanned pressure range (column 13 = 1); 'nan' where the sampled\n"
               "# molecule counts reach neither (column 13 = 2)\n");
    std::print(coexistence, "# column 1: temperature [K]\n");
    std::print(coexistence, "# column 2, 3: coexistence fugacity, error [Pa]\n");
    std::print(coexistence, "# column 4, 5: saturation pressure, error [Pa]\n");
    std::print(coexistence, "# column 6, 7: vapor density, error [kg/m^3]\n");
    std::print(coexistence, "# column 8, 9: liquid density, error [kg/m^3]\n");
    std::print(coexistence, "# column 10, 11: vapor, liquid peak [molecules]\n");
    std::print(coexistence, "# column 12: ln P(N) valley depth [-] (vanishes towards the critical point)\n");
    std::print(coexistence,
               "# column 13: saturation-pressure normalization (0 exact, 1 ideal-gas reference, 2 none)\n");
    std::print(coexistence,
               "# an error is 'nan' without three solutions with one block left out (for the saturation pressure,\n"
               "# three with the normalization of column 13)\n\n");

    bool anyUnavailableSaturationPressure = false;

    std::print(stream, "    vapor-liquid coexistence (equal-weight criterion)\n");
    std::print(stream, "    temperature [K]    fugacity [Pa]        P_sat [Pa]           "
                       "rho_vap [kg/m^3]     rho_liq [kg/m^3]\n");
    std::print(stream, "    -----------------------------------------------------------------"
                       "----------------------------------\n");

    for (const double targetTemperature : reweightingTemperatures)
    {
      const std::optional<CoexistencePoint> point = solveCoexistence(logDensityOfStates, targetTemperature);
      if (!point.has_value())
      {
        std::print(coexistence,
                   "# {} [K]: no coexistence found (supercritical, pressure range does not bracket the\n"
                   "#   transition, or the (N, U) sampling does not connect the two phases)\n",
                   targetTemperature);
        std::print(stream, "    {:15.4f}    no coexistence found in the scanned pressure range\n",
                   targetTemperature);
        continue;
      }

      // coexistence solves with one block left out, for the (jackknife) error bars
      std::vector<double> blockFugacities, blockPressures, blockVaporDensities, blockLiquidDensities;
      for (std::size_t block = 0; block < numberOfBlocks; ++block)
      {
        if (!jackknifeIsValid[block]) continue;
        const std::optional<CoexistencePoint> blockPoint =
            solveCoexistence(jackknifeLogDensityOfStates[block], targetTemperature);
        if (!blockPoint.has_value()) continue;
        blockFugacities.push_back(blockPoint->fugacityPa);
        blockVaporDensities.push_back(blockPoint->vaporDensity);
        blockLiquidDensities.push_back(blockPoint->liquidDensity);
        // (a saturation pressure that is normalized as that of the full estimate: one from the empty box and
        // one from the ideal-gas reference are two estimators, and their difference is no scatter of either)
        if (blockPoint->saturationPressurePa.has_value() &&
            blockPoint->saturationPressureFromEmptyBox == point->saturationPressureFromEmptyBox)
        {
          blockPressures.push_back(blockPoint->saturationPressurePa.value());
        }
      }
      // An error takes three solutions with a block left out. With fewer the jackknife returns zero, which was
      // printed as the error of an exact point: it is 'nan' in the text and null in the JSON. (The text is
      // written out: a not-a-number is not formatted reliably under -ffast-math.)
      const bool hasErrors = blockFugacities.size() >= 3uz;
      const double fugacityError = jackknifeErrorEstimate(blockFugacities, point->fugacityPa, numberOfFilledBlocks);
      const bool hasSaturationPressure = point->saturationPressurePa.has_value();
      const bool hasPressureError = hasSaturationPressure && blockPressures.size() >= 3uz;
      const double pressureError =
          hasSaturationPressure ? jackknifeErrorEstimate(blockPressures, point->saturationPressurePa.value(), numberOfFilledBlocks) : 0.0;
      const auto errorText = [](bool available, double value)
      { return available ? std::format("{: .6e}", value) : std::string(" nan"); };
      const std::string saturationPressureText =
          hasSaturationPressure ? std::format("{: .6e} {}", point->saturationPressurePa.value(),
                                              errorText(hasPressureError, pressureError))
                                : std::string(" nan nan");
      anyUnavailableSaturationPressure = anyUnavailableSaturationPressure || !hasSaturationPressure;
      const double vaporDensityError = jackknifeErrorEstimate(blockVaporDensities, point->vaporDensity, numberOfFilledBlocks);
      const double liquidDensityError = jackknifeErrorEstimate(blockLiquidDensities, point->liquidDensity, numberOfFilledBlocks);

      std::print(coexistence,
                 "{:10.4f}   {: .6e} {}   {}   {: .6e} {}   {: .6e} {}   "
                 "{: .6e} {: .6e}   {: .6e}   {}\n",
                 targetTemperature, point->fugacityPa, errorText(hasErrors, fugacityError), saturationPressureText,
                 point->vaporDensity, errorText(hasErrors, vaporDensityError), point->liquidDensity,
                 errorText(hasErrors, liquidDensityError),
                 point->vaporMolecules, point->liquidMolecules, point->valleyDepth,
                 point->saturationPressureFromEmptyBox ? 0 : (hasSaturationPressure ? 1 : 2));

      std::print(stream, "    {:15.4f}    {: .6e} ± {}   {}{}  {:9.4f} ± {}   "
                         "{:9.4f} ± {}\n",
                 targetTemperature, point->fugacityPa,
                 hasErrors ? std::format("{:.2e}", fugacityError) : std::format("{:>8}", "nan"),
                 hasSaturationPressure
                     ? std::format("{: .6e} ± {}", point->saturationPressurePa.value(),
                                   hasPressureError ? std::format("{:.2e}", pressureError) : std::format("{:>8}", "nan"))
                     : std::format("{:>24}", "not available"),
                 point->saturationPressureFromEmptyBox ? ' ' : (hasSaturationPressure ? '*' : '#'),
                 point->vaporDensity, hasErrors ? std::format("{:7.4f}", vaporDensityError) : std::format("{:>7}", "nan"),
                 point->liquidDensity,
                 hasErrors ? std::format("{:7.4f}", liquidDensityError) : std::format("{:>7}", "nan"));

      // the coexistence molecule-number distribution (for inspection and finite-size scaling)
      std::ofstream distribution(std::format("output/vle_distribution_{}.reweighted_histogram.txt",
                                             targetTemperature),
                                 std::ios::trunc);
      std::print(distribution, "# Reweighted histogram: P(N) at coexistence, {} at {} [K]\n", frontComponent.name,
                 targetTemperature);
      std::print(distribution, "# coexistence fugacity {:.6e} [Pa], phase cut at N = {}\n", point->fugacityPa,
                 point->cut);
      std::print(distribution, "# column 1: N [molecules]\n");
      std::print(distribution, "# column 2: P(N) (normalized)\n");
      std::print(distribution, "# column 3: ln P(N)\n\n");
      const double logNormalization =
          logSumExpRange(point->logProbability, 0uz, point->logProbability.size());
      for (std::size_t n = 0; n < point->logProbability.size(); ++n)
      {
        if (point->logProbability[n] <= logZeroThreshold) continue;
        const double logNormalized = point->logProbability[n] - logNormalization;
        std::print(distribution, "{:6d}   {: .6e}   {: .6e}\n", n, std::exp(logNormalized), logNormalized);
      }

      nlohmann::json vleEntry;
      vleEntry["temperature"] = targetTemperature;
      vleEntry["fugacity"] = point->fugacityPa;
      const auto errorValue = [](bool available, double value) -> nlohmann::json
      {
        if (!available) return nullptr;
        return value;
      };
      vleEntry["fugacityError"] = errorValue(hasErrors, fugacityError);
      if (hasSaturationPressure)
      {
        vleEntry["saturationPressure"] = point->saturationPressurePa.value();
        vleEntry["saturationPressureError"] = errorValue(hasPressureError, pressureError);
      }
      else
      {
        vleEntry["saturationPressure"] = nullptr;
        vleEntry["saturationPressureError"] = nullptr;
      }
      vleEntry["vaporDensity"] = point->vaporDensity;
      vleEntry["vaporDensityError"] = errorValue(hasErrors, vaporDensityError);
      vleEntry["liquidDensity"] = point->liquidDensity;
      vleEntry["liquidDensityError"] = errorValue(hasErrors, liquidDensityError);
      vleEntry["valleyDepth"] = point->valleyDepth;
      vleEntry["saturationPressureNormalization"] =
          point->saturationPressureFromEmptyBox ? "empty-box"
                                                : (hasSaturationPressure ? "ideal-gas reference" : "unavailable");
      outputJson["output"]["reweighting"]["vaporLiquidEquilibrium"].push_back(vleEntry);
    }
    std::print(stream, "\n");
    std::print(stream, "    (* saturation pressure normalized approximately by an ideal-gas reference at the\n");
    std::print(stream, "       dilute end of the pressure range; the empty-box state was never sampled)\n");
    if (anyUnavailableSaturationPressure)
    {
      std::print(stream, "    (# no saturation pressure: the empty box was never sampled and the sampled molecule\n");
      std::print(stream, "       counts do not reach down to the vapor, or to the dilute end of the pressure range;\n");
      std::print(stream, "       the coexistence fugacity and densities do not depend on it)\n");
    }
    std::print(stream, "    note: near coexistence the direct and reweighted loadings in the self-consistency\n");
    std::print(stream, "          table may legitimately differ; a single replica stays in one (possibly\n");
    std::print(stream, "          metastable) phase while the reweighted average covers both phases\n\n");
    std::print(stream, "    coexistence written to output/vle_coexistence.reweighted_histogram.txt\n");
    std::print(stream, "    coexistence P(N) written to output/vle_distribution_{{T}}.reweighted_histogram.txt\n\n");
  }

  outputJson["output"]["reweighting"]["pooledSamples"] = totalNumberOfSamples;
  outputJson["output"]["reweighting"]["occupiedBins"] = numberOfBins;
  outputJson["output"]["reweighting"]["iterations"] = iterations;
  outputJson["output"]["reweighting"]["residual"] = residual;
  outputJson["output"]["reweighting"]["tolerance"] = whamTolerance;
  outputJson["output"]["reweighting"]["maximumIterations"] = whamMaximumIterations;
  outputJson["output"]["reweighting"]["converged"] = whamConverged;
  outputJson["output"]["reweighting"]["unconvergedBlocks"] = whamUnconvergedBlocks;
  outputJson["output"]["reweighting"]["disconnectedBlocks"] = whamDisconnectedBlocks;
  outputJson["output"]["reweighting"]["disconnectedPairs"] = std::move(disconnectedPairs);
  nlohmann::json unconvergedBlockDetails = nlohmann::json::array();
  for (const UnconvergedBlock& item : whamUnconvergedBlockDetails)
  {
    unconvergedBlockDetails.push_back(
        {{"block", item.index}, {"residual", item.residual}, {"iterations", item.iterations}});
  }
  outputJson["output"]["reweighting"]["unconvergedBlockDetails"] = unconvergedBlockDetails;
  outputJson["output"]["reweighting"]["freeEnergies"] = freeEnergies;

  std::print(stream, "    reweighted isotherms written to wham/reweighted_isotherm_{{T}}.reweighted_histogram.txt\n");
  std::print(stream, "    free energies written to wham/reweighted_free_energies.reweighted_histogram.txt\n");
  std::print(stream, "    density of states written to wham/density_of_states.reweighted_histogram.txt\n");
  if (computeBET && front.framework.has_value())
  {
    std::print(stream, "    BET plots written to wham/bet_{{T}}.reweighted_histogram.txt\n");
  }
  std::print(stream, "\n\n");
  std::flush(stream);

  std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();
  totalReweightingAnalysisTime += (t2 - t1);
}

void ReweightedHistogram::writeReplicaFinalReports(std::vector<RunningEnergy>& recomputed)
{
  for (std::size_t replicaId = 0; replicaId < systems.size(); ++replicaId)
  {
    System& system = systems[replicaId];
    std::ostream replicaStream(replicaStreams[replicaId].rdbuf());

    std::print(replicaStream, "\n");
    std::print(replicaStream, "========================================================================================================================\n");
    std::print(replicaStream, "                             Simulation finished!\n");
    std::print(replicaStream, "========================================================================================================================\n");
    std::print(replicaStream, "\n");

    std::string status_line = std::format("Final state after {} cycles\n", numberOfProductionCycles);
    std::print(replicaStream, "{}", system.writeProductionStatusReportMC(status_line));

    const RunningEnergy drift = system.runningEnergies - recomputed[replicaId];
    replicaStream << system.runningEnergies.printMCDiff(recomputed[replicaId]);
    std::print(replicaStream, "\n\n");

    std::print(replicaStream, "Monte-Carlo moves statistics\n");
    std::print(replicaStream, "========================================================================================================================\n\n");
    std::print(replicaStream, "{}", system.writeMCMoveStatistics());

    std::print(replicaStream, "Production run CPU timings of the MC moves of this replica\n");
    std::print(replicaStream, "========================================================================================================================\n\n");
    for (std::size_t componentId{0}; const Component& component : system.components)
    {
      std::print(replicaStream, "{}",
                 component.mc_moves_cputime.writeMCMoveCPUTimeStatistics(componentId, component.name));
      ++componentId;
    }
    std::print(replicaStream, "{}", system.mc_moves_cputime.writeMCMoveCPUTimeStatistics());
    std::print(replicaStream, "\n\n");

    std::print(replicaStream, "{}",
               system.averageEnergies.writeAveragesStatistics(system.hasExternalField, system.framework,
                                                              system.components, system.usesMBX()));
    if (!(system.framework.has_value() && !system.framework->hasMobileAtoms()))
    {
      std::print(replicaStream, "{}", system.averagePressure.writeAveragesStatistics());
    }
    // (sampled every cycle like the other averages, and written by the Monte Carlo driver: they were left out here)
    std::print(
        replicaStream, "{}",
        system.averageEnthalpiesOfAdsorption.writeAveragesStatistics(system.swappableComponents, system.components));
    std::print(
        replicaStream, "{}",
        system.averagePartialMolarProperties.writeAveragesStatistics(system.swappableComponents, system.components));
    std::print(replicaStream, "{}",
               system.averageLoadings.writeAveragesStatistics(
                   system.components, system.frameworkMass(),
                   system.framework.transform([](const Framework& f) { return f.numberOfUnitCells; })));
    std::flush(replicaStream);

    // final flush of the analysis-property files (cycle 0 bypasses the 'writeEvery' gate)
    writeReplicaAnalysisOutputs(system, replicaId, 0uz);

    // final flush of the time-evolution files: the total cycle count is rounded up to a multiple
    // of the writer's own 'writeEvery' so its gate passes and all collected samples are written
    if (system.propertyNumberOfMoleculesEvolution.has_value() &&
        system.propertyNumberOfMoleculesEvolution->writeEvery.value_or(0uz) > 0uz)
    {
      const std::size_t writeEvery = system.propertyNumberOfMoleculesEvolution->writeEvery.value();
      system.propertyNumberOfMoleculesEvolution->writeOutput(
          replicaId, ((absoluteCycleOffset + writeEvery - 1uz) / writeEvery) * writeEvery);
    }
    if (system.propertyVolumeEvolution.has_value() && system.propertyVolumeEvolution->writeEvery.value_or(0uz) > 0uz)
    {
      const std::size_t writeEvery = system.propertyVolumeEvolution->writeEvery.value();
      system.propertyVolumeEvolution->writeOutput(
          replicaId, ((absoluteCycleOffset + writeEvery - 1uz) / writeEvery) * writeEvery);
    }

    // per-replica json statistics
    replicaJsons[replicaId]["output"]["runningEnergies"] = system.runningEnergies.jsonMC();
    replicaJsons[replicaId]["output"]["recomputedEnergies"] = recomputed[replicaId].jsonMC();
    replicaJsons[replicaId]["output"]["drift"] = drift.jsonMC();
    replicaJsons[replicaId]["output"]["MCMoveStatistics"]["system"] = system.jsonMCMoveStatistics();
    replicaJsons[replicaId]["output"]["cpuTimings"]["system"] =
        system.mc_moves_cputime.jsonSystemMCMoveCPUTimeStatistics();
    for (const Component& component : system.components)
    {
      replicaJsons[replicaId]["output"]["cpuTimings"][component.name] =
          component.mc_moves_cputime.jsonComponentMCMoveCPUTimeStatistics();
    }
    replicaJsons[replicaId]["properties"]["averageEnergies"] =
        system.averageEnergies.jsonAveragesStatistics(system.hasExternalField, system.framework, system.components);
    replicaJsons[replicaId]["properties"]["averagePressure"] = system.averagePressure.jsonAveragesStatistics();
    replicaJsons[replicaId]["properties"]["averageLoadings"] = system.averageLoadings.jsonAveragesStatistics(
        system.components, system.frameworkMass(),
        system.framework.transform([](const Framework& f) { return f.numberOfUnitCells; }));
    // (as the text report of the driver and the JSON of the Monte Carlo driver)
    replicaJsons[replicaId]["properties"]["averageEnthalpy"] =
        system.averageEnthalpiesOfAdsorption.jsonAveragesStatistics(system.swappableComponents, system.components);
    replicaJsons[replicaId]["properties"]["averagePartialMolarProperties"] =
        system.averagePartialMolarProperties.jsonAveragesStatistics(system.swappableComponents, system.components);

    std::ofstream json(replicaJsonFileNames[replicaId]);
    json << replicaJsons[replicaId].dump(4);
  }
}

void ReweightedHistogram::writeBinaryRestartFile(std::size_t cyclesCompleted) noexcept
{
  cyclesCompletedThisStage = cyclesCompleted;

  for (auto& system : systems) WalkerEwaldWorkspace::clearTrialBuffers(system);
  ::writeBinaryRestartFile(*this);
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const ReweightedHistogram::Sample& s)
{
  archive << s.energy;
  archive << s.numberOfMolecules;
  archive << s.block;
  archive << s.weight;
  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, ReweightedHistogram::Sample& s)
{
  archive >> s.energy;
  archive >> s.numberOfMolecules;
  archive >> s.block;
  archive >> s.weight;
  return archive;
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const ReweightedHistogram& rh)
{
  archive << rh.versionNumber;

  archive << rh.random;

  archive << rh.numberOfProductionCycles;
  archive << rh.numberOfPreInitializationCycles;
  archive << rh.numberOfInitializationCycles;
  archive << rh.numberOfEquilibrationCycles;
  archive << rh.automaticEquilibration;

  archive << rh.printEvery;
  archive << rh.optimizeMCMovesEvery;
  archive << rh.rescaleWangLandauEvery;
  archive << rh.writeBinaryRestartEvery;

  archive << rh.numberOfBlocks;
  archive << rh.parallelTemperingSwapEvery;

  archive << rh.sampleReweightingEvery;
  archive << rh.reweightingTemperatures;
  archive << rh.reweightingPressureRange;
  archive << rh.reweightingNumberOfPressures;
  archive << rh.whamTolerance;
  archive << rh.whamMaximumIterations;
  archive << rh.betScoutMaximumCycles;

  archive << rh.simulationStage;
  archive << rh.cyclesCompletedThisStage;

  archive << rh.temperatures;
  archive << rh.pressures;
  archive << rh.numberOfTemperatures;
  archive << rh.numberOfPressures;
  archive << rh.numberOfReplicas;
  archive << rh.systems;
  archive << rh.randoms;

  archive << rh.reweightingSamples;

  archive << rh.stepsPerReplica;
  archive << rh.absoluteCycleOffset;

  archive << rh.swapSweeps;
  archive << rh.sweepsThisStage;
  archive << rh.swapAttempts;
  archive << rh.swapAccepted;
  archive << rh.swapAttemptsPerTemperaturePair;
  archive << rh.swapAcceptedPerTemperaturePair;
  archive << rh.swapAttemptsPerPressurePair;
  archive << rh.swapAcceptedPerPressurePair;

  archive << rh.totalPreInitializationSimulationTime;
  archive << rh.totalInitializationSimulationTime;
  archive << rh.totalEquilibrationSimulationTime;
  archive << rh.totalProductionSimulationTime;
  archive << rh.totalReweightingAnalysisTime;
  archive << rh.totalSimulationTime;

  // the BET auto-setup state (the scouts are not rerun on a restart)
  archive << rh.computeBET;
  archive << rh.autoExternalPressures;
  archive << rh.autoReweightingPressureRange;
  archive << rh.autoMacroStateMaximum;
  archive << rh.nitrogenBETPressurePlan;
  archive << rh.nitrogenBETFillingCeiling;

  // the JSON output of the run (its header, the pre-isotherm fit of the ladder and the initial conditions of the
  // replicas), which a resumed run must not rebuild from its mid-run state
  archive << rh.outputJson.dump();
  {
    std::vector<std::string> jsons;
    for (const nlohmann::json& json : rh.replicaJsons) jsons.push_back(json.dump());
    archive << jsons;
  }
  archive << rh.reweightingLogNormalization;
  archive << rh.wham.threads << rh.wham.adaptiveLadder << rh.wham.optimizeLambda << rh.wham.vaporRoot;
  archive << rh.wham.automaticProduction << rh.wham.targetRelativeLoadingError << rh.wham.targetRelativeBETAreaError;
  archive << rh.loadingBatchSums << rh.previousLoadingMeans << rh.previousLoadingVariances;
  archive << rh.stationaryChecks << rh.productionEpochs << rh.successfulChecks;
  archive << rh.ladderHistograms.size();
  for (const auto& histogram : rh.ladderHistograms) archive << histogram;
  archive << rh.lastPairAttempts << rh.lastPairAccepted;
  archive << rh.wham.transitionMatrixLambda << rh.lambdaMatrices.size();
  for (const auto& matrix : rh.lambdaMatrices)
  {
    archive << matrix.attempts << matrix.stableChecks << matrix.previousBias << matrix.previousVisits << matrix.drift;
    archive << matrix.links.size();
    for (const auto& link : matrix.links)
      for (const auto* d : {&link.forward, &link.reverse}) archive << d->trials << d->sum << d->maximum;
  }

  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex

  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, ReweightedHistogram& rh)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber < 1 || versionNumber > rh.versionNumber)
    throw std::runtime_error(std::format("WHAM restart format {} is incompatible with format {}. Start a fresh run.",
                                         versionNumber, rh.versionNumber));

  archive >> rh.random;

  archive >> rh.numberOfProductionCycles;
  archive >> rh.numberOfPreInitializationCycles;
  archive >> rh.numberOfInitializationCycles;
  archive >> rh.numberOfEquilibrationCycles;
  rh.automaticEquilibration = false;
  if (versionNumber != 1) archive >> rh.automaticEquilibration;

  archive >> rh.printEvery;
  archive >> rh.optimizeMCMovesEvery;
  archive >> rh.rescaleWangLandauEvery;
  archive >> rh.writeBinaryRestartEvery;

  archive >> rh.numberOfBlocks;
  archive >> rh.parallelTemperingSwapEvery;

  archive >> rh.sampleReweightingEvery;
  archive >> rh.reweightingTemperatures;
  archive >> rh.reweightingPressureRange;
  archive >> rh.reweightingNumberOfPressures;
  archive >> rh.whamTolerance;
  archive >> rh.whamMaximumIterations;
  archive >> rh.betScoutMaximumCycles;

  archive >> rh.simulationStage;
  archive >> rh.cyclesCompletedThisStage;

  archive >> rh.temperatures;
  archive >> rh.pressures;
  archive >> rh.numberOfTemperatures;
  archive >> rh.numberOfPressures;
  archive >> rh.numberOfReplicas;
  archive >> rh.systems;
  archive >> rh.randoms;

  // RASPA 3.1.0 stored one observation per sample, without an explicit weight.
  if (versionNumber == 1)
  {
    archive.readObjectVector(rh.reweightingSamples,
                             [](auto& input, auto& samples)
                             {
                               input.readObjectVector(
                                   samples, [](auto& data, ReweightedHistogram::Sample& sample)
                                   { data >> sample.energy >> sample.numberOfMolecules >> sample.block; });
                             });
  }
  else
    archive >> rh.reweightingSamples;

  archive >> rh.stepsPerReplica;
  archive >> rh.absoluteCycleOffset;

  archive >> rh.swapSweeps;
  archive >> rh.sweepsThisStage;
  archive >> rh.swapAttempts;
  archive >> rh.swapAccepted;
  archive >> rh.swapAttemptsPerTemperaturePair;
  archive >> rh.swapAcceptedPerTemperaturePair;
  archive >> rh.swapAttemptsPerPressurePair;
  archive >> rh.swapAcceptedPerPressurePair;

  archive >> rh.totalPreInitializationSimulationTime;
  archive >> rh.totalInitializationSimulationTime;
  archive >> rh.totalEquilibrationSimulationTime;
  archive >> rh.totalProductionSimulationTime;
  archive >> rh.totalReweightingAnalysisTime;
  archive >> rh.totalSimulationTime;

  archive >> rh.computeBET;
  archive >> rh.autoExternalPressures;
  archive >> rh.autoReweightingPressureRange;
  archive >> rh.autoMacroStateMaximum;
  archive >> rh.nitrogenBETPressurePlan;
  archive >> rh.nitrogenBETFillingCeiling;
  std::string json;
  archive >> json;
  rh.outputJson = nlohmann::json::parse(json);
  std::vector<std::string> jsons;
  archive >> jsons;
  rh.replicaJsons.clear();
  for (const std::string& replicaJson : jsons) rh.replicaJsons.push_back(nlohmann::json::parse(replicaJson));
  archive >> rh.reweightingLogNormalization;
  rh.ladderHistograms.clear();
  rh.lastPairAttempts.clear();
  rh.lastPairAccepted.clear();
  rh.lambdaMatrices.clear();
  if (versionNumber == 1)
  {
    rh.wham = {};
    rh.wham.transitionMatrixLambda = false;  // RASPA 3.1.0 used Wang-Landau.
    rh.wham.adaptiveLadder = rh.wham.optimizeLambda = false;
    rh.loadingBatchSums.clear();
    rh.previousLoadingMeans.clear();
    rh.previousLoadingVariances.clear();
    rh.stationaryChecks = rh.productionEpochs = rh.successfulChecks = 0uz;
  }
  else
  {
    archive >> rh.wham.threads >> rh.wham.adaptiveLadder >> rh.wham.optimizeLambda >> rh.wham.vaporRoot;
    archive >> rh.wham.automaticProduction >> rh.wham.targetRelativeLoadingError >> rh.wham.targetRelativeBETAreaError;
    archive >> rh.loadingBatchSums >> rh.previousLoadingMeans >> rh.previousLoadingVariances;
    archive >> rh.stationaryChecks >> rh.productionEpochs >> rh.successfulChecks;
    {
      std::size_t count;
      archive >> count;
      if (count && count != rh.numberOfReplicas) throw std::runtime_error("Invalid WHAM ladder size in restart");
      rh.ladderHistograms.resize(count);
      for (auto& histogram : rh.ladderHistograms) archive >> histogram;
      archive >> rh.lastPairAttempts >> rh.lastPairAccepted;
      if (rh.lastPairAttempts.size() != rh.lastPairAccepted.size() ||
          (!rh.lastPairAttempts.empty() && rh.lastPairAttempts.size() != rh.swapAttemptsPerPressurePair.size()))
        throw std::runtime_error("Invalid WHAM swap baseline in restart");
    }
    rh.wham.validateTargets(rh.computeBET, !rh.systems.empty() && rh.systems.front().framework.has_value(),
                            rh.temperatures, rh.reweightingTemperatures);
    if ((!rh.loadingBatchSums.empty() &&
         (rh.loadingBatchSums.size() != rh.numberOfReplicas ||
          std::ranges::any_of(rh.loadingBatchSums, [](const auto& v) { return v.size() != loadingSubblocks; }))) ||
        rh.previousLoadingMeans.size() != rh.previousLoadingVariances.size() ||
        (!rh.previousLoadingMeans.empty() && rh.previousLoadingMeans.size() != rh.numberOfReplicas))
      throw std::runtime_error("Invalid WHAM loading batches in restart");

    std::size_t count;
    archive >> rh.wham.transitionMatrixLambda >> count;
    const auto expected = rh.wham.transitionMatrixLambda && !rh.systems.empty() && lambdaMatrixBins(rh.systems.front())
                              ? rh.systems.size() : 0uz;
    if (count != expected) throw std::runtime_error("Invalid WHAM lambda matrix count in restart");
    for (std::size_t i = 0; i < count; ++i)
    {
      const auto bins = lambdaMatrixBins(rh.systems[i]);
      auto& matrix = rh.lambdaMatrices.emplace_back(bins);
      archive >> matrix.attempts >> matrix.stableChecks >> matrix.previousBias >> matrix.previousVisits >> matrix.drift;
      std::size_t size;
      archive >> size;
      if (!bins || size != bins || matrix.previousBias.size() != matrix.previousVisits.size() ||
          (!matrix.previousBias.empty() && matrix.previousBias.size() != bins) ||
          (matrix.stableChecks && matrix.previousBias.empty()) || !isFiniteValue(matrix.drift) ||
          !std::ranges::all_of(matrix.previousBias, [](double v) { return isFiniteValue(v); }))
        throw std::runtime_error("Invalid WHAM lambda matrix dimensions or bias in restart");
      auto remaining = matrix.attempts;
      for (auto& link : matrix.links)
        for (auto* d : {&link.forward, &link.reverse})
        {
          archive >> d->trials >> d->sum >> d->maximum;
          if (d->trials > remaining || !isFiniteValue(d->sum) || !isFiniteValue(d->maximum) ||
              d->maximum < 0.0 || d->maximum > 1.0 || d->sum < d->maximum || d->sum > static_cast<double>(d->trials))
            throw std::runtime_error("Invalid WHAM lambda transition in restart");
          remaining -= d->trials;
        }
      if (remaining) throw std::runtime_error("Invalid WHAM lambda trial count in restart");
      for (std::size_t k = 0; k < matrix.previousVisits.size(); ++k)
        if (matrix.previousVisits[k] > matrix.links[k].forward.trials + matrix.links[(k + bins - 1) % bins].reverse.trials)
          throw std::runtime_error("Invalid WHAM lambda visit count in restart");
    }
  }

  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error("ReweightedHistogram: error in binary restart\n");
  }

  return archive;
}
