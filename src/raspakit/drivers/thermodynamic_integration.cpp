module;

module thermodynamic_integration;

import std;

import stringutils;
import hardware_info;
import system;
import framework;
import randomnumbers;
import input_reader;
import component;
import averages;
import property_loading;
import units;
import simulationbox;
import forcefield;
import energy_status;
import running_energy;
import atom;
import double3;
import double3x3;
import property_lambda_probability_histogram;
import mc_moves;
import mc_moves_move_types;
import system_preparation;
import mc_moves_cputime;
import mc_moves_statistics;
import json;
import simulation_schedule;

ThermodynamicIntegration::ThermodynamicIntegration(InputReader& reader) noexcept
    : random(reader.randomSeed),
      numberOfProductionCycles(reader.numberOfProductionCycles),
      numberOfInitializationCycles(reader.numberOfInitializationCycles),
      numberOfEquilibrationCycles(reader.numberOfEquilibrationCycles),
      printEvery(std::max(1uz, reader.printEvery)),
      writeRestartEvery(reader.writeRestartEvery),
      optimizeMCMovesEvery(std::max(1uz, reader.optimizeMCMovesEvery)),
      systems(std::move(reader.systems)),
      outputJsons(systems.size()),
      estimation(reader.numberOfBlocks, reader.numberOfProductionCycles)
{
}

void ThermodynamicIntegration::run()
{
  setup();
  initialize();
  equilibrate();
  production();
  output();
}

void ThermodynamicIntegration::setup()
{
  System::requireWithoutMBX(systems, "ThermodynamicIntegration");
  System::requireWithoutLambdaMoves(systems, "ThermodynamicIntegration");
  for (System& system : systems)
  {
    system.forceField.initializeAutomaticCutOff(system.simulationBox);
    system.forceField.initializeEwaldParameters(system.simulationBox);
    InputReader::validateElectrostatics(system, InputReader::SimulationType::ThermodynamicIntegration);

    // every system carries its own fractional molecule, pinned at the fixed lambda
    system.setContainsTheFractionalMolecules(true);
  }
  // (so that there is no fractional molecule to share between boxes; what a box does have to know of its neighbours
  // is whether their Gibbs volume move scales it: without it the box that had not enabled the move itself kept the
  // weights of a fixed volume. It is no part of a restart file, hence also at every cycle and before the output.)
  System::shareGibbsVolumeExchange(systems);

  // what the moves need worked out before the first cycle: the ideal-gas Rosenbluth weight of the flexible molecules
  // that are inserted, deleted or probed with configurational bias and were given none
  Preparation::prepareSystems(systems);

  std::filesystem::create_directories("output");
  for (std::size_t system_id{0}; System& system : systems)
  {
    std::string fileNameString =
        std::format("output/output_{}_{}.s{}.txt", system.temperature, system.input_pressure, system_id);
    streams.emplace_back(fileNameString, std::ios::out);
    fileNameString = std::format("output/output_{}_{}.s{}.json", system.temperature, system.input_pressure, system_id);
    outputJsonFileNames.emplace_back(fileNameString);

    ++system_id;
  }

  for (std::size_t system_id{0}; const System& system : systems)
  {
    std::ostream stream(streams[system_id].rdbuf());

    std::print(stream, "{}", system.writeOutputHeader());
    std::print(stream, "Random seed: {}\n\n", random.seed);
    std::print(stream, "{}\n", HardwareInfo::writeInfo());
    std::print(stream, "{}", Units::printStatus());
    std::print(stream, "{}", system.writeSystemStatus());
    std::print(stream, "{}", system.forceField.printPseudoAtomStatus());
    std::print(stream, "{}", system.forceField.printForceFieldStatus());
    std::print(stream, "{}", system.writeComponentStatus());
    std::print(stream, "{}", system.writeNumberOfPseudoAtoms());

#ifdef VERSION
#define QUOTE(str) #str
#define EXPAND_AND_QUOTE(str) QUOTE(str)
    outputJsons[system_id]["version"] = EXPAND_AND_QUOTE(VERSION);
#endif

    outputJsons[system_id]["seed"] = random.seed;
    outputJsons[system_id]["initialization"]["hardwareInfo"] = HardwareInfo::jsonInfo();
    outputJsons[system_id]["initialization"]["units"] = Units::jsonStatus();
    outputJsons[system_id]["initialization"]["initialConditions"] = system.jsonSystemStatus();
    outputJsons[system_id]["initialization"]["forceField"] = system.forceField.jsonForceFieldStatus();
    outputJsons[system_id]["initialization"]["forceField"]["pseudoAtoms"] = system.forceField.jsonPseudoAtomStatus();
    outputJsons[system_id]["initialization"]["components"] = system.jsonComponentStatus();

    std::ofstream json(outputJsonFileNames[system_id]);
    json << outputJsons[system_id].dump(4);

    ++system_id;
  }

  for (std::size_t system_id{0}; System& system : systems)
  {
    std::ostream stream(streams[system_id].rdbuf());
    // (with gradients when a gradient-based move is on: the default polynomial scheme has none)
    system.upgradeInterpolationSchemeForGradientMoves();
    system.createExternalFieldInterpolationGrid(stream, system_id);
    system.createFrameworkInterpolationGrids(stream);

    ++system_id;
  }
}

void ThermodynamicIntegration::performCycle()
{
  std::size_t totalNumberOfMolecules{0uz};
  std::size_t totalNumberOfComponents{0uz};
  std::size_t numberOfStepsPerCycle{0uz};

  totalNumberOfMolecules = std::transform_reduce(
      systems.begin(), systems.end(), 0uz, [](const std::size_t& acc, const std::size_t& b) { return acc + b; },
      [](const System& system) { return system.numberOfMolecules(); });
  totalNumberOfComponents = systems.front().numerOfAdsorbateComponents();

  // a step addresses the component of the two paired systems by one index: they must hold the same components
  if (std::ranges::any_of(
          systems, [&](const System& system) { return system.components.size() != systems.front().components.size(); }))
  {
    throw std::runtime_error(
        "the systems of a Monte Carlo simulation must have the same components: a step pairs two systems and "
        "addresses the component of both by one index\n");
  }
  numberOfStepsPerCycle = ProductionCycleLength::adaptive(totalNumberOfMolecules, totalNumberOfComponents);
  if (simulationStage == SimulationStage::Production)
  {
    // A production cycle has a fixed number of steps: with a bath that exchanges molecules (a grand-canonical
    // solvent or co-adsorbate) a length that follows the live molecule count samples the states of high N less
    // often per step, and the cycle-sampled <dU/dlambda> is biased (see 'ProductionCycleLength').
    if (!productionCycleLength.fixed) productionCycleLength.fix(totalNumberOfMolecules, totalNumberOfComponents);
    numberOfStepsPerCycle = productionCycleLength.stepsPerCycle;
  }

  System::shareGibbsVolumeExchange(systems);
  for (std::size_t j = 0uz; j != numberOfStepsPerCycle; j++)
  {
    std::pair<std::size_t, std::size_t> selectedSystemPair = random.randomPairAdjacentIntegers(systems.size());
    System& selectedSystem = systems[selectedSystemPair.first];
    System& selectedSecondSystem = systems[selectedSystemPair.second];
    // with a single system both references alias the same system: sample it once, not twice
    const bool hasSecondSystem = &selectedSecondSystem != &selectedSystem;

    std::size_t selectedComponent = selectedSystem.randomComponent(random);

    // the fixed lambda-bin never changes: no lambda-changing moves are enabled and no
    // Wang-Landau biasing is needed
    switch (simulationStage)
    {
      case SimulationStage::Uninitialized:
        break;
      case SimulationStage::Initialization:
        MC_Moves::performRandomMoveInitialization(random, selectedSystem, selectedSecondSystem, selectedComponent,
                                                  fractionalMoleculeSystem);
        break;
      case SimulationStage::Equilibration:
        MC_Moves::performRandomMoveEquilibration(random, selectedSystem, selectedSecondSystem, selectedComponent,
                                                 fractionalMoleculeSystem);
        break;
      case SimulationStage::Production:
        MC_Moves::performRandomMoveProduction(random, selectedSystem, selectedSecondSystem, selectedComponent,
                                              fractionalMoleculeSystem, estimation.currentBin);
        numberOfSteps++;
        break;
    }

    selectedSystem.components[selectedComponent].lambdaGC.sampleOccupancy(
        selectedSystem.gcFractionalMoleculeIsActive(selectedComponent));
    // pinned pair- and group-swap lambda histograms
    selectedSystem.pairSwapLambdaSampleOccupancy();
    if (hasSecondSystem)
    {
      selectedSecondSystem.components[selectedComponent].lambdaGC.sampleOccupancy(
          selectedSecondSystem.gcFractionalMoleculeIsActive(selectedComponent));
      selectedSecondSystem.pairSwapLambdaSampleOccupancy();
    }
  }
}

// The evolution of the number of molecules and of the volume, over the cycles of all stages: set up by the input reader,
// and never sampled here, so that the files that were asked for were not written.
void ThermodynamicIntegration::sampleEvolution(std::size_t absoluteCycle)
{
  for (std::size_t system_id{0}; System& system : systems)
  {
    system.samplePropertiesEvolution(absoluteCycle);
    system.writePropertiesEvolution(system_id, absoluteCycle);
    ++system_id;
  }
}

void ThermodynamicIntegration::initialize()
{
  std::chrono::steady_clock::time_point t1, t2;

  simulationStage = SimulationStage::Initialization;

  for (std::size_t system_id{0}; System& system : systems)
  {
    system.precomputeTotalRigidEnergy();
    system.runningEnergies = system.computeTotalEnergies();

    std::ostream stream(streams[system_id].rdbuf());
    stream << system.runningEnergies.printMC("Recomputed from scratch");
    std::print(stream, "\n\n\n\n");

    system.writeRestartFile(system_id);

    ++system_id;
  }

  for (currentCycle = 0uz; currentCycle != numberOfInitializationCycles; ++currentCycle)
  {
    t1 = std::chrono::steady_clock::now();

    performCycle();
    sampleEvolution(currentCycle);

    if (currentCycle % printEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        system.loadings =
            LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent, system.simulationBox);

        std::ostream stream(streams[system_id].rdbuf());
        std::print(stream, "{}", system.writeInitializationStatusReport(currentCycle, numberOfInitializationCycles));
        std::flush(stream);

        ++system_id;
      }
    }

    if ((currentCycle + 1uz) % optimizeMCMovesEvery == 0uz)
    {
      for (System& system : systems)
      {
        system.optimizeMCMoves();
      }
    }

    if (writeRestartEvery != 0uz && (currentCycle + 1uz) % writeRestartEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        system.writeRestartFile(system_id);

        ++system_id;
      }
    }

    t2 = std::chrono::steady_clock::now();

    totalInitializationSimulationTime += (t2 - t1);
    totalSimulationTime += (t2 - t1);
  }
}

void ThermodynamicIntegration::equilibrate()
{
  std::chrono::steady_clock::time_point t1, t2;

  simulationStage = SimulationStage::Equilibration;
  productionCycleLength.clear();

  for (System& system : systems)
  {
    system.runningEnergies = system.computeTotalEnergies();
  }

  for (currentCycle = 0uz; currentCycle != numberOfEquilibrationCycles; ++currentCycle)
  {
    t1 = std::chrono::steady_clock::now();

    performCycle();
    sampleEvolution(numberOfInitializationCycles + currentCycle);

    // the molecule count of the second half of the equilibration sets the length of a production cycle
    if (currentCycle >= numberOfEquilibrationCycles / 2uz)
    {
      productionCycleLength.sample(std::transform_reduce(
          systems.begin(), systems.end(), 0uz, std::plus<>{},
          [](const System& system) { return system.numberOfMolecules(); }));
    }

    if (currentCycle % printEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        system.loadings =
            LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent, system.simulationBox);

        std::ostream stream(streams[system_id].rdbuf());
        std::print(stream, "{}", system.writeEquilibrationStatusReportMC(currentCycle, numberOfEquilibrationCycles));
        std::flush(stream);

        ++system_id;
      }
    }

    if ((currentCycle + 1uz) % optimizeMCMovesEvery == 0uz)
    {
      for (System& system : systems)
      {
        system.optimizeMCMoves();
      }
    }

    if (writeRestartEvery != 0uz && (currentCycle + 1uz) % writeRestartEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        system.writeRestartFile(system_id);

        ++system_id;
      }
    }

    t2 = std::chrono::steady_clock::now();

    totalEquilibrationSimulationTime += (t2 - t1);
    totalSimulationTime += (t2 - t1);
  }
}

void ThermodynamicIntegration::production()
{
  std::chrono::steady_clock::time_point t1, t2;

  simulationStage = SimulationStage::Production;

  for (System& system : systems)
  {
    system.runningEnergies = system.computeTotalEnergies();

    system.mc_moves_statistics.clearMoveStatistics();
    system.mc_moves_cputime.clearTimingStatistics();

    for (Component& component : system.components)
    {
      component.mc_moves_statistics.clearMoveStatistics();
      component.mc_moves_cputime.clearTimingStatistics();

      // start production with fresh dU/dlambda accumulators; the bin stays fixed
      component.lambdaGC.clear();
    }
    // pinned pair- and group-swap lambda histograms
    system.pairSwapLambdaClearBookkeeping();
  }

  // the number of steps of a production cycle is fixed here (see 'ProductionCycleLength')
  productionCycleLength.fix(
      std::transform_reduce(systems.begin(), systems.end(), 0uz, std::plus<>{},
                            [](const System& system) { return system.numberOfMolecules(); }),
      systems.front().numerOfAdsorbateComponents());

  numberOfSteps = 0uz;
  for (currentCycle = 0uz; currentCycle != numberOfProductionCycles; ++currentCycle)
  {
    t1 = std::chrono::steady_clock::now();

    estimation.setCurrentSample(currentCycle);

    performCycle();
    sampleEvolution(numberOfInitializationCycles + numberOfEquilibrationCycles + currentCycle);

    for (std::size_t system_id{0}; System& system : systems)
    {
      // the virial of this configuration before it is sampled: sampleProperties adds the current excess pressure to
      // the pressure averages, and computed after it the first cycle sampled no virial and the others an earlier one
      std::optional<std::pair<EnergyStatus, double3x3>> freshPressure{};
      std::chrono::steady_clock::duration freshPressureTime{};
      if (currentCycle % 10uz == 0uz || currentCycle % printEvery == 0uz)
      {
        const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
        freshPressure = system.computeMolecularPressure();
        system.currentEnergyStatus = freshPressure->first;
        system.currentExcessPressureTensor = freshPressure->second / system.simulationBox.volume;
        freshPressureTime = std::chrono::steady_clock::now() - start;
      }
      // (the pressure is sampled in the cycles its tensor was computed for)
      system.sampleProperties(system_id, estimation.currentBin, currentCycle, false, freshPressure.has_value());
      // the force-based RDF needs the full gradients, which the moves leave out: sampled as in MonteCarlo
      if (system.forceBasedRDFSampleDue(currentCycle)) system.sampleForceBasedRDFWithFullGradients(currentCycle, estimation.currentBin);

      if (currentCycle % 10uz == 0uz || currentCycle % printEvery == 0uz)
      {
        const std::pair<EnergyStatus, double3x3> molecularPressure = *freshPressure;

        system.mc_moves_cputime.energyPressureComputation += freshPressureTime;
        system.averageEnergies.addSample(estimation.currentBin, molecularPressure.first, system.weight());
      }

      system.writeSampledPropertiesMC(system_id, currentCycle);

      ++system_id;
    }

    if (currentCycle % printEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        system.loadings =
            LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent, system.simulationBox);

        std::ostream stream(streams[system_id].rdbuf());
        std::string status_line{std::format("Current cycle: {} out of {}\n", currentCycle, numberOfProductionCycles)};
        std::print(
            stream, "{}",
            system.writeProductionStatusReportMC(status_line, std::make_pair(currentCycle, numberOfProductionCycles)));
        std::flush(stream);

        ++system_id;
      }
    }

    if (writeRestartEvery != 0uz && (currentCycle + 1uz) % writeRestartEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        system.writeRestartFile(system_id);

        ++system_id;
      }
    }

    t2 = std::chrono::steady_clock::now();

    totalProductionSimulationTime += (t2 - t1);
    totalSimulationTime += (t2 - t1);
  }

  // write final state after the simulation has finished
  for (std::size_t system_id{0}; System& system : systems)
  {
    system.writeRestartFile(system_id);

    std::pair<EnergyStatus, double3x3> molecularPressure = system.computeMolecularPressure();
    system.currentEnergyStatus = molecularPressure.first;
    system.currentExcessPressureTensor = molecularPressure.second / system.simulationBox.volume;

    system.loadings =
        LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent, system.simulationBox);

    std::ostream stream(streams[system_id].rdbuf());

    std::print(stream, "\n");
    std::print(stream, "========================================================================================================================\n");
    std::print(stream, "                             Simulation finished!\n");
    std::print(stream, "========================================================================================================================\n");
    std::print(stream, "\n");

    std::string status_line{std::format("Final state after {} cycles\n", numberOfProductionCycles)};
    std::print(stream, "{}", system.writeProductionStatusReportMC(status_line));
    std::flush(stream);

    // cycle zero writes whatever the interval: the number of production cycles wrote only when it is a multiple
    // of the interval, and the samples since the last write (all of them in a run shorter than it) were lost
    system.writeSampledPropertiesMC(system_id, 0uz);
    system.writePropertiesEvolution(
        system_id, numberOfInitializationCycles + numberOfEquilibrationCycles + numberOfProductionCycles, true);

    ++system_id;
  }
}

void ThermodynamicIntegration::output()
{
  System::shareGibbsVolumeExchange(systems);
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
  // (booked on both of its systems, and so in these sums twice: as in the output of the Monte Carlo drivers,
  // without which the totals of a run of two boxes had the move twice and the shares added to more than all)
  total.countPairedMovesOnce({Move::Types::GibbsVolume});
  countTotal.countPairedMovesOnce({Move::Types::GibbsVolume});

  for (std::size_t system_id{0}; System& system : systems)
  {
    std::ostream stream(streams[system_id].rdbuf());

    RunningEnergy recomputedEnergies = system.computeTotalEnergies();
    RunningEnergy drift = system.runningEnergies - recomputedEnergies;
    stream << system.runningEnergies.printMCDiff(recomputedEnergies);

    std::print(stream, "\n\n");

    std::print(stream, "Monte-Carlo moves statistics\n");
    std::print(stream, "========================================================================================================================\n\n");

    std::print(stream, "{}", system.writeMCMoveStatistics());

    std::print(stream, "Production run counting of the MC moves summed over systems and components\n");
    std::print(stream, "========================================================================================================================\n\n");

    std::print(stream, "{}", countTotal.writeMCMoveStatistics(numberOfSteps));

    std::print(stream, "\n\n");

    std::print(stream, "Production run CPU timings of the MC moves\n");
    std::print(stream, "========================================================================================================================\n\n");

    for (std::size_t componentId{0}; const Component& component : system.components)
    {
      std::print(stream, "{}", component.mc_moves_cputime.writeMCMoveCPUTimeStatistics(componentId, component.name));

      ++componentId;
    }
    std::print(stream, "{}", system.mc_moves_cputime.writeMCMoveCPUTimeStatistics());

    std::print(stream, "Production run CPU timings of the MC moves summed over systems and components\n");
    std::print(stream, "========================================================================================================================\n\n");

    std::print(stream, "{}", total.writeMCMoveCPUTimeStatistics(totalProductionSimulationTime));
    std::print(stream, "Initalization simulation time:  {:14f} [s]\n", totalInitializationSimulationTime.count());
    std::print(stream, "Equilibration simulation time:  {:14f} [s]\n", totalEquilibrationSimulationTime.count());
    std::print(stream, "Production simulation time:     {:14f} [s]\n", totalProductionSimulationTime.count());
    std::print(stream, "Total simulation time:          {:14f} [s]\n", totalSimulationTime.count());
    std::print(stream, "\n\n");

    std::print(stream, "{}",
               system.averageEnergies.writeAveragesStatistics(system.hasExternalField, system.framework,
                                                              system.components, system.usesMBX()));

    if (!(system.framework.has_value() && !system.framework->hasMobileAtoms()))
    {
      std::print(stream, "{}", system.averagePressure.writeAveragesStatistics());
    }
    // (sampled every cycle like the other averages, and written by the Monte Carlo driver: they were left out here)
    std::print(
        stream, "{}",
        system.averageEnthalpiesOfAdsorption.writeAveragesStatistics(system.swappableComponents, system.components));
    std::print(
        stream, "{}",
        system.averagePartialMolarProperties.writeAveragesStatistics(system.swappableComponents, system.components));

    std::print(stream, "{}",
               system.averageLoadings.writeAveragesStatistics(
                   system.components, system.frameworkMass(),
                   system.framework.transform([](const Framework& f) { return f.numberOfUnitCells; })));

    std::print(stream, "{}", writeThermodynamicIntegrationPoint(system));

    std::flush(stream);

    // json statistics
    outputJsons[system_id]["output"]["runningEnergies"] = system.runningEnergies.jsonMC();
    outputJsons[system_id]["output"]["recomputedEnergies"] = recomputedEnergies.jsonMC();
    outputJsons[system_id]["output"]["drift"] = drift.jsonMC();

    outputJsons[system_id]["output"]["MCMoveStatistics"]["system"] = system.jsonMCMoveStatistics();

    outputJsons[system_id]["output"]["cpuTimings"]["summedSystemsAndComponents"] =
        total.jsonOverallMCMoveCPUTimeStatistics(totalProductionSimulationTime);
    outputJsons[system_id]["output"]["cpuTimings"]["initialization"] = totalInitializationSimulationTime.count();
    outputJsons[system_id]["output"]["cpuTimings"]["equilibration"] = totalEquilibrationSimulationTime.count();
    outputJsons[system_id]["output"]["cpuTimings"]["production"] = totalProductionSimulationTime.count();
    outputJsons[system_id]["output"]["cpuTimings"]["total"] = totalSimulationTime.count();
    outputJsons[system_id]["output"]["cpuTimings"]["system"] =
        system.mc_moves_cputime.jsonSystemMCMoveCPUTimeStatistics();

    outputJsons[system_id]["properties"]["averageEnergies"] =
        system.averageEnergies.jsonAveragesStatistics(system.hasExternalField, system.framework, system.components);
    outputJsons[system_id]["properties"]["averagePressure"] = system.averagePressure.jsonAveragesStatistics();
    outputJsons[system_id]["properties"]["averageLoadings"] = system.averageLoadings.jsonAveragesStatistics(
        system.components, system.frameworkMass(),
        system.framework.transform([](const Framework& f) { return f.numberOfUnitCells; }));
    // (as the text report of the driver and the JSON of the Monte Carlo driver)
    outputJsons[system_id]["properties"]["averageEnthalpy"] =
        system.averageEnthalpiesOfAdsorption.jsonAveragesStatistics(system.swappableComponents, system.components);
    outputJsons[system_id]["properties"]["averagePartialMolarProperties"] =
        system.averagePartialMolarProperties.jsonAveragesStatistics(system.swappableComponents, system.components);
    outputJsons[system_id]["properties"]["thermodynamicIntegration"] = jsonThermodynamicIntegrationPoint(system);

    for (const Component& component : system.components)
    {
      outputJsons[system_id]["output"]["cpuTimings"][component.name] =
          component.mc_moves_cputime.jsonComponentMCMoveCPUTimeStatistics();
    }

    std::ofstream json(outputJsonFileNames[system_id]);
    json << outputJsons[system_id].dump(4);

    ++system_id;
  }
}

// The unit that the energies of the text output are in: K, and in reduced units the unit of energy itself, where
// "[K]" stood on values in units of epsilon and the lines in kJ/mol repeated them (those are left out there).
// The keys of the JSON output keep their names for the programs that read them, in either unit system.
static std::string energyLabel()
{
  return Units::unitSystem == Units::System::ReducedUnits ? Units::displayedUnitOfEnergyString : std::string("K");
}

// The free energy that a charge method with a finite cut-off (Wolf, shifted, damped and shifted) gives the
// molecules of the path in isolation: it is in the integral of dU/dlambda, which couples it with the charges, and
// is not excess, the ideal-gas molecule has it. Zero for the Ewald summation. The parallel driver takes it off its
// integral; this driver gives one point of the integrand, and reports the term to take off the integral of all
// runs, which it left out: the excess chemical potential was then too high by it, hundreds of K for water.
static double isolatedPathEnergy(const System& system, std::size_t driver)
{
  double energy{};
  system.forEachFixedLambdaMolecule(driver, [&](std::size_t member, std::size_t)
                                    { energy += system.isolatedChargeFreeEnergy(member); });
  return energy;
}

std::string ThermodynamicIntegration::writeThermodynamicIntegrationPoint(const System& system) const
{
  std::ostringstream stream;

  std::print(stream, "Thermodynamic integration at fixed lambda\n");
  std::print(stream, "========================================================================================================================\n\n");

  for (std::size_t componentId{0}; const Component& component : system.components)
  {
    if (component.fixedLambdaBin.has_value())
    {
      const PropertyLambdaProbabilityHistogram& lambda = component.fixedLambdaHistogram();
      const std::size_t binIndex = component.fixedLambdaBin.value();
      const double lambdaValue = static_cast<double>(binIndex) * lambda.delta;

      std::pair<std::vector<double>, std::vector<double>> dudlambda = lambda.averageDuDlambda();

      std::print(stream, "component {} ({})\n", componentId, component.name);
      std::print(stream, "    lambda-bin index: {} (out of 0-{})\n", binIndex, lambda.numberOfSamplePoints - 1);
      std::print(stream, "    lambda:           {:.6f}\n", lambdaValue);
      for (std::size_t blockIndex = 0; blockIndex < lambda.numberOfBlocks; ++blockIndex)
      {
        // (a block without a sample, or at an end of the path without one outside the blocking pockets, has no
        // average: what the histogram holds for it then is zero, or the average inside the pockets)
        if (!lambda.blockHasDUdlambdaEstimate(blockIndex, binIndex))
        {
          std::print(stream, "        Block[ {:2d}] <dU/dlambda>: no estimate\n", blockIndex);
          continue;
        }
        std::print(stream, "        Block[ {:2d}] <dU/dlambda>: {: .6e} [{}]\n", blockIndex,
                   Units::EnergyToKelvin * lambda.averagedDUdlambda(blockIndex)[binIndex], energyLabel());
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "    <dU/dlambda>: {: .6e} +/- {: .6e} [{}]\n",
                 Units::EnergyToKelvin * dudlambda.first[binIndex], Units::EnergyToKelvin * dudlambda.second[binIndex], energyLabel());
      if (Units::unitSystem != Units::System::ReducedUnits)
        std::print(stream, "    <dU/dlambda>: {: .6e} +/- {: .6e} [kJ/mol]\n",
                   Units::EnergyToKJPerMol * dudlambda.first[binIndex],
                   Units::EnergyToKJPerMol * dudlambda.second[binIndex]);
      if (lambda.pathIsRestricted())
      {
        // a run at lambda = 0 measures what the integral of dU/dlambda over all runs has to be completed with
        std::print(stream, "    fraction outside the blocking pockets: {: .6e} [-]\n",
                   lambda.endSamples(0uz).openFraction());
        // With every sample at an end of the path inside a pocket, the free energy of the pockets has no estimate
        // from this run (-ln 0), and the average of dU/dlambda there is over no molecule outside them. It was
        // written as a free energy of zero next to a fraction of zero, as if there were nothing to add.
        if (!PropertyLambdaProbabilityHistogram::endsAreOpen(lambda.endSamples(0uz), lambda.endSamples(1uz)))
        {
          std::print(stream,
                     "    WARNING: no sample at this end of the path is outside the blocking pockets: the free\n"
                     "             energy of the pockets has no estimate, and <dU/dlambda> above is not that of\n"
                     "             molecules outside them\n");
        }
        else
        {
          std::print(stream, "    add to the integral (blocking pockets): {: .6e} [{}]\n",
                     Units::EnergyToKelvin * lambda.averagedPocketFreeEnergy(system.beta), energyLabel());
          if (Units::unitSystem != Units::System::ReducedUnits)
            std::print(stream, "    add to the integral (blocking pockets): {: .6e} [kJ/mol]\n",
                       Units::EnergyToKJPerMol * lambda.averagedPocketFreeEnergy(system.beta));
        }
      }
      if (const double isolated = isolatedPathEnergy(system, componentId); isolated != 0.0)
      {
        std::print(stream, "    subtract from the integral (isolated charges): {: .6e} [{}]\n",
                   Units::EnergyToKelvin * isolated, energyLabel());
        if (Units::unitSystem != Units::System::ReducedUnits)
          std::print(stream, "    subtract from the integral (isolated charges): {: .6e} [kJ/mol]\n",
                     Units::EnergyToKJPerMol * isolated);
      }
      std::print(stream, "\n");
    }
    ++componentId;
  }
  std::print(stream, "\n\n");

  return stream.str();
}

nlohmann::json ThermodynamicIntegration::jsonThermodynamicIntegrationPoint(const System& system) const
{
  nlohmann::json status;

  for (std::size_t componentId{0}; const Component& component : system.components)
  {
    const std::size_t thisComponent = componentId++;
    if (component.fixedLambdaBin.has_value())
    {
      const PropertyLambdaProbabilityHistogram& lambda = component.fixedLambdaHistogram();
      const std::size_t binIndex = component.fixedLambdaBin.value();

      std::pair<std::vector<double>, std::vector<double>> dudlambda = lambda.averageDuDlambda();

      // (null for a block that has no average: see the text output)
      nlohmann::json blockAverages = nlohmann::json::array();
      for (std::size_t blockIndex = 0; blockIndex < lambda.numberOfBlocks; ++blockIndex)
      {
        if (lambda.blockHasDUdlambdaEstimate(blockIndex, binIndex))
        {
          blockAverages.push_back(Units::EnergyToKelvin * lambda.averagedDUdlambda(blockIndex)[binIndex]);
        }
        else
        {
          blockAverages.push_back(nullptr);
        }
      }

      status[component.name]["lambdaBinIndex"] = binIndex;
      status[component.name]["numberOfLambdaBins"] = lambda.numberOfSamplePoints;
      status[component.name]["lambda"] = static_cast<double>(binIndex) * lambda.delta;
      status[component.name]["blockAverageDUdlambda[K]"] = blockAverages;
      status[component.name]["averageDUdlambda[K]"] = Units::EnergyToKelvin * dudlambda.first[binIndex];
      status[component.name]["confidenceDUdlambda[K]"] = Units::EnergyToKelvin * dudlambda.second[binIndex];
      status[component.name]["averageDUdlambda[kJ/mol]"] = Units::EnergyToKJPerMol * dudlambda.first[binIndex];
      status[component.name]["confidenceDUdlambda[kJ/mol]"] = Units::EnergyToKJPerMol * dudlambda.second[binIndex];
      if (lambda.pathIsRestricted())
      {
        status[component.name]["blockingPockets"]["fractionOutside"] = lambda.endSamples(0uz).openFraction();
        // (no estimate where no sample at an end is outside the pockets, see the text output: null, not zero)
        if (!PropertyLambdaProbabilityHistogram::endsAreOpen(lambda.endSamples(0uz), lambda.endSamples(1uz)))
        {
          status[component.name]["blockingPockets"]["freeEnergy[K]"] = nullptr;
          status[component.name]["blockingPockets"]["freeEnergy[kJ/mol]"] = nullptr;
        }
        else
        {
          status[component.name]["blockingPockets"]["freeEnergy[K]"] =
              Units::EnergyToKelvin * lambda.averagedPocketFreeEnergy(system.beta);
          status[component.name]["blockingPockets"]["freeEnergy[kJ/mol]"] =
              Units::EnergyToKJPerMol * lambda.averagedPocketFreeEnergy(system.beta);
        }
      }
      // (to subtract from the integral of dU/dlambda, see 'isolatedPathEnergy')
      if (const double isolated = isolatedPathEnergy(system, thisComponent); isolated != 0.0)
      {
        status[component.name]["isolatedCharges"]["freeEnergy[K]"] = Units::EnergyToKelvin * isolated;
        status[component.name]["isolatedCharges"]["freeEnergy[kJ/mol]"] = Units::EnergyToKJPerMol * isolated;
      }
    }
  }

  return status;
}
