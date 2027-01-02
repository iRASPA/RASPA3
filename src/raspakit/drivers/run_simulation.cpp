module;

module run_simulation;

import std;
import json;
import minimization_cell_layout;
import system;
import forcefield;
import interactions_phast;
import mbx_restart;
import energy_evaluation;

import archive;
import threadpool;
import input_reader;
import monte_carlo;
import monte_carlo_transition_matrix;
import molecular_dynamics;
import minimization;
import thermodynamic_integration;
import parallel_thermodynamic_integration;
import parallel_tempering;
import parallel_tempering_molecular_dynamics;
import molecular_dynamics_spatial_decomposition;
import hyper_parallel_tempering;
import reweighted_histogram;
import parallel_tmmc;
import nldft;
import dctst;
import dctst_free_energy;
import polymerization;

void applyEnergyBiasRestartOverrides(std::span<System> systems, std::span<const EnergyBiasRestartOverride> overrides,
                                     bool replicasOfOneInput)
{
  for (std::size_t idx = 0; idx < systems.size(); ++idx)
  {
    System& system = systems[idx];
    const std::size_t inputId = (replicasOfOneInput && overrides.size() == 1uz) ? 0uz : idx;
    if (inputId >= overrides.size()) continue;
    const EnergyBiasRestartOverride& eb = overrides[inputId];
    if (eb.specified)
    {
      system.energyBiasSettings = eb.settings;
      system.energyBiasInputSpecified = true;
    }
    for (std::size_t compIdx = 0;
         compIdx < std::min(system.componentEnergyBiasEnabled.size(), eb.componentEnabled.size()); ++compIdx)
    {
      if (eb.componentEnabled[compIdx].has_value())
      {
        system.componentEnergyBiasEnabled[compIdx] = eb.componentEnabled[compIdx];
      }
    }
  }
}

void runSimulation(InputReader& inputReader)
{
  if (inputReader.simulationType == InputReader::SimulationType::ParallelTMMC && inputReader.jointTMMCWalkers)
    return ParallelTMMC::runJoint(inputReader);

  auto& pool = ThreadPool::ThreadPool<ThreadPool::details::default_function_type>::instance();
  pool.init(inputReader.numberOfThreads, inputReader.threadingType);

  // The device of the multiple-try CBMC grower is a property of the machine running the job, not of the state: it
  // is not stored in a binary restart (a resumed run may lack the device), and the systems read from one come back
  // with the default. The choice of the input the run was started with is put back after reading.
  const std::span<const System> inputSystems =
      inputReader.restartFromBinary ? std::span<const System>(inputReader.systems) : std::span<const System>{};
  std::vector<EnergyBiasRestartOverride> energyBiasOverrides;
  energyBiasOverrides.reserve(inputSystems.size());
  for (const System& system : inputSystems)
  {
    energyBiasOverrides.push_back(
        {system.energyBiasSettings, system.energyBiasInputSpecified, system.componentEnergyBiasEnabled});
  }
  const MBXRestart mbxRestart(inputSystems, inputReader.simulationType == InputReader::SimulationType::MonteCarlo,
                              inputReader.simulationType == InputReader::SimulationType::MonteCarloTransitionMatrix);
  // 'replicasOfOneInput': the systems of the driver are the replicas (walkers, windows) that it made of the one
  // system of the input. The settings of the energy bias in the input of the continued run were given to the system
  // of the same index only, which for these drivers is the first replica: the others went on with the settings of
  // the checkpoint, and where the input turned the bias on or changed its map, the replicas of one run proposed
  // their insertions in different ways. The one system of the input stands for all of them.
  auto applyInputDevice = [&](std::vector<System>& systems, bool replicasOfOneInput = false)
  {
    applyEnergyBiasRestartOverrides(systems, energyBiasOverrides, replicasOfOneInput);
    for (std::size_t idx = 0; idx < systems.size(); ++idx)
    {
      System& system = systems[idx];
      system.cbmcDevice = inputReader.cbmcDevice;
      if (idx < inputReader.phastGPUOverrides.size() && inputReader.phastGPUOverrides[idx].has_value())
      {
        system.forceField.phastGPU = *inputReader.phastGPUOverrides[idx];
        if (system.forceField.phastGPU && !(system.forceField.phastMBD || system.forceField.phastMutualPolarization))
          throw std::runtime_error("[Input reader]: PHASTGPU requires PHASTMBD or PHASTMutualPolarization");
      }
      if (system.forceField.phastMBD || system.forceField.phastMutualPolarization)
      {
        if (systems.size() != 1uz || inputReader.simulationType != InputReader::SimulationType::MonteCarlo)
          throw std::runtime_error("[Input reader]: PHAST binary restart requires a single-system MonteCarlo run");
        system.validatePHASTConfiguration(true, "[Input reader]");
        system.checkMinimumImageCutOffs();
      }
    }
  };
  auto applyInputDevices = [&](std::vector<System>& systems, bool replicasOfOneInput = false)
  {
    mbxRestart.apply(systems);
    applyInputDevice(systems, replicasOfOneInput);
  };

  switch (inputReader.simulationType)
  {
    case InputReader::SimulationType::EnergyEvaluation:
    {
      EnergyEvaluation evaluation(inputReader);
      evaluation.run();
      reportMBXStatistics(evaluation.systems);
      break;
    }
    case InputReader::SimulationType::MonteCarlo:
    {
      MonteCarlo mc(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(mc, inputReader.restartFromBinaryFileName);
        mbxRestart.apply(mc.systems, mc.mbxBlockClock, inputReader.mbxBlockWasteRecycling);
        if (inputReader.trackMBXInductionFraction.has_value())
          mc.inductionFraction.enabled = *inputReader.trackMBXInductionFraction;
        applyInputDevice(mc.systems);
        // the output files are opened in append mode (the header is already in the file), and
        // the interpolation grids are not stored in the restart file and must be rebuilt
        mc.createOutputFiles();
        mc.createInterpolationGrids();
      }

      mc.run();
      reportMBXStatistics(mc.systems);
      break;
    }
    case InputReader::SimulationType::MonteCarloTransitionMatrix:
    {
      MonteCarloTransitionMatrix mc(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(mc, inputReader.restartFromBinaryFileName);
        applyInputDevices(mc.systems);
        // the resumed stage jumps past setup(), so the output streams must exist, and the
        // interpolation grids are not stored in the restart file and must be rebuilt
        mc.createOutputFiles(true);
        mc.createInterpolationGrids();
      }
      mc.run();
      reportMBXStatistics(mc.systems);
      break;
    }
    case InputReader::SimulationType::MolecularDynamics:
    {
      MolecularDynamics md(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(md, inputReader.restartFromBinaryFileName);
        applyInputDevices(md.systems);
        md.createOutputFiles();
        // the grids are not stored in the restart file and must be rebuilt
        md.createInterpolationGrids();
      }

      md.run();
      break;
    }
    case InputReader::SimulationType::Minimization:
    {
      Minimization minimization(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(minimization, inputReader.restartFromBinaryFileName);
        applyInputDevices(minimization.systems);
        for (const System& system : minimization.systems)
          if (system.usesMBX()) system.checkMinimumImageCutOffs();
      }
      minimization.run();
      break;
    }
    case InputReader::SimulationType::ThermodynamicIntegration:
    {
      // this driver has no restart file format: continuing from scratch without a word would look like a resume
      if (inputReader.restartFromBinary)
      {
        throw std::runtime_error("[Input reader]: 'ThermodynamicIntegration' does not support 'RestartFromBinary'\n");
      }
      ThermodynamicIntegration ti(inputReader);
      ti.run();
      break;
    }
    case InputReader::SimulationType::ParallelThermodynamicIntegration:
    {
      ParallelThermodynamicIntegration parallel_ti(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(parallel_ti, inputReader.restartFromBinaryFileName);
        applyInputDevices(parallel_ti.systems, true);
      }
      parallel_ti.run();
      break;
    }
    case InputReader::SimulationType::ParallelTempering:
    {
      ParallelTempering parallel_tempering(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(parallel_tempering, inputReader.restartFromBinaryFileName);
        applyInputDevices(parallel_tempering.systems, true);
      }
      parallel_tempering.run();
      break;
    }
    case InputReader::SimulationType::ParallelTemperingMolecularDynamics:
    {
      ParallelTemperingMolecularDynamics parallel_tempering_md(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(parallel_tempering_md, inputReader.restartFromBinaryFileName);
        applyInputDevices(parallel_tempering_md.systems, true);
      }
      parallel_tempering_md.run();
      break;
    }
    case InputReader::SimulationType::MolecularDynamicsSpatialDecomposition:
    {
      MolecularDynamicsSpatialDecomposition md(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(md, inputReader.restartFromBinaryFileName);
        applyInputDevices(md.systems);
        md.createOutputFiles();
        // the force engines are not stored in the restart file; the resumed stage rebuilds them
      }
      md.run();
      break;
    }
    case InputReader::SimulationType::HyperParallelTempering:
    {
      HyperParallelTempering hyper_parallel_tempering(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(hyper_parallel_tempering, inputReader.restartFromBinaryFileName);
        applyInputDevices(hyper_parallel_tempering.systems, true);
      }
      hyper_parallel_tempering.run();
      break;
    }
    case InputReader::SimulationType::ReweightedHistogram:
    {
      ReweightedHistogram reweighted_histogram(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(reweighted_histogram, inputReader.restartFromBinaryFileName);
        // The archive restores the original schedule. An explicit NumberOfThreads
        // in the restart input overrides only the worker count.
        if (inputReader.wham.threads) reweighted_histogram.wham.threads = inputReader.wham.threads;
        applyInputDevices(reweighted_histogram.systems, true);
      }
      reweighted_histogram.run();
      break;
    }
    case InputReader::SimulationType::ParallelTMMC:
    {
      ParallelTMMC parallel_tmmc(inputReader);
      if (inputReader.restartFromBinary)
      {
        // An equilibration that ran into its limit can go on with a larger one, and a production that finds its range
        // too low goes back to equilibration within these limits.
        const std::size_t equilibration = parallel_tmmc.numberOfEquilibrationCycles;
        const std::size_t production = parallel_tmmc.numberOfProductionCycles;
        readBinaryRestartFile(parallel_tmmc, inputReader.restartFromBinaryFileName);
        parallel_tmmc.raiseLimits(equilibration, production);
        applyInputDevices(parallel_tmmc.systems, true);
      }
      // Preparation can use the general pool. During sampling the walker
      // scheduler owns the thread budget, including for framework CBMC.
      pool.init(1uz, ThreadPool::ThreadingType::Serial);
      parallel_tmmc.run();
      break;
    }
    case InputReader::SimulationType::NLDFT:
    {
      if (inputReader.restartFromBinary)
      {
        throw std::runtime_error("[Input reader]: 'NLDFT' does not support 'RestartFromBinary'\n");
      }
      NLDFT nldft(inputReader);
      nldft.run();
      break;
    }
    case InputReader::SimulationType::DynamicallyCorrectedTST:
    {
      if (inputReader.restartFromBinary)
      {
        throw std::runtime_error("[Input reader]: 'DynamicallyCorrectedTST' does not support 'RestartFromBinary'\n");
      }
      DynamicallyCorrectedTST dctst(inputReader);
      dctst.run();
      break;
    }
    case InputReader::SimulationType::DynamicallyCorrectedTSTFreeEnergy:
    {
      if (inputReader.restartFromBinary)
      {
        throw std::runtime_error(
            "[Input reader]: 'DynamicallyCorrectedTSTFreeEnergy' does not support 'RestartFromBinary'\n");
      }
      DynamicallyCorrectedTSTFreeEnergy dctst(inputReader);
      dctst.run();
      break;
    }
    case InputReader::SimulationType::Polymerization:
    {
      Polymerization polymerization(inputReader);
      if (inputReader.restartFromBinary)
      {
        readBinaryRestartFile(polymerization, inputReader.restartFromBinaryFileName);
        applyInputDevices(polymerization.md.systems);
        polymerization.createOutputFiles();
      }
      polymerization.run();
      break;
    }
    default:
      break;
  }
}
