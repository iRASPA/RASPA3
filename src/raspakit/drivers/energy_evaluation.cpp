module;

module energy_evaluation;

import std;

import component;
import forcefield;
import input_reader;
import json;
import running_energy;
import simulationbox;
import units;
import system;
import interactions_mutual_polarization;

namespace
{
nlohmann::json moleculeCounts(const System& system)
{
  nlohmann::json counts;
  counts["total"] = system.moleculeData.size();
  counts["perComponent"] = nlohmann::json::array();

  for (std::size_t componentId = 0; componentId != system.components.size(); ++componentId)
  {
    counts["perComponent"].push_back({
        {"componentId", componentId},
        {"name", system.components[componentId].name},
        {"total", system.numberOfMoleculesPerComponent.at(componentId)},
        {"integer", system.numberOfIntegerMoleculesPerComponent.at(componentId)},
        {"fractional", system.numberOfFractionalMoleculesPerComponent.at(componentId)},
    });
  }

  return counts;
}

// (the induced energy also in its two parts: the direct polarization of the dipoles in the field of the permanent
// charges, and what their mutual induction adds)
nlohmann::json rawMBXTerms(const std::array<double, 7>& terms, double direct)
{
  return {
      {"oneBody (1B)", terms[0]},          {"twoBody (2B)", terms[1]},      {"threeBody (3B)", terms[2]},
      {"fourBody (4B)", terms[3]},         {"dispersion", terms[4]},        {"permanentElectrostatics", terms[5]},
      {"inducedElectrostatics", terms[6]}, {"directPolarization", direct}, {"mutualInduction", terms[6] - direct},
  };
}
}  // namespace

EnergyEvaluation::EnergyEvaluation(const InputReader& inputReader)
    : systems(inputReader.systems), restartFromBinary(inputReader.restartFromBinary)
{
}

void EnergyEvaluation::run()
{
  if (restartFromBinary)
  {
    throw std::runtime_error(
        "[EnergyEvaluation]: RestartFromBinary is not supported for a one-shot energy evaluation; "
        "use the configured JSON restart coordinates instead");
  }

  for (std::size_t systemId = 0; systemId != systems.size(); ++systemId)
  {
    const System& system = systems[systemId];
    InputReader::validateElectrostatics(system, InputReader::SimulationType::EnergyEvaluation);
    const bool hasFractionalConfiguration =
        std::ranges::any_of(system.components, [](const Component& component)
                            { return component.hasFractionalMolecule || component.fixedLambdaBin.has_value(); }) ||
        std::ranges::any_of(system.numberOfFractionalMoleculesPerComponent,
                            [](std::size_t count) { return count != 0uz; });
    if (hasFractionalConfiguration)
    {
      throw std::runtime_error(
          std::format("[EnergyEvaluation]: system {} contains a CFCMC or fixed-lambda fractional molecule; "
                      "the coordinate JSON format does not store lambda/scaling state, so only integer-molecule "
                      "snapshots can be evaluated safely",
                      systemId));
    }
  }

  std::error_code directoryError;
  std::filesystem::create_directories("output", directoryError);
  if (directoryError)
  {
    throw std::runtime_error(
        std::format("[EnergyEvaluation]: could not create output directory: {}", directoryError.message()));
  }

  nlohmann::json output{
      {"simulationType", "EnergyEvaluation"},
      {"systems", nlohmann::json::array()},
  };

  for (std::size_t systemId = 0; systemId != systems.size(); ++systemId)
  {
    // All evaluator-specific initialization is intentionally confined to the owned copy.
    System& system = systems[systemId];
    // (a system changed after it was made, through the library, is held to what MBX supports as well)
    system.validateMBX();
    system.forceField.initializeAutomaticCutOff(system.simulationBox);
    system.forceField.initializeEwaldParameters(system.simulationBox);
    if (system.forceField.phastMBD || system.forceField.phastMutualPolarization)
    {
      if (systems.size() != 1uz)
        throw std::runtime_error("[EnergyEvaluation]: PHAST requires one fixed-cell system");
      system.validatePHASTConfiguration(false, "[EnergyEvaluation]");
      system.checkMinimumImageCutOffs();
    }
    system.createExternalFieldInterpolationGrid(std::cout, systemId);
    system.createFrameworkInterpolationGrids(std::cout);
    system.precomputeTotalRigidEnergy();

    std::array<double, 7> mbxTerms{};
    const RunningEnergy energy =
        system.usesMBX() ? system.computeTotalEnergies(std::span<double>(mbxTerms)) : system.computeTotalEnergies();

    std::print(std::cout, "Energy evaluation for system {}\n{}", systemId, energy.printMC());

    nlohmann::json systemOutput{
        {"systemId", systemId},
        {"model", system.usesMBX() ? "MBX" : "Classical"},
        {"simulationBox", system.simulationBox.jsonStatus()},
        {"moleculeCounts", moleculeCounts(system)},
        {"energy", energy.jsonMC()},
    };

    if (system.usesMBX())
    {
      systemOutput["mbxRawEnergyTerms [kcal/mol]"] = rawMBXTerms(mbxTerms, system.mbxDirectPolarization());
      systemOutput["mbxMutualInduction"] = system.mbx.mutualInduction;
      if (system.mbx.flexibleWater &&
          (system.mbx.gpuFlexibleWaterPressureVirial || std::getenv("RASPA_MBX_TRACE_FLEX_VIRIAL") != nullptr))
      {
        system.updateMolecularPressureForMC();
        const double excess =
            system.mbx.currentIsotropicExcessPressure.value_or(system.currentExcessPressureTensor.trace() / 3.0);
        systemOutput["flexibleWaterExcessPressure [bar]"] = excess * Units::PressureConversionFactor * 1.e-5;
        systemOutput["pressureEstimator"] = system.mbxPressureEstimator();
        systemOutput["pressureSampleBackend"] = system.mbx.lastFlexiblePressureBackend;
        if (system.mbx.gpuFlexibleWaterPressureVirial && std::getenv("RASPA_MBX_TRACE_FLEX_VIRIAL") != nullptr)
        {
          system.updateMolecularPressureForMC(5.e-6);
          systemOutput["flexibleWaterExcessPressure halfStep [bar]"] =
              *system.mbx.currentIsotropicExcessPressure * Units::PressureConversionFactor * 1.e-5;
          systemOutput["pressureSampleBackend halfStep"] = system.mbx.lastFlexiblePressureBackend;
        }
      }
      systemOutput["MBXFlexibleWater"] = system.mbx.flexibleWater;
      if (system.mbx.flexibleWater)
        systemOutput["MBXGPUFlexibleWaterElectrostatics"] = system.mbx.gpuFlexibleWaterElectrostatics;
      systemOutput["mbxEnergyConvention"] =
          system.mbx.flexibleWater
              ? "The MB-pol total includes the intramolecular one-body deformation energy."
              : "The raw MBX one-body (1B) term is reported here but excluded from the RASPA-MBX total energy.";
    }

    if (system.forceField.computePolarization)
    {
      systemOutput["polarizationModel"] = system.forceField.mutualPolarization() ? "Mutual" : "Direct";
      if (system.forceField.mutualPolarization())
      {
        Interactions::Polarization::Statistics pcg;
        pcg.addLastSolve();
        systemOutput["mutualPolarization"] = {{"iterations", pcg.iterations},
                                              {"relativeResidual", pcg.lastRelativeResidual}};
      }
    }
    output["systems"].push_back(std::move(systemOutput));
  }

  const std::filesystem::path outputPath{"output/energy_evaluation.json"};
  std::ofstream stream(outputPath, std::ios::out | std::ios::trunc);
  if (!stream)
  {
    throw std::runtime_error(std::format("[EnergyEvaluation]: could not open '{}' for writing", outputPath.string()));
  }

  stream << output.dump(2) << '\n';
  stream.flush();
  if (!stream)
  {
    throw std::runtime_error(std::format("[EnergyEvaluation]: failed while writing '{}'", outputPath.string()));
  }
}
