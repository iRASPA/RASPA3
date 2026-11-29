module;

module system_preparation;

import std;

import component;
import system;
import ideal_gas_reference;

void Preparation::prepareConformations(System& system)
{
  // the CBMC ideal-gas conformation reservoirs are Boltzmann samples at the system temperature
  system.buildConformationReservoirs();
  // so is the recoil-growth openness reference; after the reservoirs, which its grows start from
  system.buildRecoilReferenceConformations();
}

void Preparation::prepareSystems(std::span<System> systems, const IdealGasSettings& idealGas)
{
  prepareIdealGasRosenbluthWeights(systems, idealGas);
}

void Preparation::prepareStatePoint(System& system, const IdealGasSettings& idealGas)
{
  prepareConformations(system);
  prepareIdealGasRosenbluthWeights(std::span<System>(&system, 1uz), idealGas);
}

std::vector<std::vector<double>> Preparation::prepareReplicas(std::span<System> systems,
                                                             const ReplicaSettings& settings)
{
  for (System& system : systems) prepareConformations(system);

  if (settings.acrossTemperatures)
  {
    return prepareIdealGasReferences(systems, settings.ladderTemperatures, settings.otherTemperatures,
                                     settings.idealGas);
  }

  // each replica has a Hamiltonian of its own: its weight is that of its own molecules
  prepareIdealGasEnergies(systems, settings.ladderTemperatures);
  // One weight that was given for the one declared system is that of one temperature and one Hamiltonian: a
  // flexible molecule that is grown or probed against its ideal gas on replicas at several temperatures, or whose
  // own Hamiltonian is scaled differently by solute tempering, has another weight on each (it was used on all).
  if (!settings.ladderTemperatures.empty() && !systems.empty())
  {
    const System& first = systems.front();
    for (std::size_t componentId = 0; componentId < first.components.size(); ++componentId)
    {
      const Component& reference = first.components[componentId];
      if (!reference.idealGasRosenbluthWeight.has_value() || reference.idealGasRosenbluthWeightEstimate.has_value())
      {
        continue;
      }
      if (!needsIdealGasRosenbluthWeight(first, componentId)) continue;
      const bool severalStates = std::ranges::any_of(
          systems,
          [&](const System& system)
          {
            return system.temperature != first.temperature ||
                   (system.soluteTemperingComponent == componentId &&
                    system.soluteTemperingLambda != first.soluteTemperingLambda) ||
                   (first.soluteTemperingComponent == componentId &&
                    system.soluteTemperingLambda != first.soluteTemperingLambda);
          });
      if (severalStates)
      {
        throw std::runtime_error(std::format(
            "[Ideal-gas reference]: the 'IdealGasRosenbluthWeight' of the flexible component '{}' is one number for "
            "replicas at several temperatures or solute-tempering scalings; it depends on both: leave it out to have "
            "it computed for each replica\n",
            reference.name));
      }
    }
  }
  prepareIdealGasRosenbluthWeights(systems, settings.idealGas);
  const std::size_t numberOfComponents = systems.empty() ? 0uz : systems.front().components.size();
  return std::vector<std::vector<double>>(numberOfComponents,
                                          std::vector<double>(settings.otherTemperatures.size(), 0.0));
}
