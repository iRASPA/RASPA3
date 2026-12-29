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
  // The list of weights that was given for the ladder, one value per replica. Only the replicas that are compared
  // across temperatures took it ('prepareIdealGasReferences'): here, for the scaled Hamiltonians of solute
  // tempering, the list was not looked at, neither its length nor its values, and every replica ran with a weight
  // that was computed instead (which for a rigid molecule that is exchanged or probed is none, a shift of its
  // chemical potential by the logarithm of the weight that was given). The replicas are in the order of the
  // ladder, and take the value of their own place: by the temperature, as across temperatures, would give the
  // replicas of one temperature and several scalings all the first.
  if (!settings.ladderTemperatures.empty())
  {
    for (std::size_t replicaId = 0; replicaId < systems.size(); ++replicaId)
    {
      for (Component& component : systems[replicaId].components)
      {
        const std::vector<double>& ladder = component.idealGasRosenbluthWeightLadder;
        if (ladder.empty()) continue;
        if (ladder.size() != settings.ladderTemperatures.size() || ladder.size() != systems.size())
        {
          throw std::runtime_error(std::format(
              "[Ideal-gas reference]: component '{}' has {} values of 'IdealGasRosenbluthWeight' for {} replicas; "
              "give one per replica (or a single number for a rigid molecule)\n",
              component.name, ladder.size(), systems.size()));
        }
        const double weight = ladder[replicaId];
        if (!(weight > 0.0))
        {
          throw std::runtime_error(std::format(
              "[Ideal-gas reference]: the 'IdealGasRosenbluthWeight' of component '{}' of replica {} must be "
              "positive\n",
              component.name, replicaId));
        }
        component.idealGasRosenbluthWeight = weight;
        component.idealGasRosenbluthWeightEstimate.reset();
      }
    }
  }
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
      // (a list has a value for each replica, set above)
      if (!reference.idealGasRosenbluthWeightLadder.empty()) continue;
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
