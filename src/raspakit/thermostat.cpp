module;

module thermostat;

import std;

import archive;
import finite_value;
import units;
import randomnumbers;

Thermostat::Thermostat(double temperature, double timeStep, 
                       std::size_t translationalDegreesOfFreedom, std::size_t rotationalDegreesOfFreedom,
                       std::size_t thermostatChainLength, std::size_t numberOfYoshidaSuzukiSteps,
                       double timeScaleParameterThermostat)
    : temperature(temperature),
      timeStep(timeStep),
      translationalDegreesOfFreedom(translationalDegreesOfFreedom),
      rotationalDegreesOfFreedom(rotationalDegreesOfFreedom),
      thermostatChainLength(thermostatChainLength),
      numberOfYoshidaSuzukiSteps(numberOfYoshidaSuzukiSteps),
      timeScaleParameterThermostat(timeScaleParameterThermostat),
      thermostatDegreesOfFreedomTranslation(thermostatChainLength),
      thermostatForceTranslation(thermostatChainLength),
      thermostatVelocityTranslation(thermostatChainLength),
      thermostatPositionTranslation(thermostatChainLength),
      thermostatMassTranslation(thermostatChainLength),
      thermostatDegreesOfFreedomRotation(thermostatChainLength),
      thermostatForceRotation(thermostatChainLength),
      thermostatVelocityRotation(thermostatChainLength),
      thermostatPositionRotation(thermostatChainLength),
      thermostatMassRotation(thermostatChainLength),
      w(numberOfYoshidaSuzukiSteps)
{
  // a chain of no thermostats has no first one to couple to the particles: its arrays were indexed at 0 and the sweeps
  // ran to M - 1 = the largest size_t (the input reader refuses it; a thermostat built in code is held here)
  if (thermostatChainLength == 0)
  {
    throw std::runtime_error("Thermostat: the chain length must be at least 1\n");
  }
  // the chain masses scale with the time-scale squared: zero gives massless thermostats and a division by zero on
  // the first step, a negative one the same masses with a meaningless sign
  if (!isFiniteValue(timeScaleParameterThermostat) || !(timeScaleParameterThermostat > 0.0))
  {
    throw std::runtime_error("Thermostat: the time-scale parameter must be a finite positive number\n");
  }
  setYoshidaSuzukiWeights();
}

void Thermostat::setYoshidaSuzukiWeights()
{
  w.assign(numberOfYoshidaSuzukiSteps, 0.0);
  switch (numberOfYoshidaSuzukiSteps)
  {
    case 1:
      w[0] = 1.0;
      break;
    case 3:
      w[0] = 1.0 / (2.0 - std::pow(2.0, 1.0 / 3.0));
      w[1] = 1.0 - 2.0 * w[0];
      w[2] = w[0];
      break;
    case 5:
      w[0] = 1.0 / (4.0 - std::pow(4.0, 1.0 / 3.0));
      w[1] = w[0];
      w[2] = 1.0 - 4.0 * w[0];
      w[3] = w[0];
      w[4] = w[0];
      break;
    case 7:
      w[0] = 0.784513610477560;
      w[1] = 0.235573213359357;
      w[2] = -1.17767998417887;
      w[3] = 1.0 - 2.0 * (w[0] + w[1] + w[2]);
      w[4] = -1.17767998417887;
      w[5] = 0.235573213359357;
      w[6] = 0.784513610477560;
      break;
    case 9:
      w[0] = 0.192;
      w[1] = 0.554910818409783619692725006662999;
      w[2] = 0.124659619941888644216504240951585;
      w[3] = -0.843182063596933505315033808282941;
      w[4] = 1.0 - 2.0 * (w[0] + w[1] + w[2] + w[3]);
      w[5] = -0.843182063596933505315033808282941;
      w[6] = 0.124659619941888644216504240951585;
      w[7] = 0.554910818409783619692725006662999;
      w[8] = 0.192;
      break;
    default:
      throw std::runtime_error(std::format("Error: Yoshida-Suzuki-steps should be: 1,3,5,7 or 9\n"));
      break;
  }
}

void Thermostat::refreshDegreesOfFreedom(std::size_t newTranslationalDegreesOfFreedom,
                                         std::size_t newRotationalDegreesOfFreedom,
                                         std::size_t newTranslationalCenterOfMassConstraint)
{
  translationalDegreesOfFreedom = newTranslationalDegreesOfFreedom;
  rotationalDegreesOfFreedom = newRotationalDegreesOfFreedom;
  translationalCenterOfMassConstraint =
      std::min(newTranslationalCenterOfMassConstraint, newTranslationalDegreesOfFreedom);
  const std::size_t effectiveTranslationalDegreesOfFreedom =
      translationalDegreesOfFreedom - translationalCenterOfMassConstraint;

  // a default-built thermostat has no chain: its first element was written all the same
  if (thermostatChainLength == 0 || thermostatMassTranslation.size() != thermostatChainLength ||
      thermostatMassRotation.size() != thermostatChainLength)
  {
    throw std::runtime_error("Thermostat: the thermostat has no chain (it was built without settings)\n");
  }

  // The masses of the first chain elements follow the number of degrees of freedom, Q_0 = N_f k_B T tau^2, and
  // their velocities are distributed as exp(-Q_0 v_0^2 / (2 k_B T)). A move that changes N_f on configurational
  // grounds alone (an insertion or deletion between two stretches of dynamics) keeps that distribution only if it
  // keeps Q_0 v_0^2: the velocity goes with sqrt(Q_old / Q_new). Left as it was, the kinetic energy of the element
  // jumped with the mass (by N_f' / N_f), heat that the chain passed on to the particles. This holds through a
  // box that has no degrees of freedom for a while as well (the mass of one stands in there, and Q_0 v_0^2 is what
  // comes back out), and makes the force on the second element below that of a canonical first one.
  const double oldMassTranslation = thermostatMassTranslation[0];
  const double oldMassRotation = thermostatMassRotation[0];

  thermostatDegreesOfFreedomTranslation[0] =
      static_cast<double>(effectiveTranslationalDegreesOfFreedom) * Units::KB * temperature;
  for (std::size_t i = 1; i != thermostatChainLength; ++i)
  {
    thermostatDegreesOfFreedomTranslation[i] = Units::KB * temperature;
  }

  for (std::size_t i = 0; i != thermostatChainLength; ++i)
  {
    thermostatMassTranslation[i] =
        thermostatDegreesOfFreedomTranslation[i] > 0.0
            ? thermostatDegreesOfFreedomTranslation[i] * timeScaleParameterThermostat * timeScaleParameterThermostat
            : 1.0;
  }

  thermostatDegreesOfFreedomRotation[0] = static_cast<double>(rotationalDegreesOfFreedom) * Units::KB * temperature;
  for (std::size_t i = 1; i != thermostatChainLength; ++i)
  {
    thermostatDegreesOfFreedomRotation[i] = Units::KB * temperature;
  }

  for (std::size_t i = 0; i != thermostatChainLength; ++i)
  {
    thermostatMassRotation[i] =
        thermostatDegreesOfFreedomRotation[i] > 0.0
            ? thermostatDegreesOfFreedomRotation[i] * timeScaleParameterThermostat * timeScaleParameterThermostat
            : 1.0;
  }

  if (oldMassTranslation > 0.0 && thermostatMassTranslation[0] != oldMassTranslation)
  {
    thermostatVelocityTranslation[0] *= std::sqrt(oldMassTranslation / thermostatMassTranslation[0]);
  }
  if (oldMassRotation > 0.0 && thermostatMassRotation[0] != oldMassRotation)
  {
    thermostatVelocityRotation[0] *= std::sqrt(oldMassRotation / thermostatMassRotation[0]);
  }

  // The forces on the chain beyond the first, G_k = (Q_(k-1) v_(k-1)^2 - k_B T) / Q_k, are carried from one sweep to
  // the next, and the first inward half step applies them before they are formed again: with the masses of new
  // degrees of freedom (a molecule inserted or deleted, a polymer bond) they are formed anew here, not left those of
  // the old masses. (G_0 is formed from the kinetic energy at the start of each sweep.)
  for (std::size_t k = 1; k < thermostatChainLength; ++k)
  {
    thermostatForceTranslation[k] = (thermostatMassTranslation[k - 1] * thermostatVelocityTranslation[k - 1] *
                                         thermostatVelocityTranslation[k - 1] -
                                     thermostatDegreesOfFreedomTranslation[k]) /
                                    thermostatMassTranslation[k];
    thermostatForceRotation[k] =
        (thermostatMassRotation[k - 1] * thermostatVelocityRotation[k - 1] * thermostatVelocityRotation[k - 1] -
         thermostatDegreesOfFreedomRotation[k]) /
        thermostatMassRotation[k];
  }
}

void Thermostat::initialize(RandomNumber &random)
{
  if (isLangevin())
  {
    // its own stream of random numbers, so that the kicks do not depend on what else draws from the driver's
    langevinRandom = RandomNumber(static_cast<std::size_t>(random.uniform() * 9007199254740992.0));
    langevinHeat = 0.0;
  }
  refreshDegreesOfFreedom(translationalDegreesOfFreedom, rotationalDegreesOfFreedom,
                          translationalCenterOfMassConstraint);
  const std::size_t effectiveTranslationalDegreesOfFreedom =
      translationalDegreesOfFreedom - translationalCenterOfMassConstraint;

  // The chain momenta p_i = Q_i v_i are canonically distributed, exp(-p_i^2 / (2 Q_i k_B T)), so every chain
  // velocity is Gaussian with variance k_B T / Q_i (independent of the number of particle degrees of freedom).
  // (A box with degrees of freedom that the centre-of-mass constraint all takes away has nothing to thermostat and
  // nothing to come: its chain stays at rest.)
  // (An empty box, which an open ensemble may start from, has no degrees of freedom yet: its chains are drawn all
  // the same, with the stand-in mass of the first element, and 'refreshDegreesOfFreedom' carries Q_0 v_0^2 over to
  // the mass of the molecules that come. Set to zero, every chain element started at rest once they did.)
  const double kT = Units::KB * temperature;
  const bool emptyBox = translationalDegreesOfFreedom == 0 && rotationalDegreesOfFreedom == 0;
  for (std::size_t i = 0; i != thermostatChainLength; ++i)
  {
    thermostatVelocityTranslation[i] = (effectiveTranslationalDegreesOfFreedom == 0 && !emptyBox)
                                           ? 0.0
                                           : random.Gaussian() * std::sqrt(kT / thermostatMassTranslation[i]);

    thermostatVelocityRotation[i] = (rotationalDegreesOfFreedom == 0 && !emptyBox)
                                        ? 0.0
                                        : random.Gaussian() * std::sqrt(kT / thermostatMassRotation[i]);
  }

  // The first (inward) Yoshida-Suzuki sweep of 'NoseHooverNVT' propagates every chain element with the forces
  // of the preceding sweep; the forces on the elements 1..M-1 follow from the chain velocities drawn above.
  // (The force on element 0 needs the particle kinetic energy and is set on entry of 'NoseHooverNVT'.)
  for (std::size_t i = 1; i < thermostatChainLength; ++i)
  {
    thermostatForceTranslation[i] =
        (thermostatMassTranslation[i - 1] * thermostatVelocityTranslation[i - 1] * thermostatVelocityTranslation[i - 1] -
         thermostatDegreesOfFreedomTranslation[i]) /
        thermostatMassTranslation[i];
    thermostatForceRotation[i] =
        (thermostatMassRotation[i - 1] * thermostatVelocityRotation[i - 1] * thermostatVelocityRotation[i - 1] -
         thermostatDegreesOfFreedomRotation[i]) /
        thermostatMassRotation[i];
  }
}

std::pair<double, double> Thermostat::NoseHooverNVT(double UKineticTranslation, double UKineticRotation)
{
  // the Langevin thermostat acts on the velocities itself ('Integrators::langevinVelocityStep'): no scaling
  if (isLangevin()) return {1.0, 1.0};

  double AA;

  std::size_t M = thermostatChainLength;
  std::size_t nc = numberOfRespaSteps;
  std::size_t nyosh = numberOfYoshidaSuzukiSteps;

  // The chain only acts when there are particle degrees of freedom left after the centre-of-mass constraint
  // (a single molecule with a constrained centre of mass has none; integrating the chain against g_0 = 0 would
  // let the chain run away and leak into the conserved quantity).
  double scale_translation = 1.0;
  if (translationalDegreesOfFreedom > translationalCenterOfMassConstraint)
  {
    thermostatForceTranslation[0] =
        (2.0 * UKineticTranslation - thermostatDegreesOfFreedomTranslation[0]) / thermostatMassTranslation[0];

    for (std::size_t i = 0; i < nc; i++)
    {
      for (std::size_t j = 0; j < nyosh; j++)
      {
        thermostatVelocityTranslation[M - 1] +=
            thermostatForceTranslation[M - 1] * w[j] * timeStep / (4.0 * static_cast<double>(nc));

        for (std::size_t k = 0; k < M - 1; k++)
        {
          AA = std::exp(-(w[j] * timeStep / (8.0 * static_cast<double>(nc))) * thermostatVelocityTranslation[M - k - 1]);
          thermostatVelocityTranslation[M - k - 2] =
              thermostatVelocityTranslation[M - k - 2] * AA * AA +
              thermostatForceTranslation[M - k - 2] * AA * w[j] * timeStep / (4.0 * static_cast<double>(nc));
        }

        AA = std::exp(-(w[j] * timeStep / (2.0 * static_cast<double>(nc))) * thermostatVelocityTranslation[0]);
        scale_translation *= AA;
        thermostatForceTranslation[0] = (scale_translation * scale_translation * 2.0 * UKineticTranslation -
                                         thermostatDegreesOfFreedomTranslation[0]) /
                                        thermostatMassTranslation[0];

        for (std::size_t k = 0; k < M; k++)
        {
          thermostatPositionTranslation[k] +=
              thermostatVelocityTranslation[k] * w[j] * timeStep / (2.0 * static_cast<double>(nc));
        }

        for (std::size_t k = 0; k < M - 1; k++)
        {
          AA = std::exp(-(w[j] * timeStep / (8.0 * static_cast<double>(nc))) * thermostatVelocityTranslation[k + 1]);
          thermostatVelocityTranslation[k] =
              thermostatVelocityTranslation[k] * AA * AA +
              thermostatForceTranslation[k] * AA * (w[j] * timeStep / (4.0 * static_cast<double>(nc)));

          thermostatForceTranslation[k + 1] =
              (thermostatMassTranslation[k] * thermostatVelocityTranslation[k] * thermostatVelocityTranslation[k] -
               thermostatDegreesOfFreedomTranslation[k + 1]) /
              thermostatMassTranslation[k + 1];
        }
        thermostatVelocityTranslation[M - 1] +=
            thermostatForceTranslation[M - 1] * w[j] * timeStep / (4.0 * static_cast<double>(nc));
      }
    }
  }

  double scale_rotation = 1.0;
  if (rotationalDegreesOfFreedom > 0)
  {
    thermostatForceRotation[0] =
        (2.0 * UKineticRotation - thermostatDegreesOfFreedomRotation[0]) / thermostatMassRotation[0];

    for (std::size_t i = 0; i < nc; i++)
    {
      for (std::size_t j = 0; j < nyosh; j++)
      {
        thermostatVelocityRotation[M - 1] +=
            thermostatForceRotation[M - 1] * w[j] * timeStep / (4.0 * static_cast<double>(nc));

        for (std::size_t k = 0; k < M - 1; k++)
        {
          AA = std::exp(-(w[j] * timeStep / (8.0 * static_cast<double>(nc))) * thermostatVelocityRotation[M - k - 1]);
          thermostatVelocityRotation[M - k - 2] =
              thermostatVelocityRotation[M - k - 2] * AA * AA +
              thermostatForceRotation[M - k - 2] * AA * w[j] * timeStep / (4.0 * static_cast<double>(nc));
        }

        AA = std::exp(-(w[j] * timeStep / (2.0 * static_cast<double>(nc))) * thermostatVelocityRotation[0]);
        scale_rotation *= AA;
        thermostatForceRotation[0] =
            (scale_rotation * scale_rotation * 2.0 * UKineticRotation - thermostatDegreesOfFreedomRotation[0]) /
            thermostatMassRotation[0];

        for (std::size_t k = 0; k < M; k++)
        {
          thermostatPositionRotation[k] +=
              thermostatVelocityRotation[k] * w[j] * timeStep / (2.0 * static_cast<double>(nc));
        }

        for (std::size_t k = 0; k < M - 1; k++)
        {
          AA = std::exp(-(w[j] * timeStep / (8.0 * static_cast<double>(nc))) * thermostatVelocityRotation[k + 1]);
          thermostatVelocityRotation[k] =
              thermostatVelocityRotation[k] * AA * AA +
              thermostatForceRotation[k] * AA * (w[j] * timeStep / (4.0 * static_cast<double>(nc)));

          thermostatForceRotation[k + 1] =
              (thermostatMassRotation[k] * thermostatVelocityRotation[k] * thermostatVelocityRotation[k] -
               thermostatDegreesOfFreedomRotation[k + 1]) /
              thermostatMassRotation[k + 1];
        }
        thermostatVelocityRotation[M - 1] +=
            thermostatForceRotation[M - 1] * w[j] * timeStep / (4.0 * static_cast<double>(nc));
      }
    }
  }

  return {scale_translation, scale_rotation};
}

double Thermostat::getEnergy()
{
  if (isLangevin()) return -langevinHeat;

  double energy{};

  if (translationalDegreesOfFreedom > translationalCenterOfMassConstraint)
  {
    energy += 0.5 * thermostatMassTranslation[0] * thermostatVelocityTranslation[0] * thermostatVelocityTranslation[0] +
              static_cast<double>(translationalDegreesOfFreedom - translationalCenterOfMassConstraint) * Units::KB *
                  temperature * thermostatPositionTranslation[0];

    for (std::size_t i = 1; i < thermostatChainLength; i++)
    {
      energy +=
          0.5 * thermostatMassTranslation[i] * thermostatVelocityTranslation[i] * thermostatVelocityTranslation[i] +
          Units::KB * temperature * thermostatPositionTranslation[i];
    }
  }

  if (rotationalDegreesOfFreedom > 0)
  {
    energy += 0.5 * thermostatMassRotation[0] * thermostatVelocityRotation[0] * thermostatVelocityRotation[0] +
              static_cast<double>(rotationalDegreesOfFreedom) * Units::KB * temperature * thermostatPositionRotation[0];

    for (std::size_t i = 1; i < thermostatChainLength; i++)
    {
      energy += 0.5 * thermostatMassRotation[i] * thermostatVelocityRotation[i] * thermostatVelocityRotation[i] +
                Units::KB * temperature * thermostatPositionRotation[i];
    }
  }

  return energy;
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const Thermostat &t)
{
  archive << t.versionNumber;

  archive << t.temperature;
  archive << t.timeStep;
  archive << t.thermostatDegreesOfFreedomTranslation;
  archive << t.thermostatDegreesOfFreedomRotation;
  archive << t.thermostatChainLength;
  archive << t.numberOfRespaSteps;
  archive << t.numberOfYoshidaSuzukiSteps;
  archive << t.timeScaleParameterThermostat;

  // the particle degrees of freedom the chain acts on (NoseHooverNVT and getEnergy are gated on them)
  archive << t.translationalDegreesOfFreedom;
  archive << t.rotationalDegreesOfFreedom;
  archive << t.translationalCenterOfMassConstraint;

  archive << t.thermostatForceTranslation;
  archive << t.thermostatVelocityTranslation;
  archive << t.thermostatPositionTranslation;
  archive << t.thermostatMassTranslation;

  archive << t.thermostatForceRotation;
  archive << t.thermostatVelocityRotation;
  archive << t.thermostatPositionRotation;
  archive << t.thermostatMassRotation;

  archive << t.w;

  archive << static_cast<std::uint8_t>(t.type);
  archive << t.langevinFriction;
  archive << t.langevinHeat;
  archive << t.langevinRandom;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, Thermostat &t)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > t.versionNumber)
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'Thermostat' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> t.temperature;
  archive >> t.timeStep;
  archive >> t.thermostatDegreesOfFreedomTranslation;
  archive >> t.thermostatDegreesOfFreedomRotation;
  archive >> t.thermostatChainLength;
  archive >> t.numberOfRespaSteps;
  archive >> t.numberOfYoshidaSuzukiSteps;
  archive >> t.timeScaleParameterThermostat;

  archive >> t.translationalDegreesOfFreedom;
  archive >> t.rotationalDegreesOfFreedom;
  archive >> t.translationalCenterOfMassConstraint;

  archive >> t.thermostatForceTranslation;
  archive >> t.thermostatVelocityTranslation;
  archive >> t.thermostatPositionTranslation;
  archive >> t.thermostatMassTranslation;

  archive >> t.thermostatForceRotation;
  archive >> t.thermostatVelocityRotation;
  archive >> t.thermostatPositionRotation;
  archive >> t.thermostatMassRotation;

  archive >> t.w;

  // the sweeps index every array up to the chain length (M - 1 of an empty chain is the largest size_t), take the
  // weights of all Yoshida-Suzuki steps, and with no RESPA step do not thermostat at all
  const std::size_t M = t.thermostatChainLength;
  if (M == 0 || t.numberOfRespaSteps == 0 || t.w.size() != t.numberOfYoshidaSuzukiSteps ||
      t.thermostatDegreesOfFreedomTranslation.size() != M || t.thermostatDegreesOfFreedomRotation.size() != M ||
      t.thermostatForceTranslation.size() != M || t.thermostatVelocityTranslation.size() != M ||
      t.thermostatPositionTranslation.size() != M || t.thermostatMassTranslation.size() != M ||
      t.thermostatForceRotation.size() != M || t.thermostatVelocityRotation.size() != M ||
      t.thermostatPositionRotation.size() != M || t.thermostatMassRotation.size() != M)
  {
    throw std::runtime_error("Thermostat: the restart holds an inconsistent thermostat chain\n");
  }

  if (!archive.preOfficialMerge)
  {
    std::uint8_t type{};
    archive >> type;
    if (type > static_cast<std::uint8_t>(Thermostat::Type::Langevin))
      throw std::runtime_error("Invalid thermostat type reading 'Thermostat'\n");
    t.type = static_cast<Thermostat::Type>(type);
    archive >> t.langevinFriction;
    archive >> t.langevinHeat;
    archive >> t.langevinRandom;
  }

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("Thermostat: Error in binary restart\n"));
  }
#endif

  return archive;
}
