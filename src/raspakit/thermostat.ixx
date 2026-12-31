module;

export module thermostat;

import std;

import archive;
import units;
import randomnumbers;
import molecule;
import finite_value;

/**
 * \brief Represents a Nose-Hoover thermostat for molecular dynamics simulations.
 *
 * The Thermostat struct encapsulates the properties and methods required to implement a Nose-Hoover
 * thermostat for temperature control in molecular dynamics simulations. It includes parameters for
 * temperature, thermostat chain length, Yoshida-Suzuki steps, and degrees of freedom. The struct
 * provides methods to initialize the thermostat, perform Nose-Hoover NVT integration steps, and
 * compute the thermostat's energy contribution.
 */
export struct Thermostat
{
  /**
   * \brief Default constructor for the Thermostat struct.
   *
   * Initializes a Thermostat object with default values.
   */
  Thermostat() {}

  Thermostat(std::size_t thermostatChainLength, std::size_t numberOfYoshidaSuzukiSteps, double timeScaleParameterThermostat):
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
    // The settings of a thermostat the system builds for its own state (System::setThermostat). Its chain is
    // sized all the same: used as it is, the chain length said M while every array was empty.
    if (thermostatChainLength == 0)
    {
      throw std::runtime_error("Thermostat: the chain length must be at least 1\n");
    }
    if (numberOfYoshidaSuzukiSteps != 1 && numberOfYoshidaSuzukiSteps != 3 && numberOfYoshidaSuzukiSteps != 5 &&
        numberOfYoshidaSuzukiSteps != 7 && numberOfYoshidaSuzukiSteps != 9)
    {
      throw std::runtime_error("Error: Yoshida-Suzuki-steps should be: 1,3,5,7 or 9\n");
    }
    // (finite first, read off the bits: with -ffast-math a comparison says nothing of a NaN or an infinity)
    if (!isFiniteValue(timeScaleParameterThermostat) || !(timeScaleParameterThermostat > 0.0))
    {
      throw std::runtime_error("Thermostat: the time-scale parameter must be a finite positive number\n");
    }
    // the weights of the factorization: left at zero, every sub-step of the chain was multiplied by zero
    setYoshidaSuzukiWeights();
  }

  /// Fills 'w' with the Yoshida-Suzuki weights of 'numberOfYoshidaSuzukiSteps'.
  void setYoshidaSuzukiWeights();
      

  /**
   * \brief Constructs a Thermostat with specified parameters.
   *
   * Initializes a Thermostat with the provided temperature, thermostat chain length, number of
   * Yoshida-Suzuki steps, time step deltaT, and degrees of freedom for translation and rotation.
   *
   * \param temperature The target temperature for the thermostat.
   * \param thermostatChainLength The length of the thermostat chain.
   * \param numberOfYoshidaSuzukiSteps The number of Yoshida-Suzuki steps for integration.
   * \param deltaT The simulation time step.
   * \param translationalDegreesOfFreedom The number of translational degrees of freedom.
   * \param rotationalDegreesOfFreedom The number of rotational degrees of freedom.
   */
  Thermostat(double temperature, double timeStep,
             std::size_t translationalDegreesOfFreedom, std::size_t rotationaleDegreesOfFreedom,
             std::size_t thermostatChainLength, std::size_t numberOfYoshidaSuzukiSteps,
             double timeScaleParameterThermostat);

  std::uint64_t versionNumber{1};  ///< Version number for serialization.

  /// How the temperature is held. Nose-Hoover: a deterministic chain of thermostat variables that scales the
  /// velocities. Langevin: friction and random kicks on every thermostatted degree of freedom, an exact
  /// Ornstein-Uhlenbeck step of the velocities over half a time step before and after the step of the dynamics
  /// ('Integrators::langevinVelocityStep'); it does not conserve the momentum of the system.
  enum class Type : std::uint8_t
  {
    NoseHoover = 0,
    Langevin = 1
  };
  Type type{Type::NoseHoover};
  double langevinFriction{1.0};  ///< The friction coefficient of the Langevin thermostat [1/ps].
  /// The kinetic energy the Langevin bath has given to the system so far: the conserved quantity is the energy
  /// of the system less this heat ('getEnergy' returns its negative).
  double langevinHeat{0.0};
  RandomNumber langevinRandom{};  ///< The random numbers of the Langevin kicks (seeded by 'initialize').

  bool isLangevin() const { return type == Type::Langevin; }

  double temperature{};                       ///< The target temperature for the thermostat.
  double timeStep{};                          ///< The simulation time step.
  std::size_t
      translationalCenterOfMassConstraint{};  ///< Constraint on translational center of mass degrees of freedom.
  std::size_t translationalDegreesOfFreedom{};  ///< Number of translational degrees of freedom.
  std::size_t rotationalDegreesOfFreedom{};     ///< Number of rotational degrees of freedom.
  std::size_t thermostatChainLength{};          ///< The length of the thermostat chain.
  std::size_t numberOfRespaSteps{5};          ///< Number of RESPA steps.
  std::size_t numberOfYoshidaSuzukiSteps{5};  ///< Number of Yoshida-Suzuki steps for integration.
  double timeScaleParameterThermostat{0.15};   ///< Time scale parameter for the thermostat.

  std::vector<double>
      thermostatDegreesOfFreedomTranslation;          ///< Degrees of freedom for the translational thermostat chain.
  std::vector<double> thermostatForceTranslation;     ///< Forces for the translational thermostat chain.
  std::vector<double> thermostatVelocityTranslation;  ///< Velocities for the translational thermostat chain.
  std::vector<double> thermostatPositionTranslation;  ///< Positions for the translational thermostat chain.
  std::vector<double> thermostatMassTranslation;      ///< Masses for the translational thermostat chain.

  std::vector<double> thermostatDegreesOfFreedomRotation;  ///< Degrees of freedom for the rotational thermostat chain.
  std::vector<double> thermostatForceRotation;             ///< Forces for the rotational thermostat chain.
  std::vector<double> thermostatVelocityRotation;          ///< Velocities for the rotational thermostat chain.
  std::vector<double> thermostatPositionRotation;          ///< Positions for the rotational thermostat chain.
  std::vector<double> thermostatMassRotation;              ///< Masses for the rotational thermostat chain.

  std::vector<double> w;  ///< Weights for Yoshida-Suzuki integration steps.

  /**
   * \brief Initializes the thermostat with random velocities.
   *
   * Sets up the thermostat chain by initializing velocities using a random number generator.
   *
   * \param random A reference to a RandomNumber generator.
   */
  void initialize(RandomNumber &random);
  void refreshDegreesOfFreedom(std::size_t translationalDegreesOfFreedom,
                               std::size_t rotationalDegreesOfFreedom,
                               std::size_t translationalCenterOfMassConstraint);

  /**
   * \brief Performs a Nose-Hoover NVT integration step.
   *
   * Updates the thermostat variables and computes scaling factors for translational and rotational
   * degrees of freedom based on the provided kinetic energies.
   *
   * \param UKineticTranslation The kinetic energy of translation.
   * \param UKineticRotation The kinetic energy of rotation.
   * \return A pair of scaling factors for translation and rotation.
   */
  std::pair<double, double> NoseHooverNVT(double UKineticTranslation, double UKineticRotation);

  /**
   * \brief Computes the total energy of the thermostat.
   *
   * Calculates the energy contribution from both translational and rotational thermostat chains.
   *
   * \return The total energy of the thermostat.
   */
  double getEnergy();

  friend Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const Thermostat &s);
  friend Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, Thermostat &s);
};
