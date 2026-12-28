module;

export module molecular_dynamics;

import std;

import randomnumbers;
import threadpool;

import averages;
import system;
import mc_moves;
import input_reader;
import energy_status;
import archive;
import json;
import simulation_schedule;
import running_energy;

export RunningEnergy molecularDynamicsStep(System& system);

// One grand-canonical particle-exchange attempt (MuVT / MuPT / MuPTPR). On acceptance the particle-number
// dependent state (group states, thermostat and barostat degrees of freedom, gradients) is refreshed.
export MC_Moves::ParticleExchangeResult attemptParticleExchange(RandomNumber& random, System& system);

/**
 * \brief Represents a molecular dynamics simulation.
 *
 * The MolecularDynamics struct manages the settings and execution of a molecular dynamics simulation,
 * including initialization, equilibration, and production stages.
 * It contains parameters controlling the simulation cycles, output, systems involved, and random number generation.
 */
export struct MolecularDynamics
{
  /**
   * \brief Enumeration for the weighting methods used in the simulation.
   */
  enum class WeightingMethod : std::size_t
  {
    LambdaZero = 0,  ///< Use weighting at lambda = 0.
    AllLambdas = 1   ///< Use weighting across all lambda values.
  };

  /**
   * \brief Enumeration representing the stages of the simulation.
   */
  enum class SimulationStage : std::size_t
  {
    Uninitialized = 0,      ///< The simulation has not been initialized.
    PreInitialization = 1,  ///< The simulation is in the pre-initialization stage.
    Initialization = 2,     ///< The simulation is in the initialization stage.
    Equilibration = 3,      ///< The simulation is in the equilibration stage.
    Production = 4          ///< The simulation is in the production stage.
  };

  /**
   * \brief Default constructor for MolecularDynamics.
   *
   * Initializes a MolecularDynamics object with default values.
   */
  MolecularDynamics();

  MolecularDynamics(const MolecularDynamics&) = delete;
  MolecularDynamics& operator=(const MolecularDynamics&) = delete;

  /**
   * \brief Constructs a MolecularDynamics object with specified input parameters.
   *
   * Initializes the MolecularDynamics simulation with parameters read from an InputReader.
   *
   * \param reader The InputReader object containing simulation parameters.
   */
  MolecularDynamics(InputReader &reader) noexcept;

  /**
   * \brief Constructs a MolecularDynamics object with specified simulation parameters.
   *
   * \param schedule Run-control settings (cycle counts and periodic action intervals).
   * \param systems Vector of System objects to simulate.
   * \param randomSeed Random number generator seed.
   * \param numberOfBlocks Number of blocks for error estimation.
   * \param outputToFiles Whether output should be written to files.
   */
  MolecularDynamics(const SimulationSchedule &schedule, const std::vector<System> &systems,
                    std::optional<std::size_t> randomSeed, std::size_t numberOfBlocks, bool outputToFiles = false);

  std::uint64_t versionNumber{1};  ///< Version number for serialization purposes.
  
  bool outputToFiles{true};
  RandomNumber random;             ///< Random number generator.

  // (The defaults are those of 'SimulationSchedule'. The members of the schedule had none: a driver made by the
  // default constructor, as one read back from a binary restart is, held indeterminate counts.)
  std::size_t numberOfProductionCycles{0};                   ///< Total number of production cycles.
  std::size_t numberOfSteps{0};                           ///< Total number of steps performed.
  std::size_t numberOfPreInitializationCycles{0};  ///< Number of pre-initialization cycles.
  std::size_t numberOfInitializationCycles{0};     ///< Number of initialization cycles.
  std::size_t numberOfEquilibrationCycles{0};      ///< Number of equilibration cycles.
  
  std::size_t printEvery{5000};                    ///< Frequency of printing output.
  std::size_t writeRestartEvery{5000};       ///< Frequency of writing restart files. 
  std::size_t writeBinaryRestartEvery{5000};       ///< Frequency of writing binary restart files.
  std::size_t rescaleWangLandauEvery{5000};        ///< Frequency of rescaling Wang-Landau factors.
  std::size_t optimizeMCMovesEvery{5000};          ///< Frequency of optimizing Monte Carlo moves.

  std::size_t currentCycle{};                                       ///< Current simulation cycle.
  std::size_t absoluteCurrentCycle{};
  SimulationStage simulationStage{SimulationStage::Uninitialized};  ///< Current stage of the simulation.

  std::vector<System> systems;              ///< Vector of systems in the simulation.
  std::size_t fractionalMoleculeSystem{0};  ///< Index of the system where the fractional molecule is located.

  std::vector<std::ofstream> streams;  ///< Output file streams for each system.
  std::vector<std::string> outputJsonFileNames;  ///< Filenames for output JSON files.
  std::vector<nlohmann::json> outputJsons;       ///< Output data in JSON format.
                                                 ///
  BlockErrorEstimation estimation;  ///< Object for block error estimation.

  std::chrono::duration<double> totalSimulationTime{0};  ///< Total simulation time.

  /**
   * \brief Creates output files for each system in the simulation.
   *
   * Initializes output streams for writing simulation data.
   */
  void createOutputFiles();

  /**
   * \brief Writes the periodic binary restart file and services a pending shutdown signal.
   */
  void checkpointIfDue(std::size_t cycle);


  void createInterpolationGrids();

  /**
   * \brief Runs the molecular dynamics simulation.
   *
   * Manages the simulation stages: initialization, equilibration, and production.
   */
  void run();

  void setup();

  void tearDown();

  /**
   * \brief Performs the pre-initialization stage of the simulation.
   *
   * Runs the specified number of pre-initialization cycles using only a
   * restricted set of Monte Carlo moves (translation, rotation, reinsertion
   * and partial-reinsertion) to relax the initial configuration before the
   * regular initialization stage.
   */
  void preInitialize(std::function<void()> call_back_function = []{}, std::size_t callBackEvery = 100);

  /**
   * \brief Initializes the simulation.
   *
   * Performs the initialization stage, setting up initial conditions and variables.
   */
  void initialize(std::function<void()> call_back_function = []{}, std::size_t callBackEvery = 100);

  /**
   * \brief Equilibrates the simulation.
   *
   * Performs the equilibration stage, allowing the system to reach equilibrium.
   */
  void equilibrate(std::function<void()> call_back_function = []{}, std::size_t callBackEvery = 100);

  /**
   * \brief Runs the production stage of the simulation.
   *
   * Performs the main simulation cycles and collects data.
   */
  void production(std::function<void()> call_back_function = []{}, std::size_t callBackEvery = 100);

  /**
   * \brief Outputs the simulation results.
   *
   * Writes final statistics and results to the output files.
   */
  void output();

  /**
   * \brief Selects a random system from the simulation.
   *
   * \return A reference to a randomly selected System object.
   */
  System &randomSystem();

  friend Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const MolecularDynamics &mc);
  friend Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, MolecularDynamics &mc);
};
