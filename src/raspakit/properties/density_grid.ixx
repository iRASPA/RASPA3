module;

export module property_density_grid;

import std;

import archive;
import int3;
import double3;

import atom;
import simulationbox;
import forcefield;
import framework;
import component;
#if !(defined(__has_include) && __has_include(<mdspan>))
//import mdspan;
#endif

export struct PropertyDensityGrid
{
  enum class Normalization : std::size_t
  {
    Max = 0,
    NumberDensity = 1
  };

  enum class Binning : std::size_t
  {
    Standard = 0,
    Equitable = 1
  };

  PropertyDensityGrid() {}

  PropertyDensityGrid(std::size_t numberOfFrameworks, std::size_t numberOfComponents, int3 numberOfGridPoints,
                      std::size_t sampleEvery, std::size_t writeEvery,
                      std::vector<std::size_t> densityGridPseudoAtomsList, Normalization normType, Binning binningMode)
      : numberOfFrameworks(numberOfFrameworks),
        numberOfComponents(numberOfComponents),
        numberOfChannels((densityGridPseudoAtomsList.empty() ? 1uz : densityGridPseudoAtomsList.size())),
        grid_cell(numberOfComponents * numberOfChannels * checkedGridSize(numberOfGridPoints)),
        grid_unitcell(numberOfComponents * numberOfChannels * checkedGridSize(numberOfGridPoints)),
        totalGridSize(checkedGridSize(numberOfGridPoints)),
        numberOfGridPoints(numberOfGridPoints),
        gridSize(static_cast<double>(numberOfGridPoints.x), static_cast<double>(numberOfGridPoints.y),
                 static_cast<double>(numberOfGridPoints.z)),
        sampleEvery(sampleEvery),
        writeEvery(writeEvery),
        densityGridPseudoAtomsList(densityGridPseudoAtomsList),
        normType(normType),
        binningMode(binningMode)
  {
    // an interval of zero is a division by zero at the first sample
    if (sampleEvery == 0uz)
      throw std::runtime_error("PropertyDensityGrid: the sampling interval must be at least 1\n");
    if (writeEvery == 0uz)
      throw std::runtime_error("PropertyDensityGrid: the writing interval must be at least 1\n");
  }

  // the number of grid points, refused when a count is not positive: cast to std::size_t a negative count wrapped
  // around, and the product could overflow into a grid smaller than the indices the sampling writes to
  static std::size_t checkedGridSize(int3 numberOfGridPoints)
  {
    if (numberOfGridPoints.x <= 0 || numberOfGridPoints.y <= 0 || numberOfGridPoints.z <= 0)
      throw std::runtime_error(std::format("PropertyDensityGrid: the numbers of grid points ({}, {}, {}) must be "
                                           "positive\n",
                                           numberOfGridPoints.x, numberOfGridPoints.y, numberOfGridPoints.z));
    const std::size_t size = static_cast<std::size_t>(numberOfGridPoints.x) *
                             static_cast<std::size_t>(numberOfGridPoints.y) *
                             static_cast<std::size_t>(numberOfGridPoints.z);
    if (size > (std::size_t{1} << 32))
      throw std::runtime_error("PropertyDensityGrid: too many grid points\n");
    return size;
  }

  std::uint64_t versionNumber{1};

  std::size_t numberOfFrameworks;
  std::size_t numberOfComponents;
  std::size_t numberOfChannels{1};
  std::vector<double> grid_cell;
  std::vector<double> grid_unitcell;
  std::size_t totalGridSize;
  int3 numberOfGridPoints;
  double3 gridSize;
  std::size_t sampleEvery;
  std::size_t writeEvery;
  std::vector<std::size_t> densityGridPseudoAtomsList;
  Normalization normType{Normalization::Max};
  Binning binningMode{Binning::Standard};
  std::size_t numberOfSamples{0};
  double weightSum{0.0};  ///< Sum of the weights of the samples.
  double volumeSum{0.0};  ///< Sum of the box volumes of the samples (the number density uses their average).

  void sample(const std::optional<Framework> &frameworks, const SimulationBox &simulationBox,
              std::span<const Atom> moleculeAtoms, std::size_t currentCycle, double weight = 1.0);
  void writeOutput(std::size_t systemId, const SimulationBox &simulationBox, const ForceField &forceField,
                   const std::optional<Framework> &frameworkComponents, const std::vector<Component> &components,
                   std::size_t currentCycle, std::span<const Atom> currentFrameworkAtoms = {});

  friend Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const PropertyDensityGrid &temp);
  friend Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, PropertyDensityGrid &temp);
};
