module;

export module property_loading;

import std;

import archive;
import int3;
import averages;
import json;
import component;
export import property_block_average;
import simulationbox;

export struct LoadingData
{
  LoadingData() {};

  LoadingData(std::size_t size)
      : size(size),
        numberOfMolecules(std::vector<double>(size)),
        numberDensities(std::vector<double>(size)),
        inverseNumberDensities(std::vector<double>(size))
  {
  }

  bool operator==(LoadingData const&) const = default;

  void resize(std::size_t numberOfComponents)
  {
    size = numberOfComponents;
    numberOfMolecules.resize(numberOfComponents);
    numberDensities.resize(numberOfComponents);
    inverseNumberDensities.resize(numberOfComponents);
  }

  LoadingData(std::size_t size, const std::vector<std::size_t>& numberOfIntegerMolecules, const SimulationBox& box)
      : size(size), numberOfMolecules(size), numberDensities(size), inverseNumberDensities(size)
  {
    double inverseVolume = 1.0 / box.volume;
    volume = box.volume;

    totalNumberOfMolecules = 0.0;
    totalDensity = 0.0;
    for (std::size_t i = 0; i < this->numberOfMolecules.size(); ++i)
    {
      this->numberOfMolecules[i] = static_cast<double>(numberOfIntegerMolecules[i]);
      totalNumberOfMolecules += static_cast<double>(numberOfIntegerMolecules[i]);
      this->numberDensities[i] = static_cast<double>(numberOfIntegerMolecules[i]) * inverseVolume;
      totalDensity += static_cast<double>(numberOfIntegerMolecules[i]) * inverseVolume;
      this->inverseNumberDensities[i] =
          numberOfIntegerMolecules[i] > 0uz ? box.volume / static_cast<double>(numberOfIntegerMolecules[i]) : 0.0;
    }
  }

  double& operator()(std::size_t compA) { return numberOfMolecules[compA]; }

  std::string printStatus(std::size_t componentId, const std::string &componentName, double componentTotalMass,
                          double componentAmountOfExcessMolecules, std::optional<double> frameworkMass,
                          std::optional<int3> numberOfUnitCells) const;
  std::string printStatus(std::size_t componentId, const std::string &componentName, double componentTotalMass,
                          double componentAmountOfExcessMolecules, const LoadingData& average, const LoadingData& error,
                          std::optional<double> frameworkMass, std::optional<int3> numberOfUnitCells,
                          std::optional<std::pair<double, double>> moleFraction = std::nullopt,
                          std::optional<double> instantaneousExcessMolecules = std::nullopt,
                          std::optional<std::pair<double, double>> excessLoading = std::nullopt) const;

  inline LoadingData& operator+=(const LoadingData& b)
  {
    totalNumberOfMolecules += b.totalNumberOfMolecules;
    totalDensity += b.totalDensity;
    volume += b.volume;
    for (std::size_t i = 0; i < this->numberOfMolecules.size(); ++i)
    {
      numberOfMolecules[i] += b.numberOfMolecules[i];
      numberDensities[i] += b.numberDensities[i];
      inverseNumberDensities[i] += b.inverseNumberDensities[i];
    }
    return *this;
  }

  std::uint64_t versionNumber{1};

  std::size_t size{};
  /// The volume of the box: the excess molecules scale with it where it fluctuates (see 'PropertyLoading').
  double volume{0.0};
  double totalNumberOfMolecules{0.0};
  double totalDensity{0.0};
  std::vector<double> numberOfMolecules;
  std::vector<double> numberDensities;
  std::vector<double> inverseNumberDensities;

  friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const LoadingData& l);
  friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, LoadingData& l);
};

export inline LoadingData operator+(const LoadingData& a, const LoadingData& b)
{
  LoadingData m(a.numberOfMolecules.size());

  m.totalNumberOfMolecules = a.totalNumberOfMolecules + b.totalNumberOfMolecules;
  m.totalDensity = a.totalDensity + b.totalDensity;
  m.volume = a.volume + b.volume;
  for (std::size_t i = 0; i != a.numberOfMolecules.size(); ++i)
  {
    m.numberOfMolecules[i] = a.numberOfMolecules[i] + b.numberOfMolecules[i];
    m.numberDensities[i] = a.numberDensities[i] + b.numberDensities[i];
    m.inverseNumberDensities[i] = a.inverseNumberDensities[i] + b.inverseNumberDensities[i];
  }
  return m;
}

export inline LoadingData operator-(const LoadingData& a, const LoadingData& b)
{
  LoadingData m(a.numberOfMolecules.size());

  m.totalNumberOfMolecules = a.totalNumberOfMolecules - b.totalNumberOfMolecules;
  m.totalDensity = a.totalDensity - b.totalDensity;
  m.volume = a.volume - b.volume;
  for (std::size_t i = 0; i != a.numberOfMolecules.size(); ++i)
  {
    m.numberOfMolecules[i] = a.numberOfMolecules[i] - b.numberOfMolecules[i];
    m.numberDensities[i] = a.numberDensities[i] - b.numberDensities[i];
    m.inverseNumberDensities[i] = a.inverseNumberDensities[i] - b.inverseNumberDensities[i];
  }
  return m;
}

export inline LoadingData operator*(const LoadingData& a, const LoadingData& b)
{
  LoadingData m(a.numberOfMolecules.size());

  m.totalNumberOfMolecules = a.totalNumberOfMolecules * b.totalNumberOfMolecules;
  m.totalDensity = a.totalDensity * b.totalDensity;
  m.volume = a.volume * b.volume;
  for (std::size_t i = 0; i != a.numberOfMolecules.size(); ++i)
  {
    m.numberOfMolecules[i] = a.numberOfMolecules[i] * b.numberOfMolecules[i];
    m.numberDensities[i] = a.numberDensities[i] * b.numberDensities[i];
    m.inverseNumberDensities[i] = a.inverseNumberDensities[i] * b.inverseNumberDensities[i];
  }
  return m;
}

export inline LoadingData operator*(const double& a, const LoadingData& b)
{
  LoadingData m(b.numberOfMolecules.size());

  m.totalNumberOfMolecules = a * b.totalNumberOfMolecules;
  m.totalDensity = a * b.totalDensity;
  m.volume = a * b.volume;
  for (std::size_t i = 0; i != b.numberOfMolecules.size(); ++i)
  {
    m.numberOfMolecules[i] = a * b.numberOfMolecules[i];
    m.numberDensities[i] = a * b.numberDensities[i];
    m.inverseNumberDensities[i] = a * b.inverseNumberDensities[i];
  }
  return m;
}

export inline LoadingData operator/(const LoadingData& a, const double& b)
{
  LoadingData m(a.numberOfMolecules.size());

  double temp = 1.0 / b;
  m.totalNumberOfMolecules = a.totalNumberOfMolecules * temp;
  m.totalDensity = a.totalDensity * temp;
  m.volume = a.volume * temp;
  for (std::size_t i = 0; i != a.numberOfMolecules.size(); ++i)
  {
    m.numberOfMolecules[i] = a.numberOfMolecules[i] * temp;
    m.numberDensities[i] = a.numberDensities[i] * temp;
    m.inverseNumberDensities[i] = a.inverseNumberDensities[i] * temp;
  }
  return m;
}

export inline LoadingData sqrt(const LoadingData& a)
{
  LoadingData m(a.numberOfMolecules.size());

  m.totalNumberOfMolecules = std::sqrt(a.totalNumberOfMolecules);
  m.totalDensity = std::sqrt(a.totalDensity);
  m.volume = std::sqrt(a.volume);
  for (std::size_t i = 0; i != a.numberOfMolecules.size(); ++i)
  {
    m.numberOfMolecules[i] = std::sqrt(a.numberOfMolecules[i]);
    m.numberDensities[i] = std::sqrt(a.numberDensities[i]);
    m.inverseNumberDensities[i] = std::sqrt(a.inverseNumberDensities[i]);
  }
  return m;
}

export struct PropertyLoading : BlockAverage<LoadingData>
{
  PropertyLoading() = default;

  PropertyLoading(std::size_t numberOfBlocks, std::size_t numberOfComponents)
      : BlockAverage<LoadingData>(numberOfBlocks, LoadingData(numberOfComponents))
  {
  }

  bool operator==(PropertyLoading const &) const = default;

  /// The volume of the box the excess molecules of the components were computed for (the helium void volume of
  /// that box filled with the bulk fluid), for a component that does not hold that volume itself. Where the volume
  /// fluctuates (an isobaric ensemble, a breathing framework) the excess of an average scales with its average
  /// volume: the excess of the first box was taken off at every volume. Zero: not set, the excess is taken as
  /// computed.
  double excessReferenceVolume{0.0};

  /// The excess molecules of a component for an average (a block, the run) or a sample of the loading.
  double excessMolecules(double amountOfExcessMolecules, const LoadingData &average) const
  {
    return scaledExcessMolecules(amountOfExcessMolecules, excessReferenceVolume, average);
  }

  /// The same with the volume that the component holds with its excess molecules. An equation of state that is
  /// evaluated anew (another pressure, another equation) computes them for the box as it is by then: scaled from the
  /// box the system started with, they were off by the ratio of the two volumes once a run had changed the volume.
  double excessMolecules(const Component &component, const LoadingData &average) const
  {
    return scaledExcessMolecules(component.amountOfExcessMolecules, referenceVolumeOf(component), average);
  }

  std::pair<double, double> averageLoadingNumberOfMolecules(std::size_t comp) const;

  /// The excess loading of a component (molecules) with its error over the blocks: the excess of each block at its
  /// own volume (excessMolecules). Where the volume fluctuates the error of the absolute loading is not that of the
  /// excess (zero at a fixed number of molecules, whatever the spread of the volume).
  std::pair<double, double> averageExcessLoadingNumberOfMolecules(std::size_t comp,
                                                                  double amountOfExcessMolecules) const;

  /// The same with the volume that the component holds with its excess molecules.
  std::pair<double, double> averageExcessLoadingNumberOfMolecules(std::size_t comp, const Component &component) const;

  /// The mole fraction of a component in the fluid, <N_i> / <N>, with the error of that ratio over the blocks.
  std::pair<double, double> averageMoleFraction(std::size_t comp) const;

  std::string writeAveragesStatistics(std::vector<Component> components, 
                                      std::optional<double> frameworkMass, 
                                      std::optional<int3> numberOfUnitCells) const;

  /// JSON counterpart of the text writer above (same quantities and units).
  nlohmann::json jsonAveragesStatistics(const std::vector<Component> &components, std::optional<double> frameworkMass,
                                        std::optional<int3> numberOfUnitCells) const;

  /**
   * \brief Returns a string representation of the PropertyLoading.
   *
   * Generates a simple string indicating a test representation of the PropertyLoading.
   *
   * \return A string representing the PropertyLoading.
   */
  std::string repr() const;

 private:
  static double scaledExcessMolecules(double amountOfExcessMolecules, double referenceVolume,
                                      const LoadingData &average)
  {
    if (!(referenceVolume > 0.0)) return amountOfExcessMolecules;
    // (an average without samples has no volume and no fluid in it: its excess loading is zero, not minus the
    // excess of the reference volume)
    if (!(average.volume > 0.0)) return 0.0;
    return amountOfExcessMolecules * average.volume / referenceVolume;
  }

  double referenceVolumeOf(const Component &component) const
  {
    return component.excessReferenceVolume > 0.0 ? component.excessReferenceVolume : excessReferenceVolume;
  }

  std::pair<double, double> averageExcessLoading(std::size_t comp, double amountOfExcessMolecules,
                                                 double referenceVolume) const;
};
// The archive of the property with its reference volume. The archive of a block average holds the blocks alone, and
// that is what a PropertyLoading was written with: the volume its excess loadings scale by was left out, and came
// back as zero (unless the owner wrote it next to the property, as the system did). The bytes are those the system
// wrote: the blocks, then the volume.
export inline Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const PropertyLoading &p)
{
  archive << static_cast<const BlockAverage<LoadingData> &>(p);
  archive << p.excessReferenceVolume;
  return archive;
}

export inline Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, PropertyLoading &p)
{
  archive >> static_cast<BlockAverage<LoadingData> &>(p);
  archive >> p.excessReferenceVolume;
  return archive;
}
