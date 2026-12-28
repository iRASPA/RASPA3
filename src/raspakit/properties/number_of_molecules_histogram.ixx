module;

export module property_number_of_molecules_histogram;

import std;

import double4;

import archive;
import averages;
import simulationbox;
import component;
export import property_block_average;

export struct PropertyNumberOfMoleculesHistogram
{
  /// The bins of the range [first, second): an empty or reversed range has none and is refused (second - first wrapped
  /// to about SIZE_MAX).
  static std::size_t checkedNumberOfBins(std::pair<std::size_t, std::size_t> range)
  {
    if (range.second <= range.first)
      throw std::invalid_argument(std::format("PropertyNumberOfMoleculesHistogram: the range ({}, {}) is empty",
                                              range.first, range.second));
    return range.second - range.first;
  }

  /// The interval of the sampling, which is at least one cycle: the cycles are taken modulo it, so that with zero
  /// nothing was sampled (or the division was by zero). The Python constructor without blocks checked it; the one
  /// with blocks, the input and 'System::setNumberOfMoleculesHistogram' come through the constructors below.
  static std::size_t checkedSampleEvery(std::size_t sampleEvery)
  {
    if (sampleEvery == 0uz)
      throw std::invalid_argument("PropertyNumberOfMoleculesHistogram: sample_every must be positive");
    return sampleEvery;
  }

  PropertyNumberOfMoleculesHistogram() {};


    PropertyNumberOfMoleculesHistogram(std::size_t numberOfBlocks, std::pair<std::size_t, std::size_t> range,
                                       std::size_t sampleEvery, std::optional<std::size_t> writeEvery):
        numberOfBlocks(numberOfBlocks),
        numberOfBins(checkedNumberOfBins(range)),
        range(range),
        sampleEvery(checkedSampleEvery(sampleEvery)),
        writeEvery(writeEvery),
        // no components yet (the Python constructor; 'System::setNumberOfMoleculesHistogram' resizes it for the
        // components of the system): the blocks exist, so a sample counts, and no channel is binned
        histogram(numberOfBlocks, 0, numberOfBins)
  {
  }

  PropertyNumberOfMoleculesHistogram(std::size_t numberOfBlocks, std::size_t numberOfComponents,
                                     std::pair<std::size_t, std::size_t> range,
                                     std::size_t sampleEvery, std::optional<std::size_t> writeEvery)
      : numberOfBlocks(numberOfBlocks),
        numberOfBins(checkedNumberOfBins(range)),
        range(range),
        sampleEvery(checkedSampleEvery(sampleEvery)),
        writeEvery(writeEvery),
        histogram(numberOfBlocks, numberOfComponents, range.second - range.first)
  {
  }

  std::uint64_t versionNumber{1};

  std::size_t numberOfBlocks;
  std::size_t numberOfBins;
  std::pair<std::size_t, std::size_t> range;
  std::size_t sampleEvery;
  std::optional<std::size_t> writeEvery;
  BlockHistogram<double> histogram;

  void addSample(std::size_t blockIndex, std::size_t currentCycle,
                 std::vector<std::size_t> numberOfIntegerMoleculesPerComponent, const double &weight);

  std::vector<double> averagedProbabilityHistogram(std::size_t blockIndex, std::size_t component_id) const
  {
    return histogram.averaged(blockIndex, component_id);
  }
  std::vector<double> averagedProbabilityHistogram(std::size_t component_id) const
  {
    return histogram.averaged(component_id);
  }

  std::vector<std::tuple<std::vector<double>, std::vector<double>, std::vector<double>>> result() const;

  void writeOutput(std::size_t systemId, std::vector<Component> &components, std::size_t currentCycle);

  friend Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive,
                                            const PropertyNumberOfMoleculesHistogram &hist);
  friend Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, PropertyNumberOfMoleculesHistogram &hist);
};
