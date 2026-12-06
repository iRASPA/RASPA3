module;

export module property_msd;

import std;

import archive;
import double3;
import double3x3;
import double4;
import atom;
import molecule;
import molecule;
import simulationbox;
import forcefield;
import component;
import mean_squared_displacement_data;

// Computes Mean Squared Displacement (MSD) using order-N algorithm

export struct PropertyMeanSquaredDisplacement
{
  PropertyMeanSquaredDisplacement() {};

  PropertyMeanSquaredDisplacement(std::size_t sampleEvery, std::optional<std::size_t> writeEvery,
                                  std::size_t numberOfBlockElementsMSD = 25):
        numberOfBlockElementsMSD(numberOfBlockElementsMSD),
        sampleEvery(sampleEvery),
        writeEvery(writeEvery)
  {
    // an interval of zero is a division by zero at the first sample
    if (sampleEvery == 0uz)
      throw std::runtime_error("PropertyMeanSquaredDisplacement: the sampling interval must be at least 1\n");
    if (writeEvery.has_value() && writeEvery.value() == 0uz)
      throw std::runtime_error("PropertyMeanSquaredDisplacement: the writing interval must be at least 1\n");
    // the order-n scheme divides the sample count by the number of block elements until nothing is left: one
    // element never gets there, and none divides by zero
    if (numberOfBlockElementsMSD < 2uz)
      throw std::runtime_error("PropertyMeanSquaredDisplacement: 'NumberOfBlockElementsMSD' must be at least 2\n");
  }

  PropertyMeanSquaredDisplacement(const std::vector<std::size_t> &numberOfMoleculesPerComponent, std::size_t numberOfParticles,
                                  double timeStep, std::size_t numberOfBlockElementsMSD, 
                                  std::size_t sampleEvery, std::optional<std::size_t> writeEvery):
        numberOfMoleculesPerComponent(numberOfMoleculesPerComponent),
        numberOfComponents(numberOfMoleculesPerComponent.size()),
        numberOfParticles(numberOfParticles),
        timeStep(timeStep),
        numberOfBlockElementsMSD(numberOfBlockElementsMSD),
        sampleEvery(sampleEvery),
        writeEvery(writeEvery),
        maxNumberOfBlocksMSD(1),
        blockLengthMSD(maxNumberOfBlocksMSD),
        msdSelfCount(maxNumberOfBlocksMSD,
                     std::vector<std::vector<std::size_t>>(numberOfComponents,
                                                           std::vector<std::size_t>(numberOfBlockElementsMSD, 0uz))),
        blockDataMSDSelf(maxNumberOfBlocksMSD,
                         std::vector<std::vector<double3>>(numberOfParticles,
                                                           std::vector<double3>(numberOfBlockElementsMSD, double3()))),
        msdSelf(maxNumberOfBlocksMSD,
                std::vector<std::vector<double4>>(numberOfComponents,
                                                  std::vector<double4>(numberOfBlockElementsMSD, double4()))),
        msdOnsagerCount(maxNumberOfBlocksMSD,
                        std::vector<std::vector<std::size_t>>(numberOfComponents,
                                                              std::vector<std::size_t>(numberOfBlockElementsMSD, 0uz))),
        blockDataMSDOnsager(maxNumberOfBlocksMSD,
                            std::vector<std::vector<double3>>(
                                numberOfComponents, std::vector<double3>(numberOfBlockElementsMSD, double3()))),
        msdOnsager(
            maxNumberOfBlocksMSD,
            std::vector<std::vector<std::vector<double4>>>(
                numberOfComponents, std::vector<std::vector<double4>>(
                                        numberOfComponents, std::vector<double4>(numberOfBlockElementsMSD, double4()))))
  {
    // an interval of zero is a division by zero at the first sample
    if (sampleEvery == 0uz)
      throw std::runtime_error("PropertyMeanSquaredDisplacement: the sampling interval must be at least 1\n");
    if (writeEvery.has_value() && writeEvery.value() == 0uz)
      throw std::runtime_error("PropertyMeanSquaredDisplacement: the writing interval must be at least 1\n");
    // the order-n scheme divides the sample count by the number of block elements until nothing is left: one
    // element never gets there, and none divides by zero
    if (numberOfBlockElementsMSD < 2uz)
      throw std::runtime_error("PropertyMeanSquaredDisplacement: 'NumberOfBlockElementsMSD' must be at least 2\n");
  }

  std::uint64_t versionNumber{2};

  std::vector<std::size_t> numberOfMoleculesPerComponent;
  std::size_t numberOfComponents{0uz};
  std::size_t numberOfParticles{0uz};
  double timeStep{0.0};
  std::size_t numberOfBlockElementsMSD{25uz};
  std::size_t sampleEvery{1uz};
  std::optional<std::size_t> writeEvery;
  std::size_t maxNumberOfBlocksMSD{1uz};
  std::size_t countMSD{0uz};
  std::size_t numberOfBlocksMSD{0uz};
  std::vector<std::size_t> blockLengthMSD;

  std::vector<std::vector<std::vector<std::size_t>>> msdSelfCount;
  std::vector<std::vector<std::vector<double3>>> blockDataMSDSelf;
  std::vector<std::vector<std::vector<double4>>> msdSelf;

  std::vector<std::vector<std::vector<std::size_t>>> msdOnsagerCount;
  std::vector<std::vector<std::vector<double3>>> blockDataMSDOnsager;
  std::vector<std::vector<std::vector<std::vector<double4>>>> msdOnsager;

  // The positions the displacements are taken from: those of the molecules less the affine motion of the cell.
  // A barostat (or a volume move) scales every centre of mass with the cell, about the origin: followed directly,
  // an unwrapped position r picked up (h(t) h(t0)^-1 - 1) r, a displacement that is no diffusion and grows with the
  // distance the molecule has wandered from the origin (and, summed over a component, an extensive artefact in the
  // collective displacement). Between two samples the tracked position moves by r(t) - F r(t'), F = h(t) h(t')^-1
  // the deformation of the cell; with a constant cell that is the plain displacement.
  std::vector<double3> trackedPositions;
  std::vector<double3> previousPositions;
  double3x3 previousCell{};

  void addSample(std::size_t currentCycle, std::vector<Molecule> &molecules, const double3x3 &cell);

  std::vector<std::vector<MeanSquaredDisplacementData>> result();

  /// A non-positive time step reports the lags in cycles (the Monte Carlo drivers, whose samples are cycles apart),
  /// as the end-to-end autocorrelation function does; otherwise in picoseconds.
  bool usesCycles() const { return !(timeStep > 0.0); }

  void writeOutput(std::size_t systemId, const std::vector<Component> &components,
                   std::size_t currentCycle);

  /// The whole bookkeeping (time origins, block buffers and accumulated sums) belongs to the trajectory it was
  /// sampled from: a replica-exchange swap exchanges it together with the configurations (see
  /// System::exchangeConfiguration), so that every correlation follows one continuous walker.
  friend void swap(PropertyMeanSquaredDisplacement &a, PropertyMeanSquaredDisplacement &b) noexcept
  {
    PropertyMeanSquaredDisplacement temporary = std::move(a);
    a = std::move(b);
    b = std::move(temporary);
  }

  friend Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive,
                                            const PropertyMeanSquaredDisplacement &msd);
  friend Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, PropertyMeanSquaredDisplacement &msd);
};
