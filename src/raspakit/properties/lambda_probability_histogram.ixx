module;

export module property_lambda_probability_histogram;

import std;

import finite_value;

import randomnumbers;
import archive;
import averages;
import json;
import property_block_average;

/**
 * \brief CFCMC lambda statistics: probability histogram, dU/dlambda and fluid density.
 *
 * Three statistical channels are sampled per block:
 * - the lambda visit counts (per-bin histogram), from which the Landau free-energy profile and
 *   the excess chemical potential (-ln(P(1)/P(0))/beta) follow;
 * - the thermodynamic-integration terms dU/dlambda (per-bin weighted averages), integrated with
 *   Simpson's rule to an alternative excess chemical potential;
 * - the weighted fluid density, a scalar BlockAverage whose non-linear transform
 *   ln(rho)/beta yields the ideal-gas chemical potential.
 *
 * The Wang-Landau biasing state (bias factors, scaling factor, visit histogram) is kept alongside.
 */
export struct PropertyLambdaProbabilityHistogram
{
  enum class WangLandauPhase : std::size_t
  {
    Initialize = 0,
    Sample = 1,
    AdjustBiasingFactors = 2,
    Finalize = 3,
    /// AdjustBiasingFactors for a flat histogram only (an automatic equilibration): the visits accumulate until
    /// the histogram is flat, so that a small scaling factor means a converged bias.
    AdjustBiasingFactorsWhenFlat = 4
  };

  PropertyLambdaProbabilityHistogram() {};

  PropertyLambdaProbabilityHistogram(std::size_t numberOfBlocks, std::size_t numberOfSamplePoints)
      : numberOfBlocks(numberOfBlocks),
        numberOfSamplePoints(numberOfSamplePoints),
        currentBin(0),
        // a single point has no spacing: its lambda is zero (0 times infinity would be a NaN)
        delta(numberOfSamplePoints > 1 ? 1.0 / static_cast<double>(numberOfSamplePoints - 1) : 0.0),
        histogram(numberOfSamplePoints),
        biasFactor(numberOfSamplePoints),
        bookKeepingLambda(std::vector<std::vector<double>>(numberOfBlocks, std::vector<double>(numberOfSamplePoints))),
        density(numberOfBlocks),
        computeDUdlambda(false),
        bookKeepingDUdlambda(std::vector<std::vector<std::pair<double, double>>>(
            numberOfBlocks, std::vector<std::pair<double, double>>(numberOfSamplePoints))),
        bookKeepingEnds(numberOfBlocks, std::vector<double>(2uz)),
        bookKeepingOpenEnds(numberOfBlocks, std::vector<std::pair<double, double>>(2uz))
  {
  }

  bool operator==(PropertyLambdaProbabilityHistogram const &) const = default;

  std::uint64_t versionNumber{2};
  // zero for a default-constructed histogram (Python constructs one): read uninitialized they sized the results
  std::size_t numberOfBlocks{0};

  std::size_t numberOfSamplePoints{0};
  std::size_t currentBin{0};
  double delta{0.0};
  // Derived from the system's archived coupling grid. Proposal bins still use delta.
  std::vector<double> physicalLambda;
  bool vdwOnlyGrid{false};
  double coordinate(std::size_t bin) const
  {
    return physicalLambda.empty() ? static_cast<double>(bin) * delta : physicalLambda.at(bin);
  }

  double WangLandauScalingFactor{1.0};

  std::vector<double> histogram;
  std::vector<double> biasFactor;

  // lambda-histogram: per-block visit counts per bin
  std::vector<std::vector<double>> bookKeepingLambda;

  // weighted fluid density
  BlockAverage<double> density;

  // dU/dlambda-histogram
  bool computeDUdlambda{false};
  // 1-based thermodynamic-integration group id assigned by System::assignDUdlambdaGroups();
  // 0 when this lambda coordinate is not tracked. Atoms of the corresponding fractional molecule
  // carry this id in Atom::groupId, and RunningEnergy accumulates dU/dlambda per group.
  std::uint8_t dUdlambdaGroupId{0};
  // per-block, per-bin (sum of dU/dlambda, number of samples)
  std::vector<std::vector<std::pair<double, double>>> bookKeepingDUdlambda;

  // The ends of the path (0: lambda = 0, 1: lambda = 1), where a molecule can be decoupled. A decoupled molecule has
  // the whole volume, a coupled one only the part outside the blocking pockets. That free energy is a jump next to
  // the end, not a slope: no average of dU/dlambda contains it. It follows from the samples at the end itself.
  // per block, per end: the number of samples
  std::vector<std::vector<double>> bookKeepingEnds;
  // per block, per end: (sum of dU/dlambda, number of samples) of those in which the path goes on, with every
  // decoupled molecule outside the pockets
  std::vector<std::vector<std::pair<double, double>>> bookKeepingOpenEnds;

  // The energy a finite-cutoff charge method gives the molecule of this lambda path in isolation (its self term
  // and the completion of its excluded pairs, 'System::isolatedChargeFreeEnergy'; zero for the Ewald
  // summation). The path couples it with the charges, so it is in the free energy between the ends and in the
  // integral of dU/dlambda; the ideal-gas molecule the excess chemical potential refers to has it as well. It is
  // taken off both estimates, as the swap moves, the Widom insertions and the enthalpy take it off: left in, an
  // ideal gas of SPC/E water under the Wolf method had an excess chemical potential of -245 K.
  double isolatedMoleculeEnergy{0.0};

  // fractional molecule occupancy
  std::size_t occupancyCount{0};
  std::size_t occupancyTotal{0};

  /// Sizes the statistics for another number of blocks: the samples taken so far are dropped, the settings, the
  /// biasing factors and the visits of the Wang-Landau scheme are kept.
  void setNumberOfBlocks(std::size_t blocks)
  {
    if (blocks == numberOfBlocks) return;
    numberOfBlocks = blocks;
    bookKeepingLambda.assign(blocks, std::vector<double>(numberOfSamplePoints));
    bookKeepingDUdlambda.assign(blocks, std::vector<std::pair<double, double>>(numberOfSamplePoints));
    bookKeepingEnds.assign(blocks, std::vector<double>(2uz));
    bookKeepingOpenEnds.assign(blocks, std::vector<std::pair<double, double>>(2uz));
    density = BlockAverage<double>(blocks);
  }

  /// Whether every lambda bin has at least 80% of the mean number of Wang-Landau visits.
  bool wangLandauHistogramIsFlat() const
  {
    if (histogram.empty()) return false;
    const double mean =
        std::accumulate(histogram.begin(), histogram.end(), 0.0) / static_cast<double>(histogram.size());
    return mean > 0.0 && *std::min_element(histogram.begin(), histogram.end()) >= 0.8 * mean;
  }

  /// The same for two histograms of one walk. A fractional molecule that is on one of two lambda coordinates at a
  /// time (the two sides of a serial reaction, the two boxes of the serial Gibbs swaps) visits the bins of both,
  /// and the walk is flat where the visits of all its bins are. Tested one histogram at a time, a side that was
  /// flat within itself halved its scaling factor while the other kept its own, whatever the share of the visits
  /// between the two: the walk was then pushed with two strengths.
  static bool wangLandauHistogramsAreFlat(const PropertyLambdaProbabilityHistogram& first,
                                          const PropertyLambdaProbabilityHistogram& second)
  {
    if (first.histogram.empty() || second.histogram.empty()) return false;
    const double mean = (std::accumulate(first.histogram.begin(), first.histogram.end(), 0.0) +
                         std::accumulate(second.histogram.begin(), second.histogram.end(), 0.0)) /
                        static_cast<double>(first.histogram.size() + second.histogram.size());
    const double lowest = std::min(*std::min_element(first.histogram.begin(), first.histogram.end()),
                                   *std::min_element(second.histogram.begin(), second.histogram.end()));
    return mean > 0.0 && lowest >= 0.8 * mean;
  }

  void clear()
  {
    std::fill(histogram.begin(), histogram.end(), 0.0);

    density = BlockAverage<double>(numberOfBlocks);
    for (std::size_t i = 0; i < numberOfBlocks; ++i)
    {
      std::fill(bookKeepingLambda[i].begin(), bookKeepingLambda[i].end(), 0.0);
      std::fill(bookKeepingDUdlambda[i].begin(), bookKeepingDUdlambda[i].end(),
                std::make_pair<double, double>(0.0, 0.0));
    }
    bookKeepingEnds.assign(numberOfBlocks, std::vector<double>(2uz));
    bookKeepingOpenEnds.assign(numberOfBlocks, std::vector<std::pair<double, double>>(2uz));

    occupancyCount = 0;
    occupancyTotal = 0;
  }

  // The current bin on the uniform grid the moves step along: 'binOfLambda' is its inverse, and the moves that
  // scale a molecule by it are those of a histogram without a grid of its own. It is not the coupling strength of
  // the bin where the system has given the histogram a grid that is not uniform ('physicalLambda', the grid of
  // the transition matrix): the moves along that grid take the strength from the system, and so must what is
  // reported ('currentCoordinate').
  inline double lambdaValue() const { return static_cast<double>(currentBin) * delta; }

  /// The coupling strength of the current bin: the point of 'physicalLambda' where there is one, 'lambdaValue'
  /// otherwise. The status reports printed 'lambdaValue' for it, and dU/dlambda at that value: on a grid that is
  /// not uniform both were those of another strength than the one the fractional molecule is at.
  inline double currentCoordinate() const
  {
    return currentBin < physicalLambda.size() ? physicalLambda[currentBin] : lambdaValue();
  }

  /// The grid point nearest to 'lambda': the inverse of 'lambdaValue' (exact for a lambda on the grid). The CFCMC
  /// moves step along the grid, so the lambda of a fractional molecule is always that of a bin.
  inline std::size_t binOfLambda(double lambda) const
  {
    if (numberOfSamplePoints < 2) return 0;
    const double points = static_cast<double>(numberOfSamplePoints - 1);
    return static_cast<std::size_t>(std::clamp(std::round(lambda * points), 0.0, points));
  }

  inline int selectNewBin(RandomNumber &random, double scale) const
  {
    // a single point: every step is a direct crossing of one end of the lambda path (a fraction of a bin would
    // truncate to no step at all)
    if (numberOfSamplePoints <= 1) return static_cast<int>(currentBin) + (random.uniform() < 0.5 ? -1 : 1);
    // A step of 1 .. K bins either way, K = max(1, floor(scale * points)), each with the same probability (a
    // symmetric proposal). The truncated real step it replaces was zero for every draw once scale * points fell
    // to one or below (two points from the start, ten points at the smallest scale): lambda then never moved, and
    // above that a share of the moves evaluated the full energy of a step to the bin they were in and were
    // counted as accepted, which the step-size optimization read as room to shrink further.
    const int maximumStep = std::max(1, static_cast<int>(scale * static_cast<double>(numberOfSamplePoints)));
    const int draw = std::min(2 * maximumStep - 1,
                              static_cast<int>(random.uniform() * static_cast<double>(2 * maximumStep)));
    const int step = draw < maximumStep ? draw - maximumStep : draw - maximumStep + 1;
    return static_cast<int>(currentBin) + step;
  }

  inline void setCurrentBin(std::size_t index) { currentBin = index; }

  inline void updateHistogram() { histogram[currentBin] += 1.0; }

  void sampleOccupancy(bool containsTheFractionalMolecule)
  {
    ++occupancyTotal;
    if (containsTheFractionalMolecule)
    {
      ++occupancyCount;
    }
  }

  double occupancy() const
  {
    return static_cast<double>(occupancyCount) / static_cast<double>(std::max(std::size_t{1}, occupancyTotal));
  }

  void normalize(double normalizationFactor)
  {
    for (double &bias : biasFactor)
    {
      bias -= normalizationFactor;
    }
  }

  /// Shifts the bias so that its smallest value is zero. The weight exp(-bias) of every bin is then at most
  /// one: Wang-Landau only ever lowers the bias, and exp(-bias) of the raw values overflows after a few
  /// thousand cycles, turning every weighted average into inf / inf.
  void normalizeToMinimum()
  {
    if (biasFactor.empty()) return;
    normalize(*std::min_element(biasFactor.cbegin(), biasFactor.cend()));
  }

  /// 'weightOfTheOthers' is the weight of the configuration as far as the other fractional molecules go (one
  /// where they are all decoupled, 'System::decoupledWeight'): the histogram and dU/dlambda are sampled at every
  /// lambda of this histogram itself, under its own bias (the results take it out: the free-energy profile and the
  /// excess chemical potential add the bias back, and dU/dlambda at one lambda does not feel it), in the
  /// configurations in which no other fractional molecule interacts. Where the volume changes, both weights have a
  /// factor 1 / V for every fractional molecule of another lambda ('System::fractionalSlotVolumeWeight').
  ///
  /// 'densityWeight' is the weight of the density sample, that of the configurations in which every fractional
  /// molecule is decoupled, this one included. The fugacity identity beta f = <rho>_(lambda = 0) P(0) / P(1) takes
  /// the density there: sampled at every lambda, weighted by exp(-bias), it was the density next to a fractional
  /// molecule that is nearly whole wherever the excess chemical potential is well below zero. It is a sample of
  /// the box that holds the fractional molecule, like the histogram it is divided by: the box of a serial Gibbs
  /// swap that does not hold it took a sample all the same, with the weight 1 / V of the other box where the
  /// volumes change against a weight of one while it held the molecule itself, two measures in one average.
  ///
  /// 'outsidePockets' tells whether the decoupled molecules of this path lie outside the blocking pockets
  /// ('System::decoupledMoleculesOutsidePockets'). It matters at the ends of the path only.
  void sampleHistogram(std::size_t blockIndex, double fluidDensity, double dUdlambda,
                       bool containsTheFractionalMolecule, double weightOfTheOthers, double densityWeight,
                       bool outsidePockets = true)
  {
    if (containsTheFractionalMolecule)
    {
      bookKeepingLambda[blockIndex][currentBin] += weightOfTheOthers;

      bookKeepingDUdlambda[blockIndex][currentBin].first += weightOfTheOthers * dUdlambda;
      bookKeepingDUdlambda[blockIndex][currentBin].second += weightOfTheOthers;

      if (currentBin == 0uz || currentBin + 1uz == numberOfSamplePoints)
      {
        const std::size_t end = currentBin == 0uz ? 0uz : 1uz;
        bookKeepingEnds[blockIndex][end] += weightOfTheOthers;
        if (outsidePockets)
        {
          bookKeepingOpenEnds[blockIndex][end].first += weightOfTheOthers * dUdlambda;
          bookKeepingOpenEnds[blockIndex][end].second += weightOfTheOthers;
        }
      }

      density.addSample(blockIndex, fluidDensity, densityWeight);
    }
  }

  inline double weight() const { return std::exp(-biasFactor[currentBin]); }

  void WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase phase,
                           bool containsTheFractionalMolecule = true, double value = 1.0);

  std::pair<std::vector<double>, std::vector<double>> result();

  /// With 'partnerBias' the histogram is that of the lambda the two boxes of the conventional Gibbs CFCMC moves
  /// share (see 'sampledBias'). The ends of that path are no molecule more or less in one box: at lambda = 1 the
  /// fractional molecule of this box is whole and that of the other box is gone, at lambda = 0 the other way round,
  /// and P(1) / P(0) = <M V'> / <M' V> is the ratio of the densities of the two boxes. Its free energy is the
  /// excess chemical potential of this box less that of the other box (zero for two boxes of one phase), and it is
  /// reported as that: there is no ideal-gas term to add to it, and no fugacity (reported as the excess chemical
  /// potential of the box, two boxes of the same liquid had the fugacity of an ideal gas of their density).
  std::string writeAveragesStatistics(double beta, std::optional<double> imposedChemicalPotential,
                                      std::optional<double> imposedFugacity,
                                      const std::vector<double>* partnerBias = nullptr) const;

  /// 'betweenBoxes' for the lambda that the two boxes of the conventional Gibbs CFCMC moves share: the integral of
  /// dU/dlambda is then the part of this box in the free-energy difference of the pair, and no total chemical
  /// potential or fugacity of the box is given.
  std::string writeDUdLambdaStatistics(double beta, std::optional<double> imposedChemicalPotential,
                                       std::optional<double> imposedFugacity, bool betweenBoxes = false) const;

  nlohmann::json jsonAveragesStatistics(double beta, std::optional<double> imposedChemicalPotential,
                                        std::optional<double> imposedFugacity,
                                        const std::vector<double>* partnerBias = nullptr) const;

  nlohmann::json jsonDUdLambdaStatistics(double beta, std::optional<double> imposedChemicalPotential,
                                         std::optional<double> imposedFugacity, bool betweenBoxes = false) const;

  //====================================================================================================================
  // density and ideal-gas chemical potential (scalar BlockAverage channel)

  double averagedDensity(std::size_t blockIndex) const { return density.averaged(blockIndex); }
  double averagedDensity() const { return density.averaged(); }
  std::pair<double, double> averageDensity() const { return density.average(); }

  static double idealGasChemicalPotentialTransform(double fluidDensity, double beta)
  {
    // without molecules (no density) there is no ideal-gas term: zero rather than the infinity of log(0)
    return fluidDensity > 0.0 ? std::log(fluidDensity) / beta : 0.0;
  }

  double averagedIdealGasChemicalPotential(std::size_t blockIndex, double beta) const
  {
    return idealGasChemicalPotentialTransform(density.averaged(blockIndex), beta);
  }

  double averagedIdealGasChemicalPotential(double beta) const
  {
    return idealGasChemicalPotentialTransform(density.averaged(), beta);
  }

  std::pair<double, double> averageIdealGasChemicalPotential(double beta) const
  {
    // a block without molecules has no ideal-gas term: left out of the error, rather than a zero in it
    return density.statistics(
        [beta](double d) -> std::optional<double>
        {
          if (!(d > 0.0)) return std::nullopt;
          return std::log(d) / beta;
        });
  }

  //====================================================================================================================
  // lambda probability histogram (per-bin visit counts)

  /// Visit counts pooled over all blocks.
  std::vector<double> summedLambdaBins() const
  {
    std::vector<double> summedBlocks(numberOfSamplePoints);
    for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
    {
      std::transform(summedBlocks.begin(), summedBlocks.end(), bookKeepingLambda[blockIndex].begin(),
                     summedBlocks.begin(), std::plus<double>());
    }
    return summedBlocks;
  }

  /// The visit counts normalised to a probability (unit sum); zero when nothing was sampled.
  static std::vector<double> normalizedHistogram(std::vector<double> counts)
  {
    const double total = std::accumulate(counts.begin(), counts.end(), 0.0);
    if (total > 0.0)
    {
      for (double& value : counts) value /= total;
    }
    return counts;
  }

  /// The probability histogram of one block: its own counts normalised, so blocks of different size compare bin by
  /// bin (unnormalised counts shifted every block's free-energy profile by the logarithm of its size).
  std::vector<double> averagedProbabilityHistogram(std::size_t blockIndex) const
  {
    return normalizedHistogram(bookKeepingLambda[blockIndex]);
  }

  /// The probability histogram pooled over all blocks.
  std::vector<double> averagedProbabilityHistogram() const { return normalizedHistogram(summedLambdaBins()); }

  /// The blocks that hold samples (and, for the chemical potentials, samples at both ends of the lambda path): a
  /// block that was never reached has no estimate, and taking it as zero pulled the averages and errors towards it.
  bool blockSampled(std::size_t blockIndex) const
  {
    return std::ranges::any_of(bookKeepingLambda[blockIndex], [](double count) { return count > 0.0; });
  }
  bool blockSampledAtBothEnds(std::size_t blockIndex) const
  {
    // (a path of a single point, lambda = 0 only, has one end: its one bin stood for both, and a chain that never
    // reaches lambda = 1 reported an excess chemical potential of zero, that of an ideal gas)
    return bookKeepingLambda[blockIndex].size() >= 2uz && bookKeepingLambda[blockIndex].front() > 0.0 &&
           bookKeepingLambda[blockIndex].back() > 0.0;
  }

  /// Whether the run as a whole has samples at both ends of the lambda path.
  bool sampledAtBothEnds() const
  {
    const std::vector<double> bins = summedLambdaBins();
    return bins.size() >= 2uz && bins.front() > 0.0 && bins.back() > 0.0;
  }

  std::pair<std::vector<double>, std::vector<double>> averageProbabilityHistogram() const
  {
    std::vector<double> average = averagedProbabilityHistogram();

    std::vector<std::vector<double>> blockAverages;
    blockAverages.reserve(numberOfBlocks);
    for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
      if (blockSampled(blockIndex)) blockAverages.push_back(averagedProbabilityHistogram(blockIndex));

    std::vector<double> confidenceIntervalError = blockErrorEstimate(blockAverages, average);

    return std::make_pair(average, confidenceIntervalError);
  }

  /// The confidence-interval error of each bin over the blocks that sampled that bin ('sampled(block, bin)'), from
  /// the per-block values 'blockValues(block)'. A block that did not visit a bin has no estimate of it; the zero
  /// that stands in for it in the block's values entered the spread of the bin as if it were one.
  template <typename BlockValues, typename Sampled>
  std::vector<double> binErrorEstimate(const std::vector<double> &average, BlockValues &&blockValues,
                                       Sampled &&sampled) const
  {
    std::vector<std::vector<double>> values(numberOfBlocks);
    for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
    {
      if (blockSampled(blockIndex)) values[blockIndex] = blockValues(blockIndex);
    }
    std::vector<double> confidenceIntervalError(average.size(), 0.0);
    for (std::size_t binIndex = 0; binIndex != average.size(); ++binIndex)
    {
      std::vector<double> binValues;
      binValues.reserve(numberOfBlocks);
      for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
      {
        if (binIndex < values[blockIndex].size() && sampled(blockIndex, binIndex))
        {
          binValues.push_back(values[blockIndex][binIndex]);
        }
      }
      confidenceIntervalError[binIndex] = blockErrorEstimate<double>(binValues, average[binIndex]);
    }
    return confidenceIntervalError;
  }

  //====================================================================================================================
  // Landau free-energy profile: -ln(P(lambda))/beta per bin. The histogram is sampled under the bias eta_i
  // (P_biased(i) ~ P(i) exp(eta_i), see weight()), so the unbiased profile is -ln(count_i)/beta + eta_i/beta;
  // the bias was left out, which made the profile flat (the Wang-Landau bias flattens the sampled
  // histogram) instead of showing the barrier. The excess chemical potential below adds the same
  // eta_last - eta_0 difference.

  static std::vector<double> landauFreeEnergyTransform(const std::vector<double>& bins, const std::vector<double>& bias,
                                                       double beta)
  {
    // The profile is that of the normalised unbiased distribution, P(i) = p_i exp(-eta_i) / sum_j p_j exp(-eta_j).
    // Normalising the biased histogram alone left every block with its own offset -ln(p_0)/beta: under a bias that
    // flattens a barrier that offset is set by the few visits to the improbable states, and it entered the block
    // error of every bin. The sum is taken relative to its largest term, which can be far outside exp's range.
    double largest = 0.0;
    bool found = false;
    for (std::size_t i = 0; i < bins.size(); ++i)
    {
      if (!(bins[i] > 0.0)) continue;
      const double term = std::log(bins[i]) - bias[i];
      if (!found || term > largest) largest = term;
      found = true;
    }
    double sum = 0.0;
    for (std::size_t i = 0; i < bins.size(); ++i)
    {
      if (bins[i] > 0.0) sum += std::exp(std::log(bins[i]) - bias[i] - largest);
    }
    const double logNormalization = found ? largest + std::log(sum) : 0.0;

    std::vector<double> freeEnergy(bins.size());
    for (std::size_t i = 0; i < bins.size(); ++i)
    {
      // an unsampled bin has no estimate: left at zero rather than the infinity of log(0)
      freeEnergy[i] = bins[i] > 0.0 ? (-std::log(bins[i]) + bias[i] + logNormalization) / beta : 0.0;
    }
    return freeEnergy;
  }

  /// The bias the histogram was sampled under. That is the bias of the histogram itself, but for the lambda of the
  /// conventional Gibbs CFCMC moves: the fractional molecules of the two boxes walk together (lambda_A + lambda_B
  /// = 1), and the move weighs a state with the biases of both boxes, eta_A(k) + eta_B(M - 1 - k). 'partnerBias'
  /// is then the bias of the other box in the bins of this one (eta_B(M - 1 - k) at k). With the bias of this box
  /// alone taken out, half of the bias stayed in the profile and in the free-energy difference of the ends (the
  /// Wang-Landau scheme lowers both biases alike, so each holds half of what flattens the walk).
  std::vector<double> sampledBias(const std::vector<double>* partnerBias = nullptr) const
  {
    std::vector<double> bias = biasFactor;
    if (partnerBias != nullptr && partnerBias->size() == bias.size())
    {
      for (std::size_t i = 0; i < bias.size(); ++i) bias[i] += (*partnerBias)[i];
    }
    return bias;
  }

  std::vector<double> averagedLandauFreeEnergyHistogram(std::size_t blockIndex, double beta) const
  {
    return landauFreeEnergyTransform(averagedProbabilityHistogram(blockIndex), biasFactor, beta);
  }

  std::vector<double> averagedLandauFreeEnergyHistogram(double beta) const
  {
    return landauFreeEnergyTransform(averagedProbabilityHistogram(), biasFactor, beta);
  }

  std::pair<std::vector<double>, std::vector<double>> averageLandauFreeEnergyHistogram(
      double beta, const std::vector<double>* partnerBias = nullptr) const
  {
    const std::vector<double> bias = sampledBias(partnerBias);
    std::vector<double> average = landauFreeEnergyTransform(averagedProbabilityHistogram(), bias, beta);

    // (a bin a block did not visit has no estimate in that block: its stand-in zero is left out of the error)
    std::vector<double> confidenceIntervalError = binErrorEstimate(
        average,
        [&](std::size_t blockIndex)
        { return landauFreeEnergyTransform(averagedProbabilityHistogram(blockIndex), bias, beta); },
        [&](std::size_t blockIndex, std::size_t binIndex) { return bookKeepingLambda[blockIndex][binIndex] > 0.0; });

    return std::make_pair(average, confidenceIntervalError);
  }

  //====================================================================================================================
  // excess chemical potential from the histogram: -ln(P(lambda=1)/P(lambda=0))/beta of the sampled (biased)
  // histogram; the callers add the bias difference (eta_last - eta_0)/beta (see landauFreeEnergyTransform)

  static double excessChemicalPotentialTransform(const std::vector<double> &bins, double beta)
  {
    // no estimate without samples at both ends of the lambda path
    if (!(bins.front() > 0.0) || !(bins.back() > 0.0)) return 0.0;
    return -std::log(bins.back() / bins.front()) / beta;
  }

  double averagedExcessChemicalPotential(std::size_t blockIndex, double beta) const
  {
    if (!blockSampledAtBothEnds(blockIndex)) return 0.0;
    return excessChemicalPotentialTransform(bookKeepingLambda[blockIndex], beta) - isolatedMoleculeEnergy;
  }

  double averagedExcessChemicalPotential(double beta) const
  {
    if (!sampledAtBothEnds()) return 0.0;
    return excessChemicalPotentialTransform(summedLambdaBins(), beta) - isolatedMoleculeEnergy;
  }

  std::pair<double, double> averageExcessChemicalPotential(double beta) const
  {
    double average = averagedExcessChemicalPotential(beta);

    std::vector<double> blockAverages;
    for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
      if (blockSampledAtBothEnds(blockIndex)) blockAverages.push_back(averagedExcessChemicalPotential(blockIndex, beta));

    double confidenceIntervalError = blockErrorEstimate<double>(blockAverages, average);

    return std::make_pair(average, confidenceIntervalError);
  }

  //====================================================================================================================

  /// Whether the total chemical potential and the fugacity have an estimate: samples at both ends of the lambda
  /// path and molecules. Without either, one of the terms is missing (the excess term, or the ideal-gas term, minus
  /// infinity), and the sum of the other terms alone was reported.
  bool chemicalPotentialEstimated() const { return sampledAtBothEnds() && density.averaged() > 0.0; }
  bool blockChemicalPotentialEstimated(std::size_t blockIndex) const
  {
    return blockSampledAtBothEnds(blockIndex) && density.averaged(blockIndex) > 0.0;
  }

  std::pair<double, double> averageTotalChemicalPotential(double beta, double bias) const
  {
    if (!chemicalPotentialEstimated()) return {0.0, 0.0};
    double average = averagedExcessChemicalPotential(beta) + averagedIdealGasChemicalPotential(beta) + bias;

    std::vector<double> blockAverages;
    for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
      if (blockChemicalPotentialEstimated(blockIndex))
        blockAverages.push_back(averagedExcessChemicalPotential(blockIndex, beta) +
                                averagedIdealGasChemicalPotential(blockIndex, beta) + bias);

    double confidenceIntervalError = blockErrorEstimate<double>(blockAverages, average);

    return std::make_pair(average, confidenceIntervalError);
  }

  /// The fugacity of a total chemical potential. Without molecules (no density) there is none: the ideal-gas
  /// chemical potential of an empty box is minus infinity, and with that term left at zero the excess term alone
  /// made an empty box report a fugacity of exp(beta mu_ex) / beta (as PropertyWidom::fugacityTransform did).
  static double fugacityOfChemicalPotential(double fluidDensity, double totalChemicalPotential, double beta)
  {
    return fluidDensity > 0.0 ? std::exp(beta * totalChemicalPotential) / beta : 0.0;
  }

  std::pair<double, double> averageFugacity(double beta, double bias) const
  {
    if (!chemicalPotentialEstimated()) return {0.0, 0.0};
    double average = fugacityOfChemicalPotential(
        density.averaged(),
        averagedExcessChemicalPotential(beta) + averagedIdealGasChemicalPotential(beta) + bias, beta);

    std::vector<double> blockAverages;
    for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
      if (blockChemicalPotentialEstimated(blockIndex))
        blockAverages.push_back(fugacityOfChemicalPotential(
            density.averaged(blockIndex),
            averagedExcessChemicalPotential(blockIndex, beta) + averagedIdealGasChemicalPotential(blockIndex, beta) +
                bias,
            beta));

    double confidenceIntervalError = blockErrorEstimate<double>(blockAverages, average);

    return std::make_pair(average, confidenceIntervalError);
  }

  //====================================================================================================================
  // dU/dlambda (thermodynamic integration; per-bin weighted averages)

  /// Per-bin average of (sum, count) accumulators.
  static std::vector<double> binAverages(const std::vector<std::pair<double, double>> &bins)
  {
    std::vector<double> averagedData(bins.size());
    std::transform(bins.cbegin(), bins.cend(), averagedData.begin(), [](const std::pair<double, double> &sample)
                   { return sample.first / (sample.second > 0.0 ? sample.second : 1.0); });
    return averagedData;
  }

  /// dU/dlambda accumulators pooled over all blocks.
  std::vector<std::pair<double, double>> summedDUdlambdaBins() const
  {
    std::vector<std::pair<double, double>> summedBlocks(numberOfSamplePoints);
    for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
    {
      std::transform(summedBlocks.begin(), summedBlocks.end(), bookKeepingDUdlambda[blockIndex].begin(),
                     summedBlocks.begin(), pairSum<double, double>);
    }
    return summedBlocks;
  }

  /// The samples at one end of the path, and those of them outside the pockets, as (sum of dU/dlambda, number).
  struct EndSamples
  {
    double all{};
    std::pair<double, double> open{};

    bool restricted() const { return open.second < all; }
    /// The fraction of the samples that lies outside the pockets (one without samples: nothing is known to be blocked).
    double openFraction() const { return all > 0.0 ? open.second / all : 1.0; }
  };

  EndSamples endSamples(std::size_t blockIndex, std::size_t end) const
  {
    return {bookKeepingEnds[blockIndex][end], bookKeepingOpenEnds[blockIndex][end]};
  }
  EndSamples endSamples(std::size_t end) const
  {
    EndSamples sum{};
    for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
    {
      const EndSamples block = endSamples(blockIndex, end);
      sum.all += block.all;
      sum.open = pairSum(sum.open, block.open);
    }
    return sum;
  }

  /// Whether some sample at an end of the path was inside a blocking pocket.
  bool pathIsRestricted() const { return endSamples(0uz).restricted() || endSamples(1uz).restricted(); }

  /// The free energy, over the whole path, of keeping the molecule out of the blocking pockets: -ln f / beta for
  /// the molecule that couples from lambda = 0, with f the fraction of the decoupled molecules outside the pockets,
  /// and the reverse for a molecule that is decoupled at lambda = 1 (a reactant of a parallel reaction). To be added
  /// to the integral of dU/dlambda. The histogram has it: it counts lambda = 0 in the whole volume.
  static double pocketFreeEnergy(const EndSamples& first, const EndSamples& last, double beta)
  {
    if (!(first.openFraction() > 0.0) || !(last.openFraction() > 0.0)) return 0.0;
    return (std::log(last.openFraction()) - std::log(first.openFraction())) / beta;
  }
  double averagedPocketFreeEnergy(std::size_t blockIndex, double beta) const
  {
    return pocketFreeEnergy(endSamples(blockIndex, 0uz), endSamples(blockIndex, 1uz), beta);
  }
  double averagedPocketFreeEnergy(double beta) const
  {
    return pocketFreeEnergy(endSamples(0uz), endSamples(1uz), beta);
  }

  /// The averages the integral starts and ends with are those next to the ends: over the samples outside the pockets.
  /// (Inside a pocket a molecule can lie in the framework, where dU/dlambda at lambda = 0 is large.)
  static std::vector<double> withOpenEnds(std::vector<double> averages, const EndSamples& first, const EndSamples& last)
  {
    if (averages.empty()) return averages;
    if (first.restricted() && first.open.second > 0.0) averages.front() = first.open.first / first.open.second;
    if (last.restricted() && last.open.second > 0.0) averages.back() = last.open.first / last.open.second;
    return averages;
  }

  std::vector<double> averagedDUdlambda(std::size_t blockIndex) const
  {
    return withOpenEnds(binAverages(bookKeepingDUdlambda[blockIndex]), endSamples(blockIndex, 0uz),
                        endSamples(blockIndex, 1uz));
  }

  /// Whether a block has an average of dU/dlambda in a bin: a sample there, and at an end of the path one outside
  /// the blocking pockets. The average of an end is that of its samples outside the pockets ('withOpenEnds'); a
  /// block whose samples at an end all lay inside a pocket has none, and what 'averagedDUdlambda' holds for it is
  /// the average inside the pockets (a molecule in the framework, where dU/dlambda at lambda = 0 is large). Taken
  /// for an estimate by its number of samples alone, that value was in the error of the bin and in the averages
  /// per block of the thermodynamic integration.
  bool blockHasDUdlambdaEstimate(std::size_t blockIndex, std::size_t binIndex) const
  {
    const std::vector<std::pair<double, double>>& bins = bookKeepingDUdlambda[blockIndex];
    if (binIndex >= bins.size() || !(bins[binIndex].second > 0.0)) return false;
    const auto open = [&](std::size_t end)
    {
      const EndSamples samples = endSamples(blockIndex, end);
      return !samples.restricted() || samples.open.second > 0.0;
    };
    if (binIndex == 0uz && !open(0uz)) return false;
    if (binIndex + 1uz == bins.size() && !open(1uz)) return false;
    return true;
  }

  std::vector<double> averagedDUdlambda() const
  {
    return withOpenEnds(binAverages(summedDUdlambdaBins()), endSamples(0uz), endSamples(1uz));
  }

  std::pair<std::vector<double>, std::vector<double>> averageDuDlambda() const
  {
    std::vector<double> average = averagedDUdlambda();

    // (a bin without a dU/dlambda sample in a block has no estimate there: its stand-in zero is left out of the
    // error)
    std::vector<double> confidenceIntervalError = binErrorEstimate(
        average, [&](std::size_t blockIndex) { return averagedDUdlambda(blockIndex); },
        [&](std::size_t blockIndex, std::size_t binIndex) { return blockHasDUdlambdaEstimate(blockIndex, binIndex); });

    return std::make_pair(average, confidenceIntervalError);
  }

  //====================================================================================================================
  // excess chemical potential from thermodynamic integration: Simpson's rule over <dU/dlambda>

  /// Composite Simpson's rule over the lambda grid (spacing delta). The 1/3 rule requires an even
  /// number of intervals; for an odd number of intervals the last three are integrated with the
  /// 3/8 rule (same fourth-order accuracy), so any grid size is handled exactly.
  double simpsonIntegral(const std::vector<double> &data) const
  {
    const std::size_t n = data.size();
    if (n < 2uz) return 0.0;
    if (!physicalLambda.empty())
    {
      if (physicalLambda.size() != n) throw std::invalid_argument("Lambda grid and histogram sizes differ");
      // Integrate local quadratic interpolants on unequal intervals. For a VDW-only
      // probe the endpoint at one also gives the zero derivative at the end of
      // the active half of the path. The remaining interval contributes nothing.
      auto node = [&](std::size_t i) { return vdwOnlyGrid ? std::min(0.5, coordinate(i)) : coordinate(i); };
      double integral = 0.0;
      for (std::size_t i = 0; i + 1 < n; i += 2)
      {
        const double h = node(i + 1) - node(i);
        const double k = i + 2 < n ? node(i + 2) - node(i + 1) : 0.0;
        if (h == 0.0) break;
        if (k == 0.0)
        {
          integral += 0.5 * h * (data[i] + data[i + 1]);
          break;
        }
        integral += (h + k) / 6.0 * ((2.0 - k / h) * data[i] +
                     (h + k) * (h + k) / (h * k) * data[i + 1] + (2.0 - h / k) * data[i + 2]);
      }
      return integral;
    }
    if (n == 2uz) return 0.5 * delta * (data[0] + data[1]);

    const std::size_t intervals = n - 1uz;
    const std::size_t oneThirdIntervals = (intervals % 2uz == 0uz) ? intervals : intervals - 3uz;

    double sum = 0.0;
    if (oneThirdIntervals > 0uz)
    {
      double weighted = data[0] + data[oneThirdIntervals];
      for (std::size_t i = 1; i < oneThirdIntervals; ++i)
      {
        weighted += (i % 2uz != 0uz) ? 4.0 * data[i] : 2.0 * data[i];
      }
      sum += weighted * (delta / 3.0);
    }

    if (intervals % 2uz != 0uz)
    {
      const std::size_t s = oneThirdIntervals;
      sum += (3.0 * delta / 8.0) * (data[s] + 3.0 * data[s + 1] + 3.0 * data[s + 2] + data[s + 3]);
    }

    return sum;
  }

  /// Whether both ends have a sample outside the pockets, or no samples: without one the free energy of the pockets
  /// has no estimate.
  static bool endsAreOpen(const EndSamples& first, const EndSamples& last)
  {
    return first.openFraction() > 0.0 && last.openFraction() > 0.0;
  }

  /// The blocks whose integral over lambda is an estimate: those with a dU/dlambda sample in every bin. A bin
  /// without one enters the integral as zero, so a block that visited part of the lambda path gave part of the
  /// integral (the blocks were taken when any bin was visited, or, for the total chemical potential and the
  /// fugacity, when the density was sampled).
  bool blockSampledAtEveryLambda(std::size_t blockIndex) const
  {
    return bookKeepingDUdlambda[blockIndex].size() >= 2uz &&
           endsAreOpen(endSamples(blockIndex, 0uz), endSamples(blockIndex, 1uz)) &&
           std::ranges::all_of(bookKeepingDUdlambda[blockIndex],
                               [](const std::pair<double, double> &sample) { return sample.second > 0.0; });
  }

  /// The same for the run, and with molecules, for the total chemical potential and the fugacity: a bin never
  /// sampled entered the integral as zero, and without molecules only the excess term was left.
  bool sampledAtEveryLambda() const
  {
    const auto bins = summedDUdlambdaBins();
    return bins.size() >= 2uz && endsAreOpen(endSamples(0uz), endSamples(1uz)) &&
           std::ranges::all_of(bins, [](const std::pair<double, double> &sample) { return sample.second > 0.0; });
  }
  bool integratedChemicalPotentialEstimated() const { return sampledAtEveryLambda() && density.averaged() > 0.0; }
  bool blockIntegratedChemicalPotentialEstimated(std::size_t blockIndex) const
  {
    return blockSampledAtEveryLambda(blockIndex) && density.averaged(blockIndex) > 0.0;
  }

  /// The integral over lambda, with the free energy of the blocking pockets (zero, no estimate, unless every bin has
  /// a dU/dlambda sample: an unvisited bin entered the integral as zero).
  double averagedExcessChemicalPotentialDUdlambda(std::size_t blockIndex, double beta) const
  {
    if (!blockSampledAtEveryLambda(blockIndex)) return 0.0;
    return simpsonIntegral(averagedDUdlambda(blockIndex)) + averagedPocketFreeEnergy(blockIndex, beta) -
           isolatedMoleculeEnergy;
  }

  double averagedExcessChemicalPotentialDUdlambda(double beta) const
  {
    if (!sampledAtEveryLambda()) return 0.0;
    return simpsonIntegral(averagedDUdlambda()) + averagedPocketFreeEnergy(beta) - isolatedMoleculeEnergy;
  }

  std::pair<double, double> averageExcessChemicalPotentialDUdlambda(double beta) const
  {
    if (!sampledAtEveryLambda()) return {0.0, 0.0};
    double average = averagedExcessChemicalPotentialDUdlambda(beta);

    std::vector<double> blockAverages;
    for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
      if (blockSampledAtEveryLambda(blockIndex))
        blockAverages.push_back(averagedExcessChemicalPotentialDUdlambda(blockIndex, beta));

    double confidenceIntervalError = blockErrorEstimate<double>(blockAverages, average);

    return std::make_pair(average, confidenceIntervalError);
  }

  //====================================================================================================================

  std::pair<double, double> averageTotalChemicalPotential(double beta) const
  {
    if (!integratedChemicalPotentialEstimated()) return {0.0, 0.0};
    double average = averagedExcessChemicalPotentialDUdlambda(beta) + averagedIdealGasChemicalPotential(beta);

    std::vector<double> blockAverages;
    for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
      if (blockIntegratedChemicalPotentialEstimated(blockIndex))
        blockAverages.push_back(averagedExcessChemicalPotentialDUdlambda(blockIndex, beta) +
                                averagedIdealGasChemicalPotential(blockIndex, beta));

    double confidenceIntervalError = blockErrorEstimate<double>(blockAverages, average);

    return std::make_pair(average, confidenceIntervalError);
  }

  std::pair<double, double> averageFugacityDUdlambda(double beta) const
  {
    if (!integratedChemicalPotentialEstimated()) return {0.0, 0.0};
    double average = fugacityOfChemicalPotential(
        density.averaged(), averagedExcessChemicalPotentialDUdlambda(beta) + averagedIdealGasChemicalPotential(beta),
        beta);

    std::vector<double> blockAverages;
    for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
      if (blockIntegratedChemicalPotentialEstimated(blockIndex))
        blockAverages.push_back(fugacityOfChemicalPotential(
            density.averaged(blockIndex),
            averagedExcessChemicalPotentialDUdlambda(blockIndex, beta) +
                averagedIdealGasChemicalPotential(blockIndex, beta),
            beta));

    double confidenceIntervalError = blockErrorEstimate<double>(blockAverages, average);

    return std::make_pair(average, confidenceIntervalError);
  }

  void readBiasingFile(std::filesystem::path path);
  void writeBiasingFile(std::filesystem::path path);

  friend Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive,
                                            const PropertyLambdaProbabilityHistogram &p);

  friend Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, PropertyLambdaProbabilityHistogram &p);
};
