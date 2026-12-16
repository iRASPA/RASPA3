module;

export module averages;

import std;

import archive;

/**
 * \enum confidenceLevel
 * \brief Represents the different confidence levels for statistical calculations.
 */
export enum class confidenceLevel : int {
  percent_80 = 0,  ///< 80% confidence level.
  percent_90 = 1,  ///< 90% confidence level.
  percent_95 = 2,  ///< 95% confidence level.
  percent_98 = 3,  ///< 98% confidence level.
  percent_99 = 4   ///< 99% confidence level.
};

/**
 * \brief Table of standard normal deviates for different confidence levels and degrees of freedom.
 *
 * The table is indexed by degrees of freedom (number of bins - 1) and confidence level.
 * Values are sourced from the t-distribution critical values.
 * \see
 * https://sphweb.bumc.bu.edu/otlt/MPH-Modules/PH717-QuantCore/PH717-Module6-RandomError/PH717-Module6-RandomError11.html
 */
export constexpr inline std::array<std::array<double, 5>, 21> standardNormalDeviates{
    {{0.0, 0.0, 0.0, 0.0, 0.0},           {3.078, 6.314, 12.71, 31.82, 63.66}, {1.886, 2.920, 4.303, 6.965, 9.925},
     {1.638, 2.353, 3.182, 4.541, 5.841}, {1.533, 2.132, 2.776, 3.747, 4.604}, {1.476, 2.015, 2.571, 3.365, 4.032},
     {1.440, 1.943, 2.447, 3.143, 3.707}, {1.415, 1.895, 2.365, 2.998, 3.499}, {1.397, 1.860, 2.306, 2.896, 3.355},
     {1.383, 1.833, 2.262, 2.821, 3.250}, {1.372, 1.812, 2.228, 2.764, 3.169}, {1.362, 1.796, 2.201, 2.718, 3.106},
     {1.356, 1.782, 2.179, 2.681, 3.055}, {1.350, 1.771, 2.160, 2.650, 3.012}, {1.345, 1.761, 2.145, 2.624, 2.977},
     {1.341, 1.753, 2.131, 2.602, 2.947}, {1.337, 1.746, 2.120, 2.583, 2.921}, {1.333, 1.740, 2.110, 2.567, 2.898},
     {1.330, 1.734, 2.101, 2.552, 2.878}, {1.328, 1.729, 2.093, 2.539, 2.861}, {1.325, 1.725, 2.086, 2.528, 2.845}}};

/**
 * \brief Number of bins to use in block error estimation (must be less than 22).
 */
const int numberOfBins = 5;

/**
 * \brief Chosen confidence level for statistical calculations.
 */
export const int chosenConfidenceLevel = int(confidenceLevel::percent_95);

/**
 * \brief Standard normal deviate corresponding to the chosen confidence level and number of bins.
 */
constexpr double standardNormalDeviate = standardNormalDeviates[numberOfBins - 1][chosenConfidenceLevel];

/**
 * \brief Two-sided critical value of the Student t-distribution for the chosen confidence level.
 *
 * Taken from 'standardNormalDeviates' up to 20 degrees of freedom; beyond the table (more than 21 blocks) from the
 * Cornish-Fisher expansion of the t quantile around the normal quantile z, which agrees with the tabulated values
 * to about 1e-4 at 21 degrees of freedom and improves as the number of degrees of freedom grows.
 */
export inline double studentTCriticalValue(std::size_t degreesOfFreedom)
{
  if (degreesOfFreedom < standardNormalDeviates.size())
  {
    return standardNormalDeviates[degreesOfFreedom][chosenConfidenceLevel];
  }
  // two-sided normal quantiles for the 80, 90, 95, 98, and 99% confidence levels
  constexpr std::array<double, 5> normalQuantiles{1.2815515655446004, 1.6448536269514722, 1.959963984540054,
                                                  2.3263478740408408, 2.5758293035489004};
  const double z = normalQuantiles[chosenConfidenceLevel];
  const double z2 = z * z;
  const double nu = static_cast<double>(degreesOfFreedom);
  return z + z * (z2 + 1.0) / (4.0 * nu) + z * ((5.0 * z2 + 16.0) * z2 + 3.0) / (96.0 * nu * nu) +
         z * (((3.0 * z2 + 19.0) * z2 + 17.0) * z2 - 15.0) / (384.0 * nu * nu * nu);
}

/**
 * \brief Component-wise sum of two pairs.
 *
 * Adds the corresponding members of two \c std::pair values. Serves as the reduction operator for
 * per-block book-keeping, where a pair typically holds an accumulated quantity together with its
 * accumulated weight.
 *
 * \tparam A Type of the first pair member.
 * \tparam B Type of the second pair member.
 * \param lhs Left-hand pair.
 * \param rhs Right-hand pair.
 * \return A pair whose members are the component-wise sums of \p lhs and \p rhs.
 */
export template <typename A, typename B>
std::pair<A, B> pairSum(const std::pair<A, B> &lhs, const std::pair<A, B> &rhs)
{
  return std::make_pair(lhs.first + rhs.first, lhs.second + rhs.second);
}

/**
 * \brief Calculates the mean and confidence interval of a dataset.
 *
 * Computes the mean and the confidence interval based on the standard error and the standard normal deviate.
 *
 * \param data Reference to a vector containing the data samples.
 * \return A pair where the first element is the mean and the second is the confidence interval.
 */
export inline std::pair<double, double> meanConfidence(std::vector<double> &data)
{
  // No data has no mean, and fewer than three blocks give no error estimate (as in blockErrorEstimate): both are
  // reported as zero rather than as the 0/0 of the formulas, a not-a-number that the fast-math build cannot test
  // for and that the JSON writer then printed as a bare 'nan' token.
  if (data.empty()) return {0.0, 0.0};
  double size = static_cast<double>(data.size());
  double mean = std::accumulate(data.begin(), data.end(), 0.0) / size;
  if (data.size() < 3) return {mean, 0.0};
  double sumOfSquaresDiff = std::accumulate(data.begin(), data.end(), 0.0,
                                            [mean](double acc, double x) { return acc + (x - mean) * (x - mean); });

  double standardError = std::sqrt(sumOfSquaresDiff / (size * (size - 1.0)));

  // the Student-t value of the blocks actually given (the callers pass the defined blocks only, not always all of
  // them): the constant of the configured number of blocks overstated or understated the interval otherwise
  return {mean, standardError * studentTCriticalValue(data.size() - 1)};
}

/**
 * \brief Requirements for a value type that supports block-average error estimation.
 *
 * A block-averageable value is anything for which the block-error kernel can be evaluated:
 * the per-block deviations from the mean, their element-wise squares, scaling by a scalar and
 * in-place accumulation. In addition an element-wise \c sqrt() must be callable (resolved through
 * ADL for the property data structs and through \c std::sqrt for \c double via the std-swap idiom).
 * A correctly shaped zero is obtained as \c 0.0*value, so vector-backed types keep their size.
 */
export template <typename T>
concept BlockAverageable = requires(T value, double scalar) {
  { value - value } -> std::convertible_to<T>;
  { value * value } -> std::convertible_to<T>;
  { scalar * value } -> std::convertible_to<T>;
  { value += value };
};

/**
 * \brief Requirements for a raw-fluctuation-term type that yields a composite property.
 *
 * Some properties (e.g. the enthalpy of adsorption or partial molar properties) cannot be
 * block-averaged directly because they are non-linear functions of ensemble averages. Instead, the
 * linear fluctuation contributions are accumulated per block (they must support \c += for
 * accumulation, \c scalar*terms for weighting, and \c terms/scalar for normalisation), and a
 * non-linear reduction \c compositeProperty() then produces the derived quantity. That derived
 * quantity must itself be \ref BlockAverageable so its error can be estimated across blocks.
 * \c zeroCompositeProperty() supplies a correctly-shaped zero of the derived type (the composite
 * of zero-valued terms is not a valid zero, since the reduction is non-linear).
 */
export template <typename Terms>
concept CompositePropertyTerms = requires(Terms terms, double scalar) {
  { terms += terms };
  { scalar * terms } -> std::convertible_to<Terms>;
  { terms / scalar } -> std::convertible_to<Terms>;
  { terms.compositeProperty() } -> BlockAverageable;
  { terms.zeroCompositeProperty() } -> BlockAverageable;
};

/**
 * \brief Estimates the confidence-interval error from a set of block averages.
 *
 * Given the already-selected per-block averages and the overall average, computes the
 * standard deviation of the block estimates and scales it by the Student-t deviate for the
 * chosen confidence level. Returns a zero-valued error (shaped like \p average) when fewer
 * than three blocks are available.
 *
 * \tparam T A BlockAverageable value type (e.g. double, LoadingData, EnergyStatus, ...).
 * \param blockAverages The accepted per-block averages.
 * \param average The overall average.
 * \return The confidence-interval error, shaped like \p average.
 */
export template <BlockAverageable T>
T blockErrorEstimate(const std::vector<T> &blockAverages, const T &average)
{
  // The concept resolves sqrt via the std-swap idiom (using std::sqrt;) so both double and the data structs work through ADL.
  using std::sqrt;

  // A correctly-sized zero is derived as 0.0 * average, so vector-backed types keep their dimensions
  T sumOfSquares = 0.0 * average;
  for (const T &blockAverage : blockAverages)
  {
    T deviation = blockAverage - average;
    sumOfSquares += deviation * deviation;
  }

  T confidenceIntervalError = 0.0 * average;
  std::size_t numberOfSamples = blockAverages.size();
  if (numberOfSamples >= 3)
  {
    std::size_t degreesOfFreedom = numberOfSamples - 1;
    T standardDeviation = sqrt((1.0 / static_cast<double>(degreesOfFreedom)) * sumOfSquares);
    T standardError = (1.0 / std::sqrt(static_cast<double>(numberOfSamples))) * standardDeviation;
    double intermediateStandardNormalDeviate = studentTCriticalValue(degreesOfFreedom);
    confidenceIntervalError = intermediateStandardNormalDeviate * standardError;
  }

  return confidenceIntervalError;
}

/**
 * \brief Estimates the confidence-interval error from leave-one-out estimates (the jackknife).
 *
 * Every estimate is made from all blocks but one. Such estimates share most of their data and lie a factor
 * numberOfBlocks - 1 closer together than estimates from single blocks; the factor (numberOfBlocks - 1) in the
 * variance corrects for that. For an average over blocks of equal weight the result is identical to that of
 * \ref blockErrorEstimate. Estimates that could not be made are left out of the mean squared deviation.
 *
 * \tparam T A BlockAverageable value type (e.g. double, LoadingData, EnergyStatus, ...).
 * \param leaveOneOutEstimates The estimates from all blocks but one.
 * \param average The estimate from all blocks.
 * \param numberOfBlocks The number of blocks with data.
 * \return The confidence-interval error, shaped like \p average; zero with fewer than three estimates.
 */
export template <BlockAverageable T>
T jackknifeErrorEstimate(const std::vector<T> &leaveOneOutEstimates, const T &average, std::size_t numberOfBlocks)
{
  using std::sqrt;

  T sumOfSquares = 0.0 * average;
  for (const T &estimate : leaveOneOutEstimates)
  {
    T deviation = estimate - average;
    sumOfSquares += deviation * deviation;
  }

  const std::size_t numberOfEstimates = leaveOneOutEstimates.size();
  if (numberOfEstimates < 3) return 0.0 * average;
  const double factor = static_cast<double>(numberOfBlocks - 1) / static_cast<double>(numberOfEstimates);
  T standardError = sqrt(factor * sumOfSquares);
  return studentTCriticalValue(numberOfEstimates - 1) * standardError;
}

/**
 * \brief Estimates the confidence-interval error directly from a block book-keeping container.
 *
 * Convenience overload that also performs the standard "at least half filled" block selection:
 * a block is used only when its accumulated weight exceeds half of the weight of the first block.
 * The per-block average is obtained through \p perBlockAverage.
 *
 * \tparam T A BlockAverageable value type.
 * \tparam BookKeeping A container of std::pair<value, weight>.
 * \tparam PerBlockAverage Callable taking a block index and returning the block average of type T.
 * \param bookKeeping The per-block accumulators paired with their weights.
 * \param average The overall average.
 * \param perBlockAverage Callable returning the average of a single block.
 * \return The confidence-interval error, shaped like \p average.
 */
export template <BlockAverageable T, typename BookKeeping, typename PerBlockAverage>
T blockErrorEstimate(const BookKeeping &bookKeeping, const T &average, PerBlockAverage perBlockAverage)
{
  std::vector<T> blockAverages;
  // the weights of a biased run are at most one: a reference of max(1, first weight) dropped all its blocks
  const double reference = bookKeeping.empty() ? 0.0 : bookKeeping.front().second;
  for (std::size_t blockIndex = 0; blockIndex != bookKeeping.size(); ++blockIndex)
  {
    if (bookKeeping[blockIndex].second > 0.0 && bookKeeping[blockIndex].second > 0.5 * reference)
    {
      blockAverages.push_back(perBlockAverage(blockIndex));
    }
  }
  return blockErrorEstimate<T>(blockAverages, average);
}

/**
 * \brief Estimates the per-element confidence-interval error for histogram-valued properties.
 *
 * Element-wise counterpart of \ref blockErrorEstimate for properties whose value is a
 * \c std::vector<T> (radial distribution functions, energy/number histograms,
 * lambda probability histograms, ...). Every supplied block is used, so callers apply any
 * block selection before calling.
 *
 * \tparam T A BlockAverageable value type that additionally supports \c T/double and \c sqrt(T).
 * \param blockAverages The per-block histograms (each sized like \p average).
 * \param average The overall per-element average.
 * \return The per-element confidence-interval error, sized like \p average.
 */
export template <BlockAverageable T>
std::vector<T> blockErrorEstimate(const std::vector<std::vector<T>> &blockAverages, const std::vector<T> &average)
{
  using std::sqrt;

  std::vector<T> confidenceIntervalError;
  confidenceIntervalError.reserve(average.size());
  for (const T &value : average) confidenceIntervalError.push_back(0.0 * value);

  std::size_t numberOfSamples = blockAverages.size();
  if (numberOfSamples >= 3)
  {
    std::size_t degreesOfFreedom = numberOfSamples - 1;
    double intermediateStandardNormalDeviate = studentTCriticalValue(degreesOfFreedom);
    for (std::size_t binIndex = 0; binIndex != average.size(); ++binIndex)
    {
      T sumOfSquares = 0.0 * average[binIndex];
      for (const std::vector<T> &blockAverage : blockAverages)
      {
        T deviation = blockAverage[binIndex] - average[binIndex];
        sumOfSquares += deviation * deviation;
      }
      T standardDeviation = sqrt(sumOfSquares / static_cast<double>(degreesOfFreedom));
      T standardError = standardDeviation / std::sqrt(static_cast<double>(numberOfSamples));
      confidenceIntervalError[binIndex] = intermediateStandardNormalDeviate * standardError;
    }
  }

  return confidenceIntervalError;
}

/**
 * \brief Manages block error estimation for statistical analysis.
 *
 * The BlockErrorEstimation struct keeps track of the sampling process for block error analysis.
 * It divides the total number of samples into bins and updates the current bin as samples are processed.
 */
export struct BlockErrorEstimation
{
  std::uint64_t versionNumber{1};  ///< Version number for serialization.

  std::size_t numberOfBins{};          ///< Total number of bins.
  std::size_t currentSample{0};        ///< Current sample index.
  std::size_t numberOfSamples;         ///< Total number of samples.
  std::size_t currentBin{0};           ///< Current bin index.
  double binSize{};                    ///< Size of each bin.
  std::vector<std::size_t> nextBin{};  ///< Indices of the next bin boundaries.

  /**
   * \brief Default constructor.
   *
   * Initializes a BlockErrorEstimation object with default values.
   */
  BlockErrorEstimation() {};

  /**
   * \brief Constructs a BlockErrorEstimation with specified parameters.
   *
   * Initializes the BlockErrorEstimation with the given number of bins and samples, and calculates the bin sizes.
   *
   * \param size Number of bins.
   * \param numberOfSamples Total number of samples.
   */
  BlockErrorEstimation(std::size_t size, std::size_t numberOfSamples)
      : numberOfBins(size), numberOfSamples(numberOfSamples), nextBin(size)
  {
    binSize = static_cast<double>(numberOfSamples) / static_cast<double>(numberOfBins);
    for (std::size_t i = 0; i != numberOfBins; ++i)
    {
      nextBin[i] = static_cast<std::size_t>(static_cast<double>(i + 1) * binSize);
    }
  }

  /**
   * \brief Updates the current sample and bin index.
   *
   * Sets the current sample index and the bin it falls in: the number of bin boundaries at or below it, at most the
   * last bin. Derived from the sample alone, so a run resumed past a boundary (a restart), boundaries that coincide
   * (fewer samples than bins) and samples in any order all land in the right bin; stepping to the next boundary only on
   * equality stranded the bin in all three cases, and could step past the last bin.
   *
   * \param sample The current sample index.
   */
  void setCurrentSample(std::size_t sample)
  {
    currentSample = sample;
    if (numberOfBins == 0) return;
    const std::size_t boundariesPassed =
        static_cast<std::size_t>(std::upper_bound(nextBin.begin(), nextBin.end(), sample) - nextBin.begin());
    currentBin = std::min(boundariesPassed, numberOfBins - 1);
  }

  bool operator==(BlockErrorEstimation const &) const = default;

  friend Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const BlockErrorEstimation &blockerror);
  friend Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, BlockErrorEstimation &blockerror);
};
