module;

export module property_block_average;

import std;

import archive;
import averages;

/**
 * \brief Requirements for a sample type that can be block-averaged directly.
 *
 * The per-block accumulators require weighted accumulation (\c += and \c scalar*sample) and
 * normalisation by the accumulated weight (\c sample/scalar). The value itself must be
 * \ref BlockAverageable so its confidence-interval error can be estimated.
 */
export template <typename Sample>
concept DirectlyAverageable = BlockAverageable<Sample> && requires(Sample sample, double scalar) {
  { sample / scalar } -> std::convertible_to<Sample>;
};

template <typename Sample>
struct BlockAverageDataType
{
  using type = Sample;
};

template <CompositePropertyTerms Sample>
struct BlockAverageDataType<Sample>
{
  using type = std::remove_cvref_t<decltype(std::declval<Sample>().compositeProperty())>;
};

/**
 * \brief Generic block-averaging accumulator for simulation properties.
 *
 * Owns the per-block book-keeping (accumulated weighted samples plus accumulated weights) and
 * provides the complete statistical pipeline: per-block averages, the overall average, and the
 * confidence-interval error estimated from the spread of the block averages.
 *
 * Two families of properties are supported through the same interface:
 * - **Direct** properties (\ref DirectlyAverageable): the block average is the normalised
 *   accumulator itself and the overall average pools all blocks (weighted mean).
 * - **Composite** properties (\ref CompositePropertyTerms): raw linear fluctuation terms are
 *   accumulated; each block is reduced through \c compositeProperty() and the overall average is
 *   the mean of the sufficiently-filled block composites.
 *
 * Non-linear derived quantities (e.g. chemical potential as \f$-k_BT\ln\langle W\rangle\f$) are
 * supported through statistics(), which propagates any transformation of the block averages
 * through the same error estimate.
 *
 * \tparam Sample The accumulated per-sample type (a data struct, \c double, or fluctuation terms).
 */
export template <typename Sample>
  requires DirectlyAverageable<Sample> || CompositePropertyTerms<Sample>
struct BlockAverage
{
  using sample_type = Sample;

  /// The type averages and errors are expressed in: Sample itself for direct properties,
  /// the result of Sample::compositeProperty() for composite properties.
  using Data = typename BlockAverageDataType<Sample>::type;

  std::uint64_t versionNumber{1};
  std::size_t numberOfBlocks{};
  Sample zeroSample{};
  std::vector<std::pair<Sample, double>> bookKeeping;
  /// The number of samples of each block that carry weight: what 'filled' goes by. Without counts the blocks go by
  /// their weights.
  std::vector<std::size_t> numberOfSamples;

  BlockAverage() = default;

  explicit BlockAverage(std::size_t numberOfBlocks, Sample zero = Sample{})
      : numberOfBlocks(numberOfBlocks),
        zeroSample(zero),
        bookKeeping(numberOfBlocks, std::make_pair(zero, 0.0)),
        numberOfSamples(numberOfBlocks, 0uz)
  {
  }

  bool operator==(BlockAverage const &) const = default;

  /// Rebuild the book-keeping for a new correctly-shaped zero sample.
  void resize(Sample zero)
  {
    zeroSample = zero;
    bookKeeping = std::vector<std::pair<Sample, double>>(numberOfBlocks, std::make_pair(zero, 0.0));
    numberOfSamples.assign(numberOfBlocks, 0uz);
  }

  /// The divisor of an accumulated weighted sum: the weight itself. It was max(1, weight), which is the weight
  /// only for unit weights; the weights of a biased run (exp(-bias) with the bias normalized to a minimum of
  /// zero) are at most one, and a block whose weights add up to less than one was divided by one, pulling its
  /// average towards zero. An empty block (weight zero, sum zero) stays at zero.
  static double divisor(double weight) { return weight > 0.0 ? weight : 1.0; }
  /// Whether a block takes part in the statistics: it holds more than half the samples of the first block (or
  /// any at all when the first block is empty), and some weight. The test is there for the last block of a run
  /// that stopped part-way through it, so it is one on the number of samples. It was one on the weight: in a
  /// biased run (exp(-bias), which spans orders of magnitude over the lambda bins) a complete block that happened
  /// to spend its time where the bias is high weighed less than half the first and was left out of the averages
  /// and the errors, and a single sample at zero bias let a block in. Unweighted, the two tests are the same.
  bool filled(std::size_t blockIndex) const
  {
    if (!(bookKeeping[blockIndex].second > 0.0)) return false;
    if (numberOfSamples.size() == bookKeeping.size())
    {
      return 2uz * numberOfSamples[blockIndex] > numberOfSamples.front();
    }
    // (blocks without counts: by the weight, the reference of which was once max(1, first weight) and dropped
    // every block of a run whose weights are small)
    return bookKeeping[blockIndex].second > 0.5 * bookKeeping.front().second;
  }

  void addSample(std::size_t blockIndex, const Sample &sample, const double &weight)
  {
    // A sample of weight zero is none of the ensemble that is averaged over (a fractional molecule that is not
    // decoupled, see System::weight). Counted, a block with a handful of decoupled samples passed for a filled one,
    // and an undefined value (zero times NaN) got into the sum.
    if (!(weight > 0.0)) return;
    // Avoid constructing a scaled copy of a potentially large component matrix.
    if (weight == 1.0)
      bookKeeping[blockIndex].first += sample;
    else
      bookKeeping[blockIndex].first += weight * sample;
    bookKeeping[blockIndex].second += weight;
    if (blockIndex < numberOfSamples.size()) ++numberOfSamples[blockIndex];
  }

  /// Average of a single block.
  Data averaged(std::size_t blockIndex) const
  {
    Sample normalized = bookKeeping[blockIndex].first / divisor(bookKeeping[blockIndex].second);
    if constexpr (CompositePropertyTerms<Sample>)
    {
      return normalized.compositeProperty();
    }
    else
    {
      return normalized;
    }
  }

  /// Whether a block value takes part in the statistics: a composite property may be undefined for a
  /// block (a singular particle-number covariance, say) and says so through an isFinite overload of its
  /// data type; a value without one always takes part.
  template <typename Value>
  static bool usable(const Value& value)
  {
    if constexpr (requires { isFinite(value); })
    {
      return isFinite(value);
    }
    else
    {
      return true;
    }
  }

  /// Overall average: pooled weighted mean (direct) or mean of the sufficiently-filled block
  /// composites (composite); a composite that is undefined for a block (see usable) is left out.
  Data averaged() const
  {
    if constexpr (CompositePropertyTerms<Sample>)
    {
      Data accumulated = zeroSample.zeroCompositeProperty();
      std::size_t numberOfSamples = 0;
      for (std::size_t blockIndex = 0; blockIndex != bookKeeping.size(); ++blockIndex)
      {
        if (filled(blockIndex))
        {
          Data block = averaged(blockIndex);
          if (!usable(block)) continue;
          accumulated += block;
          ++numberOfSamples;
        }
      }
      Data mean = (1.0 / static_cast<double>(std::max<std::size_t>(1, numberOfSamples))) * accumulated;
      // without a single usable block there is no average: a type that can say so is marked undefined (it reported
      // the zero it started from as the average)
      if constexpr (requires { mean.defined; })
      {
        mean.defined = numberOfSamples > 0;
      }
      return mean;
    }
    else
    {
      std::pair<Sample, double> summedBlocks =
          std::accumulate(bookKeeping.begin(), bookKeeping.end(), std::make_pair(zeroSample, 0.0),
                          pairSum<Sample, double>);
      return summedBlocks.first / divisor(summedBlocks.second);
    }
  }

  /// Mean and confidence-interval error of any (possibly non-linear) function of the averages.
  /// The mean is the transform of the overall average; the error is estimated from the spread of
  /// the transformed block averages.
  /// A transform that returns a std::optional says where its value is undefined (a logarithm of a term without
  /// samples): those blocks are left out of the error, and an undefined overall value is the default of the type
  /// (a stand-in such as zero for an undefined block was mixed into the error).
  template <typename Transform>
  auto statistics(Transform transform) const
  {
    using Raw = decltype(transform(averaged()));
    if constexpr (requires {
                    typename Raw::value_type;
                    requires std::same_as<Raw, std::optional<typename Raw::value_type>>;
                  })
    {
      using Result = typename Raw::value_type;
      const Result mean = transform(averaged()).value_or(Result{});
      std::vector<Result> blockAverages;
      for (std::size_t blockIndex = 0; blockIndex != bookKeeping.size(); ++blockIndex)
      {
        if (!filled(blockIndex)) continue;
        const Raw value = transform(averaged(blockIndex));
        if (value.has_value() && usable(value.value())) blockAverages.push_back(value.value());
      }
      return std::make_pair(mean, blockErrorEstimate<Result>(blockAverages, mean));
    }
    else
    {
      auto mean = transform(averaged());
      // the sufficiently-filled blocks (more than half the weight of the first), those whose value is defined
      using Result = decltype(mean);
      std::vector<Result> blockAverages;
      for (std::size_t blockIndex = 0; blockIndex != bookKeeping.size(); ++blockIndex)
      {
        if (filled(blockIndex))
        {
          Result value = transform(averaged(blockIndex));
          if (usable(value)) blockAverages.push_back(value);
        }
      }
      auto confidenceIntervalError = blockErrorEstimate<Result>(blockAverages, mean);
      return std::make_pair(mean, confidenceIntervalError);
    }
  }

  /// Overall average together with its confidence-interval error.
  std::pair<Data, Data> average() const
  {
    return statistics([](const Data &data) { return data; });
  }
};

/**
 * \brief Generic block-averaged histogram for binned properties.
 *
 * Owns per-block, per-channel bin accumulators together with a per-block sample count that is
 * shared by all channels. Samples are accumulated directly into individual bins through
 * operator() (an O(1) increment; histogram sampling touches single bins rather than whole
 * vectors), and addCount() registers the sample weight once per sample. Provides the complete
 * statistical pipeline: per-block averages (bins normalised by the block count), the pooled
 * overall average, and the per-bin confidence-interval error estimated from the spread of the
 * block averages (blocks without samples are skipped).
 *
 * Channels distinguish independent histograms that share the same sampling (per component,
 * per pseudo-atom pair, ...); single-histogram properties use one channel and index 0.
 *
 * \tparam Value The per-bin value type (\c double or a data struct such as AverageEnergyType).
 */
export template <DirectlyAverageable Value>
struct BlockHistogram
{
  std::uint64_t versionNumber{1};
  std::size_t numberOfBlocks{};
  std::size_t numberOfChannels{};
  std::size_t numberOfBins{};
  /// Accumulated bins indexed as [block][channel][bin].
  std::vector<std::vector<std::vector<Value>>> bookKeeping;
  /// Accumulated sample weight per block, shared by all channels.
  std::vector<double> numberOfCounts;
  double totalNumberOfCounts{};

  BlockHistogram() = default;

  BlockHistogram(std::size_t numberOfBlocks, std::size_t numberOfChannels, std::size_t numberOfBins)
      : numberOfBlocks(numberOfBlocks),
        numberOfChannels(numberOfChannels),
        numberOfBins(numberOfBins),
        bookKeeping(numberOfBlocks,
                    std::vector<std::vector<Value>>(numberOfChannels, std::vector<Value>(numberOfBins))),
        numberOfCounts(numberOfBlocks)
  {
  }

  bool operator==(BlockHistogram const &) const = default;

  /// Direct accumulation access to a single bin.
  Value &operator()(std::size_t blockIndex, std::size_t channelIndex, std::size_t binIndex)
  {
    return bookKeeping[blockIndex][channelIndex][binIndex];
  }

  /// Register a sample weight (once per sample, not per channel).
  void addCount(std::size_t blockIndex, double weight)
  {
    numberOfCounts[blockIndex] += weight;
    totalNumberOfCounts += weight;
  }

  /// Average histogram of a single block.
  std::vector<Value> averaged(std::size_t blockIndex, std::size_t channelIndex) const
  {
    std::vector<Value> averagedData(numberOfBins);
    std::transform(bookKeeping[blockIndex][channelIndex].begin(), bookKeeping[blockIndex][channelIndex].end(),
                   averagedData.begin(),
                   [&](const Value &sample)
                   { return sample / (numberOfCounts[blockIndex] > 0.0 ? numberOfCounts[blockIndex] : 1.0); });
    return averagedData;
  }

  /// Overall average histogram, pooled over all blocks.
  std::vector<Value> averaged(std::size_t channelIndex) const
  {
    std::vector<Value> summedBlocks(numberOfBins);
    for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
    {
      for (std::size_t binIndex = 0; binIndex != numberOfBins; ++binIndex)
      {
        summedBlocks[binIndex] += bookKeeping[blockIndex][channelIndex][binIndex];
      }
    }

    std::vector<Value> average(numberOfBins);
    std::transform(summedBlocks.begin(), summedBlocks.end(), average.begin(),
                   [&](const Value &sample) { return sample / (totalNumberOfCounts > 0.0 ? totalNumberOfCounts : 1.0); });
    return average;
  }

  /// Overall average histogram together with its per-bin confidence-interval error.
  std::pair<std::vector<Value>, std::vector<Value>> average(std::size_t channelIndex) const
  {
    std::vector<Value> mean = averaged(channelIndex);

    std::vector<std::vector<Value>> blockAverages;
    blockAverages.reserve(numberOfBlocks);
    for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
    {
      if (numberOfCounts[blockIndex] > 0.0)
      {
        blockAverages.push_back(averaged(blockIndex, channelIndex));
      }
    }

    std::vector<Value> confidenceIntervalError = blockErrorEstimate(blockAverages, mean);

    return std::make_pair(mean, confidenceIntervalError);
  }
};

export template <typename Value>
Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const BlockHistogram<Value> &h)
{
  archive << h.versionNumber;
  archive << h.numberOfBlocks;
  archive << h.numberOfChannels;
  archive << h.numberOfBins;
  archive << h.bookKeeping;
  archive << h.numberOfCounts;
  archive << h.totalNumberOfCounts;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

export template <typename Value>
Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, BlockHistogram<Value> &h)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > h.versionNumber)
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'BlockHistogram' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> h.numberOfBlocks;
  archive >> h.numberOfChannels;
  archive >> h.numberOfBins;
  archive >> h.bookKeeping;
  archive >> h.numberOfCounts;
  archive >> h.totalNumberOfCounts;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("BlockHistogram: Error in binary restart\n"));
  }
#endif

  return archive;
}

export template <typename Property>
  requires std::derived_from<Property, BlockAverage<typename Property::sample_type>>
Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const Property &p)
{
  archive << p.versionNumber;
  archive << p.numberOfBlocks;
  archive << p.zeroSample;
  archive << p.bookKeeping;
  archive << p.numberOfSamples;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

export template <typename Property>
  requires std::derived_from<Property, BlockAverage<typename Property::sample_type>>
Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, Property &p)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > p.versionNumber)
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'BlockAverage' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> p.numberOfBlocks;
  archive >> p.zeroSample;
  archive >> p.bookKeeping;
  archive >> p.numberOfSamples;


#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("BlockAverage: Error in binary restart\n"));
  }
#endif

  return archive;
}
