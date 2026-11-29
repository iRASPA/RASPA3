module;

export module property_gibbs_widom;

import std;

import archive;
import int3;
import averages;
export import property_widom;
export import property_block_average;

/**
 * \brief Gibbs-ensemble Widom-insertion statistics.
 *
 * Mirrors PropertyWidom: the raw terms are the insertion weight and the density N / V of the fluctuating
 * box, and the chemical potential and fugacity are non-linear functions of the averaged terms, propagated
 * through BlockAverage::statistics().
 */
export struct PropertyGibbsWidom
{
  PropertyGibbsWidom() = default;

  PropertyGibbsWidom(std::size_t numberOfBlocks)
      : numberOfBlocks(numberOfBlocks), rosenbluthWeight(numberOfBlocks), chemicalPotentialTerms(numberOfBlocks),
        volumeRosenbluthWeight(numberOfBlocks)
  {
  }

  // 2: the terms hold <W> and <N / V> (they held <V W / N>, <W> and <V / N> over the non-empty samples)
  // 3: <V W> added
  std::uint64_t versionNumber{3};

  std::size_t numberOfBlocks;
  BlockAverage<double> rosenbluthWeight;
  BlockAverage<WidomData> chemicalPotentialTerms;
  BlockAverage<double> volumeRosenbluthWeight;  ///< V W, for the Henry coefficient of a fluctuating box

  std::string writeAveragesRosenbluthWeightStatistics(double temperature, double volume,
                                                      std::optional<double> frameworkMass,
                                                      std::optional<int3> number_of_unit_cells) const;
  std::string writeAveragesChemicalPotentialStatistics(double beta, std::optional<double> imposedChemicalPotential,
                                                       std::optional<double> imposedFugacity) const;

  inline void addWidomSample(std::size_t blockIndex, double RosenbluthValue, std::size_t N, double V, double weight)
  {
    // <W> and <N / V> apart, the fugacity their ratio <N / V> / (beta <W>), as PropertyWidom takes it. In a box
    // that exchanges molecules (a Gibbs box, an open box) P(N + 1, V) / P(N, V) = beta f V W_N(V) / (N + 1) at every
    // volume, so <W> = <N / V> / (beta f) without a term for the empty box; in closed NpT an ideal gas has
    // N <1 / V> = beta P, and at fixed N and V it is the Henry limit N / (beta V <W>).
    // It was <V / N W> over the samples with N >= 1, the empty box given no weight: the conditional mean
    // E[V W / N | N >= 1], which for an ideal gas at <N> = lambda is V (1 - e^-lambda)^-1 sum_N e^-lambda
    // lambda^N / (N! N) and goes to V, a fugacity 1 / (beta V), where the fugacity goes to zero (73% high at
    // <N> = 2), and N P / (N + 1) for the ideal gas in closed NpT.
    rosenbluthWeight.addSample(blockIndex, RosenbluthValue, weight);
    volumeRosenbluthWeight.addSample(blockIndex, V * RosenbluthValue, weight);
    chemicalPotentialTerms.addSample(blockIndex, WidomData(0.0, RosenbluthValue, static_cast<double>(N) / V), weight);
  }

  //====================================================================================================================

  double averagedRosenbluthWeight() const { return rosenbluthWeight.averaged(); }
  double averagedRosenbluthWeight(std::size_t blockIndex) const { return rosenbluthWeight.averaged(blockIndex); }

  std::pair<double, double> result() const { return rosenbluthWeight.average(); }

  /// <V W> of a block: what the Henry coefficient of a box of fluctuating volume goes by. Without samples of it (a
  /// restart of an earlier version) the given volume times <W>.
  double henryVolumeWeight(std::size_t blockIndex, double volume) const
  {
    return hasVolumeWeights() ? volumeRosenbluthWeight.averaged(blockIndex)
                              : volume * rosenbluthWeight.averaged(blockIndex);
  }
  std::pair<double, double> henryVolumeWeightResult(double volume) const
  {
    if (hasVolumeWeights()) return volumeRosenbluthWeight.average();
    const std::pair<double, double> weight = rosenbluthWeight.average();
    return {volume * weight.first, volume * weight.second};
  }
  bool hasVolumeWeights() const
  {
    return std::ranges::any_of(volumeRosenbluthWeight.numberOfSamples, [](std::size_t n) { return n > 0uz; });
  }

  //====================================================================================================================

  static WidomData chemicalPotentialTransform(const WidomData &terms, double beta)
  {
    return PropertyWidom::chemicalPotentialTransform(terms, beta);
  }

  WidomData averagedChemicalPotential(double beta) const
  {
    return chemicalPotentialTransform(chemicalPotentialTerms.averaged(), beta);
  }

  WidomData averagedChemicalPotential(std::size_t blockIndex, double beta) const
  {
    return chemicalPotentialTransform(chemicalPotentialTerms.averaged(blockIndex), beta);
  }

  /// Each term from the blocks where it is defined (their zero stand-in was mixed into the error).
  std::pair<WidomData, WidomData> chemicalPotentialResult(double beta) const
  {
    const auto excess = chemicalPotentialTerms.statistics(
        [beta](const WidomData &terms) -> std::optional<double>
        {
          if (!(terms.excess > 0.0)) return std::nullopt;
          return chemicalPotentialTransform(terms, beta).excess;
        });
    const auto idealGas = chemicalPotentialTerms.statistics(
        [beta](const WidomData &terms) -> std::optional<double>
        {
          if (!(terms.idealGas > 0.0)) return std::nullopt;
          return chemicalPotentialTransform(terms, beta).idealGas;
        });
    const auto total = chemicalPotentialTerms.statistics(
        [beta](const WidomData &terms) -> std::optional<double>
        {
          if (!(terms.excess > 0.0 && terms.idealGas > 0.0)) return std::nullopt;
          return chemicalPotentialTransform(terms, beta).total;
        });
    return {WidomData(total.first, excess.first, idealGas.first),
            WidomData(total.second, excess.second, idealGas.second)};
  }

  //====================================================================================================================

  static double fugacityTransform(const WidomData &terms, double beta)
  {
    return PropertyWidom::fugacityTransform(terms, beta);
  }

  double averagedFugacity(double beta) const { return fugacityTransform(chemicalPotentialTerms.averaged(), beta); }

  double averagedFugacity(std::size_t blockIndex, double beta) const
  {
    return fugacityTransform(chemicalPotentialTerms.averaged(blockIndex), beta);
  }

  std::pair<double, double> fugacityResult(double beta) const
  {
    return chemicalPotentialTerms.statistics(
        [beta](const WidomData &terms) -> std::optional<double>
        {
          if (!(terms.idealGas > 0.0 && terms.excess > 0.0)) return std::nullopt;
          return fugacityTransform(terms, beta);
        });
  }

  //====================================================================================================================

  friend Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const PropertyGibbsWidom &w);
  friend Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, PropertyGibbsWidom &w);
};
