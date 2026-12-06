module;

export module property_widom;

import std;

import archive;
import int3;
import averages;
import json;
export import property_block_average;

export struct WidomData
{
  WidomData():
    total(0.0),
    excess(0.0),
    idealGas(0.0)
  {
  };

  WidomData(double total, double excess, double idealGas):
    total(total),
    excess(excess),
    idealGas(idealGas)
  {
  };

  inline WidomData& operator+=(const WidomData& b)
  {
    total += b.total;
    excess += b.excess;
    idealGas += b.idealGas;

    return *this;
  }

  std::uint64_t versionNumber{1};

  double total{};
  double excess{};
  double idealGas{};

  friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const WidomData& l);
  friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, WidomData& l);
};

export inline WidomData operator+(const WidomData& a, const WidomData& b)
{
  WidomData m{}; 

  m.total = a.total + b.total;
  m.excess = a.excess + b.excess;
  m.idealGas = a.idealGas + b.idealGas;

  return m;
}

export inline WidomData operator-(const WidomData& a, const WidomData& b)
{
  WidomData m{}; 

  m.total = a.total - b.total;
  m.excess = a.excess - b.excess;
  m.idealGas = a.idealGas - b.idealGas;

  return m;
}

export inline WidomData operator*(const WidomData& a, const WidomData& b)
{
  WidomData m{}; 

  m.total = a.total * b.total;
  m.excess = a.excess * b.excess;
  m.idealGas = a.idealGas * b.idealGas;

  return m;
}

export inline WidomData operator*(const double& a, const WidomData& b)
{
  WidomData m{}; 

  m.total = a * b.total;
  m.excess = a * b.excess;
  m.idealGas = a * b.idealGas;

  return m;
}

export inline WidomData operator/(const WidomData& a, const double& b)
{
  WidomData m{}; 

  double inv_b = 1.0 / b;
  m.total = inv_b * a.total;
  m.excess = inv_b * a.excess;
  m.idealGas = inv_b * a.idealGas;

  return m;
}

export inline WidomData operator/(const WidomData& a, const std::array<double,3>& b)
{
  WidomData m{}; 

  m.total = a.total / b[0];
  m.excess = a.excess / b[1];
  m.idealGas = a.idealGas / b[2];

  return m;
}

export inline WidomData operator/(const double& a, const WidomData& b)
{
  WidomData m{}; 

  m.total = a / b.total;
  m.excess = a / b.excess;
  m.idealGas = a / b.idealGas;

  return m;
}

export inline WidomData sqrt(const WidomData& a)
{
  WidomData m{};

  m.total = std::sqrt(a.total);
  m.excess = std::sqrt(a.excess);
  m.idealGas = std::sqrt(a.idealGas);

  return m;
}

export inline WidomData log(const WidomData& a)
{
  WidomData m{};

  m.total = std::log(a.total);
  m.excess = std::log(a.excess);
  m.idealGas = std::log(a.idealGas);

  return m;
}

/**
 * \brief Widom-insertion statistics: Rosenbluth weight, chemical potential and fugacity.
 *
 * Two block-averaged channels are sampled: the bare Rosenbluth weight and the raw chemical
 * potential terms (excess Rosenbluth weight and ideal-gas density). The chemical potential and
 * fugacity are non-linear functions of those averages, propagated through
 * BlockAverage::statistics().
 */
export struct PropertyWidom
{
  PropertyWidom() = default;

  PropertyWidom(std::size_t numberOfBlocks)
      : numberOfBlocks(numberOfBlocks),
        rosenbluthWeight(numberOfBlocks),
        chemicalPotentialTerms(numberOfBlocks),
        zeroLoadingHeatTerms(numberOfBlocks)
  {
  }

  std::uint64_t versionNumber{2};

  std::size_t numberOfBlocks;
  BlockAverage<double> rosenbluthWeight;
  BlockAverage<WidomData> chemicalPotentialTerms;
  /// Raw [W, W*DeltaU, unused] terms for Qst^0 = kBT - <W DeltaU>/<W>.
  BlockAverage<WidomData> zeroLoadingHeatTerms;

  std::string writeAveragesRosenbluthWeightStatistics(double temperature, double volume,
                                                      std::optional<double> frameworkMass,
                                                      std::optional<int3> number_of_unit_cells) const;
  std::string writeAveragesChemicalPotentialStatistics(double beta, std::optional<double> imposedChemicalPotential,
                                                       std::optional<double> imposedFugacity) const;
  std::string writeAveragesZeroLoadingHeatOfAdsorptionStatistics(double beta) const;

  /// JSON counterparts of the two text writers above (same quantities and units).
  nlohmann::json jsonAveragesRosenbluthWeightStatistics(double temperature, double volume,
                                                        std::optional<double> frameworkMass,
                                                        std::optional<int3> number_of_unit_cells) const;
  nlohmann::json jsonAveragesChemicalPotentialStatistics(double beta, std::optional<double> imposedChemicalPotential,
                                                         std::optional<double> imposedFugacity) const;

  inline void addWidomSample(std::size_t blockIndex, double RosenbluthValue, std::size_t N, double V, double weight)
  {
    // Sampling <W> and <N / V> separately (rather than <V / (N + 1) W>) uses the backward canonical identity
    // (N / V) Q(N, V) = Q(N - 1, V) <W>_{N-1,V}: in open, osmotic, and Gibbs ensembles <N / V> = beta f <W> holds
    // pointwise at every V without the (1 - P(N = 0)) low-loading bias of <V / (N + 1) W>, and at fixed N = 1 it
    // preserves the exact Henry limit K_H = <N / V> / f = beta <W> (see also PropertyGibbsWidom::addWidomSample).
    rosenbluthWeight.addSample(blockIndex, RosenbluthValue, weight);
    chemicalPotentialTerms.addSample(blockIndex, WidomData(0.0, RosenbluthValue, static_cast<double>(N) / V), weight);
  }

  inline void addZeroLoadingHeatSample(std::size_t blockIndex, double RosenbluthValue,
                                       std::optional<double> insertionEnergy, double weight)
  {
    const double weightedInsertionEnergy = insertionEnergy.has_value() ? RosenbluthValue * *insertionEnergy : 0.0;
    zeroLoadingHeatTerms.addSample(blockIndex, WidomData(RosenbluthValue, weightedInsertionEnergy, 0.0), weight);
  }

  //====================================================================================================================

  double averagedRosenbluthWeight() const { return rosenbluthWeight.averaged(); }
  double averagedRosenbluthWeight(std::size_t blockIndex) const { return rosenbluthWeight.averaged(blockIndex); }

  std::pair<double, double> result() const { return rosenbluthWeight.average(); }

  //====================================================================================================================

  /// Chemical potential as a non-linear function of the averaged raw terms.
  static WidomData chemicalPotentialTransform(const WidomData &terms, double beta)
  {
    // without molecules (no ideal-gas density) or without an insertion weight there is no estimate: the term is
    // left at zero rather than the infinity of log(0)
    const double excess = terms.excess > 0.0 ? -(1.0 / beta) * std::log(terms.excess) : 0.0;
    const double idealGas = terms.idealGas > 0.0 ? (1.0 / beta) * std::log(terms.idealGas) : 0.0;
    // (the total needs both: with one of them missing it was the other one alone, the excess chemical potential
    // reported as the total one of an empty box)
    const bool estimated = terms.excess > 0.0 && terms.idealGas > 0.0;
    return WidomData(estimated ? excess + idealGas : 0.0, excess, idealGas);
  }

  WidomData averagedChemicalPotential(double beta) const
  {
    return chemicalPotentialTransform(chemicalPotentialTerms.averaged(), beta);
  }

  WidomData averagedChemicalPotential(std::size_t blockIndex, double beta) const
  {
    return chemicalPotentialTransform(chemicalPotentialTerms.averaged(blockIndex), beta);
  }

  std::pair<WidomData, WidomData> chemicalPotentialResult(double beta) const
  {
    return chemicalPotentialTerms.statistics(
        [beta](const WidomData &terms) { return chemicalPotentialTransform(terms, beta); });
  }

  //====================================================================================================================

  static double fugacityTransform(const WidomData &terms, double beta)
  {
    // no molecules, no fugacity: the ideal-gas chemical potential of an empty box is minus infinity (with the
    // ideal-gas term left at zero, the excess term alone made an empty box report a fugacity of 1 / (beta W))
    if (!(terms.idealGas > 0.0)) return 0.0;
    // no insertion weight (every insertion overlapped), no estimate: the excess term left at zero made it the
    // ideal-gas pressure <N / V> / beta
    if (!(terms.excess > 0.0)) return 0.0;
    return std::exp(beta * chemicalPotentialTransform(terms, beta).total) / beta;
  }

  double averagedFugacity(double beta) const { return fugacityTransform(chemicalPotentialTerms.averaged(), beta); }

  double averagedFugacity(std::size_t blockIndex, double beta) const
  {
    return fugacityTransform(chemicalPotentialTerms.averaged(blockIndex), beta);
  }

  std::pair<double, double> fugacityResult(double beta) const
  {
    return chemicalPotentialTerms.statistics([beta](const WidomData &terms) { return fugacityTransform(terms, beta); });
  }

  //====================================================================================================================

  static double zeroLoadingHeatTransform(const WidomData &terms, double beta)
  {
    if (!(terms.total > 0.0)) return std::numeric_limits<double>::quiet_NaN();
    return (1.0 / beta) - terms.excess / terms.total;
  }

  double averagedZeroLoadingHeatOfAdsorption(double beta) const
  {
    return zeroLoadingHeatTransform(zeroLoadingHeatTerms.averaged(), beta);
  }

  double averagedZeroLoadingHeatOfAdsorption(std::size_t blockIndex, double beta) const
  {
    return zeroLoadingHeatTransform(zeroLoadingHeatTerms.averaged(blockIndex), beta);
  }

  std::pair<double, double> zeroLoadingHeatOfAdsorptionResult(double beta) const
  {
    return zeroLoadingHeatTerms.statistics(
        [beta](const WidomData &terms) { return zeroLoadingHeatTransform(terms, beta); });
  }

  //====================================================================================================================

  friend Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const PropertyWidom &w);
  friend Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, PropertyWidom &w);
};
