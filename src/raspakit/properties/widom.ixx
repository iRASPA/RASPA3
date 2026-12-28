module;

export module property_widom;

import std;

import archive;
import int3;
import averages;
import json;
export import property_block_average;

/// A unit in which a Henry coefficient is reported, and the factor to it from <V W>.
export struct HenryCoefficientUnit
{
  double factor;
  std::string unit;
};

/// The units of the Henry coefficient of a host of mass 'frameworkMass': per mass of the host, and per unit cell when
/// their number is given. In reduced units the coefficient is <V W> / (k_B T) per mass or cell; the pascal, the
/// kilogram and the mole have no meaning there.
export std::vector<HenryCoefficientUnit> henryCoefficientUnits(double temperature, double frameworkMass,
                                                               std::optional<int3> numberOfUnitCells);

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
        zeroLoadingHeatTerms(numberOfBlocks),
        volumeRosenbluthWeight(numberOfBlocks)
  {
  }

  std::uint64_t versionNumber{3};

  std::size_t numberOfBlocks;
  BlockAverage<double> rosenbluthWeight;
  BlockAverage<WidomData> chemicalPotentialTerms;
  /// Raw [W, W*DeltaU, unused] terms for Qst^0 = kBT - <W DeltaU>/<W>.
  BlockAverage<WidomData> zeroLoadingHeatTerms;
  BlockAverage<double> volumeRosenbluthWeight;  ///< V W, for the Henry coefficient of a fluctuating box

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

  /// 'numberOfMoleculesIsFixed': no move exchanges the component (a closed ensemble, NVT or NPT).
  inline void addWidomSample(std::size_t blockIndex, double RosenbluthValue, std::size_t N, double V, double weight,
                             bool numberOfMoleculesIsFixed = false)
  {
    // Where the number of molecules is fixed there is no exchange of N with N - 1 for the identity below to rest
    // on. The insertion into N molecules gives F(N + 1) - F(N), and at a fluctuating volume the identity is that
    // of Shing and Gubbins, beta f = (N + 1) / <V W>, with beta mu_ex = -ln(<V W> / <V>). Paired with <N / V> and
    // <W>, the fugacity was low by N / (N + 1) (none at all for an empty box), and off by the covariance of V and
    // W where the two move together (a breathing host). The raw terms are then V W, N + 1 and V (in the slot of
    // the total, which the exchange form leaves at zero); 'chemicalPotentialTransform' divides by <V>.
    if (numberOfMoleculesIsFixed)
    {
      rosenbluthWeight.addSample(blockIndex, RosenbluthValue, weight);
      volumeRosenbluthWeight.addSample(blockIndex, V * RosenbluthValue, weight);
      chemicalPotentialTerms.addSample(blockIndex, WidomData(V, V * RosenbluthValue, static_cast<double>(N + 1uz)),
                                       weight);
      return;
    }
    // Sampling <W> and <N / V> separately (rather than <V / (N + 1) W>) uses the backward canonical identity
    // (N / V) Q(N, V) = Q(N - 1, V) <W>_{N-1,V}: in open, osmotic, and Gibbs ensembles <N / V> = beta f <W> holds
    // pointwise at every V without the (1 - P(N = 0)) low-loading bias of <V / (N + 1) W>, and at fixed N = 1 it
    // preserves the exact Henry limit K_H = <N / V> / f = beta <W> (see also PropertyGibbsWidom::addWidomSample).
    rosenbluthWeight.addSample(blockIndex, RosenbluthValue, weight);
    volumeRosenbluthWeight.addSample(blockIndex, V * RosenbluthValue, weight);
    chemicalPotentialTerms.addSample(blockIndex, WidomData(0.0, RosenbluthValue, static_cast<double>(N) / V), weight);
  }

  inline void addZeroLoadingHeatSample(std::size_t blockIndex, double RosenbluthValue,
                                       std::optional<double> insertionEnergy, double weight,
                                       double hostPotentialEnergy = 0.0)
  {
    const double weightedTotalEnergy =
        insertionEnergy.has_value() ? RosenbluthValue * (*insertionEnergy + hostPotentialEnergy) : 0.0;
    zeroLoadingHeatTerms.addSample(blockIndex, WidomData(RosenbluthValue, weightedTotalEnergy, hostPotentialEnergy),
                                   weight);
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

  /// Chemical potential as a non-linear function of the averaged raw terms.
  static WidomData chemicalPotentialTransform(const WidomData &terms, double beta)
  {
    // without molecules (no ideal-gas density) or without an insertion weight there is no estimate: the term is
    // left at zero rather than the infinity of log(0)
    // (a fixed number of molecules: the terms are <V W>, <N + 1> and <V>, see addWidomSample)
    const double volume = terms.total > 0.0 ? terms.total : 1.0;
    const double excess = terms.excess > 0.0 ? -(1.0 / beta) * std::log(terms.excess / volume) : 0.0;
    const double idealGas = terms.idealGas > 0.0 ? (1.0 / beta) * std::log(terms.idealGas / volume) : 0.0;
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

  /// Each term from the blocks where it is defined: a block where every insertion overlapped has no excess term,
  /// one without molecules no ideal-gas term, and their zero stand-in was mixed into the error. (The excess term of
  /// an infinite-dilution run, whose blocks have no molecules at all, stands on its own.)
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
    // (the blocks without an estimate are left out of the error)
    return chemicalPotentialTerms.statistics(
        [beta](const WidomData &terms) -> std::optional<double>
        {
          if (!(terms.idealGas > 0.0 && terms.excess > 0.0)) return std::nullopt;
          return fugacityTransform(terms, beta);
        });
  }

  //====================================================================================================================

  /// Without an insertion weight (every insertion of the block overlapped) there is no estimate: no value, and not
  /// a NaN, which went into the average and the error of the run and which a comparison under the fast-math flags
  /// is free to call anything.
  static std::optional<double> zeroLoadingHeatTransform(const WidomData &terms, double beta)
  {
    if (!(terms.total > 0.0)) return std::nullopt;
    // Rigid host: terms.idealGas == 0, giving (1/beta) - <W * dU_ads> / <W>.
    // Flexible host (Vlugt et al., Mol. Phys. 2008, 106, 897): includes host reorganization energy
    // (<W * (dU_ads + U_host)> / <W> - <U_host>).
    return (1.0 / beta) - (terms.excess / terms.total - terms.idealGas);
  }

  /// (zero where there is no estimate, as the chemical potential is)
  double averagedZeroLoadingHeatOfAdsorption(double beta) const
  {
    return zeroLoadingHeatTransform(zeroLoadingHeatTerms.averaged(), beta).value_or(0.0);
  }

  double averagedZeroLoadingHeatOfAdsorption(std::size_t blockIndex, double beta) const
  {
    return zeroLoadingHeatTransform(zeroLoadingHeatTerms.averaged(blockIndex), beta).value_or(0.0);
  }

  /// From the blocks that have an estimate.
  std::pair<double, double> zeroLoadingHeatOfAdsorptionResult(double beta) const
  {
    return zeroLoadingHeatTerms.statistics(
        [beta](const WidomData &terms) -> std::optional<double> { return zeroLoadingHeatTransform(terms, beta); });
  }

  //====================================================================================================================

  friend Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const PropertyWidom &w);
  friend Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, PropertyWidom &w);
};
