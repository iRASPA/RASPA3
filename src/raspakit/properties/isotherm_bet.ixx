module;

export module isotherm_bet;

import std;

import archive;
import json;
import system;
import component;
import forcefield;

export import energy_shared_bet_surface_area;

/// BET (Rouquerol) extraction from a reweighted isotherm. Probe cross-section, liquid volume and
/// saturation pressure P0 come from the adsorbate Component ('CrossSection', 'LiquidVolume',
/// 'SaturationPressure'). Used by WHAM and parallel-TMMC when 'ComputeBET' is set.

/// One (pressure [Pa], loading [molecules / crystallographic unit cell]) point of a simulated isotherm.
export struct SimulatedIsothermPoint
{
  double pressure{0.0};
  double moleculesPerCell{0.0};
};

/// Probe properties for BET area, Gurvich packing and relative pressure x = P / P0.
export struct BETProbeProperties
{
  double crossSection{0.0};        ///< [Å²]
  double liquidVolume{0.0};        ///< [Å³ / molecule]
  double saturationPressure{0.0};  ///< P0 [Pa]
};

export Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const BETProbeProperties& probe);
export Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, BETProbeProperties& probe);

/// Read CrossSection, LiquidVolume and SaturationPressure from a component; throws if any is missing or ≤ 0.
export BETProbeProperties requireBETProbeProperties(const Component& component);
export bool supportsNitrogenTPlot(const Component& component, double temperature);

/// Physical coupling grid shared by fractional BET scouts, WHAM and ParallelTMMC.
export bool vdwOnlyProbe(const ForceField& forceField, const Component& probe);
export bool vdwOnlyProbe(const System& system);
export double lambdaForVDW(double coupling);
export void initializeVDWProbeGrid(System& system);

/// Convert an isotherm in (P [Pa], n [molecules / cell]) to the relative-pressure form the Rouquerol
/// fit wants, dropping the endpoints x <= 0 and x >= 1 that the BET plot is undefined at.
export std::vector<IsothermPoint> nitrogenBETIsotherm(std::span<const SimulatedIsothermPoint> points,
                                                      double saturationPressure);

/// Fit the BET line, Gurvich volume and t-plot to an isotherm. `mass` is the crystallographic
/// unit-cell mass [g/mol] and `cellVolume` its volume [Å³].
export BETSurfaceArea fitNitrogenBET(std::span<const SimulatedIsothermPoint> points, double mass, double cellVolume,
                                     const BETProbeProperties& probe, bool nitrogenTPlot = false);

/// Refit slope/intercept inside a fixed Rouquerol window (no window search). Returns zero area on failure.
export BETSurfaceArea fitNitrogenBETFixedWindow(std::span<const SimulatedIsothermPoint> points, double mass,
                                                double cellVolume, double windowLow, double windowHigh,
                                                const BETProbeProperties& probe);

/// The capacity of an isotherm near the one that gave \p fit, by the rule that gave it: its own monolayer point within
/// the pressures that the windows of \p fit span if \p fit has one, and the line through the window of \p fit
/// otherwise. No window is searched for. Used for the block jackknife of the area. Returns zero area on failure.
export BETSurfaceArea refitNitrogenBET(std::span<const SimulatedIsothermPoint> points, double mass, double cellVolume,
                                       const BETSurfaceArea& fit, const BETProbeProperties& probe);

/// Jackknife error of the mean capacity over all valid windows of \p bet. The windows are searched again in every
/// leave-one-out isotherm, so that the error contains windows that become valid or invalid. Nothing if there are fewer
/// than three of these isotherms, or if one has no valid window: leaving that one out would understate the error.
export std::optional<double> validWindowsMeanError(
    const BETSurfaceArea& bet, std::span<const std::vector<SimulatedIsothermPoint>> leaveOneOutIsotherms, double mass,
    double cellVolume, const BETProbeProperties& probe, std::size_t numberOfBlocks);

/// Whether the isotherm of \p bet has no valid window, and the isotherms at the edge of its confidence interval have
/// none either. Every leave-one-out isotherm gives two of these: its difference from \p points, in either direction,
/// scaled to the confidence level of the errors. False if there are fewer than three leave-one-out isotherms.
export bool noBETWindowWithinError(const BETSurfaceArea& bet, std::span<const SimulatedIsothermPoint> points,
                                   std::span<const std::vector<SimulatedIsothermPoint>> leaveOneOutIsotherms,
                                   double mass, double cellVolume, const BETProbeProperties& probe);

/// Record the status, the windows and the monolayer point of the pooled fit.
export void recordBETWindow(nlohmann::json& check, const BETSurfaceArea& bet);

/// Count only consecutive checks with the same non-valid fit status and estimator, without a window within the error.
export bool persistentInvalidBET(nlohmann::json& check, const nlohmann::json* prior, bool eligible);

/// Why a run ends when `persistentInvalidBET` holds for \p check: "NoMonolayerPoint" when windows meet the criteria but
/// none of them contains the monolayer point, and "NoValidBETWindow" when no window meets them.
export std::string_view noBETAreaReason(const nlohmann::json& check);

/// The report of a run of \p method that ended for this reason. It is a result and not a failure: more sampling would
/// not give the isotherm a BET area.
export std::string noBETAreaConclusion(std::string_view method, std::size_t cycles, const nlohmann::json& check);

/// Write the Rouquerol/BET numbers (area, n_m, C, window, Gurvich, t-plot) to a report stream.
/// Optional block confidence-interval errors print next to the area / n_m / C when provided.
export void writeNitrogenBETSummary(std::ostream& stream, const BETSurfaceArea& bet, const BETProbeProperties& probe,
                                    std::string_view indent = "",
                                    std::optional<double> gravimetricAreaError = std::nullopt,
                                    std::optional<double> monolayerCapacityError = std::nullopt,
                                    std::optional<double> cConstantError = std::nullopt);

/// Write the BET-plot table (x, n, n(1-x), x/(n(1-x))) that the fit is read from, marking the window.
export void writeNitrogenBETTable(std::ostream& stream, const BETSurfaceArea& bet,
                                  const BETProbeProperties& probe);

/// JSON object of the fitted numbers (no isotherm table).
export nlohmann::json nitrogenBETJson(const BETSurfaceArea& bet, const BETProbeProperties& probe);

/// Finite-layer (n-layer / BDDT) BET fit of the same isotherm, reported alongside the Rouquerol BET line.
export FiniteLayerBETFit fitNitrogenFiniteLayerBET(std::span<const SimulatedIsothermPoint> points, double mass,
                                                   double cellVolume, const BETProbeProperties& probe);

/// Refit finite-layer BET with frozen n and relative-pressure window (block jackknife).
export FiniteLayerBETFit fitNitrogenFiniteLayerBETFixedLayers(std::span<const SimulatedIsothermPoint> points,
                                                              double mass, double cellVolume, double numberOfLayers,
                                                              double windowLow, double windowHigh,
                                                              const BETProbeProperties& probe);

/// Append finite-layer BET numbers to a report stream (after the Rouquerol summary).
export void writeNitrogenFiniteLayerBETSummary(std::ostream& stream, const FiniteLayerBETFit& fit,
                                               const BETProbeProperties& probe, std::string_view indent = "",
                                               std::optional<double> gravimetricAreaError = std::nullopt,
                                               std::optional<double> monolayerCapacityError = std::nullopt,
                                               std::optional<double> cConstantError = std::nullopt,
                                               std::optional<double> numberOfLayersError = std::nullopt);

/// JSON object for the finite-layer fit (no isotherm table).
export nlohmann::json nitrogenFiniteLayerBETJson(const FiniteLayerBETFit& fit, const BETProbeProperties& probe);

/// Number of Widom insertions used to place the nitrogen BET pressure span (order of magnitude of K is enough).
export constexpr std::size_t nitrogenBETHenryInsertions = 200000;

/// Henry-based nitrogen BET pressure placement: sampling ladder (WHAM) and reweighting span (WHAM and TMMC).
export struct NitrogenBETPressurePlan
{
  /// Set the sampling count after scouting. Zero requests automatic sizing from the box occupancy and log span.
  void sizeWHAMLadder(std::size_t requested, std::size_t maximumLoading);

  double henryCoefficientPerCell{0.0};  ///< Molecules per crystallographic unit cell per Pa.
  double packingCapacity{0.0};          ///< Gurvich packing n = V_cell / v_L [molecules / cell].
  double lowestPressure{1.0};           ///< min(1 Pa, 10^{-3} n_Gurvich / K_H).
  double highestPressure{0.0};  ///< Saturation pressure P0 from the component [Pa].
  std::vector<double> samplingPressures{};             ///< Log-spaced WHAM rungs from lowest to P0.
  std::size_t whamReweightingNumberOfPressures{400};   ///< Dense WHAM isotherm grid.
  std::size_t tmmcReweightingNumberOfPressures{100};   ///< TMMC grid: 12 points/decade, at least 100.
  BETProbeProperties probe{};                          ///< Cross-section, liquid volume, P0 from Component.
};

export Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const NitrogenBETPressurePlan& plan);
export Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, NitrogenBETPressurePlan& plan);

/// Place the nitrogen BET pressure span from a Widom Henry coefficient of the empty framework.
/// \p runSeed is the seed of the run, from which the insertions derive their own stream.
/// `numberOfThreads` sizes the WHAM sampling ladder (8–32 rungs), matching raspa3 `--threads`.
export NitrogenBETPressurePlan planNitrogenBETPressures(System system, double temperature, std::uint64_t runSeed,
                                                        std::size_t numberOfThreads);

/// Write the Henry coefficient and chosen pressure span to a report stream.
export void writeNitrogenBETPressurePlan(std::ostream& stream, const NitrogenBETPressurePlan& plan);

/// Re-place a pressure ladder so neighboring rungs have equal Δn.
///
/// `pressures` must be strictly positive and sorted. Occupancies are made non-decreasing, a
/// monotonic PCHIP is fit to n(log P), and new pressures are the inverse at uniform n between
/// the measured min and max. Endpoints are kept. A flat isotherm returns the original ladder.
export std::vector<double> placePressuresByEqualOccupancy(std::span<const double> pressures,
                                                          std::span<const double> occupancies);

/// Neighboring auto-WHAM rungs may not be farther apart in log P than this many
/// equal-log steps: Δlog P ≤ multiplier × (log P0 − log P_Henry) / (N − 1).
export constexpr double nitrogenBETMaxLogSpacingMultiplier = 2.0;
/// Extra rungs inserted into a log-skeleton interval of the auto WHAM ladder.
export constexpr std::size_t nitrogenBETMaxGradientExtrasPerInterval = 2;
/// Langmuir coverages of the short GCMC probes used to fit Langmuir–Freundlich / Toth.
export constexpr std::array<double, 3> nitrogenBETLangmuirProbeCoverages{0.1, 0.5, 0.9};

/// Type I sketch used to place the auto WHAM pressure ladder.
export enum class NitrogenBETIsothermModel
{
  Langmuir,              ///< m = 1, b = K_H / n_sat.
  LangmuirFreundlich,    ///< Sips: θ = (bP)^m / (1 + (bP)^m).
  Toth                   ///< θ = bP / (1 + (bP)^t)^{1/t}, b = K_H / n_sat.
};

/// One short GCMC occupancy scout (P0 ceiling or a Langmuir-coverage probe).
export struct NitrogenBETScoutPoint
{
  double pressure{0.0};          ///< Scout pressure [Pa].
  double meanOccupancy{0.0};     ///< Plateau mean [molecules in the simulation cell].
  double standardDeviation{0.0}; ///< Plateau standard deviation.
  std::size_t peakOccupancy{0};  ///< Highest occupancy seen.
  std::size_t cycles{0};         ///< Scout cycles run.
  bool converged{false};         ///< True when the loading plateaued before the cycle cap.
  std::size_t gurvichCap{0};     ///< Hard upper bound (helium-void Gurvich, else V / v_L).
};

/// Fitted Type I isotherm from K_H, the P0 plateau, and the Langmuir-coverage probes.
export struct NitrogenBETPreIsothermFit
{
  NitrogenBETIsothermModel model{NitrogenBETIsothermModel::Langmuir};
  double saturationLoadingPerCell{0.0};  ///< n_sat [molecules / cell].
  double affinity{0.0};                  ///< Langmuir / Sips / Toth b [1/Pa].
  double exponent{1.0};                  ///< Sips m or Toth t (1 for Langmuir).
  double rSquared{0.0};                  ///< Linearized Sips r² (or Toth n-space r²).
  double langmuirRSquared{0.0};          ///< Linearized Sips r² with m fixed at 1.
  bool langmuirRejected{false};          ///< Nested test rejected m = 1.
  bool hillPlotFlat{true};               ///< Consecutive pairwise Sips slopes agree.
  double hillExponentLow{1.0};           ///< Pairwise m on the lower two valid probes.
  double hillExponentHigh{1.0};          ///< Pairwise m on the upper two valid probes.
  const char* selectionReason{"Langmuir from K_H and n_sat"};
};

/// Unbiased GCMC occupancy at a set pressure. The input system is copied.
/// \p runSeed is the seed of the run: each pressure, and a dense start, get their own stream from it.
/// \p maximumCycles caps the scout (default 15000); early exit still applies when the loading plateaus.
export NitrogenBETScoutPoint scoutNitrogenBETOccupancy(System system, double pressurePa, std::uint64_t runSeed,
                                                       std::size_t maximumCycles = 15000,
                                                       bool startFromCurrent = false, bool vaporRoot = false,
                                                       bool optimizeLambda = false);

/// Langmuir P(θ) = (θ / (1 − θ)) / b. Returns 0 if b or θ is not usable.
export double langmuirPressureAtCoverage(double coverage, double affinity);

/// Choose Langmuir vs Sips vs Toth from K_H, n_sat, and the Langmuir-coverage probes.
/// Probe loadings are in molecules per crystallographic unit cell.
export NitrogenBETPreIsothermFit fitNitrogenBETPreIsotherm(double henryCoefficientPerCell,
                                                           double saturationLoadingPerCell,
                                                           double gurvichLoadingPerCell,
                                                           std::span<const SimulatedIsothermPoint> probes);

/// n(P) [molecules / cell] from a pre-isotherm fit.
export double nitrogenBETPreIsothermLoadingPerCell(const NitrogenBETPreIsothermFit& fit, double pressure);

/// Place WHAM rungs from a fitted Type I isotherm: equal Fisher overlap (arcsine in θ
/// for Langmuir/Sips; ∫ dθ/√(θ(1−θ^t)) for Toth) on a log-spaced skeleton (gap ≤
/// `nitrogenBETMaxLogSpacingMultiplier` equal-log steps). Leftover rungs go into the
/// skeleton intervals with the largest Fisher-coordinate jump, at most
/// `nitrogenBETMaxGradientExtrasPerInterval` per interval. Endpoints are kept.
export std::vector<double> placePressuresByPreIsothermFisher(double lowestPressure, double highestPressure,
                                                             std::size_t numberOfRungs,
                                                             const NitrogenBETPreIsothermFit& fit);

/// Place WHAM rungs from a Langmuir sketch of K_H and n_sat (Fisher overlap, log skeleton).
/// A missing Henry coefficient, a non-positive plateau, or a flat window returns a
/// log-spaced ladder.
export std::vector<double> placePressuresByLangmuirEqualOccupancy(double lowestPressure, double highestPressure,
                                                                  std::size_t numberOfRungs,
                                                                  double henryCoefficientPerCell,
                                                                  double saturationLoadingPerCell);

/// A WHAM ladder placed for the BET area, see `placePressuresForBETArea`.
export struct BETLadderPlacement
{
  std::vector<double> pressures;       ///< The new ladder [Pa], strictly increasing, with the endpoints of the old one.
  double monolayerPressure{0.0};       ///< The monolayer point of the measured isotherm [Pa].
  std::size_t overlapRungs{0};         ///< Rungs that keep the ladder connected; the others serve the BET area.
  /// Variance of the BET area on the old ladder over that on the new one, the largest double where neighbors in the old
  /// ladder share no loadings at all.
  double varianceRatio{0.0};
};

/// Place WHAM rungs where they lower the statistical error of the BET area, from the loadings measured on the
/// present ladder.
///
/// A ladder of equal overlap connects the state points, but it has few rungs where the loading hardly changes with
/// the pressure, and that is where the monolayer point of a microporous material lies. Half of the rungs keep equal
/// overlap from the lowest to the highest pressure. Each of the others goes to where it adds most to the
/// precision of the loading at the monolayer point (which moves with the isotherm), by the asymptotic
/// covariance of WHAM. The point is the one that `fitNitrogenBET` accepts on the measured isotherm, and the largest
/// maximum of n(1 - P/P0)^2 when that isotherm has no valid BET window.
///
/// `histograms[i][N]` counts the loading N at `pressures[i]`. Returns nothing when the isotherm has no monolayer
/// point inside the ladder, when `minimumOverlap` between neighbors takes all rungs, when the pressures are too close
/// together to place others between them, and when the new ladder would not be more precise than the present one.
export std::optional<BETLadderPlacement> placePressuresForBETArea(
    std::span<const double> pressures, std::span<const std::vector<std::size_t>> histograms, double saturationPressure,
    double minimumOverlap);

/// The phase cut of a macrostate distribution ln P(N): the N at the deepest valley, the one that maximizes
/// min(highest point left of it, highest point right of it) - ln P(N), with that depth; nothing when the
/// depth is below `bimodalDepthThreshold` and the distribution is one phase.
///
/// An N that was never sampled (ln P at or below `logZeroThreshold`) is given the lower of its nearest
/// sampled neighbours, the one nearest sampled value where it has neighbours on one side only. It is then
/// never a valley by itself: an N that happened to go unvisited inside a peak (sparse sampling high up,
/// or one block of many) is read as the peak around it, and a gap between two peaks is as deep as the
/// sampled flanks on either side of it have come down, no deeper. Filling such an N far below everything
/// sampled, as was done, cut a one-phase distribution in two at the first hole in it.
export std::optional<std::pair<std::size_t, double>> findMacrostatePhaseSplit(std::span<const double> logProbability,
                                                                             double logZeroThreshold,
                                                                             double bimodalDepthThreshold);

/// One point of a coexistence scan: the reweighted macrostate distribution at a value of ln f.
export struct MacrostateScanPoint
{
  /// ln(liquid weight / vapor weight) when the distribution is bimodal; nothing when it is one phase.
  std::optional<double> weightDifference;
  /// <N> of the distribution (any constant offset of N is immaterial).
  double meanMolecules;
};

/// The value of x = ln f in [lower, upper] where the vapor and the liquid peak of the reweighted macrostate
/// distribution carry equal weight, or nothing when the range holds no transition. `evaluate(x)` gives the
/// distribution at x as a MacrostateScanPoint. The caller checks that the distribution at the returned x is
/// bimodal: for a fluid that densifies continuously the search ends on a one-phase distribution.
///
/// The range is scanned at `numberOfScanPoints` evenly spaced x. Two successive bimodal points whose weight
/// difference changes sign bracket the equal-weight point, and were the only bracket looked for: the bimodal
/// window is about 2 (barrier - threshold) / (N_liquid - N_vapor) wide in ln f, a hundredth for a few hundred
/// molecules, while 200 points over four decades of pressure are 0.046 apart, so that no two points fell
/// inside it and a clear transition was reported as 'no coexistence found'. Without such a pair the bracket
/// is the pair of successive points across which <N> rises the most (neither of them a bimodal point on the
/// wrong side). The bisection takes a bimodal midpoint by the sign of its weight difference and a one-phase
/// midpoint by its <N> against the mean of the two ends, which narrows it into the bimodal window.
export std::optional<double> locateEqualWeightPoint(double lower, double upper, std::size_t numberOfScanPoints,
                                                    const std::function<MacrostateScanPoint(double)>& evaluate);

/// Pin the temperature of a system: T, beta, the force field (shifts and tail corrections), the species
/// partition functions and the CBMC conformation reservoirs. A no-op when the system is already at T.
export void pinSystemTemperature(System& system, double temperature);

/// Remove every integer molecule of the swappable (adsorbate) components, so that a Widom or occupancy scout
/// starts from the empty host. Fractional molecules and fixed (non-swappable) co-adsorbates such as cations are
/// kept: they are part of the host the adsorbate sees.
export void removeSwappableIntegerMolecules(System& system);

/// Pin T, P and Peng–Robinson fugacity coefficients on a system (WHAM replica re-placement).
export void pinSystemPengRobinsonPressure(System& system, double pressurePa, bool vaporRoot = false);

/// Unbiased GCMC scout at the component saturation pressure P0: filling ceiling for TMMC N_max / WHAM cycles.
export struct NitrogenBETFillingCeiling
{
  std::size_t maxMacrostate{0};   ///< Ceiling placed just above the plateau loading.
  double meanOccupancy{0.0};      ///< Plateau mean occupancy [molecules in the simulation cell].
  double standardDeviation{0.0};  ///< Plateau standard deviation.
  std::size_t peakOccupancy{0};   ///< Highest occupancy seen during the scout.
  std::size_t cycles{0};          ///< Scout cycles run.
  bool converged{false};          ///< True when the loading plateaued before the cycle cap.
  std::size_t gurvichCap{0};      ///< Hard upper bound (helium-void Gurvich, else V / v_L).
  double saturationPressure{0.0}; ///< P0 used for the scout [Pa].

  /// Set a TMMC ceiling from four consecutive scout blocks if their means agree.
  bool applyStableTMMCTail(const std::array<double, 4>& means, const std::array<double, 4>& secondMoments);
};

export Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const NitrogenBETFillingCeiling& ceiling);
export Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, NitrogenBETFillingCeiling& ceiling);

/// Scout occupancy at P0 with the system's own swap moves and return N_max.
/// The input system is copied; TMMC window bounds on the original are not used (the scout must
/// be free to fill past the default maxMacrostate of 100).
/// \p runSeed and \p maximumCycles (default 15000) are forwarded to the occupancy scout.
export NitrogenBETFillingCeiling scoutNitrogenBETFillingCeiling(System system, std::uint64_t runSeed,
                                                                std::size_t maximumCycles = 15000,
                                                                bool useTMMCTail = false, bool vaporRoot = false,
                                                                bool optimizeLambda = false);

/// Write the P0 scout and chosen filling ceiling to a report stream.
export void writeNitrogenBETFillingCeiling(std::ostream& stream, const NitrogenBETFillingCeiling& ceiling);

/// Liquid packing of a volume [Å³]: ceil(V / liquidVolume). Used as a hard cap on the P0 scout.
export inline std::size_t gurvichOccupancy(double volume, double liquidVolume)
{
  return std::max(1uz, static_cast<std::size_t>(std::ceil(volume / liquidVolume)));
}
