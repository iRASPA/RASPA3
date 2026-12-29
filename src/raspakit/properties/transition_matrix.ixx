module;

export module transition_matrix;

import std;

import archive;
import double3;
import transition_matrix_nd;

/**
 * \brief Represents the transition matrix for TMMC simulations.
 *
 * The TransitionMatrix struct encapsulates the data and methods required for performing
 * Transition Matrix Monte Carlo (TMMC) simulations. It maintains the collection matrix,
 * bias factors, natural logarithm of probability distributions, and histograms to
 * compute macrostates and adjust biases during the simulation. It provides methods
 * to initialize data structures, update matrices and histograms, calculate bias factors,
 * adjust biases, clear statistics, and write statistics to files.
 */
export struct TransitionMatrix
{
  std::uint64_t versionNumber{2};  ///< Version 1 is the RASPA 3.1.0 layout.

  std::optional<TransitionMatrixMultidimensional> joint{};
  std::size_t collectionRow(const std::vector<std::size_t>& counts, std::size_t component) const;
  void recordMove(double3 weights, std::size_t oldRow, std::size_t component);
  double exchangeBias(const std::vector<std::size_t>& counts, std::size_t component, bool insert);

  bool operator==(TransitionMatrix const&) const = default;

  std::vector<double3> cmatrix;        ///< Collection matrix: x=deletion, y=no change, z=insertion.
  // Local reference multipliers on the flattened chain in refinement or production.
  // Row i uses i for a downward move and i+1 for an upward move, including walls.
  std::vector<double> localFugacityRatio;
  std::vector<double3> localCMatrix;
  // Used in ParallelTMMC lambda-chain equilibration and production. Empty for
  // integer chains and checkpoints whose earlier trials have no direction counts.
  std::vector<double3> lambdaAttempts;  ///< Down (x) and up (z) trials, including hard rejections.
  void recordLambdaAttempt(std::size_t oldN, std::size_t oldBin, bool up);

  // The symmetric proposal probability is 1/2, including at a window wall.
  // Estimate each transition as half the conditional mean physical acceptance.
  static std::pair<double, double> linkDenominators(std::span<const double3> rows,
                                                    std::span<const double3> attempts, std::size_t i)
  {
    if (!attempts.empty()) return {2.0 * attempts[i].z, 2.0 * attempts[i + 1uz].x};
    const auto total = [](const double3& row) { return row.x + row.y + row.z; };
    return {total(rows[i]), total(rows[i + 1uz])};
  }

  // ParallelTMMC can also attempt whole-molecule CBMC swaps on the decoupled slice.
  // These rows have a different proposal kernel from cmatrix and are normalized separately.
  std::vector<double3> directCBMC;
  // Mixed equilibration only. Squared clipped contributions to the two global estimators.
  std::vector<double3> chainSquares, directSquares;
  // Production only. The direct transition spans a complete set of lambda hops.
  std::vector<double> directLocalFugacityRatio;
  std::vector<double3> localDirectCBMC;
  std::vector<double> lambdaGrid;  ///< Physical coupling coordinates, empty for the ordinary uniform grid.

  void recordDirectCBMC(double3 acceptance, std::size_t oldN);

  double coupling(std::size_t bin, double delta) const
  {
    return lambdaGrid.empty() ? delta * static_cast<double>(bin) : lambdaGrid[bin];
  }

  std::vector<double> bias;            ///< Bias factors for each macrostate.
  std::vector<double> lnpi;            ///< Natural logarithm of the probability distribution.
  std::vector<double> forward_lnpi;    ///< Running sum of the forward transition log-probabilities (diagnostic).
  std::vector<double> reverse_lnpi;    ///< Running sum of the reverse ones; lnpi = forward - reverse (diagnostic).
  std::vector<std::size_t> histogram;  ///< Histogram of macrostate visits.

  std::size_t numberOfSteps = {0};        ///< Number of steps performed in the TMMC simulation.
  std::size_t minMacrostate = {0};        ///< Minimum molecule count (window bound).
  std::size_t maxMacrostate = {100};      ///< Maximum molecule count (window bound).
  /// CFCMC lambda bins along the flattened (N, λ) chain. 1 keeps the historical 1D N-only matrix.
  std::size_t numberOfLambdaBins = {1};
  /// Lambda bin of the selected component *before* the current move (for updateMatrix).
  std::size_t currentLambdaBin = {0};

  /// The index 'chainIndex' returns for a state outside the chain (not below the size of any array).
  static constexpr std::size_t outsideChain = std::numeric_limits<std::size_t>::max();

  [[nodiscard]] bool lambdaChain() const { return numberOfLambdaBins > 1uz; }
  [[nodiscard]] std::size_t lambdaBinCount() const { return std::max(1uz, numberOfLambdaBins); }
  [[nodiscard]] std::size_t lastLambdaBin() const { return lambdaBinCount() - 1uz; }
  [[nodiscard]] std::size_t numberOfMoleculeStates() const { return maxMacrostate - minMacrostate + 1uz; }
  /// The states of the chain. An (N, λ) chain runs from (minN, 0) to (maxN, 0): the window bounds are integer
  /// states. The states (maxN, k > 0) hold maxN molecules and a partly coupled one more, which is past the
  /// ceiling: at a ceiling set by the physical packing they cannot be reached, a Wang-Landau histogram that
  /// counted them never turned flat, and the walk was held against them.
  [[nodiscard]] std::size_t numberOfChainStates() const
  {
    return lambdaChain() ? (maxMacrostate - minMacrostate) * lambdaBinCount() + 1uz : numberOfMoleculeStates();
  }

  /// Flatten (N, k) onto the 1D chain: index = (N - minN) * nλ + k. Outside the chain returns 'outsideChain'.
  [[nodiscard]] std::size_t chainIndex(std::size_t N, std::size_t lambdaBin) const
  {
    if (N < minMacrostate || N > maxMacrostate) return outsideChain;
    const std::size_t nLambda = lambdaBinCount();
    const std::size_t k = lambdaChain() ? lambdaBin : 0uz;
    if (k >= nLambda || (N == maxMacrostate && k > 0uz)) return outsideChain;
    return (N - minMacrostate) * nLambda + k;
  }
  /// Whether the link between the chain states 'index' and 'index + 1' is supported: accepted transitions were
  /// recorded in both directions. Only then does the collection matrix give a detailed-balance ratio; ln Pi is
  /// carried flat across an unsupported link (to keep the bias continuous), which is not an estimate.
  [[nodiscard]] bool linkSupported(std::size_t index) const
  {
    if (index + 1uz >= cmatrix.size()) return false;
    if (!lambdaAttempts.empty() && (lambdaAttempts[index].z <= 0.0 || lambdaAttempts[index + 1uz].x <= 0.0))
      return false;
    return cmatrix[index].z > 0.0 && cmatrix[index + 1uz].x > 0.0;
  }
  /// The lowest and highest molecule count with a visited chain state; empty when nothing was visited.
  [[nodiscard]] std::optional<std::pair<std::size_t, std::size_t>> visitedMoleculeRange() const;
  /// The longest run of visited molecule counts joined by supported links (for an (N, λ) chain every link from
  /// (N, 0) to (N + 1, 0)): the range over which ln Pi(N) is one estimate. Empty when nothing was visited.
  [[nodiscard]] std::optional<std::pair<std::size_t, std::size_t>> supportedMoleculeRange() const;
  std::size_t updateTMEvery = {1000000};  ///< Number of steps between bias updates.
  std::size_t numberOfUpdates = {0};      ///< Rebuilds of ln Pi from the current statistics (reset with them).

  bool doTMMC = {false};   ///< Flag indicating whether to perform TMMC simulation.
  bool useBias = {false};  ///< Flag indicating whether to use bias for changing macrostates.

  /// File name for the statistics output; parallel drivers set a unique name per walker.
  std::string statisticsFileName{"tmmc/tmmc_statistics.txt"};
  bool useTMBias = {true};                   ///< Flag indicating whether to use Transition Matrix bias.
  bool rejectOutOfBound = {true};            ///< Flag indicating whether to reject moves outside macrostate bounds.
  bool rezeroAfterInitialization = {false};  ///< Flag indicating whether to reset statistics after initialization.

  /// Wang-Landau flattening of the macrostate bias.
  ///
  /// The transition-matrix bias can only be sharpened where the collection matrix already holds counts, and
  /// `adjustBias` flattens everything outside the visited range to the value at its edge. A walker that
  /// reaches equilibrium loading therefore sees no gradient back down and stops exploring: at 77 K in a
  /// zeolite ln Pi spans several hundred over the window, which is not a barrier a walk crosses unaided.
  /// Wang-Landau penalises whichever state is occupied, so the bias grows in the states already seen and
  /// pushes the walker into the ones it has not, which is what makes the walk over N ergodic. The estimate
  /// itself is unaffected: the collection matrix records the unbiased acceptance probabilities, so ln Pi
  /// stays an unbiased estimator no matter what bias drove the sampling.
  std::vector<double> wangLandauHistogram;  ///< Visits per macrostate since the last flatness test.
  double wangLandauFactor = {1.0};          ///< The modification factor ln f, halved on each flat histogram.
  double wangLandauFactorFloor = {1.0e-6};  ///< Below this ln f the bias is effectively frozen.
  double wangLandauFlatness = {0.8};        ///< A histogram is flat when its least entry reaches this * mean.
  std::size_t wangLandauCheckEvery = {10000};  ///< Visits between flatness tests.
  std::size_t wangLandauVisits = {0};          ///< Visits since the last flatness test.
  bool useWangLandau = {false};                ///< Flag indicating whether Wang-Landau owns the bias.

  /**
   * \brief Initializes the transition matrix and related data structures.
   *
   * Sets up the collection matrix, bias vectors, and histograms based on the specified
   * macrostate range. Initializes bias factors and probability distributions to default values.
   * Should be called before starting the TMMC simulation.
   */
  void initialize();

  /**
   * \brief Updates the collection matrix with acceptance probabilities.
   *
   * Records the probabilities of transitions between macrostates in the collection matrix.
   * The acceptance probabilities vector Pacc contains probabilities for deletion (x),
   * no change (y), and insertion (z) moves. Only attempts that can change the macrostate
   * are recorded; moves that leave N unchanged do not call this. A zero vector is a no-op
   * (used by 1D-N TMMC to skip CFCMC lambda hops). With numberOfLambdaBins > 1 the matrix is the flattened
   * (N, λ) chain and lambda hops are real ±1 transitions; the 2-argument overload records
   * at currentLambdaBin.
   *
   * \param Pacc A double3 vector containing acceptance probabilities for deletion (x),
   *             no change (y), and insertion (z) moves.
   * \param oldN The molecule count before the move.
   */
  void updateMatrix(double3 Pacc, std::size_t oldN);
  void updateMatrix(double3 Pacc, std::size_t oldN, std::size_t oldLambdaBin);

  /**
   * \brief Updates the histogram of macrostate visits.
   *
   * Increments the histogram count for the given macrostate N, tracking how often each
   * macrostate is visited during the simulation.
   *
   * \param N The current molecule count.
   * \param lambdaBin The current lambda bin (ignored when numberOfLambdaBins is 1).
   */
  void updateHistogram(std::size_t N, std::size_t lambdaBin = 0);

  /**
   * \brief Penalises the occupied macrostate and runs the Wang-Landau schedule.
   *
   * Subtracts the current modification factor from the bias of macrostate N and counts the visit. Once
   * `wangLandauCheckEvery` visits have accumulated the histogram is tested for flatness, and a flat one
   * halves the modification factor and starts a new stage. Does nothing unless `useWangLandau` is set.
   *
   * \param N The current molecule count.
   * \param lambdaBin The current lambda bin (ignored when numberOfLambdaBins is 1).
   */
  void visitWangLandau(std::size_t N, std::size_t lambdaBin = 0);

  /**
   * \brief Calculates the bias factor between two macrostates.
   *
   * Computes the bias factor used to adjust the acceptance probability of moves
   * between macrostates. The bias factor is calculated as the exponential of the
   * difference in bias between the new and old macrostate.
   *
   * \param newN The molecule count after the move.
   * \param oldN The molecule count before the move.
   * \return The bias factor for the transition from oldN to newN.
   *
   * The two-argument form infers lambda bins: same N uses currentLambdaBin; insertion
   * is (N, last) → (N+1, 0); deletion is (N, 0) → (N−1, last). Lambda hops must call
   * the four-argument form.
   */
  double biasFactor(std::size_t newN, std::size_t oldN);
  double biasFactor(std::size_t newN, std::size_t oldN, std::size_t newLambdaBin, std::size_t oldLambdaBin);

  /// Keep the sampling weights unchanged when refreshing production estimates.
  enum class BiasUpdate { Adapt, Keep };

  /// Refresh ln Pi at the configured step interval, optionally refining the sampling weights.
  void adjustBias(BiasUpdate update = BiasUpdate::Adapt, bool write = true);

  /**
   * \brief Hands the bias from Wang-Landau to the transition matrix.
   *
   * Clears `useWangLandau` and immediately rebuilds the bias as -ln Pi from the collection
   * matrix (the exact flattening bias), without waiting for the next `updateTMEvery`
   * boundary. Only used while adapting the bias.
   */
  void switchToTMBias();

  /**
   * \brief Fixes the Wang-Landau bias as it stands.
   *
   * The bias keeps flattening the walk but no longer changes: the modification factor becomes zero, so that
   * visitWangLandau() leaves the differences of the bias alone and adjustBias() only refreshes ln Pi. The walk
   * is then a Markov chain with a fixed stationary distribution. Meant for a bias whose modification factor has
   * become small; a bias that has not converged traps the walk when it is fixed.
   */
  void fixWangLandauBias() { wangLandauFactor = 0.0; }
  /// Whether the bias is a Wang-Landau bias that was fixed.
  [[nodiscard]] bool wangLandauBiasIsFixed() const { return useWangLandau && !(wangLandauFactor > 0.0); }

  /**
   * \brief Recomputes ln Pi from the collection matrix and re-derives the bias.
   *
   * The shared core of adjustBias() and switchToTMBias(): runs the detailed-balance
   * recursion over the visited range, flattens ln Pi outside it, normalizes, and writes
   * bias = -ln Pi only in adaptive mode when Wang-Landau does not own the bias.
   */
  void recomputeLnPiAndBias(BiasUpdate update = BiasUpdate::Adapt, bool write = true);

  /**
   * \brief Clears the collection matrix and resets counters.
   *
   * Resets the collection matrix, histogram, bias factors, and related counters to
   * their initial values. Typically used after initialization cycles to reset statistics.
   * Only has an effect when rezeroAfterInitialization is set. A joint matrix of several particle
   * numbers is cleared in the same way.
   */
  void clearCMatrix();

  /**
   * \brief Resets the collection matrix and visit histogram but keeps the bias.
   *
   * Unlike clearCMatrix() the bias (including the Wang-Landau state) survives, so an
   * ongoing biased walk continues undisturbed while the statistics start from zero.
   * Used at production start to drop the pre-production samples, which were taken on
   * configurations that had not yet relaxed into the deep adsorption sites.
   */
  void clearStatisticsKeepBias();

  /**
   * \brief Writes the transition matrix statistics to a file.
   *
   * Outputs the current state of the collection matrix, bias factors, probability
   * distributions, and histogram data to a text file for analysis and debugging.
   */
  void writeStatistics();

  /// The grand-canonical mean and variance of the molecule count at the fugacity the walk ran at, reweighted from
  /// ln Pi over 'supportedMoleculeRange' (the integer states (N, 0) of an (N, lambda) chain); empty when nothing
  /// was visited. The averages a biased walk samples directly are flat-histogram averages, not these.
  [[nodiscard]] std::optional<std::pair<double, double>> reweightedMoleculeCountMeanAndVariance() const;

  friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const TransitionMatrix& m);
  friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, TransitionMatrix& m);
};
