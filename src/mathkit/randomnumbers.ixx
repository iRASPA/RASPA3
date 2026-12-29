module;

export module randomnumbers;

import std;

import archive;
import double3;
import double3x3;
import simd_quatd;

export struct RandomNumber
{
  /// Only used as a deserialization target; the state is overwritten by the archive read.
  RandomNumber() : RandomNumber(std::size_t{0uz}) {}

  RandomNumber(std::optional<std::size_t> s)
  {
    // the device is opened only when no seed is given (it is a system call)
    seed = s.has_value() ? s.value() : std::random_device{}();
    mt = std::mt19937_64(seed);
    uniformDistribution = std::uniform_real_distribution<double>(0.0, 1.0);
    normalDistribution = std::normal_distribution<double>();
  }

  bool operator==(RandomNumber const &rhs) const
  {
    return (mt == rhs.mt) && (seed == rhs.seed) && (count == rhs.count);
  }

  /// Marker that starts the archive record (a sanity check that the stream is positioned at a RandomNumber).
  static constexpr std::uint64_t archiveMarker{0x52414E444F4D2121};  // "RANDOM!!"
  /// Archive format version (1: seed, count, and the engine state as its standard textual representation).
  static constexpr std::uint64_t versionNumber{1};

  std::mt19937_64 mt;
  std::size_t seed{1400};
  std::size_t count{0};  ///< Number of draws since seeding (diagnostic; the restart no longer replays it).
  std::uniform_real_distribution<double> uniformDistribution;
  /// mutable: writing a restart file resets the cached Box-Muller value (see the archive operator).
  mutable std::normal_distribution<double> normalDistribution;

  /// Standard textual representation of the engine state (portable across standard libraries and platforms).
  std::string engineState() const;
  /// Restores the engine from its textual representation.
  void setEngineState(const std::string &state);

  /// A draw in [0, 1). The many places that take an index as 'std::size_t(n * uniform())' rely on the open end: for
  /// a draw of at most 1 - 2^-53 the product rounds to a double below n for every n, so the index stays in range.
  /// The standard asks for [0, 1), but libc++ makes the draw from the 64 bits of the engine converted to a double,
  /// which rounds the 1024 largest of them up to 2^64 and gives exactly one (once in 2^54 draws). Such a draw is
  /// the largest double below one here.
  inline double uniform()
  {
    ++count;
    const double value = uniformDistribution(mt);
    return value < 1.0 ? value : 0x1.fffffffffffffp-1;
  }

  inline std::size_t uniform_integer(std::size_t first, std::size_t last)
  {
    ++count;
    std::uniform_int_distribution<std::size_t> distribution(first, last);
    return distribution(mt);
  }

  inline double Gaussian()
  {
    ++count;
    return normalDistribution(mt);
  }

  inline double Gaussian(double mean, double sigma)
  {
    ++count;
    std::normal_distribution<double> normal_distribution{mean, sigma};
    return normal_distribution(mt);
  }

  std::size_t integer(std::size_t i, std::size_t j)
  {
    // (clamped as below: the product can round up to the count itself)
    return i + std::min(static_cast<std::size_t>(static_cast<double>(j + 1 - i) * uniform()), j - i);
  }

  std::pair<std::size_t, std::size_t> randomPairAdjacentIntegers(std::size_t size)
  {
    if (size <= 1) return std::make_pair(0, 0);
    // The first of the pair is uniform over all the integers, the second one of its neighbours. Drawing the
    // lower of the pair from [0, size-2] and swapping the two with probability one half made the first and the
    // last integer the first of the pair half as often as the ones in between: of three systems the middle one
    // took half the steps. The order of the pair is not symmetric at the two ends, so what is done with a pair
    // may not depend on it (the moves between two systems draw their own direction).
    const std::size_t first = std::min(static_cast<std::size_t>(static_cast<double>(size) * uniform()), size - 1);
    const bool up = uniform() < 0.5;
    if (first == 0) return std::make_pair(first, first + 1);
    if (first == size - 1) return std::make_pair(first, first - 1);
    return std::make_pair(first, up ? first + 1 : first - 1);
  }

  /// Uniformly distributed unit vector (Marsaglia). Same as 'randomVectorOnUnitSphere'; kept for the call sites
  /// that use this name. The earlier inline version dropped the '- 1.0' of the Marsaglia draws and therefore only
  /// returned directions with x >= 0 and y >= 0, which broke the symmetry of the pair/group insertion proposals.
  inline double3 UnitSphere() { return randomVectorOnUnitSphere(); }

  double3 randomVectorOnUnitSphere();
  double3 randomVectorOnCone(double3 v, double angle);
  double3x3 randomRotationMatrix();
  double3x3 randomRotationAroundX(double angle);
  double3x3 randomRotationAroundY(double angle);
  double3x3 randomRotationAroundZ(double angle);
  simd_quatd randomSimdQuatd();
  simd_quatd smallRandomQuaternion(double angleRange);

  /// Draws an index with probability proportional to its weight: the draw of 'std::discrete_distribution' step
  /// for step (the weights normalized, their cumulative sums, the upper bound of one uniform double), so that a
  /// seeded sequence is the one that distribution gave, without its allocation of the cumulative table on every
  /// call: the table is a per-thread scratch vector that is only ever grown.
  std::size_t categoricalDistribution(std::span<const double> weights)
  {
    ++count;
    // Running sums of the weights themselves, and the draw scaled to their total: dividing each weight by the total
    // first left the last sum a rounding short of one, and a draw above it fell through to the last category even
    // when that had no weight at all. A zero weight adds a zero-width interval, which upper_bound never lands in;
    // a draw that rounds up to the total steps back to the last category that has weight.
    thread_local std::vector<double> cumulative{};
    thread_local std::vector<std::uint8_t> isInfinite{};
    const std::size_t n = weights.size();
    cumulative.resize(n);
    // The exponent bits of a weight (all ones: infinite or NaN), read as bytes through a reference: the library is
    // compiled with finite mathematics only, under which std::isinf / std::isnan, a comparison with a NaN and a bit
    // test of a value the compiler holds to be finite are folded away.
    // (And through a volatile copy, as 'isFiniteValue' does: without it the test of a weight that comes straight
    // out of arithmetic, an overflowed std::exp, can still be folded.)
    auto bitsOf = [](const double &value)
    {
      std::uint64_t bits{};
      std::memcpy(&bits, &value, sizeof(bits));
      volatile std::uint64_t stored = bits;
      const std::uint64_t copy = stored;
      return copy;
    };
    constexpr std::uint64_t exponent = 0x7ff0000000000000ull;
    isInfinite.assign(n, 0);
    double largest = 0.0;
    std::size_t infinite = 0;
    for (std::size_t i = 0; i < n; ++i)
    {
      const std::uint64_t bits = bitsOf(weights[i]);
      const bool nonFinite = (bits & exponent) == exponent;
      // a negative weight makes the sums fall, which the search for the draw assumes they never do
      const bool nan = nonFinite && (bits & 0x000fffffffffffffull) != 0;
      const bool negative = (bits >> 63) != 0 && weights[i] != 0.0;
      if (nan || negative)
      {
        throw std::invalid_argument("RandomNumber::categoricalDistribution: the weights must not be negative or NaN");
      }
      if (nonFinite)
      {
        isInfinite[i] = 1;
        ++infinite;
      }
      else
      {
        largest = std::max(largest, weights[i]);
      }
    }
    // An infinite weight (an overflowed Boltzmann factor) outweighs every finite one: the draw is among the infinite
    // weights, with equal chances (the draw used to be infinite itself, past every running sum, and took the last
    // category). Finite weights large enough for their sum to overflow are scaled by the largest.
    // (By a power of two, and not by one over the largest: for a weight above 4.5e307, exp(709) for one, that is
    // below the smallest normal number. A build that flushes such numbers to zero, as the -ffast-math builds of
    // GCC do, then had a total of zero and refused weights that are finite and positive.)
    const double scale =
        (largest > std::numeric_limits<double>::max() / static_cast<double>(n + 1)) ? 0x1p-512 : 1.0;
    double total = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
      total += (infinite > 0) ? static_cast<double>(isInfinite[i]) : scale * weights[i];
      cumulative[i] = total;
    }
    if (!(total > 0.0))
    {
      throw std::invalid_argument("RandomNumber::categoricalDistribution: the weights must have a positive sum");
    }
    const double draw = uniformDistribution(mt) * total;
    std::size_t index =
        static_cast<std::size_t>(std::upper_bound(cumulative.begin(), cumulative.end(), draw) - cumulative.begin());
    if (index >= n) index = n - 1;
    auto hasWeight = [&](std::size_t i) { return infinite > 0 ? isInfinite[i] != 0 : weights[i] > 0.0; };
    while (!hasWeight(index)) --index;
    return index;
  }

  friend Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const RandomNumber &r);
  friend Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, RandomNumber &r);
};
