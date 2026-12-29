module;

export module bond_potential;

import std;

import stringutils;
import finite_value;
import archive;
import randomnumbers;
import rejection_envelope;
import double3;
import double3x3;
import units;

// Exact rejection sampling of the bond-length density p(r) ~ r^2 exp(-beta u(r)) on [lo, hi] (also used for the
// Urey-Bradley 1-3 distances):
// uniform proposals against a grid-estimated envelope (the 10% headroom covers the discretization
// error of the grid maximum for these smooth one-dimensional densities). The former samplers
// accepted with r^2 exp(-beta u) directly, which exceeds one for r > 1 or u < 0 and silently
// truncates -- not a valid rejection scheme for the anharmonic bond types.
export template <typename EnergyFunction>
double sampleBondLengthRejection(const Potentials::PotentialTag& tag, RandomNumber& random, double lo, double hi,
                                 double beta, EnergyFunction energy)
{
  // the envelope depends on the potential, the temperature and the interval only: estimated once per thread
  const double envelope = Potentials::cachedEnvelope(tag, beta, lo, hi,
                                                     [&]
                                                     {
                                                       constexpr std::size_t numberOfGridPoints = 1024;
                                                       double maximum = -std::numeric_limits<double>::max();
                                                       for (std::size_t i = 0; i != numberOfGridPoints; ++i)
                                                       {
                                                         double r = lo + (hi - lo) * (static_cast<double>(i) + 0.5) /
                                                                             static_cast<double>(numberOfGridPoints);
                                                         maximum = std::max(maximum, 2.0 * std::log(r) - beta * energy(r));
                                                       }
                                                       // (An interval that does not start at zero has its lower end
                                                       // in the grid as well: a density that falls from there, the
                                                       // Buckingham form without a barrier, has its maximum at that
                                                       // end, half a grid step below the first midpoint and, for a
                                                       // steep one, far above what the headroom covers.)
                                                       if (lo > 0.0)
                                                       {
                                                         maximum = std::max(maximum, 2.0 * std::log(lo) - beta * energy(lo));
                                                       }
                                                       // (And the upper end, for a density that rises all the way:
                                                       // a potential that only repels, the Buckingham form with a
                                                       // dispersion coefficient that is not positive.)
                                                       maximum = std::max(maximum, 2.0 * std::log(hi) - beta * energy(hi));
                                                       return std::log(1.1) + maximum;
                                                     });

  // In logarithms, the envelope and the density both. A potential with a well below zero (Morse, the
  // Lennard-Jones forms) has a Boltzmann factor at its minimum that a double does not hold once the well is some
  // seven hundred kT deep: the envelope and the density were then both infinite, their ratio not a number, and
  // the loop compared a uniform number with that for as long as it was left to.
  double bond_length;
  for (;;)
  {
    bond_length = lo + (hi - lo) * random.uniform();
    if (!(bond_length > 0.0)) continue;
    const double logRatio = 2.0 * std::log(bond_length) - beta * energy(bond_length) - envelope;
    if (!isFiniteValue(logRatio)) continue;
    const double uniform = random.uniform();
    if (uniform > 0.0 && std::log(uniform) <= logRatio) break;
  }
  return bond_length;
}

// How far out the bond types without a Gaussian sampler are sampled: three Angstrom, or an Angstrom and a half past
// where the potential has its minimum. Three is ample for a bond, and was the limit whatever the potential: the
// same types serve the Urey-Bradley term, a distance between atoms two bonds apart, and the distribution of one
// with its minimum at 3.2 was cut off below it.
export template <typename Type, typename Parameters>
double anharmonicUpperLength(Type type, const Parameters& parameters)
{
  constexpr double shortest = 3.0;
  constexpr double beyondMinimum = 1.5;
  switch (type)
  {
    case Type::Morse:
      return std::max(shortest, parameters[2] + beyondMinimum);
    case Type::LJ_12_6:
      return (parameters[0] > 0.0 && parameters[1] > 0.0)
                 ? std::max(shortest, std::pow(2.0 * parameters[0] / parameters[1], 1.0 / 6.0) + beyondMinimum)
                 : shortest;
    case Type::LennardJones:
      return std::max(shortest, 1.122462048309373 * parameters[1] + beyondMinimum);
    case Type::RestrainedHarmonic:
    case Type::Quartic:
    case Type::CFF_Quartic:
    case Type::MM3:
      return std::max(shortest, parameters[1] + beyondMinimum);
    default:
      return shortest;
  }
}

// The interval over which a Buckingham term A exp(-b r) - C / r^6 is sampled, and over which the normalization of
// its density is integrated (the bond and the Urey-Bradley distance: one interval for all of them, or the
// normalization is not that of what is sampled).
// The form falls without bound towards r = 0, below a barrier at the smaller of the two distances where its
// derivative, -A b exp(-b r) + 6 C / r^7, is zero; the well is at the larger one. The interval was 0.8 to 3.8
// Angstrom whatever the parameters. For the oxygen-oxygen term of BKS silica (A = 1.6e7 K, b = 2.76 / A,
// C = 2.0e6 K A^6) the barrier is at 1.50 and the well at 3.96: the interval reached 0.7 Angstrom into the region
// behind the barrier, where the energy at 0.8 is -6e6 K, and ended below the well. Every length drawn was at 0.8,
// the envelope of the rejection (a maximum over midpoints) was exceeded there by a factor of e^240, and the
// normalization was that of the collapse. With a barrier the interval now starts at the barrier and ends an
// Angstrom and a half past the well, as for the other types ('anharmonicUpperLength'), and no nearer than the 3.8
// it used to end at.
// Without a barrier there is no well to sample either: no attraction (C = 0), an attraction that wins everywhere
// (A b (7 / b)^7 exp(-7) <= 6 C: the energy rises monotonically from minus infinity), or parameters that are not
// positive. Those keep the fixed interval.
export inline std::pair<double, double> buckinghamSamplingInterval(double A, double b, double C)
{
  constexpr std::pair<double, double> fixedInterval{0.8, 3.8};
  if (!(A > 0.0) || !(b > 0.0) || !(C > 0.0)) return fixedInterval;

  // (the bisections cost a hundred logarithms, and the sampler asks for every length it draws: the last answer of
  // the thread is kept)
  struct Entry
  {
    bool used{false};
    double A{}, b{}, C{};
    std::pair<double, double> interval{};
  };
  thread_local Entry last{};
  if (last.used && last.A == A && last.b == b && last.C == C) return last.interval;

  // The derivative is zero where f(r) = ln(A b) + 7 ln(r) - b r - ln(6 C) is: f rises up to r = 7 / b and falls
  // from there, so that it has two zeros where it is positive at 7 / b, and none otherwise.
  const double offset = std::log(A) + std::log(b) - std::log(6.0 * C);
  const auto f = [offset, b](double r) { return offset + 7.0 * std::log(r) - b * r; };
  const double top = 7.0 / b;
  std::pair<double, double> interval = fixedInterval;
  if (isFiniteValue(offset) && isFiniteValue(top) && top > 0.0 && f(top) > 0.0)
  {
    const auto bisect = [&f](double negative, double positive)
    {
      for (std::size_t iteration = 0; iteration < 200; ++iteration)
      {
        const double middle = 0.5 * (negative + positive);
        if (middle == negative || middle == positive) break;
        (f(middle) > 0.0 ? positive : negative) = middle;
      }
      return 0.5 * (negative + positive);
    };
    // the barrier, below 7 / b (f falls to minus infinity towards zero)
    const double barrier = bisect(0.0, top);
    // the well, beyond 7 / b
    double beyond = 2.0 * top;
    for (std::size_t doubling = 0; doubling < 64 && f(beyond) > 0.0; ++doubling) beyond *= 2.0;
    if (barrier > 0.0 && isFiniteValue(beyond) && !(f(beyond) > 0.0))
    {
      const double well = bisect(beyond, top);
      interval = {barrier, std::max(fixedInterval.second, well + 1.5)};
    }
  }
  last = Entry{true, A, b, C, interval};
  return interval;
}

/**
 * \brief Maximum number of parameters allowed for bond potentials.
 *
 * Defines the maximum number of parameters that can be associated with a bond potential.
 */
export const std::size_t maximumNumberOfBondParameters{4};

/**
 * \brief Enumeration of different bond types.
 *
 * Specifies the type of bond potential to be used in simulations.
 */
export enum class BondType : std::size_t {
  None = 0,
  Fixed = 1,
  Harmonic = 2,
  CoreShellSpring = 3,
  Morse = 4,
  LJ_12_6 = 5,
  LennardJones = 6,
  Buckingham = 7,
  RestrainedHarmonic = 8,
  Quartic = 9,
  CFF_Quartic = 10,
  MM3 = 11
};

/**
 * \brief Represents a bond potential between two particles.
 *
 * The BondPotential struct encapsulates the type of bond and associated parameters between two particles.
 * It includes versioning for serialization, bond type, identifiers of bonded particles, and bond parameters.
 */
export struct BondPotential
{
  std::uint64_t versionNumber{1};  ///< Version number for serialization.

  std::array<std::size_t, 2> identifiers;                        ///< Identifiers of the two particles forming the bond.
  BondType type{BondType::None};                                 ///< The type of bond potential.
  std::array<double, maximumNumberOfBondParameters> parameters{};  ///< Parameters associated with the bond potential.

  /**
   * \brief Default constructor for BondPotential.
   *
   * Initializes a BondPotential object with Undefined bond type and zeroed bond IDs.
   */
  BondPotential() : identifiers({0, 0}), type(BondType::None) {}

  BondPotential(std::array<std::size_t, 2> identifiers, BondType type, std::vector<double> vector_parameters);

  /**
   * \brief Constructs a BondPotential with specified type and bond IDs.
   *
   * \param type The type of bond potential.
   * \param identifiers A pair of particle identifiers forming the bond.
   */
  BondPotential(std::array<std::size_t, 2> identifiers, const BondType type) : identifiers(identifiers), type(type) {}

  bool operator==(BondPotential const &) const = default;

  /**
   * \brief Generates a string representation of the bond potential.
   *
   * Provides a formatted string containing bond type, particle IDs, and parameters.
   *
   * \return A string describing the bond potential.
   */
  std::string print() const;

  /**
   * \brief Number of parameters required for each bond type.
   *
   * A static vector indicating the number of parameters needed for each bond type.
   */
  static inline std::array<std::size_t, 12> numberOfBondParameters{0, 1, 2, 1, 3, 2, 2, 3, 3, 4, 4, 2};

  /**
   * \brief Mapping of bond type strings to BondType enums.
   *
   * A static map that associates bond type names with their corresponding BondType enumeration values.
   */
  static inline std::map<std::string, BondType, caseInsensitiveComparator> definitionForString{
      {"NONE", BondType::None},
      {"FIXED", BondType::Fixed},
      {"HARMONIC", BondType::Harmonic},
      {"CORE_SHELL_SPRING", BondType::CoreShellSpring},
      {"MORSE", BondType::Morse},
      {"LJ_12_6", BondType::LJ_12_6},
      {"LENNARD_JONES", BondType::LennardJones},
      {"BUCKINGHAM", BondType::Buckingham},
      {"RESTRAINED_HARMONIC", BondType::RestrainedHarmonic},
      {"QUARTIC", BondType::Quartic},
      {"CFF_QUARTIC", BondType::CFF_Quartic},
      {"MM3", BondType::MM3}};

  double generateBondLength(RandomNumber &random, double beta) const;

  /**
   * \brief Multiplies every parameter with units of energy by 'factor'.
   *
   * The potential energy is homogeneous of degree one in these parameters, so the energy, its
   * derivatives and the CBMC sampling of the term are all scaled by the same factor (used by
   * solute tempering, which scales the intramolecular Hamiltonian of one component).
   */
  void scaleEnergy(double factor);

  /**
   * \brief The log of the normalization of the bond-length density sampled by generateBondLength.
   *
   * Returns log Int r^2 exp(-beta u(r)) dr over the support of the sampled density;
   * delta-distributed types (None, Fixed) contribute the log of their fixed r^2 Jacobian.
   * Memoized per (type, parameters, beta). Used by CBMC to normalize the base-conformation
   * sampler density across different growth plans (the reptation move pairs the grow weight of
   * one chain end's plan against the retrace weight of the other's, so unequal base
   * normalizations would violate detailed balance).
   */
  double logBoltzmannVolumeNormalization(double beta) const;

  double calculateEnergy(const double3 &posA, const double3 &posB) const;

  std::tuple<double, std::array<double3, 2>, double3x3> potentialEnergyGradientStrain(const double3 &posA,
                                                                                      const double3 &posB) const;

  std::tuple<double, std::array<double3, 2>, double3x3, double, double> potentialEnergyGradientHessianStrain(
      const double3 &posA, const double3 &posB) const;

  friend Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const BondPotential &b);
  friend Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, BondPotential &b);
};

/*
export template <>
struct std::formatter<BondPotential>: std::formatter<std::string_view>
{
  auto format(const BondPotential& v, std::format_context& ctx) const
  {
    std::string temp{};
    std::format_to(std::back_inserter(temp), "({}, {}, {})", v.identifiers, std::to_underlying(v.type), v.parameters);
    return std::formatter<std::string_view>::format(temp, ctx);
  }
};
*/
