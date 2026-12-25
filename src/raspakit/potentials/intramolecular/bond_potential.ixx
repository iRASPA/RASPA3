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
