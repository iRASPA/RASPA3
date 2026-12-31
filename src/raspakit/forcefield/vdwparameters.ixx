module;

export module vdwparameters;

import std;

import archive;
import double4;
import units;

/**
 * \brief Represents the van der Waals parameters for particle interactions.
 *
 * The VDWParameters struct encapsulates parameters for different types of van der Waals potentials,
 * including Lennard-Jones, Buckingham, Morse, Feynmann-Hibbs, MM3, Born-Huggins-Meyer, and many
 * potentials ported from RASPA2 (shifted-force Lennard-Jones, 12-6, 12-6-2-0, CFF, Matsuoka-Clementi-
 * Yoshimine, generic, Pellenq-Nicholson, hydrated-ion-water, Mie, and Weeks-Chandler-Andersen).
 * It includes the potential parameters, a shift value calculated at the cutoff distance,
 * tail correction energy, and the type of potential.
 *
 * All potentials support the continuous-fractional (CFCMC) lambda-scaling used for the
 * Lennard-Jones potential: the potential is evaluated at the softened distance
 *   r_soft^6 = r^6 + 0.5 (1 - lambda)^2 w^6
 * and multiplied by lambda. Here 'w' is the soft-core reference diameter of the potential
 * (the distance where the fully-coupled potential crosses zero, i.e. sigma for Lennard-Jones).
 * At lambda = 1 the original potential is recovered exactly; for lambda < 1 the energy remains
 * finite (and repulsive) in the limit r -> 0.
 */
export struct VDWParameters
{
  /**
   * \brief Enumeration of van der Waals potential types.
   */
  enum class Type : std::size_t
  {
    None = 0,
    LennardJones = 1,
    BuckingHam = 2,
    Morse = 3,
    FeynmannHibbs = 4,
    MM3 = 5,
    BornHugginsMeyer = 6,
    LennardJonesShiftedForce = 7,
    Potential12_6 = 8,
    Potential12_6_2_0 = 9,
    CFF9_6 = 10,
    CFFEpsilonSigma = 11,
    MatsuokaClementiYoshimine = 12,
    Generic = 13,
    PellenqNicholson = 14,
    HydratedIonWater = 15,
    Mie = 16,
    WeeksChandlerAndersen = 17,
    LennardJonesSecondOrderTaylorShifted = 18,
    LennardJonesSwitched = 19,       ///< Lennard-Jones times the quintic switch S(r) of OpenMM/GROMACS on [r_s, r_c].
    LennardJonesForceSwitched = 20,  ///< CHARMM force-switched Lennard-Jones (Steinbach and Brooks 1994).
    PHAST = 21,                      ///< PHAST 2.0 / PHAHST damped pair term with Smith mixing.
    RepulsiveHarmonic = 100
  };

  /// Returns whether the type is a Lennard-Jones form (epsilon, sigma) with a cutoff-dependent modification.
  static constexpr bool isLennardJonesForm(Type type)
  {
    return type == Type::LennardJones || type == Type::LennardJonesShiftedForce ||
           type == Type::LennardJonesSecondOrderTaylorShifted || type == Type::LennardJonesSwitched ||
           type == Type::LennardJonesForceSwitched;
  }

  // Hot members first: the Lennard-Jones code path only touches 'parameters', 'shift', and 'type',
  // which together occupy the first 48 bytes of the struct.
  double4 parameters;  ///< The primary potential parameters (p0..p3, RASPA2 ordering, without shift).
  double shift;        ///< The potential energy shift calculated at the cutoff distance.
  Type type{0};        ///< The type of van der Waals potential.

  /// Additional parameters (p4, p5) and derived constants.
  /// Layout: x,y hold overflow input parameters or precomputed constants
  ///   FeynmannHibbs:            x = FeynmannHibbs pre-factor  hbar^2/(24 mu kB T)  [A^2]
  ///   LennardJonesShiftedForce and LennardJonesSecondOrderTaylorShifted:
  ///                                x = (sigma/rc)^6, y = rc
  ///   LennardJonesSwitched:     x = rc, y = r_switch, z = 1 / (rc - r_switch)
  ///   LennardJonesForceSwitched: x = rc, y = r_switch, z = (r_switch / rc)^3
  ///   Generic:                  x = p4, y = p5
  ///   PellenqNicholson:         x = p4 (C10)
  ///   PHAST:                    as PellenqNicholson, y = rho [A] for mixing
  ///   HydratedIonWater:         x = p4 (C12)
  ///   BornHugginsMeyer:         x = p4 (C8)
  /// w always holds the soft-core reference diameter to the sixth power (w^6) used in the
  /// continuous-fractional lambda-scaling.
  double4 parameters2;

  double tailCorrectionEnergy;    ///< The tail correction energy for the potential.
  double tailCorrectionPressure;  ///< The tail correction pressure for the potential.

  /**
   * \brief Default constructor for VDWParameters.
   *
   * Initializes the parameters with zero values.
   */
  VDWParameters()
      : parameters(0.0, 0.0, 0.0, 0.0),
        shift(0.0),
        type(Type::LennardJones),
        parameters2(0.0, 0.0, 0.0, 0.0),
        tailCorrectionEnergy(0.0),
        tailCorrectionPressure(0.0)
  {
  }

  VDWParameters(double4 parameters, double shift, double tailCorrectionEnergy, double tailCorrectionPressure, Type type)
      : parameters(parameters),
        shift(shift),
        type(type),
        parameters2(0.0, 0.0, 0.0, 0.0),
        tailCorrectionEnergy(tailCorrectionEnergy),
        tailCorrectionPressure(tailCorrectionPressure)
  {
  }

  /**
   * \brief Constructs a Lennard-Jones VDWParameter structure.
   *
   * Initializes the VDWParameters with the given epsilon and sigma values for a Lennard-Jones potential.
   *
   * \param epsilon The strength parameter of the potential in units of Kelvin.
   * \param sigma The size parameter of the potential in units of Angstrom.
   *
   * The two values are not checked here: they are the numbers typed into the code of a built-in force field. What
   * a force-field file gives goes through the constructor from a list of values, which checks them, and what the
   * Python interface is given is checked there.
   */
  VDWParameters(double epsilon, double sigma)
      : parameters(double4(epsilon * Units::KelvinToEnergy, sigma, 0.0, 0.0)),
        shift(0.0),
        type(Type::LennardJones),
        parameters2(0.0, 0.0, 0.0, 0.0),
        tailCorrectionEnergy(0.0),
        tailCorrectionPressure(0.0)
  {
  }

  VDWParameters(double epsilon, double sigma, Type type)
      : parameters(double4(epsilon * Units::KelvinToEnergy, sigma, 0.0, 0.0)),
        shift(0.0),
        type(type),
        parameters2(0.0, 0.0, 0.0, 0.0),
        tailCorrectionEnergy(0.0),
        tailCorrectionPressure(0.0)
  {
  }

  /**
   * \brief Constructs a VDWParameters structure from a list of raw input parameters.
   *
   * The parameters follow the RASPA2 conventions per potential type (without the trailing shift
   * parameter, which is handled by the 'shift' member). Parameters carrying units of energy are
   * converted from Kelvin to internal energy units; lengths, inverse lengths, exponents, and
   * masses are taken as-is. PHAST takes beta [1/A], rho [A], and C6, C8, C10 in atomic units.
   * It stores the equivalent exponential amplitude and dispersion coefficients in internal units.
   *
   * \param type The type of van der Waals potential.
   * \param values The raw parameter values as given in the force field file.
   */
  VDWParameters(Type type, const std::vector<double> &values);

  /// Mix two PHAST sites using their original repulsion radii and converted dispersion coefficients.
  static VDWParameters mixPHAST(const VDWParameters &a, const VDWParameters &b);

  /**
   * \brief Returns interaction type from given string
   *
   * \param interactionType string to convert to interaction type
   */
  static Type stringToEnum(std::string interactionType);

  /**
   * \brief Returns a human-readable name for the given potential type.
   */
  static std::string nameOfType(Type type);

  /**
   * \brief Metadata for the stored parameters of a potential type.
   */
  struct ParameterMetadata
  {
    std::size_t count;             ///< The number of input parameters.
    std::array<bool, 6> isEnergy;  ///< Whether each parameter carries units of energy (Kelvin input).
  };

  /**
   * \brief Returns the parameter metadata (count and unit conversion mask) for a potential type.
   */
  static ParameterMetadata parameterMetadata(Type type);

  /**
   * \brief Multiplies every parameter with units of energy by 'factor' (solute tempering).
   *
   * All supported forms are homogeneous of degree one in their energy parameters, so the pair
   * energy is scaled by 'factor'. The derived constants, shift and tail corrections are not
   * updated here: call computeDerivedParameters(), computeShiftAtCutOff() and the force-field tail
   * correction afterwards.
   */
  void scaleEnergy(double factor)
  {
    const ParameterMetadata metadata = parameterMetadata(type);
    for (std::size_t i = 0; i < metadata.count; ++i)
    {
      if (!metadata.isEnergy[i]) continue;
      if (i < 4)
      {
        parameters[i] *= factor;
      }
      else
      {
        parameters2[i - 4] *= factor;
      }
    }
  }

  /**
   * \brief The unshifted potential energy at full coupling (lambda = 1).
   *
   * Evaluates the plain potential (no shift applied) at squared distance rr. Derived
   * constants (Feynmann-Hibbs pre-factor, shifted-force cutoff constants) must have been
   * computed via computeDerivedParameters() before calling this function.
   *
   * \param rr The squared distance.
   * \return The unshifted potential energy.
   */
  double potentialEnergyAtFullCoupling(double rr) const;

  /**
   * \brief Computes derived constants for the potential.
   *
   * Fills in the derived slots of 'parameters2': the Feynmann-Hibbs temperature pre-factor,
   * the shifted-force cutoff constants, and the soft-core reference diameter w^6 used in the
   * continuous-fractional lambda-scaling. The soft-core diameter is sigma for sigma-based
   * potentials, derived analytically for inverse-power potentials, and located numerically
   * (as the zero-crossing of the fully-coupled potential) for the remaining forms.
   *
   * \param cutOff The cutoff distance.
   * \param temperature The external temperature (used for the Feynmann-Hibbs potential).
   * \param switchingDistance The distance where the switching function of the switched Lennard-Jones forms
   *                          starts; 0 or negative selects the default of cutOff - 2 Angstrom (at least half the
   *                          cutoff). Must be below the cutoff.
   */
  void computeDerivedParameters(double cutOff, double temperature, double switchingDistance = 0.0);

  /// The radial derivative dU/dr of the unshifted potential at full coupling (switched Lennard-Jones forms only;
  /// used for the tail corrections in the switching region).
  double radialDerivativeAtFullCoupling(double r) const;

  /// The plain Lennard-Jones energy (without switching) at full coupling for the Lennard-Jones forms.
  double lennardJonesEnergy(double rr) const
  {
    double temp = rr / (parameters.y * parameters.y);
    double rri3 = 1.0 / (temp * temp * temp);
    return 4.0 * parameters.x * (rri3 * (rri3 - 1.0));
  }

  /**
   * \brief Computes the potential energy shift at the cutoff distance.
   *
   * Calculates the shift in potential energy at the specified cutoff distance to ensure continuity
   * of the potential. Requires computeDerivedParameters() to have been called first.
   *
   * \param cutOff The cutoff distance at which to compute the shift.
   */
  void computeShiftAtCutOff(double cutOff)
  {
    shift = 0.0;
    shift = potentialEnergyAtFullCoupling(cutOff * cutOff);
  }

  double strengthParameter() const
  {
    switch (type)
    {
      case Type::LennardJones:
      case Type::FeynmannHibbs:
      case Type::LennardJonesShiftedForce:
      case Type::LennardJonesSecondOrderTaylorShifted:
      case Type::LennardJonesSwitched:
      case Type::LennardJonesForceSwitched:
      case Type::CFFEpsilonSigma:
      case Type::MM3:
      case Type::WeeksChandlerAndersen:
        return parameters.x;
      // A / r^12 - B / r^6 is the Lennard-Jones pair of epsilon = B^2 / (4 A) and sigma = (A / B)^(1/6); it was
      // given no strength and no size, and a pair of this form was taken for no interaction at all.
      case Type::Potential12_6:
        return (parameters.x > 0.0 && parameters.y > 0.0) ? 0.25 * parameters.y * parameters.y / parameters.x : 0.0;
      default:
        return 0.0;
    }
  };

  /// Whether the pair is the Lennard-Jones 12-6 pair of 'strengthParameter' and 'sizeParameter' (up to how it is
  /// brought to zero at the cut-off), which is the form the energy grids of the structural analyses evaluate. The
  /// 9-6 and exp-6 forms have a size and a strength as well, the zero crossing and the well depth, which is what a
  /// geometric analysis reads; their energy at any other distance is not that of the 12-6 pair with those two.
  bool isLennardJonesTwelveSix() const { return isLennardJonesForm(type) || type == Type::Potential12_6; }

  double sizeParameter() const
  {
    switch (type)
    {
      case Type::LennardJones:
      case Type::FeynmannHibbs:
      case Type::LennardJonesShiftedForce:
      case Type::LennardJonesSecondOrderTaylorShifted:
      case Type::LennardJonesSwitched:
      case Type::LennardJonesForceSwitched:
      case Type::WeeksChandlerAndersen:
        return parameters.y;
      // The size is the distance at which the potential crosses zero, the sigma of a Lennard-Jones pair, which
      // the geometric and energy analyses take it for. The length of these two forms is the position of the
      // minimum: the 9-6 form 2 (r_m/r)^9 - 3 (r_m/r)^6 crosses zero at r_m (2/3)^(1/3), and the exp-6 form
      // 1.84e5 exp(-12 r/r_m) - 2.25 (r_m/r)^6 at 0.8770 r_m.
      case Type::Potential12_6:
        return (parameters.x > 0.0 && parameters.y > 0.0) ? std::pow(parameters.x / parameters.y, 1.0 / 6.0) : 0.0;
      case Type::CFFEpsilonSigma:
        return 0.8735804647362989 * parameters.y;
      case Type::MM3:
        return 0.8770525521397674 * parameters.y;
      default:
        return 0.0;
    }
  };

  bool operator==(const VDWParameters &other) const;
  friend Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const VDWParameters &p);
  friend Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, VDWParameters &p);
};

/**
 * \brief Computes the Tang-Toennies damping coefficients for the Pellenq-Nicholson and PHAST potentials.
 *
 * \param r The distance.
 * \param b The exponential decay parameter of the Born repulsion.
 * \param f6 The damping factor of the r^-6 term (output).
 * \param f8 The damping factor of the r^-8 term (output).
 * \param f10 The damping factor of the r^-10 term (output).
 */
export inline void computeTangToenniesDampingCoefficients(double r, double b, double &f6, double &f8, double &f10)
{
  double val = std::exp(-b * r);
  double br = b * r;

  // At short range f_n is of the order of (b r)^(n + 1) / (n + 1)!, and as one less a sum next to one it is the
  // rounding of that difference, of either sign, which the division by r^n that follows makes large. There it is
  // the rest of the series of the exponential, exp(-b r) sum_{k > n} (b r)^k / k!, whose terms are all positive.
  if (br < 6.0)
  {
    double term = val;  // exp(-b r) (b r)^k / k!
    double remainder6 = 0.0, remainder8 = 0.0, remainder10 = 0.0;
    for (std::size_t k = 1; k <= 200; ++k)
    {
      term *= br / static_cast<double>(k);
      if (k > 6) remainder6 += term;
      if (k > 8) remainder8 += term;
      if (k > 10) remainder10 += term;
      if (k > 10 && term <= std::numeric_limits<double>::epsilon() * remainder10) break;
    }
    f6 = remainder6;
    f8 = remainder8;
    f10 = remainder10;
    return;
  }

  double power = 1.0;
  double factorial = 1.0;
  double sum = val;
  for (std::size_t k = 1; k <= 6; ++k)
  {
    power *= br;
    factorial *= static_cast<double>(k);
    sum += power * val / factorial;
  }
  f6 = 1.0 - sum;

  for (std::size_t k = 7; k <= 8; ++k)
  {
    power *= br;
    factorial *= static_cast<double>(k);
    sum += power * val / factorial;
  }
  f8 = 1.0 - sum;

  for (std::size_t k = 9; k <= 10; ++k)
  {
    power *= br;
    factorial *= static_cast<double>(k);
    sum += power * val / factorial;
  }
  f10 = 1.0 - sum;
}
