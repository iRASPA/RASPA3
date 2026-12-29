module;

export module mc_moves_acceptance;

import std;

import finite_value;

export namespace MC_Moves
{
/// Optional observation of a nearest-neighbor GC lambda proposal. Direction zero means no proposal.
struct LambdaTrial
{
  std::size_t bin{};
  int direction{};
  double probability{};  ///< Physical Metropolis probability before the sampling bias.
};

/**
 * \brief exp(x) with the exponent held to the range of a double.
 *
 * The acceptance rules compare a uniform number with exp(ln P). Beyond |ln P| of about 709 the exponential is
 * infinite or zero; the code is built with -ffast-math, under which a comparison against an infinity is not
 * defined, and a product with a second factor (inf * 0) is not a number. The value is held finite: above 700 it
 * is exp(700), which is accepted whatever the uniform number, and below -700 it is zero, which is rejected.
 *
 * An exponent that is not a number is a move without an acceptance probability, and is rejected. A sum of finite terms
 * can also leave the range of a double (the bias of a smart move, the energy difference of a hybrid move): minus
 * infinity is rejected and plus infinity accepted. All three are read off the bits: with -ffast-math the comparison
 * and the minimum below may give either of their results for them.
 */
inline double boundedExp(double exponent)
{
  constexpr double limit = 700.0;
  if (!isFiniteValue(exponent))
  {
    const bool negative = std::bit_cast<std::int64_t>(exponent) < 0;
    return isNotANumber(exponent) || negative ? 0.0 : std::exp(limit);
  }
  if (!(exponent > -limit)) return 0.0;
  return std::exp(std::min(exponent, limit));
}

/**
 * \brief The logarithm of the prefactor of a swap move: beta f V / (N + 1) of an insertion from a reservoir of
 * fugacity f, N / (beta f V) of a deletion into it.
 *
 * A reservoir of no fugacity (no external pressure, or a mole fraction of zero: a desorption into vacuum, a component
 * loaded beforehand) gives no insertion and accepts every deletion. Its logarithm is held far beyond the range of the
 * exponential ('boundedExp'), where the logarithm of 0 and the division by 0 gave -inf, +inf or NaN, which the
 * fast-math flags of the build assume never occur (and NaN fails every comparison of the Metropolis test). The
 * difference of two logarithms: the quotient itself can leave the range of a double where both of its parts are in it.
 */
inline double logSwapPrefactor(double numerator, double denominator)
{
  constexpr double beyondRange = 1.0e300;
  if (!(numerator > 0.0)) return -beyondRange;
  if (!(denominator > 0.0)) return beyondRange;
  return std::log(numerator) - std::log(denominator);
}

/// Log of beta * molFraction * fugacityCoefficient * pressure * volume / N, with N the count on the occupied side.
/// Split every positive factor into its binary fraction and exponent so intermediate products cannot underflow to
/// subnormal/zero (flushed under -ffast-math) or overflow numerator / denominator.
inline double logInsertionPrefactor(double beta, double molFraction, double fugacityCoefficient, double pressure,
                                    double volume, std::size_t count)
{
  constexpr double beyondRange = 1.0e300;
  // An empty occupied side (a deletion from N = 0, after negation) is never accepted, whatever the reservoir.
  if (count == 0uz) return beyondRange;
  // A box without a finite positive volume or temperature, or a reservoir given by a value that is not a number,
  // is no state of the ensemble: refuse it instead of reading it as a reservoir of no fugacity (which would accept
  // every deletion).
  if (!isFiniteValue(beta) || !isFiniteValue(volume) || !(beta > 0.0) || !(volume > 0.0) ||
      !isFiniteValue(molFraction) || !isFiniteValue(fugacityCoefficient) || !isFiniteValue(pressure))
    throw std::invalid_argument("swap acceptance: non-finite or non-positive beta, volume, or reservoir state");
  // A reservoir of no fugacity (no pressure, a mole fraction or fugacity coefficient of zero): no insertion.
  if (!(molFraction > 0.0) || !(fugacityCoefficient > 0.0) || !(pressure > 0.0)) return -beyondRange;
  const double fugacity = molFraction * fugacityCoefficient * pressure;
  const double numerator = beta * fugacity * volume;
  if (isFiniteValue(numerator) && fugacity >= 1.0e-250 && fugacity <= 1.0e250 && numerator >= 1.0e-250 &&
      numerator <= 1.0e250)
  {
    return std::log(numerator) - std::log(static_cast<double>(count));
  }
  int expBeta = 0, expMol = 0, expPhi = 0, expP = 0, expV = 0;
  const double mantissa = std::frexp(beta, &expBeta) * std::frexp(molFraction, &expMol) *
                          std::frexp(fugacityCoefficient, &expPhi) * std::frexp(pressure, &expP) *
                          std::frexp(volume, &expV);
  const long long totalExponent = static_cast<long long>(expBeta) + expMol + expPhi + expP + expV;
  return std::log(mantissa / static_cast<double>(count)) + static_cast<double>(totalExponent) * std::numbers::ln2;
}

/// Log of beta * fugacity * volume / N, with N the count on the occupied side of the swap.
inline double logInsertionPrefactor(double beta, double fugacity, double volume, std::size_t count)
{
  return logInsertionPrefactor(beta, 1.0, 1.0, fugacity, volume, count);
}

/// The acceptance probability of a move with and without the bias of its sampling.
struct BiasedAcceptance
{
  double physical;  ///< exp(ln P): the unbiased probability, what the transition matrix records.
  double sampling;  ///< exp(ln P + bias): what the Metropolis test uses.
};

/**
 * \brief The physical and the biased acceptance probability from the logarithm of the first.
 *
 * The bias of a lambda histogram (or of a fugacity ladder) is there to compensate the physical term: the two
 * have opposite signs and can each be far beyond what a double holds as an exponential (|ln P| > 745) while
 * their sum is of order one. Formed as exp(ln P) * exp(bias) the product is 0 * exp(bias) = 0 (a move that
 * is never accepted) or inf * 0 (not a number, which fails the comparison too). The sum is exponentiated
 * instead, and both exponents are held to the range of a double.
 *
 * Held by 'boundedExp', so that what is below the range is zero and not exp(-700). The physical probability
 * goes into the collection matrix of a transition-matrix run, which takes a link for supported once anything
 * above zero has been recorded on both sides of it: a move that can not happen then counted as one that had,
 * and ln Pi took a step of 700 across the link where it is to be carried flat.
 */
inline BiasedAcceptance biasedAcceptance(double logPhysical, double biasTerm)
{
  return {boundedExp(logPhysical), boundedExp(logPhysical + biasTerm)};
}

/// The same for a probability preFactor * exp(logRest); a prefactor of zero is a move that can not be accepted.
inline BiasedAcceptance biasedAcceptance(double preFactor, double logRest, double biasTerm)
{
  if (!(preFactor > 0.0)) return {0.0, 0.0};
  return biasedAcceptance(std::log(preFactor) + logRest, biasTerm);
}

/**
 * \brief The Metropolis test of a probability under a macrostate bias factor: uniform < biasFactor * probability.
 *
 * A bias factor of zero is a refused move (a step out of the window, past the ceiling of an (N, lambda) chain, or
 * an integer swap on such a chain), whatever the probability. Formed as a product, a zero factor times an
 * overflowed probability is not a number, and with -ffast-math the comparison against it is not defined to fail:
 * the refused move could be taken. The factor is looked at first, an overflowed probability is an accepted
 * proposal (the factor is never below exp(-500)), and the product is only formed where it is finite.
 */
inline bool acceptedWithBias(double uniform, double biasFactor, double probability)
{
  if (!(biasFactor > 0.0)) return false;
  if (!(probability > 0.0 && probability < 1.0e300)) return probability >= 1.0e300;
  if (biasFactor >= 1.0 && probability >= 1.0) return true;
  return uniform < biasFactor * probability;
}
}  // namespace MC_Moves
