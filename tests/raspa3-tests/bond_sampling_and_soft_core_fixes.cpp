#include <gtest/gtest.h>

import std;

import double3;
import units;
import finite_value;
import randomnumbers;
import bond_potential;
import rejection_envelope;
import urey_bradley_potential;
import vdwparameters;
import forcefield;
import pseudo_atom;
import potential_pair_derivatives;
import potential_pair_vdw;
import potential_pair_coulomb;

namespace
{
// A exp(-b r) - C / r^6 of the oxygen-oxygen pair of BKS silica, in Kelvin and Angstrom: a barrier of 7.8e4 K at
// 1.50 Angstrom, behind which the energy falls without bound, and a well of 240 K at 3.96.
constexpr double silicaA = 1.611e7;
constexpr double silicaB = 2.76;
constexpr double silicaC = 2.031e6;

double buckinghamDerivative(double A, double b, double C, double r)
{
  return -A * b * std::exp(-b * r) + 6.0 * C / std::pow(r, 7);
}
}  // namespace

// The interval a Buckingham term is sampled over was 0.8 to 3.8 Angstrom whatever its parameters. It is the
// interval from the barrier, the smaller of the two distances where the derivative is zero, to an Angstrom and a
// half past the well, the larger one.
TEST(BOND_SAMPLING_AND_SOFT_CORE_FIXES, a_buckingham_term_is_sampled_from_its_barrier_to_past_its_well)
{
  const auto [lower, upper] = buckinghamSamplingInterval(silicaA, silicaB, silicaC);
  EXPECT_NEAR(lower, 1.50, 0.01);
  EXPECT_NEAR(upper, 3.958 + 1.5, 0.005);
  // both ends of the well are where the derivative is zero: the barrier a maximum, the well a minimum
  const double barrierForce = silicaA * silicaB * std::exp(-silicaB * lower);
  EXPECT_NEAR(buckinghamDerivative(silicaA, silicaB, silicaC, lower) / barrierForce, 0.0, 1.0e-9);
  EXPECT_LT(buckinghamDerivative(silicaA, silicaB, silicaC, lower + 0.01), 0.0);
  EXPECT_GT(buckinghamDerivative(silicaA, silicaB, silicaC, lower - 0.01), 0.0);
  const double well = upper - 1.5;
  const double wellForce = silicaA * silicaB * std::exp(-silicaB * well);
  EXPECT_NEAR(buckinghamDerivative(silicaA, silicaB, silicaC, well) / wellForce, 0.0, 1.0e-9);
  EXPECT_GT(buckinghamDerivative(silicaA, silicaB, silicaC, well + 0.01), 0.0);
  // (the units of the energy do not enter: the potential keeps its parameters in other units than Kelvin)
  const auto [scaledLower, scaledUpper] =
      buckinghamSamplingInterval(silicaA * Units::KelvinToEnergy, silicaB, silicaC * Units::KelvinToEnergy);
  EXPECT_NEAR(scaledLower, lower, 1.0e-9);
  EXPECT_NEAR(scaledUpper, upper, 1.0e-9);

  // a well nearer than the old end of the interval keeps that end: A exp(-b r) - C / r^6 with its well at 2
  {
    const double A = 1.0e6;
    const double b = 5.0;
    const double C = A * b * std::exp(-2.0 * b) * std::pow(2.0, 7) / 6.0;
    const auto [nearLower, nearUpper] = buckinghamSamplingInterval(A, b, C);
    EXPECT_GT(nearLower, 0.0);
    EXPECT_LT(nearLower, 7.0 / b);
    EXPECT_NEAR(buckinghamDerivative(A, b, C, nearLower) / (A * b * std::exp(-b * nearLower)), 0.0, 1.0e-9);
    EXPECT_DOUBLE_EQ(nearUpper, 3.8);
  }
}

// Without a barrier there is no well either, and the interval stays the fixed one: no attraction, an attraction
// that wins at every distance, parameters that are not positive. The lengths drawn are within it.
TEST(BOND_SAMPLING_AND_SOFT_CORE_FIXES, a_buckingham_term_without_a_barrier_keeps_the_fixed_interval)
{
  const std::pair<double, double> fixedInterval{0.8, 3.8};
  EXPECT_EQ(buckinghamSamplingInterval(1.0e5, 3.6, 0.0), fixedInterval);
  EXPECT_EQ(buckinghamSamplingInterval(0.0, 3.6, 1.0e4), fixedInterval);
  EXPECT_EQ(buckinghamSamplingInterval(1.0e5, 0.0, 1.0e4), fixedInterval);
  EXPECT_EQ(buckinghamSamplingInterval(1.0e5, 3.6, -1.0e4), fixedInterval);
  // A b (7 / b)^7 exp(-7) <= 6 C: the derivative is positive everywhere
  const double strongest = 1.0e5 * 3.6 * std::pow(7.0 / 3.6, 7) * std::exp(-7.0) / 6.0;
  EXPECT_EQ(buckinghamSamplingInterval(1.0e5, 3.6, 1.01 * strongest), fixedInterval);
  EXPECT_NE(buckinghamSamplingInterval(1.0e5, 3.6, 0.99 * strongest), fixedInterval);

  const double beta = 1.0 / (Units::KB * 300.0);
  for (const double C : {0.0, 1.01 * strongest})
  {
    const BondPotential bond({0, 1}, BondType::Buckingham, {1.0e5, 3.6, C});
    RandomNumber random(11);
    for (std::size_t i = 0; i < 2000; ++i)
    {
      const double r = bond.generateBondLength(random, beta);
      ASSERT_GE(r, 0.8) << "C " << C;
      ASSERT_LE(r, 3.8) << "C " << C;
    }
    EXPECT_TRUE(isFiniteValue(bond.logBoltzmannVolumeNormalization(beta))) << "C " << C;
  }
}

// The lengths of a Buckingham bond with the parameters of an oxide were all drawn at the lower end of the fixed
// interval, 0.8 Angstrom, behind the barrier at 1.5, where the energy is -6e6 K; the envelope of the rejection was
// exceeded there by a factor of e^240, and the normalization was that of the collapse. They are drawn between the
// barrier and past the well, with the density r^2 exp(-beta u), and the normalization is the integral of that
// density over the same interval.
TEST(BOND_SAMPLING_AND_SOFT_CORE_FIXES, a_buckingham_bond_is_not_sampled_behind_its_barrier)
{
  const double beta = 1.0 / (Units::KB * 300.0);
  const BondPotential bond({0, 1}, BondType::Buckingham, {silicaA, silicaB, silicaC});
  const auto [lower, upper] = buckinghamSamplingInterval(silicaA, silicaB, silicaC);

  constexpr std::size_t numberOfPoints = 400000;
  const double step = (upper - lower) / static_cast<double>(numberOfPoints);
  double weight = 0.0;
  double weightedLength = 0.0;
  for (std::size_t i = 0; i < numberOfPoints; ++i)
  {
    const double r = lower + (static_cast<double>(i) + 0.5) * step;
    const double density = r * r * std::exp(-beta * bond.calculateEnergy(double3(0.0, 0.0, 0.0), double3(r, 0.0, 0.0)));
    weight += density;
    weightedLength += r * density;
  }
  const double expectedMean = weightedLength / weight;
  ASSERT_GT(expectedMean, 3.0);

  RandomNumber random(17);
  constexpr std::size_t numberOfSamples = 100000;
  double sampledMean = 0.0;
  double shortest = upper;
  double longest = lower;
  for (std::size_t i = 0; i < numberOfSamples; ++i)
  {
    const double r = bond.generateBondLength(random, beta);
    ASSERT_GE(r, lower);
    ASSERT_LE(r, upper);
    shortest = std::min(shortest, r);
    longest = std::max(longest, r);
    sampledMean += r;
  }
  sampledMean /= static_cast<double>(numberOfSamples);
  EXPECT_NEAR(sampledMean, expectedMean, 0.02);
  // (the barrier is 260 kT high: nothing is drawn next to it, and the well beyond the old end at 3.8 is reached)
  EXPECT_GT(shortest, lower + 0.3);
  EXPECT_GT(longest, 5.0);

  EXPECT_NEAR(bond.logBoltzmannVolumeNormalization(beta), std::log(weight * step), 1.0e-4);
}

// The same for the Urey-Bradley distance, whose well for these parameters is beyond the 3.8 Angstrom the fixed
// interval ended at.
TEST(BOND_SAMPLING_AND_SOFT_CORE_FIXES, a_buckingham_urey_bradley_distance_reaches_its_well)
{
  const double beta = 1.0 / (Units::KB * 300.0);
  const UreyBradleyPotential potential({0, 1}, UreyBradleyType::Buckingham, {silicaA, silicaB, silicaC});
  const auto [lower, upper] = buckinghamSamplingInterval(silicaA, silicaB, silicaC);

  constexpr std::size_t numberOfPoints = 400000;
  double weight = 0.0;
  double weightedLength = 0.0;
  for (std::size_t i = 0; i < numberOfPoints; ++i)
  {
    const double r = lower + (upper - lower) * (static_cast<double>(i) + 0.5) / static_cast<double>(numberOfPoints);
    const double density =
        r * r * std::exp(-beta * potential.calculateEnergy(double3(0.0, 0.0, 0.0), double3(r, 0.0, 0.0)));
    weight += density;
    weightedLength += r * density;
  }

  RandomNumber random(23);
  constexpr std::size_t numberOfSamples = 100000;
  double sampledMean = 0.0;
  std::size_t beyondTheOldEnd = 0;
  for (std::size_t i = 0; i < numberOfSamples; ++i)
  {
    const double r = potential.generateUreyBradleyLength(random, beta);
    ASSERT_GE(r, lower);
    ASSERT_LE(r, upper);
    if (r > 3.8) ++beyondTheOldEnd;
    sampledMean += r;
  }
  sampledMean /= static_cast<double>(numberOfSamples);
  EXPECT_NEAR(sampledMean, weightedLength / weight, 0.02);
  EXPECT_GT(beyondTheOldEnd, numberOfSamples / 4);
}

// The shifted-force and the Taylor-shifted Lennard-Jones forms of a scaled pair are zero from where the softened
// distance reaches the cut-off, which is inside the cut-off of the pair itself. The terms that bring the energy
// and the force to zero at the cut-off went on beyond it, in the softened distance, so that a fractional molecule
// had an energy and a force that jumped where its pair left the pair loop.
TEST(BOND_SAMPLING_AND_SOFT_CORE_FIXES, a_scaled_shifted_force_pair_is_zero_from_where_its_softened_distance_is_cut)
{
  const double cutOff = 12.0;
  const double sigma = 3.4;
  for (const VDWParameters::Type type :
       {VDWParameters::Type::LennardJonesShiftedForce, VDWParameters::Type::LennardJonesSecondOrderTaylorShifted})
  {
    VDWParameters pair(type, {120.0, sigma});
    pair.computeDerivedParameters(cutOff, 300.0);
    for (const double scaling : {0.2, 0.5, 0.9})
    {
      // the distance at which the softened distance is the cut-off: rs^6 = r^6 + (1 - lambda)^2 w6 / 2
      const double softCore = 0.5 * (1.0 - scaling) * (1.0 - scaling) * pair.parameters2.w;
      ASSERT_GT(softCore, 0.0);
      const double reached = std::pow(std::pow(cutOff, 6) - softCore, 1.0 / 6.0);
      ASSERT_LT(reached, cutOff);
      ASSERT_GT(cutOff - reached, 1.0e-6);

      // between that distance and the cut-off: nothing, in every order
      for (const double fraction : {0.01, 0.5, 0.99})
      {
        const double r = reached + fraction * (cutOff - reached);
        const Potentials::PairDerivatives<0> energy = Potentials::potentialVDW<0>(pair, scaling, 1.0, r * r);
        const Potentials::PairDerivatives<1> gradient = Potentials::potentialVDW<1>(pair, scaling, 1.0, r * r);
        const Potentials::PairDerivatives<2> hessian = Potentials::potentialVDW<2>(pair, scaling, 1.0, r * r);
        EXPECT_EQ(energy.energy, 0.0) << "scaling " << scaling << ", r " << r;
        EXPECT_EQ(energy.dUdlambda, 0.0);
        EXPECT_EQ(gradient.energy, 0.0);
        EXPECT_EQ(gradient.dUdlambda, 0.0);
        EXPECT_EQ(gradient.firstDerivativeFactor, 0.0);
        EXPECT_EQ(hessian.energy, 0.0);
        EXPECT_EQ(hessian.firstDerivativeFactor, 0.0);
        EXPECT_EQ(hessian.secondDerivativeFactor, 0.0);
      }

      // just inside it the energy and the force are those that go to zero there: nothing jumps
      const double inside = reached - 1.0e-4;
      const Potentials::PairDerivatives<0> energy = Potentials::potentialVDW<0>(pair, scaling, 1.0, inside * inside);
      const Potentials::PairDerivatives<1> gradient = Potentials::potentialVDW<1>(pair, scaling, 1.0, inside * inside);
      EXPECT_NEAR(energy.energy, 0.0, 1.0e-8);
      EXPECT_NEAR(gradient.energy, energy.energy, 1.0e-12);
      EXPECT_NEAR(gradient.firstDerivativeFactor * inside, 0.0, 1.0e-4);

      // and well inside it the pair is there, with one energy in every order
      const double near = 4.0;
      const Potentials::PairDerivatives<0> nearEnergy = Potentials::potentialVDW<0>(pair, scaling, 1.0, near * near);
      const Potentials::PairDerivatives<2> nearHessian = Potentials::potentialVDW<2>(pair, scaling, 1.0, near * near);
      EXPECT_LT(nearEnergy.energy, 0.0);
      EXPECT_NEAR(nearHessian.energy, nearEnergy.energy, 1.0e-10 * std::abs(nearEnergy.energy));
    }
  }
}

// The energy of a Mie pair at full coupling for a caller with a distance of its own (the 1-4 pairs, the guide
// table of the CBMC look-ahead) took the distance as it came: two beads on one point, held 1e-10 Angstrom apart,
// have r^-n beyond the range of a double from n = 31 on, and their energy was an infinity. The distance is held
// where the pair loops hold it, and the energy is theirs.
TEST(BOND_SAMPLING_AND_SOFT_CORE_FIXES, the_mie_energy_of_two_beads_on_one_point_is_a_number)
{
  for (const double repulsive : {12.0, 31.0, 36.0, 48.0})
  {
    VDWParameters pair(VDWParameters::Type::Mie, {6.0e7, repulsive, 2.5e4, 6.0});
    pair.computeDerivedParameters(12.0, 300.0);
    for (const double rr : {1.0e-20, 1.0e-16, 1.0e-12})
    {
      const double energy = pair.potentialEnergyAtFullCoupling(rr);
      EXPECT_TRUE(isFiniteValue(energy)) << "n " << repulsive << ", rr " << rr;
      EXPECT_GT(energy, 1.0e50) << "n " << repulsive << ", rr " << rr;
      const Potentials::PairDerivatives<0> loop = Potentials::potentialVDW<0>(pair, 1.0, 1.0, rr);
      EXPECT_NEAR((loop.energy + pair.shift) / energy, 1.0, 1.0e-10) << "n " << repulsive << ", rr " << rr;
    }
    // at an ordinary distance the energy is what it was
    const double r = 4.0;
    const double expected = Units::KelvinToEnergy * (6.0e7 / std::pow(r, repulsive) - 2.5e4 / std::pow(r, 6.0));
    EXPECT_NEAR(pair.potentialEnergyAtFullCoupling(r * r), expected, 1.0e-10 * std::abs(expected));
  }
}

// The derivative factors of the forms that go through the general path are the radial derivatives over the
// distance and its square. The derivatives are those at a distance held off zero; the distance they were divided
// by was not, so that two atoms apart by the rounding of their coordinates had factors beyond the range of a
// double, and an infinity times a component of the separation that is zero is not a number.
TEST(BOND_SAMPLING_AND_SOFT_CORE_FIXES, the_derivative_factors_of_two_atoms_a_rounding_apart_are_numbers)
{
  VDWParameters mie(VDWParameters::Type::Mie, {6.0e7, 36.0, 2.5e4, 6.0});
  mie.computeDerivedParameters(12.0, 300.0);
  VDWParameters power(VDWParameters::Type::Potential12_6, {6.0e7, 2.5e4});
  power.computeDerivedParameters(12.0, 300.0);
  for (const VDWParameters& pair : {mie, power})
  {
    for (const double rr : {1.0e-24, 1.0e-30, 1.0e-40, 1.0e-200, 1.0e-300})
    {
      const Potentials::PairDerivatives<1> gradient = Potentials::potentialVDW<1>(pair, 1.0, 1.0, rr);
      const Potentials::PairDerivatives<2> hessian = Potentials::potentialVDW<2>(pair, 1.0, 1.0, rr);
      EXPECT_TRUE(isFiniteValue(gradient.firstDerivativeFactor)) << "rr " << rr;
      EXPECT_TRUE(isFiniteValue(hessian.firstDerivativeFactor)) << "rr " << rr;
      EXPECT_TRUE(isFiniteValue(hessian.secondDerivativeFactor)) << "rr " << rr;
      // (the factors at the distance the derivatives are taken at)
      const Potentials::PairDerivatives<2> held = Potentials::potentialVDW<2>(pair, 1.0, 1.0, 1.0e-20);
      EXPECT_DOUBLE_EQ(hessian.firstDerivativeFactor, held.firstDerivativeFactor) << "rr " << rr;
      EXPECT_DOUBLE_EQ(hessian.secondDerivativeFactor, held.secondDerivativeFactor) << "rr " << rr;
    }
    // exactly on one point the gradient has no direction
    const Potentials::PairDerivatives<2> coincident = Potentials::potentialVDW<2>(pair, 1.0, 1.0, 0.0);
    EXPECT_EQ(coincident.firstDerivativeFactor, 0.0);
    EXPECT_EQ(coincident.secondDerivativeFactor, 0.0);
    // an ordinary distance: the radial derivative over the distance, by a difference of the energy
    const double r = 3.7;
    const double h = 1.0e-5;
    const double numerical = (Potentials::potentialVDW<0>(pair, 1.0, 1.0, (r + h) * (r + h)).energy -
                              Potentials::potentialVDW<0>(pair, 1.0, 1.0, (r - h) * (r - h)).energy) /
                             (2.0 * h);
    const Potentials::PairDerivatives<1> gradient = Potentials::potentialVDW<1>(pair, 1.0, 1.0, r * r);
    EXPECT_NEAR(gradient.firstDerivativeFactor * r, numerical, 1.0e-6 * std::abs(numerical));
  }
}

// The same for the Ewald real-space term of a pair of charges: the factors per r of the gradient and of the
// second and third derivatives are taken at a separation no smaller than the one the potential is held at.
TEST(BOND_SAMPLING_AND_SOFT_CORE_FIXES, the_coulomb_factors_of_two_charges_a_rounding_apart_are_numbers)
{
  ForceField forceField({PseudoAtom("A", false, 12.0, 0.5, 0.0, 6, false), PseudoAtom("B", false, 12.0, -0.5, 0.0, 6, false)},
                        {VDWParameters(120.0, 3.4), VDWParameters(120.0, 3.4)}, ForceField::MixingRule::Lorentz_Berthelot,
                        12.0, 12.0, 12.0, true, false, true);
  ASSERT_EQ(forceField.chargeMethod, ForceField::ChargeMethod::Ewald);
  for (const double scaling : {1.0, 0.4})
  {
    for (const double r : {1.0e-12, 1.0e-40, 1.0e-80, 1.0e-150})
    {
      const Potentials::PairDerivatives<3> pair = Potentials::potentialCoulomb<3>(forceField, scaling, 1.0, r, 0.5, -0.5);
      EXPECT_TRUE(isFiniteValue(pair.energy)) << "scaling " << scaling << ", r " << r;
      EXPECT_TRUE(isFiniteValue(pair.firstDerivativeFactor)) << "scaling " << scaling << ", r " << r;
      EXPECT_TRUE(isFiniteValue(pair.secondDerivativeFactor)) << "scaling " << scaling << ", r " << r;
      EXPECT_TRUE(isFiniteValue(pair.thirdDerivativeFactor)) << "scaling " << scaling << ", r " << r;
    }
    const Potentials::PairDerivatives<3> coincident = Potentials::potentialCoulomb<3>(forceField, scaling, 1.0, 0.0, 0.5, -0.5);
    EXPECT_EQ(coincident.firstDerivativeFactor, 0.0);
    EXPECT_EQ(coincident.secondDerivativeFactor, 0.0);
    EXPECT_EQ(coincident.thirdDerivativeFactor, 0.0);
    // an ordinary distance: the radial derivative over the distance, by a difference of the energy
    const double r = 3.1;
    const double h = 1.0e-5;
    const double numerical = (Potentials::potentialCoulomb<2>(forceField, scaling, 1.0, r + h, 0.5, -0.5).energy -
                              Potentials::potentialCoulomb<2>(forceField, scaling, 1.0, r - h, 0.5, -0.5).energy) /
                             (2.0 * h);
    const Potentials::PairDerivatives<2> gradient = Potentials::potentialCoulomb<2>(forceField, scaling, 1.0, r, 0.5, -0.5);
    EXPECT_NEAR(gradient.firstDerivativeFactor * r, numerical, 1.0e-6 * std::abs(numerical));
  }
}

// The envelope of the rejection sampler is the largest density on a grid of midpoints, with a tenth of headroom.
// A density that rises all the way to the upper end of the interval has its maximum there, half a grid step past
// the last midpoint: for a steep one that is more than the headroom, every proposal in the top of the interval was
// accepted, and the distances there were drawn uniformly. With u = -K r and K = 4096 on [1, 2] the density is
// r^2 exp(K r), and the mean distance to the upper end is 1 / (K + 1) (it was 3.96e-4, for 2.44e-4).
TEST(BOND_SAMPLING_AND_SOFT_CORE_FIXES, the_envelope_of_a_density_that_rises_to_the_upper_end_holds_there)
{
  const double K = 4096.0;
  const std::array<double, 1> parameters{K};
  const Potentials::PotentialTag tag(97, 1, parameters);
  RandomNumber random(31);
  const std::size_t numberOfSamples = 2000;
  double sum = 0.0;
  for (std::size_t i = 0; i < numberOfSamples; ++i)
  {
    const double r = sampleBondLengthRejection(tag, random, 1.0, 2.0, 1.0, [K](double distance) { return -K * distance; });
    ASSERT_TRUE(r >= 1.0 && r <= 2.0);
    sum += 2.0 - r;
  }
  const double mean = sum / static_cast<double>(numberOfSamples);
  const double expected = 1.0 / (K + 1.0);
  EXPECT_NEAR(mean, expected, 5.0 * expected / std::sqrt(static_cast<double>(numberOfSamples)));
}
