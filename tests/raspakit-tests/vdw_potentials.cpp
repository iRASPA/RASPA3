#include <gtest/gtest.h>

import std;

import double4;
import finite_value;
import units;
import pseudo_atom;
import vdwparameters;
import forcefield;
import potential_pair_derivatives;
import potential_pair_vdw;
import potential_correction_vdw;
import potential_correction_pressure;

// Tests for the van der Waals potentials ported from RASPA2:
// - value parity with the RASPA2 functional forms at full coupling (lambda = 1)
// - the shifted potential is zero at the cutoff distance
// - finiteness at r -> 0 for fractional lambda (soft-core scaling)
// - the analytic dU/dlambda matches a finite-difference derivative

namespace
{

struct PotentialTestCase
{
  VDWParameters::Type type;
  std::vector<double> values;  // raw force-field input (energies in Kelvin)
  std::vector<double> distances;
};

std::vector<PotentialTestCase> testCases()
{
  return {
      {VDWParameters::Type::LennardJones, {119.8, 3.405}, {3.0, 3.405, 3.8, 5.0}},
      {VDWParameters::Type::BuckingHam, {3.0e5, 3.5, 1.2e4}, {2.0, 2.45, 3.0, 5.0}},
      {VDWParameters::Type::Morse, {500.0, 1.5, 2.0}, {1.0, 2.0, 3.0, 5.0}},
      {VDWParameters::Type::FeynmannHibbs, {36.7, 2.958, 1.0}, {2.6, 2.958, 3.4, 5.0}},
      {VDWParameters::Type::MM3, {120.0, 3.5}, {1.0, 3.2, 3.9, 5.0}},
      {VDWParameters::Type::BornHugginsMeyer, {6.0e4, 3.15, 2.34, 1.0e6, 2.0e6}, {3.0, 4.0, 4.5, 6.0}},
      {VDWParameters::Type::LennardJonesShiftedForce, {119.8, 3.405}, {3.0, 3.405, 3.8, 5.0}},
      {VDWParameters::Type::LennardJonesSecondOrderTaylorShifted, {119.8, 3.405}, {3.0, 3.405, 3.8, 5.0}},
      // switched on [10, 12] (the default switching distance of 2 below the cutoff)
      {VDWParameters::Type::LennardJonesSwitched, {119.8, 3.405}, {3.0, 3.405, 5.0, 10.7, 11.5}},
      {VDWParameters::Type::LennardJonesForceSwitched, {119.8, 3.405}, {3.0, 3.405, 5.0, 10.7, 11.5}},
      {VDWParameters::Type::Potential12_6, {6.0e7, 2.5e4}, {3.2, 3.66, 4.0, 5.0}},
      {VDWParameters::Type::Potential12_6_2_0, {6.0e7, -2.5e4, -100.0, 0.0}, {3.2, 3.66, 4.0, 5.0}},
      {VDWParameters::Type::CFF9_6, {1.0e6, 2.0e4}, {3.2, 3.68, 4.0, 5.0}},
      {VDWParameters::Type::CFFEpsilonSigma, {120.0, 3.4}, {3.0, 3.4, 3.8, 5.0}},
      {VDWParameters::Type::MatsuokaClementiYoshimine, {2.0e5, 3.0, -1.0e3, 1.2}, {1.0, 2.0, 3.0, 5.0}},
      {VDWParameters::Type::Generic, {3.0e5, 3.2, 1.0e3, 1.0e4, 5.0e4, 1.0e5}, {2.0, 2.2, 3.0, 5.0}},
      {VDWParameters::Type::PellenqNicholson, {1.0e5, 3.28, 1.0e4, 5.0e4, 2.0e5}, {1.0, 1.2, 2.0, 5.0}},
      {VDWParameters::Type::HydratedIonWater, {1.0e7, 3.5, 1.0e3, 1.0e4, 1.0e6}, {3.0, 4.3, 5.0, 6.0}},
      {VDWParameters::Type::Mie, {6.0e7, 12.0, 2.5e4, 6.0}, {3.2, 3.66, 4.0, 5.0}},
      {VDWParameters::Type::WeeksChandlerAndersen, {119.8, 3.405}, {3.0, 3.405, 3.7, 3.8}},
      {VDWParameters::Type::RepulsiveHarmonic, {500.0, 2.5}, {1.0, 2.0, 3.0, 5.0}},
  };
}

ForceField makeForceField(const PotentialTestCase &testCase, bool shifted)
{
  PseudoAtom pseudoAtom("A", false, 12.0, 0.0, 0.0, 6, false);
  VDWParameters vdw(testCase.type, testCase.values);
  return ForceField({pseudoAtom}, {vdw}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, shifted, false,
                    false);
}

// Independent implementation of the Tang-Toennies damping factor 1 - exp(-b r) sum_{k=0}^{n} (b r)^k / k!
double dampingFactor(std::size_t n, double b, double r)
{
  double sum = 0.0;
  double factorial = 1.0;
  for (std::size_t k = 0; k <= n; ++k)
  {
    if (k > 0) factorial *= static_cast<double>(k);
    sum += std::pow(b * r, static_cast<double>(k)) / factorial;
  }
  return 1.0 - std::exp(-b * r) * sum;
}

// Reference energies in Kelvin, written directly from the RASPA2 functional forms in potentials.c.
double referenceEnergyInKelvin(const PotentialTestCase &testCase, double r)
{
  const std::vector<double> &p = testCase.values;
  switch (testCase.type)
  {
    case VDWParameters::Type::LennardJones:
    {
      double u6 = std::pow(p[1] / r, 6);
      return 4.0 * p[0] * (u6 * u6 - u6);
    }
    case VDWParameters::Type::BuckingHam:
      return p[0] * std::exp(-p[1] * r) - p[2] / std::pow(r, 6);
    case VDWParameters::Type::Morse:
    {
      double expTerm = std::exp(-p[1] * (r - p[2]));
      return p[0] * ((1.0 - expTerm) * (1.0 - expTerm) - 1.0);
    }
    case VDWParameters::Type::FeynmannHibbs:
    {
      double u6 = std::pow(p[1] / r, 6);
      double fh = Units::FeymannHibbsConversionFactor / (p[2] * 300.0);
      return 4.0 * p[0] * (u6 * u6 - u6) + fh * 4.0 * p[0] * (132.0 * u6 * u6 - 30.0 * u6) / (r * r);
    }
    case VDWParameters::Type::MM3:
    {
      double P = p[1] / r;
      if (P > 3.02) return p[0] * 192.270 * P * P;
      return p[0] * (1.84e5 * std::exp(-12.0 / P) - 2.25 * std::pow(P, 6));
    }
    case VDWParameters::Type::BornHugginsMeyer:
      return p[0] * std::exp(p[1] * (p[2] - r)) - p[3] / std::pow(r, 6) - p[4] / std::pow(r, 8);
    case VDWParameters::Type::LennardJonesShiftedForce:
    {
      double rc = 12.0;
      double u6 = std::pow(p[1] / r, 6);
      double c6 = std::pow(p[1] / rc, 6);
      return 4.0 * p[0] * (u6 * u6 - u6 - (c6 * c6 - c6) + (12.0 * c6 * c6 - 6.0 * c6) * (r - rc) / rc);
    }
    case VDWParameters::Type::LennardJonesSecondOrderTaylorShifted:
    {
      double rc = 12.0;
      double u6 = std::pow(p[1] / r, 6);
      double c6 = std::pow(p[1] / rc, 6);
      double displacement = (r - rc) / rc;
      double linearCoefficient = 12.0 * c6 * c6 - 6.0 * c6;
      double quadraticCoefficient = 156.0 * c6 * c6 - 42.0 * c6;
      return 4.0 * p[0] *
             (u6 * u6 - u6 - (c6 * c6 - c6) + linearCoefficient * displacement -
              0.5 * quadraticCoefficient * displacement * displacement);
    }
    case VDWParameters::Type::LennardJonesSwitched:
    {
      // OpenMM / GROMACS potential switch: U(r) S(r), S = 1 - 10 x^3 + 15 x^4 - 6 x^5, x = (r - rs) / (rc - rs)
      double rc = 12.0, rs = 10.0;
      double u6 = std::pow(p[1] / r, 6);
      double energy = 4.0 * p[0] * (u6 * u6 - u6);
      if (r <= rs) return energy;
      if (r >= rc) return 0.0;
      double x = (r - rs) / (rc - rs);
      return energy * (1.0 - 10.0 * std::pow(x, 3) + 15.0 * std::pow(x, 4) - 6.0 * std::pow(x, 5));
    }
    case VDWParameters::Type::LennardJonesForceSwitched:
    {
      // CHARMM force switch (Steinbach and Brooks 1994), C12 = 4 eps sigma^12, C6 = 4 eps sigma^6
      double rc = 12.0, rs = 10.0;
      double c6 = 4.0 * p[0] * std::pow(p[1], 6);
      double c12 = c6 * std::pow(p[1], 6);
      if (r >= rc) return 0.0;
      if (r <= rs)
      {
        return c12 * (std::pow(r, -12) - 1.0 / (std::pow(rc, 6) * std::pow(rs, 6))) -
               c6 * (std::pow(r, -6) - 1.0 / (std::pow(rc, 3) * std::pow(rs, 3)));
      }
      double d6 = std::pow(r, -6) - std::pow(rc, -6);
      double d3 = std::pow(r, -3) - std::pow(rc, -3);
      return c12 * std::pow(rc, 6) / (std::pow(rc, 6) - std::pow(rs, 6)) * d6 * d6 -
             c6 * std::pow(rc, 3) / (std::pow(rc, 3) - std::pow(rs, 3)) * d3 * d3;
    }
    case VDWParameters::Type::Potential12_6:
      return p[0] / std::pow(r, 12) - p[1] / std::pow(r, 6);
    case VDWParameters::Type::Potential12_6_2_0:
      return p[0] / std::pow(r, 12) + p[1] / std::pow(r, 6) + p[2] / (r * r) + p[3];
    case VDWParameters::Type::CFF9_6:
      return p[0] / std::pow(r, 9) - p[1] / std::pow(r, 6);
    case VDWParameters::Type::CFFEpsilonSigma:
      return p[0] * (2.0 * std::pow(p[1] / r, 9) - 3.0 * std::pow(p[1] / r, 6));
    case VDWParameters::Type::MatsuokaClementiYoshimine:
      return p[0] * std::exp(-p[1] * r) + p[2] * std::exp(-p[3] * r);
    case VDWParameters::Type::Generic:
      return p[0] * std::exp(-p[1] * r) - p[2] / std::pow(r, 4) - p[3] / std::pow(r, 6) - p[4] / std::pow(r, 8) -
             p[5] / std::pow(r, 10);
    case VDWParameters::Type::PellenqNicholson:
      return p[0] * std::exp(-p[1] * r) - dampingFactor(6, p[1], r) * p[2] / std::pow(r, 6) -
             dampingFactor(8, p[1], r) * p[3] / std::pow(r, 8) - dampingFactor(10, p[1], r) * p[4] / std::pow(r, 10);
    case VDWParameters::Type::HydratedIonWater:
      return p[0] * std::exp(-p[1] * r) - p[2] / std::pow(r, 4) - p[3] / std::pow(r, 6) - p[4] / std::pow(r, 12);
    case VDWParameters::Type::Mie:
      return p[0] / std::pow(r, p[1]) - p[2] / std::pow(r, p[3]);
    case VDWParameters::Type::WeeksChandlerAndersen:
    {
      if (r > std::pow(2.0, 1.0 / 6.0) * p[1]) return 0.0;
      double u6 = std::pow(p[1] / r, 6);
      return 4.0 * p[0] * (u6 * u6 - u6) + p[0];
    }
    case VDWParameters::Type::RepulsiveHarmonic:
    {
      if (r >= p[1]) return 0.0;
      double displacement = 1.0 - r / p[1];
      return 0.5 * p[0] * displacement * displacement;
    }
    default:
      return 0.0;
  }
}

}  // namespace

TEST(vdw_potentials, RASPA2_reference_values_at_full_coupling)
{
  for (const PotentialTestCase &testCase : testCases())
  {
    ForceField forceField = makeForceField(testCase, false);
    for (double r : testCase.distances)
    {
      Potentials::PairDerivatives<0> value =
          Potentials::potentialVDW<0>(forceField, 1.0, 1.0, r * r, 0, 0);
      double energyInKelvin = value.energy * Units::EnergyToKelvin;
      double reference = referenceEnergyInKelvin(testCase, r);
      double tolerance = std::max(1e-8, 1e-8 * std::abs(reference));
      EXPECT_NEAR(energyInKelvin, reference, tolerance)
          << VDWParameters::nameOfType(testCase.type) << " at r = " << r;
    }
  }
}

TEST(vdw_potentials, shifted_potential_is_zero_at_cutoff)
{
  for (const PotentialTestCase &testCase : testCases())
  {
    ForceField forceField = makeForceField(testCase, true);
    double rc = 12.0;
    Potentials::PairDerivatives<0> value =
        Potentials::potentialVDW<0>(forceField, 1.0, 1.0, rc * rc, 0, 0);
    EXPECT_NEAR(value.energy * Units::EnergyToKelvin, 0.0, 1e-8) << VDWParameters::nameOfType(testCase.type);
  }
}

TEST(vdw_potentials, finite_at_zero_distance_for_fractional_lambda)
{
  for (const PotentialTestCase &testCase : testCases())
  {
    ForceField forceField = makeForceField(testCase, true);
    for (double scaling : {0.0, 0.2, 0.5, 0.8, 0.95})
    {
      for (double rr : {1e-10, 1e-4, 0.01, 1.0})
      {
        Potentials::PairDerivatives<0> value =
            Potentials::potentialVDW<0>(forceField, scaling, 1.0, rr, 0, 0);
        EXPECT_TRUE(std::isfinite(value.energy))
            << VDWParameters::nameOfType(testCase.type) << " at rr = " << rr << ", lambda = " << scaling;
        EXPECT_TRUE(std::isfinite(value.dUdlambda))
            << VDWParameters::nameOfType(testCase.type) << " at rr = " << rr << ", lambda = " << scaling;
      }
    }
  }
}

TEST(vdw_potentials, lambda_derivative_matches_finite_difference)
{
  for (const PotentialTestCase &testCase : testCases())
  {
    ForceField forceField = makeForceField(testCase, true);
    double scalingB = 0.9;
    for (double scalingA : {0.3, 0.7})
    {
      std::vector<double> distances = testCase.distances;
      distances.push_back(0.5);  // deep inside the repulsive core, where the soft-core matters
      for (double r : distances)
      {
        double rr = r * r;
        Potentials::PairDerivatives<0> value =
            Potentials::potentialVDW<0>(forceField, scalingA, scalingB, rr, 0, 0);

        double delta = 1e-6;
        Potentials::PairDerivatives<0> forward =
            Potentials::potentialVDW<0>(forceField, scalingA + 0.5 * delta, scalingB, rr, 0, 0);
        Potentials::PairDerivatives<0> backward =
            Potentials::potentialVDW<0>(forceField, scalingA - 0.5 * delta, scalingB, rr, 0, 0);
        double finiteDifference = (forward.energy - backward.energy) / delta;

        // dUdlambda holds the symmetric derivative factor X with dU/d(scalingA) = scalingB * X
        double tolerance = 1e-5 * std::max(1.0, std::abs(finiteDifference));
        EXPECT_NEAR(scalingB * value.dUdlambda, finiteDifference, tolerance)
            << VDWParameters::nameOfType(testCase.type) << " at r = " << r << ", lambdaA = " << scalingA;
      }
    }
  }
}

TEST(vdw_potentials, all_spatial_derivatives_match_finite_difference)
{
  for (const PotentialTestCase &testCase : testCases())
  {
    ForceField forceField = makeForceField(testCase, true);
    for (const auto [scalingA, scalingB] : {std::pair{1.0, 1.0}, std::pair{0.7, 0.9}})
    {
      for (double r : testCase.distances)
      {
        const double rr = r * r;
        const Potentials::PairDerivatives<0> energy =
            Potentials::potentialVDW<0>(forceField, scalingA, scalingB, rr, 0, 0);
        const Potentials::PairDerivatives<1> gradient =
            Potentials::potentialVDW<1>(forceField, scalingA, scalingB, rr, 0, 0);
        const Potentials::PairDerivatives<2> hessian =
            Potentials::potentialVDW<2>(forceField, scalingA, scalingB, rr, 0, 0);

        const double fieldScale = std::max({1.0, std::abs(energy.energy), std::abs(energy.dUdlambda)});
        EXPECT_NEAR(gradient.energy, energy.energy, 1e-12 * fieldScale);
        EXPECT_NEAR(hessian.energy, energy.energy, 1e-12 * fieldScale);
        EXPECT_NEAR(gradient.dUdlambda, energy.dUdlambda, 1e-12 * fieldScale);
        EXPECT_NEAR(hessian.dUdlambda, energy.dUdlambda, 1e-12 * fieldScale);
        EXPECT_NEAR(gradient.firstDerivativeFactor, hessian.firstDerivativeFactor,
                    1e-12 * std::max({1.0, std::abs(gradient.firstDerivativeFactor),
                                      std::abs(hessian.firstDerivativeFactor)}));

        const double step = 1e-4 * std::max(1.0, r);
        auto energyAt = [&](double distance)
        {
          return Potentials::potentialVDW<0>(forceField, scalingA, scalingB, distance * distance, 0, 0).energy;
        };
        const double minus2 = energyAt(r - 2.0 * step);
        const double minus1 = energyAt(r - step);
        const double center = energyAt(r);
        const double plus1 = energyAt(r + step);
        const double plus2 = energyAt(r + 2.0 * step);
        const double numericalFirst = (minus2 - 8.0 * minus1 + 8.0 * plus1 - plus2) / (12.0 * step);
        const double numericalSecond =
            (-plus2 + 16.0 * plus1 - 30.0 * center + 16.0 * minus1 - minus2) /
            (12.0 * step * step);
        const double analyticFirst = gradient.firstDerivativeFactor * r;
        const double analyticSecond =
            hessian.firstDerivativeFactor + hessian.secondDerivativeFactor * rr;

        EXPECT_NEAR(analyticFirst, numericalFirst,
                    1e-5 * std::max({1.0, std::abs(analyticFirst), std::abs(numericalFirst)}))
            << VDWParameters::nameOfType(testCase.type) << " at r = " << r
            << ", lambda = " << scalingA * scalingB;
        EXPECT_NEAR(analyticSecond, numericalSecond,
                    1e-5 * std::max({1.0, std::abs(analyticSecond), std::abs(numericalSecond)}))
            << VDWParameters::nameOfType(testCase.type) << " at r = " << r
            << ", lambda = " << scalingA * scalingB;
      }
    }
  }
}

TEST(vdw_potentials, wca_continuous_at_internal_cutoff)
{
  PotentialTestCase testCase{VDWParameters::Type::WeeksChandlerAndersen, {119.8, 3.405}, {}};
  ForceField forceField = makeForceField(testCase, false);
  double sigma = 3.405;
  double rrCut = std::cbrt(2.0) * sigma * sigma;
  for (double scaling : {0.2, 0.5, 0.8, 1.0})
  {
    Potentials::PairDerivatives<0> below =
        Potentials::potentialVDW<0>(forceField, scaling, 1.0, rrCut * (1.0 - 1e-12), 0, 0);
    EXPECT_NEAR(below.energy * Units::EnergyToKelvin, 0.0, 1e-6) << "lambda = " << scaling;

    Potentials::PairDerivatives<1> outsideGradient =
        Potentials::potentialVDW<1>(forceField, scaling, 1.0, rrCut * (1.0 + 1e-8), 0, 0);
    Potentials::PairDerivatives<2> outsideHessian =
        Potentials::potentialVDW<2>(forceField, scaling, 1.0, rrCut * (1.0 + 1e-8), 0, 0);
    EXPECT_EQ(outsideGradient.energy, 0.0);
    EXPECT_EQ(outsideGradient.firstDerivativeFactor, 0.0);
    EXPECT_EQ(outsideHessian.firstDerivativeFactor, 0.0);
    EXPECT_EQ(outsideHessian.secondDerivativeFactor, 0.0);
  }
}

TEST(vdw_potentials, second_order_taylor_shifted_spatial_derivatives_match_finite_difference)
{
  PotentialTestCase testCase{VDWParameters::Type::LennardJonesSecondOrderTaylorShifted, {119.8, 3.405}, {}};
  ForceField forceField = makeForceField(testCase, true);

  for (double r : {3.0, 3.405, 3.8, 5.0, 11.0})
  {
    // Use the same fourth-order stencil as the general spatial-derivative test.
    // A tiny three-point step loses precision when subtracting nearly equal energies.
    const double delta = 1e-4 * std::max(1.0, r);
    const Potentials::PairDerivatives<1> gradient =
        Potentials::potentialVDW<1>(forceField, 1.0, 1.0, r * r, 0, 0);
    const Potentials::PairDerivatives<2> hessian =
        Potentials::potentialVDW<2>(forceField, 1.0, 1.0, r * r, 0, 0);

    const double plus = Potentials::potentialVDW<0>(
                            forceField, 1.0, 1.0, (r + delta) * (r + delta), 0, 0)
                            .energy;
    const double center = Potentials::potentialVDW<0>(forceField, 1.0, 1.0, r * r, 0, 0).energy;
    const double minus = Potentials::potentialVDW<0>(
                             forceField, 1.0, 1.0, (r - delta) * (r - delta), 0, 0)
                             .energy;
    const double plus2 =
        Potentials::potentialVDW<0>(forceField, 1.0, 1.0, (r + 2.0 * delta) * (r + 2.0 * delta), 0, 0).energy;
    const double minus2 =
        Potentials::potentialVDW<0>(forceField, 1.0, 1.0, (r - 2.0 * delta) * (r - 2.0 * delta), 0, 0).energy;
    const double numericalFirst = (minus2 - 8.0 * minus + 8.0 * plus - plus2) / (12.0 * delta);
    const double numericalSecond =
        (-plus2 + 16.0 * plus - 30.0 * center + 16.0 * minus - minus2) / (12.0 * delta * delta);

    EXPECT_NEAR(gradient.firstDerivativeFactor * r, numericalFirst,
                1e-5 * std::max(1.0, std::abs(numericalFirst)))
        << "r = " << r;
    EXPECT_NEAR(hessian.firstDerivativeFactor + hessian.secondDerivativeFactor * r * r,
                numericalSecond, 1e-5 * std::max(1.0, std::abs(numericalSecond)))
        << "r = " << r;
  }
}

TEST(vdw_potentials, second_order_taylor_shifted_energy_gradient_and_hessian_vanish_at_cutoff)
{
  PotentialTestCase testCase{VDWParameters::Type::LennardJonesSecondOrderTaylorShifted, {119.8, 3.405}, {}};
  ForceField forceField = makeForceField(testCase, true);
  constexpr double cutoff = 12.0;

  const Potentials::PairDerivatives<1> value =
      Potentials::potentialVDW<1>(forceField, 1.0, 1.0, cutoff * cutoff, 0, 0);
  const Potentials::PairDerivatives<2> hessian =
      Potentials::potentialVDW<2>(forceField, 1.0, 1.0, cutoff * cutoff, 0, 0);
  EXPECT_NEAR(value.energy, 0.0, 1e-14);
  EXPECT_NEAR(value.firstDerivativeFactor, 0.0, 1e-14);
  EXPECT_NEAR(hessian.secondDerivativeFactor, 0.0, 1e-14);
}

// RepulsiveHarmonic couples to lambda like the other forms without a soft core, U = s u with dU/ds = u, and is
// shifted at a cutoff inside its range. It was returned unscaled, with dU/dlambda = 0 and without the shift: a
// fractional molecule at lambda = 0 felt all of it.
TEST(vdw_potentials, repulsive_harmonic_scales_with_lambda_and_is_shifted)
{
  PseudoAtom pseudoAtom("A", false, 12.0, 0.0, 0.0, 6, false);
  const VDWParameters vdw(VDWParameters::Type::RepulsiveHarmonic, {500.0, 4.0});
  const ForceField full({pseudoAtom}, {vdw}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, false, false,
                        false);
  const double rr = 2.0 * 2.0;
  const double u = Potentials::potentialVDW<0>(full, 1.0, 1.0, rr, 0, 0).energy;
  ASSERT_GT(u, 0.0);
  const Potentials::PairDerivatives<1> half = Potentials::potentialVDW<1>(full, 0.5, 1.0, rr, 0, 0);
  EXPECT_NEAR(half.energy, 0.5 * u, 1e-12 * u);
  EXPECT_NEAR(half.dUdlambda, u, 1e-12 * u);
  EXPECT_EQ(Potentials::potentialVDW<0>(full, 0.0, 1.0, rr, 0, 0).energy, 0.0);

  // shifted at a cutoff of 3 inside the range of 4: zero at the cutoff
  const ForceField shifted({pseudoAtom}, {vdw}, ForceField::MixingRule::Lorentz_Berthelot, 3.0, 3.0, 3.0, true, false,
                           false);
  EXPECT_NEAR(Potentials::potentialVDW<0>(shifted, 1.0, 1.0, 3.0 * 3.0, 0, 0).energy, 0.0, 1e-12 * u);
}

// The tail corrections of the exponential forms at b rc beyond 709.78: the Pellenq-Nicholson, Morse and
// Matsuoka-Clementi-Yoshimine closed forms multiplied exp(-b rc) by exp(+b rc), 0 * inf. With the exponentials
// combined the repulsion vanishes and what is left is the plain dispersion tail (Pellenq-Nicholson: the damping is
// complete at the cutoff), zero (Morse) or the slow exponential alone (MCY pressure).
TEST(vdw_potentials, exponential_tail_corrections_stay_finite_at_large_b_rc)
{
  const double rc = 12.0;
  auto finite = [](double value) { return std::to_string(value).find('n') == std::string::npos; };

  const VDWParameters pellenq(VDWParameters::Type::PellenqNicholson, {1.0e5, 80.0, 1.0e4, 5.0e4, 2.0e5});
  const double C6 = pellenq.parameters.z;
  const double C8 = pellenq.parameters.w;
  const double C10 = pellenq.parameters2.x;
  const double rc3 = rc * rc * rc;
  const double rc5 = rc3 * rc * rc;
  const double rc7 = rc5 * rc * rc;
  const double energy = Potentials::potentialCorrectionVDW(pellenq, rc);
  const double pressure = Potentials::potentialCorrectionPressure(pellenq, rc);
  ASSERT_TRUE(finite(energy));
  ASSERT_TRUE(finite(pressure));
  const double expectedEnergy = -(C6 / (3.0 * rc3) + C8 / (5.0 * rc5) + C10 / (7.0 * rc7));
  const double expectedPressure = 2.0 * C6 / rc3 + 1.6 * C8 / rc5 + (10.0 / 7.0) * C10 / rc7;
  EXPECT_NEAR(energy, expectedEnergy, 1e-12 * std::abs(expectedEnergy));
  EXPECT_NEAR(pressure, expectedPressure, 1e-12 * std::abs(expectedPressure));

  const VDWParameters morse(VDWParameters::Type::Morse, {500.0, 80.0, 2.0});
  EXPECT_TRUE(finite(Potentials::potentialCorrectionVDW(morse, rc)));
  EXPECT_TRUE(finite(Potentials::potentialCorrectionPressure(morse, rc)));
  EXPECT_EQ(Potentials::potentialCorrectionVDW(morse, rc), 0.0);
  EXPECT_EQ(Potentials::potentialCorrectionPressure(morse, rc), 0.0);

  const VDWParameters mcy(VDWParameters::Type::MatsuokaClementiYoshimine, {2.0e5, 80.0, -1.0e3, 1.2});
  const double B = mcy.parameters.z;
  const double b = mcy.parameters.w;
  const double br = b * rc;
  const double expectedMCY = -(B * std::exp(-br) * (6.0 + br * (6.0 + br * (3.0 + br)))) / (b * b * b);
  const double pressureMCY = Potentials::potentialCorrectionPressure(mcy, rc);
  ASSERT_TRUE(finite(pressureMCY));
  EXPECT_NEAR(pressureMCY, expectedMCY, 1e-12 * std::abs(expectedMCY));
  EXPECT_TRUE(finite(Potentials::potentialCorrectionVDW(mcy, rc)));
}

// The Mie tail integral of p r^-n converges only for n > 3: with tail corrections on, an exponent of 3 or less is
// refused (the closed form divided by n - 3); without them, or with no strength on that term, it is accepted.
TEST(vdw_potentials, mie_tail_correction_refuses_exponents_of_three_or_less)
{
  const PseudoAtom pseudoAtom("A", false, 12.0, 0.0, 0.0, 6, false);
  for (const std::vector<double> values : {std::vector<double>{6.0e7, 12.0, 2.5e4, 3.0},
                                           std::vector<double>{6.0e7, 2.5, 2.5e4, 6.0}})
  {
    const VDWParameters vdw(VDWParameters::Type::Mie, values);
    EXPECT_THROW(static_cast<void>(ForceField({pseudoAtom}, {vdw}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, false,
                            true, false)),
                 std::runtime_error);
    EXPECT_NO_THROW(static_cast<void>(ForceField({pseudoAtom}, {vdw}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0,
                               false, false, false)));
  }
  const VDWParameters ordinary(VDWParameters::Type::Mie, {6.0e7, 12.0, 2.5e4, 6.0});
  EXPECT_NO_THROW(static_cast<void>(ForceField({pseudoAtom}, {ordinary}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0,
                             false, true, false)));
  const VDWParameters repulsiveOnly(VDWParameters::Type::Mie, {6.0e7, 12.0, 0.0, 3.0});
  EXPECT_NO_THROW(static_cast<void>(ForceField({pseudoAtom}, {repulsiveOnly}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0,
                             12.0, false, true, false)));
}

// The damped dispersion of Pellenq and Nicholson at short range. The damping factor f_n = 1 - exp(-b r) sum_{k <= n}
// (b r)^k / k! is of the order of (b r)^(n + 1) there, and as a difference of numbers next to one it was its
// rounding, which the division by r^n made as large as the repulsion and of either sign: an overlap of two atoms
// had an energy of -1e30 K. It is the rest of the series, of positive terms, in which f_n / r^n has no small
// numbers.
TEST(vdw_potentials, pellenq_nicholson_dispersion_stays_damped_at_overlap)
{
  const std::vector<double> p{1.0e7, 3.5, 1.0e6, 1.0e7, 1.0e8};
  PseudoAtom pseudoAtom("A", false, 12.0, 0.0, 0.0, 6, false);
  ForceField forceField({pseudoAtom}, {VDWParameters(VDWParameters::Type::PellenqNicholson, p)},
                        ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, false, false, false);
  // f_n(b r) / r^n = b^n exp(-b r) sum_{m >= 1} (b r)^m / (n + m)!
  const auto damped = [&](int n, double r)
  {
    const long double x = static_cast<long double>(p[1]) * r;
    long double factorial = 1.0L;
    for (int k = 2; k <= n; ++k) factorial *= k;
    long double sum = 0.0L, power = 1.0L;
    for (int m = 1; m < 200; ++m)
    {
      power *= x;
      factorial *= n + m;
      sum += power / factorial;
    }
    return static_cast<double>(std::pow(static_cast<long double>(p[1]), n) * std::exp(-x) * sum);
  };
  double previous = std::numeric_limits<double>::max();
  for (const double r : {1.0e-6, 6.0e-4, 0.01, 0.1, 0.5, 1.0, 1.5, 1.7, 1.72, 2.0, 3.0})
  {
    const double reference =
        p[0] * std::exp(-p[1] * r) - p[2] * damped(6, r) - p[3] * damped(8, r) - p[4] * damped(10, r);
    const double energy = Potentials::potentialVDW<0>(forceField, 1.0, 1.0, r * r, 0, 0).energy * Units::EnergyToKelvin;
    EXPECT_NEAR(energy, reference, 1.0e-9 * std::max(1.0, std::abs(reference))) << r;
    // the repulsion decays without a turn up to the well (the minimum is at 1.6 Angstrom)
    if (r <= 1.5)
    {
      EXPECT_LT(energy, previous) << r;
    }
    previous = energy;
  }
  // (the values of the report: 9.599e6 K at 0.01 and 9.976e6 K at 0.0006 Angstrom)
  EXPECT_NEAR(Potentials::potentialVDW<0>(forceField, 1.0, 1.0, 1.0e-4, 0, 0).energy * Units::EnergyToKelvin, 9.599e6,
              2.0e3);
  EXPECT_NEAR(Potentials::potentialVDW<0>(forceField, 1.0, 1.0, 3.6e-7, 0, 0).energy * Units::EnergyToKelvin, 9.976e6,
              2.0e3);
}

// A steep Mie potential at an overlap: r^-n is beyond the range of a double below a distance that a trial position
// can have (1e-10 Angstrom for n = 31), and the infinity times a zero of the scaling was not a number, in the
// energy for a molecule that is being inserted and in dU/dlambda at full coupling. The energy of an overlap is
// large and has a sign.
TEST(vdw_potentials, steep_mie_potentials_have_an_energy_at_an_overlap)
{
  PseudoAtom pseudoAtom("A", false, 12.0, 0.0, 0.0, 6, false);
  for (const double exponent : {12.0, 16.0, 24.0, 31.0, 48.0})
  {
    ForceField forceField({pseudoAtom}, {VDWParameters(VDWParameters::Type::Mie, {6.0e7, exponent, 2.5e4, 6.0})},
                          ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
    for (const double scaling : {0.0, 1.0e-3, 0.2, 0.5, 0.95, 1.0})
    {
      for (const double rr : {0.0, 1.0e-300, 1.0e-40, 1.0e-20, 1.0e-10, 1.0e-4, 0.01, 1.0})
      {
        const Potentials::PairDerivatives<0> value = Potentials::potentialVDW<0>(forceField, scaling, 1.0, rr, 0, 0);
        // (the bits are looked at: the tests are compiled with -ffast-math, under which a comparison with a value
        // that is not a number has no meaning)
        const auto isNotANumber = [](double x)
        {
          const std::uint64_t bits = std::bit_cast<std::uint64_t>(x);
          return (bits & 0x7ff0000000000000ull) == 0x7ff0000000000000ull && (bits & 0x000fffffffffffffull) != 0;
        };
        EXPECT_FALSE(isNotANumber(value.energy)) << exponent << " at rr = " << rr << ", lambda = " << scaling;
        EXPECT_FALSE(isNotANumber(value.dUdlambda)) << exponent << " at rr = " << rr << ", lambda = " << scaling;
        if (scaling == 1.0 && rr <= 1.0e-4)
        {
          EXPECT_TRUE(isFiniteValue(value.energy)) << exponent << " at rr = " << rr;
          EXPECT_GT(value.energy * Units::EnergyToKelvin, 1.0e9) << exponent << " at rr = " << rr;
        }
      }
    }
  }
}

// The factors of the force and of the Hessian of a Mie pair at an overlap. The distance was held for r^-(n + 2) to be
// in the range of a double, but the coefficient, sigma^n, is up to 1e50 and the factors divide by the distance twice
// more: they were infinities from n = 34 on, and an infinity times a component of the separation that is zero is not
// a number. Energy, force and Hessian are of one function, and that function is the Mie form wherever atoms can be.
TEST(vdw_potentials, the_derivatives_of_a_steep_mie_potential_at_an_overlap_are_numbers)
{
  struct Mie
  {
    double epsilon, sigma, repulsive, attractive;
  };
  // (beads of the size of CF4 and SF6 with the exponents of the SAFT-gamma Mie force fields, a steeper one, a
  // colloid, and a 12-6 pair)
  for (const Mie& mie : {Mie{232.62, 4.3370, 34.834, 6.0}, Mie{208.9, 4.97, 36.0, 6.0}, Mie{300.0, 4.5, 48.0, 6.0},
                         Mie{1000.0, 10.0, 50.0, 6.0}, Mie{120.0, 3.4, 12.0, 6.0}})
  {
    const double n = mie.repulsive;
    const double m = mie.attractive;
    const double prefactor = mie.epsilon * n / (n - m) * std::pow(n / m, m / (n - m));
    const double repulsion = prefactor * std::pow(mie.sigma, n);
    const double attraction = prefactor * std::pow(mie.sigma, m);
    VDWParameters pair(VDWParameters::Type::Mie, {repulsion, n, attraction, m});
    pair.computeDerivedParameters(12.0, 300.0);

    for (const double rr : {1.0e-300, 1.0e-30, 1.0e-24, 1.0e-20, 1.0e-18, 1.0e-16, 1.0e-14, 1.0e-12, 1.0e-10, 1.0e-8})
    {
      const std::string where = std::format("n {}, sigma {}, rr {}", n, mie.sigma, rr);
      const Potentials::PairDerivatives<0> energy = Potentials::potentialVDW<0>(pair, 1.0, 1.0, rr);
      const Potentials::PairDerivatives<1> force = Potentials::potentialVDW<1>(pair, 1.0, 1.0, rr);
      const Potentials::PairDerivatives<2> hessian = Potentials::potentialVDW<2>(pair, 1.0, 1.0, rr);
      EXPECT_TRUE(isFiniteValue(energy.energy)) << where;
      EXPECT_TRUE(isFiniteValue(energy.dUdlambda)) << where;
      EXPECT_TRUE(isFiniteValue(force.firstDerivativeFactor)) << where;
      EXPECT_TRUE(isFiniteValue(hessian.firstDerivativeFactor)) << where;
      EXPECT_TRUE(isFiniteValue(hessian.secondDerivativeFactor)) << where;
      EXPECT_LT(force.firstDerivativeFactor, -1.0) << where;
      EXPECT_GT(hessian.secondDerivativeFactor, 1.0) << where;
      EXPECT_EQ(force.energy, energy.energy) << where;
      EXPECT_EQ(hessian.energy, energy.energy) << where;
      // the factors of r^-n at one and the same distance: U' / r = -n U / r^2, (U'' - U' / r) / r^2 = n (n + 2) U / r^4
      const double ratio = hessian.secondDerivativeFactor * (energy.energy / std::abs(hessian.firstDerivativeFactor)) /
                           std::abs(hessian.firstDerivativeFactor);
      EXPECT_NEAR(ratio, (n + 2.0) / n, 1.0e-6) << where;
    }

    // from 1e-3 Angstrom on, far inside any overlap, it is the plain form
    for (const double r : {1.0e-3, 0.1, 1.0, 4.0, 7.0})
    {
      const Potentials::PairDerivatives<2> value = Potentials::potentialVDW<2>(pair, 1.0, 1.0, r * r);
      const double u = Units::KelvinToEnergy * repulsion * std::pow(r, -n);
      const double v = Units::KelvinToEnergy * attraction * std::pow(r, -m);
      EXPECT_NEAR(value.energy + pair.shift, u - v, 1.0e-10 * (u + v)) << "n " << n << ", r " << r;
      EXPECT_NEAR(value.firstDerivativeFactor * r * r, m * v - n * u, 1.0e-10 * (n * u + m * v)) << "r " << r;
      EXPECT_NEAR(value.secondDerivativeFactor * r * r * r * r, n * (n + 2.0) * u - m * (m + 2.0) * v,
                  1.0e-10 * (n * (n + 2.0) * u + m * (m + 2.0) * v))
          << "n " << n << ", r " << r;
    }
  }
}
