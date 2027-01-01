#include <gtest/gtest.h>

import std;

import double3;
import units;
import randomnumbers;
import urey_bradley_potential;
import bond_bond_potential;
import bend_torsion_potential;
import bond_torsion_potential;
import torsion_potential;
import torsion_potential_gradient_hessian_strain;
import minimization_torsion_hessian_geometry;
import dihedral_derivatives;
import bond_bend_potential;
import bend_potential;
import bend_bend_potential;
import inversion_bend_potential;
import double3x3;
import finite_value;
import minimization_internal_coordinate_hessian;
import atom;
import atom_dynamics;
import molecule;
import forcefield;
import component;
import system;
import simulationbox;
import connectivity_table;
import intra_molecular_potentials;
import generalized_hessian;
import minimization_dof_layout;
import interactions_hessian_intramolecular;

TEST(INTRAMOLECULAR_POTENTIAL_FIXES, urey_bradley_lengths_follow_the_boltzmann_distribution)
{
  // The 1-3 distance is distributed as r^2 exp(-beta u(r)); the sampled mean must match the exact mean of that
  // density on the support of the sampler.
  const double beta = 1.0 / (Units::KB * 300.0);
  struct Case
  {
    UreyBradleyPotential potential;
    double lo, hi;
  };
  const std::array<Case, 3> cases{
      Case{UreyBradleyPotential({0, 1}, UreyBradleyType::Harmonic, {2000.0, 2.0}), 0.0, 6.0},
      // (sampled to an Angstrom and a half past the minimum where that is beyond three: a well this shallow has
      // a tail that reaches the end of whatever interval it is given)
      Case{UreyBradleyPotential({0, 1}, UreyBradleyType::Morse, {2000.0, 2.0, 1.8}), 0.0, 3.3},
      Case{UreyBradleyPotential({0, 1}, UreyBradleyType::Quartic, {1000.0, 1.5, -200.0, 500.0}), 0.0, 3.0}};

  for (const auto& [potential, lo, hi] : cases)
  {
    constexpr std::size_t numberOfPoints = 200000;
    double weight = 0.0;
    double weightedLength = 0.0;
    for (std::size_t i = 0; i < numberOfPoints; ++i)
    {
      const double r = lo + (hi - lo) * (static_cast<double>(i) + 0.5) / static_cast<double>(numberOfPoints);
      const double density =
          r * r * std::exp(-beta * potential.calculateEnergy(double3(0.0, 0.0, 0.0), double3(r, 0.0, 0.0)));
      weight += density;
      weightedLength += r * density;
    }
    const double expectedMean = weightedLength / weight;

    RandomNumber random(17);
    constexpr std::size_t numberOfSamples = 200000;
    double sampledMean = 0.0;
    for (std::size_t i = 0; i < numberOfSamples; ++i) sampledMean += potential.generateUreyBradleyLength(random, beta);
    sampledMean /= static_cast<double>(numberOfSamples);

    EXPECT_NEAR(sampledMean, expectedMean, 4e-3) << "type " << static_cast<std::size_t>(potential.type);
  }
}

TEST(INTRAMOLECULAR_POTENTIAL_FIXES, bond_bond_with_fewer_parameters_reads_only_the_given_ones)
{
  const BondBondPotential potential({0, 1, 2}, BondBondType::CVFF, std::vector<double>{500.0});
  EXPECT_DOUBLE_EQ(potential.parameters[0], 500.0 * Units::KelvinToEnergy);
  EXPECT_EQ(potential.parameters[1], 0.0);
  EXPECT_EQ(potential.parameters[2], 0.0);
}

TEST(INTRAMOLECULAR_POTENTIAL_FIXES, smoothed_three_cosine_bend_torsion_gradient_matches_finite_difference)
{
  // Both bend angles near 175 degrees, inside the smoothing range (above 170 degrees) of S(theta).
  const BendTorsionPotential potential({0, 1, 2, 3}, BendTorsionType::SmoothedThreeCosine, {300.0, 150.0, 400.0});
  const double angle = 5.0 * std::numbers::pi / 180.0;
  std::array<double3, 4> positions{
      double3(-1.5 * std::cos(angle), 1.5 * std::sin(angle), 0.0), double3(0.0, 0.0, 0.0), double3(1.5, 0.0, 0.0),
      double3(1.5 + 1.5 * std::cos(angle), 0.6 * 1.5 * std::sin(angle), 0.8 * 1.5 * std::sin(angle))};

  const auto [energy, gradient, strain] =
      potential.potentialEnergyGradientStrain(positions[0], positions[1], positions[2], positions[3]);
  ASSERT_NE(energy, 0.0);

  constexpr double delta = 1.0e-6;
  for (std::size_t atom = 0; atom < 4; ++atom)
  {
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
      std::array<double3, 4> plus = positions;
      std::array<double3, 4> minus = positions;
      plus[atom][axis] += delta;
      minus[atom][axis] -= delta;
      const double numerical = (potential.calculateEnergy(plus[0], plus[1], plus[2], plus[3]) -
                                potential.calculateEnergy(minus[0], minus[1], minus[2], minus[3])) /
                               (2.0 * delta);
      EXPECT_NEAR(gradient[atom][axis], numerical, 1e-5 * std::max(1.0, std::abs(numerical)))
          << "atom " << atom << ", axis " << axis;
    }
  }
}

// The bond-bend terms are smooth at a straight bend: their gradient is proportional to the distance from it. The sine
// it is divided by was held at 1e-8, and the gradient closer to the straight bend was too small.
TEST(INTRAMOLECULAR_POTENTIAL_FIXES, bond_bend_gradient_is_linear_close_to_a_straight_bend)
{
  const std::vector<std::pair<BondBendType, std::vector<double>>> types{
      {BondBendType::TruncatedHarmonic, {60000.0, 180.0, 4.0}},
      {BondBendType::ScreenedHarmonic, {60000.0, 180.0, 1.2, 1.3}},
      {BondBendType::ScreenedVessal, {60000.0, 180.0, 1.2, 1.3}},
      {BondBendType::TruncatedVessal, {60000.0, 109.5, 4.0, 2.6}}};
  for (const auto& [type, parameters] : types)
  {
    const BondBendPotential potential({0, 1, 2}, type, parameters);
    const auto gradientAt = [&](double angle)
    {
      return std::get<1>(potential.potentialEnergyGradientStrain(
          double3(-1.4 * std::cos(angle), 1.4 * std::sin(angle), 0.0), double3(0.0, 0.0, 0.0), double3(1.5, 0.0, 0.0)));
    };
    // (the next term is of the relative order of the angle)
    const double slope = gradientAt(1.0e-5)[0].y / 1.0e-5;
    ASSERT_GT(std::abs(slope), 1.0e-3);
    for (const double angle : {5.0e-8, 1.1e-8, 5.0e-9, 1.0e-10, 1.0e-13})
    {
      const std::array<double3, 3> gradient = gradientAt(angle);
      const std::string label = std::format("type {}, p1 {}, angle {}", std::to_underlying(type), parameters[1], angle);
      EXPECT_NEAR(gradient[0].y / angle, slope, 1.0e-4 * std::abs(slope)) << label;
      EXPECT_NEAR(gradient[0].y + gradient[1].y + gradient[2].y, 0.0, 1.0e-10 * std::abs(slope * angle)) << label;
    }
  }

  // The screened Vessal form with another reference angle diverges at the straight bend, and is held there: within
  // 1e-8 rad its denominator is constant, and the gradient linear as well.
  const BondBendPotential held({0, 1, 2}, BondBendType::ScreenedVessal, {60000.0, 109.5, 1.2, 1.3});
  const auto heldSlope = [&](double angle)
  {
    return std::get<1>(held.potentialEnergyGradientStrain(double3(-1.4 * std::cos(angle), 1.4 * std::sin(angle), 0.0),
                                                          double3(0.0, 0.0, 0.0), double3(1.5, 0.0, 0.0)))[0].y / angle;
  };
  for (const double angle : {5.0e-9, 1.0e-10, 1.0e-13})
    EXPECT_NEAR(heldSlope(angle), heldSlope(9.0e-9), 1.0e-6 * std::abs(heldSlope(9.0e-9))) << angle;
}

// The smoothed bend-torsion terms vanish quadratically at a straight bend, their gradient linearly.
TEST(INTRAMOLECULAR_POTENTIAL_FIXES, smoothed_bend_torsion_gradient_is_linear_close_to_a_straight_bend)
{
  const BendTorsionPotential potential({0, 1, 2, 3}, BendTorsionType::SmoothedThreeCosine, {300.0, 150.0, 400.0});
  const double other = 5.0 * std::numbers::pi / 180.0;
  const auto gradientAt = [&](double first, double second)
  {
    return std::get<1>(potential.potentialEnergyGradientStrain(
        double3(-1.5 * std::cos(first), 1.5 * std::sin(first), 0.0), double3(0.0, 0.0, 0.0), double3(1.5, 0.0, 0.0),
        double3(1.5 + 1.5 * std::cos(second), 0.6 * 1.5 * std::sin(second), 0.8 * 1.5 * std::sin(second))));
  };
  const double slopeFirst = gradientAt(1.0e-6, other)[0].y / 1.0e-6;
  const double slopeSecond = gradientAt(other, 1.0e-6)[3].z / 1.0e-6;
  ASSERT_GT(std::abs(slopeFirst), 1.0e-3);
  ASSERT_GT(std::abs(slopeSecond), 1.0e-3);
  for (const double angle : {1.0e-7, 1.1e-8, 5.0e-9, 1.0e-9, 1.0e-10})
  {
    EXPECT_NEAR(gradientAt(angle, other)[0].y / angle, slopeFirst, 1.0e-4 * std::abs(slopeFirst)) << angle;
    EXPECT_NEAR(gradientAt(other, angle)[3].z / angle, slopeSecond, 1.0e-4 * std::abs(slopeSecond)) << angle;
  }
}

namespace
{
// (std::isnan is folded away by the finite-math build of the tests: the bits are read instead)
bool everyEntryIsFinite(double energy, std::span<const double3> gradient, const double3x3& strain)
{
  bool finite = isFiniteValue(energy);
  for (const double3& g : gradient) finite = finite && isFiniteValue(g.x) && isFiniteValue(g.y) && isFiniteValue(g.z);
  for (const double value :
       {strain.ax, strain.ay, strain.az, strain.bx, strain.by, strain.bz, strain.cx, strain.cy, strain.cz})
  {
    finite = finite && isFiniteValue(value);
  }
  return finite;
}

bool everyEntryIsZero(std::span<const double3> gradient)
{
  return std::ranges::all_of(gradient, [](const double3& g) { return g.x == 0.0 && g.y == 0.0 && g.z == 0.0; });
}
}  // namespace

// Two bonded atoms on one point leave a bend without an angle: the unit vector of the arm was 0 / 0, and the energy,
// every gradient and the strain derivative a NaN. Such a term has no energy and no gradient, as on the device.
TEST(INTRAMOLECULAR_POTENTIAL_FIXES, bends_with_an_arm_of_no_length_have_no_energy_and_no_gradient)
{
  const double3 b(0.0, 0.0, 0.0), c(1.5, 0.0, 0.0), d(2.0, 1.2, 0.4);

  for (const BendPotential& bend : {BendPotential({0, 1, 2}, BendType::Harmonic, {500.0, 109.5}),
                                    BendPotential({0, 1, 2}, BendType::HarmonicCosine, {500.0, 109.5}),
                                    BendPotential({0, 1, 2}, BendType::Tafipolsky, {500.0})})
  {
    for (const auto& [first, last] : {std::pair{b, c}, std::pair{c, b}})
    {
      EXPECT_TRUE(isFiniteValue(bend.calculateEnergy(first, b, last, std::nullopt)));
      EXPECT_EQ(bend.calculateEnergy(first, b, last, std::nullopt), 0.0);
      const auto [energy, gradient, strain] = bend.potentialEnergyGradientStrain(first, b, last);
      EXPECT_TRUE(everyEntryIsFinite(energy, gradient, strain));
      EXPECT_EQ(energy, 0.0);
      EXPECT_TRUE(everyEntryIsZero(gradient));
    }
    // the in-plane angle with the three atoms of its plane on one line
    EXPECT_TRUE(isFiniteValue(bend.calculateEnergy(c, b, 2.0 * c, std::optional<const double3>(3.0 * c))));
  }

  {
    const BondBendPotential term({0, 1, 2}, BondBendType::CVFF, {109.5, 400.0, 1.5, 400.0, 1.5});
    EXPECT_EQ(term.calculateEnergy(b, b, c), 0.0);
    const auto [energy, gradient, strain] = term.potentialEnergyGradientStrain(b, b, c);
    EXPECT_TRUE(everyEntryIsFinite(energy, gradient, strain));
    EXPECT_TRUE(everyEntryIsZero(gradient));
  }
  {
    const BendBendPotential term({0, 1, 2, 3}, BendBendType::CVFF, {500.0, 109.5, 109.5});
    EXPECT_EQ(term.calculateEnergy(b, b, c, d), 0.0);
    EXPECT_EQ(term.calculateEnergy(d, b, c, b), 0.0);
    const auto [energy, gradient, strain] = term.potentialEnergyGradientStrain(d, b, b, c);
    EXPECT_TRUE(everyEntryIsFinite(energy, gradient, strain));
    EXPECT_TRUE(everyEntryIsZero(gradient));
  }
  for (const BendTorsionPotential& term :
       {BendTorsionPotential({0, 1, 2, 3}, BendTorsionType::CVFF, {500.0, 109.5, 109.5}),
        BendTorsionPotential({0, 1, 2, 3}, BendTorsionType::Smoothed, {1500.0, 3.0, 0.0})})
  {
    // the first bond, the central bond and the last bond without a length
    for (const std::array<double3, 4>& positions :
         {std::array<double3, 4>{b, b, c, d}, std::array<double3, 4>{d, b, b, c}, std::array<double3, 4>{d, b, c, c}})
    {
      EXPECT_EQ(term.calculateEnergy(positions[0], positions[1], positions[2], positions[3]), 0.0);
      const auto [energy, gradient, strain] =
          term.potentialEnergyGradientStrain(positions[0], positions[1], positions[2], positions[3]);
      EXPECT_TRUE(everyEntryIsFinite(energy, gradient, strain));
      EXPECT_TRUE(everyEntryIsZero(gradient));
    }
  }
  {
    // a product of two bond lengths: the energy stays, and the bond of no length pulls in no direction
    const BondBondPotential term({0, 1, 2}, BondBondType::CVFF, {500.0, 1.2, 1.4});
    const auto [energy, gradient, strain] = term.potentialEnergyGradientStrain(b, b, c);
    EXPECT_TRUE(everyEntryIsFinite(energy, gradient, strain));
    EXPECT_NEAR(energy, 500.0 * Units::KelvinToEnergy * (0.0 - 1.2) * (1.5 - 1.4), 1.0e-9);
    EXPECT_EQ(gradient[0].x, 0.0);
    EXPECT_NEAR(gradient[2].x, 500.0 * Units::KelvinToEnergy * (0.0 - 1.2), 1.0e-9);
  }
}

// The apex of an inversion bend on its centre: e / r_AB^2 was 0 / 0 in the gradient of every form, and the cosine
// 0 / 0 in the energy of the forms in cos(chi).
TEST(INTRAMOLECULAR_POTENTIAL_FIXES, an_inversion_bend_with_its_apex_on_the_centre_is_finite)
{
  const double3 b(0.0, 0.0, 0.0), c(1.5, 0.0, 0.0), d(-0.6, 1.2, 0.0);
  for (const auto& [type, parameters] : std::vector<std::pair<InversionBendType, std::vector<double>>>{
           {InversionBendType::Harmonic, {600.0, 0.0}},
           {InversionBendType::HarmonicCosine, {600.0, 0.0}},
           {InversionBendType::Planar, {600.0}},
           {InversionBendType::Harmonic2, {600.0, 0.0}},
           {InversionBendType::HarmonicCosine2, {600.0, 0.0}},
           {InversionBendType::Planar2, {600.0}},
           {InversionBendType::MM3, {0.5, 0.0}}})
  {
    const InversionBendPotential term({0, 1, 2, 3}, type, parameters);
    EXPECT_TRUE(isFiniteValue(term.calculateEnergy(b, b, c, d))) << static_cast<std::size_t>(type);
    const auto [energy, gradient, strain] = term.potentialEnergyGradientStrain(b, b, c, d);
    EXPECT_TRUE(everyEntryIsFinite(energy, gradient, strain)) << static_cast<std::size_t>(type);
    EXPECT_TRUE(everyEntryIsZero(gradient)) << static_cast<std::size_t>(type);
  }
  // no angle is the planar angle: the planar forms have no energy there
  EXPECT_EQ(InversionBendPotential({0, 1, 2, 3}, InversionBendType::Planar, {600.0}).calculateEnergy(b, b, c, d), 0.0);
}

// The apex next to the centre, but not on it. The cosine and the gradient take the angle as nought within 1e-10 of
// the centre; the angle of the forms in chi did so only for an apex exactly on it, and the Hessian not at all:
// within that distance the energy was that of an angle of 40 degrees with a gradient of nought, and the second
// derivatives, of the order of 1 / r_AB^2, were 1e22 and more.
TEST(INTRAMOLECULAR_POTENTIAL_FIXES, an_inversion_bend_with_its_apex_next_to_the_centre_has_no_angle)
{
  const double3 b(0.0, 0.0, 0.0), c(1.5, 0.0, 0.0), d(-0.6, 1.2, 0.0);
  // 40 degrees out of the plane of B, C and D (the xy-plane), at 3e-11 from the centre
  const double3 a(1.0e-11, 2.0e-11, std::sqrt(5.0) * 1.0e-11 * std::tan(40.0 * std::numbers::pi / 180.0));
  const std::vector<std::pair<InversionBendType, std::vector<double>>> forms{
      {InversionBendType::Harmonic, {600.0, 0.0}},        {InversionBendType::HarmonicCosine, {600.0, 0.0}},
      {InversionBendType::Planar, {600.0}},               {InversionBendType::Harmonic2, {600.0, 0.0}},
      {InversionBendType::HarmonicCosine2, {600.0, 0.0}}, {InversionBendType::Planar2, {600.0}},
      {InversionBendType::MM3, {0.5, 0.0}}};
  for (const auto& [type, parameters] : forms)
  {
    const InversionBendPotential term({0, 1, 2, 3}, type, parameters);
    // no angle is the planar angle, the minimum of each of these: no energy and no gradient, in both routines
    EXPECT_EQ(term.calculateEnergy(a, b, c, d), 0.0) << static_cast<std::size_t>(type);
    const auto [energy, gradient, strain] = term.potentialEnergyGradientStrain(a, b, c, d);
    EXPECT_EQ(energy, 0.0) << static_cast<std::size_t>(type);
    EXPECT_TRUE(everyEntryIsZero(gradient)) << static_cast<std::size_t>(type);

    // and no second derivatives
    const ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{50.0, 3.5}},
                                ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
    ConnectivityTable connectivityTable(4);
    for (const auto& [i, j] : {std::pair{0uz, 1uz}, std::pair{1uz, 2uz}, std::pair{1uz, 3uz}})
    {
      connectivityTable[i, j] = true;
      connectivityTable[j, i] = true;
    }
    Potentials::IntraMolecularPotentials potentials{};
    potentials.inversionBends = {term};
    // (built on a geometry that is not degenerate, and moved afterwards)
    Component component(forceField, "centre", 425.0, 3.8e6, 0.2,
                        {Atom(double3(0.3, 0.2, 1.0), 0.0, 1.0, 0, 0, 0, false, false),
                         Atom(b, 0.0, 1.0, 0, 0, 0, false, false), Atom(c, 0.0, 1.0, 0, 0, 0, false, false),
                         Atom(d, 0.0, 1.0, 0, 0, 0, false, false)},
                        connectivityTable, potentials, 5, 21);
    component.rigid = false;
    System system(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {component}, {}, {1}, 5);
    const std::array<double3, 4> positions{a, b, c, d};
    std::span<Atom> atoms = system.spanOfMoleculeAtoms();
    for (std::size_t i = 0; i < 4; ++i) atoms[i].position = positions[i];
    for (AtomDynamics& dynamics : system.spanOfMoleculeDynamics()) dynamics.gradient = double3(0.0, 0.0, 0.0);

    const MinimizationDofLayout layout = buildMinimizationDofLayout(system.moleculeData, system.components);
    ASSERT_EQ(layout.numDofs(), 12uz);
    GeneralizedHessian hessian(layout.numDofs(), 1);
    Interactions::computeIntraMolecularInversionBendHessian(system.moleculeData, system.spanOfMoleculeAtoms(),
                                                            system.components, layout, hessian,
                                                            system.spanOfMoleculeDynamics());
    for (std::size_t row = 0; row < layout.numDofs(); ++row)
    {
      for (std::size_t column = 0; column < layout.numDofs(); ++column)
      {
        EXPECT_EQ(hessian(row, column), 0.0)
            << static_cast<std::size_t>(type) << " row " << row << " column " << column;
      }
    }
    for (const AtomDynamics& dynamics : system.spanOfMoleculeDynamics())
    {
      EXPECT_TRUE(dynamics.gradient.x == 0.0 && dynamics.gradient.y == 0.0 && dynamics.gradient.z == 0.0);
    }
  }
}

// The internal coordinates of the cross-term Hessians: a distance of zero and an angle with an arm of no length have
// no derivatives (they were NaN), and within the window in which the sine of a nearly straight angle is held the
// Hessian of the angle is the derivative of the gradient returned with it, the held factor times that of the cosine.
TEST(INTRAMOLECULAR_POTENTIAL_FIXES, degenerate_internal_coordinates_have_no_derivatives)
{
  const double3 b(0.0, 0.0, 0.0), c(1.5, 0.0, 0.0);
  const auto everyDerivativeIsZero = [](const Minimization::InternalCoordinate& coordinate)
  {
    bool zero = true;
    for (std::size_t i = 0; i < 4; ++i)
    {
      zero = zero && coordinate.gradient[i].x == 0.0 && coordinate.gradient[i].y == 0.0 &&
             coordinate.gradient[i].z == 0.0;
      for (std::size_t j = 0; j < 4; ++j)
        for (std::size_t a = 0; a < 3; ++a)
          for (std::size_t k = 0; k < 3; ++k) zero = zero && coordinate.hessian[i][j][a][k] == 0.0;
    }
    return zero;
  };

  const Minimization::InternalCoordinate distance = Minimization::distanceInternalCoordinate(b, b);
  EXPECT_EQ(distance.value, 0.0);
  EXPECT_TRUE(everyDerivativeIsZero(distance));

  const Minimization::InternalCoordinate cosine = Minimization::cosineAngleInternalCoordinate(b, b, c);
  EXPECT_EQ(cosine.value, 0.0);
  EXPECT_TRUE(everyDerivativeIsZero(cosine));

  const Minimization::InternalCoordinate angle = Minimization::angleInternalCoordinate(c, b, b);
  EXPECT_NEAR(angle.value, 0.5 * std::numbers::pi, 1.0e-15);
  EXPECT_TRUE(everyDerivativeIsZero(angle));

  // 1e-9 rad from the straight angle, within the window of 1e-8
  const double3 a(-1.4, 0.0, 0.0), bent(1.5, 1.5e-9, 0.0);
  const Minimization::InternalCoordinate heldAngle = Minimization::angleInternalCoordinate(a, b, bent);
  const Minimization::InternalCoordinate heldCosine = Minimization::cosineAngleInternalCoordinate(a, b, bent);
  for (std::size_t i = 0; i < 3; ++i)
  {
    for (std::size_t j = 0; j < 3; ++j)
    {
      for (std::size_t row = 0; row < 3; ++row)
      {
        for (std::size_t column = 0; column < 3; ++column)
        {
          const double expected = -1.0e8 * heldCosine.hessian[i][j][row][column];
          EXPECT_NEAR(heldAngle.hessian[i][j][row][column], expected, 1.0e-9 * std::abs(expected) + 1.0e-6)
              << i << j << row << column;
        }
      }
    }
  }
}

// The energy of a bend written in its angle took the angle as an arc cosine, which resolves it to about 1.5e-8 rad
// near 0 and 180 degrees; the gradient takes it from the sine and the cosine together. Close to a straight bend the
// energy was that of another angle than the one the gradient is of: nought, within 1e-8 rad of it, for a harmonic
// bend around 180 degrees.
TEST(INTRAMOLECULAR_POTENTIAL_FIXES, the_energy_of_a_bend_close_to_straight_is_that_of_its_angle)
{
  const double k = 62500.0;
  const BendPotential potential({0, 1, 2}, BendType::Harmonic, {k, 180.0});
  for (const double away : {3.0e-9, 1.0e-8, 4.0e-8, 1.0e-6})
  {
    const double3 a(-1.4 * std::cos(away), 1.4 * std::sin(away), 0.0);
    const double3 b(0.0, 0.0, 0.0);
    const double3 c(1.5, 0.0, 0.0);
    const double expected = 0.5 * k * Units::KelvinToEnergy * away * away;
    EXPECT_NEAR(potential.calculateEnergy(a, b, c, std::nullopt), expected, 1.0e-5 * expected) << away;
    EXPECT_NEAR(std::get<0>(potential.potentialEnergyGradientStrain(a, b, c)), expected, 1.0e-5 * expected) << away;
  }
}

// The smoothed bend-torsion took its dihedral angle as the arc cosine of cos(Phi) with the sign of a triple product,
// and its gradient from the routine that takes it from a sine and a cosine. Within 1.5e-8 rad of cis and trans the
// two angles differ, and with a phase the energy was not the one that the gradient is of.
TEST(INTRAMOLECULAR_POTENTIAL_FIXES, the_smoothed_bend_torsion_energy_is_that_of_its_gradient_routine_close_to_trans)
{
  const BendTorsionPotential potential({0, 1, 2, 3}, BendTorsionType::Smoothed, {1500.0, 3.0, 30.0});
  const double3 a(-0.5, 1.2, 0.0);
  const double3 b(0.0, 0.0, 0.0);
  const double3 c(1.5, 0.0, 0.0);
  for (const double twist : {1.0e-9, -1.0e-9, 4.0e-9, 1.0e-6})
  {
    for (const double side : {-1.0, 1.0})  // trans and cis
    {
      const double3 d(2.0, side * 1.2 * std::cos(twist), 1.2 * std::sin(twist));
      const double energy = potential.calculateEnergy(a, b, c, d);
      const double reference = std::get<0>(potential.potentialEnergyGradientStrain(a, b, c, d));
      ASSERT_GT(std::abs(reference), 1.0e-3);
      EXPECT_NEAR(energy, reference, 1.0e-11 * std::abs(reference)) << "twist " << twist << ", side " << side;
    }
  }
}

// The truncated Vessal form with an exponent below one: its derivative is written with theta^(p_2 - 1) taken out,
// which at a bend of nought is one over nought, times a bracket that is nought there for p_2 = 0. The gradient and
// the strain derivative were not numbers for two arms that lie on each other.
TEST(INTRAMOLECULAR_POTENTIAL_FIXES, the_truncated_vessal_gradient_at_a_bend_of_nought_is_finite)
{
  for (const double exponent : {0.0, 0.5})
  {
    const BondBendPotential potential({0, 1, 2}, BondBendType::TruncatedVessal, {60000.0, 109.5, exponent, 2.6});
    const auto [energy, gradient, strain] =
        potential.potentialEnergyGradientStrain(double3(1.4, 0.0, 0.0), double3(0.0, 0.0, 0.0), double3(1.5, 0.0, 0.0));
    EXPECT_TRUE(everyEntryIsFinite(energy, gradient, strain)) << exponent;
    EXPECT_NEAR(energy,
                potential.calculateEnergy(double3(1.4, 0.0, 0.0), double3(0.0, 0.0, 0.0), double3(1.5, 0.0, 0.0)),
                1.0e-12 * std::abs(energy))
        << exponent;
  }
}

namespace
{
// Four atoms with the central bond along x: the end atoms at 'arm' along the axis, and off it by 'offset', the first
// along y and the last along z, which is a dihedral of +90 degrees.
std::array<double3, 4> fourAtoms(double armA, double offsetA, double centralBond, double armD, double offsetD)
{
  return {double3(armA, offsetA, 0.0), double3(0.0, 0.0, 0.0), double3(centralBond, 0.0, 0.0),
          double3(centralBond + armD, 0.0, offsetD)};
}

// The same atoms in other orientations and places. Of three atoms on a line only the rounding of the coordinates is
// left off the axis, in any direction; the first one is the line along x, where it is an exact zero.
std::vector<std::array<double3, 4>> orientations(const std::array<double3, 4>& positions)
{
  std::vector<std::array<double3, 4>> result{positions};
  for (std::size_t i = 1; i != 12; ++i)
  {
    const double k = static_cast<double>(i);
    const double3 x = double3(std::sin(1.3 * k), std::cos(2.1 * k), 0.3 + std::sin(0.7 * k)).normalized();
    const double3 y = double3::cross(double3(0.2, -0.5, 0.8), x).normalized();
    const double3 z = double3::cross(x, y);
    const double3 shift(3.7 * k, 21.3 - 2.9 * k, 0.1 * k);
    std::array<double3, 4> moved{};
    for (std::size_t a = 0; a != 4; ++a)
    {
      moved[a] = shift + positions[a].x * x + positions[a].y * y + positions[a].z * z;
    }
    result.push_back(moved);
  }
  return result;
}
}  // namespace

// Three atoms of a torsion on a line (a nitrile, an alkyne, a chain stretched straight), or its central atoms on one
// point, have no dihedral angle, and the potentials take cos(phi) = 0. The gradient did, but the energy of Monte Carlo
// was that of the angle between two rounding errors, another one after every rotation and translation, and so was
// that of every routine for the forms in phi. It is the energy of an angle of 90 degrees in each of them.
TEST(INTRAMOLECULAR_POTENTIAL_FIXES, a_torsion_without_an_angle_has_one_energy_in_every_orientation_and_routine)
{
  const std::vector<std::pair<TorsionType, std::vector<double>>> forms{
      {TorsionType::Fixed, {}},
      {TorsionType::Harmonic, {500.0, 25.0}},
      {TorsionType::HarmonicCosine, {500.0, 25.0}},
      {TorsionType::ThreeCosine, {100.0, -250.0, 700.0}},
      {TorsionType::RyckaertBellemans, {100.0, -250.0, 700.0, 30.0, -60.0, 90.0}},
      {TorsionType::TraPPE, {40.0, 100.0, -250.0, 700.0}},
      {TorsionType::TraPPE_Extended, {40.0, 100.0, -250.0, 700.0, 30.0}},
      {TorsionType::ModifiedTraPPE, {40.0, 100.0, -250.0, 700.0, 30.0}},
      {TorsionType::CVFF, {800.0, 2.0, 35.0}},
      {TorsionType::CFF, {100.0, -250.0, 700.0}},
      {TorsionType::CFF2, {100.0, -250.0, 700.0}},
      {TorsionType::OPLS, {40.0, 100.0, -250.0, 700.0}},
      {TorsionType::MM3, {1.0, -2.5, 0.7}},
      {TorsionType::FourierSeries, {100.0, -250.0, 700.0, 30.0, -60.0, 90.0}},
      {TorsionType::FourierSeries2, {100.0, -250.0, 700.0, 30.0, -60.0, 90.0}},
      {TorsionType::CVFFBlocked, {800.0, 2.0, 35.0, -360.0, 360.0}},
      {TorsionType::Polynomial, {100.0, -250.0, 700.0, 30.0, -60.0, 90.0}}};
  const std::array<double3, 4> rightAngle = fourAtoms(-0.5, 1.4, 1.5, 0.6, 1.2);
  ASSERT_NEAR(Potentials::dihedralAngle(rightAngle[0], rightAngle[1], rightAngle[2], rightAngle[3]),
              0.5 * std::numbers::pi, 1.0e-12);

  for (const auto& [type, parameters] : forms)
  {
    const TorsionPotential torsion({0, 1, 2, 3}, type, parameters);
    const double expected = torsion.calculateEnergy(rightAngle[0], rightAngle[1], rightAngle[2], rightAngle[3]);
    const double tolerance = 1.0e-10 * std::max(1.0, std::abs(expected));
    for (const auto& degenerate :
         {fourAtoms(-1.4, 0.0, 1.5, 0.6, 1.2), fourAtoms(-0.5, 1.4, 1.5, 1.3, 0.0), fourAtoms(-1.4, 0.0, 1.5, 1.3, 0.0),
          fourAtoms(-0.5, 1.4, 0.0, 0.6, 1.2), fourAtoms(-0.5, 1.4, 1.0e-11, 0.6, 1.2)})
    {
      for (const auto& [a, b, c, d] : orientations(degenerate))
      {
        const std::string where = std::format("type {}, atoms at {} {} {}, {} {} {}", static_cast<std::size_t>(type),
                                              a.x, a.y, a.z, d.x, d.y, d.z);
        EXPECT_NEAR(torsion.calculateEnergy(a, b, c, d), expected, tolerance) << where;
        const auto [energy, gradient, strain] = torsion.potentialEnergyGradientStrain(a, b, c, d);
        EXPECT_NEAR(energy, expected, tolerance) << where;
        const auto [hessianEnergy, hessianGradient, hessianStrain, geometry] =
            Potentials::Internal::torsionPotentialEnergyGradientHessianStrain(type, torsion.parameters, a, b, c, d);
        EXPECT_NEAR(hessianEnergy, expected, tolerance) << where;
        for (std::size_t k = 0; k != 4; ++k)
        {
          EXPECT_EQ(gradient[k].length_squared(), 0.0) << where;
          EXPECT_EQ(hessianGradient[k].length_squared(), 0.0) << where;
        }
      }
    }
  }
}

// The two internal coordinates of the minimizer, the cosine of the dihedral and the dihedral itself, are of one angle.
TEST(INTRAMOLECULAR_POTENTIAL_FIXES, the_internal_coordinates_of_a_dihedral_without_an_angle_agree)
{
  for (const auto& degenerate : {fourAtoms(-1.4, 0.0, 1.5, 0.6, 1.2), fourAtoms(-0.5, 1.4, 1.5, 1.3, 0.0),
                                 fourAtoms(-0.5, 1.4, 0.0, 0.6, 1.2)})
  {
    for (const auto& [a, b, c, d] : orientations(degenerate))
    {
      const Minimization::InternalCoordinate angle = Minimization::dihedralAngleInternalCoordinate(a, b, c, d);
      const Minimization::InternalCoordinate cosine = Minimization::dihedralInternalCoordinate(a, b, c, d);
      EXPECT_NEAR(angle.value, 0.5 * std::numbers::pi, 1.0e-14);
      EXPECT_NEAR(std::cos(angle.value), cosine.value, 1.0e-14);
      EXPECT_NEAR(Potentials::dihedralAngle(a, b, c, d), angle.value, 1.0e-14);
    }
  }
}

// The same for the bend-torsion and the bond-torsion terms: with cos(phi) = 0 they have the energy of the geometry
// with that end atom a little off the line, at a dihedral of 90 degrees. (An arm that is folded back onto the central
// bond has no dihedral either, and the smoothed bend-torsion terms do not vanish there.) The gradient routine took the
// cosine of the rounding as well, and only left out its derivative: the forces on the bends were those of any angle.
TEST(INTRAMOLECULAR_POTENTIAL_FIXES, a_bend_torsion_and_a_bond_torsion_without_an_angle_have_one_energy)
{
  const auto check = [](const auto& term, const std::array<double3, 4>& degenerate,
                        const std::array<double3, 4>& slightlyOff, const std::string& name)
  {
    const auto& [e, f, g, h] = slightlyOff;
    const double expected = term.calculateEnergy(e, f, g, h);
    const double tolerance = 1.0e-4 * std::max(1.0, std::abs(expected));
    const auto reference =
        term.potentialEnergyGradientStrain(degenerate[0], degenerate[1], degenerate[2], degenerate[3]);
    for (const auto& [a, b, c, d] : orientations(degenerate))
    {
      const double energy = term.calculateEnergy(a, b, c, d);
      EXPECT_NEAR(energy, expected, tolerance) << name;
      const auto [gradientEnergy, gradient, strain] = term.potentialEnergyGradientStrain(a, b, c, d);
      EXPECT_NEAR(gradientEnergy, energy, 1.0e-7 * std::max(1.0, std::abs(expected))) << name;
      double3 net{};
      for (std::size_t k = 0; k != 4; ++k)
      {
        net += gradient[k];
        const double length = std::get<1>(reference)[k].length();
        EXPECT_NEAR(gradient[k].length(), length, 1.0e-5 * std::max(1.0, length)) << name << ", atom " << k;
      }
      EXPECT_LT(net.length(), 1.0e-9) << name;
    }
  };

  const double off = 1.0e-6;
  // the last arm straight; the first one at a bend of 174 degrees, within the smoothing of the Nicholas form
  const std::array<double3, 4> straight = fourAtoms(-1.4, 0.15, 1.5, 1.3, 0.0);
  const std::array<double3, 4> nearlyStraight = fourAtoms(-1.4, 0.15, 1.5, 1.3, off);
  // the first arm on the central bond
  const std::array<double3, 4> folded = fourAtoms(1.4, 0.0, 1.5, 0.6, 1.2);
  const std::array<double3, 4> nearlyFolded = fourAtoms(1.4, off, 1.5, 0.6, 1.2);

  const std::vector<std::pair<BendTorsionType, std::vector<double>>> forms{
      {BendTorsionType::Smoothed, {1500.0, 2.0, 30.0}},
      {BendTorsionType::SmoothedThreeCosine, {100.0, -250.0, 700.0}},
      {BendTorsionType::Nicholas, {100.0, -250.0, 700.0}},
      {BendTorsionType::CFF, {700.0, 110.0, 112.0}},
      {BendTorsionType::SmoothedCFF, {100.0, -250.0, 700.0}},
      {BendTorsionType::SmoothedCFF2, {100.0, -250.0, 700.0}},
      {BendTorsionType::SmoothedCFF3, {700.0, 110.0, 112.0}},
      {BendTorsionType::CVFF, {700.0, 110.0, 112.0}}};
  for (const auto& [type, parameters] : forms)
  {
    const BendTorsionPotential term({0, 1, 2, 3}, type, parameters);
    const std::string name = std::format("bend-torsion type {}", static_cast<std::size_t>(type));
    check(term, straight, nearlyStraight, name + ", straight");
    check(term, folded, nearlyFolded, name + ", folded");
  }

  const BondTorsionPotential bondTorsion({0, 1, 2, 3}, BondTorsionType::MM3, {5.0, -3.0, 7.0, 1.4});
  check(bondTorsion, straight, nearlyStraight, "bond-torsion, straight");
  check(bondTorsion, folded, nearlyFolded, "bond-torsion, folded");
  // no central bond: held at 1e-10 Angstrom, with the force of the stretch and none of a dihedral
  check(bondTorsion, fourAtoms(-0.5, 1.4, 0.0, 0.6, 1.2), fourAtoms(-0.5, 1.4, 1.0e-9, 0.6, 1.2),
        "bond-torsion, no bond");
  for (const double length : {1.0e-10, 1.0e-11, 1.0e-13})
  {
    const auto [a, b, c, d] = fourAtoms(-0.5, 0.7, length, 0.6, 1.2);
    const auto gradient = std::get<1>(bondTorsion.potentialEnergyGradientStrain(a, b, c, d));
    for (const double3& g : gradient) EXPECT_LT(g.length(), 1.0e6) << "central bond " << length;
  }
}
