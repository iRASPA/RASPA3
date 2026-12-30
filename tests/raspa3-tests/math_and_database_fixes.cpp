#include <gtest/gtest.h>

import std;

import int3;
import double3;
import double3x3;
import float4;
import finite_value;
import atom;
import pseudo_atom;
import vdwparameters;
import forcefield;
import framework;
import component;
import system;
import simulationbox;
import energy_status;
import skcell;
import skboundingbox;
import cubic;
import special_functions;
import nasa_polynomials;
import charge_equilibration_wilmer_snurr;
import interactions_polarization_derivatives;

// (the tests are compiled with -ffast-math, under which a NaN can pass EXPECT_NEAR: values that could be one are
// checked with 'isFiniteValue' first)

TEST(MATH_AND_DATABASE_FIXES, periodic_charge_equilibration_takes_the_nearest_image_in_a_skewed_cell)
{
  // A hexagonal cell (a = b = 10, gamma = 120 degrees) with the second atom at the fractional position
  // (0.45, 0.55, 0): 5.07 A from the first, and that is the nearest image. Rounding the fractional difference
  // gives (0.45, -0.45, 0) instead, 7.79 A, so the charges were those of another pair. The nearest image makes
  // them the charges of the pair itself, and the same in the cell with gamma = 60 degrees (a and a + b), which
  // describes the same lattice.
  ForceField forceField({{"Zn", true, 100.0, 0.0, 0.0, 30, false}, {"O", true, 16.0, 0.0, 0.0, 8, false}},
                        {{20.0, 3.0}, {50.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0,
                        false, false, true);
  forceField.pseudoAtoms[0].oxidationState = 2;

  const double rightAngle = std::numbers::pi / 2.0;
  const SimulationBox obtuse(10.0, 10.0, 20.0, rightAngle, rightAngle, 2.0 * std::numbers::pi / 3.0);
  const SimulationBox acute(10.0, 10.0, 20.0, rightAngle, rightAngle, std::numbers::pi / 3.0);
  const double3 position = obtuse.cell * double3(0.45, 0.55, 0.0);
  ASSERT_NEAR(position.length(), 5.0744, 1e-3);

  const auto charges = [&](const SimulationBox& box, ChargeEquilibration::Type type)
  {
    std::vector<Atom> atoms{Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false),
                            Atom(position, 0.0, 1.0, 0, 1, 0, false, false)};
    ChargeEquilibration::computeChargeEquilibration(forceField, box, atoms, type);
    return std::pair{atoms[0].charge, atoms[1].charge};
  };
  const auto pairItself = charges(obtuse, ChargeEquilibration::Type::NonPeriodic);
  const auto inObtuseCell = charges(obtuse, ChargeEquilibration::Type::Periodic);
  const auto inAcuteCell = charges(acute, ChargeEquilibration::Type::Periodic);

  for (const auto& pair : {pairItself, inObtuseCell, inAcuteCell})
  {
    ASSERT_TRUE(isFiniteValue(pair.first));
    ASSERT_TRUE(isFiniteValue(pair.second));
  }
  EXPECT_GT(std::abs(pairItself.first), 1e-3);
  EXPECT_NEAR(pairItself.first + pairItself.second, 0.0, 1e-9);
  EXPECT_NEAR(inObtuseCell.first, pairItself.first, 1e-10);
  EXPECT_NEAR(inObtuseCell.second, pairItself.second, 1e-10);
  EXPECT_NEAR(inAcuteCell.first, inObtuseCell.first, 1e-10);
  EXPECT_NEAR(inAcuteCell.second, inObtuseCell.second, 1e-10);
}

TEST(MATH_AND_DATABASE_FIXES, ideal_gas_database_holds_no_records_of_solids)
{
  // three solids were in the database of the ideal gas, each with a second set of coefficients of zeros that gave
  // H = S = G = 0 above the cross-over temperature
  EXPECT_FALSE(NASAPolynomials::contains("beta HMX  198-54"));
  EXPECT_FALSE(NASAPolynomials::contains("TNT    Solid Yin"));
  EXPECT_FALSE(NASAPolynomials::contains("Tetryl Solid Yin"));

  // the gas of each is still there, and 'Tetryl' is no longer ambiguous
  for (const std::string_view name : {"C4H8N8O8 HMX", "C7H5(NO2)3 (TNT)", "C7H5N5O8 Tetryl", "Tetryl"})
  {
    ASSERT_TRUE(NASAPolynomials::contains(name)) << name;
    const double logPartitionFunction = NASAPolynomials::logPartitionFunction(name, 400.0);
    EXPECT_TRUE(isFiniteValue(logPartitionFunction)) << name;
    EXPECT_LT(std::abs(logPartitionFunction), 1.0e6) << name;
    EXPECT_NE(logPartitionFunction, 0.0) << name;
  }
  EXPECT_EQ(NASAPolynomials::logPartitionFunction("Tetryl", 400.0),
            NASAPolynomials::logPartitionFunction("C7H5N5O8 Tetryl", 400.0));
  EXPECT_GT(NASAPolynomials::availableSpecies().size(), 1900uz);
}

TEST(MATH_AND_DATABASE_FIXES, hypergeometric2F1_near_one_with_a_series_beyond_the_range)
{
  // Next to z = 1 the function is the sum of two series, each with a ratio of gamma functions in front. With b and
  // c of 1e9 the second series is beyond the range of a double (its ratio is far below it) while the ratio of the
  // first is ordinary: the product was inf * 0. The references are from the terminating series that Pfaff's
  // transformation gives, summed in 120 digits. With c = 1e9 the rounding of c - a - b in the logarithms of the
  // gamma functions leaves about six digits.
  struct Case
  {
    double a, b, c, z, reference, tolerance;
  };
  for (const Case& test : {Case{5.3, 1.0e9 + 500.0, 1.0e9, 0.99999, 4.14976529390653355e+26, 2.0e-5},
                           Case{5.3, 1.0e8 + 400.0, 1.0e8, 0.99999, 4.65425658197625624e+27, 2.0e-6},
                           Case{5.3, 1.0e7 + 300.0, 1.0e7, 0.99999, 5.74404108350079744e+92, 2.0e-6}})
  {
    const double value = hypergeometric2F1(test.a, test.b, test.c, test.z);
    EXPECT_TRUE(isFiniteValue(value)) << test.b;
    EXPECT_NEAR(value / test.reference, 1.0, test.tolerance) << test.b;
    const double swapped = hypergeometric2F1(test.b, test.a, test.c, test.z);
    EXPECT_TRUE(isFiniteValue(swapped)) << test.b;
    EXPECT_NEAR(swapped / test.reference, 1.0, test.tolerance) << test.b;
  }
}

TEST(MATH_AND_DATABASE_FIXES, hypergeometric2F1_polynomial_at_one_of_high_degree)
{
  // 2F1(-m, q; c; 1) = (c - q)_m / (c)_m. As a running product it left the range of a double on the way to a
  // value within it (the first two: past 1e451 and past 1e-458), and took one step per unit of the degree, which
  // for a degree of 2^60 does not end. The references are the exact products in rational arithmetic; the last is
  // Gamma(2) / (Gamma(3/2) sqrt(m)).
  struct Case
  {
    double m, q, c, reference;
  };
  for (const Case& test : {Case{1600.0, 1500.25, 0.5, 6.90083853417492615e-163},
                           Case{1200.0, -800.25, -1000.5, 4.22392084363222564e-02},
                           Case{4000.0, -0.5, 2.0, 4.75870493964564574e+01},
                           Case{2500.0, 3.5, -3000.25, 5.21455278091872970e+02},
                           Case{2000001.0, 0.5, 2.0, 7.97884111993175482e-04},
                           Case{3000000.0, -2.5, -7.25, -1.46614940993730125e+14},
                           Case{2000000.0, 2.25, -2500000.5, 3.73834335469539241e+01},
                           Case{0x1p+60, 0.5, 2.0, 1.05088499104186199e-09}})
  {
    const double value = hypergeometric2F1(-test.m, test.q, test.c, 1.0);
    EXPECT_TRUE(isFiniteValue(value)) << test.m;
    EXPECT_NEAR(value / test.reference, 1.0, 1.0e-12) << test.m;
    const double swapped = hypergeometric2F1(test.q, -test.m, test.c, 1.0);
    EXPECT_TRUE(isFiniteValue(swapped)) << test.m;
    EXPECT_NEAR(swapped / test.reference, 1.0, 1.0e-12) << test.m;
  }

  // short products are as they were
  EXPECT_NEAR(hypergeometric2F1(-3.0, 0.5, 2.0, 1.0), (1.5 * 2.5 * 3.5) / (2.0 * 3.0 * 4.0), 1.0e-15);
  EXPECT_EQ(hypergeometric2F1(-3.0, 3.5, 2.5, 1.0), 0.0);  // (-1)(0)(1): a factor c - q + k that is zero
}

TEST(MATH_AND_DATABASE_FIXES, cubic_with_an_outer_root_beyond_the_range_of_a_double)
{
  // 1e-220 x^3 - 1e100 x^2 + 1e-100 = 0 has the roots -1e-100, 1e-100 and 1e320. The third is not a double: it
  // came back as an infinity, and the exponent of that infinity then shifted the other two to zero.
  const auto solve = [](std::array<double, 4> coefficients)
  {
    std::array<double, 3> roots{};
    int count = -1;
    cubic(coefficients.data(), roots.data(), &count);
    return std::pair{count, roots};
  };

  {
    const auto [count, roots] = solve({1.0e-100, 0.0, -1.0e100, 1.0e-220});
    ASSERT_EQ(count, 2);
    EXPECT_TRUE(isFiniteValue(roots[0]) && isFiniteValue(roots[1]));
    EXPECT_NEAR(roots[0] / -1.0e-100, 1.0, 1.0e-14);
    EXPECT_NEAR(roots[1] / 1.0e-100, 1.0, 1.0e-14);
  }
  {
    // with a linear term: the inner roots are those of 1e100 x^2 + 1e10 x - 2e-90
    const auto [count, roots] = solve({-2.0e-90, 1.0e10, 1.0e100, 1.0e-220});
    ASSERT_EQ(count, 2);
    EXPECT_TRUE(isFiniteValue(roots[0]) && isFiniteValue(roots[1]));
    const double discriminant = std::sqrt(1.0e20 + 8.0e10);
    EXPECT_NEAR(roots[0] / ((-1.0e10 - discriminant) / 2.0e100), 1.0, 1.0e-13);
    EXPECT_NEAR(roots[1] / (-4.0e-90 / (-1.0e10 - discriminant)), 1.0, 1.0e-13);
  }
  {
    // the inner pair complex: the only real root is the one that cannot be given
    const auto [count, roots] = solve({1.0e-100, 0.0, 1.0e100, 1.0e-220});
    EXPECT_EQ(count, 0);
  }
  {
    // the outer root within the range: three roots as before
    const auto [count, roots] = solve({1.0e-100, 0.0, -1.0e100, 1.0e-200});
    ASSERT_EQ(count, 3);
    EXPECT_TRUE(isFiniteValue(roots[0]) && isFiniteValue(roots[1]) && isFiniteValue(roots[2]));
    EXPECT_NEAR(roots[0] / -1.0e-100, 1.0, 1.0e-14);
    EXPECT_NEAR(roots[1] / 1.0e-100, 1.0, 1.0e-14);
    EXPECT_NEAR(roots[2] / 1.0e300, 1.0, 1.0e-14);
  }
}

TEST(MATH_AND_DATABASE_FIXES, cell_with_an_inverted_replica_range_has_no_replicas)
{
  // A maximum replica below the minimum is no replica. The counts were 'maximum - minimum + 1' as they came: -1
  // along a and -2 along c here, a total of (-1)(2)(-2) = 4 replicas for the none that are drawn, and a full cell
  // with its a and c axes reversed.
  const double rightAngle = std::numbers::pi / 2.0;
  SKCell cell(10.0, 11.0, 12.0, rightAngle, rightAngle, rightAngle);
  cell.setMaximumReplicas(int3(-2, 1, -3));

  EXPECT_EQ(cell.totalNumberOfReplicas(), 0);
  const int3 counts = cell.numberOfReplicas();
  EXPECT_EQ(counts.x, 0);
  EXPECT_EQ(counts.y, 2);
  EXPECT_EQ(counts.z, 0);
  EXPECT_EQ(cell.renderTranslationVectors().size(), 0uz);

  // the full cell keeps the unit cell along an axis without replicas, as 'setBox' divides it
  const double3x3 box = cell.box();
  EXPECT_NEAR(box.ax, 10.0, 1e-12);
  EXPECT_NEAR(box.by, 22.0, 1e-12);
  EXPECT_NEAR(box.cz, 12.0, 1e-12);
  const SKBoundingBox boundingBox = cell.boundingBox();
  EXPECT_NEAR(boundingBox.minimum().x, 0.0, 1e-12);
  EXPECT_NEAR(boundingBox.maximum().x, 10.0, 1e-12);
  EXPECT_NEAR(boundingBox.maximum().y, 22.0, 1e-12);
  EXPECT_NEAR(boundingBox.maximum().z, 12.0, 1e-12);

  const std::shared_ptr<SKCell> superCell = cell.superCell();
  EXPECT_NEAR(superCell->unitCell().ax, 10.0, 1e-12);
  EXPECT_NEAR(superCell->unitCell().by, 22.0, 1e-12);
  EXPECT_NEAR(superCell->unitCell().cz, 12.0, 1e-12);
  const SKCell fromRange(cell, int3(0, 0, 0), int3(-2, 1, -3));
  EXPECT_NEAR(fromRange.unitCell().ax, 10.0, 1e-12);
  EXPECT_NEAR(fromRange.unitCell().by, 22.0, 1e-12);
  EXPECT_NEAR(fromRange.unitCell().cz, 12.0, 1e-12);

  // a range that is not inverted is as it was
  cell.setMinimumReplicas(int3(-1, 0, 0));
  cell.setMaximumReplicas(int3(0, 2, 3));
  EXPECT_EQ(cell.totalNumberOfReplicas(), 24);
  EXPECT_EQ(cell.renderTranslationVectors().size(), 24uz);
  EXPECT_NEAR(cell.box().ax, 20.0, 1e-12);
  EXPECT_NEAR(cell.box().by, 33.0, 1e-12);
  EXPECT_NEAR(cell.box().cz, 48.0, 1e-12);
  EXPECT_NEAR(cell.boundingBox().minimum().x, -10.0, 1e-12);
  EXPECT_NEAR(cell.boundingBox().maximum().x, 10.0, 1e-12);
  EXPECT_NEAR(cell.boundingBox().maximum().z, 48.0, 1e-12);
}

TEST(MATH_AND_DATABASE_FIXES, polarization_strain_of_one_sided_generators_matches_the_molecular_pressure)
{
  // A generator with a single element, B = e_i e_j^T, moves one coordinate. The reciprocal vectors go with the
  // inverse transpose of the deformation, so that their derivative is -B^T k; with -B k the off-diagonal
  // derivatives of the reciprocal part were those of the transposed generator. The strain tensor that the
  // molecular pressure gathers by itself (not symmetrized) has the nine derivatives one by one.
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  forceField.useCharge = true;
  forceField.computePolarization = true;
  forceField.omitInterPolarization = false;
  forceField.omitInterInteractions = false;

  Framework framework = Framework::makeITQ29(forceField, int3(2, 2, 2));
  Component component = Component::makeCO2(forceField, 0, true);
  System system = System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {framework}, {component}, {}, {10}, 5);
  system.precomputeTotalRigidEnergy();

  const std::size_t numberOfFrameworkAtoms = system.spanOfFrameworkAtoms().size();
  const std::size_t numberOfMoleculeAtoms = system.spanOfMoleculeAtoms().size();
  std::vector<std::uint8_t> movable(numberOfFrameworkAtoms + numberOfMoleculeAtoms, 0);
  for (std::size_t atom = 0; atom < numberOfMoleculeAtoms; ++atom) movable[numberOfFrameworkAtoms + atom] = 1;

  std::array<double3x3, 9> bases{};
  for (std::size_t i = 0; i < bases.size(); ++i) bases[i].mm[i / 3][i % 3] = 1.0;
  const Interactions::PolarizationDerivatives reference =
      Interactions::computePolarizationDerivatives(system, movable, bases, false, true);

  const std::pair<EnergyStatus, double3x3> withPolarization = system.computeMolecularPressure(false);
  System systemWithoutPolarization = system;
  systemWithoutPolarization.forceField.computePolarization = false;
  const std::pair<EnergyStatus, double3x3> withoutPolarization =
      systemWithoutPolarization.computeMolecularPressure(false);

  double asymmetry = 0.0;
  for (std::size_t i = 0; i < bases.size(); ++i)
  {
    const double gathered = withPolarization.second.mm[i / 3][i % 3] - withoutPolarization.second.mm[i / 3][i % 3];
    ASSERT_TRUE(isFiniteValue(gathered) && isFiniteValue(reference.cellGradient[i])) << "generator " << i;
    EXPECT_NEAR(gathered, -reference.cellGradient[i],
                1e-8 * std::max({1.0, std::abs(gathered), std::abs(reference.cellGradient[i])}))
        << "generator " << i;
    asymmetry = std::max(asymmetry, std::abs(reference.cellGradient[i] - reference.cellGradient[3 * (i % 3) + i / 3]));
  }
  // (the test sees the transposition only if the tensor is not symmetric)
  EXPECT_GT(asymmetry, 1e-6);
}

TEST(MATH_AND_DATABASE_FIXES, polarization_strain_of_one_sided_generators_is_the_same_with_the_hessian)
{
  // With the guests as sources of the reciprocal field, the gradient to the strain is computed twice: by itself
  // (as the molecular pressure asks for it), and next to the Hessian. The second took the derivative of the
  // reciprocal vectors as -B k, so that for a generator with a single off-diagonal element the two differed
  // (by up to 4.9 here, on values between 0.3 and 23).
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  forceField.useCharge = true;
  forceField.computePolarization = true;
  forceField.omitInterPolarization = false;
  forceField.omitInterInteractions = false;
  forceField.useEwaldGuestPolarization = true;

  Framework framework = Framework::makeITQ29(forceField, int3(2, 2, 2));
  Component component = Component::makeCO2(forceField, 0, true);
  System system = System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {framework}, {component}, {}, {4}, 5);
  system.precomputeTotalRigidEnergy();
  ASSERT_TRUE(system.usesLivePolarization());

  const std::size_t numberOfFrameworkAtoms = system.spanOfFrameworkAtoms().size();
  const std::size_t numberOfMoleculeAtoms = system.spanOfMoleculeAtoms().size();
  std::vector<std::uint8_t> movable(numberOfFrameworkAtoms + numberOfMoleculeAtoms, 0);
  for (std::size_t atom = 0; atom < numberOfMoleculeAtoms; ++atom) movable[numberOfFrameworkAtoms + atom] = 1;

  std::array<double3x3, 9> bases{};
  for (std::size_t i = 0; i < bases.size(); ++i) bases[i].mm[i / 3][i % 3] = 1.0;
  const Interactions::PolarizationDerivatives byItself =
      Interactions::computePolarizationDerivatives(system, movable, bases, false, true);
  const Interactions::PolarizationDerivatives withHessian =
      Interactions::computePolarizationDerivatives(system, movable, bases, true, true);

  double asymmetry = 0.0;
  for (std::size_t i = 0; i < bases.size(); ++i)
  {
    ASSERT_TRUE(isFiniteValue(byItself.cellGradient[i]) && isFiniteValue(withHessian.cellGradient[i]))
        << "generator " << i;
    EXPECT_NEAR(withHessian.cellGradient[i], byItself.cellGradient[i],
                1e-9 * std::max(1.0, std::abs(byItself.cellGradient[i])))
        << "generator " << i;
    asymmetry = std::max(asymmetry, std::abs(byItself.cellGradient[i] - byItself.cellGradient[3 * (i % 3) + i / 3]));
  }
  EXPECT_GT(asymmetry, 1e-3);
}

TEST(MATH_AND_DATABASE_FIXES, hypergeometric2F1_polynomial_of_high_degree_with_a_large_or_a_tiny_parameter)
{
  // 2F1(-m, q; c; 1) = (c - q)_m / (c)_m beyond a degree of a million, where the symbols are written with gamma
  // functions. With a large positive c the two gamma functions of the rest, Gamma(c) / Gamma(c - q), were taken one
  // by one: for c = 1e18 their logarithms are one number, and the value lacked the factor c^q (1e-18 for q = 1,
  // where the value is (c - 1) / (c + m - 1)). The references are (c / (c + m))^q, which holds to 1 / c.
  struct Case
  {
    double m, q, c, reference;
  };
  for (const Case& test : {Case{2.0e6, 1.0, 1.0e18, 1.0 - 2.0e-12}, Case{2.0e6, 0.5, 1.0e15, std::exp(-0.5 * std::log1p(2.0e-9))},
                           Case{3.0e6, -2.5, 1.0e12, std::exp(2.5 * std::log1p(3.0e-6))},
                           Case{2.0e6, 1.0, 1.0e110, 1.0}})
  {
    const double value = hypergeometric2F1(-test.m, test.q, test.c, 1.0);
    ASSERT_TRUE(isFiniteValue(value)) << test.c;
    EXPECT_NEAR(value / test.reference, 1.0, 1.0e-11) << test.c;
  }

  // A parameter between -2^-53 and 0: 1 - x - j, the argument of a gamma function of the symbol, was (1 - x) - j,
  // nought, and the symbol with it. (-1e-20)_m / (1e-20)_m is -1 to twenty digits, and (1/2)_m / (-1e-20)_m is
  // -1e20 Gamma(m + 1/2) / (Gamma(1/2) Gamma(m)).
  {
    const double value = hypergeometric2F1(-2.0e6, 2.0e-20, 1.0e-20, 1.0);
    ASSERT_TRUE(isFiniteValue(value));
    EXPECT_NEAR(value, -1.0, 1.0e-11);
  }
  {
    const double m = 2.0e6;
    const double reference =
        -1.0e20 * std::sqrt(m) * (1.0 - 1.0 / (8.0 * m) + 1.0 / (128.0 * m * m)) / std::sqrt(std::numbers::pi);
    const double value = hypergeometric2F1(-m, -0.5, -1.0e-20, 1.0);
    ASSERT_TRUE(isFiniteValue(value));
    EXPECT_NEAR(value / reference, 1.0, 1.0e-11);
  }
}

TEST(MATH_AND_DATABASE_FIXES, cubic_with_an_outer_root_beyond_the_range_and_a_large_linear_coefficient)
{
  // 1e-200 x^3 - 1e250 x^2 + 1e200 x + 1e-50 = 0 has the roots -1e-250, 1e-50 and 1e450. The power of two that
  // scales the quadratic of the two inner roots was bounded by the linear coefficient alone, not by that
  // coefficient over the outer root: the constant term fell below the smallest number, and the root -1e-250 was
  // given as zero.
  std::array<double, 4> coefficients{1.0e-50, 1.0e200, -1.0e250, 1.0e-200};
  std::array<double, 3> roots{};
  int count = -1;
  cubic(coefficients.data(), roots.data(), &count);
  ASSERT_EQ(count, 2);
  ASSERT_TRUE(isFiniteValue(roots[0]) && isFiniteValue(roots[1]));
  EXPECT_NEAR(roots[0] / -1.0e-250, 1.0, 1.0e-13);
  EXPECT_NEAR(roots[1] / 1.0e-50, 1.0, 1.0e-13);
}

TEST(MATH_AND_DATABASE_FIXES, polarization_strain_hessian_of_a_rotation_of_atoms_is_nought)
{
  // With single atoms as guests every position goes with the deformation, and the polarization energy does not
  // change under a rotation of the cell with its contents: along exp(s A), with A antisymmetric, the first and the
  // second derivative are nought. A is the difference of two generators with a single element, so that the second
  // derivative is H(ij, ij) - H(ij, ji) - H(ji, ij) + H(ji, ji). The second derivative of the reciprocal weight
  // held k . C^T k twice where it is B_a^T k . B_b^T k + k . C^T k: the same for symmetric generators, and for a
  // rotation, where the two cancel, a term that is not there.
  for (const bool guestsAreSources : {false, true})
  {
    ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
    forceField.useCharge = true;
    forceField.computePolarization = true;
    forceField.omitInterPolarization = false;
    forceField.omitInterInteractions = false;
    forceField.useEwaldGuestPolarization = guestsAreSources;

    const std::size_t carbon = forceField.findPseudoAtom("C_co2").value();
    const std::size_t oxygen = forceField.findPseudoAtom("O_co2").value();
    Framework framework = Framework::makeITQ29(forceField, int3(2, 2, 2));
    Component cation = Component::makeIon(forceField, 0, "cation", carbon, 0.5);
    Component anion = Component::makeIon(forceField, 1, "anion", oxygen, -0.5);
    System system =
        System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {framework}, {cation, anion}, {}, {4, 4}, 5);
    system.precomputeTotalRigidEnergy();

    const std::size_t numberOfFrameworkAtoms = system.spanOfFrameworkAtoms().size();
    const std::size_t numberOfMoleculeAtoms = system.spanOfMoleculeAtoms().size();
    ASSERT_EQ(numberOfMoleculeAtoms, 8uz);
    std::vector<std::uint8_t> movable(numberOfFrameworkAtoms + numberOfMoleculeAtoms, 0);
    for (std::size_t atom = 0; atom < numberOfMoleculeAtoms; ++atom) movable[numberOfFrameworkAtoms + atom] = 1;

    std::array<double3x3, 9> bases{};
    for (std::size_t i = 0; i < bases.size(); ++i) bases[i].mm[i / 3][i % 3] = 1.0;
    const Interactions::PolarizationDerivatives derivatives =
        Interactions::computePolarizationDerivatives(system, movable, bases, true, false);
    ASSERT_EQ(derivatives.strainStrain.size(), 81uz);
    ASSERT_EQ(derivatives.cellGradient.size(), 9uz);

    for (const auto& [p, q] : {std::pair{0uz, 1uz}, std::pair{0uz, 2uz}, std::pair{1uz, 2uz}})
    {
      const std::size_t i = 3 * p + q;
      const std::size_t j = 3 * q + p;
      const double ii = derivatives.strainStrain[9 * i + i];
      const double ij = derivatives.strainStrain[9 * i + j];
      const double ji = derivatives.strainStrain[9 * j + i];
      const double jj = derivatives.strainStrain[9 * j + j];
      ASSERT_TRUE(isFiniteValue(ii) && isFiniteValue(ij) && isFiniteValue(ji) && isFiniteValue(jj)) << p << q;
      const double scale = std::abs(ii) + std::abs(ij) + std::abs(ji) + std::abs(jj);
      ASSERT_GT(scale, 1.0e-6) << p << q << " " << guestsAreSources;
      EXPECT_LT(std::abs(ii - ij - ji + jj), 1.0e-8 * scale)
          << p << q << " " << guestsAreSources << ": " << ii << " " << ij << " " << ji << " " << jj;
      const double gi = derivatives.cellGradient[i];
      const double gj = derivatives.cellGradient[j];
      EXPECT_LT(std::abs(gi - gj), 1.0e-8 * std::max(1.0, std::abs(gi) + std::abs(gj))) << p << q;
    }
  }
}

TEST(MATH_AND_DATABASE_FIXES, hypergeometric2F1_logarithmic_form_with_a_gamma_ratio_below_the_range)
{
  // c - a - b = 100 exactly, so the logarithmic form of the connection formula is the one that is taken. The ratio
  // of gamma functions of its finite sum is 1e-347 here, below the range of a double, and the sum it multiplies
  // large: their product is the larger of the two parts of the result. A ratio of nought was taken for that of a
  // pole and the sum left out, and what came out was the logarithmic sum alone, 4.8e-307 for a value of -9.5e-308
  // (and 2.0e-302 for 5.5e-303). The references are the series to four hundred digits.
  struct Case
  {
    double z, reference;
  };
  for (const Case& test : {Case{0.9991, -9.5342066038535791234e-308}, Case{0.999, 5.4694409610054951946e-303},
                           Case{0.99, 9.4896382439109891661e-202}})
  {
    const double value = hypergeometric2F1(-100.5, 100000.5, 100000.0, test.z);
    ASSERT_TRUE(isFiniteValue(value)) << test.z;
    EXPECT_NEAR(value / test.reference, 1.0, 1.0e-8) << test.z;
  }
}

TEST(MATH_AND_DATABASE_FIXES, hypergeometric2F1_of_two_cancelling_terms_beyond_the_range)
{
  // Through Pfaff's transformation this is a power of 1 - z of 1e316 times two terms of the connection formula that
  // cancel to 5e-5 of themselves: each is beyond the range of a double and their sum, -3.8e305, is inside it. The
  // sum was worked out in units of the larger term and multiplied by the exponential of that unit, an infinity,
  // which was refused; no other representation converges here and the result was not a number.
  const double value = hypergeometric2F1(-50.5, -50.5 + 1.0e-5, 10.5, -1.8e6);
  ASSERT_TRUE(isFiniteValue(value));
  EXPECT_NEAR(value / -3.8038065740306441522e+305, 1.0, 1.0e-6);
}
