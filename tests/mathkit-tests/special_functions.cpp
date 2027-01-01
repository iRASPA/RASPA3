#include <gtest/gtest.h>

import std;

import special_functions;
import finite_value;

TEST(special_functions, hypergeometric2F1_handles_overflowing_gamma_products_and_nan)
{
  const double value = hypergeometric2F1(100.0, 100.0, 105.0, 0.6);
  ASSERT_TRUE(isFiniteValue(value));
  EXPECT_NEAR(value / 7.384781515825182e37, 1.0, 1.0e-11);
  // Gauss's formula simplifies to 99/98 here, with both numerator factors larger than 1e150.
  EXPECT_NEAR(hypergeometric2F1(1.0, 1.0, 100.0, 1.0), 99.0 / 98.0, 1.0e-12);
  volatile double z = std::numeric_limits<double>::quiet_NaN();
  const double invalid = hypergeometric2F1(1.0, 1.0, 2.0, z);
  EXPECT_NE(std::to_string(invalid).find("nan"), std::string::npos);
  EXPECT_FALSE(isFiniteValue(hypergeometric2F1(1.0, 1.0, 2.0, 1.5)));
}

// For z < -1 Pfaff's z / (z - 1) is near 1, and its distance from 1 was formed as 1 - z / (z - 1): it lost the digits
// of |z| and was exactly 1 for z below -2^53, where the function came out infinite (for b < a, where Gauss's value at
// 1 of the transformed function is). For b < a it decays as Gamma(c) Gamma(a - b) / (Gamma(a) Gamma(c - b)) (-z)^-b,
// up to a relative 1 / |z|.
TEST(special_functions, hypergeometric2F1_decays_for_large_negative_z)
{
  const double a = 1.5, b = 0.5, c = 2.0;
  const double leading = std::tgamma(c) * std::tgamma(a - b) / (std::tgamma(a) * std::tgamma(c - b));
  for (const double z : {-1.0e6, -1.0e12, -1.0e17, -1.0e20})
  {
    const double expected = leading * std::pow(-z, -b);
    const double value = hypergeometric2F1(a, b, c, z);
    EXPECT_EQ(std::to_string(value).find("inf"), std::string::npos) << z;
    EXPECT_NEAR(value, expected, 1.0e-5 * expected) << z;
  }
}

// A terminating series ends before a pole of c at a negative integer below a: 2F1(-1, 2; -2; z) = 1 + z. For
// |z| <= 1/2 the series was taken first and divided 0 by 0 at that pole.
TEST(special_functions, hypergeometric2F1_terminates_before_a_pole_of_c)
{
  for (const double z : {0.25, -0.4, 0.75, -3.0})
  {
    // (a NaN read off the printed value: the fast-math build folds the comparison of EXPECT_NEAR with one to a pass)
    const double value = hypergeometric2F1(-1.0, 2.0, -2.0, z);
    EXPECT_EQ(std::to_string(value).find("nan"), std::string::npos) << z;
    EXPECT_NEAR(value, 1.0 + z, 1.0e-14) << z;
  }
}

// Reference values from the series summed in exact rational arithmetic. The connection formula in 1 - z has two
// terms of the size of Gamma(c) that cancel for large parameters (2F1(1, 200; 205; 0.8) came out as 4.85e10), and
// the direct series alternates where a parameter is negative and another large (2F1(-3/2, 100; -1/2; -0.4) came out
// as -2064.9): the representation that loses the fewest digits is the one returned.
TEST(special_functions, hypergeometric2F1_takes_the_representation_that_does_not_cancel)
{
  const auto expectRelative = [](double a, double b, double c, double z, double reference, double tolerance)
  {
    EXPECT_NEAR(hypergeometric2F1(a, b, c, z) / reference, 1.0, tolerance) << a << " " << b << " " << c << " " << z;
  };
  expectRelative(1.0, 200.0, 205.0, 0.8, 4.5623505333542065, 1.0e-11);
  expectRelative(1.0, 200.0, 205.0, 0.6, 2.412340854056506, 1.0e-11);
  expectRelative(30.0, 40.0, 71.0, 0.7, 33579515.70408146, 1.0e-11);
  expectRelative(0.5, 120.0, 1.0, 0.7, 1.8838683500194472e+61, 1.0e-11);
  expectRelative(2.5, 3.25, 7.75, 0.9, 4.6558515046688, 1.0e-11);
  expectRelative(2.0, 3.0, 4.5, 0.75, 5.239084738604593, 1.0e-11);
  expectRelative(12.5, -7.3, 4.2, 0.6, 0.003798417240260401, 1.0e-9);
  expectRelative(-1.5, 3.0, -0.5, 0.8, -30.557881640366126, 1.0e-11);

  expectRelative(-1.5, 100.0, -0.5, -0.4, -900.1566928841934, 1.0e-11);
  expectRelative(-1.5, 100.0, -0.5, -0.9, -3038.0288384841524, 1.0e-11);
  expectRelative(-2.5, -1.5, -0.25, -0.4, 5.777721675649477, 1.0e-11);
  expectRelative(-0.5, 120.0, 1.0, -0.5, 8.76789830984445, 1.0e-11);
  expectRelative(60.0, 60.0, 65.0, -0.5, 1.7163710061649817e-10, 1.0e-10);
}

// c - a - b close to an integer but not one: the logarithmic form of the connection formula was taken at that
// integer for a distance up to 1e-8, an error of that size.
TEST(special_functions, hypergeometric2F1_near_an_integer_c_minus_a_minus_b)
{
  EXPECT_NEAR(hypergeometric2F1(1.0, 1.0, 2.000000001, 0.9) / 2.558427879273297, 1.0, 1.0e-11);
  EXPECT_NEAR(hypergeometric2F1(1.0, 1.0, 2.00000003, 0.9) / 2.5584278261685407, 1.0, 1.0e-11);
  EXPECT_NEAR(hypergeometric2F1(2.0, 3.0, 5.000000001, 0.75) / 4.198079208727059, 1.0, 1.0e-11);
  EXPECT_NEAR(hypergeometric2F1(3.0, 4.0, 7.0000001, 0.95) / 36.61813513380736, 1.0, 1.0e-11);
}

// At z = 1 with c - a - b <= 0 the function is unbounded, with the sign of a quotient of gamma functions that are
// themselves infinities from 172 on (inf / inf, not a number).
TEST(special_functions, hypergeometric2F1_at_one_with_large_parameters)
{
  EXPECT_EQ(hypergeometric2F1(180.0, 180.0, 200.0, 1.0), std::numeric_limits<double>::infinity());
  EXPECT_EQ(hypergeometric2F1(180.5, 180.0, 360.5, 1.0), std::numeric_limits<double>::infinity());
  EXPECT_EQ(hypergeometric2F1(-0.5, 180.0, 170.0, 1.0), -std::numeric_limits<double>::infinity());
}

TEST(special_functions, a_zero_digamma_bracket_does_not_end_the_logarithmic_series)
{
  EXPECT_NEAR(hypergeometric2F1(5, 5, 10, 0.718900792132491), 15.216994861535273, 1.e-10);
  EXPECT_NEAR(hypergeometric2F1(5, 5, 10, 0.6642101769132625), 10.956004449880465, 1.e-10);
}

// With a close to a negative integer the terms of the series all but vanish there, and come back where c + n
// comes close to zero further on: the sum was stopped at the first, 1.225, with an error estimate of the rounding.
TEST(special_functions, hypergeometric2F1_terms_that_vanish_and_come_back)
{
  const double a = -2.0 + 0x1p-45;
  const double c = -5.0 + 0x1p-50;
  EXPECT_NEAR(hypergeometric2F1(a, 1.0, c, 0.5), 0.4249999999999724, 1.0e-9);
  EXPECT_NEAR(hypergeometric(a, 1.0, c, 0.5), 0.4249999999999724, 1.0e-9);
}

// A polynomial (a or b a non-positive integer) was summed as it stands: alternating terms far larger than their
// sum for a high degree, and no more than 2000 of them.
TEST(special_functions, hypergeometric2F1_polynomials_of_a_high_degree)
{
  // (1/2)^60, which came out as -4.4e-7
  EXPECT_NEAR(hypergeometric2F1(-60.0, 60.0, 60.0, 0.5) / 8.673617379884035e-19, 1.0, 1.0e-10);
  EXPECT_NEAR(hypergeometric2F1(60.0, -60.0, 60.0, 0.5) / 8.673617379884035e-19, 1.0, 1.0e-10);
  // (1 - z)^60 at z = 1, which came out as 3.3
  EXPECT_EQ(hypergeometric2F1(-60.0, 1.0, 1.0, 1.0), 0.0);
  EXPECT_NEAR(hypergeometric2F1(-40.0, 1.5, 2.5, 0.9) / 0.005877010223956318, 1.0, 1.0e-10);
  // c a non-positive integer below a: the polynomial ends before the pole
  EXPECT_NEAR(hypergeometric2F1(-30.0, 3.5, -45.0, 0.75) / 10.362235801022463, 1.0, 1.0e-10);
  // of degree 10000, which was stopped after 2000 terms, at 4.09e285
  EXPECT_NEAR(hypergeometric2F1(-10000.0, 1.0, 5500.0, -1.0) / 1.385018829759003e290, 1.0, 1.0e-10);
  EXPECT_NEAR(hypergeometric(-10000.0, 1.0, 5500.0, -1.0) / 1.385018829759003e290, 1.0, 1.0e-10);
  // c a non-positive integer at or below -m: Euler's transformation ends its series before the pole of c and
  // leaves out what lies beyond it, half of the value here, with an error estimate of the rounding
  EXPECT_NEAR(hypergeometric2F1(-40.0, -45.0, -42.0, 0.5) / 2.440107736463954e-13, 1.0, 1.0e-9);
  EXPECT_NEAR(hypergeometric2F1(-10.0, 2.5, -12.0, 0.3) / 2.0333613594271887, 1.0, 1.0e-12);
  // of a low degree, as before
  EXPECT_NEAR(hypergeometric2F1(-2.0, 1.0, 1.0, 0.4), 0.36, 1.0e-15);
  EXPECT_NEAR(hypergeometric2F1(-1.0, 2.0, -2.0, 0.5), 1.5, 1.0e-15);
}

// A polynomial was summed for as many terms as its degree, whatever that is: a parameter of -1e16 or of 1e10 (a
// Pfaff transformation turns the second one into a degree) was a loop of that many passes, and one of -1e300 one
// whose counter no longer advances, since adding one to a double of that size returns it. The degree that is
// summed has a bound; above it the function returns, with the value where another representation has it and
// with no number where none does (an infinity is not that: the partial sum of terms of both signs came back as the
// infinity of the term that left the range). Asked for here: an answer, and a right one when it is a number.
TEST(special_functions, hypergeometric2F1_with_a_parameter_no_loop_can_count_to)
{
  const auto rightOrNoNumber = [](double value, double reference, double tolerance)
  { return isNotANumber(value) || (isFiniteValue(value) && std::abs(value / reference - 1.0) < tolerance); };

  // (references: 60 digits of mpmath; the first two are Gamma(c) / Gamma(c - a) (-b z)^(-a) to their digits)
  // The form next to one has the first: Gamma(1e10 - 1/2) / Gamma(1e10) of its connection formula was the
  // difference of two logarithms of 2e11, which left it five digits.
  EXPECT_NEAR(hypergeometric2F1(0.5, 1.0e10, 1.0, -10.0) / 1.7841241162241361e-6, 1.0, 1.0e-13);
  EXPECT_TRUE(rightOrNoNumber(hypergeometric2F1(0.5, 2.0e16, 1.5, -10.0), 1.9816636488030055e-9, 1.0e-9))
      << hypergeometric2F1(0.5, 2.0e16, 1.5, -10.0);
  // (1 - (1 - z)^(n + 1)) / ((n + 1) z)
  EXPECT_TRUE(rightOrNoNumber(hypergeometric(-1.0e16, 1.0, 2.0, 0.5), 1.9999999999999998e-16, 1.0e-9))
      << hypergeometric(-1.0e16, 1.0, 2.0, 0.5);
  EXPECT_TRUE(rightOrNoNumber(hypergeometric2F1(-1.0e16, 1.0, 2.0, 0.5), 1.9999999999999998e-16, 1.0e-9))
      << hypergeometric2F1(-1.0e16, 1.0, 2.0, 0.5);
  const double belowOne = 1.0 - std::ldexp(1.0, -53);
  EXPECT_TRUE(rightOrNoNumber(hypergeometric(-1.0e300, 1.0e-16, 1.0, belowOne), 0.99999999999993086, 1.0e-9))
      << hypergeometric(-1.0e300, 1.0e-16, 1.0, belowOne);
  EXPECT_TRUE(rightOrNoNumber(hypergeometric2F1(-1.0e300, 1.0e-16, 1.0, belowOne), 0.99999999999993086, 1.0e-9))
      << hypergeometric2F1(-1.0e300, 1.0e-16, 1.0, belowOne);
}

// At z = 1 a polynomial is the ratio of two Pochhammer symbols, (c - b)_m / (c)_m. With c a negative integer below
// -m the symbols are taken from the other end, where the first factor is 1 - m - x. For m above 2^53 the 1 - m of
// that was -m again, the one being below its last digit, so that every factor was one off and the ratio of
// -1e16, 2, -1e16 - 4, which is (m + 6)(m + 5) / 30, came out wrong.
TEST(special_functions, hypergeometric2F1_at_one_of_a_polynomial_of_a_degree_above_two_to_the_53)
{
  // (c - b)_m / (c)_m with m = 1e16, b = 2, c = -m - 4: 60 digits of mpmath
  EXPECT_NEAR(hypergeometric2F1(-1.0e16, 2.0, -1.0e16 - 4.0, 1.0) / 3.333333333333337e30, 1.0, 1.0e-12);
  // of a degree that the old order had right, as before
  EXPECT_NEAR(hypergeometric2F1(-1.0e6, 2.0, -1.0e6 - 4.0, 1.0) / (1000006.0 * 1000005.0 / 30.0), 1.0, 1.0e-12);
}

// Both gamma ratios of the logarithmic formula at a pole of their denominators: b - a a whole number, and c - a and
// c - b minus that whole number are at or below nought and whole as well when c is, or the formula is entered with
// such numbers after a transformation. The digamma functions of its sum are at their poles there too, and the
// product was taken for a plain nought: 2F1(1.5, 1.5; -999999.5; -10) came out as 0. The formula gives no estimate
// there and another one does.
TEST(special_functions, hypergeometric2F1_with_both_gamma_ratios_of_the_logarithmic_formula_at_a_pole)
{
  // (1 - z)^-a 2F1(a, c - b; c; z / (z - 1)), a polynomial of positive terms, summed with 40 digits
  EXPECT_NEAR(hypergeometric2F1(1.5, 1.5, -999999.5, -10.0), 1.0000225007144051, 1.0e-12);
  EXPECT_NEAR(hypergeometric(1.5, 1.5, -999999.5, -10.0), 1.0000225007144051, 1.0e-12);
  // (a c beside it, where neither ratio is at a pole: as before)
  EXPECT_NEAR(hypergeometric2F1(1.5, 1.5, -999999.25, -10.0) / 1.0000225007144051, 1.0, 1.0e-9);
}

namespace
{
// (the NaN is asked for by its bits: the fast-math build folds a comparison with one to a pass)
void expectRelative(double a, double b, double c, double z, double reference, double tolerance)
{
  for (const auto& [first, second] : {std::pair{a, b}, std::pair{b, a}})
  {
    const double value = hypergeometric2F1(first, second, c, z);
    EXPECT_TRUE(isFiniteValue(value)) << first << " " << second << " " << c << " " << z;
    EXPECT_NEAR(value / reference, 1.0, tolerance) << first << " " << second << " " << c << " " << z;
  }
}
}  // namespace

// Next to a large c the differences c - a and c - a - b are rounded to units of the size of a and b. Pfaff's
// transformation of the first takes the form next to one at c' - a' - b' = 1.7, which came out as the integer 2, and
// Gamma(c') / Gamma(c' - 0.3) as one: 3.4e-6 for 0.2273. (References of this test and of those below: gamma
// functions and series in 80 digits or more, at the doubles that the arguments are.)
TEST(special_functions, hypergeometric2F1_next_to_a_large_third_parameter)
{
  expectRelative(0.3, 2.0, 1.0e16, -1.0e18, 0.22732489963478285, 1.0e-13);
  expectRelative(-1.5, -2.566633279212944, 9603608605.0, -2806535757364103.0, 43640629965692.130, 1.0e-12);
  // b as large as c
  expectRelative(-4.4, 1.0e12 - 3.0, 1.0e12, 0.96, 7.0642158689193831e-7, 1.0e-12);
  // Gauss's formula, at one
  expectRelative(0.25, 1.0e16 - 6.0, 1.0e16, 1.0, 6565.3734217769343, 1.0e-13);
}

// Two gamma functions of large negative arguments close to each other were the difference of two logarithms of the
// size of |c| ln |c|: the first of these came out as 0.335, with an error estimate of the rounding.
TEST(special_functions, hypergeometric2F1_next_to_a_large_negative_third_parameter)
{
  expectRelative(0.2, 0.5, -1.0e14 + 0.25, -1.0e16, 0.24211730213438715, 1.0e-13);
  expectRelative(0.25, 0.75, -1.0e15 + 0.5, -1.0e16, 0.66455616321819729, 1.0e-13);
  expectRelative(10.0, -0.25, -23210790395171.375, -2.0e17, 7.0299761323039049, 1.0e-12);
  expectRelative(-2.375, -9.0625, -325699792397807.5, -20147790234734.0, 2.8115793878218068, 1.0e-12);
}

// The same at z = 1 for a polynomial, (c - q)_m / (c)_m, with factors of both signs in the two Pochhammer symbols:
// the first is (c - 1) / (c + m - 1), and came out as -235 or as -4.3, by the logarithm of the platform.
TEST(special_functions, hypergeometric2F1_at_one_of_a_polynomial_with_factors_of_both_signs)
{
  expectRelative(-2.0e15, 1.0, -1.0e15 - 0.5, 1.0, -1.000000000000003, 1.0e-13);
  expectRelative(-3.0e12, 2.5, -1.0e12 - 0.25, 1.0, 0.17677669529796271, 1.0e-13);
  expectRelative(-1.0e15, -1.75, -2.5e14 - 0.125, 1.0, 16.509650557276249, 1.0e-13);
  // A degree that is multiplied out: c - q is 4.6e-14 from the integer -1001 that its double is, and the factor
  // c - q + 1001 was nought.
  expectRelative(-2000.0, 0.7, -1000.3, 1.0, 1.7704575941384113e-13, 1.0e-12);
}

// c a non-positive integer is a pole of the function. At z = 1 it came out as nought where c - a or c - b is such an
// integer as well, and as an infinity in other cases, and at every other z as no number.
TEST(special_functions, hypergeometric2F1_is_not_a_number_at_a_pole_of_c)
{
  for (const double z : {1.0, 0.999999, 0.3, -3.0})
  {
    EXPECT_TRUE(isNotANumber(hypergeometric2F1(2.0, -4.5, -1.0, z))) << z;
    EXPECT_TRUE(isNotANumber(hypergeometric2F1(-100.5, -100.5, -100.0, z))) << z;
    EXPECT_TRUE(isNotANumber(hypergeometric2F1(0.5, -2.5, -1.0, z))) << z;
    EXPECT_TRUE(isNotANumber(hypergeometric2F1(1.5, 2.5, -3.0, z))) << z;
  }
  // a polynomial that ends before the pole has a value there, and c - a at a pole beside a c that is none is a nought
  EXPECT_NEAR(hypergeometric2F1(-1.0, 2.0, -2.0, 1.0), 2.0, 1.0e-15);
  EXPECT_EQ(hypergeometric2F1(1.5, -3.0 + 0.25, 0.5, 1.0), 0.0);
}

// A parameter next to a negative integer with c - a - b an integer, for which the logarithmic form is taken. The
// logarithm of the library's gamma function has the distance to the pole only as far as the product pi x has it: a
// relative 8.7e-9 in the first two, 3.5e-6 in the third, with error estimates of 1e-13.
TEST(special_functions, hypergeometric2F1_next_to_a_negative_integer_in_the_logarithmic_form)
{
  expectRelative(-10.0 + 1.0e-9, 500.0 - 1.0e-9, 470.0, 0.6, 3.7632419174238063e-5, 1.0e-11);
  expectRelative(-30.0 + 1.0e-9, 480.0 - 1.0e-9, 470.0, 0.6, 4.1377282463415262e-13, 1.0e-11);
  expectRelative(-20.0 + 1.0e-12, 2000.0 - 1.0e-12, 1980.0, 0.78, 3.3557822920246003e-14, 1.0e-11);
}

// c - a - b an integer to 1e-14, and c - a next to a pole of the gamma function that is itself no further than 3e-11
// away: the finite sum of the logarithmic form had the gamma function of b + 5 for that of c - a, and the value was
// off by the quotient of the two distances (4.6e-4, and 3.9e-3 in the second).
TEST(special_functions, hypergeometric2F1_with_the_distance_to_a_pole_of_c_minus_a)
{
  expectRelative(310.999999999967, -19.99999999996699, 296.0, 0.999995, -2.4700018874668457e-47, 1.0e-11);
  expectRelative(588.0 - 0x1p-38, -22.0 + 0x1p-38 + 0x1p-46, 575.0, 0.99997, -1.2502200638398266e-58, 1.0e-11);
}

// The digamma functions at n + 1 and n + m + 1 were 2e-14 too low, those at a + n and b + n not for parameters above
// ten: next to the z where the first bracket of the logarithmic sum is nought that was 7e-14 of the value.
TEST(special_functions, hypergeometric2F1_with_digamma_functions_to_their_last_digits)
{
  expectRelative(15.0, 15.0, 30.0, 0.9985, 841124196.62097527, 2.0e-14);
  expectRelative(12.0, 18.0, 30.0, 0.9984, 443580554.12959774, 2.0e-14);
  expectRelative(20.0, 20.0, 40.0, 0.9992, 1018945473201.8433, 2.0e-14);
  expectRelative(11.5, 14.5, 26.0, 0.998, 41691146.874634276, 2.0e-14);
}

// Next to a c far above a, b and -z the function is given by the first terms of its series, which fall by z / c each,
// although the series does not converge for z < -1. Nothing else has the value there: the connection formula cancels
// terms of 1e58 in the first of these, and the third came out as 1e12.
TEST(special_functions, hypergeometric2F1_far_below_a_very_large_third_parameter)
{
  expectRelative(0.0213, 1.0, 8.65e15, -5.16e13, 0.99987370366414899, 1.0e-14);
  expectRelative(0.75, 0.25, 1.0e12, -2.0e10, 0.99632883850798012, 1.0e-14);
  expectRelative(-3.4, 2.5, 1.0e15, -3.0e13, 1.2891868505386773, 1.0e-14);
  expectRelative(2.5, 1.5, 4.0e14, -9.0e12, 0.92306751633217131, 1.0e-14);
}

// c - q next to a non-positive integer above the degree of the polynomial, as every pair of decimals can be: -1000.3 -
// 0.7 is -1001 + 4.6e-14 in doubles. Next to z = 1 the polynomial was ended at the integer that the double of c - q is,
// and the terms after it are most of the value there: 1.6e-15, 6e-169 and 9e-50 came out, with error estimates of the
// rounding.
TEST(special_functions, hypergeometric2F1_of_a_polynomial_next_to_one_with_decimal_parameters)
{
  expectRelative(-1005.0, 0.7, -1000.3, 0.9999999, 8.6610663322511733e-12, 1.0e-12);
  expectRelative(-133.0, 0.3, -0.7, 0.9488672582161743, 5.575711555176711e-17, 1.0e-12);
  expectRelative(-52.0, 0.7, -14.3, 0.98, -1.4173380527140212e-15, 1.0e-12);
}

// At z = 1 with c and c - q on either side of -m: one Pochhammer symbol has factors of one sign and the other of both,
// and the two large gamma functions, of a positive and of a negative argument, are on one side of their ratio. Taken
// one by one they gave the first value here 2000 times too small, the second 1.4 % and the third 5.3 times too large.
TEST(special_functions, hypergeometric2F1_at_one_with_the_symbols_on_either_side_of_the_degree)
{
  expectRelative(-2.0e15, 2.0, -2.0e15 + 0.5, 1.0, 5.3333333333333387e30, 1.0e-13);
  expectRelative(-3.0e12, -1.5, -3.0e12 - 0.75, 1.0, 4.8784527358634842e-20, 1.0e-13);
  expectRelative(-4.0e14, 1.75, -4.0e14 + 0.75, 1.0, 1.2971376343489573e26, 1.0e-13);
  expectRelative(-5.0e9, 2.25, -5.0e9 + 1.5, 1.0, -2.5641438335118106e22, 1.0e-13);
  expectRelative(-2.0e15, -2.0, -2.0e15 - 0.5, 1.0, -6.25e-32, 1.0e-13);
}

// Next to a large negative c the terms of the series fall below the range of a double and come back at the pole of c,
// where they can be all of the value (references: the whole series in exact enough arithmetic). A term of nought
// was the end of the series: 1.46, 0.64 and 2.5e-5 came out, with error estimates of the rounding.
TEST(special_functions, hypergeometric2F1_of_terms_that_leave_the_range_and_come_back)
{
  expectRelative(60.5, -13.5, -1002.75, 0.47, -3.168918999668018e28, 1.0e-12);
  expectRelative(40.25, 30.5, -1200.4, 0.45, -9.3719213222953904e50, 1.0e-12);
  expectRelative(-206.60307831428932, -201.462746420597, -2785.75, 0.6748856036534803, -2.7111573743522586e54, 1.0e-9);
  // the pole of the first series of a connection formula, whose other term cancels what comes after it
  expectRelative(52.47788108561891, -13.5, 1042.75, 0.528583551301688, 0.69568988549569639, 1.0e-13);
  // and where nothing comes back the end of the terms is the end of the series, as before
  expectRelative(1.5, 2.0, -900.3, 0.45, 0.99850330702532461, 1.0e-13);

  // some 1e26000: this came out as 0.99995
  EXPECT_FALSE(isFiniteValue(hypergeometric2F1(0.9558350433356596, 6.0, -78306.3, 0.6826574888811499)));
  // the plain series does not have such a value either, and says so
  EXPECT_FALSE(isFiniteValue(hypergeometric(60.5, -13.5, -1002.75, 0.47)));
  EXPECT_NEAR(hypergeometric(1.5, 2.0, -900.3, 0.45), 0.99850330702532461, 1.0e-13);
}

// At nought the series is its first term, whatever c is: next to a c below nought the size of the rest was asked for
// with the logarithm of nought, and what came back was not a number.
TEST(special_functions, hypergeometric_at_nought_is_one)
{
  for (const double c : {2.5, -0.5, -3.0, -10.5, -1000.25})
  {
    for (const double x : {0.0, -0.0})
    {
      EXPECT_EQ(hypergeometric(1.5, 2.0, c, x), 1.0) << "c = " << c;
      EXPECT_EQ(hypergeometric(-4.0, 2.0, c, x), 1.0) << "c = " << c;
      EXPECT_EQ(hypergeometric2F1(1.5, 2.0, c, x), 1.0) << "c = " << c;
    }
  }
}

// A term that is small because a parameter is grows by the ratios of the other one. The terms were taken to fall from
// there on wherever c + n is positive, and the series ended at one (references: the whole series in 170 digits).
TEST(special_functions, hypergeometric2F1_of_a_small_parameter_beside_a_large_one)
{
  expectRelative(1.0e-280, 1000.0, 1.0, 0.5, 1.07365808147340252e18, 1.0e-12);
  expectRelative(1.0e-275, 1500.0, 1.0, 0.5, 2.34143480868417711e173, 1.0e-12);
  expectRelative(1.0e-280, -2000.5, 1.0, -0.5, 2.79886207280692229e69, 1.0e-12);
  // and it is one where nothing grows, also where the terms are below the range of a double altogether
  EXPECT_EQ(hypergeometric2F1(1.0e-200, 1.0e-200, 1.0, 0.5), 1.0);
  EXPECT_EQ(hypergeometric2F1(1.0e-200, 1.0e-150, 1.0, 0.5), 1.0);
  EXPECT_NEAR(hypergeometric2F1(1.0e-280, 1000.0, 1.0, -0.5), 1.0, 1.0e-13);
  // some 1e606 and 1e888
  EXPECT_FALSE(isFiniteValue(hypergeometric2F1(1.0e-290, 900.0, 1.0, 0.9)));
  EXPECT_FALSE(isFiniteValue(hypergeometric2F1(1.0e-300, 3000.0, 1.5, 0.6)));
}

// What comes back after the pole of c is far larger for a c just above a negative integer than for one just below, and
// was not looked at for that: 0.986 came out for the first two. (References as above.)
TEST(special_functions, hypergeometric2F1_with_c_just_above_a_large_negative_integer)
{
  expectRelative(5.5, 5.5, std::nextafter(-1000.0, 0.0), 0.4758, 2.6308181823455676, 1.0e-12);
  expectRelative(5.5, 5.5, -1000.0 + 1.0e-12, 0.4758, 1.1685358681523437, 1.0e-12);
  expectRelative(0.3, 0.4, -1200.75, 0.3, 0.99997002555730763, 1.0e-13);
  // a polynomial that ends before the pole of c, whose last terms are not its smallest
  expectRelative(-990.0, 3.5, -1000.5, 0.3, 3.4302754173478792, 1.0e-12);
  expectRelative(-990.0, 0.5, -1000.5, 0.02, 1.0100443837460510, 1.0e-13);
}

// The terms next to a large positive c fall by a thousand and more each, and are nought long before the factors of a
// and b themselves have stopped growing: what is left of the series is nought there.
TEST(special_functions, hypergeometric_with_a_large_positive_c_ends_where_its_terms_are_nought)
{
  EXPECT_NEAR(hypergeometric(313.33392963468134, -1620.0, 193827581226797.47, 0.9999790303150681), 0.9999999973812276,
              1.0e-14);
  EXPECT_NEAR(hypergeometric(1739.1418359916386, -10226.330684045219, 8319475.8959137015, 0.8706672129554438),
              0.15560239711869966, 1.0e-13);
  EXPECT_NEAR(hypergeometric2F1(1409882.1089515127, -269.0, 1774274564524529.2, -0.2901933296610583),
              1.0000000620299874, 1.0e-13);
}

// With c next to -1e305 the terms where the series would come back have logarithms beyond the range of a double. They
// were left out of the bound on what is left of the series, and forms of the function that are not known were put
// together from such sums: 1.0000226 and 0.9999977 came out, where the first terms of the series add up to one.
TEST(special_functions, hypergeometric2F1_is_not_given_where_the_rest_of_its_series_is_not_known)
{
  EXPECT_FALSE(isFiniteValue(hypergeometric2F1(1.1665776926995493e+145, 7.797713762508916e+207,
                                               -7.410786444677349e+305, -1.9389389018001166e-150)));
  EXPECT_FALSE(isFiniteValue(hypergeometric2F1(1.1274240265399363e+288, 9.841754927798521e+260,
                                               -2.9697994852140364e+305, 2.3071495269918646e-267)));
}

// Where every form of the function loses all its digits the best of them was returned like any other value: 2.8e68 for
// the first of these, which is 1.79e-7, and -22621 for the second, which is -3067. The third is a polynomial.
TEST(special_functions, hypergeometric2F1_is_not_given_where_no_form_of_it_has_a_digit)
{
  EXPECT_FALSE(isFiniteValue(hypergeometric2F1(-173.9442900852407, 172.16287110389754, 3.3949603783475357,
                                               0.5619864647614781)));
  EXPECT_FALSE(isFiniteValue(hypergeometric2F1(-58.580071907907104, -25.91027737669745, 26.83233292878903,
                                               -2.022133361704161)));
  EXPECT_FALSE(isFiniteValue(hypergeometric2F1(-43.0, -76.75, -1.0982704889611947, -0.41604420205805925)));

  // The error of a value next to a zero of the function is as large as the value too, and small beside the terms: the
  // zero is given. (The second is the Legendre polynomial of degree five at one of its zeros.)
  EXPECT_NEAR(hypergeometric2F1(-1.0, 2.0, 1.0, 0.5), 0.0, 1.0e-15);
  EXPECT_NEAR(hypergeometric2F1(-5.0, 6.0, 1.0, 0.5 * (1.0 - 0.53846931010568309)), 0.0, 1.0e-14);
}

// The series of the connection formula is a polynomial here that ends at an integer which is no double, next to 3e18:
// the term at the double after its end is nought and has no logarithm, which is not a term that is not known. For b and
// c this large the function is (1 - z b / c)^-a.
TEST(special_functions, hypergeometric2F1_with_a_polynomial_that_ends_between_two_doubles)
{
  for (const auto& [a, b, c, z] :
       {std::array{0.041278970412977116, 3.029257439683094e+18, 1.6473730277872554e+17, -52709.54595635765},
        std::array{-0.7531489866041611, 2.283835161492806e+19, 1.959858396089147e+17, -4032.9815220367564},
        std::array{16.917329586515834, 4.585398274264597e+16, 3518694157876363.0, -4.696392887232001}})
  {
    const double expected = std::pow(1.0 - z * (b / c), -a);
    EXPECT_NEAR(hypergeometric2F1(a, b, c, z) / expected, 1.0, 1.0e-11) << a;
  }
}

// The product of five gamma functions in a term of the connection formula lies among the smallest numbers on its way,
// where it loses its digits, and the last factor, 1 / Gamma(-79.5) = 1e117, brings it back into the range: the values
// came out as -3.419e46 and -1.207, with an error estimate of the rounding. (Reference values to a hundred digits.)
TEST(special_functions, hypergeometric2F1_with_a_gamma_product_that_leaves_the_range_and_comes_back)
{
  EXPECT_NEAR(hypergeometric2F1(2.5e-208, -5.25, -79.5, -1.0e50) / -2.395405689165452386e+46, 1.0, 1.0e-12);
  EXPECT_NEAR(hypergeometric2F1(-5.25, 2.5e-208, -79.5, -1.0e50) / -2.395405689165452386e+46, 1.0, 1.0e-12);
  EXPECT_NEAR(hypergeometric2F1(1.0e-230, -54.25, -79.5, 1.0 - 1.0e-10) / -1.4277500427455729, 1.0, 1.0e-12);
}

// A polynomial at one is the product of the quotients (c - b + k) / (c + k). For a c next to nought the first of them
// is beyond the range of a double, and what came out was its infinity, whatever the others make of the product.
TEST(special_functions, hypergeometric2F1_at_one_of_a_polynomial_with_a_third_parameter_next_to_nought)
{
  const auto expectRelative = [](double a, double b, double c, double reference)
  {
    EXPECT_NEAR(hypergeometric2F1(a, b, c, 1.0) / reference, 1.0, 1.0e-13) << a << " " << b << " " << c;
  };
  expectRelative(-1022.0, 511.5, 1.0e-306, 0.56853027449599826);
  expectRelative(-1022.0, 511.5, -1.0e-306, -0.56853027449599826);
  expectRelative(-1023.0, 511.75, 1.0e-307, 2.0093184881399042);
  expectRelative(-1100.0, 550.25, 3.0e-308, -4.5956863682413489e-23);
  // (quotients within the range)
  expectRelative(-1024.0, 300.5, 1.0e-250, -1.1622995472048083e-18);
  expectRelative(-200.0, 100.25, 1.0e-306, -4.9870184145651821e+246);
}
