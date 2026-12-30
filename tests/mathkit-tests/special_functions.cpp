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
