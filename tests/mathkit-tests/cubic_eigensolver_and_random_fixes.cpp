#include <gtest/gtest.h>

import std;

import archive;
import cubic;
import finite_value;
import hermitian_eigensolver;
import randomnumbers;
import symmetric_eigensolver;

namespace
{
// The real roots of A[0] + A[1] x + A[2] x^2 + A[3] x^3, as many as the solver gives.
std::vector<double> rootsOf(std::array<double, 4> coefficients)
{
  std::array<double, 3> roots{};
  int numberOfRoots = -1;
  cubic(coefficients.data(), roots.data(), &numberOfRoots);
  return std::vector<double>(roots.begin(), roots.begin() + std::max(numberOfRoots, 0));
}

// from the bit patterns: the fast-math flags of the build let the compiler assume that no infinity or NaN occurs
const double notANumber = std::bit_cast<double>(std::uint64_t{0x7FF8000000000000ull});
const double infinity = std::bit_cast<double>(std::uint64_t{0x7FF0000000000000ull});
const double negativeInfinity = std::bit_cast<double>(std::uint64_t{0xFFF0000000000000ull});

// A state of the engine whose next number is the largest one, 2^64 - 1, in the textual form of the standard: the
// 312 words x(i-312) .. x(i-1). The next word is x(i-156) changed by the top bit of the first word and the rest of
// the second, both nought here, and the number is that word tempered: the word below is the one that tempers to
// 2^64 - 1.
std::string engineStateBeforeTheLargestNumber()
{
  std::string state;
  for (std::size_t word = 0; word != 312; ++word)
  {
    state += word == 156 ? "263883065185796437" : "0";
    if (word + 1 != 312) state += " ";
  }
  return state;
}
}  // namespace

// Two roots that are close together on their own scale: the quadratic that is left when the first root is divided
// out has a discriminant within the rounding tolerance of a double root, and every such discriminant was read as
// one. In (x + 2) ((x - 1)^2 - 2^-47) every operation of the solver is exact, and the discriminant is the true one:
// the roots 1 -+ 2^-23.5 came back as 1 and 1.
TEST(CUBIC_EIGENSOLVER_AND_RANDOM_FIXES, cubic_keeps_two_roots_that_the_cubic_itself_shows_to_be_separate)
{
  const double offset = std::sqrt(std::ldexp(1.0, -47));
  const std::vector<double> dyadic = rootsOf({2.0 - std::ldexp(1.0, -46), -3.0 - std::ldexp(1.0, -47), 0.0, 1.0});
  ASSERT_EQ(dyadic.size(), 3uz);
  EXPECT_NEAR(dyadic[0], -2.0, 1.0e-15);
  EXPECT_NEAR(dyadic[1], 1.0 - offset, 1.0e-15);
  EXPECT_NEAR(dyadic[2], 1.0 + offset, 1.0e-15);

  // (x - s) (x - q + 1) (x - q - 1) with integer coefficients below 2^53: the two roots are 2 / q of their size apart
  for (const double q : {1.0e7, 33554432.0})
  {
    for (const double s : {-7.0, 3.0})
    {
      const std::vector<double> roots = rootsOf({-s * (q * q - 1.0), q * q - 1.0 + 2.0 * q * s, -2.0 * q - s, 1.0});
      ASSERT_EQ(roots.size(), 3uz) << q << " " << s;
      EXPECT_NEAR(roots[0], s, 1.0e-9) << q << " " << s;
      EXPECT_NEAR(roots[1], q - 1.0, 1.0e-6) << q << " " << s;
      EXPECT_NEAR(roots[2], q + 1.0, 1.0e-6) << q << " " << s;
    }
  }
}

// The other side of the same rule: the discriminant of a double root is rounding noise of either sign, unless the
// arithmetic happens to be exact. A noise below zero may not drop the two roots as a complex pair, and one above
// zero may not split them into two roots 1e-8 apart, which taking every positive discriminant as it comes does for
// one in five of these cubics. (A third root within a tenth of the double root is left out: the three are then
// determined to the square root of the rounding over that distance, a matter of conditioning that no rule mends.)
TEST(CUBIC_EIGENSOLVER_AND_RANDOM_FIXES, cubic_keeps_a_double_root_whose_discriminant_is_rounded_to_either_side)
{
  std::size_t solved = 0;
  for (int p = 1; p <= 12; ++p)
  {
    for (int q = -12; q <= 12; ++q)
    {
      for (int r = 1; r <= 12; ++r)
      {
        for (int s = -12; s <= 12; ++s)
        {
          if (q == 0 || s == 0) continue;
          const double doubleRoot = static_cast<double>(q) / static_cast<double>(p);
          const double single = static_cast<double>(s) / static_cast<double>(r);
          const double size = std::max(std::abs(doubleRoot), std::abs(single));
          if (std::abs(doubleRoot - single) < 0.1 * size) continue;
          // (p x - q)^2 (r x - s), exact in doubles
          const std::vector<double> roots =
              rootsOf({static_cast<double>(-q * q * s), static_cast<double>(q * q * r + 2 * p * q * s),
                       static_cast<double>(-2 * p * q * r - p * p * s), static_cast<double>(p * p * r)});
          ASSERT_EQ(roots.size(), 3uz) << p << " " << q << " " << r << " " << s;
          std::array<double, 3> expected{doubleRoot, doubleRoot, single};
          std::ranges::sort(expected);
          for (std::size_t i = 0; i != 3; ++i)
          {
            ASSERT_NEAR(roots[i], expected[i], 1.0e-12 * size) << p << " " << q << " " << r << " " << s;
          }
          ++solved;
        }
      }
    }
  }
  EXPECT_GT(solved, 70000uz);
}

// A root beyond the range of a double is no root that can be returned. It was left out where the largest of three
// widely separated roots is found, and nowhere else: the quadratic, the cubic and the linear equation gave an
// infinity and counted it, and the quadratic that is left of widely separated roots gave one too.
TEST(CUBIC_EIGENSOLVER_AND_RANDOM_FIXES, cubic_leaves_out_a_root_beyond_the_range_of_a_double_on_every_path)
{
  // 1e-300 x^2 - 1e300 x + 1e250: the roots 1e-50 and 1e600
  const std::vector<double> quadratic = rootsOf({1.0e250, -1.0e300, 1.0e-300, 0.0});
  ASSERT_EQ(quadratic.size(), 1uz);
  EXPECT_NEAR(quadratic[0] / 1.0e-50, 1.0, 1.0e-14);

  // 1e-320 x^2 - 1e300: both roots, -+1e310, are beyond the range
  EXPECT_TRUE(rootsOf({-1.0e300, 0.0, 1.0e-320, 0.0}).empty());

  // 1e-300 x^3 - 1e300 x^2: the root zero twice and 1e600
  const std::vector<double> cubicWithZeros = rootsOf({0.0, 0.0, -1.0e300, 1.0e-300});
  ASSERT_EQ(cubicWithZeros.size(), 2uz);
  EXPECT_EQ(cubicWithZeros[0], 0.0);
  EXPECT_EQ(cubicWithZeros[1], 0.0);

  // 1e-300 x + 1e300: the root -1e600
  EXPECT_TRUE(rootsOf({1.0e300, 1.0e-300, 0.0, 0.0}).empty());

  // 1e-320 x^3 - 1e308 x + 1e-100: the roots -+1e314 and 1e-408; the positive one was left out and the negative
  // one, which the quadratic of the two smaller roots gives, was not. The small root is below the smallest number.
  const std::vector<double> separated = rootsOf({1.0e-100, -1.0e308, 0.0, 1.0e-320});
  ASSERT_EQ(separated.size(), 1uz);
  EXPECT_LT(std::abs(separated[0]), std::numeric_limits<double>::min());

  // roots that are within the range are all there: 1e-300 x^2 - x + 1e-250 with the roots 1e-250 and 1e300
  const std::vector<double> withinRange = rootsOf({1.0e-250, -1.0, 1.0e-300, 0.0});
  ASSERT_EQ(withinRange.size(), 2uz);
  EXPECT_NEAR(withinRange[0] / 1.0e-250, 1.0, 1.0e-14);
  EXPECT_NEAR(withinRange[1] / 1.0e300, 1.0, 1.0e-14);
}

// The mean of the two triangles was half their sum, and the sum of two entries above half the largest number is an
// infinity: a finite matrix was refused as one that is not.
TEST(CUBIC_EIGENSOLVER_AND_RANDOM_FIXES, eigensolvers_take_entries_near_the_largest_number)
{
  const std::array<double, 4> symmetric{0.0, 1.0e308, 1.0e308, 0.0};
  const SymmetricEigenSystem real = diagonalizeSymmetric(symmetric, 2);
  ASSERT_EQ(real.eigenvalues.size(), 2uz);
  ASSERT_TRUE(isFiniteValue(real.eigenvalues[0]) && isFiniteValue(real.eigenvalues[1]));
  EXPECT_NEAR(real.eigenvalues[0] / -1.0e308, 1.0, 1.0e-12);
  EXPECT_NEAR(real.eigenvalues[1] / 1.0e308, 1.0, 1.0e-12);

  // the off-diagonal pair 1e308 (1 + i) and its conjugate: the eigenvalues are -+ sqrt(2) 1e308
  const std::array<std::complex<double>, 4> hermitian{
      std::complex<double>(0.0, 0.0), std::complex<double>(1.0e308, 1.0e308), std::complex<double>(1.0e308, -1.0e308),
      std::complex<double>(0.0, 0.0)};
  for (const bool vectors : {false, true})
  {
    const HermitianEigenSystem complex = diagonalizeHermitian(hermitian, 2, vectors);
    ASSERT_EQ(complex.eigenvalues.size(), 2uz);
    ASSERT_TRUE(isFiniteValue(complex.eigenvalues[0]) && isFiniteValue(complex.eigenvalues[1]));
    EXPECT_NEAR(complex.eigenvalues[0] / (-std::numbers::sqrt2 * 1.0e308), 1.0, 1.0e-12);
    EXPECT_NEAR(complex.eigenvalues[1] / (std::numbers::sqrt2 * 1.0e308), 1.0, 1.0e-12);
  }
}

// The imaginary part of a diagonal entry does not enter the Hermitian part, and went into the test for finite
// entries as half the difference of a number and itself. Under the fast-math flags that is nought for an infinity
// and for a NaN as well, wherever the optimiser sees that the two are one number (a size of one that it knows at
// the place of the call, for one). Every part of every entry is refused when it is not finite, in both triangles.
TEST(CUBIC_EIGENSOLVER_AND_RANDOM_FIXES, eigensolvers_refuse_every_entry_that_is_not_finite)
{
  for (const double bad : {notANumber, infinity, negativeInfinity})
  {
    const std::array<std::complex<double>, 1> single{std::complex<double>(1.0, bad)};
    EXPECT_THROW(static_cast<void>(diagonalizeHermitian(single, 1)), std::runtime_error);
    EXPECT_THROW(static_cast<void>(diagonalizeHermitian(single, 1, false)), std::runtime_error);

    for (std::size_t entry = 0; entry != 4; ++entry)
    {
      std::array<std::complex<double>, 4> hermitian{std::complex<double>(2.0, 0.0), std::complex<double>(0.5, 0.25),
                                                    std::complex<double>(0.5, -0.25), std::complex<double>(3.0, 0.0)};
      hermitian[entry] = std::complex<double>(hermitian[entry].real(), bad);
      EXPECT_THROW(static_cast<void>(diagonalizeHermitian(hermitian, 2)), std::runtime_error) << entry;
      hermitian[entry] = std::complex<double>(bad, 0.0);
      EXPECT_THROW(static_cast<void>(diagonalizeHermitian(hermitian, 2)), std::runtime_error) << entry;

      std::array<double, 4> symmetric{2.0, 0.5, 0.5, 3.0};
      symmetric[entry] = bad;
      EXPECT_THROW(static_cast<void>(diagonalizeSymmetric(symmetric, 2)), std::runtime_error) << entry;
    }
  }

  // a finite imaginary part on the diagonal is no part of the Hermitian matrix, as before
  const std::array<std::complex<double>, 1> single{std::complex<double>(1.5, 7.0)};
  const HermitianEigenSystem system = diagonalizeHermitian(single, 1);
  ASSERT_EQ(system.eigenvalues.size(), 1uz);
  EXPECT_EQ(system.eigenvalues[0], 1.5);
}

// The number of entries was compared with size * size, which wraps: for a size of 2^32 it is nought, and no matrix
// at all passed for one of that size (with LAPACK integers of 64 bits the copy then ran beyond it; with those of
// 32 bits the size was refused one test later, as too large and not as a mismatch).
TEST(CUBIC_EIGENSOLVER_AND_RANDOM_FIXES, eigensolvers_refuse_a_size_whose_square_wraps_to_the_extent)
{
  const std::size_t wrapping = std::size_t{1} << (std::numeric_limits<std::size_t>::digits / 2);
  EXPECT_THROW(static_cast<void>(diagonalizeSymmetric(std::span<const double>{}, wrapping)), std::invalid_argument);
  EXPECT_THROW(static_cast<void>(diagonalizeHermitian(std::span<const std::complex<double>>{}, wrapping)),
               std::invalid_argument);
  EXPECT_THROW(static_cast<void>(diagonalizeHermitian(std::span<const std::complex<double>>{}, wrapping, false)),
               std::invalid_argument);

  // an extent that does not match, and one that does, are told apart as before
  const std::array<double, 4> four{1.0, 0.0, 0.0, 1.0};
  EXPECT_THROW(static_cast<void>(diagonalizeSymmetric(four, 3)), std::invalid_argument);
  EXPECT_THROW(static_cast<void>(diagonalizeSymmetric(four, 0)), std::invalid_argument);
  EXPECT_THROW(static_cast<void>(diagonalizeSymmetric(std::span<const double>{}, 1)), std::invalid_argument);
  EXPECT_EQ(diagonalizeSymmetric(std::span<const double>{}, 0).eigenvalues.size(), 0uz);
  EXPECT_EQ(diagonalizeSymmetric(four, 2).eigenvalues.size(), 2uz);
}

// The number of integers of a range was counted in std::size_t as j + 1 - i: nought for the whole range of the
// type, of which every draw then was the first integer, and a wrapped count for a first integer above the last.
// Such a range has no integer: it is refused, by the draw through the distribution of the standard library too,
// before a number is drawn.
TEST(CUBIC_EIGENSOLVER_AND_RANDOM_FIXES, random_integer_covers_the_whole_range_and_refuses_an_empty_one)
{
  RandomNumber random(std::size_t{11});
  const std::size_t largest = std::numeric_limits<std::size_t>::max();
  std::size_t aboveHalf = 0;
  for (std::size_t draw = 0; draw != 64; ++draw)
  {
    if (random.integer(0, largest) > largest / 2) ++aboveHalf;
  }
  EXPECT_GT(aboveHalf, 16uz);
  EXPECT_LT(aboveHalf, 48uz);
  EXPECT_EQ(random.count, 64uz);

  EXPECT_THROW(static_cast<void>(random.integer(5, 3)), std::invalid_argument);
  EXPECT_THROW(static_cast<void>(random.integer(1, 0)), std::invalid_argument);
  EXPECT_THROW(static_cast<void>(random.uniform_integer(5, 3)), std::invalid_argument);
  EXPECT_EQ(random.count, 64uz);
  EXPECT_EQ(random.integer(7, 7), 7uz);
  EXPECT_EQ(random.integer(largest, largest), largest);
  EXPECT_EQ(random.uniform_integer(7, 7), 7uz);

  // the integers of every other range are the ones they were: one uniform draw times the number of integers
  RandomNumber integers(std::size_t{42}), uniforms(std::size_t{42});
  for (std::size_t n = 1; n != 2000; ++n)
  {
    const std::size_t expected =
        3 + std::min(static_cast<std::size_t>(static_cast<double>(n) * uniforms.uniform()), n - 1);
    ASSERT_EQ(integers.integer(3, 3 + n - 1), expected) << n;
  }
  EXPECT_EQ(integers.count, uniforms.count);
}

// Two generators with the same engine, seed and count compared equal when one of them had the second value of a
// Box-Muller pair in store and the other had not: equal generators whose next Gaussian numbers differ.
TEST(CUBIC_EIGENSOLVER_AND_RANDOM_FIXES, random_generators_with_and_without_a_stored_gaussian_value_are_not_equal)
{
  RandomNumber stored(std::size_t{5}), fresh(std::size_t{5});
  static_cast<void>(stored.Gaussian());         // keeps the second value of the pair
  static_cast<void>(fresh.Gaussian(0.0, 1.0));  // a distribution of its own: the same draws, nothing kept
  ASSERT_EQ(stored.mt, fresh.mt);
  ASSERT_EQ(stored.seed, fresh.seed);
  ASSERT_EQ(stored.count, fresh.count);
  {
    RandomNumber first = stored, second = fresh;
    ASSERT_NE(first.Gaussian(), second.Gaussian());
  }
  EXPECT_FALSE(stored == fresh);
  EXPECT_TRUE(stored == RandomNumber(stored));

  // Writing a restart file drops the stored value in the generator that is written: it and the one that is read
  // back are equal and give the same numbers, and so does the generator that had nothing in store.
  const std::filesystem::path path = "cubic_eigensolver_and_random_fixes_generator.bin";
  {
    std::ofstream stream(path, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << stored;
  }
  RandomNumber restored;
  {
    std::ifstream stream(path, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> restored;
  }
  std::filesystem::remove(path);
  EXPECT_TRUE(restored == stored);
  EXPECT_TRUE(restored.normalDistribution == stored.normalDistribution);
  EXPECT_TRUE(stored == fresh);
  for (std::size_t draw = 0; draw != 100; ++draw)
  {
    const double value = stored.Gaussian();
    EXPECT_EQ(restored.Gaussian(), value);
    EXPECT_EQ(fresh.Gaussian(), value);
  }
  EXPECT_TRUE(restored == stored);
  EXPECT_TRUE(stored == fresh);
}

// A draw at the total of the weights lies beyond the last running sum, and is given to the last category that can
// be drawn. That was taken to be the last one with a weight above zero; a weight that the sum before it swallows,
// or that the scaling of large weights takes to zero, has no interval of its own, and was drawn there with a
// chance that is not its own. (libc++ gives such a draw for the 1024 largest numbers of the engine.)
TEST(CUBIC_EIGENSOLVER_AND_RANDOM_FIXES, categorical_distribution_gives_a_draw_at_the_total_to_a_category_with_a_width)
{
  {
    RandomNumber random(std::size_t{3});
    random.setEngineState(engineStateBeforeTheLargestNumber());
    ASSERT_EQ(random.mt(), std::numeric_limits<std::uint64_t>::max());
  }
  const auto drawnAtTheTotal = [](std::span<const double> weights)
  {
    RandomNumber random(std::size_t{3});
    random.setEngineState(engineStateBeforeTheLargestNumber());
    const std::size_t category = random.categoricalDistribution(weights);
    EXPECT_EQ(random.count, 1uz);
    return category;
  };
  EXPECT_EQ(drawnAtTheTotal(std::array<double, 2>{1.0, 1.0e-300}), 0uz);
  EXPECT_EQ(drawnAtTheTotal(std::array<double, 4>{0.0, 2.0, 1.0e-300, 0.0}), 1uz);
  // weights whose sum overflows are scaled by 2^-512, which takes the third one below the smallest number
  EXPECT_EQ(drawnAtTheTotal(std::array<double, 3>{1.0e308, 1.0e308, 1.0e-200}), 1uz);
  // as before: the last category with a weight, the last infinite weight among infinite ones
  EXPECT_EQ(drawnAtTheTotal(std::array<double, 2>{1.0, 0.0}), 0uz);
  EXPECT_EQ(drawnAtTheTotal(std::array<double, 2>{1.0, 1.0}), 1uz);
  EXPECT_EQ(drawnAtTheTotal(std::array<double, 4>{infinity, 1.0, infinity, 1.0}), 2uz);

  // every other draw is the one of std::discrete_distribution, as it was
  RandomNumber random(std::size_t{17});
  std::mt19937_64 reference(17);
  const std::array<double, 7> weights{0.0, 1.0, 2.5, 0.0, 3.0, 1.0e-3, 0.0};
  std::discrete_distribution<std::size_t> discrete(weights.begin(), weights.end());
  for (std::size_t draw = 0; draw != 20000; ++draw)
  {
    ASSERT_EQ(random.categoricalDistribution(weights), discrete(reference)) << draw;
  }
}
