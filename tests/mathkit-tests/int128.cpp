#include <gtest/gtest.h>

import std;

import int128;

// The portable 128-bit integer is what Visual C++ computes with, where there is no built-in one. Where there is,
// every operation is compared with it, bit for bit.

TEST(int128, portable_type_orders_and_converts_as_an_integer)
{
  const PortableInt128 minusOne = -1;
  EXPECT_TRUE(minusOne.isNegative());
  EXPECT_EQ(minusOne.low, ~std::uint64_t{0});
  EXPECT_EQ(minusOne.high, ~std::uint64_t{0});
  EXPECT_TRUE(minusOne < 0);
  EXPECT_TRUE(PortableInt128(3) > minusOne);
  EXPECT_TRUE(PortableInt128(std::numeric_limits<std::uint64_t>::max()) > 0);
  EXPECT_EQ(static_cast<int>(PortableInt128(-42)), -42);
  EXPECT_EQ(static_cast<std::size_t>(PortableInt128(42)), 42uz);
  EXPECT_TRUE(-PortableInt128(5) == PortableInt128(-5));
  EXPECT_TRUE(std::clamp<PortableInt128>(-7, 1, 10) == 1);
}

TEST(int128, portable_type_divides_towards_zero)
{
  EXPECT_TRUE(PortableInt128(7) / PortableInt128(2) == 3);
  EXPECT_TRUE(PortableInt128(-7) / PortableInt128(2) == -3);
  EXPECT_TRUE(PortableInt128(7) / PortableInt128(-2) == -3);
  EXPECT_TRUE(PortableInt128(-7) / PortableInt128(-2) == 3);
  EXPECT_TRUE(PortableInt128(7) % PortableInt128(2) == 1);
  EXPECT_TRUE(PortableInt128(-7) % PortableInt128(2) == -1);
  EXPECT_TRUE(PortableInt128(7) % PortableInt128(-2) == 1);
  EXPECT_TRUE(PortableInt128(-7) % PortableInt128(-2) == -1);
}

TEST(int128, portable_type_holds_products_beyond_64_bits)
{
  // (2^62)^2 = 2^124, and back
  const PortableInt128 large = std::int64_t{1} << 62;
  const PortableInt128 square = large * large;
  EXPECT_EQ(square.low, 0u);
  EXPECT_EQ(square.high, std::uint64_t{1} << 60);
  EXPECT_TRUE(square / large == large);
  EXPECT_TRUE((square + 5) % large == 5);
  EXPECT_TRUE((-square) / large == -large);
}

#if defined(__SIZEOF_INT128__)
namespace
{
PortableInt128 portable(__int128 value)
{
  PortableInt128 result;
  result.low = static_cast<std::uint64_t>(value);
  result.high = static_cast<std::uint64_t>(static_cast<unsigned __int128>(value) >> 64);
  return result;
}
}  // namespace

TEST(int128, portable_type_agrees_with_the_built_in_type)
{
  std::mt19937_64 generator(20261204);
  // operands of every size, from a few bits to all 128, of both signs
  const auto draw = [&]()
  {
    unsigned __int128 value = (static_cast<unsigned __int128>(generator()) << 64) | generator();
    value >>= generator() % 128;
    const __int128 result = static_cast<__int128>(value);
    return generator() % 2 ? result : -result;
  };

  for (std::size_t trial = 0; trial < 200000; ++trial)
  {
    const __int128 a = draw(), b = draw();
    const PortableInt128 pa = portable(a), pb = portable(b);
    const unsigned __int128 ua = static_cast<unsigned __int128>(a), ub = static_cast<unsigned __int128>(b);

    ASSERT_TRUE(pa + pb == portable(static_cast<__int128>(ua + ub)));
    ASSERT_TRUE(pa - pb == portable(static_cast<__int128>(ua - ub)));
    ASSERT_TRUE(pa * pb == portable(static_cast<__int128>(ua * ub)));
    ASSERT_TRUE(-pa == portable(static_cast<__int128>(-ua)));
    ASSERT_EQ(pa < pb, a < b);
    ASSERT_EQ(pa == pb, a == b);
    ASSERT_EQ(pa > 0, a > 0);
    if (b != 0 && !(b == -1 && a == std::numeric_limits<__int128>::min()))
    {
      ASSERT_TRUE(pa / pb == portable(a / b));
      ASSERT_TRUE(pa % pb == portable(a % b));
    }
    ASSERT_EQ(static_cast<std::int64_t>(pa), static_cast<std::int64_t>(a));
  }
}
#endif
