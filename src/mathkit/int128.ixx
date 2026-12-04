module;

export module int128;

import std;

// A signed integer of 128 bits.
//
// GCC and clang have one built in (__int128); Visual C++ has none. 'PortableInt128' is the same number in two
// words of 64 bits, in two's complement, with the arithmetic the exact lattice computations need: addition,
// subtraction, multiplication, truncating division and remainder, and ordering. Overflow wraps around modulo
// 2^128 in every operation. 'int128' names the built-in type where there is one and the portable type elsewhere;
// the portable type is compiled everywhere, so that it can be tested against the built-in one.

export struct PortableInt128
{
  std::uint64_t low{0};
  std::uint64_t high{0};

  constexpr PortableInt128() noexcept = default;

  template <std::integral T>
  constexpr PortableInt128(T value) noexcept
      : low(static_cast<std::uint64_t>(value)),
        high(std::is_signed_v<T> && value < 0 ? ~std::uint64_t{0} : std::uint64_t{0})
  {
  }

  template <std::integral T>
  constexpr explicit operator T() const noexcept
  {
    return static_cast<T>(low);
  }

  constexpr bool isNegative() const noexcept { return (high >> 63) != 0; }

  constexpr PortableInt128 operator-() const noexcept
  {
    PortableInt128 result;
    result.low = ~low + 1;
    result.high = ~high + (result.low == 0 ? 1 : 0);
    return result;
  }

  friend constexpr PortableInt128 operator+(const PortableInt128& a, const PortableInt128& b) noexcept
  {
    PortableInt128 result;
    result.low = a.low + b.low;
    result.high = a.high + b.high + (result.low < a.low ? 1 : 0);
    return result;
  }

  friend constexpr PortableInt128 operator-(const PortableInt128& a, const PortableInt128& b) noexcept
  {
    return a + (-b);
  }

  friend constexpr PortableInt128 operator*(const PortableInt128& a, const PortableInt128& b) noexcept
  {
    // the full product of the two low words, from halves of 32 bits
    const std::uint64_t mask = 0xffffffffull;
    const std::uint64_t a0 = a.low & mask, a1 = a.low >> 32;
    const std::uint64_t b0 = b.low & mask, b1 = b.low >> 32;
    const std::uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
    const std::uint64_t middle = (p00 >> 32) + (p01 & mask) + (p10 & mask);

    PortableInt128 result;
    result.low = (p00 & mask) | (middle << 32);
    result.high = p11 + (p01 >> 32) + (p10 >> 32) + (middle >> 32);
    // the cross terms only reach the high word; what would go beyond it is dropped
    result.high += a.low * b.high + a.high * b.low;
    return result;
  }

  // Quotient truncated towards zero and remainder with the sign of the dividend, as for the built-in integers.
  // The divisor must not be zero.
  static constexpr std::pair<PortableInt128, PortableInt128> divide(const PortableInt128& dividend,
                                                                   const PortableInt128& divisor) noexcept
  {
    const PortableInt128 n = dividend.isNegative() ? -dividend : dividend;
    const PortableInt128 d = divisor.isNegative() ? -divisor : divisor;

    // long division of the magnitudes, a bit at a time from the highest
    PortableInt128 quotient, remainder;
    for (int bit = 127; bit >= 0; --bit)
    {
      remainder.high = (remainder.high << 1) | (remainder.low >> 63);
      remainder.low = (remainder.low << 1) | (bit >= 64 ? (n.high >> (bit - 64)) & 1 : (n.low >> bit) & 1);
      if (!unsignedLess(remainder, d))
      {
        remainder = remainder - d;
        if (bit >= 64)
          quotient.high |= std::uint64_t{1} << (bit - 64);
        else
          quotient.low |= std::uint64_t{1} << bit;
      }
    }
    if (dividend.isNegative() != divisor.isNegative()) quotient = -quotient;
    if (dividend.isNegative()) remainder = -remainder;
    return {quotient, remainder};
  }

  friend constexpr PortableInt128 operator/(const PortableInt128& a, const PortableInt128& b) noexcept
  {
    return divide(a, b).first;
  }

  friend constexpr PortableInt128 operator%(const PortableInt128& a, const PortableInt128& b) noexcept
  {
    return divide(a, b).second;
  }

  constexpr PortableInt128& operator+=(const PortableInt128& b) noexcept { return *this = *this + b; }
  constexpr PortableInt128& operator-=(const PortableInt128& b) noexcept { return *this = *this - b; }
  constexpr PortableInt128& operator*=(const PortableInt128& b) noexcept { return *this = *this * b; }
  constexpr PortableInt128& operator/=(const PortableInt128& b) noexcept { return *this = *this / b; }
  constexpr PortableInt128& operator%=(const PortableInt128& b) noexcept { return *this = *this % b; }

  friend constexpr bool operator==(const PortableInt128& a, const PortableInt128& b) noexcept
  {
    return a.low == b.low && a.high == b.high;
  }

  friend constexpr std::strong_ordering operator<=>(const PortableInt128& a, const PortableInt128& b) noexcept
  {
    if (a.isNegative() != b.isNegative()) return a.isNegative() ? std::strong_ordering::less : std::strong_ordering::greater;
    // of the same sign, two's complement orders as the unsigned words do
    if (a.high != b.high) return a.high <=> b.high;
    return a.low <=> b.low;
  }

 private:
  static constexpr bool unsignedLess(const PortableInt128& a, const PortableInt128& b) noexcept
  {
    return a.high != b.high ? a.high < b.high : a.low < b.low;
  }
};

#if defined(__SIZEOF_INT128__)
export using int128 = __int128;
#else
export using int128 = PortableInt128;
#endif
