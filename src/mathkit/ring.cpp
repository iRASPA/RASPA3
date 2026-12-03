module;

module ring;

import std;

Ring::Ring() {}

// division rounding towards minus infinity, in integer arithmetic (the quotient of two doubles cast to int is
// undefined for b == 0, where it is infinite or NaN); b == 0 gives 0, as 'divisionModulo' does. (For a negative
// divisor this is not the quotient of 'divisionModulo', whose remainder is never negative.)
int Ring::floorDivision(int a, int b)
{
  if (b == 0) return 0;
  // (in 64 bits: the smallest int divided by -1 is not an int, and its division is undefined)
  const long long wideA = a;
  const long long wideB = b;
  long long quotient = wideA / wideB;
  if ((wideA % wideB != 0) && ((a < 0) != (b < 0))) quotient -= 1;
  if (quotient > std::numeric_limits<int>::max())
  {
    throw std::overflow_error("Ring: the quotient does not fit in an int\n");
  }
  return static_cast<int>(quotient);
}

int Ring::modulo(int a, int b) { return divisionModulo(a, b).second; }

// (both in 64 bits: the remainder of the smallest int by -1 is undefined in 32 bits, as is its absolute value, and
// the Bezout coefficients pass through products that need not be ints where the result is one)
int Ring::greatestCommonDivisor(int arg1, int arg2)
{
  long long a = arg1;
  long long b = arg2;
  while (b != 0)
  {
    const long long stored_a = a;
    a = b;
    b = stored_a % b;
  }
  const long long result = a < 0 ? -a : a;
  if (result > std::numeric_limits<int>::max())
  {
    throw std::overflow_error("Ring::greatestCommonDivisor: the divisor is not an int\n");
  }
  return static_cast<int>(result);
}

std::tuple<int, int, int> Ring::extendedGreatestCommonDivisor(int a, int b)
{
  long long ai = b;    // ai stands for: a with index i
  long long aim1 = a;  // aim1 stands for: a with index i-1
  long long bim1 = 0;
  long long cim1 = 0;

  // We can accelerate the first step
  if (ai != 0)
  {
    // compute both quotient and remainder
    long long q = aim1 / ai;
    long long r = aim1 % ai;

    aim1 = ai;
    ai = r;
    bim1 = 0;  // before: bi = 0, bim1 = 1
    long long bi = 1;
    cim1 = 1;  // before: ci = 1, cim1 = 0
    long long ci = -q;
    // Now continue
    while (ai != 0)
    {
      // compute both quotient and remainder
      q = aim1 / ai;
      r = aim1 % ai;

      aim1 = ai;
      ai = r;

      const long long stored_bim1 = bim1;
      bim1 = bi;
      bi = stored_bim1 - q * bi;

      const long long stored_cim1 = cim1;
      cim1 = ci;
      ci = stored_cim1 - q * ci;
    }
  }
  else
  {
    bim1 = 1;
    cim1 = 0;
  }
  if (aim1 < 0)
  {
    // Make sure that the GCD is non-negative
    aim1 = -aim1;
    bim1 = -bim1;
    cim1 = -cim1;
  }
  const auto fits = [](long long value)
  { return value >= std::numeric_limits<int>::min() && value <= std::numeric_limits<int>::max(); };
  if (!fits(aim1) || !fits(bim1) || !fits(cim1))
  {
    throw std::overflow_error("Ring::extendedGreatestCommonDivisor: the result is not an int\n");
  }

  return std::make_tuple(static_cast<int>(aim1), static_cast<int>(bim1), static_cast<int>(cim1));
}

std::pair<int, int> Ring::divisionModulo(int a, int b)
{
  // guard (b != 0) else {throw NumericalError.divisionByZero}
  if (b == 0)
  {
    return std::make_pair(0, 0);
  }
  // The remainder lies in [0, |b|), for a divisor of either sign: a = b q + r with the least non-negative r. The
  // quotient was rounded down, which leaves the remainder the sign of the divisor, so that a row reduced modulo a
  // negative pivot kept negative entries. It is an int, but b times the quotient need not be (a = -1500000000 and
  // b = 1200000000: -2400000000): all of it is formed in 64 bits.
  const long long wideA = a;
  const long long wideB = b;
  long long remainder = wideA % wideB;
  if (remainder < 0) remainder += (wideB < 0 ? -wideB : wideB);
  const long long quotient = (wideA - remainder) / wideB;
  // (the smallest int by -1: the quotient is one past the largest int, and was cut to the smallest)
  if (quotient > std::numeric_limits<int>::max() || quotient < std::numeric_limits<int>::min())
  {
    throw std::overflow_error("Ring::divisionModulo: the quotient does not fit in an int\n");
  }
  return std::make_pair(static_cast<int>(quotient), static_cast<int>(remainder));
}
