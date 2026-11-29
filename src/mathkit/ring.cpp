module;

module ring;

import std;

Ring::Ring() {}

// division rounding towards minus infinity, in integer arithmetic (the quotient of two doubles cast to int is
// undefined for b == 0, where it is infinite or NaN); b == 0 gives 0, as 'divisionModulo' does
int Ring::floorDivision(int a, int b)
{
  if (b == 0) return 0;
  // (in 64 bits: the smallest int divided by -1 is not an int, and its division is undefined)
  const long long wideA = a;
  const long long wideB = b;
  long long quotient = wideA / wideB;
  if ((wideA % wideB != 0) && ((a < 0) != (b < 0))) quotient -= 1;
  return static_cast<int>(quotient);
}

int Ring::modulo(int a, int b) { return divisionModulo(a, b).second; }

int Ring::greatestCommonDivisor(int arg1, int arg2)
{
  int a = arg1;
  int b = arg2;
  while (b != 0)
  {
    int stored_a = a;
    a = b;
    b = stored_a % b;
  }
  return std::abs(a);
}

std::tuple<int, int, int> Ring::extendedGreatestCommonDivisor(int a, int b)
{
  int ai = b;    // ai stands for: a with index i
  int aim1 = a;  // aim1 stands for: a with index i-1
  int bim1 = 0;
  int cim1 = 0;

  // We can accelerate the first step
  if (ai != 0)
  {
    // compute both quotient and remainder
    int q = aim1 / ai;
    int r = aim1 % ai;

    aim1 = ai;
    ai = r;
    bim1 = 0;  // before: bi = 0, bim1 = 1
    int bi = 1;
    cim1 = 1;  // before: ci = 1, cim1 = 0
    int ci = -q;
    // Now continue
    while (ai != 0)
    {
      // compute both quotient and remainder
      q = aim1 / ai;
      r = aim1 % ai;

      aim1 = ai;
      ai = r;

      int stored_bim1 = bim1;
      bim1 = bi;
      bi = stored_bim1 - q * bi;

      int stored_cim1 = cim1;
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

  return std::make_tuple(aim1, bim1, cim1);
}

std::pair<int, int> Ring::divisionModulo(int a, int b)
{
  // guard (b != 0) else {throw NumericalError.divisionByZero}
  if (b == 0)
  {
    return std::make_pair(0, 0);
  }
  // The remainder lies in [0, |b|) and is an int, but b times the quotient need not be (a = -1500000000 and
  // b = 1200000000: -2400000000): the product is formed in 64 bits.
  const long long wideA = a;
  const long long wideB = b;
  long long quotient = wideA / wideB;
  if ((wideA % wideB != 0) && ((a < 0) != (b < 0))) quotient -= 1;
  return std::make_pair(static_cast<int>(quotient), static_cast<int>(wideA - wideB * quotient));
}
