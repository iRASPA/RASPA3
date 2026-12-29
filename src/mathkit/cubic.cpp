module;

module cubic;

import std;
import finite_value;

int signR(double Z)
{
  int ret;

  if (Z > 0.0)
    ret = 1;
  else if (Z < 0.0)
    ret = -1;
  else
    ret = 0;

  return ret;
}

double CBRT(double Z)
{
  double ret;
  const double THIRD = 1. / 3.;
  // define cubic root as statement function
  // SIGN has different meanings in both C and Fortran
  //  Was unable to use the sign command of C, so wrote my own
  //  that why a new variable needs to be introduced that keeps track of the sign of
  //  SIGN is supposed to return a 1, -1 or 0 depending on what the sign of the argument is
  ret = std::abs(std::pow(std::abs(Z), THIRD)) * static_cast<double>(signR(Z));
  return ret;
}

int cubic(double A[4], double X[3], int* L)
{
  const double THIRD = 1. / 3.;
  for (int degree = 0; degree <= 3; ++degree)
    if (!isFiniteValue(A[degree]))
    {
      *L = 0;
      return 0;
    }
  double W, Q;
  int i;

  // define cubic root as statement function
  //  In C, the function is defined outside of the cubic fct

  // relative rounding tolerance of the quantities below; a repeated root makes p, Q or the discriminant vanish exactly
  // only when the coefficients are dyadic, otherwise they come out a few ulps away from zero
  const double epsilon = 16.0 * std::numeric_limits<double>::epsilon();

  // ====determine the degree of the polynomial ====

  if (A[3] != 0.0)
  {
    // The cubic is solved in the variable x = 2^k y, with k chosen from the exponents of the coefficients so that
    // the roots y are of order one, and with the leading coefficient brought into [1/2, 1). Scaling by powers of
    // two is exact, and no power of a root leaves the range of a double (the cube of a root does beyond 1e102, on
    // polynomials whose roots and coefficients are all representable).
    int exponent3 = 0, exponent = 0, k = std::numeric_limits<int>::min();
    std::frexp(A[3], &exponent3);
    for (int degree = 0; degree < 3; ++degree)
    {
      if (A[degree] == 0.0) continue;
      std::frexp(A[degree], &exponent);
      // the smallest k with |A[degree]| / |A[3]| <= 2^(k (3 - degree) + 1)
      const int difference = exponent - exponent3;
      const int order = 3 - degree;
      k = std::max(k, difference >= 0 ? (difference + order - 1) / order : -((-difference) / order));
    }
    if (k == std::numeric_limits<int>::min()) k = 0;
    const double a = std::ldexp(A[3], -exponent3);
    const double b = std::ldexp(A[2], -exponent3 - k);
    const double c = std::ldexp(A[1], -exponent3 - 2 * k);
    const double d = std::ldexp(A[0], -exponent3 - 3 * k);

    // Roots more than a hundred orders of magnitude apart: on the scale of the largest one the constant term, the
    // product of the three, is below the smallest normal number, and with it the smallest root was lost
    // ((x + 1e120) (x + 1) (x + 1e-120) had a root of zero for -1e-120, and a small double root came out as zero
    // and twice its value). Without the constant term the scaled cubic is y times a quadratic, whose root of the
    // larger magnitude is the largest root of the cubic to within the rounding. That root is divided out of the
    // cubic as it was given, from its constant term upwards, and the quadratic that is left, with the smaller
    // roots, is solved on a scale of its own.
    if (A[0] != 0.0 && std::abs(d) < std::numeric_limits<double>::min())
    {
      double outerQuadratic[4] = {c, b, a, 0.0};
      double outer[3]{};
      int numberOfOuter = 0;
      cubic(outerQuadratic, outer, &numberOfOuter);
      const double scaledLargest =
          numberOfOuter == 2 ? (std::abs(outer[0]) > std::abs(outer[1]) ? outer[0] : outer[1]) : 0.0;
      if (scaledLargest == 0.0)
      {
        // a complex pair on the scale of the coefficients: the one real root is the small one, at which the
        // terms of the second and third degree are beyond the rounding
        *L = 0;
        if (A[1] != 0.0)
        {
          X[0] = -A[0] / A[1];
          *L = 1;
        }
        return 0;
      }
      // The largest root itself can be beyond the range of a double while the coefficients and the two other
      // roots are within it (1e-220 x^3 - 1e100 x^2 + 1e-100 has the roots 1e320 and +-1e-100). It was an infinity
      // then: std::ilogb of it is the largest int, from which the exponent of the constant term was subtracted
      // (a signed overflow), and every coefficient over it nought, a quadratic of A[3] x^2 = 0 with two roots of
      // zero next to the infinite one. The root is therefore kept as it was found, on the scale of 2^k, and what
      // is divided by it is divided by that number with k taken off the exponent; a root beyond the range is not
      // among the roots that are returned, which are the two that the quadratic gives.
      const double largest = std::ldexp(scaledLargest, k);
      const int exponentOfLargestRoot = std::ilogb(scaledLargest) + k;
      // (With the coefficients times a power of two that brings the constant term to the size of one, which
      // leaves the roots as they are: the constant term over the largest root can itself be below the smallest
      // normal number, for (x + 1e165) (x + 1e-165)^2 or for coefficients that are all small, and the double
      // root came out as zero and twice its value again. The power brings the constant term to the size of the
      // largest root, so that their quotient is of the size of one, and is no larger and no smaller than the
      // other coefficients allow: taken from the constant term alone it took a small leading coefficient next
      // to a large constant term to zero, and the two roots at -1e75 of 1e-250 (x + 1e250) (x + 1e75)^2 with
      // it.)
      int shift = exponentOfLargestRoot - std::ilogb(A[0]);
      shift = std::min(shift, 1000 - std::ilogb(A[3]));
      // (The linear coefficient enters the quadratic over the largest root, and it is that quotient which has to
      // stay within the range. The bound was taken of the coefficient alone: with a root beyond the range of a
      // double next to a large linear coefficient it held the power far below what the constant term needs, whose
      // quotient then fell below the smallest number, and 1e-200 x^3 - 1e250 x^2 + 1e200 x + 1e-50 had a root of
      // zero for -1e-250.)
      if (A[1] != 0.0) shift = std::min(shift, 1000 - (std::ilogb(A[1]) - exponentOfLargestRoot));
      shift = std::max(shift, -1000 - std::ilogb(A[3]));
      // A coefficient times the power of two over the largest root, from the two mantissas and the sum of the
      // exponents. The product was formed first: where the linear and the leading coefficient are more than
      // 2^2023 apart no power keeps both within the range of a double, and the linear one, an infinity before it
      // was divided by the root, left a quadratic that is not one: the two smaller roots were dropped.
      const auto scaledOverLargest = [&](double coefficient)
      {
        if (coefficient == 0.0) return 0.0;
        int exponentOfCoefficient = 0, exponentOfLargest = 0;
        const double mantissa = std::frexp(coefficient, &exponentOfCoefficient);
        const double divisor = std::frexp(scaledLargest, &exponentOfLargest);
        return std::ldexp(mantissa / divisor, exponentOfCoefficient - (exponentOfLargest + k) + shift);
      };
      double innerQuadratic[4] = {-scaledOverLargest(A[0]), 0.0, std::ldexp(A[3], shift), 0.0};
      innerQuadratic[1] = std::ldexp(innerQuadratic[0] / scaledLargest, -k) - scaledOverLargest(A[1]);
      double inner[3]{};
      int numberOfInner = 0;
      cubic(innerQuadratic, inner, &numberOfInner);
      *L = 0;
      if (isFiniteValue(largest)) X[(*L)++] = largest;
      for (int root = 0; root < numberOfInner; ++root) X[(*L)++] = inner[root];
      std::sort(X, X + *L);
      return 0;
    }

    // y = t - W turns it into the depressed cubic t^3 + 3 p t - 2 Q = 0
    W = b / a * THIRD;
    const double p = c / a * THIRD - W * W;
    Q = -.5 * (2.0 * W * W * W - (c * W - d) / a);
    // p and Q are differences of terms of these magnitudes, so they carry rounding errors of that size
    const double pScale = std::abs(c / a) * THIRD + W * W;
    const double qScale = 2.0 * std::abs(W * W * W) + (std::abs(c * W) + std::abs(d)) / std::abs(a);
    if (std::abs(p) <= epsilon * pScale && std::abs(Q) <= epsilon * qScale)
    {
      // triple root
      X[0] = X[1] = X[2] = -W;
      *L = 3;
    }
    else
    {
      // One real root by Newton's iteration, the other two from the quadratic that is left when it is divided out
      // (W. Kahan, "To Solve a Real Cubic Equation", 1986). The closed form through the depressed cubic takes the
      // discriminant Q^2 + p^3 on the scale of the largest root: two roots closer together than about 1e-7 of the
      // largest one (x (x - 1) (x - 1e8), the liquid and middle compressibility of a cubic equation of state at
      // low pressure, next to the vapour root one) left a discriminant of rounding noise, which was read as a
      // double root at their mean or, by its sign, as three real roots where there is one. The quadratic carries
      // the two remaining roots on their own scale.
      // The iteration starts beyond the outermost root on the side of the inflection point -W where the cubic
      // has a single root, and moves monotonically towards that root: the one further from the other two.
      double b1{}, c2{}, value{}, derivative{};
      const auto evaluate = [&](double y)
      {
        const double q0 = a * y;
        b1 = q0 + b;
        c2 = b1 * y + c;
        derivative = (q0 + b1) * y + c2;
        value = c2 * y + d;
      };
      double root = 0.0;
      if (d == 0.0)
      {
        b1 = b;
        c2 = c;
      }
      else
      {
        root = -W;
        evaluate(root);
        double t = value / a;
        double r = CBRT(std::abs(t));
        const double side = t < 0.0 ? -1.0 : 1.0;
        t = -derivative / a;
        if (t > 0.0) r = 1.324718 * std::max(r, std::sqrt(t));
        double next = root - side * r;
        if (next != root)
        {
          do
          {
            root = next;
            evaluate(root);
            next = derivative == 0.0 ? root : root - (value / derivative) / 1.000000000000001;
          } while (side * next > side * root);
          // divide a large root out from the constant term upwards: from the leading term downwards b1 and c2
          // are small differences of terms of the size of that root
          if (std::abs(a) * root * root > std::abs(d / root))
          {
            c2 = -d / root;
            b1 = (c2 - c) / root;
          }
        }
      }

      // a y^2 + b1 y + c2 = 0. Its discriminant (b1 / 2)^2 - a c2 is taken with the rounding errors of the two
      // products (they cancel when the roots are close).
      const double half = -0.5 * b1;
      const double halfSquared = half * half;
      const double product = a * c2;
      double discriminant = halfSquared - product;
      if (3.0 * std::abs(discriminant) < halfSquared + std::abs(product))
      {
        discriminant += std::fma(half, half, -halfSquared) - std::fma(a, c2, -product);
      }
      if (std::abs(discriminant) <= 2.0 * epsilon * (halfSquared + std::abs(product)))
      {
        // vanishing discriminant: a double root. It vanishes exactly only when the coefficients are dyadic;
        // otherwise its sign is rounding noise, which would split the double root or drop it as a complex pair.
        X[0] = root;
        X[1] = X[2] = half / a;
        *L = 3;
      }
      else if (discriminant < 0.0)
      {
        // only one real solution
        X[0] = root;
        *L = 1;
      }
      else
      {
        // the root of the larger magnitude without cancellation, the other from their product
        const double larger = half + std::copysign(std::sqrt(discriminant), half);
        X[0] = root;
        X[1] = c2 / larger;
        X[2] = larger / a;
        *L = 3;
      }
    }

    // one step of a Newton iteration on every root, to minimize round-off errors.
    // At a repeated root the derivative is rounding noise (it vanishes exactly only for dyadic coefficients)
    // and the step would be O(1) garbage: skip it there, and keep a step only when it lowers the residual
    for (i = 0; i < *L; i++)
    {
      const double derivative = c + X[i] * (2.0 * b + X[i] * 3.0 * a);
      const double derivativeScale =
          std::abs(c) + std::abs(X[i]) * (2.0 * std::abs(b) + std::abs(X[i]) * 3.0 * std::abs(a));
      if (std::abs(derivative) <= epsilon * derivativeScale) continue;
      const double residual = d + X[i] * (c + X[i] * (b + X[i] * a));
      const double refined = X[i] - residual / derivative;
      if (std::abs(d + refined * (c + refined * (b + refined * a))) < std::abs(residual)) X[i] = refined;
    }
    if (*L == 3) std::sort(X, X + 3);
    for (i = 0; i < *L; i++) X[i] = std::ldexp(X[i], k);
    return 0;
  }
  else if (A[2] != 0.0)
  {
    // The quadratic a x^2 + 2 h x + c is solved in the variable x = 2^k y, with a brought into [1, 2) and k chosen so
    // that the roots y are of order one at most, as for the cubic: scaling by powers of two is exact.
    const int exponent = std::ilogb(A[2]);
    int k = std::numeric_limits<int>::min();
    if (A[1] != 0.0) k = std::ilogb(A[1]) - 1 - exponent;
    if (A[0] != 0.0) k = std::max(k, (std::ilogb(A[0]) - exponent + 1) >> 1);
    if (A[1] == 0.0 && A[0] == 0.0) k = 0;
    const double a = std::ldexp(A[2], -exponent);
    const double h = std::ldexp(A[1], -1 - exponent - k);
    const double c = std::ldexp(A[0], -exponent - 2 * k);

    // The discriminant h^2 - a c with the rounding errors of its two products. (The coefficients were divided by A[2]
    // first, and a repeated root was lost to a discriminant of a few ulps below zero. The products are volatile:
    // fast-math arithmetic is free to replace an error term that is written out by zero.)
    const volatile double square = h * h;
    const volatile double product = a * c;
    const volatile double squareError = std::fma(h, h, -square);
    const volatile double productError = std::fma(a, c, -product);
    const volatile double difference = square - product;
    double discriminant = difference + (squareError - productError);
    // (coefficients that are themselves rounded put a repeated root on either side of zero)
    if (discriminant < 0.0 && -discriminant <= epsilon * (square + std::abs(product))) discriminant = 0.0;
    if (discriminant >= 0.0)
    {
      // 2 real solutions (equal ones for a repeated root): the one of the larger magnitude without
      // cancellation, the other from their product c / a (it lost its digits for a small root)
      const double sum = -h - std::copysign(std::sqrt(discriminant), h);
      const double larger = sum / a;
      const double smaller = discriminant == 0.0 ? larger : (sum != 0.0 ? c / sum : 0.0);
      const double first = std::ldexp(larger, k);
      double second = std::ldexp(smaller, k);
      // (Roots more than a hundred and fifty orders of magnitude apart: on the scale of the larger one the
      // constant term is below the smallest normal number, and the smaller root, x^2 + 1e165 x + 1 = 0 at -1e-165,
      // came out as zero. It is their product A[0] / A[2] over the larger root, with the constant as it was given.)
      if (A[0] != 0.0 && sum != 0.0 && std::abs(c) < std::numeric_limits<double>::min())
      {
        second = A[0] / std::ldexp(sum, exponent + k);
      }
      X[0] = std::min(first, second);
      X[1] = std::max(first, second);
      *L = 2;
    }
    else
    {
      // no real solution
      *L = 0;
    }
  }
  else if (A[1] != 0.0)
  {
    // linear equation A[0] + A[1] x = 0
    X[0] = -A[0] / A[1];
    *L = 1;
  }
  else
  {
    // no equation
    *L = 0;
  }
  return 0;
}
