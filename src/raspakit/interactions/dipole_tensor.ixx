module;

#include "bond_dipole_pair.inc"

export module interactions_dipole_tensor;

import std;
import double3;
import units;

// Point-moment contractions shared by permanent bonds and induced sites.
// No topology, molecule or polarization model enters these functions.
export namespace Interactions::DipoleTensor
{
RASPA_DIPOLE_PAIRS(inline, double, double3, double3::dot)

// f[n] = (1/r d/dr)^n C erfc(alpha r)/r, or -C erf(alpha r)/r for exclusions.
// Expand the latter at small r, including coincident charge and dipole centers.
inline std::array<double, 5> radial(double alpha, double rr, bool exclusion)
{
  const double c = Units::CoulombicConversionFactor;
  const double aa = alpha * alpha, x2 = aa * rr;
  double z = 2.0 * c * alpha * std::numbers::inv_sqrtpi;
  std::array<double, 5> f{};
  if (exclusion && x2 < 1.0)
  {
    double term = -z;
    for (int j = 0; j <= 18; ++j)
    {
      double value = term;
      for (int i = 0; i <= 4; ++i)
      {
        f[static_cast<std::size_t>(i)] += value / (2 * (i + j) + 1);
        value *= -2.0 * aa;
      }
      term *= -x2 / (j + 1);
    }
  }
  else
  {
    const double r = std::sqrt(rr);
    f[0] = c * (exclusion ? -std::erf(alpha * r) : std::erfc(alpha * r)) / r;
    z *= std::exp(-x2);
    for (int i = 1; i <= 4; ++i)
    {
      const auto n = static_cast<std::size_t>(i);
      f[n] = (-(2 * i - 1) * f[n - 1] - z) / rr;
      z *= -2.0 * aa;
    }
  }
  return f;
}
}  // namespace Interactions::DipoleTensor
