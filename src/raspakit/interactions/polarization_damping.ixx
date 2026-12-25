module;

export module interactions_polarization_damping;

import std;
import units;
import interactions_dipole_tensor;

export namespace Interactions::Polarization
{
// Exponential Thole screening of the *induced-induced* interaction.
// The long-range Ewald tensor is unchanged. For close pairs add the damped
// free-space tensor to -erf/r to avoid subtracting two singular tensors.
// f[n] = (1/r d/dr)^n V, including the derivative of the screening function.
inline std::array<double, 5> dampedRadial(double ewaldAlpha, double rr, double exponent)
{
  const double r = std::sqrt(rr);
  const double t = exponent * rr * r;
  if (t > 50.0) return DipoleTensor::radial(ewaldAlpha, rr, false);
  auto f = DipoleTensor::radial(ewaldAlpha, rr, true);
  const double c = Units::CoulombicConversionFactor;
  if (rr == 0.0)
  {
    f[1] -= c * exponent;
    return f;
  }
  const double decay = std::exp(-t);
  const double lambda3 = -std::expm1(-t);
  const double lambda5 = t < 1e-3 ? t * t * (0.5 + t * (-1.0 / 3.0 + t * (0.125 - t / 30.0))) : lambda3 - t * decay;
  const double lambda7 = lambda5 - 0.6 * t * t * decay;
  const double scale = c / (rr * r);
  f[1] -= scale * lambda3;
  f[2] += 3.0 * scale * lambda5 / rr;
  f[3] -= 15.0 * scale * lambda7 / (rr * rr);
  return f;
}
}  // namespace Interactions::Polarization
