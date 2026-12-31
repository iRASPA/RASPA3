#pragma once

// In a C++ module, include this header in the global module fragment, or
// define ORIENTATION_KERNEL_IMPORT_STD when including it after import std.
#ifndef ORIENTATION_KERNEL_IMPORT_STD
#include <cmath>
#include <cstring>
#endif

#if defined(__CUDACC__)
#define RASPA_ORIENTATION_HD __host__ __device__
#else
#define RASPA_ORIENTATION_HD
#endif

namespace OrientationKernel
{
// Callers convert energy coefficients to a common unit and supply minimum-image
// displacements. Radial pair terms are evaluated separately.
struct AngularMorse
{
  double D, a, r0, kappa, c0;
  double A, beta, rref, localKappa;
  double cutoff;
  // Gaussian shift of the Morse equilibrium distance in cosine space.
  // Amplitude in length units. The local exponential keeps its original center.
  double shift{}, shiftCos{}, shiftWidth{1.0};
  double switchOn{};  // Zero keeps the original unshifted cutoff.
};

struct Gaussian
{
  double r0, sigma, a0, a2, cutoff;
};

template <class V>
struct PairResult
{
  double energy;
  V first, second;  // Energy gradients with respect to the two input vectors.
  // An undefined axis or an exact overlap: the pair has no energy (the energy and gradients are zero), and the
  // caller has to reject the trial that holds it.
  bool overlap{false};
};

namespace Detail
{
template <class V>
RASPA_ORIENTATION_HD inline PairResult<V> overlap()
{
  // Undefined axes and exact overlaps must reject the trial. The flag says so, and not an infinite energy: the
  // callers are compiled with flags under which a function does not return an infinity, and the compiler was
  // free to take the test that leads here out with it.
  return {0.0, V{}, V{}, true};
}

// Whether a squared length is a finite number, read off its bits through a volatile copy. Under the same flags a
// comparison is made as if its operands are finite, so that a coordinate that is not a number passed the test of
// the cut-off or the test for a zero length, whichever the compiler made of them. (By reference: those flags also
// say of an argument taken by value that it is finite.)
RASPA_ORIENTATION_HD inline bool finiteNumber(const double& value)
{
  static_assert(sizeof(unsigned long long) == sizeof(double));
  unsigned long long pattern;
  std::memcpy(&pattern, &value, sizeof(pattern));
  volatile unsigned long long observed = pattern;
  const unsigned long long bits = observed;
  return ((bits >> 52) & 0x7FFull) != 0x7FFull;
}

// The first coordinate has length r, the second has length s. The energy
// depends on r and the cosine of their mutual angle, but not on s itself.
template <class V>
RASPA_ORIENTATION_HD inline PairResult<V> gradients(V u, V v, double r, double s, double c,
                                                    double energy, double dr, double dc)
{
  return {energy, u * dr + (v - u * c) * (dc / r), (u - v * c) * (dc / s)};
}
}  // namespace Detail

// Evaluate once per terminal site. With arguments Mg-O and C-O the Mg
// gradient is first, the C gradient second and the O gradient minus their sum.
template <class V>
RASPA_ORIENTATION_HD inline PairResult<V> angular(V mgMinusO, V cMinusO, const AngularMorse& p,
                                                  double* morseSum = nullptr, double* localSum = nullptr)
{
  const double r2 = V::dot(mgMinusO, mgMinusO);
  // (a length that is not finite is no distance beyond the cut-off: it is undefined, like a zero length)
  const bool finiteR = Detail::finiteNumber(r2);
  if (finiteR && r2 >= p.cutoff * p.cutoff) return {};
  const double s2 = V::dot(cMinusO, cMinusO);
  if (!(finiteR && Detail::finiteNumber(s2) && r2 > 0.0 && s2 > 0.0)) return Detail::overlap<V>();

  const double r = std::sqrt(r2), s = std::sqrt(s2);
  const V u = mgMinusO * (1.0 / r), v = cMinusO * (1.0 / s);
  const double c = V::dot(u, v), d = c - p.c0;
  double equilibrium = p.r0, dEquilibriumDc = 0.0;
  if (p.shift != 0.0)
  {
    const double z = (c - p.shiftCos) / p.shiftWidth;
    const double delta = p.shift * std::exp(-0.5 * z * z);
    equilibrium += delta;
    if (delta != 0.0) dEquilibriumDc = -delta * z / p.shiftWidth;
  }
  const double x = std::exp(-p.a * (r - equilibrium));
  const double prefactor = p.D * std::exp(-p.kappa * d * d) * x;
  const double morse = prefactor * (x - 2.0);
  const double local = p.A == 0.0 ? 0.0 : -p.A * std::exp(-p.beta * (r - p.rref) - p.localKappa * d * d);
  const double morseDr = 2.0 * p.a * prefactor * (1.0 - x);
  const double dr = morseDr - p.beta * local;
  // Only the Morse part depends on the shifted radius. At fixed r its
  // additional derivative is -(dU_M/dr) (d r_eq/dc).
  double dc = -2.0 * d * (p.kappa * morse + p.localKappa * local);
  if (p.shift != 0.0) dc -= morseDr * dEquilibriumDc;
  const double energy = morse + local;
  if (p.switchOn > 0.0 && r > p.switchOn)
  {
    // Quintic switch with zero first and second derivatives at both boundaries.
    const double width = p.cutoff - p.switchOn;
    const double t = (r - p.switchOn) / width;
    const double q = 1.0 - t;
    const double sw = q * q * q * (1.0 + t * (3.0 + 6.0 * t));
    const double dsw = -30.0 * t * t * q * q / width;
    if (morseSum) *morseSum += sw * morse;
    if (localSum) *localSum += sw * local;
    return Detail::gradients(u, v, r, s, c, sw * energy, sw * dr + dsw * energy, sw * dc);
  }
  if (morseSum) *morseSum += morse;
  if (localSum) *localSum += local;
  return Detail::gradients(u, v, r, s, c, energy, dr, dc);
}

// One Gaussian basis function per linker atom and guest molecule. The
// gradients for linker,C,O1,O2 are first,-first,second,-second respectively.
template <class V>
RASPA_ORIENTATION_HD inline PairResult<V> orient(V linkerMinusC, V o1MinusO2, const Gaussian& p,
                                                 double* radialSum = nullptr, double* p2Sum = nullptr)
{
  const double r2 = V::dot(linkerMinusC, linkerMinusC);
  const bool finiteR = Detail::finiteNumber(r2);
  if (finiteR && r2 >= p.cutoff * p.cutoff) return {};
  const double s2 = V::dot(o1MinusO2, o1MinusO2);
  if (!(finiteR && Detail::finiteNumber(s2) && r2 > 0.0 && s2 > 0.0 && p.sigma > 0.0)) return Detail::overlap<V>();

  const double r = std::sqrt(r2), s = std::sqrt(s2);
  const V u = linkerMinusC * (1.0 / r), v = o1MinusO2 * (1.0 / s);
  const double c = V::dot(u, v);
  const double t = (r - p.r0) / p.sigma;
  const double g = std::exp(-0.5 * t * t);
  const double energy = g * (p.a0 + p.a2 * (1.5 * c * c - 0.5));
  if (radialSum) *radialSum += g * p.a0;
  if (p2Sum) *p2Sum += g * p.a2 * (1.5 * c * c - 0.5);
  return Detail::gradients(u, v, r, s, c, energy, -t * energy / p.sigma, 3.0 * c * g * p.a2);
}
}  // namespace OrientationKernel

#undef RASPA_ORIENTATION_HD
