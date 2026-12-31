R"CLC(
// The largest (sigma / r)^6 at which a Lennard-Jones term of strength 4 epsilon is evaluated in single precision.
// The kernels hold two sites at 0.01 A (1 / r^2 <= 1e4), which keeps the energy 4 epsilon (sigma / r)^12 in range
// but not the gradient factor 12 * 4 epsilon (sigma / r)^6 (1/2 - (sigma / r)^6) / r^2: that is beyond a float for
// ordinary parameters (sigma 3.7 A with epsilon 150 K), and the infinity times a component of the separation that
// is zero is no number, in the force of the atom and in every sum it enters. With (sigma / r)^6 <= 2^k the factor
// is below 12 * 4 epsilon * 2^(2k) * 1e4 < 2^4 * 2^(e + 1) * 2^(2k) * 2^14, e the binary exponent of 4 epsilon
// (at least 0, so that the products without 4 epsilon are in range too, in whatever order they are taken), and
// k = (108 - e) / 2 rounded down keeps that at 2^127 or less, half the largest float (up to 4 epsilon = 2^109, far
// beyond any force field). It is reached only by a pair whose repulsion 4 epsilon (sigma / r)^12 is above 2^107
// (1e32) or, with 4 epsilon below one, that is closer than sigma / 512. A power of two taken from the exponent
// bits, with integer arithmetic only: the same number on every device and on the host
// (ClusterKernelDetail::lennardJonesBound, cluster_kernel.ixx), so that the terms that have to cancel each other
// (the pair kernel, the scaled pairs of the bonded kernel, the pair corrections of the polymer overlay) stay the
// same at the bound as below it. (Biased exponents: 235 = 108 + 127.)
DEVICE_FUNCTION float lennardJonesBound(float epsilon4)
{
  const uint exponent = min(max((AS_UINT(epsilon4) >> 23) & 0xFFu, 127u), 235u);
  return AS_FLOAT((127u + ((235u - exponent) >> 1)) << 23);
}

// The energy (without the shift) and the gradient factor of a Lennard-Jones term of strength 4 epsilon whose
// (sigma / r)^6 is held at 'bound', at the inverse squared separation 'invRR'. The pair kernel, the scaled pairs
// and the polymer overlay evaluate a term as it is and take these two in its place when its (sigma / r)^6 is above
// the bound, rather than a minimum in the middle of the expression: a compiler with relaxed arithmetic may group
// the expression differently around a minimum, which would move the last bit of pairs at ordinary separations.
// With a power of two for the bound the energy is rounded once, so that it is the same number wherever it is formed.
DEVICE_FUNCTION float2 lennardJonesAtBound(float epsilon4, float bound, float invRR)
{
  return FLOAT2(epsilon4 * (bound * bound - bound), 12.0f * epsilon4 * bound * (0.5f - bound) * invRR);
}

// Pair, scaled 1-4 and polymer terms share the same polynomial and gradient.
// Use the precomputed coefficients unless a mobile host has a distinct cutoff.
DEVICE_FUNCTION float2 switchedLJ(uint mode, float rs, float rc2, float guestRc2, float invWidth, float invRc3,
                                  float a12, float a6, float epsilon4, float sigma6, float rri3, float f,
                                  float r, float invR, float invRR)
{
  if (rc2 != guestRc2)
  {
    const float rc = sqrt(rc2);
    const float t = rs / rc;
    const float q = t * t * t;
    invWidth = 1.0f / (rc - rs);
    invRc3 = 1.0f / (rc2 * rc);
    a12 = 1.0f / (1.0f - q * q);
    a6 = 1.0f / (1.0f - q);
  }
  if (mode == 1u)
  {
    const float x = (r - rs) * invWidth;
    const float x2 = x * x;
    const float sw = 1.0f + x2 * x * (-10.0f + x * (15.0f - 6.0f * x));
    const float dsw = -30.0f * invWidth * x2 * (1.0f - x) * (1.0f - x);
    const float u = epsilon4 * (rri3 * rri3 - rri3);
    return FLOAT2(u * sw, f * sw + u * dsw * invR);
  }
  const float c6 = epsilon4 * sigma6;
  const float c12 = c6 * sigma6;
  const float invR3 = invR * invRR;
  const float invR4 = invR3 * invR;
  const float d3 = invR3 - invRc3;
  const float d6 = invR3 * invR3 - invRc3 * invRc3;
  return FLOAT2(a12 * c12 * d6 * d6 - a6 * c6 * d3 * d3,
                (-12.0f * a12 * c12 * d6 * invR3 * invR4 + 6.0f * a6 * c6 * d3 * invR4) * invR);
}
)CLC"
