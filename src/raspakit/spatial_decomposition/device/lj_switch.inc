R"CLC(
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
