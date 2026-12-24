// The same radial contractions in C++ and the OpenCL, Metal and CUDA source.
// dr points from the dipole to the charge, or from the second dipole to the first.
// fn = (1/r d/dr)^n V. The scalar radial functions retain backend-specific precision.
#define RASPA_DIPOLE_PAIRS(FN, S, V, DOT)                                                \
  FN S chargeDipole(S f1, S charge, V mu, V dr)                                          \
  {                                                                                      \
    return -charge * f1 * DOT(mu, dr);                                                   \
  }                                                                                      \
  FN S dipoleDipole(S f1, S f2, V mu, V nu, V dr)                                        \
  {                                                                                      \
    return -f1 * DOT(mu, nu) - f2 * DOT(mu, dr) * DOT(nu, dr);                           \
  }                                                                                      \
  FN V momentField(S f1, S f2, V mu, V dr)                                               \
  {                                                                                      \
    return f1 * mu + f2 * DOT(mu, dr) * dr;                                              \
  }                                                                                      \
  FN V chargeGradient(S f1, S f2, S q, V mu, V dr)                                       \
  {                                                                                      \
    return -q * momentField(f1, f2, mu, dr);                                             \
  }                                                                                      \
  FN V dipoleTransverse(V axis, V derivative, S squared)                                 \
  {                                                                                      \
    return derivative - (DOT(derivative, axis) / squared) * axis;                        \
  }                                                                                      \
  FN V dipolePairGradient(S f2, S f3, V mu, V nu, V dr)                                  \
  {                                                                                      \
    const S a = DOT(mu, dr), b = DOT(nu, dr);                                            \
    return -f2 * (DOT(mu, nu) * dr + a * nu + b * mu) - f3 * a * b * dr;                 \
  }
