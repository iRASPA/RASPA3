module;

module mbx_device_electrostatics;

// Device source of the MBX electrostatics, in the kernel dialect of spatial_decomposition_device_kernels
// (spatial_decomposition/device/kernel_sources.ixx): written once, compiled by the OpenCL, Metal and CUDA contexts.
// It is the transcription of the CUDA extension of mbx/gpu-pme (guest_pme_cuda.cu, full_water.cu, full_co2.cu and
// their reciprocal operators), which names the MBX routines the physics follows.
//
// The floating-point type is REAL: the host prepends its definition, double where the device computes in double
// precision and float where it does not (Metal, OpenCL without cl_khr_fp64). RL(x) is a literal of that type.
//
//  - mbxFftStage: one radix-r stage of a Stockham autosort FFT along one axis of a complex mesh, for any radix (the
//    meshes of helPME have prime factors up to 13, and there is no FFT library on these devices). The stages of an
//    axis ping-pong between two meshes; the result is in natural order. Unnormalized, like FFTW.
//  - mbxFftNarrow / mbxFftWiden / mbxConvolveHalf: the same for a real mesh, on half of its spectrum.
//  - mbxSpread / mbxGather: the parameters of the sites onto the mesh and the mesh back onto the sites, with the
//    B-splines of helPME the host supplies. Every mesh point is written by one work-item that adds the sites of its
//    row in the order of the host: no atomics, and a result that does not depend on the scheduling.
//  - mbxConvolve: the influence function of helPME on the full spectrum. helPME holds the half spectrum
//    [b][a/2+1][c] and ends with a complex-to-real transform along a, which takes the other half as the conjugate
//    and drops the imaginary part of the two end planes: the factors below give the same real mesh.
//  - mbxAssign / mbxInterpolate: charges and dipoles onto the mesh and the potential and field back, for the
//    sixth-order splines of the full electrostatics.
//  - mbxRealPermanent: the real-space potential and field of the permanent charges with the Thole damping of MBX,
//    and the dipole tensors of the pairs within the cut-off (one row per site).
//  - mbxFrameworkField: the potential and field of a rigid framework at the sites (framework_field.cuh): its mesh
//    interpolated with the splines of the sites, and the real-space sum over its charges within the cut-off.
//  - mbxApplyField: the field of the dipoles: the tensors, the mesh part and the self term.
const char* const mbxDeviceKernelSource = R"CLC(
#define MBX_ORDER 6u

KERNEL void mbxFftStage(GLOBAL const REAL* RESTRICT inMesh, GLOBAL REAL* RESTRICT outMesh, GLOBAL const REAL* RESTRICT twiddle,
                        VALUE_ARG(uint, N), VALUE_ARG(uint, axisStride), VALUE_ARG(uint, s), VALUE_ARG(uint, r),
                        VALUE_ARG(uint, total), VALUE_ARG(REAL, direction) KERNEL_INDEX_ARGS)
{
  const uint g = GLOBAL_ID();
  if (g >= total) return;
  const uint pos = (g / axisStride) % N;
  const uint base = g - pos * axisStride;
  const uint q = pos % s;
  const uint t = pos / s;
  const uint j = t % r;
  const uint p = t / r;
  const uint m = N / (s * r);
  const uint rootStep = N / r;
  REAL sumRe = RL(0.0);
  REAL sumIm = RL(0.0);
  uint jk = 0u;
  for (uint k = 0; k < r; ++k)
  {
    const uint from = base + axisStride * (q + s * (p + k * m));
    // (j k mod r by addition: the product is past 32 bits for a radix above 65535)
    const uint e = rootStep * jk;
    jk += j;
    if (jk >= r) jk -= r;
    const REAL wr = twiddle[2 * e];
    const REAL wi = direction * twiddle[2 * e + 1];
    const REAL ar = inMesh[2 * from];
    const REAL ai = inMesh[2 * from + 1];
    sumRe += ar * wr - ai * wi;
    sumIm += ar * wi + ai * wr;
  }
  const uint e = s * j * p;
  const REAL wr = twiddle[2 * e];
  const REAL wi = direction * twiddle[2 * e + 1];
  outMesh[2 * g] = sumRe * wr - sumIm * wi;
  outMesh[2 * g + 1] = sumRe * wi + sumIm * wr;
}

// The real meshes of the particle-mesh Ewald need half of the spectrum along the first axis: N / 2 + 1 points, the
// rest being the conjugate. mbxFftNarrow is the last forward stage of that axis and writes the half only;
// mbxFftWiden is the first inverse stage of it and reads the other half as the conjugate, as the complex-to-real
// transform of FFTW does. The stages of the other two axes run on the half mesh in between.
KERNEL void mbxFftNarrow(GLOBAL const REAL* RESTRICT inMesh, GLOBAL REAL* RESTRICT outMesh,
                         GLOBAL const REAL* RESTRICT twiddle, VALUE_ARG(uint, N), VALUE_ARG(uint, s), VALUE_ARG(uint, r),
                         VALUE_ARG(uint, total), VALUE_ARG(REAL, direction) KERNEL_INDEX_ARGS)
{
  const uint g = GLOBAL_ID();
  if (g >= total) return;
  const uint halfN = N / 2u + 1u;
  const uint pos = g % halfN;
  const uint base = (g / halfN) * N;
  const uint q = pos % s;
  const uint t = pos / s;
  const uint j = t % r;
  const uint p = t / r;
  const uint m = N / (s * r);
  const uint rootStep = N / r;
  REAL sumRe = RL(0.0);
  REAL sumIm = RL(0.0);
  uint jk = 0u;
  for (uint k = 0; k < r; ++k)
  {
    const uint from = base + q + s * (p + k * m);
    // (j k mod r by addition: the product is past 32 bits for a radix above 65535)
    const uint e = rootStep * jk;
    jk += j;
    if (jk >= r) jk -= r;
    const REAL wr = twiddle[2 * e];
    const REAL wi = direction * twiddle[2 * e + 1];
    const REAL ar = inMesh[2 * from];
    const REAL ai = inMesh[2 * from + 1];
    sumRe += ar * wr - ai * wi;
    sumIm += ar * wi + ai * wr;
  }
  const uint e = s * j * p;
  const REAL wr = twiddle[2 * e];
  const REAL wi = direction * twiddle[2 * e + 1];
  outMesh[2 * g] = sumRe * wr - sumIm * wi;
  outMesh[2 * g + 1] = sumRe * wi + sumIm * wr;
}

KERNEL void mbxFftWiden(GLOBAL const REAL* RESTRICT inMesh, GLOBAL REAL* RESTRICT outMesh,
                        GLOBAL const REAL* RESTRICT twiddle, VALUE_ARG(uint, N), VALUE_ARG(uint, s), VALUE_ARG(uint, r),
                        VALUE_ARG(uint, total), VALUE_ARG(REAL, direction) KERNEL_INDEX_ARGS)
{
  const uint g = GLOBAL_ID();
  if (g >= total) return;
  const uint halfN = N / 2u + 1u;
  const uint pos = g % N;
  const uint base = (g / N) * halfN;
  const uint q = pos % s;
  const uint t = pos / s;
  const uint j = t % r;
  const uint p = t / r;
  const uint m = N / (s * r);
  const uint rootStep = N / r;
  REAL sumRe = RL(0.0);
  REAL sumIm = RL(0.0);
  uint jk = 0u;
  for (uint k = 0; k < r; ++k)
  {
    const uint column = q + s * (p + k * m);
    // (j k mod r by addition: the product is past 32 bits for a radix above 65535)
    const uint e = rootStep * jk;
    jk += j;
    if (jk >= r) jk -= r;
    const REAL wr = twiddle[2 * e];
    const REAL wi = direction * twiddle[2 * e + 1];
    REAL ar;
    REAL ai;
    if (column < halfN)
    {
      ar = inMesh[2 * (base + column)];
      ai = inMesh[2 * (base + column) + 1];
    }
    else
    {
      ar = inMesh[2 * (base + N - column)];
      ai = -inMesh[2 * (base + N - column) + 1];
    }
    sumRe += ar * wr - ai * wi;
    sumIm += ar * wi + ai * wr;
  }
  const uint e = s * j * p;
  const REAL wr = twiddle[2 * e];
  const REAL wi = direction * twiddle[2 * e + 1];
  outMesh[2 * g] = sumRe * wr - sumIm * wi;
  outMesh[2 * g + 1] = sumRe * wi + sumIm * wr;
}

KERNEL void mbxSpread(GLOBAL const int* RESTRICT starts, GLOBAL const REAL* RESTRICT splines,
                      GLOBAL const int* RESTRICT quanta, GLOBAL const REAL* RESTRICT parameters,
                      GLOBAL const uint* RESTRICT rowOffset, GLOBAL const int* RESTRICT members,
                      GLOBAL REAL* RESTRICT mesh, VALUE_ARG(uint, na), VALUE_ARG(uint, nb), VALUE_ARG(uint, nc),
                      VALUE_ARG(uint, order), VALUE_ARG(uint, degree), VALUE_ARG(uint, components),
                      VALUE_ARG(uint, total) KERNEL_INDEX_ARGS)
{
  const uint g = GLOBAL_ID();
  if (g >= total) return;
  const uint row = g / na;
  const int x = (int)(g % na);
  const int y = (int)(row % nb);
  const int z = (int)(row / nb);
  REAL sum = RL(0.0);
  for (uint entry = rowOffset[row]; entry < rowOffset[row + 1]; ++entry)
  {
    const uint site = (uint)members[entry];
    int dx = x - starts[3 * site];
    if (dx < 0) dx += (int)na;
    if (dx >= (int)order) continue;
    int dy = y - starts[3 * site + 1];
    if (dy < 0) dy += (int)nb;
    int dz = z - starts[3 * site + 2];
    if (dz < 0) dz += (int)nc;
    const uint axisRows = degree + 1u;
    for (uint component = 0; component < components; ++component)
    {
      const uint qa = (uint)quanta[3 * component];
      const uint qb = (uint)quanta[3 * component + 1];
      const uint qc = (uint)quanta[3 * component + 2];
      const REAL value = parameters[site * components + component];
      const REAL sc = splines[((site * 3u + 2u) * axisRows + qc) * order + (uint)dz];
      const REAL sb = splines[((site * 3u + 1u) * axisRows + qb) * order + (uint)dy];
      const REAL sa = splines[((site * 3u) * axisRows + qa) * order + (uint)dx];
      sum += ((value * sc) * sb) * sa;
    }
  }
  mesh[2 * g] = sum;
  mesh[2 * g + 1] = RL(0.0);
}

// the factor of helPME for the point (x, y, z) of the full spectrum
DEVICE_FUNCTION REAL mbxInfluence(GLOBAL const REAL* influence, uint x, uint y, uint z, uint na, uint nb, uint nc)
{
  const uint halfA = na / 2u + 1u;
  uint hx = x;
  uint hy = y;
  uint hz = z;
  if (x > na / 2u)
  {
    hx = na - x;
    hy = (nb - y) % nb;
    hz = (nc - z) % nc;
  }
  REAL factor = influence[(hy * halfA + hx) * nc + hz];
  if (hx == 0u || 2u * hx == na)
  {
    const uint my = (nb - hy) % nb;
    const uint mz = (nc - hz) % nc;
    factor = RL(0.5) * factor + RL(0.5) * influence[(my * halfA + hx) * nc + mz];
  }
  return factor;
}

KERNEL void mbxConvolve(GLOBAL const REAL* RESTRICT influence, GLOBAL REAL* RESTRICT mesh, VALUE_ARG(uint, na),
                        VALUE_ARG(uint, nb), VALUE_ARG(uint, nc), VALUE_ARG(uint, total) KERNEL_INDEX_ARGS)
{
  const uint g = GLOBAL_ID();
  if (g >= total) return;
  if (g == 0u)
  {
    mesh[0] = RL(0.0);
    mesh[1] = RL(0.0);
    return;
  }
  const uint row = g / na;
  const REAL factor = mbxInfluence(influence, g % na, row % nb, row / nb, na, nb, nc);
  mesh[2 * g] *= factor;
  mesh[2 * g + 1] *= factor;
}

// The influence function on the half spectrum of mbxFftNarrow: the layout of the mesh is [c][b][a/2+1].
KERNEL void mbxConvolveHalf(GLOBAL const REAL* RESTRICT influence, GLOBAL REAL* RESTRICT mesh, VALUE_ARG(uint, halfA),
                            VALUE_ARG(uint, nb), VALUE_ARG(uint, nc), VALUE_ARG(uint, total) KERNEL_INDEX_ARGS)
{
  const uint g = GLOBAL_ID();
  if (g >= total) return;
  if (g == 0u)
  {
    mesh[0] = RL(0.0);
    mesh[1] = RL(0.0);
    return;
  }
  const uint row = g / halfA;
  const REAL factor = influence[((row % nb) * halfA + g % halfA) * nc + row / nb];
  mesh[2 * g] *= factor;
  mesh[2 * g + 1] *= factor;
}

KERNEL void mbxGather(GLOBAL const int* RESTRICT starts, GLOBAL const REAL* RESTRICT splines,
                      GLOBAL const int* RESTRICT quanta, GLOBAL const REAL* RESTRICT mesh, GLOBAL REAL* RESTRICT output,
                      VALUE_ARG(uint, na), VALUE_ARG(uint, nb), VALUE_ARG(uint, nc), VALUE_ARG(uint, order),
                      VALUE_ARG(uint, degree), VALUE_ARG(uint, components), VALUE_ARG(uint, total) KERNEL_INDEX_ARGS)
{
  const uint g = GLOBAL_ID();
  if (g >= total) return;
  const uint component = g % components;
  const uint site = g / components;
  const uint axisRows = degree + 1u;
  const uint rowA = ((site * 3u) * axisRows + (uint)quanta[3 * component]) * order;
  const uint rowB = ((site * 3u + 1u) * axisRows + (uint)quanta[3 * component + 1]) * order;
  const uint rowC = ((site * 3u + 2u) * axisRows + (uint)quanta[3 * component + 2]) * order;
  const uint startA = (uint)starts[3 * site];
  const uint startB = (uint)starts[3 * site + 1];
  const uint startC = (uint)starts[3 * site + 2];
  REAL sum = RL(0.0);
  for (uint dz = 0; dz < order; ++dz)
  {
    const uint z = (startC + dz) % nc;
    for (uint dy = 0; dy < order; ++dy)
    {
      const uint y = (startB + dy) % nb;
      const uint line = (z * nb + y) * na;
      for (uint dx = 0; dx < order; ++dx)
      {
        const uint x = (startA + dx) % na;
        sum += mesh[2 * (line + x)] * splines[rowA + dx] * splines[rowB + dy] * splines[rowC + dz];
      }
    }
  }
  output[g] = sum;
}

// 'cell' holds the three lattice vectors (9) and the inverse (9), as the CUDA extension has them.
KERNEL void mbxAssign(GLOBAL const int* RESTRICT indices, GLOBAL const REAL* RESTRICT value,
                      GLOBAL const REAL* RESTRICT gradient, GLOBAL const REAL* RESTRICT charge,
                      GLOBAL const REAL* RESTRICT mu, GLOBAL const REAL* RESTRICT cell,
                      GLOBAL const uint* RESTRICT rowOffset, GLOBAL const int* RESTRICT members,
                      GLOBAL REAL* RESTRICT mesh, VALUE_ARG(uint, na), VALUE_ARG(uint, nb), VALUE_ARG(uint, nc),
                      VALUE_ARG(uint, useCharge), VALUE_ARG(uint, useMu), VALUE_ARG(uint, total) KERNEL_INDEX_ARGS)
{
  const uint g = GLOBAL_ID();
  if (g >= total) return;
  const uint row = g / na;
  const int x = (int)(g % na);
  const int y = (int)(row % nb);
  const int z = (int)(row / nb);
  REAL sum = RL(0.0);
  for (uint entry = rowOffset[row]; entry < rowOffset[row + 1]; ++entry)
  {
    const uint site = (uint)members[entry];
    const uint axis = 3u * site * MBX_ORDER;
    int dx = x - indices[axis];
    if (dx < 0) dx += (int)na;
    if (dx >= (int)MBX_ORDER) continue;
    int dy = y - indices[axis + MBX_ORDER];
    if (dy < 0) dy += (int)nb;
    int dz = z - indices[axis + 2u * MBX_ORDER];
    if (dz < 0) dz += (int)nc;
    const REAL a = value[axis + (uint)dx];
    const REAL b = value[axis + MBX_ORDER + (uint)dy];
    const REAL c = value[axis + 2u * MBX_ORDER + (uint)dz];
    REAL v = RL(0.0);
    if (useCharge != 0u) v = charge[site] * a * b * c;
    if (useMu != 0u)
    {
      const REAL m0 = mu[3 * site];
      const REAL m1 = mu[3 * site + 1];
      const REAL m2 = mu[3 * site + 2];
      const REAL fa = m0 * cell[9] + m1 * cell[12] + m2 * cell[15];
      const REAL fb = m0 * cell[10] + m1 * cell[13] + m2 * cell[16];
      const REAL fc = m0 * cell[11] + m1 * cell[14] + m2 * cell[17];
      v += fa * gradient[axis + (uint)dx] * b * c + fb * a * gradient[axis + MBX_ORDER + (uint)dy] * c +
           fc * a * b * gradient[axis + 2u * MBX_ORDER + (uint)dz];
    }
    sum += v;
  }
  mesh[2 * g] = sum;
  mesh[2 * g + 1] = RL(0.0);
}

KERNEL void mbxInterpolate(GLOBAL const int* RESTRICT indices, GLOBAL const REAL* RESTRICT value,
                           GLOBAL const REAL* RESTRICT gradient, GLOBAL const REAL* RESTRICT cell,
                           GLOBAL const REAL* RESTRICT mesh, GLOBAL REAL* RESTRICT phi, GLOBAL REAL* RESTRICT field,
                           VALUE_ARG(uint, na), VALUE_ARG(uint, nb), VALUE_ARG(uint, usePhi), VALUE_ARG(uint, useField),
                           VALUE_ARG(uint, sites) KERNEL_INDEX_ARGS)
{
  const uint site = GLOBAL_ID();
  if (site >= sites) return;
  const uint axis = 3u * site * MBX_ORDER;
  REAL v = RL(0.0);
  REAL ea = RL(0.0);
  REAL eb = RL(0.0);
  REAL ec = RL(0.0);
  for (uint dz = 0; dz < MBX_ORDER; ++dz)
  {
    const REAL c = value[axis + 2u * MBX_ORDER + dz];
    const REAL gc = gradient[axis + 2u * MBX_ORDER + dz];
    const uint z = (uint)indices[axis + 2u * MBX_ORDER + dz];
    for (uint dy = 0; dy < MBX_ORDER; ++dy)
    {
      const REAL b = value[axis + MBX_ORDER + dy];
      const REAL gb = gradient[axis + MBX_ORDER + dy];
      const uint line = (z * nb + (uint)indices[axis + MBX_ORDER + dy]) * na;
      for (uint dx = 0; dx < MBX_ORDER; ++dx)
      {
        const REAL u = mesh[2 * (line + (uint)indices[axis + dx])];
        const REAL a = value[axis + dx];
        v += u * a * b * c;
        ea -= u * gradient[axis + dx] * b * c;
        eb -= u * a * gb * c;
        ec -= u * a * b * gc;
      }
    }
  }
  if (usePhi != 0u) phi[site] = v;
  if (useField != 0u)
  {
    field[3 * site] = cell[9] * ea + cell[10] * eb + cell[11] * ec;
    field[3 * site + 1] = cell[12] * ea + cell[13] * eb + cell[14] * ec;
    field[3 * site + 2] = cell[15] * ea + cell[16] * eb + cell[17] * ec;
  }
}

// The regularized upper incomplete gamma function Q(3/4, x) (MBX fields.cpp).
DEVICE_FUNCTION REAL mbxGammaQ34(REAL x, REAL gamma34)
{
  if (x <= RL(0.0)) return RL(1.0);
  if (x > REAL_EXP_RANGE) return RL(0.0);
  const REAL a = RL(0.75);
  const REAL front = exp(a * log(x) - x) / gamma34;
  if (x < a + RL(1.0))
  {
    REAL term = RL(1.0) / a;
    REAL sum = term;
    for (int k = 1; k <= 128; ++k)
    {
      term *= x / (a + (REAL)k);
      sum += term;
      if (fabs(term) <= fabs(sum) * REAL_EPSILON) break;
    }
    return RL(1.0) - front * sum;
  }
  REAL b = x + RL(1.0) - a;
  REAL d = RL(1.0) / b;
  REAL c = REAL_HUGE;
  REAL h = d;
  for (int k = 1; k <= 200; ++k)
  {
    const REAL numerator = (REAL)k * (a - (REAL)k);
    b += RL(2.0);
    d = numerator * d + b;
    c = b + numerator / c;
    if (fabs(d) < REAL_TINY) d = REAL_TINY;
    if (fabs(c) < REAL_TINY) c = REAL_TINY;
    d = RL(1.0) / d;
    const REAL ratio = c * d;
    h *= ratio;
    if (fabs(ratio - RL(1.0)) < REAL_EPSILON) break;
  }
  return front * h;
}

// The Ewald parts of the pair functions without their 1/r singularities, for a = alpha r:
//   mbxEwaldFirst(a)  = (erf(a) / a - 2 exp(-a^2) / sqrt(pi)) / a^2
//   mbxEwaldSecond(a) = (3 mbxEwaldFirst(a) - 4 exp(-a^2) / sqrt(pi)) / a^2
// Both are finite at a = 0 (4 / (3 sqrt(pi)) and 8 / (5 sqrt(pi))); the differences lose every digit there, and the
// series take over below REAL_SERIES_LIMIT. In double precision that is 0.5, where the eleven terms are exact to
// rounding and the differences have lost two digits of sixteen. In single precision it is 1: the terms are exact
// to its rounding up to there, and the differences would lose two of its seven digits just above 0.5.
DEVICE_FUNCTION REAL mbxEwaldFirst(REAL a)
{
  const REAL twoInvSqrtPi = RL(1.12837916709551257390);
  const REAL a2 = a * a;
  if (a < REAL_SERIES_LIMIT)
  {
    return twoInvSqrtPi *
           (RL(2.0) / RL(3.0) +
            a2 * (RL(-2.0) / RL(5.0) +
                  a2 * (RL(1.0) / RL(7.0) +
                        a2 * (RL(-1.0) / RL(27.0) +
                              a2 * (RL(1.0) / RL(132.0) +
                                    a2 * (RL(-1.0) / RL(780.0) +
                                          a2 * (RL(1.0) / RL(5400.0) +
                                                a2 * (RL(-1.0) / RL(42840.0) +
                                                      a2 * (RL(1.0) / RL(383040.0) +
                                                            a2 * (RL(-1.0) / RL(3810240.0) +
                                                                  a2 * (RL(1.0) / RL(41731200.0))))))))))));
  }
  return (erf(a) / a - twoInvSqrtPi * exp(-a2)) / a2;
}

DEVICE_FUNCTION REAL mbxEwaldSecond(REAL a)
{
  const REAL twoInvSqrtPi = RL(1.12837916709551257390);
  const REAL a2 = a * a;
  if (a < REAL_SERIES_LIMIT)
  {
    return twoInvSqrtPi *
           (RL(4.0) / RL(5.0) +
            a2 * (RL(-4.0) / RL(7.0) +
                  a2 * (RL(2.0) / RL(9.0) +
                        a2 * (RL(-2.0) / RL(33.0) +
                              a2 * (RL(1.0) / RL(78.0) +
                                    a2 * (RL(-1.0) / RL(450.0) +
                                          a2 * (RL(1.0) / RL(3060.0) +
                                                a2 * (RL(-1.0) / RL(23940.0) +
                                                      a2 * (RL(1.0) / RL(211680.0) +
                                                            a2 * (RL(-1.0) / RL(2086560.0) +
                                                                  a2 * (RL(1.0) / RL(22680000.0))))))))))));
  }
  return (RL(3.0) * mbxEwaldFirst(a) - RL(2.0) * twoInvSqrtPi * exp(-a2)) / a2;
}

// (1 - exp(-u)) / u
DEVICE_FUNCTION REAL mbxDecay(REAL u)
{
  if (u < RL(0.25))
  {
    return RL(1.0) +
           u * (RL(-1.0) / RL(2.0) +
                u * (RL(1.0) / RL(6.0) +
                     u * (RL(-1.0) / RL(24.0) +
                          u * (RL(1.0) / RL(120.0) +
                               u * (RL(-1.0) / RL(720.0) +
                                    u * (RL(1.0) / RL(5040.0) +
                                         u * (RL(-1.0) / RL(40320.0) +
                                              u * (RL(1.0) / RL(362880.0) +
                                                   u * (RL(-1.0) / RL(3628800.0) +
                                                        u * (RL(1.0) / RL(39916800.0) +
                                                             u * (RL(-1.0) / RL(479001600.0))))))))))));
  }
  return (RL(1.0) - exp(-u)) / u;
}

// One work-item per receiving site. 'tensors' gets five values per pair (r, radial, iso), zero outside the cut-off.
// A pair without damping width (a site without polarizability factor) takes the undamped limit, which the CUDA
// extension reaches through 1e50 in double precision.
KERNEL void mbxRealPermanent(GLOBAL const REAL* RESTRICT position, GLOBAL const REAL* RESTRICT charge,
                             GLOBAL const REAL* RESTRICT factor, GLOBAL const REAL* RESTRICT cell,
                             GLOBAL const REAL* RESTRICT hostPhi, GLOBAL const REAL* RESTRICT hostField,
                             GLOBAL REAL* RESTRICT phi, GLOBAL REAL* RESTRICT field, GLOBAL REAL* RESTRICT tensors,
                             VALUE_ARG(uint, n), VALUE_ARG(uint, sitesPerMolecule), VALUE_ARG(REAL, cutoff2),
                             VALUE_ARG(REAL, alpha), VALUE_ARG(REAL, acc), VALUE_ARG(REAL, gamma34),
                             VALUE_ARG(REAL, intraFirst), VALUE_ARG(REAL, intraOther), VALUE_ARG(uint, exact),
                             VALUE_ARG(uint, useHost) KERNEL_INDEX_ARGS)
{
  const uint i = GLOBAL_ID();
  if (i >= n) return;
  const REAL invsqrtpi = RL(0.56418958354775628695);
  const REAL rix = position[3 * i];
  const REAL riy = position[3 * i + 1];
  const REAL riz = position[3 * i + 2];
  const REAL accRoot = sqrt(sqrt(acc));
  REAL sumphi = RL(0.0);
  REAL ex = RL(0.0);
  REAL ey = RL(0.0);
  REAL ez = RL(0.0);
  uint coincident = 0u;
  for (uint j = 0; j < n; ++j)
  {
    REAL rx = RL(0.0);
    REAL ry = RL(0.0);
    REAL rz = RL(0.0);
    REAL r2 = RL(0.0);
    REAL radial = RL(0.0);
    REAL iso = RL(0.0);
    const uint intra = (i / sitesPerMolecule == j / sitesPerMolecule) ? 1u : 0u;
    if (i != j)
    {
      const REAL dx = rix - position[3 * j];
      const REAL dy = riy - position[3 * j + 1];
      const REAL dz = riz - position[3 * j + 2];
      REAL u = cell[9] * dx + cell[12] * dy + cell[15] * dz;
      REAL v = cell[10] * dx + cell[13] * dy + cell[16] * dz;
      REAL w = cell[11] * dx + cell[14] * dy + cell[17] * dz;
      u -= floor(u + RL(0.5));
      v -= floor(v + RL(0.5));
      w -= floor(w + RL(0.5));
      rx = cell[0] * u + cell[3] * v + cell[6] * w;
      ry = cell[1] * u + cell[4] * v + cell[7] * w;
      rz = cell[2] * u + cell[5] * v + cell[8] * w;
      r2 = rx * rx + ry * ry + rz * rz;
      // a coincident pair of two molecules has no defined energy: the potential of the site is not a number
      if (r2 == RL(0.0) && intra == 0u) coincident = 1u;
    }
    // (the pairs of a molecule are excluded ones: the Ewald sum takes them out at any distance)
    if (r2 > RL(0.0) && (intra != 0u || r2 < cutoff2))
    {
      const REAL dist = sqrt(r2);
      const REAL ri1 = RL(1.0) / dist;
      const REAL ri2 = ri1 * ri1;
      const REAL arg = alpha * dist;
      const REAL h = RL(2.0) * invsqrtpi * alpha * exp(-arg * arg);
      const REAL fac = factor[i] * factor[j];
      const uint damped = fac > REAL_EPSILON ? 1u : 0u;
      const REAL inverseWidth = damped != 0u ? pow(fac, RL(-1.0) / RL(6.0)) : RL(0.0);
      const REAL inverseWidth2 = inverseWidth * inverseWidth;
      const REAL arg4 = r2 * r2 * inverseWidth2 * inverseWidth2;
      const REAL erfcArg = erfc(arg);
      // (for the pairs of a molecule -erf, not erfc - 1, and the field without the two terms that cancel)
      const REAL alpha3 = alpha * alpha * alpha;
      const REAL v = (intra != 0u ? -erf(arg) : erfcArg) * ri1;
      const REAL damp = (intra != 0u || damped == 0u) ? RL(0.0) : exp(-acc * arg4);
      REAL basis = v - damp * ri1;
      REAL radialField = (basis + h) * ri2;
      if (intra != 0u)
      {
        radialField = -alpha3 * mbxEwaldFirst(arg);
      }
      else if (damped != 0u && arg < RL(1.0))
      {
        // Two damped sites that are close: erfc(a) - exp(-u) is 1 - 1 there, over r and r^3, while the potential
        // stays bounded and the field goes to zero. With (1 - exp(-u)) / u and the Ewald part without its
        // singularity nothing cancels. (Not further out: there these two are 1/r^3 each and the sum exp(-a^2).)
        const REAL scaleCharges = acc * inverseWidth2 * inverseWidth2;
        const REAL decayCharges = mbxDecay(acc * arg4);
        basis = scaleCharges * r2 * dist * decayCharges - erf(arg) * ri1;
        radialField = scaleCharges * dist * decayCharges - alpha3 * mbxEwaldFirst(arg);
      }
      REAL s0 = basis;
      // (not for a site without charge, the oxygen of MB-pol water: its potential has the factor zero below)
      if (intra == 0u && damped != 0u && charge[j] != RL(0.0))
        s0 += accRoot * inverseWidth * gamma34 * mbxGammaQ34(acc * arg4, gamma34);
      const REAL e = charge[j] * radialField;
      sumphi += charge[j] * s0;
      ex += rx * e;
      ey += ry * e;
      ez += rz * e;
      // (the interaction of two induced dipoles is cut off within a molecule as well, as MBX and the CUDA kernels do)
      if (exact != 0u && r2 < cutoff2)
      {
        REAL add = RL(0.055);
        if (intra != 0u)
          add = ((i % sitesPerMolecule) == 0u || (j % sitesPerMolecule) == 0u) ? intraFirst : intraOther;
        const REAL b1 = (erfcArg * ri1 + h) * ri2;
        const REAL b2 = (RL(3.0) * b1 + RL(2.0) * alpha * alpha * h) * ri2;
        iso = b1;
        radial = b2;
        if (damped != 0u && arg >= RL(1.0))
        {
          // iso = b1 - exp(-u) / r^3 and radial = b2 - (3 + 4 u) exp(-u) / r^5 with u = add r^4 / width^4
          const REAL u = add * inverseWidth2 * inverseWidth2 * r2 * r2;
          const REAL decayed = exp(-u) * ri1 * ri2;
          iso = b1 - decayed;
          radial = b2 - (RL(3.0) + RL(4.0) * u) * decayed * ri2;
        }
        else if (damped != 0u)
        {
          // The same for two sites that are close, written without the 1/r^3 and 1/r^5 that cancel: the damped
          // tensor stays bounded where two sites meet, and a device in single precision keeps its digits (and does
          // not find infinity minus infinity). (Not further out: there the two terms below are 1/r^3 each and
          // their difference exp(-a^2), which the form above has without a difference.)
          const REAL scale = add * inverseWidth2 * inverseWidth2;
          const REAL u = scale * r2 * r2;
          const REAL decay = mbxDecay(u);
          iso = scale * dist * decay - alpha3 * mbxEwaldFirst(arg);
          radial = scale * ri1 * (RL(3.0) * decay - RL(4.0) * exp(-u)) - alpha3 * alpha * alpha * mbxEwaldSecond(arg);
        }
      }
    }
    if (exact != 0u)
    {
      const uint entry = 5u * (i * n + j);
      tensors[entry] = rx;
      tensors[entry + 1] = ry;
      tensors[entry + 2] = rz;
      tensors[entry + 3] = radial;
      tensors[entry + 4] = iso;
    }
  }
  REAL total = sumphi - RL(2.0) * invsqrtpi * alpha * charge[i];
  if (useHost != 0u)
  {
    total += hostPhi[i];
    ex += hostField[3 * i];
    ey += hostField[3 * i + 1];
    ez += hostField[3 * i + 2];
  }
  if (coincident != 0u) total = REAL_NOT_A_NUMBER;
  phi[i] += total;
  field[3 * i] += ex;
  field[3 * i + 1] += ey;
  field[3 * i + 2] += ez;
}

// The potential and field of the charges of a rigid framework at the sites (MBXEngine: sampleHostField). `mesh` is
// the reciprocal potential of the framework on the mesh of the molecules (real, the first index fastest), `cell` the
// lattice vectors and their inverse as in mbxRealPermanent. A site on a framework charge has no potential.
KERNEL void mbxFrameworkField(GLOBAL const int* RESTRICT indices, GLOBAL const REAL* RESTRICT value,
                              GLOBAL const REAL* RESTRICT gradient, GLOBAL const REAL* RESTRICT cell,
                              GLOBAL const REAL* RESTRICT mesh, GLOBAL const REAL* RESTRICT position,
                              GLOBAL const REAL* RESTRICT hostPosition, GLOBAL const REAL* RESTRICT hostCharge,
                              GLOBAL REAL* RESTRICT phi, GLOBAL REAL* RESTRICT field, VALUE_ARG(uint, na),
                              VALUE_ARG(uint, nb), VALUE_ARG(uint, hosts), VALUE_ARG(REAL, cutoff2),
                              VALUE_ARG(REAL, alpha), VALUE_ARG(uint, sites) KERNEL_INDEX_ARGS)
{
  const uint site = GLOBAL_ID();
  if (site >= sites) return;
  const REAL invsqrtpi = RL(0.56418958354775628695);
  const uint axis = 3u * site * MBX_ORDER;
  REAL v = RL(0.0);
  REAL ea = RL(0.0);
  REAL eb = RL(0.0);
  REAL ec = RL(0.0);
  for (uint dz = 0; dz < MBX_ORDER; ++dz)
  {
    const REAL c = value[axis + 2u * MBX_ORDER + dz];
    const REAL gc = gradient[axis + 2u * MBX_ORDER + dz];
    const uint z = (uint)indices[axis + 2u * MBX_ORDER + dz];
    for (uint dy = 0; dy < MBX_ORDER; ++dy)
    {
      const REAL b = value[axis + MBX_ORDER + dy];
      const REAL gb = gradient[axis + MBX_ORDER + dy];
      const uint line = (z * nb + (uint)indices[axis + MBX_ORDER + dy]) * na;
      for (uint dx = 0; dx < MBX_ORDER; ++dx)
      {
        const REAL u = mesh[line + (uint)indices[axis + dx]];
        const REAL a = value[axis + dx];
        v += u * a * b * c;
        ea -= u * gradient[axis + dx] * b * c;
        eb -= u * a * gb * c;
        ec -= u * a * b * gc;
      }
    }
  }
  REAL ex = cell[9] * ea + cell[10] * eb + cell[11] * ec;
  REAL ey = cell[12] * ea + cell[13] * eb + cell[14] * ec;
  REAL ez = cell[15] * ea + cell[16] * eb + cell[17] * ec;
  const REAL rix = position[3 * site];
  const REAL riy = position[3 * site + 1];
  const REAL riz = position[3 * site + 2];
  uint coincident = 0u;
  for (uint j = 0; j < hosts; ++j)
  {
    const REAL dx = rix - hostPosition[3 * j];
    const REAL dy = riy - hostPosition[3 * j + 1];
    const REAL dz = riz - hostPosition[3 * j + 2];
    REAL u = cell[9] * dx + cell[12] * dy + cell[15] * dz;
    REAL w = cell[10] * dx + cell[13] * dy + cell[16] * dz;
    REAL t = cell[11] * dx + cell[14] * dy + cell[17] * dz;
    u -= floor(u + RL(0.5));
    w -= floor(w + RL(0.5));
    t -= floor(t + RL(0.5));
    const REAL rx = cell[0] * u + cell[3] * w + cell[6] * t;
    const REAL ry = cell[1] * u + cell[4] * w + cell[7] * t;
    const REAL rz = cell[2] * u + cell[5] * w + cell[8] * t;
    const REAL r2 = rx * rx + ry * ry + rz * rz;
    // (a site on a charge, to any distance of meaning: the field of a closer one is past the range of the numbers
    // in single precision while its potential is not, and the site would be reported as a failure of the device)
    if (r2 < RL(1.0e-20)) coincident = 1u;
    if (r2 > RL(0.0) && r2 < cutoff2)
    {
      const REAL dist = sqrt(r2);
      const REAL arg = alpha * dist;
      const REAL screened = erfc(arg) / dist;
      const REAL e = hostCharge[j] * (screened + RL(2.0) * invsqrtpi * alpha * exp(-arg * arg)) / r2;
      v += hostCharge[j] * screened;
      ex += rx * e;
      ey += ry * e;
      ez += rz * e;
    }
  }
  if (coincident != 0u) v = REAL_NOT_A_NUMBER;
  phi[site] = v;
  field[3 * site] = ex;
  field[3 * site + 1] = ey;
  field[3 * site + 2] = ez;
}

// result = T u: the tensors of the pairs, the mesh part and the self term of the dipoles u.
KERNEL void mbxApplyField(GLOBAL const REAL* RESTRICT tensors, GLOBAL const REAL* RESTRICT dipoles,
                          GLOBAL const REAL* RESTRICT reciprocal, GLOBAL REAL* RESTRICT result, VALUE_ARG(uint, n),
                          VALUE_ARG(REAL, self) KERNEL_INDEX_ARGS)
{
  const uint i = GLOBAL_ID();
  if (i >= n) return;
  REAL x = RL(0.0);
  REAL y = RL(0.0);
  REAL z = RL(0.0);
  for (uint j = 0; j < n; ++j)
  {
    const uint entry = 5u * (i * n + j);
    const REAL rx = tensors[entry];
    const REAL ry = tensors[entry + 1];
    const REAL rz = tensors[entry + 2];
    const REAL radial = tensors[entry + 3];
    const REAL iso = tensors[entry + 4];
    const REAL ux = dipoles[3 * j];
    const REAL uy = dipoles[3 * j + 1];
    const REAL uz = dipoles[3 * j + 2];
    if (ux == RL(0.0) && uy == RL(0.0) && uz == RL(0.0)) continue;
    const REAL rd = radial * (rx * ux + ry * uy + rz * uz);
    x += rd * rx - iso * ux;
    y += rd * ry - iso * uy;
    z += rd * rz - iso * uz;
  }
  result[3 * i] = x + reciprocal[3 * i] + self * dipoles[3 * i];
  result[3 * i + 1] = y + reciprocal[3 * i + 1] + self * dipoles[3 * i + 1];
  result[3 * i + 2] = z + reciprocal[3 * i + 2] + self * dipoles[3 * i + 2];
}
)CLC";
