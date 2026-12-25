module;

module spatial_decomposition_device_kernels;

// Device source of the particle-mesh Ewald sum: the device transcription of PPPM (pppm.cpp) over the slots of
// the pair kernel, in the kernel dialect of kernel_sources.ixx.
//
//  - spreadCharges: cardinal B-spline charge assignment of every charged slot onto the mesh. Not every device
//    has floating-point atomics (OpenCL 1.2 has none), so the mesh is accumulated in 32-bit fixed point with
//    integer atomics: order independent, hence bit-reproducible.
//  - The 3D transform is real-to-complex: the charge mesh is real, so only the half spectrum kz = 0..Kz/2 is
//    computed and stored ((ix Ky + iy) Hz + kz with Hz = Kz/2 + 1). All transforms are unnormalized (like FFTW) and
//    use one Stockham autosort FFT (radices 2, 3, 4, 5, twiddles from a table) per line in local memory; a
//    work-group handles a tile of adjacent lines so that the global loads coalesce on the strided axes.
//  - fftRealForward: the z lines. Reads the fixed-point charge mesh (converting it to single precision and zeroing
//    it for the next step), packs the even and odd samples into a complex line of length M = Kz/2, transforms it
//    and unpacks the half spectrum X[k] = E[k] + W^k O[k] (E, O: the spectra of the even and odd samples).
//  - fftLines: the complex y and x lines of the half spectrum, forward and backward by a direction flag.
//  - fftRealBackward: the inverse of fftRealForward, writing the real potential mesh.
//  - applyInfluence: multiplies the half spectrum with G(m) = C 2 pi / V exp(-k^2 / 4 alpha^2) / k^2 |b|^2 computed
//    on the fly (so a cell change costs nothing extra) and reduces per work-group the reciprocal energy, its
//    strain derivative and the single-ion sums of the net-charge correction (the interior kz planes count twice
//    for their conjugate partners).
//  - interpolateForces: the gradient dE/dr of every charged slot from the potential mesh with the analytic
//    B-spline derivatives, added to the force of the slot.
//
// The B-spline order is a compile-time constant (MESH_ORDER, set when the program is built) so that the weight
// arrays live in registers.
const char* const deviceKernelMeshSource = R"CLC(
#define NO_ATOM 0xFFFFFFFFu
#define TWO_PI 6.283185307179586f
#define INFLUENCE_GROUP 128
#define INFLUENCE_PARTIALS 14
#define INFLUENCE_POINTS 8

typedef struct
{
  float inverseCell[9];  // ax ay az bx by bz cx cy cz (columns) of the inverse cell matrix
  float scale;           // fixed-point scale of the charge mesh
  float inverseScale;
  float prefactor;       // C 2 pi / V
  float alphaFactor;     // -1 / (4 alpha^2)
  float inverseFourAlphaSquared;
  uint meshX, meshY, meshZ;
  uint numberOfSlots;
  uint axisCount, isotropicTensor, padding[4];
} MeshParameters;

// Only a cached fixed-bond solve appends the axis parameters.
typedef struct
{
  MeshParameters mesh;
  float axes[32][4];
} FixedMeshParameters;

DEVICE_FUNCTION float3 fractional(float3 r, CONSTANT const float* ic)
{
  float3 s;
  s.x = ic[0] * r.x + ic[3] * r.y + ic[6] * r.z;
  s.y = ic[1] * r.x + ic[4] * r.y + ic[7] * r.z;
  s.z = ic[2] * r.x + ic[5] * r.y + ic[8] * r.z;
  return s - floor(s);
}

DEVICE_FUNCTION void bsplineWeights(float w, PRIVATE float* weights, PRIVATE float* derivatives)
{
  float unused[MESH_ORDER];
  spline(w, weights, derivatives, unused);
}

// anchor (mesh point at or below the atom) and the fractional offset along one axis
DEVICE_FUNCTION int anchor(float s, uint K, PRIVATE float* w)
{
  const float u = min(s * (float)K, nextafter((float)K, 0.0f));
  // (held at zero from below as well: a position that is not finite converts to the most negative integer, and
  // the spreading then wrote far outside the mesh)
  const int k0 = max(min((int)u, (int)K - 1), 0);
  *w = u - (float)k0;
  return k0;
}

DEVICE_FUNCTION void spreadCharge(float4 r, CONSTANT const MeshParameters* p, GLOBAL int* mesh)
{
  const float q = r.w;
  if (q == 0.0f) return;
  const float3 s = fractional(r.xyz, p->inverseCell);
  float wx, wy, wz;
  const int kx0 = anchor(s.x, p->meshX, &wx);
  const int ky0 = anchor(s.y, p->meshY, &wy);
  const int kz0 = anchor(s.z, p->meshZ, &wz);
  float mx[MESH_ORDER], my[MESH_ORDER], mz[MESH_ORDER], dummy[MESH_ORDER];
  bsplineWeights(wx, mx, dummy);
  bsplineWeights(wy, my, dummy);
  bsplineWeights(wz, mz, dummy);
  const int Kx = (int)p->meshX, Ky = (int)p->meshY, Kz = (int)p->meshZ;
  const float scale = q * p->scale;
#pragma unroll
  for (uint a = 0; a < MESH_ORDER; ++a)
  {
    int ix = kx0 - (int)a;
    if (ix < 0) ix += Kx;
    const float qx = scale * mx[a];
#pragma unroll
    for (uint b = 0; b < MESH_ORDER; ++b)
    {
      int iy = ky0 - (int)b;
      if (iy < 0) iy += Ky;
      const float qxy = qx * my[b];
      GLOBAL int* row = mesh + ((uint)ix * (uint)Ky + (uint)iy) * (uint)Kz;
#pragma unroll
      for (uint c = 0; c < MESH_ORDER; ++c)
      {
        int iz = kz0 - (int)c;
        if (iz < 0) iz += Kz;
        ATOMIC_ADD_INT(row + iz, (int)rint(qxy * mz[c]));
      }
    }
  }
}

DEVICE_FUNCTION bool spreadMoment(float4 r, float4 mu, CONSTANT const MeshParameters* p, GLOBAL int* mesh,
                                  GLOBAL const float2* weights, uint site, uint count, bool checked)
{
  if (mu.x == 0.0f && mu.y == 0.0f && mu.z == 0.0f) return false;
  bool overflow = false;
  DipoleAxis x, y, z;
  if (count)
  {
    x.anchor = max(min((int)r.x, (int)p->meshX - 1), 0);
    y.anchor = max(min((int)r.y, (int)p->meshY - 1), 0);
    z.anchor = max(min((int)r.z, (int)p->meshZ - 1), 0);
#pragma unroll
    for (uint k = 0; k < MESH_ORDER; ++k)
    {
      const float2 wx = weights[site + (3*k    )*count];
      const float2 wy = weights[site + (3*k + 1)*count];
      const float2 wz = weights[site + (3*k + 2)*count];
      x.w[k] = wx.x; x.d[k] = wx.y;
      y.w[k] = wy.x; y.d[k] = wy.y;
      z.w[k] = wz.x; z.d[k] = wz.y;
    }
  }
  else
  {
    dipoleAxis(r.x, p->meshX, &x);
    dipoleAxis(r.y, p->meshY, &y);
    dipoleAxis(r.z, p->meshZ, &z);
  }
  for (uint i = 0; i < MESH_ORDER; ++i)
    for (uint j = 0; j < MESH_ORDER; ++j)
    {
      const uint ix = dipoleIndex(x.anchor, i, p->meshX), iy = dipoleIndex(y.anchor, j, p->meshY);
      GLOBAL int* row = mesh + (ix * p->meshY + iy) * p->meshZ;
      const float xy = mu.x * x.d[i] * y.w[j] + mu.y * x.w[i] * y.d[j];
      const float zw = mu.z * x.w[i] * y.w[j];
#pragma unroll
      for (uint k = 0; k < MESH_ORDER; ++k)
      {
        const uint iz = dipoleIndex(z.anchor, k, p->meshZ);
        const int delta = (int)rint(p->scale * (xy * z.w[k] + zw * z.d[k]));
        const int previous = ATOMIC_ADD_INT(row + iz, delta);
        if (checked)
        {
          // A dense stencil can overflow even with individually bounded moments.
          // Test for a sign change on same-sign addition in unsigned arithmetic.
          const uint a = (uint)previous, b = (uint)delta;
          overflow |= ((~(a ^ b) & (a ^ (a + b))) >> 31) != 0u;
        }
      }
    }
  return overflow;
}

// Carry each site's overflow bit in the spare moment lane through interpolation
// to the curvature reduction. No extra atomics or host readback are needed.
KERNEL void spreadMutual(GLOBAL float4* RESTRICT sites, CONSTANT const MeshParameters* p,
                         GLOBAL int* RESTRICT mesh, VALUE_ARG(uint, count) KERNEL_INDEX_ARGS)
{
  const uint site = GLOBAL_ID();
  if (site >= count) return;
  const bool overflow = spreadMoment(sites[2*site], sites[2*site+1], p, mesh, 0, 0u, 0u, true);
  sites[2*site+1].w = overflow ? 1.0f : 0.0f;
}

KERNEL void spreadCharges(GLOBAL const float4* RESTRICT position,  // x, y, z, charge per slot
                            CONSTANT const MeshParameters* p,
                            GLOBAL int* RESTRICT mesh, GLOBAL const uint* slots,
                            VALUE_ARG(uint, first), VALUE_ARG(uint, count) KERNEL_INDEX_ARGS)
{
  const uint i = GLOBAL_ID();
  if (i >= (count ? count : p->numberOfSlots)) return;
  const uint slot = count ? slots[first + i] : i;
  spreadCharge(position[slot], p, mesh);
}

KERNEL void spreadDipoles(GLOBAL const float4* RESTRICT sites, CONSTANT const MeshParameters* p,
                          GLOBAL int* RESTRICT mesh, VALUE_ARG(uint, count), VALUE_ARG(uint, first),
                          GLOBAL const uint* axisIndices, VALUE_ARG(uint, axis) KERNEL_INDEX_ARGS)
{
  const uint site = first + GLOBAL_ID();
  if (site >= count) return;
  const float4 r = sites[2*site];
  float4 mu = sites[2*site+1];
  if (axis)
  {
    if (p->isotropicTensor)
    {
      if (axis > 1u) mu = AS_FLOAT(axisIndices[5u * (site - first) + axis - 2u]) * mu;
    }
    else if (axisIndices[site - first] != axis) return;
  }
  spreadMoment(r, mu, p, mesh, 0, 0u, 0u, false);
}

// Each group processes one consecutive slice of a guest. Packing only occupied
// slices avoids padding all species to the largest population in the batch.
KERNEL void spreadGuests(GLOBAL const float4* position, GLOBAL const uint* slots, GLOBAL const float4* sites,
                         CONSTANT const MeshParameters* p, GLOBAL int* mesh, GLOBAL const uint4* slices,
                         VALUE_ARG(uint, first) KERNEL_INDEX_ARGS)
{
  const uint4 slice = slices[first + GROUP_ID()];
  if (LOCAL_ID() >= slice.y) return;
  const uint i = slice.x + LOCAL_ID();
  if (slice.w) spreadMoment(sites[2*i], sites[2*i+1], p, mesh + slice.z, 0, 0u, 0u, false);
  else spreadCharge(position[slots[i]], p, mesh + slice.z);
}

// Keep the induced and permanent spline recurrences in separate kernels.
// Inlining both corrupts the order-six permanent spread on Metal.
KERNEL void spreadGuestProbes(GLOBAL const float4* probes, CONSTANT const MeshParameters* p, GLOBAL int* mesh,
                              GLOBAL const uint4* slices, VALUE_ARG(uint, first) KERNEL_INDEX_ARGS)
{
  const uint4 slice = slices[first + GROUP_ID()];
  if (LOCAL_ID() >= slice.y) return;
  const uint i = slice.x + LOCAL_ID();
  if (probes[2*i].w > 0.0f) spreadMoment(probes[2*i], probes[2*i+1], p, mesh + slice.z, 0, 0u, 0u, false);
}

// Inlining both spline recurrences into one Metal kernel changes the
// order-six field and curvatures on Apple GPUs. Keep the routines separate
// while retaining one dispatch for the two sets of sites.
#ifdef __METAL_VERSION__
#define MESH_GATHER __attribute__((noinline)) static
#else
#define MESH_GATHER DEVICE_FUNCTION
#endif

// Modes 0/1 set/add the permanent dipole gradients. Mode 2 saves all six independent
// curvatures until polarization has determined the moment. The unused moment slot holds xy,xz,yz.
// Mode 3 sets the fixed contribution. Mode 4 only interpolates the field for PCG.
MESH_GATHER void interpolateSite(GLOBAL float4* sites, CONSTANT const MeshParameters* p,
                                     GLOBAL const float* potential, GLOBAL float4* gradients,
                                     uint site, uint mode, uint fixedStart, GLOBAL float2* weights, uint stride)
{
  const float4 r = sites[2*site], mu = sites[2*site+1];
  if (mode == 2u && r.w < 0.0f)
  {
    gradients[2*site] = gradients[2*site+1] = FLOAT4(0.0f, 0.0f, 0.0f, 0.0f);
    return;
  }
  DipoleAxis x, y, z;
  dipoleAxis(r.x, p->meshX, &x);
  dipoleAxis(r.y, p->meshY, &y);
  dipoleAxis(r.z, p->meshZ, &z);
  // The inverse FFT has finished with the working spectrum. Reuse it until
  // the next forward FFT to carry exactly the same spline to the induced spread.
  if (stride && r.w > 0.0f)
  {
#pragma unroll
    for (uint k = 0; k < MESH_ORDER; ++k)
    {
      weights[site + (3*k    )*stride] = FLOAT2(x.w[k], x.d[k]);
      weights[site + (3*k + 1)*stride] = FLOAT2(y.w[k], y.d[k]);
      weights[site + (3*k + 2)*stride] = FLOAT2(z.w[k], z.d[k]);
    }
  }
  float4 g = FLOAT4(0.0f, 0.0f, 0.0f, 0.0f), m = g, crossTerms = g;
  for (uint i = 0; i < MESH_ORDER; ++i)
    for (uint j = 0; j < MESH_ORDER; ++j)
    {
      const uint ix = dipoleIndex(x.anchor, i, p->meshX), iy = dipoleIndex(y.anchor, j, p->meshY);
      GLOBAL const float* row = potential + (ix * p->meshY + iy) * p->meshZ;
      float phi = 0.0f, dz = 0.0f, ddz = 0.0f;
#pragma unroll
      for (uint k = 0; k < MESH_ORDER; ++k)
      {
        const float v = 2.0f * row[dipoleIndex(z.anchor, k, p->meshZ)];
        phi += v * z.w[k];
        dz += v * z.d[k];
        if (mode != 4u && (mode != 2u || r.w > 0.0f)) ddz += v * z.dd[k];
      }
      const float w = x.w[i] * y.w[j], dx = x.d[i] * y.w[j], dy = x.w[i] * y.d[j], dxy = x.d[i] * y.d[j];
      m.x += dx * phi;
      m.y += dy * phi;
      m.z += w * dz;
      if (mode == 2u && r.w > 0.0f)
      {
        g.x += x.dd[i] * y.w[j] * phi;
        g.y += x.w[i] * y.dd[j] * phi;
        g.z += w * ddz;
        crossTerms.x += dxy * phi;
        crossTerms.y += dx * dz;
        crossTerms.z += dy * dz;
      }
      else if (mode != 2u && mode != 4u)
      {
        g.x += (mu.x * x.dd[i] * y.w[j] + mu.y * dxy) * phi + mu.z * dx * dz;
        g.y += (mu.x * dxy + mu.y * x.w[i] * y.dd[j]) * phi + mu.z * dy * dz;
        g.z += (mu.x * dx + mu.y * dy) * dz + mu.z * w * ddz;
      }
    }
  if (mode == 2u) sites[2*site+1] = crossTerms;
  if (mode == 4u) m.w = mu.w;
  // Mode 3 saves the fixed-only response. Subtract it before adding any induced response.
  if (mode == 0u && site >= fixedStart)
  {
    g = g - gradients[2*site];
    m = m - gradients[2*site+1];
  }
  if (mode == 1u)
  {
    g += gradients[2*site];
    m += gradients[2*site+1];
  }
  gradients[2*site] = g;
  gradients[2*site+1] = m;
}

KERNEL void interpolateDipoles(GLOBAL float4* RESTRICT sites, CONSTANT const MeshParameters* p,
                               GLOBAL const float* RESTRICT potential, GLOBAL float4* RESTRICT gradients,
                               VALUE_ARG(uint, count), VALUE_ARG(uint, mode), VALUE_ARG(uint, fixedStart) KERNEL_INDEX_ARGS)
{
  const uint site = (mode == 3u || mode == 1u ? fixedStart : 0u) + GLOBAL_ID();
  if (site < count) interpolateSite(sites, p, potential, gradients, site, mode, fixedStart, 0, 0u);
}

KERNEL void spreadInduced(GLOBAL const float4* RESTRICT sites, CONSTANT const MeshParameters* p,
                          GLOBAL int* RESTRICT mesh, GLOBAL const float2* RESTRICT weights,
                          VALUE_ARG(uint, count) KERNEL_INDEX_ARGS)
{
  const uint site = GLOBAL_ID();
  if (site >= count) return;
  const float4 r = sites[2*site], mu = sites[2*site+1];
  if (r.w <= 0.0f) return;
  spreadMoment(r, mu, p, mesh, weights, site, count, false);
}

DEVICE_FUNCTION float2 cmul(float2 a, float2 b) { return FLOAT2(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x); }
DEVICE_FUNCTION float2 rotate90(float2 a, float sign) { return FLOAT2(-sign * a.y, sign * a.x); }  // sign * i * a
DEVICE_FUNCTION float2 conjugate(float2 a) { return FLOAT2(a.x, -a.y); }

// Quotient and remainder of a / d for a small a (below 2^20) through the single-precision reciprocal of d, with
// a correction of the rounding: cheaper than the integer division on the device.
DEVICE_FUNCTION uint divideBy(uint a, uint d, float inverse, PRIVATE uint* remainder)
{
  uint q = (uint)((float)a * inverse);
  int r = (int)a - (int)(q * d);
  if (r < 0)
  {
    --q;
    r += (int)d;
  }
  else if (r >= (int)d)
  {
    ++q;
    r -= (int)d;
  }
  *remainder = (uint)r;
  return q;
}

// One Stockham stage of radix R over the tile: j-th butterfly of the t-th line (Govindaraju et al., 2008).
// `sign` is -1 for the forward and +1 for the backward transform. The tile is a power of two (tileShift lines).
// The work-items of the group (lid of groupSize) stride over the butterflies.
#define STAGE_HEAD(R)                                                                 \
  const uint NR = N / R;                                                              \
  const uint work = NR << tileShift;                                                  \
  const uint twiddleStride = NR / Ns;                                                 \
  const float inverseNs = 1.0f / (float)Ns;                                           \
  const uint tileMask = (1u << tileShift) - 1u;                                       \
  for (uint idx = lid; idx < work; idx += groupSize)                                  \
  {                                                                                   \
    const uint t = idx & tileMask;                                                    \
    const uint j = idx >> tileShift;                                                  \
    uint k = 0u;                                                                      \
    const uint block = Ns == 1u ? j : divideBy(j, Ns, inverseNs, &k);                  \
    const uint idxD = block * Ns * R + k;                                             \
    float2 v[R];                                                                      \
    for (uint r = 0; r < R; ++r) v[r] = in[((j + r * NR) << tileShift) + t];          \
    if (Ns > 1u) for (uint r = 1; r < R; ++r)                                         \
    {                                                                                 \
      float2 tw = twiddle[r * k * twiddleStride];                                     \
      tw.y *= -sign;                                                                  \
      v[r] = cmul(v[r], tw);                                                          \
    }

#define STAGE_TAIL(R)                                                                 \
    for (uint r = 0; r < R; ++r) out[((idxD + r * Ns) << tileShift) + t] = v[r];      \
  }

DEVICE_FUNCTION void stageRadix2(LOCAL const float2* in, LOCAL float2* out, GLOBAL const float2* twiddle, uint N,
                        uint Ns, uint tileShift, float sign, uint lid, uint groupSize)
{
  STAGE_HEAD(2)
  const float2 a = v[0], b = v[1];
  v[0] = a + b;
  v[1] = a - b;
  STAGE_TAIL(2)
}

DEVICE_FUNCTION void stageRadix3(LOCAL const float2* in, LOCAL float2* out, GLOBAL const float2* twiddle, uint N,
                        uint Ns, uint tileShift, float sign, uint lid, uint groupSize)
{
  STAGE_HEAD(3)
  const float2 t1 = v[1] + v[2];
  const float2 t2 = v[0] - 0.5f * t1;
  const float2 t3 = rotate90(v[1] - v[2], sign * 0.8660254037844386f);
  v[0] = v[0] + t1;
  v[1] = t2 + t3;
  v[2] = t2 - t3;
  STAGE_TAIL(3)
}

DEVICE_FUNCTION void stageRadix4(LOCAL const float2* in, LOCAL float2* out, GLOBAL const float2* twiddle, uint N,
                        uint Ns, uint tileShift, float sign, uint lid, uint groupSize)
{
  STAGE_HEAD(4)
  const float2 a0 = v[0] + v[2], a1 = v[0] - v[2];
  const float2 b0 = v[1] + v[3], b1 = rotate90(v[1] - v[3], sign);
  v[0] = a0 + b0;
  v[1] = a1 + b1;
  v[2] = a0 - b0;
  v[3] = a1 - b1;
  STAGE_TAIL(4)
}

DEVICE_FUNCTION void stageRadix5(LOCAL const float2* in, LOCAL float2* out, GLOBAL const float2* twiddle, uint N,
                        uint Ns, uint tileShift, float sign, uint lid, uint groupSize)
{
  STAGE_HEAD(5)
  const float c1 = 0.30901699437494745f, c2 = -0.8090169943749473f;
  const float s1 = sign * 0.9510565162951535f, s2 = sign * 0.5877852522924732f;
  const float2 t1 = v[1] + v[4], t2 = v[2] + v[3], t3 = v[1] - v[4], t4 = v[2] - v[3];
  const float2 a1 = v[0] + c1 * t1 + c2 * t2;
  const float2 a2 = v[0] + c2 * t1 + c1 * t2;
  const float2 b1 = s1 * t3 + s2 * t4;
  const float2 b2 = s2 * t3 - s1 * t4;
  v[0] = v[0] + t1 + t2;
  v[1] = a1 + rotate90(b1, 1.0f);
  v[4] = a1 - rotate90(b1, 1.0f);
  v[2] = a2 + rotate90(b2, 1.0f);
  v[3] = a2 - rotate90(b2, 1.0f);
  STAGE_TAIL(5)
}

// The Stockham stages over the tile held in bufferA (bufferB: scratch); `radixCode` holds the radix of stage s in
// bits 2s..2s+1 (0: 2, 1: 3, 2: 4, 3: 5). Returns the buffer holding the result (bufferA or bufferB).
DEVICE_FUNCTION LOCAL float2* runStages(LOCAL float2* bufferA, LOCAL float2* bufferB,
                                 GLOBAL const float2* RESTRICT twiddle, uint N, uint radixCode, uint stages,
                                 uint tileShift, float sign, uint lid, uint groupSize)
{
  LOCAL float2* in = bufferA;
  LOCAL float2* out = bufferB;
  uint Ns = 1;
  for (uint s = 0; s < stages; ++s)
  {
    const uint R = 2 + ((radixCode >> (2 * s)) & 3u);
    switch (R)
    {
      case 2: stageRadix2(in, out, twiddle, N, Ns, tileShift, sign, lid, groupSize); break;
      case 3: stageRadix3(in, out, twiddle, N, Ns, tileShift, sign, lid, groupSize); break;
      case 4: stageRadix4(in, out, twiddle, N, Ns, tileShift, sign, lid, groupSize); break;
      default: stageRadix5(in, out, twiddle, N, Ns, tileShift, sign, lid, groupSize); break;
    }
    LOCAL_BARRIER();
    LOCAL float2* swap = in;
    in = out;
    out = swap;
    Ns *= R;
  }
  return in;
}

// Forward real transform of the z lines: `lineCount` lines of 2M fixed-point values (line l at l * 2M of the
// charge mesh, zeroed on reading) to the half spectrum of M + 1 complex values at l * (M + 1). The even and odd
// samples are packed into one complex line Z of length M: with E = (Z[k] + conj Z[M-k]) / 2 and
// O = -i (Z[k] - conj Z[M-k]) / 2 the spectrum is X[k] = E + W^k O, W = exp(-2 pi i / 2M) (`halfTwiddle`, k = 0..M).
KERNEL void fftRealForward(GLOBAL int2* RESTRICT fixedPoint, GLOBAL float2* RESTRICT data,
                             GLOBAL const float2* RESTRICT twiddle, GLOBAL const float2* RESTRICT halfTwiddle,
                             VALUE_ARG(uint, M), VALUE_ARG(uint, radixCode), VALUE_ARG(uint, stages),
                             VALUE_ARG(uint, lineCount), VALUE_ARG(uint, tileShift), VALUE_ARG(float, inverseScale), VALUE_ARG(uint, offset),
                             LOCAL_ARG(float2, bufferA), LOCAL_ARG(float2, bufferB) KERNEL_INDEX_ARGS)
{
  LOCAL_ARG_BIND(float2, bufferA);
  LOCAL_ARG_BIND(float2, bufferB);
  const uint lid = LOCAL_ID();
  const uint groupSize = LOCAL_SIZE();
  const uint tile = 1u << tileShift;
  const uint line0 = GROUP_ID() * tile;
  const uint valid = min(tile, lineCount - line0);
  const float inverseM = 1.0f / (float)M;
  for (uint e = lid; e < M * tile; e += groupSize)
  {
    uint j;
    const uint t = divideBy(e, M, inverseM, &j);
    float2 value = FLOAT2(0.0f, 0.0f);
    if (t < valid)
    {
      const uint index = (line0 + t) * M + j;
      const int2 pair = fixedPoint[index];
      value = FLOAT2((float)pair.x, (float)pair.y) * inverseScale;
      fixedPoint[index] = INT2(0, 0);
    }
    bufferA[(j << tileShift) + t] = value;
  }
  LOCAL_BARRIER();
  LOCAL const float2* Z = runStages(bufferA, bufferB, twiddle, M, radixCode, stages, tileShift, -1.0f, lid, groupSize);
  const uint H = M + 1;
  const float inverseH = 1.0f / (float)H;
  for (uint e = lid; e < H * tile; e += groupSize)
  {
    uint k;
    const uint t = divideBy(e, H, inverseH, &k);
    if (t >= valid) continue;
    const float2 zk = Z[((k == M ? 0u : k) << tileShift) + t];
    const float2 zm = conjugate(Z[((k == 0 ? 0u : M - k) << tileShift) + t]);
    const float2 even = 0.5f * (zk + zm);
    const float2 d = zk - zm;
    const float2 odd = FLOAT2(0.5f * d.y, -0.5f * d.x);
    data[offset + (line0 + t) * H + k] = even + cmul(halfTwiddle[k], odd);
  }
}
)CLC"
                                           R"CLC(
// Inverse of fftRealForward: the half spectrum (M + 1 complex values per line) to 2M real values per line of the
// potential mesh (written as M pairs), unnormalized like the complex transforms (the result is 2M times the
// inverse DFT): E = (X[k] + conj X[M-k]) / 2, O = conj(W^k) (X[k] - conj X[M-k]) / 2, Z = E + i O, and after the
// M-point inverse transform z[2j] + i z[2j+1] = 2 Z[j].
KERNEL void fftRealBackward(GLOBAL const float2* RESTRICT data, GLOBAL float2* RESTRICT potential,
                              GLOBAL const float2* RESTRICT twiddle, GLOBAL const float2* RESTRICT halfTwiddle,
                              VALUE_ARG(uint, M), VALUE_ARG(uint, radixCode), VALUE_ARG(uint, stages),
                              VALUE_ARG(uint, lineCount), VALUE_ARG(uint, tileShift), LOCAL_ARG(float2, bufferA),
                              LOCAL_ARG(float2, bufferB) KERNEL_INDEX_ARGS)
{
  LOCAL_ARG_BIND(float2, bufferA);
  LOCAL_ARG_BIND(float2, bufferB);
  const uint lid = LOCAL_ID();
  const uint groupSize = LOCAL_SIZE();
  const uint tile = 1u << tileShift;
  const uint line0 = GROUP_ID() * tile;
  const uint valid = min(tile, lineCount - line0);
  const uint H = M + 1;
  const float inverseH = 1.0f / (float)H;
  const float inverseM = 1.0f / (float)M;
  for (uint e = lid; e < H * tile; e += groupSize)
  {
    uint k;
    const uint t = divideBy(e, H, inverseH, &k);
    bufferB[(k << tileShift) + t] = (t < valid) ? data[(line0 + t) * H + k] : FLOAT2(0.0f, 0.0f);
  }
  LOCAL_BARRIER();
  for (uint e = lid; e < M * tile; e += groupSize)
  {
    uint k;
    const uint t = divideBy(e, M, inverseM, &k);
    const float2 xk = bufferB[(k << tileShift) + t];
    const float2 xm = conjugate(bufferB[((M - k) << tileShift) + t]);
    const float2 even = 0.5f * (xk + xm);
    const float2 odd = cmul(conjugate(halfTwiddle[k]), 0.5f * (xk - xm));
    bufferA[(k << tileShift) + t] = FLOAT2(even.x - odd.y, even.y + odd.x);
  }
  LOCAL_BARRIER();
  LOCAL const float2* z = runStages(bufferA, bufferB, twiddle, M, radixCode, stages, tileShift, 1.0f, lid, groupSize);
  for (uint e = lid; e < M * tile; e += groupSize)
  {
    uint j;
    const uint t = divideBy(e, M, inverseM, &j);
    if (t < valid) potential[(line0 + t) * M + j] = 2.0f * z[(j << tileShift) + t];
  }
}

// Complex lines of length N along one axis of the half spectrum: element j of line (outer, inner) is at
// outer * outerStride + inner * lineStride + j * axisStride. A work-group transforms `tile` consecutive inner
// lines.
KERNEL void fftLines(GLOBAL float2* RESTRICT data, GLOBAL const float2* RESTRICT twiddle, VALUE_ARG(uint, N),
                       VALUE_ARG(uint, radixCode), VALUE_ARG(uint, stages), VALUE_ARG(uint, axisStride),
                       VALUE_ARG(uint, lineStride), VALUE_ARG(uint, innerCount), VALUE_ARG(uint, outerStride),
                       VALUE_ARG(uint, tileShift), VALUE_ARG(uint, tilesPerOuter), VALUE_ARG(float, sign), VALUE_ARG(uint, offset),
                       LOCAL_ARG(float2, bufferA), LOCAL_ARG(float2, bufferB) KERNEL_INDEX_ARGS)
{
  LOCAL_ARG_BIND(float2, bufferA);
  LOCAL_ARG_BIND(float2, bufferB);
  const uint lid = LOCAL_ID();
  const uint groupSize = LOCAL_SIZE();
  const uint tile = 1u << tileShift;
  const uint tileMask = tile - 1u;
  const uint g = GROUP_ID();
  const uint outer = g / tilesPerOuter;
  const uint inner0 = (g - outer * tilesPerOuter) * tile;
  const uint valid = min(tile, innerCount - inner0);
  const uint base = offset + outer * outerStride + inner0 * lineStride;
  const uint total = N << tileShift;
  const float inverseN = 1.0f / (float)N;
  // the loads run along the contiguous direction: along the line when the axis is contiguous, else across the tile
  if (axisStride == 1)
  {
    for (uint e = lid; e < total; e += groupSize)
    {
      uint j;
      const uint t = divideBy(e, N, inverseN, &j);
      bufferA[(j << tileShift) + t] = (t < valid) ? data[base + t * lineStride + j] : FLOAT2(0.0f, 0.0f);
    }
  }
  else
  {
    for (uint e = lid; e < total; e += groupSize)
    {
      const uint t = e & tileMask;
      const uint j = e >> tileShift;
      bufferA[e] = (t < valid) ? data[base + t * lineStride + j * axisStride] : FLOAT2(0.0f, 0.0f);
    }
  }
  LOCAL_BARRIER();
  LOCAL const float2* in = runStages(bufferA, bufferB, twiddle, N, radixCode, stages, tileShift, sign, lid, groupSize);

  if (axisStride == 1)
  {
    for (uint e = lid; e < total; e += groupSize)
    {
      uint j;
      const uint t = divideBy(e, N, inverseN, &j);
      if (t < valid) data[base + t * lineStride + j] = in[(j << tileShift) + t];
    }
  }
  else
  {
    for (uint e = lid; e < total; e += groupSize)
    {
      const uint t = e & tileMask;
      const uint j = e >> tileShift;
      if (t < valid) data[base + t * lineStride + j * axisStride] = in[e];
    }
  }
}

// Reduction is shared by the force and the component passes. Component
// partials are column-major so each final sum is a contiguous read.
DEVICE_FUNCTION void reduceSums(LOCAL float* scratch, uint count, uint lid, uint groupSize)
{
  for (uint stride = groupSize / 2; stride > 0; stride >>= 1)
  {
    LOCAL_BARRIER();
    if (lid < stride)
    {
      for (uint q = 0; q < count; ++q) scratch[q * groupSize + lid] += scratch[q * groupSize + lid + stride];
    }
  }
  LOCAL_BARRIER();
}

DEVICE_FUNCTION void reducePartials(LOCAL float* scratch, uint count, GLOBAL float* RESTRICT partials, uint lid,
                                    uint groupSize, uint group, bool reaction, bool subtractFixed)
{
  reduceSums(scratch, count, lid, groupSize);
  if (!reaction && lid < count)
  {
    // The fixed-only pass left its sums here. Only energy and strain depend on the sources.
    const float previous = subtractFixed && lid < 7u ? partials[group * count + lid] : 0.0f;
    partials[group * count + lid] = scratch[lid * groupSize] - previous;
  }
  // The direct polarization energy is already -m.E/2 on the probes. Only the six strain terms are additive.
  if (reaction && lid < count) partials[group * INFLUENCE_PARTIALS + 1u + lid] += scratch[lid * groupSize];
}

KERNEL void fixedChargePower(GLOBAL const float2* RESTRICT data, GLOBAL float* RESTRICT power,
                             VALUE_ARG(uint, count) KERNEL_INDEX_ARGS)
{
  const uint i = GLOBAL_ID();
  if (i < count) power[i] = dot(data[i], data[i]);
}

// G(m) F(m) over the half spectrum kz = 0..Kz/2, with the per-group sums of: the reciprocal energy sum_m G |F|^2,
// its strain derivative (symmetric: xx xy xz yy yz zz), the single-ion sum sum_m bare(m) and the single-ion strain
// tensor (symmetric); the planes 0 < kz < Kz/2 stand for their conjugate partners too and count twice. Every
// work-item handles INFLUENCE_POINTS points a global-size stride apart (adjacent work-items on adjacent points, so
// the loads and stores coalesce; one index decomposition, then carries of the uniform step) so that the per-group
// reduction is amortized.
KERNEL_GROUP_SIZE(INFLUENCE_GROUP)
void applyInfluence(GLOBAL float2* RESTRICT data, GLOBAL const float* RESTRICT moduliX,
                    GLOBAL const float* RESTRICT moduliY, GLOBAL const float* RESTRICT moduliZ,
                    CONSTANT const MeshParameters* p, GLOBAL float* RESTRICT partials,
                    GLOBAL float2* RESTRICT permanent, GLOBAL const float* RESTRICT fixedPower,
                    VALUE_ARG(uint, mode), VALUE_ARG(uint, correction),
                    GLOBAL float* guestWeights, VALUE_ARG(uint, weightMode) KERNEL_INDEX_ARGS)
{
  LOCAL_DECL(float scratch[INFLUENCE_PARTIALS * INFLUENCE_GROUP]);
  const uint lid = LOCAL_ID();
  const uint Kx = p->meshX, Ky = p->meshY, Kz = p->meshZ;
  const uint Hz = Kz / 2 + 1;
  const uint count = Kx * Ky * Hz;
  CONSTANT const float* ic = p->inverseCell;
  float acc[INFLUENCE_PARTIALS];
  for (uint q = 0; q < INFLUENCE_PARTIALS; ++q) acc[q] = 0.0f;
  const uint stride = GLOBAL_SIZE();
  const uint stepZ = stride % Hz;
  const uint stepY = (stride / Hz) % Ky;
  const uint stepX = stride / (Hz * Ky);
  uint i = GLOBAL_ID();
  uint mz = i % Hz;
  uint my = (i / Hz) % Ky;
  uint mx = i / (Hz * Ky);
  for (uint s = 0; s < INFLUENCE_POINTS && i < count; ++s, i += stride)
  {
    const uint pz = mz, py = my, px = mx;
    mz += stepZ;
    uint carry = 0;
    if (mz >= Hz)
    {
      mz -= Hz;
      carry = 1;
    }
    my += stepY + carry;
    carry = 0;
    if (my >= Ky)
    {
      my -= Ky;
      carry = 1;
    }
    mx += stepX + carry;
    if (i == 0)
    {
      if (weightMode == 1u) guestWeights[0] = 0.0f;
      if (mode == 1u || mode == 3u) permanent[0] = FLOAT2(0.0f, 0.0f);
      else data[0] = FLOAT2(0.0f, 0.0f);
      continue;
    }
    const float sx = (float)((px > Kx / 2) ? (int)px - (int)Kx : (int)px);
    const float sy = (float)((py > Ky / 2) ? (int)py - (int)Ky : (int)py);
    const float sz = (float)pz;  // pz <= Kz / 2
    // A Nyquist component (K/2 of an even axis) stands for +K/2 and -K/2 alike; G and the strain response are the
    // means over the sign choices of the Nyquist components (as the host), which keeps the spectrum Hermitian on
    // the self-conjugate planes of a triclinic cell (the choices coincide in an orthogonal cell).
    const uint nyquistX = ((Kx & 1u) == 0u && 2 * px == Kx) ? 1u : 0u;
    const uint nyquistY = ((Ky & 1u) == 0u && 2 * py == Ky) ? 1u : 0u;
    const uint nyquistZ = ((Kz & 1u) == 0u && 2 * pz == Kz) ? 1u : 0u;
    const float weight = (pz == 0 || nyquistZ != 0u) ? 1.0f : 2.0f;
    // The field needs only the cached influence, including the Nyquist
    // average. Remove the half-spectrum multiplicity used by sampling.
    if ((mode == 3u || mode == 4u) && weightMode == 2u)
    {
      if (mode == 4u) data[i] = (guestWeights[i] / weight) * data[i];
      else permanent[i] = (guestWeights[i] / weight) * data[i];
      continue;
    }
    const uint variants = (1u << nyquistX) * (1u << nyquistY) * (1u << nyquistZ);
    const float share = 1.0f / (float)variants;
    // The reaction only needs G and its strain. For a single image the
    // assignment moduli factor out of all six derivatives. A Nyquist
    // average cannot be inverted this way in a sheared cell.
    const bool cached = weightMode == 2u && variants == 1u;
    // Average the bare kernel and its six strain derivatives in the same pass.
    // Assignment moduli and the structure factor are common to all Nyquist images.
    float g0 = 0.0f, xx0 = 0.0f, xy0 = 0.0f, xz0 = 0.0f, yy0 = 0.0f, yz0 = 0.0f, zz0 = 0.0f;
    for (uint vx = 0; vx <= nyquistX; ++vx)
    {
      for (uint vy = 0; vy <= nyquistY; ++vy)
      {
        for (uint vz = 0; vz <= nyquistZ; ++vz)
        {
          const float ax = (vx == 0u) ? sx : -sx;
          const float ay = (vy == 0u) ? sy : -sy;
          const float az = (vz == 0u) ? sz : -sz;
          // k = 2 pi (ax rowX + ay rowY + az rowZ) with the rows (ax bx cx), (ay by cy), (az bz cz) of the inverse cell
          float3 k;
          k.x = TWO_PI * (ax * ic[0] + ay * ic[1] + az * ic[2]);
          k.y = TWO_PI * (ax * ic[3] + ay * ic[4] + az * ic[5]);
          k.z = TWO_PI * (ax * ic[6] + ay * ic[7] + az * ic[8]);
          const float ksq = dot(k, k);
          const float bare = cached ? guestWeights[i] / weight
                                    : share * p->prefactor * exp(p->alphaFactor * ksq) / ksq;
          const float fac = 2.0f * (1.0f / ksq + p->inverseFourAlphaSquared) * bare;
          g0 += bare;
          xx0 += bare - fac*k.x*k.x; xy0 -= fac*k.x*k.y; xz0 -= fac*k.x*k.z;
          yy0 += bare - fac*k.y*k.y; yz0 -= fac*k.y*k.z; zz0 += bare - fac*k.z*k.z;
        }
      }
    }
    const float moduli = cached ? 1.0f : moduliX[px] * moduliY[py] * moduliZ[pz];
    const float g = g0 * moduli;
    const float2 F = data[i];
    // Cache the conjugate multiplicity and influence together. They change
    // with the cell or Ewald parameters, independent of the guest sources.
    if (weightMode == 1u) guestWeights[i] = weight * g;
    // For direct polarization or sampling, preserve F in place and send the weighted spectrum straight
    // to the other FFT buffer. The host swaps the handles before the inverse FFT.
    if (mode == 1u || mode == 3u) permanent[i] = g * F;
    else data[i] = g * F;
    if (mode == 3u || mode == 4u || g0 == 0.0f) continue;
    // Remove only the fixed self-interaction. Keep the full potential and permanent field for direct polarization.
    // Mutual strain differentiates the complete variational functional.
    // Energy is already -mu.Eperm/2, but the virial also needs |Find|^2.
    float product = mode == 2u || mode == 5u ? 2.0f * dot(permanent[i], F) : dot(F, F);
    if (mode == 5u) product += dot(F,F);
    if (correction == 2u) product -= fixedPower[i];
    if (correction == 3u)
    {
      // The midpoint stays at the same fractional coordinates. Its fractional moment
      // changes by the inverse bond stretch. d log(length)/d strain = u outer u.
      CONSTANT const FixedMeshParameters* fixed = (CONSTANT const FixedMeshParameters*)p;
      const float2 charge = FLOAT2(fixedPower[2*i], fixedPower[2*i+1]);
      float2 total = charge;
      if (p->isotropicTensor)
      {
        const float stretch = fixed->axes[0][3];
        const uint base = 2u * (count + i);
        const float2 moment = stretch * FLOAT2(fixedPower[base], fixedPower[base+1]);
        total += moment;
        const float2 factor = (2.0f * weight * g * stretch) * total;
        float zz = 2.0f * weight * g * dot(total, moment);
#pragma unroll
        for (uint j = 0; j < 5; ++j)
        {
          const uint k = base + 2u * (j+1u) * count;
          const float h = dot(factor, FLOAT2(fixedPower[k], fixedPower[k+1]));
          acc[j+1] -= h;
          if (j == 0u || j == 3u) zz -= h;
        }
        acc[6] -= zz;
      }
      else
      {
        // Read each axis once. The five independent projections use constant
        // register space even when many distinct directions are present.
        float2 xx = FLOAT2(0.0f), xy = xx, xz = xx, yy = xx, yz = xx;
        for (uint j = 0; j < p->axisCount; ++j)
        {
          const uint k = 2u * ((j + 1u) * count + i);
          const float2 m = fixed->axes[j][3] * FLOAT2(fixedPower[k], fixedPower[k+1]);
          const float x = fixed->axes[j][0], y = fixed->axes[j][1], z = fixed->axes[j][2];
          total += m;
          xx += (x*x)*m; xy += (x*y)*m; xz += (x*z)*m; yy += (y*y)*m; yz += (y*z)*m;
        }
        const float2 factor = (2.0f * weight * g) * total;
        acc[1] -= dot(factor, xx); acc[2] -= dot(factor, xy); acc[3] -= dot(factor, xz);
        acc[4] -= dot(factor, yy); acc[5] -= dot(factor, yz);
        acc[6] -= dot(factor, total - charge - xx - yy);
      }
      product -= dot(total, total);
    }
    const float strain = weight * moduli * product;
    acc[1] += strain*xx0; acc[2] += strain*xy0; acc[3] += strain*xz0;
    acc[4] += strain*yy0; acc[5] += strain*yz0; acc[6] += strain*zz0;
    if (mode != 2u && mode != 5u)
    {
      acc[0] += weight * g * product;
      acc[7] += weight * g0;
      acc[8] += weight*xx0; acc[9] += weight*xy0; acc[10] += weight*xz0;
      acc[11] += weight*yy0; acc[12] += weight*yz0; acc[13] += weight*zz0;
    }
  }
  if (mode == 3u || mode == 4u) return;  // A field-only solve must preserve the permanent energy and strain.
  // Keep the indices into acc constant after unrolling so it stays in registers.
  if (mode == 2u || mode == 5u)
  {
#pragma unroll
    for (uint q = 0; q < 6; ++q) scratch[q * INFLUENCE_GROUP + lid] = acc[q+1];
    reducePartials(scratch, 6u, partials, lid, INFLUENCE_GROUP, GROUP_ID(), true, false);
  }
  else
  {
#pragma unroll
    for (uint q = 0; q < INFLUENCE_PARTIALS; ++q) scratch[q * INFLUENCE_GROUP + lid] = acc[q];
    reducePartials(scratch, INFLUENCE_PARTIALS, partials, lid, INFLUENCE_GROUP, GROUP_ID(), false, correction == 1u);
  }
}

// The forward transforms leave all rows available. Reduce the independent
// triangular tiles in one launch. Columns 0 and 1 are the diagonal and
// interaction with the remainder. Later columns are earlier guest spectra.
KERNEL_GROUP_SIZE(INFLUENCE_GROUP)
void guestProducts(GLOBAL const float2* RESTRICT data, GLOBAL const float2* RESTRICT permanent,
                   GLOBAL const float* RESTRICT weights, GLOBAL const uint4* RESTRICT tiles,
                   GLOBAL float* RESTRICT partials, VALUE_ARG(uint, count), VALUE_ARG(uint, groups) KERNEL_INDEX_ARGS)
{
  LOCAL_DECL(float scratch[PRODUCT_TILE * PRODUCT_TILE * INFLUENCE_GROUP]);
  const uint group = GROUP_ID() % groups, lid = LOCAL_ID();
  const uint4 tile = tiles[GROUP_ID() / groups];
  const uint row = tile.x, first = tile.y, base = tile.z, columns = tile.w;
  if (columns == 5u)
  {
    // Two guest spectra: share the weight and total, and reuse both
    // complex values for the cross product. Preserve triangular order.
    float sums[5] = {0.0f};
    for (uint i = group * INFLUENCE_GROUP + lid; i < count; i += groups * INFLUENCE_GROUP)
    {
      const float2 a = data[i], b = data[count+i], total = permanent[i];
      const float w = weights[i];
      sums[0] += w * dot(a, a);
      sums[1] += 2.0f * w * dot(a, total - a);
      sums[2] += w * dot(b, b);
      sums[3] += 2.0f * w * dot(b, total - b);
      sums[4] += dot(b, w * a);
    }
#pragma unroll
    for (uint c = 0; c < 5u; ++c) scratch[c*INFLUENCE_GROUP+lid] = sums[c];
    reduceSums(scratch, 5u, lid, INFLUENCE_GROUP);
    if (lid < 5u) partials[lid*groups+group] = scratch[lid*INFLUENCE_GROUP];
    return;
  }
  if (columns == 14u)
  {
    // Four consecutive spectra. Reuse each load for all six cross terms
    // and both totals per row, retaining the triangular output order.
    float sums[14] = {0.0f};
    for (uint i = group * INFLUENCE_GROUP + lid; i < count; i += groups * INFLUENCE_GROUP)
    {
      const float w = weights[i];
      const float2 total = permanent[i];
      float2 f[4];
#pragma unroll
      for (uint r = 0; r < 4; ++r) f[r] = data[(row+r)*count+i];
#pragma unroll
      for (uint r = 0; r < 4; ++r)
      {
        const uint baseIndex = r*(r+3u)/2u;
        sums[baseIndex] += w * dot(f[r], f[r]);
        sums[baseIndex+1] += 2.0f * w * dot(f[r], total - f[r]);
#pragma unroll
        for (uint j = 0; j < r; ++j) sums[baseIndex+2+j] += dot(f[r], w*f[j]);
      }
    }
#pragma unroll
    for (uint c = 0; c < 14; ++c) scratch[c*INFLUENCE_GROUP+lid] = sums[c];
    reduceSums(scratch, 14u, lid, INFLUENCE_GROUP);
    if (lid < 14u)
    {
      const uint r = (lid >= 9u ? 3u : lid >= 5u ? 2u : lid >= 2u ? 1u : 0u);
      const uint c = lid - r*(r+3u)/2u;
      const uint column = (row+r)*(row+r+3u)/2u + c + (c >= 2u ? row : 0u);
      partials[column*groups+group] = scratch[lid*INFLUENCE_GROUP];
    }
    return;
  }
  if (columns == 0u)
  {
    // All lanes in the group take this branch together. Load eight complex
    // values per frequency for sixteen off-diagonal matrix elements.
    float block[PRODUCT_TILE * PRODUCT_TILE] = {0.0f};
    for (uint i = group * INFLUENCE_GROUP + lid; i < count; i += groups * INFLUENCE_GROUP)
    {
      float2 partners[PRODUCT_TILE];
      const float w = weights[i];
#pragma unroll
      for (uint c = 0; c < PRODUCT_TILE; ++c) partners[c] = w * data[(first+c)*count + i];
#pragma unroll
      for (uint r = 0; r < PRODUCT_TILE; ++r)
      {
        const float2 F = data[(row+r)*count + i];
#pragma unroll
        for (uint c = 0; c < PRODUCT_TILE; ++c) block[r*PRODUCT_TILE+c] += dot(F, partners[c]);
      }
    }
#pragma unroll
    for (uint c = 0; c < PRODUCT_TILE * PRODUCT_TILE; ++c) scratch[c*INFLUENCE_GROUP+lid] = block[c];
    reduceSums(scratch, PRODUCT_TILE * PRODUCT_TILE, lid, INFLUENCE_GROUP);
    if (lid < PRODUCT_TILE * PRODUCT_TILE)
    {
      const uint r = row + lid / PRODUCT_TILE;
      const uint column = r*(r+3u)/2u + 2u + first + lid % PRODUCT_TILE;
      partials[column*groups+group] = scratch[lid*INFLUENCE_GROUP];
    }
    return;
  }
  // The totals always occupy the first two slots, even if a square
  // handled some of the pairs before this strip.
  const uint offset = row*(row+3u)/2u;
  float sums[PRODUCT_TILE] = {0.0f};
  for (uint i = group * INFLUENCE_GROUP + lid; i < count; i += groups * INFLUENCE_GROUP)
  {
    const float2 F = data[row * count + i];
    const float w = weights[i];
    if (base == 0u)
    {
      sums[0] += w * dot(F, F);
      sums[1] += 2.0f * w * dot(F, FLOAT2(permanent[i].x - F.x, permanent[i].y - F.y));
    }
#pragma unroll
    for (uint c = 0; c < PRODUCT_TILE; ++c)
      if (c < columns && base+c >= 2u) sums[c] += dot(F, w * data[(first+base+c-2u)*count + i]);
  }
#pragma unroll
  for (uint c = 0; c < PRODUCT_TILE; ++c) scratch[c * INFLUENCE_GROUP + lid] = sums[c];
  reduceSums(scratch, columns, lid, INFLUENCE_GROUP);
  if (lid < columns)
  {
    const uint column = offset + base + lid + (base + lid >= 2u ? first : 0u);
    partials[column*groups+group] = scratch[lid*INFLUENCE_GROUP];
  }
}

// Reduce the whole triangle before readback for wide mixtures.
KERNEL_GROUP_SIZE(INFLUENCE_GROUP)
void finishProducts(GLOBAL const float* RESTRICT partials, GLOBAL float* RESTRICT outputValues,
                    VALUE_ARG(uint, groups) KERNEL_INDEX_ARGS)
{
  LOCAL_DECL(float scratch[INFLUENCE_GROUP]);
  const uint lid = LOCAL_ID(), column = GROUP_ID();
  float sum = 0.0f;
  for (uint i = lid; i < groups; i += INFLUENCE_GROUP) sum += partials[column * groups + i];
  scratch[lid] = sum;
  reduceSums(scratch, 1u, lid, INFLUENCE_GROUP);
  if (lid == 0u) outputValues[column] = scratch[0];
}

// dE/dr_i = 2 q_i sum_nodes phi(node) d(Mx My Mz)/dr_i, added to the force of the slot
MESH_GATHER void interpolateCharge(GLOBAL const float4* position, GLOBAL const float* potential,
                                       CONSTANT const MeshParameters* p, GLOBAL float4* force, uint slot)
{
  const float4 r = position[slot];
  const float q = r.w;
  if (q == 0.0f) return;
  const float3 s = fractional(r.xyz, p->inverseCell);
  float wx, wy, wz;
  const int kx0 = anchor(s.x, p->meshX, &wx);
  const int ky0 = anchor(s.y, p->meshY, &wy);
  const int kz0 = anchor(s.z, p->meshZ, &wz);
  float mx[MESH_ORDER], my[MESH_ORDER], mz[MESH_ORDER], dx[MESH_ORDER], dy[MESH_ORDER], dz[MESH_ORDER];
  bsplineWeights(wx, mx, dx);
  bsplineWeights(wy, my, dy);
  bsplineWeights(wz, mz, dz);
  const int Kx = (int)p->meshX, Ky = (int)p->meshY, Kz = (int)p->meshZ;
  float gx = 0.0f, gy = 0.0f, gz = 0.0f;
#pragma unroll
  for (uint a = 0; a < MESH_ORDER; ++a)
  {
    int ix = kx0 - (int)a;
    if (ix < 0) ix += Kx;
#pragma unroll
    for (uint b = 0; b < MESH_ORDER; ++b)
    {
      int iy = ky0 - (int)b;
      if (iy < 0) iy += Ky;
      GLOBAL const float* row = potential + ((uint)ix * (uint)Ky + (uint)iy) * (uint)Kz;
      float sumW = 0.0f, sumD = 0.0f;
#pragma unroll
      for (uint c = 0; c < MESH_ORDER; ++c)
      {
        int iz = kz0 - (int)c;
        if (iz < 0) iz += Kz;
        const float phi = row[iz];
        sumW += phi * mz[c];
        sumD += phi * dz[c];
      }
      gx += dx[a] * my[b] * sumW;
      gy += mx[a] * dy[b] * sumW;
      gz += mx[a] * my[b] * sumD;
    }
  }
  CONSTANT const float* ic = p->inverseCell;
  const float fx = gx * (float)Kx, fy = gy * (float)Ky, fz = gz * (float)Kz;
  const float factor = 2.0f * q;
  float4 f = force[slot];
  f.x += factor * (fx * ic[0] + fy * ic[1] + fz * ic[2]);
  f.y += factor * (fx * ic[3] + fy * ic[4] + fz * ic[5]);
  f.z += factor * (fx * ic[6] + fy * ic[7] + fz * ic[8]);
  force[slot] = f;
}

KERNEL void interpolateForces(GLOBAL const float4* RESTRICT position, GLOBAL const float* RESTRICT potential,
                              CONSTANT const MeshParameters* p, GLOBAL float4* RESTRICT force KERNEL_INDEX_ARGS)
{
  const uint slot = GLOBAL_ID();
  if (slot < p->numberOfSlots) interpolateCharge(position, potential, p, force, slot);
}

// Guests need field derivatives before direct polarization. Host charges need only
// the ordinary gradient and can be dispatched in the same grid.
KERNEL void interpolateProbes(GLOBAL float4* RESTRICT sites, CONSTANT const MeshParameters* p,
                              GLOBAL const float* RESTRICT potential, GLOBAL float4* RESTRICT gradients,
                              GLOBAL const float4* RESTRICT position, GLOBAL float4* RESTRICT force,
                              GLOBAL const uint* RESTRICT slots, GLOBAL float2* RESTRICT weights,
                              VALUE_ARG(uint, guests), VALUE_ARG(uint, atoms), VALUE_ARG(uint, stride),
                              VALUE_ARG(uint, first) KERNEL_INDEX_ARGS)
{
  const uint i = first + GLOBAL_ID();
  if (i < guests) interpolateSite(sites, p, potential, gradients, i, 2u, 0u, weights, stride);
  else if (i < atoms) interpolateCharge(position, potential, p, force, slots[i]);
}
)CLC";

const char* const deviceKernelSplineSource = R"CLC(
// M_p(w + j), j = 0..p-1, and the derivatives M_{p-1}(w + j) - M_{p-1}(w + j - 1) (PPPM::bsplineWeights)
DEVICE_FUNCTION void spline(float w, PRIVATE float* weights, PRIVATE float* derivatives, PRIVATE float* second)
{
#pragma unroll
  for (uint j = 0; j < MESH_ORDER; ++j)
  {
    weights[j] = 0.0f;
    derivatives[j] = 0.0f;
  }
#if MESH_ORDER == 3
  second[0] = 1.0f;
  second[1] = -2.0f;
  second[2] = 1.0f;
#endif
  weights[0] = w;
  weights[1] = 1.0f - w;
#pragma unroll
  for (uint k = 3; k <= MESH_ORDER; ++k)
  {
    if (k + 1 == MESH_ORDER)
    {
      // Second difference of M_{p-2} before the last two recursion steps.
      second[0] = weights[0];
      second[1] = weights[1] - 2.0f * weights[0];
#pragma unroll
      for (uint j = 2; j < MESH_ORDER; ++j)
        second[j] = weights[j] - 2.0f * weights[j-1] + weights[j-2];
    }
    if (k == MESH_ORDER)
    {
      derivatives[0] = weights[0];
#pragma unroll
      for (uint j = 1; j < MESH_ORDER; ++j) derivatives[j] = weights[j] - weights[j - 1];
    }
    const float inverse = 1.0f / (float)(k - 1);
#pragma unroll
    for (uint j = k - 1; j > 0; --j)
    {
      const float u = w + (float)j;
      weights[j] = (u * weights[j] + ((float)k - u) * weights[j - 1]) * inverse;
    }
    weights[0] = w * weights[0] * inverse;
  }
}

// As on the host, positions and moments arrive in mesh coordinates. No dipole slots in the pair lists.
typedef struct
{
  int anchor;
  float w[MESH_ORDER], d[MESH_ORDER], dd[MESH_ORDER];
} DipoleAxis;

DEVICE_FUNCTION void dipoleAxis(float u, uint n, PRIVATE DipoleAxis* axis)
{
  axis->anchor = max(min((int)u, (int)n - 1), 0);
  spline(u - (float)axis->anchor, axis->w, axis->d, axis->dd);
}

DEVICE_FUNCTION uint dipoleIndex(int anchorIndex, uint j, uint n)
{
  int k = anchorIndex - (int)j;
  return (uint)(k < 0 ? k + (int)n : k);
}

)CLC";
