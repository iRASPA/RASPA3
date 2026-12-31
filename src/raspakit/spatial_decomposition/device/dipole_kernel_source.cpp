module;

#include "../../interactions/bond_dipole_pair.inc"
#define RASPA_STRINGIFY_PAIRS_IMPL(...) #__VA_ARGS__
#define RASPA_STRINGIFY_PAIRS(...) RASPA_STRINGIFY_PAIRS_IMPL(__VA_ARGS__)

module spatial_decomposition_device_kernels;

// Compiled after the bonded source. Atom indices are stable across slot reorderings. Positions for
// intermolecular distances are wrapped, while bond vectors and exclusions use molecular coordinates.
const char* const deviceKernelDipoleSource = R"CLC(
#define DIPOLE_GROUP 64
#define DIPOLE_PARTIALS 16

typedef struct
{
  uint a, b;
  float magnitude;
  uint framework;
} DipoleBond;

DEVICE_FUNCTION float3 dipoleFractional(float3 v, CONSTANT const float* inv)
{
  return FLOAT3(inv[0]*v.x + inv[3]*v.y + inv[6]*v.z, inv[1]*v.x + inv[4]*v.y + inv[7]*v.z,
                inv[2]*v.x + inv[5]*v.y + inv[8]*v.z);
}

DEVICE_FUNCTION float3 dipoleCartesianGradient(float3 v, CONSTANT const float* inv)
{
  return FLOAT3(inv[0]*v.x + inv[1]*v.y + inv[2]*v.z, inv[3]*v.x + inv[4]*v.y + inv[5]*v.z,
                inv[6]*v.x + inv[7]*v.y + inv[8]*v.z);
}

// Only revisit pairs whose float distance can round across the strict cutoff.
// Use the image nearest the requested displacement. Guest arms can be longer
// than half a cell, so their unwrapped molecular vector selects the image.
DEVICE_FUNCTION DF3 preciseImage(DF3 dr, float3 target, CONSTANT const BondedParameters* p)
{
  const float3 image = rint(dipoleFractional(df3Value(dr) - target, p->inverseCell));
  if (image.x == 0.0f && image.y == 0.0f && image.z == 0.0f) return dr;
  for (uint k = 0; k < 9u; k += 3u)
  {
    const float s = k == 0u ? image.x : k == 3u ? image.y : image.z;
    if (s == 0.0f) continue;
    dr.x = dfSub(dr.x, dfMulF(FLOAT2(p->cell[k], p->cellLow[k]), s));
    dr.y = dfSub(dr.y, dfMulF(FLOAT2(p->cell[k+1], p->cellLow[k+1]), s));
    dr.z = dfSub(dr.z, dfMulF(FLOAT2(p->cell[k+2], p->cellLow[k+2]), s));
  }
  return dr;
}

// High parts are already present in the ordinary slot and midpoint arrays.
DEVICE_FUNCTION DF3 preciseSite(float3 r, uint i, uint count, GLOBAL const float4* relative,
                                 GLOBAL const float4* sites, CONSTANT const BondedParameters* p)
{
  return df3FromParts(r, i < count ? sites[2u*count+i].xyz : relative[p->atoms+i-count].xyz);
}

DEVICE_FUNCTION bool preciseCutoff(DF3 a, DF3 b, CONSTANT const BondedParameters* p)
{
  const DF3 dr = preciseImage(df3Sub(a, b), FLOAT3(0.0f), p);
  const float2 delta = dfSub(df3Dot(dr, dr), FLOAT2(p->cutOffChargeSquared, p->chargeCutoffLow));
  return delta.x < 0.0f;
}

DEVICE_FUNCTION bool insideDipoleCutoff(float rr, float3 ri, float3 rj, uint i, uint j, uint count,
                                         GLOBAL const float4* relative,
                                         GLOBAL const float4* sites, CONSTANT const BondedParameters* p)
{
  if (fabs(rr - p->cutOffChargeSquared) > p->cutoffBand) return rr < p->cutOffChargeSquared;
  return preciseCutoff(preciseSite(ri, i, count, relative, sites, p),
                       preciseSite(rj, j, count, relative, sites, p), p);
}

// The first two matrices of DeviceBuildParameters. Reuse the atom-list build positions and
// slot map. Fractional positions let the same stencil work for tilted and orthogonal cells.
typedef struct { float cell[9], inverseCell[9]; } DipoleCell;

DEVICE_FUNCTION uint dipoleBin(float3 f, uint nx, uint ny, uint nz)
{
  const uint x = min((uint)(f.x * nx), nx-1u), y = min((uint)(f.y * ny), ny-1u);
  const uint z = min((uint)(f.z * nz), nz-1u);
  return x + nx * (y + ny * z);
}

KERNEL void clearDipoleBins(GLOBAL int* bins, VALUE_ARG(uint, count) KERNEL_INDEX_ARGS)
{
  if (GLOBAL_ID() < count) bins[GLOBAL_ID()] = 0;
}

KERNEL void binDipoleSites(GLOBAL const float4* position, GLOBAL const uint* slots,
                           GLOBAL const DipoleBond* bonds, GLOBAL const uint* parity, GLOBAL const float4* host,
                           CONSTANT const DipoleCell* cell, GLOBAL float4* sites, GLOBAL int* bins,
                           GLOBAL uint* rank, VALUE_ARG(uint, count), VALUE_ARG(uint, rows),
                           VALUE_ARG(uint, size), VALUE_ARG(uint, nx), VALUE_ARG(uint, ny), VALUE_ARG(uint, nz)
                           KERNEL_INDEX_ARGS)
{
  const uint i = GLOBAL_ID();
  if (i >= size) return;
  const float4 r = i >= rows ? host[2*(i-rows)] : position[slots[i < count ? bonds[i].a : i-count]];
  float3 f = dipoleFractional(r.xyz, cell->inverseCell);
  if (i < count)
  {
    const DipoleBond d = bonds[i];
    float3 arm = dipoleFractional(position[slots[d.b]].xyz - r.xyz, cell->inverseCell);
    if (d.framework)
    {
      // (The arm of a framework bond is its shortest image, as on the host, 'BondDipoles::appendMobile': the
      // rounded one is another image for a bond longer than half the smallest width of a skewed cell, and the
      // site was then binned half a cell vector away from where dipoleSites puts it. The rounded arm is kept as it
      // is wherever it is the shortest one.)
      arm -= rint(arm);
      const float3 rounded = dipoleFractional(arm, cell->cell);
      const float3 shortest = shortestImageOfCell(rounded, cell->cell, cell->inverseCell);
      if (shortest.x != rounded.x || shortest.y != rounded.y || shortest.z != rounded.z)
        arm = dipoleFractional(shortest, cell->inverseCell);
    }
    else
    {
      // Only the parity of the endpoint images matters after halving their separation.
      const uint mask = parity[i];
      arm += FLOAT3((float)(mask&1u), (float)((mask>>1)&1u), (float)((mask>>2)&1u));
    }
    f += 0.5f * arm;
  }
  f -= floor(f);
  sites[i] = FLOAT4(f.x, f.y, f.z, r.w);
  if (nx > 0) rank[i] = (uint)ATOMIC_ADD_INT(bins + dipoleBin(f,nx,ny,nz), 1);
}

// Exclusive scan for bin and neighbour offsets. Saturate on overflow so even a failed
// build can never write beyond the allocated buffer. A single group carries between tiles.
KERNEL_GROUP_SIZE(DIPOLE_GROUP)
void scanDipoleCounts(GLOBAL uint* counts, VALUE_ARG(uint, n), GLOBAL uint* totals,
                      VALUE_ARG(uint, index) KERNEL_INDEX_ARGS)
{
  LOCAL_DECL(uint sums[2*DIPOLE_GROUP]);
  const uint lane = LOCAL_ID();
  uint carry = 0;
  for (uint base = 0; base < n; base += DIPOLE_GROUP)
  {
    const uint i = base + lane;
    uint src = 0;
    sums[lane] = i < n ? counts[i] : 0u;
    LOCAL_BARRIER();
    for (uint step = 1; step < DIPOLE_GROUP; step *= 2)
    {
      const uint a = sums[src+lane], b = lane < step ? 0u : sums[src+lane-step];
      src = DIPOLE_GROUP-src;
      sums[src+lane] = a + min(b, 0xffffffffu-a);
      LOCAL_BARRIER();
    }
    const uint before = lane ? sums[src+lane-1] : 0u;
    if (i < n) counts[i] = carry + min(before, 0xffffffffu-carry);
    carry += min(sums[src+DIPOLE_GROUP-1], 0xffffffffu-carry);
    LOCAL_BARRIER();
  }
  // Append the neighbour total to the atom row counts. The final scan
  // overwrites the bin total before the single build readback.
  if (!lane) counts[n] = totals[index] = carry;
}

KERNEL void scatterDipoleBins(GLOBAL const float4* sites, GLOBAL const uint* bins, GLOBAL const uint* rank,
                               GLOBAL uint* order, VALUE_ARG(uint, n), VALUE_ARG(uint, nx), VALUE_ARG(uint, ny),
                               VALUE_ARG(uint, nz) KERNEL_INDEX_ARGS)
{
  const uint i = GLOBAL_ID();
  if (i < n) order[bins[dipoleBin(sites[i].xyz,nx,ny,nz)] + rank[i]] = i;
}

// Restore a deterministic order within each cell after atomic binning.
KERNEL void sortDipoleBins(GLOBAL const uint* bins, GLOBAL uint* order, VALUE_ARG(uint, n) KERNEL_INDEX_ARGS)
{
  const uint c = GLOBAL_ID();
  if (c >= n) return;
  const uint first = bins[c], end = bins[c+1];
  for (uint gap = (end-first)/2; gap; gap /= 2)
    for (uint i = first+gap; i < end; ++i)
    {
      const uint v = order[i];
      uint k = i;
      while (k >= first+gap && order[k-gap] > v)
      {
        order[k] = order[k-gap];
        k -= gap;
      }
      order[k] = v;
    }
}

DEVICE_FUNCTION bool dipoleNeighbor(uint i, uint j, uint count, uint mobileStart, GLOBAL const DipoleBond* bonds,
                                    GLOBAL const uint* flags, GLOBAL const float4* sites)
{
  if (i == j) return false;
  const uint a = min(i,j), b = max(i,j);
  const bool same = AS_UINT(sites[a].w) == AS_UINT(sites[b].w);
  if (a >= count)
  {
    if (same) return false;
    const uint u = flags[a-count], v = flags[b-count];
    return (u&v&16u) || ((u&1u) && (v&2u)) || ((u&2u) && (v&1u)) || ((u&4u) && (v&8u));
  }
  if (b >= count && flags[b-count] == 0u) return false;
  if (!same) return true;
  const DipoleBond d = bonds[a];
  if (!d.framework) return false;
  if (b >= count)
    return b-count != d.a && b-count != d.b && (d.framework != 2u || b-count >= mobileStart);
  const DipoleBond e = bonds[b];
  return !(d.framework == 2u && e.framework == 2u) && d.a != e.a && d.a != e.b && d.b != e.a && d.b != e.b;
}

// The second set of rows, when present, references immutable framework sources.
// Count and fill use exactly the same stencil, including one- and two-cell dimensions.
KERNEL void buildDipoleRows(GLOBAL const float4* sites, GLOBAL const DipoleBond* bonds, GLOBAL const uint* flags,
                            GLOBAL const uint* bins, GLOBAL const uint* order, CONSTANT const DipoleCell* cell,
                            GLOBAL const uint* exclusions, GLOBAL const uint* excluded, GLOBAL uint* offsets,
                            GLOBAL uint* neighbors, VALUE_ARG(uint, count), VALUE_ARG(uint, mobileStart),
                            VALUE_ARG(uint, rows), VALUE_ARG(uint, size), VALUE_ARG(uint, nx), VALUE_ARG(uint, ny),
                            VALUE_ARG(uint, nz), VALUE_ARG(float, cutoff2), VALUE_ARG(uint, capacity),
                            VALUE_ARG(uint, fill) KERNEL_INDEX_ARGS)
{
  const uint row = GLOBAL_ID();
  const bool host = row >= rows;
  const uint rowCount = size > rows ? 2u*rows : rows;
  // A larger table needs a complete refill. Skip the entire first pass on overflow.
  if (row >= rowCount || (fill && offsets[rowCount] > capacity)) return;
  const uint i = host ? row-rows : row;
  uint out = fill ? offsets[row] : 0u;
  if (!host)
  {
    if (fill)
      for (uint k = exclusions[i]; k < exclusions[i+1]; ++k) neighbors[out++] = excluded[k];
    else out = exclusions[i+1] - exclusions[i];
  }
  const float3 p = sites[i].xyz;
  const uint c = nx ? dipoleBin(p,nx,ny,nz) : 0u;
  const uint sx = nx ? min(nx,3u) : 1u, sy = min(ny,3u), sz = min(nz,3u);
  for (uint z = 0; z < sz; ++z)
    for (uint y = 0; y < sy; ++y)
      for (uint x = 0; x < sx; ++x)
      {
        uint first = host ? rows : 0u, end = host ? size : rows;
        if (nx)
        {
          const uint ix = (c%nx + nx+x-1u)%nx, iy = ((c/nx)%ny + ny+y-1u)%ny;
          const uint iz = (c/(nx*ny) + nz+z-1u)%nz;
          const uint bin = ix + nx*(iy + ny*iz);
          first = bins[bin];
          end = bins[bin+1];
        }
        for (uint k = first; k < end; ++k)
        {
          const uint j = nx ? order[k] : k;
          if ((j >= rows) != host) continue;
          if (!host && !dipoleNeighbor(i,j,count,mobileStart,bonds,flags,sites)) continue;
          float3 f = p - sites[j].xyz;
          f -= rint(f);
          const float3 dr = dipoleFractional(f, cell->cell);
          if (dot(dr,dr) > cutoff2) continue;
          if (fill) neighbors[out] = host ? j-rows : j;
          ++out;
        }
      }
  if (!fill) offsets[row] = out;
}

KERNEL void dipoleSites(GLOBAL const float4* RESTRICT position, GLOBAL const float4* RESTRICT relative,
                        GLOBAL const uint* RESTRICT slots, GLOBAL const DipoleBond* RESTRICT bonds,
                        CONSTANT const BondedParameters* p, VALUE_ARG(int, nx), VALUE_ARG(int, ny), VALUE_ARG(int, nz),
                        VALUE_ARG(uint, count), GLOBAL float4* RESTRICT sites,
                        GLOBAL float4* RESTRICT meshSites, GLOBAL float4* RESTRICT probes,
                        VALUE_ARG(uint, probeCount), GLOBAL const float* RESTRICT alpha KERNEL_INDEX_ARGS)
{
  const uint i = GLOBAL_ID();
  const float3 dims = FLOAT3((float)nx, (float)ny, (float)nz);
  if (i < probeCount)
  {
    const float3 f = dipoleFractional(position[slots[i]].xyz, p->inverseCell);
    const float3 u = (f - floor(f)) * dims;
    // Only a polarizable site needs the six curvatures. Other charges need just the gradient.
    const float probe = alpha[i] != 0.0f ? 1.0f : (position[slots[i]].w != 0.0f ? 0.0f : -1.0f);
    probes[2*i] = FLOAT4(u.x, u.y, u.z, probe);
    probes[2*i+1] = FLOAT4(0.0f, 0.0f, 0.0f, 0.0f);
  }
  if (i >= count) return;
  const DipoleBond d = bonds[i];
  // (the arm of a framework bond: its shortest image, as the host takes it. See shortestImageOfCell.)
  const float3 raw = relative[d.b].xyz - relative[d.a].xyz;
  const float3 arm = d.framework ? bondedShortestImage(raw, p) : raw;
  const DF3 a = df3FromParts(position[slots[d.a]].xyz, relative[p->atoms+d.a].xyz);
  const DF3 b = df3FromParts(position[slots[d.b]].xyz, relative[p->atoms+d.b].xyz);
  const DF3 preciseArm = preciseImage(df3Sub(b, a), arm, p);
  const DF3 center = df3Add(a, df3Scale(preciseArm, dfOf(0.5f)));
  const float3 r = FLOAT3(center.x.x, center.y.x, center.z.x);
  sites[2u*count+i] = FLOAT4(center.x.y, center.y.y, center.z.y, 0.0f);
  // Report a collapsed bond in the ordinary partial reduction. Keep its mesh entries finite.
  const float distanceAB = length(arm);
  const float ratio = distanceAB > 0.0f ? d.magnitude / distanceAB : 0.0f;
  const float3 mu = ratio * arm;
  sites[2*i] = FLOAT4(r.x, r.y, r.z, 0.0f);
  sites[2*i+1] = FLOAT4(mu.x, mu.y, mu.z, ratio);
  const float3 s = dipoleFractional(r, p->inverseCell);
  const float3 u = (s - floor(s)) * dims;
  const float3 v = dipoleFractional(mu, p->inverseCell) * dims;
  meshSites[2*i] = FLOAT4(u.x, u.y, u.z, 0.0f);
  meshSites[2*i+1] = FLOAT4(v.x, v.y, v.z, 0.0f);
}

// First three powers of (1/r d/dr) applied to erfc(alpha r)/r, or -erf(alpha r)/r
// for an intramolecular exclusion. The series includes coincident charge and dipole centers.
DEVICE_FUNCTION float3 dipoleFactorsAndPotential(float rr, bool exclusion, CONSTANT const BondedParameters* p,
                                                  PRIVATE float* potential)
{
  // Only the rigid-host real-space pass needs the scalar potential.
  // Exclusion energies use the derivatives alone.
  *potential = 0.0f;
  const float aa = p->alpha * p->alpha, x2 = aa * rr;
  const float c = p->coulombFactor, scale = c * p->twoAlphaOverSqrtPi;
  if (exclusion && x2 < 1.0f)
  {
    // Evaluate the three Taylor series together, with constant denominators.
    float3 integrals = FLOAT3(1.0f/23.0f, 1.0f/25.0f, 1.0f/27.0f);
#pragma unroll
    for (int k = 10; k > 0; --k)
    {
      const float n = (float)(2*k + 1);
      integrals = FLOAT3(1.0f/n, 1.0f/(n+2.0f), 1.0f/(n+4.0f)) - (x2 * (1.0f/(float)k)) * integrals;
    }
    return (2.0f * aa * scale) * integrals * FLOAT3(1.0f, -2.0f*aa, 4.0f*aa*aa);
  }
  if (rr == 0.0f) return FLOAT3(0.0f);
  // (the closest distance of the pair kernel, as for the Lennard-Jones term of the framework below: the third factor
  // grows as 1/r^7 and is beyond a float under 2.6e-5 Angstrom, and an infinity times a component of the separation
  // or of a dipole that is zero is no number. An exclusion that gets here is past the reach of the series.)
  const float held = fmax(rr, 1.0e-4f);
  const float r = sqrt(held), x = p->alpha * r;
  *potential = c * (exclusion ? -erf(x) : erfc(x)) / r;
  const float gaussian = scale * exp(-aa * held);
  const float inverseRR = 1.0f / held;
  const float f1 = -(*potential + gaussian) * inverseRR;
  const float f2 = (2.0f * aa * gaussian - 3.0f * f1) * inverseRR;
  return FLOAT3(f1, f2, (-4.0f * aa * aa * gaussian - 5.0f * f2) * inverseRR);
}

DEVICE_FUNCTION float3 dipoleFactors(float rr, bool exclusion, CONSTANT const BondedParameters* p)
{
  float unused;
  return dipoleFactorsAndPotential(rr, exclusion, p, &unused);
}

DEVICE_FUNCTION float3 dipoleRelative(GLOBAL const float4* relative, DipoleBond d)
{
  return 0.5f * (relative[d.a].xyz + relative[d.b].xyz);
}

)CLC" RASPA_STRINGIFY_PAIRS(RASPA_DIPOLE_PAIRS(DEVICE_FUNCTION, float, float3, dot))
    R"CLC(
// The primary-cell exclusion is evaluated in the unwrapped molecule.
// All other interactions use the same minimum image as the charge kernel.
DEVICE_FUNCTION float3 siteDisplacement(float3 r, float3 localR, float3 source, bool exclusion,
                                         uint j, uint count, GLOBAL const float4* relative,
                                         GLOBAL const DipoleBond* bonds, CONSTANT const BondedParameters* p)
{
  if (exclusion)
    return localR - (j < count ? dipoleRelative(relative, bonds[j]) : relative[j-count].xyz);
  return bondedMinimumImage(r - source, p);
}

DEVICE_FUNCTION void dipoleOuter(PRIVATE float* acc, float3 r, float3 g)
{
  acc[2] += r.x*g.x; acc[3] += r.x*g.y; acc[4] += r.x*g.z;
  acc[5] += r.y*g.x; acc[6] += r.y*g.y; acc[7] += r.y*g.z;
  acc[8] += r.z*g.x; acc[9] += r.z*g.y; acc[10] += r.z*g.z;
}

// The smooth primary exclusions and reciprocal tensor are independent of damping.
DEVICE_FUNCTION float3 mutualFactors(float rr, bool exclusion, float thole, float ai, float aj,
                                      CONSTANT const BondedParameters* p)
{
  if (exclusion || thole == 0.0f) return dipoleFactors(rr, exclusion, p);
  const float c = p->coulombFactor, exponent = thole / (c * sqrt(ai*aj));
  const float r3 = rr * sqrt(rr), t = exponent * r3;
  if (t > 30.0f) return dipoleFactors(rr, false, p);
  float3 f = dipoleFactors(rr, true, p);
  if (rr == 0.0f) return f - FLOAT3(c*exponent,0.0f,0.0f);
  const float decay = exp(-t);
  if (t < 0.05f)
  {
    // The series of the three factors with the power of r they share with 1/r^3, 1/r^5 and 1/r^7 divided out
    // (t / r^3 is the exponent): for two sites that nearly meet t^2 is zero in single precision and 1/r^7 is not
    // a number of it, and their product was not one either. (The third factor keeps a 1/r, taken no closer than the
    // 1e-10 Angstrom of the host, see 'dampedRadial'.)
    const float l3 = 1.0f+t*(-0.5f+t*(1.0f/6.0f+t*(-1.0f/24.0f+t/120.0f)));
    const float l5 = 0.5f+t*(-1.0f/3.0f+t*(0.125f-t/30.0f));
    const float l7 = l5 - 0.6f*decay;
    const float r = sqrt(rr), scale = c*exponent;
    return f + scale*FLOAT3(-l3,3.0f*exponent*l5*r,-15.0f*exponent*l7/fmax(r,1.0e-10f));
  }
  // (here and not before the series, which has no use for it: 1/r^2 of two sites that nearly meet is not a number of
  // single precision)
  const float inv = 1.0f/rr;
  const float l3 = 1.0f-decay;
  const float l5 = l3-t*decay;
  const float l7 = l5 - 0.6f*t*t*decay;
  return f + (c/r3)*FLOAT3(-l3,3.0f*l5*inv,-15.0f*l7*inv*inv);
}

// Source widths use the same units as the PCG polarizabilities. A bond
// carries the mean of its endpoints, a point with zero width uses its partner.
DEVICE_FUNCTION float3 permanentFactors(float rr, float thole, float ai, float aj,
                                        CONSTANT const BondedParameters* p)
{
  const float single = fmax(ai,aj);
  if (single == 0.0f) return dipoleFactors(rr, false, p);
  return mutualFactors(rr, false, thole, ai > 0.0f ? ai : single, aj > 0.0f ? aj : single, p);
}

DEVICE_FUNCTION float sourceAlpha(uint j, uint count, GLOBAL const DipoleBond* bonds, GLOBAL const float* alpha)
{
  return j < count ? 0.5f*(alpha[bonds[j].a] + alpha[bonds[j].b]) : alpha[j-count];
}

DEVICE_FUNCTION float3 directPolarizationField(float3 r, uint a, uint i, uint j, bool exclusion, uint count,
                                               GLOBAL const float4* position, GLOBAL const uint* slots,
                                               GLOBAL const float4* sites, GLOBAL const float4* relative,
                                               GLOBAL const DipoleBond* bonds, CONSTANT const BondedParameters* p,
                                               GLOBAL const float* alpha, float permanentThole)
{
  const float4 source = j < count ? sites[2*j] : position[slots[j-count]];
  const float3 dr = siteDisplacement(r, relative[a].xyz, source.xyz, exclusion, j, count, relative, bonds, p);
  const float rr = dot(dr,dr);
  if (!exclusion && !insideDipoleCutoff(rr, r, source.xyz, i, j, count, relative, sites, p)) return FLOAT3(0.0f);
  const float3 f = permanentThole > 0.0f && !exclusion
      ? permanentFactors(rr, permanentThole, alpha[a], sourceAlpha(j,count,bonds,alpha), p)
      : dipoleFactors(rr, exclusion, p);
  if (j < count) return momentField(f.x, f.y, sites[2*j+1].xyz, dr);
  return -source.w * f.x * dr;
}

// Sample only the guest part of -m.E/2, plus the total retained by the field solve.
// The remaining field belongs to the framework, including its fixed potential.
KERNEL void sampleDirectPolarization(GLOBAL const float4* position, GLOBAL const uint* slots,
                                     CONSTANT const BondedParameters* p, GLOBAL const float4* sites,
                                     GLOBAL const uint* offsets, GLOBAL const uint* neighbors,
                                     GLOBAL const float4* induced, VALUE_ARG(uint, count), VALUE_ARG(uint, atoms),
                                     GLOBAL const float4* relative, GLOBAL const DipoleBond* bonds,
                                     VALUE_ARG(uint, reciprocalSources), VALUE_ARG(uint, polarize),
                                     GLOBAL const uint* species, VALUE_ARG(uint, start), VALUE_ARG(uint, columns),
                                     GLOBAL float* output, LOCAL_ARG(float, bins) KERNEL_INDEX_ARGS)
{
  LOCAL_ARG_BIND(float, bins);
  GLOBAL const uint* desc = species + start + 3u * GROUP_ID();
  const uint lid = LOCAL_ID(), lanes = LOCAL_SIZE(), a = desc[0] + lid, i = count + a;
  for (uint c = 0; c < columns; ++c) bins[c*lanes + lid] = 0.0f;
  if (a < desc[1])
  {
    const float4 m = induced[a];
    bins[(columns-1u)*lanes + lid] = m.w;
    if (polarize == 1u && m.w != 0.0f)
    {
      const float3 r = position[slots[a]].xyz;
      for (uint k = offsets[i]; k < offsets[i+1]; ++k)
      {
        const uint tagged = neighbors[k], j = tagged & 0x7fffffffu;
        const bool exclusion = (tagged & 0x80000000u) != 0u;
        if ((exclusion && reciprocalSources != 1u) || (j < count ? bonds[j].framework != 0u : j-count >= atoms)) continue;
        const uint source = species[j < count ? bonds[j].a : j-count];
        const float3 e = directPolarizationField(r, a, i, j, exclusion, count, position, slots,
                                                  sites, relative, bonds, p, 0, 0.0f);
        bins[source*lanes + lid] -= 0.5f * dot(m.xyz, e);
      }
    }
  }
  LOCAL_BARRIER();
  for (uint c = lid; c < columns; c += lanes)
  {
    float sum = 0.0f;
    for (uint k = 0; k < lanes; ++k) sum += bins[c*lanes + k];
    output[desc[2] + c] = sum;
  }
}

// Combine the permanent mesh field, primary exclusions and the real-space field
// before applying alpha, including at neutral polarizable sites.
KERNEL void computeDirectPolarization(GLOBAL const float4* RESTRICT position, GLOBAL const uint* RESTRICT slots,
                                      CONSTANT const BondedParameters* p, GLOBAL const float4* RESTRICT sites,
                                      GLOBAL const uint* RESTRICT offsets, GLOBAL const uint* RESTRICT neighbors,
                                      GLOBAL const float* RESTRICT alpha, GLOBAL float4* RESTRICT induced,
                                      VALUE_ARG(uint, count), VALUE_ARG(uint, atoms), GLOBAL const float4* RESTRICT relative,
                                      GLOBAL const DipoleBond* RESTRICT bonds, GLOBAL float4* RESTRICT probes,
                                      GLOBAL float4* RESTRICT probeGradients, VALUE_ARG(uint, reciprocalSources),
                                      VALUE_ARG(int, nx), VALUE_ARG(int, ny), VALUE_ARG(int, nz),
                                      GLOBAL const float4* RESTRICT host, VALUE_ARG(uint, hostCount),
                                      VALUE_ARG(uint, polarize), GLOBAL float4* RESTRICT force,
                                      VALUE_ARG(float, permanentThole) KERNEL_INDEX_ARGS)
{
  // Split long real-space probe rows just like force rows. Inactive
  // lanes participate in the barrier, and only the leader writes a site.
  LOCAL_DECL(float4 fields[DIPOLE_GROUP]);
  float imageContact = 0.0f;
  const uint item = GLOBAL_ID(), lid = LOCAL_ID();
  const uint a = item / DIPOLE_LANES, lane = item % DIPOLE_LANES, i = count + a;
  float3 e = FLOAT3(0.0f);
  if (a < atoms && alpha[a] != 0.0f && (polarize != 2u || reciprocalSources == 2u))
  {
    const float3 r = position[slots[a]].xyz;
    for (uint k = offsets[i] + lane; k < offsets[i+1]; k += DIPOLE_LANES)
    {
      const uint tagged = neighbors[k], j = tagged & 0x7fffffffu;
      const bool exclusion = (tagged & 0x80000000u) != 0u;
      if (exclusion && reciprocalSources != 1u) continue;
      if (polarize == 2u && (j < count ? !bonds[j].framework : j-count < atoms)) continue;
      if (polarize == 3u && exclusion)
      {
        // Match the CPU operator's check for a missing same-molecule real image.
        const float3 dr = relative[a].xyz - (j < count ? dipoleRelative(relative, bonds[j]) : relative[j-count].xyz);
        if (dot(dr,dr) >= p->cutOffChargeSquared)
        {
          const float3 image = bondedMinimumImage(dr, p);
          if (dot(image,image) < p->cutOffChargeSquared) imageContact = 1.0f;
        }
      }
      e += directPolarizationField(r, a, i, j, exclusion, count, position, slots, sites, relative, bonds, p,
                                   alpha, permanentThole);
    }
  }
  fields[lid] = FLOAT4(e.x,e.y,e.z,imageContact);
  LOCAL_BARRIER();
  if (a >= atoms || lane) return;
  const float3 dims = FLOAT3((float)nx, (float)ny, (float)nz);
  if (reciprocalSources)
  {
    const float3 gradient = dipoleCartesianGradient(probeGradients[2*a+1].xyz * dims, p->inverseCell);
    e -= gradient;
    // Only the all-source solve fuses the permanent charge gather here.
    if (reciprocalSources == 1u)
    {
      const uint slot = slots[a];
      const float3 df = position[slot].w * gradient;
      force[slot] += FLOAT4(df.x, df.y, df.z, 0.0f);
    }
  }
  if (alpha[a] == 0.0f)
  {
    induced[a] = FLOAT4(0.0f, 0.0f, 0.0f, 0.0f);
    return;
  }
  if (hostCount) e -= host[5*i+1].xyz;
#pragma unroll
  for (uint t = 1; t < DIPOLE_LANES; ++t)
  {
    e += fields[lid+t].xyz;
    imageContact += fields[lid+t].w;
  }
  if (polarize == 3u)
  {
    induced[a] = FLOAT4(e.x,e.y,e.z,imageContact);
    return;
  }
  const float3 m = alpha[a] * e;
  induced[a] = FLOAT4(m.x, m.y, m.z, -0.5f * dot(m,e));
  if (reciprocalSources)
  {
    const float3 v = dipoleFractional(m, p->inverseCell) * dims;
    const float3 off = probes[2*a+1].xyz;
    const float3 g = probeGradients[2*a].xyz * v + FLOAT3(off.x*v.y + off.y*v.z,
                                                        off.x*v.x + off.z*v.z,
                                                        off.y*v.x + off.z*v.y);
    probeGradients[2*a] = FLOAT4(g.x, g.y, g.z, 0.0f);
    probes[2*a+1] = FLOAT4(v.x, v.y, v.z, 0.0f);
  }
}

// Shared by the force and component kernels. The charge sign follows
// the direction of dr from the partner to the central site.
DEVICE_FUNCTION float permanentPairEnergy(bool dipole, bool other, float4 ri, float4 rj, float3 mu,
                                          float3 nu, float3 dr, float3 f)
{
  if (dipole && other) return dipoleDipole(f.x, f.y, mu, nu, dr);
  if (!dipole && !other) return 0.0f;
  return chargeDipole(f.x, dipole ? -rj.w : ri.w, dipole ? mu : nu, dr);
}

// Full neighbour rows. Each work-item evaluates its own gradient and half the energy and pair strain.
// The bonded kernel has already corrected the atomic charge mesh virial. Only the additional
// real-space gradients and the dipole part of the mesh require the center-of-mass correction here.
KERNEL_GROUP_SIZE(DIPOLE_GROUP)
void dipolePairs(GLOBAL const float4* RESTRICT position, GLOBAL const float4* RESTRICT relative,
                 GLOBAL const uint* RESTRICT slots, GLOBAL const DipoleBond* RESTRICT bonds,
                 CONSTANT const BondedParameters* p, VALUE_ARG(int, nx), VALUE_ARG(int, ny), VALUE_ARG(int, nz),
                 VALUE_ARG(uint, count), VALUE_ARG(uint, atoms), GLOBAL const float4* RESTRICT sites,
                 GLOBAL const float4* RESTRICT meshGradient, GLOBAL const uint* RESTRICT molecule,
                 GLOBAL const float4* RESTRICT com, GLOBAL const uint* RESTRICT offsets,
                 GLOBAL const uint* RESTRICT neighbors, GLOBAL float4* RESTRICT gradients,
                 GLOBAL float* RESTRICT partials, GLOBAL const float4* RESTRICT induced,
                 VALUE_ARG(uint, polarize), GLOBAL const float4* RESTRICT probeGradients,
                 VALUE_ARG(uint, reciprocalSources), GLOBAL const float4* RESTRICT host,
                 VALUE_ARG(uint, hostCount), VALUE_ARG(uint, guestAtoms),
                 GLOBAL const float* RESTRICT alpha, VALUE_ARG(float, thole),
                 VALUE_ARG(float, permanentThole) KERNEL_INDEX_ARGS)
{
  LOCAL_DECL(float scratch[DIPOLE_PARTIALS * DIPOLE_GROUP]);
  LOCAL_DECL(float4 ends[2*DIPOLE_GROUP]);
  const uint item = GLOBAL_ID(), lid = LOCAL_ID();
  const uint i = item / DIPOLE_LANES, lane = item % DIPOLE_LANES;
  const bool dipole = i < count;
  float acc[DIPOLE_PARTIALS];
  for (uint k = 0; k < DIPOLE_PARTIALS; ++k) acc[k] = 0.0f;
  if (i < count + atoms)
  {
    const uint a = dipole ? bonds[i].a : i - count;
    const float4 ri = dipole ? sites[2*i] : position[slots[a]];
    const float3 localR = dipole ? dipoleRelative(relative, bonds[i]) : relative[a].xyz;
    const float3 mu = dipole ? sites[2*i+1].xyz : FLOAT3(0.0f);
    const bool guest = a < guestAtoms;
    // One response per row, shared by every partner and by the mesh virial.
    const float4 response = polarize && !dipole && guest ? induced[a] : FLOAT4(0.0f, 0.0f, 0.0f, 0.0f);
    float3 g = FLOAT3(0.0f), h = FLOAT3(0.0f), nonbonded = FLOAT3(0.0f);
    if (dipole && !lane)
    {
      const float3 dims = FLOAT3((float)nx, (float)ny, (float)nz);
      g = dipoleCartesianGradient(meshGradient[2*i].xyz * dims, p->inverseCell);
      h = dipoleCartesianGradient(meshGradient[2*i+1].xyz * dims, p->inverseCell);
      nonbonded = g;
      dipoleOuter(acc, -mu, h);
    }
    else if (!dipole && reciprocalSources && guest && !lane)
    {
      const float3 dims = FLOAT3((float)nx, (float)ny, (float)nz);
      g = dipoleCartesianGradient(probeGradients[2*a].xyz * dims, p->inverseCell);
      nonbonded = g;
      dipoleOuter(acc, -response.xyz, dipoleCartesianGradient(probeGradients[2*a+1].xyz * dims, p->inverseCell));
    }
    if (polarize && !dipole && guest && !lane) acc[12] = response.w;
    const uint end = offsets[i+1];
    for (uint k = offsets[i] + lane; k < end; k += DIPOLE_LANES)
    {
      const uint tagged = neighbors[k], j = tagged & 0x7fffffffu;
      const bool exclusion = (tagged & 0x80000000u) != 0u;
      const bool otherDipole = j < count;
      const float4 rj = otherDipole ? sites[2*j] : position[slots[j-count]];
      // An excluded pair of the framework (a bond dipole with a charge at its own end, two that share an end) is
      // taken at its shortest image, as the host takes it ('BondDipoles::hostInternal'): it has no cutoff, and the
      // rounded image is another one beyond half the smallest width of a skewed cell.
      const float3 rounded = siteDisplacement(ri.xyz, localR, rj.xyz, exclusion && a < guestAtoms,
                                              j, count, relative, bonds, p);
      const float3 dr = exclusion && a >= guestAtoms ? bondedShortestOfWrapped(rounded, p) : rounded;
      const float rr = dot(dr, dr);
      if (!exclusion && !insideDipoleCutoff(rr, ri.xyz, rj.xyz, i, j, count, relative, sites, p)) continue;
      const float3 f = dipoleFactors(rr, exclusion, p);
      // Atom-atom rows here only differentiate the induced moments.
      // Their permanent energy is already handled by the charge kernel.
      const bool otherGuest = otherDipole ? !bonds[j].framework : j-count < guestAtoms;
      const bool react = (polarize == 1u && (!exclusion || reciprocalSources == 1u)) ||
                         (polarize == 2u && guest != otherGuest);
      if (!dipole && !otherDipole)
      {
        if (!react) continue;
        const float3 right = j-count < guestAtoms ? induced[j-count].xyz : FLOAT3(0.0f);
        const float3 hField = permanentThole > 0.0f && !exclusion
            ? permanentFactors(rr, permanentThole, alpha[a], alpha[j-count], p) : f;
        float3 grad = momentField(hField.x, hField.y, rj.w * response.xyz - ri.w * right, dr);
        if (thole >= 0.0f && guest && otherGuest && alpha[a] > 0.0f && alpha[j-count] > 0.0f)
        {
          const float3 tensor = mutualFactors(rr, exclusion, thole, alpha[a], alpha[j-count], p);
          grad += dipolePairGradient(tensor.y, tensor.z, response.xyz, right, dr);
        }
        g += grad;
        // The only excluded atom-atom rows are internal to a guest.
        if (!exclusion)
        {
          nonbonded += grad;
          dipoleOuter(acc, 0.5f * dr, grad);
        }
        continue;
      }

      const float3 nu = otherDipole ? sites[2*j+1].xyz : FLOAT3(0.0f);
      const float u = permanentPairEnergy(dipole, otherDipole, ri, rj, mu, nu, dr, f);
      float3 grad;
      if (dipole && otherDipole)
      {
        grad = dipolePairGradient(f.y, f.z, mu, nu, dr);
        h -= momentField(f.x, f.y, nu, dr);
      }
      else
      {
        const float3 moment = dipole ? mu : nu;
        const float q = dipole ? rj.w : -ri.w;
        grad = -chargeGradient(f.x, f.y, q, moment, dr);
        if (dipole) h += q * f.x * dr;
        if (react && (dipole ? j-count < guestAtoms : guest))
        {
          const float3 m = dipole ? induced[j-count].xyz : response.xyz;
          const float3 hField = permanentThole > 0.0f && !exclusion
              ? permanentFactors(rr, permanentThole, sourceAlpha(i,count,bonds,alpha),
                                  sourceAlpha(j,count,bonds,alpha), p) : f;
          grad += dipolePairGradient(hField.y, hField.z, m, moment, dr);
          if (dipole) h -= momentField(hField.x, hField.y, m, dr);
        }
      }
      g += grad;
      if (exclusion)
      {
        acc[1] += 0.5f * u;
        if (a >= guestAtoms) dipoleOuter(acc, 0.5f * dr, grad);
      }
      else
      {
        const uint b = otherDipole ? bonds[j].a : j - count;
        // The mobile host uses slot 13 for host-host terms. Only a cached rigid host uses it for VDW.
        if (a >= guestAtoms && b >= guestAtoms) acc[13] += 0.5f * u;
        else if (a >= guestAtoms || b >= guestAtoms) acc[14] += 0.5f * u;
        else acc[0] += 0.5f * u;
        nonbonded += grad;
        dipoleOuter(acc, 0.5f * dr, grad);
      }
    }
    if (hostCount && !lane)
    {
      const float4 a0 = host[5*i], a1 = host[5*i+1], a2 = host[5*i+2], a3 = host[5*i+3], a4 = host[5*i+4];
      g += a0.xyz;
      nonbonded += a0.xyz;
      h += a1.xyz;
      acc[13] = a0.w;
      acc[14] = a1.w;
      acc[15] = a2.w;
      acc[2] += a2.x; acc[3] += a2.y; acc[4] += a2.z;
      acc[5] += a3.x; acc[6] += a3.y; acc[7] += a3.z;
      acc[8] += a4.x; acc[9] += a4.y; acc[10] += a4.z;
    }
    if (a < guestAtoms) dipoleOuter(acc, com[molecule[a]].xyz - localR, nonbonded);
    if (dipole)
    {
      const float3 raw = relative[bonds[i].b].xyz - relative[a].xyz;
      const float3 arm = bonds[i].framework ? bondedShortestImage(raw, p) : raw;
      const float rr = dot(arm, arm);
      if (!(rr > 0.0f)) acc[11] = 1.0f;
      const float3 rotation = sites[2*i+1].w * dipoleTransverse(arm, h, rr > 0.0f ? rr : 1.0f);
      if (bonds[i].framework) dipoleOuter(acc, arm, rotation);
      const float3 ga = 0.5f * g - rotation, gb = 0.5f * g + rotation;
      ends[2*lid] = FLOAT4(ga.x, ga.y, ga.z, acc[1]);
      ends[2*lid+1] = FLOAT4(gb.x, gb.y, gb.z, 0.0f);
    }
    else
      ends[2*lid] = FLOAT4(g.x, g.y, g.z, acc[1]);
  }
  // The endpoint projection and virial are linear in each lane's force.
  // Merge only the endpoint gradients. The usual reduction sums all energies.
  LOCAL_BARRIER();
  if (!lane && i < count + atoms)
  {
    float4 ga = ends[2*lid];
#pragma unroll
    for (uint t = 1; t < DIPOLE_LANES; ++t) ga += ends[2*(lid+t)];
    gradients[dipole ? 2*i : count+i] = ga;
    if (dipole)
    {
      float4 gb = ends[2*lid+1];
#pragma unroll
      for (uint t = 1; t < DIPOLE_LANES; ++t) gb += ends[2*(lid+t)+1];
      gradients[2*i+1] = gb;
    }
  }
  for (uint k = 0; k < DIPOLE_PARTIALS; ++k) scratch[k * DIPOLE_GROUP + lid] = acc[k];
  reducePartials(scratch, DIPOLE_PARTIALS, partials, lid, DIPOLE_GROUP, GROUP_ID());
}

// Same columns as clusterPairs. The gradient padding carries the
// unwrapped exclusion energy already evaluated in dipolePairs.
KERNEL void sampleDipolePairs(GLOBAL const float4* RESTRICT position, GLOBAL const uint* RESTRICT slots,
                       GLOBAL const DipoleBond* RESTRICT bonds, CONSTANT const BondedParameters* p,
                       GLOBAL const float4* RESTRICT sites, GLOBAL const uint* RESTRICT offsets,
                       GLOBAL const uint* RESTRICT neighbors, VALUE_ARG(uint, count),
                       VALUE_ARG(uint, start), VALUE_ARG(uint, hostCount),
                       GLOBAL const uint* RESTRICT species, GLOBAL const float4* RESTRICT gradients,
                       GLOBAL const float4* RESTRICT host, GLOBAL float2* RESTRICT output,
                       GLOBAL const float4* RESTRICT relative, LOCAL_ARG(float2, bins) KERNEL_INDEX_ARGS)
{
  LOCAL_ARG_BIND(float2, bins);
  GLOBAL const uint* desc = species + start + 7u * GROUP_ID();
  const uint first = desc[0], atoms = desc[1], component = desc[2], offset = desc[3];
  const uint lid = LOCAL_ID(), item = desc[4] + lid, firstBond = desc[5], moments = desc[6];
  const uint columns = component + 4u;
  const uint row = item / DIPOLE_LANES, lane = item % DIPOLE_LANES;
  const bool dipole = row < moments;
  const uint lanes = LOCAL_SIZE();
  for (uint c = 0; c < columns; ++c) bins[c * lanes + lid] = FLOAT2(0.0f, 0.0f);
  if (row < moments + atoms)
  {
    const uint i = dipole ? firstBond + row : count + first + row - moments;
    if (!lane) bins[(columns-1u)*lanes + lid] =
          FLOAT2(hostCount ? host[5*i+2].w : 0.0f, gradients[dipole ? 2*i : count+i].w);
    const uint hostCol = component + 1u;
    if (hostCount && !lane)
      bins[hostCol*lanes + lid] = FLOAT2(host[5*i].w, host[5*i+1].w);
    const float4 ri = dipole ? sites[2*i] : position[slots[i-count]];
    const float3 mu = dipole ? sites[2*i+1].xyz : FLOAT3(0.0f);
    for (uint k = offsets[i]+lane; k < offsets[i+1]; k += DIPOLE_LANES)
    {
      const uint j = neighbors[k];
      if ((j & 0x80000000u) || (!dipole && j >= count)) continue;
      const uint b = j < count ? bonds[j].a : j - count;
      const uint partner = species[b];
      if (partner != NO_ATOM && partner > component) continue;
      const uint col = partner == NO_ATOM ? hostCol : partner;
      const float4 rj = j < count ? sites[2*j] : position[slots[b]];
      const float3 dr = bondedMinimumImage(ri.xyz - rj.xyz, p);
      const float rr = dot(dr,dr);
      if (!insideDipoleCutoff(rr, ri.xyz, rj.xyz, i, j, count, relative, sites, p)) continue;
      const float3 nu = j < count ? sites[2*j+1].xyz : FLOAT3(0.0f);
      const float u = permanentPairEnergy(dipole, j < count, ri, rj, mu, nu, dr, dipoleFactors(rr, false, p));
      bins[col * lanes + lid] += FLOAT2(0.0f, u);
    }
  }
  LOCAL_BARRIER();
  for (uint c = lid; c < columns; c += lanes)
  {
    float2 total = FLOAT2(0.0f, 0.0f);
    for (uint k = 0; k < lanes; ++k) total += bins[c * lanes + k];
    output[offset + c] = total;
  }
}

// One writer per atom even where several bonds meet.
KERNEL void dipoleGather(GLOBAL const uint* RESTRICT slots, GLOBAL const uint* RESTRICT offsets,
                         GLOBAL const uint* RESTRICT endpoints, GLOBAL const float4* RESTRICT gradients,
                         VALUE_ARG(uint, count), VALUE_ARG(uint, atoms), GLOBAL float4* RESTRICT force KERNEL_INDEX_ARGS)
{
  const uint a = GLOBAL_ID();
  if (a >= atoms) return;
  float3 g = gradients[2*count+a].xyz;
  for (uint k = offsets[a]; k < offsets[a+1]; ++k) g += gradients[endpoints[k]].xyz;
  const uint s = slots[a];
  const float4 f = force[s];
  force[s] = FLOAT4(f.x + g.x, f.y + g.y, f.z + g.z, f.w);
}
)CLC";

// A fixed host is an external potential. Its reciprocal mesh is immutable, independent of the
// guest FFT, so the framework self energy never enters the reduction. One thread per guest site.
// mode 1 gathers the host field before direct polarization. Modes 0 and 2 differentiate at fixed moments.
const char* const deviceKernelFrameworkSource = R"CLC(
KERNEL void frameworkPairs(GLOBAL const float4* RESTRICT position, GLOBAL const uint* RESTRICT slots,
                           GLOBAL const float4* RESTRICT sites, CONSTANT const BondedParameters* p,
                           GLOBAL const float4* RESTRICT sources, GLOBAL const uint* RESTRICT offsets,
                           GLOBAL const uint* RESTRICT neighbors, GLOBAL const float4* RESTRICT grid,
                           GLOBAL const float4* RESTRICT lj, GLOBAL const uint* RESTRICT types,
                           GLOBAL const float4* RESTRICT induced, GLOBAL float4* RESTRICT outputValues,
                           VALUE_ARG(uint, count), VALUE_ARG(uint, atoms), VALUE_ARG(uint, hostAtoms),
                           VALUE_ARG(uint, typeCount), VALUE_ARG(uint, mode), VALUE_ARG(float, cutoffVDW2),
                           VALUE_ARG(int, nx), VALUE_ARG(int, ny), VALUE_ARG(int, nz),
                           GLOBAL const float4* RESTRICT relative, VALUE_ARG(uint, hostCount),
                           GLOBAL const float* RESTRICT alpha, VALUE_ARG(float, permanentThole) KERNEL_INDEX_ARGS)
{
  const uint i = GLOBAL_ID();
  const bool bond = i < count, probe = mode == 1u;
  if (i >= count + atoms || (probe && bond)) return;
  const uint a = bond ? 0u : i - count;
  const float4 r = bond ? sites[2*i] : position[slots[a]];
  const float3 moment = bond ? sites[2*i+1].xyz : mode == 2u ? induced[a].xyz : FLOAT3(0.0f);
  const float3 dims = FLOAT3((float)nx, (float)ny, (float)nz);
  const float3 frac = dipoleFractional(r.xyz, p->inverseCell);
  const float3 u = (frac - floor(frac)) * dims;
  const float3 m = dipoleFractional(moment, p->inverseCell) * dims;
  DipoleAxis x, y, z;
  dipoleAxis(u.x, nx, &x);
  dipoleAxis(u.y, ny, &y);
  dipoleAxis(u.z, nz, &z);
  float3 g = FLOAT3(0.0f), h = g;
  float4 t = FLOAT4(0.0f,0.0f,0.0f,0.0f), v = t;
  float phi = 0.0f;
  for (uint j = 0; j < MESH_ORDER; ++j)
    for (uint k = 0; k < MESH_ORDER; ++k)
    {
      const uint row = (dipoleIndex(x.anchor,j,nx)*ny + dipoleIndex(y.anchor,k,ny))*nz;
      const float w = x.w[j]*y.w[k], dx = x.d[j]*y.w[k], dy = x.w[j]*y.d[k], dxy = x.d[j]*y.d[k];
      for (uint l = 0; l < MESH_ORDER; ++l)
      {
        const uint node = row + dipoleIndex(z.anchor,l,nz);
        const float4 data = grid[2*node];
        const float3 dw = FLOAT3(dx*z.w[l],dy*z.w[l],w*z.d[l]);
        h += data.x * dw;
        if (probe) continue;
        const float weight = w*z.w[l];
        const float scale = r.w*weight + dot(m,dw);
        phi += data.x * weight;
        t += scale * data;
        v += scale * grid[2*node+1];
        g.x += data.x * ((m.x*x.dd[j]*y.w[k]+m.y*dxy)*z.w[l]+m.z*dx*z.d[l]);
        g.y += data.x * ((m.x*dxy+m.y*x.w[j]*y.dd[k])*z.w[l]+m.z*dy*z.d[l]);
        g.z += data.x * ((m.x*dx+m.y*dy)*z.d[l]+m.z*w*z.dd[l]);
      }
    }
  h = dipoleCartesianGradient(h*dims, p->inverseCell);
  g = dipoleCartesianGradient(g*dims, p->inverseCell) + r.w*h;
  float strain[11] = {0.0f,0.0f,t.y,t.z,t.w,t.z,v.x,v.y,t.w,v.y,v.z};
  dipoleOuter(strain, -moment, h);
  const float fourier = bond ? dot(moment,h) : r.w*phi;
  float energy = 0.0f, vdw = 0.0f;
  for (uint k = offsets[count+atoms+i]; k < offsets[count+atoms+i+1]; ++k)
  {
    const uint j = neighbors[k];
    const float4 source = sources[2*j], info = sources[2*j+1];
    const float3 dr = bondedMinimumImage(r.xyz - source.xyz, p);
    const float rr = dot(dr,dr);
    float3 grad = FLOAT3(0.0f);
    if (!probe && !bond && j < hostAtoms && rr < cutoffVDW2)
    {
      const float4 param = lj[types[a]*typeCount + (uint)info.w];
      if (param.x != 0.0f)
      {
        // (the closest distance of the pair kernel, and no direction for two sites on one point; (sigma / r)^6 at
        // its bound, lennardJonesBound: at that distance the gradient factor is beyond a float for ordinary
        // parameters, and the infinity times a zero component of a separation that is not zero is no number)
        const float rrSafe = fmax(rr, 1.0e-4f), s = param.y / rrSafe, s6 = s*s*s;
        const float bound = lennardJonesBound(param.x);
        if (s6 > bound)
        {
          const float2 held = lennardJonesAtBound(param.x, bound, 1.0f/rrSafe);
          vdw += held.x - param.z;
          if (rr > 0.0f) grad += held.y*dr;
        }
        else
        {
          vdw += param.x*s6*(s6-1.0f) - param.z;
          if (rr > 0.0f) grad += (12.0f*param.x*s6*(0.5f-s6)/rrSafe)*dr;
        }
      }
    }
    bool inside = rr < p->cutOffChargeSquared;
    if (fabs(rr - p->cutOffChargeSquared) <= p->cutoffBand)
      inside = preciseCutoff(preciseSite(r.xyz, i, count, relative, sites, p),
                             df3FromParts(source.xyz, sources[2*hostCount+j].xyz), p);
    if (inside)
    {
      float potential;
      const float3 f = dipoleFactorsAndPotential(rr, false, p, &potential);
      const float3 nu = info.xyz;
      const float c = dot(nu,dr);
      const float3 potentialGradient = source.w*f.x*dr - momentField(f.x, f.y, nu, dr);
      const float3 response = permanentThole > 0.0f && !bond
          ? permanentFactors(rr, permanentThole, alpha[a], sources[2*hostCount+j].w, p) : f;
      h += probe ? source.w*response.x*dr - momentField(response.x, response.y, nu, dr) : potentialGradient;
      if (probe) continue;
      if (bond)
        energy += dot(moment, potentialGradient);
      else
        energy += r.w*(source.w*potential - f.x*c);
      grad += r.w*potentialGradient - chargeGradient(response.x, response.y, source.w, moment, dr)
              + dipolePairGradient(response.y, response.z, moment, nu, dr);
      // The fixed bond rotates under strain while its length-independent magnitude stays fixed.
      const float nn = dot(nu,nu);
      if (nn > 0.0f)
      {
        const float3 dh = -r.w*f.x*dr - momentField(response.x, response.y, moment, dr);
        dipoleOuter(strain, nu, dipoleTransverse(nu, dh, nn));
      }
    }
    g += grad;
    dipoleOuter(strain, dr, grad);
  }
  outputValues[5*i+1] = FLOAT4(h.x,h.y,h.z,energy);
  if (probe) return;
  outputValues[5*i] = FLOAT4(g.x,g.y,g.z,vdw);
  outputValues[5*i+2] = FLOAT4(strain[2],strain[3],strain[4],fourier);
  outputValues[5*i+3] = FLOAT4(strain[5],strain[6],strain[7],0.0f);
  outputValues[5*i+4] = FLOAT4(strain[8],strain[9],strain[10],0.0f);
}
)CLC";
