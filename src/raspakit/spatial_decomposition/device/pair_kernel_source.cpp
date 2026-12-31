module;

module spatial_decomposition_device_kernels;

// Device source of the cluster pair kernel: the list build, the pruning and the pair evaluation. Written in the
// kernel dialect of kernel_sources.ixx (the GLOBAL / LOCAL / KERNEL_GROUP_SIZE / FLOAT3 ... macros, defined by
// the backend that compiles the source; OpenCL C 1.2 today), so that the physics has one source per backend
// family. The pair kernel is the device transcription of the lane loop of ClusterPairKernel<float>::compute
// (cluster_kernel.ixx), so that the two stay comparable line by line.
//
// Slots: the atoms in coarse-cell order (cells at least the list cutoff wide), Morton-sorted within a cell and
// padded per cell to a multiple of 8, so that i-clusters (8 slots) and j-clusters (4 slots) are compact and never
// span two cells. A dummy slot carries the molecule NO_ATOM and a far-away build position.
//
// Lists: per i-cluster a strided row of at most `blocksPerCluster` blocks (j-cluster, 32-bit pair mask with bit
// a * 4 + b for the pair (8 I + a, 4 J + b)) and a count: the outer list (cutoff + Verlet skin), built from the
// 27-cell stencil of the i-cluster's cell with the positions of the binning. The pair kernel works on the lane
// lists derived from it at the current positions every few steps: per work-item (a, b) of the i-cluster the
// j-clusters J of its listed pairs within cutoff + prune skin, so that the kernel evaluates listed pairs only
// (the pairs of a block are about half real pairs: dummies, same-molecule pairs and pairs beyond the cutoff
// make up the rest). Both are *full* lists: every pair appears in the lists of both its clusters, so the pair
// kernel accumulates only the force on the i atom (no atomics, no reduction across work-groups) at twice the
// pair evaluations; the host halves the energies and the strain.
//
// Periodicity: the positions are the wrapped positions of the atoms (no ghost images); the pair vector is taken
// with the minimum image of the current cell (valid while cutoff + skin <= half the smallest perpendicular width,
// which the cell list checks). The list build uses the translation of the stencil offset, and the minimum image
// where the stencil wraps around a small axis.
//
// Same-molecule pairs: the list build leaves out the excluded and the scaled (1-4) pairs of a molecule
// (IntraMolecularExclusions::isExcludedFromPairList; the bonded kernel evaluates the scaled pairs), given as a
// CSR table over the atoms in system order (`exclusionStart` per atom, bit 31 set when every pair of the
// molecule is excluded, i.e. a rigid molecule; `exclusionPartner` the partner atoms) with the system atom of
// every slot (`slotAtom`). Every other same-molecule pair is listed and evaluated like a pair of two molecules.
// The pairs the polymer bonds of a run exclude (atoms of different molecules in general) are in the same table;
// the atoms that have such partners carry bit 30 of their start, and the build tests their pairs with every
// molecule.
const char* const deviceKernelPairSource =
#include "lj_switch.inc"
R"CLC(
#define CLUSTER_I 8
#define CLUSTER_J 4
#define GROUP_SIZE 32
#ifdef MOBILE_FRAMEWORK
#define PARTIALS 15
// Keep guest and framework partners separate so host-host energies do not
// enter the host-guest term. The row reduction selects the central atom.
#define ADD_PAIR(sum, hostSum, j, value) do { if (typeOf[j] >> 31) hostSum += (value); else sum += (value); } while (0)
#define PAIR_TYPE(i) (typeOf[i] & 0x7fffffffu)
#else
#define PARTIALS 11
#define ADD_PAIR(sum, hostSum, j, value) sum += (value)
#ifdef COMPONENT_SAMPLE
#define PAIR_TYPE(i) (typeOf[i] & 0x7fffffffu)
#else
#define PAIR_TYPE(i) typeOf[i]
#endif
#endif
#if defined(MOBILE_FRAMEWORK) || defined(COMPONENT_SAMPLE)
#define PAIR_RC2(j) (((typeOf[i] | typeOf[j]) >> 31) ? p->frameworkCutOffVDWSquared : cutOffVDWSquared)
#else
#define PAIR_RC2(j) cutOffVDWSquared
#endif
#define STENCIL 27
#define NO_ATOM 0xFFFFFFFFu
#define ALL_EXCLUDED_BIT 0x80000000u
#define OTHER_MOLECULE_BIT 0x40000000u
#define EXCLUSION_OFFSET_MASK 0x3FFFFFFFu

typedef struct
{
  float cell[9];         // ax ay az bx by bz cx cy cz (columns of the cell matrix)
  float inverseCell[9];
  float cutOffVDWSquared;
  float cutOffChargeSquared;
  float alpha;
  float alphaSquared;
  float alphaOverSqrtPi;
  float coulombFactor;
  float innerCutoffSquared;  // (cutoff + prune skin)^2 of the inner list
  uint useCharge;
  uint orthorhombic;
  uint numberOfTypes;
  uint blocksPerCluster;     // stride of the outer list rows
  uint pairsPerLane;         // capacity of a lane list
  uint switchMode;           // Lennard-Jones switching on [r_s, rc]: 0 none, 1 potential switch, 2 force switch
  float switchDistanceSquared;
  float switchDistance;
  float switchInverseWidth;  // 1 / (rc - r_s)
  float switchInverseCutOff3;  // rc^-3
  float switchA12;           // rc^6 / (rc^6 - r_s^6)
  float switchA6;            // rc^3 / (rc^3 - r_s^3)
  float frameworkCutOffVDWSquared;
  float frameworkSwitchDistance;
  uint unlistedPartners;
} Parameters;

typedef struct
{
  float cell[9];
  float inverseCell[9];
  float listCutoffSquared;   // (cutoff + Verlet skin)^2 of the outer list
  uint gridX;
  uint gridY;
  uint gridZ;
  uint blocksPerCluster;
  uint orthorhombic;
  uint firstFixed;
  uint fixedCount;
} BuildParameters;

DEVICE_FUNCTION float3 minimumImage(float3 dr, CONSTANT const float* cell, CONSTANT const float* inverseCell,
                           uint orthorhombic)
{
  if (orthorhombic)
  {
    dr.x -= cell[0] * rint(dr.x * inverseCell[0]);
    dr.y -= cell[4] * rint(dr.y * inverseCell[4]);
    dr.z -= cell[8] * rint(dr.z * inverseCell[8]);
    return dr;
  }
  float3 s;
  s.x = inverseCell[0] * dr.x + inverseCell[3] * dr.y + inverseCell[6] * dr.z;
  s.y = inverseCell[1] * dr.x + inverseCell[4] * dr.y + inverseCell[7] * dr.z;
  s.z = inverseCell[2] * dr.x + inverseCell[5] * dr.y + inverseCell[8] * dr.z;
  s -= rint(s);
  float3 r;
  r.x = cell[0] * s.x + cell[3] * s.y + cell[6] * s.z;
  r.y = cell[1] * s.x + cell[4] * s.y + cell[7] * s.z;
  r.z = cell[2] * s.x + cell[5] * s.y + cell[8] * s.z;
  return r;
}

// Bounding box of every j-cluster over its real atoms; w of the minimum is 1 when the cluster has real atoms.
KERNEL void clusterBounds(GLOBAL const float4* RESTRICT buildPosition,  // x, y, z, molecule bits per slot
                            VALUE_ARG(uint, numberOfJClusters),
                            GLOBAL float4* RESTRICT clusterMin,
                            GLOBAL float4* RESTRICT clusterMax KERNEL_INDEX_ARGS)
{
  const uint J = GLOBAL_ID();
  if (J >= numberOfJClusters) return;
  float3 lo = FLOAT3(FLT_MAX, FLT_MAX, FLT_MAX);
  float3 hi = FLOAT3(-FLT_MAX, -FLT_MAX, -FLT_MAX);
  float real = 0.0f;
  for (uint b = 0; b < CLUSTER_J; ++b)
  {
    const float4 p = buildPosition[J * CLUSTER_J + b];
    if (AS_UINT(p.w) != NO_ATOM)
    {
      lo = fmin(lo, p.xyz);
      hi = fmax(hi, p.xyz);
      real = 1.0f;
    }
  }
  clusterMin[J] = FLOAT4(lo, real);
  clusterMax[J] = FLOAT4(hi, 0.0f);
}

// Writes the blocks found by the work-items of a round in order into the row of the work-group (the row keeps
// its true count; blocks beyond the capacity are dropped, the host grows the rows and rebuilds).
DEVICE_FUNCTION uint appendBlocks(LOCAL uint* flags, uint id, uint J, uint mask, uint count, uint capacity,
                         GLOBAL uint* RESTRICT rowCluster, GLOBAL uint* RESTRICT rowMask)
{
  flags[id] = (mask != 0u) ? 1u : 0u;
  LOCAL_BARRIER();
  uint before = 0u;
  uint all = 0u;
  for (uint k = 0; k < GROUP_SIZE; ++k)
  {
    const uint f = flags[k];
    all += f;
    before += (k < id) ? f : 0u;
  }
  if (mask != 0u && count + before < capacity)
  {
    rowCluster[count + before] = J;
    rowMask[count + before] = mask;
  }
  LOCAL_BARRIER();
  return count + all;
}

// Whether the pair (atomI, atomJ) (system atom indices) is left out of the lists: a same-molecule pair that is
// excluded or scaled, or a pair the polymer bonds exclude. A linear scan of the short partner list of atomI (1-2,
// 1-3 and 1-4 partners, the partners through polymer bonds; a rigid molecule is flagged instead of listed).
DEVICE_FUNCTION bool excludedFromList(uint atomI, uint atomJ, bool sameMolecule,
                                      GLOBAL const uint* RESTRICT exclusionStart,
                                      GLOBAL const uint* RESTRICT exclusionPartner)
{
  const uint start = exclusionStart[atomI];
  if (sameMolecule && (start & ALL_EXCLUDED_BIT)) return true;
  const uint end = exclusionStart[atomI + 1] & EXCLUSION_OFFSET_MASK;
  for (uint k = start & EXCLUSION_OFFSET_MASK; k < end; ++k)
  {
    if (exclusionPartner[k] == atomJ) return true;
  }
  return false;
}

// The outer list of one i-cluster per work-group: the candidates are the j-clusters of the 27 cells around the
// cluster's cell (each neighbour cell once, also when the stencil wraps around a small axis); a work-item takes
// one candidate per round, tests its bounding box and builds the 32-bit mask of the pairs within the list cutoff
// (all pairs of two molecules, and the same-molecule pairs that are neither excluded nor scaled).
KERNEL_GROUP_SIZE(GROUP_SIZE)
void buildList(GLOBAL const float4* RESTRICT buildPosition,
               GLOBAL const uint* RESTRICT slotAtom,          // system atom per slot (NO_ATOM for a dummy slot)
               GLOBAL const uint* RESTRICT exclusionStart,    // per system atom: CSR start of its left-out partners
               GLOBAL const uint* RESTRICT exclusionPartner,  // the left-out partners (system atoms)
               GLOBAL const uint* RESTRICT cellSlotStart,     // first slot per coarse cell (cells + 1)
               GLOBAL const uint* RESTRICT cellOfCluster,     // coarse cell per i-cluster
               GLOBAL const float4* RESTRICT clusterMin,
               GLOBAL const float4* RESTRICT clusterMax,
               CONSTANT const BuildParameters* bp,
               GLOBAL uint* RESTRICT outerCluster,            // rows of blocksPerCluster
               GLOBAL uint* RESTRICT outerMask,
               GLOBAL uint* RESTRICT outerCount KERNEL_INDEX_ARGS)
{
  const uint I = GROUP_ID();
  const uint id = LOCAL_ID();
  const uint capacity = bp->blocksPerCluster;
  // (the row offset in the width of a pointer, as the lane offset of compactList: the product of two 32-bit
  // numbers wraps at 2^32 words, 16 GiB a list, which the host, counting in std::size_t, does allocate for a
  // system that large; the rows past it were then written over the first ones)
  GLOBAL uint* RESTRICT rowCluster = outerCluster + (size_t)I * capacity;
  GLOBAL uint* RESTRICT rowMask = outerMask + (size_t)I * capacity;

  LOCAL_DECL(float4 pi[CLUSTER_I]);
  LOCAL_DECL(uint atomI[CLUSTER_I]);
  LOCAL_DECL(uint otherI[CLUSTER_I]);  // the atom has excluded partners in other molecules
  LOCAL_DECL(uint stencilCell[STENCIL]);
  LOCAL_DECL(float4 stencilShift[STENCIL]);  // translation of the neighbour cell; w != 0: image not fixed (minimum image)
  LOCAL_DECL(uint stencilFirst[STENCIL]);    // first candidate index of the neighbour cell
  LOCAL_DECL(uint totalCandidates);
  LOCAL_DECL(uint flags[GROUP_SIZE]);

  const float4 min0 = clusterMin[2 * I];
  const float4 min1 = clusterMin[2 * I + 1];
  const float4 max0 = clusterMax[2 * I];
  const float4 max1 = clusterMax[2 * I + 1];
  if (min0.w == 0.0f && min1.w == 0.0f)
  {
    if (id == 0) outerCount[I] = 0u;
    return;
  }
  const float3 minI = fmin(min0.xyz, min1.xyz);
  const float3 maxI = fmax(max0.xyz, max1.xyz);
  const float listCutoffSquared = bp->listCutoffSquared;

  if (id < CLUSTER_I)
  {
    pi[id] = buildPosition[I * CLUSTER_I + id];
    const uint atom = slotAtom[I * CLUSTER_I + id];
    atomI[id] = atom;
    otherI[id] = (atom != NO_ATOM) ? (exclusionStart[atom] & OTHER_MOLECULE_BIT) : 0u;
  }
  if (id < STENCIL)
  {
    const uint c = cellOfCluster[I];
    const int gx = (int)bp->gridX;
    const int gy = (int)bp->gridY;
    const int gz = (int)bp->gridZ;
    const int cx = (int)(c % bp->gridX);
    const int cy = (int)((c / bp->gridX) % bp->gridY);
    const int cz = (int)(c / (bp->gridX * bp->gridY));
    const int dx = (int)(id % 3u) - 1;
    const int dy = (int)((id / 3u) % 3u) - 1;
    const int dz = (int)(id / 9u) - 1;
    // on an axis with fewer than 3 cells several offsets reach the same cell: keep the first, and take the
    // minimum image for the pairs of such a cell
    const bool first = (dx - gx < -1) && (dy - gy < -1) && (dz - gz < -1);
    const bool ambiguous = (dx - gx >= -1) || (dx + gx <= 1) || (dy - gy >= -1) || (dy + gy <= 1) ||
                           (dz - gz >= -1) || (dz + gz <= 1);
    int nx = cx + dx, ny = cy + dy, nz = cz + dz;
    int wx = 0, wy = 0, wz = 0;
    if (nx < 0) { nx += gx; wx = -1; } else if (nx >= gx) { nx -= gx; wx = 1; }
    if (ny < 0) { ny += gy; wy = -1; } else if (ny >= gy) { ny -= gy; wy = 1; }
    if (nz < 0) { nz += gz; wz = -1; } else if (nz >= gz) { nz -= gz; wz = 1; }
    const uint n = (uint)((nz * gy + ny) * gx + nx);
    const float fx = (float)wx, fy = (float)wy, fz = (float)wz;
    float4 shift;
    shift.x = bp->cell[0] * fx + bp->cell[3] * fy + bp->cell[6] * fz;
    shift.y = bp->cell[1] * fx + bp->cell[4] * fy + bp->cell[7] * fz;
    shift.z = bp->cell[2] * fx + bp->cell[5] * fy + bp->cell[8] * fz;
    shift.w = ambiguous ? 1.0f : 0.0f;
    stencilCell[id] = n;
    stencilShift[id] = shift;
    stencilFirst[id] = first ? (cellSlotStart[n + 1] - cellSlotStart[n]) / CLUSTER_J : 0u;
  }
  LOCAL_BARRIER();
  if (id == 0)
  {
    uint sum = 0u;
    for (uint s = 0; s < STENCIL; ++s)
    {
      const uint n = stencilFirst[s];
      stencilFirst[s] = sum;
      sum += n;
    }
    totalCandidates = sum;
  }
  LOCAL_BARRIER();
  const uint total = totalCandidates;

  uint count = 0u;
  for (uint q0 = 0; q0 < total; q0 += GROUP_SIZE)
  {
    const uint q = q0 + id;
    uint J = 0u;
    uint mask = 0u;
    if (q < total)
    {
      uint s = 0u;  // the stencil entry owning candidate q: the last one starting at or before q
      for (uint k = 1; k < STENCIL; ++k) s = (stencilFirst[k] <= q) ? k : s;
      J = cellSlotStart[stencilCell[s]] / CLUSTER_J + (q - stencilFirst[s]);
      const float4 shift = stencilShift[s];
      const bool ambiguous = shift.w != 0.0f;
      const float4 lo = clusterMin[J];
      bool candidate = lo.w != 0.0f;
      if (candidate && !ambiguous)
      {
        // distance between the bounding boxes, with the translation applied to the j box
        const float3 minJ = lo.xyz + shift.xyz;
        const float3 maxJ = clusterMax[J].xyz + shift.xyz;
        const float3 gap = fmax(fmax(FLOAT3(0.0f, 0.0f, 0.0f), minI - maxJ), minJ - maxI);
        candidate = dot(gap, gap) < listCutoffSquared;
      }
      if (candidate)
      {
        for (uint b = 0; b < CLUSTER_J; ++b)
        {
          const float4 pj = buildPosition[J * CLUSTER_J + b];
          const uint moleculeJ = AS_UINT(pj.w);
          if (moleculeJ == NO_ATOM) continue;
          const uint atomJ = slotAtom[J * CLUSTER_J + b];
          for (uint a = 0; a < CLUSTER_I; ++a)
          {
            const float4 pa = pi[a];
            const uint moleculeI = AS_UINT(pa.w);
            if (moleculeI == NO_ATOM) continue;
            if (moleculeI == moleculeJ)
            {
              // the same atom (the clusters of one cell overlap) or a left-out same-molecule pair
              const uint ai = atomI[a];
              // Unsigned offsets outside the fixed prefix fail the range test.
              const uint fi = ai - bp->firstFixed, fj = atomJ - bp->firstFixed;
              if (fi < bp->fixedCount && fj < bp->fixedCount) continue;
              if (ai == atomJ || excludedFromList(ai, atomJ, true, exclusionStart, exclusionPartner)) continue;
            }
            else if (otherI[a] != 0u)
            {
              // a pair the polymer bonds exclude
              if (excludedFromList(atomI[a], atomJ, false, exclusionStart, exclusionPartner)) continue;
            }
            float3 dr = pa.xyz - pj.xyz - shift.xyz;
            if (ambiguous) dr = minimumImage(dr, bp->cell, bp->inverseCell, bp->orthorhombic);
            if (dot(dr, dr) < listCutoffSquared) mask |= 1u << (a * CLUSTER_J + b);
          }
        }
      }
    }
    count = appendBlocks(flags, id, J, mask, count, capacity, rowCluster, rowMask);
  }
  if (id == 0) outerCount[I] = count;
}
)CLC"
R"CLC(
// The pair list of one i-cluster per work-group from its outer row at the current positions: work-item (a, b),
// a = id / 4, b = id % 4, collects the j-clusters J of the listed pairs (8 I + a, 4 J + b) within the inner cutoff
// into its own lane list (layout [I][k][lane], so that the 32 lanes read consecutive words). The count is exact;
// entries beyond the lane capacity are dropped and the host grows the lists and compacts again.
KERNEL_GROUP_SIZE(GROUP_SIZE)
void compactList(GLOBAL const float4* RESTRICT position,
                 GLOBAL const uint* RESTRICT outerCluster,
                 GLOBAL const uint* RESTRICT outerMask,
                 GLOBAL const uint* RESTRICT outerCount,
                 CONSTANT const Parameters* p,
                 GLOBAL uint* RESTRICT pairList,
                 GLOBAL uint* RESTRICT laneCount KERNEL_INDEX_ARGS)
{
  const uint I = GROUP_ID();
  const uint id = LOCAL_ID();
  const uint a = id >> 2;
  const uint b = id & 3u;
  const uint capacity = p->blocksPerCluster;
  const uint laneCapacity = p->pairsPerLane;
  GLOBAL const uint* RESTRICT rowCluster = outerCluster + (size_t)I * capacity;  // (as in buildList)
  GLOBAL const uint* RESTRICT rowMask = outerMask + (size_t)I * capacity;
  GLOBAL uint* RESTRICT lane = pairList + (size_t)I * laneCapacity * GROUP_SIZE + id;
  const float3 pi = position[I * CLUSTER_I + a].xyz;
  const uint laneBit = 1u << id;
  const float innerCutoffSquared = p->innerCutoffSquared;
  const uint orthorhombic = p->orthorhombic;
  const float ax = p->cell[0], ay = p->cell[4], az = p->cell[8];
  const float iax = p->inverseCell[0], iay = p->inverseCell[4], iaz = p->inverseCell[8];

  const uint total = outerCount[I];
  uint count = 0u;
  for (uint q = 0; q < total; ++q)
  {
    const uint mask = rowMask[q];
    if ((mask & laneBit) == 0u) continue;
    const uint J = rowCluster[q];
    float3 dr = pi - position[J * CLUSTER_J + b].xyz;
    if (orthorhombic)
    {
      dr.x -= ax * rint(dr.x * iax);
      dr.y -= ay * rint(dr.y * iay);
      dr.z -= az * rint(dr.z * iaz);
    }
    else
    {
      dr = minimumImage(dr, p->cell, p->inverseCell, 0u);
    }
    if (dot(dr, dr) < innerCutoffSquared)
    {
      if (count < laneCapacity) lane[count * GROUP_SIZE] = J;
      ++count;
    }
  }
  laneCount[I * GROUP_SIZE + id] = count;
}

// One work-group of 32 work-items per i-cluster; work-item (a, b) = (id / 4, id % 4) evaluates the pairs
// (8 I + a, 4 J + b) of its lane list. Every trip of the loop evaluates a listed pair (the lanes idle only beyond
// their own count, up to the longest lane of the group). Energies and the strain derivative sum
// g_ij (x) (x_i - x_j) are accumulated per work-item and reduced per work-group.
#ifdef COMPONENT_SAMPLE
KERNEL
#else
KERNEL_GROUP_SIZE(GROUP_SIZE)
#endif
void clusterPairs(GLOBAL const float4* RESTRICT position,      // x, y, z, q per slot (wrapped positions)
                  GLOBAL const uint* RESTRICT typeOf,          // pseudo-atom type per slot
                  GLOBAL const uint* RESTRICT pairList,        // lane lists [I][k][lane] of j-clusters
                  GLOBAL const uint* RESTRICT laneCount,       // entries per lane
                  GLOBAL const float4* RESTRICT lennardJones,  // per type pair: 4 epsilon, sigma^6, shift, 0
                  CONSTANT const Parameters* p,
#ifdef COMPONENT_SAMPLE
                  GLOBAL const uint* RESTRICT slots, GLOBAL const uint* RESTRICT atomOf,
                  GLOBAL const uint* RESTRICT species, GLOBAL const uint* RESTRICT molecule,
                  GLOBAL const float4* RESTRICT gradients,
                  GLOBAL const uint* RESTRICT exclusions,
                  VALUE_ARG(uint, start), GLOBAL float2* RESTRICT output, LOCAL_ARG(float2, bins)
#else
                  GLOBAL float4* RESTRICT force,               // gradient per slot
                  GLOBAL float* RESTRICT partials              // per i-cluster: eVDW, eCharge, 9 strain terms
#endif
                  KERNEL_INDEX_ARGS)
{
  const uint I = GROUP_ID();
  const uint id = LOCAL_ID();
  const uint b = id & 3u;
#ifdef COMPONENT_SAMPLE
  // Gather only the guest rows for this species. Each sorted slot still
  // uses its original four lanes in the current compacted pair list.
  GLOBAL const uint* desc = species + start + 5u * I;
  const uint first = desc[0], atoms = desc[1], component = desc[2], offset = desc[3];
  const uint row = (desc[4] + id) >> 2;
  const uint i = row < atoms ? slots[first + row] : 0u;
#else
  const uint a = id >> 2;
  const uint i = I * CLUSTER_I + a;
#endif
  const float4 pi = position[i];
  const uint rowOffset = PAIR_TYPE(i) * p->numberOfTypes;
  const uint laneCapacity = p->pairsPerLane;
#ifdef COMPONENT_SAMPLE
  GLOBAL const uint* RESTRICT lane = pairList + (size_t)(i / CLUSTER_I) * laneCapacity * GROUP_SIZE
                                           + (i % CLUSTER_I) * CLUSTER_J + b;
  const uint n = row < atoms ? min(laneCount[i * CLUSTER_J + b], laneCapacity) : 0u;
#else
  GLOBAL const uint* RESTRICT lane = pairList + (size_t)I * laneCapacity * GROUP_SIZE + id;

  LOCAL_DECL(uint counts[GROUP_SIZE]);
  const uint n = min(laneCount[I * GROUP_SIZE + id], laneCapacity);
  counts[id] = n;
  LOCAL_BARRIER();
  uint end = 0u;
  for (uint k = 0; k < GROUP_SIZE; ++k) end = max(end, counts[k]);

#endif
  const float cutOffVDWSquared = p->cutOffVDWSquared;
  const float cutOffChargeSquared = p->cutOffChargeSquared;
  const float alpha = p->alpha;
  const float alphaSquared = p->alphaSquared;
  const float alphaOverSqrtPi = p->alphaOverSqrtPi;
  const float coulombFactor = p->coulombFactor;
  const uint useCharge = p->useCharge;
  const uint orthorhombic = p->orthorhombic;
  const uint switchMode = p->switchMode;
  const float switchDistanceSquared = p->switchDistanceSquared;
  const float switchDistance = p->switchDistance;
  const float switchInverseWidth = p->switchInverseWidth;
  const float switchInverseCutOff3 = p->switchInverseCutOff3;
  const float switchA12 = p->switchA12;
  const float switchA6 = p->switchA6;
  const float ax = p->cell[0], ay = p->cell[4], az = p->cell[8];
  const float iax = p->inverseCell[0], iay = p->inverseCell[4], iaz = p->inverseCell[8];

#ifdef COMPONENT_SAMPLE
  // Small component energies can cancel across many charge pairs. Use the
  // same erfc as the dipole terms here, without changing the force kernel.
#define PAIR_ERFC(r, t, g) erfc(alpha * (r))
#else
#define PAIR_ERFC(r, t, g) t * (asA1 + t * (asA2 + t * (asA3 + t * (asA4 + t * asA5)))) * g
#endif
  // Abramowitz-Stegun 7.1.26: erfc(x) = t (a1 + t (a2 + t (a3 + t (a4 + t a5)))) exp(-x^2), t = 1 / (1 + p x)
  const float asP = 0.3275911f;
  const float asA1 = 0.254829592f;
  const float asA2 = -0.284496736f;
  const float asA3 = 1.421413741f;
  const float asA4 = -1.453152027f;
  const float asA5 = 1.061405429f;
  const float minimumRR = 1e-4f;

  float3 fi = FLOAT3(0.0f, 0.0f, 0.0f);
  float eVDW = 0.0f;
  float eCharge = 0.0f;
#ifdef MOBILE_FRAMEWORK
  float hostVDW = 0.0f, hostCharge = 0.0f;
#endif
  float sxx = 0.0f, syx = 0.0f, szx = 0.0f, sxy = 0.0f, syy = 0.0f, szy = 0.0f, sxz = 0.0f, syz = 0.0f, szz = 0.0f;

  // one listed pair: the Lennard-Jones and real-space Ewald terms with the i-side gradient and the strain
  // derivative accumulated; `inList` is 0 when this lane is past its own count (padded to the longest lane).
  // A padded lane reads slot b of j-cluster 0, which for i-cluster 0 can be the i-atom itself (rr = 0): the
  // masked result (0 times the value) is only zero when the value is finite, and the Lennard-Jones force at the
  // clamp distance overflows single precision for sigma above ~4 A (0 x inf = NaN). Such a lane is evaluated at
  // 1 A instead.
  // A listed pair inside the clamp distance (two atoms of different molecules on one point, or closer than
  // 0.01 A) has no such way out: its (sigma / r)^6 is held at lennardJonesBound, which keeps the gradient factor
  // finite, so that the factor times a zero component of the separation is zero and the energy says what
  // happened (it was -inf * 0, no number, in the force and the strain). The term is evaluated as it is and
  // replaced when it is above the bound (see lennardJonesAtBound), after the switching: a pair that close is
  // inside every switching distance.
#define PAIR_TERM(j, pj, lj, inList)                                                                          \
  {                                                                                                           \
    float3 dr = pi.xyz - (pj).xyz;                                                                            \
    if (orthorhombic)                                                                                         \
    {                                                                                                         \
      dr.x -= ax * rint(dr.x * iax);                                                                          \
      dr.y -= ay * rint(dr.y * iay);                                                                          \
      dr.z -= az * rint(dr.z * iaz);                                                                          \
    }                                                                                                         \
    else                                                                                                      \
    {                                                                                                         \
      dr = minimumImage(dr, p->cell, p->inverseCell, 0u);                                                     \
    }                                                                                                         \
    const float rr = dot(dr, dr);                                                                             \
    const float rrSafe = ((inList) != 0.0f) ? fmax(rr, minimumRR) : 1.0f;                                     \
    const float invRR = 1.0f / rrSafe;                                                                        \
    const float rc2 = PAIR_RC2(j);                                                                            \
    const float maskVDW = (rr < rc2)              ? (inList) : 0.0f;                                          \
    const float invRR3 = invRR * invRR * invRR;                                                               \
    const float rri3 = (lj).y * invRR3;                                                                       \
    const float rri6 = rri3 * rri3;                                                                           \
    float uVDW = (lj).x * (rri6 - rri3) - (lj).z;                                                             \
    float fVDW = 12.0f * (lj).x * rri3 * (0.5f - rri3) * invRR;                                               \
    const float rs = rc2 == cutOffVDWSquared ? switchDistance : p->frameworkSwitchDistance;                   \
    if (switchMode != 0u && rr > (rc2 == cutOffVDWSquared ? switchDistanceSquared : rs * rs))                 \
    {                                                                                                         \
      const float rSw = sqrt(rrSafe);                                                                         \
      const float invRSw = rSw * invRR;                                                                       \
      const float2 switched = switchedLJ(switchMode, rs, rc2, cutOffVDWSquared,                               \
                                          switchInverseWidth, switchInverseCutOff3, switchA12, switchA6,      \
                                          (lj).x, (lj).y, rri3, fVDW, rSw, invRSw, invRR);                    \
      uVDW = switched.x;                                                                                      \
      fVDW = switched.y;                                                                                      \
    }                                                                                                         \
    const float rri3Bound = lennardJonesBound((lj).x);                                                        \
    if (rri3 > rri3Bound)                                                                                     \
    {                                                                                                         \
      const float2 held = lennardJonesAtBound((lj).x, rri3Bound, invRR);                                      \
      uVDW = held.x - (lj).z;                                                                                 \
      fVDW = held.y;                                                                                          \
    }                                                                                                         \
    ADD_PAIR(eVDW, hostVDW, j, maskVDW * uVDW);                                                                \
    float factor = maskVDW * fVDW;                                                                            \
    if (useCharge)                                                                                            \
    {                                                                                                         \
      const float qq = pi.w * (pj).w;                                                                         \
      const float maskCharge = (rr < cutOffChargeSquared && qq != 0.0f) ? (inList) : 0.0f;                    \
      const float r = sqrt(rrSafe);                                                                           \
      const float invR = r * invRR;                                                                           \
      const float tt = 1.0f / (1.0f + asP * alpha * r);                                                       \
      const float gauss = exp(-(alphaSquared * rrSafe));                                                      \
      const float erfcValue = PAIR_ERFC(r, tt, gauss);                                                        \
      const float u = erfcValue * invR;                                                                       \
      const float dudrr = -((alphaOverSqrtPi * gauss + 0.5f * erfcValue * invR) * invRR);                     \
      const float prefactor = coulombFactor * (maskCharge * qq);                                              \
      ADD_PAIR(eCharge, hostCharge, j, prefactor * u);                                                         \
      factor += 2.0f * (prefactor * dudrr);                                                                   \
    }                                                                                                         \
    const float3 g = factor * dr;                                                                             \
    fi += g;                                                                                                  \
    sxx += g.x * dr.x;                                                                                        \
    syx += g.y * dr.x;                                                                                        \
    szx += g.z * dr.x;                                                                                        \
    sxy += g.x * dr.y;                                                                                        \
    syy += g.y * dr.y;                                                                                        \
    szy += g.z * dr.y;                                                                                        \
)CLC"
R"CLC(    sxz += g.x * dr.z;                                                                                        \
    syz += g.y * dr.z;                                                                                        \
    szz += g.z * dr.z;                                                                                        \
  }

#ifdef COMPONENT_SAMPLE
  // Sample work-groups shrink for wide component matrices. The neighbour
  // lists still use the fixed stride GROUP_SIZE of the force kernel.
  LOCAL_ARG_BIND(float2, bins);
  const uint columns = component + 4u, lanes = LOCAL_SIZE();
  for (uint c = 0; c < columns; ++c) bins[c * lanes + id] = FLOAT2(0.0f, 0.0f);
  if (row < atoms && b == 0u) bins[(columns-1u) * lanes + id] = FLOAT2(0.0f, gradients[i].w);
  // Restore the full-strength pairs removed from the force list by polymer
  // links. They use the same triangular, intra and double-counting rules.
  uint extra = 0u, end = 0u;
  if (p->unlistedPartners && row < atoms)
  {
    const uint partners = p->unlistedPartners;
    extra = partners + exclusions[first + row] + b;
    end = partners + exclusions[first + row + 1u];
  }
  for (uint k = 0; k < n || extra < end; ++k)
  {
    uint j;
    if (k < n) j = lane[k * GROUP_SIZE] * CLUSTER_J + b;
    else
    {
      j = slots[exclusions[extra]];
      extra += CLUSTER_J;
    }
    const uint atom = atomOf[j];
    if (atom == NO_ATOM) continue;
    const uint partner = species[atom];
    if (partner != NO_ATOM && partner > component) continue;
    const uint col = partner == NO_ATOM ? component + 1u :
                     molecule[first + row] == molecule[atom] ? component + 2u : partner;
    const float4 pj = position[j];
    const float4 lj = lennardJones[rowOffset + PAIR_TYPE(j)];
    eVDW = eCharge = 0.0f;
    PAIR_TERM(j, pj, lj, 1.0f)
    bins[col * lanes + id] += FLOAT2(eVDW, eCharge);
  }
  LOCAL_BARRIER();
  for (uint c = id; c < columns; c += lanes)
  {
    float2 total = FLOAT2(0.0f, 0.0f);
    for (uint k = 0; k < lanes; ++k) total += bins[c * lanes + k];
    output[offset + c] = total;
  }
#else
  // two listed pairs per iteration: the j-slot loads of the second are in flight while the first is evaluated
  const uint endPairs = end & ~1u;
  for (uint k = 0; k < endPairs; k += 2)
  {
    const bool active0 = k < n;
    const bool active1 = (k + 1u) < n;
    const uint J0 = active0 ? lane[k * GROUP_SIZE] : 0u;
    const uint J1 = active1 ? lane[(k + 1u) * GROUP_SIZE] : 0u;
    const uint j0 = J0 * CLUSTER_J + b;
    const uint j1 = J1 * CLUSTER_J + b;
    const float4 pj0 = position[j0];
    const float4 pj1 = position[j1];
    const float4 lj0 = lennardJones[rowOffset + PAIR_TYPE(j0)];
    const float4 lj1 = lennardJones[rowOffset + PAIR_TYPE(j1)];
    PAIR_TERM(j0, pj0, lj0, active0 ? 1.0f : 0.0f)
    PAIR_TERM(j1, pj1, lj1, active1 ? 1.0f : 0.0f)
  }
  if (endPairs < end)
  {
    const bool active = endPairs < n;
    const uint J = active ? lane[endPairs * GROUP_SIZE] : 0u;
    const uint j = J * CLUSTER_J + b;
    const float4 pj = position[j];
    const float4 lj = lennardJones[rowOffset + PAIR_TYPE(j)];
    PAIR_TERM(j, pj, lj, active ? 1.0f : 0.0f)
  }
#undef PAIR_TERM

  // the force on atom i: the four j-lane partial sums of its row
  LOCAL_DECL(float3 rowForce[GROUP_SIZE]);
  LOCAL_DECL(float acc[PARTIALS][GROUP_SIZE]);
  rowForce[id] = fi;
#ifdef MOBILE_FRAMEWORK
  const bool host = (typeOf[i] >> 31) != 0u;
  acc[0][id] = host ? 0.0f : eVDW;
  acc[1][id] = host ? 0.0f : eCharge;
  acc[11][id] = host ? eVDW : 0.0f;
  acc[12][id] = host ? eCharge : 0.0f;
  acc[13][id] = host ? hostVDW : 0.0f;
  acc[14][id] = host ? hostCharge : 0.0f;
#else
  acc[0][id] = eVDW;
  acc[1][id] = eCharge;
#endif
  acc[2][id] = sxx;
  acc[3][id] = syx;
  acc[4][id] = szx;
  acc[5][id] = sxy;
  acc[6][id] = syy;
  acc[7][id] = szy;
  acc[8][id] = sxz;
  acc[9][id] = syz;
  acc[10][id] = szz;
  LOCAL_BARRIER();
  if (b == 0)
  {
    const float3 f = rowForce[id] + rowForce[id + 1] + rowForce[id + 2] + rowForce[id + 3];
    force[i] = FLOAT4(f.x, f.y, f.z, 0.0f);
  }
  if (id < PARTIALS)
  {
    float sum = 0.0f;
    for (uint n = 0; n < GROUP_SIZE; ++n) sum += acc[id][n];
    partials[I * PARTIALS + id] = sum;
  }
#endif
}
)CLC";

// Each work group owns a contiguous slice of one component row. Keep both
// parts of each sum for the final host accumulation, including cancellation
// between atom and dipole groups. The layout also covers the six bonded terms.
const char* const deviceKernelSampleReductionSource = R"CLC(
DEVICE_FUNCTION void reduceColumns(GLOBAL const float* partials, GLOBAL float* output, uint input, uint columns,
                                    uint blocks, uint target, uint lane, uint lanes, bool writeLow)
{
  for (uint c = lane; c < columns; c += lanes)
  {
    float2 sum = FLOAT2(partials[input+c], 0.0f);
    for (uint b = 1; b < blocks; ++b)
      sum = dfAdd(sum, FLOAT2(partials[input + b*columns + c], 0.0f));
    output[target+c] = sum.x;
    if (writeLow) output[target+columns+c] = sum.y;
  }
}

KERNEL void reduceComponents(GLOBAL const float* RESTRICT partials, GLOBAL const uint* RESTRICT descriptors,
                             VALUE_ARG(uint, start), GLOBAL float* RESTRICT output KERNEL_INDEX_ARGS)
{
  GLOBAL const uint* row = descriptors + start + 4u * GROUP_ID();
  const uint input = row[0], blocks = row[1], columns = row[2], target = row[3];
  reduceColumns(partials, output, input, columns, blocks, target, LOCAL_ID(), LOCAL_SIZE(), blocks > 1u);
}

// Each descriptor holds the first group, row count, row width and output offset.
// The two bonded sections share a buffer, including a reserved term row when empty.
KERNEL void reduceForces(GLOBAL const float* pairs, GLOBAL const float* mesh, GLOBAL const float* bonded,
                         GLOBAL const float* dipoles, GLOBAL float* output, VALUE_ARG(uint4, p), VALUE_ARG(uint4, m),
                         VALUE_ARG(uint4, t), VALUE_ARG(uint4, a), VALUE_ARG(uint4, d),
                         VALUE_ARG(uint, atomOffset), VALUE_ARG(uint, chunk) KERNEL_INDEX_ARGS)
{
  const uint group = GROUP_ID();
  const uint4 desc = group < m.x ? p : group < t.x ? m : group < a.x ? t : group < d.x ? a : d;
  GLOBAL const float* data = group < m.x ? pairs : group < t.x ? mesh : group < d.x ? bonded : dipoles;
  const uint start = group >= a.x && group < d.x ? atomOffset : 0u;
  const uint block = group - desc.x;
  const uint first = block * chunk;
  reduceColumns(data, output, start + first*desc.z, desc.z, min(chunk, desc.y-first),
                desc.w + block*2u*desc.z, LOCAL_ID(), LOCAL_SIZE(), true);
}
)CLC";
