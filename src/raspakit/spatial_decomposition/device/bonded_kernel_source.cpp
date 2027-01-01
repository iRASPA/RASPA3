module;

module spatial_decomposition_device_kernels;

// Device source (kernel dialect of kernel_sources.ixx) of the per-molecule terms: the Ewald self and intramolecular exclusion
// corrections of the excluded pairs (Interactions::addChargeSelfEnergy / addIntraMolecularChargeExclusionGradient,
// IntraMolecularExclusions), the bonds, bends, torsions and improper torsions (the potentialEnergyGradientStrain
// functions of the intramolecular potentials, transcribed case by case), the scaled (1-4) intramolecular pairs
// (Potentials::intraMolecularVDW / intraMolecularCoulomb: the regular truncated or shifted Lennard-Jones and the
// Ewald-completed Coulomb pair potential times the pair scaling, at the minimum image with the image-shift part of
// the virial, as the host; the unscaled non-excluded pairs are in the pair lists), and the atomic-to-molecular
// virial correction of the non-bonded gradients.
//
// Three kernels. bondedTerms: one work-item per term instance (a term of a component in one of its molecules; the
// instances of a molecule are consecutive and ordered by kind, so that the work-items of a SIMD group mostly run
// the same code), which evaluates the term once and writes the gradient on each of its atoms to a per-instance
// slot of `termGradient`, with the energies reduced per work-group. bondedCenters: one work-item per molecule,
// the mass-weighted center of the molecule (in the relative positions) for the virial correction. bondedAtoms:
// one work-item per slot (atom), which evaluates the exclusion pairs with its excluded partners, the virial
// correction, and gathers the gradients of the terms its atom takes part in (listed per atom of the component).
// No atomics; the gradient is added to the force of the slot, which at this point holds the pair + mesh gradient
// (the kernels run after the pair kernel and the mesh interpolation). A slot finds its atom through the slot
// table of the pair lists and its molecule through the per-atom molecule table, so the molecule size is not
// limited. The positions are the float positions relative to the first atom of the molecule, indexed by the
// atom's index in the system (so the atoms of a molecule are consecutive), packed by the host in double so that
// the stiff bonded terms do not see the rounding of the absolute positions; the w component carries the charge.
const char* const deviceKernelBondedSource =
#include "lj_switch.inc"
R"CLC(
#define BONDED_GROUP 64
#define ATOM_PARTIALS 20
#define TERM_GROUP 64
#define TERM_PARTIALS 16
#define TERM_STRAIN 6  // first of the nine term partials of the image-shift strain of the scaled pairs
#define NO_ATOM 0xFFFFFFFFu
#define TWO_PI 6.283185307179586f
#define TWO_OVER_SQRT_PI 1.1283791670955126f
#define RADIANS_TO_DEGREES 57.29577951308232f

typedef struct
{
  uint kind;  // 0 bond, 1 bend, 2 torsion, 3 improper torsion, 4 intramolecular Lennard-Jones, 5 intramolecular Coulomb
  uint type;  // the BondType / BendType / TorsionType value
  uint atoms[4];
  float parameters[6];
} Term;

typedef struct
{
  float alpha;
  float twoAlphaOverSqrtPi;
  float selfPrefactor;  // C alpha / sqrt(pi)
  float coulombFactor;
  uint useCharge;
  uint numberOfSlots;
  uint numberOfInstances;  // term instances over all molecules
  uint atomPartialOffset;  // first float of the per-atom partials in the partial buffer (after the term partials)
  float cutOffVDWSquared;     // cutoff of the intramolecular Lennard-Jones pairs (cutOffMoleculeVDW)
  float cutOffChargeSquared;  // cutoff of the intramolecular Coulomb pairs (cutOffCoulomb)
  uint fourier;               // the Fourier sum is evaluated: the self and exclusion corrections and the long-range
                              // part removed from the 1-4 pairs apply; without it a 1-4 pair is its real-space term
  uint switchMode;            // Lennard-Jones switching of the 1-4 pairs (as the pair kernel): 0 none, 1 potential, 2 force
  float switchDistanceSquared;
  float switchDistance;
  float switchInverseWidth;
  float switchInverseCutOff3;
  float switchA12;
  float switchA6;
  float cell[9];         // ax ay az bx by bz cx cy cz (columns of the cell matrix): the minimum image of the scaled
  float inverseCell[9];  // pairs, as the host (box.applyPeriodicBoundaryConditions)
  uint orthorhombic;
  float chargeCutoffLow, cutoffBand;
  uint atoms;
#ifdef DIPOLE_PARAMETERS
  float cellLow[9];
#endif
} BondedParameters;

// Keep the topology's lattice shifts as the cell evolves.
DEVICE_FUNCTION float3 bondedImage(float3 s, CONSTANT const BondedParameters* p)
{
  return FLOAT3(p->cell[0] * s.x + p->cell[3] * s.y + p->cell[6] * s.z,
                p->cell[1] * s.x + p->cell[4] * s.y + p->cell[7] * s.z,
                p->cell[2] * s.x + p->cell[5] * s.y + p->cell[8] * s.z);
}

// The minimum image of a separation within a molecule; the separation itself (bit for bit) when it needs no shift,
// so that a molecule smaller than half the box sees exactly the stored geometry. (Named apart from the polymer
// overlay's polymerMinimumImage: that source is compiled appended to this one.)
DEVICE_FUNCTION float3 bondedMinimumImage(float3 dr, CONSTANT const BondedParameters* p)
{
  if (p->orthorhombic != 0u)
  {
    dr.x -= p->cell[0] * rint(dr.x * p->inverseCell[0]);
    dr.y -= p->cell[4] * rint(dr.y * p->inverseCell[4]);
    dr.z -= p->cell[8] * rint(dr.z * p->inverseCell[8]);
    return dr;
  }
  float sx = p->inverseCell[0] * dr.x + p->inverseCell[3] * dr.y + p->inverseCell[6] * dr.z;
  float sy = p->inverseCell[1] * dr.x + p->inverseCell[4] * dr.y + p->inverseCell[7] * dr.z;
  float sz = p->inverseCell[2] * dr.x + p->inverseCell[5] * dr.y + p->inverseCell[8] * dr.z;
  const float nx = rint(sx);
  const float ny = rint(sy);
  const float nz = rint(sz);
  if (nx == 0.0f && ny == 0.0f && nz == 0.0f) return dr;
  sx -= nx;
  sy -= ny;
  sz -= nz;
  return FLOAT3(p->cell[0] * sx + p->cell[3] * sy + p->cell[6] * sz,
                p->cell[1] * sx + p->cell[4] * sy + p->cell[7] * sz,
                p->cell[2] * sx + p->cell[5] * sy + p->cell[8] * sz);
}

// The number of shells of images around the rounded one that can hold a shorter image, for a separation of 'ratio'
// perpendicular widths: floor(ratio + 1/2), at least the nearest shell and at most a thousand, as
// SimulationBox::shortestImage counts them (one shell for a cell without width, whose ratio is no number).
DEVICE_FUNCTION int bondedImageShells(float ratio)
{
  if (!(ratio >= 1.5f) || !(ratio < 1.0e30f)) return 1;
  return ratio < 999.5f ? (int)(ratio + 0.5f) : 1000;
}

// The shortest image of a separation, from the image that rounding the fractional coordinates gives ('wrapped'), as
// SimulationBox::shortestImage: the rounded image is the shortest one up to half the smallest perpendicular width
// of the cell, and beyond that a skewed cell can hold a shorter one among the images around it. The pairs of a
// framework that are taken whatever their distance (the excluded charge pairs of its bonds and rigid groups, its
// scaled 1-4 pairs, the arms and the excluded pairs of its bond dipoles) are taken at this image by the host, and
// were taken at the rounded one here: a pair further apart than half the smallest width of a skewed cell (two
// atoms of one rigid group, or the ends of a long bond, in a small cell) had its correction, its forces and its
// strain derivative at another distance than on the host. The widths are those of the rows of the inverse
// cell, 1 / |row|, so that nothing is needed that the kernels do not hold; a cell with right angles needs none of
// this and is left out by the callers that know it.
DEVICE_FUNCTION float3 shortestImageOfCell(float3 wrapped, CONSTANT const float* cell, CONSTANT const float* inv)
{
  const float bx = inv[0] * inv[0] + inv[3] * inv[3] + inv[6] * inv[6];
  const float by = inv[1] * inv[1] + inv[4] * inv[4] + inv[7] * inv[7];
  const float bz = inv[2] * inv[2] + inv[5] * inv[5] + inv[8] * inv[8];
  float shortest = dot(wrapped, wrapped);
  // (within half the smallest width, 4 r^2 <= w^2: nearly every pair, and no square root)
  if (4.0f * shortest * fmax(bx, fmax(by, bz)) <= 1.0f) return wrapped;
  const float length = sqrt(shortest);
  const int nx = bondedImageShells(length * sqrt(bx));
  const int ny = bondedImageShells(length * sqrt(by));
  const int nz = bondedImageShells(length * sqrt(bz));
  float3 best = wrapped;
  for (int i = -nx; i <= nx; ++i)
    for (int j = -ny; j <= ny; ++j)
      for (int k = -nz; k <= nz; ++k)
      {
        const float fi = (float)i, fj = (float)j, fk = (float)k;
        const float3 image = wrapped + FLOAT3(cell[0] * fi + cell[3] * fj + cell[6] * fk,
                                              cell[1] * fi + cell[4] * fj + cell[7] * fk,
                                              cell[2] * fi + cell[5] * fj + cell[8] * fk);
        const float squared = dot(image, image);
        if (squared < shortest)
        {
          shortest = squared;
          best = image;
        }
      }
  return best;
}

DEVICE_FUNCTION float3 bondedShortestOfWrapped(float3 wrapped, CONSTANT const BondedParameters* p)
{
  return p->orthorhombic != 0u ? wrapped : shortestImageOfCell(wrapped, p->cell, p->inverseCell);
}

// The shortest image of a separation within a framework (see shortestImageOfCell).
DEVICE_FUNCTION float3 bondedShortestImage(float3 dr, CONSTANT const BondedParameters* p)
{
  return bondedShortestOfWrapped(bondedMinimumImage(dr, p), p);
}

typedef struct
{
  uint firstAtom;      // index in the system of the first atom of the molecule
  uint numberOfAtoms;
  uint atomOffset;     // offset of the component's atoms in the per-atom tables
  uint termOffset;     // offset of the component's terms in the term table
  uint instanceBase;   // first term instance of the molecule
  uint gradientBase;   // first gradient slot of the molecule
  uint framework, padding;
} MoleculeInfo;

// erf(x)/x - 2/sqrt(pi) without cancellation: the Taylor series for small x (x <= 0.5: the omitted terms are
// below 1e-8 relative), the difference otherwise (at most a factor 12 of cancellation at x = 0.5)
DEVICE_FUNCTION float erfOverXMinusLimit(float x)
{
  const float x2 = x * x;
  if (x2 <= 0.25f)
  {
    const float series = -1.0f / 3.0f +
                         x2 * (0.1f + x2 * (-1.0f / 42.0f +
                                            x2 * (1.0f / 216.0f + x2 * (-1.0f / 1320.0f + x2 * (1.0f / 9360.0f)))));
    return TWO_OVER_SQRT_PI * x2 * series;
  }
  return (erf(x) - TWO_OVER_SQRT_PI * x) / x;
}

// ((2/sqrt(pi)) exp(-x^2) - erf(x)/x) / x^2 = (d/dx (erf(x)/x)) / x: the exclusion force factor (phi'(r)/r) / alpha^3
// of phi(r) = erf(alpha r)/r. The closed form cancels catastrophically in single precision for small x and is 0/0 at
// r = 0 (a core and its shell on top of each other): the Taylor series for x <= 0.5 (omitted terms below 1e-7)
DEVICE_FUNCTION float erfExclusionForceFactor(float x)
{
  const float x2 = x * x;
  if (x2 <= 0.25f)
  {
    return TWO_OVER_SQRT_PI *
           (-2.0f / 3.0f +
            x2 * (0.4f + x2 * (-1.0f / 7.0f + x2 * (1.0f / 27.0f + x2 * (-1.0f / 132.0f + x2 * (1.0f / 780.0f))))));
  }
  return (TWO_OVER_SQRT_PI * exp(-x2) - erf(x) / x) / x2;
}

// BondPotential (distancePotentialEnergyGradientStrain): energy and DF with gradient_A = DF dr, dr = posA - posB
DEVICE_FUNCTION float bondTerm(uint type, PRIVATE const float* P, float3 posA, float3 posB, PRIVATE float3* gA,
                               PRIVATE float3* gB)
{
  const float3 dr = posA - posB;
  const float r = sqrt(dot(dr, dr));
  // two atoms on one point: the terms in 1/r^6 and 1/r^12 are held off zero as in the pair kernel (inf - inf is no
  // number, and one term spoils the sum of its whole work-group); the gradient has no direction there, see below.
  // The two Lennard-Jones forms hold their 1/r^6 at a bound as the pair kernel does (lennardJonesBound): at 0.01 A
  // their gradient factor is beyond a float for ordinary parameters, and the infinity times a zero component of a
  // separation that is not zero is no number.
  const float rr = type >= 5u && type <= 7u ? fmax(dot(dr, dr), 1.0e-4f) : dot(dr, dr);
  float U = 0.0f;
  float DF = 0.0f;
  float temp, temp2, r1;
  switch (type)
  {
    case 2:  // Harmonic
      U = 0.5f * P[0] * (r - P[1]) * (r - P[1]);
      DF = P[0] * (r - P[1]) / r;
      break;
    case 3:  // CoreShellSpring
      U = 0.5f * P[0] * rr;
      DF = P[0];
      break;
    case 4:  // Morse
      temp = exp(P[1] * (P[2] - r));
      U = P[0] * ((1.0f - temp) * (1.0f - temp) - 1.0f);
      DF = 2.0f * P[0] * P[1] * (1.0f - temp) * temp / r;
      break;
    case 5:  // LJ_12_6
      temp = fmin(1.0f / (rr * rr * rr), lennardJonesBound(P[0]));
      U = P[0] * temp * temp - P[1] * temp;
      DF = 6.0f * (P[1] * temp - 2.0f * P[0] * temp * temp) / rr;
      break;
    case 6:  // LennardJones
      temp = P[1] * P[1] / rr;  // (sigma/r)^2
      // (The bound of epsilon, not of 4 epsilon: the factor is 48 epsilon temp^2 / r^2 at most, below 48 * 2^109 * 1e4
      // = 3.1e38, still a float. A product 4 epsilon formed for it makes a compiler with relaxed arithmetic group
      // the 24 epsilon below differently, which moves the last bit of a bond at an ordinary length.)
      temp = fmin(temp * temp * temp, lennardJonesBound(P[0]));
      U = 4.0f * P[0] * (temp * (temp - 1.0f));
      DF = 24.0f * P[0] * (temp * (1.0f - 2.0f * temp)) / rr;
      break;
    case 7:  // Buckingham
      temp = P[2] / (rr * rr * rr);
      temp2 = P[0] * exp(-P[1] * r);
      U = -temp + temp2;
      DF = (6.0f / rr) * temp - P[1] * temp2 / r;
      break;
    case 8:  // RestrainedHarmonic
      r1 = r - P[1];
      temp = min(fabs(r1), P[2]);
      U = 0.5f * P[0] * temp * temp + P[0] * P[2] * max(fabs(r1) - P[2], 0.0f);
      DF = P[0] * copysign(temp, r1) / r;
      break;
    case 9:  // Quartic
      temp = r - P[1];
      temp2 = temp * temp;
      U = 0.5f * P[0] * temp2 + (1.0f / 3.0f) * P[2] * temp * temp2 + 0.25f * P[3] * temp2 * temp2;
      DF = temp * (P[0] + P[2] * temp + P[3] * temp2) / r;
      break;
    case 10:  // CFF_Quartic
      temp = r - P[1];
      temp2 = temp * temp;
      U = P[0] * temp2 + P[2] * temp * temp2 + P[3] * temp2 * temp2;
      DF = temp * (2.0f * P[0] + 3.0f * P[2] * temp + 4.0f * P[3] * temp2) / r;
      break;
    case 11:  // MM3
      temp = r - P[1];
      temp2 = temp * temp;
      U = P[0] * temp2 * (1.0f - 2.55f * temp + (7.0f / 12.0f) * 2.55f * 2.55f * temp2);
      DF = P[0] * (2.0f + 2.55f * (4.0f * 2.55f * (7.0f / 12.0f) * temp - 3.0f) * temp) * temp / r;
      break;
    default:  // None, Fixed
      break;
  }
  if (!(r > 0.0f)) DF = 0.0f;
  *gA = DF * dr;
  *gB = -DF * dr;
  return U;
}

// BendPotential::potentialEnergyGradientStrain
DEVICE_FUNCTION float bendTerm(uint type, PRIVATE const float* P, float3 posA, float3 posB, float3 posC,
                               PRIVATE float3* gA, PRIVATE float3* gB, PRIVATE float3* gC)
{
  float3 dr_ab = posA - posB;
  const float r_ab = length(dr_ab);
  float3 dr_cb = posC - posB;
  const float r_cb = length(dr_cb);
  // an arm of no length has no angle
  if (!(r_ab > 0.0f) || !(r_cb > 0.0f))
  {
    *gA = *gB = *gC = FLOAT3(0.0f, 0.0f, 0.0f);
    return 0.0f;
  }
  dr_ab /= r_ab;
  dr_cb /= r_cb;
  const float cos_theta = clamp(dot(dr_ab, dr_cb), -1.0f, 1.0f);
  // the angle from its sine and cosine, the sine from the cross product: in single precision cos(pi - d) rounds to
  // -1 for every d below 3.5e-4 rad, so that acos(cos) and the root of 1 - cos^2 left a linear bend (CO2, a
  // nitrile) without force in a cone about the straight line and with a jump at its edge
  const float sin_theta = length(cross(dr_ab, dr_cb));
  const float theta = atan2(sin_theta, dot(dr_ab, dr_cb));
  // bounded at a linear geometry, as the host (BendPotential::potentialEnergyGradientStrain)
  const float DTDX = -1.0f / fmax(1.0e-8f, sin_theta);
  float U = 0.0f;
  float DF = 0.0f;
  float temp, temp2;
  switch (type)
  {
    case 2:  // Harmonic
    case 3:  // CoreShell
      U = 0.5f * P[0] * (theta - P[1]) * (theta - P[1]);
      DF = P[0] * (theta - P[1]) * DTDX;
      break;
    case 4:  // Quartic
      temp = theta - P[1];
      temp2 = temp * temp;
      U = 0.5f * P[0] * temp2 + (1.0f / 3.0f) * P[2] * temp * temp2 + 0.25f * P[3] * temp2 * temp2;
      DF = (P[0] * temp + P[2] * temp2 + P[3] * temp * temp2) * DTDX;
      break;
    case 5:  // CFF_Quartic
      temp = theta - P[1];
      temp2 = temp * temp;
      U = P[0] * temp2 + P[2] * temp * temp2 + P[3] * temp2 * temp2;
      DF = (2.0f * P[0] * temp + 3.0f * P[2] * temp2 + 4.0f * P[3] * temp * temp2) * DTDX;
      break;
    case 6:  // HarmonicCosine
      temp = cos_theta - P[1];
      U = 0.5f * P[0] * temp * temp;
      DF = P[0] * temp;
      break;
    case 7:  // Cosine
      temp = P[1] * theta - P[2];
      U = P[0] * (1.0f + cos(temp));
      DF = -P[0] * P[1] * sin(temp) * DTDX;
      break;
    case 8:  // Tafipolsky
      U = 0.5f * P[0] * (1.0f + cos(theta)) * (1.0f + cos(2.0f * theta));
      DF = P[0] * cos_theta * (2.0f + 3.0f * cos_theta);
      break;
    case 9:   // MM3
    case 10:  // MM3_inplane
      temp = (theta - P[1]) * RADIANS_TO_DEGREES;
      temp2 = temp * temp;
      U = P[0] * temp2 * (1.0f - 0.014f * temp + 5.6e-5f * temp2 - 7.0e-7f * temp * temp2 + 2.2e-8f * temp2 * temp2);
      DF = P[0] * RADIANS_TO_DEGREES *
           (2.0f - (3.0f * 0.014f - (4.0f * 5.6e-5f - (5.0f * 7.0e-7f - 6.0f * 2.2e-8f * temp) * temp) * temp) * temp) *
           temp * DTDX;
      break;
    default:  // Rigid, Fixed
      break;
  }
  *gA = DF * (dr_cb - cos_theta * dr_ab) / r_ab;
  *gC = DF * (dr_ab - cos_theta * dr_cb) / r_cb;
  *gB = -(*gA + *gC);
  return U;
}

// TorsionPotential::potentialEnergyGradientStrain
DEVICE_FUNCTION float torsionTerm(uint type, PRIVATE const float* P, float3 posA, float3 posB, float3 posC,
                                  float3 posD, PRIVATE float3* gA, PRIVATE float3* gB, PRIVATE float3* gC,
                                  PRIVATE float3* gD)
{
  const float3 Dab = posA - posB;
  const float3 Dcb = posC - posB;
  const float rbc = length(Dcb);
  // Collinear arms or a central bond of no length: the angle is undefined. The energy is that of cos(phi) = 0 and
  // the gradients are zero, as on the host (TorsionPotential::potentialEnergyGradientStrain); the divisions by r, s
  // and the bond length gave NaN forces. (The limit is that of single precision.)
  const float collinearLimit = 1.0e-6f;
  const float3 Dcb_unit = rbc > collinearLimit ? Dcb / rbc : Dcb * 0.0f;
  const float3 Ddc = posD - posC;
  const float dot_ab = dot(Dab, Dcb_unit);
  const float dot_cd = dot(Ddc, Dcb_unit);
  float3 dr = Dab - dot_ab * Dcb_unit;
  const float r = length(dr);
  dr = r > collinearLimit ? dr / r : dr * 0.0f;
  float3 ds = Ddc - dot_cd * Dcb_unit;
  const float s = length(ds);
  ds = s > collinearLimit ? ds / s : ds * 0.0f;
  const bool degenerate = !(rbc > collinearLimit) || !(r > collinearLimit) || !(s > collinearLimit);
  const float cos_phi = degenerate ? 0.0f : clamp(dot(dr, ds), -1.0f, 1.0f);
  const float cos_phi2 = cos_phi * cos_phi;
  // IUPAC sign: positive when, looking from B to C, A turns clockwise onto D (sign of b1 . (b2 x b3), with
  // b1 = B - A, b2 = C - B, b3 = D - C); as AMBER, CHARMM and LAMMPS.
  // That is the sign of Dcb_unit . (dr x ds), and phi is taken from atan2 rather than from acos of cos_phi: in
  // single precision cos_phi rounds to +-1 within 3.5e-4 rad of a cis or trans geometry, where acos lost phi.
  // (without an angle it is that of cos(phi) = 0, 90 degrees, as 'Potentials::dihedralAngle' has it)
  float phi = degenerate ? 0.25f * TWO_PI : atan2(dot(Dcb_unit, cross(dr, ds)), dot(dr, ds));
  float U = 0.0f;
  // DF is dU/dcos(phi) for the forms written in cos(phi); the forms written in phi give dUdphi instead, and their
  // gradient is taken from dphi/dx, which is finite at every geometry (dividing dU/dphi by sin(phi) to make a
  // dU/dcos blew the forces up near phi = 0 and +-pi)
  float DF = 0.0f;
  float dUdphi = 0.0f;
  bool angular = false;
  float temp, shifted_cos_phi, shifted_cos_phi2, shifted_sin_phi;
  switch (type)
  {
    case 1:  // Harmonic
      phi -= P[1];
      phi -= rint(phi / TWO_PI) * TWO_PI;
      U = 0.5f * P[0] * phi * phi;
      dUdphi = P[0] * phi;
      angular = true;
      break;
    case 2:  // HarmonicCosine
      U = 0.5f * P[0] * (cos_phi - P[1]) * (cos_phi - P[1]);
      DF = P[0] * (cos_phi - P[1]);
      break;
    case 3:   // ThreeCosine
    case 12:  // MM3
      U = 0.5f * P[0] * (1.0f + cos_phi) + P[1] * (1.0f - cos_phi2) +
          0.5f * P[2] * (1.0f - 3.0f * cos_phi + 4.0f * cos_phi * cos_phi2);
      DF = 0.5f * P[0] - 2.0f * P[1] * cos_phi + 1.5f * P[2] * (4.0f * cos_phi2 - 1.0f);
      break;
    case 4:  // RyckaertBellemans
      U = P[0] - P[1] * cos_phi + P[2] * cos_phi2 - P[3] * cos_phi * cos_phi2 + P[4] * cos_phi2 * cos_phi2 -
          P[5] * cos_phi2 * cos_phi2 * cos_phi;
      DF = -P[1] + 2.0f * P[2] * cos_phi - 3.0f * P[3] * cos_phi2 + 4.0f * P[4] * cos_phi2 * cos_phi -
           5.0f * P[5] * cos_phi2 * cos_phi2;
      break;
    case 5:  // TraPPE
    {
      // Near trans, 1 + cos(phi) loses the torsional energy to roundoff.
      // For the two unit vectors this factor is half their squared sum.
      const float3 sum = dr + ds;
      const float onePlusCos = cos_phi < 0.0f ? 0.5f * dot(sum, sum) : 1.0f + cos_phi;
      U = P[0] + onePlusCos * (P[1] + P[3] - 2.0f * (cos_phi - 1.0f) * (P[2] - 2.0f * P[3] * cos_phi));
      DF = P[1] - 4.0f * P[2] * cos_phi + 3.0f * P[3] * (4.0f * cos_phi2 - 1.0f);
      break;
    }
    case 6:  // TraPPE_Extended
      U = P[0] - P[2] + P[4] + (P[1] - 3.0f * P[3]) * cos_phi + (2.0f * P[2] - 8.0f * P[4]) * cos_phi2 +
          4.0f * P[3] * cos_phi2 * cos_phi + 8.0f * P[4] * cos_phi2 * cos_phi2;
      DF = P[1] - 3.0f * P[3] + 4.0f * (P[2] - 4.0f * P[4]) * cos_phi + 12.0f * P[3] * cos_phi2 +
           32.0f * P[4] * cos_phi2 * cos_phi;
      break;
    case 7:  // ModifiedTraPPE
      phi -= P[4];
      phi -= rint(phi / TWO_PI) * TWO_PI;
      shifted_cos_phi = cos(phi);
      shifted_sin_phi = sin(phi);
      shifted_cos_phi2 = shifted_cos_phi * shifted_cos_phi;
)CLC"
R"CLC(      U = P[0] + P[1] + 2.0f * P[2] + P[3] + (P[1] - 3.0f * P[3]) * shifted_cos_phi - 2.0f * P[2] * shifted_cos_phi2 +
          4.0f * P[3] * shifted_cos_phi * shifted_cos_phi2;
      dUdphi = -((P[1] - 3.0f * P[3]) * shifted_sin_phi - 4.0f * P[2] * shifted_cos_phi * shifted_sin_phi +
                 12.0f * P[3] * shifted_cos_phi2 * shifted_sin_phi);
      angular = true;
      break;
    case 8:  // CVFF
      temp = P[1] * phi - P[2];
      U = P[0] * (1.0f + cos(temp));
      dUdphi = -P[0] * P[1] * sin(temp);
      angular = true;
      break;
    case 9:  // CFF
      U = P[0] * (1.0f - cos_phi) + 2.0f * P[1] * (1.0f - cos_phi2) +
          P[2] * (1.0f + 3.0f * cos_phi - 4.0f * cos_phi * cos_phi2);
      DF = -P[0] - 4.0f * P[1] * cos_phi + 3.0f * P[2] * (1.0f - 4.0f * cos_phi2);
      break;
    case 10:  // CFF2
      U = P[0] * (1.0f + cos_phi) + P[2] + cos_phi * (-3.0f * P[2] + 2.0f * cos_phi * (P[1] + 2.0f * P[2] * cos_phi));
      DF = P[0] - 3.0f * P[2] + 4.0f * cos_phi * (P[1] + 3.0f * P[2] * cos_phi);
      break;
    case 11:  // OPLS
      U = 0.5f * (P[0] + (1.0f + cos_phi) * (P[1] + P[3] - 2.0f * (cos_phi - 1.0f) * (P[2] - 2.0f * P[3] * cos_phi)));
      DF = 0.5f * P[1] - 2.0f * P[2] * cos_phi + 1.5f * P[3] * (4.0f * cos_phi2 - 1.0f);
      break;
    case 13:  // FourierSeries
      U = 0.5f * (P[0] + 2.0f * P[1] + P[2] + P[4] + 2.0f * P[5] + (P[0] - 3.0f * P[2] + 5.0f * P[4]) * cos_phi -
                  2.0f * (P[1] - 4.0f * P[3] + 9.0f * P[5]) * cos_phi2 +
                  4.0f * (P[2] - 5.0f * P[4]) * cos_phi2 * cos_phi - 8.0f * (P[3] - 6.0f * P[5]) * cos_phi2 * cos_phi2 +
                  16.0f * P[4] * cos_phi2 * cos_phi2 * cos_phi - 32.0f * P[5] * cos_phi2 * cos_phi2 * cos_phi2);
      DF = 0.5f * (P[0] - 3.0f * P[2] + 5.0f * P[4]) - 2.0f * (P[1] - 4.0f * P[3] + 9.0f * P[5]) * cos_phi +
           6.0f * (P[2] - 5.0f * P[4]) * cos_phi2 - 16.0f * (P[3] - 6.0f * P[5]) * cos_phi2 * cos_phi +
           40.0f * P[4] * cos_phi2 * cos_phi2 - 96.0f * P[5] * cos_phi2 * cos_phi2 * cos_phi;
      break;
    case 14:  // FourierSeries2
      U = 0.5f * (P[2] + 2.0f * P[3] + P[4] - 3.0f * P[2] * cos_phi + 5.0f * P[4] * cos_phi + P[0] * (1.0f + cos_phi) +
                  2.0f * (P[1] - P[1] * cos_phi2 +
                          cos_phi2 * (P[5] * (3.0f - 4.0f * cos_phi2) * (3.0f - 4.0f * cos_phi2) +
                                      4.0f * P[3] * (cos_phi2 - 1.0f) +
                                      2.0f * cos_phi * (P[2] + P[4] * (4.0f * cos_phi2 - 5.0f)))));
      DF = 0.5f * P[0] + P[2] * (6.0f * cos_phi2 - 1.5f) +
           P[4] * (2.5f - 30.0f * cos_phi2 + 40.0f * cos_phi2 * cos_phi2) +
           cos_phi * (-2.0f * P[1] + P[3] * (16.0f * cos_phi2 - 8.0f) +
                      P[5] * (18.0f - 96.0f * cos_phi2 + 96.0f * cos_phi2 * cos_phi2));
      break;
    case 16:  // Polynomial: U = sum_i p_i c^i, DF = sum_i i p_i c^(i-1)
      U = P[5];
      DF = 0.0f;
      for (int i = 4; i >= 0; --i)
      {
        DF = DF * cos_phi + U;
        U = U * cos_phi + P[i];
      }
      break;
    default:  // Fixed, CVFFBlocked
      break;
  }
  if (degenerate)
  {
    *gA = Dab * 0.0f;
    *gB = Dab * 0.0f;
    *gC = Dab * 0.0f;
    *gD = Dab * 0.0f;
    return U;
  }
  const float d = dot_ab / rbc;
  const float e = dot_cd / rbc;
  // d/dA and d/dD of cos(phi), or of phi itself for the forms in phi (A turns dr about Dcb_unit, D turns ds); the
  // derivatives with respect to B and C follow from both by translation and rotation invariance
  const float3 dtA = angular ? -cross(Dcb_unit, dr) / r : (ds - cos_phi * dr) / r;
  const float3 dtD = angular ? cross(Dcb_unit, ds) / s : (dr - cos_phi * ds) / s;
  const float3 dtB = dtA * (d - 1.0f) + e * dtD;
  const float3 dtC = -dtD * (e + 1.0f) - d * dtA;
  const float factor = angular ? dUdphi : DF;
  *gA = factor * dtA;
  *gB = factor * dtB;
  *gC = factor * dtC;
  *gD = factor * dtD;
  return U;
}

DEVICE_FUNCTION void reducePartials(LOCAL float* scratch, uint count, GLOBAL float* RESTRICT partials, uint lid,
                                    uint groupSize, uint group)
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
  if (lid < count) partials[group * count + lid] = scratch[lid * groupSize];
}

// Scaled (1-4) intramolecular pairs (Potentials::intraMolecularVDW / intraMolecularCoulomb, fully coupled atoms);
// the other non-excluded pairs of a molecule are in the pair lists and evaluated by the pair kernel.
// Kind 4: the regular Lennard-Jones pair potential times the pair scaling f, inside the pair cutoff, with
// P[0] = f 4 epsilon, P[1] = sigma^2, P[2] = f shift, P[3] = cutoff squared, P[4] = switch start.
// Kind 5: inside cutOffCoulomb the bare Coulomb f C qA qB / r
// minus the Ewald long-range part C qA qB erf(alpha r)/r that the Fourier sum counted for the pair, with P[0] = f
// and the charges qA, qB from the relative positions. P[1] marks a scaled framework pair
// whose exclusion is evaluated separately at all distances (frameworkScaledPairCoulomb).
DEVICE_FUNCTION float pairTerm(uint kind, PRIVATE const float* P, float4 posA, float4 posB,
                               CONSTANT const BondedParameters* p, PRIVATE float3* gA, PRIVATE float3* gB)
{
  const float3 dr = posA.xyz - posB.xyz;
  const float rr = dot(dr, dr);
  float U = 0.0f, DF = 0.0f;
  if (kind == 4)
  {
    // (a pair of no strength has no energy, also on one point, where its divisions were 0 * inf)
    if (rr < P[3] && P[0] != 0.0f)
    {
      // two sites on one point: held off zero as in the pair kernel, and without a force (0 * inf)
      const float rrSafe = fmax(rr, 1.0e-4f);
      const float invRR = 1.0f / rrSafe;
      const float r = sqrt(rrSafe);
      const float invR = 1.0f / r;
      // P[1] is sigma^2 here (the polymer overlay carries sigma^6)
      const float s = P[1] * invRR;
      const float rri3 = s * s * s;
      const float rri6 = rri3 * rri3;
      float u = P[0] * (rri6 - rri3) - P[2];
      float f = 12.0f * P[0] * rri3 * (0.5f - rri3) * invRR;
      // beyond the switching distance the pair follows the switch of the force field, as the host and the pair kernel
      if (p->switchMode != 0u && rr > P[4] * P[4])
      {
        const float2 switched = switchedLJ(p->switchMode, P[4], P[3], p->cutOffVDWSquared,
                                            p->switchInverseWidth, p->switchInverseCutOff3, p->switchA12, p->switchA6,
                                            P[0], P[1] * P[1] * P[1], rri3, f, r, invR, invRR);
        u = switched.x;
        f = switched.y;
      }
      // (held at the bound of the pair kernel: at 0.01 A the gradient factor is beyond a float for ordinary
      // parameters, and the infinity times a zero component of a separation that is not zero is no number)
      const float bound = lennardJonesBound(P[0]);
      if (rri3 > bound)
      {
        const float2 held = lennardJonesAtBound(P[0], bound, invRR);
        u = held.x - P[2];
        f = held.y;
      }
      U = u;
      DF = rr > 0.0f ? f : 0.0f;
    }
  }
  else if (P[1] != 0.0f && p->fourier != 0 && p->useCharge != 0)
  {
    const float scaled = p->coulombFactor * posA.w * posB.w * P[0];
    if (scaled != 0.0f)
    {
      // (the force factor at no less than the 1e-10 A of the energy, as below)
      U = scaled / fmax(sqrt(rr), 1.0e-10f);
      DF = rr > 0.0f ? -U / fmax(rr, 1.0e-20f) : 0.0f;
    }
  }
  else if (p->useCharge != 0 && rr < p->cutOffChargeSquared && posA.w * posB.w != 0.0f)
  {
    // (held off zero in the divisions, and no force without a direction, as Potentials::intraMolecularCoulomb. The
    // force factors are held at the same 1e-10 A as the energy, as there: taken at the separation as it is, 1 / r^3
    // was beyond a float below 1e-13 A, and the infinity times a zero component of the separation no number.)
    const float r = sqrt(rr);
    const float safeR = fmax(r, 1.0e-10f);
    const float x = p->alpha * r;
    const float gaussian = p->twoAlphaOverSqrtPi * exp(-x * x);
    const float prefactor = p->coulombFactor * posA.w * posB.w;
    if (p->fourier != 0)
    {
      // erf(alpha r)/r -> 2 alpha/sqrt(pi) and its force factor -> finite at r = 0 (a pair on one point); the bare
      // f/r of a pair of zero scaling is no term (not 0/0)
      const float potential = rr > 0.0f ? erf(x) / r : p->alpha * TWO_OVER_SQRT_PI;
      const float bare = P[0] != 0.0f ? P[0] / safeR : 0.0f;
      const float bareFactor = P[0] != 0.0f && rr > 0.0f ? P[0] / fmax(rr * r, 1.0e-30f) : 0.0f;
      // the exclusion force factor: the series for x <= 0.5, where the closed form cancels and is 0/0 at r = 0
      const float exclusionFactor = x * x <= 0.25f
                                        ? p->alpha * p->alpha * p->alpha * erfExclusionForceFactor(x)
                                        : (gaussian - potential) / rr;
      U = prefactor * (bare - potential);
      DF = -prefactor * (bareFactor + exclusionFactor);
    }
    else if (P[0] != 0.0f)
    {
      // no Fourier sum counted the pair: the scaled real-space term f C qA qB erfc(alpha r)/r, as the host (a pair
      // of zero scaling has none)
      const float erfcValue = erfc(x);
      U = prefactor * P[0] * erfcValue / safeR;
      // (below 1e-10 A the factor is that of the bare term: the Gaussian and the rest of erfc are below its rounding)
      DF = rr >= 1.0e-20f ? -prefactor * P[0] * (gaussian / r + erfcValue / rr) / r : rr > 0.0f ? -U * 1.0e20f : 0.0f;
    }
  }
  *gA = DF * dr;
  *gB = -DF * dr;
  return U;
}

// One work-item per term instance: evaluates the term once and writes the gradient on each of its atoms to the
// gradient slots of the instance (gradientBase of the molecule + the term's offset within the component's block,
// one float4 per participating atom). Partials per work-group: bond, bend, torsion, improper torsion,
// intramolecular Lennard-Jones and Coulomb energies (indexed by kind), then (from TERM_STRAIN) the image-shift
// strain of the scaled pairs (ax ay az bx by bz cx cy cz).
KERNEL_GROUP_SIZE(TERM_GROUP)
void bondedTerms(GLOBAL const float4* RESTRICT relative,            // per atom (system order): x, y, z relative to
                                                                      // the first atom of the molecule, charge
                 GLOBAL const uint* RESTRICT instanceMolecule,      // molecule of every term instance
                 GLOBAL const MoleculeInfo* RESTRICT moleculeInfo,
                 GLOBAL const Term* RESTRICT terms,                 // the terms of the components
                 GLOBAL const float4* RESTRICT frameworkImages,
                 GLOBAL const uint* RESTRICT gradientOffset,        // per term: offset of its gradient slots
                 CONSTANT const BondedParameters* p,
                 GLOBAL float4* RESTRICT termGradient,
                 GLOBAL float* RESTRICT partials KERNEL_INDEX_ARGS)
{
  LOCAL_DECL(float scratch[TERM_PARTIALS * TERM_GROUP]);
  const uint lid = LOCAL_ID();
  const uint g = GLOBAL_ID();
  float acc[TERM_PARTIALS];
  for (uint q = 0; q < TERM_PARTIALS; ++q) acc[q] = 0.0f;

  if (g < p->numberOfInstances)
  {
    const uint m = instanceMolecule[g];
    const MoleculeInfo info = moleculeInfo[m];
    const uint t = info.termOffset + (g - info.instanceBase);
    const Term term = terms[t];
    GLOBAL const float4* RESTRICT pos = relative + info.firstAtom;
    GLOBAL float4* RESTRICT out = termGradient + info.gradientBase + gradientOffset[t];
    const float4 pA = pos[term.atoms[0]];
    const float4 pB = pos[term.atoms[1]];
    const uint image = gradientOffset[t];
    float3 posA = pA.xyz, posB = pB.xyz;
    if (info.framework && term.kind < 4)
    {
      posA += bondedImage(frameworkImages[image].xyz, p);
      posB += bondedImage(frameworkImages[image + 1].xyz, p);
    }
    float3 posC = posA, posD = posA;
    float3 gA = FLOAT3(0.0f, 0.0f, 0.0f), gB = gA, gC = gA, gD = gA;
    float U;
    if (term.kind == 0)
    {
      U = bondTerm(term.type, term.parameters, posA, posB, &gA, &gB);
    }
    else if (term.kind == 1)
    {
      posC = pos[term.atoms[2]].xyz;
      if (info.framework) posC += bondedImage(frameworkImages[image + 2].xyz, p);
      U = bendTerm(term.type, term.parameters, posA, posB, posC, &gA, &gB, &gC);
      out[2] = FLOAT4(gC, 0.0f);
    }
    else if (term.kind <= 3)
    {
      posC = pos[term.atoms[2]].xyz;
      if (info.framework) posC += bondedImage(frameworkImages[image + 2].xyz, p);
      posD = pos[term.atoms[3]].xyz;
      if (info.framework) posD += bondedImage(frameworkImages[image + 3].xyz, p);
      U = torsionTerm(term.type, term.parameters, posA, posB, posC, posD, &gA, &gB, &gC, &gD);
      out[2] = FLOAT4(gC, 0.0f);
      out[3] = FLOAT4(gD, 0.0f);
    }
    else
    {
      // The scaled pair at the minimum image of its separation, as the host (addScaledPairGradient): a pair of a
      // molecule reaching past half the box (a long chain, a macrocycle, the fragments of a broken bond) interacts
      // through another image of B. That image-shift part of the virial, (dr - (r_A - r_B)) (x) g_A, is not
      // cancelled by the centre-of-mass correction and goes to the strain partials.
      // (A scaled pair of a framework at its shortest image, as the host: Interactions::forEachFrameworkPair. The
      // rounded image is another one for a pair further apart than half the smallest width of a skewed cell.)
      const float3 stored = posA - posB;
      const float3 dr = info.framework ? bondedShortestImage(stored, p) : bondedMinimumImage(stored, p);
      const float3 arm = info.framework ? dr : dr - stored;
      const bool shifted = arm.x != 0.0f || arm.y != 0.0f || arm.z != 0.0f;
      const float4 pBImage = shifted ? FLOAT4(posA - dr, pB.w) : pB;
      U = pairTerm(term.kind, term.parameters, pA, pBImage, p, &gA, &gB);
      if (shifted)
      {
        acc[TERM_STRAIN + 0] = arm.x * gA.x;
        acc[TERM_STRAIN + 1] = arm.x * gA.y;
        acc[TERM_STRAIN + 2] = arm.x * gA.z;
        acc[TERM_STRAIN + 3] = arm.y * gA.x;
        acc[TERM_STRAIN + 4] = arm.y * gA.y;
        acc[TERM_STRAIN + 5] = arm.y * gA.z;
        acc[TERM_STRAIN + 6] = arm.z * gA.x;
        acc[TERM_STRAIN + 7] = arm.z * gA.y;
        acc[TERM_STRAIN + 8] = arm.z * gA.z;
      }
    }
    // Framework atoms follow the strain independently, including bonded interactions.
    if (info.framework && term.kind < 4)
    {
      const float3 b = posB - posA, c = posC - posA, d = posD - posA;
      const float3 sx = b.x * gB + c.x * gC + d.x * gD;
      const float3 sy = b.y * gB + c.y * gC + d.y * gD;
      const float3 sz = b.z * gB + c.z * gC + d.z * gD;
      acc[TERM_STRAIN] = sx.x; acc[TERM_STRAIN + 1] = sx.y; acc[TERM_STRAIN + 2] = sx.z;
      acc[TERM_STRAIN + 3] = sy.x; acc[TERM_STRAIN + 4] = sy.y; acc[TERM_STRAIN + 5] = sy.z;
      acc[TERM_STRAIN + 6] = sz.x; acc[TERM_STRAIN + 7] = sz.y; acc[TERM_STRAIN + 8] = sz.z;
    }
    // Sampling reuses the energy in the otherwise unused gradient padding.
    out[0] = FLOAT4(gA, U);
    out[1] = FLOAT4(gB, 0.0f);
    acc[min(term.kind, (uint)(TERM_STRAIN - 1))] = U;
  }
)CLC"
R"CLC(
  for (uint q = 0; q < TERM_PARTIALS; ++q) scratch[q * TERM_GROUP + lid] = acc[q];
  reducePartials(scratch, TERM_PARTIALS, partials, lid, TERM_GROUP, GROUP_ID());
}

// Only the first gradient slot of a term carries its energy. The first
// six channels match bondedTerms, including both scaled pair terms.
KERNEL_GROUP_SIZE(TERM_GROUP)
void sampleBonded(GLOBAL const uint* RESTRICT instanceMolecule, GLOBAL const MoleculeInfo* RESTRICT moleculeInfo,
                  GLOBAL const Term* RESTRICT terms, GLOBAL const uint* RESTRICT gradientOffset,
                  GLOBAL const float4* RESTRICT gradients, GLOBAL const uint* RESTRICT descriptors,
                  VALUE_ARG(uint, start), GLOBAL float* RESTRICT partials KERNEL_INDEX_ARGS)
{
  LOCAL_DECL(float scratch[TERM_STRAIN * TERM_GROUP]);
  const uint lid = LOCAL_ID();
  for (uint q = 0; q < TERM_STRAIN; ++q) scratch[q * TERM_GROUP + lid] = 0.0f;
  GLOBAL const uint* row = descriptors + start + 3u * GROUP_ID();
  if (lid < row[1])
  {
    const uint g = row[0] + lid;
    const MoleculeInfo info = moleculeInfo[instanceMolecule[g]];
    const uint t = info.termOffset + (g - info.instanceBase);
    scratch[terms[t].kind * TERM_GROUP + lid] = gradients[info.gradientBase + gradientOffset[t]].w;
  }
  reducePartials(scratch, TERM_STRAIN, partials + row[2], lid, TERM_GROUP, 0u);
}

// One work-item per molecule: the mass-weighted center of the molecule in the relative positions (x, y, z) and
// the total mass (w), for the virial correction of bondedAtoms (a per-atom loop over the molecule there would
// make the kernel quadratic in the molecule size).
KERNEL_GROUP_SIZE(BONDED_GROUP)
void bondedCenters(GLOBAL const float4* RESTRICT relative,          // per atom (system order), see bondedTerms
                   GLOBAL const MoleculeInfo* RESTRICT moleculeInfo,
                   GLOBAL const float* RESTRICT massOfAtom,         // per atom (system order)
                   GLOBAL float4* RESTRICT moleculeCenter,
                   VALUE_ARG(uint, numberOfMolecules) KERNEL_INDEX_ARGS)
{
  const uint m = GLOBAL_ID();
  if (m >= numberOfMolecules) return;
  const MoleculeInfo info = moleculeInfo[m];
  if (info.framework)
  {
    moleculeCenter[m] = FLOAT4(0.0f, 0.0f, 0.0f, 0.0f);
    return;
  }
  GLOBAL const float4* RESTRICT pos = relative + info.firstAtom;
  GLOBAL const float* RESTRICT mass = massOfAtom + info.firstAtom;
  float3 com = FLOAT3(0.0f, 0.0f, 0.0f);
  float3 centroid = FLOAT3(0.0f, 0.0f, 0.0f);
  float totalMass = 0.0f;
  for (uint b = 0; b < info.numberOfAtoms; ++b)
  {
    const float mb = mass[b];
    com += mb * pos[b].xyz;
    centroid += pos[b].xyz;
    totalMass += mb;
  }
  // a massless (probe) molecule: its geometric center, as the host
  com = (totalMass > 0.0f) ? com / totalMass : centroid / (float)info.numberOfAtoms;
  moleculeCenter[m] = FLOAT4(com.x, com.y, com.z, totalMass);
}

// One work-item per slot (atom): the Ewald exclusion corrections with its excluded partners (the 1-2, 1-3 and
// rigid-fragment pairs of the component), the virial correction of the non-bonded gradient, and the gradients of
// the term instances it takes part in, gathered from the slots the term kernel wrote. Partials per work-group:
// (unused), reduced exclusion term (see below), the exclusion strain derivative and the virial correction
// (ax ay az bx by bz cx cy cz each).
KERNEL_GROUP_SIZE(BONDED_GROUP)
void bondedAtoms(GLOBAL const float4* RESTRICT relative,          // per atom (system order), see bondedTerms
                 GLOBAL const uint* RESTRICT slotAtom,            // system atom of the slot, or NO_ATOM (dummy slot)
                 GLOBAL const uint* RESTRICT moleculeOfAtom,      // per atom (system order): its molecule
                 GLOBAL const MoleculeInfo* RESTRICT moleculeInfo,
                 GLOBAL const float4* RESTRICT moleculeCenter,    // per molecule, see bondedCenters
                 GLOBAL const uint* RESTRICT atomGradientStart,   // CSR offsets of the gradient slots per component atom
                 GLOBAL const uint* RESTRICT atomGradients,       // gradient slot (within the molecule's block)
                 GLOBAL const uint* RESTRICT exclusionStart,      // CSR offsets of the excluded partners per component atom
                 GLOBAL const uint* RESTRICT exclusionPartners,   // excluded partner (index in the molecule)
                 GLOBAL const float4* RESTRICT termGradient,
                 CONSTANT const BondedParameters* p,
                 GLOBAL float4* RESTRICT force,
                 GLOBAL float* RESTRICT partials KERNEL_INDEX_ARGS)
{
  LOCAL_DECL(float scratch[ATOM_PARTIALS * BONDED_GROUP]);
  const uint lid = LOCAL_ID();
  const uint slot = GLOBAL_ID();
  float acc[ATOM_PARTIALS];
  for (uint q = 0; q < ATOM_PARTIALS; ++q) acc[q] = 0.0f;

  const uint atom = (slot < p->numberOfSlots) ? slotAtom[slot] : NO_ATOM;
  if (atom != NO_ATOM)
  {
    const uint m = moleculeOfAtom[atom];
    const MoleculeInfo info = moleculeInfo[m];
    const uint first = info.firstAtom;
    const uint a = atom - first;
    GLOBAL const float4* RESTRICT pos = relative + first;
    const float4 pa = pos[a];
    const float3 ra = pa.xyz;
    const float qa = pa.w;
    const bool charged = p->useCharge != 0 && p->fourier != 0;  // corrections of the Fourier sum only
    const float3 com = moleculeCenter[m].xyz;

    // Exclusion pairs with the excluded partners of the atom: -C qa qb erf(alpha r)/r. The sum is evaluated
    // without the cancellation against the self energy as
    //   -C sum_{a<b in E} qa qb [erf(alpha r)/r - 2 alpha/sqrt(pi)] - C (2 alpha/sqrt(pi)) sum_{a<b in E} qa qb
    // (exact identity); partial 1 holds the first sum, the host adds the second (a constant of the charges, in
    // double) and separates the self energy.
    float3 exclusionGradient = FLOAT3(0.0f, 0.0f, 0.0f);
    if (charged)
    {
      const uint beginE = exclusionStart[info.atomOffset + a];
      const uint endE = exclusionStart[info.atomOffset + a + 1];
      for (uint e = beginE; e < endE; ++e)
      {
        const uint b = exclusionPartners[e];
        const float4 pb = pos[b];
        // (An excluded pair of a framework at its shortest image, as the host: the pairs of a rigid group reach
        // past half the smallest width of a skewed cell, where the rounded image is another one.)
        const float3 dr = info.framework ? bondedShortestImage(ra - pb.xyz, p) : ra - pb.xyz;
        const float rr = dot(dr, dr);
        const float r = sqrt(rr);
        const float x = p->alpha * r;
        const float firstDerivativeFactor = p->alpha * p->alpha * p->alpha * erfExclusionForceFactor(x);
        const float prefactor = p->coulombFactor * qa * pb.w;
        const float gradientFactor = prefactor * firstDerivativeFactor;
        exclusionGradient -= gradientFactor * dr;
        if (b > a)
        {
          acc[1] -= prefactor * p->alpha * erfOverXMinusLimit(x);
          const float3 f = -gradientFactor * dr;
          acc[2] += f.x * dr.x;
          acc[3] += f.x * dr.y;
          acc[4] += f.x * dr.z;
          acc[5] += f.y * dr.x;
          acc[6] += f.y * dr.y;
          acc[7] += f.y * dr.z;
          acc[8] += f.z * dr.x;
          acc[9] += f.z * dr.y;
          acc[10] += f.z * dr.z;
        }
      }
    }

    // virial correction of the non-bonded gradient (pairs + mesh from the force buffer, plus the exclusions)
    float4 f = force[slot];
    const float3 nonbonded = f.xyz + exclusionGradient;
    const float3 arm = info.framework ? FLOAT3(0.0f) : ra - com;
    acc[11] = arm.x * nonbonded.x;
    acc[12] = arm.x * nonbonded.y;
    acc[13] = arm.x * nonbonded.z;
    acc[14] = arm.y * nonbonded.x;
    acc[15] = arm.y * nonbonded.y;
    acc[16] = arm.y * nonbonded.z;
    acc[17] = arm.z * nonbonded.x;
    acc[18] = arm.z * nonbonded.y;
    acc[19] = arm.z * nonbonded.z;

    // the gradients of the terms of this atom
    float3 bonded = FLOAT3(0.0f, 0.0f, 0.0f);
    GLOBAL const float4* RESTRICT gradients = termGradient + info.gradientBase;
    const uint begin = atomGradientStart[info.atomOffset + a];
    const uint end = atomGradientStart[info.atomOffset + a + 1];
    for (uint t = begin; t < end; ++t) bonded += gradients[atomGradients[t]].xyz;

    f.x = nonbonded.x + bonded.x;
    f.y = nonbonded.y + bonded.y;
    f.z = nonbonded.z + bonded.z;
    f.w = acc[1];  // reduced charge exclusion for component sampling
    force[slot] = f;
  }

  for (uint q = 0; q < ATOM_PARTIALS; ++q) scratch[q * BONDED_GROUP + lid] = acc[q];
  reducePartials(scratch, ATOM_PARTIALS, partials + p->atomPartialOffset, lid, BONDED_GROUP, GROUP_ID());
}
)CLC"
R"CLC(
// The force topology treats the framework atomically. Convert its rigid groups to
// center-of-mass virials using the final gradients, including the moment torques.
// One work-item per group, with the result appended to the bonded atom reduction.
KERNEL_GROUP_SIZE(BONDED_GROUP)
void rotorVirial(GLOBAL const float4* RESTRICT relative, GLOBAL const uint* RESTRICT slots,
                 GLOBAL const float4* RESTRICT force, GLOBAL const float* RESTRICT mass,
                 GLOBAL const uint* RESTRICT groups, VALUE_ARG(uint, count),
                 GLOBAL float* RESTRICT partials, VALUE_ARG(uint, offset) KERNEL_INDEX_ARGS)
{
  LOCAL_DECL(float scratch[ATOM_PARTIALS * BONDED_GROUP]);
  const uint i = GLOBAL_ID(), lid = LOCAL_ID();
  float3 x = FLOAT3(0.0f), y = x, z = x;
  if (i < count)
  {
    const uint first = groups[2*i], end = first + groups[2*i+1];
    const float3 origin = relative[first].xyz;
    float3 center = FLOAT3(0.0f);
    float total = 0.0f;
    for (uint a = first; a < end; ++a)
    {
      center += mass[a] * (relative[a].xyz - origin);
      total += mass[a];
    }
    center = center / total;
    for (uint a = first; a < end; ++a)
    {
      const float3 arm = (relative[a].xyz - origin) - center;
      const float3 g = force[slots[a]].xyz;
      x += arm.x * g;
      y += arm.y * g;
      z += arm.z * g;
    }
  }
  for (uint q = 0; q < 11; ++q) scratch[q*BONDED_GROUP + lid] = 0.0f;
  scratch[11*BONDED_GROUP + lid] = x.x;
  scratch[12*BONDED_GROUP + lid] = x.y;
  scratch[13*BONDED_GROUP + lid] = x.z;
  scratch[14*BONDED_GROUP + lid] = y.x;
  scratch[15*BONDED_GROUP + lid] = y.y;
  scratch[16*BONDED_GROUP + lid] = y.z;
  scratch[17*BONDED_GROUP + lid] = z.x;
  scratch[18*BONDED_GROUP + lid] = z.y;
  scratch[19*BONDED_GROUP + lid] = z.z;
  reducePartials(scratch, ATOM_PARTIALS, partials + offset, lid, BONDED_GROUP, GROUP_ID());
}
)CLC";
