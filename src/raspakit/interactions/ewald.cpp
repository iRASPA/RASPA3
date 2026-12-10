module;
#include "../raspa27_profile.hpp"

module interactions_ewald;

import std;

import ewald_structure_factor;

import int3;
import double3;
import double3x3;
import atom;
import simulationbox;
import energy_status;
import potential_coulomb_real_space;
import energy_status_inter;
import units;
import energy_dudlambda;
import running_energy;
import framework;
import component;
import intra_molecular_exclusions;
import coulomb_potential;
import bond_potential;
import bend_potential;
import forcefield;
import interactions_ewald_kvector;
import simd_lanes;

namespace
{
/**
 * \brief The prefactors factor * exp(-k^2 / 4 alpha^2) / k^2 (with the Coulomb conversion, 2 pi / V and the factor
 * of two for kx > 0) of the wave vectors within the reciprocal cut-off, in the order the Fourier loops visit them.
 *
 * They depend on the box, alpha and the wave-vector limits only; a per-move energy difference of a few atoms would
 * otherwise spend most of its time in one exponential per wave vector. A few entries are kept per thread (the
 * boxes of a Gibbs ensemble alternate); a changed box (volume move) recomputes its entry.
 */
struct ReciprocalPrefactors
{
  /// The kz of a (kx, ky) row inside the cut-offs: the interval [kzFirst, kzLast] (empty when kzFirst > kzLast).
  /// Both cut-off conditions are convex in kz, so the admissible kz of a row form one interval; the row (0, 0)
  /// contains kz = 0, which the loops skip.
  struct Row
  {
    std::make_signed_t<std::size_t> kzFirst{1};
    std::make_signed_t<std::size_t> kzLast{0};
  };

  bool used{false};
  double3x3 inverseCell{};
  double volume{0.0};
  double alpha{0.0};
  int3 numberOfWaveVectors{};
  double reciprocalCutOffSquared{0.0};
  std::size_t reciprocalIntegerCutOffSquared{0};
  std::vector<double> factors;
  double sumOfFactors{0.0};  ///< The Fourier sum of a single unit charge (the net-charge correction).
  std::vector<Row> rows;     ///< Per (kx, ky) in loop order: kx = 0..kxMax outer, ky = -kyMax..kyMax inner.

  [[nodiscard]] bool matches(const ForceField& forceField, const SimulationBox& simulationBox) const
  {
    return used && simulationBox.inverseCell == inverseCell && simulationBox.volume == volume &&
           forceField.EwaldAlpha == alpha && forceField.numberOfWaveVectors == numberOfWaveVectors &&
           forceField.reciprocalCutOffSquared == reciprocalCutOffSquared &&
           forceField.reciprocalIntegerCutOffSquared == reciprocalIntegerCutOffSquared;
  }

  void compute(const ForceField& forceField, const SimulationBox& simulationBox)
  {
    used = true;
    inverseCell = simulationBox.inverseCell;
    volume = simulationBox.volume;
    alpha = forceField.EwaldAlpha;
    numberOfWaveVectors = forceField.numberOfWaveVectors;
    reciprocalCutOffSquared = forceField.reciprocalCutOffSquared;
    reciprocalIntegerCutOffSquared = forceField.reciprocalIntegerCutOffSquared;
    factors.clear();
    sumOfFactors = 0.0;
    rows.clear();

    const double alphaSquared = alpha * alpha;
    const double3 ax = double3(inverseCell.ax, inverseCell.bx, inverseCell.cx);
    const double3 ay = double3(inverseCell.ay, inverseCell.by, inverseCell.cy);
    const double3 az = double3(inverseCell.az, inverseCell.bz, inverseCell.cz);
    const double prefactor = Units::CoulombicConversionFactor * (2.0 * std::numbers::pi / volume);
    using Index = std::make_signed_t<std::size_t>;
    const Index kxMax = numberOfWaveVectors.x, kyMax = numberOfWaveVectors.y, kzMax = numberOfWaveVectors.z;
    for (Index kx = 0; kx <= kxMax; ++kx)
    {
      const double3 kvecX = 2.0 * std::numbers::pi * static_cast<double>(kx) * ax;
      const double factor = (kx == 0) ? (1.0 * prefactor) : (2.0 * prefactor);
      for (Index ky = -kyMax; ky <= kyMax; ++ky)
      {
        const double3 kvecY = 2.0 * std::numbers::pi * static_cast<double>(ky) * ay;
        Row row{};
        for (Index kz = -kzMax; kz <= kzMax; ++kz)
        {
          const double3 kvecZ = 2.0 * std::numbers::pi * static_cast<double>(kz) * az;
          const double rksq = (kvecX + kvecY + kvecZ).length_squared();
          const std::size_t ksq = static_cast<std::size_t>(kx * kx + ky * ky + kz * kz);
          if ((ksq != 0uz) && (ksq <= reciprocalIntegerCutOffSquared) && (rksq < reciprocalCutOffSquared))
          {
            const double value = factor * std::exp((-0.25 / alphaSquared) * rksq) / rksq;
            factors.push_back(value);
            sumOfFactors += value;
            if (row.kzFirst > row.kzLast) row.kzFirst = kz;
            row.kzLast = kz;
          }
        }
        rows.push_back(row);
      }
    }
  }
};

const ReciprocalPrefactors& reciprocalPrefactors(const ForceField& forceField, const SimulationBox& simulationBox)
{
  thread_local std::array<ReciprocalPrefactors, 4> cache{};
  thread_local std::size_t next = 0;
  for (const ReciprocalPrefactors& entry : cache)
  {
    if (entry.matches(forceField, simulationBox)) return entry;
  }
  ReciprocalPrefactors& entry = cache[next];
  next = (next + 1) % cache.size();
  entry.compute(forceField, simulationBox);
  return entry;
}

/// Two SIMD registers of doubles per operation (4 lanes on NEON / SSE, 8 on AVX2).
constexpr std::size_t fourierLanes = 2 * SIMD::simdBytes / sizeof(double);
using FourierVec = SIMD::Lanes<double, fourierLanes>;

/**
 * \brief The structure factor S(k) = sum_i q_i exp(i k.r_i) over every atom, for the full Fourier sum of a
 * configuration without group-tagged (dU/dlambda) atoms.
 *
 * The scaled charges are folded into the eik_x * eik_y row of a (kx, ky) pair once, and the row and the eik_z
 * table are kept as separate real and imaginary arrays (padded to whole lane blocks), so the sum over the atoms
 * for one |kz| is four independent lane reductions A = sum xr zr, B = sum xi zi, C = sum xr zi, D = sum xi zr,
 * from which both signs of kz follow: S(+kz) = (A - B) + i (C + D), S(-kz) = (A + B) + i (D - C). One pass over
 * the atoms per |kz| and (kx, ky) row therefore serves two wave vectors.
 */
struct FourierStructureFactorSums
{
  std::size_t numberOfAtoms{0};
  std::size_t padded{0};
  std::vector<double> scaledCharge{};
  std::vector<double> rowReal{}, rowImag{};  ///< q_i eik_x eik_y of the current (kx, ky) row.
  std::vector<double> zReal{}, zImag{};      ///< eik_z by |kz| (stride 'padded').
  std::vector<std::array<double, 4>> partialSums{};
  std::vector<std::uint8_t> computed{};

  void prepare(std::span<const Atom> atoms, const std::vector<std::complex<double>>& eik_z, std::size_t kzMax)
  {
    numberOfAtoms = atoms.size();
    padded = (numberOfAtoms + fourierLanes - 1) / fourierLanes * fourierLanes;
    scaledCharge.resize(numberOfAtoms);
    for (std::size_t i = 0; i != numberOfAtoms; ++i) scaledCharge[i] = atoms[i].scalingCoulomb * atoms[i].charge;
    rowReal.assign(padded, 0.0);
    rowImag.assign(padded, 0.0);
    zReal.assign(padded * (kzMax + 1), 0.0);
    zImag.assign(padded * (kzMax + 1), 0.0);
    for (std::size_t kz = 0; kz <= kzMax; ++kz)
    {
      const std::complex<double>* source = eik_z.data() + kz * numberOfAtoms;
      double* real = zReal.data() + kz * padded;
      double* imag = zImag.data() + kz * padded;
      for (std::size_t i = 0; i != numberOfAtoms; ++i)
      {
        real[i] = source[i].real();
        imag[i] = source[i].imag();
      }
    }
    partialSums.resize(kzMax + 1);
    computed.assign(kzMax + 1, 0);
  }

  /// A new (kx, ky) row: the charges folded into its eik_x * eik_y products (the padding lanes stay zero).
  void beginRow(const std::vector<std::complex<double>>& eik_xy)
  {
    for (std::size_t i = 0; i != numberOfAtoms; ++i)
    {
      rowReal[i] = scaledCharge[i] * eik_xy[i].real();
      rowImag[i] = scaledCharge[i] * eik_xy[i].imag();
    }
    std::fill(computed.begin(), computed.end(), std::uint8_t{0});
  }

  /// S(kz) of the current row for a signed kz.
  [[nodiscard]] std::complex<double> sum(std::make_signed_t<std::size_t> kz)
  {
    const std::size_t m = static_cast<std::size_t>(std::abs(kz));
    if (!computed[m])
    {
      const double* __restrict xr = rowReal.data();
      const double* __restrict xi = rowImag.data();
      const double* __restrict zr = zReal.data() + m * padded;
      const double* __restrict zi = zImag.data() + m * padded;
      FourierVec a = FourierVec::zero(), b = FourierVec::zero(), c = FourierVec::zero(), d = FourierVec::zero();
      for (std::size_t j = 0; j < padded; j += fourierLanes)
      {
        const FourierVec vxr = FourierVec::load(xr + j), vxi = FourierVec::load(xi + j);
        const FourierVec vzr = FourierVec::load(zr + j), vzi = FourierVec::load(zi + j);
        a += vxr * vzr;
        b += vxi * vzi;
        c += vxr * vzi;
        d += vxi * vzr;
      }
      partialSums[m] = {a.sum(), b.sum(), c.sum(), d.sum()};
      computed[m] = 1;
    }
    const std::array<double, 4>& p = partialSums[m];
    return kz >= 0 ? std::complex<double>(p[0] - p[1], p[2] + p[3]) : std::complex<double>(p[0] + p[1], p[3] - p[2]);
  }
};

FourierStructureFactorSums& fourierStructureFactorSums()
{
  thread_local FourierStructureFactorSums sums{};
  return sums;
}

void addRealSpaceSelfEnergy(RunningEnergy& energy, const ForceField& forceField, std::span<const Atom> atoms,
                            double sign = 1.0)
{
  const double prefactor = sign * Units::CoulombicConversionFactor * Potentials::coulombSelfEnergyPrefactor(forceField);
  for (const Atom& atom : atoms)
  {
    const double scaledCharge = atom.scalingCoulomb * atom.charge;
    energy.ewald_self += prefactor * scaledCharge * scaledCharge;
    if (atom.groupId != 0)
    {
      energy.dudlambdaEwald[atom.groupId - 1] += 2.0 * prefactor * atom.scalingCoulomb * atom.charge * atom.charge;
    }
  }
}

RunningEnergy realSpaceSelfEnergyDifference(const ForceField& forceField, std::span<const Atom> newAtoms,
                                            std::span<const Atom> oldAtoms)
{
  RunningEnergy energy{};
  if (forceField.omitInterInteractions) return energy;
  addRealSpaceSelfEnergy(energy, forceField, newAtoms);
  addRealSpaceSelfEnergy(energy, forceField, oldAtoms, -1.0);
  return energy;
}

// Charge exclusion corrections of the excluded intramolecular pairs (IntraMolecularExclusions: the 1-2 and 1-3
// pairs and the pairs inside one rigid fragment; every pair for a rigid molecule). The non-excluded pairs are
// regular pairs of the force field and are evaluated by the intramolecular pair terms of the component
// (Potentials::intraMolecularCoulomb), which carry their own Ewald/shifted-potential completion.
//
// Ewald: the Fourier sum counts every intramolecular pair, so an excluded pair receives
// -q_i q_j erf(alpha r)/r (the 'exclusion' term), without cutoff.
//
// Finite-cutoff charge methods (Wolf, damped-shifted-force, modified-shifted-force, zero-dipole): for every
// excluded pair inside the Coulomb cutoff the correction is q_i q_j (V(r) - 1/r), where V(r) is the method's
// shifted real-space potential. This completes the shifted pair sum over all atoms inside the cutoff (so the
// per-atom self term is balanced) and removes the bare 1/r Coulomb, matching Eqs. (S61)-(S64) of Dubbeldam et al.
// (the Brick-CFCMC formulation, terms S62 and S63).
//
// The 'sign' argument is +1 to add the exclusion of a configuration and -1 to remove it, matching the old/new
// convention of the energy-difference routines. The gradient uses the RASPA factor convention f = (dU/dr)/r.
struct ExclusionPairTerm
{
  double energy{0.0};              ///< scaled energy (sign included)
  double dUdlambda{0.0};           ///< argument of RunningEnergy::addDudlambdaEwald (sign included)
  double firstDerivativeFactor{0.0};  ///< scaled (dU/dr)/r (sign included)
  double secondDerivativeFactor{0.0};  ///< scaled d/dr[(dU/dr)/r]/r (sign included)
  bool active{false};
};

ExclusionPairTerm chargeExclusionPairTerm(const ForceField& forceField, const Atom& atomA, const Atom& atomB,
                                          double rr, double sign)
{
  ExclusionPairTerm term{};
  const double scalingA = atomA.scalingCoulomb;
  const double scalingB = atomB.scalingCoulomb;
  const double prefactor = sign * Units::CoulombicConversionFactor * atomA.charge * atomB.charge;
  if (forceField.usesEwaldFourier())
  {
    const double r = std::sqrt(rr);
    const Potentials::EwaldExclusionFactors exclusion =
        Potentials::ewaldExclusionFactors(forceField.EwaldAlpha, scalingA * scalingB, r);
    term.energy = -scalingA * scalingB * prefactor * exclusion.potential;
    term.dUdlambda = -prefactor * exclusion.dUdlambda;
    term.firstDerivativeFactor = -scalingA * scalingB * prefactor * exclusion.firstDerivativeFactor;
    term.secondDerivativeFactor = -scalingA * scalingB * prefactor * exclusion.secondDerivativeFactor;
    term.active = true;
  }
  else if (forceField.usesRealSpaceChargeCorrections())
  {
    if (rr >= forceField.cutOffCoulomb * forceField.cutOffCoulomb) return term;
    const double r = std::sqrt(rr);
    const Potentials::CoulombRealSpaceFactors factors = Potentials::coulombRealSpaceCompletionFactors(forceField, r);
    term.energy = scalingA * scalingB * prefactor * factors.potential;
    term.dUdlambda = prefactor * factors.potential;
    term.firstDerivativeFactor = scalingA * scalingB * prefactor * factors.firstDerivativeFactor;
    term.secondDerivativeFactor =
        scalingA * scalingB * prefactor * factors.secondDerivativeFactor;
    term.active = true;
  }
  return term;
}

// The separation of an excluded pair of one molecule: that of the two atoms in the molecule, whose atoms are stored
// as one whole molecule (not wrapped into the box atom by atom). The exclusion takes the direct interaction of the
// pair out of the Coulomb sum, which is the term at this separation. At the minimum image it was, for a rigid
// molecule that reaches past half the box (every pair of a rigid molecule is excluded), the term of the nearest
// periodic image of the partner instead: an image the molecule does interact with, picked by the orientation, so
// that the energy had a cusp wherever the nearest image switched. The excluded pairs of a framework and of the
// links between molecules do cross the box and keep the minimum image.
inline double3 excludedPairSeparation(const Atom& atomA, const Atom& atomB) { return atomA.position - atomB.position; }

void addChargeExclusionPairEnergy(RunningEnergy& energy, const ForceField& forceField,
                                  [[maybe_unused]] const SimulationBox& simulationBox, const Atom& atomA,
                                  const Atom& atomB, double sign)
{
  const double3 dr = excludedPairSeparation(atomA, atomB);
  const ExclusionPairTerm term = chargeExclusionPairTerm(forceField, atomA, atomB, double3::dot(dr, dr), sign);
  if (!term.active) return;
  energy.ewald_exclusion += term.energy;
  energy.addDudlambdaEwald(atomA.groupId, atomB.groupId, atomA.scalingCoulomb, atomB.scalingCoulomb, term.dUdlambda);
}

// Exclusion energy of the molecules in 'atoms' (whole molecules, see forEachExcludedPair).
void addChargeExclusionEnergy(RunningEnergy& energy, const ForceField& forceField, const SimulationBox& simulationBox,
                              std::span<const Component> components, std::span<const Atom> atoms, double sign = 1.0)
{
  if (!forceField.useCharge) return;
  if (!forceField.usesEwaldFourier() && !forceField.usesRealSpaceChargeCorrections()) return;
  forEachExcludedPair(components, atoms,
                      [&](std::size_t i, std::size_t j)
                      { addChargeExclusionPairEnergy(energy, forceField, simulationBox, atoms[i], atoms[j], sign); });
}

// Gradient-aware variant of addChargeExclusionEnergy: also accumulates the pair contribution to the atomic
// gradients and, if requested, to the strain derivative.
void addChargeExclusionGradient(RunningEnergy& energy, const ForceField& forceField,
                                const SimulationBox& simulationBox, std::span<const Component> components,
                                std::span<const Atom> atoms, std::span<AtomDynamics> dynamics, double sign = 1.0,
                                double3x3* strainDerivative = nullptr)
{
  if (!forceField.useCharge) return;
  if (!forceField.usesEwaldFourier() && !forceField.usesRealSpaceChargeCorrections()) return;
  forEachExcludedPair(components, atoms,
                      [&](std::size_t i, std::size_t j)
                      {
                        const double3 dr = excludedPairSeparation(atoms[i], atoms[j]);
                        const ExclusionPairTerm term =
                            chargeExclusionPairTerm(forceField, atoms[i], atoms[j], double3::dot(dr, dr), sign);
                        if (!term.active) return;
                        energy.ewald_exclusion += term.energy;
                        energy.addDudlambdaEwald(atoms[i].groupId, atoms[j].groupId, atoms[i].scalingCoulomb,
                                                 atoms[j].scalingCoulomb, term.dUdlambda);
                        const double3 f = term.firstDerivativeFactor * dr;
                        dynamics[i].gradient += f;
                        dynamics[j].gradient -= f;
                        if (strainDerivative)
                        {
                          strainDerivative->ax += f.x * dr.x;
                          strainDerivative->bx += f.y * dr.x;
                          strainDerivative->cx += f.z * dr.x;
                          strainDerivative->ay += f.x * dr.y;
                          strainDerivative->by += f.y * dr.y;
                          strainDerivative->cy += f.z * dr.y;
                          strainDerivative->az += f.x * dr.z;
                          strainDerivative->bz += f.y * dr.z;
                          strainDerivative->cz += f.z * dr.z;
                        }
                      });
}

// Exclusion corrections with the per-component energy bookkeeping of the strain-derivative routine: energy into
// the diagonal CoulombicFourier entry of the component, atomic gradients, and the strain derivative.
void addChargeExclusionStrainDerivative(EnergyStatus& energy, double3x3& strainDerivative,
                                        const ForceField& forceField, const SimulationBox& simulationBox,
                                        std::span<const Component> components, std::span<const Atom> atoms,
                                        std::span<AtomDynamics> dynamics)
{
  if (!forceField.useCharge) return;
  if (!forceField.usesEwaldFourier() && !forceField.usesRealSpaceChargeCorrections()) return;
  forEachExcludedPair(components, atoms,
                      [&](std::size_t i, std::size_t j)
                      {
                        const double3 dr = excludedPairSeparation(atoms[i], atoms[j]);
                        const ExclusionPairTerm term =
                            chargeExclusionPairTerm(forceField, atoms[i], atoms[j], double3::dot(dr, dr), 1.0);
                        if (!term.active) return;
                        const std::size_t comp = static_cast<std::size_t>(atoms[i].componentId);
                        energy.componentEnergy(comp, comp).CoulombicFourier += EnergyDuDlambda(term.energy, 0.0);

                        const double3 f = term.firstDerivativeFactor * dr;
                        dynamics[i].gradient += f;
                        dynamics[j].gradient -= f;

                        strainDerivative.ax += f.x * dr.x;
                        strainDerivative.bx += f.y * dr.x;
                        strainDerivative.cx += f.z * dr.x;
                        strainDerivative.ay += f.x * dr.y;
                        strainDerivative.by += f.y * dr.y;
                        strainDerivative.cy += f.z * dr.y;
                        strainDerivative.az += f.x * dr.z;
                        strainDerivative.bz += f.y * dr.z;
                        strainDerivative.cz += f.z * dr.z;
                      });
}

// Excluded Coulomb pairs of a flexible framework: the bonded 1-2, 1-3 and 1-4 pairs of the connectivity table
// that are not evaluated as unscaled intramolecular Coulomb pairs of the framework (those pairs carry their own
// Ewald/shifted-potential completion in the framework intramolecular routines), and every pair inside a Rigid group
// of a mixed framework (like the pairs of a rigid molecule they have no real-space Coulomb term). A pair of two
// lab-fixed atoms is left out: it has no Coulomb energy to complete, its Fourier energy is subtracted with the stored
// structure factor.
std::set<std::array<std::size_t, 2>> frameworkExcludedChargePairs(const Framework& framework)
{
  std::set<std::array<std::size_t, 2>> excludedPairs;
  // A bonded pair is excluded when the construction leaves it out of the Coulomb pairs (Framework, the 1-2 / bond and
  // 1-3 / bend exclusion flags, and a rigid group) or scales it (the 1-4 pairs at a scaling other than one); decided
  // from the topology and not from the list, which holds a pair once per periodic image in a small cell
  // (regenerateVanDerWaalsImageList) and so lists an excluded pair at its other images.
  std::set<std::array<std::size_t, 2>> pairs12;
  std::set<std::array<std::size_t, 2>> pairs13;
  std::set<std::array<std::size_t, 2>> definedBondPairs;
  std::set<std::array<std::size_t, 2>> definedBendPairs;
  for (const BondPotential& bond : framework.intraMolecularPotentials.bonds)
  {
    definedBondPairs.insert(
        {std::min(bond.identifiers[0], bond.identifiers[1]), std::max(bond.identifiers[0], bond.identifiers[1])});
  }
  for (const BendPotential& bend : framework.intraMolecularPotentials.bends)
  {
    definedBendPairs.insert(
        {std::min(bend.identifiers[0], bend.identifiers[2]), std::max(bend.identifiers[0], bend.identifiers[2])});
  }
  const auto excludeIfLeftOutOrScaled = [&](const std::array<std::size_t, 2>& pair)
  {
    if (framework.isFixedAtom(pair[0]) && framework.isFixedAtom(pair[1])) return;
    const bool is12 = pairs12.contains(pair);
    const bool is13 = !is12 && pairs13.contains(pair);
    const bool leftOut = (framework.excludeIntra12Interactions && is12) ||
                         (framework.excludeIntraBondInteractions && definedBondPairs.contains(pair)) ||
                         (framework.excludeIntra13Interactions && is13) ||
                         (framework.excludeIntraBendInteractions && definedBendPairs.contains(pair)) ||
                         framework.isInsideFixedOrRigidGroup(pair);
    const bool scaled14 = !is12 && !is13 && framework.intra14ChargeChargeScaling != 1.0;
    if (leftOut || scaled14) excludedPairs.insert(pair);
  };
  if (!framework.connectivityTable.table.empty())
  {
    for (const std::array<std::size_t, 2>& bond : framework.connectivityTable.findAllBonds())
    {
      pairs12.insert({std::min(bond[0], bond[1]), std::max(bond[0], bond[1])});
    }
    for (const std::array<std::size_t, 3>& bend : framework.connectivityTable.findAllBends())
    {
      pairs13.insert({std::min(bend[0], bend[2]), std::max(bend[0], bend[2])});
    }
    for (const std::array<std::size_t, 2>& pair : pairs12) excludeIfLeftOutOrScaled(pair);
    for (const std::array<std::size_t, 2>& pair : pairs13) excludeIfLeftOutOrScaled(pair);
    for (const std::array<std::size_t, 4>& torsion : framework.connectivityTable.findAllTorsions())
    {
      excludeIfLeftOutOrScaled({std::min(torsion[0], torsion[3]), std::max(torsion[0], torsion[3])});
    }
  }
  for (const FrameworkGroup& group : framework.groups)
  {
    if (!group.isRigidBody()) continue;
    for (std::size_t a = 0; a < group.atoms.size(); ++a)
    {
      for (std::size_t b = a + 1; b < group.atoms.size(); ++b)
      {
        excludedPairs.insert({std::min(group.atoms[a], group.atoms[b]), std::max(group.atoms[a], group.atoms[b])});
      }
    }
  }
  return excludedPairs;
}

// Exclusion corrections of the excluded pairs of a flexible framework (Ewald: -q_i q_j erf(alpha r)/r; finite-cutoff
// methods: q_i q_j (V(r) - 1/r) inside the cutoff) for the strain-derivative routine: the framework-atom gradients
// and the strain derivative. The term is distance dependent and belongs to the pressure of a flexible framework
// just like the molecular exclusions. Framework-framework energies have no entry in EnergyStatus, so only the
// gradient and the strain derivative are accumulated.
void addFrameworkChargeExclusionStrainDerivative(double3x3& strainDerivative, const ForceField& forceField,
                                                 const SimulationBox& simulationBox, const Framework& framework,
                                                 std::span<const Atom> frameworkAtoms,
                                                 std::span<AtomDynamics> frameworkDynamics)
{
  if (!forceField.useCharge) return;
  if (!forceField.usesEwaldFourier() && !forceField.usesRealSpaceChargeCorrections()) return;
  for (const std::array<std::size_t, 2>& pair : frameworkExcludedChargePairs(framework))
  {
    const std::size_t i = pair[0];
    const std::size_t j = pair[1];
    const double3 dr =
        simulationBox.applyPeriodicBoundaryConditions(frameworkAtoms[i].position - frameworkAtoms[j].position);
    const ExclusionPairTerm term =
        chargeExclusionPairTerm(forceField, frameworkAtoms[i], frameworkAtoms[j], double3::dot(dr, dr), 1.0);
    if (!term.active) continue;

    const double3 f = term.firstDerivativeFactor * dr;
    if (!frameworkDynamics.empty())
    {
      // a lab-fixed atom carries no gradient, as in the pair, bonded and Fourier routines
      if (!framework.isFixedAtom(i)) frameworkDynamics[i].gradient += f;
      if (!framework.isFixedAtom(j)) frameworkDynamics[j].gradient -= f;
    }

    strainDerivative.ax += f.x * dr.x;
    strainDerivative.bx += f.y * dr.x;
    strainDerivative.cx += f.z * dr.x;
    strainDerivative.ay += f.x * dr.y;
    strainDerivative.by += f.y * dr.y;
    strainDerivative.cy += f.z * dr.y;
    strainDerivative.az += f.x * dr.z;
    strainDerivative.bz += f.y * dr.z;
    strainDerivative.cz += f.z * dr.z;
  }
}

// The energy of the same exclusion corrections, for the routines without gradients.
void addFrameworkChargeExclusionEnergy(RunningEnergy& energy, const ForceField& forceField,
                                       const SimulationBox& simulationBox, const Framework& framework,
                                       std::span<const Atom> frameworkAtoms)
{
  for (const std::array<std::size_t, 2>& pair : frameworkExcludedChargePairs(framework))
  {
    const double3 dr = simulationBox.applyPeriodicBoundaryConditions(frameworkAtoms[pair[0]].position -
                                                                     frameworkAtoms[pair[1]].position);
    const ExclusionPairTerm term =
        chargeExclusionPairTerm(forceField, frameworkAtoms[pair[0]], frameworkAtoms[pair[1]], double3::dot(dr, dr), 1.0);
    if (term.active) energy.ewald_exclusion += term.energy;
  }
}
}  // namespace

std::set<std::array<std::size_t, 2>> Interactions::frameworkExcludedChargePairs(const Framework& framework)
{
  return ::frameworkExcludedChargePairs(framework);
}

void Interactions::addChargeSelfEnergy(RunningEnergy& energy, const ForceField& forceField, std::span<const Atom> atoms)
{
  if (!forceField.useCharge || forceField.omitInterInteractions) return;
  if (forceField.usesEwaldFourier())
  {
    const double prefactor_self =
        Units::CoulombicConversionFactor * forceField.EwaldAlpha / std::sqrt(std::numbers::pi);
    for (const Atom& atom : atoms)
    {
      const double charge = atom.charge;
      const double scaling = atom.scalingCoulomb;
      const std::uint8_t groupIdA = atom.groupId;
      energy.ewald_self -= prefactor_self * scaling * charge * scaling * charge;
      if (groupIdA != 0) energy.dudlambdaEwald[groupIdA - 1] -= 2.0 * prefactor_self * scaling * charge * charge;
    }
  }
  else if (forceField.usesRealSpaceChargeCorrections())
  {
    addRealSpaceSelfEnergy(energy, forceField, atoms);
  }
}

void Interactions::addIntraMolecularChargeExclusionGradient(RunningEnergy& energy, const ForceField& forceField,
                                                            const SimulationBox& simulationBox,
                                                            std::span<const Component> components,
                                                            std::span<const Atom> moleculeAtoms,
                                                            std::span<AtomDynamics> moleculeDynamics,
                                                            double3x3* strainDerivative)
{
  addChargeExclusionGradient(energy, forceField, simulationBox, components, moleculeAtoms, moleculeDynamics, 1.0,
                             strainDerivative);
}

Interactions::ChargeExclusionPairTerm Interactions::chargeExclusionPairTerm(const ForceField& forceField,
                                                                            const Atom& atomA, const Atom& atomB,
                                                                            double rr)
{
  ChargeExclusionPairTerm result{};
  if (!forceField.useCharge) return result;
  if (!forceField.usesEwaldFourier() && !forceField.usesRealSpaceChargeCorrections()) return result;
  const ExclusionPairTerm term = ::chargeExclusionPairTerm(forceField, atomA, atomB, rr, 1.0);
  result.energy = term.energy;
  result.dUdlambda = term.dUdlambda;
  result.firstDerivativeFactor = term.firstDerivativeFactor;
  result.active = term.active;
  return result;
}

RunningEnergy Interactions::computeChargeSelfAndExclusionGradient(
    const ForceField& forceField, const SimulationBox& simulationBox, const std::vector<Component>& components,
    [[maybe_unused]] const std::vector<std::size_t>& numberOfMoleculesPerComponent, std::span<const Atom> atomData,
    std::span<AtomDynamics> atomDynamics)
{
  RunningEnergy energy{};
  if (!forceField.useCharge || forceField.omitInterInteractions) return energy;
  if (!forceField.usesEwaldFourier() && !forceField.usesRealSpaceChargeCorrections()) return energy;

  addChargeSelfEnergy(energy, forceField, atomData);
  addChargeExclusionGradient(energy, forceField, simulationBox, components, atomData, atomDynamics);
  return energy;
}

// Removal of pressure and free energy artifacts in charged periodic systems via net charge corrections
// to the Ewald potential
// Stephen Bogusz, Thomas E. Cheatham III, and Bernard R. Brooks
// J. Chem. Phys. 108, 7070 (1998); https://doi.org/10.1063/1.476320
//

// Per-group structure-factor derivative sums: element g holds sum_i charge_i * exp(ik.r_i) over the
// atoms tagged with dU/dlambda group id g+1 (Atom::groupId, 0 means untracked).
using GroupComplexSums = std::array<std::complex<double>, maximumNumberOfDUDlambdaGroups>;

static inline GroupComplexSums operator+(const GroupComplexSums& a, const GroupComplexSums& b)
{
  GroupComplexSums result;
  for (std::size_t g = 0; g != a.size(); ++g) result[g] = a[g] + b[g];
  return result;
}

static inline GroupComplexSums operator-(const GroupComplexSums& a, const GroupComplexSums& b)
{
  GroupComplexSums result;
  for (std::size_t g = 0; g != a.size(); ++g) result[g] = a[g] - b[g];
  return result;
}

static inline GroupComplexSums& operator+=(GroupComplexSums& a, const GroupComplexSums& b)
{
  for (std::size_t g = 0; g != a.size(); ++g) a[g] += b[g];
  return a;
}

static inline GroupComplexSums& operator-=(GroupComplexSums& a, const GroupComplexSums& b)
{
  for (std::size_t g = 0; g != a.size(); ++g) a[g] -= b[g];
  return a;
}

// Accumulates the Fourier-space dU/dlambda contribution factor * Re(sk * conj(dsk[g])) for each group g.
static inline void addFourierDUdlambda(RunningEnergy& energy, double factor, const std::complex<double>& sk,
                                       const GroupComplexSums& dsk)
{
  for (std::size_t g = 0; g != dsk.size(); ++g)
  {
    energy.dudlambdaEwald[g] += factor * (sk.real() * dsk[g].real() + sk.imag() * dsk[g].imag());
  }
}

// Net-charge correction difference for a Monte Carlo move that replaces 'oldatoms' by 'newatoms';
// see Bogusz et al., J. Chem. Phys. 108, 7070 (1998). 'netCharge' is the total net charge of the
// system (framework plus adsorbates) before the move, 'netChargeDerivativeExternal' is the per-group
// charge of group-tagged atoms outside 'oldatoms'/'newatoms' (nonzero when other dU/dlambda-tagged
// molecules exist, e.g. the partner molecule in chained pair moves), and 'singleIonFourierSum' is
// the Fourier sum of a single unit charge for the current box and wave vectors.
// With 'omitInterInteractions' the adsorbate-adsorbate part of the correction is left out (as in the full
// evaluations), 'netCharge' is then the charge of the rigid framework, and the difference is linear in the
// moved charge: 2 uIon Q_framework (Q_new - Q_old).
static void addNetChargeCorrectionDifference(
    RunningEnergy& energy, double singleIonFourierSum, double alpha, double netCharge,
    const std::array<double, maximumNumberOfDUDlambdaGroups>& netChargeDerivativeExternal,
    std::span<const Atom> newatoms, std::span<const Atom> oldatoms, bool omitInterInteractions)
{
  double deltaCharge = 0.0;
  std::array<double, maximumNumberOfDUDlambdaGroups> chargeDerivativeNew = netChargeDerivativeExternal;
  std::array<double, maximumNumberOfDUDlambdaGroups> chargeDerivativeOld = netChargeDerivativeExternal;
  for (const Atom& atom : oldatoms)
  {
    deltaCharge -= atom.scalingCoulomb * atom.charge;
    if (atom.groupId != 0) chargeDerivativeOld[atom.groupId - 1] += atom.charge;
  }
  for (const Atom& atom : newatoms)
  {
    deltaCharge += atom.scalingCoulomb * atom.charge;
    if (atom.groupId != 0) chargeDerivativeNew[atom.groupId - 1] += atom.charge;
  }

  double uIon = -(singleIonFourierSum - Units::CoulombicConversionFactor * alpha / std::sqrt(std::numbers::pi));
  if (omitInterInteractions)
  {
    energy.ewald_fourier += 2.0 * uIon * netCharge * deltaCharge;
    for (std::size_t g = 0; g != maximumNumberOfDUDlambdaGroups; ++g)
    {
      energy.dudlambdaEwald[g] += 2.0 * uIon * netCharge * (chargeDerivativeNew[g] - chargeDerivativeOld[g]);
    }
    return;
  }
  double netChargeNew = netCharge + deltaCharge;
  energy.ewald_fourier += uIon * (netChargeNew * netChargeNew - netCharge * netCharge);
  for (std::size_t g = 0; g != maximumNumberOfDUDlambdaGroups; ++g)
  {
    energy.dudlambdaEwald[g] +=
        2.0 * uIon * (netChargeNew * chargeDerivativeNew[g] - netCharge * chargeDerivativeOld[g]);
  }
}

double Interactions::computeEwaldFourierEnergySingleIon(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy, const ForceField& forceField,
    const SimulationBox& simulationBox, double3 position, double charge)
{
  double alpha = forceField.EwaldAlpha;
  double alpha_squared = alpha * alpha;
  std::size_t recip_integer_cutoff_squared = forceField.reciprocalIntegerCutOffSquared;
  double recip_cutoff_squared = forceField.reciprocalCutOffSquared;
  double3x3 inv_box = simulationBox.inverseCell;
  double3 ax = double3(inv_box.ax, inv_box.bx, inv_box.cx);
  double3 ay = double3(inv_box.ay, inv_box.by, inv_box.cy);
  double3 az = double3(inv_box.az, inv_box.bz, inv_box.cz);

  std::size_t kx_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.x);
  std::size_t ky_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.y);
  std::size_t kz_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.z);

  std::make_signed_t<std::size_t> kx_max = static_cast<std::make_signed_t<std::size_t>>(kx_max_unsigned);
  std::make_signed_t<std::size_t> ky_max = static_cast<std::make_signed_t<std::size_t>>(ky_max_unsigned);
  std::make_signed_t<std::size_t> kz_max = static_cast<std::make_signed_t<std::size_t>>(kz_max_unsigned);

  Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, 1, kx_max_unsigned, ky_max_unsigned, kz_max_unsigned, inv_box,
                        [&position](std::size_t) { return position; });

  double energy_sum = 0.0;
  for (std::make_signed_t<std::size_t> kx = 0; kx <= kx_max; ++kx)
  {
    double3 kvec_x = 2.0 * std::numbers::pi * static_cast<double>(kx) * ax;

    // Only positive kx are used, the negative kx are taken into account by the factor of two
    double factor = (kx == 0) ? 1.0 : 2.0;

    for (std::make_signed_t<std::size_t> ky = -ky_max; ky <= ky_max; ++ky)
    {
      double3 kvec_y = 2.0 * std::numbers::pi * static_cast<double>(ky) * ay;

      // Precompute and store eik_x * eik_y outside the kz-loop
      std::complex<double> eiky_temp = eik_y[static_cast<std::size_t>(std::abs(ky))];
      eiky_temp.imag(ky >= 0 ? eiky_temp.imag() : -eiky_temp.imag());
      eik_xy[0] = eik_x[static_cast<std::size_t>(kx)] * eiky_temp;

      for (std::make_signed_t<std::size_t> kz = -kz_max; kz <= kz_max; ++kz)
      {
        double3 kvec_z = 2.0 * std::numbers::pi * static_cast<double>(kz) * az;
        double rksq = (kvec_x + kvec_y + kvec_z).length_squared();

        // Ommit kvec==0
        std::size_t ksq = static_cast<std::size_t>(kx * kx + ky * ky + kz * kz);
        if ((ksq != 0uz) && (ksq <= recip_integer_cutoff_squared) && (rksq < recip_cutoff_squared))
        {
          std::complex<double> cksum(0.0, 0.0);
          std::complex<double> eikz_temp = eik_z[static_cast<std::size_t>(std::abs(kz))];
          eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
          cksum += charge * (eik_xy[0] * eikz_temp);

          energy_sum += factor * std::norm(cksum) * std::exp((-0.25 / alpha_squared) * rksq) / rksq;
        }
      }
    }
  }

  // both terms are quadratic in the charge (the self term was taken at a unit charge)
  return -Units::CoulombicConversionFactor * ((2.0 * std::numbers::pi / simulationBox.volume) * energy_sum -
                                              charge * charge * alpha / std::sqrt(std::numbers::pi));
}

void Interactions::precomputeEwaldFourierRigid(std::vector<std::complex<double>>& eik_x,
                                               std::vector<std::complex<double>>& eik_y,
                                               std::vector<std::complex<double>>& eik_z,
                                               std::vector<std::complex<double>>& eik_xy,
                                               EwaldStructureFactor& fixedFrameworkStoredEik,
                                               const ForceField& forceField, const SimulationBox& simulationBox,
                                               std::span<const Atom> rigidFrameworkAtoms)
{
  double3x3 inv_box = simulationBox.inverseCell;
  double3 ax = double3(inv_box.ax, inv_box.bx, inv_box.cx);
  double3 ay = double3(inv_box.ay, inv_box.by, inv_box.cy);
  double3 az = double3(inv_box.az, inv_box.bz, inv_box.cz);

  if (!forceField.useCharge) return;
  if (!forceField.usesEwaldFourier()) return;

  std::size_t recip_integer_cutoff_squared = forceField.reciprocalIntegerCutOffSquared;
  double recip_cutoff_squared = forceField.reciprocalCutOffSquared;
  std::size_t numberOfAtoms = rigidFrameworkAtoms.size();

  std::size_t kx_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.x);
  std::size_t ky_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.y);
  std::size_t kz_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.z);

  std::make_signed_t<std::size_t> kx_max = static_cast<std::make_signed_t<std::size_t>>(kx_max_unsigned);
  std::make_signed_t<std::size_t> ky_max = static_cast<std::make_signed_t<std::size_t>>(ky_max_unsigned);
  std::make_signed_t<std::size_t> kz_max = static_cast<std::make_signed_t<std::size_t>>(kz_max_unsigned);

  std::size_t numberOfWaveVectors = (kx_max_unsigned + 1) * 2 * (ky_max_unsigned + 1) * 2 * (kz_max_unsigned + 1);
  fixedFrameworkStoredEik.beginFill(numberOfWaveVectors);

  Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, rigidFrameworkAtoms, kx_max_unsigned, ky_max_unsigned,
                        kz_max_unsigned, inv_box);

  std::size_t nvec = 0;
  for (std::make_signed_t<std::size_t> kx = 0; kx <= kx_max; ++kx)
  {
    double3 kvec_x = 2.0 * std::numbers::pi * static_cast<double>(kx) * ax;

    for (std::make_signed_t<std::size_t> ky = -ky_max; ky <= ky_max; ++ky)
    {
      double3 kvec_y = 2.0 * std::numbers::pi * static_cast<double>(ky) * ay;

      // Precompute and store eik_x * eik_y outside the kz-loop
      Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, numberOfAtoms, kx, ky);

      for (std::make_signed_t<std::size_t> kz = -kz_max; kz <= kz_max; ++kz)
      {
        double3 kvec_z = 2.0 * std::numbers::pi * static_cast<double>(kz) * az;
        double rksq = (kvec_x + kvec_y + kvec_z).length_squared();

        // Ommit kvec==0
        std::size_t ksq = static_cast<std::size_t>(kx * kx + ky * ky + kz * kz);
        if ((ksq != 0uz) && (ksq <= recip_integer_cutoff_squared) && (rksq < recip_cutoff_squared))
        {
          std::pair<std::complex<double>, std::array<std::complex<double>, 4>> cksum{};
          for (std::size_t i = 0; i != numberOfAtoms; ++i)
          {
            std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
            eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
            double charge = rigidFrameworkAtoms[i].charge;
            double scaling = rigidFrameworkAtoms[i].scalingCoulomb;
            cksum.first += scaling * charge * (eik_xy[i] * eikz_temp);
          }

          fixedFrameworkStoredEik.set(nvec, cksum.first, cksum.second);
          ++nvec;
        }
      }
    }
  }
}

RunningEnergy Interactions::isolatedRealSpaceChargeCorrectionEnergy(const ForceField& forceField,
                                                                    const SimulationBox& simulationBox,
                                                                    const std::vector<Component>& components,
                                                                    std::span<const Atom> atoms)
{
  RunningEnergy energy{};
  if (!forceField.useCharge || !forceField.usesRealSpaceChargeCorrections() || forceField.omitInterInteractions)
  {
    return energy;
  }
  addRealSpaceSelfEnergy(energy, forceField, atoms);
  addChargeExclusionEnergy(energy, forceField, simulationBox, components, atoms);
  return energy;
}

// Energy, called with 'storedEik'
// Volume-move, called with 'trialEik' for 'storedEik'
RunningEnergy Interactions::computeEwaldFourierEnergy(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& fixedFrameworkStoredEik, EwaldStructureFactor& storedEik, const ForceField& forceField,
    const SimulationBox& simulationBox, const std::vector<Component>& components,
    [[maybe_unused]] const std::vector<std::size_t>& numberOfMoleculesPerComponent,
    std::span<const Atom> moleculeAtoms, double netChargeFramework, const std::optional<Framework>& framework,
    std::span<const Atom> frameworkAtoms)
{
  double alpha = forceField.EwaldAlpha;
  double alpha_squared = alpha * alpha;
  std::size_t recip_integer_cutoff_squared = forceField.reciprocalIntegerCutOffSquared;
  double recip_cutoff_squared = forceField.reciprocalCutOffSquared;
  bool omitInterInteractions = forceField.omitInterInteractions;
  double3x3 inv_box = simulationBox.inverseCell;
  double3 ax = double3(inv_box.ax, inv_box.bx, inv_box.cx);
  double3 ay = double3(inv_box.ay, inv_box.by, inv_box.cy);
  double3 az = double3(inv_box.az, inv_box.bz, inv_box.cz);
  RunningEnergy energySum{};
  double singleIonFourierSum = 0.0;

  if (!forceField.useCharge) return energySum;
  if (!forceField.usesEwaldFourier())
  {
    if (forceField.usesRealSpaceChargeCorrections() && !forceField.omitInterInteractions)
    {
      addRealSpaceSelfEnergy(energySum, forceField, moleculeAtoms);
      // Intramolecular exclusion / completion of the shifted pair sum (see addChargeExclusionEnergy).
      addChargeExclusionEnergy(energySum, forceField, simulationBox, components, moleculeAtoms);
      if (framework && framework->hasMobileAtoms() && !frameworkAtoms.empty())
      {
        // the self term of the mobile framework atoms only: the lab-fixed ones are a constant of the framework, left
        // out as the Ewald path leaves them out of its live atoms
        addRealSpaceSelfEnergy(energySum, forceField, frameworkAtoms.subspan(framework->numberOfFixedAtoms()));
        addFrameworkChargeExclusionEnergy(energySum, forceField, simulationBox, *framework, frameworkAtoms);
      }
    }
    return energySum;
  }

  // Live Fourier hosts are the mobile framework atoms, as in computeEwaldFourierGradient; lab-fixed atoms contribute
  // through fixedFrameworkStoredEik. The stored structure factor then holds every charge, so that the incremental
  // moves see the mobile framework.
  const bool liveFramework = framework && framework->hasMobileAtoms() && !frameworkAtoms.empty();
  // 'omitInterInteractions' takes the molecule-molecule terms out by subtracting the whole live structure factor,
  // which with mobile framework atoms in it also took out their reciprocal host-guest and framework-framework terms
  // (and skipped their self and exclusion terms): the combination is refused rather than computed wrongly.
  if (liveFramework && forceField.omitInterInteractions)
  {
    throw std::logic_error(
        "'omitInterInteractions' is not supported with mobile (flexible or rigid-group) framework "
        "atoms in the Ewald sum");
  }
  const std::size_t fixedFrameworkAtomCount = liveFramework ? framework->numberOfFixedAtoms() : 0;
  std::vector<Atom> liveAtoms;
  double rigidFrameworkCharge = netChargeFramework;
  if (liveFramework)
  {
    liveAtoms.reserve(frameworkAtoms.size() - fixedFrameworkAtomCount + moleculeAtoms.size());
    liveAtoms.insert(liveAtoms.end(), frameworkAtoms.begin() + static_cast<std::ptrdiff_t>(fixedFrameworkAtomCount),
                     frameworkAtoms.end());
    liveAtoms.insert(liveAtoms.end(), moleculeAtoms.begin(), moleculeAtoms.end());
    rigidFrameworkCharge = 0.0;
    for (const Atom& atom : frameworkAtoms.first(fixedFrameworkAtomCount))
    {
      rigidFrameworkCharge += atom.scalingCoulomb * atom.charge;
    }
  }
  const std::span<const Atom> atoms = liveFramework ? std::span<const Atom>(liveAtoms) : moleculeAtoms;

  std::size_t numberOfAtoms = atoms.size();

  std::size_t kx_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.x);
  std::size_t ky_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.y);
  std::size_t kz_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.z);

  std::make_signed_t<std::size_t> kx_max = static_cast<std::make_signed_t<std::size_t>>(kx_max_unsigned);
  std::make_signed_t<std::size_t> ky_max = static_cast<std::make_signed_t<std::size_t>>(ky_max_unsigned);
  std::make_signed_t<std::size_t> kz_max = static_cast<std::make_signed_t<std::size_t>>(kz_max_unsigned);

  std::size_t numberOfWaveVectors = (kx_max_unsigned + 1) * 2 * (ky_max_unsigned + 1) * 2 * (kz_max_unsigned + 1);
  storedEik.beginFill(numberOfWaveVectors);
  fixedFrameworkStoredEik.reserveWaveVectors(numberOfWaveVectors);

  Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, atoms, kx_max_unsigned, ky_max_unsigned,
                        kz_max_unsigned, inv_box);

  // without group-tagged atoms the group sums vanish and the structure factor is the lane-reduced sum over the
  // charges (both signs of kz from one pass); the per-atom loop below carries the dU/dlambda groups otherwise
  const bool anyGroups = std::ranges::any_of(atoms, [](const Atom& atom) { return atom.groupId != 0; });
  FourierStructureFactorSums& laneSums = fourierStructureFactorSums();
  if (!anyGroups) laneSums.prepare(atoms, eik_z, kz_max_unsigned);

  std::size_t nvec = 0;
  double prefactor = Units::CoulombicConversionFactor * (2.0 * std::numbers::pi / simulationBox.volume);
  for (std::make_signed_t<std::size_t> kx = 0; kx <= kx_max; ++kx)
  {
    double3 kvec_x = 2.0 * std::numbers::pi * static_cast<double>(kx) * ax;

    // Only positive kx are used, the negative kx are taken into account by the factor of two
    double factor = (kx == 0) ? (1.0 * prefactor) : (2.0 * prefactor);

    for (std::make_signed_t<std::size_t> ky = -ky_max; ky <= ky_max; ++ky)
    {
      double3 kvec_y = 2.0 * std::numbers::pi * static_cast<double>(ky) * ay;

      // Precompute and store eik_x * eik_y outside the kz-loop
      Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, numberOfAtoms, kx, ky);
      if (!anyGroups) laneSums.beginRow(eik_xy);

      for (std::make_signed_t<std::size_t> kz = -kz_max; kz <= kz_max; ++kz)
      {
        double3 kvec_z = 2.0 * std::numbers::pi * static_cast<double>(kz) * az;
        double rksq = (kvec_x + kvec_y + kvec_z).length_squared();

        // Ommit kvec==0
        std::size_t ksq = static_cast<std::size_t>(kx * kx + ky * ky + kz * kz);
        if ((ksq != 0uz) && (ksq <= recip_integer_cutoff_squared) && (rksq < recip_cutoff_squared))
        {
          double temp = factor * std::exp((-0.25 / alpha_squared) * rksq) / rksq;
          singleIonFourierSum += temp;

          std::pair<std::complex<double>, std::array<std::complex<double>, 4>> cksum;
          if (!anyGroups)
          {
            cksum.first = laneSums.sum(kz);
          }
          else
          {
            for (std::size_t i = 0; i != numberOfAtoms; ++i)
            {
              std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
              eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
              double charge = atoms[i].charge;
              double scaling = atoms[i].scalingCoulomb;
              std::uint8_t groupIdA = atoms[i].groupId;
              cksum.first += scaling * charge * (eik_xy[i] * eikz_temp);
              if (groupIdA != 0) cksum.second[groupIdA - 1] += charge * eik_xy[i] * eikz_temp;
            }
          }

          const std::pair<std::complex<double>, std::array<std::complex<double>, 4>> rigid{
              fixedFrameworkStoredEik.sum[nvec], fixedFrameworkStoredEik.groups(nvec)};

          std::pair<std::complex<double>, std::array<std::complex<double>, 4>> total;
          total.first = rigid.first + cksum.first;
          total.second = rigid.second + cksum.second;

          double rigidEnergy =
              temp * (rigid.first.real() * rigid.first.real() + rigid.first.imag() * rigid.first.imag());

          energySum.ewald_fourier +=
              temp * (total.first.real() * total.first.real() + total.first.imag() * total.first.imag()) - rigidEnergy;

          if (omitInterInteractions)
          {
            energySum.ewald_fourier -=
                temp * (cksum.first.real() * cksum.first.real() + cksum.first.imag() * cksum.first.imag());
          }

          addFourierDUdlambda(energySum, 2.0 * temp, total.first, total.second);
          addFourierDUdlambda(energySum, -2.0 * temp, rigid.first, rigid.second);
          if (omitInterInteractions)
          {
            // the adsorbate-adsorbate part of d|S|^2/dlambda goes with the energy term above
            addFourierDUdlambda(energySum, -2.0 * temp, cksum.first, cksum.second);
            // the stored structure factor holds the rigid framework only: an incremental move then sees the
            // cross term with the framework and nothing of the other molecules (see fourierSelfNetChargeDifference)
            storedEik.set(nvec, rigid.first, rigid.second);
          }
          else
          {
            storedEik.set(nvec, total.first, total.second);
          }
          ++nvec;
        }
      }
    }
  }

  if (!omitInterInteractions)
  {
    // Subtract self-energy
    double prefactor_self = Units::CoulombicConversionFactor * forceField.EwaldAlpha / std::sqrt(std::numbers::pi);
    for (std::size_t i = 0; i != atoms.size(); ++i)
    {
      double charge = atoms[i].charge;
      double scaling = atoms[i].scalingCoulomb;
      std::uint8_t groupIdA = atoms[i].groupId;
      energySum.ewald_self -= prefactor_self * scaling * charge * scaling * charge;
      if (groupIdA != 0) energySum.dudlambdaEwald[groupIdA - 1] -= 2.0 * prefactor_self * scaling * charge * charge;
    }

    // Subtract exclusion-energy (the excluded intramolecular pairs only)
    addChargeExclusionEnergy(energySum, forceField, simulationBox, components, moleculeAtoms);
    if (liveFramework) addFrameworkChargeExclusionEnergy(energySum, forceField, simulationBox, *framework, frameworkAtoms);
  }

  // Net-charge correction: neutralizing background plus removal of the spurious interaction of the
  // net charge with its own periodic images; see Bogusz et al., J. Chem. Phys. 108, 7070 (1998).
  // The framework-framework part is excluded, consistent with the subtraction of the rigid-framework
  // Fourier energy above.
  {
    double netChargeAdsorbates = 0.0;
    std::array<double, maximumNumberOfDUDlambdaGroups> netChargeDerivative{};
    for (std::size_t i = 0; i != atoms.size(); ++i)
    {
      netChargeAdsorbates += atoms[i].scalingCoulomb * atoms[i].charge;
      if (atoms[i].groupId != 0)
        netChargeDerivative[atoms[i].groupId - 1] += atoms[i].charge;
    }
    double uIon = -(singleIonFourierSum - Units::CoulombicConversionFactor * alpha / std::sqrt(std::numbers::pi));
    if (omitInterInteractions)
    {
      energySum.ewald_fourier += 2.0 * uIon * rigidFrameworkCharge * netChargeAdsorbates;
      for (std::size_t g = 0; g != maximumNumberOfDUDlambdaGroups; ++g)
      {
        energySum.dudlambdaEwald[g] += 2.0 * uIon * rigidFrameworkCharge * netChargeDerivative[g];
      }
    }
    else
    {
      energySum.ewald_fourier += uIon * (2.0 * rigidFrameworkCharge + netChargeAdsorbates) * netChargeAdsorbates;
      for (std::size_t g = 0; g != maximumNumberOfDUDlambdaGroups; ++g)
      {
        energySum.dudlambdaEwald[g] += 2.0 * uIon * (rigidFrameworkCharge + netChargeAdsorbates) * netChargeDerivative[g];
      }
    }
  }

  return energySum;
}

// compute gradient
RunningEnergy Interactions::computeEwaldFourierGradient(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy, EwaldStructureFactor& trialEik,
    EwaldStructureFactor& fixedFrameworkStoredEik, const ForceField& forceField, const SimulationBox& simulationBox,
    const std::vector<Component>& components,
    [[maybe_unused]] const std::vector<std::size_t>& numberOfMoleculesPerComponent, std::span<const Atom> atomData,
    std::span<AtomDynamics> atomDynamics, double netChargeFramework, const std::optional<Framework>& framework,
    std::span<const Atom> frameworkAtoms, std::span<AtomDynamics> frameworkDynamics)
{
  double alpha = forceField.EwaldAlpha;
  double alpha_squared = alpha * alpha;
  std::size_t recip_integer_cutoff_squared = forceField.reciprocalIntegerCutOffSquared;
  double recip_cutoff_squared = forceField.reciprocalCutOffSquared;
  bool omitInterInteractions = forceField.omitInterInteractions;
  double3x3 inv_box = simulationBox.inverseCell;
  double3 ax = double3(inv_box.ax, inv_box.bx, inv_box.cx);
  double3 ay = double3(inv_box.ay, inv_box.by, inv_box.cy);
  double3 az = double3(inv_box.az, inv_box.bz, inv_box.cz);

  RunningEnergy energySum{};
  double singleIonFourierSum = 0.0;
  // The framework forces land in 'frameworkDynamics' when the caller gives one entry per framework atom. Without
  // (dcTST, legacy callers) the energies of a framework with mobile atoms are still complete: its forces go to a
  // scratch and are dropped, instead of its charges leaving the Fourier sum, the self term and the exclusion term.
  std::vector<AtomDynamics> scratchFrameworkDynamics;
  if (framework && framework->hasMobileAtoms() && frameworkDynamics.size() != frameworkAtoms.size())
  {
    scratchFrameworkDynamics.assign(frameworkAtoms.size(), AtomDynamics{});
    frameworkDynamics = scratchFrameworkDynamics;
  }

  if (!forceField.useCharge) return energySum;
  if (!forceField.usesEwaldFourier())
  {
    if (forceField.usesRealSpaceChargeCorrections() && !forceField.omitInterInteractions)
    {
      addRealSpaceSelfEnergy(energySum, forceField, atomData);

      // Intramolecular exclusion / completion of the shifted pair sum, including atomic gradients.
      addChargeExclusionGradient(energySum, forceField, simulationBox, components, atomData, atomDynamics);

      // Flexible-framework counterpart: the framework charges carry a self term and the bonded (1-2, 1-3, 1-4)
      // framework pairs excluded from the real-space pair sum need the shifted completion q_i q_j (V(r) - 1/r),
      // with the resulting force on the framework atoms. Mirrors the erf-based Ewald framework exclusion block.
      const bool liveFramework = framework && framework->hasMobileAtoms() && !frameworkAtoms.empty();
      if (liveFramework)
      {
        // the mobile framework atoms only (the lab-fixed ones are a constant, as in the Ewald live atoms)
        addRealSpaceSelfEnergy(energySum, forceField, frameworkAtoms.subspan(framework->numberOfFixedAtoms()));

        const double cutOffSquared = forceField.cutOffCoulomb * forceField.cutOffCoulomb;
        for (const std::array<std::size_t, 2>& pair : frameworkExcludedChargePairs(*framework))
        {
          const std::size_t i = pair[0];
          const std::size_t j = pair[1];
          double3 dr =
              simulationBox.applyPeriodicBoundaryConditions(frameworkAtoms[i].position - frameworkAtoms[j].position);
          const double rr = double3::dot(dr, dr);
          if (rr >= cutOffSquared) continue;
          const double r = std::sqrt(rr);

          const Potentials::CoulombRealSpaceFactors factors = Potentials::coulombRealSpaceCompletionFactors(forceField, r);
          const double chargeProduct = Units::CoulombicConversionFactor * frameworkAtoms[i].scalingCoulomb *
                                       frameworkAtoms[j].scalingCoulomb * frameworkAtoms[i].charge *
                                       frameworkAtoms[j].charge;

          energySum.ewald_exclusion += chargeProduct * factors.potential;

          const double gradientFactor = chargeProduct * factors.firstDerivativeFactor;
          const double3 gradient = gradientFactor * dr;
          // a lab-fixed atom carries no gradient, as in the pair, bonded and Fourier routines
          if (!framework->isFixedAtom(i)) frameworkDynamics[i].gradient += gradient;
          if (!framework->isFixedAtom(j)) frameworkDynamics[j].gradient -= gradient;
        }
      }
    }
    return energySum;
  }

  // Live Fourier hosts are mobile framework atoms only; lab-fixed atoms contribute via fixedFrameworkStoredEik.
  // When no Framework is passed (legacy callers), treat the host as fixed and use the precomputed eik.
  // When the framework is fully flexible, fixedFrameworkAtomCount is zero and the eik is omitted.
  const bool liveFramework = framework && framework->hasMobileAtoms() && !frameworkAtoms.empty();
  // 'omitInterInteractions' takes the molecule-molecule terms out by subtracting the whole live structure factor,
  // which with mobile framework atoms in it also took out their reciprocal host-guest and framework-framework terms
  // (and skipped their self and exclusion terms): the combination is refused rather than computed wrongly.
  if (liveFramework && forceField.omitInterInteractions)
  {
    throw std::logic_error(
        "'omitInterInteractions' is not supported with mobile (flexible or rigid-group) framework "
        "atoms in the Ewald sum");
  }
  const std::size_t fixedFrameworkAtomCount = framework ? framework->numberOfFixedAtoms() : 0;
  const std::size_t mobileFrameworkAtomCount = framework ? framework->numberOfMobileAtoms() : 0;
  const bool useFixedFrameworkEik = !liveFramework || fixedFrameworkAtomCount > 0;
  const std::size_t frameworkOffset = liveFramework ? mobileFrameworkAtomCount : 0;
  std::vector<Atom> liveAtoms;
  if (liveFramework)
  {
    liveAtoms.reserve(mobileFrameworkAtomCount + atomData.size());
    liveAtoms.insert(liveAtoms.end(),
                     frameworkAtoms.begin() + static_cast<std::ptrdiff_t>(fixedFrameworkAtomCount),
                     frameworkAtoms.end());
    liveAtoms.insert(liveAtoms.end(), atomData.begin(), atomData.end());
  }
  const std::span<const Atom> atoms = liveFramework ? std::span<const Atom>(liveAtoms) : atomData;
  const std::size_t numberOfAtoms = atoms.size();
  const auto addGradient = [&](std::size_t atom, const double3& gradient)
  {
    if (liveFramework && atom < frameworkOffset)
    {
      frameworkDynamics[fixedFrameworkAtomCount + atom].gradient += gradient;
    }
    else
    {
      atomDynamics[atom - frameworkOffset].gradient += gradient;
    }
  };

  std::size_t kx_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.x);
  std::size_t ky_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.y);
  std::size_t kz_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.z);

  std::make_signed_t<std::size_t> kx_max = static_cast<std::make_signed_t<std::size_t>>(kx_max_unsigned);
  std::make_signed_t<std::size_t> ky_max = static_cast<std::make_signed_t<std::size_t>>(ky_max_unsigned);
  std::make_signed_t<std::size_t> kz_max = static_cast<std::make_signed_t<std::size_t>>(kz_max_unsigned);

  std::size_t numberOfWaveVectors = (kx_max_unsigned + 1) * 2 * (ky_max_unsigned + 1) * 2 * (kz_max_unsigned + 1);
  trialEik.beginFill(numberOfWaveVectors);
  fixedFrameworkStoredEik.reserveWaveVectors(numberOfWaveVectors);

  Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, atoms, kx_max_unsigned, ky_max_unsigned, kz_max_unsigned, inv_box);

  std::size_t nvec = 0;
  double prefactor = Units::CoulombicConversionFactor * (2.0 * std::numbers::pi / simulationBox.volume);
  for (std::make_signed_t<std::size_t> kx = 0; kx <= kx_max; ++kx)
  {
    double3 kvec_x = 2.0 * std::numbers::pi * static_cast<double>(kx) * ax;

    // Only positive kx are used, the negative kx are taken into account by the factor of two
    double factor = (kx == 0) ? (1.0 * prefactor) : (2.0 * prefactor);

    for (std::make_signed_t<std::size_t> ky = -ky_max; ky <= ky_max; ++ky)
    {
      double3 kvec_y = 2.0 * std::numbers::pi * static_cast<double>(ky) * ay;

      // Precompute and store eik_x * eik_y outside the kz-loop
      Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, numberOfAtoms, kx, ky);

      for (std::make_signed_t<std::size_t> kz = -kz_max; kz <= kz_max; ++kz)
      {
        double3 kvec_z = 2.0 * std::numbers::pi * static_cast<double>(kz) * az;
        double3 rk = kvec_x + kvec_y + kvec_z;
        double rksq = rk.length_squared();

        // Ommit kvec==0
        std::size_t ksq = static_cast<std::size_t>(kx * kx + ky * ky + kz * kz);
        if ((ksq != 0uz) && (ksq <= recip_integer_cutoff_squared) && (rksq < recip_cutoff_squared))
        {
          std::pair<std::complex<double>, std::array<std::complex<double>, 4>> cksum;
          for (std::size_t i = 0; i != numberOfAtoms; ++i)
          {
            std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
            eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
            double charge = atoms[i].charge;
            double scaling = atoms[i].scalingCoulomb;
            std::uint8_t groupIdA = atoms[i].groupId;
            cksum.first += scaling * charge * (eik_xy[i] * eikz_temp);
            if (groupIdA != 0) cksum.second[groupIdA - 1] += charge * eik_xy[i] * eikz_temp;
          }

          std::pair<std::complex<double>, std::array<std::complex<double>, 4>> rigid{};
          if (useFixedFrameworkEik)
          {
            rigid = {fixedFrameworkStoredEik.sum[nvec], fixedFrameworkStoredEik.groups(nvec)};
          }

          std::pair<std::complex<double>, std::array<std::complex<double>, 4>> total;
          total.first = rigid.first + cksum.first;
          total.second = rigid.second + cksum.second;

          double temp = factor * std::exp((-0.25 / alpha_squared) * rksq) / rksq;
          singleIonFourierSum += temp;

          double rigidEnergy =
              temp * (rigid.first.real() * rigid.first.real() + rigid.first.imag() * rigid.first.imag());

          energySum.ewald_fourier +=
              temp * (total.first.real() * total.first.real() + total.first.imag() * total.first.imag()) - rigidEnergy;

          if (forceField.omitInterInteractions)
          {
            energySum.ewald_fourier -=
                temp * (cksum.first.real() * cksum.first.real() + cksum.first.imag() * cksum.first.imag());
          }

          addFourierDUdlambda(energySum, 2.0 * temp, total.first, total.second);
          addFourierDUdlambda(energySum, -2.0 * temp, rigid.first, rigid.second);

          if (forceField.omitInterInteractions)
          {
            // the adsorbate-adsorbate part of d|S|^2/dlambda goes with the energy term above; the gradient and
            // the stored structure factor are those of the rigid framework only (the convention of every
            // evaluation under 'omitInterInteractions')
            addFourierDUdlambda(energySum, -2.0 * temp, cksum.first, cksum.second);
            total.first -= cksum.first;
            total.second -= cksum.second;
          }

          for (std::size_t i = 0; i != numberOfAtoms; ++i)
          {
            std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
            eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
            std::complex<double> cki = eik_xy[i] * eikz_temp;
            double charge = atoms[i].charge;
            double scaling = atoms[i].scalingCoulomb;
            addGradient(i, -scaling * charge * 2.0 * temp *
                               (cki.imag() * total.first.real() - cki.real() * total.first.imag()) * rk);
          }

          trialEik.set(nvec, total.first, total.second);
          ++nvec;
        }
      }
    }
  }

  if (!omitInterInteractions)
  {
    // Subtract self-energy (of the molecule atoms and, for a live framework, its mobile atoms)
    addChargeSelfEnergy(energySum, forceField, atoms);

    // Subtract exclusion-energy of every molecule (the excluded intramolecular pairs only)
    addChargeExclusionGradient(energySum, forceField, simulationBox, components, atomData, atomDynamics);

    if (liveFramework)
    {
      for (const std::array<std::size_t, 2>& pair : frameworkExcludedChargePairs(*framework))
      {
        const std::size_t i = pair[0];
        const std::size_t j = pair[1];
        const double3 dr =
            simulationBox.applyPeriodicBoundaryConditions(frameworkAtoms[i].position - frameworkAtoms[j].position);
        const double rr = double3::dot(dr, dr);
        const double r = std::sqrt(rr);
        const double chargeProduct = Units::CoulombicConversionFactor * frameworkAtoms[i].scalingCoulomb *
                                     frameworkAtoms[j].scalingCoulomb * frameworkAtoms[i].charge *
                                     frameworkAtoms[j].charge;
        // erf(alpha r)/r and its derivative factor from the kernel that takes the series at small r: the closed
        // forms are 0/0 for two sites on top of each other, where the term is the finite 2 alpha/sqrt(pi)
        const Potentials::EwaldExclusionFactors exclusion = Potentials::ewaldExclusionFactors(alpha, 1.0, r);
        energySum.ewald_exclusion -= chargeProduct * exclusion.potential;
        const double f1 = -chargeProduct * exclusion.firstDerivativeFactor;
        const double3 gradient = f1 * dr;
        // a lab-fixed atom carries no gradient, as in the pair, bonded and Fourier routines
        if (!framework->isFixedAtom(i)) frameworkDynamics[i].gradient += gradient;
        if (!framework->isFixedAtom(j)) frameworkDynamics[j].gradient -= gradient;
      }
    }
  }

  // Net-charge correction: neutralizing background plus removal of the spurious interaction of the
  // net charge with its own periodic images; see Bogusz et al., J. Chem. Phys. 108, 7070 (1998).
  // The correction is independent of the atom positions, so it contributes no gradient.
  {
    double netChargeAdsorbates = 0.0;
    std::array<double, maximumNumberOfDUDlambdaGroups> netChargeDerivative{};
    for (std::size_t i = 0; i != atoms.size(); ++i)
    {
      netChargeAdsorbates += atoms[i].scalingCoulomb * atoms[i].charge;
      if (atoms[i].groupId != 0) netChargeDerivative[atoms[i].groupId - 1] += atoms[i].charge;
    }
    double rigidFrameworkCharge = 0.0;
    if (useFixedFrameworkEik)
    {
      if (!liveFramework)
      {
        rigidFrameworkCharge = netChargeFramework;
      }
      else
      {
        for (std::size_t i = 0; i < fixedFrameworkAtomCount; ++i)
        {
          rigidFrameworkCharge += frameworkAtoms[i].scalingCoulomb * frameworkAtoms[i].charge;
        }
      }
    }
    double uIon = -(singleIonFourierSum - Units::CoulombicConversionFactor * alpha / std::sqrt(std::numbers::pi));
    if (omitInterInteractions)
    {
      energySum.ewald_fourier += 2.0 * uIon * rigidFrameworkCharge * netChargeAdsorbates;
      for (std::size_t g = 0; g != maximumNumberOfDUDlambdaGroups; ++g)
      {
        energySum.dudlambdaEwald[g] += 2.0 * uIon * rigidFrameworkCharge * netChargeDerivative[g];
      }
    }
    else
    {
      energySum.ewald_fourier += uIon * (2.0 * rigidFrameworkCharge + netChargeAdsorbates) * netChargeAdsorbates;
      for (std::size_t g = 0; g != maximumNumberOfDUDlambdaGroups; ++g)
      {
        energySum.dudlambdaEwald[g] +=
            2.0 * uIon * (rigidFrameworkCharge + netChargeAdsorbates) * netChargeDerivative[g];
      }
    }
  }

  return energySum;
}

// Used in smart-MC
void Interactions::computeEwaldFourierGradientSingleMolecule(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    const EwaldStructureFactor& storedEik, const ForceField& forceField, const SimulationBox& simulationBox,
    std::span<const Atom> atoms, std::span<AtomDynamics> atomDynamics)
{
  if (!forceField.useCharge) return;
  if (!forceField.usesEwaldFourier()) return;

  std::size_t recip_integer_cutoff_squared = forceField.reciprocalIntegerCutOffSquared;
  double recip_cutoff_squared = forceField.reciprocalCutOffSquared;
  double3x3 inv_box = simulationBox.inverseCell;
  double3 ax = double3(inv_box.ax, inv_box.bx, inv_box.cx);
  double3 ay = double3(inv_box.ay, inv_box.by, inv_box.cy);
  double3 az = double3(inv_box.az, inv_box.bz, inv_box.cz);

  std::size_t numberOfAtoms = atoms.size();
  if (numberOfAtoms == 0) return;

  std::size_t kx_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.x);
  std::size_t ky_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.y);
  std::size_t kz_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.z);

  std::make_signed_t<std::size_t> kx_max = static_cast<std::make_signed_t<std::size_t>>(kx_max_unsigned);
  std::make_signed_t<std::size_t> ky_max = static_cast<std::make_signed_t<std::size_t>>(ky_max_unsigned);
  std::make_signed_t<std::size_t> kz_max = static_cast<std::make_signed_t<std::size_t>>(kz_max_unsigned);

  Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, atoms, kx_max_unsigned, ky_max_unsigned, kz_max_unsigned, inv_box);

  // Iterate over the exact same set/ordering of wave vectors used to build 'storedEik' so that the
  // nvec index selects the matching total structure factor S(k).
  // the per-wave-vector prefactors factor * exp(-k^2 / 4 alpha^2) / k^2 are cached per box
  const std::vector<double>& prefactors = reciprocalPrefactors(forceField, simulationBox).factors;
  std::size_t nvec = 0;
  for (std::make_signed_t<std::size_t> kx = 0; kx <= kx_max; ++kx)
  {
    double3 kvec_x = 2.0 * std::numbers::pi * static_cast<double>(kx) * ax;


    for (std::make_signed_t<std::size_t> ky = -ky_max; ky <= ky_max; ++ky)
    {
      double3 kvec_y = 2.0 * std::numbers::pi * static_cast<double>(ky) * ay;

      // Precompute and store eik_x * eik_y outside the kz-loop
      Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, numberOfAtoms, kx, ky);

      for (std::make_signed_t<std::size_t> kz = -kz_max; kz <= kz_max; ++kz)
      {
        double3 kvec_z = 2.0 * std::numbers::pi * static_cast<double>(kz) * az;
        double3 rk = kvec_x + kvec_y + kvec_z;
        double rksq = rk.length_squared();

        // Ommit kvec==0
        std::size_t ksq = static_cast<std::size_t>(kx * kx + ky * ky + kz * kz);
        if ((ksq != 0uz) && (ksq <= recip_integer_cutoff_squared) && (rksq < recip_cutoff_squared))
        {
          std::complex<double> total = storedEik.sum[nvec];
          const double temp = prefactors[nvec];

          for (std::size_t i = 0; i != numberOfAtoms; ++i)
          {
            std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
            eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
            std::complex<double> cki = eik_xy[i] * eikz_temp;
            double charge = atoms[i].charge;
            double scaling = atoms[i].scalingCoulomb;
            atomDynamics[i].gradient -=
                scaling * charge * 2.0 * temp * (cki.imag() * total.real() - cki.real() * total.imag()) * rk;
          }

          ++nvec;
        }
      }
    }
  }
}

RunningEnergy fourierSelfNetChargeDifference(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& storedEik, EwaldStructureFactor& trialEik, const ForceField& forceField,
    const SimulationBox& simulationBox, std::span<const Atom> newatoms, std::span<const Atom> oldatoms,
    double netCharge, const std::array<double, maximumNumberOfDUDlambdaGroups>& netChargeDerivativeExternal);

double Interactions::scaledNetChargeDifference(std::span<const Atom> newatoms, std::span<const Atom> oldatoms)
{
  double charge = 0.0;
  for (const Atom& atom : newatoms) charge += atom.scalingCoulomb * atom.charge;
  for (const Atom& atom : oldatoms) charge -= atom.scalingCoulomb * atom.charge;
  return charge;
}

RunningEnergy Interactions::energyDifferenceEwaldFourier(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& storedEik, EwaldStructureFactor& trialEik, const ForceField& forceField,
    const SimulationBox& simulationBox, std::span<const Component> components, std::span<const Atom> newatoms,
    std::span<const Atom> oldatoms, double netCharge,
    const std::array<double, maximumNumberOfDUDlambdaGroups>& netChargeDerivativeExternal)
{
  Raspa27Scope profile28("fn_Interactions_energyDifferenceEwaldFourier");
  RunningEnergy energy = fourierSelfNetChargeDifference(eik_x, eik_y, eik_z, eik_xy, storedEik, trialEik, forceField,
                                                        simulationBox, newatoms, oldatoms, netCharge,
                                                        netChargeDerivativeExternal);
  if (!forceField.useCharge) return energy;
  // the exclusions are not part of the energy under 'omitInterInteractions' (see computeEwaldFourierEnergy)
  if (forceField.omitInterInteractions) return energy;
  // Intramolecular exclusion difference: add the new configuration, remove the old one.
  addChargeExclusionEnergy(energy, forceField, simulationBox, components, newatoms, 1.0);
  addChargeExclusionEnergy(energy, forceField, simulationBox, components, oldatoms, -1.0);
  return energy;
}

// The Fourier sum (and the structure-factor update into 'trialEik'), the self energy, and the net-charge
// correction of energyDifferenceEwaldFourier: everything but the intramolecular exclusion, so that it can be
// evaluated for a subset of the atoms of a molecule (energyDifferenceEwaldFourierMovedAtoms).
RunningEnergy fourierSelfNetChargeDifference(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& storedEik, EwaldStructureFactor& trialEik, const ForceField& forceField,
    const SimulationBox& simulationBox, std::span<const Atom> newatoms, std::span<const Atom> oldatoms,
    double netCharge, const std::array<double, maximumNumberOfDUDlambdaGroups>& netChargeDerivativeExternal)
{
  RunningEnergy energy;
  double singleIonFourierSum = 0.0;

  if (!forceField.useCharge) return energy;
  if (!forceField.usesEwaldFourier())
  {
    if (!forceField.usesRealSpaceChargeCorrections()) return RunningEnergy{};
    return realSpaceSelfEnergyDifference(forceField, newatoms, oldatoms);
  }
  // Under 'omitInterInteractions' the energy is the cross term 2 Re[S_framework^* S_molecules] alone (the full
  // evaluations leave |S_molecules|^2, the self energy and the exclusions out), and the stored structure
  // factor holds the rigid framework only: the difference is 2 temp Re[S_framework^* dS] with dS the change of
  // the moved atoms, the stored sums do not change, and the self energy does not enter.
  const bool omitInterInteractions = forceField.omitInterInteractions;

  // An atom without charge enters no term below (the structure factor, the group sums, the self energy and the
  // net charge all carry q): the moved atoms are reduced to the charged ones, and a move of uncharged atoms alone
  // (methane in a charged framework, the uncharged beads of a flexible molecule) leaves the structure factor as it
  // is, without the phase-factor tables and the pass over the wave vectors.
  thread_local std::vector<Atom> chargedOldAtoms{};
  thread_local std::vector<Atom> chargedNewAtoms{};
  const auto uncharged = [](const Atom& atom) { return atom.charge == 0.0; };
  if (std::ranges::any_of(oldatoms, uncharged) || std::ranges::any_of(newatoms, uncharged))
  {
    chargedOldAtoms.clear();
    chargedNewAtoms.clear();
    for (const Atom& atom : oldatoms)
    {
      if (!uncharged(atom)) chargedOldAtoms.push_back(atom);
    }
    for (const Atom& atom : newatoms)
    {
      if (!uncharged(atom)) chargedNewAtoms.push_back(atom);
    }
    oldatoms = std::span<const Atom>(chargedOldAtoms);
    newatoms = std::span<const Atom>(chargedNewAtoms);
    if (oldatoms.empty() && newatoms.empty())
    {
      // the trial sums are the stored ones (an accepted move exchanges the two)
      if (&trialEik != &storedEik) trialEik = storedEik;
      return energy;
    }
  }

  double alpha = forceField.EwaldAlpha;
  double3x3 inv_box = simulationBox.inverseCell;
  std::size_t numberOfAtoms = newatoms.size() + oldatoms.size();

  std::size_t kx_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.x);
  std::size_t ky_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.y);
  std::size_t kz_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.z);

  std::make_signed_t<std::size_t> kx_max = static_cast<std::make_signed_t<std::size_t>>(kx_max_unsigned);
  std::make_signed_t<std::size_t> ky_max = static_cast<std::make_signed_t<std::size_t>>(ky_max_unsigned);

  std::size_t numberOfWaveVectors = (kx_max_unsigned + 1) * 2 * (ky_max_unsigned + 1) * 2 * (kz_max_unsigned + 1);
  storedEik.reserveWaveVectors(numberOfWaveVectors);
  // the chained moves pass 'trialEik' as both the stored and the trial sums: every entry is read before it is
  // written below, and the group sums of such a trial must stay readable
  trialEik.beginFill(numberOfWaveVectors, storedEik);

  Interactions::Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, oldatoms, newatoms, kx_max_unsigned, ky_max_unsigned,
                        kz_max_unsigned, inv_box);

  std::size_t nvec = 0;
  std::pair<std::complex<double>, std::array<std::complex<double>, 4>> cksum_old;
  std::pair<std::complex<double>, std::array<std::complex<double>, 4>> cksum_new;
  // the per-wave-vector prefactors factor * exp(-k^2 / 4 alpha^2) / k^2 (one exponential each), their sum (the
  // Fourier sum of a unit charge) and the kz range of every (kx, ky) row are cached per box
  const ReciprocalPrefactors& reciprocal = reciprocalPrefactors(forceField, simulationBox);
  const std::vector<double>& prefactors = reciprocal.factors;
  singleIonFourierSum = reciprocal.sumOfFactors;
  // without group-tagged atoms among the moved ones the group sums do not change: the structure-factor update
  // and the dU/dlambda terms reduce to the change of the plain sum
  const bool movedAtomsHaveGroups = std::ranges::any_of(oldatoms, [](const Atom& atom) { return atom.groupId != 0; }) ||
                                    std::ranges::any_of(newatoms, [](const Atom& atom) { return atom.groupId != 0; });
  // the signed charges of the moved atoms (old ones negative), folded into the eik_x * eik_y row of a (kx, ky)
  // pair so that the kz loop is one complex multiply-add per atom
  thread_local std::vector<double> signedCharges{};
  thread_local std::vector<std::complex<double>> chargedEikXY{};
  // The four sums A = sum xr zr, B = sum xi zi, C = sum xr zi, D = sum xi zr of a row per |kz| (x the charged
  // eik_x * eik_y, z the eik_z): both signs of kz follow from them, dS(+kz) = (A - B) + i (C + D) and
  // dS(-kz) = (A + B) + i (D - C), so one pass over the moved atoms serves two wave vectors.
  thread_local std::vector<std::array<double, 4>> rowPartialSums{};
  thread_local std::vector<std::uint8_t> rowPartialComputed{};
  if (!movedAtomsHaveGroups)
  {
    signedCharges.resize(numberOfAtoms);
    chargedEikXY.resize(numberOfAtoms);
    for (std::size_t i = 0; i != oldatoms.size(); ++i)
    {
      signedCharges[i] = -oldatoms[i].scalingCoulomb * oldatoms[i].charge;
    }
    for (std::size_t i = 0; i != newatoms.size(); ++i)
    {
      signedCharges[oldatoms.size() + i] = newatoms[i].scalingCoulomb * newatoms[i].charge;
    }
    // the group sums are unchanged by the move: the trial carries the stored ones (shared, not copied, while
    // no group-tagged atom exists at all)
    trialEik.hasGroupSums = storedEik.hasGroupSums;
    rowPartialSums.resize(kz_max_unsigned + 1);
    rowPartialComputed.resize(kz_max_unsigned + 1);
  }
  const bool storedHasGroups = storedEik.hasGroupSums;
  const std::complex<double>* __restrict storedSums = storedEik.sum.data();
  std::complex<double>* __restrict trialSums = trialEik.sum.data();
  std::size_t rowIndex = 0;
  for (std::make_signed_t<std::size_t> kx = 0; kx <= kx_max; ++kx)
  {
    for (std::make_signed_t<std::size_t> ky = -ky_max; ky <= ky_max; ++ky)
    {
      // the kz of this row inside the cut-offs; a row without any is passed over before its eik_x * eik_y
      const ReciprocalPrefactors::Row& row = reciprocal.rows[rowIndex++];
      if (row.kzFirst > row.kzLast) continue;

      // Precompute and store eik_x * eik_y outside the kz-loop
      Interactions::Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, numberOfAtoms, kx, ky);
      if (!movedAtomsHaveGroups)
      {
        for (std::size_t i = 0; i != numberOfAtoms; ++i) chargedEikXY[i] = signedCharges[i] * eik_xy[i];
        std::fill(rowPartialComputed.begin(), rowPartialComputed.end(), std::uint8_t{0});
      }

      for (std::make_signed_t<std::size_t> kz = row.kzFirst; kz <= row.kzLast; ++kz)
      {
        // Ommit kvec==0
        if (kx == 0 && ky == 0 && kz == 0) continue;

        if (!movedAtomsHaveGroups)
        {
          const std::size_t m = static_cast<std::size_t>(std::abs(kz));
          if (!rowPartialComputed[m])
          {
            const std::complex<double>* __restrict eikz = eik_z.data() + numberOfAtoms * m;
            double a = 0.0, b = 0.0, c = 0.0, d = 0.0;
            for (std::size_t i = 0; i != numberOfAtoms; ++i)
            {
              const double zr = eikz[i].real(), zi = eikz[i].imag();
              const double xr = chargedEikXY[i].real(), xi = chargedEikXY[i].imag();
              a += xr * zr;
              b += xi * zi;
              c += xr * zi;
              d += xi * zr;
            }
            rowPartialSums[m] = {a, b, c, d};
            rowPartialComputed[m] = 1;
          }
          const std::array<double, 4>& partial = rowPartialSums[m];
          const std::complex<double> delta = kz >= 0 ? std::complex<double>(partial[0] - partial[1], partial[2] + partial[3])
                                                     : std::complex<double>(partial[0] + partial[1], partial[3] - partial[2]);

          const double temp = prefactors[nvec];
          const std::complex<double> stored = storedSums[nvec];
          if (omitInterInteractions)
          {
            energy.ewald_fourier += 2.0 * temp * (stored.real() * delta.real() + stored.imag() * delta.imag());
            trialSums[nvec] = stored;
          }
          else
          {
            const std::complex<double> updated = stored + delta;
            energy.ewald_fourier += temp * (std::norm(updated) - std::norm(stored));
            trialSums[nvec] = updated;
          }
          if (storedHasGroups)
          {
            // 2 temp Re[(S_new - S_old) conj(dS)] with the unchanged group sums dS
            const GroupComplexSums& groupSums = storedEik.groupSums[nvec];
            for (std::size_t g = 0; g != groupSums.size(); ++g)
            {
              energy.dudlambdaEwald[g] +=
                  2.0 * temp * (delta.real() * groupSums[g].real() + delta.imag() * groupSums[g].imag());
            }
            trialEik.groupSums[nvec] = groupSums;
          }
          ++nvec;
          continue;
        }

        cksum_old = std::make_pair(std::complex<double>(0.0, 0.0), GroupComplexSums{});
        for (std::size_t i = 0; i != oldatoms.size(); ++i)
        {
          std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
          eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
          double charge = oldatoms[i].charge;
          double scaling = oldatoms[i].scalingCoulomb;
          std::uint8_t groupIdA = oldatoms[i].groupId;
          cksum_old.first += scaling * charge * (eik_xy[i] * eikz_temp);
          if (groupIdA != 0) cksum_old.second[groupIdA - 1] += charge * eik_xy[i] * eikz_temp;
        }

        cksum_new = std::make_pair(std::complex<double>(0.0, 0.0), GroupComplexSums{});
        for (std::size_t i = oldatoms.size(); i != oldatoms.size() + newatoms.size(); ++i)
        {
          std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
          eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
          double charge = newatoms[i - oldatoms.size()].charge;
          double scaling = newatoms[i - oldatoms.size()].scalingCoulomb;
          std::uint8_t groupIdA = newatoms[i - oldatoms.size()].groupId;
          cksum_new.first += scaling * charge * (eik_xy[i] * eikz_temp);
          if (groupIdA != 0) cksum_new.second[groupIdA - 1] += charge * eik_xy[i] * eikz_temp;
        }

        double temp = prefactors[nvec];

        const std::complex<double>& storedSum = storedEik.sum[nvec];
        const GroupComplexSums& storedGroups = storedEik.groups(nvec);
        if (omitInterInteractions)
        {
          const std::complex<double> delta = cksum_new.first - cksum_old.first;
          const GroupComplexSums deltaGroups = cksum_new.second - cksum_old.second;
          energy.ewald_fourier += 2.0 * temp * (storedSum.real() * delta.real() + storedSum.imag() * delta.imag());
          addFourierDUdlambda(energy, 2.0 * temp, storedSum, deltaGroups);
          addFourierDUdlambda(energy, 2.0 * temp, delta, storedGroups);
          trialEik.set(nvec, storedSum, storedGroups);
          ++nvec;
          continue;
        }
        const std::complex<double> updatedSum = storedSum + cksum_new.first - cksum_old.first;
        const GroupComplexSums updatedGroups = storedGroups + cksum_new.second - cksum_old.second;
        energy.ewald_fourier += temp * std::norm(updatedSum);
        energy.ewald_fourier -= temp * std::norm(storedSum);

        addFourierDUdlambda(energy, 2.0 * temp, updatedSum, updatedGroups);
        addFourierDUdlambda(energy, -2.0 * temp, storedSum, storedGroups);

        trialEik.set(nvec, updatedSum, updatedGroups);

        ++nvec;
      }
    }
  }

  // Subtract self-energy (not part of the energy under 'omitInterInteractions')
  double prefactor_self = Units::CoulombicConversionFactor * forceField.EwaldAlpha / std::sqrt(std::numbers::pi);
  for (std::size_t i = 0; i != oldatoms.size() && !omitInterInteractions; ++i)
  {
    double charge = oldatoms[i].charge;
    double scaling = oldatoms[i].scalingCoulomb;
    std::uint8_t groupIdA = oldatoms[i].groupId;
    energy.ewald_self += prefactor_self * scaling * charge * scaling * charge;
    if (groupIdA != 0) energy.dudlambdaEwald[groupIdA - 1] += 2.0 * prefactor_self * scaling * charge * charge;
  }
  for (std::size_t i = 0; i != newatoms.size() && !omitInterInteractions; ++i)
  {
    double charge = newatoms[i].charge;
    double scaling = newatoms[i].scalingCoulomb;
    std::uint8_t groupIdA = newatoms[i].groupId;
    energy.ewald_self -= prefactor_self * scaling * charge * scaling * charge;
    if (groupIdA != 0) energy.dudlambdaEwald[groupIdA - 1] -= 2.0 * prefactor_self * scaling * charge * charge;
  }

  addNetChargeCorrectionDifference(energy, singleIonFourierSum, alpha, netCharge, netChargeDerivativeExternal, newatoms,
                                   oldatoms, omitInterInteractions);

  return energy;
}

std::vector<std::size_t> Interactions::movedAtomIndices(std::span<const Atom> newMolecule,
                                                        std::span<const Atom> oldMolecule)
{
  std::vector<std::size_t> moved;
  const std::size_t common = std::min(newMolecule.size(), oldMolecule.size());
  for (std::size_t i = 0; i != common; ++i)
  {
    const double3& a = newMolecule[i].position;
    const double3& b = oldMolecule[i].position;
    if (a.x != b.x || a.y != b.y || a.z != b.z) moved.push_back(i);
  }
  for (std::size_t i = common; i != std::max(newMolecule.size(), oldMolecule.size()); ++i) moved.push_back(i);
  return moved;
}

RunningEnergy Interactions::energyDifferenceEwaldFourierMovedAtoms(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& storedEik, EwaldStructureFactor& trialEik, const ForceField& forceField,
    const SimulationBox& simulationBox, std::span<const Component> components, std::span<const Atom> newMolecule,
    std::span<const Atom> oldMolecule, std::span<const std::size_t> movedIndices, double netCharge,
    const std::array<double, maximumNumberOfDUDlambdaGroups>& netChargeDerivativeExternal)
{
  RunningEnergy energy;
  if (!forceField.useCharge) return energy;

  // Nothing moved: no change (the structure factor stays as stored). The caller's 'acceptEwaldMove' swaps
  // 'trialEik' with 'storedEik', so keep the two consistent.
  if (movedIndices.empty())
  {
    trialEik = storedEik;
    return energy;
  }

  // Everything moved, or no common indexing between the two spans: the general routine.
  if (newMolecule.size() != oldMolecule.size() || movedIndices.size() >= newMolecule.size())
  {
    return energyDifferenceEwaldFourier(eik_x, eik_y, eik_z, eik_xy, storedEik, trialEik, forceField, simulationBox,
                                        components, newMolecule, oldMolecule, netCharge, netChargeDerivativeExternal);
  }

  std::vector<Atom> movedNew;
  std::vector<Atom> movedOld;
  movedNew.reserve(movedIndices.size());
  movedOld.reserve(movedIndices.size());
  for (std::size_t index : movedIndices)
  {
    movedNew.push_back(newMolecule[index]);
    movedOld.push_back(oldMolecule[index]);
  }

  // Fourier sum (and the structure-factor update into 'trialEik'), self energy, and net-charge correction: all of
  // these only involve the moved atoms, because an unmoved atom contributes identically to the new and the old
  // configuration.
  energy = fourierSelfNetChargeDifference(eik_x, eik_y, eik_z, eik_xy, storedEik, trialEik, forceField, simulationBox,
                                          movedNew, movedOld, netCharge, netChargeDerivativeExternal);

  // The excluded intramolecular pairs with at least one moved atom: new configuration with sign +1, old
  // configuration with sign -1 (the convention of energyDifferenceEwaldFourier).
  if (forceField.omitInterInteractions ||
      (!forceField.usesEwaldFourier() && !forceField.usesRealSpaceChargeCorrections()))
  {
    return energy;
  }
  std::vector<bool> isMoved(newMolecule.size(), false);
  for (std::size_t index : movedIndices) isMoved[index] = true;
  forEachExcludedPair(components, newMolecule,
                      [&](std::size_t i, std::size_t j)
                      {
                        if (!isMoved[i] && !isMoved[j]) return;
                        addChargeExclusionPairEnergy(energy, forceField, simulationBox, newMolecule[i], newMolecule[j],
                                                     1.0);
                        addChargeExclusionPairEnergy(energy, forceField, simulationBox, oldMolecule[i], oldMolecule[j],
                                                     -1.0);
                      });
  return energy;
}

RunningEnergy Interactions::energyDifferenceEwaldFourier(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& fixedFrameworkStoredEik, EwaldStructureFactor& storedEik, EwaldStructureFactor& trialEik,
    const ForceField& forceField, const SimulationBox& simulationBox, std::span<const Component> components,
    std::span<double3> electricFieldNew, std::span<double3> electricFieldOld, std::span<const Atom> newatoms,
    std::span<const Atom> oldatoms, double netCharge,
    const std::array<double, maximumNumberOfDUDlambdaGroups>& netChargeDerivativeExternal)
{
  Raspa27Scope profile28("fn_Interactions_energyDifferenceEwaldFourier");
  RunningEnergy energy;
  double singleIonFourierSum = 0.0;

  if (!forceField.useCharge) return energy;
  if (!forceField.usesEwaldFourier())
  {
    if (!forceField.usesRealSpaceChargeCorrections()) return RunningEnergy{};
    RunningEnergy realSpaceEnergy = realSpaceSelfEnergyDifference(forceField, newatoms, oldatoms);
    if (!forceField.omitInterInteractions)
    {
      // Intramolecular exclusion difference: add the new configuration, remove the old one.
      addChargeExclusionEnergy(realSpaceEnergy, forceField, simulationBox, components, newatoms, 1.0);
      addChargeExclusionEnergy(realSpaceEnergy, forceField, simulationBox, components, oldatoms, -1.0);
    }
    return realSpaceEnergy;
  }

  double alpha = forceField.EwaldAlpha;
  std::size_t recip_integer_cutoff_squared = forceField.reciprocalIntegerCutOffSquared;
  double recip_cutoff_squared = forceField.reciprocalCutOffSquared;
  // see fourierSelfNetChargeDifference: under 'omitInterInteractions' the energy is the cross term with the rigid
  // framework alone, the stored sums do not change, and the self energy and the exclusions do not enter
  const bool omitInterInteractions = forceField.omitInterInteractions;
  double3x3 inv_box = simulationBox.inverseCell;
  double3 ax = double3(inv_box.ax, inv_box.bx, inv_box.cx);
  double3 ay = double3(inv_box.ay, inv_box.by, inv_box.cy);
  double3 az = double3(inv_box.az, inv_box.bz, inv_box.cz);
  std::size_t numberOfAtoms = newatoms.size() + oldatoms.size();

  std::size_t kx_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.x);
  std::size_t ky_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.y);
  std::size_t kz_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.z);

  std::make_signed_t<std::size_t> kx_max = static_cast<std::make_signed_t<std::size_t>>(kx_max_unsigned);
  std::make_signed_t<std::size_t> ky_max = static_cast<std::make_signed_t<std::size_t>>(ky_max_unsigned);
  std::make_signed_t<std::size_t> kz_max = static_cast<std::make_signed_t<std::size_t>>(kz_max_unsigned);

  std::size_t numberOfWaveVectors = (kx_max_unsigned + 1) * 2 * (ky_max_unsigned + 1) * 2 * (kz_max_unsigned + 1);
  storedEik.reserveWaveVectors(numberOfWaveVectors);
  trialEik.beginFill(numberOfWaveVectors, storedEik);
  fixedFrameworkStoredEik.reserveWaveVectors(numberOfWaveVectors);

  Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, oldatoms, newatoms, kx_max_unsigned, ky_max_unsigned,
                        kz_max_unsigned, inv_box);

  // the per-wave-vector prefactors factor * exp(-k^2 / 4 alpha^2) / k^2 are cached per box
  const std::vector<double>& prefactors = reciprocalPrefactors(forceField, simulationBox).factors;
  std::size_t nvec = 0;
  std::pair<std::complex<double>, std::array<std::complex<double>, 4>> cksum_old;
  std::pair<std::complex<double>, std::array<std::complex<double>, 4>> cksum_new;
  for (std::make_signed_t<std::size_t> kx = 0; kx <= kx_max; ++kx)
  {
    double3 kvec_x = 2.0 * std::numbers::pi * static_cast<double>(kx) * ax;


    for (std::make_signed_t<std::size_t> ky = -ky_max; ky <= ky_max; ++ky)
    {
      double3 kvec_y = 2.0 * std::numbers::pi * static_cast<double>(ky) * ay;

      // Precompute and store eik_x * eik_y outside the kz-loop
      Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, numberOfAtoms, kx, ky);

      for (std::make_signed_t<std::size_t> kz = -kz_max; kz <= kz_max; ++kz)
      {
        double3 kvec_z = 2.0 * std::numbers::pi * static_cast<double>(kz) * az;
        double3 rk = kvec_x + kvec_y + kvec_z;
        double rksq = rk.length_squared();

        // Ommit kvec==0
        std::size_t ksq = static_cast<std::size_t>(kx * kx + ky * ky + kz * kz);
        if ((ksq != 0uz) && (ksq <= recip_integer_cutoff_squared) && (rksq < recip_cutoff_squared))
        {
          const double temp = prefactors[nvec];

          const std::pair<std::complex<double>, std::array<std::complex<double>, 4>> rigid{
              fixedFrameworkStoredEik.sum[nvec], fixedFrameworkStoredEik.groups(nvec)};

          cksum_old = std::make_pair(std::complex<double>(0.0, 0.0), GroupComplexSums{});
          for (std::size_t i = 0; i != oldatoms.size(); ++i)
          {
            std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
            eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
            std::complex<double> cki = eik_xy[i] * eikz_temp;
            double charge = oldatoms[i].charge;
            double scaling = oldatoms[i].scalingCoulomb;
            std::uint8_t groupIdA = oldatoms[i].groupId;
            cksum_old.first += scaling * charge * (eik_xy[i] * eikz_temp);
            if (groupIdA != 0) cksum_old.second[groupIdA - 1] += charge * eik_xy[i] * eikz_temp;
            electricFieldOld[i] -=
                2.0 * temp * (cki.imag() * rigid.first.real() - cki.real() * rigid.first.imag()) * rk;
          }

          cksum_new = std::make_pair(std::complex<double>(0.0, 0.0), GroupComplexSums{});
          for (std::size_t i = oldatoms.size(); i != oldatoms.size() + newatoms.size(); ++i)
          {
            std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
            eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
            std::complex<double> cki = eik_xy[i] * eikz_temp;
            double charge = newatoms[i - oldatoms.size()].charge;
            double scaling = newatoms[i - oldatoms.size()].scalingCoulomb;
            std::uint8_t groupIdA = newatoms[i - oldatoms.size()].groupId;
            cksum_new.first += scaling * charge * (eik_xy[i] * eikz_temp);
            if (groupIdA != 0) cksum_new.second[groupIdA - 1] += charge * eik_xy[i] * eikz_temp;
            electricFieldNew[i - oldatoms.size()] +=
                2.0 * temp * (cki.imag() * rigid.first.real() - cki.real() * rigid.first.imag()) * rk;
          }

          singleIonFourierSum += temp;
          const std::complex<double>& storedSum = storedEik.sum[nvec];
          const GroupComplexSums& storedGroups = storedEik.groups(nvec);
          if (omitInterInteractions)
          {
            const std::complex<double> delta = cksum_new.first - cksum_old.first;
            const GroupComplexSums deltaGroups = cksum_new.second - cksum_old.second;
            energy.ewald_fourier += 2.0 * temp * (storedSum.real() * delta.real() + storedSum.imag() * delta.imag());
            addFourierDUdlambda(energy, 2.0 * temp, storedSum, deltaGroups);
            addFourierDUdlambda(energy, 2.0 * temp, delta, storedGroups);
            trialEik.set(nvec, storedSum, storedGroups);
            ++nvec;
            continue;
          }
          const std::complex<double> updatedSum = storedSum + cksum_new.first - cksum_old.first;
          const GroupComplexSums updatedGroups = storedGroups + cksum_new.second - cksum_old.second;
          energy.ewald_fourier += temp * std::norm(updatedSum);
          energy.ewald_fourier -= temp * std::norm(storedSum);

          addFourierDUdlambda(energy, 2.0 * temp, updatedSum, updatedGroups);
          addFourierDUdlambda(energy, -2.0 * temp, storedSum, storedGroups);

          trialEik.set(nvec, updatedSum, updatedGroups);

          ++nvec;
        }
      }
    }
  }

  if (!omitInterInteractions)
  {
    // Intramolecular exclusion difference (the excluded pairs only): add the new configuration, remove the old one.
    addChargeExclusionEnergy(energy, forceField, simulationBox, components, newatoms, 1.0);
    addChargeExclusionEnergy(energy, forceField, simulationBox, components, oldatoms, -1.0);
  }

  // Subtract self-energy (not part of the energy under 'omitInterInteractions')
  double prefactor_self = Units::CoulombicConversionFactor * forceField.EwaldAlpha / std::sqrt(std::numbers::pi);
  for (std::size_t i = 0; i != oldatoms.size() && !omitInterInteractions; ++i)
  {
    double charge = oldatoms[i].charge;
    double scaling = oldatoms[i].scalingCoulomb;
    std::uint8_t groupIdA = oldatoms[i].groupId;
    energy.ewald_self += prefactor_self * scaling * charge * scaling * charge;
    if (groupIdA != 0) energy.dudlambdaEwald[groupIdA - 1] += 2.0 * prefactor_self * scaling * charge * charge;
  }

  for (std::size_t i = 0; i != newatoms.size() && !omitInterInteractions; ++i)
  {
    double charge = newatoms[i].charge;
    double scaling = newatoms[i].scalingCoulomb;
    std::uint8_t groupIdA = newatoms[i].groupId;
    energy.ewald_self -= prefactor_self * scaling * charge * scaling * charge;
    if (groupIdA != 0) energy.dudlambdaEwald[groupIdA - 1] -= 2.0 * prefactor_self * scaling * charge * charge;
  }

  addNetChargeCorrectionDifference(energy, singleIonFourierSum, alpha, netCharge, netChargeDerivativeExternal, newatoms,
                                   oldatoms, omitInterInteractions);

  return energy;
}

// Used to compute the difference in electricField for a grown or retraced state
// Used in insertion_CBCMC and deletion_CBCMC

void Interactions::computeEwaldFourierElectricFieldDifference(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& fixedFrameworkStoredEik, EwaldStructureFactor& storedEik, EwaldStructureFactor& trialEik,
    const ForceField& forceField, const SimulationBox& simulationBox, std::span<double3> electricFieldNew,
    std::span<double3> electricFieldOld, std::span<const Atom> newatoms, std::span<const Atom> oldatoms)
{
  if (!forceField.useCharge) return;
  if (!forceField.usesEwaldFourier()) return;

  std::size_t recip_integer_cutoff_squared = forceField.reciprocalIntegerCutOffSquared;
  double recip_cutoff_squared = forceField.reciprocalCutOffSquared;
  // bool omitInterInteractions = forceField.omitInterInteractions;
  double3x3 inv_box = simulationBox.inverseCell;
  double3 ax = double3(inv_box.ax, inv_box.bx, inv_box.cx);
  double3 ay = double3(inv_box.ay, inv_box.by, inv_box.cy);
  double3 az = double3(inv_box.az, inv_box.bz, inv_box.cz);
  std::size_t numberOfAtoms = newatoms.size() + oldatoms.size();

  std::size_t kx_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.x);
  std::size_t ky_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.y);
  std::size_t kz_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.z);

  std::make_signed_t<std::size_t> kx_max = static_cast<std::make_signed_t<std::size_t>>(kx_max_unsigned);
  std::make_signed_t<std::size_t> ky_max = static_cast<std::make_signed_t<std::size_t>>(ky_max_unsigned);
  std::make_signed_t<std::size_t> kz_max = static_cast<std::make_signed_t<std::size_t>>(kz_max_unsigned);

  std::size_t numberOfWaveVectors = (kx_max_unsigned + 1) * 2 * (ky_max_unsigned + 1) * 2 * (kz_max_unsigned + 1);
  storedEik.reserveWaveVectors(numberOfWaveVectors);
  // the structure factors are only read here: the trial sums (which may hold the accepted state of a chained
  // move) are left as they are
  trialEik.reserveWaveVectors(numberOfWaveVectors);
  fixedFrameworkStoredEik.reserveWaveVectors(numberOfWaveVectors);

  Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, oldatoms, newatoms, kx_max_unsigned, ky_max_unsigned,
                        kz_max_unsigned, inv_box);

  // the per-wave-vector prefactors factor * exp(-k^2 / 4 alpha^2) / k^2 are cached per box
  const std::vector<double>& prefactors = reciprocalPrefactors(forceField, simulationBox).factors;
  std::size_t nvec = 0;
  std::pair<std::complex<double>, std::array<std::complex<double>, 4>> cksum_old;
  std::pair<std::complex<double>, std::array<std::complex<double>, 4>> cksum_new;
  for (std::make_signed_t<std::size_t> kx = 0; kx <= kx_max; ++kx)
  {
    double3 kvec_x = 2.0 * std::numbers::pi * static_cast<double>(kx) * ax;


    for (std::make_signed_t<std::size_t> ky = -ky_max; ky <= ky_max; ++ky)
    {
      double3 kvec_y = 2.0 * std::numbers::pi * static_cast<double>(ky) * ay;

      // Precompute and store eik_x * eik_y outside the kz-loop
      Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, numberOfAtoms, kx, ky);

      for (std::make_signed_t<std::size_t> kz = -kz_max; kz <= kz_max; ++kz)
      {
        double3 kvec_z = 2.0 * std::numbers::pi * static_cast<double>(kz) * az;
        double3 rk = kvec_x + kvec_y + kvec_z;
        double rksq = rk.length_squared();

        // Ommit kvec==0
        std::size_t ksq = static_cast<std::size_t>(kx * kx + ky * ky + kz * kz);
        if ((ksq != 0uz) && (ksq <= recip_integer_cutoff_squared) && (rksq < recip_cutoff_squared))
        {
          const double temp = prefactors[nvec];

          const std::pair<std::complex<double>, std::array<std::complex<double>, 4>> rigid{
              fixedFrameworkStoredEik.sum[nvec], fixedFrameworkStoredEik.groups(nvec)};

          cksum_old = std::make_pair(std::complex<double>(0.0, 0.0), GroupComplexSums{});
          for (std::size_t i = 0; i != oldatoms.size(); ++i)
          {
            std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
            eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
            std::complex<double> cki = eik_xy[i] * eikz_temp;
            electricFieldOld[i] -=
                2.0 * temp * (cki.imag() * rigid.first.real() - cki.real() * rigid.first.imag()) * rk;
          }

          cksum_new = std::make_pair(std::complex<double>(0.0, 0.0), GroupComplexSums{});
          for (std::size_t i = oldatoms.size(); i != oldatoms.size() + newatoms.size(); ++i)
          {
            std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
            eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
            std::complex<double> cki = eik_xy[i] * eikz_temp;
            electricFieldNew[i - oldatoms.size()] +=
                2.0 * temp * (cki.imag() * rigid.first.real() - cki.real() * rigid.first.imag()) * rk;
          }

          ++nvec;
        }
      }
    }
  }
}

void Interactions::acceptEwaldMove(const ForceField& forceField, EwaldStructureFactor& storedEik,
                                   EwaldStructureFactor& trialEik)
{
  Raspa27Scope profile28("fn_Interactions_acceptEwaldMove");
  if (!forceField.useCharge) return;
  if (!forceField.usesEwaldFourier()) return;

  // the trial arrays already hold the accepted sums: exchanging the two is the whole update
  using std::swap;
  swap(storedEik, trialEik);
}

std::pair<EnergyStatus, double3x3> Interactions::computeEwaldFourierEnergyStrainDerivative(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& fixedFrameworkStoredEik, [[maybe_unused]] EwaldStructureFactor& storedEik,
    const ForceField& forceField, const SimulationBox& simulationBox, const std::optional<Framework>& framework,
    const std::vector<Component>& components,
    [[maybe_unused]] const std::vector<std::size_t>& numberOfMoleculesPerComponent, std::span<const Atom> atomData,
    std::span<AtomDynamics> atomDynamics, double netChargeFramework, std::vector<double> netChargePerComponent,
    std::span<const Atom> frameworkAtoms, std::span<AtomDynamics> frameworkDynamics)
{
  double alpha = forceField.EwaldAlpha;
  double alpha_squared = alpha * alpha;
  double singleIonFourierSum = 0.0;
  // The framework forces land in 'frameworkDynamics' when the caller gives one entry per framework atom. Without
  // (dcTST, legacy callers) the energies of a framework with mobile atoms are still complete: its forces go to a
  // scratch and are dropped, instead of its charges leaving the Fourier sum, the self term and the exclusion term.
  std::vector<AtomDynamics> scratchFrameworkDynamics;
  if (framework && framework->hasMobileAtoms() && frameworkDynamics.size() != frameworkAtoms.size())
  {
    scratchFrameworkDynamics.assign(frameworkAtoms.size(), AtomDynamics{});
    frameworkDynamics = scratchFrameworkDynamics;
  }

  // Total net charge, used for the net-charge correction to the strain derivative. The framework charge is included
  // for its cross term with the other charges; the lab-fixed self term is removed again below.
  double netChargeTotal = netChargeFramework;
  for (double q : netChargePerComponent)
  {
    netChargeTotal += q;
  }
  double netChargeTotalSquared = netChargeTotal * netChargeTotal;
  std::size_t recip_integer_cutoff_squared = forceField.reciprocalIntegerCutOffSquared;
  double recip_cutoff_squared = forceField.reciprocalCutOffSquared;
  double3x3 inv_box = simulationBox.inverseCell;
  double3 ax = double3(inv_box.ax, inv_box.bx, inv_box.cx);
  double3 ay = double3(inv_box.ay, inv_box.by, inv_box.cy);
  double3 az = double3(inv_box.az, inv_box.bz, inv_box.cz);

  EnergyStatus energy(1, framework.has_value() ? 1uz : 0uz, components.size());
  double3x3 strainDerivative;

  // Finite-cutoff charge methods (Wolf, damped-shifted-force, modified-shifted-force, zero-dipole) have no
  // reciprocal-space contribution. Their real-space inter-molecular pair virial is accumulated in the
  // inter-molecular and framework-molecule strain routines. The remaining electrostatic bookkeeping handled
  // here is (i) the per-atom self-energy, which depends only on the charges, the damping and the fixed cutoff
  // and is therefore strain-independent, and (ii) the intra-molecular exclusion / completion of the shifted
  // pair sum, q_i q_j (V(r) - 1/r), which IS distance dependent and thus contributes to both the atomic
  // gradient and the strain derivative (mirroring the erf-based Ewald exclusion block below). Populating the
  // energy decomposition and the strain tensor keeps computeEwaldFourierEnergyStrainDerivative consistent with
  // the strain response of computeEwaldFourierEnergy for these methods.
  if (!forceField.usesEwaldFourier())
  {
    if (!forceField.usesRealSpaceChargeCorrections() || forceField.omitInterInteractions)
      return std::make_pair(energy, strainDerivative);

    // Self-energy (strain-independent).
    double selfPrefactor = Units::CoulombicConversionFactor * Potentials::coulombSelfEnergyPrefactor(forceField);
    for (std::size_t i = 0; i != atomData.size(); ++i)
    {
      double scaledCharge = atomData[i].scalingCoulomb * atomData[i].charge;
      std::size_t comp = static_cast<std::size_t>(atomData[i].componentId);
      energy.componentEnergy(comp, comp).CoulombicFourier +=
          EnergyDuDlambda(selfPrefactor * scaledCharge * scaledCharge, 0.0);
    }

    // Intra-molecular exclusion / completion q_i q_j (V(r) - 1/r) of the excluded pairs: energy, gradient and
    // strain derivative.
    addChargeExclusionStrainDerivative(energy, strainDerivative, forceField, simulationBox, components, atomData,
                                       atomDynamics);

    // The bonded pairs of a flexible framework are excluded as well (see computeEwaldFourierGradient).
    if (framework && framework->hasMobileAtoms() && !frameworkAtoms.empty())
    {
      addFrameworkChargeExclusionStrainDerivative(strainDerivative, forceField, simulationBox, *framework,
                                                  frameworkAtoms, frameworkDynamics);
    }

    return std::make_pair(energy, strainDerivative);
  }

  // Live Fourier hosts are mobile framework atoms; lab-fixed atoms stay in fixedFrameworkStoredEik.
  const bool liveFramework = framework && framework->hasMobileAtoms() && !frameworkAtoms.empty();
  // refused as in computeEwaldFourierEnergy: subtracting the whole live structure factor under 'omitInterInteractions'
  // takes out the reciprocal terms of the mobile framework atoms as well
  if (liveFramework && forceField.omitInterInteractions)
  {
    throw std::logic_error(
        "'omitInterInteractions' is not supported with mobile (flexible or rigid-group) framework "
        "atoms in the Ewald sum");
  }
  const std::size_t fixedFrameworkAtomCount = framework ? framework->numberOfFixedAtoms() : 0;
  const std::size_t mobileFrameworkAtomCount = framework ? framework->numberOfMobileAtoms() : 0;
  const bool useFixedFrameworkEik = !liveFramework || fixedFrameworkAtomCount > 0;
  std::vector<Atom> liveAtoms;
  if (liveFramework)
  {
    liveAtoms.reserve(mobileFrameworkAtomCount + atomData.size());
    liveAtoms.insert(liveAtoms.end(), frameworkAtoms.begin() + static_cast<std::ptrdiff_t>(fixedFrameworkAtomCount),
                     frameworkAtoms.end());
    liveAtoms.insert(liveAtoms.end(), atomData.begin(), atomData.end());
  }
  const std::span<const Atom> atoms = liveFramework ? std::span<const Atom>(liveAtoms) : atomData;
  const std::size_t numberOfAtoms = atoms.size();
  const std::size_t frameworkOffset = liveFramework ? mobileFrameworkAtomCount : 0;
  const auto addGradient = [&](std::size_t atom, const double3& gradient)
  {
    if (liveFramework && atom < frameworkOffset)
    {
      frameworkDynamics[fixedFrameworkAtomCount + atom].gradient += gradient;
    }
    else if (!atomDynamics.empty())
    {
      atomDynamics[atom - frameworkOffset].gradient += gradient;
    }
  };
  std::size_t numberOfComponents = components.size();

  // The energy that is differentiated below: lab-fixed charges have no energy among themselves, whether they are a
  // rigid framework or the fixed part of a mixed one, and without inter-molecular interactions only the lab-fixed
  // framework couples to the live charges.
  const bool omitInterInteractions = forceField.omitInterInteractions;
  double rigidFrameworkCharge = netChargeFramework;
  if (liveFramework)
  {
    rigidFrameworkCharge = 0.0;
    for (const Atom& atom : frameworkAtoms.first(fixedFrameworkAtomCount))
    {
      rigidFrameworkCharge += atom.scalingCoulomb * atom.charge;
    }
  }
  const double netChargeTerm = omitInterInteractions
                                   ? 2.0 * rigidFrameworkCharge * (netChargeTotal - rigidFrameworkCharge)
                                   : netChargeTotalSquared - rigidFrameworkCharge * rigidFrameworkCharge;

  std::size_t kx_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.x);
  std::size_t ky_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.y);
  std::size_t kz_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.z);

  std::make_signed_t<std::size_t> kx_max = static_cast<std::make_signed_t<std::size_t>>(kx_max_unsigned);
  std::make_signed_t<std::size_t> ky_max = static_cast<std::make_signed_t<std::size_t>>(ky_max_unsigned);
  std::make_signed_t<std::size_t> kz_max = static_cast<std::make_signed_t<std::size_t>>(kz_max_unsigned);

  std::size_t numberOfWaveVectors = (kx_max_unsigned + 1) * 2 * (ky_max_unsigned + 1) * 2 * (kz_max_unsigned + 1);
  fixedFrameworkStoredEik.reserveWaveVectors(numberOfWaveVectors);

  Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, atoms, kx_max_unsigned, ky_max_unsigned, kz_max_unsigned,
                        inv_box);

  std::size_t nvec = 0;
  double prefactor = Units::CoulombicConversionFactor * (2.0 * std::numbers::pi / simulationBox.volume);
  std::vector<std::complex<double>> cksum(numberOfComponents, std::complex<double>(0.0, 0.0));
  for (std::make_signed_t<std::size_t> kx = 0; kx <= kx_max; ++kx)
  {
    double3 kvec_x = 2.0 * std::numbers::pi * static_cast<double>(kx) * ax;

    // Only positive kx are used, the negative kx are taken into account by the factor of two
    double factor = (kx == 0) ? (1.0 * prefactor) : (2.0 * prefactor);

    for (std::make_signed_t<std::size_t> ky = -ky_max; ky <= ky_max; ++ky)
    {
      double3 kvec_y = 2.0 * std::numbers::pi * static_cast<double>(ky) * ay;

      // Precompute and store eik_x * eik_y outside the kz-loop
      Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, numberOfAtoms, kx, ky);

      for (std::make_signed_t<std::size_t> kz = -kz_max; kz <= kz_max; ++kz)
      {
        double3 kvec_z = 2.0 * std::numbers::pi * static_cast<double>(kz) * az;
        double3 rk = kvec_x + kvec_y + kvec_z;
        double rksq = rk.length_squared();

        // Ommit kvec==0
        std::size_t ksq = static_cast<std::size_t>(kx * kx + ky * ky + kz * kz);
        if ((ksq != 0uz) && (ksq <= recip_integer_cutoff_squared) && (rksq < recip_cutoff_squared))
        {
          double temp = factor * std::exp((-0.25 / alpha_squared) * rksq) / rksq;

          std::complex<double> test{0.0, 0.0};
          std::complex<double> mobileFrameworkSum{0.0, 0.0};
          std::fill(cksum.begin(), cksum.end(), std::complex<double>(0.0, 0.0));
          for (std::size_t i = 0; i != numberOfAtoms; ++i)
          {
            std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
            eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
            const double charge = atoms[i].charge;
            const double scaling = atoms[i].scalingCoulomb;
            const std::complex<double> contribution = scaling * charge * (eik_xy[i] * eikz_temp);
            test += contribution;
            if (i >= frameworkOffset)
            {
              const std::size_t comp = static_cast<std::size_t>(atoms[i].componentId);
              cksum[comp] += contribution;
            }
            else
            {
              mobileFrameworkSum += contribution;
            }
          }

          std::complex<double> rigidSum{};
          if (useFixedFrameworkEik) rigidSum = fixedFrameworkStoredEik.sum[nvec];
          test += rigidSum;

          const std::complex<double> frameworkSum = omitInterInteractions ? rigidSum : rigidSum + mobileFrameworkSum;
          for (std::size_t i = 0; i != numberOfComponents; ++i)
          {
            energy.frameworkComponentEnergy(0, i).CoulombicFourier += EnergyDuDlambda(
                2.0 * temp * (frameworkSum.real() * cksum[i].real() + frameworkSum.imag() * cksum[i].imag()), 0.0);
            if (omitInterInteractions) continue;
            for (std::size_t j = 0; j != numberOfComponents; ++j)
            {
              energy.componentEnergy(i, j).CoulombicFourier += EnergyDuDlambda(
                  temp * (cksum[i].real() * cksum[j].real() + cksum[i].imag() * cksum[j].imag()), 0.0);
            }
          }

          for (std::size_t i = 0; i != numberOfAtoms; ++i)
          {
            std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
            eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
            std::complex<double> cki = eik_xy[i] * eikz_temp;
            const double charge = atoms[i].charge;
            const double scaling = atoms[i].scalingCoulomb;

            const std::complex<double> field = omitInterInteractions ? rigidSum : test;
            addGradient(i, -(scaling * charge * 2.0 * temp * (cki.imag() * field.real() - cki.real() * field.imag()) *
                             (kvec_x + kvec_y + kvec_z)));
          }

          singleIonFourierSum += temp;

          // Include the net-charge correction in the strain derivative: per wave vector its energy
          // contribution is -temp * Q_total^2, with the same k- and volume-dependence as the
          // regular Fourier term (the correction's self part, alpha/sqrt(pi), is strain-independent).
          const double structureFactorTerm =
              omitInterInteractions ? std::norm(test) - std::norm(rigidSum) - std::norm(test - rigidSum)
                                    : std::norm(test) - std::norm(rigidSum);
          double currentEnergy = temp * (structureFactorTerm - netChargeTerm);
          double fac = 2.0 * (1.0 / rksq + 0.25 / (alpha * alpha)) * currentEnergy;
          strainDerivative.ax -= currentEnergy - fac * rk.x * rk.x;
          strainDerivative.bx -= -fac * rk.x * rk.y;
          strainDerivative.cx -= -fac * rk.x * rk.z;

          strainDerivative.ay -= -fac * rk.y * rk.x;
          strainDerivative.by -= currentEnergy - fac * rk.y * rk.y;
          strainDerivative.cy -= -fac * rk.y * rk.z;

          strainDerivative.az -= -fac * rk.z * rk.x;
          strainDerivative.bz -= -fac * rk.z * rk.y;
          strainDerivative.cz -= currentEnergy - fac * rk.z * rk.z;

          ++nvec;
        }
      }
    }
  }

  if (!omitInterInteractions)
  {
    // Subtract self-energy
    double prefactor_self = Units::CoulombicConversionFactor * forceField.EwaldAlpha / std::sqrt(std::numbers::pi);
    for (std::size_t i = 0; i != atomData.size(); ++i)
    {
      double charge = atomData[i].charge;
      double scaling = atomData[i].scalingCoulomb;
      std::size_t comp = static_cast<std::size_t>(atomData[i].componentId);
      energy.componentEnergy(comp, comp).CoulombicFourier -=
          EnergyDuDlambda(prefactor_self * scaling * charge * scaling * charge, 0.0);
    }

    // Subtract exclusion-energy (the excluded intramolecular pairs only), with gradient and strain derivative
    addChargeExclusionStrainDerivative(energy, strainDerivative, forceField, simulationBox, components, atomData,
                                       atomDynamics);

    // A live framework is part of the Fourier sum above, so its bonded (excluded) pairs need the same correction;
    // its self-energy is strain independent (and, like every framework-framework term, has no EnergyStatus entry).
    if (liveFramework)
    {
      addFrameworkChargeExclusionStrainDerivative(strainDerivative, forceField, simulationBox, *framework, frameworkAtoms,
                                                  frameworkDynamics);
    }
  }

  // Handle net-charges: neutralizing background plus removal of the spurious interaction of the
  // net charge with its own periodic images; see Bogusz et al., J. Chem. Phys. 108, 7070 (1998).
  // The single-ion energy is computed internally from the wave-vector sum so that it is always
  // consistent with the current simulation box.
  double uIon =
      -(singleIonFourierSum - Units::CoulombicConversionFactor * forceField.EwaldAlpha / std::sqrt(std::numbers::pi));
  for (std::size_t i = 0; i != components.size(); ++i)
  {
    energy.frameworkComponentEnergy(0, i).CoulombicFourier +=
        EnergyDuDlambda(2.0 * uIon * (omitInterInteractions ? rigidFrameworkCharge : netChargeFramework) *
                            netChargePerComponent[i],
                        0.0);
  }

  for (std::size_t i = 0; i != components.size() && !omitInterInteractions; ++i)
  {
    for (std::size_t j = 0; j != components.size(); ++j)
    {
      energy.componentEnergy(i, j).CoulombicFourier +=
          EnergyDuDlambda(uIon * netChargePerComponent[i] * netChargePerComponent[j], 0.0);
    }
  }

  return std::make_pair(energy, strainDerivative);
}

void Interactions::computeEwaldFourierElectrostaticPotential(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& fixedFrameworkStoredEik, std::span<double> electricPotentialMolecules,
    const ForceField& forceField, const SimulationBox& simulationBox, const std::vector<Component>& components,
    std::span<const Atom> moleculeAtomPositions, double netChargeFramework, const std::optional<Framework>& framework,
    std::span<const Atom> frameworkAtoms)
{
  // The potential at atom i is dU/d(s_i q_i) of the energy terms of computeEwaldFourierEnergy beyond the real-space
  // pair sums: the Fourier sum, the self term, the exclusions and the net-charge correction (Ewald), or the self
  // term and the exclusion completion of the shifted pair sum (Wolf, DSF, modified-shifted-force, zero-dipole).
  if (!forceField.useCharge) return;
  const bool omitInterInteractions = forceField.omitInterInteractions;

  // the potential of the excluded intramolecular pairs: the derivative of their exclusion energy
  auto addExclusionPotential = [&](double (*kernel)(const ForceField&, double, double, double))
  {
    forEachExcludedPair(components, moleculeAtomPositions,
                        [&](std::size_t i, std::size_t j)
                        {
                          const double3 dr =
                              excludedPairSeparation(moleculeAtomPositions[i], moleculeAtomPositions[j]);
                          const double rr = double3::dot(dr, dr);
                          // the kernel takes the product of the Coulomb scalings of the pair: the exclusion
                          // energy of a scaled pair is taken at r + delta (1 - scaling), and so is its potential
                          const double value =
                              Units::CoulombicConversionFactor *
                              kernel(forceField, rr, std::sqrt(rr),
                                     moleculeAtomPositions[i].scalingCoulomb * moleculeAtomPositions[j].scalingCoulomb);
                          electricPotentialMolecules[i] +=
                              moleculeAtomPositions[j].scalingCoulomb * moleculeAtomPositions[j].charge * value;
                          electricPotentialMolecules[j] +=
                              moleculeAtomPositions[i].scalingCoulomb * moleculeAtomPositions[i].charge * value;
                        });
  };

  if (!forceField.usesEwaldFourier())
  {
    if (!forceField.usesRealSpaceChargeCorrections() || omitInterInteractions) return;
    const double prefactorSelf = Units::CoulombicConversionFactor * Potentials::coulombSelfEnergyPrefactor(forceField);
    for (std::size_t i = 0; i != moleculeAtomPositions.size(); ++i)
    {
      electricPotentialMolecules[i] +=
          2.0 * prefactorSelf * moleculeAtomPositions[i].scalingCoulomb * moleculeAtomPositions[i].charge;
    }
    // completion of the shifted pair sum, V(r) - 1/r, inside the cutoff
    addExclusionPotential(
        [](const ForceField& field, double rr, double r, double)
        {
          if (rr >= field.cutOffCoulomb * field.cutOffCoulomb) return 0.0;
          return Potentials::coulombRealSpaceCompletionFactors(field, r).potential;
        });
    return;
  }

  double alpha = forceField.EwaldAlpha;
  double alpha_squared = alpha * alpha;
  std::size_t recip_integer_cutoff_squared = forceField.reciprocalIntegerCutOffSquared;
  double recip_cutoff_squared = forceField.reciprocalCutOffSquared;
  double3x3 inv_box = simulationBox.inverseCell;
  double3 ax = double3(inv_box.ax, inv_box.bx, inv_box.cx);
  double3 ay = double3(inv_box.ay, inv_box.by, inv_box.cy);
  double3 az = double3(inv_box.az, inv_box.bz, inv_box.cz);

  // The mobile framework atoms are live charges of the Fourier sum (as in computeEwaldFourierElectricField), the
  // lab-fixed ones enter through the stored structure factor; before, a flexible framework was left out entirely.
  const bool liveFramework = framework && framework->hasMobileAtoms() && !frameworkAtoms.empty();
  // refused as in computeEwaldFourierEnergy: subtracting the whole live structure factor under 'omitInterInteractions'
  // takes out the reciprocal terms of the mobile framework atoms as well
  if (liveFramework && forceField.omitInterInteractions)
  {
    throw std::logic_error(
        "'omitInterInteractions' is not supported with mobile (flexible or rigid-group) framework "
        "atoms in the Ewald sum");
  }
  const std::size_t fixedFrameworkAtomCount = liveFramework ? framework->numberOfFixedAtoms() : 0;
  const std::size_t frameworkOffset = liveFramework ? frameworkAtoms.size() - fixedFrameworkAtomCount : 0;
  std::vector<Atom> liveAtoms;
  double rigidFrameworkCharge = netChargeFramework;
  if (liveFramework)
  {
    liveAtoms.reserve(frameworkOffset + moleculeAtomPositions.size());
    liveAtoms.insert(liveAtoms.end(), frameworkAtoms.begin() + static_cast<std::ptrdiff_t>(fixedFrameworkAtomCount),
                     frameworkAtoms.end());
    liveAtoms.insert(liveAtoms.end(), moleculeAtomPositions.begin(), moleculeAtomPositions.end());
    rigidFrameworkCharge = 0.0;
    for (const Atom& atom : frameworkAtoms.first(fixedFrameworkAtomCount))
    {
      rigidFrameworkCharge += atom.scalingCoulomb * atom.charge;
    }
  }
  const std::span<const Atom> atoms =
      liveFramework ? std::span<const Atom>(liveAtoms) : std::span<const Atom>(moleculeAtomPositions);
  std::size_t numberOfAtoms = atoms.size();

  std::size_t kx_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.x);
  std::size_t ky_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.y);
  std::size_t kz_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.z);

  std::make_signed_t<std::size_t> kx_max = static_cast<std::make_signed_t<std::size_t>>(kx_max_unsigned);
  std::make_signed_t<std::size_t> ky_max = static_cast<std::make_signed_t<std::size_t>>(ky_max_unsigned);
  std::make_signed_t<std::size_t> kz_max = static_cast<std::make_signed_t<std::size_t>>(kz_max_unsigned);

  Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, atoms, kx_max_unsigned, ky_max_unsigned, kz_max_unsigned, inv_box);

  std::size_t nvec = 0;
  double singleIonFourierSum = 0.0;
  double prefactor = Units::CoulombicConversionFactor * (2.0 * std::numbers::pi / simulationBox.volume);
  for (std::make_signed_t<std::size_t> kx = 0; kx <= kx_max; ++kx)
  {
    // Only positive kx are used, the negative kx are taken into account by the factor of two
    double factor = (kx == 0) ? (1.0 * prefactor) : (2.0 * prefactor);
    double3 kvec_x = 2.0 * std::numbers::pi * static_cast<double>(kx) * ax;

    for (std::make_signed_t<std::size_t> ky = -ky_max; ky <= ky_max; ++ky)
    {
      double3 kvec_y = 2.0 * std::numbers::pi * static_cast<double>(ky) * ay;

      // Precompute and store eik_x * eik_y outside the kz-loop
      Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, numberOfAtoms, kx, ky);

      for (std::make_signed_t<std::size_t> kz = -kz_max; kz <= kz_max; ++kz)
      {
        double3 kvec_z = 2.0 * std::numbers::pi * static_cast<double>(kz) * az;
        double3 rk = kvec_x + kvec_y + kvec_z;
        double rksq = rk.length_squared();

        // Ommit kvec==0
        std::size_t ksq = static_cast<std::size_t>(kx * kx + ky * ky + kz * kz);
        if ((ksq != 0uz) && (ksq <= recip_integer_cutoff_squared) && (rksq < recip_cutoff_squared))
        {
          double temp = factor * std::exp((-0.25 / alpha_squared) * rksq) / rksq;
          singleIonFourierSum += temp;

          std::complex<double> liveSum{};
          std::complex<double> mobileFrameworkSum{};
          for (std::size_t i = 0; i != numberOfAtoms; ++i)
          {
            std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
            eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
            const std::complex<double> term = atoms[i].scalingCoulomb * atoms[i].charge * (eik_xy[i] * eikz_temp);
            liveSum += term;
            if (i < frameworkOffset) mobileFrameworkSum += term;
          }

          // the lab-fixed framework atoms (none stored: no fixed framework, or not yet precomputed)
          const std::complex<double> rigid =
              nvec < fixedFrameworkStoredEik.sum.size() ? fixedFrameworkStoredEik.sum[nvec] : std::complex<double>{};
          // under 'omitInterInteractions' the molecules feel the framework only
          const std::complex<double> total = omitInterInteractions ? rigid + mobileFrameworkSum : rigid + liveSum;

          for (std::size_t i = frameworkOffset; i != numberOfAtoms; ++i)
          {
            std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
            eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
            std::complex<double> cki = eik_xy[i] * eikz_temp;
            electricPotentialMolecules[i - frameworkOffset] +=
                2.0 * temp * (cki.real() * total.real() + cki.imag() * total.imag());
          }

          ++nvec;
        }
      }
    }
  }

  if (!omitInterInteractions)
  {
    // Subtract self-energy
    double prefactor_self = Units::CoulombicConversionFactor * forceField.EwaldAlpha / std::sqrt(std::numbers::pi);
    for (std::size_t i = 0; i != moleculeAtomPositions.size(); ++i)
    {
      double charge = moleculeAtomPositions[i].charge;
      double scaling = moleculeAtomPositions[i].scalingCoulomb;
      electricPotentialMolecules[i] -= 2.0 * prefactor_self * scaling * charge;
    }

    // Subtract the exclusion potential of the excluded intramolecular pairs
    // (the kernel of the exclusion energy: the offset form of a scaled pair, and the series at small r, where
    // erf(alpha r)/r is 0/0 in closed form)
    addExclusionPotential(
        [](const ForceField& field, double, double r, double scalingTotal)
        { return -Potentials::ewaldExclusionFactors(field.EwaldAlpha, scalingTotal, r).potential; });
  }

  // The net-charge correction (neutralizing background and the net charge's own images, Bogusz et al.) is
  // u_ion (2 Q_fixed + Q_live) Q_live, or 2 u_ion Q_fixed Q_live under 'omitInterInteractions': its potential at a
  // live atom is 2 u_ion (Q_fixed + Q_live), or 2 u_ion Q_fixed.
  double netChargeLive = 0.0;
  for (const Atom& atom : atoms) netChargeLive += atom.scalingCoulomb * atom.charge;
  const double uIon = -(singleIonFourierSum - Units::CoulombicConversionFactor * alpha / std::sqrt(std::numbers::pi));
  const double background =
      2.0 * uIon * (omitInterInteractions ? rigidFrameworkCharge : rigidFrameworkCharge + netChargeLive);
  for (std::size_t i = 0; i != moleculeAtomPositions.size(); ++i) electricPotentialMolecules[i] += background;
}

RunningEnergy Interactions::computeEwaldFourierElectricField(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& fixedFrameworkStoredEik, EwaldStructureFactor& storedEik, const ForceField& forceField,
    const SimulationBox& simulationBox, std::span<double3> electricFieldMolecules,
    const std::vector<Component>& components,
    [[maybe_unused]] const std::vector<std::size_t>& numberOfMoleculesPerComponent,
    std::span<Atom> moleculeAtomPositions, double netChargeFramework, const std::optional<Framework>& framework,
    std::span<const Atom> frameworkAtoms)
{
  double alpha = forceField.EwaldAlpha;
  double alpha_squared = alpha * alpha;
  std::size_t recip_integer_cutoff_squared = forceField.reciprocalIntegerCutOffSquared;
  double recip_cutoff_squared = forceField.reciprocalCutOffSquared;
  bool omitInterInteractions = forceField.omitInterInteractions;
  double3x3 inv_box = simulationBox.inverseCell;
  double3 ax = double3(inv_box.ax, inv_box.bx, inv_box.cx);
  double3 ay = double3(inv_box.ay, inv_box.by, inv_box.cy);
  double3 az = double3(inv_box.az, inv_box.bz, inv_box.cz);
  RunningEnergy energySum{};
  double singleIonFourierSum = 0.0;

  // The energy terms mirror 'computeEwaldFourierEnergy' exactly (this function is its replacement when the
  // polarization field is needed as well), so that the total energy does not depend on which of the two is used.
  if (!forceField.useCharge) return energySum;
  if (!forceField.usesEwaldFourier())
  {
    if (forceField.usesRealSpaceChargeCorrections() && !forceField.omitInterInteractions)
    {
      addRealSpaceSelfEnergy(energySum, forceField, moleculeAtomPositions);
      // Intramolecular exclusion / completion of the shifted pair sum (see addChargeExclusionEnergy).
      addChargeExclusionEnergy(energySum, forceField, simulationBox, components, moleculeAtomPositions);
      // the mobile framework atoms as in computeEwaldFourierEnergy (left out here, the energy with polarization
      // differed from the energy without it by their self term and their excluded pairs)
      if (framework && framework->hasMobileAtoms() && !frameworkAtoms.empty())
      {
        addRealSpaceSelfEnergy(energySum, forceField, frameworkAtoms.subspan(framework->numberOfFixedAtoms()));
        addFrameworkChargeExclusionEnergy(energySum, forceField, simulationBox, *framework, frameworkAtoms);
      }
    }
    return energySum;
  }

  // Live Fourier hosts are the mobile framework atoms, as in computeEwaldFourierEnergy (which this function replaces
  // when the field is needed); lab-fixed atoms contribute through fixedFrameworkStoredEik.
  const bool liveFramework = framework && framework->hasMobileAtoms() && !frameworkAtoms.empty();
  // refused as in computeEwaldFourierEnergy: subtracting the whole live structure factor under 'omitInterInteractions'
  // takes out the reciprocal terms of the mobile framework atoms as well
  if (liveFramework && forceField.omitInterInteractions)
  {
    throw std::logic_error(
        "'omitInterInteractions' is not supported with mobile (flexible or rigid-group) framework "
        "atoms in the Ewald sum");
  }
  const std::size_t fixedFrameworkAtomCount = liveFramework ? framework->numberOfFixedAtoms() : 0;
  const std::size_t frameworkOffset = liveFramework ? frameworkAtoms.size() - fixedFrameworkAtomCount : 0;
  const bool useFixedFrameworkEik = !liveFramework || fixedFrameworkAtomCount > 0;
  std::vector<Atom> liveAtoms;
  double rigidFrameworkCharge = netChargeFramework;
  if (liveFramework)
  {
    liveAtoms.reserve(frameworkOffset + moleculeAtomPositions.size());
    liveAtoms.insert(liveAtoms.end(), frameworkAtoms.begin() + static_cast<std::ptrdiff_t>(fixedFrameworkAtomCount),
                     frameworkAtoms.end());
    liveAtoms.insert(liveAtoms.end(), moleculeAtomPositions.begin(), moleculeAtomPositions.end());
    rigidFrameworkCharge = 0.0;
    for (const Atom& atom : frameworkAtoms.first(fixedFrameworkAtomCount))
    {
      rigidFrameworkCharge += atom.scalingCoulomb * atom.charge;
    }
  }
  const std::span<const Atom> atoms =
      liveFramework ? std::span<const Atom>(liveAtoms) : std::span<const Atom>(moleculeAtomPositions);
  std::size_t numberOfAtoms = atoms.size();

  std::size_t kx_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.x);
  std::size_t ky_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.y);
  std::size_t kz_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.z);

  std::make_signed_t<std::size_t> kx_max = static_cast<std::make_signed_t<std::size_t>>(kx_max_unsigned);
  std::make_signed_t<std::size_t> ky_max = static_cast<std::make_signed_t<std::size_t>>(ky_max_unsigned);
  std::make_signed_t<std::size_t> kz_max = static_cast<std::make_signed_t<std::size_t>>(kz_max_unsigned);

  std::size_t numberOfWaveVectors = (kx_max_unsigned + 1) * 2 * (ky_max_unsigned + 1) * 2 * (kz_max_unsigned + 1);
  storedEik.beginFill(numberOfWaveVectors);
  fixedFrameworkStoredEik.reserveWaveVectors(numberOfWaveVectors);

  Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, atoms, kx_max_unsigned, ky_max_unsigned, kz_max_unsigned, inv_box);

  std::size_t nvec = 0;
  double prefactor = Units::CoulombicConversionFactor * (2.0 * std::numbers::pi / simulationBox.volume);
  for (std::make_signed_t<std::size_t> kx = 0; kx <= kx_max; ++kx)
  {
    double3 kvec_x = 2.0 * std::numbers::pi * static_cast<double>(kx) * ax;

    // Only positive kx are used, the negative kx are taken into account by the factor of two
    double factor = (kx == 0) ? (1.0 * prefactor) : (2.0 * prefactor);

    for (std::make_signed_t<std::size_t> ky = -ky_max; ky <= ky_max; ++ky)
    {
      double3 kvec_y = 2.0 * std::numbers::pi * static_cast<double>(ky) * ay;

      // Precompute and store eik_x * eik_y outside the kz-loop
      Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, numberOfAtoms, kx, ky);

      for (std::make_signed_t<std::size_t> kz = -kz_max; kz <= kz_max; ++kz)
      {
        double3 kvec_z = 2.0 * std::numbers::pi * static_cast<double>(kz) * az;
        double3 rk = kvec_x + kvec_y + kvec_z;
        double rksq = rk.length_squared();

        // Ommit kvec==0
        std::size_t ksq = static_cast<std::size_t>(kx * kx + ky * ky + kz * kz);
        if ((ksq != 0uz) && (ksq <= recip_integer_cutoff_squared) && (rksq < recip_cutoff_squared))
        {
          double temp = factor * std::exp((-0.25 / alpha_squared) * rksq) / rksq;
          singleIonFourierSum += temp;

          std::pair<std::complex<double>, std::array<std::complex<double>, 4>> cksum;
          // the structure factor of the mobile framework atoms: a host of the field, like the lab-fixed ones
          std::complex<double> mobileFrameworkSum{};
          for (std::size_t i = 0; i != numberOfAtoms; ++i)
          {
            std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
            eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
            double charge = atoms[i].charge;
            double scaling = atoms[i].scalingCoulomb;
            std::uint8_t groupIdA = atoms[i].groupId;
            const std::complex<double> term = scaling * charge * (eik_xy[i] * eikz_temp);
            cksum.first += term;
            if (i < frameworkOffset) mobileFrameworkSum += term;
            if (groupIdA != 0) cksum.second[groupIdA - 1] += charge * eik_xy[i] * eikz_temp;
          }

          std::pair<std::complex<double>, std::array<std::complex<double>, 4>> rigid{};
          if (useFixedFrameworkEik)
          {
            rigid = {fixedFrameworkStoredEik.sum[nvec], fixedFrameworkStoredEik.groups(nvec)};
          }

          std::pair<std::complex<double>, std::array<std::complex<double>, 4>> total = rigid;
          // if (!omitInterInteractions || !omitInterPolarization)
          //{
          total.first += cksum.first;
          total.second += cksum.second;
          //}

          energySum.ewald_fourier +=
              temp * (total.first.real() * total.first.real() + total.first.imag() * total.first.imag());

          energySum.ewald_fourier -=
              temp * (rigid.first.real() * rigid.first.real() + rigid.first.imag() * rigid.first.imag());

          if (omitInterInteractions)
          {
            energySum.ewald_fourier -=
                temp * (cksum.first.real() * cksum.first.real() + cksum.first.imag() * cksum.first.imag());
          }

          addFourierDUdlambda(energySum, 2.0 * temp, total.first, total.second);
          addFourierDUdlambda(energySum, -2.0 * temp, rigid.first, rigid.second);
          if (omitInterInteractions) addFourierDUdlambda(energySum, -2.0 * temp, cksum.first, cksum.second);

          // the field at the molecule atoms from the framework hosts (lab-fixed through the stored factor, mobile
          // through their live sum); the molecule atoms are the live atoms after the mobile framework atoms
          const std::complex<double> hostSum = rigid.first + mobileFrameworkSum;
          for (std::size_t i = frameworkOffset; i != numberOfAtoms; ++i)
          {
            std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
            eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
            std::complex<double> cki = eik_xy[i] * eikz_temp;

            electricFieldMolecules[i - frameworkOffset] +=
                2.0 * temp * (cki.imag() * hostSum.real() - cki.real() * hostSum.imag()) * rk;
          }

          // under 'omitInterInteractions' the stored structure factor holds the rigid framework only
          if (omitInterInteractions)
          {
            storedEik.set(nvec, rigid.first, rigid.second);
          }
          else
          {
            storedEik.set(nvec, total.first, total.second);
          }
          ++nvec;
        }
      }
    }
  }

  if (!omitInterInteractions)
  {
    // Subtract self-energy
    double prefactor_self = Units::CoulombicConversionFactor * forceField.EwaldAlpha / std::sqrt(std::numbers::pi);
    for (std::size_t i = 0; i != atoms.size(); ++i)
    {
      double charge = atoms[i].charge;
      double scaling = atoms[i].scalingCoulomb;
      std::uint8_t groupIdA = atoms[i].groupId;
      energySum.ewald_self -= prefactor_self * scaling * charge * scaling * charge;
      if (groupIdA != 0) energySum.dudlambdaEwald[groupIdA - 1] -= 2.0 * prefactor_self * scaling * charge * charge;
    }

    // Subtract exclusion-energy (the excluded intramolecular pairs only).
    //
    // NOTE: the intra-molecular Ewald reciprocal-space exclusion does NOT contribute to the polarization electric
    // field in this model. The reciprocal field is built solely from the (fixed) framework structure factor, so
    // there is no intra-molecular reciprocal term to exclude. Adsorbate-adsorbate polarization is handled entirely
    // in real space by computeInterMolecularElectricField / -Difference (different molecules only). Adding the Bt1
    // term here would make the stored field inconsistent with the incremental Monte-Carlo moves and introduce
    // energy drift. The exclusion energy itself is still accounted for here.
    addChargeExclusionEnergy(energySum, forceField, simulationBox, components, moleculeAtomPositions);
    if (liveFramework)
      addFrameworkChargeExclusionEnergy(energySum, forceField, simulationBox, *framework, frameworkAtoms);
  }

  // Net-charge correction: neutralizing background plus removal of the spurious interaction of the
  // net charge with its own periodic images; see Bogusz et al., J. Chem. Phys. 108, 7070 (1998).
  // The framework-framework part is excluded, consistent with the subtraction of the rigid-framework
  // Fourier energy above (same expression as in 'computeEwaldFourierEnergy').
  {
    double netChargeAdsorbates = 0.0;
    std::array<double, maximumNumberOfDUDlambdaGroups> netChargeDerivative{};
    for (std::size_t i = 0; i != atoms.size(); ++i)
    {
      netChargeAdsorbates += atoms[i].scalingCoulomb * atoms[i].charge;
      if (atoms[i].groupId != 0) netChargeDerivative[atoms[i].groupId - 1] += atoms[i].charge;
    }
    double uIon = -(singleIonFourierSum - Units::CoulombicConversionFactor * alpha / std::sqrt(std::numbers::pi));
    if (omitInterInteractions)
    {
      energySum.ewald_fourier += 2.0 * uIon * rigidFrameworkCharge * netChargeAdsorbates;
      for (std::size_t g = 0; g != maximumNumberOfDUDlambdaGroups; ++g)
      {
        energySum.dudlambdaEwald[g] += 2.0 * uIon * rigidFrameworkCharge * netChargeDerivative[g];
      }
    }
    else
    {
      energySum.ewald_fourier += uIon * (2.0 * rigidFrameworkCharge + netChargeAdsorbates) * netChargeAdsorbates;
      for (std::size_t g = 0; g != maximumNumberOfDUDlambdaGroups; ++g)
      {
        energySum.dudlambdaEwald[g] +=
            2.0 * uIon * (rigidFrameworkCharge + netChargeAdsorbates) * netChargeDerivative[g];
      }
    }
  }

  return energySum;
}

void Interactions::computeEwaldFourierChargeEquilibrationPotentialMatrix(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    const SimulationBox& simulationBox, std::span<const Atom> atoms, std::span<double> potentialMatrix)
{
  const std::size_t numberOfAtoms = atoms.size();
  const double volume = simulationBox.volume;
  const double3x3 inv_box = simulationBox.inverseCell;
  const double3 ax = double3(inv_box.ax, inv_box.bx, inv_box.cx);
  const double3 ay = double3(inv_box.ay, inv_box.by, inv_box.cy);
  const double3 az = double3(inv_box.az, inv_box.bz, inv_box.cz);

  // Derive the Ewald parameters from the box using the same formulas as
  // ForceField::initializeEwaldParameters. The force-field Ewald parameters can not be used here,
  // because charge equilibration runs during CIF-reading, before they are initialized.
  const double3 perpendicularWidths = simulationBox.perpendicularWidths();
  const double cutOff = 0.5 * std::min({perpendicularWidths.x, perpendicularWidths.y, perpendicularWidths.z});
  const double eps = 1.0e-8;
  const double tol = std::sqrt(std::abs(std::log(eps * cutOff)));
  const double alpha = std::sqrt(std::abs(std::log(eps * cutOff * tol))) / cutOff;
  const double tol1 = std::sqrt(-std::log(eps * cutOff * (2.0 * tol * alpha) * (2.0 * tol * alpha)));

  // The wave vectors kept are those inside the sphere |k| <= 2 alpha tol1, where the Gaussian factor has fallen to
  // eps. The index of a wave vector along axis i is k.a_i / 2 pi, so the indices to visit run up to
  // |a_i| alpha tol1 / pi: the length of the lattice vector, not the perpendicular width (dual to real space, where
  // the width bounds the images). The widths, and a sphere in index space in place of the physical one, left out
  // wave vectors along the skewed directions of non-orthorhombic cells (a hexagonal cell lost those beyond 78% of
  // the cutoff) and visited needless ones in elongated orthorhombic cells.
  const double reciprocalCutOffSquared = (2.0 * alpha * tol1) * (2.0 * alpha * tol1);
  const double3x3 box = simulationBox.cell;
  const std::size_t kx_max_unsigned =
      static_cast<std::size_t>(std::rint(0.25 + box[0].length() * alpha * tol1 / std::numbers::pi));
  const std::size_t ky_max_unsigned =
      static_cast<std::size_t>(std::rint(0.25 + box[1].length() * alpha * tol1 / std::numbers::pi));
  const std::size_t kz_max_unsigned =
      static_cast<std::size_t>(std::rint(0.25 + box[2].length() * alpha * tol1 / std::numbers::pi));

  const std::make_signed_t<std::size_t> kx_max = static_cast<std::make_signed_t<std::size_t>>(kx_max_unsigned);
  const std::make_signed_t<std::size_t> ky_max = static_cast<std::make_signed_t<std::size_t>>(ky_max_unsigned);
  const std::make_signed_t<std::size_t> kz_max = static_cast<std::make_signed_t<std::size_t>>(kz_max_unsigned);

  std::fill(potentialMatrix.begin(), potentialMatrix.end(), 0.0);

  // Real-space part: minimum-image erfc(alpha * r) / r; the cutoff equals half the smallest
  // perpendicular width, so the minimum image is the only image that contributes.
  for (std::size_t i = 0; i != numberOfAtoms; ++i)
  {
    for (std::size_t j = i + 1; j != numberOfAtoms; ++j)
    {
      double3 dr = atoms[i].position - atoms[j].position;
      dr = simulationBox.applyPeriodicBoundaryConditions(dr);
      // (two sites on one point, the alternatives of a disordered position: held off zero, the entry is very large
      // rather than the infinity that made every charge NaN)
      double r = std::max(std::sqrt(double3::dot(dr, dr)), 1.0e-8);
      potentialMatrix[i * numberOfAtoms + j] += std::erfc(alpha * r) / r;
    }
  }

  Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, atoms, kx_max_unsigned, ky_max_unsigned, kz_max_unsigned, inv_box);

  // Fourier part: for every wave vector the contribution to the matrix,
  // prefactor * cos(k.(r_i - r_j)) = prefactor * Re(e^{ik.r_i} conj(e^{ik.r_j})),
  // is accumulated as a symmetric rank-2 update using the per-atom phases.
  std::vector<std::complex<double>> phase(numberOfAtoms);
  for (std::make_signed_t<std::size_t> kx = 0; kx <= kx_max; ++kx)
  {
    double3 kvec_x = 2.0 * std::numbers::pi * static_cast<double>(kx) * ax;

    // Only positive kx are used, the negative kx are taken into account by the factor of two
    double factor = (kx == 0) ? 1.0 : 2.0;

    for (std::make_signed_t<std::size_t> ky = -ky_max; ky <= ky_max; ++ky)
    {
      double3 kvec_y = 2.0 * std::numbers::pi * static_cast<double>(ky) * ay;

      // Precompute and store eik_x * eik_y outside the kz-loop
      Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, numberOfAtoms, kx, ky);

      for (std::make_signed_t<std::size_t> kz = -kz_max; kz <= kz_max; ++kz)
      {
        double3 kvec_z = 2.0 * std::numbers::pi * static_cast<double>(kz) * az;
        double rksq = (kvec_x + kvec_y + kvec_z).length_squared();

        // omit k = 0 and the wave vectors beyond the physical cutoff
        if ((kx != 0 || ky != 0 || kz != 0) && (rksq <= reciprocalCutOffSquared))
        {
          for (std::size_t i = 0; i != numberOfAtoms; ++i)
          {
            std::complex<double> eikz_temp = eik_z[i + numberOfAtoms * static_cast<std::size_t>(std::abs(kz))];
            eikz_temp.imag(kz >= 0 ? eikz_temp.imag() : -eikz_temp.imag());
            phase[i] = eik_xy[i] * eikz_temp;
          }

          double prefactor =
              factor * (4.0 * std::numbers::pi / volume) * std::exp((-0.25 / (alpha * alpha)) * rksq) / rksq;

          for (std::size_t i = 0; i != numberOfAtoms; ++i)
          {
            const double re_i = prefactor * phase[i].real();
            const double im_i = prefactor * phase[i].imag();
            double* row = &potentialMatrix[i * numberOfAtoms];
            for (std::size_t j = i; j != numberOfAtoms; ++j)
            {
              row[j] += re_i * phase[j].real() + im_i * phase[j].imag();
            }
          }
        }
      }
    }
  }

  // Self-energy of the Gaussian screening charge and the neutralizing-background correction,
  // which together make the matrix independent of the choice of alpha.
  const double background = std::numbers::pi / (alpha * alpha * volume);
  for (std::size_t i = 0; i != numberOfAtoms; ++i)
  {
    for (std::size_t j = i; j != numberOfAtoms; ++j)
    {
      potentialMatrix[i * numberOfAtoms + j] -= background;
    }
    potentialMatrix[i * numberOfAtoms + i] -= 2.0 * alpha / std::sqrt(std::numbers::pi);
  }

  // Mirror the upper triangle into the lower triangle
  for (std::size_t i = 0; i != numberOfAtoms; ++i)
  {
    for (std::size_t j = i + 1; j != numberOfAtoms; ++j)
    {
      potentialMatrix[j * numberOfAtoms + i] = potentialMatrix[i * numberOfAtoms + j];
    }
  }
}
