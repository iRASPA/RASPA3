module;
#include "../raspa27_profile.hpp"

#ifdef BLAS_ILP64
using BlasInt = long long;
#else
using BlasInt = int;
#endif
extern "C" void dgemm_(const char*, const char*, const BlasInt*, const BlasInt*, const BlasInt*, const double*,
                       const double*, const BlasInt*, const double*, const BlasInt*, const double*, double*,
                       const BlasInt*);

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
import framework_pairs;
import component;
import intra_molecular_exclusions;
import coulomb_potential;
import bond_potential;
import bend_potential;
import forcefield;
import interactions_polarization_energy;
import interactions_ewald_kvector;
import simd_lanes;
import interactions_bond_dipole;
import interactions_direct_polarization;
import interactions_mutual_polarization;
import interactions_pair_kernel;

#include "field_profile.inc"

namespace BD = Interactions::BondDipoles;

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

  struct FieldRow
  {
    int kx, ky;
    std::size_t wave;
    Row bounds;
    auto depth() const { return std::max(-bounds.kzFirst, bounds.kzLast); }
  };

  // Only blocked field projection uses this order. The permanent sums stay
  // in wave order. Short rows share a BLAS panel with other short rows.
  // At fixed geometry the field of a tagged group is linear in its coupling.
  // Cache only the most recent response, on demand, with the grid it belongs to.
  struct GroupResponse
  {
    std::vector<std::complex<double>> sources;
    std::vector<double3> positions, field;
  };
  mutable GroupResponse response;

  // After acceptance the reverse drift's induced spectrum is also the next
  // forward drift's spectrum. Verify all sources before reusing it, including
  // after rejection, a different move, a restart or a worker changing systems.
  struct InducedSpectrum
  {
    std::vector<BD::Site> probes;
    std::vector<std::complex<double>> sums;

    bool matches(std::span<const BD::Site> sites) const
    {
      return std::ranges::equal(probes, sites, [](const auto& a, const auto& b)
      {
        return a.position == b.position && a.moment == b.moment && a.scaling == b.scaling;
      });
    }
  };
  mutable InducedSpectrum inducedSpectrum;
  mutable std::vector<FieldRow> projectionRows;

  const auto& fieldRows() const
  {
    if (projectionRows.empty())
    {
      std::size_t row = 0, wave = 0;
      for (int kx = 0; kx <= numberOfWaveVectors.x; ++kx)
        for (int ky = -numberOfWaveVectors.y; ky <= numberOfWaveVectors.y; ++ky)
        {
          const auto bounds = rows[row++];
          if (bounds.kzFirst > bounds.kzLast) continue;
          projectionRows.push_back({kx, ky, wave, bounds});
          wave += static_cast<std::size_t>(bounds.kzLast - bounds.kzFirst + 1) - (!kx && !ky);
        }
      std::stable_sort(projectionRows.begin(), projectionRows.end(),
                       [](const FieldRow& a, const FieldRow& b) { return a.depth() > b.depth(); });
    }
    return projectionRows;
  }

  bool used{false};
  double3x3 inverseCell{};
  double volume{0.0};
  double alpha{0.0};
  double coulombFactor{0.0};
  int3 numberOfWaveVectors{};
  double reciprocalCutOffSquared{0.0};
  std::size_t reciprocalIntegerCutOffSquared{0};
  std::vector<double> factors;
  double sumOfFactors{0.0};  ///< The Fourier sum of a single unit charge (the net-charge correction).
  std::vector<Row> rows;     ///< Per (kx, ky) in loop order: kx = 0..kxMax outer, ky = -kyMax..kyMax inner.

  [[nodiscard]] bool matches(const ForceField& forceField, const SimulationBox& simulationBox) const
  {
    return used && coulombFactor == Units::CoulombicConversionFactor && simulationBox.inverseCell == inverseCell && simulationBox.volume == volume &&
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
    coulombFactor = Units::CoulombicConversionFactor;
    numberOfWaveVectors = forceField.numberOfWaveVectors;
    reciprocalCutOffSquared = forceField.reciprocalCutOffSquared;
    reciprocalIntegerCutOffSquared = forceField.reciprocalIntegerCutOffSquared;
    factors.clear();
    sumOfFactors = 0.0;
    rows.clear();
    projectionRows.clear();
    response.positions.clear();
    inducedSpectrum.probes.clear();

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

  // Replay the same compact row intervals for the permanent and induced passes. The
  // second pass needs the completed field, but no list of individual wave vectors.
  template <typename BeginRow, typename Visit>
  void forEachWave(BeginRow beginRow, Visit visit) const
  {
    const double3 ax(inverseCell.ax, inverseCell.bx, inverseCell.cx);
    const double3 ay(inverseCell.ay, inverseCell.by, inverseCell.cy);
    const double3 az(inverseCell.az, inverseCell.bz, inverseCell.cz);
    std::size_t row = 0, wave = 0;
    for (std::ptrdiff_t kx = 0; kx <= numberOfWaveVectors.x; ++kx)
    {
      const auto x = 2.0 * std::numbers::pi * static_cast<double>(kx) * ax;
      for (std::ptrdiff_t ky = -numberOfWaveVectors.y; ky <= numberOfWaveVectors.y; ++ky)
      {
        const auto [first, last] = rows[row++];
        if (first > last) continue;
        beginRow(kx, ky);
        const auto xy = x + 2.0 * std::numbers::pi * static_cast<double>(ky) * ay;
        for (auto kz = first; kz <= last; ++kz)
        {
          if (kx == 0 && ky == 0 && kz == 0) continue;
          visit(wave, kz, xy + 2.0 * std::numbers::pi * static_cast<double>(kz) * az, factors[wave]);
          ++wave;
        }
      }
    }
  }
};

struct PrefactorCache
{
  std::array<ReciprocalPrefactors, 4> entries{};
  std::size_t next{};
};
thread_local PrefactorCache prefactorCache;

const ReciprocalPrefactors& reciprocalPrefactors(const ForceField& forceField, const SimulationBox& simulationBox)
{
  auto& [cache, next] = prefactorCache;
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

// Blocked field gathers use real columns directly. X and Y have adjacent real and
// imaginary columns. Z omits sin(0) so its layout is exactly the left BLAS operand.
// Two rolling tiles retain the last probes for the next field update.
struct ProbePhases
{
  static constexpr std::size_t tile = 1024;
  std::vector<double> x, y, z;
  std::vector<double3> positions;
  double3x3 inverse{};
  int3 limits{};
  std::size_t stride{};

  void prepare(std::span<const Atom> atoms, std::span<const Atom> extra, const double3x3& inv, int3 max)
  {
    const auto count = atoms.size() + extra.size();
    if (count > stride || !(limits == max) || !(inverse == inv))
    {
      // A few spare slots avoid rebuilding the entire table for a swap.
      const auto width = (count + 31) / 32 * 32;
      x.resize(width * (2 * static_cast<std::size_t>(max.x) + 2));
      y.resize(width * (2 * static_cast<std::size_t>(max.y) + 2));
      z.resize(width * (2 * static_cast<std::size_t>(max.z) + 1));
      stride = width;
      limits = max;
      inverse = inv;
      positions.clear();
    }
    const auto previous = positions.size();
    positions.resize(count);
    for (std::size_t i = 0; i < count; ++i)
    {
      const auto& position = i < atoms.size() ? atoms[i].position : extra[i - atoms.size()].position;
      // Coordinates, rather than ids or pointer identity, cover rejected moves,
      // slot permutations and a different walker scheduled on this worker.
      if (i < previous && positions[i] == position) continue;
      positions[i] = position;
      const double3 phase = 2.0 * std::numbers::pi * (inv * position);
      const auto axis = [&](double* column, double angle, int limit, bool omitZeroSine)
      {
        column[0] = 1.0;
        if (!omitZeroSine) column[stride] = 0.0;
        if (!limit) return;
        const double c = std::cos(angle), t = std::sin(angle);
        double re = c, im = t;
        column += (omitZeroSine ? 1 : 2) * stride;
        for (int k = 1; k <= limit; ++k)
        {
          column[0] = re;
          column[stride] = im;
          if (k == limit) break;
          column += 2 * stride;
          const double next = re * c - im * t;
          im = im * c + re * t;
          re = next;
        }
      };
      axis(x.data() + i, phase.x, max.x, false);
      axis(y.data() + i, phase.y, max.y, false);
      axis(z.data() + i, phase.z, max.z, true);
    }
  }
};

using RowSum = std::array<double, 4>;
struct Coefficients
{
  RowSum cosine, sine;
};
struct SiteGradient
{
  double3 center{}, moment{};
};

// Release worker storage at a run boundary without changing accepted or trial sums.
struct ReciprocalScratch
{
  FourierStructureFactorSums sums;
  std::array<ProbePhases, 2> probes;
  bool reverseTiles{};
  std::vector<Coefficients> coefficients;
  std::vector<double> matrix, product, projection;
  std::vector<std::complex<double>> x, y, z, xy;
  BD::Fourier table, trial;
  std::vector<Atom> atoms, chargedOldAtoms, chargedNewAtoms, movedNew, movedOld;
  std::vector<double3> field, values;
  std::vector<double3x3> jacobian;
  std::vector<SiteGradient> derivatives;
  std::vector<BD::Site> combined;
  std::vector<AtomDynamics> frameworkDynamics;
  std::vector<double> signedCharges;
  std::vector<std::complex<double>> chargedEikXY, componentSums;
  std::vector<RowSum> rowPartialSums;
  std::vector<std::uint8_t> isMoved;
};
thread_local ReciprocalScratch reciprocalWork;

void addChargeSelfEnergy(RunningEnergy& energy, std::span<const Atom> atoms, double prefactor)
{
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

void addRealSpaceSelfEnergy(RunningEnergy& energy, const ForceField& forceField, std::span<const Atom> atoms,
                            double sign = 1.0)
{
  const double prefactor = sign * Units::CoulombicConversionFactor * Potentials::coulombSelfEnergyPrefactor(forceField);
  addChargeSelfEnergy(energy, atoms, prefactor);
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

// Energy and pressure evaluations use the same excluded pairs, gradient and
// virial. Only their bookkeeping differs (running totals or component matrix).
template <typename Energy>
void addChargeExclusionGradient(Energy& energy, const ForceField& forceField, std::span<const Component> components,
                                std::span<const Atom> atoms, std::span<AtomDynamics> dynamics,
                                double3x3* strainDerivative = nullptr)
{
  if (!forceField.useCharge) return;
  if (!forceField.usesEwaldFourier() && !forceField.usesRealSpaceChargeCorrections()) return;
  forEachExcludedPair(components, atoms, [&](std::size_t i, std::size_t j)
  {
    const auto& a = atoms[i];
    const auto& b = atoms[j];
    const double3 dr = excludedPairSeparation(a, b);
    const auto term = chargeExclusionPairTerm(forceField, a, b, double3::dot(dr, dr), 1.0);
    if (!term.active) return;
    if constexpr (std::is_same_v<Energy, RunningEnergy>)
    {
      energy.ewald_exclusion += term.energy;
      energy.addDudlambdaEwald(a.groupId, b.groupId, a.scalingCoulomb, b.scalingCoulomb, term.dUdlambda);
    }
    else
    {
      const auto component = static_cast<std::size_t>(a.componentId);
      energy.componentEnergy(component, component).CoulombicFourier += EnergyDuDlambda(term.energy, 0.0);
    }
    const auto f = term.firstDerivativeFactor * dr;
    dynamics[i].gradient += f;
    dynamics[j].gradient -= f;
    if (strainDerivative) Interactions::accumulateStrainDerivative(*strainDerivative, f, dr);
  });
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
  // The shortest image, as in forEachFrameworkPair: the bonded partner that the pair sum leaves out or scales.
  // Rounding the fractional separation gives another image beyond half the smallest width of a skewed cell.
  const double rangeSquared = simulationBox.minimumImageRangeSquared();
  for (const auto& pair : Interactions::frameworkChargePairs(framework))
  {
    const std::size_t i = pair[0];
    const std::size_t j = pair[1];
    const double3 dr =
        simulationBox.shortestImage(frameworkAtoms[i].position - frameworkAtoms[j].position, rangeSquared);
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

    Interactions::accumulateStrainDerivative(strainDerivative, f, dr);
  }
}

// The energy of the same exclusion corrections, for the routines without gradients.
void addFrameworkChargeExclusionEnergy(RunningEnergy& energy, const ForceField& forceField,
                                       const SimulationBox& simulationBox, const Framework& framework,
                                       std::span<const Atom> frameworkAtoms)
{
  // The shortest image, as in forEachFrameworkPair: the bonded partner that the pair sum leaves out or scales.
  // Rounding the fractional separation gives another image beyond half the smallest width of a skewed cell.
  const double rangeSquared = simulationBox.minimumImageRangeSquared();
  for (const auto& pair : Interactions::frameworkChargePairs(framework))
  {
    const double3 dr = simulationBox.shortestImage(
        frameworkAtoms[pair[0]].position - frameworkAtoms[pair[1]].position, rangeSquared);
    const ExclusionPairTerm term =
        chargeExclusionPairTerm(forceField, frameworkAtoms[pair[0]], frameworkAtoms[pair[1]], double3::dot(dr, dr), 1.0);
    if (term.active) energy.ewald_exclusion += term.energy;
  }
}
}  // namespace

std::set<std::array<std::size_t, 2>> Interactions::frameworkExcludedChargePairs(const Framework& framework)
{
  std::set<std::array<std::size_t, 2>> result;
  for (const auto& [i, j] : frameworkChargePairs(framework)) result.insert(result.end(), {i, j});
  return result;
}

void Interactions::addChargeSelfEnergy(RunningEnergy& energy, const ForceField& forceField, std::span<const Atom> atoms)
{
  if (!forceField.useCharge || forceField.omitInterInteractions) return;
  if (forceField.usesEwaldFourier())
  {
    const double prefactor_self = Interactions::ewaldChargeSelfPrefactor(forceField.EwaldAlpha);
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
                                                            const SimulationBox&,
                                                            std::span<const Component> components,
                                                            std::span<const Atom> moleculeAtoms,
                                                            std::span<AtomDynamics> moleculeDynamics,
                                                            double3x3* strainDerivative)
{
  addChargeExclusionGradient(energy, forceField, components, moleculeAtoms, moleculeDynamics, strainDerivative);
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
    const ForceField& forceField, const SimulationBox&, const std::vector<Component>& components,
    [[maybe_unused]] const std::vector<std::size_t>& numberOfMoleculesPerComponent, std::span<const Atom> atomData,
    std::span<AtomDynamics> atomDynamics)
{
  RunningEnergy energy{};
  if (!forceField.useCharge || forceField.omitInterInteractions) return energy;
  if (!forceField.usesEwaldFourier() && !forceField.usesRealSpaceChargeCorrections()) return energy;

  addChargeSelfEnergy(energy, forceField, atomData);
  addChargeExclusionGradient(energy, forceField, components, atomData, atomDynamics);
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

  double uIon = Interactions::ewaldIonCorrection(alpha, singleIonFourierSum);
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
  // This is called for every system, whatever its charge method. A force field without the Fourier part has no
  // such energy, and it may have wave vectors next to an alpha of nought (the cut-off methods without damping,
  // as the LAMMPS reader writes them for 'coul/wolf 0.0'): the sum below then divides by that alpha, and by the
  // volume of a box that has none. Every other entry point of the Fourier part asks this first.
  if (!forceField.usesEwaldFourier() || !(forceField.EwaldAlpha > 0.0) || !(simulationBox.volume > 0.0)) return 0.0;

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
                                               std::span<const Atom> rigidFrameworkAtoms,
                                               std::span<const BondDipoleSite> fixedDipoles)
{
  if (!forceField.useCharge || !forceField.usesEwaldFourier()) return;

  const auto& cache = reciprocalPrefactors(forceField, simulationBox);
  fixedFrameworkStoredEik.beginFill(cache.factors.size());
  if (rigidFrameworkAtoms.empty() && fixedDipoles.empty())
  {
    std::ranges::fill(fixedFrameworkStoredEik.sum, std::complex<double>{});
    return;
  }

  const auto& inv_box = simulationBox.inverseCell;
  const auto numberOfAtoms = rigidFrameworkAtoms.size();
  std::size_t kx_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.x);
  std::size_t ky_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.y);
  std::size_t kz_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.z);

  Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, rigidFrameworkAtoms, kx_max_unsigned, ky_max_unsigned,
                        kz_max_unsigned, inv_box);

  // Fold fixed dipoles into the same cached sum as the framework charges once per cell.
  BD::Fourier dipoles;
  if (!fixedDipoles.empty())
  {
    dipoles.sites.assign(fixedDipoles.begin(), fixedDipoles.end());
    dipoles.prepare(forceField, inv_box);
  }
  cache.forEachWave(
      [&](std::ptrdiff_t kx, std::ptrdiff_t ky)
      {
        Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, numberOfAtoms, kx, ky);
        if (!fixedDipoles.empty()) dipoles.beginRow(kx, ky);
      },
      [&](std::size_t nvec, std::ptrdiff_t kz, double3, double)
      {
        std::complex<double> sum{};
        for (std::size_t i = 0; i != numberOfAtoms; ++i)
        {
          const auto& atom = rigidFrameworkAtoms[i];
          sum += (atom.scalingCoulomb * atom.charge) * Ewald::eikPhase(eik_z, eik_xy, numberOfAtoms, i, kz);
        }
        if (!fixedDipoles.empty()) sum += dipoles.sum(kz);
        fixedFrameworkStoredEik.set(nvec, sum, {});
      });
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

namespace Interactions
{
static thread_local std::size_t scratchDepth{};

ElectrostaticScratchScope::ElectrostaticScratchScope() noexcept { ++scratchDepth; }

ElectrostaticScratchScope::~ElectrostaticScratchScope()
{
  if (--scratchDepth != 0) return;
  reciprocalWork = ReciprocalScratch{};
  prefactorCache = PrefactorCache{};
  BD::realScratch() = BD::RealScratch{};
  Polarization::scratchBuffers() = {};
  Polarization::releaseWorkspace();
}

std::size_t polarizationPhaseBytes() noexcept
{
  const auto bytes = [](const ProbePhases& p)
  {
    return (p.x.capacity() + p.y.capacity() + p.z.capacity()) * sizeof(double) + p.positions.capacity() * sizeof(double3);
  };
  return bytes(reciprocalWork.probes[0]) + bytes(reciprocalWork.probes[1]);
}

static bool useBlockedGather(std::size_t count, int3 max)
{
  // Accelerate on Apple silicon amortizes packing even for small lambda trials.
#if defined(__APPLE__) && defined(__aarch64__)
  constexpr std::size_t minimumProbes = 24;
#else
  constexpr std::size_t minimumProbes = 64;
#endif
  return count >= minimumProbes && max.z >= 6;
}

// The same signed kz pair feeds the scalar projection and the blocked matrix.
static inline Coefficients fieldCoefficients(std::complex<double> plus, std::complex<double> minus, double k)
{
  const auto c = plus + minus, d = plus - minus;
  return {{c.real(), c.imag(), k * d.real(), k * d.imag()},
          {-d.imag(), d.real(), -k * c.imag(), k * c.real()}};
}

// A three-site trial can reuse the permanent phase table before the next xy
// row overwrites it. Reduce both signs in registers without a coefficient table.
static void projectTrialRow(std::span<double3> field, const ReciprocalPrefactors& cache,
                            std::ptrdiff_t kx, std::ptrdiff_t ky, ReciprocalPrefactors::Row row,
                            std::size_t wave, const std::complex<double>* sources,
                            const std::complex<double>* xy, const std::complex<double>* z, std::size_t stride)
{
  const auto& inv = cache.inverseCell;
  const double3 base = static_cast<double>(kx) * double3(inv.ax, inv.bx, inv.cx) +
                       static_cast<double>(ky) * double3(inv.ay, inv.by, inv.cy);
  const double3 axis(inv.az, inv.bz, inv.cz);
  const bool origin = !kx && !ky;
  const auto amplitude = [&](std::ptrdiff_t kz)
  {
    if (kz < row.kzFirst || kz > row.kzLast || (origin && !kz)) return std::complex<double>{};
    const auto j = wave + static_cast<std::size_t>(kz - row.kzFirst) - (origin && kz > 0);
    return (4.0 * std::numbers::pi * cache.factors[j]) * std::conj(sources[j]);
  };
  const auto zero = amplitude(0);
  std::array<RowSum, 3> sums;
  sums.fill({zero.real(), zero.imag(), 0.0, 0.0});
  const auto limit = std::max(-row.kzFirst, row.kzLast);
  for (std::ptrdiff_t m = 1; m <= limit; ++m)
  {
    const auto [cosine, sine] = fieldCoefficients(amplitude(m), amplitude(-m), static_cast<double>(m));
    const auto* phases = z + static_cast<std::size_t>(m) * stride;
    for (std::size_t i = 0; i < sums.size(); ++i)
      for (std::size_t j = 0; j < 4; ++j)
        sums[i][j] += phases[i].real() * cosine[j] + phases[i].imag() * sine[j];
  }
  for (std::size_t i = 0; i < sums.size(); ++i)
  {
    const auto& v = sums[i];
    field[i] += (xy[i].imag() * v[0] + xy[i].real() * v[1]) * base +
                (xy[i].imag() * v[2] + xy[i].real() * v[3]) * axis;
  }
}

static void gatherFieldTiles(const ReciprocalPrefactors& cache, const SimulationBox& box,
                             std::span<const Atom> atoms, std::span<const Atom> extra, std::span<double3> field,
                             const EwaldStructureFactor& total, const EwaldStructureFactor& subtract, std::size_t group)
{
  thread_local FieldProfile phasesTime{profileStage("phases")}, multiplyTime{profileStage("multiply")},
      projectionTime{profileStage("projection")};
  const auto count = atoms.size() + extra.size();
  const auto& inv = box.inverseCell;
  const double3 ax(inv.ax, inv.bx, inv.cx), ay(inv.ay, inv.by, inv.cy), az(inv.az, inv.bz, inv.cz);
  const auto max = cache.numberOfWaveVectors;
  const auto& sources = total.values();
  const auto& background = subtract.values();
  auto& x = reciprocalWork.x;
  auto& y = reciprocalWork.y;
  auto& z = reciprocalWork.z;
  auto& xy = reciprocalWork.xy;
  auto& coefficients = reciprocalWork.coefficients;
  auto& matrix = reciprocalWork.matrix;
  auto& product = reciprocalWork.product;
  auto& projection = reciprocalWork.projection;
  const auto amplitude = [&](const ReciprocalPrefactors::FieldRow& row, std::ptrdiff_t kz)
  {
    const auto& [kx, ky, index, bounds] = row;
    const auto [first, last] = bounds;
    const bool origin = !kx && !ky;
    if (kz < first || kz > last || (origin && kz == 0)) return std::complex<double>{};
    // A triclinic cutoff can clip just one sign of kz.
    const auto j = index + static_cast<std::size_t>(kz - first) - (origin && kz > 0);
    const auto sum = group ? total.groups(j)[group - 1]
                           : sources[j] - (background.empty() ? std::complex<double>{} : background[j]);
    return (4.0 * std::numbers::pi * cache.factors[j]) * std::conj(sum);
  };

  if (!useBlockedGather(count, max))
  {
    Ewald::buildEikTables(x, y, z, xy, atoms, extra, static_cast<std::size_t>(max.x),
                          static_cast<std::size_t>(max.y), static_cast<std::size_t>(max.z), inv);
    coefficients.resize(static_cast<std::size_t>(max.z) + 1);
    std::size_t row = 0, index = 0;
    for (int kx = 0; kx <= max.x; ++kx)
      for (int ky = -max.y; ky <= max.y; ++ky)
      {
        const auto [first, last] = cache.rows[row++];
        if (first > last) continue;
        if (count == 3 && !group && background.empty())
        {
          Ewald::fillEikXYRow(xy, x, y, count, kx, ky);
          projectTrialRow(field, cache, kx, ky, {first, last}, index, sources.data(), xy.data(), z.data(), count);
          index += static_cast<std::size_t>(last - first + 1) - (!kx && !ky);
          continue;
        }
        const ReciprocalPrefactors::FieldRow current{kx, ky, index, {first, last}};
        const auto zero = amplitude(current, 0);
        const auto limit = static_cast<std::size_t>(std::max(-first, last));
        for (std::size_t m = 1; m <= limit; ++m)
        {
          const auto kz = static_cast<std::ptrdiff_t>(m);
          coefficients[m] = fieldCoefficients(amplitude(current, kz), amplitude(current, -kz), static_cast<double>(m));
        }
        index += static_cast<std::size_t>(last - first + 1) - (!kx && !ky);
        const auto base = static_cast<double>(kx) * ax + static_cast<double>(ky) * ay;
        Ewald::fillEikXYRow(xy, x, y, count, kx, ky);
        // Keep several probe sums in registers across the entire kz row. Only
        // the coefficients scale with the row length, independent of the box population.
        const auto gather = [&]<std::size_t width>(std::size_t start)
        {
          std::array<RowSum, width> sums;
          sums.fill({zero.real(), zero.imag(), 0.0, 0.0});
          for (std::size_t m = 1; m <= limit; ++m)
          {
            const auto& [cosine, sine] = coefficients[m];
            const auto* phase = z.data() + m * count + start;
            for (std::size_t i = 0; i < width; ++i)
              for (std::size_t j = 0; j < 4; ++j) sums[i][j] += phase[i].real() * cosine[j] + phase[i].imag() * sine[j];
          }
          for (std::size_t i = 0; i < width; ++i)
          {
            const auto& t = sums[i];
            const auto p = xy[start + i];
            field[start + i] += (p.imag() * t[0] + p.real() * t[1]) * base + (p.imag() * t[2] + p.real() * t[3]) * az;
          }
        };
        std::size_t i = 0;
        for (; i + 4 <= count; i += 4) gather.template operator()<4>(i);
        for (; i < count; ++i) gather.template operator()<1>(i);
      }
    return;
  }

  constexpr std::size_t batch = 64, probes = 256, tile = ProbePhases::tile;
  const auto& ordered = cache.fieldRows();
  matrix.resize((2 * static_cast<std::size_t>(max.z) + 1) * 4 * batch);
  product.resize(std::min(probes, count) * 4 * batch);
  const auto project = [&](const ProbePhases& phases, std::size_t countInTile, std::size_t start,
                           std::span<const ReciprocalPrefactors::FieldRow> rows, std::size_t active)
  {
    const BlasInt stride = static_cast<BlasInt>(phases.stride), cols = static_cast<BlasInt>(4 * rows.size());
    const BlasInt inner = static_cast<BlasInt>(active), leading = 4 * batch;
    const double one = 1.0, zero = 0.0;
    for (std::size_t offset = 0; offset < countInTile; offset += probes)
    {
      const auto n = std::min(probes, countInTile - offset);
      const auto size = static_cast<BlasInt>(n);
      const auto begin = multiplyTime.start();
      dgemm_("N", "T", &size, &cols, &inner, &one, phases.z.data() + offset, &stride, matrix.data(), &leading,
             &zero, product.data(), &size);
      multiplyTime.finish(begin);
      const auto reduce = projectionTime.start();
      // Accumulate in fractional coordinates. Transform to Cartesian just once per
      // probe, keeping independent contiguous reductions for the three directions.
      double* __restrict gx = projection.data() + start + offset;
      double* __restrict gy = gx + countInTile;
      double* __restrict gz = gy + countInTile;
      for (std::size_t r = 0; r < rows.size(); ++r)
      {
        const auto kx = rows[r].kx, ky = rows[r].ky;
        const auto* px = phases.x.data() + 2 * static_cast<std::size_t>(kx) * phases.stride + offset;
        const auto* py = phases.y.data() + 2 * static_cast<std::size_t>(std::abs(ky)) * phases.stride + offset;
        const double sign = ky < 0 ? -1.0 : 1.0;
        const double* t = product.data() + 4 * r * n;
        for (std::size_t i = 0; i < n; ++i)
        {
          const double xi = px[phases.stride + i], yi = sign * py[phases.stride + i];
          const double re = px[i] * py[i] - xi * yi, im = xi * py[i] + px[i] * yi;
          const double v = im * t[i] + re * t[n + i];
          gx[i] += static_cast<double>(kx) * v;
          gy[i] += static_cast<double>(ky) * v;
          gz[i] += im * t[2 * n + i] + re * t[3 * n + i];
        }
      }
      projectionTime.finish(reduce);
    }
  };

  // Walk from the previous end and bind each tile to its parity slot. Both
  // final tiles survive even for an odd tile count. Repacking each panel for
  // the next pair avoids retaining coefficients for the whole reciprocal grid.
  const auto tiles = (count + tile - 1) / tile;
  const bool reverse = tiles > 2 && reciprocalWork.reverseTiles;
  reciprocalWork.reverseTiles = !reverse;
  for (std::size_t pair = 0; pair < tiles; pair += 2)
  {
    const auto size = std::min(2uz, tiles - pair);
    const auto tileId = [&](std::size_t i) { return reverse ? tiles - 1 - (pair + i) : pair + i; };
    const auto length = [&](std::size_t i) { return std::min(count - tileId(i) * tile, tile); };
    const auto phases = [&](std::size_t i) -> ProbePhases& { return reciprocalWork.probes[tileId(i) % 2]; };
    const auto begin = phasesTime.start();
    for (std::size_t i = 0; i < size; ++i)
    {
      const auto start = tileId(i) * tile;
      const auto offset = std::min(start, atoms.size());
      const auto first = atoms.subspan(offset, std::min(length(i), atoms.size() - offset));
      phases(i).prepare(first, extra.subspan(start - offset, length(i) - first.size()), inv, max);
    }
    phasesTime.finish(begin);
    projection.assign(3 * (size == 1 ? length(0) : tile + length(1)), 0.0);
    for (std::size_t offset = 0; offset < ordered.size(); offset += batch)
    {
      const auto rows = std::span(ordered).subspan(offset, std::min(batch, ordered.size() - offset));
      // Sorted by decreasing depth, so only the first row sets the BLAS inner dimension.
      const auto active = 2 * static_cast<std::size_t>(rows.front().depth()) + 1;
      for (std::size_t r = 0; r < rows.size(); ++r)
      {
        const auto pack = [&](std::size_t column, RowSum values)
        { std::ranges::copy(values, matrix.data() + 4 * (batch * column + r)); };
        const auto zero = amplitude(rows[r], 0);
        pack(0, {zero.real(), zero.imag(), 0.0, 0.0});
        const auto limit = static_cast<std::size_t>(rows[r].depth());
        for (std::size_t m = 1; m <= limit; ++m)
        {
          const auto kz = static_cast<std::ptrdiff_t>(m);
          const auto values = fieldCoefficients(amplitude(rows[r], kz), amplitude(rows[r], -kz), static_cast<double>(m));
          pack(2 * m - 1, values.cosine);
          pack(2 * m, values.sine);
        }
        for (std::size_t j = 2 * limit + 1; j < active; ++j) pack(j, {});
      }
      for (std::size_t i = 0; i < size; ++i) project(phases(i), length(i), 3 * tile * i, rows, active);
    }
    for (std::size_t i = 0; i < size; ++i)
    {
      const auto n = length(i), start = tileId(i) * tile;
      const auto* p = projection.data() + 3 * tile * i;
      for (std::size_t j = 0; j < n; ++j)
        field[start + j] += p[j] * ax + p[n + j] * ay + p[2 * n + j] * az;
    }
  }
}

static void gatherEwaldField(const ForceField& ff, const SimulationBox& box, std::span<const Atom> atoms,
                             std::span<const Atom> extra, std::span<double3> field, const EwaldStructureFactor& total,
                             const EwaldStructureFactor& subtract, std::size_t group)
{
  const auto count = atoms.size() + extra.size();
  if (!count) return;
  const auto& cache = reciprocalPrefactors(ff, box);
  // Moving a neutral bead with no changed moment, or a zero-coupling lambda
  // step, leaves every source unchanged. Skip the entire neighbor gather.
  if (!group && !subtract.empty() &&
      std::equal(total.values().begin(), total.values().begin() + static_cast<std::ptrdiff_t>(cache.factors.size()),
                 subtract.values().begin()))
    return;
  // Keep the scalar tables bounded for small kz limits as well.
  if (cache.numberOfWaveVectors.z >= 6 || count <= ProbePhases::tile)
    return gatherFieldTiles(cache, box, atoms, extra, field, total, subtract, group);
  for (std::size_t offset = 0; offset < count; offset += ProbePhases::tile)
  {
    const auto size = std::min(ProbePhases::tile, count - offset);
    const auto start = std::min(offset, atoms.size());
    const auto first = atoms.subspan(start, std::min(size, atoms.size() - start));
    const auto second = extra.subspan(offset > atoms.size() ? offset - atoms.size() : 0, size - first.size());
    gatherFieldTiles(cache, box, first, second, field.subspan(offset, size), total, subtract, group);
  }
}

void polarizationOperatorWaves(const ForceField& ff, const SimulationBox& box, std::vector<PolarizationWave>& waves)
{
  const auto& cache = reciprocalPrefactors(ff, box);
  waves.clear();
  waves.reserve(cache.factors.size());
  int3 index{};
  cache.forEachWave(
      [&](std::ptrdiff_t x, std::ptrdiff_t y)
      {
        index.x = static_cast<std::int32_t>(x);
        index.y = static_cast<std::int32_t>(y);
      },
      [&](std::size_t, std::ptrdiff_t z, double3 k, double temp)
      {
        index.z = static_cast<std::int32_t>(z);
        waves.push_back({k, 2.0 * temp, 0.0, 0.0, index});
      });
}

std::vector<PolarizationWave> polarizationWaves(const ForceField& ff, const SimulationBox& box,
                                                std::span<const Atom> framework)
{
  const auto& cache = reciprocalPrefactors(ff, box);
  const auto k = ff.numberOfWaveVectors;
  auto& x = reciprocalWork.x;
  auto& y = reciprocalWork.y;
  auto& z = reciprocalWork.z;
  auto& xy = reciprocalWork.xy;
  auto& sums = reciprocalWork.sums;
  Ewald::buildEikTables(x, y, z, xy, framework, static_cast<std::size_t>(k.x), static_cast<std::size_t>(k.y),
                        static_cast<std::size_t>(k.z), box.inverseCell);
  sums.prepare(framework, z, static_cast<std::size_t>(k.z));
  std::vector<PolarizationWave> waves;
  waves.reserve(cache.factors.size());
  int3 index{};
  cache.forEachWave(
      [&](std::ptrdiff_t kx, std::ptrdiff_t ky)
      {
        index.x = static_cast<std::int32_t>(kx);
        index.y = static_cast<std::int32_t>(ky);
        Ewald::fillEikXYRow(xy, x, y, framework.size(), kx, ky);
        sums.beginRow(xy);
      },
      [&](std::size_t, std::ptrdiff_t kz, double3 rk, double temp)
      {
        const auto sum = sums.sum(kz);
        index.z = static_cast<std::int32_t>(kz);
        waves.push_back({rk, 2.0 * temp, sum.real(), sum.imag(), index});
      });
  return waves;
}

void addEwaldFieldFromSums(const ForceField& ff, const SimulationBox& box, std::span<const Atom> atoms,
                           std::span<double3> field, const EwaldStructureFactor& total,
                           const EwaldStructureFactor& subtract, std::size_t group)
{
  gatherEwaldField(ff, box, atoms, {}, field, total, subtract, group);
}

void addRescaledGroupField(const ForceField& ff, const SimulationBox& box, std::span<const Atom> atoms,
                           std::span<double3> field, const EwaldStructureFactor& stored, std::size_t group, double ds)
{
  if (atoms.empty() || ds == 0.0 || !stored.hasGroupSums) return;
  const auto& cache = reciprocalPrefactors(ff, box);
  auto& previous = cache.response;
  const auto sources = std::span(stored.groupSums).first(cache.factors.size());
  // An exchange, a rejected trial or a switch of walker can reuse the same
  // addresses. Only exact agreement of the group spectrum and all probes
  // allows rescaling. Changes to other groups do not affect this response.
  const auto select = [group](const auto& groups) { return groups[group - 1]; };
  if (!std::ranges::equal(atoms, previous.positions, {}, &Atom::position) ||
      !std::ranges::equal(sources, previous.sources, {}, select))
  {
    previous.positions.clear();
    previous.field.assign(atoms.size(), double3{});
    gatherEwaldField(ff, box, atoms, {}, previous.field, stored, {}, group);
    previous.sources.resize(sources.size());
    std::ranges::transform(sources, previous.sources.begin(), select);
    previous.positions.resize(atoms.size());
    std::ranges::transform(atoms, previous.positions.begin(), &Atom::position);
  }
  for (std::size_t i = 0; i < atoms.size(); ++i) field[i] += ds * previous.field[i];
}

// The fixed structure factor omits every bond with a mobile endpoint. Its phase is already
// available in the permanent Ewald pass, after the guest dipoles in the same table.
static std::complex<double> mobileSourceSum(
    const BD::Fourier& table, std::size_t guests, double3 k, std::ptrdiff_t kz, std::span<const Atom> atoms,
    std::size_t mobileCount, const std::vector<std::complex<double>>& z, const std::vector<std::complex<double>>& xy)
{
  std::complex<double> sum{};
  for (std::size_t i = guests; i < table.sites.size(); ++i) sum += table.source(i, k, kz);
  for (std::size_t i = 0; i < mobileCount; ++i)
    sum += atoms[i].scalingCoulomb * atoms[i].charge * Ewald::eikPhase(z, xy, atoms.size(), i, kz);
  return sum;
}

// Only storage survives a call. Rebuild positions, moments and phases even when the sizes match.
static BD::Fourier& prepareDipoles(RunningEnergy& energy, const ForceField& ff, const SimulationBox& box,
                                    std::span<const Component> components, std::span<const Atom> guests,
                                    const Framework* mobile, std::span<const Atom> host, std::size_t& guestCount,
                                    std::span<AtomDynamics> dynamics = {}, std::span<AtomDynamics> hostDynamics = {})
{
  auto& table = reciprocalWork.table;
  table.sites.clear();
  if (BD::enabled(components))
  {
    BD::append(table.sites, components, guests);
    BD::corrections(energy, ff, components, guests, table.sites, 1.0, nullptr, dynamics);
  }
  guestCount = table.sites.size();
  if (mobile && !mobile->bondDipoleDefinitions.empty())
  {
    BD::appendMobile(table.sites, *mobile, box, host);
    BD::hostInternal(energy, ff, box, *mobile, host, std::span(table.sites).subspan(guestCount), hostDynamics);
  }
  if (!table.sites.empty()) table.prepare(ff, box.inverseCell);
  return table;
}

static std::span<const Atom> fourierAtoms(std::span<const Atom> mobile, std::span<const Atom> guests)
{
  if (mobile.empty()) return guests;
  if (guests.empty()) return mobile;
  auto& atoms = reciprocalWork.atoms;
  atoms.clear();
  atoms.reserve(mobile.size() + guests.size());
  atoms.append_range(mobile);
  atoms.append_range(guests);
  return atoms;
}

// Energy, permanent field and force evaluations share the same structure factors and
// dU/dlambda convention. The caller only supplies the per-wave field or force operation.
template <typename Visit>
static void accumulateFourier(RunningEnergy& energySum, const ReciprocalPrefactors& cache,
                              const ForceField& forceField, std::span<const Atom> atoms,
                              const std::vector<std::complex<double>>& eik_x,
                              const std::vector<std::complex<double>>& eik_y,
                              const std::vector<std::complex<double>>& eik_z,
                              std::vector<std::complex<double>>& eik_xy, BD::Fourier& dipoles,
                              const EwaldStructureFactor* fixed, EwaldStructureFactor& storedEik, Visit visit)
{
  const auto numberOfAtoms = atoms.size();
  const bool anyGroups = std::ranges::any_of(atoms, [](const Atom& atom) { return atom.groupId != 0; });
  FourierStructureFactorSums& laneSums = reciprocalWork.sums;
  if (!anyGroups) laneSums.prepare(atoms, eik_z, static_cast<std::size_t>(cache.numberOfWaveVectors.z));

  cache.forEachWave(
      [&](std::ptrdiff_t kx, std::ptrdiff_t ky)
      {
        Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, numberOfAtoms, kx, ky);
        if (!anyGroups) laneSums.beginRow(eik_xy);
        if (!dipoles.sites.empty()) dipoles.beginRow(kx, ky);
      },
      [&](std::size_t nvec, std::ptrdiff_t kz, double3 k, double temp)
      {
        using Sum = std::pair<std::complex<double>, GroupComplexSums>;
        Sum live{}, rigid{};
        if (!anyGroups)
          live.first = laneSums.sum(kz);
        else
        {
          for (std::size_t i = 0; i < numberOfAtoms; ++i)
          {
            const auto phase = Ewald::eikPhase(eik_z, eik_xy, numberOfAtoms, i, kz);
            const auto& atom = atoms[i];
            live.first += atom.scalingCoulomb * atom.charge * phase;
            if (atom.groupId) live.second[atom.groupId - 1] += atom.charge * phase;
          }
        }
        if (!dipoles.sites.empty()) dipoles.accumulate(kz, live);
        if (fixed) rigid = {fixed->values()[nvec], fixed->groups(nvec)};
        const Sum total{rigid.first + live.first, rigid.second + live.second};
        energySum.ewald_fourier += temp * std::norm(total.first) - temp * std::norm(rigid.first);
        addFourierDUdlambda(energySum, 2.0 * temp, total.first, total.second);
        addFourierDUdlambda(energySum, -2.0 * temp, rigid.first, rigid.second);
        if (forceField.omitInterInteractions)
        {
          energySum.ewald_fourier -= temp * std::norm(live.first);
          addFourierDUdlambda(energySum, -2.0 * temp, live.first, live.second);
        }
        // Incremental moves and forces see only the rigid sources when guest pairs are omitted.
        const auto& sources = forceField.omitInterInteractions ? rigid : total;
        storedEik.set(nvec, sources.first, sources.second);
        visit(nvec, kz, k, temp, rigid.first, total.first, sources.first);
      });
}

template <bool withField>
static RunningEnergy fourierEnergyAndField(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& fixedFrameworkStoredEik, EwaldStructureFactor& storedEik, const ForceField& forceField,
    const SimulationBox& simulationBox, const std::vector<Component>& components,
    std::span<const Atom> moleculeAtoms, double netChargeFramework, const std::optional<Framework>& framework,
    std::span<const Atom> frameworkAtoms, std::span<double3> field, EwaldStructureFactor* frameworkField = nullptr)
{
  double alpha = forceField.EwaldAlpha;
  bool omitInterInteractions = forceField.omitInterInteractions;
  double3x3 inv_box = simulationBox.inverseCell;
  RunningEnergy energySum{};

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
  if (forceField.useEwaldGuestPolarization && forceField.omitInterInteractions)
    throw std::invalid_argument("UseEwaldGuestPolarization requires intermolecular interactions");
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
  const std::size_t frameworkOffset = liveFramework ? frameworkAtoms.size() - fixedFrameworkAtomCount : 0;
  double rigidFrameworkCharge = netChargeFramework;
  if (liveFramework)
  {
    rigidFrameworkCharge = 0.0;
    for (const Atom& atom : frameworkAtoms.first(fixedFrameworkAtomCount))
    {
      rigidFrameworkCharge += atom.scalingCoulomb * atom.charge;
    }
  }
  const auto atoms = fourierAtoms(frameworkAtoms.last(frameworkOffset), moleculeAtoms);

  std::size_t numberOfAtoms = atoms.size();

  std::size_t kx_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.x);
  std::size_t ky_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.y);
  std::size_t kz_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.z);

  const auto& cache = reciprocalPrefactors(forceField, simulationBox);
  const auto numberOfWaveVectors = cache.factors.size();
  storedEik.beginFill(numberOfWaveVectors);
  if (frameworkField) frameworkField->beginFill(numberOfWaveVectors);
  fixedFrameworkStoredEik.reserveWaveVectors(numberOfWaveVectors);

  Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, atoms, kx_max_unsigned, ky_max_unsigned,
                        kz_max_unsigned, inv_box);

  std::size_t guestCount{};
  auto& dipoles = prepareDipoles(energySum, forceField, simulationBox, components, moleculeAtoms,
                                 liveFramework ? &*framework : nullptr, frameworkAtoms, guestCount);
  const auto* fixed = !liveFramework || fixedFrameworkAtomCount > 0 ? &fixedFrameworkStoredEik : nullptr;
  // Large full evaluations can gather from the completed spectrum in tiles,
  // just like MC trials. The host-only mobile case needs the per-wave split.
  const bool gatherAfter = withField && forceField.useEwaldGuestPolarization && !omitInterInteractions &&
                           !frameworkField && useBlockedGather(moleculeAtoms.size(), cache.numberOfWaveVectors);
  accumulateFourier(energySum, cache, forceField, atoms, eik_x, eik_y, eik_z, eik_xy, dipoles, fixed, storedEik,
                    [&](std::size_t nvec, std::ptrdiff_t kz, double3 rk, double temp, auto rigid, auto total, auto)
  {
    if constexpr (withField)
    {
      if (gatherAfter) return;
      const auto host = forceField.useEwaldGuestPolarization ? total :
          rigid + mobileSourceSum(dipoles, guestCount, rk, kz, atoms, frameworkOffset, eik_z, eik_xy);
      if (frameworkField) frameworkField->set(nvec, host, {});
      if (host == std::complex<double>{}) return;
      for (std::size_t i = frameworkOffset; i < numberOfAtoms; ++i)
      {
        const auto phase = Ewald::eikPhase(eik_z, eik_xy, numberOfAtoms, i, kz);
        field[i - frameworkOffset] += 2.0 * temp * (phase * std::conj(host)).imag() * rk;
      }
    }
  });

  if (gatherAfter) gatherFieldTiles(cache, simulationBox, moleculeAtoms, {}, field, storedEik, {}, 0);
  if constexpr (withField)
    if (forceField.useEwaldGuestPolarization)
      Interactions::Polarization::permanentExclusions(forceField, components, moleculeAtoms, field);

  if (!omitInterInteractions)
  {
    // Subtract self-energy
    double prefactor_self = Interactions::ewaldChargeSelfPrefactor(forceField.EwaldAlpha);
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
    double uIon = Interactions::ewaldIonCorrection(alpha, cache.sumOfFactors);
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
}  // namespace Interactions

RunningEnergy Interactions::computeEwaldFourierEnergy(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& fixedFrameworkStoredEik, EwaldStructureFactor& storedEik, const ForceField& forceField,
    const SimulationBox& simulationBox, const std::vector<Component>& components,
    [[maybe_unused]] const std::vector<std::size_t>& numberOfMoleculesPerComponent,
    std::span<const Atom> moleculeAtoms, double netChargeFramework, const std::optional<Framework>& framework,
    std::span<const Atom> frameworkAtoms)
{
  return fourierEnergyAndField<false>(eik_x, eik_y, eik_z, eik_xy, fixedFrameworkStoredEik, storedEik, forceField,
                                      simulationBox, components, moleculeAtoms, netChargeFramework, framework,
                                      frameworkAtoms, {});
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
  bool omitInterInteractions = forceField.omitInterInteractions;
  double3x3 inv_box = simulationBox.inverseCell;

  RunningEnergy energySum{};
  // The framework forces land in 'frameworkDynamics' when the caller gives one entry per framework atom. Without
  // (dcTST, legacy callers) the energies of a framework with mobile atoms are still complete: its forces go to a
  // scratch and are dropped, instead of its charges leaving the Fourier sum, the self term and the exclusion term.
  auto& scratchFrameworkDynamics = reciprocalWork.frameworkDynamics;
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
      addChargeExclusionGradient(energySum, forceField, components, atomData, atomDynamics);

      // Flexible-framework counterpart: the framework charges carry a self term and the bonded (1-2, 1-3, 1-4)
      // framework pairs excluded from the real-space pair sum need the shifted completion q_i q_j (V(r) - 1/r),
      // with the resulting force on the framework atoms. Mirrors the erf-based Ewald framework exclusion block.
      const bool liveFramework = framework && framework->hasMobileAtoms() && !frameworkAtoms.empty();
      if (liveFramework)
      {
        // the mobile framework atoms only (the lab-fixed ones are a constant, as in the Ewald live atoms)
        addRealSpaceSelfEnergy(energySum, forceField, frameworkAtoms.subspan(framework->numberOfFixedAtoms()));

        const double cutOffSquared = forceField.cutOffCoulomb * forceField.cutOffCoulomb;
        // The shortest image, as in forEachFrameworkPair: the bonded partner that the pair sum leaves out or scales.
        // Rounding the fractional separation gives another image beyond half the smallest width of a skewed cell.
        const double rangeSquared = simulationBox.minimumImageRangeSquared();
        for (const auto& pair : Interactions::frameworkChargePairs(*framework))
        {
          const std::size_t i = pair[0];
          const std::size_t j = pair[1];
          double3 dr =
              simulationBox.shortestImage(frameworkAtoms[i].position - frameworkAtoms[j].position, rangeSquared);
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
  if (forceField.useEwaldGuestPolarization && forceField.omitInterInteractions)
    throw std::invalid_argument("UseEwaldGuestPolarization requires intermolecular interactions");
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
  const auto atoms = fourierAtoms(frameworkAtoms.last(frameworkOffset), atomData);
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

  const auto& cache = reciprocalPrefactors(forceField, simulationBox);
  const auto numberOfWaveVectors = cache.factors.size();
  trialEik.beginFill(numberOfWaveVectors);
  fixedFrameworkStoredEik.reserveWaveVectors(numberOfWaveVectors);

  Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, atoms, kx_max_unsigned, ky_max_unsigned, kz_max_unsigned, inv_box);

  // Reduce the two site derivatives over k first. Project the moment derivative onto the
  // bond just once per site, after the Fourier loop.
  std::size_t guestCount{};
  auto& dipoles = prepareDipoles(energySum, forceField, simulationBox, components, atomData,
                                 liveFramework ? &*framework : nullptr, frameworkAtoms, guestCount,
                                 atomDynamics, frameworkDynamics);
  // Charged sites induce moments even when the permanent bond list is empty.
  const bool polarize = forceField.computePolarization;
  const bool fullField = polarize && forceField.useEwaldGuestPolarization;
  auto& field = reciprocalWork.field;
  auto& jacobian = reciprocalWork.jacobian;
  auto& derivatives = reciprocalWork.derivatives;
  field.assign(polarize ? atomData.size() : 0, double3{});
  jacobian.assign(polarize && (fullField || !frameworkAtoms.empty()) ? atomData.size() : 0, double3x3{});
  derivatives.assign(dipoles.sites.size(), SiteGradient{});
  const auto sites = std::span<const BD::Site>(dipoles.sites);
  const auto addDipoleGradients = [&](std::size_t first, std::ptrdiff_t kz, double3 k, std::complex<double> factor)
  {
    for (std::size_t i = first; i < sites.size(); ++i)
    {
      const auto product = sites[i].scaling * factor * Ewald::eikPhase(dipoles.z, dipoles.xy, sites.size(), i, kz);
      derivatives[i].center -= product.real() * double3::dot(k, sites[i].moment) * k;
      derivatives[i].moment -= product.imag() * k;
    }
  };

  accumulateFourier(energySum, cache, forceField, atoms, eik_x, eik_y, eik_z, eik_xy, dipoles,
                    useFixedFrameworkEik ? &fixedFrameworkStoredEik : nullptr, trialEik,
                    [&](std::size_t, std::ptrdiff_t kz, double3 rk, double temp, auto rigid, auto, auto sources)
  {
    const auto host = fullField ? sources : rigid + (jacobian.empty() ? std::complex<double>{} :
        mobileSourceSum(dipoles, guestCount, rk, kz, atoms, frameworkOffset, eik_z, eik_xy));
    for (std::size_t i = 0; i < numberOfAtoms; ++i)
    {
      const auto cki = Ewald::eikPhase(eik_z, eik_xy, numberOfAtoms, i, kz);
      if (!jacobian.empty() && i >= frameworkOffset)
      {
        const auto z = 2.0 * temp * cki * std::conj(host);
        field[i - frameworkOffset] += z.imag() * rk;
        accumulateStrainDerivative(jacobian[i - frameworkOffset], rk, z.real() * rk);
      }
      addGradient(i, -atoms[i].scalingCoulomb * atoms[i].charge * 2.0 * temp *
                         (cki.imag() * sources.real() - cki.real() * sources.imag()) * rk);
    }
    addDipoleGradients(0, kz, rk, 2.0 * temp * std::conj(sources));
  });

  if (polarize)
  {
    auto host = sites.subspan(guestCount);
    if (framework && !framework->bondDipoles.empty())
    {
      if (host.empty()) host = framework->bondDipoles;
      else
      {
        auto& combined = reciprocalWork.combined;
        combined = framework->bondDipoles;
        combined.append_range(host);
        host = combined;
      }
    }
    if (fullField) Polarization::permanentExclusions(forceField, components, atomData, field);
    const auto hostDynamics = liveFramework ? frameworkDynamics : std::span<AtomDynamics>{};
    std::span<const double3> moments;
    if (forceField.mutualPolarization())
    {
      Polarization::permanentGradient<Polarization::Response::GatherField>(
          forceField, simulationBox, atomData, {}, frameworkAtoms, sites.first(guestCount), host, field, {});
      const auto solution = Polarization::solve(forceField, simulationBox, atomData, field, components, atomDynamics);
      moments = solution.moments;
      energySum.polarization = solution.energy;
      // The mutual operator supplied the induced-induced gradient. Contract
      // the permanent field derivatives and source torques at fixed moments.
      Polarization::permanentGradient<Polarization::Response::FixedMoments>(
          forceField, simulationBox, atomData, atomDynamics, frameworkAtoms, sites.first(guestCount), host, field,
          jacobian, nullptr, hostDynamics, fixedFrameworkAtomCount, moments);
    }
    else
      energySum.polarization = Polarization::permanentGradient(
          forceField, simulationBox, atomData, atomDynamics, frameworkAtoms, sites.first(guestCount), host, field,
          jacobian, nullptr, hostDynamics, fixedFrameworkAtomCount);
    if (fullField) Polarization::permanentExclusions(forceField, components, atomData, field, {}, atomDynamics, moments);
    // Once the complete field is known, contract the induced moments into one structure factor.
    // Its interaction with each live source gives the reaction force, including the bond torque.
    if ((liveFramework || fullField) && !atomData.empty() && !cache.factors.empty())
    {
      if (moments.empty())
      {
        for (std::size_t a = 0; a < atomData.size(); ++a)
          field[a] *= Interactions::scaledPolarizability(forceField, atomData[a]);
        moments = field;
      }
      const auto firstDipole = fullField ? 0uz : guestCount;
      const auto chargeCount = fullField ? numberOfAtoms : frameworkOffset;
      cache.forEachWave([&](std::ptrdiff_t x, std::ptrdiff_t y)
      {
        Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, numberOfAtoms, x, y);
        if (firstDipole < sites.size()) Ewald::fillEikXYRow(dipoles.xy, dipoles.x, dipoles.y, sites.size(), x, y);
      },
      [&](std::size_t, std::ptrdiff_t z, double3 k, double temp)
      {
        std::complex<double> sum{};
        for (std::size_t a = 0; a < field.size(); ++a)
          sum += double3::dot(k, moments[a]) * Ewald::eikPhase(eik_z, eik_xy, numberOfAtoms, frameworkOffset + a, z);
        const auto factor = 2.0 * temp * std::complex<double>(-sum.imag(), -sum.real());
        for (std::size_t i = 0; i < chargeCount; ++i)
        {
          const auto product = factor * Ewald::eikPhase(eik_z, eik_xy, numberOfAtoms, i, z);
          addGradient(i, -atoms[i].scalingCoulomb * atoms[i].charge * product.imag() * k);
        }
        addDipoleGradients(firstDipole, z, k, factor);
      });
    }
  }

  for (std::size_t i = 0; i < dipoles.sites.size(); ++i)
  {
    if (i >= guestCount)
    {
      BD::hostGradient(frameworkAtoms, frameworkDynamics, dipoles.sites[i], derivatives[i].center, derivatives[i].moment,
                       fixedFrameworkAtomCount);
      continue;
    }
    BD::addCenterGradient(atomDynamics, dipoles.sites[i], derivatives[i].center);
    BD::addMomentGradient(atomData, atomDynamics, dipoles.sites[i], derivatives[i].moment);
  }
  if (!omitInterInteractions)
  {
    // Subtract self-energy (of the molecule atoms and, for a live framework, its mobile atoms)
    addChargeSelfEnergy(energySum, forceField, atoms);

    // Subtract exclusion-energy of every molecule (the excluded intramolecular pairs only)
    addChargeExclusionGradient(energySum, forceField, components, atomData, atomDynamics);

    if (liveFramework)
    {
      // The shortest image, as in forEachFrameworkPair: the bonded partner that the pair sum leaves out or scales.
      // Rounding the fractional separation gives another image beyond half the smallest width of a skewed cell.
      const double rangeSquared = simulationBox.minimumImageRangeSquared();
      for (const auto& pair : Interactions::frameworkChargePairs(*framework))
      {
        const std::size_t i = pair[0];
        const std::size_t j = pair[1];
        const double3 dr =
            simulationBox.shortestImage(frameworkAtoms[i].position - frameworkAtoms[j].position, rangeSquared);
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
    double uIon = Interactions::ewaldIonCorrection(alpha, cache.sumOfFactors);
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
    std::span<const Component> components, std::span<const Atom> atoms, std::span<AtomDynamics> atomDynamics,
    std::span<double3> field, std::span<const BondDipoleSite> inducedSites, const EwaldStructureFactor* framework)
{
  if (atoms.empty() || !forceField.useCharge || !forceField.usesEwaldFourier()) return;
  if (atoms.front().componentId >= components.size() || (!field.empty() && field.size() != atoms.size()))
    throw std::invalid_argument("Invalid single-molecule Ewald gradient input");
  const auto& cache = reciprocalPrefactors(forceField, simulationBox);
  const auto waves = cache.numberOfWaveVectors;
  Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, atoms, static_cast<std::size_t>(waves.x),
                        static_cast<std::size_t>(waves.y), static_cast<std::size_t>(waves.z), simulationBox.inverseCell);

  auto& bonds = reciprocalWork.table;
  bonds.sites.clear();
  BD::append(bonds.sites, components, atoms);
  if (!bonds.sites.empty()) bonds.prepare(forceField, simulationBox.inverseCell);
  auto& derivatives = reciprocalWork.derivatives;
  derivatives.assign(bonds.sites.size(), SiteGradient{});

  // d(-alpha |E|^2/2) = -mu_ind . dE. The selected probes see permanent
  // sources only. The selected permanent sources also feel all induced moments
  // when the guest reciprocal field participates in polarization.
  const bool full = !field.empty() && forceField.useEwaldGuestPolarization;
  // The selected probes can use the atom phases already tabulated above.
  auto& selected = reciprocalWork.combined;
  selected.clear();
  if (full || framework)
    for (std::size_t i = 0; i < field.size(); ++i)
    {
      const double alpha = Interactions::scaledPolarizability(forceField, atoms[i]);
      if (alpha != 0.0) selected.push_back({atoms[i].position, alpha * field[i], i, i});
    }
  auto& spectrum = cache.inducedSpectrum;
  const bool reaction = full && !inducedSites.empty();
  const bool rebuild = reaction && !spectrum.matches(inducedSites);
  auto& induced = reciprocalWork.trial;
  if (rebuild)
  {
    spectrum.probes.clear();
    spectrum.sums.resize(cache.factors.size());
    induced.sites.assign(inducedSites.begin(), inducedSites.end());
    induced.prepare(forceField, simulationBox.inverseCell);
  }
  const auto& storedValues = storedEik.values();
  const auto* frameworkValues = framework ? &framework->values() : nullptr;
  cache.forEachWave([&](std::ptrdiff_t x, std::ptrdiff_t y)
  {
    Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, atoms.size(), x, y);
    if (!bonds.sites.empty()) bonds.beginRow(x, y);
    if (rebuild) induced.beginRow(x, y);
  },
  [&](std::size_t n, std::ptrdiff_t z, double3 k, double temp)
  {
    const auto permanent = storedValues[n];
    auto sources = permanent;
    if (rebuild) spectrum.sums[n] = induced.sum(z);
    if (reaction) sources += spectrum.sums[n];
    if (!selected.empty())
    {
      const auto probeFactor = 2.0 * temp * std::conj(full ? permanent : (*frameworkValues)[n]);
      for (const auto& d : selected)
      {
        const auto phase = Ewald::eikPhase(eik_z, eik_xy, atoms.size(), d.a, z);
        const double projection = double3::dot(k, d.moment);
        atomDynamics[d.a].gradient -= (probeFactor * phase).real() * projection * k;
      }
    }
    const auto factor = 2.0 * temp * std::conj(sources);
    for (std::size_t i = 0; i < atoms.size(); ++i)
    {
      const auto product = factor * Ewald::eikPhase(eik_z, eik_xy, atoms.size(), i, z);
      atomDynamics[i].gradient -= atoms[i].scalingCoulomb * atoms[i].charge * product.imag() * k;
    }
    for (std::size_t i = 0; i < bonds.sites.size(); ++i)
    {
      const auto& d = bonds.sites[i];
      const auto product = d.scaling * factor * Ewald::eikPhase(bonds.z, bonds.xy, bonds.sites.size(), i, z);
      derivatives[i].center -= product.real() * double3::dot(k, d.moment) * k;
      derivatives[i].moment -= product.imag() * k;
    }
  });
  for (std::size_t i = 0; i < bonds.sites.size(); ++i)
  {
    BD::addCenterGradient(atomDynamics, bonds.sites[i], derivatives[i].center);
    BD::addMomentGradient(atoms, atomDynamics, bonds.sites[i], derivatives[i].moment);
  }
  if (rebuild) spectrum.probes.swap(induced.sites);
  if (full) Interactions::Polarization::permanentExclusions(forceField, components, atoms, field, {}, atomDynamics);
}

template<bool hasDipoles = false>
RunningEnergy fourierSelfNetChargeDifference(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& storedEik, EwaldStructureFactor& trialEik, const ForceField& forceField,
    const SimulationBox& simulationBox, std::span<const Atom> newatoms, std::span<const Atom> oldatoms,
    double netCharge, const std::array<double, maximumNumberOfDUDlambdaGroups>& netChargeDerivativeExternal,
    BD::Fourier* dipoles = nullptr, std::span<double3> field = {}, std::uint8_t rescaledGroup = 0);

double Interactions::scaledNetChargeDifference(std::span<const Atom> newatoms, std::span<const Atom> oldatoms)
{
  double charge = 0.0;
  for (const Atom& atom : newatoms) charge += atom.scalingCoulomb * atom.charge;
  for (const Atom& atom : oldatoms) charge -= atom.scalingCoulomb * atom.charge;
  return charge;
}

// Build from complete molecules so a trial may move just one endpoint. Exclusions also involve
// stationary sites, but only changed moments and midpoints need a reciprocal-space update.
static BD::Fourier* prepareDipoleChange(RunningEnergy& energy, const ForceField& ff, const SimulationBox& box,
                                         std::span<const Component> components, std::span<const Atom> newAtoms,
                                         std::span<const Atom> oldAtoms, std::span<const std::uint8_t> moved = {},
                                         std::span<const std::size_t> movedIndices = {}, bool rescaledGroup = false,
                                         std::span<const Component> trialComponents = {})
{
  auto& scratch = reciprocalWork.trial;
  scratch.sites.clear();
  BD::append(scratch.sites, components, oldAtoms);
  std::size_t oldCount = scratch.sites.size();
  if (trialComponents.empty()) trialComponents = components;
  BD::append(scratch.sites, trialComponents, newAtoms);
  const std::span<const BD::Site> sites = scratch.sites;
  BD::corrections(energy, ff, components, oldAtoms, sites.first(oldCount), -1.0, nullptr, {}, moved, movedIndices);
  BD::corrections(energy, ff, trialComponents, newAtoms, sites.subspan(oldCount), 1.0, nullptr, {}, moved, movedIndices);
  if (!moved.empty())
  {
    std::erase_if(scratch.sites, [&](const BD::Site& d) { return !moved[d.a] && !moved[d.b]; });
    oldCount = scratch.sites.size() / 2;
  }
  if (scratch.sites.empty()) return nullptr;
  // A complete tagged group already has a unit spectrum, including its
  // moments. Only the self and exclusion changes above are needed.
  if (rescaledGroup) return &scratch;
  // At a fixed midpoint a rotation changes only the vector amplitude.
  // A lambda hop also shares its phase and leaves the stored group derivative
  // intact. Keep both sources when the unscaled group derivative changes.
  const std::span<const BD::Site> changed = scratch.sites;
  if (changed.size() == 2 * oldCount &&
      std::ranges::equal(changed.first(oldCount), changed.subspan(oldCount), [](const auto& a, const auto& b)
                         { return a.position == b.position && a.groupId == b.groupId &&
                                  (!a.groupId || a.moment == b.moment); }))
  {
    std::size_t count = 0;
    for (std::size_t i = 0; i < oldCount; ++i)
    {
      auto& d = scratch.sites[i];
      const auto& trial = changed[oldCount + i];
      // The exclusion corrections above still see moving charges on the
      // same molecule. An unchanged moment needs no reciprocal phases.
      if (trial.moment == d.moment && trial.scaling == d.scaling) continue;
      if (trial.moment == d.moment)
        d.scaling = trial.scaling - d.scaling;
      else
      {
        d.moment = trial.scaling * trial.moment - d.scaling * d.moment;
        d.scaling = 1.0;
      }
      d.groupId = 0;
      if (count != i) scratch.sites[count] = d;
      ++count;
    }
    scratch.sites.resize(count);
    if (!count) return nullptr;
    oldCount = 0;
  }
  scratch.prepare(ff, box.inverseCell, oldCount);
  return &scratch;
}

RunningEnergy Interactions::energyDifferenceEwaldFourier(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& storedEik, EwaldStructureFactor& trialEik, const ForceField& forceField,
    const SimulationBox& simulationBox, std::span<const Component> components, std::span<const Atom> newatoms,
    std::span<const Atom> oldatoms, double netCharge,
    const std::array<double, maximumNumberOfDUDlambdaGroups>& netChargeDerivativeExternal,
    std::span<double3> trialField, std::uint8_t rescaledGroup, std::span<const Component> trialComponents)
{
  Raspa27Scope profile28("fn_Interactions_energyDifferenceEwaldFourier");
  RunningEnergy energy;
  if (!forceField.useCharge) return energy;
  // Only the changed molecules can contribute a dipole increment.
  // A single-component trial is independent of the number of species in the box.
  if (trialComponents.empty()) trialComponents = components;
  const auto changesMoments = [](std::span<const Atom> batch, std::span<const Component> species)
  {
    if (batch.empty() || species.empty()) return false;
    const auto& first = species[batch.front().componentId];
    return !first.bondDipoles.empty() || (batch.size() > first.definedAtoms.size() && BD::enabled(species));
  };
  BD::Fourier* moved = changesMoments(newatoms, trialComponents) || changesMoments(oldatoms, components)
                           ? prepareDipoleChange(energy, forceField, simulationBox, components, newatoms, oldatoms,
                                                 {}, {}, rescaledGroup != 0, trialComponents)
                           : nullptr;
  // The permanent tables contain every incoming site only when none of
  // its charges were filtered out. Keep the general gather for other trials.
  const bool fused = moved && trialField.size() == 3 && newatoms.size() == 3 && !rescaledGroup &&
                     forceField.usesEwaldFourier() && !forceField.omitInterInteractions &&
                     std::ranges::none_of(newatoms, [](const Atom& atom) { return atom.charge == 0.0; });
  if (moved)
    energy += fourierSelfNetChargeDifference<true>(eik_x, eik_y, eik_z, eik_xy, storedEik, trialEik, forceField,
                                                   simulationBox, newatoms, oldatoms, netCharge,
                                                   netChargeDerivativeExternal, moved, fused ? trialField : std::span<double3>{},
                                                   rescaledGroup);
  else
    energy += fourierSelfNetChargeDifference(eik_x, eik_y, eik_z, eik_xy, storedEik, trialEik, forceField,
                                             simulationBox, newatoms, oldatoms, netCharge, netChargeDerivativeExternal,
                                             nullptr, {}, rescaledGroup);
  if (!trialField.empty())
  {
    if (!fused) addEwaldFieldFromSums(forceField, simulationBox, newatoms, trialField, trialEik, {});
    Interactions::Polarization::permanentExclusions(forceField, trialComponents, newatoms, trialField);
  }
  // the exclusions are not part of the energy under 'omitInterInteractions' (see computeEwaldFourierEnergy)
  if (forceField.omitInterInteractions) return energy;
  // Intramolecular exclusion difference: add the new configuration, remove the old one.
  addChargeExclusionEnergy(energy, forceField, simulationBox, trialComponents, newatoms, 1.0);
  addChargeExclusionEnergy(energy, forceField, simulationBox, components, oldatoms, -1.0);
  return energy;
}

// The Fourier sum (and the structure-factor update into 'trialEik'), the self energy, and the net-charge
// correction of energyDifferenceEwaldFourier: everything but the intramolecular exclusion, so that it can be
// evaluated for a subset of the atoms of a molecule (energyDifferenceEwaldFourierMovedAtoms).
template<bool hasDipoles>
RunningEnergy fourierSelfNetChargeDifference(
    std::vector<std::complex<double>>& eik_x, std::vector<std::complex<double>>& eik_y,
    std::vector<std::complex<double>>& eik_z, std::vector<std::complex<double>>& eik_xy,
    EwaldStructureFactor& storedEik, EwaldStructureFactor& trialEik, const ForceField& forceField,
    const SimulationBox& simulationBox, std::span<const Atom> newatoms, std::span<const Atom> oldatoms,
    double netCharge, const std::array<double, maximumNumberOfDUDlambdaGroups>& netChargeDerivativeExternal,
    BD::Fourier* dipoles, std::span<double3> field, std::uint8_t rescaledGroup)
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
  if (rescaledGroup && (omitInterInteractions || !storedEik.hasGroupSums ||
                        rescaledGroup > maximumNumberOfDUDlambdaGroups || newatoms.empty() ||
                        oldatoms.size() != newatoms.size()))
    throw std::invalid_argument("Ewald rescaling requires matching atoms and stored group sums");
  const auto scalingChange = rescaledGroup ? newatoms.front().scalingCoulomb - oldatoms.front().scalingCoulomb : 0.0;
  const auto charged = [](std::span<const Atom> atoms, std::vector<Atom>& buffer)
  {
    const auto neutral = [](const Atom& atom) { return atom.charge == 0.0; };
    while (!atoms.empty() && neutral(atoms.front())) atoms = atoms.subspan(1);
    while (!atoms.empty() && neutral(atoms.back())) atoms = atoms.first(atoms.size() - 1);
    if (atoms.size() < 3 || std::ranges::none_of(atoms, neutral)) return atoms;
    buffer.clear();
    std::ranges::remove_copy_if(atoms, std::back_inserter(buffer), neutral);
    return std::span<const Atom>(buffer);
  };
  oldatoms = charged(oldatoms, reciprocalWork.chargedOldAtoms);
  newatoms = charged(newatoms, reciprocalWork.chargedNewAtoms);
  if (!hasDipoles && oldatoms.empty() && newatoms.empty())
  {
    // The trial sums are the stored ones (an accepted move exchanges the two).
    if (&trialEik != &storedEik) trialEik = storedEik;
    return energy;
  }

  double alpha = forceField.EwaldAlpha;
  double3x3 inv_box = simulationBox.inverseCell;
  // At fixed geometry a lambda hop changes only the signed weight. A
  // paired atom contributes (s_new - s_old) q and has no group derivative
  // change. Keep the original spans for self, exclusion and ion terms.
  const bool rescaled = rescaledGroup || ((!hasDipoles || dipoles->tracked.empty()) &&
      std::ranges::equal(oldatoms, newatoms, [](const Atom& a, const Atom& b)
      { return a.groupId == b.groupId && a.charge == b.charge && a.position == b.position; }));
  const auto phaseOld = rescaled ? std::span<const Atom>{} : oldatoms;
  const std::size_t numberOfAtoms = newatoms.size() + phaseOld.size();

  std::size_t kx_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.x);
  std::size_t ky_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.y);
  std::size_t kz_max_unsigned = static_cast<std::size_t>(forceField.numberOfWaveVectors.z);

  std::make_signed_t<std::size_t> kx_max = static_cast<std::make_signed_t<std::size_t>>(kx_max_unsigned);
  std::make_signed_t<std::size_t> ky_max = static_cast<std::make_signed_t<std::size_t>>(ky_max_unsigned);

  const ReciprocalPrefactors& reciprocal = reciprocalPrefactors(forceField, simulationBox);
  const auto numberOfWaveVectors = reciprocal.factors.size();
  storedEik.reserveWaveVectors(numberOfWaveVectors);
  // the chained moves pass 'trialEik' as both the stored and the trial sums: every entry is read before it is
  // written below, and the group sums of such a trial must stay readable
  trialEik.beginFill(numberOfWaveVectors, storedEik);

  if (!rescaledGroup)
    Interactions::Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, phaseOld, newatoms, kx_max_unsigned,
                                        ky_max_unsigned, kz_max_unsigned, inv_box);

  std::size_t nvec = 0;
  std::pair<std::complex<double>, std::array<std::complex<double>, 4>> cksum_old;
  std::pair<std::complex<double>, std::array<std::complex<double>, 4>> cksum_new;
  // the per-wave-vector prefactors factor * exp(-k^2 / 4 alpha^2) / k^2 (one exponential each), their sum (the
  // Fourier sum of a unit charge) and the kz range of every (kx, ky) row are cached per box
  const std::vector<double>& prefactors = reciprocal.factors;
  singleIonFourierSum = reciprocal.sumOfFactors;
  // without group-tagged atoms among the moved ones the group sums do not change: the structure-factor update
  // and the dU/dlambda terms reduce to the change of the plain sum
  const auto tracked = [](const Atom& atom) { return atom.groupId != 0; };
  const bool movedAtomsHaveGroups = !rescaled && ((hasDipoles && !dipoles->tracked.empty()) ||
      std::ranges::any_of(oldatoms, tracked) || std::ranges::any_of(newatoms, tracked));
  // the signed charges of the moved atoms (old ones negative), folded into the eik_x * eik_y row of a (kx, ky)
  // pair so that the kz loop is one complex multiply-add per atom
  auto& signedCharges = reciprocalWork.signedCharges;
  auto& chargedEikXY = reciprocalWork.chargedEikXY;
  // The four sums A = sum xr zr, B = sum xi zi, C = sum xr zi, D = sum xi zr of a row per |kz| (x the charged
  // eik_x * eik_y, z the eik_z): both signs of kz follow from them, dS(+kz) = (A - B) + i (C + D) and
  // dS(-kz) = (A + B) + i (D - C), so one pass over the moved atoms serves two wave vectors.
  auto& rowPartialSums = reciprocalWork.rowPartialSums;
  if (rescaledGroup)
    trialEik.prepareGroupSums();
  else if (!movedAtomsHaveGroups)
  {
    signedCharges.resize(numberOfAtoms);
    chargedEikXY.resize(numberOfAtoms);
    for (std::size_t i = 0; i != phaseOld.size(); ++i)
      signedCharges[i] = -oldatoms[i].scalingCoulomb * oldatoms[i].charge;
    for (std::size_t i = 0; i != newatoms.size(); ++i)
    {
      const auto ds = newatoms[i].scalingCoulomb - (rescaled ? oldatoms[i].scalingCoulomb : 0.0);
      signedCharges[phaseOld.size() + i] = ds * newatoms[i].charge;
    }
    // An integer move copies active group sums along with each updated wave vector.
    if (storedEik.hasGroupSums) trialEik.prepareGroupSums();
    rowPartialSums.resize(kz_max_unsigned + 1);
  }
  const bool storedHasGroups = storedEik.hasGroupSums;
  const std::complex<double>* storedSums = storedEik.values().data();
  std::complex<double>* trialSums = trialEik.sum.data();
  const auto partials = [&](std::size_t m)
  {
    double a = 0.0, b = 0.0, c = 0.0, d = 0.0;
    for (std::size_t i = 0; i != numberOfAtoms; ++i)
    {
      const auto z = eik_z[numberOfAtoms * m + i];
      const double zr = z.real(), zi = z.imag();
      const double xr = chargedEikXY[i].real(), xi = chargedEikXY[i].imag();
      a += xr * zr;
      b += xi * zi;
      c += xr * zi;
      d += xi * zr;
    }
    if constexpr (hasDipoles) dipoles->addPartials(m, a, b, c, d);
    return std::array{a, b, c, d};
  };
  std::size_t rowIndex = 0;
  if (rescaledGroup)
  {
    const auto ds = scalingChange;
    for (std::size_t j = 0; j < numberOfWaveVectors; ++j)
    {
      const auto& groups = storedEik.groupSums[j];
      const auto delta = ds * groups[rescaledGroup - 1uz];
      const auto updated = storedSums[j] + delta;
      energy.ewald_fourier += prefactors[j] * (std::norm(updated) - std::norm(storedSums[j]));
      addFourierDUdlambda(energy, 2.0 * prefactors[j], delta, groups);
      trialSums[j] = updated;
      trialEik.groupSums[j] = groups;
    }
  }
  else for (std::make_signed_t<std::size_t> kx = 0; kx <= kx_max; ++kx)
  {
    for (std::make_signed_t<std::size_t> ky = -ky_max; ky <= ky_max; ++ky)
    {
      // the kz of this row inside the cut-offs; a row without any is passed over before its eik_x * eik_y
      const ReciprocalPrefactors::Row& row = reciprocal.rows[rowIndex++];
      if (row.kzFirst > row.kzLast) continue;

      const auto rowStart = nvec;
      const auto project = [&]
      {
        if constexpr (hasDipoles)
          if (!field.empty())
            Interactions::projectTrialRow(field, reciprocal, kx, ky, row, rowStart, trialSums,
                                             eik_xy.data() + phaseOld.size(), eik_z.data() + phaseOld.size(),
                                             numberOfAtoms);
      };
      Interactions::Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, numberOfAtoms, kx, ky);
      if constexpr (hasDipoles) dipoles->beginRow(kx, ky, movedAtomsHaveGroups);
      if (!movedAtomsHaveGroups)
      {
        for (std::size_t i = 0; i != numberOfAtoms; ++i) chargedEikXY[i] = signedCharges[i] * eik_xy[i];
      }

      if constexpr (hasDipoles)
      {
        // Integer translations and rotations usually have a symmetric row.
        // Consume both signs immediately, keeping the partials in registers.
        // The origin row skips k=0 and uses the general path below.
        if (!movedAtomsHaveGroups && !storedHasGroups && !omitInterInteractions &&
            row.kzFirst == -row.kzLast && (kx != 0 || ky != 0))
        {
          const auto update = [&](std::size_t index, std::complex<double> delta)
          {
            const auto stored = storedSums[index];
            const auto updated = stored + delta;
            energy.ewald_fourier += prefactors[index] * (std::norm(updated) - std::norm(stored));
            trialSums[index] = updated;
          };
          const auto last = static_cast<std::size_t>(row.kzLast);
          const auto middle = nvec + last;
          const auto zero = partials(0);
          update(middle, {zero[0] - zero[1], zero[2] + zero[3]});
          for (std::size_t m = 1; m <= last; ++m)
          {
            const auto [a, b, c, d] = partials(m);
            update(middle - m, {a + b, d - c});
            update(middle + m, {a - b, d + c});
          }
          nvec += 2 * last + 1;
          project();
          continue;
        }
      }

      for (std::make_signed_t<std::size_t> kz = row.kzFirst; kz <= row.kzLast; ++kz)
      {
        // Ommit kvec==0
        if (kx == 0 && ky == 0 && kz == 0) continue;

        if (!movedAtomsHaveGroups)
        {
          const std::size_t m = static_cast<std::size_t>(std::abs(kz));
          // A row is contiguous except for k=0. Only a positive kz
          // whose negative partner was in this row can reuse a reduction.
          if (kz <= 0 || -kz < row.kzFirst) rowPartialSums[m] = partials(m);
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

        if constexpr (hasDipoles) dipoles->accumulate(kz, cksum_new);
        double temp = prefactors[nvec];

        const std::complex<double>& storedSum = storedEik.values()[nvec];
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
      project();
    }
  }

  if (!omitInterInteractions)
  {
    const auto prefactor = Interactions::ewaldChargeSelfPrefactor(forceField.EwaldAlpha);
    addChargeSelfEnergy(energy, oldatoms, prefactor);
    addChargeSelfEnergy(energy, newatoms, -prefactor);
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

  if (newMolecule.size() != oldMolecule.size() || movedIndices.size() >= newMolecule.size())
  {
    return energyDifferenceEwaldFourier(eik_x, eik_y, eik_z, eik_xy, storedEik, trialEik, forceField, simulationBox,
                                        components, newMolecule, oldMolecule, netCharge, netChargeDerivativeExternal);
  }

  auto& isMoved = reciprocalWork.isMoved;
  auto& movedNew = reciprocalWork.movedNew;
  auto& movedOld = reciprocalWork.movedOld;
  isMoved.assign(newMolecule.size(), 0);
  movedNew.clear();
  movedOld.clear();
  movedNew.reserve(movedIndices.size());
  movedOld.reserve(movedIndices.size());
  for (std::size_t index : movedIndices)
  {
    isMoved[index] = true;
    movedNew.push_back(newMolecule[index]);
    movedOld.push_back(oldMolecule[index]);
  }

  // Fourier sum (and the structure-factor update into 'trialEik'), self energy, and net-charge correction: all of
  // these only involve the moved atoms, because an unmoved atom contributes identically to the new and the old
  // configuration.
  BD::Fourier* moved = nullptr;
  const auto& component = components[newMolecule.front().componentId];
  const bool single = newMolecule.size() == component.definedAtoms.size();
  if (single ? !component.bondDipoles.empty() : BD::enabled(components))
    moved = prepareDipoleChange(energy, forceField, simulationBox, components, newMolecule, oldMolecule, isMoved,
                                single ? movedIndices : std::span<const std::size_t>{});
  if (moved)
    energy += fourierSelfNetChargeDifference<true>(eik_x, eik_y, eik_z, eik_xy, storedEik, trialEik, forceField,
                                                   simulationBox, movedNew, movedOld, netCharge,
                                                   netChargeDerivativeExternal, moved);
  else
    energy += fourierSelfNetChargeDifference(eik_x, eik_y, eik_z, eik_xy, storedEik, trialEik, forceField, simulationBox,
                                             movedNew, movedOld, netCharge, netChargeDerivativeExternal);

  // The excluded intramolecular pairs with at least one moved atom: new configuration with sign +1, old
  // configuration with sign -1 (the convention of energyDifferenceEwaldFourier).
  if (forceField.omitInterInteractions ||
      (!forceField.usesEwaldFourier() && !forceField.usesRealSpaceChargeCorrections()))
  {
    return energy;
  }
  const auto pair = [&](std::size_t i, std::size_t j)
  {
    addChargeExclusionPairEnergy(energy, forceField, simulationBox, newMolecule[i], newMolecule[j], 1.0);
    addChargeExclusionPairEnergy(energy, forceField, simulationBox, oldMolecule[i], oldMolecule[j], -1.0);
  };
  if (single)
  {
    // The exclusion table stores both directions. Count a moved-moved pair only once.
    const auto& exclusions = component.intraMolecularPotentials.exclusions;
    for (const auto i : movedIndices)
      for (const auto j : exclusions.partnersOf(i))
        if (i < j || !isMoved[j]) pair(i, j);
  }
  else
    forEachExcludedPair(components, newMolecule, [&](std::size_t i, std::size_t j)
                        { if (isMoved[i] || isMoved[j]) pair(i, j); });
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
  // The host field is independent of the trial sum. Use the same signed charge/dipole
  // update as unpolarized moves, including group derivatives and the net-charge correction.
  computeEwaldFourierElectricFieldDifference(eik_x, eik_y, eik_z, eik_xy, fixedFrameworkStoredEik, storedEik, trialEik,
                                             forceField, simulationBox, electricFieldNew, electricFieldOld, newatoms,
                                             oldatoms);
  return energyDifferenceEwaldFourier(eik_x, eik_y, eik_z, eik_xy, storedEik, trialEik, forceField, simulationBox,
                                      components, newatoms, oldatoms, netCharge, netChargeDerivativeExternal);
}

void Interactions::computeEwaldFourierElectricFieldDifference(
    std::vector<std::complex<double>>&, std::vector<std::complex<double>>&, std::vector<std::complex<double>>&,
    std::vector<std::complex<double>>&, EwaldStructureFactor& fixedFrameworkStoredEik, EwaldStructureFactor&,
    EwaldStructureFactor&, const ForceField& forceField, const SimulationBox& simulationBox,
    std::span<double3> electricFieldNew, std::span<double3> electricFieldOld, std::span<const Atom> newatoms,
    std::span<const Atom> oldatoms)
{
  if (!forceField.useCharge || !forceField.usesEwaldFourier() || fixedFrameworkStoredEik.empty()) return;
  if (oldatoms.empty())
  {
    addEwaldFieldFromSums(forceField, simulationBox, newatoms, electricFieldNew, fixedFrameworkStoredEik, {});
    return;
  }
  // Gather both probe sets in a single traversal. Only negate the host contribution,
  // since the caller may already have accumulated a real-space field.
  auto& values = reciprocalWork.values;
  values.assign(newatoms.size() + oldatoms.size(), double3{});
  gatherEwaldField(forceField, simulationBox, newatoms, oldatoms, values, fixedFrameworkStoredEik, {}, 0);
  for (std::size_t i = 0; i < newatoms.size(); ++i) electricFieldNew[i] += values[i];
  for (std::size_t i = 0; i < oldatoms.size(); ++i) electricFieldOld[i] -= values[newatoms.size() + i];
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
  // The framework forces land in 'frameworkDynamics' when the caller gives one entry per framework atom. Without
  // (dcTST, legacy callers) the energies of a framework with mobile atoms are still complete: its forces go to a
  // scratch and are dropped, instead of its charges leaving the Fourier sum, the self term and the exclusion term.
  auto& scratchFrameworkDynamics = reciprocalWork.frameworkDynamics;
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
  double3x3 inv_box = simulationBox.inverseCell;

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
    addChargeExclusionGradient(energy, forceField, components, atomData, atomDynamics, &strainDerivative);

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

  const auto& cache = reciprocalPrefactors(forceField, simulationBox);
  fixedFrameworkStoredEik.reserveWaveVectors(cache.factors.size());

  Ewald::buildEikTables(eik_x, eik_y, eik_z, eik_xy, atoms, kx_max_unsigned, ky_max_unsigned, kz_max_unsigned,
                        inv_box);

  // Component energies use individual phases. They need neither the MC
  // signed projections nor the cached pair of kz sums.
  auto& hostDipoles = reciprocalWork.trial;
  auto& dipoles = reciprocalWork.table;
  hostDipoles.sites.clear();
  dipoles.sites.clear();
  const auto phases = [&](BD::Fourier& table)
  {
    Ewald::buildEikTables(table.x, table.y, table.z, table.xy, table.sites.size(), kx_max_unsigned, ky_max_unsigned,
                          kz_max_unsigned, inv_box, [&](std::size_t i) { return table.sites[i].position; });
  };
  const auto fixedSites = framework ? framework->bondDipoles.size() : 0;
  if (framework && !framework->bondDipoleDefinitions.empty())
  {
    hostDipoles.sites = framework->bondDipoles;
    if (liveFramework)
    {
      BD::appendMobile(hostDipoles.sites, *framework, simulationBox, frameworkAtoms);
      const auto mobile = std::span(hostDipoles.sites).subspan(fixedSites);
      RunningEnergy internal;
      BD::hostInternal(internal, forceField, simulationBox, *framework, frameworkAtoms, mobile, frameworkDynamics,
                       &strainDerivative);
    }
    phases(hostDipoles);
  }
  if (BD::enabled(components))
  {
    BD::append(dipoles.sites, components, atomData);
    phases(dipoles);
    RunningEnergy corrections;
    BD::corrections(corrections, forceField, components, atomData, dipoles.sites, 1.0, &energy);
  }
  auto& cksum = reciprocalWork.componentSums;
  cksum.resize(numberOfComponents);
  cache.forEachWave(
      [&](std::ptrdiff_t kx, std::ptrdiff_t ky)
      {
        Ewald::fillEikXYRow(eik_xy, eik_x, eik_y, numberOfAtoms, kx, ky);
        if (!dipoles.sites.empty())
          Ewald::fillEikXYRow(dipoles.xy, dipoles.x, dipoles.y, dipoles.sites.size(), kx, ky);
        if (!hostDipoles.sites.empty())
          Ewald::fillEikXYRow(hostDipoles.xy, hostDipoles.x, hostDipoles.y, hostDipoles.sites.size(), kx, ky);
      },
      [&](std::size_t nvec, std::ptrdiff_t kz, double3 rk, double temp)
      {
        const double rksq = rk.length_squared();
        std::complex<double> test{0.0, 0.0};
        std::complex<double> mobileFrameworkSum{0.0, 0.0};
        std::fill(cksum.begin(), cksum.end(), std::complex<double>(0.0, 0.0));
        for (std::size_t i = 0; i != numberOfAtoms; ++i)
        {
          const double charge = atoms[i].charge;
          const double scaling = atoms[i].scalingCoulomb;
          const std::complex<double> contribution = scaling * charge * Ewald::eikPhase(eik_z, eik_xy, numberOfAtoms, i, kz);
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

        for (std::size_t i = 0; i < dipoles.sites.size(); ++i)
        {
          const auto& d = dipoles.sites[i];
          const auto contribution = dipoles.source(i, rk, kz);
          test += contribution;
          cksum[atomData[d.a].componentId] += contribution;
        }

        for (std::size_t i = fixedSites; i < hostDipoles.sites.size(); ++i)
        {
          const auto contribution = hostDipoles.source(i, rk, kz);
          mobileFrameworkSum += contribution;
          test += contribution;
        }
        std::complex<double> rigidSum{};
        if (useFixedFrameworkEik) rigidSum = fixedFrameworkStoredEik.values()[nvec];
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
          const auto cki = Ewald::eikPhase(eik_z, eik_xy, numberOfAtoms, i, kz);
          const double charge = atoms[i].charge;
          const double scaling = atoms[i].scalingCoulomb;

          const std::complex<double> field = omitInterInteractions ? rigidSum : test;
          addGradient(i, -(scaling * charge * 2.0 * temp * (cki.imag() * field.real() - cki.real() * field.imag()) *
                           rk));
        }

        // At fixed molecular orientation only the midpoint and k change. The latter also
        // differentiates the projection k.mu in the amplitude, in addition to the usual prefactor.
        for (std::size_t i = 0; i < dipoles.sites.size(); ++i)
        {
          const auto& d = dipoles.sites[i];
          const auto phase = Ewald::eikPhase(dipoles.z, dipoles.xy, dipoles.sites.size(), i, kz);
          const auto product = 2.0 * temp * d.scaling * phase * std::conj(omitInterInteractions ? rigidSum : test);
          BD::addCenterGradient(atomDynamics, d, -product.real() * double3::dot(rk, d.moment) * rk);
          accumulateStrainDerivative(strainDerivative, d.moment, product.imag() * rk);
        }

        // A framework bond deforms with the cell. The affine changes of k and the bond
        // cancel in their dot product, leaving the normalization of the bond direction.
        // Only the guest field acts here because the rigid host energy is subtracted.
        for (std::size_t i = 0; i < hostDipoles.sites.size(); ++i)
        {
          const auto& mu = hostDipoles.sites[i].moment;
          if (mu.length_squared() == 0.0) continue;
          const auto phase = Ewald::eikPhase(hostDipoles.z, hostDipoles.xy, hostDipoles.sites.size(), i, kz);
          const auto product = 2.0 * temp * phase * std::conj(i < fixedSites ? test - rigidSum : test);
          if (i >= fixedSites)
            BD::hostGradient(frameworkAtoms, frameworkDynamics, hostDipoles.sites[i],
                             -product.real() * double3::dot(rk, mu) * rk, -product.imag() * rk, fixedFrameworkAtomCount);
          accumulateStrainDerivative(strainDerivative, mu,
                                     (product.imag() * double3::dot(rk, mu) / mu.length_squared()) * mu);
        }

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
      });

  if (!omitInterInteractions)
  {
    // Subtract self-energy
    double prefactor_self = Interactions::ewaldChargeSelfPrefactor(forceField.EwaldAlpha);
    for (std::size_t i = 0; i != atomData.size(); ++i)
    {
      double charge = atomData[i].charge;
      double scaling = atomData[i].scalingCoulomb;
      std::size_t comp = static_cast<std::size_t>(atomData[i].componentId);
      energy.componentEnergy(comp, comp).CoulombicFourier -=
          EnergyDuDlambda(prefactor_self * scaling * charge * scaling * charge, 0.0);
    }

    // Subtract exclusion-energy (the excluded intramolecular pairs only), with gradient and strain derivative
    addChargeExclusionGradient(energy, forceField, components, atomData, atomDynamics, &strainDerivative);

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
      Interactions::ewaldIonCorrection(forceField.EwaldAlpha, cache.sumOfFactors);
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

  // The stored sum already contains the fixed framework dipoles. Only
  // mobile framework and intermolecular guest sources enter the live sum.
  BD::Fourier moments;
  if (liveFramework) BD::appendMobile(moments.sites, *framework, simulationBox, frameworkAtoms);
  const auto hostCount = moments.sites.size();
  if (!omitInterInteractions && BD::enabled(components))
    BD::append(moments.sites, components, moleculeAtomPositions);
  if (!moments.sites.empty()) moments.prepare(forceField, inv_box);

  // The derivative with respect to a scaled charge is the interaction of
  // a unit probe with each moment. Exclusions use the unwrapped separation.
  const auto addPotential = [&](std::span<const BD::Site> sites, bool guest)
  {
    for (const auto& d : sites)
    {
      if (d.scaling == 0.0) continue;
      for (std::size_t j = 0; j < moleculeAtomPositions.size(); ++j)
      {
        const Atom& atom = moleculeAtomPositions[j];
        const bool excluded = guest && atom.componentId == moleculeAtomPositions[d.a].componentId &&
                              atom.moleculeId == moleculeAtomPositions[d.a].moleculeId;
        auto r = atom.position - d.position;
        if (!excluded) r = simulationBox.applyPeriodicBoundaryConditions(r);
        const double rr = r.length_squared();
        if (!excluded && rr >= forceField.cutOffCoulomb * forceField.cutOffCoulomb) continue;
        const double f = BD::radial(forceField.EwaldAlpha, rr, excluded)[1];
        electricPotentialMolecules[j] += BD::chargeDipole(f, d.scaling, d.moment, r);
      }
    }
  };
  if (framework) addPotential(framework->bondDipoles, false);
  addPotential(std::span(moments.sites).first(hostCount), false);
  addPotential(std::span(moments.sites).subspan(hostCount), true);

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
      if (!moments.sites.empty()) moments.beginRow(kx, ky);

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

          if (!moments.sites.empty()) liveSum += moments.sum(kz);

          // the lab-fixed framework atoms (none stored: no fixed framework, or not yet precomputed)
          const std::complex<double> rigid =
              nvec < fixedFrameworkStoredEik.size() ? fixedFrameworkStoredEik.values()[nvec] : std::complex<double>{};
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
    double prefactor_self = Interactions::ewaldChargeSelfPrefactor(forceField.EwaldAlpha);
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
  const double uIon = Interactions::ewaldIonCorrection(alpha, singleIonFourierSum);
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
    std::span<const Atom> frameworkAtoms, EwaldStructureFactor* frameworkField)
{
  return fourierEnergyAndField<true>(eik_x, eik_y, eik_z, eik_xy, fixedFrameworkStoredEik, storedEik, forceField,
                                     simulationBox, components, moleculeAtomPositions, netChargeFramework, framework,
                                     frameworkAtoms, electricFieldMolecules, frameworkField);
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
