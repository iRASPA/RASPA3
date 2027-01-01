#include <gtest/gtest.h>

import std;

import int3;
import double3;
import double3x3;
import units;
import atom;
import atom_dynamics;
import pseudo_atom;
import vdwparameters;
import forcefield;
import framework;
import component;
import system;
import simulationbox;
import running_energy;
import finite_value;
import bond_dipole_definition;
import interactions_bond_dipole;
import interactions_dipole_tensor;
import interactions_polarization;
import interactions_polarization_damping;
import interactions_polarization_operator;
import interactions_direct_polarization;
import interactions_mutual_polarization;
import mc_moves_electrostatics;
import mc_moves_move_types;
import mc_moves_parallel_tempering_swap;

namespace
{
using P = ForceFieldSettings::Polarization;
namespace Pol = Interactions::Polarization;
namespace BD = Interactions::BondDipoles;

// (made from the bits: the compiler takes it that such values do not occur)
const double notANumber = std::bit_cast<double>(std::uint64_t{0x7FF8000000000000ull});
const double positiveInfinity = std::bit_cast<double>(std::uint64_t{0x7FF0000000000000ull});
const double negativeInfinity = std::bit_cast<double>(std::uint64_t{0xFFF0000000000000ull});

bool isFiniteVector(const double3& v) { return isFiniteValue(v.x) && isFiniteValue(v.y) && isFiniteValue(v.z); }

// A sodium and a chloride ion with polarizability volumes of 1.5 and 3 cubic Angstrom, with the mutual or the
// direct response.
System ionPair(bool mutual, double temperature = 300.0)
{
  ForceField ff({{"Na+", false, 22.99, 1.0, 1.5, 11, false}, {"Cl-", false, 35.45, -1.0, 3.0, 17, false}},
                {{15.0966, 2.65755}, {142.562, 3.51932}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0,
                true, false, true);
  ff.computePolarization = ff.useEwaldGuestPolarization = true;
  ff.omitInterPolarization = false;
  ff.automaticEwald = false;
  ff.EwaldAlpha = 0.30;
  ff.numberOfWaveVectors = {9, 9, 9};
  if (mutual) ff.settings.polarization = {P::Model::Mutual, P::Damping::Thole, 0.39, 1.e-12, 100};
  const auto na = Component::makeIon(ff, 0, "Na+", 0, 1.0);
  const auto cl = Component::makeIon(ff, 1, "Cl-", 1, -1.0);
  const std::vector<std::vector<double3>> positions{{{5, 5, 5}}, {{8.5, 6, 5.2}}};
  return System(ff, SimulationBox(26.0, 26.0, 26.0), false, temperature, 1e5, 1.0, {}, {na, cl}, positions, {0, 0}, 5);
}

// Two carbon dioxide molecules, five Angstrom apart, of which the carbon atoms alone are polarizable.
System carbonDioxidePair(bool reciprocalField)
{
  ForceField ff = ForceField::makeZeoliteForceField(10.0, true, false, true);
  ff.automaticEwald = false;
  ff.EwaldAlpha = 0.30;
  ff.numberOfWaveVectors = int3(9, 9, 9);
  ff.useEwaldRealSpaceTable = false;
  ff.computePolarization = true;
  ff.omitInterPolarization = false;
  ff.useEwaldGuestPolarization = reciprocalField;
  for (auto& type : ff.pseudoAtoms) type.polarizability = 0.0;
  ff.pseudoAtoms[*ff.findPseudoAtom("C_co2")].polarizability = 0.8;
  const Component c = Component::makeCO2(ff, 0, true);
  System s(ff, SimulationBox(26.0, 28.0, 30.0), false, 300.0, 1e4, 1.0, {}, {c}, {}, {2}, 5);
  auto a = s.spanOfMoleculeAtoms();
  a[1].position = {2.0, 3.0, 5.0};
  a[4].position = {6.1, 5.0, 6.7};
  a[0].position = a[1].position - double3(0.0, 0.0, 1.149);
  a[2].position = a[1].position + double3(0.0, 0.0, 1.149);
  a[3].position = a[4].position - double3(1.149, 0.0, 0.0);
  a[5].position = a[4].position + double3(1.149, 0.0, 0.0);
  return s;
}

// Puts values that are no numbers in the stored field of every site without polarizability, and says how many.
std::size_t spoilFieldOfSitesWithoutPolarizability(System& s)
{
  const auto atoms = s.spanOfMoleculeAtoms();
  const auto field = s.spanOfMoleculeElectricField();
  std::size_t count = 0;
  for (std::size_t i = 0; i < atoms.size(); ++i)
  {
    if (s.forceField.pseudoAtoms[atoms[i].type].polarizability != 0.0) continue;
    field[i] = double3(notANumber, positiveInfinity, negativeInfinity);
    ++count;
  }
  return count;
}
}  // namespace

// The Thole screening of the response of two induced moments to each other had a width from the polarizabilities
// times the Coulomb couplings of the two sites, where the screening of the permanent field has it from the
// polarizabilities alone: the exponent grew as one over the root of the couplings, and a site that was being
// decoupled lost its screening on the way.
TEST(polarization_dipole_and_polymer_fixes,
     the_thole_width_of_the_induced_response_does_not_follow_the_coupling_of_the_sites)
{
  System s = ionPair(true);
  const auto& ff = s.forceField;
  auto atoms = s.spanOfMoleculeAtoms();
  ASSERT_EQ(atoms.size(), 2uz);
  // close enough for the screening to matter: t = a r^3 is 0.9 here
  atoms[1].position = atoms[0].position + double3(1.3, 0.9, -0.6);
  const double rr = (atoms[0].position - atoms[1].position).length_squared();

  Pol::Operator full;
  full.prepare(ff, s.simulationBox, atoms);
  ASSERT_EQ(full.pairs.size(), 1uz);
  // the width of the permanent field: the root of the product of the two volumes
  const auto expected = Pol::dampedRadial(ff.EwaldAlpha, rr, 0.39 / std::sqrt(1.5 * 3.0));
  // The operator divides the polarizabilities by the conversion factor and multiplies it back in: its exponent,
  // and t = a r^3 = 0.9 with it, is a few rounding errors off the one above. The screening function of the third
  // factor is what two terms eight times its size leave, and takes those errors and the rounding of its own terms
  // up to some thirty times the rounding of a double on either side; the bound is four times the two together.
  const double rounding = 256.0 * std::numeric_limits<double>::epsilon();
  EXPECT_NEAR(full.pairs[0].f1, expected[1], rounding * std::abs(expected[1]));
  EXPECT_NEAR(full.pairs[0].f2, expected[2], rounding * std::abs(expected[2]));
  EXPECT_NEAR(full.pairs[0].f3, expected[3], rounding * std::abs(expected[3]));

  for (const auto [first, second] : {std::pair{0.6, 0.35}, std::pair{1.0, 0.05}, std::pair{1.0e-3, 1.0e-3}})
  {
    atoms[0].scalingCoulomb = first;
    atoms[1].scalingCoulomb = second;
    Pol::Operator partial;
    partial.prepare(ff, s.simulationBox, atoms);
    ASSERT_EQ(partial.pairs.size(), 1uz) << first << " " << second;
    // a site decouples through its polarizability ...
    EXPECT_DOUBLE_EQ(partial.alpha[0], first * full.alpha[0]);
    EXPECT_DOUBLE_EQ(partial.alpha[1], second * full.alpha[1]);
    // ... and the tensor between the two sites stays the one of the full sites, to the last bit
    EXPECT_EQ(partial.pairs[0].f1, full.pairs[0].f1) << first << " " << second;
    EXPECT_EQ(partial.pairs[0].f2, full.pairs[0].f2) << first << " " << second;
    EXPECT_EQ(partial.pairs[0].f3, full.pairs[0].f3) << first << " " << second;
  }
}

// The same through the solve: without reciprocal modes and with a vanishing splitting parameter a pair in free
// space is three 2 x 2 systems, (1 / (s alpha))_i mu_i - T mu_j = E_i, whose tensor T has the width of the full
// sites whatever the couplings s are.
TEST(polarization_dipole_and_polymer_fixes, partly_coupled_sites_solve_their_moments_with_the_width_of_the_full_sites)
{
  System s = ionPair(true);
  auto& ff = s.forceField;
  ff.numberOfWaveVectors = {0, 0, 0};
  ff.EwaldAlpha = 1.e-10;
  auto atoms = s.spanOfMoleculeAtoms();
  ASSERT_EQ(atoms.size(), 2uz);
  const double r = 1.7;
  atoms[1].position = atoms[0].position + double3(r, 0, 0);
  const std::array field{double3(2, 1, -3), double3(-1, 0, 4)};
  const double c = Units::CoulombicConversionFactor;
  const double v = r * r * r;
  const double t = 0.39 * v / std::sqrt(1.5 * 3.0);
  const double decay = std::exp(-t);
  for (const auto [first, second] : {std::pair{1.0, 1.0}, std::pair{0.6, 0.35}, std::pair{1.0, 0.05}})
  {
    atoms[0].scalingCoulomb = first;
    atoms[1].scalingCoulomb = second;
    const auto solution = Pol::solve(ff, s.simulationBox, atoms, field);
    for (std::size_t k = 0; k < 3; ++k)
    {
      const double a = 1.0 / (first * 1.5), b = 1.0 / (second * 3.0);
      const double off = (1.0 - decay - (k == 0 ? 3.0 * (1.0 - (1.0 + t) * decay) : 0.0)) / v;
      const double det = a * b - off * off;
      // The solver stops at a relative residual of 1e-12 in the norm of the response. With fields of a few units,
      // polarizabilities down to 0.15 and no eigenvalue of these systems under 0.2 that leaves less than 4e-11 in
      // a moment.
      EXPECT_NEAR(c * solution.moments[0][k], (b * field[0][k] - off * field[1][k]) / det, 1.e-10)
          << first << " " << second << " " << k;
      EXPECT_NEAR(c * solution.moments[1][k], (a * field[1][k] - off * field[0][k]) / det, 1.e-10)
          << first << " " << second << " " << k;
    }
  }
}

// The damped radial factors divide screening functions that fall as t = a r^3 and its square by powers of r up
// to the ninth. Under 1e-50 Angstrom the squares and the powers were nought and c / r^3 an infinity: the factors
// were no numbers, for two sites that nothing keeps apart. Below 1e-10 Angstrom the powers are cancelled: the
// first two factors go to -c a and to nought, the other two, which grow without bound, are held at 1e-10.
TEST(polarization_dipole_and_polymer_fixes, the_damped_radial_factors_are_numbers_down_to_the_smallest_separations)
{
  const double c = Units::CoulombicConversionFactor;
  const double epsilon = std::numeric_limits<double>::epsilon();
  // Rounding: a few products for the first two factors. The third is a difference of 0.5 and 0.6 that leaves
  // a tenth, the fourth one of 0.5, 0.6 and 3/35 that leaves a seventieth: ten and seventy times the rounding of
  // the terms.
  const std::array<double, 5> rounding{0.0, 8.0 * epsilon, 8.0 * epsilon, 32.0 * epsilon, 256.0 * epsilon};
  for (const double exponent : {0.05, 0.39, 2.0})
  {
    const double aa = c * exponent * exponent;
    for (const double r : {3.0e-11, 1.0e-30, 2.7e-54, 1.0e-60, 1.0e-81, 2.0e-102, 1.0e-108, 1.0e-150})
    {
      // Without an Ewald part the factors are those of the screening alone. Here t is below 1e-31 and the
      // screening functions are their first terms: t, t^2 / 2, -t^2 / 10 and -t^2 / 70.
      const auto f = Pol::dampedRadial(0.0, r * r, exponent);
      for (std::size_t n = 0; n != 5; ++n) EXPECT_TRUE(isFiniteValue(f[n])) << "f[" << n << "] at " << r;
      EXPECT_NEAR(f[1], -c * exponent, rounding[1] * c * exponent) << r;
      EXPECT_NEAR(f[2], 1.5 * aa * r, rounding[2] * 1.5 * aa * r) << r;
      EXPECT_NEAR(f[3], 1.5 * aa / 1.0e-10, rounding[3] * 1.5 * aa / 1.0e-10) << r;
      EXPECT_NEAR(f[4], -1.5 * aa / 1.0e-30, rounding[4] * 1.5 * aa / 1.0e-30) << r;

      // with an Ewald part they come on top of its exclusion factors, which are finite at nought
      const auto g = Pol::dampedRadial(0.3, r * r, exponent);
      const auto e = Interactions::DipoleTensor::radial(0.3, r * r, true);
      for (std::size_t n = 1; n != 5; ++n)
      {
        EXPECT_TRUE(isFiniteValue(g[n])) << "f[" << n << "] at " << r;
        EXPECT_NEAR(g[n], e[n] + f[n], 4.0 * epsilon * (std::abs(e[n]) + std::abs(f[n]))) << n << " at " << r;
      }
    }

    // The two forms are one function where the one takes over from the other: across 1e-10 Angstrom the factors
    // change by the one rounding step of the squared separation (up to four and a half steps for a ninth power
    // of r) and by the rounding of the two forms.
    const double above = 1.0e-20;
    const double below = std::nextafter(above, 0.0);
    const auto upper = Pol::dampedRadial(0.0, above, exponent);
    const auto lower = Pol::dampedRadial(0.0, below, exponent);
    for (std::size_t n = 1; n != 5; ++n)
    {
      EXPECT_NEAR(lower[n], upper[n], (2.0 * rounding[n] + 8.0 * epsilon) * std::abs(upper[n]))
          << "f[" << n << "], exponent " << exponent;
    }
  }
}

// dU/dlambda of the polarization multiplies the stored field of every target with its polarizability. A site
// without one (here the oxygen atoms) may hold anything in its field: nought times a value that is no number is
// no number, and it took the whole derivative with it.
TEST(polarization_dipole_and_polymer_fixes,
     the_lambda_derivative_of_the_polarization_passes_by_the_field_of_a_site_without_polarizability)
{
  for (const bool reciprocalField : {false, true})
  {
    System s = carbonDioxidePair(reciprocalField);
    for (Atom& atom : s.spanOfMoleculeAtoms().first(3)) atom.setScalingToFractional(0.64, 1);
    s.runningEnergies = s.computeTotalEnergies();
    const double reference = Interactions::computePolarizationDUdlambda(s, 1);
    ASSERT_TRUE(isFiniteValue(reference));
    // (there is something to lose: the carbon atoms polarize)
    ASSERT_GT(std::abs(reference), 0.0);

    ASSERT_EQ(spoilFieldOfSitesWithoutPolarizability(s), 4uz);
    const double value = Interactions::computePolarizationDUdlambda(s, 1);
    EXPECT_TRUE(isFiniteValue(value)) << "reciprocal field " << reciprocalField;
    // the sites that are passed by added nought before: the same sum
    EXPECT_EQ(value, reference) << "reciprocal field " << reciprocalField;
  }
}

// The same in the energy of a step of the coupling at fixed positions: the change of the polarizability of each
// atom of the molecule times its field squared.
TEST(polarization_dipole_and_polymer_fixes,
     a_step_of_the_coupling_passes_by_the_field_of_a_site_without_polarizability)
{
  System s = carbonDioxidePair(false);
  s.runningEnergies = s.computeTotalEnergies();
  const auto molecule = s.spanOfMolecule(0, 0);
  const std::vector<Atom> removed(molecule.begin(), molecule.end());
  std::vector<Atom> added = removed;
  for (Atom& atom : added) atom.scalingCoulomb = 0.6;

  // the change of the polarization energy from two full evaluations
  System changed = s;
  for (Atom& atom : changed.spanOfMolecule(0, 0)) atom.scalingCoulomb = 0.6;
  const double expected = changed.computeTotalEnergies().polarization - s.runningEnergies.polarization;
  ASSERT_GT(std::abs(expected), 0.0);

  Interactions::PolarizationTrial trial;
  const double reference = trial.evaluate(s, added, removed);
  // Both are sums of some dozens of rounded terms, in which the fields of the charges of a molecule cancel to a
  // tenth: a few hundred rounding errors of the energy, of which the bound is ten times.
  const double rounding = 1.0e-12 * std::abs(s.runningEnergies.polarization);
  EXPECT_NEAR(reference, expected, rounding);

  ASSERT_EQ(spoilFieldOfSitesWithoutPolarizability(s), 4uz);
  const double value = trial.evaluate(s, added, removed);
  EXPECT_TRUE(isFiniteValue(value));
  EXPECT_EQ(value, reference);

  // when the slot of the molecule holds the coupling of the trial already, the step is taken in two parts
  for (Atom& atom : s.spanOfMolecule(0, 0)) atom.scalingCoulomb = 0.6;
  const double live = trial.evaluate(s, added, removed);
  EXPECT_TRUE(isFiniteValue(live));
  EXPECT_NEAR(live, reference, rounding);
}

// And in the gradients of the exclusions of the permanent field, which contract the field of a probe with its
// polarizability to a moment.
TEST(polarization_dipole_and_polymer_fixes,
     the_exclusion_gradients_take_no_moment_from_the_field_of_a_site_without_polarizability)
{
  System s = carbonDioxidePair(true);
  const auto& ff = s.forceField;
  const auto atoms = s.spanOfMoleculeAtoms();
  std::vector<double3> field(atoms.size());
  for (std::size_t i = 0; i < atoms.size(); ++i)
    field[i] = double3(0.3 + 0.1 * static_cast<double>(i), -0.2, 0.5 - 0.05 * static_cast<double>(i));
  std::vector<AtomDynamics> reference(atoms.size());
  Pol::permanentExclusions(ff, s.components, atoms, field, {}, reference);
  // (the carbon atoms have a moment, and their gradients are there)
  ASSERT_GT(reference[1].gradient.length(), 0.0);

  for (std::size_t i = 0; i < atoms.size(); ++i)
  {
    if (ff.pseudoAtoms[atoms[i].type].polarizability == 0.0)
      field[i] = double3(notANumber, positiveInfinity, negativeInfinity);
  }
  std::vector<AtomDynamics> dynamics(atoms.size());
  Pol::permanentExclusions(ff, s.components, atoms, field, {}, dynamics);
  for (std::size_t i = 0; i < atoms.size(); ++i)
  {
    EXPECT_TRUE(isFiniteVector(dynamics[i].gradient)) << "atom " << i;
    EXPECT_EQ(dynamics[i].gradient.x, reference[i].gradient.x) << "atom " << i;
    EXPECT_EQ(dynamics[i].gradient.y, reference[i].gradient.y) << "atom " << i;
    EXPECT_EQ(dynamics[i].gradient.z, reference[i].gradient.z) << "atom " << i;
  }
}

// Replica exchange takes the polarization of a configuration from its stored field, also for the energy under the
// Hamiltonian of the other replica (solute tempering), and has no term for the energies of PHAST. The drivers
// refuse both through the input reader; a system that was handed to the swap itself was exchanged on the
// direct-polarization difference where its running energies hold the mutual one.
TEST(polarization_dipole_and_polymer_fixes, replica_exchange_refuses_mutual_polarization_and_phast)
{
  // the direct response is exchanged, across temperatures and with solute tempering
  const System direct = ionPair(false);
  EXPECT_FALSE(MC_Moves::parallelTemperingUnsupportedReason(direct, false).has_value());
  EXPECT_FALSE(MC_Moves::parallelTemperingUnsupportedReason(direct, true).has_value());

  System mutual = ionPair(true);
  EXPECT_TRUE(MC_Moves::parallelTemperingUnsupportedReason(mutual, false).has_value());
  EXPECT_TRUE(MC_Moves::parallelTemperingUnsupportedReason(mutual, true).has_value());
  mutual.runningEnergies = mutual.computeTotalEnergies();
  System warmer = ionPair(true, 350.0);
  warmer.runningEnergies = warmer.computeTotalEnergies();
  EXPECT_FALSE(MC_Moves::ParallelTemperingLogAcceptance(mutual, warmer).has_value());

  // solute tempering: no energy of the configuration under the scaled Hamiltonian, and no acceptance
  System scaled = mutual;
  scaled.scaleSoluteHamiltonian(0, 0.36);
  EXPECT_FALSE(MC_Moves::ParallelTemperingSoluteHamiltonianChange(mutual, scaled).has_value());
  EXPECT_FALSE(MC_Moves::ParallelTemperingSoluteHamiltonianChange(scaled, mutual).has_value());
  EXPECT_FALSE(MC_Moves::ParallelTemperingLogAcceptance(mutual, scaled).has_value());

  for (const bool dispersion : {false, true})
  {
    System phast = ionPair(false);
    (dispersion ? phast.forceField.phastMBD : phast.forceField.phastMutualPolarization) = true;
    EXPECT_TRUE(MC_Moves::parallelTemperingUnsupportedReason(phast, false).has_value()) << dispersion;
    EXPECT_TRUE(MC_Moves::parallelTemperingUnsupportedReason(phast, true).has_value()) << dispersion;
  }
}

// A step of the coupling of a molecule at fixed positions ended, under mutual polarization, with the difference
// of the direct polarization, where the running energies hold the energy of the self-consistent moments: it is
// refused as the other fractional trials are. A trial that changes no coupling is not.
TEST(polarization_dipole_and_polymer_fixes, a_step_of_the_coupling_is_refused_under_mutual_polarization)
{
  System s = ionPair(true);
  s.runningEnergies = s.computeTotalEnergies();
  const auto molecule = s.spanOfMolecule(0, 0);
  const std::vector<Atom> current(molecule.begin(), molecule.end());
  std::vector<Atom> scaled = current;
  for (Atom& atom : scaled) atom.scalingCoulomb = 0.5;

  MC_Moves::ElectrostaticTrial step;
  EXPECT_THROW((void)step.rescale(s, scaled, current), std::runtime_error);

  MC_Moves::ElectrostaticTrial still;
  RunningEnergy difference;
  EXPECT_NO_THROW(difference = still.displace(s, s.components[0], Move::Types::Translation, current, current));
  // (two solves of the same system, each to a relative residual of 1e-12: the bound is that of the moments in the
  // test of the partly coupled sites, for a pair that is twice as far apart)
  EXPECT_NEAR(difference.polarization, 0.0, 1.0e-10 * std::abs(s.runningEnergies.polarization));

  // with the direct response the step has its energy
  System direct = ionPair(false);
  direct.runningEnergies = direct.computeTotalEnergies();
  const auto ion = direct.spanOfMolecule(0, 0);
  const std::vector<Atom> before(ion.begin(), ion.end());
  std::vector<Atom> after = before;
  for (Atom& atom : after) atom.scalingCoulomb = 0.5;
  MC_Moves::ElectrostaticTrial allowed;
  EXPECT_NO_THROW((void)allowed.rescale(direct, after, before));
}

namespace
{
struct Sources
{
  bool hostCharges, hostDipoles, guestCharges, guestDipoles;
  std::size_t guests;
};

// A framework of four sites and one or two carbon dioxide molecules, in the cell 'deformation' times one of
// 26 x 28 x 30 Angstrom. The sites of the framework follow the cell (their fractional positions are fixed), a
// molecule moves as a whole with its carbon atom. Every pair is within seven Angstrom, and the images are beyond
// the cut-off of ten by more than six.
System hostAndGuests(const Sources& sources, const double3x3& deformation)
{
  ForceField ff = ForceField::makeZeoliteForceField(10.0, true, false, true);
  ff.automaticEwald = false;
  ff.EwaldAlpha = 0.30;
  ff.numberOfWaveVectors = int3(9, 9, 9);
  ff.useEwaldRealSpaceTable = false;
  const auto type = static_cast<std::uint16_t>(*ff.findPseudoAtom("O"));
  const double q = sources.hostCharges ? 1.0 : 0.0;
  const std::vector<Atom> unit = {Atom({0.40, 0.45, 0.50}, 0.35 * q, 1.0, 0, type, 0, 0, true),
                                  Atom({0.44, 0.50, 0.47}, -0.35 * q, 1.0, 0, type, 0, 0, true),
                                  Atom({0.52, 0.40, 0.55}, 0.20 * q, 1.0, 0, type, 0, 0, true),
                                  Atom({0.47, 0.56, 0.60}, -0.20 * q, 1.0, 0, type, 0, 0, true)};
  Framework host(ff, "host", SimulationBox(deformation * SimulationBox(26.0, 28.0, 30.0).cell), 1, unit, unit,
                 {1, 1, 1});
  if (sources.hostDipoles) host.setBondDipoles({{0, 1, 0.31}, {2, 3, -0.20}});
  Component c = Component::makeCO2(ff, 0, sources.guestCharges);
  if (sources.guestDipoles) c.bondDipoles = {{0, 1, -0.22}, {1, 2, 0.12}};
  System s(ff, std::nullopt, false, 300.0, 1.e4, 1.0, {host}, {c}, {}, {sources.guests}, 5);
  auto a = s.spanOfMoleculeAtoms();
  const std::array centers{double3(9.0, 12.5, 14.0), double3(13.5, 15.0, 17.0)};
  const std::array axes{double3(0.0, 0.0, 1.149), double3(1.149, 0.0, 0.0)};
  for (std::size_t m = 0; m < sources.guests; ++m)
  {
    a[3 * m + 1].position = deformation * centers[m];
    a[3 * m].position = a[3 * m + 1].position - axes[m];
    a[3 * m + 2].position = a[3 * m + 1].position + axes[m];
  }
  return s;
}

double realSpaceDipoleEnergy(const System& s)
{
  const auto atoms = s.spanOfMoleculeAtoms();
  std::vector<BD::Site> sites;
  BD::append(sites, s.components, atoms);
  return BD::real<false>(s.forceField, s.simulationBox, s.spanOfFrameworkAtoms(), atoms, sites, atoms, sites, nullptr,
                         nullptr, nullptr, {}, s.frameworkWithBondDipoles())
      .potentialEnergy();
}
}  // namespace

// The molecular virial of the real-space bond-dipole energy with a framework: under a strain the sites of the
// framework follow the cell, the dipoles of the framework turn with their bonds, and a guest moves as a whole
// with its centre. The centres are given by guest atom: for a pair with a framework site the centre was read
// with the index of the framework atom (that of some guest, or what lies behind the array), and the pairs of a
// framework dipole with a guest charge and the turning of the framework dipoles were not in the virial at all.
TEST(polarization_dipole_and_polymer_fixes,
     the_molecular_virial_of_the_bond_dipoles_with_a_framework_is_the_strain_derivative_of_the_energy)
{
  for (const Sources& sources :
       {Sources{false, true, true, false, 2},  // framework dipoles with guest charges
        Sources{true, false, false, true, 1},  // guest dipoles with framework charges (more of them than guest atoms)
        Sources{false, true, false, true, 2},  // guest dipoles with framework dipoles
        Sources{true, true, true, true, 2},    // all of them, and the guests with each other
        Sources{true, true, true, true, 1}})
  {
    const std::string name = std::format("framework charges {} dipoles {}, guest charges {} dipoles {}, {} guests",
                                         sources.hostCharges, sources.hostDipoles, sources.guestCharges,
                                         sources.guestDipoles, sources.guests);
    System s = hostAndGuests(sources, double3x3::identity());
    const auto atoms = s.spanOfMoleculeAtoms();
    std::vector<BD::Site> sites;
    BD::append(sites, s.components, atoms);
    std::vector<AtomDynamics> dynamics(atoms.size());
    // the point a molecule moves with: its carbon atom
    std::vector<double3> center(atoms.size());
    for (std::size_t i = 0; i < atoms.size(); ++i) center[i] = atoms[3 * (i / 3) + 1].position;
    double3x3 strain{};
    BD::MolecularVirial virial{strain, center};
    const RunningEnergy energy =
        BD::real<false>(s.forceField, s.simulationBox, s.spanOfFrameworkAtoms(), atoms, sites, atoms, sites, nullptr,
                        nullptr, nullptr, dynamics, s.frameworkWithBondDipoles(), &virial);
    EXPECT_DOUBLE_EQ(energy.potentialEnergy(), realSpaceDipoleEnergy(s)) << name;

    std::array<std::array<double, 3>, 3> derivative{};
    double largest = 0.0;
    const double h = 1.0e-5;
    for (std::size_t column = 0; column < 3; ++column)
    {
      for (std::size_t row = 0; row < 3; ++row)
      {
        const auto at = [&](double step)
        {
          auto deformation = double3x3::identity();
          deformation.mm[column][row] += step;
          return realSpaceDipoleEnergy(hostAndGuests(sources, deformation));
        };
        derivative[column][row] = (at(h) - at(-h)) / (2.0 * h);
        largest = std::max(largest, std::abs(derivative[column][row]));
      }
    }
    ASSERT_GT(largest, 1.0) << name;
    // Central differences with a step of 1e-5 in the strain are off by a sixth of the step squared times a third
    // derivative, which for these inverse powers of separations of two to seven Angstrom is at most some hundreds
    // of times the derivative itself: a part in 1e7 of the largest element is twenty times that. (The rounding of
    // the two energies over the step is smaller still.)
    for (std::size_t column = 0; column < 3; ++column)
    {
      for (std::size_t row = 0; row < 3; ++row)
      {
        EXPECT_NEAR(strain.mm[column][row], derivative[column][row], 1.0e-7 * largest)
            << name << ", element " << column << " " << row;
      }
    }
  }
}

// The same for the direct polarization energy: the induced moments of the guests in the field of the charges and the
// bond dipoles of the framework. The pairs with the framework were left out of the virial altogether.
TEST(polarization_dipole_and_polymer_fixes,
     the_molecular_virial_of_the_direct_polarization_with_a_framework_is_the_strain_derivative_of_the_energy)
{
  // the energy, and with a virial its derivative: at the positions of 's', about the carbon atoms
  const auto polarization = [](System& s, double3x3* strain)
  {
    ForceField ff = s.forceField;
    ff.computePolarization = true;
    ff.omitInterPolarization = false;
    for (PseudoAtom& type : ff.pseudoAtoms) type.polarizability = 1.2;
    const auto atoms = s.spanOfMoleculeAtoms();
    std::vector<BD::Site> sites;
    BD::append(sites, s.components, atoms);
    const Framework* framework = s.frameworkWithBondDipoles();
    std::vector<AtomDynamics> dynamics(atoms.size());
    std::vector<double3> field(atoms.size());
    std::vector<double3> center(atoms.size());
    for (std::size_t i = 0; i < atoms.size(); ++i) center[i] = atoms[3 * (i / 3) + 1].position;
    double3x3 unused{};
    BD::MolecularVirial virial{strain ? *strain : unused, center};
    return Pol::permanentGradient(ff, s.simulationBox, atoms, dynamics, s.spanOfFrameworkAtoms(), sites,
                                  framework ? std::span<const BD::Site>(framework->bondDipoles)
                                            : std::span<const BD::Site>{},
                                  field, {}, strain ? &virial : nullptr);
  };

  // a triclinic cell
  auto cell = double3x3::identity();
  cell.mm[1][0] = 0.12;
  cell.mm[2][0] = -0.07;
  cell.mm[2][1] = 0.09;
  for (const Sources& sources : {Sources{true, false, true, false, 1},  // framework charges
                                 Sources{false, true, true, false, 1},  // framework dipoles
                                 Sources{true, true, true, true, 2},    // all of them, and the guests with each other
                                 Sources{false, false, true, true, 2}})
  {
    const std::string name = std::format("framework charges {} dipoles {}, {} guests", sources.hostCharges,
                                         sources.hostDipoles, sources.guests);
    System s = hostAndGuests(sources, cell);
    double3x3 strain{};
    EXPECT_LT(polarization(s, &strain), 0.0) << name;

    std::array<std::array<double, 3>, 3> derivative{};
    double largest = 0.0;
    const double h = 1.0e-5;
    for (std::size_t column = 0; column < 3; ++column)
    {
      for (std::size_t row = 0; row < 3; ++row)
      {
        const auto at = [&](double step)
        {
          auto deformation = double3x3::identity();
          deformation.mm[column][row] += step;
          System deformed = hostAndGuests(sources, deformation * cell);
          return polarization(deformed, nullptr);
        };
        derivative[column][row] = (at(h) - at(-h)) / (2.0 * h);
        largest = std::max(largest, std::abs(derivative[column][row]));
      }
    }
    for (std::size_t column = 0; column < 3; ++column)
    {
      for (std::size_t row = 0; row < 3; ++row)
      {
        EXPECT_NEAR(strain.mm[column][row], derivative[column][row], 1.0e-6 * largest)
            << name << ", element " << column << " " << row;
      }
    }
  }
}
