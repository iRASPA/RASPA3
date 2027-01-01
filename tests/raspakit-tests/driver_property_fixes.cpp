#include <gtest/gtest.h>

#include "../test_support.hpp"

import std;

import int3;
import double3;
import units;
import atom;
import atom_dynamics;
import forcefield;
import framework;
import component;
import connectivity_table;
import intra_molecular_potentials;
import bond_potential;
import simulationbox;
import system;
import running_energy;
import thermobarostat;
import minimization_cell_layout;
import dctst_barrier;
import sample_movies;
import property_energy_histogram;
import property_density_grid;
import property_rdf;
import mc_moves_move_types;
import mc_moves_probabilities;
import reaction;
import mc_moves_parallel_tempering_swap;
import thermostat;
import property_loading;
import property_number_of_molecules_histogram;
import simulation_schedule;
import monte_carlo;

namespace
{
ForceField makeZeroForceField()
{
  return ForceField({{"CH2", false, 14.03, 0.0, 0.0, 6, false}}, {{0.0, 3.95}},
                    ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, true, false);
}

Component makeDimer(const ForceField& forceField, bool flexible)
{
  ConnectivityTable connectivityTable(2);
  Potentials::IntraMolecularPotentials intraMolecularPotentials{};
  if (flexible)
  {
    connectivityTable[0, 1] = true;
    connectivityTable[1, 0] = true;
    intraMolecularPotentials.bonds = {BondPotential({0, 1}, BondType::Harmonic, {5000.0, 1.5})};
  }
  return Component(
      forceField, flexible ? "flexible-dimer" : "rigid-dimer", 305.33, 4871800.0, 0.0993,
      {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false), Atom({1.5, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)},
      connectivityTable, intraMolecularPotentials, 5, 21);
}

// Runs 'body' with the working directory set to a fresh temporary directory.
template <typename F>
void inTemporaryDirectory(F&& body)
{
  const TemporaryDirectory directory;
  const std::filesystem::path original = std::filesystem::current_path();
  std::filesystem::current_path(directory.path());
  body();
  std::filesystem::current_path(original);
}
}  // namespace

// The insertions of a flexible molecule sample the activity beta f / Z_intra(beta). Across temperatures the ratio of
// the two Z_intra is computed when the replicas are made ('Preparation::prepareIdealGasReferences'); for the scaled
// Hamiltonians of solute tempering it is not known, and an open ensemble with a flexible molecule is refused there
// (a rigid one is not).
TEST(driver_property_fixes, solute_tempering_refuses_an_open_ensemble_of_flexible_molecules)
{
  const ForceField forceField = makeZeroForceField();
  for (const bool flexible : {false, true})
  {
    Component component = makeDimer(forceField, flexible);
    ASSERT_EQ(component.rigid, !flexible);
    component.mc_moves_probabilities.setProbability(Move::Types::Swap, 1.0);
    const System system(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {component}, {}, {0},
                        5);
    EXPECT_FALSE(MC_Moves::parallelTemperingUnsupportedReason(system, false).has_value());
    EXPECT_EQ(MC_Moves::parallelTemperingUnsupportedReason(system, true).has_value(), flexible);
  }
}

// A single flexible molecule of several atoms has its centre-of-mass momentum removed as well.
TEST(driver_property_fixes, a_single_flexible_molecule_conserves_its_center_of_mass_momentum)
{
  const ForceField forceField = makeZeroForceField();
  for (const bool flexible : {false, true})
  {
    const std::vector<std::vector<double3>> positions = {{double3(5.0, 5.0, 5.0), double3(6.5, 5.0, 5.0)}};
    const System system(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {},
                        {makeDimer(forceField, flexible)}, positions, {0}, 5);
    ASSERT_EQ(system.numberOfMolecules(), 1uz);
    EXPECT_EQ(system.conservesCenterOfMassMomentum(), flexible);
  }
}

// Under the zero centre-of-mass momentum constraint the conserved energy of the barostat carries -k_B T ln V (the
// potential of the constraint force 3 k_B T on the strain).
TEST(driver_property_fixes, thermobarostat_energy_carries_the_center_of_mass_constraint_term)
{
  Thermobarostat state(MolecularDynamicsEnsemble::NPT, CellMinimizationType::Isotropic, MonoclinicAngleType::Beta,
                       300.0, 2.0, 0.001, 30, 3, 1, 0.5);
  state.refreshDegreesOfFreedom(30, 3, 8000.0);
  EXPECT_NEAR(state.centerOfMassConstraintForce(), 3.0 * Units::KB * 300.0, 1e-12);
  const double difference = state.energy(9000.0) - state.energy(8000.0);
  EXPECT_NEAR(difference, 2.0 * 1000.0 - Units::KB * 300.0 * std::log(9000.0 / 8000.0), 1e-9);

  state.refreshDegreesOfFreedom(30, 0, 8000.0);
  EXPECT_NEAR(state.energy(9000.0) - state.energy(8000.0), 2.0 * 1000.0, 1e-9);
}

// The tagged molecule is placed on the barrier plane itself, not on the nearest of its periodic images k lambda (the
// cages of the other molecules are counted from q = 0).
TEST(driver_property_fixes, dctst_projection_is_onto_the_barrier_plane)
{
  const SimulationBox box(40.0, 20.0, 20.0);
  const DcTSTBarrier barrier(box, double3(0.5, 0.5, 0.5), double3(1.0, 0.0, 0.0), 10.0);
  for (const double q : {-14.0, -9.0, -3.0, 4.0, 8.0, 12.5})
  {
    const double3 r = barrier.point + double3(q, 3.0, -2.0);
    const double3 projected = barrier.projectOntoPlane(box, r, 0.5);
    EXPECT_NEAR(barrier.projection(box, projected), 0.5, 1e-10) << "q = " << q;
  }
}

// The force-based RDF integrates from g(0) = 0 with its absolute normalisation: a single fixed-site pair gives
// g = -beta V / (4 pi P) F . r_hat / r^2 beyond the pair distance (it was forced to 1 there by g = 1 - S(r)/S(0)).
TEST(driver_property_fixes, force_based_rdf_has_the_absolute_normalisation)
{
  const SimulationBox box(20.0, 20.0, 20.0);
  const double beta = 1.0 / (Units::KB * 300.0);
  std::vector<Atom> framework(1);
  framework[0].position = double3(5.0, 5.0, 5.0);
  std::vector<Atom> molecules(1);
  molecules[0].position = double3(7.0, 5.0, 5.0);
  // the gradient of the molecule site, so that g = 0.37 beyond r = 2
  const double gx = -0.37 * 16.0 * std::numbers::pi / (beta * box.volume);
  const std::vector<double3> moleculeGradients{double3(gx, 0.0, 0.0)};

  PropertyRadialDistributionFunction rdf(1, 1, 40, 10.0, 1, 1);
  rdf.sample(box, beta, framework, std::vector<double3>(1), std::vector<std::uint8_t>(1), molecules, moleculeGradients,
             0, 0);
  const auto [average, error] = rdf.result(0, 0);
  for (std::size_t bin = 0; bin != average.size(); ++bin)
  {
    const double r = (static_cast<double>(bin) + 0.5) * 0.25;
    EXPECT_NEAR(average[bin], r > 2.0 ? 0.37 : 0.0, 1e-10) << "r = " << r;
  }
}

// The force sums and the pair counts are averaged apart: a sample without a pair of the channel adds to neither, and
// a sample with more pairs counts for more (every sample was divided by its own pair count and counted, so a channel
// was scaled by the fraction of the samples that had a pair of it).
TEST(driver_property_fixes, force_based_rdf_is_the_ratio_of_the_averaged_force_sum_and_pair_count)
{
  const SimulationBox box(20.0, 20.0, 20.0);
  const double beta = 1.0 / (Units::KB * 300.0);
  const std::vector<Atom> noFramework{};
  const std::vector<double3> noFrameworkGradients{};
  const std::vector<std::uint8_t> noFrameworkMobile{};
  // the gradient on the second atom of a pair at distance 2 along x that gives g = 0.37 beyond r = 2
  const double gx = -0.37 * 8.0 * std::numbers::pi / (beta * box.volume);
  auto atomAt = [](double x, double y, std::uint32_t moleculeId)
  {
    Atom atom;
    atom.position = double3(x, y, 5.0);
    atom.moleculeId = moleculeId;
    return atom;
  };

  PropertyRadialDistributionFunction rdf(1, 1, 40, 10.0, 1, 1);
  // a sample with one molecule: no pair
  const std::vector<Atom> one{atomAt(5.0, 5.0, 0)};
  rdf.sample(box, beta, noFramework, noFrameworkGradients, noFrameworkMobile, one, std::vector<double3>(1), 0, 0);
  rdf.sample(box, beta, noFramework, noFrameworkGradients, noFrameworkMobile, one, std::vector<double3>(1), 1, 0);
  // a sample with one pair
  const std::vector<Atom> two{atomAt(5.0, 5.0, 0), atomAt(7.0, 5.0, 1)};
  rdf.sample(box, beta, noFramework, noFrameworkGradients, noFrameworkMobile, two,
             std::vector<double3>{double3(0.0, 0.0, 0.0), double3(4.0 * gx, 0.0, 0.0)}, 2, 0);

  const auto [average, error] = rdf.result(0, 0);
  for (std::size_t bin = 0; bin != average.size(); ++bin)
  {
    const double r = (static_cast<double>(bin) + 0.5) * 0.25;
    EXPECT_NEAR(average[bin], r > 2.0 ? 0.37 : 0.0, 1e-10) << "r = " << r;
  }
}

// The force-based RDF needs the forces of the sampled potential: with an external field the gradients lack its
// forces. It is refused where it is asked for, and where a system that has it all the same is sampled.
TEST(driver_property_fixes, force_based_rdf_of_a_monte_carlo_system_with_an_external_field_is_refused)
{
  const ForceField forceField = makeZeroForceField();
  const std::vector<std::vector<double3>> positions = {
      {double3(5.0, 5.0, 5.0), double3(6.5, 5.0, 5.0), double3(5.0, 8.0, 5.0), double3(6.5, 8.0, 5.0)}};
  System system(forceField, SimulationBox(20.0, 20.0, 20.0), true, 300.0, 1e4, 1.0, {}, {makeDimer(forceField, false)},
                positions, {0}, 5);
  const PropertyRadialDistributionFunction rdf(1, 1, 40, 10.0, 1, 1);
  EXPECT_THROW(system.setPropertyRDF(rdf), std::runtime_error);
  EXPECT_FALSE(system.propertyRadialDistributionFunction.has_value());
  system.propertyRadialDistributionFunction = rdf;
  EXPECT_THROW(system.sampleForceBasedRDFWithFullGradients(0, 0), std::runtime_error);
}

// Two collinear rigid dimers. Differentiate the full energy with respect to the translation of one
// body and use that force in the RDF estimator, independently of the Ewald gradient implementation.
TEST(driver_property_fixes, polarized_force_based_rdf_matches_energy_differences)
{
  for (bool moments : {false, true})
  {
    SCOPED_TRACE(moments);
    ForceField ff({{"CH2", false, 14.03, 0.0, 0.8, 6, false}}, {{0.0, 3.95}},
                  ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, true);
    ff.computePolarization = ff.useEwaldGuestPolarization = true;
    ff.omitInterPolarization = ff.useEwaldRealSpaceTable = false;
    auto dimer = makeDimer(ff, false);
    if (moments) dimer.bondDipoles = {{0, 1, 0.12}};
    const std::vector<std::vector<double3>> positions = {
        {double3(5.0, 5.0, 5.0), double3(6.5, 5.0, 5.0), double3(10.0, 5.0, 5.0), double3(11.5, 5.0, 5.0)}};
    dimer.mc_moves_probabilities.setProbability(Move::Types::Translation, 1.0);
    System system(ff, SimulationBox(26.0, 26.0, 26.0), false, 300.0, 1e4, 1.0, {}, {dimer}, positions, {0}, 5);
    auto atoms = system.spanOfMoleculeAtoms();
    ASSERT_EQ(atoms.size(), 4uz);
    for (std::size_t i = 0; i < atoms.size(); ++i) atoms[i].charge = i % 2 ? -0.3 : 0.3;
    const auto energy = [&](double dx)
    {
      atoms[0].position.x = 5.0 + dx;
      atoms[1].position.x = 6.5 + dx;
      return system.computeTotalEnergies().potentialEnergy();
    };
    constexpr double h = 1.e-5;
    const double plus = energy(h);
    const double minus = energy(-h);
    const double gradient = (plus - minus) / (2.0 * h);
    atoms[0].position.x = 5.0;
    atoms[1].position.x = 6.5;
    system.runningEnergies = system.computeTotalEnergies();
    ASSERT_LT(system.runningEnergies.polarization, -1.e-8);
    const auto stored = system.electricField;
    const auto original = system.runningEnergies.potentialEnergy();
    system.setPropertyRDF(PropertyRadialDistributionFunction(1, 1, 40, 10.0, 1, 1));
    system.sampleForceBasedRDFWithFullGradients(0, 0);
    EXPECT_EQ(system.electricField, stored);
    EXPECT_EQ(system.runningEnergies.potentialEnergy(), original);
    const auto mc = system.propertyRadialDistributionFunction->result(0, 0).first;
    system.setPropertyRDF(PropertyRadialDistributionFunction(1, 1, 40, 10.0, 1, 1));
    system.sampleForceBasedRDFFromCurrentGradients(0, 0);
    const auto md = system.propertyRadialDistributionFunction->result(0, 0).first;
    for (std::size_t bin = 0; bin < mc.size(); ++bin)
    {
      const double r = (static_cast<double>(bin) + 0.5) * 0.25;
      double sum = 0.0;
      for (double distance : {3.5, 5.0, 5.0, 6.5})
        if (r > distance) sum += 2.0 * gradient / (distance * distance);
      const double expected = system.beta * system.simulationBox.volume * sum / (32.0 * std::numbers::pi);
      EXPECT_NEAR(mc[bin], expected, 1.e-6 * std::max(1.0, std::abs(expected))) << bin;
      EXPECT_EQ(md[bin], mc[bin]);
    }
    system.forceField.useEwaldGuestPolarization = false;
    system.forceField.omitEwaldFourier = true;
    EXPECT_THROW(system.sampleForceBasedRDFWithFullGradients(0, 0), std::runtime_error);
    EXPECT_THROW(system.sampleForceBasedRDFFromCurrentGradients(0, 0), std::runtime_error);
  }
}

// The sites of a rigid molecule move with the molecule: equal and opposite (constraint-like) site forces of a rigid
// molecule carry no RDF signal.
TEST(driver_property_fixes, force_based_rdf_takes_the_body_force_of_a_rigid_molecule)
{
  const ForceField forceField = makeZeroForceField();
  const std::vector<std::vector<double3>> positions = {
      {double3(5.0, 5.0, 5.0), double3(6.5, 5.0, 5.0), double3(5.0, 8.0, 5.0), double3(6.5, 8.0, 5.0)}};
  System system(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {makeDimer(forceField, false)},
                positions, {0}, 5);
  ASSERT_EQ(system.numberOfMolecules(), 2uz);
  system.setPropertyRDF(PropertyRadialDistributionFunction(1, 1, 40, 10.0, 1, 1));
  std::span<AtomDynamics> dynamics = system.spanOfMoleculeDynamics();
  dynamics[0].gradient = double3(0.0, 2.5, 0.0);
  dynamics[1].gradient = double3(0.0, -2.5, 0.0);
  dynamics[2].gradient = double3(0.0, 0.0, 0.0);
  dynamics[3].gradient = double3(0.0, 0.0, 0.0);
  system.sampleForceBasedRDFFromCurrentGradients(0, 0);

  const auto [average, error] = system.propertyRadialDistributionFunction->result(0, 0);
  for (std::size_t bin = 0; bin != average.size(); ++bin) EXPECT_NEAR(average[bin], 0.0, 1e-12) << bin;
}

// Monte Carlo displaces the atoms of a flexible framework by hybrid Monte Carlo only. Without it they stand still, and
// the force that holds them together is balanced by no sampling of their positions: it went into g(r) as if they moved.
TEST(driver_property_fixes, force_based_rdf_of_monte_carlo_takes_a_framework_that_no_move_displaces_as_fixed)
{
  const ForceField forceField = makeZeroForceField();
  const SimulationBox box(20.0, 20.0, 20.0);
  const std::vector<Atom> atoms{Atom({5.0, 5.0, 5.0}, 0.0, 1.0, 0, 0, 0, 0, true),
                                Atom({6.4, 5.0, 5.0}, 0.0, 1.0, 0, 0, 0, 0, true)};
  Framework framework(forceField, "two-atom", box, 1, atoms, atoms, int3(1, 1, 1));
  framework.rigid = false;
  framework.intraMolecularPotentials.bonds = {BondPotential({0, 1}, BondType::Harmonic, {20000.0, 1.2})};
  framework.intraMolecularImageShifts.bonds = {{{int3{}, int3{}}}};
  Component dimer = makeDimer(forceField, false);
  dimer.mc_moves_probabilities.setProbability(Move::Types::Translation, 1.0);
  const std::vector<std::vector<double3>> positions = {{double3(9.0, 5.0, 5.0), double3(10.5, 5.0, 5.0)}};

  const auto sample = [&](double hybridMC, std::size_t steps, bool dynamics)
  {
    MCMoveProbabilities systemMoves{};
    systemMoves.setProbability(Move::Types::HybridMC, hybridMC);
    System system(forceField, box, false, 300.0, 1e4, 1.0, framework, {dimer}, positions, {0}, 5, systemMoves);
    system.numberOfHybridMCSteps = steps;
    system.setPropertyRDF(PropertyRadialDistributionFunction(1, 1, 40, 10.0, 1, 1));
    system.sampleForceBasedRDFWithFullGradients(0, 0);
    EXPECT_GT(system.spanOfFrameworkDynamics()[0].gradient.length(), 1.0);
    if (dynamics)
    {
      system.setPropertyRDF(PropertyRadialDistributionFunction(1, 1, 40, 10.0, 1, 1));
      system.sampleForceBasedRDFFromCurrentGradients(0, 0);
    }
    return system.propertyRadialDistributionFunction->result(0, 0).first;
  };
  const std::vector<double> fixed = sample(0.0, 10, false), moving = sample(1.0, 10, false);
  for (std::size_t bin = 0; bin != fixed.size(); ++bin) EXPECT_EQ(fixed[bin], 0.0) << bin;
  EXPECT_GT(std::ranges::max(moving, {}, [](double value) { return std::abs(value); }), 1e-3);
  EXPECT_EQ(sample(1.0, 0, false), fixed);
  EXPECT_EQ(sample(0.0, 10, true), moving);

  // A FIXED bond between atoms that move is held by nothing. Where they stand still it is no concern; with hybrid
  // Monte Carlo it was refused when that move was first drawn only, after the first samples.
  framework.intraMolecularPotentials.bonds = {BondPotential({0, 1}, BondType::Fixed, {1.4})};
  MCMoveProbabilities systemMoves{};
  const PropertyRadialDistributionFunction rdf(1, 1, 40, 10.0, 1, 1);
  System still(forceField, box, false, 300.0, 1e4, 1.0, framework, {dimer}, positions, {0}, 5, systemMoves);
  still.setPropertyRDF(rdf);
  EXPECT_NO_THROW(still.sampleForceBasedRDFWithFullGradients(0, 0));
  EXPECT_THROW(still.sampleForceBasedRDFFromCurrentGradients(0, 0), std::runtime_error);
  systemMoves.setProbability(Move::Types::HybridMC, 1.0);
  System moved(forceField, box, false, 300.0, 1e4, 1.0, framework, {dimer}, positions, {0}, 5, systemMoves);
  moved.numberOfHybridMCSteps = 10;
  EXPECT_THROW(moved.setPropertyRDF(rdf), std::runtime_error);
  moved.propertyRadialDistributionFunction = rdf;
  EXPECT_THROW(moved.sampleForceBasedRDFWithFullGradients(0, 0), std::runtime_error);
}

// The same for a component without a move of its own, such as a cation that stays where it was put: the distribution
// around it follows from the force on the partner alone. Of two such molecules nothing is known.
TEST(driver_property_fixes, force_based_rdf_of_monte_carlo_takes_a_component_without_moves_as_fixed)
{
  const ForceField forceField = makeZeroForceField();
  Component cation = makeDimer(forceField, false), guest = makeDimer(forceField, false);
  cation.name = "cation";
  cation.mc_moves_probabilities.setProbability(Move::Types::Widom, 1.0);
  guest.mc_moves_probabilities.setProbability(Move::Types::Translation, 1.0);
  const std::vector<std::vector<double3>> positions = {
      {double3(5.0, 5.0, 5.0), double3(6.5, 5.0, 5.0), double3(5.0, 14.0, 5.0), double3(6.5, 14.0, 5.0)},
      {double3(5.0, 8.0, 5.0), double3(6.5, 8.0, 5.0)}};
  const auto sample = [&](double3 forceOnCation, bool movedByMoves)
  {
    System system(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {cation, guest}, positions,
                  {0, 0}, 5);
    system.setPropertyRDF(PropertyRadialDistributionFunction(1, 1, 40, 10.0, 1, 1));
    std::span<AtomDynamics> dynamics = system.spanOfMoleculeDynamics();
    for (std::size_t i = 0; i != 4; ++i) dynamics[i].gradient = forceOnCation;
    for (std::size_t i = 4; i != 6; ++i) dynamics[i].gradient = double3(0.0, -1.5, 0.0);
    system.sampleForceBasedRDFFromCurrentGradients(0, 0, movedByMoves);
    return system.propertyRadialDistributionFunction->result(0, 0).first;
  };
  const std::vector<double> without = sample(double3(0.0, 0.0, 0.0), true);
  EXPECT_GT(std::ranges::max(without, {}, [](double value) { return std::abs(value); }), 1e-3);
  EXPECT_EQ(sample(double3(0.0, 40.0, 0.0), true), without);
  EXPECT_NE(sample(double3(0.0, 40.0, 0.0), false), without);
}

// A component is mobile where a move samples the position of its molecules freely. The rotations do not, nor do the
// moves of a fractional molecule, the hops of a tethered proton or a reaction of other components: with one of these
// the force that keeps such a molecule in its place went into g(r).
TEST(driver_property_fixes, force_based_rdf_of_monte_carlo_knows_which_moves_displace_a_molecule)
{
  using enum Move::Types;
  const ForceField forceField = makeZeroForceField();
  Component cation = makeDimer(forceField, false), guest = makeDimer(forceField, false);
  guest.mc_moves_probabilities.setProbability(Translation, 1.0);
  const std::vector<std::vector<double3>> positions = {
      {double3(5.0, 5.0, 5.0), double3(6.5, 5.0, 5.0), double3(5.0, 14.0, 5.0), double3(6.5, 14.0, 5.0)},
      {double3(5.0, 8.0, 5.0), double3(6.5, 8.0, 5.0)}};
  struct Case
  {
    std::vector<Move::Types> ofTheCation{};
    std::vector<Move::Types> ofTheSystem{};
    std::vector<std::size_t> reactants{};
    bool mobile{false};
  };
  const std::vector<Case> cases{{{}, {}, {}, false},
                                {{Translation}, {}, {}, true},
                                {{TranslationRotationSmartMC}, {}, {}, true},
                                {{ReinsertionCBMC}, {}, {}, true},
                                {{Rotation, RandomRotation, RotationSmartMC}, {}, {}, false},
                                {{}, {RotationSmartMCAll}, {}, false},
                                {{}, {TranslationSmartMCAll}, {}, true},
                                {{}, {VolumeChange}, {}, false},
                                {{TetheredProtonHop}, {}, {}, false},
                                {{FractionalReinsertionCBMC}, {}, {}, false},
                                {{FractionalIdentityExchange}, {}, {}, false},
                                {{FractionalReinsertionCBMC, FractionalIdentityExchange}, {}, {}, true},
                                {{}, {ReactionCBMC}, {0, 1}, false},
                                {{Rotation}, {ReactionCBMC}, {0, 1}, false},
                                {{}, {ReactionCBMC}, {1, 0}, true},
                                {{}, {}, {1, 0}, false}};
  const auto sample = [&](const Case& entry, double3 forceOnCation)
  {
    Component first = cation;
    MCMoveProbabilities systemMoves{};
    for (const Move::Types move : entry.ofTheCation) first.mc_moves_probabilities.setProbability(move, 1.0);
    for (const Move::Types move : entry.ofTheSystem) systemMoves.setProbability(move, 1.0);
    System system(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {first, guest}, positions,
                  {0, 0}, 5, systemMoves);
    if (!entry.reactants.empty()) system.reactions.list.emplace_back(0uz, entry.reactants, entry.reactants);
    system.setPropertyRDF(PropertyRadialDistributionFunction(1, 1, 40, 10.0, 1, 1));
    std::span<AtomDynamics> dynamics = system.spanOfMoleculeDynamics();
    for (std::size_t i = 0; i != 4; ++i) dynamics[i].gradient = forceOnCation;
    for (std::size_t i = 4; i != 6; ++i) dynamics[i].gradient = double3(0.0, -1.5, 0.0);
    system.sampleForceBasedRDFFromCurrentGradients(0, 0, true);
    return system.propertyRadialDistributionFunction->result(0, 0).first;
  };
  for (std::size_t i = 0; i != cases.size(); ++i)
  {
    const bool takesTheForce = sample(cases[i], double3(0.0, 40.0, 0.0)) != sample(cases[i], double3(0.0, 0.0, 0.0));
    EXPECT_EQ(takesTheForce, cases[i].mobile) << "case " << i;
  }
}

// A flexible molecule that is only translated and rotated keeps its conformation: the forces between its own atoms are
// balanced by no sampling of their distances, and it is moved as one body. A move that samples the conformation makes
// its atoms sites of their own.
TEST(driver_property_fixes, force_based_rdf_of_a_flexible_molecule_that_keeps_its_conformation)
{
  const ForceField forceField = makeZeroForceField();
  const std::vector<std::vector<double3>> positions = {
      {double3(5.0, 5.0, 5.0), double3(6.4, 5.0, 5.0), double3(5.0, 8.0, 5.0), double3(6.4, 8.0, 5.0)}};
  const auto sample = [&](std::initializer_list<Move::Types> moves)
  {
    Component dimer = makeDimer(forceField, true);
    for (const Move::Types move : moves) dimer.mc_moves_probabilities.setProbability(move, 1.0);
    System system(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {dimer}, positions, {0}, 5);
    system.setPropertyRDF(PropertyRadialDistributionFunction(1, 1, 40, 10.0, 1, 1));
    system.sampleForceBasedRDFWithFullGradients(0, 0);
    EXPECT_GT(system.spanOfMoleculeDynamics()[0].gradient.length(), 1.0);
    const std::vector<double> average = system.propertyRadialDistributionFunction->result(0, 0).first;
    return std::abs(*std::ranges::max_element(average, {}, [](double value) { return std::abs(value); }));
  };
  EXPECT_LT(sample({Move::Types::Translation, Move::Types::Rotation}), 1e-9);
  EXPECT_GT(sample({Move::Types::Translation, Move::Types::ReinsertionCBMC}), 1e-3);
}

// An atom that is held by a FIXED or RIGID term outside a rigid group feels a constraint force that the gradients do
// not hold. Only the terms that the dynamics holds were refused: one that it refuses itself is kept by the growth of
// Monte Carlo, and the estimator took it. A system that got such a component after the property was set is refused when
// it is sampled.
TEST(driver_property_fixes, force_based_rdf_is_refused_for_every_term_that_holds_an_atom)
{
  const ForceField forceField = makeZeroForceField();
  const std::vector<std::vector<double3>> positions = {{double3(5.0, 5.0, 5.0), double3(6.5, 5.0, 5.0)}};
  const PropertyRadialDistributionFunction rdf(1, 1, 40, 10.0, 1, 1);
  for (const bool heldByDynamics : {false, true})
  {
    System system(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {},
                  {makeDimer(forceField, true)}, positions, {0}, 5);
    EXPECT_FALSE(system.forceBasedRDFUnsupportedReason().has_value());
    system.setPropertyRDF(rdf);
    if (heldByDynamics)
      system.components[0].distanceConstraints.emplace_back();
    else
      system.components[0].unsupportedDynamicsConstraints.push_back("a FIXED torsion");
    EXPECT_TRUE(system.forceBasedRDFUnsupportedReason().has_value());
    EXPECT_THROW(system.sampleForceBasedRDFWithFullGradients(0, 0), std::runtime_error);
    EXPECT_THROW(system.sampleForceBasedRDFFromCurrentGradients(0, 0), std::runtime_error);
    EXPECT_THROW(system.setPropertyRDF(rdf), std::runtime_error);
  }
}

// The number density of the density grid is normalised by the average volume of the samples, not by the volume of
// the box at the time of writing.
TEST(driver_property_fixes, density_grid_number_density_uses_the_sampled_volume)
{
  const ForceField forceField = makeZeroForceField();
  const std::vector<Component> components{makeDimer(forceField, false)};
  inTemporaryDirectory(
      [&]
      {
        PropertyDensityGrid grid(0, 1, int3(4, 4, 4), 1, 1, {}, PropertyDensityGrid::Normalization::NumberDensity,
                                 PropertyDensityGrid::Binning::Standard);
        std::vector<Atom> atoms(1);
        atoms[0].position = double3(1.0, 1.0, 1.0);
        grid.sample(std::nullopt, SimulationBox(10.0, 10.0, 10.0), atoms, 0);
        grid.writeOutput(0, SimulationBox(20.0, 20.0, 20.0), forceField, std::nullopt, components, 0);

        std::ifstream stream(std::format("density_grids/grid_cell_component_{}.s0.cube", components[0].name));
        ASSERT_TRUE(stream.good());
        std::string line;
        for (std::size_t i = 0; i != 6; ++i) std::getline(stream, line);
        double maximum{};
        double value{};
        while (stream >> value) maximum = std::max(maximum, value);
        // one atom in a voxel of 1000 / 64 A^3
        EXPECT_NEAR(maximum, 64.0 / 1000.0, 1e-12);
      });
}

// The movie file of a run resumed from a binary restart is not truncated when the writer is constructed.
TEST(driver_property_fixes, sample_movie_construction_keeps_an_existing_movie)
{
  inTemporaryDirectory(
      [&]
      {
        std::filesystem::create_directory("movies");
        {
          std::ofstream stream("movies/movie.s0.pdb");
          stream << "MODEL 1\n";
        }
        const SampleMovie movie(0, 1, false, std::nullopt);
        std::ifstream stream("movies/movie.s0.pdb");
        const std::string contents((std::istreambuf_iterator<char>(stream)), std::istreambuf_iterator<char>());
        EXPECT_EQ(contents, "MODEL 1\n");
      });
}

// The energy-histogram range is printed in the displayed unit (Kelvin), as it was given.
TEST(driver_property_fixes, energy_histogram_prints_its_range_in_kelvin)
{
  const PropertyEnergyHistogram histogram(1, 10, {-1000.0, 500.0}, 1, std::nullopt);
  const std::string settings = histogram.printSettings();
  const std::size_t position = settings.find("valueRange: (");
  ASSERT_NE(position, std::string::npos);
  EXPECT_NEAR(std::stod(settings.substr(position + 13)), -1000.0, 1e-9);
}

// The bins are returned in the unit the range was given in (they were in internal energy units), and a histogram
// without bins is refused.
TEST(driver_property_fixes, energy_histogram_returns_its_bins_in_kelvin)
{
  const PropertyEnergyHistogram histogram(1, 10, {-1000.0, 500.0}, 1, std::nullopt);
  const std::vector<double> bins = histogram.bins();
  ASSERT_EQ(bins.size(), 10uz);
  EXPECT_NEAR(bins.front(), -1000.0, 1e-9);
  EXPECT_NEAR(bins[1] - bins[0], 150.0, 1e-9);
  EXPECT_NEAR(std::get<0>(histogram.result()).back(), 350.0, 1e-9);
  EXPECT_THROW(PropertyEnergyHistogram(1, 0, {-1000.0, 500.0}, 1, std::nullopt), std::invalid_argument);
}

// Out-of-range indices are refused (they aliased the next row of channels or read past the averages).
TEST(driver_property_fixes, property_accessors_refuse_out_of_range_indices)
{
  const PropertyRadialDistributionFunction rdf(1, 2, 10, 5.0, 1, 1);
  EXPECT_NO_THROW(static_cast<void>(rdf.result(1, 1)));
  EXPECT_THROW(static_cast<void>(rdf.result(0, 2)), std::out_of_range);
  EXPECT_THROW(static_cast<void>(rdf.result(2, 0)), std::out_of_range);

  const PropertyLoading loading(5, 1);
  EXPECT_NO_THROW(static_cast<void>(loading.averageLoadingNumberOfMolecules(0)));
  EXPECT_THROW(static_cast<void>(loading.averageLoadingNumberOfMolecules(1)), std::out_of_range);
}

// An empty or reversed molecule-count range is refused (second - first wrapped around).
TEST(driver_property_fixes, number_of_molecules_histogram_refuses_an_empty_range)
{
  EXPECT_THROW(PropertyNumberOfMoleculesHistogram(5, {10uz, 0uz}, 1, std::nullopt), std::invalid_argument);
  EXPECT_THROW(PropertyNumberOfMoleculesHistogram(5, 1, {3uz, 3uz}, 1, std::nullopt), std::invalid_argument);
  EXPECT_EQ(PropertyNumberOfMoleculesHistogram(5, {2uz, 12uz}, 1, std::nullopt).numberOfBins, 10uz);
}

// A driver with more blocks than its systems wrote past the block averages of the systems.
TEST(driver_property_fixes, monte_carlo_refuses_a_block_count_different_from_its_systems)
{
  const ForceField forceField = makeZeroForceField();
  const System system(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {},
                      {makeDimer(forceField, false)}, {}, {0}, 5);
  EXPECT_NO_THROW(MonteCarlo(SimulationSchedule{10}, {system}, 12, 5, false));
  EXPECT_THROW(MonteCarlo(SimulationSchedule{10}, {system}, 12, 8, false), std::invalid_argument);
}

// None clears the thermostat and the movie, as it clears every other optional property; the property setters size
// what they are given for the system.
TEST(driver_property_fixes, system_setters_clear_on_none_and_size_for_the_system)
{
  const ForceField forceField = makeZeroForceField();
  System system(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {makeDimer(forceField, false)},
                {}, {0}, 5);

  system.setThermostat(Thermostat(5, 5, 0.15));
  ASSERT_TRUE(system.thermostat.has_value());
  // the RESPA steps are not an argument of the constructor, and stayed at the default of five
  Thermostat thermostat(5, 5, 0.15);
  thermostat.numberOfRespaSteps = 7;
  system.setThermostat(thermostat);
  ASSERT_TRUE(system.thermostat.has_value());
  EXPECT_EQ(system.thermostat->numberOfRespaSteps, 7uz);
  // (none at all is refused, and what the system had is left alone)
  thermostat.numberOfRespaSteps = 0;
  EXPECT_THROW(system.setThermostat(thermostat), std::invalid_argument);
  ASSERT_TRUE(system.thermostat.has_value());
  EXPECT_EQ(system.thermostat->numberOfRespaSteps, 7uz);
  system.setThermostat(std::nullopt);
  EXPECT_FALSE(system.thermostat.has_value());

  system.setSamplePDBMovie(SampleMovie(0, 10, true, std::nullopt));
  ASSERT_TRUE(system.samplePDBMovie.has_value());
  system.setSamplePDBMovie(std::nullopt);
  EXPECT_FALSE(system.samplePDBMovie.has_value());

  system.setPropertyDensityGrid(PropertyDensityGrid(
      0, 3, int3(4, 4, 4), 1, 1, {}, PropertyDensityGrid::Normalization::Max, PropertyDensityGrid::Binning::Standard));
  ASSERT_TRUE(system.propertyDensityGrid.has_value());
  EXPECT_EQ(system.propertyDensityGrid->numberOfComponents, 1uz);
  EXPECT_THROW(system.setPropertyDensityGrid(PropertyDensityGrid(0, 1, int3(4, 4, 4), 1, 1, {7},
                                                                 PropertyDensityGrid::Normalization::Max,
                                                                 PropertyDensityGrid::Binning::Standard)),
               std::out_of_range);

  system.setAverageEnergyHistogram(PropertyEnergyHistogram(9, 16, {-1000.0, 0.0}, 1, std::nullopt));
  ASSERT_TRUE(system.averageEnergyHistogram.has_value());
  EXPECT_EQ(system.averageEnergyHistogram->histogram.numberOfBlocks, 5uz);
}
