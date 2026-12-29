#include <gtest/gtest.h>

import std;

import int3;
import double3;
import units;
import atom;
import forcefield;
import component;
import connectivity_table;
import framework;
import intra_molecular_potentials;
import bond_potential;
import bend_potential;
import torsion_potential;
import urey_bradley_potential;
import simulationbox;
import system;
import randomnumbers;
import running_energy;
import interpolation_energy_grid;
import minimization;
import minimization_options;
import normal_modes;
import elastic_constants;
import phonon_force_constants;
import phonon_dynamical_matrix;
import mc_moves;
import mc_moves_statistics;
import move_statistics;
import mc_moves_move_types;
import mc_moves_probabilities;
import cbmc_results;
import cbmc_grow_context;
import cbmc_first_bead;

// The terms of type FIXED or RIGID that nothing holds in a minimization or in the dynamics of a framework, the
// counts of the Gibbs identity change, and the floor on the Rosenbluth factor of a first bead.

namespace
{
ForceField makeSingleTypeForceField()
{
  return ForceField({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{100.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot,
                    5.0, 5.0, 5.0, true, false, false);
}

ConnectivityTable chainOf(std::size_t numberOfAtoms)
{
  ConnectivityTable table(numberOfAtoms);
  for (std::size_t i = 0; i + 1 < numberOfAtoms; ++i)
  {
    table[i, i + 1] = true;
    table[i + 1, i] = true;
  }
  return table;
}

Atom site(double3 position) { return Atom(position, 0.0, 1.0, 0, 0, 0, false, false); }

// what the set-up of a minimization of a box with this component says, empty when it says nothing
std::string minimizationSetupMessage(const ForceField& forceField, const Component& component)
{
  const System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1.0e4, 1.0, {}, {component}, {}, {0},
                      5);
  Minimization minimization(MinimizationOptions{}, {system}, false);
  try
  {
    minimization.setup();
  }
  catch (const std::exception& error)
  {
    return error.what();
  }
  return {};
}

// A zigzag framework of six atoms that is not rigid: without groups every atom is flexible; with them atom 0 is fixed in the
// laboratory, atoms 1-2 and 3-4 are two rigid groups and atom 5 is flexible.
System makeHost(const ForceField& forceField, bool withGroups)
{
  const SimulationBox box(26.0, 28.0, 30.0);
  std::vector<Atom> atoms;
  const std::array<double3, 6> positions{double3(2.0, 14.0, 15.0),  double3(6.0, 15.2, 15.0),  double3(7.5, 14.0, 15.6),
                                         double3(11.0, 15.2, 14.4), double3(12.5, 14.0, 15.0), double3(16.0, 15.2, 15.6)};
  for (const double3& position : positions)
  {
    atoms.emplace_back(double3(position.x / 26.0, position.y / 28.0, position.z / 30.0), 0.0, 1.0, 0, 0, 0, 0, true);
  }
  Framework host(forceField, "host", box, 1, atoms, atoms, int3(1, 1, 1));
  host.rigid = false;
  if (withGroups)
  {
    host.groups = {{FrameworkGroupType::Fixed, {0}},
                   {FrameworkGroupType::Rigid, {1, 2}},
                   {FrameworkGroupType::Rigid, {3, 4}},
                   {FrameworkGroupType::Flexible, {5}}};
    host.atomGroupIds = {0, 1, 1, 2, 2, 3};
    host.computeGroupRigidProperties(forceField);
  }
  return System(forceField, box, false, 300.0, 1.0e4, 1.0, {host}, {}, {}, {}, 5);
}

std::size_t callsOf(const MCMoveStatistics& statistics, Move::Types move)
{
  return std::visit([](const auto& s) { return s.allCounts; }, statistics[move]);
}

double trialsOf(const MCMoveStatistics& statistics, Move::Types move)
{
  return std::visit(
      [](const auto& s) -> double
      {
        if constexpr (std::is_same_v<std::remove_cvref_t<decltype(s.totalCounts)>, double>)
        {
          return s.totalCounts;
        }
        else
        {
          return s.totalCounts.x + s.totalCounts.y + s.totalCounts.z;
        }
      },
      statistics[move]);
}
}  // namespace

// A FIXED torsion, and a FIXED bend whose arms are no FIXED bonds, have no energy, gradient or Hessian, and the
// minimizer holds neither: the dynamics refuses them itself and keeps them apart from the distances it does hold
// with SHAKE, the only list the minimization looked at. The molecule was minimized as if the term were not there.
TEST(UNHELD_CONSTRAINTS_AND_CBMC_FIXES, minimization_refuses_fixed_terms_that_are_no_distance_constraints)
{
  const ForceField forceField = makeSingleTypeForceField();

  // butane-like: harmonic bonds and bends, the torsion FIXED
  Potentials::IntraMolecularPotentials fixedTorsion{};
  fixedTorsion.bonds = {BondPotential({0, 1}, BondType::Harmonic, {96500.0, 1.54}),
                        BondPotential({1, 2}, BondType::Harmonic, {96500.0, 1.54}),
                        BondPotential({2, 3}, BondType::Harmonic, {96500.0, 1.54})};
  fixedTorsion.bends = {BendPotential({0, 1, 2}, BendType::Harmonic, {62500.0, 114.0}),
                        BendPotential({1, 2, 3}, BendType::Harmonic, {62500.0, 114.0})};
  fixedTorsion.torsions = {TorsionPotential({0, 1, 2, 3}, TorsionType::Fixed, {180.0})};
  const Component butane(forceField, "fixed-torsion", 425.0, 3.8e6, 0.2,
                         {site({-1.9, 0.6, 0.0}), site({-0.6, -0.2, 0.0}), site({0.6, 0.2, 0.0}),
                          site({1.9, -0.6, 0.0})},
                         chainOf(4), fixedTorsion, 5, 21);
  ASSERT_TRUE(butane.distanceConstraints.empty());
  ASSERT_EQ(butane.unsupportedDynamicsConstraints.size(), 1uz);
  const std::string torsionMessage = minimizationSetupMessage(forceField, butane);
  EXPECT_NE(torsionMessage.find("does not hold"), std::string::npos) << torsionMessage;
  EXPECT_NE(torsionMessage.find("fixed-torsion"), std::string::npos) << torsionMessage;
  // (the term is named)
  EXPECT_NE(torsionMessage.find(butane.unsupportedDynamicsConstraints.front()), std::string::npos) << torsionMessage;

  // propane-like: harmonic bonds, the bend FIXED
  Potentials::IntraMolecularPotentials fixedBend{};
  fixedBend.bonds = {BondPotential({0, 1}, BondType::Harmonic, {96500.0, 1.54}),
                     BondPotential({1, 2}, BondType::Harmonic, {96500.0, 1.54})};
  fixedBend.bends = {BendPotential({0, 1, 2}, BendType::Fixed, {114.0})};
  const Component propane(forceField, "fixed-bend", 370.0, 4.2e6, 0.15,
                          {site({-1.29, 0.84, 0.0}), site({0.0, 0.0, 0.0}), site({1.29, 0.84, 0.0})}, chainOf(3),
                          fixedBend, 5, 21);
  ASSERT_TRUE(propane.distanceConstraints.empty());
  ASSERT_EQ(propane.unsupportedDynamicsConstraints.size(), 1uz);
  const std::string bendMessage = minimizationSetupMessage(forceField, propane);
  EXPECT_NE(bendMessage.find("does not hold"), std::string::npos) << bendMessage;
  EXPECT_NE(bendMessage.find("fixed-bend"), std::string::npos) << bendMessage;

  // the same molecule with a harmonic bend has nothing the minimization would have to hold: whatever its set-up says
  // of an empty box, it is not this
  fixedBend.bends = {BendPotential({0, 1, 2}, BendType::Harmonic, {62500.0, 114.0})};
  const Component harmonic(forceField, "harmonic", 370.0, 4.2e6, 0.15,
                           {site({-1.29, 0.84, 0.0}), site({0.0, 0.0, 0.0}), site({1.29, 0.84, 0.0})}, chainOf(3),
                           fixedBend, 5, 21);
  ASSERT_TRUE(harmonic.distanceConstraints.empty());
  ASSERT_TRUE(harmonic.unsupportedDynamicsConstraints.empty());
  EXPECT_EQ(minimizationSetupMessage(forceField, harmonic).find("does not hold"), std::string::npos);
}

// The same for a framework that is not rigid: only its bonds and bends were looked at, and a FIXED torsion, improper
// torsion or Urey-Bradley distance went into the minimization as a term without energy.
TEST(UNHELD_CONSTRAINTS_AND_CBMC_FIXES, minimization_refuses_fixed_torsions_and_distances_of_a_flexible_framework)
{
  const ForceField forceField = makeSingleTypeForceField();
  const auto setupMessage = [&](const auto& addTerm)
  {
    System system = makeHost(forceField, false);
    addTerm(system.framework->intraMolecularPotentials);
    // (one image shift per term, for the term that goes on into the set-up)
    system.framework->intraMolecularImageShifts.bonds.resize(system.framework->intraMolecularPotentials.bonds.size());
    system.framework->intraMolecularImageShifts.torsions.resize(
        system.framework->intraMolecularPotentials.torsions.size());
    system.framework->intraMolecularImageShifts.improperTorsions.resize(
        system.framework->intraMolecularPotentials.improperTorsions.size());
    Minimization minimization(MinimizationOptions{}, {system}, false);
    try
    {
      minimization.setup();
    }
    catch (const std::exception& error)
    {
      return std::string(error.what());
    }
    return std::string{};
  };

  const std::string torsion = setupMessage([](Potentials::IntraMolecularPotentials& potentials)
                                           { potentials.torsions = {TorsionPotential({0, 1, 2, 3}, TorsionType::Fixed, {60.0})}; });
  EXPECT_NE(torsion.find("does not hold"), std::string::npos) << torsion;
  const std::string improper =
      setupMessage([](Potentials::IntraMolecularPotentials& potentials)
                   { potentials.improperTorsions = {TorsionPotential({0, 1, 2, 3}, TorsionType::Fixed, {60.0})}; });
  EXPECT_NE(improper.find("does not hold"), std::string::npos) << improper;
  const std::string ureyBradley =
      setupMessage([](Potentials::IntraMolecularPotentials& potentials)
                   { potentials.ureyBradleys = {UreyBradleyPotential({1, 3}, UreyBradleyType::Fixed, {5.0})}; });
  EXPECT_NE(ureyBradley.find("does not hold"), std::string::npos) << ureyBradley;
  // (as before)
  const std::string bond = setupMessage([](Potentials::IntraMolecularPotentials& potentials)
                                        { potentials.bonds = {BondPotential({1, 2}, BondType::Fixed, {1.5})}; });
  EXPECT_NE(bond.find("does not hold"), std::string::npos) << bond;
  // a harmonic torsion is a term like any other
  const std::string harmonic =
      setupMessage([](Potentials::IntraMolecularPotentials& potentials)
                   { potentials.torsions = {TorsionPotential({0, 1, 2, 3}, TorsionType::Harmonic, {500.0, 60.0})}; });
  EXPECT_EQ(harmonic.find("does not hold"), std::string::npos) << harmonic;
}

// The dynamics of a framework integrates its flexible atoms one by one and its rigid groups as bodies, without
// SHAKE: a FIXED or RIGID term is held where all of its atoms are in one rigid group or all are fixed in the
// laboratory, and nowhere else. The check took a term for held unless it touches a flexible atom, so that a FIXED
// bond between two rigid groups, or between a rigid group and a fixed atom, went through with no force on it, and
// it looked at the bonds and the bends only.
TEST(UNHELD_CONSTRAINTS_AND_CBMC_FIXES, dynamics_refuses_fixed_terms_between_the_groups_of_a_mixed_framework)
{
  const ForceField forceField = makeSingleTypeForceField();
  System system = makeHost(forceField, true);
  ASSERT_TRUE(system.framework.has_value());
  ASSERT_TRUE(system.framework->isMixed());
  ASSERT_TRUE(system.framework->hasMobileAtoms());
  Potentials::IntraMolecularPotentials& potentials = system.framework->intraMolecularPotentials;
  const auto clear = [&]
  {
    potentials.bonds.clear();
    potentials.ureyBradleys.clear();
    potentials.bends.clear();
    potentials.torsions.clear();
    potentials.improperTorsions.clear();
  };

  clear();
  EXPECT_NO_THROW(system.requireSupportedFrameworkDynamicsConstraints());

  // between the two rigid groups, and between a rigid group and the fixed atom: no flexible atom, held by nothing
  clear();
  potentials.bonds = {BondPotential({2, 3}, BondType::Fixed, {3.5})};
  EXPECT_THROW(system.requireSupportedFrameworkDynamicsConstraints(), std::runtime_error);
  clear();
  potentials.bonds = {BondPotential({0, 1}, BondType::Fixed, {4.0})};
  EXPECT_THROW(system.requireSupportedFrameworkDynamicsConstraints(), std::runtime_error);
  clear();
  potentials.bends = {BendPotential({1, 2, 3}, BendType::Rigid, {180.0})};
  EXPECT_THROW(system.requireSupportedFrameworkDynamicsConstraints(), std::runtime_error);
  // to a flexible atom, as before
  clear();
  potentials.bonds = {BondPotential({4, 5}, BondType::Fixed, {3.5})};
  EXPECT_THROW(system.requireSupportedFrameworkDynamicsConstraints(), std::runtime_error);

  // the kinds of term that were not looked at
  clear();
  potentials.torsions = {TorsionPotential({1, 2, 3, 4}, TorsionType::Fixed, {180.0})};
  EXPECT_THROW(system.requireSupportedFrameworkDynamicsConstraints(), std::runtime_error);
  clear();
  potentials.improperTorsions = {TorsionPotential({2, 3, 4, 5}, TorsionType::Fixed, {180.0})};
  EXPECT_THROW(system.requireSupportedFrameworkDynamicsConstraints(), std::runtime_error);
  clear();
  potentials.ureyBradleys = {UreyBradleyPotential({2, 3}, UreyBradleyType::Fixed, {3.5})};
  EXPECT_THROW(system.requireSupportedFrameworkDynamicsConstraints(), std::runtime_error);

  // inside one rigid group the body holds the term, and a term with a potential is a force like any other
  clear();
  potentials.bonds = {BondPotential({1, 2}, BondType::Fixed, {1.5}), BondPotential({3, 4}, BondType::Fixed, {1.5}),
                      BondPotential({2, 3}, BondType::Harmonic, {1000.0, 3.5})};
  potentials.torsions = {TorsionPotential({1, 2, 3, 4}, TorsionType::Harmonic, {500.0, 180.0})};
  EXPECT_NO_THROW(system.requireSupportedFrameworkDynamicsConstraints());

  // a framework without groups: every atom is flexible, and a FIXED torsion or Urey-Bradley distance is held by
  // nothing
  System flexible = makeHost(forceField, false);
  ASSERT_FALSE(flexible.framework->isMixed());
  EXPECT_NO_THROW(flexible.requireSupportedFrameworkDynamicsConstraints());
  flexible.framework->intraMolecularPotentials.torsions = {TorsionPotential({0, 1, 2, 3}, TorsionType::Fixed, {60.0})};
  EXPECT_THROW(flexible.requireSupportedFrameworkDynamicsConstraints(), std::runtime_error);
  flexible.framework->intraMolecularPotentials.torsions.clear();
  flexible.framework->intraMolecularPotentials.ureyBradleys = {
      UreyBradleyPotential({0, 2}, UreyBradleyType::Fixed, {5.5})};
  EXPECT_THROW(flexible.requireSupportedFrameworkDynamicsConstraints(), std::runtime_error);
}

// A move is listed where it was called or tried. The Gibbs identity change is called for one component in one box
// and tries the change of the other component in the other box as well: the statistics of that one have trials and
// no call, and were left out of the output.
TEST(UNHELD_CONSTRAINTS_AND_CBMC_FIXES, a_move_that_was_tried_without_being_called_is_listed)
{
  const Move::Types move = Move::Types::GibbsIdentityChangeCBMC;
  const std::string name = Move::moveNames[std::to_underlying(move)];

  MCMoveStatistics statistics{};
  EXPECT_EQ(statistics.writeMCMoveStatistics().find(name), std::string::npos);
  EXPECT_EQ(statistics.repr().find(name), std::string::npos);

  statistics.addTrial(move);
  statistics.addAccepted(move);
  ASSERT_EQ(callsOf(statistics, move), 0uz);
  EXPECT_NE(statistics.writeMCMoveStatistics().find(name), std::string::npos);
  EXPECT_NE(statistics.repr().find(name), std::string::npos);

  // a move that was neither called nor tried stays out
  const std::string other = Move::moveNames[std::to_underlying(Move::Types::Translation)];
  EXPECT_EQ(statistics.writeMCMoveStatistics().find(other), std::string::npos);
}

// Every call of the Gibbs identity change is counted once, for the component and the box it was drawn for: also the
// call for a component that has no other component to change into, which does nothing but was a step of the
// production all the same (it was missing from the counts that are summed against the number of steps). The trials
// are kept where the change is tried, and the statistics of the partner are listed by them.
TEST(UNHELD_CONSTRAINTS_AND_CBMC_FIXES, every_call_of_the_gibbs_identity_change_is_counted)
{
  const Move::Types move = Move::Types::GibbsIdentityChangeCBMC;
  const std::string name = Move::moveNames[std::to_underlying(move)];
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  Component a = Component::makeMethane(forceField, 0);
  Component b = Component::makeMethane(forceField, 1);
  a.mc_moves_probabilities.setProbability(move, 1.0);
  a.gibbsIdentityChanges = {1};
  ASSERT_TRUE(b.gibbsIdentityChanges.empty());
  const SimulationBox box(26.0, 26.0, 26.0);
  System first(forceField, box, false, 300.0, 1.0e4, 1.0, {}, {a, b}, {}, {4, 4}, 5);
  System second(forceField, box, false, 300.0, 1.0e4, 1.0, {}, {a, b}, {}, {4, 4}, 5);
  first.runningEnergies = first.computeTotalEnergies();
  second.runningEnergies = second.computeTotalEnergies();

  RandomNumber random(31);
  std::size_t fractionalMoleculeSystem = 0;
  const std::size_t numberOfCalls = 24;
  for (std::size_t i = 0; i != numberOfCalls; ++i)
  {
    ASSERT_EQ(MC_Moves::performRandomMoveProduction(random, first, second, 0, fractionalMoleculeSystem, 0, move), move);
  }
  EXPECT_EQ(callsOf(first.components[0].mc_moves_statistics, move), numberOfCalls);
  EXPECT_EQ(callsOf(second.components[0].mc_moves_statistics, move), 0uz);
  EXPECT_EQ(callsOf(first.components[1].mc_moves_statistics, move), 0uz);
  EXPECT_EQ(callsOf(second.components[1].mc_moves_statistics, move), 0uz);
  // one trial per call for either component, in the box that was drawn for it
  EXPECT_EQ(trialsOf(first.components[0].mc_moves_statistics, move) +
                trialsOf(second.components[0].mc_moves_statistics, move),
            static_cast<double>(numberOfCalls));
  EXPECT_EQ(trialsOf(first.components[1].mc_moves_statistics, move) +
                trialsOf(second.components[1].mc_moves_statistics, move),
            static_cast<double>(numberOfCalls));
  for (const System* system : {&first, &second})
  {
    const MCMoveStatistics& partner = system->components[1].mc_moves_statistics;
    if (trialsOf(partner, move) > 0.0)
    {
      EXPECT_NE(partner.writeMCMoveStatistics().find(name), std::string::npos);
    }
  }

  // a component without another one to change into: the call does nothing, and is counted
  for (std::size_t i = 0; i != 5; ++i)
  {
    ASSERT_EQ(MC_Moves::performRandomMoveProduction(random, first, second, 1, fractionalMoleculeSystem, 0, move), move);
  }
  EXPECT_EQ(callsOf(first.components[1].mc_moves_statistics, move), 5uz);
  EXPECT_EQ(trialsOf(first.components[1].mc_moves_statistics, move) +
                trialsOf(second.components[1].mc_moves_statistics, move),
            static_cast<double>(numberOfCalls));
}

// The floor on the Rosenbluth factor is one on the factor of a step: for the first bead the sum of the Boltzmann
// factors over the number of trial positions, the weight the grow is given. The sum itself was compared with the
// floor, so that a first bead went through with a factor up to the number of positions below it.
TEST(UNHELD_CONSTRAINTS_AND_CBMC_FIXES, the_first_bead_is_held_to_the_floor_on_its_rosenbluth_factor)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  const Component methane = Component::makeMethane(forceField, 0);
  const SimulationBox box(30.0, 30.0, 30.0);
  const double beta = 1.0 / (Units::KB * 300.0);
  const std::optional<Framework> noFramework{};
  const std::vector<std::optional<InterpolationEnergyGrid>> noGrids(forceField.pseudoAtoms.size() + 1);
  const std::optional<InterpolationEnergyGrid> noExternalFieldGrid{};
  const Atom firstBead = methane.atoms.front();

  // an empty box: every position has the same Boltzmann factor, and the weight is that factor whatever is drawn
  CBMC::GrowContext context(false, forceField, box, noGrids, noExternalFieldGrid, noFramework, std::span<const Atom>{},
                            std::span<const Atom>{}, beta, CBMC::CutOffMode::Full);
  context.settings.numberOfFirstBeadPositions = 8;
  RandomNumber random(7);
  for (const CBMC::FirstBeadScheme scheme :
       {CBMC::FirstBeadScheme::MultipleFirstBead, CBMC::FirstBeadScheme::Reinsertion})
  {
    context.settings.minimumRosenbluthFactor = 0.0;
    const std::optional<CBMC::FirstBeadData> unheld = CBMC::growFirstBead(random, context, methane, firstBead, scheme);
    ASSERT_TRUE(unheld.has_value());
    const double weight = unheld->rosenbluthWeight();
    ASSERT_GT(weight, 0.0);

    // a floor of twice the weight is above it (and below the sum of the eight factors, which passed before)
    context.settings.minimumRosenbluthFactor = 2.0 * weight;
    EXPECT_FALSE(CBMC::growFirstBead(random, context, methane, firstBead, scheme).has_value());
    // one of half the weight is below it
    context.settings.minimumRosenbluthFactor = 0.5 * weight;
    const std::optional<CBMC::FirstBeadData> held = CBMC::growFirstBead(random, context, methane, firstBead, scheme);
    ASSERT_TRUE(held.has_value());
    EXPECT_NEAR(held->rosenbluthWeight(), weight, 1.0e-12 * weight);
  }
}

// The normal modes, the elastic constants, the Born tensor and the force constants of the phonons are functions of
// their own, which the minimization driver calls after its set-up has refused the terms that nothing holds. Called
// without the driver they took a molecule with a FIXED torsion or bend as one without the term. They refuse it now.
TEST(UNHELD_CONSTRAINTS_AND_CBMC_FIXES, the_analyses_of_a_minimum_refuse_unheld_terms_without_the_driver)
{
  const ForceField forceField = makeSingleTypeForceField();
  const auto bondsAndBends = []
  {
    Potentials::IntraMolecularPotentials potentials{};
    potentials.bonds = {BondPotential({0, 1}, BondType::Harmonic, {96500.0, 1.54}),
                        BondPotential({1, 2}, BondType::Harmonic, {96500.0, 1.54}),
                        BondPotential({2, 3}, BondType::Harmonic, {96500.0, 1.54})};
    potentials.bends = {BendPotential({0, 1, 2}, BendType::Harmonic, {62500.0, 114.0}),
                        BendPotential({1, 2, 3}, BendType::Harmonic, {62500.0, 114.0})};
    return potentials;
  };
  const std::vector<Atom> atoms = {site({-1.9, 0.6, 0.0}), site({-0.6, -0.2, 0.0}), site({0.6, 0.2, 0.0}),
                                   site({1.9, -0.6, 0.0})};
  const auto messageOf = [](const auto& call)
  {
    try
    {
      call();
    }
    catch (const std::exception& error)
    {
      return std::string(error.what());
    }
    return std::string{};
  };
  const auto messages = [&](const System& system)
  {
    const std::array<double3, 1> gamma{double3(0.0, 0.0, 0.0)};
    return std::vector<std::string>{
        messageOf([&] { (void)computeNormalModes(system); }),
        messageOf([&] { (void)computeElasticConstants(system); }),
        messageOf([&] { (void)computeAffineBornTensor(system); }),
        messageOf([&] { (void)computeRealSpaceForceConstants(system); }),
        messageOf([&] { (void)computePhononDispersion(system, gamma, false); }),
    };
  };

  Potentials::IntraMolecularPotentials fixedTorsion = bondsAndBends();
  fixedTorsion.torsions = {TorsionPotential({0, 1, 2, 3}, TorsionType::Fixed, {180.0})};
  const Component held(forceField, "fixed-torsion", 425.0, 3.8e6, 0.2, atoms, chainOf(4), fixedTorsion, 5, 21);
  ASSERT_EQ(held.unsupportedDynamicsConstraints.size(), 1uz);
  // (a box without molecules: the growth of a molecule refuses the term by itself, and the functions look at the
  // components)
  const System refused(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1.0e4, 1.0, {}, {held}, {}, {0}, 5);
  EXPECT_THROW(refused.requireSupportedMinimizationConstraints(), std::runtime_error);
  for (const std::string& message : messages(refused))
  {
    EXPECT_NE(message.find("does not hold"), std::string::npos) << message;
    EXPECT_NE(message.find("fixed-torsion"), std::string::npos) << message;
  }

  // the same molecule with a torsion that has an energy is taken as before
  Potentials::IntraMolecularPotentials harmonicTorsion = bondsAndBends();
  harmonicTorsion.torsions = {TorsionPotential({0, 1, 2, 3}, TorsionType::Harmonic, {500.0, 180.0})};
  const Component free(forceField, "harmonic-torsion", 425.0, 3.8e6, 0.2, atoms, chainOf(4), harmonicTorsion, 5, 21);
  ASSERT_TRUE(free.unsupportedDynamicsConstraints.empty());
  const System taken(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1.0e4, 1.0, {}, {free}, {}, {1}, 5);
  EXPECT_NO_THROW(taken.requireSupportedMinimizationConstraints());
  for (const std::string& message : messages(taken))
  {
    EXPECT_EQ(message.find("does not hold"), std::string::npos) << message;
  }
  EXPECT_EQ(computeNormalModes(taken).eigenvalues.size(), 12uz);
}
