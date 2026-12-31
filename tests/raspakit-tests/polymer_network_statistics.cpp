#include <gtest/gtest.h>

import std;

import archive;
import atom;
import bend_potential;
import bond_potential;
import torsion_potential;
import component;
import connectivity_table;
import double3;
import forcefield;
import molecule;
import simulationbox;
import system;
import intra_molecular_potentials;
import polymer_links;
import reactive_group;
import polymer_reactions;
import property_polymer_chains;
import input_reader;
import polymerization;

// The polymer link table between reactions and in its network statistics: the adjacency a reaction changes is seen
// by the angular strain of the next candidate of the same scan (before the derived term lists are rebuilt), the
// order of two retypings of one atom at the same step is the order of the reactions, and the nodes of the network
// statistics are the fragments of the molecules (a molecule a reaction split is two nodes). A bond of a molecule is
// broken once: the scans of the driver offer no group to a rule that would break its bond again, both pieces of a
// group that was split carry its state into their chains and are measured before it reacts, and two tables are equal
// when all that is archived is equal.

namespace
{
ForceField twoTypeForceField()
{
  return ForceField({{"A", false, 14.0, 0.0, 0.0, 6, false}, {"B", false, 14.0, 0.0, 0.0, 6, false}},
                    {{50.0, 3.5}, {50.0, 3.5}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, false, false,
                    false);
}

/// A two-bead molecule A-B (head 0, tail 1) with a harmonic bond, a reactive group 'vinyl' on it.
Component dimer(const ForceField& forceField, const std::string& name, bool reactive)
{
  ConnectivityTable connectivityTable(2);
  connectivityTable[0, 1] = true;
  connectivityTable[1, 0] = true;
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bonds.push_back(BondPotential({0, 1}, BondType::Harmonic, {96500.0, 1.54}));
  const std::vector<Atom> beads{Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false),
                                Atom({1.54, 0.0, 0.0}, 0.0, 1.0, 0, 1, 0, false, false)};
  Component component =
      Component(forceField, name, 425.0, 3796000.0, 0.199, beads, connectivityTable, potentials, 5, 21);
  if (reactive)
  {
    component.reactiveGroups.push_back(
        ReactiveGroup{.type = "vinyl", .atoms = {{"head", 0}, {"tail", 1}}, .initialState = "monomer"});
  }
  return component;
}

/// A single-bead molecule A.
Component monomer(const ForceField& forceField, const std::string& name)
{
  ConnectivityTable connectivityTable(1);
  Potentials::IntraMolecularPotentials potentials{};
  const std::vector<Atom> beads{Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)};
  return Component(forceField, name, 425.0, 3796000.0, 0.199, beads, connectivityTable, potentials, 5, 21);
}

/// Templates for every type combination of A and B: harmonic bonds and bends, a TraPPE torsion.
void addTemplates(PolymerLinkTable& table, const ForceField& forceField)
{
  const std::array<std::string, 2> names{"A", "B"};
  for (std::size_t a = 0; a < 2; ++a)
  {
    for (std::size_t b = a; b < 2; ++b)
    {
      table.templates.bonds.push_back({.types = {names[a], names[b]}, .type = BondType::Harmonic, .parameters = {96500.0, 1.54}});
    }
  }
  for (std::size_t a = 0; a < 2; ++a)
  {
    for (std::size_t b = 0; b < 2; ++b)
    {
      for (std::size_t c = a; c < 2; ++c)
      {
        table.templates.bends.push_back(
            {.types = {names[a], names[b], names[c]}, .type = BendType::Harmonic, .parameters = {62500.0, 112.0}});
      }
    }
  }
  for (std::size_t a = 0; a < 2; ++a)
  {
    for (std::size_t b = 0; b < 2; ++b)
    {
      for (std::size_t c = 0; c < 2; ++c)
      {
        for (std::size_t d = 0; d < 2; ++d)
        {
          if (std::array<std::size_t, 4>{d, c, b, a} < std::array<std::size_t, 4>{a, b, c, d}) continue;
          table.templates.torsions.push_back({.types = {names[a], names[b], names[c], names[d]},
                                              .type = TorsionType::TraPPE,
                                              .parameters = {0.0, 355.03, -68.19, 791.32}});
        }
      }
    }
  }
  table.templates.resolve(forceField);
}

/// Three dimers in a zigzag; initiation, propagation (tail-head bond) and scission (the head-tail bond of a dead
/// group broken) rules; the table activated, the first group a radical.
System reactiveSystem(const ForceField& forceField)
{
  System system = System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {},
                         {dimer(forceField, "dimer", true)}, {}, {3}, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  const std::array<double3, 6> positions{double3(10.0, 10.0, 10.0), double3(11.3, 10.8, 10.1),
                                         double3(12.7, 10.4, 10.9), double3(14.0, 11.2, 11.0),
                                         double3(15.4, 10.7, 11.8), double3(16.7, 11.5, 11.9)};
  for (std::size_t i = 0; i < 6; ++i) atoms[i].position = positions[i];

  PolymerLinkTable& table = system.polymerLinks;
  addTemplates(table, forceField);

  ReactionRule initiation{};
  initiation.name = "initiation";
  initiation.reactants = {{.label = "A", .type = "vinyl", .state = "monomer"}};
  initiation.products = {{.state = "radical"}};
  ReactionRule propagation{};
  propagation.name = "propagation";
  propagation.reactants = {{.label = "R", .type = "vinyl", .state = "radical"},
                           {.label = "M", .type = "vinyl", .state = "monomer"}};
  propagation.products = {{.state = "dead"}, {.state = "radical"}};
  propagation.capture = std::array<RoleRef, 2>{RoleRef{"R", "tail"}, RoleRef{"M", "head"}};
  propagation.formBonds = {{RoleRef{"R", "tail"}, RoleRef{"M", "head"}}};
  ReactionRule scission{};
  scission.name = "scission";
  scission.reactants = {{.label = "D", .type = "vinyl", .state = "dead"}};
  scission.products = {{.state = "cleaved"}};
  scission.breakBonds = {{RoleRef{"D", "head"}, RoleRef{"D", "tail"}}};
  table.scheme.rules = {initiation, propagation, scission};
  table.scheme.resolve(system.components, forceField);
  table.activate(system.components, system.numberOfMoleculesPerComponent);
  table.currentStep = 1000;
  const std::array<std::size_t, 1> first{0};
  table.apply(0, first, {}, {}, forceField, system.components, atoms, std::span<Molecule>(system.moleculeData),
              system.simulationBox, 1000);
  return system;
}
}  // namespace

// The group bookkeeping of the polymer table is laid out over the molecules at activation. The System refuses to
// insert, delete, move or exchange a molecule while a table is active, instead of leaving the table's references
// pointing at other molecules.
TEST(Polymer_links, an_active_table_fixes_the_molecules_of_the_system)
{
  const ForceField forceField = twoTypeForceField();
  System system = reactiveSystem(forceField);
  ASSERT_TRUE(system.polymerLinks.activated);
  const std::vector<Atom> copy(system.spanOfMolecule(0, 2).begin(), system.spanOfMolecule(0, 2).end());

  EXPECT_THROW(system.swapMolecules(0, 0, 2), std::runtime_error);
  EXPECT_THROW(system.deleteMolecule(0, 2, system.spanOfMolecule(0, 2)), std::runtime_error);
  EXPECT_THROW(system.insertMolecule(0, Molecule{}, copy), std::runtime_error);
  EXPECT_THROW(system.makeFractionalMoleculeWhole(0, 0), std::runtime_error);
  System other = reactiveSystem(forceField);
  EXPECT_THROW(system.exchangeMolecule(other, 0, 1, 1), std::runtime_error);
  EXPECT_THROW(system.exchangeConfiguration(other), std::runtime_error);
  EXPECT_EQ(system.numberOfMoleculesPerComponent[0], 3uz);

  // without an active table the same system takes every one of them
  System plain = System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {},
                        {dimer(forceField, "dimer", true)}, {}, {3}, 5);
  EXPECT_NO_THROW(plain.swapMolecules(0, 0, 2));
  EXPECT_NO_THROW(plain.insertMolecule(0, Molecule{}, copy));
  EXPECT_NO_THROW(plain.deleteMolecule(0, 3, plain.spanOfMolecule(0, 3)));
}

TEST(Polymer_links, adjacency_follows_a_reaction_before_the_rebuild)
{
  const ForceField forceField = twoTypeForceField();
  System system = reactiveSystem(forceField);
  PolymerLinkTable& table = system.polymerLinks;
  const std::vector<Component>& components = system.components;
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  table.rebuild(forceField, components, system.numberOfMoleculesPerComponent, atoms);

  // atoms: molecule m has head 2m and tail 2m + 1
  const std::map<std::uint32_t, std::uint16_t> noRetyping{};
  const double before = table.angularStrain(3, 4, system.simulationBox, components, atoms, noRetyping);

  // The strain of a reaction is that of the topology of its products. Two bonds formed at once, tail(0)-head(1)
  // and tail(1)-head(2): the torsion through both is counted, once (bond by bond in the topology before the
  // reaction it was in neither). A bond broken, head(1)-tail(1): the terms across it are not those of the product.
  const std::array<std::array<std::uint32_t, 2>, 1> one{{{3u, 4u}}};
  const std::array<std::array<std::uint32_t, 2>, 2> both{{{1u, 2u}, {3u, 4u}}};
  const std::array<std::array<std::uint32_t, 2>, 1> opened{{{2u, 3u}}};
  EXPECT_DOUBLE_EQ(table.angularStrain(one, {}, system.simulationBox, components, atoms, noRetyping), before);
  const double first = table.angularStrain(1, 2, system.simulationBox, components, atoms, noRetyping);
  const double together = table.angularStrain(both, {}, system.simulationBox, components, atoms, noRetyping);
  const double ringOpened = table.angularStrain(one, opened, system.simulationBox, components, atoms, noRetyping);
  EXPECT_GT(std::abs(ringOpened - before), 1.0e-8);

  // propagation 0 -> 1 forms the bond tail(0)-head(1); the strain of the candidate tail(1)-head(2) then holds the
  // torsion tail(0)-head(1)-tail(1)-head(2) through the new bond
  const std::array<std::size_t, 2> pair{0, 1};
  table.apply(1, pair, {}, {}, forceField, components, atoms, std::span<Molecule>(system.moleculeData),
              system.simulationBox, 1000);
  EXPECT_TRUE(std::ranges::contains(table.neighboursOf(1, components), 2u));
  EXPECT_TRUE(std::ranges::contains(table.neighboursOf(2, components), 1u));
  const double withoutRebuild = table.angularStrain(3, 4, system.simulationBox, components, atoms, noRetyping);
  table.rebuild(forceField, components, system.numberOfMoleculesPerComponent, atoms);
  const double withRebuild = table.angularStrain(3, 4, system.simulationBox, components, atoms, noRetyping);
  EXPECT_NEAR(withoutRebuild, withRebuild, 1e-10);
  EXPECT_GT(std::abs(withRebuild - before), 1.0);
  // (the torsion through the two bonds: what the second bond gains once the first is there)
  EXPECT_NEAR(together - first - before, withRebuild - before, 1e-9);

  // scission of the dead group 0 breaks head(0)-tail(0): gone from the adjacency at once
  const std::array<std::size_t, 1> dead{0};
  table.apply(2, dead, {}, {}, forceField, components, atoms, std::span<Molecule>(system.moleculeData),
              system.simulationBox, 1000);
  EXPECT_FALSE(std::ranges::contains(table.neighboursOf(0, components), 1u));
  EXPECT_EQ(table.neighboursOf(1, components), std::vector<std::uint32_t>{2u});
  const double broken = table.angularStrain(3, 4, system.simulationBox, components, atoms, noRetyping);
  table.rebuild(forceField, components, system.numberOfMoleculesPerComponent, atoms);
  EXPECT_NEAR(broken, table.angularStrain(3, 4, system.simulationBox, components, atoms, noRetyping), 1e-10);
  EXPECT_FALSE(std::ranges::contains(table.neighboursOf(0, components), 1u));
}

TEST(Polymer_links, network_nodes_are_the_fragments_of_a_split_molecule)
{
  const ForceField forceField = twoTypeForceField();
  // an initiator dimer (molecule 0 of component 0) and two monomers (component 1); each initiator atom bonded to
  // one monomer; the initiator split by a broken bond, its halves 11 A apart in a 20 A box
  System system = System(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e5, 1.0, {},
                         {dimer(forceField, "initiator", true), monomer(forceField, "monomer")}, {}, {1, 2}, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  atoms[0].position = double3(1.0, 10.0, 10.0);
  atoms[1].position = double3(12.0, 10.0, 10.0);
  atoms[2].position = double3(2.5, 10.0, 10.0);
  atoms[3].position = double3(13.5, 10.0, 10.0);

  PolymerLinkTable& table = system.polymerLinks;
  // activation lays out the atoms (a scheme is required, the group of the initiator takes no part here)
  ReactionRule rule{};
  rule.name = "initiation";
  rule.reactants = {{.label = "A", .type = "vinyl", .state = "monomer"}};
  rule.products = {{.state = "radical"}};
  table.scheme.rules = {rule};
  table.scheme.resolve(system.components, forceField);
  table.activate(system.components, system.numberOfMoleculesPerComponent);
  table.bonds.push_back(PolymerBond{PolymerAtomRef{0, 0, 0}, PolymerAtomRef{1, 0, 0}, 0, 0, 1.5});
  table.bonds.push_back(PolymerBond{PolymerAtomRef{0, 0, 1}, PolymerAtomRef{1, 1, 0}, 0, 0, 1.5});

  // intact initiator: one cluster of three nodes
  PolymerLinkTable::NetworkStatistics intact = table.networkStatistics(system.simulationBox, system.components, atoms);
  EXPECT_EQ(intact.moleculesInNetwork, 3uz);
  EXPECT_EQ(intact.numberOfClusters, 1uz);
  EXPECT_EQ(intact.largestCluster, 3uz);
  EXPECT_EQ(intact.cycleRank, 0uz);
  EXPECT_EQ(intact.spanningClusters, 0uz);

  // split initiator: its halves are two nodes, each in its own cluster, and no cycle runs through the molecule
  table.brokenBonds.push_back(BrokenBond{PolymerAtomRef{0, 0, 0}, PolymerAtomRef{0, 0, 1}, 1, 0});
  PolymerLinkTable::NetworkStatistics split = table.networkStatistics(system.simulationBox, system.components, atoms);
  EXPECT_EQ(split.moleculesInNetwork, 4uz);
  EXPECT_EQ(split.numberOfClusters, 2uz);
  EXPECT_EQ(split.largestCluster, 2uz);
  EXPECT_EQ(split.cycleRank, 0uz);
  EXPECT_EQ(split.spanningClusters, 0uz);
  EXPECT_FALSE(split.percolates[0]);

  // a bond between the two monomers closes the chain half-monomer-monomer-half: with the halves as separate nodes
  // it is a chain (no cycle), with the molecule as one node it would be a ring
  table.bonds.push_back(PolymerBond{PolymerAtomRef{1, 0, 0}, PolymerAtomRef{1, 1, 0}, 0, 0, 1.5});
  atoms[3].position = double3(19.5, 10.0, 10.0);
  atoms[1].position = double3(18.0, 10.0, 10.0);
  PolymerLinkTable::NetworkStatistics ring = table.networkStatistics(system.simulationBox, system.components, atoms);
  EXPECT_EQ(ring.numberOfClusters, 1uz);
  EXPECT_EQ(ring.cycleRank, 0uz);
  EXPECT_EQ(ring.spanningClusters, 0uz);

  // a split molecule that no polymer bond has reached yet: its fragments are units all the same, and the fraction in
  // the largest cluster is taken of both halves of the initiator (the monomers have no groups here, and count above
  // the line only: of the unsplit initiator the fraction was two)
  table.bonds.clear();
  const PolymerLinkTable::NetworkStatistics untouched =
      table.networkStatistics(system.simulationBox, system.components, atoms);
  EXPECT_EQ(untouched.moleculesInNetwork, 0uz);
  table.bonds.push_back(PolymerBond{PolymerAtomRef{1, 0, 0}, PolymerAtomRef{1, 1, 0}, 0, 0, 1.5});
  const PolymerLinkTable::NetworkStatistics pair =
      table.networkStatistics(system.simulationBox, system.components, atoms);
  EXPECT_EQ(pair.largestCluster, 2uz);
  EXPECT_NEAR(pair.gelFraction, 1.0, 1e-12);
}

// The terms a retyping changes are ramped from its step on, whatever the state the reaction leaves the group in: a
// reaction that puts the group back in its initial state retypes atoms as well, and its ramp ended at once.
TEST(Polymer_links, a_retyping_ramps_also_when_the_group_is_in_its_initial_state)
{
  const ForceField forceField = twoTypeForceField();
  System system = reactiveSystem(forceField);
  PolymerLinkTable& table = system.polymerLinks;
  table.relaxationSteps = 100;
  table.currentStep = 5000;
  EXPECT_FALSE(table.rampsActive());

  table.retypings.push_back(Retyping{.atom = PolymerAtomRef{0, 2, 0}, .from = 0, .to = 1, .step = 4950});
  EXPECT_TRUE(table.rampsActive());
  table.currentStep = 5049;
  EXPECT_TRUE(table.rampsActive());
  table.currentStep = 5050;
  EXPECT_FALSE(table.rampsActive());
}

// A pair that is bonded already takes no second bond, which would count its bond, bend and torsion terms twice: a
// bond of the molecule, or one of an earlier reaction. The scan leaves such a pair out, and the reaction refuses it.
TEST(Polymer_links, a_bonded_pair_takes_no_second_bond)
{
  const ForceField forceField = twoTypeForceField();
  System system = reactiveSystem(forceField);
  PolymerLinkTable& table = system.polymerLinks;
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  const ReactionRule& propagation = table.scheme.rules[1];
  const auto react = [&](std::array<std::size_t, 2> groups)
  {
    table.apply(1, groups, {}, {}, forceField, system.components, atoms, std::span<Molecule>(system.moleculeData),
                system.simulationBox, 1000);
  };

  const std::array<std::size_t, 2> first{0, 1}, second{1, 2}, itself{1, 1};
  const auto before = table.groupState;
  EXPECT_TRUE(table.canFormBonds(propagation, first, system.components));
  react(first);
  ASSERT_EQ(table.bonds.size(), 1uz);

  EXPECT_FALSE(table.canFormBonds(propagation, first, system.components));
  // (tail and head of one molecule: the bond the molecule has itself)
  EXPECT_FALSE(table.canFormBonds(propagation, itself, system.components));
  // with the groups back in the states of the reactants, the bond is all there is against it
  const auto after = std::exchange(table.groupState, before);
  EXPECT_THROW(react(first), std::runtime_error);
  EXPECT_EQ(table.bonds.size(), 1uz);
  table.groupState = after;

  EXPECT_TRUE(table.canFormBonds(propagation, second, system.components));
  react(second);
  EXPECT_EQ(table.bonds.size(), 2uz);

  // the adjacency is that of the bonds after a rebuild as well, as after a restart
  table.rebuild(forceField, system.components, system.numberOfMoleculesPerComponent, atoms);
  EXPECT_FALSE(table.canFormBonds(propagation, first, system.components));
  EXPECT_FALSE(table.canFormBonds(propagation, second, system.components));
}

// What a scheme says of its bonds is checked when it is resolved: the capture distance is one between the two
// reactants, in either order, and no bond is named twice.
TEST(Polymer_links, a_scheme_names_each_reactant_and_each_bond_once)
{
  const ForceField forceField = twoTypeForceField();
  const System system = reactiveSystem(forceField);
  const ReactionScheme& resolved = system.polymerLinks.scheme;
  const auto resolve = [&](auto&& change)
  {
    ReactionScheme scheme = resolved;
    change(scheme);
    scheme.resolve(system.components, forceField);
    return scheme;
  };
  const RoleRef radicalTail{"R", "tail"}, radicalHead{"R", "head"}, monomerHead{"M", "head"};

  const ReactionScheme swapped = resolve([&](ReactionScheme& scheme)
                                         {
                                           scheme.rules[1].capture =
                                               std::array<RoleRef, 2>{monomerHead, radicalTail};
                                         });
  EXPECT_EQ(swapped.rules[1].captureAtoms, resolved.rules[1].captureAtoms);
  EXPECT_THROW(resolve([&](ReactionScheme& scheme)
                       { scheme.rules[1].capture = std::array<RoleRef, 2>{radicalTail, radicalHead}; }),
               std::runtime_error);
  EXPECT_THROW(resolve([&](ReactionScheme& scheme)
                       { scheme.rules[1].formBonds = {{radicalTail, monomerHead}, {monomerHead, radicalTail}}; }),
               std::runtime_error);
  EXPECT_THROW(resolve(
                   [&](ReactionScheme& scheme)
                   {
                     scheme.rules[2].breakBonds = {{RoleRef{"D", "head"}, RoleRef{"D", "tail"}},
                                                   {RoleRef{"D", "tail"}, RoleRef{"D", "head"}}};
                   }),
               std::runtime_error);
}

// A bond that a reaction broke and a later one formed again is a bond like any other. The table knew that the pair had
// been broken, and left out every term through it from then on: the bond itself, and the bends and torsions of the
// bonds formed next to it.
TEST(Polymer_links, a_bond_that_is_formed_again_has_its_terms)
{
  const ForceField forceField = twoTypeForceField();
  System system = reactiveSystem(forceField);
  PolymerLinkTable& table = system.polymerLinks;
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  // atoms: molecule m has head 2m and tail 2m + 1
  const auto reference = [](std::uint32_t atom) { return PolymerAtomRef{0, atom / 2u, atom % 2u}; };
  const auto form = [&](std::uint32_t a, std::uint32_t b, std::uint64_t step)
  { table.bonds.push_back(PolymerBond{reference(a), reference(b), 1, step, 1.5}); };
  const auto rebuild = [&]
  {
    table.currentStep = 5000;
    table.rebuild(forceField, system.components, system.numberOfMoleculesPerComponent, atoms);
  };
  const auto has = [](const auto& terms, auto key)
  {
    auto reversed = key;
    std::ranges::reverse(reversed);
    return std::ranges::any_of(terms, [&](const auto& term)
                               { return !term.endStep && (term.atoms == key || term.atoms == reversed); });
  };
  using Bond = std::array<std::uint32_t, 2>;
  using Bend = std::array<std::uint32_t, 3>;
  using Torsion = std::array<std::uint32_t, 4>;

  // tail(0)-head(1) at step 1000, the molecule 1 split at step 2000
  form(1, 2, 1000);
  table.brokenBonds.push_back(BrokenBond{reference(2), reference(3), 2, 2000});
  rebuild();
  EXPECT_TRUE(has(table.linkBonds, Bond{1, 2}));
  EXPECT_FALSE(has(table.linkBonds, Bond{2, 3}));
  EXPECT_FALSE(has(table.linkBends, Bend{1, 2, 3}));

  // still split: a bond formed next to the broken pair has no terms through it
  form(3, 4, 2500);
  rebuild();
  EXPECT_TRUE(has(table.linkBonds, Bond{3, 4}));
  EXPECT_FALSE(has(table.linkBends, Bend{2, 3, 4}));

  // joined again at step 3000: the bond, and every term through it
  form(2, 3, 3000);
  rebuild();
  EXPECT_TRUE(has(table.linkBonds, Bond{2, 3}));
  EXPECT_TRUE(has(table.linkBends, Bend{1, 2, 3}));
  EXPECT_TRUE(has(table.linkBends, Bend{2, 3, 4}));
  EXPECT_TRUE(has(table.linkTorsions, Torsion{1, 2, 3, 4}));
  EXPECT_TRUE(has(table.linkTorsions, Torsion{0, 1, 2, 3}));
}

namespace
{
/// Three dimers in a zigzag as an initiator that splits: 'homolysis' breaks the bond of a dimer and leaves two
/// radicals, which add to a monomer one after the other, the tail first and the head second. The monomer that is
/// added is a dead end here, so that the state of the split group is all that can make a chain living.
System splitInitiatorSystem(const ForceField& forceField)
{
  System system = System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {},
                         {dimer(forceField, "dimer", true)}, {}, {3}, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  const std::array<double3, 6> positions{double3(10.0, 10.0, 10.0), double3(11.3, 10.8, 10.1),
                                         double3(12.7, 10.4, 10.9), double3(14.0, 11.2, 11.0),
                                         double3(15.4, 10.7, 11.8), double3(16.7, 11.5, 11.9)};
  for (std::size_t i = 0; i < 6; ++i) atoms[i].position = positions[i];

  PolymerLinkTable& table = system.polymerLinks;
  addTemplates(table, forceField);

  ReactionRule homolysis{};
  homolysis.name = "homolysis";
  homolysis.reactants = {{.label = "I", .type = "vinyl", .state = "monomer"}};
  homolysis.products = {{.state = "two_radicals"}};
  homolysis.breakBonds = {{RoleRef{"I", "head"}, RoleRef{"I", "tail"}}};
  ReactionRule first{};
  first.name = "first_addition";
  first.reactants = {{.label = "I", .type = "vinyl", .state = "two_radicals"},
                     {.label = "M", .type = "vinyl", .state = "monomer"}};
  first.products = {{.state = "one_radical"}, {.state = "end"}};
  first.capture = std::array<RoleRef, 2>{RoleRef{"I", "tail"}, RoleRef{"M", "head"}};
  first.formBonds = {{RoleRef{"I", "tail"}, RoleRef{"M", "head"}}};
  ReactionRule second{};
  second.name = "second_addition";
  second.reactants = {{.label = "I", .type = "vinyl", .state = "one_radical"},
                      {.label = "M", .type = "vinyl", .state = "monomer"}};
  second.products = {{.state = "spent"}, {.state = "end"}};
  second.capture = std::array<RoleRef, 2>{RoleRef{"I", "head"}, RoleRef{"M", "head"}};
  second.formBonds = {{RoleRef{"I", "head"}, RoleRef{"M", "head"}}};
  table.scheme.rules = {homolysis, first, second};
  table.scheme.resolve(system.components, forceField);
  table.activate(system.components, system.numberOfMoleculesPerComponent);
  table.relaxationSteps = 100;
  return system;
}

/// The driver of a polymerization of dimers A-B (head 0, tail 1; a 'vinyl' group in the state 'monomer') at
/// 'positions' with the reactions 'reactions' (the entries of the 'Reactions' list, as text), read from input files
/// as a run reads them. The files are written to a directory below the current one, which is removed again. The
/// table is activated at step 1000 with a ramp of 100 steps; the molecular dynamics is not set up, a scan reads the
/// positions and the table only. (The seed of the random numbers is given: the draws of the scans are those of
/// every run.)
std::unique_ptr<Polymerization> polymerizationOf(std::span<const double3> positions, std::string_view reactions,
                                                 std::string_view systemSettings = {})
{
  const std::string forceField = R"({
  "MixingRule" : "Lorentz-Berthelot",
  "TruncationMethod" : "shifted",
  "TailCorrections" : false,
  "PseudoAtoms" : [
    {"name" : "A", "framework" : false, "print_to_output" : true, "element" : "C", "print_as" : "C", "mass" : 14.0,
     "charge" : 0.0},
    {"name" : "B", "framework" : false, "print_to_output" : true, "element" : "C", "print_as" : "C", "mass" : 14.0,
     "charge" : 0.0}
  ],
  "SelfInteractions" : [
    {"name" : "A", "type" : "lennard-jones", "parameters" : [50.0, 3.5]},
    {"name" : "B", "type" : "lennard-jones", "parameters" : [50.0, 3.5]}
  ]
}
)";
  const std::string molecule = R"({
  "CriticalTemperature" : 425.0,
  "CriticalPressure" : 3796000.0,
  "AcentricFactor" : 0.199,
  "ReactiveGroups" : [{"Type" : "vinyl", "State" : "monomer", "Atoms" : {"head" : 0, "tail" : 1}}],
  "pseudoAtoms" : [["A", [0.0, 0.0, 0.0]], ["B", [1.54, 0.0, 0.0]]],
  "Connectivity" : [[0, 1]],
  "Bonds" : [[["A", "B"], "HARMONIC", [96500.0, 1.54]]]
}
)";
  // the bonded tables of the product for every sequence of A and B (each sequence once, in one direction)
  const std::array<std::string, 2> names{"A", "B"};
  std::string bonds{}, bends{}, torsions{};
  for (std::size_t a = 0; a < 2; ++a)
  {
    for (std::size_t b = 0; b < 2; ++b)
    {
      if (a <= b)
      {
        bonds += std::format("{}[[\"{}\", \"{}\"], \"HARMONIC\", [96500.0, 1.54]]", bonds.empty() ? "" : ", ", names[a],
                             names[b]);
      }
      for (std::size_t c = a; c < 2; ++c)
      {
        bends += std::format("{}[[\"{}\", \"{}\", \"{}\"], \"HARMONIC\", [62500.0, 112.0]]", bends.empty() ? "" : ", ",
                             names[a], names[b], names[c]);
      }
      for (std::size_t c = 0; c < 2; ++c)
      {
        for (std::size_t d = 0; d < 2; ++d)
        {
          if (std::array<std::size_t, 4>{d, c, b, a} < std::array<std::size_t, 4>{a, b, c, d}) continue;
          torsions += std::format("{}[[\"{}\", \"{}\", \"{}\", \"{}\"], \"TRAPPE\", [0.0, 355.03, -68.19, 791.32]]",
                                  torsions.empty() ? "" : ", ", names[a], names[b], names[c], names[d]);
        }
      }
    }
  }
  std::string input = R"({
  "SimulationType" : "Polymerization",
  "RandomSeed" : 12,
  "NumberOfProductionCycles" : 1,
  "Systems" : [
    {
      "Type" : "Box",
      "BoxLengths" : [30.0, 30.0, 30.0],
      "ExternalTemperature" : 300.0,
      "ChargeMethod" : "None",
)";
  input += std::string(systemSettings);
  input += "      \"Polymerization\" : {\n        \"Reactions\" : [" + std::string(reactions) + "],\n";
  input += "        \"Bonds\" : [" + bonds + "],\n        \"Bends\" : [" + bends + "],\n        \"Torsions\" : [" +
           torsions + "]\n      }\n    }\n  ],\n";
  input += std::format("  \"Components\" : [{{\"Name\" : \"dimer\", \"CreateNumberOfMolecules\" : {}}}]\n}}\n",
                       positions.size() / 2);

  // (the reader looks for the force field and the molecule in the working directory)
  struct WorkingDirectory
  {
    std::filesystem::path original{std::filesystem::current_path()};
    std::filesystem::path directory{original / "polymer_links_reaction_scan_input"};
    WorkingDirectory()
    {
      std::filesystem::create_directories(directory);
      std::filesystem::current_path(directory);
    }
    ~WorkingDirectory()
    {
      std::error_code ignored;
      std::filesystem::current_path(original, ignored);
      std::filesystem::remove_all(directory, ignored);
    }
  };
  std::unique_ptr<Polymerization> driver{};
  {
    const WorkingDirectory workingDirectory{};
    std::ofstream("force_field.json") << forceField;
    std::ofstream("dimer.json") << molecule;
    std::ofstream("simulation.json") << input;
    InputReader reader("simulation.json");
    driver = std::make_unique<Polymerization>(reader);
  }

  System& system = driver->md.systems[0];
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  for (std::size_t i = 0; i < positions.size(); ++i) atoms[i].position = positions[i];
  PolymerLinkTable& table = system.polymerLinks;
  table.activate(system.components, system.numberOfMoleculesPerComponent);
  table.relaxationSteps = 100;
  table.currentStep = 1000;
  return driver;
}
}  // namespace

// A scan of the unimolecular rules offers a group to a rule only while the bond that the rule breaks is there. A rule
// that breaks a bond and leaves the group in the state it was in finds the group in that state at the next scan; the
// reaction refuses to break a broken bond, and the run ended there.
TEST(Polymer_links, a_scan_offers_no_group_whose_bond_is_broken_already)
{
  const std::array<double3, 6> positions{double3(5.0, 5.0, 5.0),    double3(6.5, 5.0, 5.0),
                                         double3(15.0, 15.0, 15.0), double3(16.5, 15.0, 15.0),
                                         double3(25.0, 25.0, 25.0), double3(26.5, 25.0, 25.0)};
  const std::unique_ptr<Polymerization> driver = polymerizationOf(positions, R"(
          {"Name" : "scission",
           "Reactants" : [{"Label" : "D", "Type" : "vinyl", "State" : "monomer"}],
           "BreakBonds" : [["D.head", "D.tail"]],
           "Probability" : 1.0})");
  const PolymerLinkTable& table = driver->md.systems[0].polymerLinks;

  EXPECT_EQ(driver->scan(0).size(), 3uz);
  EXPECT_EQ(table.numberOfBrokenBonds(), 3uz);
  EXPECT_EQ(table.stateName(0), "monomer");

  std::vector<Polymerization::ReactionEvent> events{};
  EXPECT_NO_THROW(events = driver->scan(0));
  EXPECT_TRUE(events.empty());
  EXPECT_EQ(table.numberOfBrokenBonds(), 3uz);
}

// A group whose bond is broken keeps the other channels of its state, and is drawn with those alone: here the
// scission is certain and the ageing is not, so that every group is cut at the first scan and can only age after it.
// The certain channel was chosen again at the second scan, for a bond that was gone.
TEST(Polymer_links, a_group_whose_bond_is_broken_reacts_through_its_other_channels)
{
  std::array<double3, 16> positions{};
  for (std::size_t m = 0; m < 8; ++m)
  {
    positions[2 * m] = double3(2.0 + 3.0 * static_cast<double>(m), 5.0, 5.0);
    positions[2 * m + 1] = double3(3.5 + 3.0 * static_cast<double>(m), 5.0, 5.0);
  }
  const std::unique_ptr<Polymerization> driver = polymerizationOf(positions, R"(
          {"Name" : "scission",
           "Reactants" : [{"Label" : "D", "Type" : "vinyl", "State" : "monomer"}],
           "BreakBonds" : [["D.head", "D.tail"]],
           "Probability" : 1.0},
          {"Name" : "ageing",
           "Reactants" : [{"Label" : "D", "Type" : "vinyl", "State" : "monomer"}],
           "Products" : [{"Label" : "D", "State" : "aged"}],
           "Probability" : 0.5})");
  const PolymerLinkTable& table = driver->md.systems[0].polymerLinks;
  const std::uint8_t monomer = table.scheme.stateIndex(0, "monomer").value();
  const std::uint8_t aged = table.scheme.stateIndex(0, "aged").value();

  std::vector<Polymerization::ReactionEvent> events = driver->scan(0);
  ASSERT_EQ(events.size(), 8uz);
  for (const Polymerization::ReactionEvent& event : events) EXPECT_EQ(event.rule, 0u);
  EXPECT_EQ(table.numberOfBrokenBonds(), 8uz);
  EXPECT_EQ(table.countGroups(0, monomer), 8uz);

  // (one half of the groups that are left ages per scan)
  std::size_t numberAged = 0;
  for (std::size_t scan = 0; scan < 64 && table.countGroups(0, monomer) > 0; ++scan)
  {
    ASSERT_NO_THROW(events = driver->scan(0));
    for (const Polymerization::ReactionEvent& event : events) EXPECT_EQ(event.rule, 1u);
    numberAged += events.size();
    EXPECT_EQ(table.countGroups(0, aged), numberAged);
  }
  EXPECT_EQ(numberAged, 8uz);
  EXPECT_EQ(table.numberOfBrokenBonds(), 8uz);
}

// The same for a pair: a bimolecular rule that breaks a bond of a reactant and leaves it in its state. The head of
// dimer 1 lies between the tails of the radicals 0 and 2, within the capture radius of both. The nearer one adds and
// opens the dimer; the other one finds it in the reactant state at the next scan, with the bond gone.
TEST(Polymer_links, a_scan_offers_no_pair_whose_bond_is_broken_already)
{
  const std::array<double3, 6> positions{double3(12.0, 15.0, 15.0), double3(13.5, 15.0, 15.0),
                                         double3(15.0, 15.0, 15.0), double3(15.0, 16.54, 15.0),
                                         double3(18.5, 15.0, 15.0), double3(17.0, 15.0, 15.0)};
  const std::unique_ptr<Polymerization> driver = polymerizationOf(positions, R"(
          {"Name" : "activation",
           "Reactants" : [{"Label" : "M", "Type" : "vinyl", "State" : "monomer"}],
           "Products" : [{"Label" : "M", "State" : "radical"}],
           "Probability" : 0.0},
          {"Name" : "addition",
           "Reactants" : [{"Label" : "R", "Type" : "vinyl", "State" : "radical"},
                          {"Label" : "M", "Type" : "vinyl", "State" : "monomer"}],
           "Capture" : {"Atoms" : ["R.tail", "M.head"], "Radius" : 4.0},
           "FormBonds" : [["R.tail", "M.head"]],
           "BreakBonds" : [["M.head", "M.tail"]],
           "Probability" : 1.0})");
  System& system = driver->md.systems[0];
  PolymerLinkTable& table = system.polymerLinks;
  for (const std::size_t group : {0uz, 2uz})
  {
    table.apply(0, std::span<const std::size_t>(&group, 1), {}, {}, system.forceField, system.components,
                system.spanOfMoleculeAtoms(), std::span<Molecule>(system.moleculeData), system.simulationBox, 1000);
  }

  std::vector<Polymerization::ReactionEvent> events = driver->scan(0);
  ASSERT_EQ(events.size(), 1uz);
  EXPECT_EQ(events.front().rule, 1u);
  EXPECT_EQ(events.front().groups, (std::array<std::size_t, 2>{0uz, 1uz}));
  EXPECT_EQ(table.numberOfBonds(), 1uz);
  EXPECT_EQ(table.numberOfBrokenBonds(), 1uz);
  EXPECT_EQ(table.stateName(1), "monomer");

  EXPECT_NO_THROW(events = driver->scan(0));
  EXPECT_TRUE(events.empty());
  EXPECT_EQ(table.numberOfBonds(), 1uz);
  EXPECT_EQ(table.numberOfBrokenBonds(), 1uz);
}

// The groups of a piece of a molecule are those of which it holds an atom. A group whose own bond broke has an atom
// in each of two pieces, and its state is that of both: the chain with the second atom of the group was dead while
// the group was active, and did not see the later state changes of the group. (Which atom is the first one is the
// order of the roles in the molecule file.)
TEST(Polymer_links, both_pieces_of_a_split_group_carry_its_state_into_their_chains)
{
  const ForceField forceField = twoTypeForceField();
  System system = splitInitiatorSystem(forceField);
  PolymerLinkTable& table = system.polymerLinks;
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  const auto react = [&](std::size_t rule, std::vector<std::size_t> groups, std::uint64_t step)
  {
    table.currentStep = step;
    table.apply(rule, groups, {}, {}, forceField, system.components, atoms, std::span<Molecule>(system.moleculeData),
                system.simulationBox, step);
    table.rebuild(forceField, system.components, system.numberOfMoleculesPerComponent, atoms);
  };
  const auto chains = [&](std::vector<std::uint32_t> seeds = {})
  {
    return PropertyPolymerChains::findChains(table, system.components, system.simulationBox, atoms, seeds);
  };
  // the chain that holds 'atom' (atoms: molecule m has head 2m and tail 2m + 1)
  const auto chainWith = [&](std::uint32_t atom)
  {
    for (const PropertyPolymerChains::Chain& chain : chains())
    {
      if (std::ranges::contains(chain.atoms, atom)) return chain;
    }
    ADD_FAILURE() << "no chain holds atom " << atom;
    return PropertyPolymerChains::Chain{};
  };

  // dimer 0 splits at step 1000 and its tail adds dimer 1 at step 2000: the head, the first atom of the group, is
  // left alone with the remaining radical, and the one chain holds the tail
  react(0, {0}, 1000);
  react(1, {0, 1}, 2000);
  ASSERT_TRUE(table.active(0));
  ASSERT_FALSE(table.active(1));
  ASSERT_EQ(chains().size(), 1uz);
  {
    PropertyPolymerChains::Chain chain = chainWith(1);
    std::ranges::sort(chain.atoms);
    EXPECT_EQ(chain.atoms, (std::vector<std::uint32_t>{1u, 2u, 3u}));
    EXPECT_EQ(chain.length, 2uz);
    EXPECT_EQ(chain.polymerBonds, 1uz);
    EXPECT_EQ(chain.topology, PropertyPolymerChains::Topology::Linear);
    EXPECT_TRUE(chain.living);
    EXPECT_EQ(chain.lastChange, 2000u);
  }
  // (the lone head is no chain)
  EXPECT_TRUE(chains({0u}).empty());

  // the head adds dimer 2 at step 3000: the group is spent, a change of both its chains
  react(2, {0, 2}, 3000);
  ASSERT_FALSE(table.active(0));
  ASSERT_EQ(chains().size(), 2uz);
  EXPECT_FALSE(chainWith(1).living);
  EXPECT_FALSE(chainWith(0).living);
  EXPECT_EQ(chainWith(0).lastChange, 3000u);
  EXPECT_EQ(chainWith(1).lastChange, 3000u);

  // and both are measured once the ramp (100 steps) and the lag (50 steps) of that change have passed
  PropertyPolymerChains property(10, 1000, PropertyPolymerChains::Sampling::Periodic, 50, 10, 2, false);
  table.currentStep = 3149;
  property.sample(table, forceField, system.components, system.simulationBox, atoms);
  EXPECT_TRUE(property.accumulators.empty());
  EXPECT_EQ(property.skippedRamping, 2u);
  table.currentStep = 3150;
  property.sample(table, forceField, system.components, system.simulationBox, atoms);
  ASSERT_EQ(property.accumulators.size(), 1uz);
  EXPECT_EQ(property.accumulators.begin()->first.length, 2uz);
  EXPECT_EQ(property.accumulators.begin()->second.count, 2u);
}

// With 'BeforeReaction' the chains of a reaction are measured in their last configuration before it changes them. A
// group that an earlier reaction split has its atoms in two chains; the walks started at the capture atom, or at
// the first atom of the group of a unimolecular reaction, and the chain of the other piece was not measured.
TEST(Polymer_links, the_chains_of_both_pieces_of_a_split_group_are_measured_before_it_reacts)
{
  // dimer 0 between the heads of dimer 1 (at its tail) and of dimer 2 (at its head)
  const std::array<double3, 6> positions{double3(10.0, 10.0, 10.0), double3(11.5, 10.0, 10.0),
                                         double3(13.0, 10.0, 10.0), double3(14.5, 10.0, 10.0),
                                         double3(8.5, 10.0, 10.0),  double3(7.0, 10.0, 10.0)};
  const std::unique_ptr<Polymerization> driver = polymerizationOf(
      positions, R"(
          {"Name" : "homolysis",
           "Reactants" : [{"Label" : "I", "Type" : "vinyl", "State" : "monomer"}],
           "BreakBonds" : [["I.head", "I.tail"]],
           "Products" : [{"Label" : "I", "State" : "two_radicals"}],
           "Probability" : 0.0},
          {"Name" : "first_addition",
           "Reactants" : [{"Label" : "I", "Type" : "vinyl", "State" : "two_radicals"},
                          {"Label" : "M", "Type" : "vinyl", "State" : "monomer"}],
           "Capture" : {"Atoms" : ["I.tail", "M.head"], "Radius" : 2.0},
           "FormBonds" : [["I.tail", "M.head"]],
           "Products" : [{"Label" : "I", "State" : "one_radical"}, {"Label" : "M", "State" : "end"}],
           "Probability" : 0.0},
          {"Name" : "second_addition",
           "Reactants" : [{"Label" : "I", "Type" : "vinyl", "State" : "one_radical"},
                          {"Label" : "M", "Type" : "vinyl", "State" : "monomer"}],
           "Capture" : {"Atoms" : ["I.head", "M.head"], "Radius" : 2.0},
           "FormBonds" : [["I.head", "M.head"]],
           "Products" : [{"Label" : "I", "State" : "spent"}, {"Label" : "M", "State" : "end"}],
           "Probability" : 1.0},
          {"Name" : "ageing",
           "Reactants" : [{"Label" : "I", "Type" : "vinyl", "State" : "spent"}],
           "Products" : [{"Label" : "I", "State" : "aged"}],
           "Probability" : 1.0})",
      R"(      "ComputePolymerChains" : true,
      "SamplingPolymerChains" : "BeforeReaction",
)");
  System& system = driver->md.systems[0];
  PolymerLinkTable& table = system.polymerLinks;
  ASSERT_TRUE(system.propertyPolymerChains.has_value());
  const PropertyPolymerChains& property = system.propertyPolymerChains.value();
  ASSERT_EQ(property.sampling, PropertyPolymerChains::Sampling::BeforeReaction);
  const auto measured = [&]
  {
    std::uint64_t count = 0;
    for (const auto& [key, accumulator] : property.accumulators) count += accumulator.count;
    return count;
  };

  // at step 1000 dimer 0 splits and its tail adds dimer 1: one chain, with the second atom of the split group
  const std::array<std::size_t, 2> pair{0, 1};
  table.apply(0, std::span<const std::size_t>(pair.data(), 1), {}, {}, system.forceField, system.components,
              system.spanOfMoleculeAtoms(), std::span<Molecule>(system.moleculeData), system.simulationBox, 1000);
  table.apply(1, pair, {}, {}, system.forceField, system.components, system.spanOfMoleculeAtoms(),
              std::span<Molecule>(system.moleculeData), system.simulationBox, 1000);

  // the head adds dimer 2 (captured at the head): the chain of the tail is measured before the group changes
  table.currentStep = 5000;
  std::vector<Polymerization::ReactionEvent> events = driver->scan(0);
  ASSERT_EQ(events.size(), 1uz);
  EXPECT_EQ(events.front().rule, 2u);
  EXPECT_EQ(events.front().atoms, (std::array<std::uint32_t, 2>{0u, 4u}));
  EXPECT_EQ(measured(), 1u);

  // the spent group ages, a reaction of the one group: both its chains are measured before it
  table.currentStep = 9000;
  events = driver->scan(0);
  ASSERT_EQ(events.size(), 1uz);
  EXPECT_EQ(events.front().rule, 3u);
  EXPECT_EQ(measured(), 3u);
  EXPECT_EQ(property.numberOfSamplingEvents, 2u);
  for (const auto& [key, accumulator] : property.accumulators) EXPECT_EQ(key.length, 2uz);
}

// A group in one piece has its atoms in one chain, the one the walks reached from the atoms of the event before the
// other atoms of the reacting groups were added to the seeds: what is measured before a reaction is, to the last
// bit, what the walks from the capture atoms alone give.
TEST(Polymer_links, the_chains_of_whole_groups_are_measured_as_from_the_capture_atoms)
{
  // four dimers in a row, the tail of each 1.5 A from the head of the next
  std::array<double3, 8> positions{};
  for (std::size_t i = 0; i < positions.size(); ++i)
  {
    positions[i] = double3(5.0 + 1.5 * static_cast<double>(i), 10.0 + 0.3 * static_cast<double>(i % 3), 10.0);
  }
  const std::unique_ptr<Polymerization> driver = polymerizationOf(
      positions, R"(
          {"Name" : "initiation",
           "Reactants" : [{"Label" : "M", "Type" : "vinyl", "State" : "monomer"}],
           "Products" : [{"Label" : "M", "State" : "radical"}],
           "Probability" : 0.0},
          {"Name" : "propagation",
           "Reactants" : [{"Label" : "R", "Type" : "vinyl", "State" : "radical"},
                          {"Label" : "M", "Type" : "vinyl", "State" : "monomer"}],
           "Capture" : {"Atoms" : ["R.tail", "M.head"], "Radius" : 2.0},
           "FormBonds" : [["R.tail", "M.head"]],
           "Products" : [{"Label" : "R", "State" : "dead"}, {"Label" : "M", "State" : "radical"}],
           "Probability" : 1.0})",
      R"(      "ComputePolymerChains" : true,
      "SamplingPolymerChains" : "BeforeReaction",
)");
  System& system = driver->md.systems[0];
  PolymerLinkTable& table = system.polymerLinks;
  const std::size_t first = 0;
  table.apply(0, std::span<const std::size_t>(&first, 1), {}, {}, system.forceField, system.components,
              system.spanOfMoleculeAtoms(), std::span<Molecule>(system.moleculeData), system.simulationBox, 1000);

  const PropertyPolymerChains& property = system.propertyPolymerChains.value();
  PropertyPolymerChains reference = property;
  for (std::uint32_t m = 0; m < 3; ++m)
  {
    table.currentStep += 1000;
    // (the radical is group m: its tail captures the head of dimer m + 1)
    const std::array<std::uint32_t, 2> captureAtoms{2 * m + 1, 2 * m + 2};
    reference.sample(table, system.forceField, system.components, system.simulationBox, system.spanOfMoleculeAtoms(),
                     captureAtoms);
    const std::vector<Polymerization::ReactionEvent> events = driver->scan(0);
    ASSERT_EQ(events.size(), 1uz);
    EXPECT_EQ(events.front().atoms, captureAtoms);
    EXPECT_EQ(property.accumulators, reference.accumulators);
    EXPECT_EQ(property.numberOfSamplingEvents, reference.numberOfSamplingEvents);
  }
  // (the chains of two and of three dimers were measured, the first reaction had none to measure)
  EXPECT_EQ(property.accumulators.size(), 2uz);
}

namespace
{
/// The table written to a restart archive and read back into a new one (a file in the current directory).
PolymerLinkTable readBack(const PolymerLinkTable& table)
{
  const std::filesystem::path path = "polymer_links_round_trip.bin";
  {
    std::ofstream stream(path, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << table;
  }
  PolymerLinkTable restored{};
  {
    std::ifstream stream(path, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> restored;
  }
  std::filesystem::remove(path);
  return restored;
}
}  // namespace

// A bond of a molecule is broken once: the reaction refuses a second time, and the table says beforehand whether the
// bonds that a rule breaks in its groups are still there, as it does for the bonds that a rule forms.
TEST(Polymer_links, a_broken_bond_is_not_there_to_break_again)
{
  const ForceField forceField = twoTypeForceField();
  System system = reactiveSystem(forceField);
  PolymerLinkTable& table = system.polymerLinks;
  const std::vector<Component>& components = system.components;
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  const ReactionRule& propagation = table.scheme.rules[1];
  const ReactionRule& scission = table.scheme.rules[2];
  const auto canBreak = [&](const PolymerLinkTable& t, const ReactionRule& rule, std::vector<std::size_t> groups)
  { return t.canBreakBonds(rule, groups, components); };
  const auto cut = [&](std::size_t group)
  {
    table.apply(2, std::span<const std::size_t>(&group, 1), {}, {}, forceField, components, atoms,
                std::span<Molecule>(system.moleculeData), system.simulationBox, 1000);
  };

  // group 0 adds group 1 and is dead, the state the scission starts from
  const std::array<std::size_t, 2> pair{0, 1};
  table.apply(1, pair, {}, {}, forceField, components, atoms, std::span<Molecule>(system.moleculeData),
              system.simulationBox, 1000);
  const std::uint8_t dead = table.state(0);
  EXPECT_TRUE(canBreak(table, scission, {0}));
  // (a rule that breaks no bond can always break them)
  EXPECT_TRUE(canBreak(table, propagation, {1, 2}));

  cut(0);
  EXPECT_FALSE(canBreak(table, scission, {0}));
  EXPECT_TRUE(canBreak(table, scission, {1}));
  // with the group back in the state of the reactant, the broken bond is all there is against the reaction
  table.groupState[0] = dead;
  EXPECT_THROW(cut(0), std::runtime_error);
  EXPECT_EQ(table.numberOfBrokenBonds(), 1uz);
  EXPECT_FALSE(canBreak(table, scission, {0}));

  // after a rebuild as well
  table.rebuild(forceField, components, system.numberOfMoleculesPerComponent, atoms);
  EXPECT_FALSE(canBreak(table, scission, {0}));
  EXPECT_TRUE(canBreak(table, scission, {1}));

  // and in a table that was read from a restart file and laid out, but whose derived lists are not rebuilt yet
  PolymerLinkTable restored = readBack(table);
  restored.activate(components, system.numberOfMoleculesPerComponent);
  ASSERT_TRUE(restored.brokenPairs.empty());
  EXPECT_FALSE(canBreak(restored, scission, {0}));
  EXPECT_TRUE(canBreak(restored, scission, {1}));
}

// Two tables are equal when all that is archived is equal: what a restart continues from. The comparison had the
// bonds, the retypings, the centres, the states, the required configurations and the radicals of the groups only, so
// that two tables at different steps of their ramps, or with other predecessors along the chains, were equal.
TEST(Polymer_links, tables_are_equal_when_all_that_is_archived_is_equal)
{
  const ForceField forceField = twoTypeForceField();
  System system = reactiveSystem(forceField);
  PolymerLinkTable& table = system.polymerLinks;
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  // a bond, a broken bond and a radical that was handed on: group 0 adds group 1, and is cut
  const std::array<std::size_t, 2> pair{0, 1};
  table.apply(1, pair, {}, {}, forceField, system.components, atoms, std::span<Molecule>(system.moleculeData),
              system.simulationBox, 1000);
  table.apply(2, std::span<const std::size_t>(pair.data(), 1), {}, {}, forceField, system.components, atoms,
              std::span<Molecule>(system.moleculeData), system.simulationBox, 1000);
  table.relaxationSteps = 100;
  table.chiralForceConstant = 2.5;
  ASSERT_FALSE(table.bonds.empty() || table.brokenBonds.empty() || table.radicals.empty());

  // written to a restart file and read back, before and after the derived lists are made again
  PolymerLinkTable restored = readBack(table);
  EXPECT_TRUE(restored == table);
  restored.activate(system.components, system.numberOfMoleculesPerComponent);
  restored.rebuild(forceField, system.components, system.numberOfMoleculesPerComponent, atoms);
  EXPECT_TRUE(restored == table);

  // a difference in any one of the archived members is a difference of the tables
  const std::vector<std::pair<std::string, std::function<void(PolymerLinkTable&)>>> changes{
      {"templates", [](PolymerLinkTable& t) { t.templates.bonds.pop_back(); }},
      {"scheme", [](PolymerLinkTable& t) { t.scheme.rules.pop_back(); }},
      {"bonds", [](PolymerLinkTable& t) { t.bonds.front().formedAtStep += 1; }},
      {"brokenBonds", [](PolymerLinkTable& t) { t.brokenBonds.front().brokenAtStep += 1; }},
      {"retypings", [](PolymerLinkTable& t) { t.retypings.push_back(Retyping{}); }},
      {"centres", [](PolymerLinkTable& t) { t.centres.push_back(StereoCentre{}); }},
      {"activated", [](PolymerLinkTable& t) { t.activated = !t.activated; }},
      {"groupsPerMolecule", [](PolymerLinkTable& t) { t.groupsPerMolecule.front() += 1; }},
      {"groupOffset", [](PolymerLinkTable& t) { t.groupOffset.front() += 1; }},
      {"moleculesPerComponent", [](PolymerLinkTable& t) { t.moleculesPerComponent.front() += 1; }},
      {"groupState", [](PolymerLinkTable& t) { t.groupState.front() ^= 1; }},
      {"groupStep", [](PolymerLinkTable& t) { t.groupStep.front() += 1; }},
      {"groupChirality", [](PolymerLinkTable& t) { t.groupChirality.front() ^= 1; }},
      {"previousGroup", [](PolymerLinkTable& t) { t.previousGroup.front() ^= 1; }},
      {"reactionCounts", [](PolymerLinkTable& t) { t.reactionCounts.front() += 1; }},
      {"groupRadical", [](PolymerLinkTable& t) { t.groupRadical.front() ^= 1; }},
      {"groupLastRadical", [](PolymerLinkTable& t) { t.groupLastRadical.front() ^= 1; }},
      {"radicals", [](PolymerLinkTable& t) { t.radicals.front().events += 1; }},
      {"relaxationSteps", [](PolymerLinkTable& t) { t.relaxationSteps += 1; }},
      {"currentStep", [](PolymerLinkTable& t) { t.currentStep += 1; }},
      {"chiralForceConstant", [](PolymerLinkTable& t) { t.chiralForceConstant += 1.0; }},
      {"chiralReferenceVolume", [](PolymerLinkTable& t) { t.chiralReferenceVolume = 0.5; }}};
  for (const auto& [member, change] : changes)
  {
    PolymerLinkTable other = table;
    ASSERT_TRUE(other == table) << member;
    change(other);
    EXPECT_FALSE(other == table) << member;
  }
}
