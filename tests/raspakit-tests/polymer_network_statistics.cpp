#include <gtest/gtest.h>

import std;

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

// The polymer link table between reactions and in its network statistics: the adjacency a reaction changes is seen
// by the angular strain of the next candidate of the same scan (before the derived term lists are rebuilt), the
// order of two retypings of one atom at the same step is the order of the reactions, and the nodes of the network
// statistics are the fragments of the molecules (a molecule a reaction split is two nodes).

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
