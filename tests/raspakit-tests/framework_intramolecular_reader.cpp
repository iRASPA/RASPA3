#include <gtest/gtest.h>

#include "../test_support.hpp"
#include "irmof_fixtures.hpp"

import std;

import archive;
import atom;
import atom_dynamics;
import cif_reader;
import double3;
import double3x3;
import forcefield;
import framework;
import framework_neighbors;
import framework_pairs;
import generalized_hessian;
import int3;
import interactions_hessian_intramolecular;
import interactions_internal;
import minimization_dof_layout;
import pseudo_atom;
import running_energy;
import simulationbox;
import units;
import van_der_waals_potential;
import vdwparameters;

namespace
{

ForceField makeFlexibleIrmofForceField()
{
  TemporaryDirectory dir;
  dir.write("force_field.json", irmof_fixtures::kFlexibleIrmofForceFieldJson);
  return ForceField::readForceField(dir.path().string(), "force_field.json").value();
}

ForceField makeTestForceField(double cutoff = 12.0)
{
  return ForceField({{"C1", true, 12.0, 0.0, 0.0, 6, true},
                     {"C2", true, 12.0, 0.0, 0.0, 6, true},
                     {"C3", true, 12.0, 0.0, 0.0, 6, true},
                     {"H1", true, 1.0, 0.0, 0.0, 1, true}},
                    {{1.0, 1.0}, {1.0, 1.0}, {1.0, 1.0}, {1.0, 1.0}}, ForceField::MixingRule::Lorentz_Berthelot, cutoff,
                    cutoff, cutoff, false, false, false);
}

Atom fractionalAtom(double3 position, std::size_t type)
{
  return Atom(position, 0.0, 1.0, 0, static_cast<std::uint16_t>(type), 0, 0, true);
}

Framework makePeriodicPairFramework(const ForceField& forceField)
{
  std::vector<Atom> atoms{fractionalAtom({0.01, 0.5, 0.5}, *forceField.findPseudoAtom("C1")),
                          fractionalAtom({0.99, 0.5, 0.5}, *forceField.findPseudoAtom("C2"))};
  return Framework(forceField, "periodic-pair", SimulationBox(10.0, 10.0, 10.0), 1, atoms, atoms, {1, 1, 1});
}

template <std::size_t N>
std::array<std::string, N> canonicalTypes(const std::array<std::size_t, N>& indices, const Framework& framework,
                                          const ForceField& forceField)
{
  std::array<std::string, N> forward;
  std::array<std::string, N> reverse;
  for (std::size_t i = 0; i < N; ++i)
  {
    forward[i] = forceField.pseudoAtoms[framework.atoms[indices[i]].type].name;
    reverse[N - i - 1] = forward[i];
  }
  return std::min(forward, reverse);
}
}  // namespace

TEST(framework_intramolecular_reader, periodic_connectivity_and_reversed_type_matching)
{
  ForceField forceField = makeTestForceField();
  Framework framework = makePeriodicPairFramework(forceField);
  TemporaryFile definition("raspa3-framework-periodic-definition.json",
                           R"({"Type": "Flexible",
                               "Bonds": [[["C2", "C1"], "HARMONIC", [100.0, 1.0]]]})");

  framework.readFrameworkDefinition(forceField, definition.path().string());

  ASSERT_EQ(framework.connectivityTable.findAllBonds().size(), 1);
  ASSERT_EQ(framework.intraMolecularPotentials.bonds.size(), 1);
  EXPECT_FALSE(framework.rigid);
  EXPECT_EQ(framework.intraMolecularPotentials.bonds[0].identifiers, (std::array<std::size_t, 2>{0, 1}));
  ASSERT_EQ(framework.intraMolecularImageShifts.bonds.size(), 1);
  EXPECT_EQ(framework.intraMolecularImageShifts.bonds[0][0], int3(0, 0, 0));
  EXPECT_EQ(framework.intraMolecularImageShifts.bonds[0][1], int3(-1, 0, 0));

  const std::string status = framework.printStatus(forceField);
  EXPECT_NE(status.find("framework type: Flexible\n    number of bonds: 1"), std::string::npos);
  EXPECT_NE(status.find("C1 - C2 : HARMONIC p_0/k_B=100 [K/Å^2], p_1=1 [Å] (1 found)"), std::string::npos);
  EXPECT_NE(status.find("number of bend potentials"), std::string::npos);
  EXPECT_NE(status.find("number of torsion potentials"), std::string::npos);
  EXPECT_NE(status.find("number of intra-framework Van der Waals potentials"), std::string::npos);
  EXPECT_NE(status.find("number of intra-framework Coulomb potentials"), std::string::npos);
}

TEST(framework_intramolecular_reader, rigid_framework_skips_internal_derivatives_and_dofs)
{
  ForceField forceField = makeTestForceField();
  Framework framework = makePeriodicPairFramework(forceField);
  TemporaryFile definition("raspa3-framework-rigid-definition.json",
                           R"({"Type": "Rigid",
                               "Bonds": [[["C1", "C2"], "HARMONIC", [100.0, 1.0]]]})");
  framework.readFrameworkDefinition(forceField, definition.path().string());
  ASSERT_TRUE(framework.rigid);
  ASSERT_FALSE(framework.intraMolecularPotentials.bonds.empty());
  EXPECT_NE(framework.printStatus(forceField).find("framework type: Rigid\n    number of bonds: 1"), std::string::npos);

  const std::size_t numberOfFlexibleFrameworkAtoms = framework.rigid ? 0 : framework.atoms.size();
  const MinimizationDofLayout layout = buildMinimizationDofLayout({}, {}, numberOfFlexibleFrameworkAtoms);
  EXPECT_EQ(layout.numDofs(), 0);
  EXPECT_FALSE(layout.frameworkAtomDof(0, MinimizationDofAxis::X).has_value());

  GeneralizedHessian hessian(layout.numDofs(), 0);
  std::vector<AtomDynamics> dynamics(framework.atoms.size());
  const RunningEnergy energy = Interactions::computeFrameworkIntraMolecularHessian(
      forceField, framework, SimulationBox(10.0, 10.0, 10.0), framework.atoms, layout, hessian, dynamics);
  EXPECT_DOUBLE_EQ(energy.potentialEnergy(), 0.0);
  EXPECT_TRUE(std::ranges::all_of(dynamics,
                                  [](const AtomDynamics& value) { return value.gradient == double3(0.0, 0.0, 0.0); }));
}

TEST(framework_intramolecular_reader, periodic_bond_gradient_and_hessian_match_finite_difference)
{
  ForceField forceField = makeTestForceField();
  Framework framework = makePeriodicPairFramework(forceField);
  TemporaryFile definition("raspa3-framework-periodic-derivatives.json",
                           R"({"Type": "Flexible",
                               "Bonds": [[["C1", "C2"], "HARMONIC", [100.0, 1.0]]]})");
  framework.readFrameworkDefinition(forceField, definition.path().string());

  const SimulationBox box(10.0, 10.0, 10.0);
  std::vector<Atom> atoms = framework.atoms;
  std::vector<AtomDynamics> dynamics(atoms.size());
  const MinimizationDofLayout layout = buildMinimizationDofLayout({}, {}, atoms.size());
  GeneralizedHessian hessian(layout.numDofs(), 0);
  const RunningEnergy analytic =
      Interactions::computeFrameworkIntraMolecularHessian(forceField, framework, box, atoms, layout, hessian, dynamics);
  EXPECT_DOUBLE_EQ(analytic.bond,
                   Interactions::computeFrameworkIntraMolecularEnergy(forceField, framework, box, atoms).bond);

  const auto energy = [&]()
  { return Interactions::computeFrameworkIntraMolecularEnergy(forceField, framework, box, atoms).bond; };
  constexpr double delta = 1.0e-5;
  constexpr double gradientTolerance = 1.0e-5;
  constexpr double hessianTolerance = 2.0e-2;
  const double referenceEnergy = energy();

  for (std::size_t row = 0; row < layout.numDofs(); ++row)
  {
    const std::size_t atomA = row / 3;
    const std::size_t axisA = row % 3;
    (&atoms[atomA].position.x)[axisA] += delta;
    const double energyPlus = energy();
    (&atoms[atomA].position.x)[axisA] -= 2.0 * delta;
    const double energyMinus = energy();
    (&atoms[atomA].position.x)[axisA] += delta;
    EXPECT_NEAR((&dynamics[atomA].gradient.x)[axisA], (energyPlus - energyMinus) / (2.0 * delta), gradientTolerance);

    for (std::size_t column = 0; column < layout.numDofs(); ++column)
    {
      const std::size_t atomB = column / 3;
      const std::size_t axisB = column % 3;
      double numerical{};
      if (row == column)
      {
        numerical = (energyPlus - 2.0 * referenceEnergy + energyMinus) / (delta * delta);
      }
      else
      {
        (&atoms[atomA].position.x)[axisA] += delta;
        (&atoms[atomB].position.x)[axisB] += delta;
        const double ePP = energy();
        (&atoms[atomB].position.x)[axisB] -= 2.0 * delta;
        const double ePM = energy();
        (&atoms[atomA].position.x)[axisA] -= 2.0 * delta;
        const double eMM = energy();
        (&atoms[atomB].position.x)[axisB] += 2.0 * delta;
        const double eMP = energy();
        (&atoms[atomA].position.x)[axisA] += delta;
        (&atoms[atomB].position.x)[axisB] -= delta;
        numerical = (ePP - ePM - eMP + eMM) / (4.0 * delta * delta);
      }
      EXPECT_NEAR(hessian(row, column), numerical, hessianTolerance);
    }
  }
}

TEST(framework_intramolecular_reader, framework_vdw_respects_framework_cutoff)
{
  ForceField forceField = makeTestForceField(0.5);
  Framework framework = makePeriodicPairFramework(forceField);
  framework.rigid = false;
  framework.intraMolecularPotentials.vanDerWaals = {
      VanDerWaalsPotential({0, 1}, VDWParameters::Type::LennardJones, {1.0, 1.0}, 1.0)};
  framework.intraMolecularImageShifts.vanDerWaals = {{{int3{}, int3{}}}};

  const SimulationBox box(10.0, 10.0, 10.0);
  std::vector<Atom> atoms = framework.atoms;
  atoms[0].position = double3(1.0, 1.0, 1.0);
  atoms[1].position = double3(1.6, 1.0, 1.0);
  EXPECT_DOUBLE_EQ(Interactions::computeFrameworkIntraMolecularEnergy(forceField, framework, box, atoms).intraVDW, 0.0);

  const MinimizationDofLayout layout = buildMinimizationDofLayout({}, {}, atoms.size());
  GeneralizedHessian hessian(layout.numDofs(), 0);
  std::vector<AtomDynamics> dynamics(atoms.size());
  const RunningEnergy outside =
      Interactions::computeFrameworkIntraMolecularHessian(forceField, framework, box, atoms, layout, hessian, dynamics);
  EXPECT_DOUBLE_EQ(outside.intraVDW, 0.0);
  EXPECT_TRUE(std::ranges::all_of(hessian.positionPosition(), [](double value) { return value == 0.0; }));
  EXPECT_TRUE(std::ranges::all_of(dynamics,
                                  [](const AtomDynamics& value) { return value.gradient == double3(0.0, 0.0, 0.0); }));

  atoms[1].position.x = 1.4;
  EXPECT_NE(Interactions::computeFrameworkIntraMolecularEnergy(forceField, framework, box, atoms).intraVDW, 0.0);
  GeneralizedHessian insideHessian(layout.numDofs(), 0);
  std::vector<AtomDynamics> insideDynamics(atoms.size());
  Interactions::computeFrameworkIntraMolecularHessian(forceField, framework, box, atoms, layout, insideHessian,
                                                      insideDynamics);
  EXPECT_NEAR(insideHessian.strainGradient().m11,
              (atoms[0].position.x - atoms[1].position.x) * insideDynamics[0].gradient.x, 1.0e-12);
}

TEST(framework_intramolecular_reader, periodic_bend_and_torsion_hessian_match_finite_difference)
{
  ForceField forceField = makeTestForceField();
  const SimulationBox box(12.0, 12.0, 12.0);
  std::vector<Atom> fractionalAtoms{
      fractionalAtom({9.5 / 12.0, 4.8 / 12.0, 5.0 / 12.0}, *forceField.findPseudoAtom("C1")),
      fractionalAtom({10.8 / 12.0, 5.1 / 12.0, 5.0 / 12.0}, *forceField.findPseudoAtom("C2")),
      fractionalAtom({0.1 / 12.0, 4.9 / 12.0, 5.2 / 12.0}, *forceField.findPseudoAtom("C3")),
      fractionalAtom({1.4 / 12.0, 5.2 / 12.0, 5.1 / 12.0}, *forceField.findPseudoAtom("H1"))};
  Framework framework(forceField, "periodic-chain", box, 1, fractionalAtoms, fractionalAtoms, {1, 1, 1});
  TemporaryFile definition("raspa3-framework-periodic-chain.json",
                           R"({"Type": "Flexible",
          "Intra14VanDerWaalsScalingValue": 0.0,
          "Intra14ChargeChargeScalingValue": 0.0,
          "Bonds": [
            [["C1", "C2"], "HARMONIC", [200.0, 1.3]],
            [["C2", "C3"], "HARMONIC", [200.0, 1.3]],
            [["C3", "H1"], "HARMONIC", [200.0, 1.3]]
          ],
          "Bends": [
            [["C1", "C2", "C3"], "HARMONIC", [100.0, 150.0]],
            [["C2", "C3", "H1"], "HARMONIC", [100.0, 150.0]]
          ],
          "Torsions": [
            [["C1", "C2", "C3", "H1"], "TRAPPE", [10.0, 20.0, 30.0, 40.0]]
          ]})");
  framework.readFrameworkDefinition(forceField, definition.path().string());
  ASSERT_EQ(framework.intraMolecularImageShifts.bends.size(), 2);
  ASSERT_EQ(framework.intraMolecularImageShifts.torsions.size(), 1);
  EXPECT_EQ(framework.intraMolecularImageShifts.torsions[0][2], int3(1, 0, 0));
  EXPECT_EQ(framework.intraMolecularImageShifts.torsions[0][3], int3(1, 0, 0));

  std::vector<Atom> atoms = framework.atoms;
  const MinimizationDofLayout layout = buildMinimizationDofLayout({}, {}, atoms.size());
  GeneralizedHessian hessian(layout.numDofs(), 0);
  std::vector<AtomDynamics> referenceDynamics(atoms.size());
  Interactions::computeFrameworkIntraMolecularHessian(forceField, framework, box, atoms, layout, hessian,
                                                      referenceDynamics);

  constexpr double delta = 2.0e-5;
  constexpr double tolerance = 5.0e-2;
  for (std::size_t column = 0; column < layout.numDofs(); ++column)
  {
    const std::size_t atom = column / 3;
    const std::size_t axis = column % 3;
    (&atoms[atom].position.x)[axis] += delta;
    GeneralizedHessian plusHessian(layout.numDofs(), 0);
    std::vector<AtomDynamics> plusDynamics(atoms.size());
    Interactions::computeFrameworkIntraMolecularHessian(forceField, framework, box, atoms, layout, plusHessian,
                                                        plusDynamics);

    (&atoms[atom].position.x)[axis] -= 2.0 * delta;
    GeneralizedHessian minusHessian(layout.numDofs(), 0);
    std::vector<AtomDynamics> minusDynamics(atoms.size());
    Interactions::computeFrameworkIntraMolecularHessian(forceField, framework, box, atoms, layout, minusHessian,
                                                        minusDynamics);
    (&atoms[atom].position.x)[axis] += delta;

    for (std::size_t row = 0; row < layout.numDofs(); ++row)
    {
      const double numerical =
          ((&plusDynamics[row / 3].gradient.x)[row % 3] - (&minusDynamics[row / 3].gradient.x)[row % 3]) /
          (2.0 * delta);
      EXPECT_NEAR(hessian(row, column), numerical, tolerance) << "row=" << row << " column=" << column;
    }
  }
}

TEST(framework_intramolecular_reader, converted_irmof_definition_expands_all_templates)
{
  TemporaryDirectory fixtureDir;
  fixtureDir.write("force_field.json", irmof_fixtures::kFlexibleIrmofForceFieldJson);
  fixtureDir.write("framework.json", irmof_fixtures::kFlexibleIrmofFrameworkJson);

  ForceField forceField = ForceField::readForceField(fixtureDir.path().string(), "force_field.json").value();

  const auto cif = CIFReader::readCIFString(std::string(irmof_fixtures::kIrmof1Cif), forceField,
                                            CIFReader::UseChargesFrom::PseudoAtoms);
  ASSERT_TRUE(cif.has_value());
  auto [box, hallNumber, definedAtoms, fractionalAtoms] = *cif;
  Framework framework(forceField, "IRMOF-1", box, hallNumber, definedAtoms, fractionalAtoms, {1, 1, 1});

  framework.readFrameworkDefinition(forceField, (fixtureDir.path() / "framework.json").string());
  forceField.initializeEwaldParameters(framework.simulationBox.scaled(framework.numberOfUnitCells));

  const MinimizationDofLayout diagnosticLayout = buildMinimizationDofLayout({}, {}, framework.atoms.size());
  GeneralizedHessian diagnosticHessian(diagnosticLayout.numDofs(), 0);
  std::vector<AtomDynamics> diagnosticDynamics(framework.atoms.size());
  const RunningEnergy diagnosticEnergy = Interactions::computeFrameworkIntraMolecularHessian(
      forceField, framework, framework.simulationBox.scaled(framework.numberOfUnitCells), framework.atoms,
      diagnosticLayout, diagnosticHessian, diagnosticDynamics);
  EXPECT_NEAR(diagnosticEnergy.bond, 126391.76547486844, 1.0e-6);
  EXPECT_NEAR(diagnosticEnergy.bend, 11632.676845790833, 1.0e-6);
  EXPECT_NEAR(diagnosticEnergy.torsion, 0.0, 1.0e-6);
  EXPECT_NEAR(diagnosticEnergy.improperTorsion, 0.0, 1.0e-6);
  EXPECT_NEAR(diagnosticEnergy.intraVDW, 651417.2173727077, 1.0e-6);
  EXPECT_NEAR(diagnosticEnergy.intraCoul, -2218955.250157769, 1.0e-6);

  const auto& potentials = framework.intraMolecularPotentials;
  EXPECT_FALSE(potentials.bonds.empty());
  EXPECT_FALSE(potentials.bends.empty());
  EXPECT_FALSE(potentials.torsions.empty());
  EXPECT_FALSE(potentials.improperTorsions.empty());
  EXPECT_EQ(potentials.bonds.size(), 384);
  EXPECT_EQ(potentials.bends.size(), 576);
  EXPECT_EQ(potentials.torsions.size(), 768);
  EXPECT_EQ(potentials.improperTorsions.size(), 192);
  EXPECT_TRUE(framework.usesImplicitPairs());
  EXPECT_TRUE(framework.connectivityTable.table.empty());
  EXPECT_TRUE(potentials.vanDerWaals.empty());
  EXPECT_TRUE(potentials.coulombs.empty());
  EXPECT_TRUE(framework.intraMolecularImageShifts.vanDerWaals.empty());
  EXPECT_TRUE(framework.intraMolecularImageShifts.coulombs.empty());
  EXPECT_EQ(potentials.exclusions.numberOfNonExcludedPairs(), 88716);
  EXPECT_TRUE(
      std::ranges::all_of(potentials.bonds, [](const auto& potential) { return potential.parameters[0] > 0.0; }));
  EXPECT_TRUE(
      std::ranges::all_of(potentials.bends, [](const auto& potential) { return potential.parameters[0] > 0.0; }));
  EXPECT_TRUE(
      std::ranges::all_of(potentials.torsions, [](const auto& potential) { return potential.parameters[2] > 0.0; }));
  EXPECT_TRUE(std::ranges::all_of(potentials.improperTorsions,
                                  [](const auto& potential) { return potential.parameters[2] > 0.0; }));

  std::set<std::array<std::string, 2>> bondTemplates;
  std::set<std::array<std::string, 3>> bendTemplates;
  std::set<std::array<std::string, 4>> torsionTemplates;
  std::set<std::array<std::string, 4>> improperTemplates;
  for (const auto& potential : potentials.bonds)
    bondTemplates.insert(canonicalTypes(potential.identifiers, framework, forceField));
  for (const auto& potential : potentials.bends)
    bendTemplates.insert(canonicalTypes(potential.identifiers, framework, forceField));
  for (const auto& potential : potentials.torsions)
    torsionTemplates.insert(canonicalTypes(potential.identifiers, framework, forceField));
  for (const auto& potential : potentials.improperTorsions)
  {
    std::array<std::string, 3> outer{forceField.pseudoAtoms[framework.atoms[potential.identifiers[0]].type].name,
                                     forceField.pseudoAtoms[framework.atoms[potential.identifiers[2]].type].name,
                                     forceField.pseudoAtoms[framework.atoms[potential.identifiers[3]].type].name};
    std::ranges::sort(outer);
    improperTemplates.insert(
        {outer[0], forceField.pseudoAtoms[framework.atoms[potential.identifiers[1]].type].name, outer[1], outer[2]});
  }

  EXPECT_EQ(bondTemplates.size(), 5);
  EXPECT_EQ(bendTemplates.size(), 7);
  EXPECT_EQ(torsionTemplates.size(), 8);
  EXPECT_EQ(improperTemplates.size(), 3);
}

TEST(framework_intramolecular_reader, verlet_skin_reuses_candidates_and_invalidates_on_geometry_changes)
{
  const SimulationBox box(20.0, 20.0, 20.0);
  FrameworkVerletList list;
  std::vector<Atom> atoms{fractionalAtom({0.0, 0.0, 0.0}, 0), fractionalAtom({14.4, 0.0, 0.0}, 0)};
  const auto count = [&](const SimulationBox& cell, double cutoff)
  {
    std::size_t active = 0;
    list.visitPairs(atoms, cell, cutoff, [&](std::size_t a, std::size_t b)
    {
      const auto dr = cell.applyPeriodicBoundaryConditions(atoms[a].position - atoms[b].position);
      if (double3::dot(dr, dr) < cutoff * cutoff) ++active;
    });
    return active;
  };
  EXPECT_EQ(count(box, 5.0), 0uz);
  ASSERT_EQ(list.pairs.size(), 1uz);
  const auto* storage = list.pairs.data();
  atoms[0].position.x -= 0.35;
  atoms[1].position.x += 0.35;
  EXPECT_TRUE(list.reusable(atoms, box, 5.0));
  EXPECT_EQ(count(box, 5.0), 1uz);
  EXPECT_EQ(list.pairs.data(), storage);
  EXPECT_DOUBLE_EQ(list.reference[0].x, 0.0);
  atoms[0].position.x = -0.5 * FrameworkVerletList::skin;
  EXPECT_FALSE(list.reusable(atoms, box, 5.0));
  EXPECT_EQ(count(box, 5.0), 1uz);
  EXPECT_FALSE(list.reusable(atoms, box, 3.0));
  EXPECT_EQ(count(box, 3.0), 0uz);
  ASSERT_TRUE(list.pairs.empty());
  const SimulationBox smaller(17.0, 20.0, 20.0);
  EXPECT_FALSE(list.reusable(atoms, smaller, 3.0));
  EXPECT_EQ(count(smaller, 3.0), 1uz);
  atoms.push_back(fractionalAtom({0.0, 0.0, 0.0}, 0));
  EXPECT_FALSE(list.reusable(atoms, smaller, 3.0));
  EXPECT_EQ(count(smaller, 3.0), 3uz);
}

TEST(framework_intramolecular_reader, verlet_storage_limit_keeps_every_pair)
{
  FrameworkVerletList list;
  const SimulationBox box(10.0, 10.0, 10.0);
  std::vector<Atom> atoms(1026, fractionalAtom({1.0, 1.0, 1.0}, 0));
  std::size_t count = 0;
  list.visitPairs(atoms, box, 4.0, [&](std::size_t, std::size_t) { ++count; });
  EXPECT_EQ(count, atoms.size() * (atoms.size() - 1) / 2);
  EXPECT_FALSE(list.reusable(atoms, box, 4.0));
  EXPECT_TRUE(list.pairs.empty());
}

TEST(framework_intramolecular_reader, sparse_cutoff_follows_live_atoms_in_skew_cell)
{
  ForceField ff = makeTestForceField(5.3);
  const SimulationBox cell(5.0, 5.0, 5.0, 1.4, 1.5, 1.2);
  const int3 repeats(6, 5, 5);
  const SimulationBox box = cell.scaled(repeats);
  std::vector<Atom> unit{fractionalAtom({0.25, 0.25, 0.25}, *ff.findPseudoAtom("C1"))};
  Framework host(ff, "lattice", cell, 1, unit, unit, repeats);
  TemporaryFile definition("raspa3-framework-lattice.json", R"({"Type":"Flexible"})");
  host.readFrameworkDefinition(ff, definition.path().string());
  ASSERT_TRUE(host.usesImplicitPairs());
  ASSERT_TRUE(host.connectivityTable.findAllBonds().empty());

  // A deliberately dense oracle for the same atom indices, independent of the bin stencil.
  Framework reference = host;
  reference.intraMolecularPotentials.exclusions = {};
  for (std::size_t j = 0; j < host.atoms.size(); ++j)
    for (std::size_t i = 0; i < j; ++i)
    {
      reference.intraMolecularPotentials.vanDerWaals.emplace_back(
          std::array{i, j}, ff(host.atoms[i].type, host.atoms[j].type), 1.0);
      reference.intraMolecularImageShifts.vanDerWaals.push_back({int3{}, int3{}});
    }

  auto live = host.atoms;
  for (const double offset : {0.0, 0.35, -0.35, 1.2, -0.8})
  {
    live[0].position = host.atoms[0].position + box.cell * double3(2.0, -1.0, 3.0) + double3(offset, 0.0, 0.0);
    std::vector<AtomDynamics> d1(live.size()), d2(live.size());
    const auto e1 = Interactions::computeFrameworkIntraMolecularGradient(ff, reference, box, live, d1);
    const auto e2 = Interactions::computeFrameworkIntraMolecularGradient(ff, host, box, live, d2);
    EXPECT_NE(e1.intraVDW, 0.0);
    EXPECT_NEAR(e1.intraVDW, e2.intraVDW, 1.0e-10);
    for (std::size_t i = 0; i < live.size(); ++i)
      EXPECT_NEAR((d1[i].gradient - d2[i].gradient).length(), 0.0, 1.0e-10);
  }
}

TEST(framework_intramolecular_reader, sparse_supercell_matches_explicit_images_and_restarts)
{
  ForceField ff = makeFlexibleIrmofForceField();
  const auto carbon = *ff.findPseudoAtom("C3");
  const auto hydrogen = *ff.findPseudoAtom("H1");
  std::vector<Atom> atoms{fractionalAtom({0.10, 0.5, 0.5}, carbon), fractionalAtom({0.23, 0.5, 0.5}, hydrogen),
                          fractionalAtom({0.36, 0.5, 0.5}, carbon), fractionalAtom({0.49, 0.5, 0.5}, hydrogen)};
  for (Atom& atom : atoms) atom.charge = ff.pseudoAtoms[atom.type].charge;
  const SimulationBox cell(10.0, 10.0, 10.0);
  const int3 repeats(8, 4, 1);
  const auto box = cell.scaled(repeats);
  Framework small(ff, "chain", cell, 1, atoms, atoms, {1, 1, 1});
  Framework large(ff, "chains", cell, 1, atoms, atoms, repeats);
  TemporaryDirectory dir;
  dir.write("chain.json", R"({"Type":"Flexible","Intra14VanDerWaalsScalingValue":0.5,
            "Intra14ChargeChargeScalingValue":0.75,"Bonds":[[["C3","H1"],"HARMONIC",[100,1.3]]]})");
  for (auto* host : {&small, &large}) host->readFrameworkDefinition(ff, (dir.path() / "chain.json").string());
  ASSERT_FALSE(small.usesImplicitPairs());
  ASSERT_TRUE(large.usesImplicitPairs());
  ASSERT_EQ(large.intraMolecularPotentials.exclusions.scaledPairs.size(), 32uz);
  ASSERT_EQ(large.intraMolecularPotentials.exclusions.pairs.size(), 160uz);
  EXPECT_EQ(Interactions::frameworkChargePairs(small).size(), 6uz);
  EXPECT_EQ(Interactions::explicitFramework14Pairs(small).size(), 1uz);
  small.intra14ChargeChargeScaling = 1.0;
  EXPECT_EQ(Interactions::frameworkChargePairs(small).size(), 5uz);
  small.intra14ChargeChargeScaling = 0.75;
  EXPECT_EQ(Interactions::frameworkChargePairs(small).size(), 6uz);
  Framework changed = small;
  changed.connectivityTable[2, 3] = false;
  changed.connectivityTable[3, 2] = false;
  EXPECT_TRUE(Interactions::explicitFramework14Pairs(changed).empty());
  EXPECT_EQ(Interactions::explicitFramework14Pairs(small).size(), 1uz);

  auto& scaled = large.intraMolecularPotentials.exclusions.scaledPairs;
  const auto charges = Interactions::frameworkChargePairs(large);
  ASSERT_EQ(charges.size(), 192uz);
  EXPECT_TRUE(std::ranges::is_sorted(charges));
  scaled.front().scalingCoulomb = 1.0;
  EXPECT_EQ(Interactions::frameworkChargePairs(large).size(), 191uz);
  scaled.front().scalingCoulomb = 0.75;
  EXPECT_EQ(Interactions::frameworkChargePairs(large).size(), 192uz);
  {
    std::ofstream stream(dir.path() / "host.bin", std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << large;
  }
  Framework restored;
  {
    std::ifstream stream(dir.path() / "host.bin", std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> restored;
  }
  EXPECT_EQ(restored.connectivityTable.adjacency, large.connectivityTable.adjacency);
  EXPECT_EQ(restored.intraMolecularPotentials.exclusions, large.intraMolecularPotentials.exclusions);

  // The long cutoff includes replicas and self images. The short one lies
  // inside the 1-4 distance, where scaled Coulomb still contributes.
  ff.initializeEwaldParameters(box);
  for (double cutoff : {11.0, 3.0})
  {
    ff.cutOffFrameworkVDW = cutoff;
    ff.cutOffCoulomb = cutoff;
    small.regenerateVanDerWaalsImageList(ff, cell, cutoff);
    restored.regenerateVanDerWaalsImageList(ff, box, cutoff);
    EXPECT_TRUE(restored.intraMolecularPotentials.vanDerWaals.empty());
    EXPECT_TRUE(restored.intraMolecularPotentials.coulombs.empty());
    std::vector<AtomDynamics> d1(small.atoms.size()), d2(restored.atoms.size());
    const auto [e1, s1] = Interactions::computeFrameworkIntraMolecularEnergyStrainDerivative(
        ff, small, cell, small.atoms, d1);
    const auto [e2, s2] = Interactions::computeFrameworkIntraMolecularEnergyStrainDerivative(
        ff, restored, box, restored.atoms, d2);
    EXPECT_NEAR(e1.intraVDW, e2.intraVDW / 32.0, 1.0e-7);
    EXPECT_NEAR(e1.intraCoul, e2.intraCoul / 32.0, 1.0e-7);
    EXPECT_NE(e1.intraCoul, 0.0);
    EXPECT_NEAR(s1.ax, s2.ax / 32.0, 1.0e-7);
    EXPECT_NEAR(s1.cz, s2.cz / 32.0, 1.0e-7);
    for (std::size_t i = 0; i < d2.size(); ++i)
      EXPECT_NEAR((d1[i % 4].gradient - d2[i].gradient).length(), 0.0, 1.0e-7);
  }
}

TEST(framework_intramolecular_reader, applies_independent_14_scaling_factors)
{
  ForceField forceField = makeFlexibleIrmofForceField();

  const std::size_t carbon = *forceField.findPseudoAtom("C3");
  const std::size_t hydrogen = *forceField.findPseudoAtom("H1");
  std::vector<Atom> atoms{fractionalAtom({0.100, 0.5, 0.5}, carbon), fractionalAtom({0.165, 0.5, 0.5}, hydrogen),
                          fractionalAtom({0.230, 0.5, 0.5}, carbon), fractionalAtom({0.295, 0.5, 0.5}, hydrogen)};
  Framework framework(forceField, "scaled-chain", SimulationBox(20.0, 20.0, 20.0), 1, atoms, atoms, {1, 1, 1});
  TemporaryFile definition("raspa3-framework-14-scaling.json",
                           R"({"Type": "Flexible",
          "Intra14VanDerWaalsScalingValue": 0.5,
          "Intra14ChargeChargeScalingValue": 0.75,
          "Bonds": [[["C3", "H1"], "HARMONIC", [100.0, 1.3]]]})");

  framework.readFrameworkDefinition(forceField, definition.path().string());

  ASSERT_EQ(framework.connectivityTable.findAllTorsions().size(), 1);
  ASSERT_EQ(framework.intraMolecularPotentials.vanDerWaals.size(), 1);
  ASSERT_EQ(framework.intraMolecularPotentials.coulombs.size(), 1);
  const auto scaledVDW = std::ranges::find_if(framework.intraMolecularPotentials.vanDerWaals, [](const auto& potential)
                                               { return potential.identifiers == std::array<std::size_t, 2>{0, 3}; });
  const auto scaledCoulomb = std::ranges::find_if(framework.intraMolecularPotentials.coulombs, [](const auto& potential)
                                                   { return potential.identifiers == std::array<std::size_t, 2>{0, 3}; });
  ASSERT_NE(scaledVDW, framework.intraMolecularPotentials.vanDerWaals.end());
  ASSERT_NE(scaledCoulomb, framework.intraMolecularPotentials.coulombs.end());
  EXPECT_DOUBLE_EQ(scaledVDW->scaling, 0.5);
  EXPECT_DOUBLE_EQ(scaledCoulomb->scaling, 0.75);
}

// The Coulomb pair terms of a flexible framework follow the charge switch of the force field at evaluation time, as the
// framework-molecule and intermolecular Coulomb sums do: with the switch off they contribute nothing to the energy,
// the gradient, the strain derivative and the Hessian, whichever branch (scaled 1-4 or ordinary pair) they take.
TEST(framework_intramolecular_reader, coulomb_terms_follow_the_charge_switch_of_the_force_field)
{
  ForceField forceField = makeFlexibleIrmofForceField();

  const std::size_t carbon = *forceField.findPseudoAtom("C3");
  const std::size_t hydrogen = *forceField.findPseudoAtom("H1");
  // a bonded chain 0-1-2-3 (its 1-4 pair is the scaled Coulomb term) and a detached atom 4 (its pairs with the chain
  // are ordinary Coulomb terms)
  std::vector<Atom> atoms{fractionalAtom({0.100, 0.5, 0.5}, carbon), fractionalAtom({0.165, 0.5, 0.5}, hydrogen),
                          fractionalAtom({0.230, 0.5, 0.5}, carbon), fractionalAtom({0.295, 0.5, 0.5}, hydrogen),
                          fractionalAtom({0.500, 0.5, 0.5}, carbon)};
  for (Atom& atom : atoms) atom.charge = forceField.pseudoAtoms[atom.type].charge;
  const SimulationBox box(20.0, 20.0, 20.0);
  Framework framework(forceField, "charged-chain", box, 1, atoms, atoms, {1, 1, 1});
  TemporaryFile definition("raspa3-framework-charge-switch.json",
                           R"({"Type": "Flexible",
          "Intra14VanDerWaalsScalingValue": 0.5,
          "Intra14ChargeChargeScalingValue": 0.75,
          "Bonds": [[["C3", "H1"], "HARMONIC", [100.0, 1.3]]]})");
  framework.readFrameworkDefinition(forceField, definition.path().string());
  forceField.initializeEwaldParameters(box);
  ASSERT_EQ(framework.intraMolecularPotentials.coulombs.size(), 5);

  const MinimizationDofLayout layout = buildMinimizationDofLayout({}, {}, framework.atoms.size());
  const auto evaluate = [&](const ForceField& field)
  {
    std::array<double, 4> intraCoul{};
    intraCoul[0] = Interactions::computeFrameworkIntraMolecularEnergy(field, framework, box, framework.atoms).intraCoul;
    std::vector<AtomDynamics> dynamics(framework.atoms.size());
    intraCoul[1] =
        Interactions::computeFrameworkIntraMolecularGradient(field, framework, box, framework.atoms, dynamics)
            .intraCoul;
    intraCoul[2] = Interactions::computeFrameworkIntraMolecularEnergyStrainDerivative(field, framework, box,
                                                                                      framework.atoms, dynamics)
                       .first.intraCoul;
    GeneralizedHessian hessian(layout.numDofs(), 0);
    intraCoul[3] = Interactions::computeFrameworkIntraMolecularHessian(field, framework, box, framework.atoms, layout,
                                                                       hessian, dynamics)
                       .intraCoul;
    return intraCoul;
  };

  const std::array<double, 4> charged = evaluate(forceField);
  for (double value : charged) EXPECT_NE(value, 0.0);

  forceField.useCharge = false;
  const std::array<double, 4> uncharged = evaluate(forceField);
  for (double value : uncharged) EXPECT_EQ(value, 0.0);
}

TEST(framework_intramolecular_reader, controls_12_and_13_exclusions_independently)
{
  ForceField forceField = makeFlexibleIrmofForceField();

  const std::size_t carbon = *forceField.findPseudoAtom("C3");
  const std::size_t hydrogen = *forceField.findPseudoAtom("H1");
  std::vector<Atom> atoms{fractionalAtom({0.100, 0.5, 0.5}, carbon), fractionalAtom({0.165, 0.5, 0.5}, hydrogen),
                          fractionalAtom({0.230, 0.5, 0.5}, carbon), fractionalAtom({0.295, 0.5, 0.5}, hydrogen)};

  Framework include12(forceField, "include-12", SimulationBox(20.0, 20.0, 20.0), 1, atoms, atoms, {1, 1, 1});
  TemporaryFile include12Definition("raspa3-framework-include-12.json",
                                    R"({"Type": "Flexible", "ExcludeIntra12Interactions": false,
          "Bonds": [[["C3", "H1"], "HARMONIC", [100.0, 1.3]]]})");
  include12.readFrameworkDefinition(forceField, include12Definition.path().string());
  EXPECT_EQ(include12.intraMolecularPotentials.vanDerWaals.size(), 3);
  EXPECT_EQ(include12.intraMolecularPotentials.coulombs.size(), 3);

  Framework excludeBonds(forceField, "exclude-bonds", SimulationBox(20.0, 20.0, 20.0), 1, atoms, atoms, {1, 1, 1});
  TemporaryFile excludeBondsDefinition("raspa3-framework-exclude-bonds.json",
                                       R"({"Type": "Flexible", "ExcludeIntra12Interactions": false,
          "ExcludeIntraBondInteractions": true,
          "Bonds": [[["C3", "H1"], "HARMONIC", [100.0, 1.3]]]})");
  excludeBonds.readFrameworkDefinition(forceField, excludeBondsDefinition.path().string());
  EXPECT_TRUE(excludeBonds.intraMolecularPotentials.vanDerWaals.empty());
  EXPECT_TRUE(excludeBonds.intraMolecularPotentials.coulombs.empty());

  Framework include13(forceField, "include-13", SimulationBox(20.0, 20.0, 20.0), 1, atoms, atoms, {1, 1, 1});
  TemporaryFile include13Definition("raspa3-framework-include-13.json",
                                    R"({"Type": "Flexible", "ExcludeIntra13Interactions": false,
          "Bonds": [[["C3", "H1"], "HARMONIC", [100.0, 1.3]]]})");
  include13.readFrameworkDefinition(forceField, include13Definition.path().string());
  EXPECT_EQ(include13.intraMolecularPotentials.vanDerWaals.size(), 2);
  EXPECT_EQ(include13.intraMolecularPotentials.coulombs.size(), 2);

  Framework excludeBends(forceField, "exclude-bends", SimulationBox(20.0, 20.0, 20.0), 1, atoms, atoms, {1, 1, 1});
  TemporaryFile excludeBendsDefinition(
      "raspa3-framework-exclude-bends.json",
      R"({"Type": "Flexible", "ExcludeIntra13Interactions": false,
          "ExcludeIntraBendInteractions": true,
          "Bonds": [[["C3", "H1"], "HARMONIC", [100.0, 1.3]]],
          "Bends": [[["C3", "H1", "C3"], "HARMONIC", [100.0, 120.0]],
                    [["H1", "C3", "H1"], "HARMONIC", [100.0, 120.0]]]})");
  excludeBends.readFrameworkDefinition(forceField, excludeBendsDefinition.path().string());
  EXPECT_TRUE(excludeBends.intraMolecularPotentials.vanDerWaals.empty());
  EXPECT_TRUE(excludeBends.intraMolecularPotentials.coulombs.empty());
}

TEST(framework_intramolecular_reader, rejects_unknown_ambiguous_and_malformed_definitions)
{
  ForceField forceField = makeTestForceField();
  Framework framework = makePeriodicPairFramework(forceField);

  TemporaryFile unknown("raspa3-framework-unknown-definition.json",
                        R"({"Bonds": [[["missing", "C1"], "HARMONIC", [100.0, 1.0]]]})");
  EXPECT_THROW(framework.readFrameworkDefinition(forceField, unknown.path().string()), std::runtime_error);

  TemporaryFile ambiguous("raspa3-framework-ambiguous-definition.json",
                          R"({"Bonds": [[["C1", "C2"], "HARMONIC", [100.0, 1.0]],
                    [["C2", "C1"], "HARMONIC", [100.0, 1.0]]]})");
  EXPECT_THROW(framework.readFrameworkDefinition(forceField, ambiguous.path().string()), std::runtime_error);

  TemporaryFile malformed("raspa3-framework-malformed-definition.json",
                          R"({"Bonds": [[["C1", "C2"], "HARMONIC", [100.0]]]})");
  EXPECT_THROW(framework.readFrameworkDefinition(forceField, malformed.path().string()), std::runtime_error);

  TemporaryFile invalidScaling("raspa3-framework-invalid-scaling.json", R"({"Intra14VanDerWaalsScalingValue": -0.5})");
  EXPECT_THROW(framework.readFrameworkDefinition(forceField, invalidScaling.path().string()), std::runtime_error);

  TemporaryFile invalidExclusion("raspa3-framework-invalid-exclusion.json", R"({"ExcludeIntra12Interactions": 1})");
  EXPECT_THROW(framework.readFrameworkDefinition(forceField, invalidExclusion.path().string()), std::runtime_error);

  TemporaryFile invalidType("raspa3-framework-invalid-type.json", R"({"Type": "deformable"})");
  EXPECT_THROW(framework.readFrameworkDefinition(forceField, invalidType.path().string()), std::runtime_error);
}

TEST(framework_intramolecular_reader, mixed_groups_reorder_fixed_first_and_skip_internal_bonds)
{
  ForceField forceField = makeTestForceField();
  // Linear chain with ~1.5 Å bonds (within covalent-radius detection in a 20 Å box).
  std::vector<Atom> atoms{fractionalAtom({0.40, 0.5, 0.5}, *forceField.findPseudoAtom("C1")),
                          fractionalAtom({0.475, 0.5, 0.5}, *forceField.findPseudoAtom("C2")),
                          fractionalAtom({0.55, 0.5, 0.5}, *forceField.findPseudoAtom("C3"))};
  Framework framework(forceField, "mixed-chain", SimulationBox(20.0, 20.0, 20.0), 1, atoms, atoms, {1, 1, 1});

  TemporaryFile definition("raspa3-framework-mixed-groups.json",
                           R"({"Type": "Flexible",
                               "Groups": [
                                 {"Type": "Fixed", "Atoms": [0]},
                                 {"Type": "Flexible", "Atoms": [1, 2]}
                               ],
                               "Bonds": [
                                 [["C1", "C2"], "HARMONIC", [100.0, 1.5]],
                                 [["C2", "C3"], "HARMONIC", [100.0, 1.5]]
                               ]})");
  framework.readFrameworkDefinition(forceField, definition.path().string());

  ASSERT_TRUE(framework.isMixed());
  EXPECT_FALSE(framework.rigid);
  EXPECT_EQ(framework.numberOfFixedAtoms(), 1);
  EXPECT_EQ(framework.numberOfMobileAtoms(), 2);
  EXPECT_TRUE(framework.isFixedAtom(0));
  EXPECT_TRUE(framework.isFlexibleAtom(1));
  EXPECT_TRUE(framework.isFlexibleAtom(2));

  // After Fixed-first reorder: Fixed–Flexible and Flexible–Flexible bonds are both kept.
  ASSERT_EQ(framework.intraMolecularPotentials.bonds.size(), 2);

  const MinimizationDofLayout layout =
      buildMinimizationDofLayout({}, {}, framework.atoms.size(), 0, &framework);
  EXPECT_FALSE(layout.frameworkAtomDof(0, MinimizationDofAxis::X).has_value());
  EXPECT_TRUE(layout.frameworkAtomDof(1, MinimizationDofAxis::X).has_value());
  EXPECT_TRUE(layout.frameworkAtomDof(2, MinimizationDofAxis::X).has_value());
  EXPECT_EQ(layout.numDofs(), 6);
}

TEST(framework_intramolecular_reader, mixed_rigid_group_skips_internal_bond)
{
  ForceField forceField = makeTestForceField();
  std::vector<Atom> atoms{fractionalAtom({0.40, 0.5, 0.5}, *forceField.findPseudoAtom("C1")),
                          fractionalAtom({0.475, 0.5, 0.5}, *forceField.findPseudoAtom("C2")),
                          fractionalAtom({0.55, 0.5, 0.5}, *forceField.findPseudoAtom("C3"))};
  Framework framework(forceField, "mixed-rigid", SimulationBox(20.0, 20.0, 20.0), 1, atoms, atoms, {1, 1, 1});

  TemporaryFile definition("raspa3-framework-mixed-rigid.json",
                           R"({"Type": "Flexible",
                               "Groups": [
                                 {"Type": "Rigid", "Atoms": [0, 1]},
                                 {"Type": "Flexible", "Atoms": [2]}
                               ],
                               "Bonds": [
                                 [["C1", "C2"], "HARMONIC", [100.0, 1.5]],
                                 [["C2", "C3"], "HARMONIC", [100.0, 1.5]]
                               ]})");
  framework.readFrameworkDefinition(forceField, definition.path().string());

  ASSERT_TRUE(framework.isMixed());
  EXPECT_EQ(framework.numberOfRigidGroups(), 1);
  EXPECT_EQ(framework.numberOfFixedAtoms(), 0);
  // Internal C1–C2 bond inside the Rigid group is skipped; only the bridging C2–C3 remains.
  ASSERT_EQ(framework.intraMolecularPotentials.bonds.size(), 1);

  const MinimizationDofLayout layout =
      buildMinimizationDofLayout({}, {}, framework.atoms.size(), 0, &framework);
  // Rigid group: 6 DOF, flexible atom: 3 DOF
  EXPECT_EQ(layout.numDofs(), 9);
  EXPECT_TRUE(layout.frameworkAtomRigidComDof(0).has_value());
  EXPECT_FALSE(layout.frameworkAtomDof(0, MinimizationDofAxis::X).has_value());
  EXPECT_TRUE(layout.frameworkAtomDof(2, MinimizationDofAxis::X).has_value());
}

TEST(framework_intramolecular_reader, groups_rejected_for_rigid_type_and_cycle)
{
  ForceField forceField = makeTestForceField();
  Framework framework = makePeriodicPairFramework(forceField);

  TemporaryFile rigidGroups("raspa3-framework-rigid-groups.json",
                            R"({"Type": "Rigid",
                                "Groups": [{"Type": "Fixed", "Atoms": [0, 1]}]})");
  EXPECT_THROW(framework.readFrameworkDefinition(forceField, rigidGroups.path().string()), std::runtime_error);

  Framework flexible = makePeriodicPairFramework(forceField);
  TemporaryFile cycle("raspa3-framework-cycle-group.json",
                      R"({"Type": "Flexible",
                          "Groups": [{"Type": "Cycle", "Atoms": [0, 1]}]})");
  EXPECT_THROW(flexible.readFrameworkDefinition(forceField, cycle.path().string()), std::runtime_error);
}

TEST(framework_intramolecular_reader, archive_round_trip_preserves_topology_and_potentials)
{
  ForceField forceField = makeTestForceField();
  Framework framework = makePeriodicPairFramework(forceField);
  TemporaryFile definition("raspa3-framework-archive-definition.json",
                           R"({"Type": "Flexible",
                               "Bonds": [[["C1", "C2"], "HARMONIC", [100.0, 1.0]]]})");
  framework.readFrameworkDefinition(forceField, definition.path().string());

  const std::filesystem::path archivePath =
      std::filesystem::temp_directory_path() / "raspa3-framework-intramolecular-reader.bin";
  {
    std::ofstream stream(archivePath, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << framework;
  }

  Framework restored;
  {
    std::ifstream stream(archivePath, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> restored;
  }
  std::filesystem::remove(archivePath);

  EXPECT_EQ(restored.connectivityTable.findAllBonds(), framework.connectivityTable.findAllBonds());
  EXPECT_FALSE(restored.rigid);
  ASSERT_EQ(restored.intraMolecularPotentials.bonds.size(), 1);
  EXPECT_EQ(restored.intraMolecularPotentials.bonds[0].identifiers,
            framework.intraMolecularPotentials.bonds[0].identifiers);
  EXPECT_EQ(restored.intraMolecularPotentials.bonds[0].type, framework.intraMolecularPotentials.bonds[0].type);
  EXPECT_EQ(restored.intraMolecularImageShifts.bonds, framework.intraMolecularImageShifts.bonds);
}

// The table of parameter counts per bend type had slipped one place against the enumeration from 'Fixed' on, so the
// framework reader refused a FIXED, CORE_SHELL, CFF_QUARTIC or HARMONIC_COSINE bend with its true number of
// parameters and let a CFF_QUARTIC bend through with two. Every type takes the count its constructor reads.
TEST(framework_intramolecular_reader, bend_parameter_counts_follow_the_bend_types)
{
  ForceField forceField = makeTestForceField();
  const SimulationBox box(12.0, 12.0, 12.0);
  std::vector<Atom> fractionalAtoms{
      fractionalAtom({9.5 / 12.0, 4.8 / 12.0, 5.0 / 12.0}, *forceField.findPseudoAtom("C1")),
      fractionalAtom({10.8 / 12.0, 5.1 / 12.0, 5.0 / 12.0}, *forceField.findPseudoAtom("C2")),
      fractionalAtom({0.1 / 12.0, 4.9 / 12.0, 5.2 / 12.0}, *forceField.findPseudoAtom("C3"))};
  auto read = [&](std::string_view bend)
  {
    Framework framework(forceField, "periodic-bend", box, 1, fractionalAtoms, fractionalAtoms, {1, 1, 1});
    TemporaryFile definition("raspa3-framework-bend-count.json", std::format(R"({{"Type": "Flexible",
          "Bonds": [[["C1", "C2"], "HARMONIC", [200.0, 1.3]], [["C2", "C3"], "HARMONIC", [200.0, 1.3]]],
          "Bends": [[["C1", "C2", "C3"], {}]]}})",
                                                                             bend));
    framework.readFrameworkDefinition(forceField, definition.path().string());
    return framework.intraMolecularPotentials.bends.size();
  };
  EXPECT_EQ(read(R"("FIXED", [150.0])"), 1uz);
  EXPECT_EQ(read(R"("CORE_SHELL", [100.0, 150.0])"), 1uz);
  EXPECT_EQ(read(R"("CFF_QUARTIC", [100.0, 150.0, 10.0, 5.0])"), 1uz);
  EXPECT_EQ(read(R"("HARMONIC_COSINE", [100.0, 150.0])"), 1uz);
  EXPECT_EQ(read(R"("HARMONIC", [100.0, 150.0])"), 1uz);
  EXPECT_EQ(read(R"("COSINE", [100.0, 1.0, 0.0])"), 1uz);
  // a count that belongs to no form of the type is still refused
  EXPECT_THROW(read(R"("CFF_QUARTIC", [100.0, 150.0])"), std::runtime_error);
  EXPECT_THROW(read(R"("HARMONIC", [100.0, 150.0, 1.0])"), std::runtime_error);
}

// A rigid framework builds no intra-framework nonbonded pairs: they are never evaluated (every framework
// intramolecular routine returns at once for a rigid framework), and on a supercell they were O(N^2) in time,
// memory and checkpoint size. The same definition read as flexible lists them.
TEST(framework_intramolecular_reader, rigid_framework_builds_no_nonbonded_pairs)
{
  ForceField forceField = makeTestForceField();
  const std::vector<Atom> atoms{fractionalAtom({0.1, 0.5, 0.5}, *forceField.findPseudoAtom("C1")),
                                fractionalAtom({0.4, 0.5, 0.5}, *forceField.findPseudoAtom("C1")),
                                fractionalAtom({0.7, 0.5, 0.5}, *forceField.findPseudoAtom("C1"))};
  for (const bool rigid : {true, false})
  {
    Framework framework(forceField, "three-atoms", SimulationBox(10.0, 10.0, 10.0), 1, atoms, atoms, {1, 1, 1});
    TemporaryFile definition("raspa3-framework-nonbonded-pairs.json",
                             rigid ? R"({"Type": "Rigid"})" : R"({"Type": "Flexible"})");
    framework.readFrameworkDefinition(forceField, definition.path().string());
    ASSERT_EQ(framework.rigid, rigid);
    EXPECT_EQ(framework.intraMolecularPotentials.vanDerWaals.size(), rigid ? 0uz : 3uz);
    EXPECT_EQ(framework.intraMolecularImageShifts.vanDerWaals.size(), rigid ? 0uz : 3uz);

    // made the other type afterwards (the input's 'FrameworkType'), the potentials are those of that type
    framework.setRigid(forceField, !rigid);
    EXPECT_EQ(framework.rigid, !rigid);
    EXPECT_EQ(framework.intraMolecularPotentials.vanDerWaals.size(), rigid ? 3uz : 0uz);
    EXPECT_EQ(framework.intraMolecularImageShifts.vanDerWaals.size(), rigid ? 3uz : 0uz);
  }
}

TEST(BondDipoles, FrameworkDefinitionAndRestart)
{
  ForceField ff = makeTestForceField();
  Framework host = makePeriodicPairFramework(ff);
  TemporaryFile definition("rigid-dipoles.json", R"({"Type":"Rigid","BondDipoles":[[0,1,-1.25]]})");
  host.readFrameworkDefinition(ff, definition.path().string());
  ASSERT_EQ(host.bondDipoles.size(), 1uz);
  EXPECT_NEAR(host.bondDipoles[0].position.x, 0.0, 1.e-12);
  EXPECT_NEAR(host.bondDipoles[0].moment.x, 1.25 / Units::DebyeConversionFactor, 1.e-12);
  TemporaryDirectory dir;
  const auto path = dir.path() / "dipoles.bin";
  {
    std::ofstream stream(path, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << host;
  }
  Framework restored;
  {
    std::ifstream stream(path, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> restored;
  }
  ASSERT_EQ(restored.bondDipoles.size(), 1uz);
  EXPECT_EQ(restored.dipoleOffsets, host.dipoleOffsets);
  EXPECT_DOUBLE_EQ(restored.bondDipoles[0].moment.x, host.bondDipoles[0].moment.x);
  EXPECT_DOUBLE_EQ(restored.dipoleReach, host.dipoleReach);
  TemporaryFile mobile("mobile-dipoles.json", R"({"Type":"Flexible","BondDipoles":[[0,1,1.25]]})");
  host.readFrameworkDefinition(ff, mobile.path().string());
  EXPECT_TRUE(host.bondDipoles.empty());
  ASSERT_EQ(host.mobileBondDipoles.size(), 1uz);
  EXPECT_EQ(host.mobileBondDipoles.front().A, 0uz);
  EXPECT_EQ(host.mobileBondDipoles.front().B, 1uz);

  // The input's 'FrameworkType' overrides that of the definition: a dipole is static or mobile by the type the
  // framework has in the end, and not by the one it was read with.
  host.setRigid(ff, true);
  EXPECT_TRUE(host.mobileBondDipoles.empty());
  ASSERT_EQ(host.bondDipoles.size(), 1uz);
  EXPECT_NEAR(host.bondDipoles[0].moment.x, -1.25 / Units::DebyeConversionFactor, 1.e-12);
  host.setRigid(ff, false);
  EXPECT_TRUE(host.bondDipoles.empty());
  EXPECT_EQ(host.mobileBondDipoles.size(), 1uz);
}

TEST(BondDipoles, SkewCellUsesShortestBondAndMatchingReplica)
{
  const auto ff = makeTestForceField();
  const SimulationBox cell(10.0, 10.0, 10.0, 0.5 * std::numbers::pi, 0.5 * std::numbers::pi, 0.6);
  const std::vector<Atom> atoms{fractionalAtom({0.1, 0.1, 0.5}, *ff.findPseudoAtom("C1")),
                                fractionalAtom({0.59, 0.53, 0.5}, *ff.findPseudoAtom("C2"))};
  Framework host(ff, "skew", cell, 1, atoms, atoms, {2, 2, 1});
  host.setBondDipoles({{0, 1, 0.4}});
  ASSERT_EQ(host.bondDipoles.size(), 4uz);
  const auto arm = cell.cell * double3(-0.51, 0.43, 0.0);
  const auto& site = host.bondDipoles.front();
  EXPECT_EQ(site.b, 5uz);
  EXPECT_NEAR((site.position - host.atoms[0].position - 0.5 * arm).length(), 0.0, 1.e-12);
  EXPECT_NEAR((site.moment - (0.4 / arm.length()) * arm).length(), 0.0, 1.e-12);
}

TEST(BondDipoles, MixedHostPreservesOriginalEndpointOrder)
{
  auto ff = makeTestForceField();
  auto host = makePeriodicPairFramework(ff);
  TemporaryFile definition("mixed-dipoles.json", R"({
    "Type": "Flexible",
    "Groups": [{"Type":"Flexible","Atoms":[0]}, {"Type":"Fixed","Atoms":[1]}],
    "BondDipoles": [[0,1,-1.25]]
  })");
  host.readFrameworkDefinition(ff, definition.path().string());
  ASSERT_EQ(host.mobileBondDipoles.size(), 1uz);
  EXPECT_EQ(host.mobileBondDipoles[0].A, 1uz);
  EXPECT_EQ(host.mobileBondDipoles[0].B, 0uz);
  EXPECT_LT(host.mobileBondDipoles[0].magnitude, 0.0);
}

// A framework with groups is flexible: its definition and the input both refuse 'Groups' with a rigid framework, and
// the code that asks 'rigid' and 'isMixed' takes the two to exclude each other. Making such a framework rigid
// afterwards left its groups on it, a framework that is rigid and mixed at once. It is refused; made flexible, which
// it is, nothing changes.
TEST(framework_intramolecular_reader, a_framework_with_groups_is_not_made_rigid)
{
  ForceField forceField = makeTestForceField();
  const std::vector<Atom> atoms{fractionalAtom({0.1, 0.5, 0.5}, *forceField.findPseudoAtom("C1")),
                                fractionalAtom({0.4, 0.5, 0.5}, *forceField.findPseudoAtom("C1")),
                                fractionalAtom({0.7, 0.5, 0.5}, *forceField.findPseudoAtom("C1"))};
  Framework framework(forceField, "three-atoms", SimulationBox(10.0, 10.0, 10.0), 1, atoms, atoms, {1, 1, 1});
  TemporaryFile definition("raspa3-framework-groups-not-rigid.json",
                           R"({"Type": "Flexible",
                               "Groups": [{"Type": "Fixed", "Atoms": [0]}, {"Type": "Flexible", "Atoms": [1, 2]}]})");
  framework.readFrameworkDefinition(forceField, definition.path().string());
  ASSERT_TRUE(framework.isMixed());
  ASSERT_FALSE(framework.rigid);

  EXPECT_THROW(framework.setRigid(forceField, true), std::runtime_error);
  EXPECT_FALSE(framework.rigid);
  EXPECT_TRUE(framework.isMixed());
  EXPECT_NO_THROW(framework.setRigid(forceField, false));
  EXPECT_FALSE(framework.rigid);
  EXPECT_TRUE(framework.isMixed());
}
