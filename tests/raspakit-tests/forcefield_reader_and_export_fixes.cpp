#include <gtest/gtest.h>

#include "../test_support.hpp"

import std;

import archive;
import atom;
import cif_reader;
import component;
import double3;
import double3x3;
import forcefield;
import lammps_io;
import lammps_styles;
import lammps_topology;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_reaction_common;
import pacman_charge;
import randomnumbers;
import reaction;
import running_energy;
import simulationbox;
import system;
import units;
import vdwparameters;

// Readers and writers around the force field: the 1-4 pairs under a binary interaction, the orientation rows of a
// restart file, the charges per atom type of a CIF with labels only, the tail corrections and the shift of an
// exported LAMMPS script, the box of the PACMAN charges, and the cell list under a reaction move in place.

namespace
{
// (made from the bits: the tests are compiled with -ffast-math, which takes such values not to occur)
double fromBits(std::uint64_t bits) { return std::bit_cast<double>(bits); }
constexpr std::uint64_t notANumberBits = 0x7FF8000000000000ull;
constexpr std::uint64_t plusInfinityBits = 0x7FF0000000000000ull;
constexpr std::uint64_t minusInfinityBits = 0xFFF0000000000000ull;

ForceField readForceField(std::string_view json)
{
  TemporaryDirectory directory;
  directory.write("force_field.json", json);
  return ForceField((directory.path() / "force_field.json").string());
}

// Five Lennard-Jones pseudo-atoms: 'Off' and 'Eps0' switch their 1-4 pairs off with explicit 1-4 parameters (both
// zero, and a zero epsilon alone), 'Own' has 1-4 parameters with an interaction, 'Plain' has none of its own, and
// 'Bare' has no regular interaction (and no 1-4 parameters).
std::string forceFieldWith14(std::string_view binaryInteractions)
{
  return std::format(R"({{
  "MixingRule": "Lorentz-Berthelot",
  "TruncationMethod": "truncated",
  "TailCorrections": false,
  "CutOff": 12.0,
  "ChargeMethod": "None",
  "PseudoAtoms": [
    {{"name": "Off", "framework": false, "element": "C", "mass": 12.0, "charge": 0.0}},
    {{"name": "Eps0", "framework": false, "element": "C", "mass": 12.0, "charge": 0.0}},
    {{"name": "Own", "framework": false, "element": "C", "mass": 12.0, "charge": 0.0}},
    {{"name": "Plain", "framework": false, "element": "O", "mass": 16.0, "charge": 0.0}},
    {{"name": "Bare", "framework": false, "element": "N", "mass": 14.0, "charge": 0.0}}
  ],
  "SelfInteractions": [
    {{"name": "Off", "type": "lennard-jones", "parameters": [80.0, 3.5], "parameters14": [0.0, 0.0]}},
    {{"name": "Eps0", "type": "lennard-jones", "parameters": [75.0, 3.4], "parameters14": [0.0, 3.0]}},
    {{"name": "Own", "type": "lennard-jones", "parameters": [70.0, 3.3], "parameters14": [15.0, 2.9]}},
    {{"name": "Plain", "type": "lennard-jones", "parameters": [50.0, 3.0]}},
    {{"name": "Bare", "type": "lennard-jones", "parameters": [0.0, 0.0]}}
  ],
  "BinaryInteractions": [{}]
}})",
                     binaryInteractions);
}

std::vector<std::string> commandLines(const std::string& script)
{
  std::vector<std::string> lines;
  std::istringstream stream(script);
  for (std::string line; std::getline(stream, line);)
  {
    if (!line.empty() && !line.starts_with('#')) lines.push_back(line);
  }
  return lines;
}

// (LAMMPS stops on a pair_modify with both: "Cannot have both pair_modify shift and tail set to yes")
bool asksForTailAndShift(const std::string& script)
{
  bool tail = false;
  bool shift = false;
  for (const std::string& line : commandLines(script))
  {
    if (!line.starts_with("pair_modify")) continue;
    tail = tail || line.contains("tail yes");
    shift = shift || line.contains("shift yes");
  }
  return tail && shift;
}

bool anyContains(const std::vector<std::string>& messages, std::string_view text)
{
  return std::ranges::any_of(messages, [&](const std::string& message) { return message.contains(text); });
}
}  // namespace

// A pseudo-atom can switch the van der Waals interaction of its 1-4 pairs off with 1-4 parameters of zero. A binary
// interaction of that pseudo-atom without 1-4 parameters of its own is then the regular pair only: the 1-4 pair that
// was mixed from the explicit 1-4 parameters is the one that was meant, as it is when those parameters give an
// interaction. The mixed pair being none, it was taken for a pair that the mixing could not make, and the 1-4 pairs
// got the full regular interaction of the item.
TEST(forcefield_reader_and_export_fixes, a_binary_interaction_keeps_the_one_four_pair_that_explicit_parameters_switch_off)
{
  const ForceField forceField = readForceField(forceFieldWith14(R"(
    {"names": ["Off", "Plain"], "type": "lennard-jones", "parameters": [90.0, 3.6]},
    {"names": ["Plain", "Eps0"], "type": "lennard-jones", "parameters": [91.0, 3.7]},
    {"names": ["Own", "Plain"], "type": "lennard-jones", "parameters": [92.0, 3.8]},
    {"names": ["Off", "Own"], "type": "lennard-jones", "parameters": [93.0, 3.9]},
    {"names": ["Off", "Bare"], "type": "lennard-jones", "parameters": [94.0, 4.0]},
    {"names": ["Off", "Eps0"], "type": "lennard-jones", "parameters": [95.0, 4.1], "parameters14": [5.0, 2.0]}
  )"));
  const std::size_t off = forceField.findPseudoAtom("Off").value();
  const std::size_t eps0 = forceField.findPseudoAtom("Eps0").value();
  const std::size_t own = forceField.findPseudoAtom("Own").value();
  const std::size_t plain = forceField.findPseudoAtom("Plain").value();
  const std::size_t bare = forceField.findPseudoAtom("Bare").value();
  ASSERT_TRUE(forceField.hasPair14Parameters());

  // the regular pairs are those of the items
  EXPECT_NEAR(forceField(off, plain).parameters.x * Units::EnergyToKelvin, 90.0, 1e-10);
  EXPECT_NEAR(forceField(plain, eps0).parameters.y, 3.7, 1e-12);
  EXPECT_NEAR(forceField(off, bare).parameters.y, 4.0, 1e-12);

  // the 1-4 pairs of a pseudo-atom that switches them off stay off, in either order of the names, whatever the
  // partner is: one without 1-4 parameters, one with, and one without a regular interaction
  for (const auto& [a, b] : {std::pair{off, plain}, std::pair{eps0, plain}, std::pair{off, own}, std::pair{off, bare}})
  {
    EXPECT_EQ(forceField.pair14(a, b).type, VDWParameters::Type::None) << a << " " << b;
    EXPECT_EQ(forceField.pair14(b, a).type, VDWParameters::Type::None) << a << " " << b;
  }
  // 1-4 parameters with an interaction: the mixed 1-4 pair, as before
  EXPECT_EQ(forceField.pair14(own, plain).type, VDWParameters::Type::LennardJones);
  EXPECT_NEAR(forceField.pair14(own, plain).parameters.x * Units::EnergyToKelvin, std::sqrt(15.0 * 50.0), 1e-10);
  EXPECT_NEAR(forceField.pair14(own, plain).parameters.y, 0.5 * (2.9 + 3.0), 1e-12);
  // an item with 1-4 parameters of its own gives the 1-4 pair, also between two pseudo-atoms that switch theirs off
  EXPECT_EQ(forceField.pair14(off, eps0).type, VDWParameters::Type::LennardJones);
  EXPECT_NEAR(forceField.pair14(off, eps0).parameters.x * Units::EnergyToKelvin, 5.0, 1e-10);
  EXPECT_NEAR(forceField.pair14(eps0, off).parameters.y, 2.0, 1e-12);
}

// The orientation rows of a restart file are checked as those of a force-field file are: every parameter is a finite
// number. Only the cut-off of a switched row was looked at through its bits; the other checks were comparisons, which
// with -ffast-math say nothing of a NaN or an infinity, and most parameters had no check at all.
TEST(forcefield_reader_and_export_fixes, a_restart_with_an_orientation_parameter_that_is_not_finite_is_refused)
{
  const ForceField forceField = readForceField(R"({
  "PseudoAtoms": [
    {"name": "X", "framework": true, "element": "Mg", "mass": 24.3, "charge": 0.0},
    {"name": "CH4", "framework": false, "element": "C", "mass": 16.04246, "charge": 0.0}
  ],
  "SelfInteractions": [
    {"name": "X", "type": "lennard-jones", "parameters": [90.0, 3.1]},
    {"name": "CH4", "type": "lennard-jones", "parameters": [158.5, 3.72]}
  ],
  "MixingRule": "Lorentz-Berthelot",
  "TruncationMethod": "shifted",
  "TailCorrections": false,
  "CutOffVDW": 11.8,
  "FrameworkMoleculeAngularMorse": {"Terms": [{"names": ["X", "CH4", "X"],
      "parameters": [120, 2, 2.4, 1, -0.5, 25, 3, 2.3, 4, 5, -0.06, -0.7, 0.08, 3.25]}]}
})");
  ASSERT_EQ(forceField.orientationRows.size(), 1uz);
  ASSERT_NE(forceField.orientationRows[0].p[10], 0.0);
  ASSERT_NE(forceField.orientationRows[0].switchOn, 0.0);

  TemporaryDirectory directory;
  const std::filesystem::path file = directory.path() / "force-field.bin";
  const auto restore = [&](const ForceField& written)
  {
    {
      std::ofstream stream(file, std::ios::binary);
      Archive<std::ofstream> archive(stream);
      archive << written;
    }
    std::ifstream stream(file, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    ForceField restored;
    archive >> restored;
    return restored;
  };

  // the rows as they were read are restored
  EXPECT_EQ(restore(forceField).orientationRows, forceField.orientationRows);

  for (const std::uint64_t bits : {notANumberBits, plusInfinityBits, minusInfinityBits})
  {
    for (std::size_t i = 0; i < 13uz; ++i)
    {
      ForceField broken = forceField;
      broken.orientationRows[0].p[i] = fromBits(bits);
      EXPECT_THROW(restore(broken), std::runtime_error) << "parameter " << i << " with bits " << std::hex << bits;
    }
    ForceField broken = forceField;
    broken.orientationRows[0].switchOn = fromBits(bits);
    EXPECT_THROW(restore(broken), std::runtime_error) << "switch radius with bits " << std::hex << bits;
  }
}

// A CIF may name the type of a site by its label alone (the first part of the label is the type symbol when there
// is no _atom_site_type_symbol) and give the charges per atom type. The sites were then looked up under an empty
// type symbol, and every charge of the framework was left at zero.
TEST(forcefield_reader_and_export_fixes, charges_per_atom_type_are_taken_for_sites_that_give_a_label_only)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  constexpr std::string_view cell = R"(data_structure
_cell_length_a 10.0
_cell_length_b 11.0
_cell_length_c 12.0
)";
  constexpr std::string_view types = R"(loop_
_atom_type_symbol
_atom_type_partial_charge
Si 2.05
O -1.025
)";
  constexpr std::string_view sites = R"(loop_
_atom_site_label
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Si1 0.1 0.2 0.3
O1  0.4 0.5 0.6
O12 0.7 0.8 0.9
)";
  const auto charges = [&](const std::string& cif)
  {
    const auto parsed = CIFReader::readCIFString(cif, forceField, CIFReader::UseChargesFrom::CIF_File);
    std::vector<double> result;
    if (!parsed.has_value()) return result;
    for (const Atom& atom : std::get<2>(parsed.value())) result.push_back(atom.charge);
    return result;
  };

  // the types before the sites, and after them
  for (const std::string& cif : {std::format("{}{}{}", cell, types, sites), std::format("{}{}{}", cell, sites, types)})
  {
    const std::vector<double> read = charges(cif);
    ASSERT_EQ(read.size(), 3uz) << cif;
    EXPECT_NEAR(read[0], 2.05, 1.0e-12) << cif;
    EXPECT_NEAR(read[1], -1.025, 1.0e-12) << cif;
    EXPECT_NEAR(read[2], -1.025, 1.0e-12) << cif;
  }

  // a type that is named as the label is written goes before the type of the label without its digits
  {
    const std::vector<double> read = charges(std::format("{}{}O1 -0.9\n{}", cell, types, sites));
    ASSERT_EQ(read.size(), 3uz);
    EXPECT_NEAR(read[0], 2.05, 1.0e-12);
    EXPECT_NEAR(read[1], -0.9, 1.0e-12);
    EXPECT_NEAR(read[2], -1.025, 1.0e-12);
  }

  // A site that gives its type symbol is of that type, whatever its label names: the label is not looked at, also
  // not when the type has no charge in the file.
  {
    const std::vector<double> read = charges(std::format(R"({}{}loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
O1  Si 0.1 0.2 0.3
Si1 O  0.4 0.5 0.6
O2  Al 0.7 0.8 0.9
)",
                                                             cell, types));
    ASSERT_EQ(read.size(), 3uz);
    EXPECT_NEAR(read[0], 2.05, 1.0e-12);
    EXPECT_NEAR(read[1], -1.025, 1.0e-12);
    EXPECT_EQ(read[2], 0.0);
  }
}

// RASPA shifts a pair potential at the cut-off and adds its tail correction independently, and a force field can
// have both. LAMMPS takes one of the two: the script asked for both, and LAMMPS stopped on it before the first step.
// The shift is written, and the script and the warnings of the export say that the tail corrections are left out.
TEST(forcefield_reader_and_export_fixes, a_lammps_script_does_not_ask_for_tail_corrections_next_to_a_shift)
{
  constexpr std::string_view note = "the tail corrections of RASPA";

  LAMMPS::Topology topology{};
  topology.masses = {{"C", 12.0}};
  topology.pairs.push_back(LAMMPS::PairEntry{1, 1, LAMMPS::PairTerm{"lj/cut", "0.1 3.0"}, ""});
  topology.useCharge = false;

  // each of the two alone is written as it was, without a note
  topology.anyTail = true;
  {
    const std::string script = LAMMPS::writeInputScript(topology);
    EXPECT_NE(script.find("pair_modify mix arithmetic tail yes\n"), std::string::npos) << script;
    EXPECT_EQ(script.find(note), std::string::npos) << script;
  }
  topology.anyTail = false;
  topology.anyShift = topology.allShift = true;
  {
    const std::string script = LAMMPS::writeInputScript(topology);
    EXPECT_NE(script.find("pair_modify mix arithmetic shift yes\n"), std::string::npos) << script;
    EXPECT_EQ(script.find(note), std::string::npos) << script;
  }

  // both: the shift, and a note on the tail corrections
  topology.anyTail = true;
  {
    const std::string script = LAMMPS::writeInputScript(topology);
    EXPECT_FALSE(asksForTailAndShift(script)) << script;
    EXPECT_NE(script.find("pair_modify mix arithmetic shift yes\n"), std::string::npos) << script;
    EXPECT_NE(script.find(note), std::string::npos) << script;
  }

  // with listed 1-4 pairs that are not shifted: the line of the list does not bring the two together either
  topology.pairList.push_back("1 2 lj126 0.1 3.0 12");
  topology.listShift = false;
  {
    const std::string script = LAMMPS::writeInputScript(topology);
    EXPECT_FALSE(asksForTailAndShift(script)) << script;
    EXPECT_NE(script.find("pair_modify pair list shift no\n"), std::string::npos) << script;
  }

  // the export of a system with such a force field: the same script, and the note among its warnings
  {
    const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, true, false);
    const Component methane = Component::makeMethane(forceField, 0);
    const System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {methane}, {}, {2},
                        5);
    const LAMMPS::ExportFiles files = LAMMPS::exportSystem(
        system.components, system.atomData, system.atomTags, system.atomDynamics, system.moleculeData,
        system.simulationBox, system.forceField, system.numberOfIntegerMoleculesPerComponent, system.framework);
    EXPECT_FALSE(asksForTailAndShift(files.input)) << files.input;
    EXPECT_TRUE(std::ranges::any_of(commandLines(files.input), [](const std::string& line)
                                    { return line.starts_with("pair_modify") && line.contains("shift yes"); }))
        << files.input;
    EXPECT_NE(files.input.find(note), std::string::npos) << files.input;
    EXPECT_TRUE(anyContains(files.warnings, note));
  }
}

// The Cartesian positions are turned into fractional ones with the inverse cell of the box. The box is looked at
// before that: a degenerate cell, and an inverse cell that is not finite next to a cell that is, are refused as a
// box. The second was not refused at all: the positions made with it were taken for those of the atoms.
TEST(forcefield_reader_and_export_fixes, pacman_charges_refuse_a_box_before_its_inverse_cell_is_used)
{
  const ForceField forceField({{"C", true, 12.011, 0.0, 0.0, 6, false}}, {{10.0, 3.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  const std::vector<Atom> atoms{Atom(double3(1.0, 2.0, 3.0), 0.0, 1.0, 0, 0, 0, 0, 0),
                                Atom(double3(4.0, 5.0, 6.0), 0.0, 1.0, 1, 0, 0, 0, 0)};
  const auto messageOf = [&](const SimulationBox& box) -> std::string
  {
    std::vector<Atom> copy = atoms;
    try
    {
      PACMANCharge::computePACMANCharges(forceField, box, copy, PACMANCharge::Model::DDEC6);
    }
    catch (const std::runtime_error& error)
    {
      return error.what();
    }
    return "no exception";
  };

  EXPECT_TRUE(messageOf(SimulationBox(10.0, 10.0, 0.0)).contains("perpendicular widths"));

  for (const std::uint64_t bits : {notANumberBits, plusInfinityBits})
  {
    SimulationBox box(10.0, 10.0, 10.0);
    box.inverseCell.ax = fromBits(bits);
    EXPECT_TRUE(messageOf(box).contains("inverse cell")) << messageOf(box);
  }
}

// The whole-molecule reaction of serial Rx/CFC changes the scalings of molecules in place: the fractional molecules
// become whole and whole molecules of the other side become fractional. A molecule that is in its new place already
// (the only molecule of its component) is not moved, which is all that invalidated the cell list: a list that was
// current kept the old scalings. The move is called directly, as the driver settles the cell lists after it.
TEST(forcefield_reader_and_export_fixes, a_whole_molecule_reaction_in_place_keeps_the_cell_list_in_step)
{
  const ForceField forceField({{"A", false, 16.0, 0.0, 0.0, 6, false}, {"B", false, 16.0, 0.0, 0.0, 6, false}},
                              {{100.0, 3.5}, {100.0, 3.5}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0,
                              true, false, false);
  MCMoveProbabilities systemProbabilities;
  systemProbabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);
  const auto single = [&](const std::string& name, std::uint16_t type, std::uint8_t id)
  {
    Component component(forceField, name, 190.564, 4599200.0, 0.01142,
                        {Atom(double3(0.0, 0.0, 0.0), 0.0, 1.0, 0, type, id, false, false)}, {}, {}, 5, 21);
    component.lnPartitionFunction = 1.0;
    return component;
  };
  // A -> B, with the one molecule of A as the fractional molecule of the reactants and one whole molecule of B
  System system(forceField, SimulationBox(40.0, 40.0, 40.0), false, 300.0, 1e5, 1.0, {}, {single("A", 0, 0), single("B", 1, 1)},
                {}, {0, 1}, 5, systemProbabilities);
  Reaction added(0, {1, 0}, {0, 1});
  added.reactionMove = Move::Types::ReactionCFCMC;
  system.reactions.list.push_back(added);
  system.createReactionFractionalMolecules();
  Reaction& reaction = system.reactions.list.front();
  ASSERT_TRUE(reaction.fractionalSideIsReactants);
  ASSERT_EQ(system.numberOfMoleculesPerComponent[0], 1uz);
  ASSERT_EQ(system.numberOfIntegerMoleculesPerComponent[0], 0uz);
  ASSERT_EQ(system.numberOfMoleculesPerComponent[1], 1uz);
  ASSERT_EQ(system.numberOfIntegerMoleculesPerComponent[1], 1uz);

  // the two within the cut-off of one another, so that their scalings are in the energy
  system.spanOfMolecule(0, 0)[0].position = double3(10.0, 10.0, 10.0);
  system.spanOfMolecule(1, 0)[0].position = double3(14.0, 10.0, 10.0);
  // (a coupling at which the van der Waals interaction of the fractional molecule is scaled)
  reaction.currentLambda = 0.3;
  MC_Moves::ReactionCommon::setSerialReactionFractionalScaling(system, reaction, reaction.currentLambda);
  system.precomputeTotalRigidEnergy();
  system.runningEnergies = system.computeTotalEnergies();
  ASSERT_TRUE(system.cellList().enabled);
  ASSERT_TRUE(system.verifyCellList());
  const double fractionalScaling = system.spanOfMolecule(0, 0)[0].scalingVDW;
  ASSERT_LT(fractionalScaling, 1.0);
  ASSERT_EQ(system.spanOfMolecule(1, 0)[0].scalingVDW, 1.0);

  RandomNumber random(7);
  bool accepted = false;
  for (std::size_t attempt = 0; attempt < 100uz && !accepted; ++attempt)
  {
    accepted = MC_Moves::ReactionCommon::serialReactionMove(
                   random, system, reaction, Move::Types::ReactionCFCMC, false,
                   MC_Moves::ReactionCommon::SerialMoveKind::WholeMoleculeReaction)
                   .has_value();
  }
  ASSERT_TRUE(accepted);

  // A is whole and B is fractional, each where it was
  EXPECT_FALSE(reaction.fractionalSideIsReactants);
  EXPECT_EQ(system.numberOfIntegerMoleculesPerComponent[0], 1uz);
  EXPECT_EQ(system.numberOfIntegerMoleculesPerComponent[1], 0uz);
  EXPECT_EQ(system.spanOfMolecule(0, 0)[0].scalingVDW, 1.0);
  EXPECT_EQ(system.spanOfMolecule(1, 0)[0].scalingVDW, fractionalScaling);
  EXPECT_EQ(system.spanOfMolecule(0, 0)[0].position.x, 10.0);
  EXPECT_EQ(system.spanOfMolecule(1, 0)[0].position.x, 14.0);
  // and the cell list has the scalings of the atoms
  EXPECT_TRUE(system.verifyCellList());
}
