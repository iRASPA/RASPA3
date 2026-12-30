#include <gtest/gtest.h>

import std;

import atom;
import atom_dynamics;
import component;
import double3;
import forcefield;
import framework;
import json;
import lammps_io;
import lammps_reader;
import lammps_styles;
import lammps_topology;
import molecule;
import pseudo_atom;
import simulationbox;
import system;
import torsion_potential;
import units;
import vdwparameters;

// The export to LAMMPS of the 1-4 interactions that 'special_bonds' cannot carry, of the CVFF torsion, and what the
// reader of a LAMMPS deck takes from the atom style and from the group of 'fix shake'.

namespace
{
class TemporaryDirectory
{
 public:
  TemporaryDirectory()
  {
    static std::size_t counter{};
    path = std::filesystem::temp_directory_path() /
           std::format("raspa3-lammps-fixes-{}-{}", std::random_device{}(), counter++);
    std::filesystem::create_directories(path);
  }
  ~TemporaryDirectory()
  {
    std::error_code ignored;
    std::filesystem::remove_all(path, ignored);
  }
  std::filesystem::path path;
};

Component readComponent(const ForceField& forceField, const nlohmann::json& definition, const std::string& name)
{
  TemporaryDirectory directory;
  std::filesystem::path file = directory.path / (name + ".json");
  {
    std::ofstream stream(file);
    stream << definition.dump(2);
  }
  std::filesystem::path stem = file;
  stem.replace_extension();
  return Component(Component::Type::Adsorbate, 0, forceField, name, stem.string(), 5, 21);
}

// a chain of five atoms of the given types, with the 1-4 pairs 0-3 and 1-4
nlohmann::json chainDefinition(const std::array<std::string, 5>& types, double vdw14, double coulomb14)
{
  nlohmann::json definition = nlohmann::json::parse(R"({
    "CriticalTemperature": 500.0, "CriticalPressure": 4.0e6, "AcentricFactor": 0.3,
    "Connectivity": [[0, 1], [1, 2], [2, 3], [3, 4]],
    "Bonds": [
      [[0, 1], "HARMONIC", [301931.64, 1.54]],
      [[1, 2], "HARMONIC", [250000.0, 1.41]],
      [[2, 3], "HARMONIC", [250000.0, 1.41]],
      [[3, 4], "HARMONIC", [301931.64, 1.54]]
    ],
    "Bends": [
      [[0, 1, 2], "HARMONIC", [62500.0, 112.0]],
      [[1, 2, 3], "HARMONIC", [60400.0, 112.0]],
      [[2, 3, 4], "HARMONIC", [62500.0, 112.0]]
    ],
    "Torsions": [
      [[0, 1, 2, 3], "TRAPPE", [0.0, 355.03, -68.19, 791.32]],
      [[1, 2, 3, 4], "TRAPPE", [0.0, 355.03, -68.19, 791.32]]
    ]
  })");
  const std::array<std::array<double, 3>, 5> positions{
      {{0.0, 0.0, 0.0}, {1.5, 0.0, 0.0}, {2.2, 1.2, 0.0}, {3.7, 1.2, 0.0}, {4.4, 2.4, 0.3}}};
  definition["PseudoAtoms"] = nlohmann::json::array();
  for (std::size_t i = 0; i < 5; ++i)
  {
    definition["PseudoAtoms"].push_back(nlohmann::json::array({types[i], positions[i]}));
  }
  definition["Intra14VanDerWaalsScalingValue"] = vdw14;
  definition["Intra14ChargeChargeScalingValue"] = coulomb14;
  return definition;
}

// a bent molecule of three atoms: flexible, with bonds, and without a 1-4 pair
nlohmann::json bentDefinition(double vdw14, double coulomb14)
{
  nlohmann::json definition = nlohmann::json::parse(R"({
    "CriticalTemperature": 500.0, "CriticalPressure": 4.0e6, "AcentricFactor": 0.3,
    "PseudoAtoms": [["Cq", [0.0, 0.0, 0.0]], ["O", [1.0, 0.0, 0.0]], ["Cq", [1.3, 0.95, 0.0]]],
    "Connectivity": [[0, 1], [1, 2]],
    "Bonds": [
      [[0, 1], "HARMONIC", [301931.64, 1.0]],
      [[1, 2], "HARMONIC", [301931.64, 1.0]]
    ],
    "Bends": [
      [[0, 1, 2], "HARMONIC", [62500.0, 108.0]]
    ]
  })");
  definition["Intra14VanDerWaalsScalingValue"] = vdw14;
  definition["Intra14ChargeChargeScalingValue"] = coulomb14;
  return definition;
}

// "C" without a charge, "Cq" and "O" with one
ForceField chargedForceField(bool shifted = false)
{
  return ForceField({{"C", false, 12.0, 0.0, 0.0, 6, true},
                     {"Cq", false, 12.0, 0.25, 0.0, 6, true},
                     {"O", false, 16.0, -0.5, 0.0, 8, true}},
                    {{120.0, 3.4}, {110.0, 3.3}, {80.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0,
                    12.0, shifted, false, true);
}

// one molecule of every component, each in a place of its own
System systemOf(const ForceField& forceField, const std::vector<Component>& components)
{
  const SimulationBox box(40.0, 40.0, 40.0);
  System system(forceField, box, false, 300.0, 1e5, 1.0, {}, components, {},
                std::vector<std::size_t>(components.size(), 1uz), 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  std::size_t index = 0;
  for (std::size_t c = 0; c < components.size(); ++c)
  {
    const double3 offset(5.0 + 10.0 * static_cast<double>(c), 5.0, 5.0);
    for (std::size_t i = 0; i < components[c].atoms.size(); ++i)
    {
      atoms[index++].position = offset + components[c].atoms[i].position;
    }
  }
  return system;
}

LAMMPS::Topology topologyOf(const System& system)
{
  return LAMMPS::buildTopology(system.components, system.atomData, system.atomTags, system.atomDynamics,
                               system.moleculeData, system.simulationBox, system.forceField,
                               system.numberOfIntegerMoleculesPerComponent, system.framework);
}

LAMMPS::ExportFiles filesOf(const System& system)
{
  return LAMMPS::exportSystem(system.components, system.atomData, system.atomTags, system.atomDynamics,
                              system.moleculeData, system.simulationBox, system.forceField,
                              system.numberOfIntegerMoleculesPerComponent, system.framework);
}

bool anyContains(const std::vector<std::string>& lines, std::string_view text)
{
  return std::ranges::any_of(lines, [&](const std::string& line) { return line.contains(text); });
}

// the lines "i j lj126 epsilon sigma cutoff" of a pair list, as {i, j, epsilon, sigma, cutoff}
std::vector<std::array<double, 5>> listedPairs(const std::vector<std::string>& pairList)
{
  std::vector<std::array<double, 5>> result;
  for (const std::string& line : pairList)
  {
    std::istringstream stream(line);
    std::array<double, 5> pair{};
    std::string style;
    stream >> pair[0] >> pair[1] >> style >> pair[2] >> pair[3] >> pair[4];
    EXPECT_EQ(style, "lj126") << line;
    EXPECT_FALSE(stream.fail()) << line;
    result.push_back(pair);
  }
  return result;
}

// an uncharged force field of "C" and "O" whose 1-4 pairs of two "C" atoms have the given pair of their own
ForceField forceFieldWith14(const VDWParameters& carbon14)
{
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, true}, {"O", false, 16.0, 0.0, 0.0, 8, true}},
                        {{120.0, 3.4}, {80.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0,
                        false, false, false);
  forceField.setPair14SelfInteraction(0, carbon14);
  forceField.applyMixingRule();
  forceField.preComputeDerivedParameters();
  forceField.preComputePotentialShift();
  forceField.preComputeTailCorrection();
  return forceField;
}

// the chain C-C-O-C-C in that force field, with a 1-4 Van der Waals scaling of a half: its two 1-4 pairs are pairs
// of two "C" atoms
System chainWith14(const ForceField& forceField)
{
  const Component chain = readComponent(forceField, chainDefinition({"C", "C", "O", "C", "C"}, 0.5, 1.0), "chain");
  return systemOf(forceField, {chain});
}
}  // namespace

// The factors of 'special_bonds' are those of the 1-4 pairs they scale: the Van der Waals factor of a component
// that has 1-4 pairs, the Coulomb factor of one that has 1-4 pairs of two charges. They were taken from the first
// flexible component with a bond, whatever it had: next to an alkane without charges (Coulomb factor 0) or a bent
// molecule of three atoms (no 1-4 pair, both factors 0), a charged molecule with the factors 0.5 and 0.8333 was
// "different", the Van der Waals pairs went to the pair list and the script said 'coul 0.0 0.0 0': no 1-4 Coulomb
// interaction in LAMMPS for the one molecule that has them.
TEST(LAMMPS_SPECIAL_BONDS_AND_READER_FIXES, the_14_factors_are_those_of_the_components_that_have_such_pairs)
{
  const ForceField forceField = chargedForceField();
  const Component alkane =
      readComponent(forceField, chainDefinition({"C", "C", "C", "C", "C"}, 0.5, 0.0), "alkane");
  const Component bent = readComponent(forceField, bentDefinition(0.0, 0.0), "bent");
  const Component solute =
      readComponent(forceField, chainDefinition({"Cq", "C", "O", "Cq", "C"}, 0.5, 0.8333), "solute");
  ASSERT_FALSE(alkane.rigid);
  ASSERT_FALSE(bent.rigid);
  ASSERT_FALSE(solute.rigid);

  for (const std::vector<Component>& components :
       {std::vector<Component>{alkane, solute}, std::vector<Component>{bent, solute},
        std::vector<Component>{bent, alkane, solute}, std::vector<Component>{solute, alkane, bent}})
  {
    const System system = systemOf(forceField, components);
    const LAMMPS::Topology topology = topologyOf(system);
    const std::string first = components.front().name;
    EXPECT_TRUE(topology.special.present) << first;
    EXPECT_TRUE(topology.special.uniform) << first;
    EXPECT_DOUBLE_EQ(topology.special.vdw14, 0.5) << first;
    EXPECT_DOUBLE_EQ(topology.special.coul14, 0.8333) << first;
    EXPECT_TRUE(topology.pairList.empty()) << first;
    EXPECT_FALSE(anyContains(topology.warnings, "different 1-4 scalings")) << first;
    const LAMMPS::ExportFiles files = filesOf(system);
    EXPECT_NE(files.input.find("special_bonds lj 0.0 0.0 0.5 coul 0.0 0.0 0.8333"), std::string::npos) << files.input;
  }

  // a bent molecule alone: its factors scale nothing, and are written as they are
  {
    const System system = systemOf(forceField, {readComponent(forceField, bentDefinition(0.25, 0.75), "bent")});
    const LAMMPS::Topology topology = topologyOf(system);
    EXPECT_TRUE(topology.special.uniform);
    EXPECT_DOUBLE_EQ(topology.special.vdw14, 0.25);
    EXPECT_DOUBLE_EQ(topology.special.coul14, 0.75);
  }

  // two molecules that both have 1-4 pairs of two charges, with other Coulomb factors: one factor cannot be both
  {
    const Component other =
        readComponent(forceField, chainDefinition({"Cq", "C", "O", "Cq", "C"}, 0.5, 0.5), "other");
    const System system = systemOf(forceField, {solute, other});
    const LAMMPS::Topology topology = topologyOf(system);
    EXPECT_FALSE(topology.special.uniform);
    EXPECT_TRUE(anyContains(topology.warnings, "different 1-4 scalings"));
    // (the Van der Waals factor is the same for both and stays in 'special_bonds': the list is for pairs whose
    // Van der Waals factor cannot be written)
    EXPECT_DOUBLE_EQ(topology.special.vdw14, 0.5);
    EXPECT_TRUE(topology.pairList.empty());
    EXPECT_EQ(std::ranges::count_if(topology.warnings, [](const std::string& warning)
                                    { return warning.contains("different 1-4 scalings"); }),
              1);
  }

  // the same two molecules in a force field that does not use the charges: a Coulomb factor scales nothing there,
  // and two of them that differ are no difference
  {
    ForceField withoutCharges = chargedForceField();
    withoutCharges.useCharge = false;
    const Component first =
        readComponent(withoutCharges, chainDefinition({"Cq", "C", "O", "Cq", "C"}, 0.5, 0.8333), "solute");
    const Component second =
        readComponent(withoutCharges, chainDefinition({"Cq", "C", "O", "Cq", "C"}, 0.5, 0.5), "other");
    const System system = systemOf(withoutCharges, {first, second});
    const LAMMPS::Topology topology = topologyOf(system);
    std::string warnings;
    for (const std::string& warning : topology.warnings) warnings += warning + "\n";
    EXPECT_TRUE(topology.special.uniform) << warnings;
    EXPECT_FALSE(anyContains(topology.warnings, "different 1-4 scalings"));
    EXPECT_DOUBLE_EQ(topology.special.vdw14, 0.5);
    EXPECT_TRUE(topology.pairList.empty());
  }
}

// The 1-4 pairs that are listed are computed: 'pair_style list' is a sub-style of the pair style of the script,
// with its file, and 'pair_coeff * * list' sets it. The script only said in a note that the reader of it had to
// add the two; run as written, with 'special_bonds lj 0.0 0.0 0', it had no 1-4 Van der Waals interaction.
TEST(LAMMPS_SPECIAL_BONDS_AND_READER_FIXES, the_listed_14_pairs_are_part_of_the_pair_style)
{
  // without charges: the Lennard-Jones style and the list
  {
    const ForceField forceField = forceFieldWith14(VDWParameters(60.0, 3.2));
    const System system = chainWith14(forceField);
    const LAMMPS::ExportFiles files = filesOf(system);
    ASSERT_FALSE(files.pairList.empty());
    EXPECT_NE(files.input.find("pair_style hybrid/overlay lj/cut 12 list raspa.pairs 12\n"), std::string::npos)
        << files.input;
    EXPECT_NE(files.input.find("special_bonds lj 0.0 0.0 0 "), std::string::npos) << files.input;
    EXPECT_NE(files.input.find("pair_coeff 1 1 lj/cut "), std::string::npos) << files.input;
    EXPECT_NE(files.input.find("pair_coeff * * list\n"), std::string::npos) << files.input;
    // (under hybrid/overlay every coefficient line names its sub-style: they are in the script)
    EXPECT_EQ(files.data.find("PairIJ Coeffs"), std::string::npos);
    EXPECT_EQ(files.input.find("add 'list"), std::string::npos) << files.input;
    // (nothing is shifted here, so nothing is said of the shift of the list)
    EXPECT_EQ(files.input.find("pair_modify pair list"), std::string::npos) << files.input;
  }

  // with charges and shifted pairs, two chains of different 1-4 scalings: the Coulomb style, the Lennard-Jones
  // style and the list, whose pairs are shifted with the others (an intramolecular pair of RASPA is the pair of the
  // force field, shift included, times its scaling)
  {
    const ForceField forceField = chargedForceField(true);
    const Component half = readComponent(forceField, chainDefinition({"Cq", "C", "O", "Cq", "C"}, 0.5, 0.5), "half");
    const Component full = readComponent(forceField, chainDefinition({"Cq", "C", "O", "Cq", "C"}, 1.0, 0.5), "full");
    const System system = systemOf(forceField, {half, full});
    const LAMMPS::ExportFiles files = filesOf(system);
    ASSERT_FALSE(files.pairList.empty());
    EXPECT_NE(files.input.find("pair_style hybrid/overlay coul/long 12 lj/cut 12 list raspa.pairs 12\n"),
              std::string::npos)
        << files.input;
    EXPECT_NE(files.input.find("pair_coeff * * coul/long\n"), std::string::npos) << files.input;
    EXPECT_NE(files.input.find("pair_coeff * * list\n"), std::string::npos) << files.input;
    EXPECT_NE(files.input.find(" shift yes\n"), std::string::npos) << files.input;
    EXPECT_EQ(files.input.find("pair_modify pair list"), std::string::npos) << files.input;
    EXPECT_EQ(files.data.find("PairIJ Coeffs"), std::string::npos);

    // The reader takes the script as it is written: the file of the list is no sub-style and its cut-off none of
    // the pairs, a line on the shift of the list alone (which the scripts of before carry) does not undo the shift
    // of the pairs, and the pairs of the list, which are not read, are named once (not as a wildcard that is not
    // expanded).
    TemporaryDirectory directory;
    const std::filesystem::path dataPath = directory.path / "raspa.data";
    const std::filesystem::path inputPath = directory.path / "raspa.in";
    std::ofstream(dataPath) << files.data;
    std::ofstream(inputPath) << files.input << "pair_modify pair list shift no\n";
    std::ofstream(directory.path / "raspa.pairs") << files.pairList;
    const LAMMPS::ReadResult read = LAMMPS::readDataFile(dataPath, inputPath);
    EXPECT_EQ(read.positions.size(), 10uz);
    EXPECT_NEAR(read.forceField["CutOffVDW"].get<double>(), 12.0, 1e-9);
    EXPECT_NEAR(read.forceField["CutOffCoulomb"].get<double>(), 12.0, 1e-9);
    EXPECT_EQ(read.forceField["TruncationMethod"], "shifted");
    EXPECT_TRUE(anyContains(read.warnings, "the pairs of 'pair_style list' are not read"));
    EXPECT_FALSE(anyContains(read.warnings, "wildcard"));
  }
}

// What 'pair_style list' has for a Van der Waals pair is 'lj126', 4 eps [(sigma/r)^12 - (sigma/r)^6]. The 12-6 form
// A/r^12 - B/r^6 is that function, and the force-switched form is it plus a constant below the distance where the
// switching starts: both were dropped with every other form that is not plain (or potential-switched)
// Lennard-Jones, so that a force field with the CHARMM force switch, whose 1-4 pairs have parameters of their own
// and are always listed, had no 1-4 Van der Waals interaction in LAMMPS. A shifted-force pair has a constant force
// on top, which the list has no form for: it is still left out, and the warning names the form.
TEST(LAMMPS_SPECIAL_BONDS_AND_READER_FIXES, the_12_6_and_force_switched_14_pairs_are_listed_as_lj126)
{
  const double epsilon = 60.0;
  const double sigma = 3.2;

  // plain Lennard-Jones 1-4 pairs: the reference
  const ForceField plain = forceFieldWith14(VDWParameters(epsilon, sigma));
  const std::vector<std::array<double, 5>> reference = listedPairs(topologyOf(chainWith14(plain)).pairList);
  ASSERT_EQ(reference.size(), 2uz);
  EXPECT_DOUBLE_EQ(reference[0][0], 1.0);
  EXPECT_DOUBLE_EQ(reference[0][1], 4.0);
  EXPECT_DOUBLE_EQ(reference[1][0], 2.0);
  EXPECT_DOUBLE_EQ(reference[1][1], 5.0);
  // (the 1-4 scaling of a half times the epsilon of the 1-4 pair)
  const double listedEpsilon = 0.5 * plain.pair(0, 0, true).parameters.x * Units::EnergyToKCalPerMol;
  EXPECT_NEAR(reference[0][2], listedEpsilon, 1e-8 * listedEpsilon);
  EXPECT_NEAR(reference[0][3], sigma, 1e-9);
  EXPECT_NEAR(reference[0][4], 12.0, 1e-9);

  // the same pair as A / r^12 - B / r^6
  {
    const double sigma6 = std::pow(sigma, 6);
    const ForceField forceField = forceFieldWith14(VDWParameters(
        VDWParameters::Type::Potential12_6,
        std::vector<double>{4.0 * epsilon * sigma6 * sigma6, 4.0 * epsilon * sigma6}));
    ASSERT_EQ(forceField.pair(0, 0, true).type, VDWParameters::Type::Potential12_6);
    const LAMMPS::Topology topology = topologyOf(chainWith14(forceField));
    const std::vector<std::array<double, 5>> pairs = listedPairs(topology.pairList);
    ASSERT_EQ(pairs.size(), 2uz);
    for (std::size_t i = 0; i < 2; ++i)
    {
      EXPECT_NEAR(pairs[i][2], reference[i][2], 1e-8 * reference[i][2]);
      EXPECT_NEAR(pairs[i][3], reference[i][3], 1e-8);
    }
    EXPECT_FALSE(anyContains(topology.warnings, "dropped"));
  }

  // the force switch: the same lines, and the constant of the two pairs in a warning
  {
    ForceField forceField = forceFieldWith14(VDWParameters(epsilon, sigma));
    forceField.setTruncationMethod(ForceField::TruncationMethod::ForceSwitched, 9.0);
    const VDWParameters& pair14 = forceField.pair(0, 0, true);
    ASSERT_EQ(pair14.type, VDWParameters::Type::LennardJonesForceSwitched);
    const LAMMPS::Topology topology = topologyOf(chainWith14(forceField));
    const std::vector<std::array<double, 5>> pairs = listedPairs(topology.pairList);
    ASSERT_EQ(pairs.size(), 2uz);
    for (std::size_t i = 0; i < 2; ++i)
    {
      EXPECT_NEAR(pairs[i][2], reference[i][2], 1e-8 * reference[i][2]);
      EXPECT_NEAR(pairs[i][3], reference[i][3], 1e-8);
    }
    EXPECT_FALSE(anyContains(topology.warnings, "dropped"));

    // what the pair of RASPA is above the Lennard-Jones pair, at a distance below the start of the switching
    const double rr = 4.0 * 4.0;
    const double s6 = std::pow(sigma * sigma / rr, 3);
    const double constant =
        pair14.potentialEnergyAtFullCoupling(rr) - 4.0 * pair14.parameters.x * (s6 * s6 - s6);
    const double expected = 2.0 * 0.5 * constant * Units::EnergyToKCalPerMol;
    const auto warning = std::ranges::find_if(topology.warnings, [](const std::string& text)
                                              { return text.contains("force-switched 1-4 pairs are listed"); });
    ASSERT_NE(warning, topology.warnings.end());
    EXPECT_TRUE(warning->starts_with("2 force-switched")) << *warning;
    EXPECT_TRUE(warning->contains("closer than 9 A")) << *warning;
    const std::size_t from = warning->find("RASPA is ");
    ASSERT_NE(from, std::string::npos) << *warning;
    const double reported = std::stod(warning->substr(from + 9));
    EXPECT_NEAR(reported, expected, 1e-6 * std::abs(expected)) << *warning;
    EXPECT_NE(expected, 0.0);
  }

  // the shifted-force form: no line, and a warning that says of which form the pairs are
  {
    const ForceField forceField =
        forceFieldWith14(VDWParameters(epsilon, sigma, VDWParameters::Type::LennardJonesShiftedForce));
    ASSERT_EQ(forceField.pair(0, 0, true).type, VDWParameters::Type::LennardJonesShiftedForce);
    const LAMMPS::Topology topology = topologyOf(chainWith14(forceField));
    EXPECT_TRUE(topology.pairList.empty());
    EXPECT_EQ(std::ranges::count_if(topology.warnings,
                                    [](const std::string& warning)
                                    {
                                      return warning.contains("Lennard-Jones shifted-force") &&
                                             warning.contains("no form in pair_style list");
                                    }),
              1);
  }
}

// A CVFF torsion, p0 (1 + cos(p1 phi - p2)), is 'dihedral_style charmm' for an integer multiplicity that is not
// negative and a phase of a whole number of degrees. A negative multiplicity was written as it is, which LAMMPS
// refuses: the cosine is even, so the term is the one with both signs turned. And a multiplicity or phase that is
// no integer was rounded to one, another function, with a note at the coefficients alone: it is tabulated.
TEST(LAMMPS_SPECIAL_BONDS_AND_READER_FIXES, a_cvff_torsion_that_charmm_cannot_take_is_turned_or_tabulated)
{
  const double degrees = std::numbers::pi / 180.0;
  const auto numbersOf = [](const std::string& text)
  {
    std::vector<double> values;
    std::istringstream stream(text);
    for (double value{}; stream >> value;) values.push_back(value);
    return values;
  };

  {
    const TorsionPotential torsion({0, 1, 2, 3}, TorsionType::CVFF, {800.0, -3.0, 60.0});
    const LAMMPS::Term term = LAMMPS::torsionTerm(torsion);
    ASSERT_EQ(term.style, "charmm");
    EXPECT_TRUE(term.exact) << term.note;
    const std::vector<double> c = numbersOf(term.coefficients);
    ASSERT_EQ(c.size(), 4uz) << term.coefficients;
    EXPECT_DOUBLE_EQ(c[1], 3.0);
    EXPECT_DOUBLE_EQ(c[2], -60.0);
    EXPECT_DOUBLE_EQ(c[3], 0.0);
    // K [1 + cos(n phi - d)] of the line is the term of RASPA, at any angle
    for (const double phi : {-2.5, -0.4, 0.0, 0.9, 2.1, 3.0})
    {
      const double ofRaspa = 1.0 + std::cos(torsion.parameters[1] * phi - torsion.parameters[2]);
      const double ofLammps = 1.0 + std::cos(c[1] * phi - c[2] * degrees);
      EXPECT_NEAR(ofLammps, ofRaspa, 1e-12) << phi;
    }
  }
  // (what is an integer is written as before)
  {
    const LAMMPS::Term term = LAMMPS::torsionTerm(TorsionPotential({0, 1, 2, 3}, TorsionType::CVFF, {800.0, 2.0, 180.0}));
    ASSERT_EQ(term.style, "charmm");
    const std::vector<double> c = numbersOf(term.coefficients);
    ASSERT_EQ(c.size(), 4uz);
    EXPECT_DOUBLE_EQ(c[1], 2.0);
    EXPECT_DOUBLE_EQ(c[2], 180.0);
  }
  for (const std::array<double, 2> multiplicityAndPhase :
       {std::array<double, 2>{2.5, 0.0}, std::array<double, 2>{3.0, 22.5}, std::array<double, 2>{-1.5, 30.25}})
  {
    const LAMMPS::Term term = LAMMPS::torsionTerm(
        TorsionPotential({0, 1, 2, 3}, TorsionType::CVFF, {800.0, multiplicityAndPhase[0], multiplicityAndPhase[1]}));
    EXPECT_EQ(term.style, "table") << multiplicityAndPhase[0] << " " << multiplicityAndPhase[1];
    EXPECT_TRUE(term.exact);
    EXPECT_TRUE(term.note.contains("tabulated")) << term.note;
  }
}

namespace
{
const std::string_view atomicData = R"(LAMMPS data file

2 atoms
1 atom types

0.0 20.0 xlo xhi
0.0 20.0 ylo yhi
0.0 20.0 zlo zhi

Masses

1 39.948

Pair Coeffs # lj/cut

1 0.238 3.4

)";

LAMMPS::ReadResult readAtoms(const std::string& atomsSection, const std::string& atomStyleLine)
{
  TemporaryDirectory directory;
  const std::filesystem::path dataPath = directory.path / "atoms.data";
  const std::filesystem::path inputPath = directory.path / "atoms.in";
  std::ofstream(dataPath) << atomicData << atomsSection;
  std::ofstream(inputPath) << "units real\n" << atomStyleLine << "pair_style lj/cut 9.0\nread_data atoms.data\n";
  return LAMMPS::readDataFile(dataPath, inputPath);
}
}  // namespace

// The columns of an atom line are those of the atom style, and the reader has them for six styles. Every other
// style was read as 'atomic': a diameter and a density of 'sphere' as the first two coordinates, the molecule and
// charge of a hybrid style not at all, without a word. Such a deck is refused, by the style of the comment after
// 'Atoms' and by that of the script alike; a style with the suffix of an accelerator is the style without it, and a
// comment that names no style (the columns, say) leaves the style to the script, which is said.
TEST(LAMMPS_SPECIAL_BONDS_AND_READER_FIXES, an_atom_style_that_is_not_read_is_refused)
{
  // id type diameter density x y z
  const std::string sphere = "1 1 3.4 1.0 5.0 6.0 7.0\n2 1 3.4 1.0 9.0 6.0 7.0\n";
  EXPECT_THROW(readAtoms("Atoms # sphere\n\n" + sphere, ""), std::runtime_error);
  EXPECT_THROW(readAtoms("Atoms\n\n" + sphere, "atom_style sphere\n"), std::runtime_error);
  EXPECT_THROW(readAtoms("Atoms\n\n" + sphere, "atom_style hybrid full sphere\n"), std::runtime_error);
  EXPECT_THROW(readAtoms("Atoms # dipole\n\n1 1 0.0 5.0 6.0 7.0 1.0 0.0 0.0\n2 1 0.0 9.0 6.0 7.0 1.0 0.0 0.0\n", ""),
               std::runtime_error);
  try
  {
    readAtoms("Atoms # ellipsoid\n\n1 1 0 1.0 5.0 6.0 7.0\n2 1 0 1.0 9.0 6.0 7.0\n", "");
    ADD_FAILURE() << "an Atoms section of the style 'ellipsoid' was read";
  }
  catch (const std::runtime_error& error)
  {
    EXPECT_TRUE(std::string_view(error.what()).contains("atom_style 'ellipsoid' is not read")) << error.what();
  }

  // the styles that are read, with the suffix of an accelerator or without
  const std::string atomic = "1 1 5.0 6.0 7.0\n2 1 9.0 6.0 7.0\n";
  const std::string charge = "1 1 0.0 5.0 6.0 7.0\n2 1 0.0 9.0 6.0 7.0\n";
  for (const auto& [section, style] :
       {std::pair<std::string, std::string>{"Atoms # atomic\n\n" + atomic, ""},
        std::pair<std::string, std::string>{"Atoms # atomic/kk\n\n" + atomic, ""},
        std::pair<std::string, std::string>{"Atoms\n\n" + atomic, "atom_style atomic\n"},
        std::pair<std::string, std::string>{"Atoms # charge\n\n" + charge, ""},
        std::pair<std::string, std::string>{"Atoms\n\n" + charge, "atom_style charge/omp\n"}})
  {
    const LAMMPS::ReadResult result = readAtoms(section, style);
    ASSERT_EQ(result.positions.size(), 2uz) << section << style;
    EXPECT_NEAR(result.positions[0][0], 5.0, 1e-12) << section << style;
    EXPECT_NEAR(result.positions[1][0], 9.0, 1e-12) << section << style;
    EXPECT_NEAR(result.positions[1][2], 7.0, 1e-12) << section << style;
    EXPECT_FALSE(anyContains(result.warnings, "after 'Atoms'")) << section << style;
  }

  {
    const LAMMPS::ReadResult result = readAtoms("Atoms # id type x y z\n\n" + atomic, "atom_style atomic\n");
    ASSERT_EQ(result.positions.size(), 2uz);
    EXPECT_NEAR(result.positions[1][0], 9.0, 1e-12);
    EXPECT_TRUE(anyContains(result.warnings, "names no atom style that is read"));
    // (without a style in the script there is none to read the lines by)
    EXPECT_THROW(readAtoms("Atoms # id type x y z\n\n" + atomic, ""), std::runtime_error);
  }
}

// 'fix ID group shake' holds the listed bond and angle types in the molecules of its group. The group was not
// looked at, and the groups of a deck are not read: the constraints are those of every molecule with such a bond,
// which is said, as for a thermostat or an integrator on a group (it was passed over without a word).
TEST(LAMMPS_SPECIAL_BONDS_AND_READER_FIXES, the_group_of_fix_shake_is_reported_when_it_is_not_all)
{
  const std::string data = R"(LAMMPS data file

3 atoms
2 bonds
1 angles
2 atom types
1 bond types
1 angle types

0.0 20.0 xlo xhi
0.0 20.0 ylo yhi
0.0 20.0 zlo zhi

Masses

1 15.9994
2 1.008

Pair Coeffs # lj/cut

1 0.15 3.15
2 0.0 1.0

Bond Coeffs # harmonic

1 450.0 0.9572

Angle Coeffs # harmonic

1 55.0 104.52

Atoms # molecular

1 1 1 5.0 5.0 5.0
2 1 2 6.0 5.0 5.0
3 1 2 4.7 5.95 5.0

Bonds

1 1 1 2
2 1 1 3

Angles

1 1 2 1 3
)";
  const auto read = [&](const std::string& fix)
  {
    TemporaryDirectory directory;
    const std::filesystem::path dataPath = directory.path / "shake.data";
    const std::filesystem::path inputPath = directory.path / "shake.in";
    std::ofstream(dataPath) << data;
    std::ofstream(inputPath) << "units real\natom_style molecular\npair_style lj/cut 9.0\nbond_style harmonic\n"
                                "angle_style harmonic\nread_data shake.data\n"
                             << fix << "\n";
    return LAMMPS::readDataFile(dataPath, inputPath);
  };
  const auto fixedBonds = [](const LAMMPS::ReadResult& result)
  {
    std::size_t count{};
    for (const nlohmann::json& bond : result.components.at(0).definition["Bonds"])
    {
      if (bond[1] == "FIXED") ++count;
    }
    return count;
  };

  for (const std::string style : {"shake", "rattle"})
  {
    const LAMMPS::ReadResult onAll = read(std::format("fix constraints all {} 1.0e-6 50 0 b 1 a 1", style));
    EXPECT_EQ(fixedBonds(onAll), 2uz);
    EXPECT_FALSE(anyContains(onAll.warnings, "acts on group")) << style;

    const LAMMPS::ReadResult onGroup = read(std::format("fix constraints water {} 1.0e-6 50 0 b 1 a 1", style));
    // (the constraints are read as before)
    EXPECT_EQ(fixedBonds(onGroup), 2uz);
    EXPECT_TRUE(anyContains(onGroup.warnings, std::format("fix {} acts on group 'water'", style))) << style;
  }
}

// An improper torsion of the CVFF form is written as 'improper_style cvff', K [1 + d cos(n phi)], from its cosine
// series. A negative multiplicity is the term of the positive one (the cosine is even), which the torsion of the
// same form is written as; for the improper it was no series, and the term had no LAMMPS equivalent.
TEST(LAMMPS_SPECIAL_BONDS_AND_READER_FIXES, a_cvff_improper_with_a_negative_multiplicity_is_that_of_the_positive_one)
{
  const auto numbersOf = [](const std::string& text)
  {
    std::vector<double> values;
    std::istringstream stream(text);
    for (double value{}; stream >> value;) values.push_back(value);
    return values;
  };
  for (const double phase : {0.0, 180.0})
  {
    const std::vector<LAMMPS::Term> turned =
        LAMMPS::improperTorsionTerms(TorsionPotential({0, 1, 2, 3}, TorsionType::CVFF, {800.0, -2.0, phase}));
    const std::vector<LAMMPS::Term> plain =
        LAMMPS::improperTorsionTerms(TorsionPotential({0, 1, 2, 3}, TorsionType::CVFF, {800.0, 2.0, phase}));
    ASSERT_EQ(turned.size(), 1uz) << phase;
    ASSERT_EQ(plain.size(), 1uz) << phase;
    EXPECT_EQ(turned.front().style, "cvff") << phase << " " << turned.front().note;
    EXPECT_EQ(turned.front().coefficients, plain.front().coefficients) << phase;
    const std::vector<double> c = numbersOf(turned.front().coefficients);
    ASSERT_EQ(c.size(), 3uz) << turned.front().coefficients;
    EXPECT_GT(c[0], 0.0);
    EXPECT_DOUBLE_EQ(c[1], phase == 0.0 ? 1.0 : -1.0);
    EXPECT_DOUBLE_EQ(c[2], 2.0);
  }
  // (a multiplicity that is no integer is no cosine series, as before)
  const std::vector<LAMMPS::Term> none =
      LAMMPS::improperTorsionTerms(TorsionPotential({0, 1, 2, 3}, TorsionType::CVFF, {800.0, -2.5, 0.0}));
  ASSERT_EQ(none.size(), 1uz);
  EXPECT_NE(none.front().style, "cvff");
}

// A component of which no molecule is exported has no pair in LAMMPS, and its 1-4 factors are no statement about
// those of the system. It was analysed with the others: next to a component with other factors the 1-4 scaling was
// "not uniform", special_bonds lj was set to nought and every 1-4 pair of the molecules that are there was moved
// into a pair list, for a component that the data file does not hold.
TEST(LAMMPS_SPECIAL_BONDS_AND_READER_FIXES, a_component_without_molecules_does_not_decide_the_14_factors)
{
  const ForceField forceField = chargedForceField();
  const Component chain = readComponent(forceField, chainDefinition({"C", "C", "O", "C", "C"}, 0.5, 1.0), "chain");
  const Component absent = readComponent(forceField, chainDefinition({"C", "C", "O", "C", "C"}, 1.0, 1.0), "absent");

  const auto systemWith = [&](std::size_t moleculesOfTheSecond)
  {
    System system(forceField, SimulationBox(40.0, 40.0, 40.0), false, 300.0, 1e5, 1.0, {}, {chain, absent}, {},
                  {1uz, moleculesOfTheSecond}, 5);
    std::span<Atom> atoms = system.spanOfMoleculeAtoms();
    for (std::size_t index = 0; index < atoms.size(); ++index)
    {
      atoms[index].position = double3(5.0 + 10.0 * static_cast<double>(index / 5), 5.0, 5.0) +
                              chain.atoms[index % 5].position;
    }
    return system;
  };

  // (with a molecule of both the two factors differ, and the pairs are listed)
  {
    const LAMMPS::Topology both = topologyOf(systemWith(1));
    EXPECT_FALSE(both.pairList.empty());
    EXPECT_DOUBLE_EQ(both.special.vdw14, 0.0);
  }

  const LAMMPS::Topology topology = topologyOf(systemWith(0));
  ASSERT_TRUE(topology.special.present);
  EXPECT_TRUE(topology.special.uniform);
  EXPECT_DOUBLE_EQ(topology.special.vdw14, 0.5);
  EXPECT_TRUE(topology.pairList.empty());
  EXPECT_FALSE(anyContains(topology.warnings, "absent"));
}
