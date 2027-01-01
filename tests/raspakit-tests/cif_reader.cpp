#include <gtest/gtest.h>

import std;

import atom;
import cif_reader;
import forcefield;
import framework;
import simulationbox;

namespace
{

// IZA-style: tetrahedral sites labelled T1, T2 with _atom_site_type_symbol Si.
constexpr std::string_view kIzaTSitesCif = R"(
data_test
_cell_length_a 10.0
_cell_length_b 10.0
_cell_length_c 10.0
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
_symmetry_space_group_name_H-M 'P 1'
_symmetry_Int_Tables_number 1
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
T1 Si 0.1 0.2 0.3
O1 O  0.4 0.5 0.6
)";

}  // namespace

TEST(cif_reader, iza_tetrahedral_site_labels_map_to_the_type_symbol)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  const auto cif = CIFReader::readCIFString(std::string(kIzaTSitesCif), forceField,
                                              CIFReader::UseChargesFrom::CIF_File);
  ASSERT_TRUE(cif.has_value());

  auto [simulationBox, spaceGroupHallNumber, definedAtoms, unitCellAtoms] = cif.value();
  ASSERT_EQ(definedAtoms.size(), 2);

  std::optional<std::size_t> silicon = forceField.findPseudoAtom("Si");
  std::optional<std::size_t> oxygen = forceField.findPseudoAtom("O");
  ASSERT_TRUE(silicon.has_value());
  ASSERT_TRUE(oxygen.has_value());

  EXPECT_EQ(static_cast<std::size_t>(definedAtoms[0].type), silicon.value());
  EXPECT_EQ(static_cast<std::size_t>(definedAtoms[1].type), oxygen.value());

  Framework framework(forceField, "test", simulationBox, spaceGroupHallNumber, definedAtoms, unitCellAtoms,
                      {1, 1, 1});
  EXPECT_EQ(framework.unitCellAtoms.size(), 2);
}

TEST(cif_reader, site_label_is_used_when_the_type_symbol_is_not_a_pseudo_atom)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  constexpr std::string_view cif = R"(
data_test
_cell_length_a 10.0
_cell_length_b 10.0
_cell_length_c 10.0
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Si1 Xx 0.0 0.0 0.0
)";

  const auto parsed = CIFReader::readCIFString(std::string(cif), forceField, CIFReader::UseChargesFrom::CIF_File);
  ASSERT_TRUE(parsed.has_value());
  auto [simulationBox, spaceGroupHallNumber, definedAtoms, unitCellAtoms] = parsed.value();
  ASSERT_EQ(definedAtoms.size(), 1);
  EXPECT_EQ(static_cast<std::size_t>(definedAtoms[0].type), forceField.findPseudoAtom("Si").value());
}

// A cell angle the file does not give ('?' or '.', the placeholders of a CIF) stays at 90 degrees and one in quotes
// is the number it holds: both were read as zero degrees, a cell without volume. Angles that span no cell are
// refused.
TEST(cif_reader, placeholder_and_quoted_cell_angles)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  const auto cifWithAngles = [](std::string_view alpha, std::string_view beta, std::string_view gamma)
  {
    return std::format(R"(
data_test
_cell_length_a 10.0
_cell_length_b 11.0
_cell_length_c 12.0
_cell_angle_alpha {}
_cell_angle_beta {}
_cell_angle_gamma {}
_symmetry_space_group_name_H-M 'P 1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Si1 Si 0.0 0.0 0.0
)",
                       alpha, beta, gamma);
  };

  const auto parsed =
      CIFReader::readCIFString(cifWithAngles("?", ".", "'120.0'"), forceField, CIFReader::UseChargesFrom::CIF_File);
  ASSERT_TRUE(parsed.has_value());
  const SimulationBox& box = std::get<0>(parsed.value());
  EXPECT_NEAR(box.angleAlpha, std::numbers::pi / 2.0, 1e-12);
  EXPECT_NEAR(box.angleBeta, std::numbers::pi / 2.0, 1e-12);
  EXPECT_NEAR(box.angleGamma, 2.0 * std::numbers::pi / 3.0, 1e-12);
  EXPECT_NEAR(box.volume, 10.0 * 11.0 * 12.0 * std::sin(2.0 * std::numbers::pi / 3.0), 1e-9);

  EXPECT_FALSE(CIFReader::readCIFString(cifWithAngles("90.0", "90.0", "0.0"), forceField,
                                        CIFReader::UseChargesFrom::CIF_File)
                   .has_value());
}

TEST(cif_reader, unknown_type_symbol_is_invalid_force_field)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  constexpr std::string_view cif = R"(
data_test
_cell_length_a 10.0
_cell_length_b 10.0
_cell_length_c 10.0
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Zz1 Zz 0.0 0.0 0.0
)";

  const auto parsed = CIFReader::readCIFString(std::string(cif), forceField, CIFReader::UseChargesFrom::CIF_File);
  ASSERT_FALSE(parsed.has_value());
  EXPECT_EQ(parsed.error(), CIFReader::ParseError::invalidForceField);
}

TEST(cif_reader, type_symbol_oxidation_states_in_either_notation_and_case_strip_to_the_element)
{
  // a force field with the elements and one pseudo-atom named after a full type symbol
  const ForceField forceField({{"Na", true, 22.99, 1.0, 0.0, 11, false},
                               {"Cl", true, 35.45, -1.0, 0.0, 17, false},
                               {"Zn", true, 65.38, 2.0, 0.0, 30, false},
                               {"Fe", true, 55.85, 3.0, 0.0, 26, false},
                               {"O", true, 15.999, -2.0, 0.0, 8, false},
                               {"O2-", true, 15.999, -2.0, 0.0, 8, false}},
                              {{10.0, 3.0}, {10.0, 3.0}, {10.0, 3.0}, {10.0, 3.0}, {10.0, 3.0}, {10.0, 3.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, true, false);
  constexpr std::string_view cif = R"(
data_test
_cell_length_a 10.0
_cell_length_b 10.0
_cell_length_c 10.0
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Na1 Na+  0.0 0.0 0.0
Cl1 Cl-  0.1 0.0 0.0
Zn1 Zn+2 0.2 0.0 0.0
Fe1 Fe3+ 0.3 0.0 0.0
X1  O-2  0.4 0.0 0.0
X2  O2-  0.5 0.0 0.0
X3  ZN   0.6 0.0 0.0
X4  cl   0.7 0.0 0.0
X5  O2   0.8 0.0 0.0
)";

  const auto parsed = CIFReader::readCIFString(std::string(cif), forceField, CIFReader::UseChargesFrom::PseudoAtoms);
  ASSERT_TRUE(parsed.has_value());
  auto [simulationBox, spaceGroupHallNumber, definedAtoms, unitCellAtoms] = parsed.value();
  ASSERT_EQ(definedAtoms.size(), 9);

  const std::vector<std::string> expected{"Na", "Cl", "Zn", "Fe", "O", "O2-", "Zn", "Cl", "O"};
  for (std::size_t i = 0; i < expected.size(); ++i)
  {
    EXPECT_EQ(static_cast<std::size_t>(definedAtoms[i].type), forceField.findPseudoAtom(expected[i]).value())
        << "site " << i << " should be " << expected[i];
  }
}

// A file that names its space group 'unknown', lists its operations under the current IUCr tag with a comment among
// the loop tags, quotes operations that contain spaces, and quotes an atom label. The name 'unknown' matched the
// placeholder entry of the space-group table, which has no operations and expanded every atom to none; the comment
// ended the loop header; and the words of a quoted value were read as values of their own.
TEST(cif_reader, unknown_space_group_quoted_operations_and_modern_tags)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  constexpr std::string_view cif = R"(
data_test
_cell_length_a 10.0
_cell_length_b 10.0
_cell_length_c 10.0
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
_symmetry_space_group_name_H-M 'unknown'
loop_
_space_group_symop_id
# the operations of P -1, quoted, with spaces
_space_group_symop_operation_xyz
1 'x, y, z'
2 '-x, -y, -z'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
'Si 1' Si 0.1 0.2 0.3
O1 O  0.4 0.5 0.6
)";
  const auto read = CIFReader::readCIFString(std::string(cif), forceField, CIFReader::UseChargesFrom::CIF_File);
  ASSERT_TRUE(read.has_value());
  auto [simulationBox, spaceGroupHallNumber, definedAtoms, unitCellAtoms] = read.value();
  ASSERT_EQ(definedAtoms.size(), 2uz);
  EXPECT_NEAR(definedAtoms[0].position.x, 0.1, 1e-12);
  EXPECT_NEAR(definedAtoms[1].position.z, 0.6, 1e-12);
  // the inversion doubles both atoms
  EXPECT_EQ(unitCellAtoms.size(), 4uz);
}

// The space group by its Hall symbol under the IUCr core names, '_space_group_name_Hall' (CIF1) and
// '_space_group.name_Hall' (CIF2): only the deprecated '_symmetry_space_group_name_Hall' was read, and a file with the
// standard name fell back to P 1 (no symmetry operations applied).
TEST(cif_reader, hall_symbol_under_the_iucr_names)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  std::vector<std::size_t> numbers;
  for (const std::string tag : {"_symmetry_space_group_name_Hall", "_space_group_name_Hall", "_space_group.name_Hall"})
  {
    const std::string cif = std::format(R"(
data_test
_cell_length_a 10.0
_cell_length_b 10.0
_cell_length_c 10.0
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
{} '-P 4 2 3'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Si1 Si 0.1 0.2 0.3
)",
                                        tag);
    const auto parsed = CIFReader::readCIFString(cif, forceField, CIFReader::UseChargesFrom::CIF_File);
    ASSERT_TRUE(parsed.has_value()) << tag;
    numbers.push_back(std::get<1>(parsed.value()));
  }
  EXPECT_NE(numbers[0], 1uz);
  EXPECT_EQ(numbers[1], numbers[0]);
  EXPECT_EQ(numbers[2], numbers[0]);
}

// A file with site labels but no _atom_site_type_symbol (common in CSD, ICSD and RASPA2 files) reads its atoms from
// the labels; every row used to be skipped, leaving a framework without atoms. A data-block keyword after the loop
// ends it instead of being read as the next row.
TEST(cif_reader, site_labels_without_type_symbols_are_read)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  constexpr std::string_view cif = R"(
data_test
_cell_length_a 10.0
_cell_length_b 10.0
_cell_length_c 10.0
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
loop_
_atom_site_label
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Si1 0.1 0.2 0.3
O1  0.4 0.5 0.6
data_second
)";

  const auto parsed = CIFReader::readCIFString(std::string(cif), forceField, CIFReader::UseChargesFrom::CIF_File);
  ASSERT_TRUE(parsed.has_value());
  auto [simulationBox, spaceGroupHallNumber, definedAtoms, unitCellAtoms] = parsed.value();
  ASSERT_EQ(definedAtoms.size(), 2);
  EXPECT_EQ(static_cast<std::size_t>(definedAtoms[0].type), forceField.findPseudoAtom("Si").value());
  EXPECT_EQ(static_cast<std::size_t>(definedAtoms[1].type), forceField.findPseudoAtom("O").value());
}

// The space group by its number or its H-M symbol under the CIF2 (DDLm) names '_space_group.IT_number' and
// '_space_group.name_H-M_alt', and an H-M symbol with a comment after it: each fell back to P 1, and the
// symmetry-equivalent atoms were dropped.
TEST(cif_reader, space_group_under_the_cif2_names_and_before_a_comment)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  std::vector<std::size_t> numbers;
  for (const std::string line : {"_space_group_name_H-M_alt 'P m -3 m'", "_space_group.name_H-M_alt 'P m -3 m'",
                                 "_space_group.IT_number 221", "_space_group_name_H-M_alt 'P m -3 m'  # cubic"})
  {
    const std::string cif = std::format(R"(
data_test
_cell_length_a 10.0
_cell_length_b 10.0
_cell_length_c 10.0
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
{}
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Si1 Si 0.1 0.2 0.3
)",
                                        line);
    const auto parsed = CIFReader::readCIFString(cif, forceField, CIFReader::UseChargesFrom::CIF_File);
    ASSERT_TRUE(parsed.has_value()) << line;
    numbers.push_back(std::get<1>(parsed.value()));
  }
  EXPECT_NE(numbers[0], 1uz);
  for (std::size_t number : numbers) EXPECT_EQ(number, numbers[0]);
}

// A file without a cell (empty, or no CIF at all) is refused: it gave a box of zero lengths, without an inverse.
TEST(cif_reader, a_file_without_a_cell_is_invalid_input)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  for (const std::string cif : {std::string{}, std::string{"not a cif file\n"}})
  {
    const auto parsed = CIFReader::readCIFString(cif, forceField, CIFReader::UseChargesFrom::CIF_File);
    ASSERT_FALSE(parsed.has_value());
    EXPECT_EQ(parsed.error(), CIFReader::ParseError::invalidInput);
  }
}

// CIF 1.1 text fields (';' at the start of a line up to the next such ';') and quoted strings (closed by a quote
// followed by whitespace) are single values, at the top level as in a loop: the words of a comment ('_cell_length_a
// 99.0', 'loop_') were read as keywords, and a text field or a quote inside a quoted string ('it's') in a loop row
// shifted every later column.
TEST(cif_reader, text_fields_and_quoted_strings_are_single_values)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  constexpr std::string_view cif = R"(
data_test
_cell_length_a 10.0
_cell_length_b 11.0
_cell_length_c 12.0
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
_publ_section_comment
;
 A comment that names _cell_length_a 99.0 and then starts a
loop_
_atom_site_fract_x
 inside the text.
;
_journal_name_full '_cell_length_b 77.0 loop_ it's # not a comment'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_note
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Si1 Si
;
a note of several words 0.9 0.9
_cell_length_c 55.0
;
0.1 0.2 0.3
O1 O 'it's here' 0.4 0.5 0.6
)";
  const auto parsed = CIFReader::readCIFString(std::string(cif), forceField, CIFReader::UseChargesFrom::CIF_File);
  ASSERT_TRUE(parsed.has_value());
  auto [simulationBox, spaceGroupHallNumber, definedAtoms, unitCellAtoms] = parsed.value();
  EXPECT_NEAR(simulationBox.lengthA, 10.0, 1e-12);
  EXPECT_NEAR(simulationBox.lengthB, 11.0, 1e-12);
  EXPECT_NEAR(simulationBox.lengthC, 12.0, 1e-12);
  ASSERT_EQ(definedAtoms.size(), 2uz);
  EXPECT_NEAR(definedAtoms[0].position.x, 0.1, 1e-12);
  EXPECT_NEAR(definedAtoms[0].position.y, 0.2, 1e-12);
  EXPECT_NEAR(definedAtoms[0].position.z, 0.3, 1e-12);
  EXPECT_NEAR(definedAtoms[1].position.x, 0.4, 1e-12);
  EXPECT_NEAR(definedAtoms[1].position.z, 0.6, 1e-12);
}

// The charge-assignment tools write the charge of a site as a column of the site loop under the name
// _atom_type_partial_charge, which was read in a loop over atom types only: every charge of such a file was left at
// zero. A site that was not located is no atom (it was put at the origin), and a site with an occupancy below one
// is an alternative of a disordered model, loaded as a whole atom next to the other alternatives.
TEST(cif_reader, site_loop_charges_unlocated_sites_and_partial_occupancies)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  const auto cif = [](std::string_view chargeTag, std::string_view thirdRow, std::string_view occupancyOfSecond)
  {
    return std::format(R"(
data_test
_cell_length_a 10.0
_cell_length_b 10.0
_cell_length_c 10.0
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
loop_
_atom_site_type_symbol
_atom_site_label
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
{}
Si Si1 0.1 0.2 0.3 1.0 2.05
O  O1  0.4 0.5 0.6 {} -1.025
{}
)",
                       chargeTag, occupancyOfSecond, thirdRow);
  };

  for (std::string_view tag : {"_atom_type_partial_charge", "_atom_site_partial_charge", "_atom_site_charge"})
  {
    const auto parsed = CIFReader::readCIFString(cif(tag, "O  O2  ? ? ? 1.0 -1.0", "1.000(2)"), forceField,
                                                 CIFReader::UseChargesFrom::CIF_File);
    ASSERT_TRUE(parsed.has_value()) << tag;
    const auto& [simulationBox, spaceGroupHallNumber, definedAtoms, unitCellAtoms] = parsed.value();
    ASSERT_EQ(definedAtoms.size(), 2uz) << tag;
    EXPECT_DOUBLE_EQ(definedAtoms[0].charge, 2.05) << tag;
    EXPECT_DOUBLE_EQ(definedAtoms[1].charge, -1.025) << tag;
    ASSERT_EQ(unitCellAtoms.size(), 2uz) << tag;
    EXPECT_DOUBLE_EQ(unitCellAtoms[0].charge, 2.05) << tag;
  }

  const auto disordered = CIFReader::readCIFString(cif("_atom_type_partial_charge", "O  O2  0.45 0.5 0.6 0.5 -1.0", "0.5"),
                                                   forceField, CIFReader::UseChargesFrom::CIF_File);
  ASSERT_FALSE(disordered.has_value());
  EXPECT_EQ(disordered.error(), CIFReader::ParseError::partialOccupancy);
}

// The type symbol states the element of a site, its label only suggests one: a site 'Si1' that holds aluminium. The
// label without its digits came before the symbol without its charge, and the site was read as silicon.
TEST(cif_reader, a_type_symbol_goes_before_a_label_without_its_digits)
{
  const ForceField forceField({{"Si", true, 28.0855, 2.05, 0.0, 14, false},
                               {"Al", true, 26.982, 1.75, 0.0, 13, false},
                               {"O", true, 15.999, -1.025, 0.0, 8, false},
                               {"Al2", true, 26.982, 1.5, 0.0, 13, false}},
                              {{22.0, 2.3}, {22.0, 2.3}, {53.0, 3.3}, {22.0, 2.3}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, true, false);
  constexpr std::string_view cif = R"(
data_test
_cell_length_a 10.0
_cell_length_b 10.0
_cell_length_c 10.0
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Si1 Al3+ 0.0 0.0 0.0
Si2 AL   0.1 0.0 0.0
Al2 Al3+ 0.2 0.0 0.0
Al3 Al   0.3 0.0 0.0
T1  Si4+ 0.4 0.0 0.0
O1  Q    0.5 0.0 0.0
)";
  const auto parsed = CIFReader::readCIFString(std::string(cif), forceField, CIFReader::UseChargesFrom::PseudoAtoms);
  ASSERT_TRUE(parsed.has_value());
  const auto& [simulationBox, spaceGroupHallNumber, definedAtoms, unitCellAtoms] = parsed.value();
  const std::vector<std::string> expected{"Al", "Al", "Al2", "Al", "Si", "O"};
  ASSERT_EQ(definedAtoms.size(), expected.size());
  for (std::size_t i = 0; i != expected.size(); ++i)
  {
    EXPECT_EQ(static_cast<std::size_t>(definedAtoms[i].type), forceField.findPseudoAtom(expected[i]).value())
        << "site " << i << " should be " << expected[i];
  }
}

namespace
{
// the Hall number a file with the given space-group lines is read with (a general site in a cubic cell)
std::size_t hallNumberOfSpaceGroupLines(const ForceField& forceField, const std::string& lines)
{
  const std::string cif = std::format(R"(
data_test
_cell_length_a 10.0
_cell_length_b 10.0
_cell_length_c 10.0
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
{}
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Si1 Si 0.1 0.2 0.3
)",
                                      lines);
  const auto parsed = CIFReader::readCIFString(cif, forceField, CIFReader::UseChargesFrom::CIF_File);
  EXPECT_TRUE(parsed.has_value()) << lines;
  return parsed.has_value() ? std::get<1>(parsed.value()) : 0uz;
}
}  // namespace

// A Hall symbol that names no setting (a placeholder, or a symbol that is not tabulated) after a Hermann-Mauguin
// symbol or a group number: it erased the setting those had given, and the crystal was expanded in P 1.
TEST(cif_reader, a_hall_symbol_that_names_no_setting_keeps_the_space_group_of_the_other_tags)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  const std::size_t reference = hallNumberOfSpaceGroupLines(forceField, "_space_group_name_H-M_alt 'P m -3 m'");
  ASSERT_NE(reference, 1uz);
  for (const std::string placeholder : {"?", ".", "''", "'no such symbol'"})
  {
    EXPECT_EQ(hallNumberOfSpaceGroupLines(
                  forceField,
                  std::format("_space_group_name_H-M_alt 'P m -3 m'\n_space_group_name_Hall {}", placeholder)),
              reference)
        << placeholder;
    EXPECT_EQ(hallNumberOfSpaceGroupLines(
                  forceField, std::format("_space_group_IT_number 221\n_space_group_name_Hall {}", placeholder)),
              reference)
        << placeholder;
    // (and before them, where it was harmless)
    EXPECT_EQ(hallNumberOfSpaceGroupLines(
                  forceField,
                  std::format("_space_group_name_Hall {}\n_space_group_name_H-M_alt 'P m -3 m'", placeholder)),
              reference)
        << placeholder;
  }
}

// The Hermann-Mauguin symbol names a setting, the number of the International Tables only a group: the symbol is
// taken whatever the order of the two tags. With the number first the first setting of the group was used, and the
// origin choice or the axes of the symbol were not seen.
TEST(cif_reader, the_hermann_mauguin_symbol_goes_before_the_group_number_in_either_order)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  std::map<std::string, std::size_t> settings;
  for (const auto& [symbol, number] : {std::pair<std::string, int>{"F d -3 m :1", 227},
                                      std::pair<std::string, int>{"F d -3 m :2", 227},
                                      std::pair<std::string, int>{"R -3 m :H", 166},
                                      std::pair<std::string, int>{"R -3 m :R", 166}})
  {
    const std::string symbolLine = std::format("_space_group_name_H-M_alt '{}'", symbol);
    const std::string numberLine = std::format("_space_group_IT_number {}", number);
    const std::size_t symbolOnly = hallNumberOfSpaceGroupLines(forceField, symbolLine);
    ASSERT_NE(symbolOnly, 1uz) << symbol;
    EXPECT_EQ(hallNumberOfSpaceGroupLines(forceField, symbolLine + "\n" + numberLine), symbolOnly) << symbol;
    EXPECT_EQ(hallNumberOfSpaceGroupLines(forceField, numberLine + "\n" + symbolLine), symbolOnly) << symbol;
    settings[symbol] = symbolOnly;
  }
  // (the two origin choices and the two sets of axes are different settings, so one of each pair is not the first
  // setting of its group)
  EXPECT_NE(settings["F d -3 m :1"], settings["F d -3 m :2"]);
  EXPECT_NE(settings["R -3 m :H"], settings["R -3 m :R"]);

  // a Hall symbol goes before both, wherever it stands
  const std::size_t hall = hallNumberOfSpaceGroupLines(forceField, "_space_group_name_Hall '-P 4 2 3'");
  ASSERT_NE(hall, 1uz);
  EXPECT_EQ(hallNumberOfSpaceGroupLines(forceField, "_space_group_name_Hall '-P 4 2 3'\n_space_group_IT_number 227\n"
                                                    "_space_group_name_H-M_alt 'F d -3 m :2'"),
            hall);
  EXPECT_EQ(hallNumberOfSpaceGroupLines(forceField, "_space_group_IT_number 227\n"
                                                    "_space_group_name_H-M_alt 'F d -3 m :2'\n"
                                                    "_space_group_name_Hall '-P 4 2 3'"),
            hall);
}

// The number of the International Tables has two names, '_space_group_IT_number' and the older
// '_symmetry_Int_Tables_number', and a file may give it under one and a placeholder under the other. The
// placeholder is read as nought, which names no group; it was assigned as it came, over the number of the tag
// before it, and the structure was expanded in P 1.
TEST(cif_reader, a_placeholder_for_the_group_number_keeps_the_number_of_the_other_tag)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  const std::size_t reference = hallNumberOfSpaceGroupLines(forceField, "_space_group_IT_number 221");
  ASSERT_NE(reference, 1uz);
  for (const std::string placeholder : {"?", ".", "0", "231"})
  {
    EXPECT_EQ(hallNumberOfSpaceGroupLines(
                  forceField, std::format("_space_group_IT_number 221\n_symmetry_Int_Tables_number {}", placeholder)),
              reference)
        << placeholder;
    EXPECT_EQ(hallNumberOfSpaceGroupLines(
                  forceField, std::format("_symmetry_Int_Tables_number {}\n_space_group_IT_number 221", placeholder)),
              reference)
        << placeholder;
  }
  // (the later of two numbers that both name a group is taken, as before)
  EXPECT_EQ(hallNumberOfSpaceGroupLines(forceField, "_space_group_IT_number 225\n_symmetry_Int_Tables_number 221"),
            reference);
}

// A comment runs to the end of its line. After a comment of one word ('#', a banner '#=====', '#angstrom' behind a
// value) the next line that holds something was dropped with it: an angle was 90 degrees again, the space group P 1, a
// column of the atoms missing, an atom gone. Every line of this file is followed by such a comment in turn, with each
// of the line ends, and behind the last line without one.
TEST(cif_reader, a_comment_of_one_word_ends_at_its_own_line)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  const std::vector<std::string> lines{"data_test",
                                       "_cell_length_a 10.0",
                                       "_cell_length_b 11.0",
                                       "_cell_length_c 12.0",
                                       "_cell_angle_alpha 90.0",
                                       "_cell_angle_beta 101.0",
                                       "_cell_angle_gamma 90.0",
                                       "loop_",
                                       "_symmetry_equiv_pos_as_xyz",
                                       "'x, y, z'",
                                       "'-x, -y, -z'",
                                       "loop_",
                                       "_atom_site_label",
                                       "_atom_site_type_symbol",
                                       "_atom_site_fract_x",
                                       "_atom_site_fract_y",
                                       "_atom_site_fract_z",
                                       "Si1 Si 0.1 0.2 0.3",
                                       "O1 O 0.4 0.5 0.6"};
  const auto check = [&](const std::string& cif)
  {
    const auto parsed = CIFReader::readCIFString(cif, forceField, CIFReader::UseChargesFrom::CIF_File);
    ASSERT_TRUE(parsed.has_value());
    const auto& [simulationBox, hallNumber, definedAtoms, unitCellAtoms] = parsed.value();
    EXPECT_NEAR(simulationBox.lengthA, 10.0, 1.0e-12);
    EXPECT_NEAR(simulationBox.lengthB, 11.0, 1.0e-12);
    EXPECT_NEAR(simulationBox.lengthC, 12.0, 1.0e-12);
    EXPECT_NEAR(simulationBox.angleBeta, 101.0 * std::numbers::pi / 180.0, 1.0e-12);
    ASSERT_EQ(definedAtoms.size(), 2uz);
    EXPECT_NEAR(definedAtoms[0].position.x, 0.1, 1.0e-12);
    EXPECT_NEAR(definedAtoms[1].position.z, 0.6, 1.0e-12);
    EXPECT_EQ(unitCellAtoms.size(), 4uz);
  };
  for (const std::string lineEnd : {"\n", "\r\n", "\r"})
    for (const std::string comment : {"#", "#==========", "#angstrom", "# two words"})
      for (std::size_t commented = 0; commented < lines.size(); ++commented)
        for (const bool behind : {true, false})
        {
          SCOPED_TRACE(std::format("'{}' {} '{}'", comment, behind ? "behind" : "below", lines[commented]));
          std::string cif;
          for (std::size_t i = 0; i < lines.size(); ++i)
          {
            if (!cif.empty()) cif += lineEnd;
            cif += lines[i];
            if (i == commented) cif += (behind ? " " : lineEnd) + comment;
          }
          check(cif);
        }
  // and after every line at once
  std::string cif;
  for (const std::string& line : lines) cif += "#-----\n" + line + " #\n#\n";
  check(cif);
}

// The Hermann-Mauguin symbol of an mmCIF file, '_symmetry.space_group_name_H-M': it was not read, and the structure
// was expanded in P 1, or in the first setting of the group where the file gave its number as well.
TEST(cif_reader, the_hermann_mauguin_symbol_of_an_mmcif_file)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  for (const std::string symbol : {"P m -3 m", "P 21/n", "F d -3 m :1", "F d -3 m :2", "R -3 m :H", "R -3 m :R"})
  {
    const std::size_t reference =
        hallNumberOfSpaceGroupLines(forceField, std::format("_space_group_name_H-M_alt '{}'", symbol));
    ASSERT_NE(reference, 1uz) << symbol;
    EXPECT_EQ(hallNumberOfSpaceGroupLines(forceField, std::format("_symmetry.space_group_name_H-M '{}'", symbol)),
              reference)
        << symbol;
  }
  // next to the number of the group, in either order
  const std::size_t rhombohedral = hallNumberOfSpaceGroupLines(forceField, "_space_group_name_H-M_alt 'R -3 m :R'");
  const std::string number = "_symmetry.Int_Tables_number 166", named = "_symmetry.space_group_name_H-M 'R -3 m :R'";
  ASSERT_NE(hallNumberOfSpaceGroupLines(forceField, number), rhombohedral);
  EXPECT_EQ(hallNumberOfSpaceGroupLines(forceField, number + "\n" + named), rhombohedral);
  EXPECT_EQ(hallNumberOfSpaceGroupLines(forceField, named + "\n" + number), rhombohedral);
  // next to the full name, which tells the axes where this one does not, in either order; a placeholder for the full
  // name leaves this one
  const std::string group = "_symmetry.space_group_name_H-M 'R -3 m'";
  const std::string full = "_symmetry.pdbx_full_space_group_name_H-M 'R -3 m :R'";
  const std::string unknown = "_symmetry.pdbx_full_space_group_name_H-M ?";
  const std::size_t groupOnly = hallNumberOfSpaceGroupLines(forceField, group);
  ASSERT_NE(groupOnly, 1uz);
  ASSERT_NE(groupOnly, rhombohedral);
  EXPECT_EQ(hallNumberOfSpaceGroupLines(forceField, group + "\n" + full), rhombohedral);
  EXPECT_EQ(hallNumberOfSpaceGroupLines(forceField, full + "\n" + group), rhombohedral);
  EXPECT_EQ(hallNumberOfSpaceGroupLines(forceField, group + "\n" + unknown), groupOnly);
  EXPECT_EQ(hallNumberOfSpaceGroupLines(forceField, unknown + "\n" + group), groupOnly);
}

// The value of a tag outside a loop, in the ways in which CIF 1.1 lets it be written: behind a comment, as a text
// field, and with the next tag on the same line. A comment in front of a value was taken for the value (an angle of
// 90 degrees, P 1), a symbol was read up to the end of its line with the tags behind it, and the ';' that closes a
// text field was taken for the start of another, in which the atoms were lost.
TEST(cif_reader, a_value_behind_a_comment_in_a_text_field_or_before_another_tag)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  const std::size_t reference = hallNumberOfSpaceGroupLines(forceField, "_space_group_name_H-M_alt 'P 1 21/n 1'");
  ASSERT_NE(reference, 1uz);
  const std::string angle = "_cell_angle_beta 105.5", symbol = "_space_group_name_H-M_alt 'P 1 21/n 1'";
  const std::vector<std::string> writings{
      angle + "\n" + symbol,
      // comments, of one word and of more, also with a word in them that is a tag elsewhere
      "_cell_angle_beta # monoclinic\n 105.5\n" + symbol,
      "_cell_angle_beta #\n# loop_ _cell_angle_beta 90\n105.5 # degrees\n" + symbol,
      angle + "\n_space_group_name_H-M_alt # unique axis b\n  'P 1 21/n 1'",
      angle + "\n_space_group_name_H-M_alt #\n  P 1 21/n 1 # unique axis b",
      angle + "\n_space_group_name_Hall # unique axis b\n  '-P 2yn'",
      // text fields
      "_cell_angle_beta\n;105.5\n;\n" + symbol,
      "_cell_angle_beta\n;\n 105.5\n;\n" + symbol,
      angle + "\n_space_group_name_H-M_alt\n;P 1 21/n 1\n;",
      angle + "\n_space_group_name_H-M_alt\n;\n  P 1 21/n 1\n;",
      angle + "\n_space_group_name_Hall\n;-P 2yn\n;",
      // more than one tag on a line
      symbol + " " + angle,
      "_space_group_name_H-M_alt P 1 21/n 1 " + angle,
      "_space_group_name_H-M_alt \"P 1 21/n 1\" " + angle + " # both",
      angle + " " + symbol,
      // without quotes, with the spaces that ask for them, and the short symbol
      angle + "\n_symmetry_space_group_name_H-M   P 1 21/n 1  ",
      angle + "\n_symmetry_space_group_name_H-M P 21/n",
      // the value on the next line
      "_cell_angle_beta\n105.5\n_space_group_name_H-M_alt\n'P 1 21/n 1'",
      // a tag without its value leaves the next tag
      "_space_group_name_Hall\n" + symbol + "\n_cell_angle_gamma\n" + angle + "\n_space_group_IT_number",
  };
  for (const std::string lineEnd : {"\n", "\r\n", "\r"})
    for (const std::string& writing : writings)
    {
      SCOPED_TRACE(writing);
      std::string cif = "data_test\n_cell_length_a 10.0\n_cell_length_b 11.0\n_cell_length_c 12.0\n" + writing +
                        "\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n"
                        "_atom_site_fract_z\nSi1 Si 0.1 0.2 0.3\nO1 O 0.4 0.15 0.6\n";
      for (std::size_t i = cif.find('\n'); i != std::string::npos; i = cif.find('\n', i + lineEnd.size()))
        cif.replace(i, 1, lineEnd);
      const auto parsed = CIFReader::readCIFString(cif, forceField, CIFReader::UseChargesFrom::CIF_File);
      if (!parsed.has_value())
      {
        ADD_FAILURE() << "not read";
        continue;
      }
      const auto& [simulationBox, hallNumber, definedAtoms, unitCellAtoms] = parsed.value();
      EXPECT_EQ(hallNumber, reference);
      EXPECT_NEAR(simulationBox.angleBeta, 105.5 * std::numbers::pi / 180.0, 1.0e-12);
      EXPECT_NEAR(simulationBox.angleGamma, 90.0 * std::numbers::pi / 180.0, 1.0e-12);
      EXPECT_EQ(definedAtoms.size(), 2uz);
      EXPECT_EQ(unitCellAtoms.size(), 8uz);
    }

  // the number of the group in the same ways
  const std::size_t cubic = hallNumberOfSpaceGroupLines(forceField, "_space_group_IT_number 221");
  ASSERT_NE(cubic, 1uz);
  for (const std::string writing : {"_space_group_IT_number # cubic\n 221", "_space_group_IT_number '221'",
                                    "_space_group_IT_number\n;221\n;", "_space_group_IT_number\n_cell_angle_beta 90\n"
                                                                       "_symmetry_Int_Tables_number 221"})
    EXPECT_EQ(hallNumberOfSpaceGroupLines(forceField, writing), cubic) << writing;

  // the qualifier of a setting inside the quotes, behind them, and without any
  const std::size_t firstOrigin = hallNumberOfSpaceGroupLines(forceField, "_space_group_name_H-M_alt 'F d -3 m :1'");
  ASSERT_NE(firstOrigin, hallNumberOfSpaceGroupLines(forceField, "_space_group_name_H-M_alt 'F d -3 m :2'"));
  for (const std::string writing : {"'F d -3 m':1", "'F d -3 m' :1", "F d -3 m :1", "\"F d -3 m:1\"  # origin"})
    EXPECT_EQ(hallNumberOfSpaceGroupLines(forceField, "_space_group_name_H-M_alt " + writing), firstOrigin) << writing;
  // a Hall symbol with a quote of the other kind and one of its own inside
  const std::size_t hexagonal = hallNumberOfSpaceGroupLines(forceField, "_space_group_name_Hall '-R 3 2\"'");
  ASSERT_NE(hexagonal, 1uz);
  EXPECT_EQ(hallNumberOfSpaceGroupLines(forceField, "_space_group_name_Hall \"-R 3 2\"\""), hexagonal);
  // a placeholder, quoted or not, is no symbol
  for (const std::string writing : {"?", ".", "'?'", "''", "# unknown\n ?"})
    EXPECT_EQ(hallNumberOfSpaceGroupLines(forceField, "_space_group_IT_number 221\n_space_group_name_H-M_alt " +
                                                          writing),
              cubic)
        << writing;
}
