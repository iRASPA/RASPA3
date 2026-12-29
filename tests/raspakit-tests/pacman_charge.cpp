#include <gtest/gtest.h>

import std;

import double3;
import double3x3;
import atom;
import cif_reader;
import forcefield;
import pacman_charge;
import simulationbox;

namespace
{
// Monoclinic CALF-20 (beta = 115.895 deg), 44 atoms in P1, without a charge column.
constexpr std::string_view kCalf20P1Cif = R"(
data_CALF-20
_symmetry_space_group_name_H-M          'P 1'
_symmetry_Int_Tables_number             1
loop_
  _symmetry_equiv_pos_as_xyz
  'x, y, z'
_cell_length_a                          8.9138
_cell_length_b                          9.6935
_cell_length_c                          9.4836
_cell_angle_alpha                       90.0000
_cell_angle_beta                        115.8950
_cell_angle_gamma                       90.0000
loop_
  _atom_site_label
  _atom_site_type_symbol
  _atom_site_fract_x
  _atom_site_fract_y
  _atom_site_fract_z
  Zn1   Zn  0.17588  0.05771  0.43679
  N2    N   0.03080  0.88920  0.36830
  N3    N   0.90780  0.85250  0.41000
  N4    N   0.90080  0.70860  0.22590
  O5    O   0.40980  0.07610  0.61020
  O6    O   0.67530  0.03070  0.67320
  C7    C   0.02150  0.80170  0.25880
  H8    H   0.09320  0.80450  0.20860
  C9    C   0.83450  0.74460  0.32320
  H10   H   0.74410  0.69710  0.32890
  C11   C   0.52480  0.03080  0.58150
  Zn12  Zn  0.82412  0.55771  0.06321
  N13   N   0.96920  0.38920  0.13170
  N14   N   0.09220  0.35250  0.09000
  N15   N   0.09920  0.20860  0.27410
  O16   O   0.59020  0.57610  0.88980
  O17   O   0.32470  0.53070  0.82680
  C18   C   0.97850  0.30170  0.24120
  H19   H   0.90680  0.30450  0.29140
  C20   C   0.16550  0.24460  0.17680
  H21   H   0.25590  0.19710  0.17110
  C22   C   0.47520  0.53080  0.91850
  Zn23  Zn  0.82412  0.94229  0.56321
  N24   N   0.96920  0.11080  0.63170
  N25   N   0.09220  0.14750  0.59000
  N26   N   0.09920  0.29140  0.77410
  O27   O   0.59020  0.92390  0.38980
  O28   O   0.32470  0.96930  0.32680
  C29   C   0.97850  0.19830  0.74120
  H30   H   0.90680  0.19550  0.79140
  C31   C   0.16550  0.25540  0.67680
  H32   H   0.25590  0.30290  0.67110
  C33   C   0.47520  0.96920  0.41850
  Zn34  Zn  0.17588  0.44229  0.93679
  N35   N   0.03080  0.61080  0.86830
  N36   N   0.90780  0.64750  0.91000
  N37   N   0.90080  0.79140  0.72590
  O38   O   0.40980  0.42390  0.11020
  O39   O   0.67530  0.46930  0.17320
  C40   C   0.02150  0.69830  0.75880
  H41   H   0.09320  0.69550  0.70860
  C42   C   0.83450  0.75540  0.82320
  H43   H   0.74410  0.80290  0.82890
  C44   C   0.52480  0.46920  0.08150
)";

// Same CALF-20 crystal expressed as 11 asymmetric-unit sites in P 21/c.
constexpr std::string_view kCalf20SymmetricCif = R"(
data_CALF-20-sym
_symmetry_space_group_name_H-M          'P 21/c'
_symmetry_Int_Tables_number             14
loop_
  _symmetry_equiv_pos_as_xyz
  'x, y, z'
  '-x, y+1/2, -z+1/2'
  '-x, -y, -z'
  'x, -y+1/2, z+1/2'
_cell_length_a                          8.9138
_cell_length_b                          9.6935
_cell_length_c                          9.4836
_cell_angle_alpha                       90.0000
_cell_angle_beta                        115.8950
_cell_angle_gamma                       90.0000
loop_
  _atom_site_label
  _atom_site_type_symbol
  _atom_site_fract_x
  _atom_site_fract_y
  _atom_site_fract_z
  Zn1  Zn  0.17588  0.05771  0.43679
  N2   N   0.03080  0.88920  0.36830
  N3   N   0.90780  0.85250  0.41000
  N4   N   0.90080  0.70860  0.22590
  O5   O   0.40980  0.07610  0.61020
  O6   O   0.67530  0.03070  0.67320
  C7   C   0.02150  0.80170  0.25880
  H8   H   0.09320  0.80450  0.20860
  C9   C   0.83450  0.74460  0.32320
  H10  H   0.74410  0.69710  0.32890
  C11  C   0.52480  0.03080  0.58150
)";
}  // namespace

TEST(pacman_charge, all_four_models_match_python_reference_and_preserve_neutrality)
{
  const ForceField forceField = ForceField::makeMetalOrganicFrameworkForceField(12.0, true, false, false);

  struct ModelReference
  {
    CIFReader::UseChargesFrom source;
    std::array<double, 6> firstSixExpected;
  };

  // Reference predictions from Python PACMAN-charge (SemiFullGN, DDEC6 / Bader / CM5 / REPEAT) on CALF-20.
  const std::array<ModelReference, 4> cases{{
      {CIFReader::UseChargesFrom::PACMAN_DDEC6, {0.675127, -0.189995, -0.189995, -0.319574, -0.485659, -0.496804}},
      {CIFReader::UseChargesFrom::PACMAN_Bader, {1.237841, -0.808356, -0.792908, -1.282020, -1.173932, -1.182367}},
      {CIFReader::UseChargesFrom::PACMAN_CM5, {0.674739, -0.277709, -0.270840, -0.369209, -0.320054, -0.320054}},
      {CIFReader::UseChargesFrom::PACMAN_REPEAT, {0.757105, -0.290426, -0.180161, -0.524564, -0.558794, -0.472521}},
  }};

  const auto defaultPacman =
      CIFReader::readCIFString(std::string(kCalf20P1Cif), forceField, CIFReader::UseChargesFrom::PACMAN);
  ASSERT_TRUE(defaultPacman.has_value());
  const auto &[defaultBox, defaultHall, defaultDefined, defaultUnitCell] = defaultPacman.value();
  ASSERT_EQ(defaultUnitCell.size(), 44);

  for (const auto &[source, expected] : cases)
  {
    SCOPED_TRACE(CIFReader::useChargesFromName(source));
    const auto parsed = CIFReader::readCIFString(std::string(kCalf20P1Cif), forceField, source);
    ASSERT_TRUE(parsed.has_value());
    const auto &[box, hall, definedAtoms, unitCellAtoms] = parsed.value();
    ASSERT_EQ(unitCellAtoms.size(), 44);

    double netCharge = 0.0;
    for (const Atom &atom : unitCellAtoms) netCharge += atom.charge;
    EXPECT_NEAR(netCharge, 0.0, 1.0e-12);

    for (std::size_t i = 0; i < expected.size(); ++i)
    {
      EXPECT_NEAR(unitCellAtoms[i].charge, expected[i], 2.0e-4) << "atom index " << i;
    }

    if (source == CIFReader::UseChargesFrom::PACMAN_DDEC6)
    {
      for (std::size_t i = 0; i < unitCellAtoms.size(); ++i)
      {
        EXPECT_DOUBLE_EQ(defaultUnitCell[i].charge, unitCellAtoms[i].charge);
      }
    }
  }
}

TEST(pacman_charge, symmetric_cif_expansion_and_cartesian_lattice_shift_invariance)
{
  const ForceField forceField = ForceField::makeMetalOrganicFrameworkForceField(12.0, true, false, false);

  const auto symParsed =
      CIFReader::readCIFString(std::string(kCalf20SymmetricCif), forceField, CIFReader::UseChargesFrom::PACMAN_DDEC6);
  ASSERT_TRUE(symParsed.has_value());
  const auto &[symBox, symHall, symDefined, symUnitCell] = symParsed.value();
  ASSERT_EQ(symDefined.size(), 11);
  ASSERT_EQ(symUnitCell.size(), 44);

  const auto p1Parsed =
      CIFReader::readCIFString(std::string(kCalf20P1Cif), forceField, CIFReader::UseChargesFrom::PACMAN_DDEC6);
  ASSERT_TRUE(p1Parsed.has_value());
  const auto &[p1Box, p1Hall, p1Defined, p1UnitCell] = p1Parsed.value();
  ASSERT_EQ(p1UnitCell.size(), 44);
  const double p1ZnOrbitMean =
      0.25 * (p1UnitCell[0].charge + p1UnitCell[11].charge + p1UnitCell[22].charge + p1UnitCell[33].charge);

  double symNetCharge = 0.0;
  for (const Atom &atom : symUnitCell) symNetCharge += atom.charge;
  EXPECT_NEAR(symNetCharge, 0.0, 1.0e-12);
  EXPECT_NEAR(symDefined[0].charge, p1ZnOrbitMean, 1.0e-5);
  EXPECT_NEAR(symDefined[0].charge, 0.675127, 5.0e-4);

  // Verify Cartesian overload matches fractional overload even under periodic lattice translations.
  std::vector<Atom> cartesianShifted = symUnitCell;
  for (std::size_t i = 0; i < cartesianShifted.size(); ++i)
  {
    const double3 shift(static_cast<double>(static_cast<int>(i % 3) - 1), 2.0, -1.0);
    cartesianShifted[i].position = symBox.cell * (cartesianShifted[i].position + shift);
    cartesianShifted[i].charge = 0.0;
  }
  PACMANCharge::computePACMANCharges(forceField, symBox, cartesianShifted, PACMANCharge::Model::CM5);

  std::vector<Atom> fractionalDirect = symUnitCell;
  for (Atom &atom : fractionalDirect) atom.charge = 0.0;
  PACMANCharge::computePACMANChargesFractional(forceField, symBox, fractionalDirect, PACMANCharge::Model::CM5);

  for (std::size_t i = 0; i < symUnitCell.size(); ++i)
  {
    EXPECT_DOUBLE_EQ(cartesianShifted[i].charge, fractionalDirect[i].charge) << "atom index " << i;
  }
}

TEST(pacman_charge, rejects_unsupported_atomic_number_and_coincident_atoms)
{
  ForceField ff({{"Md", true, 258.0, 0.0, 0.0, 101, false}, {"C", true, 12.011, 0.0, 0.0, 6, false}},
                {{10.0, 3.0}, {10.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false,
                false);
  SimulationBox box(10.0, 10.0, 10.0);

  std::vector<Atom> heavyAtom{Atom(double3(0.1, 0.2, 0.3), 0.0, 1.0, 0, 0, 0, 0, 0)};
  EXPECT_THROW(PACMANCharge::computePACMANChargesFractional(ff, box, heavyAtom, PACMANCharge::Model::DDEC6),
               std::runtime_error);

  std::vector<Atom> overlapping{
      Atom(double3(0.25, 0.25, 0.25), 0.0, 1.0, 0, 1, 0, 0, 0),
      Atom(double3(0.25, 0.25, 0.25), 0.0, 1.0, 1, 1, 0, 0, 0),
  };
  EXPECT_THROW(PACMANCharge::computePACMANChargesFractional(ff, box, overlapping, PACMANCharge::Model::DDEC6),
               std::runtime_error);

  // Periodic-image coincidence across two cell faces simultaneously in a general triclinic box.
  const SimulationBox triclinicBox(10.0, 9.5, 11.0, 78.0 * std::numbers::pi / 180.0, 112.0 * std::numbers::pi / 180.0,
                                   68.0 * std::numbers::pi / 180.0);
  std::vector<Atom> periodicOverlapping{
      Atom(double3(0.00001, 0.99999, 0.25), 0.0, 1.0, 0, 1, 0, 0, 0),
      Atom(double3(0.99999, 0.00001, 0.25), 0.0, 1.0, 1, 1, 0, 0, 0),
  };
  EXPECT_THROW(
      PACMANCharge::computePACMANChargesFractional(ff, triclinicBox, periodicOverlapping, PACMANCharge::Model::DDEC6),
      std::runtime_error);

  // Non-finite coordinates must be refused cleanly even under -ffast-math.
  volatile std::uint64_t nanBits = 0x7FF8'0000'0000'0000u;
  const double nanVal = std::bit_cast<double>(static_cast<std::uint64_t>(nanBits));
  std::vector<Atom> nonFiniteAtom{Atom(double3(nanVal, 0.2, 0.3), 0.0, 1.0, 0, 1, 0, 0, 0)};
  EXPECT_THROW(PACMANCharge::computePACMANCharges(ff, box, nonFiniteAtom, PACMANCharge::Model::DDEC6),
               std::runtime_error);

  // Elemental crystal (all identical C atoms on a simple cubic sublattice): raw predictions are ~0 with tiny
  // numerical scatter of either sign, which must share the zero group key and neutralize to 0.0 exactly.
  ForceField carbonFF({{"C", true, 12.011, 0.0, 0.0, 6, false}}, {{10.0, 3.0}},
                      ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  std::vector<Atom> diamondLike{
      Atom(double3(0.0, 0.0, 0.0), 0.0, 1.0, 0, 0, 0, 0, 0),
      Atom(double3(0.5, 0.5, 0.0), 0.0, 1.0, 1, 0, 0, 0, 0),
      Atom(double3(0.5, 0.0, 0.5), 0.0, 1.0, 2, 0, 0, 0, 0),
      Atom(double3(0.0, 0.5, 0.5), 0.0, 1.0, 3, 0, 0, 0, 0),
  };
  PACMANCharge::computePACMANChargesFractional(carbonFF, SimulationBox(3.57, 3.57, 3.57), diamondLike,
                                               PACMANCharge::Model::DDEC6);
  for (const Atom &atom : diamondLike)
  {
    EXPECT_NEAR(atom.charge, 0.0, 1.0e-12);
  }
}

TEST(pacman_charge, multi_system_cache_reuses_identical_structures_and_distinguishes_perturbations)
{
  const ForceField forceField = ForceField::makeMetalOrganicFrameworkForceField(12.0, true, false, false);

  const auto firstRead =
      CIFReader::readCIFString(std::string(kCalf20P1Cif), forceField, CIFReader::UseChargesFrom::PACMAN_DDEC6);
  ASSERT_TRUE(firstRead.has_value());
  const auto &[box1, hall1, defined1, unitCell1] = firstRead.value();

  // Repeated identical CIF / structure reads (as in ParallelTMMC or multi-pressure Systems) must be bit-identical.
  const auto secondRead =
      CIFReader::readCIFString(std::string(kCalf20P1Cif), forceField, CIFReader::UseChargesFrom::PACMAN_DDEC6);
  ASSERT_TRUE(secondRead.has_value());
  const auto &[box2, hall2, defined2, unitCell2] = secondRead.value();
  ASSERT_EQ(unitCell1.size(), unitCell2.size());
  for (std::size_t i = 0; i < unitCell1.size(); ++i)
  {
    EXPECT_DOUBLE_EQ(unitCell1[i].charge, unitCell2[i].charge);
  }

  // Perturbing a coordinate must bypass the cache entry and recompute fresh neutral charges.
  std::vector<Atom> perturbed = unitCell1;
  for (Atom &atom : perturbed) atom.charge = 0.0;
  perturbed[0].position.x += 0.03;
  PACMANCharge::computePACMANChargesFractional(forceField, box1, perturbed, PACMANCharge::Model::DDEC6);

  bool differs = false;
  double netCharge = 0.0;
  for (std::size_t i = 0; i < perturbed.size(); ++i)
  {
    netCharge += perturbed[i].charge;
    if (std::abs(perturbed[i].charge - unitCell1[i].charge) > 1.0e-5) differs = true;
  }
  EXPECT_TRUE(differs);
  EXPECT_NEAR(netCharge, 0.0, 1.0e-12);
}
