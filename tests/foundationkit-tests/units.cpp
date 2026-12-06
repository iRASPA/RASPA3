#include <gtest/gtest.h>

import std;

import units;

TEST(units, Test_units_link_from_foundationkit_alone)
{
  // the implementation of the module lived in raspakit, so a target that links only foundationkit could not
  // resolve the non-constexpr members
  EXPECT_DOUBLE_EQ(Units::KB, Units::BoltzmannConstant / Units::EnergyConversionFactor);
  EXPECT_DOUBLE_EQ(Units::KelvinToEnergy * Units::EnergyToKelvin, 1.0);
  Units::setUnits(Units::System::RASPA);
  EXPECT_EQ(Units::unitOfLengthString, "m");
}

// In reduced units every energy is in units of epsilon: a force constant given in kcal/mol (MM3, CVFF, AMBER and
// LAMMPS bonded terms), kJ/mol or eV is taken as it is, like one in Kelvin. The factors used to be zero, which
// zeroed those force constants and printed them as 0 / 0.
TEST(units, reduced_units_take_every_energy_unit_as_the_reduced_energy)
{
  Units::setUnits(Units::System::ReducedUnits);
  EXPECT_EQ(Units::KelvinToEnergy, 1.0);
  EXPECT_EQ(Units::KCalPerMolToEnergy, 1.0);
  EXPECT_EQ(Units::EnergyToKCalPerMol, 1.0);
  EXPECT_EQ(Units::EnergyToKJPerMol, 1.0);
  EXPECT_EQ(Units::EnergyToEV, 1.0);
  Units::setUnits(Units::System::RASPA);
  EXPECT_DOUBLE_EQ(Units::KCalPerMolToEnergy * Units::EnergyToKCalPerMol, 1.0);
}

// The Boltzmann constant was a literal 0.9 ppm above the gas constant per particle of the same file, so that kT in
// Kelvin was not T; the Torr, the atmosphere and the electron volt were rounded to four or seven digits.
TEST(units, constants_of_one_set_and_exact_pressure_conversions)
{
  Units::setUnits(Units::System::RASPA);
  EXPECT_NEAR(Units::KB * Units::EnergyToKelvin, 1.0, 1.0e-14);
  EXPECT_NEAR(Units::BoltzmannConstant * Units::AvogadroConstant, Units::MolarGasConstant, 1.0e-14);
  EXPECT_DOUBLE_EQ(Units::PaToTorr * 101325.0, 760.0);
  EXPECT_DOUBLE_EQ(Units::KPaToTorr * 101.325, 760.0);
  EXPECT_DOUBLE_EQ(Units::BarToAtm * Units::AtmToBar, 1.0);
  EXPECT_DOUBLE_EQ(Units::BarToAtm, 1.0e5 * Units::PaToAtm);
  EXPECT_DOUBLE_EQ(Units::BarToTorr, 1.0e5 * Units::PaToTorr);
  EXPECT_DOUBLE_EQ(Units::EnergyToEV * Units::EvToKelvin, Units::EnergyToKelvin);
  EXPECT_EQ(Units::unitOfDebyeString, "D");
}
