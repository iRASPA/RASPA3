#include <gtest/gtest.h>

import std;

import double3;
import double3x3;
import simulationbox;
import interactions_intermolecular;
import interactions_framework_molecule;
import interactions_ewald;

TEST(pbc, triclinic)
{
  // double3x3 m{ double3{25.0, 2.5e-6, 0.0}, double3{0.0, 25.0, 0.0}, double3{0.0, 0.0, 25.0} };
  // SimulationBox rect_box = SimulationBox(m, SimulationBox::Type::Rectangular);
  // SimulationBox triclinic_box = SimulationBox(m, SimulationBox::Type::Triclinic);
  // double3 dr = double3{6.8015008307321985, -8.0937084818712712, -13.749755827850278};
  // double3 res = rect_box.applyPeriodicBoundaryConditions(dr);
  // double3 s = triclinic_box.inverseCell * dr;
  // double3 r = triclinic_box.cell * s;
  //
  // double3 test = triclinic_box.applyPeriodicBoundaryConditions(dr);
}

// An angle 1e-7 rad off a right angle has a tilt in the cell matrix (3e-6 A for 30 A), which the minimum image of a
// rectangular box leaves out: such a box is triclinic. It was taken for rectangular within 1e-5 rad; a right angle
// given in degrees still makes a rectangular box.
TEST(pbc, a_cell_a_little_off_right_angles_is_triclinic)
{
  const double rightAngle = 0.5 * std::numbers::pi;
  const SimulationBox tilted(30.0, 30.0, 30.0, rightAngle + 1.0e-7, rightAngle, rightAngle);
  EXPECT_EQ(tilted.type, SimulationBox::Type::Triclinic);
  EXPECT_NE(tilted.cell.cy, 0.0);
  const double degrees = 90.0 * std::numbers::pi / 180.0;
  EXPECT_EQ(SimulationBox(30.0, 30.0, 30.0, degrees, degrees, degrees).type, SimulationBox::Type::Rectangular);
}

// A cell turned by 180 degrees about x, y or z keeps zeros above the diagonal and has two negative diagonal elements:
// it is a rotated cell (it was taken for the canonical one), and a rotated cell keeps its orientation when its
// lengths are set (setBoxLengths rebuilt it from the lengths and the angles, in the canonical orientation).
TEST(pbc, half_turns_are_rotated_cells_and_keep_their_orientation)
{
  const double3x3 canonical(double3(10.0, 0.0, 0.0), double3(0.0, 12.0, 0.0), double3(0.0, 0.0, 14.0));
  EXPECT_FALSE(SimulationBox(canonical).rotated());
  for (const double3 signs : {double3(1.0, -1.0, -1.0), double3(-1.0, 1.0, -1.0), double3(-1.0, -1.0, 1.0)})
  {
    const double3x3 halfTurn(double3(signs.x, 0.0, 0.0), double3(0.0, signs.y, 0.0), double3(0.0, 0.0, signs.z));
    SimulationBox box(halfTurn * canonical);
    EXPECT_TRUE(box.rotated());

    box.setBoxLengths(double3(20.0, 24.0, 28.0));
    EXPECT_NEAR(box.cell.ax, 20.0 * signs.x, 1e-12);
    EXPECT_NEAR(box.cell.by, 24.0 * signs.y, 1e-12);
    EXPECT_NEAR(box.cell.cz, 28.0 * signs.z, 1e-12);
    EXPECT_NEAR(box.volume, 20.0 * 24.0 * 28.0, 1e-9);
    EXPECT_NEAR(box.lengthA, 20.0, 1e-12);
    EXPECT_NEAR(box.lengthC, 28.0, 1e-12);

    const SimulationBox doubled = SimulationBox(halfTurn * canonical).scaled(2.0);
    EXPECT_NEAR(doubled.cell.ax, 20.0 * signs.x, 1e-12);
    EXPECT_NEAR(doubled.cell.cz, 28.0 * signs.z, 1e-12);
  }

  // a general rotation as well
  const double3x3 rotation(double3(0.36, 0.48, -0.8), double3(-0.8, 0.6, 0.0), double3(0.48, 0.64, 0.6));
  SimulationBox turned(rotation * canonical);
  ASSERT_TRUE(turned.rotated());
  turned.setBoxLengths(double3(5.0, 6.0, 7.0));
  const double3x3 expected = rotation * double3x3(double3(5.0, 0.0, 0.0), double3(0.0, 6.0, 0.0), double3(0.0, 0.0, 7.0));
  for (std::size_t i = 0; i < 3; ++i)
  {
    EXPECT_NEAR((turned.cell[i] - expected[i]).length(), 0.0, 1e-12);
  }
}
