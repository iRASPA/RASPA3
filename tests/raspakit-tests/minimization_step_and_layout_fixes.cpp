#include <gtest/gtest.h>

import std;

import finite_value;
import int3;
import double3;
import double3x3;
import atom;
import atom_dynamics;
import forcefield;
import component;
import framework;
import connectivity_table;
import intra_molecular_potentials;
import bond_potential;
import molecule;
import system;
import simulationbox;
import thermobarostat;
import molecular_dynamics;
import randomnumbers;
import elastic_constants;
import minimization_options;
import minimization_baker;
import minimization_cell_layout;
import minimization_dof_layout;
import minimization_generalized_coordinates;
import minimization_internal_coordinate_hessian;
import dihedral_derivatives;
import phonon_dynamical_matrix;

namespace
{
Atom fractionalAtom(double3 position, std::size_t type)
{
  return Atom(position, 0.0, 1.0, 0, static_cast<std::uint16_t>(type), 0, 0, true);
}

// A chain of six carbon atoms as a mixed framework: a lab-fixed atom (or two), a rigid group of three atoms and two
// flexible atoms (or one). The system is as its constructor leaves it: it keeps no states of the rigid group.
System makeMixedFrameworkSystem(std::size_t numberOfFixedAtoms = 1)
{
  ForceField forceField({{"C", true, 12.0, 0.0, 0.0, 6, true}}, {{80.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 5.0, 5.0, 5.0, false, false, false);
  const SimulationBox box(14.0, 14.0, 14.0);
  const std::vector<Atom> atoms{
      fractionalAtom({4.0 / 14.0, 0.5, 0.5}, 0),  fractionalAtom({5.4 / 14.0, 0.52, 0.5}, 0),
      fractionalAtom({6.8 / 14.0, 0.48, 0.5}, 0), fractionalAtom({8.2 / 14.0, 0.52, 0.5}, 0),
      fractionalAtom({9.6 / 14.0, 0.5, 0.5}, 0),  fractionalAtom({11.0 / 14.0, 0.51, 0.5}, 0)};
  Framework framework(forceField, "mixed-chain", box, 1, atoms, atoms, int3(1, 1, 1));
  framework.rigid = false;
  if (numberOfFixedAtoms == 1)
  {
    framework.groups = {{FrameworkGroupType::Fixed, {0}},
                        {FrameworkGroupType::Rigid, {1, 2, 3}},
                        {FrameworkGroupType::Flexible, {4, 5}}};
    framework.atomGroupIds = {0, 1, 1, 1, 2, 2};
  }
  else
  {
    framework.groups = {{FrameworkGroupType::Fixed, {0, 1}},
                        {FrameworkGroupType::Rigid, {2, 3, 4}},
                        {FrameworkGroupType::Flexible, {5}}};
    framework.atomGroupIds = {0, 0, 1, 1, 1, 2};
  }
  framework.computeGroupRigidProperties(forceField);
  return System(forceField, box, false, 300.0, 1.0e4, 1.0, {framework}, {}, {}, {}, 5);
}

// A flexible chain of two unit cells along x (one harmonic bond per cell, through the cell boundary) with a
// single-site adsorbate: no charges and no bond dipoles.
System makeFlexibleChainSystem(int3 numberOfUnitCells)
{
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}, {"M", false, 16.0, 0.0, 0.0, 6, false}},
                        {{120.0, 3.4}, {100.0, 3.5}}, ForceField::MixingRule::Lorentz_Berthelot, 6.0, 6.0, 6.0, false,
                        false, false);
  const SimulationBox box(12.0, 12.0, 12.0);
  const std::size_t carbon = *forceField.findPseudoAtom("C");
  const std::size_t methaneLike = *forceField.findPseudoAtom("M");

  const std::vector<Atom> frameworkAtoms{fractionalAtom({0.05, 0.5, 0.5}, carbon),
                                         fractionalAtom({0.95, 0.5, 0.5}, carbon)};
  Framework framework(forceField, "chain", box, 1, frameworkAtoms, frameworkAtoms, numberOfUnitCells);
  framework.rigid = false;
  if (numberOfUnitCells.x == 1)
  {
    framework.intraMolecularPotentials.bonds.emplace_back(std::array<std::size_t, 2>{0, 1}, BondType::Harmonic,
                                                          std::vector<double>{1500.0, 1.2});
    framework.intraMolecularImageShifts.bonds.push_back({int3{0, 0, 0}, int3{-1, 0, 0}});
  }

  Component molecule(forceField, "single-site", 16.0, 1.0e6, 0.011,
                     {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, static_cast<std::uint16_t>(methaneLike), 0, false, false)},
                     ConnectivityTable(1), Potentials::IntraMolecularPotentials{}, 0, 0);
  molecule.rigid = false;

  System system(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {framework}, {molecule}, {}, {1}, 5);
  system.spanOfMoleculeAtoms()[0].position = double3(0.6, 7.3, 6.0);
  return system;
}

std::array<double, 9> entriesOf(const double3x3& matrix)
{
  return {matrix.ax, matrix.ay, matrix.az, matrix.bx, matrix.by, matrix.bz, matrix.cx, matrix.cy, matrix.cz};
}

// The cell of all the unit cells of a framework: the edges of its own cell, each times the number of unit cells
// along it.
double3x3 superCellOf(const Framework& framework)
{
  const double3x3& cell = framework.simulationBox.cell;
  return double3x3(static_cast<double>(framework.numberOfUnitCells.x) * cell[0],
                   static_cast<double>(framework.numberOfUnitCells.y) * cell[1],
                   static_cast<double>(framework.numberOfUnitCells.z) * cell[2]);
}
}  // namespace

// The two ends of the bracket of the shift are 1.16e308 and 1.37e308 here, and their sum is beyond the largest double.
// The middle was written as the sum of the two halves, which the build made half the sum again: an infinity, at which
// the search ended, and the offset below the lowest eigenvalue that it returned was infinite, so that there was no
// step. The root itself, 1.3726e308, is an ordinary number.
TEST(minimization_step_and_layout_fixes, the_baker_shift_is_found_between_ends_whose_sum_is_beyond_a_double)
{
  MinimizationOptions options{};
  options.maximumStepLength = 10.0;
  options.convergenceFactor = 0.0;
  const std::array<double, 4> hessian = {8.5e307, 0.0, 0.0, 8.6e307};
  const std::array<double, 2> gradient = {6.0e307, 6.0e307};
  const BakerStep step = computeBakerStep(hessian, gradient, options);
  ASSERT_EQ(step.negativeModes, 0u);
  ASSERT_TRUE(isFiniteValue(step.shift));
  // in units of 1e307: delta - 8.5 - 36 / delta - 36 / (delta + 0.1) = 0 gives delta = 13.726398498820264, the shift
  // 8.5 - delta and the step -6 / (delta + d_i)
  EXPECT_NEAR(step.shift / 1.0e307, -5.226398498820264, 1.0e-9);
  EXPECT_NEAR(step.displacement[0], -0.43711393054162599, 1.0e-9);
  EXPECT_NEAR(step.displacement[1], -0.43395248592841798, 1.0e-9);
}

// Eigenvalues of 1.5e308 and 1.6e308 with gradients of 0.5e308 and 1e308 along them: the bracket of the shift is
// between 1.65e308 and the largest double. (The Hessian has these eigenvalues from entries of half their size, in two
// blocks whose other eigenvalue is nought and has no gradient along it: with the threshold of a zero mode in the units
// of this Hessian those two modes take no part.) The root of the equation is 2.08e308, beyond the range, so that the
// offset can only come to rest at the largest double; it was an infinity, the shift minus infinity, and the step
// nought.
TEST(minimization_step_and_layout_fixes, the_baker_shift_of_a_bracket_up_to_the_largest_double_is_finite)
{
  MinimizationOptions options{};
  options.maximumStepLength = 10.0;
  options.convergenceFactor = 0.0;
  options.minimumEigenvalue = 1.0e300;
  const double p = 0.75e308;
  const double q = 0.80e308;
  const std::array<double, 16> hessian = {p, p, 0.0, 0.0, p, p, 0.0, 0.0, 0.0, 0.0, q, q, 0.0, 0.0, q, q};
  const double first = 0.5e308 / std::numbers::sqrt2;
  const double second = 1.0e308 / std::numbers::sqrt2;
  const std::array<double, 4> gradient = {first, first, second, second};
  const BakerStep step = computeBakerStep(hessian, gradient, options);
  ASSERT_EQ(step.negativeModes, 0u);
  ASSERT_EQ(step.zeroModes, 2u);
  EXPECT_NEAR(step.highestEigenvalue / 1.6e308, 1.0, 1.0e-12);
  EXPECT_TRUE(isFiniteValue(step.shift));
  EXPECT_LT(step.shift, 0.0);
  double descent = 0.0;
  for (std::size_t i = 0; i < 4; ++i)
  {
    ASSERT_TRUE(isFiniteValue(step.displacement[i])) << i;
    // (in units of 1e308, so that the sum is an ordinary number)
    descent += (gradient[i] / 1.0e308) * step.displacement[i];
  }
  EXPECT_GT(step.stepNorm, 0.1);
  EXPECT_LT(descent, -0.1);
}

// Along a stiff unstable mode with little gradient the step of the rational function is |e| / g long before it is
// held to the maximum: 1e310 for a curvature of -1e300 and a gradient of 1e-10, and 1e309 for -1e307 and 1e-2. The
// quotient was an infinity, and the step an infinity along the mode and not a number across it.
TEST(minimization_step_and_layout_fixes, a_baker_step_beyond_the_largest_double_is_held_to_the_maximum)
{
  {
    MinimizationOptions options{};
    options.maximumStepLength = 0.25;
    options.convergenceFactor = 0.0;
    // (tolerances far below the gradient along the unstable mode: it is a gradient, not rounding)
    options.rmsGradientTolerance = 1.0e-12;
    options.maxGradientTolerance = 1.0e-12;
    const std::array<double, 4> hessian = {-1.0e300, 0.0, 0.0, 2.0};
    for (const double along : {1.0e-10, -1.0e-10})
    {
      const std::array<double, 2> gradient = {along, 1.0};
      const BakerStep step = computeBakerStep(hessian, gradient, options);
      ASSERT_EQ(step.negativeModes, 1u) << along;
      ASSERT_TRUE(isFiniteValue(step.displacement[0]) && isFiniteValue(step.displacement[1])) << along;
      EXPECT_NEAR(step.displacement[0], along > 0.0 ? -0.25 : 0.25, 1.0e-12) << along;
      // (the step along the stable mode, -g / |e| = -1e-300, against one of 1e310: nothing of the held step)
      EXPECT_NEAR(step.displacement[1], 0.0, 1.0e-12) << along;
      EXPECT_NEAR(step.stepNorm, 0.25, 1.0e-12) << along;
      // the length before the hold is no number of a double: the largest one stands for it, so that the driver
      // does not take the step for one that has collapsed
      ASSERT_TRUE(isFiniteValue(step.unclampedStepNorm)) << along;
      EXPECT_GT(step.unclampedStepNorm, 1.0e300) << along;
    }
  }
  {
    // with the tolerances and the maximum step of the defaults
    const MinimizationOptions options{};
    const std::array<double, 4> hessian = {-1.0e307, 0.0, 0.0, 2.0};
    const std::array<double, 2> gradient = {1.0e-2, 0.0};
    const BakerStep step = computeBakerStep(hessian, gradient, options);
    ASSERT_EQ(step.negativeModes, 1u);
    ASSERT_TRUE(isFiniteValue(step.displacement[0]) && isFiniteValue(step.displacement[1]));
    EXPECT_NEAR(step.displacement[0], -options.maximumStepLength, 1.0e-12);
    EXPECT_NEAR(step.displacement[1], 0.0, 1.0e-12);
    EXPECT_NEAR(step.stepNorm, options.maximumStepLength, 1.0e-12);
    EXPECT_FALSE(step.converged);
  }
}

// Two unstable modes of the same curvature, each with a step beyond the largest double: the held step has the
// direction of the gradient in their plane, three to four here.
TEST(minimization_step_and_layout_fixes, a_baker_step_beyond_the_largest_double_keeps_its_direction)
{
  MinimizationOptions options{};
  options.maximumStepLength = 0.25;
  options.convergenceFactor = 0.0;
  options.rmsGradientTolerance = 1.0e-12;
  options.maxGradientTolerance = 1.0e-12;
  {
    const std::array<double, 4> hessian = {-1.0e300, 0.0, 0.0, -1.0e300};
    const std::array<double, 2> gradient = {3.0e-10, 4.0e-10};
    const BakerStep step = computeBakerStep(hessian, gradient, options);
    ASSERT_EQ(step.negativeModes, 2u);
    ASSERT_TRUE(isFiniteValue(step.displacement[0]) && isFiniteValue(step.displacement[1]));
    EXPECT_NEAR(step.displacement[0], -0.15, 1.0e-12);
    EXPECT_NEAR(step.displacement[1], -0.20, 1.0e-12);
    EXPECT_NEAR(step.stepNorm, 0.25, 1.0e-12);
  }
  {
    // Each of the two components is a number, |e| / (2 g) = 1.5e308, and the length of the two together is not: it
    // came out infinite, and the step was scaled down to nothing.
    const double curvature = 8.0e307;
    const double slope = 0.5 * (curvature / 1.5e308);
    const std::array<double, 4> hessian = {-curvature, 0.0, 0.0, -curvature};
    const std::array<double, 2> gradient = {slope, slope};
    const BakerStep step = computeBakerStep(hessian, gradient, options);
    ASSERT_EQ(step.negativeModes, 2u);
    ASSERT_TRUE(isFiniteValue(step.displacement[0]) && isFiniteValue(step.displacement[1]));
    EXPECT_NEAR(step.displacement[0], -0.25 / std::numbers::sqrt2, 1.0e-12);
    EXPECT_NEAR(step.displacement[1], -0.25 / std::numbers::sqrt2, 1.0e-12);
    EXPECT_NEAR(step.stepNorm, 0.25, 1.0e-12);
    ASSERT_TRUE(isFiniteValue(step.unclampedStepNorm));
    EXPECT_GT(step.unclampedStepNorm, 1.0e300);
  }
}

// The step is shortened by the maximum over the norm of its strain. A negative maximum made that a negative scale,
// which turned the whole step round, and nought took the step away; the input reader refuses both.
TEST(minimization_step_and_layout_fixes, a_cell_step_is_not_clipped_to_a_maximum_that_is_not_positive)
{
  const CellMinimizationLayout cellLayout =
      makeCellMinimizationLayout(CellMinimizationType::Anisotropic, MonoclinicAngleType::Beta);
  const MinimizationDofLayout layout = buildMinimizationDofLayout({}, {}, 0, cellLayout.size());
  ASSERT_EQ(layout.numDofs(), 3u);

  const std::vector<double> displacement = {0.3, 0.4, 0.0};
  // (not a number, from its bits: the build may hand on whatever it likes for one written as such)
  const double notANumber = std::bit_cast<double>(std::uint64_t{0x7FF8000000000000ull});
  for (const double maximum : {-0.1, 0.0, notANumber})
  {
    BakerStep step{};
    step.displacement = displacement;
    step.stepNorm = 0.5;
    EXPECT_THROW(clipCellStep(step, layout, cellLayout, maximum), std::invalid_argument);
    EXPECT_EQ(step.displacement, displacement);
    EXPECT_EQ(step.stepNorm, 0.5);
  }

  // a fixed cell has no strain to hold: the maximum is not looked at
  {
    const CellMinimizationLayout fixedCell =
        makeCellMinimizationLayout(CellMinimizationType::Fixed, MonoclinicAngleType::Beta);
    const MinimizationDofLayout fixedLayout = buildMinimizationDofLayout({}, {}, 0, 0);
    BakerStep step{};
    EXPECT_NO_THROW(clipCellStep(step, fixedLayout, fixedCell, -0.1));
  }

  // a strain of the diagonal (0.3, 0.4, 0) has a norm of 0.5: held to 0.1 it is a fifth
  {
    BakerStep step{};
    step.displacement = displacement;
    step.stepNorm = 0.5;
    clipCellStep(step, layout, cellLayout, 0.1);
    EXPECT_NEAR(step.displacement[0], 0.06, 1.0e-15);
    EXPECT_NEAR(step.displacement[1], 0.08, 1.0e-15);
    EXPECT_EQ(step.displacement[2], 0.0);
    EXPECT_NEAR(step.stepNorm, 0.1, 1.0e-15);
  }
  // a strain whose square is beyond a double: its norm came out infinite, and the step was scaled down to nothing
  {
    BakerStep step{};
    step.displacement = {3.0e200, 4.0e200, 0.0};
    step.stepNorm = 5.0e200;
    clipCellStep(step, layout, cellLayout, 0.1);
    EXPECT_NEAR(step.displacement[0], 0.06, 1.0e-15);
    EXPECT_NEAR(step.displacement[1], 0.08, 1.0e-15);
    EXPECT_EQ(step.displacement[2], 0.0);
    EXPECT_NEAR(step.stepNorm, 0.1, 1.0e-15);
  }
}

// The rigid groups of a mixed framework write the base of their six degrees of freedom into a table of as many
// entries as the layout was given framework atoms. With fewer than the framework has, nought by default, that was a
// write beyond the table.
TEST(minimization_step_and_layout_fixes, the_layout_of_a_mixed_framework_takes_all_of_its_atoms_or_none)
{
  const System system = makeMixedFrameworkSystem();
  const Framework& framework = *system.framework;
  ASSERT_TRUE(framework.isMixed());
  ASSERT_EQ(framework.atoms.size(), 6u);

  // all of them: two flexible atoms and one rigid group
  const MinimizationDofLayout whole = buildMinimizationDofLayout({}, {}, framework.atoms.size(), 0, &framework);
  EXPECT_EQ(whole.numDofs(), 12u);
  EXPECT_EQ(whole.rigidBodies().size(), 1u);
  EXPECT_FALSE(whole.frameworkAtomRigidComDof(0).has_value());
  EXPECT_TRUE(whole.frameworkAtomRigidComDof(1).has_value());
  EXPECT_TRUE(whole.frameworkAtomDof(4, MinimizationDofAxis::X).has_value());

  // a part of them, or more than there are
  EXPECT_THROW(buildMinimizationDofLayout({}, {}, 2, 0, &framework), std::invalid_argument);
  EXPECT_THROW(buildMinimizationDofLayout({}, {}, framework.atoms.size() + 1, 0, &framework), std::invalid_argument);

  // a rigid group that names an atom the framework does not have
  {
    Framework broken = framework;
    broken.groups[1].atoms = {1, 2, 7};
    EXPECT_THROW(buildMinimizationDofLayout({}, {}, broken.atoms.size(), 0, &broken), std::invalid_argument);
  }

  // none of them, the default: the framework has no degrees of freedom, as a flexible one has none then
  const MinimizationDofLayout none = buildMinimizationDofLayout({}, {}, 0, 0, &framework);
  EXPECT_EQ(none.numDofs(), 0u);
  EXPECT_TRUE(none.rigidBodies().empty());
  EXPECT_FALSE(none.frameworkAtomRigidComDof(1).has_value());
  EXPECT_FALSE(none.frameworkAtomDof(4, MinimizationDofAxis::X).has_value());
}

// A system that was built and not prepared for dynamics keeps no states of the rigid groups of its framework. The
// kinetic virial read the velocity of the state all the same, beyond the end of an empty list. The group is one
// coupled point either way: without a state its velocity is that of the centre of mass of its atoms.
TEST(minimization_step_and_layout_fixes, the_kinetic_virial_of_a_rigid_framework_group_needs_no_group_state)
{
  System system = makeMixedFrameworkSystem();
  ASSERT_TRUE(system.frameworkGroupData.empty());
  const FrameworkGroup& group = system.framework->groups[1];
  ASSERT_TRUE(group.isRigidBody());

  const std::span<const Atom> atoms = system.spanOfFrameworkAtoms();
  const std::span<AtomDynamics> dynamics = system.spanOfFrameworkDynamics();
  const double atomMass = system.forceField.pseudoAtoms[atoms[0].type].mass;
  const double groupMass = 3.0 * atomMass;
  EXPECT_NEAR(group.mass, groupMass, 1.0e-12 * groupMass);

  // a rigid motion of the group: the velocity of its centre of mass and a rotation about it
  double3 centre{};
  for (const std::size_t atom : group.atoms) centre += atoms[atom].position;
  centre = centre / 3.0;
  const double3 velocity(0.3, -0.2, 0.4);
  const double3 angularVelocity(0.05, -0.02, 0.03);
  for (const std::size_t atom : group.atoms)
  {
    dynamics[atom].velocity = velocity + double3::cross(angularVelocity, atoms[atom].position - centre);
  }
  // (the lab-fixed atom does not move, whatever its velocity says)
  dynamics[0].velocity = double3(1.0, 1.0, 1.0);
  dynamics[4].velocity = double3(0.1, 0.0, -0.05);
  dynamics[5].velocity = double3(-0.2, 0.15, 0.0);

  const double expectedTrace = groupMass * double3::dot(velocity, velocity) +
                               atomMass * double3::dot(dynamics[4].velocity, dynamics[4].velocity) +
                               atomMass * double3::dot(dynamics[5].velocity, dynamics[5].velocity);
  const double expectedXY = groupMass * velocity.x * velocity.y +
                            atomMass * dynamics[4].velocity.x * dynamics[4].velocity.y +
                            atomMass * dynamics[5].velocity.x * dynamics[5].velocity.y;
  for (const BarostatCoupling coupling : {BarostatCoupling::Atomic, BarostatCoupling::Molecular})
  {
    const double3x3 withoutState = computeMolecularKineticVirial(system, coupling);
    EXPECT_NEAR(withoutState.trace(), expectedTrace, 1.0e-12 * expectedTrace);
    EXPECT_NEAR(withoutState.ay, expectedXY, 1.0e-12 * expectedTrace);
    EXPECT_NEAR(withoutState.bx, expectedXY, 1.0e-12 * expectedTrace);
  }

  // the same from the state of the group, when the system keeps it
  system.initializeFrameworkGroupData();
  ASSERT_EQ(system.frameworkGroupData.size(), 1u);
  system.frameworkGroupData[0].velocity = velocity;
  const double3x3 withState = computeMolecularKineticVirial(system, BarostatCoupling::Atomic);
  EXPECT_NEAR(withState.trace(), expectedTrace, 1.0e-12 * expectedTrace);
  EXPECT_NEAR(withState.ay, expectedXY, 1.0e-12 * expectedTrace);

  // states for another number of groups than the framework has are not those of this framework
  system.frameworkGroupData.resize(2);
  EXPECT_THROW(computeMolecularKineticVirial(system, BarostatCoupling::Atomic), std::invalid_argument);
}

// A displacement of the cell deforms the cell of the system. The framework has a cell of its own, that of one unit
// cell, and atoms of its own: they followed only where the framework has bond dipoles between fixed atoms, and
// stayed those of the starting cell for every other framework. They follow once, whatever the framework is made of.
TEST(minimization_step_and_layout_fixes, the_cell_of_every_framework_follows_the_cell_of_the_system)
{
  // a dipole on the first two atoms of the unit cell: between two fixed atoms or not
  const auto withDipole = [](System system)
  {
    system.framework->setBondDipoles({{0, 1, 0.2}});
    return system;
  };
  const auto rigidChain = []()
  {
    System system = makeFlexibleChainSystem(int3(2, 1, 1));
    system.framework->rigid = true;
    return system;
  };
  struct Case
  {
    std::string name;
    System system;
    std::size_t fixedDipoles;
    std::size_t mobileDipoles;
  };
  std::vector<Case> cases;
  cases.push_back({"flexible", makeFlexibleChainSystem(int3(2, 1, 1)), 0, 0});
  cases.push_back({"flexible, with bond dipoles", withDipole(makeFlexibleChainSystem(int3(2, 1, 1))), 0, 2});
  cases.push_back({"rigid", rigidChain(), 0, 0});
  cases.push_back({"rigid, with bond dipoles", withDipole(rigidChain()), 2, 0});
  cases.push_back({"mixed", makeMixedFrameworkSystem(), 0, 0});
  cases.push_back({"mixed, with a bond dipole", withDipole(makeMixedFrameworkSystem()), 0, 1});
  cases.push_back({"mixed, with a fixed bond dipole", withDipole(makeMixedFrameworkSystem(2)), 1, 0});

  for (Case& item : cases)
  {
    SCOPED_TRACE(item.name);
    System& system = item.system;
    ASSERT_EQ(system.framework->bondDipoles.size(), item.fixedDipoles);
    ASSERT_EQ(system.framework->mobileBondDipoles.size(), item.mobileDipoles);
    system.cellMinimizationType = CellMinimizationType::Regular;
    const CellMinimizationLayout cellLayout =
        makeCellMinimizationLayout(system.cellMinimizationType, system.monoclinicAngleType);
    const MinimizationDofLayout layout =
        buildMinimizationDofLayout(system.moleculeData, system.components, system.spanOfFrameworkAtoms().size(),
                                   cellLayout.size(), &*system.framework);

    const Framework before = *system.framework;
    const std::array<double, 9> cellBefore = entriesOf(system.simulationBox.cell);
    {
      const std::array<double, 9> unitCells = entriesOf(superCellOf(before));
      for (std::size_t i = 0; i < 9; ++i) ASSERT_NEAR(unitCells[i], cellBefore[i], 1.0e-12) << i;
    }

    std::vector<double> displacement(layout.numDofs(), 0.0);
    const std::array<double, 6> strain = {0.010, 0.004, -0.003, -0.020, 0.006, 0.015};
    for (std::size_t a = 0; a < strain.size(); ++a) displacement[*layout.cellDof(a)] = strain[a];
    // (two steps, as a minimization takes them)
    applyGeneralizedDisplacement(system, layout, displacement);
    applyGeneralizedDisplacement(system, layout, displacement);

    // the cell of the system has changed, by a percent of its edge at each step
    const std::array<double, 9> cellAfter = entriesOf(system.simulationBox.cell);
    EXPECT_GT(std::abs(cellAfter[0] - cellBefore[0]), 0.1);

    // The cell of the framework times its unit cells is the cell of the system (the two are the same deformation
    // of cells that were equal: rounding of products of lengths of some ten Angstrom, far below 1e-12).
    const Framework& after = *system.framework;
    const std::array<double, 9> unitCells = entriesOf(superCellOf(after));
    for (std::size_t i = 0; i < 9; ++i) EXPECT_NEAR(unitCells[i], cellAfter[i], 1.0e-12) << i;

    // the atoms of the framework keep their fractional positions in it
    const auto expectSame = [](const double3& is, const double3& was, std::size_t i)
    {
      EXPECT_NEAR(is.x, was.x, 1.0e-12) << i;
      EXPECT_NEAR(is.y, was.y, 1.0e-12) << i;
      EXPECT_NEAR(is.z, was.z, 1.0e-12) << i;
    };
    ASSERT_EQ(after.unitCellAtoms.size(), before.unitCellAtoms.size());
    for (std::size_t i = 0; i < after.unitCellAtoms.size(); ++i)
    {
      expectSame(after.simulationBox.inverseCell * after.unitCellAtoms[i].position,
                 before.simulationBox.inverseCell * before.unitCellAtoms[i].position, i);
    }
    ASSERT_EQ(after.atoms.size(), before.atoms.size());
    const double3x3 inverseBefore = superCellOf(before).inverse();
    const double3x3 inverseAfter = system.simulationBox.inverseCell;
    for (std::size_t i = 0; i < after.atoms.size(); ++i)
    {
      expectSame(inverseAfter * after.atoms[i].position, inverseBefore * before.atoms[i].position, i);
    }
    // and are where the atoms of the system are, which no displacement of their own has moved (the atoms of a rigid
    // group keep their distances and follow by the centre of the group)
    const std::span<const Atom> systemAtoms = system.spanOfFrameworkAtoms();
    ASSERT_EQ(systemAtoms.size(), after.atoms.size());
    for (std::size_t i = 0; i < after.atoms.size(); ++i)
    {
      if (after.isMixed() && after.groups[after.atomGroupIds[i]].isRigidBody()) continue;
      expectSame(systemAtoms[i].position, after.atoms[i].position, i);
    }
    // so do the fixed bond dipoles, halfway between their atoms
    ASSERT_EQ(after.bondDipoles.size(), before.bondDipoles.size());
    for (std::size_t i = 0; i < after.bondDipoles.size(); ++i)
    {
      expectSame(inverseAfter * after.bondDipoles[i].position, inverseBefore * before.bondDipoles[i].position, i);
    }
  }
}

// The same for the cell that the barostat of molecular dynamics moves: the framework had the cell the run started with,
// and the density grid of a unit cell was written with it, unless there are bond dipoles between fixed atoms.
TEST(minimization_step_and_layout_fixes, the_cell_of_every_framework_follows_the_barostat)
{
  std::vector<std::pair<std::string, System>> cases;
  cases.emplace_back("flexible", makeFlexibleChainSystem(int3(2, 1, 1)));
  cases.emplace_back("mixed", makeMixedFrameworkSystem());

  for (auto& [name, system] : cases)
  {
    SCOPED_TRACE(name);
    system.timeStep = 1.0e-4;
    if (system.framework->isMixed()) system.initializeFrameworkGroupData();
    system.thermobarostat =
        Thermobarostat(MolecularDynamicsEnsemble::NPT, CellMinimizationType::Isotropic, MonoclinicAngleType::Beta, 300.0,
                       system.pressure, system.timeStep, system.translationalDegreesOfFreedom, 3, 1, 1.0);
    RandomNumber random(8191);
    system.thermobarostat->initialize(random);
    system.thermobarostat->logVolumeVelocity = 10.0;
    system.precomputeTotalGradients();

    const Framework before = *system.framework;
    const double edgeBefore = system.simulationBox.cell.ax;
    for (std::size_t step = 0; step < 3; ++step) molecularDynamicsStep(system);
    EXPECT_GT(std::abs(system.simulationBox.cell.ax - edgeBefore), 1.0e-3);

    // the unit cells of the framework make up the cell of the system, and its atoms keep their places in it
    const std::array<double, 9> cell = entriesOf(system.simulationBox.cell);
    const std::array<double, 9> unitCells = entriesOf(superCellOf(*system.framework));
    for (std::size_t i = 0; i < 9; ++i) EXPECT_NEAR(unitCells[i], cell[i], 1.0e-12) << i;
    for (std::size_t i = 0; i < before.unitCellAtoms.size(); ++i)
    {
      const double3 is = system.framework->simulationBox.inverseCell * system.framework->unitCellAtoms[i].position;
      const double3 was = before.simulationBox.inverseCell * before.unitCellAtoms[i].position;
      EXPECT_LT((is - was).length(), 1.0e-12) << i;
    }
  }
}

// The signed angle of the dihedral coordinate of cos(phi) was the arc cosine of the cosine, which near cis and trans
// resolves the angle to about 1.5e-8 rad only: 1e-9 rad came out as nought. It is now taken from the sine and the
// cosine together, as the coordinate of the angle itself takes it.
TEST(minimization_step_and_layout_fixes, the_angle_of_the_dihedral_cosine_coordinate_is_resolved_at_cis_and_trans)
{
  // B at the origin and C on the z-axis; A in the xz-plane and D turned about the axis by the angle
  const double3 posA(1.1, 0.0, -0.4);
  const double3 posB(0.0, 0.0, 0.0);
  const double3 posC(0.0, 0.0, 1.5);
  const double pi = std::numbers::pi;
  for (const double turn : {1.0e-9, -1.0e-9, 1.0e-7, -1.0e-7, 0.3, -2.0, pi - 1.0e-7, -(pi - 1.0e-7), pi - 1.0e-9})
  {
    const double3 posD = posC + double3(0.9 * std::cos(turn), 0.9 * std::sin(turn), 0.5);
    const double reference = Potentials::dihedralAngle(posA, posB, posC, posD);
    // (the angle of this geometry is the turn, with one sign or the other)
    ASSERT_NEAR(std::abs(reference), std::abs(turn), 1.0e-15) << turn;

    const Minimization::InternalCoordinate coordinate =
        Minimization::dihedralInternalCoordinate(posA, posB, posC, posD);
    // (rounding of an angle of up to pi, 4e-16, in the two ways from the positions to the angle)
    EXPECT_NEAR(coordinate.phi, reference, 1.0e-14) << turn;
    EXPECT_NEAR(coordinate.value, std::cos(reference), 1.0e-15) << turn;
    // the sine has the sign of the angle, and is held 1e-8 away from nought
    EXPECT_NEAR(coordinate.sinPhi, std::copysign(std::max(1.0e-8, std::abs(std::sin(reference))), reference), 1.0e-14)
        << turn;
  }
}

// The sign of the angle from the cross product of the two arms across the bond is that of the exact derivatives of
// the angle (IUPAC), for any geometry.
TEST(minimization_step_and_layout_fixes, the_angle_of_the_dihedral_cosine_coordinate_has_the_sign_of_the_dihedral_angle)
{
  std::mt19937_64 generator(20260101);
  // (from the bits of the generator: the same numbers with every standard library)
  const auto uniform = [&generator]() { return 4.0 * (static_cast<double>(generator() >> 11) * 0x1.0p-53) - 2.0; };
  const auto point = [&uniform]()
  {
    const double x = uniform();
    const double y = uniform();
    const double z = uniform();
    return double3(x, y, z);
  };
  std::size_t positive = 0;
  std::size_t negative = 0;
  for (std::size_t trial = 0; trial < 1000; ++trial)
  {
    const double3 posA = point();
    const double3 posB = point();
    const double3 posC = point();
    const double3 posD = point();
    const double3 bond = posC - posB;
    const double3 armA = posA - posB;
    const double3 armD = posD - posC;
    const double sineA = double3::cross(armA, bond).length() / (armA.length() * bond.length());
    const double sineD = double3::cross(armD, bond).length() / (armD.length() * bond.length());
    // (an arm along the bond has no dihedral angle)
    if (!(sineA > 1.0e-6) || !(sineD > 1.0e-6)) continue;

    const Potentials::DihedralDerivatives reference =
        Potentials::dihedralAngleDerivatives(posA, posB, posC, posD, false);
    const Minimization::InternalCoordinate coordinate =
        Minimization::dihedralInternalCoordinate(posA, posB, posC, posD);
    // The angle is that of the parts of the two arms across the bond, each of which is known to a rounding error
    // over the sine of the angle between the arm and the bond. (The difference of two angles on either side of
    // trans is taken round the circle.)
    const double tolerance = 64.0 * std::numeric_limits<double>::epsilon() / (sineA * sineD);
    EXPECT_NEAR(std::remainder(coordinate.phi - reference.phi, 2.0 * std::numbers::pi), 0.0, tolerance) << trial;
    EXPECT_NEAR(coordinate.value, std::cos(reference.phi), tolerance) << trial;
    (reference.phi > 0.0 ? positive : negative) += 1;
  }
  // both signs are met
  EXPECT_GT(positive, 300u);
  EXPECT_GT(negative, 300u);
}

// Without a broadening the Gaussian of a mode has the width of a bin, and the range is padded by three widths on
// either side, which takes more than six bins. With six or fewer the padding was 3 span / bins against a width of
// a bin of the padded range: 1.5 widths for six bins and 3/7 of a width for one, so that up to 62 percent of the
// lowest and of the highest mode lay beyond the range. The density integrates to the number of branches, but for
// the tails beyond three widths: 0.135 percent on either side of a mode at the end of the range.
TEST(minimization_step_and_layout_fixes, a_density_of_states_of_few_bins_keeps_its_norm_without_a_broadening)
{
  const System system = makeFlexibleChainSystem(int3(1, 1, 1));
  const std::vector<PhononModes> gamma =
      computePhononDispersion(system, std::array<double3, 1>{double3(0, 0, 0)}, /*withoutDiscardedRotations=*/true);
  ASSERT_EQ(gamma.size(), 1u);
  const double branches = static_cast<double>(gamma.front().eigenvalues.size());
  ASSERT_GT(branches, 0.0);

  // the lowest and the highest frequency of the modes of the mesh
  double lowest = std::numeric_limits<double>::max();
  double highest = std::numeric_limits<double>::lowest();
  {
    std::vector<double3> points;
    for (int i = 0; i < 3; ++i) points.emplace_back(static_cast<double>(i) / 3.0, 0.0, 0.0);
    for (const PhononModes& mode : computePhononDispersion(system, points, /*withoutDiscardedRotations=*/true))
    {
      for (const double frequency : phononFrequenciesWavenumber(mode.eigenvalues))
      {
        lowest = std::min(lowest, frequency);
        highest = std::max(highest, frequency);
      }
    }
  }
  const double span = highest - lowest;
  ASSERT_GT(span, 0.0);

  for (const std::size_t bins : {1uz, 2uz, 3uz, 6uz, 7uz, 60uz})
  {
    for (const double broadening : {0.0, -1.0})
    {
      const PhononDensityOfStates dos = computePhononDensityOfStates(system, int3(3, 1, 1), bins, broadening);
      ASSERT_EQ(dos.frequency.size(), bins);
      ASSERT_EQ(dos.dos.size(), bins);
      // The range lies three widths of the Gaussian below the lowest and above the highest mode, and the centre of
      // the first bin half a bin above its lower end. The width is that of a bin of the padded range for more than
      // six bins, and that of a bin of the range of the frequencies for fewer.
      const double width = bins > 6 ? span / static_cast<double>(bins - 6) : span / static_cast<double>(bins);
      const double binWidth = (span + 6.0 * width) / static_cast<double>(bins);
      EXPECT_NEAR(dos.frequency.front(), lowest - 3.0 * width + 0.5 * binWidth, 1.0e-9 * span) << bins;

      double integral = 0.0;
      for (const double value : dos.dos)
      {
        EXPECT_GE(value, 0.0);
        integral += value * binWidth;
      }
      EXPECT_LE(integral, branches * (1.0 + 1.0e-12)) << bins << " bins, broadening " << broadening;
      EXPECT_GT(integral, branches * (1.0 - 2.0 * 0.00135)) << bins << " bins, broadening " << broadening;
    }
  }
}
