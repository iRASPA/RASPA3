#include <gtest/gtest.h>

import std;

import atom;
import bend_potential;
import bond_potential;
import component;
import connectivity_table;
import double3;
import double3x3;
import forcefield;
import elastic_constants;
import framework;
import generalized_hessian;
import interactions_polarization_derivatives;
import intra_molecular_potentials;
import int3;
import minimization_cell_layout;
import minimization_dof_layout;
import minimization_evaluate_derivatives;
import minimization_generalized_coordinates;
import minimization;
import minimization_options;
import molecule;
import simulationbox;
import simd_quatd;
import system;
import torsion_potential;
import vdwparameters;
import van_der_waals_potential;

namespace
{
struct Evaluation
{
  double energy{};
  std::vector<double> gradient;
  std::vector<double> hessian;
};

Evaluation evaluate(System& system, const MinimizationDofLayout& layout)
{
  GeneralizedHessian hessian(layout.numDofs(), 0);
  std::vector<double> gradient(layout.numDofs());
  DerivativeCapabilities capabilities{.energy = true, .gradient = true, .hessianPositionPosition = true};
  DerivativeResults results{.gradient = gradient, .hessian = hessian};
  evaluateDerivatives(system, layout, capabilities, results);
  return Evaluation{results.energy, gradient,
                    std::vector<double>(hessian.positionPosition().begin(), hessian.positionPosition().end())};
}

void useSecondOrderTaylorShiftedLennardJones(ForceField& forceField)
{
  for (VDWParameters& parameters : forceField.data)
  {
    if (parameters.type == VDWParameters::Type::LennardJones)
    {
      parameters.type = VDWParameters::Type::LennardJonesSecondOrderTaylorShifted;
    }
  }
  forceField.preComputeDerivedParameters();
  forceField.preComputePotentialShift();
}

System makeLennardJonesPair(CellMinimizationType type)
{
  ForceField forceField = ForceField::makeZeoliteForceField(10.0, true, false, true);
  useSecondOrderTaylorShiftedLennardJones(forceField);
  Component methane = Component::makeMethane(forceField, 0);
  methane.rigid = false;
  System system =
      System(forceField, SimulationBox(24.0, 22.0, 20.0), false, 300.0, 2.0e5, 1.0, {}, {methane}, {}, {2}, 5);
  system.spanOfMoleculeAtoms()[0].position = double3(8.1, 9.3, 10.2);
  system.spanOfMoleculeAtoms()[1].position = double3(11.8, 10.7, 9.6);
  system.cellMinimizationType = type;
  return system;
}

ForceField makeChargedForceField()
{
  return ForceField({{"P", false, 15.0, 0.8, 0.0, 8, false}, {"N", false, 14.0, -0.8, 0.0, 8, false}},
                    {{60.0, 3.0}, {40.0, 3.2}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, true, false,
                    true);
}

System makeChargedPair()
{
  ForceField forceField = makeChargedForceField();
  Component positive =
      Component(forceField, "positive", 100.0, 1e6, 0.2, {Atom({0.0, 0.0, 0.0}, 0.8, 1.0, 0, 0, 0, false, false)},
                ConnectivityTable(1), Potentials::IntraMolecularPotentials{}, 5, 21);
  Component negative =
      Component(forceField, "negative", 100.0, 1e6, 0.2, {Atom({0.0, 0.0, 0.0}, -0.8, 1.0, 0, 1, 0, false, false)},
                ConnectivityTable(1), Potentials::IntraMolecularPotentials{}, 5, 21);
  positive.rigid = false;
  negative.rigid = false;
  System system = System(forceField, SimulationBox(23.0, 21.0, 19.0), false, 300.0, 1.5e5, 1.0, {},
                         {positive, negative}, {}, {1, 1}, 5);
  system.spanOfMoleculeAtoms()[0].position = double3(7.3, 9.1, 8.4);
  system.spanOfMoleculeAtoms()[1].position = double3(12.2, 11.4, 10.7);
  system.cellMinimizationType = CellMinimizationType::Regular;
  return system;
}

void regenerateRigidMolecule(System& system, std::size_t moleculeIndex)
{
  Molecule& molecule = system.moleculeData[moleculeIndex];
  const Component& component = system.components[molecule.componentId];
  const double3x3 rotation = double3x3::buildRotationMatrixInverse(molecule.orientation);
  for (std::size_t atom = 0; atom < molecule.numberOfAtoms; ++atom)
  {
    system.spanOfMoleculeAtoms()[molecule.atomIndex + atom].position =
        molecule.centerOfMassPosition + rotation * component.atoms[atom].position;
  }
}

System makeRigidChargedPair()
{
  ForceField forceField = makeChargedForceField();
  Component molecule = Component(
      forceField, "rigid-neutral", 100.0, 1e6, 0.2,
      {Atom({-1.0, 0.0, 0.0}, -0.4, 1.0, 0, 1, 0, false, false), Atom({0.0, 0.0, 0.0}, 0.8, 1.0, 0, 0, 0, false, false),
       Atom({1.0, 0.0, 0.0}, -0.4, 1.0, 0, 1, 0, false, false)},
      ConnectivityTable(3), Potentials::IntraMolecularPotentials{}, 5, 21);
  molecule.rigid = true;
  System system =
      System(forceField, SimulationBox(23.0, 21.0, 19.0), false, 300.0, 1.5e5, 1.0, {}, {molecule}, {}, {2}, 5);
  system.moleculeData[0].centerOfMassPosition = double3(7.3, 9.1, 8.4);
  system.moleculeData[1].centerOfMassPosition = double3(12.2, 11.4, 10.7);
  system.moleculeData[0].orientation = simd_quatd::fromAxisAngle(0.35, double3(0.0, 1.0, 0.0));
  system.moleculeData[1].orientation = simd_quatd::fromAxisAngle(-0.27, double3(0.0, 0.0, 1.0));
  regenerateRigidMolecule(system, 0);
  regenerateRigidMolecule(system, 1);
  system.cellMinimizationType = CellMinimizationType::Regular;
  return system;
}

// Two flexible, polarizable single-atom ions in a box (no framework): the polarization field is entirely
// real-space, so this validates the analytic real-space cell-strain derivatives (stress, position-strain,
// strain-strain), including the many-body Term A coupling.
System makePolarizableFlexiblePair()
{
  ForceField forceField({{"P", false, 15.0, 0.8, 1.5, 8, false}, {"N", false, 14.0, -0.8, 1.2, 8, false}},
                        {{60.0, 3.0}, {40.0, 3.2}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, true, false,
                        true);
  forceField.computePolarization = true;
  forceField.omitInterPolarization = false;
  forceField.omitInterInteractions = false;
  Component positive =
      Component(forceField, "positive", 100.0, 1e6, 0.2, {Atom({0.0, 0.0, 0.0}, 0.8, 1.0, 0, 0, 0, false, false)},
                ConnectivityTable(1), Potentials::IntraMolecularPotentials{}, 5, 21);
  Component negative =
      Component(forceField, "negative", 100.0, 1e6, 0.2, {Atom({0.0, 0.0, 0.0}, -0.8, 1.0, 0, 1, 0, false, false)},
                ConnectivityTable(1), Potentials::IntraMolecularPotentials{}, 5, 21);
  positive.rigid = false;
  negative.rigid = false;
  System system = System(forceField, SimulationBox(23.0, 21.0, 19.0), false, 300.0, 1.5e5, 1.0, {},
                         {positive, negative}, {}, {1, 1}, 5);
  system.spanOfMoleculeAtoms()[0].position = double3(7.3, 9.1, 8.4);
  system.spanOfMoleculeAtoms()[1].position = double3(12.2, 11.4, 10.7);
  system.cellMinimizationType = CellMinimizationType::Regular;
  return system;
}

// A rigid charged framework plus two flexible, polarizable ions with Ewald: the polarization field now has
// a fixed-framework reciprocal (structure-factor) contribution in addition to the real-space part, so this
// validates the analytic reciprocal-space (k / volume) cell-strain derivatives.
System makePolarizableRigidFrameworkPair()
{
  ForceField forceField({{"P", false, 15.0, 0.4, 1.5, 8, false}, {"N", false, 14.0, -0.4, 1.2, 8, false}},
                        {{60.0, 3.0}, {40.0, 3.2}}, ForceField::MixingRule::Lorentz_Berthelot, 11.0, 11.0, 11.0, true,
                        false, true);
  forceField.computePolarization = true;
  forceField.omitInterPolarization = false;
  forceField.omitInterInteractions = false;
  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.3;
  forceField.numberOfWaveVectors = int3(8, 8, 8);

  const SimulationBox box(24.0, 24.0, 24.0);
  const std::size_t typeP = *forceField.findPseudoAtom("P");
  const std::size_t typeN = *forceField.findPseudoAtom("N");

  std::vector<Atom> frameworkAtoms{Atom({0.25, 0.5, 0.5}, 0.4, 1.0, 0, static_cast<std::uint16_t>(typeP), 0, 0, true),
                                   Atom({0.75, 0.5, 0.5}, -0.4, 1.0, 0, static_cast<std::uint16_t>(typeN), 0, 0, true)};
  Framework framework(forceField, "rigid-charged", box, 1, frameworkAtoms, frameworkAtoms, int3(1, 1, 1));
  framework.rigid = true;

  Component cation(forceField, "cation", 30.0, 1.0e6, 0.011,
                   {Atom({0.0, 0.0, 0.0}, 0.4, 1.0, 0, static_cast<std::uint16_t>(typeP), 0, false, false)},
                   ConnectivityTable(1), Potentials::IntraMolecularPotentials{}, 0, 0);
  cation.rigid = false;
  Component anion(forceField, "anion", 30.0, 1.0e6, 0.011,
                  {Atom({0.0, 0.0, 0.0}, -0.4, 1.0, 0, static_cast<std::uint16_t>(typeN), 0, false, false)},
                  ConnectivityTable(1), Potentials::IntraMolecularPotentials{}, 0, 0);
  anion.rigid = false;

  System system(forceField, box, false, 300.0, 1e4, 1.0, {framework}, {cation, anion}, {}, {1, 1}, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  atoms[0].position = double3(6.0, 14.0, 12.0);
  atoms[1].position = double3(9.0, 11.5, 13.5);
  system.cellMinimizationType = CellMinimizationType::Regular;
  return system;
}

// A rigid, polarizable three-site molecule pair in a box (no framework): the polarizable field points sit
// off the center of mass, so this validates the analytic real-space cell-strain derivatives for rigid
// molecules (center-of-mass separation arm; pure force change projected onto center-of-mass and orientation
// DOFs plus the B_a . grad kinematic term).
System makePolarizableRigidMoleculePair()
{
  ForceField forceField({{"P", false, 15.0, 0.8, 1.5, 8, false}, {"N", false, 14.0, -0.4, 1.2, 8, false}},
                        {{60.0, 3.0}, {40.0, 3.2}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, true, false,
                        true);
  forceField.computePolarization = true;
  forceField.omitInterPolarization = false;
  forceField.omitInterInteractions = false;
  const std::size_t typeP = *forceField.findPseudoAtom("P");
  const std::size_t typeN = *forceField.findPseudoAtom("N");
  Component molecule =
      Component(forceField, "rigid-polar", 100.0, 1e6, 0.2,
                {Atom({-1.0, 0.0, 0.0}, -0.4, 1.0, 0, static_cast<std::uint16_t>(typeN), 0, false, false),
                 Atom({0.0, 0.0, 0.0}, 0.8, 1.0, 0, static_cast<std::uint16_t>(typeP), 0, false, false),
                 Atom({1.0, 0.0, 0.0}, -0.4, 1.0, 0, static_cast<std::uint16_t>(typeN), 0, false, false)},
                ConnectivityTable(3), Potentials::IntraMolecularPotentials{}, 5, 21);
  molecule.rigid = true;
  System system =
      System(forceField, SimulationBox(23.0, 21.0, 19.0), false, 300.0, 1.5e5, 1.0, {}, {molecule}, {}, {2}, 5);
  system.moleculeData[0].centerOfMassPosition = double3(7.3, 9.1, 8.4);
  system.moleculeData[1].centerOfMassPosition = double3(12.2, 11.4, 10.7);
  system.moleculeData[0].orientation = simd_quatd::fromAxisAngle(0.35, double3(0.0, 1.0, 0.0));
  system.moleculeData[1].orientation = simd_quatd::fromAxisAngle(-0.27, double3(0.0, 0.0, 1.0));
  regenerateRigidMolecule(system, 0);
  regenerateRigidMolecule(system, 1);
  system.cellMinimizationType = CellMinimizationType::Regular;
  return system;
}

// A rigid, polarizable three-site molecule inside a rigid charged framework with Ewald: the polarizable
// field points belong to a rigid molecule, so this validates the reciprocal-space cell-strain derivatives
// including the body-offset phase terms of a rigid field point (the phase k.r_A deforms only via the COM).
// The molecule atoms are left uncharged (only polarizable): the framework reciprocal field is still sampled
// at the rigid molecule atoms, but the (separately validated) framework-molecule Ewald charge interaction is
// switched off so this test isolates the polarization reciprocal contribution.
System makePolarizableRigidMoleculeInFramework()
{
  ForceField forceField({{"P", false, 15.0, 0.4, 1.5, 8, false}, {"N", false, 14.0, -0.4, 1.2, 8, false}},
                        {{60.0, 3.0}, {40.0, 3.2}}, ForceField::MixingRule::Lorentz_Berthelot, 11.0, 11.0, 11.0, true,
                        false, true);
  forceField.computePolarization = true;
  forceField.omitInterPolarization = false;
  forceField.omitInterInteractions = false;
  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.3;
  forceField.numberOfWaveVectors = int3(8, 8, 8);

  const SimulationBox box(24.0, 24.0, 24.0);
  const std::size_t typeP = *forceField.findPseudoAtom("P");
  const std::size_t typeN = *forceField.findPseudoAtom("N");

  std::vector<Atom> frameworkAtoms{Atom({0.25, 0.5, 0.5}, 0.4, 1.0, 0, static_cast<std::uint16_t>(typeP), 0, 0, true),
                                   Atom({0.75, 0.5, 0.5}, -0.4, 1.0, 0, static_cast<std::uint16_t>(typeN), 0, 0, true)};
  Framework framework(forceField, "rigid-charged", box, 1, frameworkAtoms, frameworkAtoms, int3(1, 1, 1));
  framework.rigid = true;

  Component molecule =
      Component(forceField, "rigid-polar", 30.0, 1.0e6, 0.011,
                {Atom({-1.0, 0.0, 0.0}, 0.0, 1.0, 0, static_cast<std::uint16_t>(typeN), 0, false, false),
                 Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, static_cast<std::uint16_t>(typeP), 0, false, false),
                 Atom({1.0, 0.0, 0.0}, 0.0, 1.0, 0, static_cast<std::uint16_t>(typeN), 0, false, false)},
                ConnectivityTable(3), Potentials::IntraMolecularPotentials{}, 0, 0);
  molecule.rigid = true;

  System system(forceField, box, false, 300.0, 1e4, 1.0, {framework}, {molecule}, {}, {1}, 5);
  system.moleculeData[0].centerOfMassPosition = double3(12.0, 6.0, 12.0);
  system.moleculeData[0].orientation = simd_quatd::fromAxisAngle(0.5, double3(0.57735, 0.57735, 0.57735));
  regenerateRigidMolecule(system, 0);
  system.cellMinimizationType = CellMinimizationType::Regular;
  return system;
}

// Finite-difference check of the polarization cell-strain derivatives in isolation: it differences only the
// polarization energy of computePolarizationDerivatives under a homogeneous cell deformation, so it validates
// the analytic polarization stress (cellGradient) and strain-strain block directly, without depending on the
// other interactions' cell-strain Hessians (the framework-molecule Ewald/vdW rigid-body strain Hessian is a
// separate, pre-existing code path).
void expectPolarizationStrainMatchesFiniteDifference(System system, double gradientTolerance,
                                                     double hessianTolerance)
{
  const CellMinimizationLayout cellLayout =
      makeCellMinimizationLayout(system.cellMinimizationType, system.monoclinicAngleType);
  const std::size_t numberOfFrameworkAtoms = system.spanOfFrameworkAtoms().size();
  const std::size_t numberOfMoleculeAtoms = system.spanOfMoleculeAtoms().size();
  const bool flexibleFramework = system.framework.has_value() && !system.framework->rigid;
  const std::size_t frameworkDofs = flexibleFramework ? numberOfFrameworkAtoms : 0;
  const MinimizationDofLayout layout =
      buildMinimizationDofLayout(system.moleculeData, system.components, frameworkDofs, cellLayout.size());

  std::vector<std::uint8_t> movable(numberOfFrameworkAtoms + numberOfMoleculeAtoms, 0);
  for (std::size_t atom = 0; atom < numberOfFrameworkAtoms; ++atom) movable[atom] = flexibleFramework ? 1 : 0;
  for (std::size_t atom = 0; atom < numberOfMoleculeAtoms; ++atom) movable[numberOfFrameworkAtoms + atom] = 1;

  const Interactions::PolarizationDerivatives reference =
      Interactions::computePolarizationDerivatives(system, movable, cellLayout.bases);
  constexpr double delta = 2.0e-5;

  const auto polarizationEnergy = [&](const std::vector<double>& displacement)
  {
    System deformed = system;
    applyGeneralizedDisplacement(deformed, layout, displacement);
    return Interactions::computePolarizationDerivatives(deformed, movable).energy;
  };
  // Evaluate the reference along the same deformation path (zero displacement) so the rigid-molecule
  // regeneration in applyGeneralizedDisplacement does not introduce a constant offset in the 2-point
  // diagonal second difference.
  const double referenceEnergy = polarizationEnergy(std::vector<double>(layout.numDofs(), 0.0));

  const std::size_t n = cellLayout.size();
  for (std::size_t a = 0; a < n; ++a)
  {
    const std::size_t columnA = *layout.cellDof(a);
    std::vector<double> plus(layout.numDofs(), 0.0);
    std::vector<double> minus(layout.numDofs(), 0.0);
    plus[columnA] = delta;
    minus[columnA] = -delta;
    const double ePlus = polarizationEnergy(plus);
    const double eMinus = polarizationEnergy(minus);

    const double numericalGradient = (ePlus - eMinus) / (2.0 * delta);
    const double gradientScale = std::max({1.0, std::abs(numericalGradient), std::abs(reference.cellGradient[a])});
    EXPECT_NEAR(reference.cellGradient[a], numericalGradient, gradientTolerance * gradientScale) << "strain a=" << a;

    for (std::size_t b = 0; b < n; ++b)
    {
      double numericalHessian{};
      if (a == b)
      {
        numericalHessian = (ePlus - 2.0 * referenceEnergy + eMinus) / (delta * delta);
      }
      else
      {
        const std::size_t columnB = *layout.cellDof(b);
        std::vector<double> pp(layout.numDofs(), 0.0);
        std::vector<double> pm(layout.numDofs(), 0.0);
        std::vector<double> mp(layout.numDofs(), 0.0);
        std::vector<double> mm(layout.numDofs(), 0.0);
        pp[columnA] = pp[columnB] = delta;
        pm[columnA] = delta;
        pm[columnB] = -delta;
        mp[columnA] = -delta;
        mp[columnB] = delta;
        mm[columnA] = mm[columnB] = -delta;
        numericalHessian = (polarizationEnergy(pp) - polarizationEnergy(pm) - polarizationEnergy(mp) +
                            polarizationEnergy(mm)) /
                           (4.0 * delta * delta);
      }
      const double analyticHessian = reference.strainStrain[a * n + b];
      const double hessianScale = std::max({1.0, std::abs(numericalHessian), std::abs(analyticHessian)});
      EXPECT_NEAR(analyticHessian, numericalHessian, hessianTolerance * hessianScale)
          << "strain a=" << a << " b=" << b;
    }
  }
}

void expectCellDerivativesMatchFiniteDifference(System system, double gradientTolerance, double hessianTolerance)
{
  const CellMinimizationLayout cellLayout =
      makeCellMinimizationLayout(system.cellMinimizationType, system.monoclinicAngleType);
  const std::size_t frameworkDofs =
      system.framework && !system.framework->rigid ? system.spanOfFrameworkAtoms().size() : 0;
  const MinimizationDofLayout layout =
      buildMinimizationDofLayout(system.moleculeData, system.components, frameworkDofs, cellLayout.size());
  const Evaluation reference = evaluate(system, layout);
  // (the mixed second difference divides the round-off of four energies by 4 delta^2: at 2e-5 that noise was
  // 0.6 percent of one element of the polarization Hessian, past the tolerance, in a build that rounds otherwise)
  constexpr double delta = 5.0e-5;

  for (std::size_t cellCoordinate = 0; cellCoordinate < cellLayout.size(); ++cellCoordinate)
  {
    const std::size_t column = *layout.cellDof(cellCoordinate);
    std::vector<double> plusDisplacement(layout.numDofs(), 0.0);
    std::vector<double> minusDisplacement(layout.numDofs(), 0.0);
    plusDisplacement[column] = delta;
    minusDisplacement[column] = -delta;
    System plusSystem = system;
    System minusSystem = system;
    applyGeneralizedDisplacement(plusSystem, layout, plusDisplacement);
    applyGeneralizedDisplacement(minusSystem, layout, minusDisplacement);
    const Evaluation plus = evaluate(plusSystem, layout);
    const Evaluation minus = evaluate(minusSystem, layout);

    const double numericalGradient = (plus.energy - minus.energy) / (2.0 * delta);
    const double gradientScale = std::max({1.0, std::abs(numericalGradient), std::abs(reference.gradient[column])});
    EXPECT_NEAR(reference.gradient[column], numericalGradient, gradientTolerance * gradientScale)
        << "cell coordinate=" << cellCoordinate;

    for (std::size_t row = 0; row < layout.numDofs(); ++row)
    {
      double numericalHessian{};
      if (row == column)
      {
        numericalHessian = (plus.energy - 2.0 * reference.energy + minus.energy) / (delta * delta);
      }
      else
      {
        std::vector<double> pp(layout.numDofs(), 0.0);
        std::vector<double> pm(layout.numDofs(), 0.0);
        std::vector<double> mp(layout.numDofs(), 0.0);
        std::vector<double> mm(layout.numDofs(), 0.0);
        pp[row] = pp[column] = delta;
        pm[row] = delta;
        pm[column] = -delta;
        mp[row] = -delta;
        mp[column] = delta;
        mm[row] = mm[column] = -delta;
        System ppSystem = system;
        System pmSystem = system;
        System mpSystem = system;
        System mmSystem = system;
        applyGeneralizedDisplacement(ppSystem, layout, pp);
        applyGeneralizedDisplacement(pmSystem, layout, pm);
        applyGeneralizedDisplacement(mpSystem, layout, mp);
        applyGeneralizedDisplacement(mmSystem, layout, mm);
        numericalHessian = (evaluate(ppSystem, layout).energy - evaluate(pmSystem, layout).energy -
                            evaluate(mpSystem, layout).energy + evaluate(mmSystem, layout).energy) /
                           (4.0 * delta * delta);
      }
      const double analyticHessian = reference.hessian[row * layout.numDofs() + column];
      const double hessianScale = std::max({1.0, std::abs(numericalHessian), std::abs(analyticHessian)});
      EXPECT_NEAR(analyticHessian, numericalHessian, hessianTolerance * hessianScale)
          << "row=" << row << " cell coordinate=" << cellCoordinate;
    }
  }
}
}  // namespace

TEST(minimization_variable_cell, symmetric_logarithmic_strain_layouts_and_aliases)
{
  EXPECT_EQ(makeCellMinimizationLayout(CellMinimizationType::Fixed, MonoclinicAngleType::Beta).size(), 0u);
  EXPECT_EQ(makeCellMinimizationLayout(CellMinimizationType::Isotropic, MonoclinicAngleType::Beta).size(), 1u);
  EXPECT_EQ(makeCellMinimizationLayout(CellMinimizationType::Anisotropic, MonoclinicAngleType::Beta).size(), 3u);
  EXPECT_EQ(makeCellMinimizationLayout(CellMinimizationType::Monoclinic, MonoclinicAngleType::Beta).size(), 4u);
  EXPECT_EQ(makeCellMinimizationLayout(CellMinimizationType::Regular, MonoclinicAngleType::Beta).size(), 6u);

  const CellMinimizationLayout regularAlias =
      makeCellMinimizationLayout(CellMinimizationType::RegularUpperTriangle, MonoclinicAngleType::Beta);
  const CellMinimizationLayout monoclinicAlias =
      makeCellMinimizationLayout(CellMinimizationType::MonoclinicUpperTriangle, MonoclinicAngleType::Gamma);
  EXPECT_TRUE(regularAlias.isCompatibilityAlias());
  EXPECT_TRUE(monoclinicAlias.isCompatibilityAlias());
  EXPECT_EQ(regularAlias.size(), 6u);
  EXPECT_EQ(monoclinicAlias.size(), 4u);
  EXPECT_DOUBLE_EQ(monoclinicAlias.bases.back().m12, 0.5);
  EXPECT_DOUBLE_EQ(monoclinicAlias.bases.back().m21, 0.5);
}

TEST(minimization_variable_cell, logarithmic_strain_preserves_positive_volume_and_rigid_geometry)
{
  ForceField forceField = ForceField::makeZeoliteForceField(10.0, true, false, true);
  Component co2 = Component::makeCO2(forceField, 0, false);
  System system = System(forceField, SimulationBox(20.0, 21.0, 22.0), false, 300.0, 0.0, 1.0, {}, {co2}, {}, {1}, 5);
  system.cellMinimizationType = CellMinimizationType::Regular;
  system.moleculeData[0].centerOfMassPosition = double3(8.0, 9.0, 10.0);
  const double initialBond =
      (system.spanOfMoleculeAtoms()[0].position - system.spanOfMoleculeAtoms()[1].position).length();
  const CellMinimizationLayout cellLayout =
      makeCellMinimizationLayout(system.cellMinimizationType, system.monoclinicAngleType);
  const MinimizationDofLayout layout =
      buildMinimizationDofLayout(system.moleculeData, system.components, 0, cellLayout.size());
  std::vector<double> displacement(layout.numDofs(), 0.0);
  displacement[*layout.cellDof(0)] = -0.2;
  displacement[*layout.cellDof(1)] = 0.08;
  displacement[*layout.cellDof(5)] = 0.1;
  applyGeneralizedDisplacement(system, layout, displacement);

  EXPECT_GT(system.simulationBox.volume, 0.0);
  const double finalBond =
      (system.spanOfMoleculeAtoms()[0].position - system.spanOfMoleculeAtoms()[1].position).length();
  EXPECT_NEAR(finalBond, initialBond, 1.0e-12);
}

TEST(minimization_variable_cell, all_cell_modes_vdw_gradient_and_hessian_match_finite_difference)
{
  for (CellMinimizationType type :
       {CellMinimizationType::Isotropic, CellMinimizationType::Anisotropic, CellMinimizationType::Monoclinic,
        CellMinimizationType::Regular, CellMinimizationType::RegularUpperTriangle,
        CellMinimizationType::MonoclinicUpperTriangle})
  {
    System system = makeLennardJonesPair(type);
    system.monoclinicAngleType = MonoclinicAngleType::Gamma;
    expectCellDerivativesMatchFiniteDifference(std::move(system), 2.0e-5, 2.0e-4);
  }
}

TEST(minimization_variable_cell, charged_regular_gradient_and_hessian_match_finite_difference)
{
  expectCellDerivativesMatchFiniteDifference(makeChargedPair(), 3.0e-4, 2.0e-3);
}

TEST(minimization_variable_cell, periodic_image_blocks_match_finite_difference)
{
  System system = makeLennardJonesPair(CellMinimizationType::Regular);
  system.spanOfMoleculeAtoms()[0].position = double3(0.7, 10.0, 10.0);
  system.spanOfMoleculeAtoms()[1].position = double3(23.0, 10.2, 9.8);
  expectCellDerivativesMatchFiniteDifference(std::move(system), 3.0e-5, 6.0e-4);
}

// A non-bonded intramolecular pair through a periodic image: the end sites of a flexible chain, stored 18.5 A
// apart (more than half the box), interact at the minimum image 5.5 A away. The affine cell derivatives are built
// from the stored positions and missed the image shift in the position-cell and cell-cell blocks.
TEST(minimization_variable_cell, periodic_intramolecular_pair_blocks_match_finite_difference)
{
  ForceField forceField = ForceField::makeZeoliteForceField(10.0, true, false, true);
  useSecondOrderTaylorShiftedLennardJones(forceField);
  const std::uint16_t type = Component::makeMethane(forceField, 0).atoms[0].type;
  // a three-site chain of two soft bonds at their rest length; its end sites the explicit pair
  ConnectivityTable connectivity(3);
  Potentials::IntraMolecularPotentials potentials{};
  for (std::size_t i = 0; i < 2; ++i)
  {
    connectivity[i, i + 1] = true;
    connectivity[i + 1, i] = true;
    potentials.bonds.push_back(BondPotential({i, i + 1}, BondType::Harmonic, {10.0, 9.25}));
  }
  Component chain(forceField, "chain", 190.6, 4599200.0, 0.011,
                  {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, type, 0, false, false),
                   Atom({9.25, 0.0, 0.0}, 0.0, 1.0, 0, type, 0, false, false),
                   Atom({18.5, 0.0, 0.0}, 0.0, 1.0, 0, type, 0, false, false)},
                  connectivity, potentials, 5, 21);
  chain.rigid = false;
  // (after the construction, which builds the non-bonded pairs of the component from its connectivity)
  chain.intraMolecularPotentials.vanDerWaals.push_back(
      VanDerWaalsPotential({0, 2}, VDWParameters::Type::LennardJones, {158.5, 3.72}, 1.0));
  System system(forceField, SimulationBox(24.0, 22.0, 20.0), false, 300.0, 2.0e5, 1.0, {}, {chain}, {}, {1}, 5);
  system.spanOfMoleculeAtoms()[0].position = double3(2.5, 10.0, 10.0);
  system.spanOfMoleculeAtoms()[1].position = double3(11.75, 10.2, 9.9);
  system.spanOfMoleculeAtoms()[2].position = double3(21.0, 10.4, 9.7);
  system.cellMinimizationType = CellMinimizationType::Regular;
  ASSERT_LT(system.computeTotalEnergies().intraVDW, -1.0);
  expectCellDerivativesMatchFiniteDifference(std::move(system), 3.0e-5, 6.0e-4);
}

TEST(minimization_variable_cell, periodic_framework_molecule_blocks_match_finite_difference)
{
  ForceField forceField = ForceField::makeZeoliteForceField(10.0, true, false, true);
  useSecondOrderTaylorShiftedLennardJones(forceField);
  Component methane = Component::makeMethane(forceField, 0);
  methane.rigid = false;
  const SimulationBox box(24.0, 22.0, 20.0);
  const Atom frameworkAtom({0.02, 0.45, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  Framework framework(forceField, "periodic-framework", box, 1, {frameworkAtom}, {frameworkAtom}, int3(1, 1, 1));
  framework.rigid = true;
  System system(forceField, box, false, 300.0, 2.0e5, 1.0, framework, {methane}, {}, {1}, 5);
  system.spanOfFrameworkAtoms()[0].position = double3(0.5, 10.0, 10.0);
  system.spanOfMoleculeAtoms()[0].position = double3(23.0, 10.2, 9.8);
  system.cellMinimizationType = CellMinimizationType::Regular;
  expectCellDerivativesMatchFiniteDifference(std::move(system), 3.0e-5, 8.0e-4);
}

TEST(minimization_variable_cell, periodic_framework_bond_blocks_match_finite_difference)
{
  ForceField forceField = ForceField::makeZeoliteForceField(10.0, true, false, true);
  const SimulationBox box(10.0, 10.0, 10.0);
  const Atom atomA({0.05, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  const Atom atomB({0.95, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  Framework framework(forceField, "periodic-bond", box, 1, {atomA, atomB}, {atomA, atomB}, int3(1, 1, 1));
  framework.rigid = false;
  framework.intraMolecularPotentials.bonds = {BondPotential({0, 1}, BondType::Harmonic, {2000.0, 1.2})};
  framework.intraMolecularImageShifts.bonds = {{{int3(0, 0, 0), int3(-1, 0, 0)}}};
  System system(forceField, box, false, 300.0, 0.0, 1.0, framework, {}, {}, {}, 5);
  system.spanOfFrameworkAtoms()[0].position = double3(0.5, 5.0, 5.0);
  system.spanOfFrameworkAtoms()[1].position = double3(9.5, 5.0, 5.0);
  system.cellMinimizationType = CellMinimizationType::Regular;
  expectCellDerivativesMatchFiniteDifference(std::move(system), 1.0e-6, 1.0e-3);
}

TEST(minimization_variable_cell, periodic_framework_bend_and_torsion_blocks_match_finite_difference)
{
  ForceField forceField = ForceField::makeZeoliteForceField(10.0, true, false, true);
  const SimulationBox box(10.0, 10.0, 10.0);
  const std::vector<Atom> atoms = {
      Atom({0.95, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true), Atom({0.05, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true),
      Atom({0.05, 0.6, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true), Atom({0.05, 0.6, 0.6}, 0.0, 1.0, 0, 0, 0, 0, true)};
  Framework framework(forceField, "periodic-bend-torsion", box, 1, atoms, atoms, int3(1, 1, 1));
  framework.rigid = false;
  framework.intraMolecularPotentials.bends = {BendPotential({0, 1, 2}, BendType::Harmonic, {1500.0, 100.0})};
  framework.intraMolecularPotentials.torsions = {
      TorsionPotential({0, 1, 2, 3}, TorsionType::TraPPE, {0.0, 120.0, -30.0, 200.0})};
  framework.intraMolecularImageShifts.bends = {{{int3(-1, 0, 0), int3(0, 0, 0), int3(0, 0, 0)}}};
  framework.intraMolecularImageShifts.torsions = {{{int3(-1, 0, 0), int3(0, 0, 0), int3(0, 0, 0), int3(0, 0, 0)}}};
  System system(forceField, box, false, 300.0, 0.0, 1.0, framework, {}, {}, {}, 5);
  system.spanOfFrameworkAtoms()[0].position = double3(9.5, 5.0, 5.0);
  system.spanOfFrameworkAtoms()[1].position = double3(0.5, 5.0, 5.0);
  system.spanOfFrameworkAtoms()[2].position = double3(0.5, 6.0, 5.0);
  system.spanOfFrameworkAtoms()[3].position = double3(0.5, 6.0, 6.0);
  system.cellMinimizationType = CellMinimizationType::Regular;
  expectCellDerivativesMatchFiniteDifference(std::move(system), 2.0e-5, 2.0e-3);
}

TEST(minimization_variable_cell, rigid_charged_mixed_blocks_match_finite_difference)
{
  expectCellDerivativesMatchFiniteDifference(makeRigidChargedPair(), 3.0e-4, 5.0e-3);
}

TEST(minimization_variable_cell, polarization_real_space_matches_finite_difference)
{
  expectCellDerivativesMatchFiniteDifference(makePolarizableFlexiblePair(), 3.0e-4, 3.0e-3);
}

TEST(minimization_variable_cell, polarization_reciprocal_framework_matches_finite_difference)
{
  expectCellDerivativesMatchFiniteDifference(makePolarizableRigidFrameworkPair(), 5.0e-4, 5.0e-3);
}

TEST(minimization_variable_cell, polarization_rigid_molecule_real_space_matches_finite_difference)
{
  expectCellDerivativesMatchFiniteDifference(makePolarizableRigidMoleculePair(), 3.0e-4, 5.0e-3);
}

// Isolated polarization stress + strain-strain for a rigid molecule (real-space only): a direct check of the
// analytic center-of-mass-arm derivatives independent of the other interactions' cell-strain Hessians.
TEST(minimization_variable_cell, polarization_rigid_molecule_real_space_strain_matches_finite_difference)
{
  expectPolarizationStrainMatchesFiniteDifference(makePolarizableRigidMoleculePair(), 3.0e-4, 3.0e-3);
}

// Isolated polarization stress + strain-strain for a rigid molecule sampling the fixed-framework reciprocal
// field: validates the rigid field-point body-offset phase terms of the reciprocal strain derivatives. The
// framework-molecule Ewald/vdW rigid-body strain Hessian (a separate, pre-existing path) is not exercised
// here because only the polarization energy is differenced.
TEST(minimization_variable_cell, polarization_rigid_molecule_reciprocal_strain_matches_finite_difference)
{
  expectPolarizationStrainMatchesFiniteDifference(makePolarizableRigidMoleculeInFramework(), 5.0e-4, 5.0e-3);
}

TEST(minimization_variable_cell, fixed_cell_keeps_original_layout_and_energy)
{
  System system = makeLennardJonesPair(CellMinimizationType::Fixed);
  const MinimizationDofLayout oldLayout = buildMinimizationDofLayout(system.moleculeData, system.components);
  const CellMinimizationLayout fixedLayout =
      makeCellMinimizationLayout(system.cellMinimizationType, system.monoclinicAngleType);
  const MinimizationDofLayout newLayout =
      buildMinimizationDofLayout(system.moleculeData, system.components, 0, fixedLayout.size());
  EXPECT_EQ(oldLayout.numDofs(), newLayout.numDofs());
  EXPECT_EQ(newLayout.numberOfCellDofs(), 0u);
  System oldSystem = system;
  System newSystem = system;
  EXPECT_DOUBLE_EQ(evaluate(oldSystem, oldLayout).energy, evaluate(newSystem, newLayout).energy);
}

TEST(minimization_variable_cell, driver_applies_a_clipped_cell_step)
{
  System system = makeLennardJonesPair(CellMinimizationType::Isotropic);
  const double initialVolume = system.simulationBox.volume;
  MinimizationOptions options{};
  options.maximumNumberOfSteps = 2;
  options.maximumStepLength = 0.2;
  options.maximumCellStepLength = 0.02;
  options.convergenceFactor = 0.0;
  options.rmsGradientTolerance = 1.0e-20;
  options.maxGradientTolerance = 1.0e-20;
  Minimization minimization(options, {system}, false);
  minimization.setup();
  EXPECT_THROW(minimization.runPhase(), std::runtime_error);
  EXPECT_GT(minimization.systems[0].simulationBox.volume, 0.0);
  EXPECT_NE(minimization.systems[0].simulationBox.volume, initialVolume);
}

namespace
{
// Use the production energy path, including the independent real and Fourier
// sums, as the oracle. Apply both increments in one exponential-map step.
void checkDipoleHessian(System system)
{
  system.cellMinimizationType = CellMinimizationType::Regular;
  system.pressure = 0.0;
  auto& ff = system.forceField;
  ff.automaticEwald = false;
  ff.EwaldAlpha = 0.3;
  ff.useEwaldRealSpaceTable = false;
  ff.numberOfWaveVectors = int3(3, 3, 3);
  ff.reciprocalCutOffSquared = 100.0;
  ff.reciprocalIntegerCutOffSquared = 27;
  if (ff.computePolarization && system.hasBondDipoles())
  {
    // Check the contracted pressure calculation against the derivative columns
    // of the full Hessian for all six strain components, including shear.
    const auto cell = makeCellMinimizationLayout(system.cellMinimizationType, system.monoclinicAngleType);
    const std::vector<std::uint8_t> movable(system.spanOfFrameworkAtoms().size() + system.spanOfMoleculeAtoms().size(), 1);
    for (bool molecular : {false, true})
    {
      const auto full = Interactions::computePolarizationDerivatives(system, movable, cell.bases, true, molecular);
      const auto pressure = Interactions::computePolarizationDerivatives(system, movable, cell.bases, false, molecular);
      EXPECT_NEAR(pressure.energy, full.energy, 1.e-10);
      EXPECT_TRUE(pressure.strainStrain.empty());
      for (std::size_t i = 0; i < cell.size(); ++i)
        EXPECT_NEAR(pressure.cellGradient[i], full.cellGradient[i], 1.e-10 * std::max(1.0, std::abs(full.cellGradient[i])))
            << "molecular=" << molecular << ", strain=" << i;
    }
    const auto energy = Interactions::computePolarizationDerivatives(system, movable, {}, false);
    EXPECT_NEAR(energy.energy, Interactions::computePolarizationDerivatives(system, movable).energy, 1.e-10);
  }
  const auto nf = system.framework && !system.framework->rigid ? system.spanOfFrameworkAtoms().size() : 0;
  const auto layout = buildMinimizationDofLayout(system.moleculeData, system.components, nf, 6,
                                                 nf ? &*system.framework : nullptr);
  const auto n = layout.numDofs();
  const auto reference = evaluate(system, layout);
  const auto energy = [&](std::size_t i, double di, std::size_t j, double dj)
  {
    auto copy = system;
    std::vector<double> step(n);
    step[i] += di;
    step[j] += dj;
    applyGeneralizedDisplacement(copy, layout, step);
    return copy.computeTotalEnergies().potentialEnergy();
  };
  constexpr double h = 2.e-4;
  const double initial = energy(0, 0, 0, 0);
  EXPECT_NEAR(reference.energy, initial, 1.e-7);
  for (std::size_t i = 0; i < n; ++i)
  {
    const double plus = energy(i, h, i, 0), minus = energy(i, -h, i, 0);
    const double gradient = (plus - minus) / (2 * h);
    EXPECT_NEAR(reference.gradient[i], gradient, 2.e-5 * std::max(1.0, std::abs(gradient))) << i;
    for (std::size_t j = 0; j <= i; ++j)
    {
      const double second =
          i == j
              ? (plus - 2 * initial + minus) / (h * h)
              : (energy(i, h, j, h) + energy(i, -h, j, -h) - energy(i, h, j, -h) - energy(i, -h, j, h)) / (4 * h * h);
      EXPECT_NEAR(reference.hessian[i * n + j], second, 2.e-3 + 2.e-5 * std::abs(second)) << i << " " << j;
      EXPECT_NEAR(reference.hessian[j * n + i], reference.hessian[i * n + j], 1.e-8) << i << " " << j;
    }
  }
}
}  // namespace

TEST(BondDipoles, FlexibleHessian)
{
  auto system = makeRigidChargedPair();
  system.components[0].rigid = false;
  // The first midpoint coincides with the central charge.
  system.components[0].bondDipoles = {{0, 2, 0.31}, {1, 2, -0.14}};
  system.spanOfMoleculeAtoms()[3].position.y += 0.3;
  checkDipoleHessian(std::move(system));
}

TEST(BondDipoles, RigidHessian)
{
  auto system = makeRigidChargedPair();
  system.components[0].bondDipoles = {{0, 1, -0.26}, {1, 2, 0.17}};
  checkDipoleHessian(std::move(system));
}

TEST(BondDipoles, MobileFrameworkHessian)
{
  auto pair = makeRigidChargedPair();
  auto& ff = pair.forceField;
  const std::vector<Atom> unit = {Atom({0.96, 0.46, 0.5}, 0.8, 1.0, 0, 0, 0, 0, true),
                                  Atom({0.04, 0.54, 0.5}, -0.8, 1.0, 0, 1, 0, 0, true)};
  Framework host(ff, "strain", SimulationBox(26, 28, 30), 1, unit, unit, {1, 1, 1});
  host.rigid = false;
  host.setBondDipoles({{0, 1, 0.31}});
  auto c = pair.components[0];
  c.bondDipoles = {{0, 1, -0.22}};
  System system(ff, std::nullopt, false, 300.0, 1.e4, 1.0, {host}, {c}, {}, {1}, 5);
  system.moleculeData[0].centerOfMassPosition = {5.7, 16, 16};
  system.moleculeData[0].orientation = pair.moleculeData[0].orientation;
  regenerateRigidMolecule(system, 0);
  checkDipoleHessian(system);
  system.forceField.computePolarization = true;
  system.forceField.omitInterPolarization = false;
  for (auto& type : system.forceField.pseudoAtoms) type.polarizability = 1.2;
  checkDipoleHessian(std::move(system));
}

TEST(BondDipoles, MixedFrameworkCellHessian)
{
  auto pair = makeRigidChargedPair();
  auto& ff = pair.forceField;
  const std::vector<Atom> unit = {Atom({0.96, 0.46, 0.5}, 0.4, 1.0, 0, 0, 0, 0, true),
                                  Atom({0.04, 0.52, 0.5}, -0.3, 1.0, 0, 1, 0, 0, true),
                                  Atom({0.08, 0.55, 0.55}, 0.2, 1.0, 0, 0, 0, 0, true),
                                  Atom({0.14, 0.51, 0.58}, -0.3, 1.0, 0, 1, 0, 0, true)};
  Framework host(ff, "strain", SimulationBox(26, 28, 30), 1, unit, unit, {1, 1, 1});
  host.rigid = false;
  host.groups = {{FrameworkGroupType::Fixed, {0}}, {FrameworkGroupType::Rigid, {1, 2}},
                 {FrameworkGroupType::Flexible, {3}}};
  host.atomGroupIds = {0, 1, 1, 2};
  host.computeGroupRigidProperties(ff);
  host.setBondDipoles({{0, 1, 0.31}, {1, 2, -0.08}, {2, 3, 0.14}});
  auto c = pair.components[0];
  c.bondDipoles = {{0, 1, -0.22}};
  System system(ff, std::nullopt, false, 300.0, 1.e4, 1.0, {host}, {c}, {}, {1}, 5);
  system.initializeFrameworkGroupData();
  system.moleculeData[0].centerOfMassPosition = {6.7, 18, 14};
  system.moleculeData[0].orientation = pair.moleculeData[0].orientation;
  regenerateRigidMolecule(system, 0);
  checkDipoleHessian(system);
  system.forceField.computePolarization = true;
  system.forceField.omitInterPolarization = false;
  system.forceField.useEwaldGuestPolarization = true;
  for (auto& type : system.forceField.pseudoAtoms) type.polarizability = 1.2;
  checkDipoleHessian(system);
  // Check both strain conventions against direct energies at the same reciprocal cutoff.
  system.cellMinimizationType = CellMinimizationType::Regular;
  system.forceField.automaticEwald = false;
  system.forceField.useEwaldRealSpaceTable = false;
  system.forceField.reciprocalCutOffSquared = 100.0;
  const auto layout = buildMinimizationDofLayout(system.moleculeData, system.components, unit.size(), 6,
                                                 &*system.framework);
  const auto energy = [&](double logStrain)
  {
    auto copy = system;
    std::vector<double> delta(layout.numDofs());
    delta[*layout.cellDof(0)] = logStrain;
    applyGeneralizedDisplacement(copy, layout, delta);
    return copy.computeTotalEnergies().potentialEnergy();
  };
  const auto curvature = [&](double factor)
  {
    constexpr double h = 2.e-4;
    return (energy(std::log1p(factor * h) / factor) - 2 * energy(0) + energy(std::log1p(-factor * h) / factor)) /
           (h * h * system.simulationBox.volume);
  };
  EXPECT_NEAR(computeAffineBornTensor(system)[0], curvature(1), 1.e-6);
  EXPECT_NEAR(computeGreenLagrangeBornTensor(system)[0], curvature(2), 1.e-6);

  // The same rigid offsets enter the charge-only real-space polarization field.
  system.components[0].bondDipoles.clear();
  system.framework->setBondDipoles({});
  system.forceField.chargeMethod = ForceField::ChargeMethod::Coulomb;
  system.forceField.useEwaldGuestPolarization = false;
  EXPECT_NEAR(computeAffineBornTensor(system)[0], curvature(1), 1.e-6);
}

TEST(BondDipoles, FrameworkHessian)
{
  auto pair = makeRigidChargedPair();
  auto& ff = pair.forceField;
  const std::vector<Atom> unit = {Atom({0.96, 0.46, 0.5}, 0.8, 1.0, 0, 0, 0, 0, true),
                                  Atom({0.04, 0.54, 0.5}, -0.8, 1.0, 0, 1, 0, 0, true)};
  Framework host(ff, "strain", SimulationBox(26, 28, 30), 1, unit, unit, {1, 1, 1});
  host.setBondDipoles({{0, 1, 0.31}});
  auto c = pair.components[0];
  c.bondDipoles = {{0, 1, -0.22}};
  System system(ff, std::nullopt, false, 300.0, 1.e4, 1.0, {host}, {c}, {}, {1}, 5);
  system.moleculeData[0].centerOfMassPosition = {5.7, 16, 16};
  system.moleculeData[0].orientation = pair.moleculeData[0].orientation;
  regenerateRigidMolecule(system, 0);
  checkDipoleHessian(system);
  system.forceField.omitInterInteractions = true;
  checkDipoleHessian(std::move(system));
}

TEST(BondDipoles, PolarizationFlexibleHessian)
{
  auto system = makeRigidChargedPair();
  system.components[0].rigid = false;
  // The first midpoint coincides with the central charge.
  system.components[0].bondDipoles = {{0, 2, 0.31}, {1, 2, -0.14}};
  system.spanOfMoleculeAtoms()[3].position.y += 0.3;
  system.forceField.computePolarization = true;
  system.forceField.omitInterPolarization = false;
  for (auto& type : system.forceField.pseudoAtoms) type.polarizability = 1.2;
  checkDipoleHessian(system);
  system.forceField.useEwaldGuestPolarization = true;
  checkDipoleHessian(std::move(system));
}

TEST(BondDipoles, PolarizationRigidHessian)
{
  auto system = makeRigidChargedPair();
  system.components[0].bondDipoles = {{0, 1, -0.26}, {1, 2, 0.17}};
  system.forceField.computePolarization = true;
  system.forceField.omitInterPolarization = false;
  for (auto& type : system.forceField.pseudoAtoms) type.polarizability = 1.2;
  checkDipoleHessian(system);
  system.forceField.useEwaldGuestPolarization = true;
  checkDipoleHessian(std::move(system));
}

TEST(BondDipoles, PolarizationFrameworkHessian)
{
  auto pair = makeRigidChargedPair();
  auto& ff = pair.forceField;
  const std::vector<Atom> unit = {Atom({0.96, 0.46, 0.5}, 0.8, 1.0, 0, 0, 0, 0, true),
                                  Atom({0.04, 0.54, 0.5}, -0.8, 1.0, 0, 1, 0, 0, true)};
  Framework host(ff, "strain", SimulationBox(26, 28, 30), 1, unit, unit, {1, 1, 1});
  host.setBondDipoles({{0, 1, 0.31}});
  auto c = pair.components[0];
  c.bondDipoles = {{0, 1, -0.22}};
  System system(ff, std::nullopt, false, 300.0, 1.e4, 1.0, {host}, {c}, {}, {1}, 5);
  system.moleculeData[0].centerOfMassPosition = {5.7, 16, 16};
  system.moleculeData[0].orientation = pair.moleculeData[0].orientation;
  regenerateRigidMolecule(system, 0);

  system.forceField.computePolarization = true;
  system.forceField.omitInterPolarization = false;
  for (auto& type : system.forceField.pseudoAtoms) type.polarizability = 1.2;
  checkDipoleHessian(system);
  system.forceField.useEwaldGuestPolarization = true;
  checkDipoleHessian(std::move(system));
}

TEST(BondDipoles, IsotropicHessian)
{
  auto system = makeRigidChargedPair();
  system.components[0].bondDipoles = {{0, 1, -0.26}, {1, 2, 0.17}};
  system.cellMinimizationType = CellMinimizationType::Isotropic;
  const auto layout = buildMinimizationDofLayout(system.moleculeData, system.components, 0, 1);
  const auto n = layout.numDofs(), cell = *layout.cellDof(0);
  GeneralizedHessian hessian(n, 1);
  std::vector<double> gradient(n);
  DerivativeCapabilities capabilities{.energy = true,
                                      .gradient = true,
                                      .hessianPositionPosition = true,
                                      .hessianPositionStrain = true,
                                      .hessianStrainStrain = true};
  DerivativeResults results{.gradient = gradient, .hessian = hessian};
  evaluateDerivatives(system, layout, capabilities, results);
  for (std::size_t p = 0; p < cell; ++p)
    EXPECT_NEAR(hessian.positionStrain()[p], hessian.positionPosition()[p * n + cell], 1.e-7);
  EXPECT_NEAR(hessian.strainStrain()[0], hessian.positionPosition()[cell * n + cell], 1.e-7);
}

// The atoms of a flexible molecule are displaced one by one, and the stored centre of the molecule goes with them,
// whether or not the molecule is wrapped back into the cell. It stayed where it was.
TEST(minimization_variable_cell, the_stored_centre_of_a_flexible_molecule_follows_its_atoms)
{
  const ForceField forceField({{"A", false, 14.0, 0.0, 0.0, 6, false}, {"B", false, 30.0, 0.0, 0.0, 8, false}},
                              {{50.0, 3.5}, {60.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0,
                              true, false, false);
  ConnectivityTable connectivity(2);
  connectivity[0, 1] = true;
  connectivity[1, 0] = true;
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bonds.push_back(BondPotential({0, 1}, BondType::Harmonic, {96500.0, 1.54}));
  Component dimer(forceField, "dimer", 425.0, 3796000.0, 0.199,
                  {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false),
                   Atom({1.54, 0.0, 0.0}, 0.0, 1.0, 0, 1, 0, false, false)},
                  connectivity, potentials, 5, 21);
  dimer.rigid = false;
  System system(forceField, SimulationBox(24.0, 24.0, 24.0), false, 300.0, 1e4, 1.0, {}, {dimer}, {}, {2}, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  atoms[0].position = double3(5.0, 6.0, 7.0);
  atoms[1].position = double3(6.5, 6.0, 7.0);
  atoms[2].position = double3(22.6, 12.0, 12.0);
  atoms[3].position = double3(23.9, 12.0, 12.0);
  for (std::size_t m = 0; m != 2; ++m)
  {
    system.moleculeData[m].centerOfMassPosition =
        system.components[0].computeCenterOfMass(system.spanOfMolecule(0, m));
  }

  const MinimizationDofLayout layout = buildMinimizationDofLayout(system.moleculeData, system.components, 0, 0);
  ASSERT_EQ(layout.numDofs(), 12uz);
  for (std::size_t step = 0; step != 3; ++step)
  {
    std::vector<double> displacement(layout.numDofs());
    for (std::size_t i = 0; i != displacement.size(); ++i) displacement[i] = 0.05 * static_cast<double>(1 + i % 5);
    displacement[6] = displacement[9] = 0.5;  // the second molecule leaves the cell
    applyGeneralizedDisplacement(system, layout, displacement);
    for (std::size_t m = 0; m != 2; ++m)
    {
      const double3 centre = system.components[0].computeCenterOfMass(system.spanOfMolecule(0, m));
      const double3 stored = system.moleculeData[m].centerOfMassPosition;
      EXPECT_NEAR((stored - centre).length(), 0.0, 1.0e-12) << "molecule " << m << " after step " << step;
    }
  }
  EXPECT_LT(system.moleculeData[1].centerOfMassPosition.x, 12.0);  // (it was wrapped)
}
