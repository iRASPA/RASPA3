#include <gtest/gtest.h>

import std;

import int3;
import double3;
import double3x3;
import units;
import atom;
import atom_dynamics;
import pseudo_atom;
import vdwparameters;
import forcefield;
import framework;
import component;
import system;
import simulationbox;
import energy_status;
import running_energy;
import randomnumbers;
import interactions_intermolecular;
import interactions_framework_molecule;
import interactions_ewald;
import interactions_polarization_derivatives;
import interactions_polarization;
import minimization_cell_layout;
import mc_moves_translation;
import connectivity_table;
import potential_pair_vdw;
import potential_pair_derivatives;
import intra_molecular_potentials;

namespace
{
// Ten CO2 molecules (30 atoms) in a 24 A cubic box, positions taken from the existing pressure regression
// tests. Returned as a fully-built System so the intra-molecular exclusion of the finite-cutoff Coulomb
// methods is exercised (each CO2 has three charged sites within the Coulomb cutoff).
System makeTenCO2(ForceField forceField)
{
  Component c = Component::makeCO2(forceField, 0, true);
  System system = System(forceField, SimulationBox(24.0, 24.0, 24.0), false, 300.0, 1e4, 1.0, {}, {c}, {}, {10}, 5);

  std::span<Atom> atomData = system.spanOfMoleculeAtoms();
  const std::array<double3, 30> positions{
      double3(7.988074407572, 14.899584879375, 4.399987406643), double3(7.274874754254, 15.647465005356, 4.902205060325),
      double3(6.561675100936, 16.395345131337, 5.404422714007), double3(4.827191364635, 11.116729437613, 2.228559049200),
      double3(4.225319791126, 12.059757497190, 2.490569903656), double3(3.623448217617, 13.002785556767, 2.752580758111),
      double3(11.213207717903, 1.543908604534, 14.879720523734), double3(10.838296611500, 0.670996368314, 14.233448993994),
      double3(10.463385505097, -0.201915867907, 13.587177464255), double3(20.136034629402, 13.425705563836, 20.357126733679),
      double3(19.268912632143, 14.174691153792, 20.271563728193), double3(18.401790634884, 14.923676743748, 20.186000722707),
      double3(10.293429944185, 2.604978509902, 19.845212277981), double3(9.506941080551, 3.298537002688, 19.375517819354),
      double3(8.720452216918, 3.992095495474, 18.905823360727), double3(22.681356636431, 22.578271833871, 1.171765550468),
      double3(23.123101563696, 23.590426461847, 1.488949138160), double3(23.564846490961, 24.602581089824, 1.806132725853),
      double3(0.923319514763, 2.518001235362, 8.869299391713), double3(1.548565874314, 3.016318526023, 8.044103737521),
      double3(2.173812233865, 3.514635816685, 7.218908083330), double3(1.269009184104, 22.131774756102, 3.695331679629),
      double3(0.304888752117, 21.565726817790, 3.960402470471), double3(-0.659231679870, 20.999678879477, 4.225473261313),
      double3(13.843961437995, 22.253075838217, 21.744383226096), double3(12.854393374997, 21.899980534703, 22.209442099068),
      double3(11.864825311999, 21.546885231188, 22.674500972040), double3(1.635112578995, 18.974875387109, 5.600705491777),
      double3(1.273978603709, 19.816503820444, 6.294567749071), double3(0.912844628423, 20.658132253779, 6.988430006364)};
  for (std::size_t i = 0; i < positions.size(); ++i) atomData[i].position = positions[i];

  return system;
}

// Central 4th-order finite-difference of the (self + intra-molecular exclusion) energy of the finite-cutoff
// Coulomb method under an affine strain of ALL atom positions, matching the convention used by the
// Ewald strain-derivative regression tests.
double strainFiniteDifference(System& system, const double3x3& strainDirection, double delta)
{
  std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  double3x3 inv = system.simulationBox.inverseCell;
  double3x3 identity{double3{1.0, 0.0, 0.0}, double3{0.0, 1.0, 0.0}, double3{0.0, 0.0, 1.0}};

  auto energyAt = [&](double scale)
  {
    SimulationBox box((identity + scale * strainDirection) * system.simulationBox.cell, SimulationBox::Type::Triclinic);
    std::vector<Atom> strained;
    strained.reserve(atoms.size());
    std::transform(atoms.begin(), atoms.end(), std::back_inserter(strained), [&](const Atom& m)
                   { return Atom(box.cell * (inv * m.position), m.charge, 1.0, m.moleculeId, m.type, m.componentId,
                                 m.groupId, m.isFractional); });
    return Interactions::computeEwaldFourierEnergy(system.eik_x, system.eik_y, system.eik_z, system.eik_xy,
                                                   system.fixedFrameworkStoredEik, system.storedEik, system.forceField,
                                                   box, system.components, system.numberOfMoleculesPerComponent,
                                                   strained)
        .potentialEnergy();
  };

  return (-energyAt(2.0 * delta) + 8.0 * energyAt(delta) - 8.0 * energyAt(-delta) + energyAt(-2.0 * delta)) /
         (12.0 * delta);
}
}  // namespace

// The intra-molecular exclusion / completion term q_i q_j (V(r) - 1/r) of the Wolf method is distance
// dependent and must contribute to the strain derivative. This checks the full 3x3 strain tensor returned by
// computeEwaldFourierEnergyStrainDerivative against a finite-difference of computeEwaldFourierEnergy (the self
// term is strain-independent, so the finite difference isolates the exclusion contribution).
TEST(wolf_strain, exclusion_strain_matches_finite_difference)
{
  double delta = 1e-5;
  double tolerance = 1e-6;

  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  forceField.useCharge = true;
  forceField.chargeMethod = ForceField::ChargeMethod::Wolf;
  forceField.omitEwaldFourier = true;
  forceField.EwaldAlpha = 0.25;

  System system = makeTenCO2(forceField);

  std::span<AtomDynamics> moleculeDynamics = system.spanOfMoleculeDynamics();
  for (AtomDynamics& dyn : moleculeDynamics) dyn.gradient = double3(0.0, 0.0, 0.0);

  std::pair<EnergyStatus, double3x3> pressureInfo = Interactions::computeEwaldFourierEnergyStrainDerivative(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
      system.forceField, system.simulationBox, system.framework, system.components,
      system.numberOfMoleculesPerComponent, system.atomData, system.atomDynamics, system.netChargeFramework,
      system.netChargePerComponent);
  pressureInfo.first.sumTotal();

  // The energy decomposition must reproduce the Wolf self + exclusion energy of computeEwaldFourierEnergy.
  RunningEnergy reference = Interactions::computeEwaldFourierEnergy(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
      system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
      system.spanOfMoleculeAtoms());
  EXPECT_NE(reference.ewaldFourier(), 0.0);
  EXPECT_NEAR(pressureInfo.first.totalEnergy.energy, reference.ewaldFourier(), 1e-8);

  const std::array<std::pair<double3x3, double>, 9> strains{
      std::pair{double3x3{double3{1, 0, 0}, double3{0, 0, 0}, double3{0, 0, 0}}, pressureInfo.second.ax},
      std::pair{double3x3{double3{0, 1, 0}, double3{0, 0, 0}, double3{0, 0, 0}}, pressureInfo.second.bx},
      std::pair{double3x3{double3{0, 0, 1}, double3{0, 0, 0}, double3{0, 0, 0}}, pressureInfo.second.cx},
      std::pair{double3x3{double3{0, 0, 0}, double3{1, 0, 0}, double3{0, 0, 0}}, pressureInfo.second.ay},
      std::pair{double3x3{double3{0, 0, 0}, double3{0, 1, 0}, double3{0, 0, 0}}, pressureInfo.second.by},
      std::pair{double3x3{double3{0, 0, 0}, double3{0, 0, 1}, double3{0, 0, 0}}, pressureInfo.second.cy},
      std::pair{double3x3{double3{0, 0, 0}, double3{0, 0, 0}, double3{1, 0, 0}}, pressureInfo.second.az},
      std::pair{double3x3{double3{0, 0, 0}, double3{0, 0, 0}, double3{0, 1, 0}}, pressureInfo.second.bz},
      std::pair{double3x3{double3{0, 0, 0}, double3{0, 0, 0}, double3{0, 0, 1}}, pressureInfo.second.cz}};

  for (const auto& [direction, analytic] : strains)
  {
    double numerical = strainFiniteDifference(system, direction, delta);
    EXPECT_NEAR(numerical, analytic, tolerance * std::max({1.0, std::abs(numerical), std::abs(analytic)}))
        << "Wolf exclusion strain derivative disagrees with finite difference";
  }
}

// Integration check: the Wolf molecular (center-of-mass based) excess pressure must equal the center-of-mass
// scaling -dU/dV used by the volume move. Because the self term is volume independent and the intra-molecular
// exclusion is invariant under rigid center-of-mass scaling, this validates that the new strain contributions
// are correctly removed by the atomic-to-molecular virial correction while the inter-molecular Wolf pair virial
// is retained.
TEST(wolf_strain, molecular_pressure_matches_com_scaling)
{
  double tolerance = 1e-5;

  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  forceField.useCharge = true;
  forceField.chargeMethod = ForceField::ChargeMethod::Wolf;
  forceField.omitEwaldFourier = true;
  forceField.EwaldAlpha = 0.25;
  for (VDWParameters& parameters : forceField.data)
  {
    if (parameters.type == VDWParameters::Type::LennardJones)
      parameters.type = VDWParameters::Type::LennardJonesSecondOrderTaylorShifted;
  }
  forceField.preComputeDerivedParameters();
  forceField.preComputePotentialShift();

  System system = makeTenCO2(forceField);

  std::pair<EnergyStatus, double3x3> pressureInfo = system.computeMolecularPressure();
  double volume = system.simulationBox.volume;
  double analyticExcessPressure = pressureInfo.second.trace() / (3.0 * volume);

  double delta = 1e-5;
  SimulationBox boxPlus = system.simulationBox.scaled(std::cbrt(1.0 + delta));
  SimulationBox boxMinus = system.simulationBox.scaled(std::cbrt(1.0 - delta));
  auto posPlus = system.scaledCenterOfMassPositions(system.simulationBox, boxPlus);
  auto posMinus = system.scaledCenterOfMassPositions(system.simulationBox, boxMinus);

  auto totalEnergy = [&](const SimulationBox& box, std::span<const Atom> atoms)
  {
    RunningEnergy inter = Interactions::computeInterMolecularEnergy(system.forceField, box, atoms) +
                          Interactions::computeInterMolecularTailEnergy(system.forceField, box, atoms);
    RunningEnergy ewald = Interactions::computeEwaldFourierEnergy(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.forceField, box, system.components, system.numberOfMoleculesPerComponent, atoms);
    return (inter + ewald).potentialEnergy();
  };

  double dUdV = (totalEnergy(boxPlus, posPlus.second) - totalEnergy(boxMinus, posMinus.second)) /
                (boxPlus.volume - boxMinus.volume);

  EXPECT_NEAR(analyticExcessPressure, -dUdV, tolerance) << "Wolf molecular excess pressure disagrees with -dU/dV";
}

static double maxFieldDifference(std::span<const double3> a, std::span<const double3> b)
{
  double m = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) m = std::max(m, (a[i] - b[i]).length());
  return m;
}

// Polarization with the Wolf method is handled entirely in real space (there is no reciprocal field). The
// incrementally-maintained electric field must therefore stay consistent with a from-scratch rebuild across a
// sequence of accepted/rejected translation moves, and the running polarization energy must match a full
// recomputation.
TEST(wolf_polarization, stored_field_consistency_translation)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  forceField.useCharge = true;
  forceField.chargeMethod = ForceField::ChargeMethod::Wolf;
  forceField.omitEwaldFourier = true;
  forceField.EwaldAlpha = 0.25;
  forceField.computePolarization = true;
  forceField.omitInterPolarization = false;
  forceField.omitInterInteractions = false;

  Framework f = Framework::makeITQ29(forceField, int3(2, 2, 2));
  Component c = Component::makeCO2(forceField, 0, true);
  System system = System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {f}, {c}, {}, {10}, 5);

  RandomNumber random(42);

  RunningEnergy running = system.computeTotalEnergies();
  EXPECT_NE(running.polarization, 0.0);

  for (std::size_t step = 0; step < 400; ++step)
  {
    std::size_t selectedMolecule = system.randomMoleculeOfComponent(random, 0);
    std::optional<RunningEnergy> e = MC_Moves::translationMove(random, system, 0, selectedMolecule);
    if (e.has_value()) running += e.value();
  }

  std::span<double3> maintained = system.spanOfMoleculeElectricField();
  std::vector<double3> snapshot(maintained.begin(), maintained.end());

  system.computeTotalElectricField();
  std::span<double3> rebuilt = system.spanOfMoleculeElectricField();

  EXPECT_LT(maxFieldDifference(snapshot, rebuilt), 1e-8);

  RunningEnergy recomputed = system.computeTotalEnergies();
  EXPECT_NEAR(running.polarization - recomputed.polarization, 0.0, 1e-6);
  EXPECT_NEAR(running.potentialEnergy() - recomputed.potentialEnergy(), 0.0, 1e-6);
}

// Molecular excess pressure must include the polarization strain. With polarizable rigid molecules the
// analytic COM-based pressure (now with polarization cellGradient folded into the strain tensor) is
// checked against center-of-mass-scaling -dU/dV of the full energy including U_pol.
TEST(wolf_polarization, molecular_pressure_includes_polarization_strain)
{
  double tolerance = 1e-5;

  ForceField forceField({{"P", false, 15.0, 0.8, 1.5, 8, false}, {"N", false, 14.0, -0.4, 1.2, 8, false}},
                        {{60.0, 3.0}, {40.0, 3.2}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, true, false,
                        true);
  forceField.computePolarization = true;
  forceField.omitInterPolarization = false;
  forceField.omitInterInteractions = false;
  forceField.omitEwaldFourier = true;
  forceField.chargeMethod = ForceField::ChargeMethod::Wolf;
  forceField.EwaldAlpha = 0.25;
  for (VDWParameters& parameters : forceField.data)
  {
    if (parameters.type == VDWParameters::Type::LennardJones)
      parameters.type = VDWParameters::Type::LennardJonesSecondOrderTaylorShifted;
  }
  forceField.preComputeDerivedParameters();
  forceField.preComputePotentialShift();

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
  // Place atoms consistently with the stored COMs (rigid linear molecule along x).
  {
    std::span<Atom> atoms = system.spanOfMoleculeAtoms();
    atoms[0].position = double3(6.3, 9.1, 8.4);
    atoms[1].position = double3(7.3, 9.1, 8.4);
    atoms[2].position = double3(8.3, 9.1, 8.4);
    atoms[3].position = double3(11.2, 11.4, 10.7);
    atoms[4].position = double3(12.2, 11.4, 10.7);
    atoms[5].position = double3(13.2, 11.4, 10.7);
  }

  system.computeTotalElectricField();
  const double polarizationEnergy = system.computePolarizationEnergy().polarization;
  EXPECT_NE(polarizationEnergy, 0.0);

  std::pair<EnergyStatus, double3x3> pressureInfo = system.computeMolecularPressure();
  EXPECT_NEAR(pressureInfo.first.polarizationEnergy.energy, polarizationEnergy, 1e-10);

  const double analyticExcessPressure = pressureInfo.second.trace() / (3.0 * system.simulationBox.volume);

  // Without polarization the pressure must differ once U_pol is strain-dependent.
  System systemNoPol = system;
  systemNoPol.forceField.computePolarization = false;
  const double excessWithoutPolarization =
      systemNoPol.computeMolecularPressure().second.trace() / (3.0 * systemNoPol.simulationBox.volume);
  EXPECT_NE(analyticExcessPressure, excessWithoutPolarization);

  double delta = 1e-5;
  SimulationBox boxPlus = system.simulationBox.scaled(std::cbrt(1.0 + delta));
  SimulationBox boxMinus = system.simulationBox.scaled(std::cbrt(1.0 - delta));
  auto posPlus = system.scaledCenterOfMassPositions(system.simulationBox, boxPlus);
  auto posMinus = system.scaledCenterOfMassPositions(system.simulationBox, boxMinus);

  auto totalEnergy = [&](System& reference, const SimulationBox& box, std::span<const Atom> atoms)
  {
    RunningEnergy inter = Interactions::computeInterMolecularEnergy(reference.forceField, box, atoms) +
                          Interactions::computeInterMolecularTailEnergy(reference.forceField, box, atoms);
    RunningEnergy ewald = Interactions::computeEwaldFourierEnergy(
        reference.eik_x, reference.eik_y, reference.eik_z, reference.eik_xy, reference.fixedFrameworkStoredEik,
        reference.storedEik, reference.forceField, box, reference.components, reference.numberOfMoleculesPerComponent,
        atoms);

    System strained = reference;
    strained.simulationBox = box;
    std::span<Atom> strainedAtoms = strained.spanOfMoleculeAtoms();
    for (std::size_t i = 0; i < atoms.size(); ++i) strainedAtoms[i] = atoms[i];
    const std::size_t numberOfFrameworkAtoms = strained.spanOfFrameworkAtoms().size();
    const std::size_t numberOfMoleculeAtoms = strainedAtoms.size();
    std::vector<std::uint8_t> movable(numberOfFrameworkAtoms + numberOfMoleculeAtoms, 0);
    for (std::size_t atom = 0; atom < numberOfMoleculeAtoms; ++atom) movable[numberOfFrameworkAtoms + atom] = 1;
    const double polarization =
        Interactions::computePolarizationDerivatives(strained, movable, {}, false, true).energy;

    return (inter + ewald).potentialEnergy() + polarization;
  };

  double dUdV = (totalEnergy(system, boxPlus, posPlus.second) - totalEnergy(system, boxMinus, posMinus.second)) /
                (boxPlus.volume - boxMinus.volume);

  EXPECT_NEAR(analyticExcessPressure, -dUdV, tolerance)
      << "Polarizable molecular excess pressure disagrees with -dU/dV";
}

// The fused molecular-pressure polarization path (field and field-strain gathered inside the real-space
// Coulomb strain loops, completed with the Ewald reciprocal framework field) must reproduce the reference
// implementation computePolarizationDerivatives with molecular COM-scaling strain bases. Exercises the
// framework real-space gather and the reciprocal strain response (including the rigid-molecule phase
// terms), which the Wolf-based tests above cannot reach.
TEST(ewald_polarization, molecular_pressure_polarization_matches_reference_derivatives)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  forceField.useCharge = true;
  forceField.computePolarization = true;
  forceField.omitInterPolarization = false;
  forceField.omitInterInteractions = false;

  Framework f = Framework::makeITQ29(forceField, int3(2, 2, 2));
  Component c = Component::makeCO2(forceField, 0, true);
  System system = System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {f}, {c}, {}, {10}, 5);
  system.precomputeTotalRigidEnergy();

  // Reference polarization energy and Voigt cellGradient (molecular COM scaling, first order only).
  const std::size_t numberOfFrameworkAtoms = system.spanOfFrameworkAtoms().size();
  const std::size_t numberOfMoleculeAtoms = system.spanOfMoleculeAtoms().size();
  std::vector<std::uint8_t> movable(numberOfFrameworkAtoms + numberOfMoleculeAtoms, 0);
  for (std::size_t atom = 0; atom < numberOfMoleculeAtoms; ++atom) movable[numberOfFrameworkAtoms + atom] = 1;
  const CellMinimizationLayout cellLayout =
      makeCellMinimizationLayout(CellMinimizationType::Regular, MonoclinicAngleType::Beta);
  const Interactions::PolarizationDerivatives reference = Interactions::computePolarizationDerivatives(
      system, movable, cellLayout.bases, /*computeHessian=*/false, /*molecularCenterOfMassStrain=*/true);
  EXPECT_NE(reference.energy, 0.0);

  // Regular Voigt order: xx, xy, xz, yy, yz, zz; shear bases carry the conventional 1/2 factor.
  double3x3 referenceStrain{};
  referenceStrain.ax = reference.cellGradient[0];
  referenceStrain.ay = referenceStrain.bx = reference.cellGradient[1];
  referenceStrain.az = referenceStrain.cx = reference.cellGradient[2];
  referenceStrain.by = reference.cellGradient[3];
  referenceStrain.bz = referenceStrain.cy = reference.cellGradient[4];
  referenceStrain.cz = reference.cellGradient[5];

  const std::pair<EnergyStatus, double3x3> withPolarization = system.computeMolecularPressure();
  EXPECT_NEAR(withPolarization.first.polarizationEnergy.energy, reference.energy,
              1e-10 * std::max(1.0, std::abs(reference.energy)));

  // Isolate the polarization strain as the difference with a polarization-free run; computeMolecularPressure
  // negates the accumulated strain tensor, so the difference must equal -referenceStrain (already symmetric).
  System systemWithoutPolarization = system;
  systemWithoutPolarization.forceField.computePolarization = false;
  const std::pair<EnergyStatus, double3x3> withoutPolarization = systemWithoutPolarization.computeMolecularPressure();

  const std::array<std::pair<double, double>, 9> entries{
      std::pair{withPolarization.second.ax - withoutPolarization.second.ax, -referenceStrain.ax},
      std::pair{withPolarization.second.ay - withoutPolarization.second.ay, -referenceStrain.ay},
      std::pair{withPolarization.second.az - withoutPolarization.second.az, -referenceStrain.az},
      std::pair{withPolarization.second.bx - withoutPolarization.second.bx, -referenceStrain.bx},
      std::pair{withPolarization.second.by - withoutPolarization.second.by, -referenceStrain.by},
      std::pair{withPolarization.second.bz - withoutPolarization.second.bz, -referenceStrain.bz},
      std::pair{withPolarization.second.cx - withoutPolarization.second.cx, -referenceStrain.cx},
      std::pair{withPolarization.second.cy - withoutPolarization.second.cy, -referenceStrain.cy},
      std::pair{withPolarization.second.cz - withoutPolarization.second.cz, -referenceStrain.cz}};
  for (const auto& [fused, expected] : entries)
  {
    EXPECT_NEAR(fused, expected, 1e-8 * std::max({1.0, std::abs(fused), std::abs(expected)}))
        << "Fused polarization pressure strain disagrees with computePolarizationDerivatives";
  }
}

namespace
{
// The build uses -ffast-math: the compiler may assume that no double is NaN or infinite, and then folds std::isfinite,
// comparisons (EXPECT_NEAR included) and even tests of the exponent bits away. The formatted text does show them.
bool isFiniteValue(double value)
{
  const std::string text = std::format("{}", value);
  return !text.contains("nan") && !text.contains("inf");
}

// A charged polarizable ion, a second ion, and a site without charge or van der Waals coupling. An uncharged site has
// no interaction at all, so where it sits (even exactly on top of the polarizable ion) must not matter.
System makeOverlappingDummySystem(ForceField::ChargeMethod chargeMethod, bool dummyInFramework, const double3& dummy)
{
  ForceField forceField({{"F", true, 12.0, 0.0, 0.0, 6, true},
                         {"Q", false, 16.0, 0.5, 1.5, 8, false},
                         {"R", false, 16.0, -0.5, 0.0, 8, false},
                         {"D", false, 16.0, 0.0, 0.0, 8, false}},
                        {{0.0, 3.0}, {80.0, 3.0}, {80.0, 3.0}, {0.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot,
                        7.0, 7.0, 7.0, true, false, true);
  forceField.computePolarization = true;
  forceField.omitInterPolarization = false;
  forceField.chargeMethod = chargeMethod;
  if (chargeMethod == ForceField::ChargeMethod::Ewald)
  {
    forceField.automaticEwald = false;
    forceField.numberOfWaveVectors = int3(6, 6, 6);
  }
  else
  {
    forceField.omitEwaldFourier = true;
  }
  forceField.EwaldAlpha = 0.3;

  const SimulationBox box(16.0, 16.0, 16.0);
  const auto site = [&](const char* name, std::size_t type, double charge)
  {
    return Component(forceField, name, 16.0, 1.0e6, 0.011,
                     {Atom({0.0, 0.0, 0.0}, charge, 1.0, 0, static_cast<std::uint16_t>(type), 0, false, false)},
                     ConnectivityTable(1), Potentials::IntraMolecularPotentials{}, 0, 0);
  };
  const Component ionA = site("ion-a", 1, 0.5);
  const Component ionB = site("ion-b", 2, -0.5);
  const Component dummyComponent = site("dummy", 3, 0.0);

  std::vector<Atom> frameworkAtoms{Atom(double3(0.25, 0.25, 0.25), 0.4, 1.0, 0, 0, 0, 0, true),
                                   Atom(double3(0.75, 0.25, 0.25), -0.4, 1.0, 0, 0, 0, 0, true),
                                   Atom((dummyInFramework ? dummy : double3(3.0, 3.0, 12.0)) / 16.0, 0.0, 1.0, 0, 0, 0,
                                        0, true)};
  Framework framework(forceField, "dummy-host", box, 1, frameworkAtoms, frameworkAtoms, int3(1, 1, 1));

  const std::vector<std::size_t> numbers = dummyInFramework ? std::vector<std::size_t>{1, 1, 0}
                                                            : std::vector<std::size_t>{1, 1, 1};
  System system(forceField, box, false, 300.0, 1.0e4, 1.0, {framework}, {ionA, ionB, dummyComponent}, {}, numbers, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  atoms[0].position = double3(8.0, 8.0, 8.0);
  atoms[1].position = double3(11.0, 8.5, 8.0);
  if (!dummyInFramework)
  {
    atoms[2].position = dummy;
    atoms[2].scalingVDW = 0.0;
  }
  system.spanOfFrameworkAtoms()[2].scalingVDW = 0.0;
  system.forceField.initializeEwaldParameters(system.simulationBox);
  system.precomputeTotalRigidEnergy();
  return system;
}
}  // namespace

TEST(polarization_pressure, fractional_insertion_uses_only_real_space_with_wolf)
{
  System system = makeOverlappingDummySystem(ForceField::ChargeMethod::Wolf, true, double3(3.0, 3.0, 12.0));
  system.forceField.omitInterPolarization = true;
  system.forceField.useEwaldGuestPolarization = false;
  system.forceField.numberOfWaveVectors = int3(6, 6, 6);
  auto integer = system.spanOfMoleculeAtoms().first(1);
  std::array<Atom, 1> trial{integer.front()};
  trial.front().position = double3(5.5, 4.0, 4.0);
  Interactions::TrialField field;
  const std::array<Interactions::FractionalInsertion, 1> insertions{{{integer, integer, trial, field}}};
  std::span<double3> delta;
  const auto change = Interactions::fractionalInsertionPolarization(system, insertions, delta);
  EXPECT_LT(change.polarization, 0.0);
  EXPECT_TRUE(isFiniteValue(change.polarization));
}

TEST(polarization_pressure, uncharged_site_on_top_of_a_polarizable_atom_has_no_effect)
{
  const double3 onTop(8.0, 8.0, 8.0);
  const double3 farAway(2.0, 13.0, 3.0);
  for (const ForceField::ChargeMethod method : {ForceField::ChargeMethod::Ewald, ForceField::ChargeMethod::Wolf})
  {
    for (const bool dummyInFramework : {false, true})
    {
      System overlapping = makeOverlappingDummySystem(method, dummyInFramework, onTop);
      System separated = makeOverlappingDummySystem(method, dummyInFramework, farAway);
      const double3x3 a = overlapping.computeMolecularPressure().second;
      const double3x3 b = separated.computeMolecularPressure().second;
      ASSERT_TRUE(isFiniteValue(b.trace()));
      EXPECT_TRUE(isFiniteValue(a.trace())) << "method " << std::to_underlying(method) << " framework " << dummyInFramework;
      EXPECT_NEAR(a.trace(), b.trace(), 1e-8 * std::max(1.0, std::abs(b.trace())))
          << "method " << std::to_underlying(method) << " framework " << dummyInFramework;
    }
  }
}

// The soft-core Lennard-Jones factors at exact overlap: finite for a partly or fully decoupled pair, and the closed
// form without the division by r^2 is the same function as the original one elsewhere.
TEST(polarization_pressure, soft_core_lennard_jones_is_finite_at_overlap)
{
  ForceField forceField({{"A", false, 16.0, 0.0, 0.0, 8, false}}, {{80.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot,
                        7.0, 7.0, 7.0, true, false, false);
  for (const double scaling : {0.0, 0.5, 0.9})
  {
    const Potentials::PairDerivatives<2> factors = Potentials::potentialVDW<2>(forceField, scaling, 1.0, 0.0, 0, 0);
    EXPECT_TRUE(isFiniteValue(factors.energy)) << scaling;
    EXPECT_TRUE(isFiniteValue(factors.firstDerivativeFactor)) << scaling;
    EXPECT_TRUE(isFiniteValue(factors.secondDerivativeFactor)) << scaling;
    EXPECT_DOUBLE_EQ(factors.firstDerivativeFactor, 0.0) << scaling;
    EXPECT_DOUBLE_EQ(factors.secondDerivativeFactor, 0.0) << scaling;
  }

  const double epsilon4 = 4.0 * forceField(0, 0).parameters.x;
  const double sigma2 = forceField(0, 0).parameters.y * forceField(0, 0).parameters.y;
  for (const double scaling : {0.5, 1.0})
  {
    for (const double rr : {4.0, 9.0, 16.0})
    {
      const double temp3 = (rr / sigma2) * (rr / sigma2) * (rr / sigma2);
      const double inverse = 1.0 - scaling;
      const double rri3 = 1.0 / (temp3 + 0.5 * inverse * inverse);
      const double rri6 = rri3 * rri3;
      const Potentials::PairDerivatives<2> factors = Potentials::potentialVDW<2>(forceField, scaling, 1.0, rr, 0, 0);
      const double first = 12.0 * scaling * epsilon4 * (rri6 * temp3 * (0.5 - rri3)) / rr;
      const double second = 24.0 * epsilon4 * scaling * rri6 * temp3 * (1.0 + rri3 * (temp3 * (-3.0 + 9.0 * rri3) - 2.0)) / (rr * rr);
      EXPECT_NEAR(factors.firstDerivativeFactor, first, 1e-12 * std::abs(first));
      EXPECT_NEAR(factors.secondDerivativeFactor, second, 1e-12 * std::abs(second));
    }
  }
}

// The reciprocal field of the framework under a deformation r' = F r of the cell, the framework and the centres of
// mass (the arm of a field point to its centre of mass kept): the wave vectors go with the inverse transpose of F.
// The strain response was written for wave vectors that go with the inverse of F itself, which is the same for a
// symmetric strain and not for a shear of one axis along another: every entry dU/dF[j][m] of the tensor that is
// not made symmetric is the derivative of the energy for that one deformation.
TEST(ewald_polarization, the_reciprocal_field_strain_is_the_derivative_for_a_deformation_that_is_not_symmetric)
{
  const System reference = makeOverlappingDummySystem(ForceField::ChargeMethod::Ewald, true, double3(3.0, 3.0, 12.0));
  const std::size_t numberOfAtoms = reference.spanOfMoleculeAtoms().size();
  ASSERT_EQ(numberOfAtoms, 2uz);
  const std::vector<double3> arms{double3(0.3, -0.2, 0.5), double3(-0.4, 0.1, 0.25)};
  const std::vector<double> polarizability{1.5, 0.7};

  // the reciprocal part alone: nothing gathered in real space
  const auto evaluate = [&](const System& system)
  {
    std::vector<double3> field(numberOfAtoms, double3(0.0, 0.0, 0.0));
    std::vector<std::array<double3, 9>> fieldStrain(numberOfAtoms);
    return Interactions::computePolarizationMolecularPressureStrain(system, field, fieldStrain, arms, polarizability);
  };
  const auto deformed = [&](std::size_t j, std::size_t m, double s)
  {
    const auto apply = [&](double3 r)
    {
      r[j] += s * r[m];
      return r;
    };
    System system = reference;
    const double3x3 cell = reference.simulationBox.cell;
    system.simulationBox = SimulationBox(double3x3(apply(double3(cell.ax, cell.ay, cell.az)),
                                                   apply(double3(cell.bx, cell.by, cell.bz)),
                                                   apply(double3(cell.cx, cell.cy, cell.cz))));
    for (Atom& atom : system.spanOfFrameworkAtoms()) atom.position = apply(atom.position);
    std::span<Atom> atoms = system.spanOfMoleculeAtoms();
    for (std::size_t a = 0; a < numberOfAtoms; ++a) atoms[a].position = apply(atoms[a].position - arms[a]) + arms[a];
    return system;
  };

  const auto [energy, strain] = evaluate(reference);
  ASSERT_LT(energy, 0.0);
  // dU/dF[j][m] with the moved coordinate j in the columns
  const std::array<std::array<double, 3>, 3> analytic{{{strain.ax, strain.ay, strain.az},
                                                       {strain.bx, strain.by, strain.bz},
                                                       {strain.cx, strain.cy, strain.cz}}};
  constexpr double s = 1.0e-5;
  double scale = 0.0;
  double asymmetry = 0.0;
  for (std::size_t j = 0; j < 3; ++j)
  {
    for (std::size_t m = 0; m < 3; ++m)
    {
      scale = std::max(scale, std::abs(analytic[j][m]));
      asymmetry = std::max(asymmetry, std::abs(analytic[j][m] - analytic[m][j]));
    }
  }
  // (the two arrangements of the indices differ here)
  ASSERT_GT(asymmetry, 1.0e-3 * scale);
  for (std::size_t j = 0; j < 3; ++j)
  {
    for (std::size_t m = 0; m < 3; ++m)
    {
      const double numerical = (evaluate(deformed(j, m, s)).first - evaluate(deformed(j, m, -s)).first) / (2.0 * s);
      EXPECT_NEAR(analytic[j][m], numerical, 1.0e-6 * scale) << "j=" << j << " m=" << m;
    }
  }
}
