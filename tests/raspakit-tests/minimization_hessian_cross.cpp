#include <gtest/gtest.h>

import std;

import double3;
import atom;
import atom_dynamics;
import molecule;
import forcefield;
import component;
import system;
import simulationbox;
import connectivity_table;
import intra_molecular_potentials;
import bond_bond_potential;
import bond_bend_potential;
import bend_bend_potential;
import bond_torsion_potential;
import bend_torsion_potential;
import inversion_bend_potential;
import out_of_plane_bend_potential;
import generalized_hessian;
import minimization_dof_layout;
import interactions_hessian_intramolecular;
import running_energy;
import finite_value;

namespace
{
ForceField makeTestForceField()
{
  return ForceField({{"CH4", false, 16.04246, 0.0, 0.0, 8, false},
                     {"CH3", false, 15.03452, 0.0, 0.0, 8, false},
                     {"CH2", false, 14.02658, 0.0, 0.0, 8, false},
                     {"CH", false, 13.01864, 0.0, 0.0, 8, false},
                     {"C", false, 12.0, 0.0, 0.0, 8, false}},
                    {{158.5, 3.72}, {108.0, 3.76}, {56.0, 3.96}, {17.0, 4.67}, {0.8, 6.38}},
                    ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
}

void perturbAtom(std::span<Atom> atoms, std::size_t atom, std::size_t axis, double delta)
{
  (&atoms[atom].position.x)[axis] += delta;
}

struct DofLabel
{
  std::size_t atom;
  std::size_t axis;
};

std::vector<DofLabel> buildDofLabels(const MinimizationDofLayout &layout, std::size_t numAtoms)
{
  std::vector<DofLabel> labels(layout.numDofs());
  for (std::size_t dof = 0; dof < layout.numDofs(); ++dof)
  {
    bool found = false;
    for (std::size_t atom = 0; atom < numAtoms && !found; ++atom)
    {
      for (std::size_t axis = 0; axis < 3; ++axis)
      {
        if (layout.flexibleAtomDof(0, atom, static_cast<MinimizationDofAxis>(axis)) == dof)
        {
          labels[dof] = {atom, axis};
          found = true;
          break;
        }
      }
    }
    EXPECT_TRUE(found);
  }
  return labels;
}

void compareHessianToFiniteDifference(std::span<Atom> atoms, const std::vector<DofLabel> &labels,
                                      const GeneralizedHessian &hessian,
                                      const std::function<double()> &energyFunction, double delta,
                                      double relativeTolerance)
{
  const std::size_t numDofs = labels.size();
  for (std::size_t row = 0; row < numDofs; ++row)
  {
    for (std::size_t col = 0; col < numDofs; ++col)
    {
      const DofLabel rowLabel = labels[row];
      const DofLabel colLabel = labels[col];
      double numerical{};

      if (row == col)
      {
        const double eZero = energyFunction();
        perturbAtom(atoms, rowLabel.atom, rowLabel.axis, delta);
        const double ePlus = energyFunction();
        perturbAtom(atoms, rowLabel.atom, rowLabel.axis, -2.0 * delta);
        const double eMinus = energyFunction();
        perturbAtom(atoms, rowLabel.atom, rowLabel.axis, delta);
        numerical = (ePlus - 2.0 * eZero + eMinus) / (delta * delta);
      }
      else
      {
        perturbAtom(atoms, rowLabel.atom, rowLabel.axis, delta);
        perturbAtom(atoms, colLabel.atom, colLabel.axis, delta);
        const double ePP = energyFunction();
        perturbAtom(atoms, colLabel.atom, colLabel.axis, -2.0 * delta);
        const double ePM = energyFunction();
        perturbAtom(atoms, rowLabel.atom, rowLabel.axis, -2.0 * delta);
        const double eMM = energyFunction();
        perturbAtom(atoms, colLabel.atom, colLabel.axis, 2.0 * delta);
        const double eMP = energyFunction();
        perturbAtom(atoms, rowLabel.atom, rowLabel.axis, delta);
        perturbAtom(atoms, colLabel.atom, colLabel.axis, -delta);
        numerical = (ePP - ePM - eMP + eMM) / (4.0 * delta * delta);
      }

      const double analytic = hessian(row, col);
      const double scale = std::max({1.0, std::abs(numerical), std::abs(analytic)});
      EXPECT_NEAR(numerical, analytic, relativeTolerance * scale) << "row=" << row << " col=" << col;
    }
  }
}

// Finite-difference check of the isotropic strain blocks. The strain scalar epsilon scales all
// atom positions by exp(epsilon) about the origin, matching the convention of the pair terms.
void compareStrainToFiniteDifference(std::span<Atom> atoms, std::size_t numAtoms, const std::vector<DofLabel> &labels,
                                     const GeneralizedHessian &hessian,
                                     const std::function<double()> &energyFunction, double delta, double strainStep,
                                     double relativeTolerance)
{
  std::vector<double3> savedPositions(numAtoms);

  auto evaluate = [&](std::optional<DofLabel> perturb, double positionDelta, double strainExponent) -> double
  {
    for (std::size_t atom = 0; atom < numAtoms; ++atom) savedPositions[atom] = atoms[atom].position;
    if (perturb) (&atoms[perturb->atom].position.x)[perturb->axis] += positionDelta;
    const double factor = std::exp(strainExponent);
    for (std::size_t atom = 0; atom < numAtoms; ++atom) atoms[atom].position = atoms[atom].position * factor;
    const double energy = energyFunction();
    for (std::size_t atom = 0; atom < numAtoms; ++atom) atoms[atom].position = savedPositions[atom];
    return energy;
  };

  // strain-strain block.
  {
    const double eZero = evaluate(std::nullopt, 0.0, 0.0);
    const double ePlus = evaluate(std::nullopt, 0.0, strainStep);
    const double eMinus = evaluate(std::nullopt, 0.0, -strainStep);
    const double numerical = (ePlus - 2.0 * eZero + eMinus) / (strainStep * strainStep);
    const double analytic = hessian.strainStrain()[0];
    const double scale = std::max({1.0, std::abs(numerical), std::abs(analytic)});
    EXPECT_NEAR(numerical, analytic, relativeTolerance * scale) << "strain-strain";
  }

  // position-strain blocks.
  for (std::size_t dof = 0; dof < labels.size(); ++dof)
  {
    const DofLabel label = labels[dof];
    const double ePP = evaluate(label, delta, strainStep);
    const double ePM = evaluate(label, delta, -strainStep);
    const double eMP = evaluate(label, -delta, strainStep);
    const double eMM = evaluate(label, -delta, -strainStep);
    const double numerical = (ePP - ePM - eMP + eMM) / (4.0 * delta * strainStep);
    const double analytic = hessian.positionStrain()[dof];
    const double scale = std::max({1.0, std::abs(numerical), std::abs(analytic)});
    EXPECT_NEAR(numerical, analytic, relativeTolerance * scale) << "position-strain dof=" << dof;
  }
}

// A bent 4-atom chain with non-degenerate bond, bend, and dihedral geometry.
const std::array<double3, 4> bentChain{double3(-0.5, 1.4, 0.3), double3(0.0, 0.0, 0.0), double3(1.54, 0.0, 0.0),
                                       double3(2.1, 1.2, 1.0)};

System makeChainSystem(const ForceField& forceField,
                       const Potentials::IntraMolecularPotentials& intraMolecularPotentials,
                       const std::array<double3, 4>& positions = bentChain)
{
  ConnectivityTable connectivityTable(4);
  connectivityTable[0, 1] = true;
  connectivityTable[1, 0] = true;
  connectivityTable[1, 2] = true;
  connectivityTable[2, 1] = true;
  connectivityTable[2, 3] = true;
  connectivityTable[3, 2] = true;

  Component component = Component(
      forceField, "chain", 425.125, 3796000.0, 0.201,
      {Atom(bentChain[0], 0.0, 1.0, 0, 1, 0, false, false), Atom(bentChain[1], 0.0, 1.0, 0, 2, 0, false, false),
       Atom(bentChain[2], 0.0, 1.0, 0, 2, 0, false, false), Atom(bentChain[3], 0.0, 1.0, 0, 1, 0, false, false)},
      connectivityTable, intraMolecularPotentials, 5, 21);
  component.rigid = false;

  System system(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {component}, {}, {1}, 5);
  // set the geometry after construction: growing the initial molecule from a degenerate template can stall
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  for (std::size_t i = 0; i < 4; ++i) atoms[i].position = positions[i];
  return system;
}

// Every entry of the analytic Hessian (and the accumulated gradient) is finite.
void expectFiniteHessian(const Potentials::IntraMolecularPotentials& intraMolecularPotentials,
                         const std::function<void(std::span<const Molecule>, std::span<Atom>,
                                                  std::span<const Component>, const MinimizationDofLayout&,
                                                  GeneralizedHessian&, std::span<AtomDynamics>)>& computeFunction,
                         const std::array<double3, 4>& positions)
{
  ForceField forceField = makeTestForceField();
  System system = makeChainSystem(forceField, intraMolecularPotentials, positions);
  const MinimizationDofLayout layout = buildMinimizationDofLayout(system.moleculeData, system.components);
  GeneralizedHessian hessian(layout.numDofs(), 1);
  computeFunction(system.moleculeData, system.spanOfMoleculeAtoms(), system.components, layout, hessian,
                  system.spanOfMoleculeDynamics());

  // fast-math folds std::isnan away; the printed form still says nan
  const auto finite = [](double x)
  { return std::to_string(x).find("nan") == std::string::npos && std::abs(x) < 1e300; };
  for (std::size_t row = 0; row < layout.numDofs(); ++row)
    for (std::size_t col = 0; col < layout.numDofs(); ++col)
      EXPECT_TRUE(finite(hessian(row, col))) << "row=" << row << " col=" << col << " " << hessian(row, col);
  for (const AtomDynamics& d : system.spanOfMoleculeDynamics())
    EXPECT_TRUE(finite(d.gradient.x) && finite(d.gradient.y) && finite(d.gradient.z));
}

void runCrossTest(
    const Potentials::IntraMolecularPotentials& intraMolecularPotentials,
    const std::function<void(std::span<const Molecule>, std::span<Atom>, std::span<const Component>,
                             const MinimizationDofLayout&, GeneralizedHessian&, std::span<AtomDynamics>)>&
        computeFunction,
    const std::function<double(std::span<const Atom>, const Potentials::IntraMolecularPotentials&)>& energyEvaluator,
    double delta = 1e-4, double relativeTolerance = 5e-3, const std::array<double3, 4>& positions = bentChain)
{
  ForceField forceField = makeTestForceField();
  System system = makeChainSystem(forceField, intraMolecularPotentials, positions);

  const MinimizationDofLayout layout = buildMinimizationDofLayout(system.moleculeData, system.components);
  ASSERT_EQ(layout.numDofs(), 12u);

  // One isotropic strain degree of freedom so the strain blocks are populated as well.
  GeneralizedHessian hessian(layout.numDofs(), 1);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  std::span<AtomDynamics> dynamics = system.spanOfMoleculeDynamics();

  computeFunction(system.moleculeData, atoms, system.components, layout, hessian, dynamics);

  const Potentials::IntraMolecularPotentials &potentials = system.components[0].intraMolecularPotentials;
  auto energyFunction = [&]() -> double { return energyEvaluator(atoms, potentials); };

  const std::vector<DofLabel> labels = buildDofLabels(layout, 4);
  compareHessianToFiniteDifference(atoms, labels, hessian, energyFunction, delta, relativeTolerance);
  // The strain finite differences use a moderate step: scale-invariant angle/dihedral coordinates
  // make the true strain coupling exactly zero, so an overly small step would let floating-point
  // cancellation dominate, while the exponential bond-bend terms need a step small enough to keep
  // truncation error in check.
  compareStrainToFiniteDifference(atoms, 4, labels, hessian, energyFunction, 2e-3, 2e-3, relativeTolerance);
}
}  // namespace

TEST(minimization_hessian_cross, bond_bond_cvff)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bondBonds = {BondBondPotential({0, 1, 2}, BondBondType::CVFF, {50000.0, 1.5, 1.5})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularBondBondHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const BondBondPotential &t : p.bondBonds)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position);
        return energy;
      });
}

TEST(minimization_hessian_cross, bond_bend_cvff)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bondBends = {BondBendPotential({0, 1, 2}, BondBendType::CVFF, {109.5, 40000.0, 1.5, 40000.0, 1.5})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularBondBendHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const BondBendPotential &t : p.bondBends)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position);
        return energy;
      });
}

TEST(minimization_hessian_cross, bond_bend_mm3)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bondBends = {BondBendPotential({0, 1, 2}, BondBendType::MM3, {1.2, 1.5, 1.5, 109.5})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularBondBendHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const BondBendPotential &t : p.bondBends)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position);
        return energy;
      });
}

TEST(minimization_hessian_cross, bond_bend_truncated_harmonic)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bondBends = {BondBendPotential({0, 1, 2}, BondBendType::TruncatedHarmonic, {60000.0, 109.5, 2.6})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularBondBendHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const BondBendPotential &t : p.bondBends)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position);
        return energy;
      });
}

TEST(minimization_hessian_cross, bond_bend_screened_harmonic)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bondBends = {BondBendPotential({0, 1, 2}, BondBendType::ScreenedHarmonic, {60000.0, 109.5, 1.2, 1.2})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularBondBendHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const BondBendPotential &t : p.bondBends)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position);
        return energy;
      });
}

TEST(minimization_hessian_cross, capped_screened_vessal_has_the_full_transverse_force)
{
  const BondBendPotential term({0, 1, 2}, BondBendType::ScreenedVessal, {60000.0, 90.0, 1.2, 1.2});
  const double3 a(-1.0, 0.0, 0.0), b(0.0, 0.0, 0.0), c(1.0, 2.e-9, 0.0);
  const auto [energy, gradient, strain] = term.potentialEnergyGradientStrain(a, b, c);
  EXPECT_NEAR(energy, term.calculateEnergy(a, b, c), 1.e-12 * energy);
  const double offset = std::numbers::pi / 2.0;
  EXPECT_NEAR(gradient[0].y / energy, -4.0 * c.y / (offset * offset), 1.e-14);

  Potentials::IntraMolecularPotentials potentials{};
  potentials.bondBends = {term};
  System system = makeChainSystem(makeTestForceField(), potentials, {a, b, c, bentChain[3]});
  const auto layout = buildMinimizationDofLayout(system.moleculeData, system.components);
  const auto ay = layout.flexibleAtomDof(0, 0, MinimizationDofAxis::Y).value();
  const auto cy = layout.flexibleAtomDof(0, 2, MinimizationDofAxis::Y).value();
  // Differentiating the transverse force on A with respect to C isolates the angular curvature.
  for (double displacement : {c.y, 1.e-15, 0.0})
  {
    system.spanOfMoleculeAtoms()[2].position.y = displacement;
    GeneralizedHessian hessian(layout.numDofs(), 1);
    Interactions::computeIntraMolecularBondBendHessian(system.moleculeData, system.spanOfMoleculeAtoms(),
        system.components, layout, hessian, system.spanOfMoleculeDynamics());
    EXPECT_NEAR(hessian(ay, cy) / energy, -4.0 / (offset * offset), 1.e-6) << displacement;
  }
}

TEST(minimization_hessian_cross, bond_bend_screened_vessal)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bondBends = {BondBendPotential({0, 1, 2}, BondBendType::ScreenedVessal, {60000.0, 109.5, 1.2, 1.2})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularBondBendHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const BondBendPotential &t : p.bondBends)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position);
        return energy;
      });
}

TEST(minimization_hessian_cross, bond_bend_truncated_vessal)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bondBends = {BondBendPotential({0, 1, 2}, BondBendType::TruncatedVessal, {60000.0, 109.5, 4.0, 2.6})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularBondBendHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const BondBendPotential &t : p.bondBends)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position);
        return energy;
      });
}

TEST(minimization_hessian_cross, bend_bend_cvff)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bendBends = {BendBendPotential({0, 1, 2, 3}, BendBendType::CVFF, {50000.0, 109.5, 109.5})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularBendBendHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const BendBendPotential &t : p.bendBends)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position, atoms[t.identifiers[3]].position);
        return energy;
      });
}

TEST(minimization_hessian_cross, bend_bend_mm3)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bendBends = {BendBendPotential({0, 1, 2, 3}, BendBendType::MM3, {1.5, 109.5, 109.5})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularBendBendHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const BendBendPotential &t : p.bendBends)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position, atoms[t.identifiers[3]].position);
        return energy;
      });
}

TEST(minimization_hessian_cross, bond_torsion_mm3)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bondTorsions = {BondTorsionPotential({0, 1, 2, 3}, BondTorsionType::MM3, {2.0, 1.0, 0.5, 1.54})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularBondTorsionHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const BondTorsionPotential &t : p.bondTorsions)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position, atoms[t.identifiers[3]].position);
        return energy;
      });
}

// An outer bond of no length has no direction: the gradients stay finite (0 * (0 / 0) was a NaN on all four atoms
// and in the strain derivative).
TEST(minimization_hessian_cross, bond_torsion_with_a_coincident_outer_atom_is_finite)
{
  const BondTorsionPotential potential({0, 1, 2, 3}, BondTorsionType::MM3, {2.0, 1.0, 0.5, 1.54});
  const double3 b(0.0, 0.0, 0.0), c(1.5, 0.0, 0.0), d(2.0, 1.2, 0.4);
  const auto [energy, gradients, strain] = potential.potentialEnergyGradientStrain(b, b, c, d);
  EXPECT_TRUE(energy == energy);
  for (const double3& gradient : gradients)
  {
    EXPECT_TRUE(gradient.x == gradient.x && gradient.y == gradient.y && gradient.z == gradient.z);
  }
  EXPECT_TRUE(strain.ax == strain.ax && strain.by == strain.by && strain.cz == strain.cz && strain.bx == strain.bx);
}

TEST(minimization_hessian_cross, bend_torsion_cvff)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bendTorsions = {BendTorsionPotential({0, 1, 2, 3}, BendTorsionType::CVFF, {5000.0, 109.5, 109.5})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularBendTorsionHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const BendTorsionPotential &t : p.bendTorsions)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position, atoms[t.identifiers[3]].position);
        return energy;
      });
}

TEST(minimization_hessian_cross, bend_torsion_smoothed_three_cosine)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bendTorsions = {
      BendTorsionPotential({0, 1, 2, 3}, BendTorsionType::SmoothedThreeCosine, {1000.0, 500.0, 800.0})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularBendTorsionHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const BendTorsionPotential &t : p.bendTorsions)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position, atoms[t.identifiers[3]].position);
        return energy;
      });
}

TEST(minimization_hessian_cross, bend_torsion_nicholas)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bendTorsions = {BendTorsionPotential({0, 1, 2, 3}, BendTorsionType::Nicholas, {1000.0, 500.0, 800.0})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularBendTorsionHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const BendTorsionPotential &t : p.bendTorsions)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position, atoms[t.identifiers[3]].position);
        return energy;
      });
}

TEST(minimization_hessian_cross, bend_torsion_smoothed_cff)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bendTorsions = {BendTorsionPotential({0, 1, 2, 3}, BendTorsionType::SmoothedCFF, {1000.0, 500.0, 800.0})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularBendTorsionHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const BendTorsionPotential &t : p.bendTorsions)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position, atoms[t.identifiers[3]].position);
        return energy;
      });
}

TEST(minimization_hessian_cross, bend_torsion_smoothed_cff3)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bendTorsions = {
      BendTorsionPotential({0, 1, 2, 3}, BendTorsionType::SmoothedCFF3, {5000.0, 109.5, 109.5})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularBendTorsionHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const BendTorsionPotential &t : p.bendTorsions)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position, atoms[t.identifiers[3]].position);
        return energy;
      });
}

TEST(minimization_hessian_cross, bend_torsion_smoothed_cff2)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bendTorsions = {BendTorsionPotential({0, 1, 2, 3}, BendTorsionType::SmoothedCFF2, {1000.0, 500.0, 800.0})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularBendTorsionHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const BendTorsionPotential &t : p.bendTorsions)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position, atoms[t.identifiers[3]].position);
        return energy;
      });
}

TEST(minimization_hessian_cross, bend_torsion_smoothed_phi)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bendTorsions = {BendTorsionPotential({0, 1, 2, 3}, BendTorsionType::Smoothed, {1500.0, 3.0, 0.0})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularBendTorsionHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const BendTorsionPotential &t : p.bendTorsions)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position, atoms[t.identifiers[3]].position);
        return energy;
      });
}

namespace
{
void runInversionBendTest(InversionBendType type, std::vector<double> parameters)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.inversionBends = {InversionBendPotential({0, 1, 2, 3}, type, parameters)};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularInversionBendHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const InversionBendPotential &t : p.inversionBends)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position, atoms[t.identifiers[3]].position);
        return energy;
      });
}
}  // namespace

TEST(minimization_hessian_cross, inversion_bend_harmonic)
{
  runInversionBendTest(InversionBendType::Harmonic, {60000.0, 25.0});
}

TEST(minimization_hessian_cross, inversion_bend_harmonic_cosine)
{
  runInversionBendTest(InversionBendType::HarmonicCosine, {60000.0, 25.0});
}

TEST(minimization_hessian_cross, inversion_bend_planar)
{
  runInversionBendTest(InversionBendType::Planar, {60000.0});
}

TEST(minimization_hessian_cross, inversion_bend_harmonic2)
{
  runInversionBendTest(InversionBendType::Harmonic2, {60000.0, 25.0});
}

TEST(minimization_hessian_cross, inversion_bend_harmonic_cosine2)
{
  runInversionBendTest(InversionBendType::HarmonicCosine2, {60000.0, 25.0});
}

TEST(minimization_hessian_cross, inversion_bend_planar2)
{
  runInversionBendTest(InversionBendType::Planar2, {60000.0});
}

TEST(minimization_hessian_cross, inversion_bend_mm3)
{
  runInversionBendTest(InversionBendType::MM3, {0.5, 25.0});
}

// The out-of-plane-bend energy is currently a stub returning zero, so its analytic Hessian must be
// exactly zero and agree with the finite-difference of the (zero) energy. This guards the wiring of
// the driver through the shared four-body hyper-dual scatter: once a real functional form is added to
// both OutOfPlaneBendPotential::calculateEnergy and the hyper-dual energy expression, this test starts
// validating the physics automatically.
TEST(minimization_hessian_cross, out_of_plane_bend_harmonic)
{
  Potentials::IntraMolecularPotentials potentials{};
  potentials.outOfPlaneBends = {OutOfPlaneBendPotential({0, 1, 2, 3}, OutOfPlaneBendType::Harmonic, {60000.0, 25.0})};

  runCrossTest(
      potentials, &Interactions::computeIntraMolecularOutOfPlaneBendHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials &p)
      {
        double energy = 0.0;
        for (const OutOfPlaneBendPotential &t : p.outOfPlaneBends)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position, atoms[t.identifiers[3]].position);
        return energy;
      });
}

// Smoothed bend-torsion at a straight bend A-B-C: the smoothing vanishes and so do the energy, the gradient and the
// Hessian, while the dihedral (and the normalized arm the energy used) is undefined. Before, the zero arm was
// normalized into NaN and 0 * NaN poisoned all three.
TEST(minimization_hessian_cross, smoothed_bend_torsion_vanishes_at_a_straight_bend)
{
  const std::array<double3, 4> straight{double3(-1.5, 0.0, 0.0), double3(0.0, 0.0, 0.0), double3(1.54, 0.0, 0.0),
                                        double3(2.1, 1.2, 1.0)};
  for (BendTorsionType type :
       {BendTorsionType::Smoothed, BendTorsionType::SmoothedThreeCosine, BendTorsionType::SmoothedCFF,
        BendTorsionType::SmoothedCFF2, BendTorsionType::SmoothedCFF3, BendTorsionType::Nicholas})
  {
    const BendTorsionPotential term({0, 1, 2, 3}, type, {1000.0, 109.5, 109.5});
    const double energy = term.calculateEnergy(straight[0], straight[1], straight[2], straight[3]);
    const auto [energyGradient, gradient, strain] =
        term.potentialEnergyGradientStrain(straight[0], straight[1], straight[2], straight[3]);
    EXPECT_EQ(std::to_string(energy), std::to_string(0.0)) << static_cast<int>(type);
    EXPECT_EQ(std::to_string(energyGradient), std::to_string(0.0)) << static_cast<int>(type);
    for (const double3& g : gradient) EXPECT_EQ(std::to_string(g.x + g.y + g.z), std::to_string(0.0));

    Potentials::IntraMolecularPotentials potentials{};
    potentials.bendTorsions = {term};
    expectFiniteHessian(potentials, &Interactions::computeIntraMolecularBendTorsionHessian, straight);
  }
}

// Inversion bend at (and next to) a planar centre: chi = 0 made acos(cos chi) singular in the hyper-dual Hessian
// (an infinite first and a NaN second derivative of acos at 1); the Hessian now uses asin(sin chi).
TEST(minimization_hessian_cross, inversion_bend_hessian_at_a_planar_centre)
{
  const std::array<double3, 4> planar{double3(-0.5, 1.4, 0.0), double3(0.0, 0.0, 0.0), double3(1.54, 0.0, 0.0),
                                      double3(-0.6, -1.2, 0.0)};
  for (const auto& [type, parameters] :
       std::vector<std::pair<InversionBendType, std::vector<double>>>{{InversionBendType::Harmonic, {60000.0, 25.0}},
                                                                      {InversionBendType::Harmonic2, {60000.0, 25.0}},
                                                                      {InversionBendType::MM3, {0.5, 25.0}}})
  {
    Potentials::IntraMolecularPotentials potentials{};
    potentials.inversionBends = {InversionBendPotential({0, 1, 2, 3}, type, parameters)};
    expectFiniteHessian(potentials, &Interactions::computeIntraMolecularInversionBendHessian, planar);
  }

  // one degree out of the plane: the energy is smooth there (it has a kink in the plane itself, chi = |chi|); the step
  // stays at 1e-4 because the reference energy takes acos near cos(chi) = 1, whose round-off swamps smaller steps
  const std::array<double3, 4> nearPlanar{double3(-0.5, 1.4, 0.0), double3(0.0, 0.0, 0.0), double3(1.54, 0.0, 0.0),
                                          double3(-0.6, -1.2, 0.0236)};
  Potentials::IntraMolecularPotentials potentials{};
  potentials.inversionBends = {InversionBendPotential({0, 1, 2, 3}, InversionBendType::Harmonic, {60000.0, 25.0})};
  runCrossTest(
      potentials, &Interactions::computeIntraMolecularInversionBendHessian,
      [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials& p)
      {
        double energy = 0.0;
        for (const InversionBendPotential& t : p.inversionBends)
          energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                      atoms[t.identifiers[2]].position, atoms[t.identifiers[3]].position);
        return energy;
      },
      1e-4, 5e-3, nearPlanar);
}

// Bond-bend cross terms at (and next to) a straight angle A-B-C. A screened Vessal term with p_1 = 180 degrees,
// p_0 (theta - pi)^2 / 8 exp(..) in the limit, was 0/0 = NaN there in the energy, the gradient and the Hessian. And a
// term with its minimum on the line lost its transverse curvature in the Hessian: the angle came from the arc cosine,
// the sine was held at 1e-8, and the gradient of theta and dU/dtheta were nought, so the bending block was nought
// instead of U_theta,theta times the second derivative of the cosine. Near the line the term is now assembled in
// cos(theta), as the plain bend is; the energy is smooth there, and the finite differences of it check the Hessian.
TEST(minimization_hessian_cross, bond_bend_at_a_straight_angle)
{
  const auto bondBendEnergy = [](std::span<const Atom> atoms, const Potentials::IntraMolecularPotentials& p)
  {
    double energy = 0.0;
    for (const BondBendPotential& t : p.bondBends)
      energy += t.calculateEnergy(atoms[t.identifiers[0]].position, atoms[t.identifiers[1]].position,
                                  atoms[t.identifiers[2]].position);
    return energy;
  };
  const std::array<double3, 4> straight{double3(-1.5, 0.0, 0.0), double3(0.0, 0.0, 0.0), double3(1.54, 0.0, 0.0),
                                        double3(2.1, 1.2, 1.0)};
  const std::array<double3, 4> nearlyStraight{double3(-1.5, 0.0, 0.0), double3(0.0, 0.0, 0.0),
                                              double3(1.54, 2.0e-6, -1.0e-6), double3(2.1, 1.2, 1.0)};

  // the screened Vessal limit p_1 = 180 degrees: finite and zero on the line
  const BondBendPotential vessal({0, 1, 2}, BondBendType::ScreenedVessal, {60000.0, 180.0, 1.2, 1.2});
  const double energy = vessal.calculateEnergy(straight[0], straight[1], straight[2]);
  EXPECT_EQ(std::to_string(energy), std::to_string(0.0));
  const auto [energyGradient, gradient, strain] =
      vessal.potentialEnergyGradientStrain(straight[0], straight[1], straight[2]);
  EXPECT_EQ(std::to_string(energyGradient), std::to_string(0.0));
  for (const double3& g : gradient)
    EXPECT_EQ(std::to_string(std::abs(g.x) + std::abs(g.y) + std::abs(g.z)), std::to_string(0.0));

  for (const BondBendPotential& term :
       {vessal, BondBendPotential({0, 1, 2}, BondBendType::ScreenedHarmonic, {60000.0, 180.0, 1.2, 1.2})})
  {
    Potentials::IntraMolecularPotentials potentials{};
    potentials.bondBends = {term};
    expectFiniteHessian(potentials, &Interactions::computeIntraMolecularBondBendHessian, straight);
    runCrossTest(potentials, &Interactions::computeIntraMolecularBondBendHessian, bondBendEnergy, 1e-4, 5e-3,
                 straight);
    runCrossTest(potentials, &Interactions::computeIntraMolecularBondBendHessian, bondBendEnergy, 1e-4, 5e-3,
                 nearlyStraight);
  }

  // p_1 != 180 degrees: an infinite wall on the line, with no derivatives there (no NaN)
  Potentials::IntraMolecularPotentials potentials{};
  potentials.bondBends = {BondBendPotential({0, 1, 2}, BondBendType::ScreenedVessal, {60000.0, 109.5, 1.2, 1.2})};
  expectFiniteHessian(potentials, &Interactions::computeIntraMolecularBondBendHessian, straight);
}

// Two bonded atoms of a cross term on one point: the bond between them has no direction and an angle with it as an
// arm is not defined. The internal coordinates divided by the length of the bond, and the NaN went into every block
// of the Hessian the term touches (and into the gradient of the bend, the cross terms and the inversion bend). Such
// a term now has no derivative; the product of two bond lengths keeps those of the bond that has a length.
TEST(minimization_hessian_cross, terms_with_a_bond_of_no_length_have_finite_hessians)
{
  // the first atom on the second, and the second on the third
  const std::array<std::array<double3, 4>, 2> geometries{
      std::array<double3, 4>{double3(0.0, 0.0, 0.0), double3(0.0, 0.0, 0.0), double3(1.54, 0.0, 0.0),
                             double3(2.1, 1.2, 1.0)},
      std::array<double3, 4>{double3(-0.5, 1.4, 0.3), double3(0.0, 0.0, 0.0), double3(0.0, 0.0, 0.0),
                             double3(0.6, 1.2, 1.0)}};
  for (const std::array<double3, 4>& positions : geometries)
  {
    {
      Potentials::IntraMolecularPotentials potentials{};
      potentials.bondBonds = {BondBondPotential({0, 1, 2}, BondBondType::CVFF, {50000.0, 1.5, 1.5})};
      expectFiniteHessian(potentials, &Interactions::computeIntraMolecularBondBondHessian, positions);
    }
    {
      Potentials::IntraMolecularPotentials potentials{};
      potentials.bondBends = {BondBendPotential({0, 1, 2}, BondBendType::CVFF, {109.5, 40000.0, 1.5, 40000.0, 1.5})};
      expectFiniteHessian(potentials, &Interactions::computeIntraMolecularBondBendHessian, positions);
    }
    {
      Potentials::IntraMolecularPotentials potentials{};
      potentials.bendBends = {BendBendPotential({0, 1, 2, 3}, BendBendType::CVFF, {50000.0, 109.5, 109.5})};
      expectFiniteHessian(potentials, &Interactions::computeIntraMolecularBendBendHessian, positions);
    }
    {
      Potentials::IntraMolecularPotentials potentials{};
      potentials.bendTorsions = {BendTorsionPotential({0, 1, 2, 3}, BendTorsionType::CVFF, {5000.0, 109.5, 109.5})};
      expectFiniteHessian(potentials, &Interactions::computeIntraMolecularBendTorsionHessian, positions);
    }
    for (const InversionBendType type : {InversionBendType::Harmonic, InversionBendType::HarmonicCosine,
                                         InversionBendType::Planar, InversionBendType::MM3})
    {
      Potentials::IntraMolecularPotentials potentials{};
      potentials.inversionBends = {InversionBendPotential(
          {0, 1, 2, 3}, type, type == InversionBendType::MM3 ? std::vector<double>{0.5, 25.0}
                                                             : std::vector<double>{60000.0, 25.0})};
      expectFiniteHessian(potentials, &Interactions::computeIntraMolecularInversionBendHessian, positions);
    }
  }
}

namespace
{
// whether the Hessian, the gradients and the energy of the one term of 'potentials' are numbers at 'positions'
void expectFiniteDerivatives(
    const Potentials::IntraMolecularPotentials& intraMolecularPotentials,
    const std::function<RunningEnergy(std::span<const Molecule>, std::span<Atom>, std::span<const Component>,
                                      const MinimizationDofLayout&, GeneralizedHessian&, std::span<AtomDynamics>)>&
        computeFunction,
    const std::array<double3, 4>& positions, const std::string& label)
{
  ForceField forceField = makeTestForceField();
  System system = makeChainSystem(forceField, intraMolecularPotentials, positions);
  const MinimizationDofLayout layout = buildMinimizationDofLayout(system.moleculeData, system.components);
  ASSERT_EQ(layout.numDofs(), 12u);

  GeneralizedHessian hessian(layout.numDofs(), 1);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  std::span<AtomDynamics> dynamics = system.spanOfMoleculeDynamics();
  const RunningEnergy energy = computeFunction(system.moleculeData, atoms, system.components, layout, hessian, dynamics);

  EXPECT_TRUE(isFiniteValue(energy.potentialEnergy())) << label;
  for (std::size_t row = 0; row < layout.numDofs(); ++row)
  {
    for (std::size_t column = 0; column < layout.numDofs(); ++column)
    {
      EXPECT_TRUE(isFiniteValue(hessian(row, column))) << label << ", row " << row << ", column " << column;
    }
  }
  for (const AtomDynamics& atom : dynamics)
  {
    EXPECT_TRUE(isFiniteValue(atom.gradient.x) && isFiniteValue(atom.gradient.y) && isFiniteValue(atom.gradient.z))
        << label;
  }
}
}  // namespace

// The truncated Vessal form at a bend of nought, two arms on each other. Its second derivative has theta to the
// power p_2 - 2, which for an exponent below two is one over nought there, times a factor that is nought for
// p_2 = 0 and p_2 = 1: the Hessian was not a number. The powers of a base of nought are taken as their limits
// where those are finite, and as nought where they are not.
TEST(minimization_hessian_cross, the_truncated_vessal_hessian_at_a_bend_of_nought_is_finite)
{
  for (const double exponent : {0.0, 0.5, 1.0, 1.5, 2.0, 4.0})
  {
    Potentials::IntraMolecularPotentials potentials{};
    potentials.bondBends = {BondBendPotential({0, 1, 2}, BondBendType::TruncatedVessal, {60000.0, 109.5, exponent, 2.6})};
    expectFiniteDerivatives(potentials, &Interactions::computeIntraMolecularBondBendHessian,
                            {double3(1.4, 0.0, 0.0), double3(0.0, 0.0, 0.0), double3(1.5, 0.0, 0.0),
                             double3(2.2, 1.3, 0.4)},
                            std::format("exponent {}", exponent));
  }
}

// An inversion bend with the bond all but along the normal of the plane, where the angle is 90 degrees but for
// rounding: the square of its sine is within the last digit of one, and what is divided by, one minus that square,
// is nought or a few times 1e-16 of either sign. The term was left out where the cosine itself is small, which it
// is not found to be when it is worked out another way: the Hessian was not a number.
TEST(minimization_hessian_cross, the_inversion_bend_hessian_with_the_bond_along_the_normal_is_finite)
{
  const std::vector<std::pair<InversionBendType, std::vector<double>>> types = {
      {InversionBendType::Harmonic, {60000.0, 25.0}},  {InversionBendType::HarmonicCosine, {60000.0, 25.0}},
      {InversionBendType::Planar, {60000.0}},          {InversionBendType::Harmonic2, {60000.0, 25.0}},
      {InversionBendType::HarmonicCosine2, {60000.0, 25.0}}, {InversionBendType::Planar2, {60000.0}}};
  for (const auto& [type, parameters] : types)
  {
    for (const double offset : {1.06e-8, 0.0, 1.0e-9, 3.0e-8, -1.06e-8})
    {
      // each of the four atoms as the one off the plane of the other three
      for (std::size_t apex = 0; apex < 4; ++apex)
      {
        std::array<double3, 4> positions{};
        const std::array<double3, 3> plane{double3(0.0, 0.0, 0.0), double3(1.0, 0.0, 0.0), double3(0.0, 1.0, 0.0)};
        std::size_t next = 0;
        for (std::size_t atom = 0; atom < 4; ++atom)
        {
          positions[atom] = atom == apex ? double3(offset, 0.0, 1.0) : plane[next++];
        }
        Potentials::IntraMolecularPotentials potentials{};
        potentials.inversionBends = {InversionBendPotential({0, 1, 2, 3}, type, parameters)};
        expectFiniteDerivatives(potentials, &Interactions::computeIntraMolecularInversionBendHessian, positions,
                                std::format("type {}, offset {}, apex {}", std::to_underlying(type), offset, apex));
      }
    }
  }
}
