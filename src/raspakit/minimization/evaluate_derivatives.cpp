module;

module minimization_evaluate_derivatives;

import std;

import double3;
import double3x3;
import component;
import framework;
import forcefield;
import running_energy;
import minimization_cell_layout;
import minimization_rigid_kinematics;
import minimization_generalized_coordinates;
import interactions_intermolecular;
import interactions_framework_molecule;
import interactions_polarization_derivatives;

namespace
{
void assemblePositionGradient(const System& system, const MinimizationDofLayout& layout,
                              std::span<const Atom> moleculeAtomPositions,
                              std::span<const AtomDynamics> moleculeDynamics,
                              std::span<const AtomDynamics> frameworkDynamics, std::span<double> gradient)
{
  for (std::size_t atom = 0; atom < layout.numberOfFrameworkAtoms(); ++atom)
  {
    if (const auto base = layout.frameworkAtomDof(atom, MinimizationDofAxis::X))
    {
      gradient[*base + 0] = frameworkDynamics[atom].gradient.x;
      gradient[*base + 1] = frameworkDynamics[atom].gradient.y;
      gradient[*base + 2] = frameworkDynamics[atom].gradient.z;
    }
  }

  const Minimization::RigidDerivativeCache rigidCache = Minimization::RigidDerivativeCache::build(
      system.moleculeData, system.components, moleculeAtomPositions,
      system.framework.has_value() ? &*system.framework : nullptr, system.spanOfFrameworkAtoms());

  // Multiple atoms accumulate into the six DOFs of each rigid body (a whole rigid molecule or a
  // rigid group of a semi-flexible molecule), so zero those blocks before summing.
  for (const RigidBodyDofInfo& body : layout.rigidBodies())
  {
    for (std::size_t k = 0; k < 6; ++k)
    {
      gradient[body.base + k] = 0.0;
    }
  }

  // Framework rigid groups: gather atom gradients into the six-DOF blocks (force on the center of
  // mass plus the orientation-tangent torque via the per-atom orientation Jacobian).
  if (system.framework && system.framework->isMixed())
  {
    for (std::size_t atom = 0; atom < layout.numberOfFrameworkAtoms(); ++atom)
    {
      if (const auto comBase = layout.frameworkAtomRigidComDof(atom))
      {
        const Minimization::RigidAtomDerivatives& derivatives = rigidCache.frameworkAtom(atom);
        const double3 g = frameworkDynamics[atom].gradient;
        gradient[*comBase + 0] += g.x;
        gradient[*comBase + 1] += g.y;
        gradient[*comBase + 2] += g.z;
        gradient[*comBase + 3] += double3::dot(g, derivatives.dVecX);
        gradient[*comBase + 4] += double3::dot(g, derivatives.dVecY);
        gradient[*comBase + 5] += double3::dot(g, derivatives.dVecZ);
      }
    }
  }

  for (std::size_t moleculeIndex = 0; moleculeIndex < system.moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = system.moleculeData[moleculeIndex];
    for (std::size_t localAtom = 0; localAtom < molecule.numberOfAtoms; ++localAtom)
    {
      const AtomDynamics& dynamics = moleculeDynamics[molecule.atomIndex + localAtom];
      if (const auto comBase = layout.atomRigidComDof(moleculeIndex, localAtom))
      {
        const Minimization::RigidAtomDerivatives& derivatives = rigidCache.atom(moleculeIndex, localAtom);
        gradient[*comBase + 0] += dynamics.gradient.x;
        gradient[*comBase + 1] += dynamics.gradient.y;
        gradient[*comBase + 2] += dynamics.gradient.z;
        const std::size_t orientationBase = *comBase + 3;
        gradient[orientationBase + 0] += double3::dot(dynamics.gradient, derivatives.dVecX);
        gradient[orientationBase + 1] += double3::dot(dynamics.gradient, derivatives.dVecY);
        gradient[orientationBase + 2] += double3::dot(dynamics.gradient, derivatives.dVecZ);
      }
      else
      {
        const std::size_t base = layout.flexibleAtomDofBase(moleculeIndex, localAtom);
        gradient[base + 0] = dynamics.gradient.x;
        gradient[base + 1] = dynamics.gradient.y;
        gradient[base + 2] = dynamics.gradient.z;
      }
    }
  }
}

// Mass-weighted center of mass of a rigid body (a whole rigid molecule or a rigid group of a
// semi-flexible molecule) from the current atom positions.
double3 rigidBodyCenterOfMass(const System& system, const RigidBodyDofInfo& body)
{
  if (body.isFramework)
  {
    const Framework& framework = *system.framework;
    const FrameworkGroup& group = framework.groups[body.groupIndex];
    const std::span<const Atom> atoms = system.spanOfFrameworkAtoms();
    double3 weighted{};
    double3 centre{};
    double mass{};
    for (std::size_t k = 0; k != group.atoms.size(); ++k)
    {
      weighted += group.atomMasses[k] * atoms[group.atoms[k]].position;
      centre += atoms[group.atoms[k]].position;
      mass += group.atomMasses[k];
    }
    // (a group of massless sites has no centre of mass: its geometric centre, where 0 / 0 was a NaN)
    if (!(mass > 0.0)) return group.atoms.empty() ? centre : centre / static_cast<double>(group.atoms.size());
    return weighted / mass;
  }

  const Molecule& molecule = system.moleculeData[body.moleculeIndex];
  if (body.wholeMolecule)
  {
    return molecule.centerOfMassPosition;
  }
  const Component& component = system.components[molecule.componentId];
  const Fragment& group = component.fragmentGraph.fragments[body.groupIndex];
  const std::span<const Atom> atoms = system.spanOfMoleculeAtoms().subspan(molecule.atomIndex, molecule.numberOfAtoms);
  double3 weighted{};
  double3 centre{};
  double mass{};
  for (const std::size_t atom : group.atoms)
  {
    const double atomMass = component.definedAtoms[atom].second;
    weighted += atomMass * atoms[atom].position;
    centre += atoms[atom].position;
    mass += atomMass;
  }
  if (!(mass > 0.0)) return group.atoms.empty() ? centre : centre / static_cast<double>(group.atoms.size());
  return weighted / mass;
}

std::vector<double> affinePositionDirection(const System& system, const MinimizationDofLayout& layout,
                                            const double3x3& basis)
{
  std::vector<double> direction(layout.numberOfPositionDofs(), 0.0);
  const std::span<const Atom> frameworkAtoms = system.spanOfFrameworkAtoms();
  for (std::size_t atom = 0; atom < layout.numberOfFrameworkAtoms(); ++atom)
  {
    if (const auto base = layout.frameworkAtomDof(atom, MinimizationDofAxis::X))
    {
      const double3 value = basis * frameworkAtoms[atom].position;
      direction[*base + 0] = value.x;
      direction[*base + 1] = value.y;
      direction[*base + 2] = value.z;
    }
  }

  // Flexible atoms scale affinely with the cell; rigid bodies (whole rigid molecules and rigid
  // groups of semi-flexible molecules) scale through their center of mass only, with the
  // orientation degrees of freedom left invariant.
  const std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  for (std::size_t moleculeIndex = 0; moleculeIndex < system.moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = system.moleculeData[moleculeIndex];
    for (std::size_t atom = 0; atom < molecule.numberOfAtoms; ++atom)
    {
      if (const auto dof = layout.flexibleAtomDof(moleculeIndex, atom, MinimizationDofAxis::X))
      {
        const double3 value = basis * atoms[molecule.atomIndex + atom].position;
        direction[*dof + 0] = value.x;
        direction[*dof + 1] = value.y;
        direction[*dof + 2] = value.z;
      }
    }
  }
  for (const RigidBodyDofInfo& body : layout.rigidBodies())
  {
    const double3 value = basis * rigidBodyCenterOfMass(system, body);
    direction[body.base + 0] = value.x;
    direction[body.base + 1] = value.y;
    direction[body.base + 2] = value.z;
  }
  return direction;
}

std::vector<double> affineGradientDirection(const System& system, const MinimizationDofLayout& layout,
                                            const double3x3& basis, std::span<const double> gradient)
{
  std::vector<double> direction(layout.numberOfPositionDofs(), 0.0);
  for (std::size_t atom = 0; atom < layout.numberOfFrameworkAtoms(); ++atom)
  {
    if (const auto base = layout.frameworkAtomDof(atom, MinimizationDofAxis::X))
    {
      const double3 value = basis * double3(gradient[*base + 0], gradient[*base + 1], gradient[*base + 2]);
      direction[*base + 0] = value.x;
      direction[*base + 1] = value.y;
      direction[*base + 2] = value.z;
    }
  }
  for (std::size_t moleculeIndex = 0; moleculeIndex < system.moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = system.moleculeData[moleculeIndex];
    for (std::size_t atom = 0; atom < molecule.numberOfAtoms; ++atom)
    {
      if (const auto dof = layout.flexibleAtomDof(moleculeIndex, atom, MinimizationDofAxis::X))
      {
        const double3 value = basis * double3(gradient[*dof + 0], gradient[*dof + 1], gradient[*dof + 2]);
        direction[*dof + 0] = value.x;
        direction[*dof + 1] = value.y;
        direction[*dof + 2] = value.z;
      }
    }
  }
  for (const RigidBodyDofInfo& body : layout.rigidBodies())
  {
    const std::size_t base = body.base;
    const double3 value = basis * double3(gradient[base + 0], gradient[base + 1], gradient[base + 2]);
    direction[base + 0] = value.x;
    direction[base + 1] = value.y;
    direction[base + 2] = value.z;
  }
  return direction;
}

double matrixContraction(const double3x3& lhs, const double3x3& rhs)
{
  double result = 0.0;
  for (std::size_t column = 0; column < 3; ++column)
  {
    for (std::size_t row = 0; row < 3; ++row)
    {
      result += lhs.mm[column][row] * rhs.mm[column][row];
    }
  }
  return result;
}

void addAffineCellDerivatives(const System& system, const MinimizationDofLayout& layout,
                              const CellMinimizationLayout& cellLayout, std::span<double> gradient,
                              GeneralizedHessian& hessian)
{
  std::vector<std::vector<double>> firstDirections;
  std::vector<std::vector<double>> secondDirections(cellLayout.size() * cellLayout.size());
  firstDirections.reserve(cellLayout.size());
  for (const double3x3& basis : cellLayout.bases)
  {
    firstDirections.push_back(affinePositionDirection(system, layout, basis));
  }
  for (std::size_t a = 0; a < cellLayout.size(); ++a)
  {
    for (std::size_t b = 0; b < cellLayout.size(); ++b)
    {
      secondDirections[a * cellLayout.size() + b] =
          affinePositionDirection(system, layout, cellStrainSecondDerivative(cellLayout, a, b));
    }
  }

  const std::size_t positionDofs = layout.numberOfPositionDofs();
  const std::size_t totalDofs = layout.numDofs();
  for (std::size_t a = 0; a < cellLayout.size(); ++a)
  {
    const std::size_t cellA = *layout.cellDof(a);
    const std::span<const double> positionGradient = gradient.first(positionDofs);
    const std::vector<double> geometricMixed =
        affineGradientDirection(system, layout, cellLayout.bases[a], positionGradient);
    for (std::size_t position = 0; position < positionDofs; ++position)
    {
      double mixed = 0.0;
      for (std::size_t q = 0; q < positionDofs; ++q)
      {
        mixed += hessian.positionPosition()[position * totalDofs + q] * firstDirections[a][q];
      }
      mixed += geometricMixed[position];
      hessian.add(position, cellA, mixed);
      hessian.add(cellA, position, mixed);
    }
    for (std::size_t b = 0; b < cellLayout.size(); ++b)
    {
      double value = std::inner_product(positionGradient.begin(), positionGradient.end(),
                                        secondDirections[a * cellLayout.size() + b].begin(), 0.0);
      for (std::size_t p = 0; p < positionDofs; ++p)
      {
        for (std::size_t q = 0; q < positionDofs; ++q)
        {
          value += firstDirections[a][p] * hessian.positionPosition()[p * totalDofs + q] * firstDirections[b][q];
        }
      }
      hessian.add(cellA, *layout.cellDof(b), value);
    }
  }
}

// Rigid-body degrees of freedom that drive a single Cartesian atom site: the three
// center-of-mass translations (weight = unit axis) plus, for rigid molecules, the three
// orientation rotations (weight = dVec = e_axis x (r - r_com)). A flexible atom or framework
// atom carries only its three Cartesian translations.
struct PolarizationSiteDof
{
  bool hasDof{false};
  bool rigid{false};
  std::size_t base{};             // flexible/framework Cartesian base, or rigid center-of-mass base
  std::size_t orientationBase{};  // rigid orientation base
  std::array<double3, 3> dVec{};  // rigid orientation Jacobian columns
};

// (dof index, dr/dq) contributions that map a Cartesian site displacement to generalized DOFs.
std::vector<std::pair<std::size_t, double3>> polarizationSiteEntries(const PolarizationSiteDof& site)
{
  std::vector<std::pair<std::size_t, double3>> entries;
  entries.reserve(site.rigid ? 6 : 3);
  entries.emplace_back(site.base + 0, double3(1.0, 0.0, 0.0));
  entries.emplace_back(site.base + 1, double3(0.0, 1.0, 0.0));
  entries.emplace_back(site.base + 2, double3(0.0, 0.0, 1.0));
  if (site.rigid)
  {
    entries.emplace_back(site.orientationBase + 0, site.dVec[0]);
    entries.emplace_back(site.orientationBase + 1, site.dVec[1]);
    entries.emplace_back(site.orientationBase + 2, site.dVec[2]);
  }
  return entries;
}

// u^T H v for a row-major 3x3 Cartesian Hessian block H.
double contractHessianBlock(const double3& u, const std::array<double, 9>& block, const double3& v)
{
  const double3 hv(block[0] * v.x + block[1] * v.y + block[2] * v.z,
                   block[3] * v.x + block[4] * v.y + block[5] * v.z,
                   block[6] * v.x + block[7] * v.y + block[8] * v.z);
  return double3::dot(u, hv);
}

// Add the analytic polarization gradient (into the atom dynamics, so it flows through
// assemblePositionGradient, which projects it onto center-of-mass and orientation DOFs) and the
// polarization position-position Hessian. The Cartesian atom-atom Hessian blocks are projected onto
// the generalized DOFs as H_gen = J^T H_cart J plus the gradient-curvature term Sum_i grad_i . ddVec_i
// on the rigid orientation blocks, so both flexible and rigid molecules are supported.
void addPolarizationDerivatives(System& system, const MinimizationDofLayout& layout,
                                DerivativeCapabilities capabilities, DerivativeResults& results)
{
  const ForceField& forceField = system.forceField;
  if (!forceField.computePolarization) return;

  // Fixed atoms of a mixed framework simply drop out below (no DOFs), but rigid framework groups
  // would need their polarization blocks projected onto center-of-mass/orientation DOFs.
  if (system.framework && system.framework->isMixed() &&
      std::ranges::any_of(system.framework->groups, [](const FrameworkGroup& g) { return g.isRigidBody(); }))
  {
    throw std::runtime_error(
        "polarization derivatives are not implemented for frameworks with rigid groups");
  }

  const std::span<const Atom> frameworkAtoms = system.spanOfFrameworkAtoms();
  const std::span<const Atom> moleculeAtoms = system.spanOfMoleculeAtoms();
  const std::size_t numberOfFrameworkAtoms = frameworkAtoms.size();
  const std::size_t numberOfMoleculeAtoms = moleculeAtoms.size();
  const std::size_t numberOfAtoms = numberOfFrameworkAtoms + numberOfMoleculeAtoms;
  const bool flexibleFramework = system.framework.has_value() && !system.framework->rigid;

  const Minimization::RigidDerivativeCache rigidCache =
      Minimization::RigidDerivativeCache::build(system.moleculeData, system.components, moleculeAtoms);

  // Map each global atom (framework atoms first, then molecule atoms) to its generalized DOFs.
  std::vector<std::uint8_t> movable(numberOfAtoms, 0);
  std::vector<PolarizationSiteDof> sites(numberOfAtoms);
  if (flexibleFramework)
  {
    for (std::size_t atom = 0; atom < numberOfFrameworkAtoms; ++atom)
    {
      if (const auto dof = layout.frameworkAtomDof(atom, MinimizationDofAxis::X))
      {
        movable[atom] = 1;
        sites[atom] = PolarizationSiteDof{.hasDof = true, .rigid = false, .base = *dof};
      }
    }
  }
  for (std::size_t moleculeIndex = 0; moleculeIndex < system.moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = system.moleculeData[moleculeIndex];
    for (std::size_t localAtom = 0; localAtom < molecule.numberOfAtoms; ++localAtom)
    {
      const std::size_t global = numberOfFrameworkAtoms + molecule.atomIndex + localAtom;
      movable[global] = 1;
      if (const auto comBase = layout.atomRigidComDof(moleculeIndex, localAtom))
      {
        const std::size_t orientationBase = *layout.atomRigidOrientationDof(moleculeIndex, localAtom);
        const Minimization::RigidAtomDerivatives& derivatives = rigidCache.atom(moleculeIndex, localAtom);
        sites[global] = PolarizationSiteDof{.hasDof = true,
                                            .rigid = true,
                                            .base = *comBase,
                                            .orientationBase = orientationBase,
                                            .dVec = {derivatives.dVecX, derivatives.dVecY, derivatives.dVecZ}};
      }
      else
      {
        sites[global] = PolarizationSiteDof{
            .hasDof = true, .rigid = false, .base = layout.flexibleAtomDofBase(moleculeIndex, localAtom)};
      }
    }
  }

  // Cell-strain derivatives are needed whenever cell degrees of freedom are active and their gradient or a
  // Hessian is requested (variable-cell minimization / elastic constants).
  const bool wantStrain = layout.numberOfCellDofs() > 0 &&
                          (capabilities.gradient || capabilities.hessianPositionPosition ||
                           capabilities.hessianPositionStrain || capabilities.hessianStrainStrain);
  const CellMinimizationLayout cellLayout =
      wantStrain ? makeCellMinimizationLayout(system.cellMinimizationType, system.monoclinicAngleType)
                 : CellMinimizationLayout{};
  const std::size_t numberOfCellStrainBases = wantStrain ? cellLayout.bases.size() : 0;
  // The single isotropic strain block (every position and the box scaled with exp(epsilon), the generator the
  // identity) that the other interactions fill when a position-strain or strain-strain Hessian is requested: its
  // basis comes after those of the cell degrees of freedom.
  const bool wantIsotropicStrain = results.hessian.numStrain() == 1 &&
                                   (capabilities.hessianPositionStrain || capabilities.hessianStrainStrain);
  std::vector<double3x3> strainBases;
  if (wantStrain) strainBases.assign(cellLayout.bases.begin(), cellLayout.bases.end());
  if (wantIsotropicStrain) strainBases.push_back(double3x3::identity());

  const Interactions::PolarizationDerivatives derivatives =
      Interactions::computePolarizationDerivatives(system, movable, strainBases);
  results.energy += derivatives.energy;

  std::span<AtomDynamics> frameworkDynamics = system.spanOfFrameworkDynamics();
  std::span<AtomDynamics> moleculeDynamics = system.spanOfMoleculeDynamics();
  for (std::size_t atom = 0; atom < numberOfFrameworkAtoms; ++atom)
  {
    frameworkDynamics[atom].gradient += derivatives.gradient[atom];
  }
  for (std::size_t atom = 0; atom < numberOfMoleculeAtoms; ++atom)
  {
    moleculeDynamics[atom].gradient += derivatives.gradient[numberOfFrameworkAtoms + atom];
  }

  // The cell-DOF gradient (polarization stress) is added on top of the value already assembled from
  // strainGradient(), also when no Hessian is requested.
  if (wantStrain && capabilities.gradient && !results.gradient.empty())
  {
    for (std::size_t a = 0; a < numberOfCellStrainBases; ++a)
    {
      results.gradient[*layout.cellDof(a)] += derivatives.cellGradient[a];
    }
  }

  if (!(capabilities.hessianPositionPosition || capabilities.hessianPositionStrain ||
        capabilities.hessianStrainStrain))
  {
    return;
  }

  // Project each Cartesian block H_cart^{ij} onto the generalized DOFs: H_gen[p, q] += J_i(p)^T H^{ij} J_j(q).
  for (const auto& [pair, block] : derivatives.hessianBlocks)
  {
    const std::size_t i = pair[0];
    const std::size_t j = pair[1];
    if (!movable[i] || !movable[j]) continue;
    const std::vector<std::pair<std::size_t, double3>> entriesI = polarizationSiteEntries(sites[i]);
    const std::vector<std::pair<std::size_t, double3>> entriesJ = polarizationSiteEntries(sites[j]);
    for (const auto& [dofI, weightI] : entriesI)
    {
      for (const auto& [dofJ, weightJ] : entriesJ)
      {
        results.hessian.add(dofI, dofJ, contractHessianBlock(weightI, block, weightJ));
      }
    }
  }

  // Gradient-curvature term: rigid orientation blocks (whole rigid molecules and rigid groups of semi-flexible
  // molecules) pick up Sum_i grad_i . ddVec_i (k-independent, on-site).
  for (std::size_t moleculeIndex = 0; moleculeIndex < system.moleculeData.size(); ++moleculeIndex)
  {
    const Molecule& molecule = system.moleculeData[moleculeIndex];
    for (std::size_t localAtom = 0; localAtom < molecule.numberOfAtoms; ++localAtom)
    {
      const std::optional<std::size_t> orientation = layout.atomRigidOrientationDof(moleculeIndex, localAtom);
      if (!orientation.has_value()) continue;
      const std::size_t orientationBase = *orientation;
      const std::size_t global = numberOfFrameworkAtoms + molecule.atomIndex + localAtom;
      const double3 gradient = derivatives.gradient[global];
      const Minimization::RigidAtomDerivatives& rigidDerivatives = rigidCache.atom(moleculeIndex, localAtom);
      const std::array<std::array<double3, 3>, 3> ddVec = {
          {{rigidDerivatives.ddVecAX, rigidDerivatives.ddVecAY, rigidDerivatives.ddVecAZ},
           {rigidDerivatives.ddVecAY, rigidDerivatives.ddVecBY, rigidDerivatives.ddVecBZ},
           {rigidDerivatives.ddVecAZ, rigidDerivatives.ddVecBZ, rigidDerivatives.ddVecCZ}}};
      for (std::size_t alpha = 0; alpha < 3; ++alpha)
      {
        for (std::size_t beta = 0; beta < 3; ++beta)
        {
          results.hessian.add(orientationBase + alpha, orientationBase + beta,
                              double3::dot(gradient, ddVec[alpha][beta]));
        }
      }
    }
  }

  // Cell-strain contributions (variable-cell minimization / elastic constants); the strain-strain block is
  // scattered directly onto the cell degrees of freedom.
  //
  // The position-strain block d^2U/dq ds_a = Sum_j J_j(q) . G_j^a + Sum_j grad_j . d^2 y_j/dq ds_a splits
  // into the projected *pure* force change G_j^a (returned in `positionStrain`, projected here exactly like
  // the position-position block) plus a kinematic term. Under strain each atom moves via its center of mass
  // (d^2 y_j/dq ds_a = B_a e for a translational DOF, zero for a rigid-orientation DOF), so the kinematic
  // term is B_a . grad_j added onto the translational base only; rigid-molecule atoms share a center-of-mass
  // base, so their contributions sum to B_a . grad_com.
  const std::size_t numberOfStrainBases = derivatives.numberOfStrainBases;
  if (wantStrain)
  {
    for (std::size_t global = 0; global < numberOfAtoms; ++global)
    {
      if (!movable[global]) continue;
      const PolarizationSiteDof& site = sites[global];
      const std::vector<std::pair<std::size_t, double3>> entries = polarizationSiteEntries(site);
      const double3 gradient = derivatives.gradient[global];
      for (std::size_t a = 0; a < numberOfCellStrainBases; ++a)
      {
        const double3 positionStrain = derivatives.positionStrain[global * numberOfStrainBases + a];
        const std::size_t cellA = *layout.cellDof(a);
        for (const auto& [dof, weight] : entries)
        {
          const double value = double3::dot(weight, positionStrain);
          results.hessian.add(dof, cellA, value);
          results.hessian.add(cellA, dof, value);
        }
        // Kinematic term B_a . grad on the translational (center-of-mass / Cartesian) base.
        const double3 kinematic = cellLayout.bases[a] * gradient;
        results.hessian.add(site.base + 0, cellA, kinematic.x);
        results.hessian.add(cellA, site.base + 0, kinematic.x);
        results.hessian.add(site.base + 1, cellA, kinematic.y);
        results.hessian.add(cellA, site.base + 1, kinematic.y);
        results.hessian.add(site.base + 2, cellA, kinematic.z);
        results.hessian.add(cellA, site.base + 2, kinematic.z);
      }
    }

    for (std::size_t a = 0; a < numberOfCellStrainBases; ++a)
    {
      for (std::size_t b = 0; b < numberOfCellStrainBases; ++b)
      {
        results.hessian.add(*layout.cellDof(a), *layout.cellDof(b),
                            derivatives.strainStrain[a * numberOfStrainBases + b]);
      }
    }
  }

  // The isotropic strain block, as the cell blocks above with the identity generator: the projected force change
  // plus the kinematic term grad on the translational base (the positions scale with the strain).
  if (wantIsotropicStrain)
  {
    const std::size_t isotropic = numberOfCellStrainBases;
    for (std::size_t global = 0; global < numberOfAtoms; ++global)
    {
      if (!movable[global]) continue;
      const PolarizationSiteDof& site = sites[global];
      const double3 positionStrain = derivatives.positionStrain[global * numberOfStrainBases + isotropic];
      for (const auto& [dof, weight] : polarizationSiteEntries(site))
      {
        results.hessian.addPositionStrain(dof, 0, double3::dot(weight, positionStrain));
      }
      const double3 gradient = derivatives.gradient[global];
      results.hessian.addPositionStrain(site.base + 0, 0, gradient.x);
      results.hessian.addPositionStrain(site.base + 1, 0, gradient.y);
      results.hessian.addPositionStrain(site.base + 2, 0, gradient.z);
    }
    results.hessian.addStrainStrain(0, 0, derivatives.strainStrain[isotropic * numberOfStrainBases + isotropic]);
  }
}

void evaluateMBXDerivatives(System& system, const MinimizationDofLayout& layout, DerivativeCapabilities capabilities,
                            DerivativeResults& results)
{
  const bool withCell = layout.numberOfCellDofs() != 0;
  if (capabilities.hessianPositionStrain || capabilities.hessianStrainStrain ||
      (withCell && capabilities.hessianPositionPosition))
    throw std::invalid_argument("Variable-cell MBX minimization requires first derivatives only");
  if (withCell && (system.mbx.minimizationCluster || !system.mbx.minimizationLBFGS))
    throw std::invalid_argument("Variable-cell MBX requires periodic L-BFGS minimization");

  const std::size_t n = layout.numDofs();
  if (capabilities.gradient && results.gradient.size() != n)
    throw std::invalid_argument("MBX minimization gradient has the wrong size");
  double3x3 strainDerivative{};
  results.energy =
      system.mbxMinimizationEnergyGradient(withCell && capabilities.gradient ? &strainDerivative : nullptr);
  if (withCell)
  {
    const double pressureVolume = system.pressure * system.simulationBox.volume;
    results.energy += pressureVolume;
    if (capabilities.gradient)
    {
      const auto cell = makeCellMinimizationLayout(system.cellMinimizationType, system.monoclinicAngleType);
      const auto atoms = system.spanOfMoleculeAtoms();
      const auto dynamics = system.spanOfMoleculeDynamics();
      // MBX differentiates a fully affine strain. For each rigid body only its center
      // follows the lattice, so subtract the internal lever arms from that derivative.
      for (const RigidBodyDofInfo& body : layout.rigidBodies())
      {
        const auto& molecule = system.moleculeData[body.moleculeIndex];
        const double3 center = rigidBodyCenterOfMass(system, body);
        for (std::size_t i = 0; i < molecule.numberOfAtoms; ++i)
        {
          if (layout.atomRigidComDof(body.moleculeIndex, i) != body.base) continue;
          const auto index = molecule.atomIndex + i;
          const double3 arm = atoms[index].position - center;
          const double3 g = dynamics[index].gradient;
          strainDerivative -= double3x3(arm.x * g, arm.y * g, arm.z * g);
        }
      }
      // In stock MBX 1.4 the real dipole virial copies one triangular product,
      // but the reciprocal virial uses the symmetric product. Never use the
      // resulting off-diagonal stress for a cell update. A rotated cell can
      // mix off-diagonal terms into a lab-frame uniaxial derivative as well.
      const auto& box = system.simulationBox.cell;
      const bool rotated = box.ay != 0.0 || box.az != 0.0 || box.bz != 0.0;
      for (std::size_t a = 0; a < cell.size(); ++a)
      {
        const std::size_t index = *layout.cellDof(a);
        const auto& basis = cell.bases[a];
        double dU = matrixContraction(strainDerivative, basis);
        if (system.mbx.numericalShear && cell.size() > 1 && (rotated || basis.trace() == 0.0))
        {
          constexpr double h = 1.0e-5;
          std::vector<double> direction(n, 0.0);
          const auto displacedEnergy = [&](double strain)
          {
            System trial = system;
            trial.mbx.waterDerivativeStats = {};
            struct MergeStats
            {
              System& dst;
              const System& src;
              ~MergeStats()
              {
                for (std::size_t k = 0; k < 4; ++k) dst.mbx.waterDerivativeStats[k] += src.mbx.waterDerivativeStats[k];
                if (src.mbx.waterDerivativeStats[2] > 0.0 || src.mbx.waterDerivativeStats[3] > 0.0 ||
                    src.mbx.waterDerivativeStats[4] != 0.0 || src.mbx.waterDerivativeStats[5] != 0.0)
                  std::copy_n(src.mbx.waterDerivativeStats.begin() + 4, 4, dst.mbx.waterDerivativeStats.begin() + 4);
              }
            } merge{system, trial};
            direction[index] = strain;
            applyGeneralizedDisplacement(trial, layout, direction);
            trial.checkMinimumImageCutOffs();
            return trial.mbxMinimizationEnergyGradient();
          };
          dU = (displacedEnergy(h) - displacedEnergy(-h)) / (2.0 * h);
        }
        results.gradient[index] = dU + pressureVolume * basis.trace();
      }
    }
  }
  const auto project = [&](const System& state, std::span<double> gradient)
  {
    assemblePositionGradient(state, layout, state.spanOfMoleculeAtoms(), state.spanOfMoleculeDynamics(),
                             state.spanOfFrameworkDynamics(), gradient);
  };
  if (capabilities.gradient) project(system, results.gradient);
  if (!capabilities.hessianPositionPosition) return;
  if (results.hessian.numDofs() != n || results.hessian.numStrain() != 0) results.hessian.resize(n, 0);

  // Differentiate native analytic gradients along the actual Baker coordinates: angstrom for
  // translations/free atoms, radians for the lab-frame quaternion-tangent rotation.
  // Preserve the six free-cluster zero modes near a stationary point. A wider stencil can
  // place a rigid translation or rotation just beyond the Baker negative-mode threshold.
  const double h = system.mbx.minimizationCluster ? 5.0e-5 : 2.0e-4;
  System trial = system;
  trial.mbx.waterDerivativeStats = {};
  struct MergeHessianStats
  {
    System& dst;
    const System& src;
    ~MergeHessianStats()
    {
      for (std::size_t k = 0; k < 4; ++k) dst.mbx.waterDerivativeStats[k] += src.mbx.waterDerivativeStats[k];
      if (src.mbx.waterDerivativeStats[2] > 0.0 || src.mbx.waterDerivativeStats[3] > 0.0 ||
          src.mbx.waterDerivativeStats[4] != 0.0 || src.mbx.waterDerivativeStats[5] != 0.0)
        std::copy_n(src.mbx.waterDerivativeStats.begin() + 4, 4, dst.mbx.waterDerivativeStats.begin() + 4);
    }
  } mergeHessianStats{system, trial};
  std::vector<double> step(n), plus(n), minus(n);
  const auto displacedGradient = [&](std::size_t column, double displacement, std::span<double> gradient)
  {
    trial.atomData = system.atomData;
    trial.moleculeData = system.moleculeData;
    trial.groupData = system.groupData;
    step[column] = displacement;
    applyGeneralizedDisplacement(trial, layout, step);
    step[column] = 0.0;
    trial.mbxMinimizationEnergyGradient();
    project(trial, gradient);
  };
  for (std::size_t column = 0; column < n; ++column)
  {
    displacedGradient(column, h, plus);
    displacedGradient(column, -h, minus);
    for (std::size_t row = 0; row < n; ++row) results.hessian(row, column) = (plus[row] - minus[row]) / (2.0 * h);
  }
  // A rotational column differentiates the torque in the displaced lab-frame tangent. Its
  // antisymmetric Lie bracket cancels in this average, giving the exponential-coordinate Hessian.
  for (std::size_t row = 0; row < n; ++row)
    for (std::size_t column = row + 1; column < n; ++column)
      results.hessian(row, column) = results.hessian(column, row) =
          0.5 * (results.hessian(row, column) + results.hessian(column, row));
}
}  // namespace

void evaluateDerivatives(System& system, const MinimizationDofLayout& layout, DerivativeCapabilities capabilities,
                         DerivativeResults& results)
{
  if (system.usesMBX())
  {
    evaluateMBXDerivatives(system, layout, capabilities, results);
    return;
  }
  results.energy = 0.0;

  // Cell-coupled second derivatives (affine scaling of rigid-group centers, periodic-image strain
  // corrections) are not implemented for mixed Fixed/Rigid/Flexible frameworks.
  if ((layout.numberOfCellDofs() != 0 || capabilities.hessianPositionStrain || capabilities.hessianStrainStrain) &&
      system.framework && system.framework->isMixed())
  {
    throw std::runtime_error(
        "evaluateDerivatives: variable-cell / strain derivatives are not supported for mixed "
        "fixed/rigid/flexible frameworks; use a fixed cell");
  }

  const std::size_t nStrain = (capabilities.hessianPositionStrain || capabilities.hessianStrainStrain) ? 1 : 0;
  if (results.hessian.numDofs() != layout.numDofs() || results.hessian.numStrain() != nStrain)
  {
    results.hessian.resize(layout.numDofs(), nStrain);
  }

  // The interaction routines below always accumulate into the Hessian container (it also carries the strain
  // gradient used for the cell-DOF gradient), so it is cleared whether or not a Hessian was requested.
  results.hessian.zero();

  if (!results.gradient.empty())
  {
    std::ranges::fill(results.gradient, 0.0);
  }

  std::span<Atom> moleculeAtomPositions = system.spanOfMoleculeAtoms();
  std::span<AtomDynamics> moleculeDynamics = system.spanOfMoleculeDynamics();
  std::span<Atom> frameworkAtomPositions = system.spanOfFrameworkAtoms();
  std::span<AtomDynamics> frameworkDynamics = system.spanOfFrameworkDynamics();
  const CellMinimizationLayout cellLayout =
      makeCellMinimizationLayout(system.cellMinimizationType, system.monoclinicAngleType);

  for (AtomDynamics& dynamics : system.atomDynamics)
  {
    dynamics.gradient = double3(0.0, 0.0, 0.0);
  }

  if (capabilities.energy || capabilities.gradient || capabilities.hessianPositionPosition ||
      capabilities.hessianPositionStrain || capabilities.hessianStrainStrain)
  {
    RunningEnergy intraEnergy = Interactions::computeIntraMolecularBondHessian(
        system.moleculeData, moleculeAtomPositions, system.components, layout, results.hessian, moleculeDynamics);
    results.energy += intraEnergy.bond;

    RunningEnergy bendEnergy = Interactions::computeIntraMolecularBendHessian(
        system.moleculeData, moleculeAtomPositions, system.components, layout, results.hessian, moleculeDynamics);
    results.energy += bendEnergy.bend;

    RunningEnergy ureyBradleyEnergy = Interactions::computeIntraMolecularUreyBradleyHessian(
        system.moleculeData, moleculeAtomPositions, system.components, layout, results.hessian, moleculeDynamics);
    results.energy += ureyBradleyEnergy.ureyBradley;

    RunningEnergy torsionEnergy = Interactions::computeIntraMolecularTorsionHessian(
        system.moleculeData, moleculeAtomPositions, system.components, layout, results.hessian, moleculeDynamics);
    results.energy += torsionEnergy.torsion + torsionEnergy.improperTorsion;

    RunningEnergy intraVDWEnergy = Interactions::computeIntraMolecularVanDerWaalsHessian(
        system.forceField, system.simulationBox, system.moleculeData, moleculeAtomPositions, system.components, layout,
        results.hessian, moleculeDynamics, cellLayout);
    results.energy += intraVDWEnergy.intraVDW;

    RunningEnergy intraCoulombEnergy = Interactions::computeIntraMolecularCoulombHessian(
        system.forceField, system.simulationBox, system.moleculeData, moleculeAtomPositions, system.components, layout,
        results.hessian, moleculeDynamics, cellLayout);
    results.energy += intraCoulombEnergy.intraCoul;

    RunningEnergy bondBondEnergy = Interactions::computeIntraMolecularBondBondHessian(
        system.moleculeData, moleculeAtomPositions, system.components, layout, results.hessian, moleculeDynamics);
    results.energy += bondBondEnergy.bondBond;

    RunningEnergy bondBendEnergy = Interactions::computeIntraMolecularBondBendHessian(
        system.moleculeData, moleculeAtomPositions, system.components, layout, results.hessian, moleculeDynamics);
    results.energy += bondBendEnergy.bondBend;

    RunningEnergy bendBendEnergy = Interactions::computeIntraMolecularBendBendHessian(
        system.moleculeData, moleculeAtomPositions, system.components, layout, results.hessian, moleculeDynamics);
    results.energy += bendBendEnergy.bendBend;

    RunningEnergy bondTorsionEnergy = Interactions::computeIntraMolecularBondTorsionHessian(
        system.moleculeData, moleculeAtomPositions, system.components, layout, results.hessian, moleculeDynamics);
    results.energy += bondTorsionEnergy.bondTorsion;

    RunningEnergy bendTorsionEnergy = Interactions::computeIntraMolecularBendTorsionHessian(
        system.moleculeData, moleculeAtomPositions, system.components, layout, results.hessian, moleculeDynamics);
    results.energy += bendTorsionEnergy.bendTorsion;

    RunningEnergy cmapEnergy = Interactions::computeIntraMolecularCMAPHessian(
        system.moleculeData, moleculeAtomPositions, system.components, layout, results.hessian, moleculeDynamics);
    results.energy += cmapEnergy.cmap;

    RunningEnergy inversionBendEnergy = Interactions::computeIntraMolecularInversionBendHessian(
        system.moleculeData, moleculeAtomPositions, system.components, layout, results.hessian, moleculeDynamics);
    results.energy += inversionBendEnergy.inversionBend;

    RunningEnergy outOfPlaneBendEnergy = Interactions::computeIntraMolecularOutOfPlaneBendHessian(
        system.moleculeData, moleculeAtomPositions, system.components, layout, results.hessian, moleculeDynamics);
    results.energy += outOfPlaneBendEnergy.outOfPlaneBend;

    if (system.framework && !system.framework->rigid)
    {
      const RunningEnergy frameworkIntraEnergy = Interactions::computeFrameworkIntraMolecularHessian(
          system.forceField, *system.framework, system.simulationBox, frameworkAtomPositions, layout, results.hessian,
          frameworkDynamics, cellLayout);
      results.energy += frameworkIntraEnergy.potentialEnergy();
    }

    // Non-bonded (intermolecular, framework-molecule, tail, Ewald) and pressure-volume terms are part of the
    // energy and gradient, so they are evaluated for every requested capability, not only when a Hessian is wanted.
    {
      RunningEnergy interEnergy = Interactions::computeInterMolecularHessian(
          system.forceField, system.simulationBox, system.moleculeData, system.components, moleculeAtomPositions,
          layout, results.hessian, moleculeDynamics, cellLayout);
      results.energy += interEnergy.moleculeMoleculeVDW + interEnergy.moleculeMoleculeCharge;

      RunningEnergy frameworkEnergy = Interactions::computeFrameworkMoleculeHessian(
          system.forceField, system.simulationBox, system.moleculeData, system.components, frameworkAtomPositions,
          moleculeAtomPositions, layout, results.hessian, moleculeDynamics, frameworkDynamics, cellLayout,
          system.framework.has_value() ? &*system.framework : nullptr);
      results.energy += frameworkEnergy.frameworkMoleculeVDW + frameworkEnergy.frameworkMoleculeCharge;

      if (layout.numberOfCellDofs() != cellLayout.size())
      {
        throw std::invalid_argument("evaluateDerivatives: cell layout does not match minimization DOFs");
      }
      // Energy-only calls leave the gradient span empty. Cell-DOF gradient writes require a full
      // gradient buffer; a Hessian with cell degrees of freedom still needs the position gradient
      // for the affine blocks, which is assembled into a temporary when the gradient was not requested.
      const bool haveGradient = capabilities.gradient && results.gradient.size() == layout.numDofs();
      if (layout.numberOfCellDofs() != 0 && capabilities.gradient && !haveGradient)
      {
        throw std::invalid_argument("evaluateDerivatives: variable-cell derivatives require the full gradient");
      }
      const bool wantCellHessian = capabilities.hessianPositionPosition || capabilities.hessianPositionStrain ||
                                   capabilities.hessianStrainStrain;
      if (layout.numberOfCellDofs() != 0 && (haveGradient || wantCellHessian))
      {
        std::vector<double> temporaryGradient;
        std::span<double> gradient = results.gradient;
        if (!haveGradient)
        {
          temporaryGradient.assign(layout.numDofs(), 0.0);
          gradient = temporaryGradient;
        }
        assemblePositionGradient(system, layout, moleculeAtomPositions, moleculeDynamics, frameworkDynamics, gradient);
        addAffineCellDerivatives(system, layout, cellLayout, gradient, results.hessian);
        if (haveGradient)
        {
          for (std::size_t a = 0; a < cellLayout.size(); ++a)
          {
            results.gradient[*layout.cellDof(a)] =
                matrixContraction(results.hessian.strainGradient(), cellLayout.bases[a]);
          }
        }
      }

      const RunningEnergy intermolecularTail =
          Interactions::computeInterMolecularTailEnergy(system.forceField, system.simulationBox, moleculeAtomPositions);
      const RunningEnergy frameworkTail = Interactions::computeFrameworkMoleculeTailEnergy(
          system.forceField, system.simulationBox, frameworkAtomPositions, moleculeAtomPositions);
      const double tailEnergy = intermolecularTail.tail + frameworkTail.tail;
      results.energy += tailEnergy;
      for (std::size_t a = 0; a < cellLayout.size(); ++a)
      {
        const double traceA = cellLayout.bases[a].trace();
        if (haveGradient)
        {
          results.gradient[*layout.cellDof(a)] -= tailEnergy * traceA;
        }
        for (std::size_t b = 0; b < cellLayout.size(); ++b)
        {
          results.hessian.add(*layout.cellDof(a), *layout.cellDof(b),
                              tailEnergy * traceA * cellLayout.bases[b].trace());
        }
      }
      // the isotropic strain block: the tail C/V goes as exp(-3 epsilon) (the volume as exp(3 epsilon))
      if (results.hessian.numStrain() == 1) results.hessian.addStrainStrain(0, 0, 9.0 * tailEnergy);

      // The reciprocal sums of the lab-fixed (rigid) framework charges are read from the stored structure factor,
      // indexed by the wave vectors admitted in the current box: one left empty (never built) dropped them, and one
      // built for another box or other Ewald parameters admits other wave vectors and pairs the indices wrongly.
      if (!system.spanOfRigidFrameworkAtoms().empty()) system.precomputeTotalRigidEnergy();

      const double3x3 strainBeforeEwald = results.hessian.strainGradient();
      RunningEnergy ewaldEnergy = Interactions::computeEwaldFourierHessian(
          system.forceField, system.simulationBox, system.framework, system.fixedFrameworkStoredEik,
          system.netChargeFramework, system.moleculeData, system.components, frameworkAtomPositions,
          moleculeAtomPositions, layout, results.hessian, moleculeDynamics, frameworkDynamics, cellLayout);
      results.energy += ewaldEnergy.ewald_fourier + ewaldEnergy.ewald_self + ewaldEnergy.ewald_exclusion;
      if (layout.numberOfCellDofs() != 0)
      {
        const double3x3 ewaldStrainGradient = results.hessian.strainGradient() - strainBeforeEwald;
        for (std::size_t a = 0; a < cellLayout.size(); ++a)
        {
          if (haveGradient)
          {
            results.gradient[*layout.cellDof(a)] += matrixContraction(ewaldStrainGradient, cellLayout.bases[a]);
          }
        }

        const double pressureVolume = system.pressure * system.simulationBox.volume;
        results.energy += pressureVolume;
        for (std::size_t a = 0; a < cellLayout.size(); ++a)
        {
          const double traceA = cellLayout.bases[a].trace();
          if (haveGradient)
          {
            results.gradient[*layout.cellDof(a)] += pressureVolume * traceA;
          }
          for (std::size_t b = 0; b < cellLayout.size(); ++b)
          {
            results.hessian.add(*layout.cellDof(a), *layout.cellDof(b),
                                pressureVolume * traceA * cellLayout.bases[b].trace());
          }
        }
        if (results.hessian.numStrain() == 1) results.hessian.addStrainStrain(0, 0, 9.0 * pressureVolume);
      }
    }

    addPolarizationDerivatives(system, layout, capabilities, results);

    if (capabilities.gradient && !results.gradient.empty())
    {
      assemblePositionGradient(system, layout, moleculeAtomPositions, moleculeDynamics, frameworkDynamics,
                               results.gradient);
    }
  }
}
