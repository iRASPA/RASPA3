module;

module elastic_constants;

import std;

import finite_value;

import archive;
import units;
import double3x3;
import double3;
import generalized_hessian;
import minimization_cell_layout;
import minimization_dof_layout;
import minimization_evaluate_derivatives;
import symmetric_eigensolver;
import elastic_tensor;
import atom;
import atom_dynamics;
import molecule;
import component;
import framework;
import thermobarostat;
import forcefield;
import vdwparameters;
import potential_correction_pressure;

namespace
{
std::array<double, 6> regularCoordinates(const double3x3& matrix)
{
  return {matrix.ax, matrix.ay + matrix.bx, matrix.az + matrix.cx, matrix.by, matrix.bz + matrix.cy, matrix.cz};
}

// 'referenceScale' is the largest element of the whole Hessian, cell rows included. The zero modes were told apart
// by a threshold relative to the largest eigenvalue of the internal block alone. Where that block has nothing but
// zero modes (one atom in the cell: three translations), its eigenvalues are all rounding of a size of 1e-15 and so
// is the largest of them: a mode of -1e-15 was then reported as a negative mode of the crystal, and one of +1e-15
// was inverted into a relaxation term of 1e15. The threshold now also has a floor from the scale of the Hessian the
// block is cut from, a hundredth of the relative tolerance (1e-10 by default) of its largest element: far above the
// rounding of the sums, far below a mode of a force field.
std::vector<double> pseudoInverse(const std::vector<double>& matrix, std::size_t size, double relativeTolerance,
                                  double referenceScale, std::size_t& discardedModes)
{
  if (size == 0) return {};
  SymmetricEigenSystem eigensystem = diagonalizeSymmetric(matrix, size);
  const double spectralScale = std::ranges::fold_left(eigensystem.eigenvalues, 0.0, [](double value, double eigenvalue)
                                                      { return std::max(value, std::abs(eigenvalue)); });
  const double threshold = relativeTolerance * std::max(spectralScale, 1.0e-2 * referenceScale);
  if (eigensystem.eigenvalues.front() < -threshold)
  {
    throw std::runtime_error(
        std::format("Cannot compute elastic constants: internal Hessian has a negative mode ({:.8e})",
                    eigensystem.eigenvalues.front()));
  }

  std::vector<double> inverse(size * size, 0.0);
  discardedModes = 0;
  for (std::size_t mode = 0; mode < size; ++mode)
  {
    const double eigenvalue = eigensystem.eigenvalues[mode];
    if (eigenvalue <= threshold)
    {
      ++discardedModes;
      continue;
    }
    for (std::size_t row = 0; row < size; ++row)
    {
      for (std::size_t column = 0; column < size; ++column)
      {
        inverse[row * size + column] +=
            eigensystem.eigenvector(row, mode) * eigensystem.eigenvector(column, mode) / eigenvalue;
      }
    }
  }
  return inverse;
}
}  // namespace

void throwIfElasticConstantsUnsupported(const System& system)
{
  // The analytic derivatives and the Born tensors hold neither the bonded terms of the bonds between molecules nor
  // the removal of the non-bonded pairs those bonds exclude: two linked atoms at the bond length kept their full
  // r^-12 repulsion in the Born term, off by orders of magnitude.
  if (!system.crossLinks.empty() || !system.polymerLinks.empty())
  {
    throw std::runtime_error(
        "Elastic constants do not support bonds between molecules (cross-links or polymer bonds): their terms are "
        "not part of the cell derivatives");
  }
  // A FIXED or RIGID term that nothing holds has no energy and no cell derivative: the moduli and the Born tensors
  // were those of a system without the term. (The minimization driver made this test; these functions are public.)
  system.requireSupportedMinimizationConstraints();
}

namespace
{
// The affine Born tensor from the Hessian H of the energy in the log strain L (F = exp(L)) and its gradient g:
// subtracting 'geometricFactor' times g : d2F/dL2 gives the infinitesimal-strain tensor C~ = (H - g) / V for a factor
// of one (F = I + epsilon) and the Green-Lagrange tensor C^eta = (H - 2 g) / V for two (eta = (F^T F - I) / 2): in one
// dimension d2U/dL2 = U'' + U', d2U/deps2 = U'' and d2U/deta2 = U'' - U' at the reference state.
// 'withVolumeTail' false leaves the van der Waals tail correction out (its energy C/V is zeroed in the copy).
std::array<double, 36> affineBornTensor(const System& system, double geometricFactor, bool withVolumeTail = true)
{
  if (system.hasExternalField) throw std::runtime_error("Elastic constants do not support an external field");
  throwIfElasticConstantsUnsupported(system);

  System derivativeSystem = system;
  derivativeSystem.pressure = 0.0;
  if (!withVolumeTail)
  {
    for (VDWParameters& parameters : derivativeSystem.forceField.data) parameters.tailCorrectionEnergy = 0.0;
  }
  derivativeSystem.cellMinimizationType = CellMinimizationType::Regular;
  const CellMinimizationLayout cellLayout =
      makeCellMinimizationLayout(CellMinimizationType::Regular, derivativeSystem.monoclinicAngleType);
  const std::size_t numberOfFlexibleFrameworkAtoms = derivativeSystem.framework && !derivativeSystem.framework->rigid
                                                         ? derivativeSystem.spanOfFrameworkAtoms().size()
                                                         : 0;
  const MinimizationDofLayout layout = buildMinimizationDofLayout(
      derivativeSystem.moleculeData, derivativeSystem.components, numberOfFlexibleFrameworkAtoms, cellLayout.size(),
      derivativeSystem.framework ? &*derivativeSystem.framework : nullptr);
  GeneralizedHessian hessian(layout.numDofs(), 0);
  std::vector<double> gradient(layout.numDofs(), 0.0);
  DerivativeCapabilities capabilities{.energy = true, .gradient = true, .hessianPositionPosition = true};
  DerivativeResults derivatives{.gradient = gradient, .hessian = hessian};
  evaluateDerivatives(derivativeSystem, layout, capabilities, derivatives);

  std::array<double, 36> born{};
  const double inverseVolume = 1.0 / derivativeSystem.simulationBox.volume;
  for (std::size_t row = 0; row < elasticVoigtSize; ++row)
  {
    const std::size_t regularRow = elasticRegularToVoigt[row];
    for (std::size_t column = 0; column < elasticVoigtSize; ++column)
    {
      const std::size_t regularColumn = elasticRegularToVoigt[column];
      const double logStrainHessian =
          hessian.positionPosition()[*layout.cellDof(regularRow) * layout.numDofs() + *layout.cellDof(regularColumn)];
      const std::array<double, 6> secondCoordinates =
          regularCoordinates(cellStrainSecondDerivative(cellLayout, regularRow, regularColumn));
      double geometricTerm = 0.0;
      for (std::size_t coordinate = 0; coordinate < elasticVoigtSize; ++coordinate)
        geometricTerm += secondCoordinates[coordinate] * gradient[*layout.cellDof(coordinate)];
      elasticAt(born, row, column) = (logStrainHessian - geometricFactor * geometricTerm) * inverseVolume;
    }
  }
  symmetrizeElasticTensor(born);
  return born;
}
}  // namespace

std::array<double, 36> computeAffineBornTensor(const System& system) { return affineBornTensor(system, 1.0); }

namespace
{
// Integrate[r^4 U''(r) - r^3 U'(r), {r, rc, Infinity}] of the pair of types (A, B), from the pressure tail integral
// T(rc) = Integrate[r^3 U'(r), {r, rc, Infinity}] (plus, for a switched potential, the force the switch removes on
// [r_s, rc]): by parts Integrate[r^4 U''] = -rc^4 U'(rc) - 4 T, and dT/drc = -rc^3 U'(rc), so the integral is
// rc dT/drc - 5 T. (For a switched potential the removed force is continuous at rc and dT/drc vanishes.) The
// derivative is the fourth-order central difference of the same closed forms the pressure tail uses.
double bornTailIntegral(const ForceField& forceField, std::size_t typeA, std::size_t typeB)
{
  const VDWParameters& parameters = forceField(typeA, typeB);
  if (parameters.tailCorrectionPressure == 0.0) return 0.0;
  // A switched potential: dT/drc is zero, and the integral is -5 T as it stands. The difference quotient below is
  // not zero for it. The closed form of the tail keeps the switch of the stored cut-off, so that it does not
  // change above that cut-off and changes below it: a kink the central difference straddles. The error was 5e-4
  // of the integral for a switch from 8 to 10 Angstrom, some percent from 9.9, and larger than the integral (and
  // of the other sign) once the switch began within the two steps below the cut-off.
  if (parameters.type == VDWParameters::Type::LennardJonesSwitched ||
      parameters.type == VDWParameters::Type::LennardJonesForceSwitched)
  {
    return -5.0 * parameters.tailCorrectionPressure;
  }
  const double rc = forceField.cutOffVDW(typeA, typeB);
  const double h = 1.0e-3 * rc;
  const auto tail = [&](double r) { return Potentials::potentialCorrectionPressure(parameters, r); };
  const double derivative = (tail(rc - 2.0 * h) - 8.0 * tail(rc - h) + 8.0 * tail(rc + h) - tail(rc + 2.0 * h)) /
                            (12.0 * h);
  return rc * derivative - 5.0 * parameters.tailCorrectionPressure;
}
}  // namespace

// The van der Waals tail of the Born term is that of the virial tail the stress (System::computeMolecularPressure)
// holds, -(2 pi / 3 V^2) Sum_ij s_i s_j Integrate[r^3 U'] per unit volume: both are the derivatives of the tail energy
// of the pairs beyond the cut-off, taken homogeneous (g = 1) and strained affinely, which gives the Squire-Holt-Hoover
// Born tail (2 pi / 15 V^2) Sum_ij s_i s_j Integrate[r^4 U'' - r^3 U'] (delta_ij delta_kl + delta_ik delta_jl +
// delta_il delta_jk). The energy C/V of the tail correction differentiates to another stress and Born term (C/V^2 and
// (C/V^2)(delta delta + delta delta + delta delta), for the Lennard-Jones r^-12 term 11.2 times too small), which do not
// belong with the virial tail of the stress.
std::array<double, 36> computeGreenLagrangeBornTensor(const System& system)
{
  std::array<double, 36> born = affineBornTensor(system, 2.0, false);

  const ForceField& forceField = system.forceField;
  const std::size_t numberOfTypes = forceField.numberOfPseudoAtoms;
  std::vector<double> moleculeCounts(numberOfTypes, 0.0);
  std::vector<double> frameworkCounts(numberOfTypes, 0.0);
  for (const Atom& atom : system.spanOfMoleculeAtoms())
    moleculeCounts[static_cast<std::size_t>(atom.type)] += atom.scalingVDW;
  for (const Atom& atom : system.spanOfFrameworkAtoms())
    frameworkCounts[static_cast<std::size_t>(atom.type)] += atom.scalingVDW;
  // the pairs of the pressure tail: molecule-molecule (none under 'omitInterInteractions') and framework-molecule in
  // both orders; the framework has no tail correction with itself
  double sum = 0.0;
  for (std::size_t typeA = 0; typeA < numberOfTypes; ++typeA)
  {
    if (moleculeCounts[typeA] == 0.0) continue;
    for (std::size_t typeB = 0; typeB < numberOfTypes; ++typeB)
    {
      const double partners =
          (forceField.omitInterInteractions ? 0.0 : moleculeCounts[typeB]) + 2.0 * frameworkCounts[typeB];
      if (partners == 0.0) continue;
      sum += moleculeCounts[typeA] * partners * bornTailIntegral(forceField, typeA, typeB);
    }
  }
  if (sum == 0.0) return born;

  const double volume = system.simulationBox.volume;
  const double lambda = 2.0 * std::numbers::pi * sum / (15.0 * volume * volume);
  for (std::size_t row = 0; row < 3; ++row)
  {
    for (std::size_t column = 0; column < 3; ++column)
    {
      elasticAt(born, row, column) += (row == column ? 3.0 : 1.0) * lambda;
    }
    elasticAt(born, row + 3, row + 3) += lambda;
  }
  return born;
}

MoleculeCenterOfMass moleculeCenterOfMass(const System& system, const Molecule& molecule, std::size_t groupIndex)
{
  const Component& component = system.components[molecule.componentId];
  if (component.rigid) return {molecule.mass, molecule.centerOfMassPosition, molecule.velocity};

  const std::span<const Atom> atoms = system.spanOfMoleculeAtoms().subspan(molecule.atomIndex, molecule.numberOfAtoms);
  const std::span<const AtomDynamics> dynamics =
      system.spanOfMoleculeDynamics().subspan(molecule.atomIndex, molecule.numberOfAtoms);
  const std::span<const GroupState> groupData = system.spanOfGroupData();
  const bool semiFlexible = component.isSemiFlexible() && !groupData.empty();

  // positions are stored unwrapped per molecule, so no minimum image is needed
  double mass{};
  double3 weightedPosition{};
  double3 momentum{};
  for (std::size_t i = 0; i < atoms.size(); ++i)
  {
    const double atomMass = system.forceField.pseudoAtoms[static_cast<std::size_t>(atoms[i].type)].mass;
    mass += atomMass;
    weightedPosition += atomMass * atoms[i].position;
    if (!semiFlexible || !component.rigidFragmentContaining(i).has_value()) momentum += atomMass * dynamics[i].velocity;
  }
  if (semiFlexible)
  {
    // the atoms of a rigid group carry no velocities of their own; the group state does
    std::size_t rigidRank{};
    for (const Fragment& group : component.fragmentGraph.fragments)
    {
      if (!group.isRigidBody()) continue;
      momentum += group.mass * groupData[groupIndex + rigidRank].velocity;
      ++rigidRank;
    }
  }
  if (!(mass > 0.0))
  {
    // a molecule of massless sites has no centre of mass and no momentum: its geometric centre, at rest
    double3 centre{};
    for (std::size_t i = 0; i < atoms.size(); ++i) centre += atoms[i].position;
    if (!atoms.empty()) centre = centre / static_cast<double>(atoms.size());
    return {mass, centre, double3{}};
  }
  return {mass, weightedPosition / mass, momentum / mass};
}

double3x3 computeMolecularKineticVirial(const System& system, BarostatCoupling coupling)
{
  double3x3 stress{};
  const auto add = [&stress](double mass, const double3& velocity)
  {
    stress.ax += mass * velocity.x * velocity.x;
    stress.ay += mass * velocity.x * velocity.y;
    stress.az += mass * velocity.x * velocity.z;
    stress.bx += mass * velocity.y * velocity.x;
    stress.by += mass * velocity.y * velocity.y;
    stress.bz += mass * velocity.y * velocity.z;
    stress.cx += mass * velocity.z * velocity.x;
    stress.cy += mass * velocity.z * velocity.y;
    stress.cz += mass * velocity.z * velocity.z;
  };
  const std::span<const Atom> moleculeAtoms = system.spanOfMoleculeAtoms();
  const std::span<const AtomDynamics> moleculeDynamics = system.spanOfMoleculeDynamics();
  const std::span<const GroupState> groupData = system.spanOfGroupData();
  std::size_t atomIndex = 0;
  std::size_t groupIndex = 0;
  for (const Molecule& molecule : system.moleculeData)
  {
    const Component& component = system.components[molecule.componentId];
    if (component.rigid)
    {
      add(molecule.mass, molecule.velocity);
    }
    else if (coupling == BarostatCoupling::Molecular)
    {
      // Molecular coupling: the whole molecule is one coupled point, its centre of mass.
      const MoleculeCenterOfMass com = moleculeCenterOfMass(system, molecule, groupIndex);
      add(com.mass, com.velocity);
      if (component.isSemiFlexible() && !groupData.empty()) groupIndex += component.numberOfRigidFragments();
    }
    else if (component.isSemiFlexible() && !groupData.empty())
    {
      // Semi-flexible molecule: rigid groups contribute their center-of-mass momentum flux,
      // flexible atoms contribute individually (matching the barostat coupling).
      std::size_t rigidRank = 0;
      for (const Fragment& group : component.fragmentGraph.fragments)
      {
        if (group.isRigidBody())
        {
          add(group.mass, groupData[groupIndex + rigidRank].velocity);
          ++rigidRank;
        }
      }
      for (std::size_t i = 0; i < molecule.numberOfAtoms; ++i)
      {
        if (!component.rigidFragmentContaining(i).has_value())
          add(system.forceField.pseudoAtoms[moleculeAtoms[atomIndex + i].type].mass,
              moleculeDynamics[atomIndex + i].velocity);
      }
      groupIndex += component.numberOfRigidFragments();
    }
    else
    {
      for (std::size_t i = 0; i < molecule.numberOfAtoms; ++i)
        add(system.forceField.pseudoAtoms[moleculeAtoms[atomIndex + i].type].mass,
            moleculeDynamics[atomIndex + i].velocity);
    }
    atomIndex += molecule.numberOfAtoms;
  }
  if (system.framework && !system.framework->rigid)
  {
    const std::span<const Atom> atoms = system.spanOfFrameworkAtoms();
    const std::span<const AtomDynamics> dynamics = system.spanOfFrameworkDynamics();
    const std::span<const GroupState> frameworkGroups = system.spanOfFrameworkGroupData();
    if (system.framework->isMixed())
    {
      for (std::size_t i = 0; i < atoms.size(); ++i)
      {
        if (system.framework->isFlexibleAtom(i))
          add(system.forceField.pseudoAtoms[atoms[i].type].mass, dynamics[i].velocity);
      }
      // A rigid group is one coupled point, its centre of mass, with the velocity of its state where the system
      // keeps the states of the groups ('System::initializeFrameworkGroupData'). A system that was built and not
      // prepared for dynamics keeps none: the velocity of the centre of mass is then the mass-weighted mean of the
      // velocities of the atoms of the group, as 'moleculeCenterOfMass' takes that of a semi-flexible molecule
      // without group data. The state was read whether it was there or not, beyond the end of an empty list. States
      // for another number of groups than the framework has are those of another framework.
      const std::size_t numberOfRigidGroups = static_cast<std::size_t>(std::ranges::count_if(
          system.framework->groups, [](const FrameworkGroup& group) { return group.isRigidBody(); }));
      if (!frameworkGroups.empty() && frameworkGroups.size() != numberOfRigidGroups)
      {
        throw std::invalid_argument(
            std::format("computeMolecularKineticVirial: {} rigid-group states for the {} rigid groups of the framework",
                        frameworkGroups.size(), numberOfRigidGroups));
      }
      std::size_t rigidRank{};
      for (const FrameworkGroup& group : system.framework->groups)
      {
        if (!group.isRigidBody()) continue;
        if (!frameworkGroups.empty())
        {
          add(group.mass, frameworkGroups[rigidRank].velocity);
        }
        else
        {
          double mass{};
          double3 momentum{};
          for (const std::size_t atom : group.atoms)
          {
            const double atomMass = system.forceField.pseudoAtoms[atoms[atom].type].mass;
            mass += atomMass;
            momentum += atomMass * dynamics[atom].velocity;
          }
          // (a group of massless sites has no momentum)
          if (mass > 0.0) add(mass, momentum / mass);
        }
        ++rigidRank;
      }
    }
    else
    {
      for (std::size_t i = 0; i < atoms.size(); ++i)
        add(system.forceField.pseudoAtoms[atoms[i].type].mass, dynamics[i].velocity);
    }
  }
  return stress;
}

double3x3 computeBarostatVirial(const System& system, const double3x3& molecularVirial, BarostatCoupling coupling,
                                bool symmetrize)
{
  // sum_k (R_k - R_com) outer G_k over the coupled points k of every non-rigid molecule, G the total
  // gradient (minus the force) on the point; the virial is the molecular one minus this sum. Rows are the
  // arm, columns the gradient, the convention of the atomic-to-molecular correction of the pressure code.
  // With molecular coupling every molecule is coupled at its centre of mass and the sum is empty.
  double3x3 armGradient{};
  const auto add = [&armGradient](const double3& arm, const double3& gradient)
  {
    armGradient.ax += arm.x * gradient.x;
    armGradient.ay += arm.x * gradient.y;
    armGradient.az += arm.x * gradient.z;
    armGradient.bx += arm.y * gradient.x;
    armGradient.by += arm.y * gradient.y;
    armGradient.bz += arm.y * gradient.z;
    armGradient.cx += arm.z * gradient.x;
    armGradient.cy += arm.z * gradient.y;
    armGradient.cz += arm.z * gradient.z;
  };

  const std::span<const Atom> moleculeAtoms = system.spanOfMoleculeAtoms();
  const std::span<const AtomDynamics> moleculeDynamics = system.spanOfMoleculeDynamics();
  const std::span<const GroupState> groupData = system.spanOfGroupData();
  std::vector<double> masses;
  for (const Molecule& molecule : system.moleculeData)
  {
    if (coupling == BarostatCoupling::Molecular) break;
    const Component& component = system.components[molecule.componentId];
    if (component.rigid) continue;  // one coupled point, the center of mass itself

    const std::span<const Atom> atoms = moleculeAtoms.subspan(molecule.atomIndex, molecule.numberOfAtoms);
    const std::span<const AtomDynamics> dynamics = moleculeDynamics.subspan(molecule.atomIndex, molecule.numberOfAtoms);

    // The mass-weighted center of mass of the molecule as the pressure code defines it (positions are
    // stored unwrapped per molecule, so no minimum image is needed).
    masses.resize(atoms.size());
    double totalMass = 0.0;
    double3 com(0.0, 0.0, 0.0);
    for (std::size_t i = 0; i < atoms.size(); ++i)
    {
      masses[i] = system.forceField.pseudoAtoms[static_cast<std::size_t>(atoms[i].type)].mass;
      com += masses[i] * atoms[i].position;
      totalMass += masses[i];
    }
    if (totalMass > 0.0)
    {
      com = com / totalMass;
    }
    else if (!atoms.empty())
    {
      // a massless (dummy or probe) molecule has no centre of mass: the geometric centre (0 / 0 was a NaN)
      com = double3(0.0, 0.0, 0.0);
      for (std::size_t i = 0; i < atoms.size(); ++i) com += atoms[i].position;
      com = com / static_cast<double>(atoms.size());
    }

    if (component.isSemiFlexible() && !groupData.empty())
    {
      // Rigid groups: coupled at their center of mass with the total gradient on the group.
      for (const Fragment& group : component.fragmentGraph.fragments)
      {
        if (!group.isRigidBody()) continue;
        double groupMass = 0.0;
        double3 groupCom(0.0, 0.0, 0.0);
        double3 groupGradient(0.0, 0.0, 0.0);
        double3 groupCentre(0.0, 0.0, 0.0);
        for (const std::size_t i : group.atoms)
        {
          groupMass += masses[i];
          groupCom += masses[i] * atoms[i].position;
          groupCentre += atoms[i].position;
          groupGradient += dynamics[i].gradient;
        }
        // (a massless group at its geometric centre, as the molecule above)
        if (group.atoms.empty()) continue;
        add((groupMass > 0.0 ? groupCom / groupMass : groupCentre / static_cast<double>(group.atoms.size())) - com,
            groupGradient);
      }
      // Flexible atoms: coupled individually.
      for (std::size_t i = 0; i < atoms.size(); ++i)
      {
        if (!component.rigidFragmentContaining(i).has_value()) add(atoms[i].position - com, dynamics[i].gradient);
      }
    }
    else
    {
      for (std::size_t i = 0; i < atoms.size(); ++i) add(atoms[i].position - com, dynamics[i].gradient);
    }
  }

  // The virial of a rotation-invariant energy is symmetric; the molecular virial is handed over symmetrized
  // (its antisymmetric part, the torques on the molecules, is what the conversion term also carries), so
  // the result is symmetrized as well.
  double3x3 virial = molecularVirial - armGradient;
  // (an upper-triangular cell mode takes the tensor as it is: see System::computeMolecularPressure)
  if (!symmetrize) return virial;
  double temp = 0.5 * (virial.ay + virial.bx);
  virial.ay = virial.bx = temp;
  temp = 0.5 * (virial.az + virial.cx);
  virial.az = virial.cx = temp;
  temp = 0.5 * (virial.bz + virial.cy);
  virial.bz = virial.cy = temp;
  return virial;
}

std::size_t barostatTranslationalDegreesOfFreedom(const System& system, BarostatCoupling coupling)
{
  if (coupling == BarostatCoupling::Molecular)
  {
    std::size_t degreesOfFreedom = 3 * system.moleculeData.size();
    if (system.framework && system.framework->hasMobileAtoms())
    {
      // framework atoms are coupled as they enter the molecular virial: atomically (rigid groups as a whole)
      degreesOfFreedom += system.framework->isMixed()
                              ? 3 * system.framework->flexibleAtomCount + 3 * system.framework->numberOfRigidGroups()
                              : 3 * system.numberOfFrameworkAtoms;
    }
    return degreesOfFreedom - std::min(degreesOfFreedom, system.translationalCenterOfMassConstraint);
  }
  return system.translationalDegreesOfFreedom -
         std::min(system.translationalDegreesOfFreedom, system.translationalCenterOfMassConstraint);
}

double3x3 barostatPressureTensor(const System& system, const double3x3& molecularVirial, BarostatCoupling coupling,
                                 std::size_t translationalDegreesOfFreedom)
{
  const double volume = system.simulationBox.volume;
  double3x3 pressure = computeBarostatVirial(system, molecularVirial, coupling) / volume;
  // every coupled point once: the degrees of freedom plus those taken by the centre-of-mass constraint, if any
  const double ideal = static_cast<double>(translationalDegreesOfFreedom + system.translationalCenterOfMassConstraint) /
                       (3.0 * system.beta * volume);
  pressure.ax += ideal;
  pressure.by += ideal;
  pressure.cz += ideal;
  return pressure;
}

ElasticConstantsResult computeElasticConstants(const System& system, double relativeEigenvalueTolerance)
{
  if (!(relativeEigenvalueTolerance > 0.0) || !isFiniteValue(relativeEigenvalueTolerance))
  {
    throw std::invalid_argument("Elastic-constant eigenvalue tolerance must be finite and positive");
  }
  if (system.hasExternalField)
  {
    throw std::runtime_error("Elastic constants do not support an external field");
  }
  throwIfElasticConstantsUnsupported(system);

  System derivativeSystem = system;
  derivativeSystem.pressure = 0.0;
  derivativeSystem.cellMinimizationType = CellMinimizationType::Regular;

  const CellMinimizationLayout cellLayout =
      makeCellMinimizationLayout(CellMinimizationType::Regular, derivativeSystem.monoclinicAngleType);
  const std::size_t numberOfFlexibleFrameworkAtoms = derivativeSystem.framework && !derivativeSystem.framework->rigid
                                                         ? derivativeSystem.spanOfFrameworkAtoms().size()
                                                         : 0;
  const MinimizationDofLayout layout = buildMinimizationDofLayout(
      derivativeSystem.moleculeData, derivativeSystem.components, numberOfFlexibleFrameworkAtoms, cellLayout.size(),
      derivativeSystem.framework ? &*derivativeSystem.framework : nullptr);
  const std::size_t numberOfPositionDofs = layout.numberOfPositionDofs();
  const std::size_t numberOfDofs = layout.numDofs();

  GeneralizedHessian hessian(numberOfDofs, 0);
  std::vector<double> gradient(numberOfDofs, 0.0);
  DerivativeCapabilities capabilities{.energy = true, .gradient = true, .hessianPositionPosition = true};
  DerivativeResults derivatives{.gradient = gradient, .hessian = hessian};
  evaluateDerivatives(derivativeSystem, layout, capabilities, derivatives);

  std::vector<double> internalHessian(numberOfPositionDofs * numberOfPositionDofs);
  std::vector<double> positionStrain(numberOfPositionDofs * elasticVoigtSize);
  for (std::size_t row = 0; row < numberOfPositionDofs; ++row)
  {
    for (std::size_t column = 0; column < numberOfPositionDofs; ++column)
    {
      internalHessian[row * numberOfPositionDofs + column] = hessian.positionPosition()[row * numberOfDofs + column];
    }
    for (std::size_t strain = 0; strain < elasticVoigtSize; ++strain)
    {
      positionStrain[row * elasticVoigtSize + strain] =
          hessian.positionPosition()[row * numberOfDofs + *layout.cellDof(elasticRegularToVoigt[strain])];
    }
  }
  symmetrizeElasticTensor(internalHessian, numberOfPositionDofs);

  // the scale the zero modes of the internal block are judged against: see 'pseudoInverse'
  const double hessianScale = std::ranges::fold_left(hessian.positionPosition(), 0.0, [](double value, double element)
                                                     { return std::max(value, std::abs(element)); });

  ElasticConstantsResult result{};
  std::vector<double> inverseInternal = pseudoInverse(internalHessian, numberOfPositionDofs,
                                                      relativeEigenvalueTolerance, hessianScale,
                                                      result.discardedInternalModes);

  const double inverseVolume = 1.0 / derivativeSystem.simulationBox.volume;
  for (std::size_t row = 0; row < elasticVoigtSize; ++row)
  {
    const std::size_t regularRow = elasticRegularToVoigt[row];
    for (std::size_t column = 0; column < elasticVoigtSize; ++column)
    {
      const std::size_t regularColumn = elasticRegularToVoigt[column];
      const double logStrainHessian =
          hessian.positionPosition()[*layout.cellDof(regularRow) * numberOfDofs + *layout.cellDof(regularColumn)];
      const std::array<double, 6> secondCoordinates =
          regularCoordinates(cellStrainSecondDerivative(cellLayout, regularRow, regularColumn));
      double geometricTerm = 0.0;
      for (std::size_t coordinate = 0; coordinate < elasticVoigtSize; ++coordinate)
      {
        geometricTerm += secondCoordinates[coordinate] * gradient[*layout.cellDof(coordinate)];
      }
      // Cell minimization uses F=exp(L). Remove dU/dL : d2F/dL2 to obtain
      // the infinitesimal-strain (F=I+epsilon) Born tensor used by RASPA2.
      elasticAt(result.born, row, column) = (logStrainHessian - geometricTerm) * inverseVolume;

      double relaxation = 0.0;
      for (std::size_t i = 0; i < numberOfPositionDofs; ++i)
      {
        for (std::size_t j = 0; j < numberOfPositionDofs; ++j)
        {
          relaxation += positionStrain[i * elasticVoigtSize + row] * inverseInternal[i * numberOfPositionDofs + j] *
                        positionStrain[j * elasticVoigtSize + column];
        }
      }
      elasticAt(result.relaxation, row, column) = relaxation * inverseVolume;
    }
  }
  symmetrizeElasticTensor(result.born);
  symmetrizeElasticTensor(result.relaxation);

  // Barron-Klein stress-strain coefficients from the infinitesimal-strain tensor C~ at the stress the crystal is
  // under: its own static stress, (1 / V) dU / d(strain), which the gradient with respect to the cell holds
  // ('elasticPrestressCorrection'). The external pressure of the input stood in for it, as a hydrostatic stress
  // -P. That is the stress only of a cell relaxed at that pressure: a cell that was not relaxed (the default, with
  // a pressure of zero) got no correction whatever its stress, so that an energy that depends on the volume alone
  // came out with a shear modulus of half its internal pressure. For a cell relaxed at P the two agree: +P between
  // different normal strains, 0 on the normal diagonal and -P/2 on the shear diagonal.
  std::array<double, 6> stress{};
  for (std::size_t index = 0; index < elasticVoigtSize; ++index)
  {
    stress[index] = gradient[*layout.cellDof(elasticRegularToVoigt[index])] * inverseVolume;
  }
  result.pressureCorrection = elasticPrestressCorrection(stress, 0.25);
  for (std::size_t index = 0; index < result.stiffness.size(); ++index)
  {
    result.stiffness[index] = result.born[index] - result.relaxation[index] + result.pressureCorrection[index];
  }
  symmetrizeElasticTensor(result.stiffness);

  // The stiffness is a difference of the terms above: where they cancel (molecules that do not interact, whose
  // relaxation takes all of the Born term), what is left is their rounding, and it is judged against their size.
  double termScale = 0.0;
  for (std::size_t index = 0; index < result.stiffness.size(); ++index)
  {
    termScale = std::max({termScale, std::abs(result.born[index]), std::abs(result.relaxation[index]),
                          std::abs(result.pressureCorrection[index])});
  }
  const ElasticDerivedProperties derived =
      deriveElasticProperties(result.stiffness, relativeEigenvalueTolerance, termScale);
  result.compliance = derived.compliance;
  result.stabilityEigenvalues = derived.stabilityEigenvalues;
  result.youngModuli = derived.youngModuli;
  result.poissonRatios = derived.poissonRatios;
  result.bulkModulusVoigt = derived.bulkModulusVoigt;
  result.shearModulusVoigt = derived.shearModulusVoigt;
  result.bulkModulusReuss = derived.bulkModulusReuss;
  result.shearModulusReuss = derived.shearModulusReuss;
  result.bulkModulusHill = derived.bulkModulusHill;
  result.shearModulusHill = derived.shearModulusHill;
  result.complianceAvailable = derived.complianceAvailable;
  return result;
}

std::string writeElasticConstants(const ElasticConstantsResult& result)
{
  const bool reduced = Units::unitSystem == Units::System::ReducedUnits;
  const double pressureConversion = reduced ? 1.0 : 1.0e-9 * Units::PressureConversionFactor;
  const double complianceConversion = reduced ? 1.0 : 1.0 / pressureConversion;
  const std::string_view pressureUnit = reduced ? "reduced pressure" : "GPa";
  const std::string_view complianceUnit = reduced ? "inverse reduced pressure" : "GPa^-1";

  std::string output = std::format(
      "\nStatic elastic constants at 0 K\n"
      "Voigt order: xx yy zz yz xz xy; shear strains use engineering convention.\n"
      "Discarded internal zero modes: {}\n\n"
      "Born term [{}]\n{}\n"
      "Internal-relaxation term [{}]\n{}\n"
      "Hydrostatic pressure correction [{}]\n{}\n"
      "Relaxed elastic constants [{}]\n{}\n",
      result.discardedInternalModes, pressureUnit, elasticMatrixString(result.born, pressureConversion), pressureUnit,
      elasticMatrixString(result.relaxation, pressureConversion), pressureUnit,
      elasticMatrixString(result.pressureCorrection, pressureConversion), pressureUnit,
      elasticMatrixString(result.stiffness, pressureConversion));

  if (result.complianceAvailable)
  {
    output += std::format(
        "Elastic compliance [{}]\n{}\n"
        "Young moduli: {: .7e} {: .7e} {: .7e} [{}]\n"
        "Poisson ratios (rows: loading x/y/z; columns: transverse x/y/z):\n"
        "{: .7e} {: .7e} {: .7e}\n{: .7e} {: .7e} {: .7e}\n{: .7e} {: .7e} {: .7e}\n"
        "Bulk modulus (Voigt/Reuss/Hill): {: .7e} {: .7e} {: .7e} [{}]\n"
        "Shear modulus (Voigt/Reuss/Hill): {: .7e} {: .7e} {: .7e} [{}]\n",
        complianceUnit, elasticMatrixString(result.compliance, complianceConversion),
        pressureConversion * result.youngModuli[0], pressureConversion * result.youngModuli[1],
        pressureConversion * result.youngModuli[2], pressureUnit, result.poissonRatios[0], result.poissonRatios[1],
        result.poissonRatios[2], result.poissonRatios[3], result.poissonRatios[4], result.poissonRatios[5],
        result.poissonRatios[6], result.poissonRatios[7], result.poissonRatios[8],
        pressureConversion * result.bulkModulusVoigt, pressureConversion * result.bulkModulusReuss,
        pressureConversion * result.bulkModulusHill, pressureUnit, pressureConversion * result.shearModulusVoigt,
        pressureConversion * result.shearModulusReuss, pressureConversion * result.shearModulusHill, pressureUnit);
  }
  else
  {
    output += "Elastic compliance and derived moduli are unavailable because the stiffness matrix is singular.\n";
  }
  output += std::format("Born stability eigenvalues [{}]:", pressureUnit);
  for (double eigenvalue : result.stabilityEigenvalues)
  {
    output += std::format(" {: .7e}", pressureConversion * eigenvalue);
  }
  output += "\n";
  return output;
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const ElasticConstantsResult& r)
{
  archive << r.born;
  archive << r.relaxation;
  archive << r.pressureCorrection;
  archive << r.stiffness;
  archive << r.compliance;
  archive << r.stabilityEigenvalues;
  archive << r.youngModuli;
  archive << r.poissonRatios;
  archive << r.bulkModulusVoigt;
  archive << r.shearModulusVoigt;
  archive << r.bulkModulusReuss;
  archive << r.shearModulusReuss;
  archive << r.bulkModulusHill;
  archive << r.shearModulusHill;
  archive << r.discardedInternalModes;
  archive << r.complianceAvailable;
  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, ElasticConstantsResult& r)
{
  archive >> r.born;
  archive >> r.relaxation;
  archive >> r.pressureCorrection;
  archive >> r.stiffness;
  archive >> r.compliance;
  archive >> r.stabilityEigenvalues;
  archive >> r.youngModuli;
  archive >> r.poissonRatios;
  archive >> r.bulkModulusVoigt;
  archive >> r.shearModulusVoigt;
  archive >> r.bulkModulusReuss;
  archive >> r.shearModulusReuss;
  archive >> r.bulkModulusHill;
  archive >> r.shearModulusHill;
  archive >> r.discardedInternalModes;
  archive >> r.complianceAvailable;
  return archive;
}
