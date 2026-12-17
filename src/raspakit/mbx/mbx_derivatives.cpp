module;

module mbx_derivatives;

import std;

import double3;
import double3x3;
import atom;
import atom_dynamics;
import molecule;
import simulationbox;
import generalized_hessian;
import mbx_state;
import minimization_cell_layout;
import minimization_generalized_coordinates;

MBXWaterStatisticsMerge::MBXWaterStatisticsMerge(System& target, System& trial) : target(target), trial(trial)
{
  trial.mbx.waterDerivativeStats = {};
}

MBXWaterStatisticsMerge::~MBXWaterStatisticsMerge()
{
  const auto& from = trial.mbx.waterDerivativeStats;
  auto& to = target.mbx.waterDerivativeStats;
  for (std::size_t k = 0; k < 4; ++k) to[k] += from[k];
  if (from[2] > 0.0 || from[3] > 0.0 || from[4] != 0.0 || from[5] != 0.0)
  {
    std::copy_n(from.begin() + 4, 4, to.begin() + 4);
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
            const MBXWaterStatisticsMerge merge(system, trial);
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
  const MBXWaterStatisticsMerge merge(system, trial);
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
