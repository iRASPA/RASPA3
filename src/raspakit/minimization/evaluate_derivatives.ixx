module;

export module minimization_evaluate_derivatives;

import std;

import double3;
import double3x3;
import atom;
import atom_dynamics;
import molecule;
import component;
import system;
import running_energy;
import generalized_hessian;
import minimization_dof_layout;
import minimization_rigid_kinematics;
import interactions_hessian_intramolecular;
import interactions_hessian_intermolecular;
import interactions_hessian_framework_molecule;
import interactions_hessian_ewald;

export struct DerivativeCapabilities
{
  bool energy{true};
  bool gradient{false};
  bool hessianPositionPosition{false};
  bool hessianPositionStrain{false};
  bool hessianStrainStrain{false};
};

export struct DerivativeResults
{
  double energy{};
  std::span<double> gradient;
  GeneralizedHessian &hessian;
};

export void evaluateDerivatives(System &system, const MinimizationDofLayout &layout, DerivativeCapabilities capabilities,
                                DerivativeResults &results);

// The parts below are shared with the derivatives of MBX (mbx/mbx_derivatives.cpp).

/** Project the gradients of the atoms on the position degrees of freedom of the layout. */
export void assemblePositionGradient(const System &system, const MinimizationDofLayout &layout,
                                     std::span<const Atom> moleculeAtomPositions,
                                     std::span<const AtomDynamics> moleculeDynamics,
                                     std::span<const AtomDynamics> frameworkDynamics, std::span<double> gradient);

export double3 rigidBodyCenterOfMass(const System &system, const RigidBodyDofInfo &body);

/** The sum of the products of the elements of two matrices. */
export double matrixContraction(const double3x3 &lhs, const double3x3 &rhs);
