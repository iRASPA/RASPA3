module;

export module minimization_rigid_body_modes;

import std;

import system;
import minimization_dof_layout;

/**
 * The displacements that translate or rotate all molecules as one body, as orthonormal vectors of generalized
 * coordinates. There are six, less those that move nothing (five for atoms on a line). The energy of an isolated
 * cluster does not change along them.
 */
export std::vector<std::vector<double>> rigidBodyModes(const System& system, const MinimizationDofLayout& layout);

/**
 * Give the row-major Hessian a zero eigenvalue along each of the orthonormal 'modes': H becomes P H P, with P the
 * projection on the coordinates orthogonal to them.
 */
export void projectOutModes(std::span<double> hessian, std::span<const std::vector<double>> modes);
