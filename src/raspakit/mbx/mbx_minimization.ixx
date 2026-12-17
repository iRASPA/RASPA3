module;

export module mbx_minimization;

import std;

import system;
import generalized_hessian;
import minimization;
import minimization_options;
import minimization_baker;
import minimization_dof_layout;
import minimization_cell_layout;

// The parts of the minimization driver for a system with MBX.

/// Whether the system is minimized with L-BFGS, which needs no Hessian, and not with the method of Baker.
export bool usesMBXLBFGS(const System& system);

/// Check the input, and fix the meshes of the particle-mesh Ewald when the cell is minimized too.
export void setupMBXMinimization(System& system, const MinimizationOptions& options, std::size_t preparationCycles);

/// The start of the output file.
export std::string mbxMinimizationHeader(const System& system);

/// Take the translation and rotation of an isolated cluster as a whole out of the Hessian of the Baker step.
export void removeMBXClusterMotion(const System& system, const MinimizationDofLayout& layout,
                                   GeneralizedHessian& hessian);

/// Take the Baker step as far as it lowers the energy, or along the gradient if it does not. Returns the fraction
/// taken.
export double applyMBXDescentStep(System& system, const MinimizationDofLayout& layout,
                                  const MinimizationOptions& options, BakerStep& step, std::span<const double> gradient,
                                  double energy, bool saddleEscape);

/**
 * L-BFGS in scaled generalized coordinates. The scale is fixed for the run so secant pairs keep the same meaning while
 * the cell relaxes.
 */
export class MBXLBFGS
{
 public:
  MBXLBFGS(const System& system, const MinimizationDofLayout& layout, const CellMinimizationLayout& cell);

  BakerStep step(std::span<const double> gradient, const MinimizationOptions& options) const;

  /// Search along 'direction' and move the system. Returns the fraction of the step taken.
  double advance(System& system, const MinimizationDofLayout& layout, const CellMinimizationLayout& cell,
                 const MinimizationOptions& options, BakerStep& direction, std::span<const double> gradient,
                 double energy, std::vector<double>& acceptedGradient, double& acceptedEnergy);

 private:
  struct Correction
  {
    std::vector<double> s, y;
    double rho{};
  };
  std::deque<Correction> history;
  std::vector<double> scale;
  std::optional<System> trialCache;

  static double dot(std::span<const double> a, std::span<const double> b)
  {
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
  }
};

/// Write the "mbx" entry of the JSON file with the result.
export void writeMBXMinimization(std::ofstream& json, System& system, const MinimizationSystemResult& result);
