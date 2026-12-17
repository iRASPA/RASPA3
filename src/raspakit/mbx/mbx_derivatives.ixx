module;

export module mbx_derivatives;

import std;

import system;
import minimization_dof_layout;
import minimization_evaluate_derivatives;

/**
 * Counts the GPU water derivatives of a trial copy of a system for the system itself: the counts start at zero, and
 * at the end of the scope they are added, with the latest diagnostics of the polarization, to those of the target.
 */
export class MBXWaterStatisticsMerge
{
 public:
  MBXWaterStatisticsMerge(System& target, System& trial);
  ~MBXWaterStatisticsMerge();
  MBXWaterStatisticsMerge(const MBXWaterStatisticsMerge&) = delete;
  MBXWaterStatisticsMerge& operator=(const MBXWaterStatisticsMerge&) = delete;

 private:
  System& target;
  System& trial;
};

/**
 * The MBX part of 'evaluateDerivatives': the energy (with a variable cell the enthalpy) and its gradient from MBX, and
 * the Hessian from differences of the gradient.
 */
export void evaluateMBXDerivatives(System& system, const MinimizationDofLayout& layout,
                                   DerivativeCapabilities capabilities, DerivativeResults& results);
