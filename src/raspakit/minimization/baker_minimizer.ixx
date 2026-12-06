module;

export module minimization_baker;

import std;

import minimization_options;
import symmetric_eigensolver;

export struct BakerStep
{
  std::vector<double> displacement;
  std::vector<double> eigenvalues;
  std::vector<double> lowestMode;
  double rmsGradient{};
  double maxGradient{};
  double stepNorm{};
  /// The norm of the rational-function step before it is held to the adaptive maximum (see computeBakerStep).
  double unclampedStepNorm{};
  double shift{};
  double lowestEigenvalue{};
  double highestEigenvalue{};
  std::size_t negativeModes{};
  std::size_t zeroModes{};
  bool converged{};
  std::string convergenceReason;
};

/**
 * Compute one RASPA2-style Baker/LambdaMethod2 local-minimum step.
 * The Hessian is row-major and is symmetrized by the eigensolver.
 */
export BakerStep computeBakerStep(std::span<const double> hessian, std::span<const double> gradient,
                                 const MinimizationOptions &options);
