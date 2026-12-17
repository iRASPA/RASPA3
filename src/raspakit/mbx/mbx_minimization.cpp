module;

module mbx_minimization;

import std;

import finite_value;
import double3;
import double3x3;
import atom;
import atom_dynamics;
import molecule;
import component;
import framework;
import simulationbox;
import units;
import mbx_state;
import mbx_derivatives;
import minimization_evaluate_derivatives;
import minimization_generalized_coordinates;
import minimization_rigid_body_modes;

namespace
{
// A trial geometry of a line search can make the MBX evaluation fail: overlapping sites, a non-finite term, a
// breakdown of the dipole solver, or a strained cell narrower than twice a cutoff. Such a trial is rejected like
// an uphill one, and the step is shortened. Errors of the input or of the memory are not a property of the trial.
template <class Evaluate>
bool rejectedMBXTrial(Evaluate&& evaluate, std::string& reason)
{
  try
  {
    evaluate();
    return false;
  }
  catch (const std::invalid_argument&)
  {
    throw;
  }
  catch (const std::bad_alloc&)
  {
    throw;
  }
  catch (const std::exception& e)
  {
    reason = e.what();
    return true;
  }
}

// The smallest change of the MBX energy that a line search can resolve. The polynomials of MB-pol and the CO2 models
// cancel large terms, which leaves a scatter well above the rounding of the total energy.
double mbxEnergyResolution(double energy)
{
  return std::max(5.0e-11 * Units::KCalPerMolToEnergy,
                  32.0 * std::numeric_limits<double>::epsilon() * std::abs(energy));
}

bool variableCell(const System& system)
{
  return !makeCellMinimizationLayout(system.cellMinimizationType, system.monoclinicAngleType).empty();
}

void writeArray(std::ofstream& stream, std::span<const double> values, double conversion)
{
  std::print(stream, "[");
  for (std::size_t index = 0; index < values.size(); ++index)
  {
    std::print(stream, "{:.17g}{}", conversion * values[index], index + 1 == values.size() ? "" : ", ");
  }
  std::print(stream, "]");
}
}  // namespace

bool usesMBXLBFGS(const System& system) { return system.usesMBX() && system.mbx.minimizationLBFGS; }

void setupMBXMinimization(System& system, const MinimizationOptions& options, std::size_t preparationCycles)
{
  system.validateMBXMinimization();
  if (preparationCycles != 0)
    throw std::invalid_argument("MBX minimization starts from the input geometry; MC preparation cycles must be zero");
  if (variableCell(system) && (!system.mbx.minimizationLBFGS || system.mbx.minimizationCluster))
    throw std::invalid_argument("Variable-cell MBX minimization requires periodic MBX and L-BFGS");
  if (options.computeElasticConstants || options.computePhononDispersion || options.computePhononDensityOfStates)
    throw std::invalid_argument("MBX minimization supports Gamma-point vibrational analysis only");
  // Retain the initial integer FFT dimensions throughout the line search and across restarts.
  if (variableCell(system)) system.prepareMBXMinimizationMeshes();
}

std::string mbxMinimizationHeader(const System& system)
{
  return std::format("{}\nMBX {} minimization ({}), objective {}\nMBX three-body energy and gradients: {}\n",
                     system.writeOutputHeader(), system.mbx.minimizationLBFGS ? "L-BFGS" : "Baker",
                     system.mbx.minimizationCluster ? "Cluster" : "Periodic", variableCell(system) ? "U + P V" : "U",
                     system.mbx.minimizationGPUWaterTrimerCalls ? "CUDA MB-pol water trimer" : "native CPU");
}

void removeMBXClusterMotion(const System& system, const MinimizationDofLayout& layout, GeneralizedHessian& hessian)
{
  if (!system.usesMBX() || !system.mbx.minimizationCluster) return;
  // An isolated cluster turns freely. Away from the minimum the turns have a small curvature, proportional to
  // the gradient: above the threshold of the zero modes the step followed them, which lowers no energy.
  projectOutModes(hessian.positionPosition(), rigidBodyModes(system, layout));
}

double applyMBXDescentStep(System& system, const MinimizationDofLayout& layout, const MinimizationOptions& options,
                           BakerStep& step, std::span<const double> gradient, double energy, bool saddleEscape)
{
  System trial = system;
  const std::size_t n = gradient.size();
  std::vector<double> displacement(n), trialGradient(n);
  GeneralizedHessian unusedHessian;
  DerivativeResults candidate{.gradient = trialGradient, .hessian = unusedHessian};
  const DerivativeCapabilities capabilities{.energy = true, .gradient = true};
  const double gradientNorm = std::sqrt(std::inner_product(gradient.begin(), gradient.end(), gradient.begin(), 0.0));
  // (a saddle point is left on the energy alone, also by a change that the rounding hardly resolves)
  const double resolution = step.negativeModes
                                ? 32.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, std::abs(energy))
                                : mbxEnergyResolution(energy);
  std::string rejection;

  auto search = [&](bool negativeMode) -> double
  {
    const double slope = std::inner_product(gradient.begin(), gradient.end(), step.displacement.begin(), 0.0);
    if (!(slope < 0.0 || (negativeMode && slope == 0.0))) return 0.0;
    for (double alpha = 1.0; alpha >= 1.0e-10; alpha *= 0.5)
    {
      // Always move from the same accepted coordinates, including rigid quaternions and fragment centers.
      trial.atomData = system.atomData;
      trial.moleculeData = system.moleculeData;
      trial.groupData = system.groupData;
      std::ranges::transform(step.displacement, displacement.begin(), [alpha](double d) { return alpha * d; });
      applyGeneralizedDisplacement(trial, layout, displacement);
      bool failed{};
      {
        const MBXWaterStatisticsMerge merge(system, trial);
        failed = rejectedMBXTrial([&] { evaluateDerivatives(trial, layout, capabilities, candidate); }, rejection);
      }
      if (failed) continue;
      if (!isFiniteValue(candidate.energy) ||
          !std::ranges::all_of(trialGradient, [](double g) { return isFiniteValue(g); }))
        continue;
      const bool downhill =
          candidate.energy < energy - resolution && candidate.energy <= energy + 1.0e-4 * alpha * slope;
      // Near a minimum a step can change the energy by less than MBX resolves, and the sign of the change is then
      // accidental. The gradient is still resolved: accept the step if it shortens the gradient in proportion to
      // its length, or brings both gradient measures inside the specified tolerances.
      const double trialNorm =
          std::sqrt(std::inner_product(trialGradient.begin(), trialGradient.end(), trialGradient.begin(), 0.0));
      const bool gradientConverged =
          std::ranges::all_of(trialGradient, [&](double g) { return std::abs(g) < options.maxGradientTolerance; }) &&
          trialNorm < std::sqrt(static_cast<double>(n)) * options.rmsGradientTolerance;
      const bool gradientReduced = !step.negativeModes && std::abs(candidate.energy - energy) <= resolution &&
                                   (gradientConverged || trialNorm <= (1.0 - 0.1 * alpha) * gradientNorm);
      if (downhill || gradientReduced)
      {
        applyGeneralizedDisplacement(system, layout, displacement);
        step.stepNorm =
            std::sqrt(std::inner_product(displacement.begin(), displacement.end(), displacement.begin(), 0.0));
        return alpha;
      }
    }
    return 0.0;
  };

  if (double alpha = search(saddleEscape); alpha > 0.0) return alpha;
  if (gradientNorm > 0.0)
  {
    std::ranges::transform(gradient, step.displacement.begin(),
                           [&](double g) { return -options.maximumStepLength * (g / gradientNorm); });
    if (double alpha = search(false); alpha > 0.0) return alpha;
  }
  throw std::runtime_error(
      std::format("MBX minimization could not resolve a downhill step; E={:.17g}, max gradient={:.6g}{}{}", energy,
                  step.maxGradient, rejection.empty() ? "" : "; last rejected trial: ", rejection));
}

MBXLBFGS::MBXLBFGS(const System& system, const MinimizationDofLayout& layout, const CellMinimizationLayout& cell)
    : scale(layout.numDofs(), 1.0)
{
  // Collective strain displaces O(N) atoms over distances of order the box length.
  const double length = std::cbrt(system.simulationBox.volume);
  const double molecules = static_cast<double>(std::max<std::size_t>(1, system.moleculeData.size()));
  for (std::size_t a = 0; a < cell.size(); ++a)
  {
    double norm2 = 0.0;
    for (std::size_t col = 0; col < 3; ++col)
      for (std::size_t row = 0; row < 3; ++row) norm2 += cell.bases[a].mm[col][row] * cell.bases[a].mm[col][row];
    scale[*layout.cellDof(a)] = 1.0 / (length * std::sqrt(molecules * norm2));
  }
}

BakerStep MBXLBFGS::step(std::span<const double> gradient, const MinimizationOptions& options) const
{
  BakerStep result;
  std::vector<double>& q = result.displacement;
  q.resize(scale.size());
  for (std::size_t i = 0; i < q.size(); ++i)
  {
    if (!isFiniteValue(gradient[i])) throw std::runtime_error("Non-finite MBX minimization gradient");
    q[i] = scale[i] * gradient[i];
    // Convergence uses raw input derivatives, independent of preconditioning.
    result.maxGradient = std::max(result.maxGradient, std::abs(gradient[i]));
  }
  result.rmsGradient = std::sqrt(dot(gradient, gradient) / static_cast<double>(std::max<std::size_t>(1, q.size())));
  result.converged =
      result.rmsGradient <= options.rmsGradientTolerance && result.maxGradient <= options.maxGradientTolerance;
  if (result.converged)
  {
    std::fill(q.begin(), q.end(), 0.0);
    return result;
  }
  std::vector<double> alpha(history.size());
  for (std::size_t j = history.size(); j-- > 0;)
  {
    const Correction& c = history[j];
    alpha[j] = c.rho * dot(c.s, q);
    for (std::size_t i = 0; i < q.size(); ++i) q[i] -= alpha[j] * c.y[i];
  }
  if (!history.empty())
  {
    const Correction& last = history.back();
    const double gamma = 1.0 / (last.rho * dot(last.y, last.y));
    for (double& value : q) value *= gamma;
  }
  for (std::size_t j = 0; j < history.size(); ++j)
  {
    const Correction& c = history[j];
    const double beta = c.rho * dot(c.y, q);
    for (std::size_t i = 0; i < q.size(); ++i) q[i] += c.s[i] * (alpha[j] - beta);
  }
  for (std::size_t i = 0; i < q.size(); ++i) q[i] *= -scale[i];
  result.stepNorm = std::sqrt(dot(q, q));
  if (result.stepNorm > options.maximumStepLength)
  {
    const double factor = options.maximumStepLength / result.stepNorm;
    for (double& value : q) value *= factor;
    result.stepNorm = options.maximumStepLength;
  }
  return result;
}

double MBXLBFGS::advance(System& system, const MinimizationDofLayout& layout, const CellMinimizationLayout& cell,
                         const MinimizationOptions& options, BakerStep& direction, std::span<const double> gradient,
                         double energy, std::vector<double>& acceptedGradient, double& acceptedEnergy)
{
  // Cancellation among MB-pol polynomial terms limits resolvable energy differences near a minimum.
  // In that regime require a reduced directional derivative, never loosen the convergence tolerances.
  const double roundoff = mbxEnergyResolution(energy);
  GeneralizedHessian unused;
  DerivativeResults trialResults{.gradient = acceptedGradient, .hessian = unused};
  std::vector<double> displacement(gradient.size());
  std::string rejection;
  const bool reuseTrial = cell.empty() && (!system.framework || system.framework->rigid);
  // Try the preconditioned steepest-descent direction if the secant approximation gives no admissible step.
  for (;;)
  {
    const double slope = dot(gradient, direction.displacement);
    for (double alpha = 1.0; slope < 0.0 && isFiniteValue(slope) && alpha >= 1e-10; alpha *= 0.5)
    {
      std::optional<System> freshTrial;
      if (reuseTrial)
      {
        if (!trialCache)
        {
          trialCache.emplace(system);
        }
        else
        {
          // Keep trialCache->mbx slots warm while resetting all coordinates/orientations from system.
          trialCache->atomData = system.atomData;
          trialCache->moleculeData = system.moleculeData;
          trialCache->groupData = system.groupData;
          trialCache->frameworkGroupData = system.frameworkGroupData;
        }
      }
      else
      {
        freshTrial.emplace(system);
      }
      System& trial = reuseTrial ? *trialCache : *freshTrial;
      std::ranges::transform(direction.displacement, displacement.begin(), [alpha](double d) { return alpha * d; });
      applyGeneralizedDisplacement(trial, layout, displacement);
      // A cell narrower than twice a cutoff, also at the strained cells of a numerical shear derivative, or an
      // MBX evaluation that fails at this geometry, rejects the trial: the step is halved.
      bool failed{};
      {
        const MBXWaterStatisticsMerge merge(system, trial);
        failed = rejectedMBXTrial(
            [&]
            {
              if (!cell.empty()) trial.checkMinimumImageCutOffs();
              evaluateDerivatives(trial, layout, {.energy = true, .gradient = true}, trialResults);
            },
            rejection);
      }
      if (failed)
      {
        if (reuseTrial) trialCache.reset();
        continue;
      }
      if (!isFiniteValue(trialResults.energy) ||
          !std::ranges::all_of(acceptedGradient, [](double g) { return isFiniteValue(g); }))
        continue;
      const double change = trialResults.energy - energy;
      const bool downhill = change < -roundoff && change <= 1.0e-4 * alpha * slope;
      const bool reducedSlope = std::abs(change) <= roundoff && -alpha * slope <= 4.0 * roundoff &&
                                std::abs(dot(acceptedGradient, direction.displacement)) <= -0.9 * slope;
      if (!downhill && !reducedSlope) continue;
      Correction correction{displacement, acceptedGradient, 0.0};
      for (std::size_t i = 0; i < gradient.size(); ++i)
      {
        correction.s[i] /= scale[i];
        correction.y[i] = (acceptedGradient[i] - gradient[i]) * scale[i];
      }
      const double curvature = dot(correction.s, correction.y);
      if (curvature > 1e-10 * std::sqrt(dot(correction.s, correction.s) * dot(correction.y, correction.y)))
      {
        correction.rho = 1.0 / curvature;
        if (history.size() == 8) history.pop_front();
        history.push_back(std::move(correction));
      }
      // Commit only geometrical updates; native evaluation caches on the test copy remain isolated.
      applyGeneralizedDisplacement(system, layout, displacement);
      direction.stepNorm = std::sqrt(dot(displacement, displacement));
      acceptedEnergy = trialResults.energy;
      return alpha;
    }
    if (history.empty()) break;
    history.clear();
    direction = step(gradient, options);
    clipCellStep(direction, layout, cell, options.maximumCellStepLength);
  }
  throw std::runtime_error(std::format("MBX L-BFGS line search failed at E={:.17g}, max gradient={:.6g}{}{}", energy,
                                       direction.maxGradient,
                                       rejection.empty() ? "" : "; last rejected trial: ", rejection));
}

void writeMBXMinimization(std::ofstream& json, System& system, const MinimizationSystemResult& result)
{
  // A binary checkpoint of an already minimized system stores its coordinates, but no runtime gradient arrays.
  const auto cell = makeCellMinimizationLayout(system.cellMinimizationType, system.monoclinicAngleType);
  std::vector<double> finalCellGradient = result.finalCellGradient;
  double energy{};
  if (finalCellGradient.size() == cell.size())
    energy = system.mbxMinimizationEnergyGradient();
  else
  {
    const auto layout =
        buildMinimizationDofLayout(system.moleculeData, system.components, system.spanOfFrameworkAtoms().size(),
                                   cell.size(), system.framework ? &*system.framework : nullptr);
    std::vector<double> gradient(layout.numDofs());
    GeneralizedHessian unused;
    DerivativeResults final{.gradient = gradient, .hessian = unused};
    evaluateDerivatives(system, layout, {.energy = true, .gradient = true}, final);
    energy = final.energy - system.pressure * system.simulationBox.volume;
    finalCellGradient.assign(gradient.begin() + layout.numberOfPositionDofs(), gradient.end());
  }
  std::print(json, ",\n  \"mbx\": {{\"boundary\": \"{}\", \"energyKcalPerMol\": {:.17g}, ",
             system.mbx.minimizationCluster ? "Cluster" : "Periodic", Units::EnergyToKCalPerMol * energy);
  if (cell.empty())
    std::print(json, "\"objective\": \"U\", \"initialEnergyKcalPerMol\": {:.17g}, ",
               Units::EnergyToKCalPerMol * result.initialEnergy);
  else
  {
    const double pv = system.pressure * system.simulationBox.volume;
    std::print(json,
               "\"objective\": \"U + PV\", \"initialEnthalpyKcalPerMol\": {:.17g}, "
               "\"enthalpyKcalPerMol\": {:.17g}, \"pressureVolumeKcalPerMol\": {:.17g}, "
               "\"externalPressurePa\": {:.17g}, \"volumeAngstrom3\": {:.17g}, \"cellVectorsAngstrom\": [",
               Units::EnergyToKCalPerMol * result.initialEnergy, Units::EnergyToKCalPerMol * (energy + pv),
               Units::EnergyToKCalPerMol * pv, system.pressure * Units::PressureConversionFactor,
               system.simulationBox.volume);
    const auto& matrix = system.simulationBox.cell;
    for (std::size_t col = 0; col < 3; ++col)
      std::print(json, "{}[{:.17g}, {:.17g}, {:.17g}]", col ? ", " : "", matrix.mm[col][0], matrix.mm[col][1],
                 matrix.mm[col][2]);
    std::print(json,
               "], \"cellGradientStartIteration\": {}, \"shearDerivativeMethod\": \"{}\", "
               "\"initialCellGradientKcalPerMol\": ",
               result.cellGradientStartIteration,
               cell.size() == 1 ? "not applicable" : (system.mbx.numericalShear ? "central difference" : "virial"));
    if (result.initialCellGradient.empty())
      std::print(json, "null");
    else
      writeArray(json, result.initialCellGradient, Units::EnergyToKCalPerMol);
    std::print(json, ", \"finalCellGradientKcalPerMol\": ");
    writeArray(json, finalCellGradient, Units::EnergyToKCalPerMol);
    std::print(json, ", \"fixedPMEGrids\": {}, ", system.mbxMinimizationMeshesJSON());
  }
  const auto& ws = system.mbx.waterDerivativeStats;
  std::print(json,
             "\"gpuWaterRequested\": {}, \"waterDerivativeTerms\": {}, "
             "\"gpuDimerCalls\": {}, \"gpuDispersionCalls\": {}, \"gpuElectrostaticCalls\": {}, "
             "\"nativeElectrostaticFallbacks\": {}, \"lastPermanentKcalMol\": {}, "
             "\"lastInducedKcalMol\": {}, \"lastIterations\": {}, \"lastResidual\": {}, "
             "\"gradientsKcalPerMolAngstrom\": [",
             system.mbx.minimizationGPUWater || system.mbx.minimizationWaterTerms != 0,
             system.mbx.minimizationWaterTerms, ws[0], ws[1], ws[2], ws[3], ws[4], ws[5], ws[6], ws[7]);
  const auto dynamics = system.spanOfMoleculeDynamics();
  for (std::size_t i = 0; i < dynamics.size(); ++i)
  {
    const double3 g = Units::EnergyToKCalPerMol * dynamics[i].gradient;
    std::print(json, "{}[{:.17g}, {:.17g}, {:.17g}]", i == 0 ? "" : ", ", g.x, g.y, g.z);
  }
  const auto gpuTrimerCalls =
      system.mbx.minimizationGPUWaterTrimerCalls ? system.mbx.minimizationGPUWaterTrimerCalls->load() : 0uz;
  std::print(json, "], \"threeBodyBackend\": \"{}\", \"gpuWaterTrimerEnergyGradientCalls\": {}}}",
             gpuTrimerCalls != 0 ? "CUDA" : "CPU", gpuTrimerCalls);
}
