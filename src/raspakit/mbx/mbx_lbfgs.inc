// L-BFGS in scaled generalized coordinates. The scale is fixed for the run so
// secant pairs keep the same meaning while the cell relaxes.
class MBXLBFGS
{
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

 public:
  MBXLBFGS(const System& system, const MinimizationDofLayout& layout, const CellMinimizationLayout& cell)
      : scale(layout.numDofs(), 1.0)
  {
    // Collective strain displaces O(N) atoms over distances of order the box length.
    const double length = std::cbrt(system.simulationBox.volume);
    const double molecules = static_cast<double>(std::max<std::size_t>(1, system.moleculeData.size()));
    for (std::size_t a = 0; a < cell.size(); ++a)
    {
      double norm2 = 0.0;
      for (std::size_t col = 0; col < 3; ++col)
        for (std::size_t row = 0; row < 3; ++row)
          norm2 += cell.bases[a].mm[col][row] * cell.bases[a].mm[col][row];
      scale[*layout.cellDof(a)] = 1.0 / (length * std::sqrt(molecules * norm2));
    }
  }

  BakerStep step(std::span<const double> gradient, const MinimizationOptions& options) const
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
    result.converged = result.rmsGradient <= options.rmsGradientTolerance &&
                       result.maxGradient <= options.maxGradientTolerance;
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

  double advance(System& system, const MinimizationDofLayout& layout, const CellMinimizationLayout& cell,
                 const MinimizationOptions& options, BakerStep& direction, std::span<const double> gradient,
                 double energy, std::vector<double>& acceptedGradient, double& acceptedEnergy)
  {
    // Cancellation among MB-pol polynomial terms limits resolvable energy differences near a minimum.
    // In that regime require a reduced directional derivative, never loosen the convergence tolerances.
    const double roundoff = std::max(5.0e-11 * Units::KCalPerMolToEnergy,
                                      32.0 * std::numeric_limits<double>::epsilon() * std::abs(energy));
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
          WaterDerivativeStatsMerge mergeStats(system, trial);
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
            !std::ranges::all_of(acceptedGradient, [](double g) { return isFiniteValue(g); })) continue;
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
    throw std::runtime_error(std::format("MBX L-BFGS line search failed at E={:.17g}, max gradient={:.6g}{}{}",
                                         energy, direction.maxGradient,
                                         rejection.empty() ? "" : "; last rejected trial: ", rejection));
  }
};
