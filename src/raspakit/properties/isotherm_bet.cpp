module;

module isotherm_bet;

import std;

import finite_value;

import archive;
import averages;
import energy_shared_bet_surface_area;
import json;
import int3;
import double3;
import randomnumbers;
import mc_moves;
import mc_moves_widom;
import property_lambda_probability_histogram;
import equation_of_states;
import component;
import forcefield;
import atom;
import mc_moves_move_types;
import system;
import system_preparation;
import units;

bool vdwOnlyProbe(const ForceField& forceField, const Component& probe)
{
  // Bond moments follow the Coulomb half of the path even on uncharged sites.
  return !forceField.computePolarization && probe.bondDipoles.empty() &&
         (!forceField.useCharge ||
          (!probe.atoms.empty() && std::ranges::all_of(probe.atoms, [](const Atom& atom) { return atom.charge == 0.0; })));
}

bool vdwOnlyProbe(const System& system)
{
  return vdwOnlyProbe(system.forceField, system.components[system.tmmcComponent()]);
}

// Inverse of Scaling::scalingVDW on the interval where VDW changes.
// Keep the physical endpoints of the chain at exactly zero and one.
double lambdaForVDW(double coupling)
{
  if (coupling >= 1.0) return 1.0;
  const double a = std::sqrt(coupling);
  return 0.5 * a / (a + std::sqrt(1.0 - coupling));
}

void initializeVDWProbeGrid(System& system)
{
  const auto& component = system.components[system.tmmcComponent()];
  const auto bins = component.lambdaGC.numberOfSamplePoints;
  if (bins < 2uz || !vdwOnlyProbe(system)) return;
  auto& grid = system.tmmc.lambdaGrid;
  grid.resize(bins);
  for (std::size_t k = 0; k < bins; ++k)
    grid[k] = lambdaForVDW(static_cast<double>(k) / static_cast<double>(bins - 1uz));
}

BETProbeProperties requireBETProbeProperties(const Component& component)
{
  if (!component.crossSection.has_value() || !(component.crossSection.value() > 0.0))
  {
    throw std::runtime_error(
        std::format("[ComputeBET]: component '{}' needs a positive 'CrossSection' [Å²]\n", component.name));
  }
  if (!component.liquidVolume.has_value() || !(component.liquidVolume.value() > 0.0))
  {
    throw std::runtime_error(
        std::format("[ComputeBET]: component '{}' needs a positive 'LiquidVolume' [Å³/molecule]\n", component.name));
  }
  if (!component.saturationPressure.has_value() || !(component.saturationPressure.value() > 0.0))
  {
    throw std::runtime_error(std::format(
        "[ComputeBET]: component '{}' needs a positive 'SaturationPressure' P0 [Pa]\n", component.name));
  }
  return BETProbeProperties{.crossSection = component.crossSection.value(),
                            .liquidVolume = component.liquidVolume.value(),
                            .saturationPressure = component.saturationPressure.value()};
}

std::vector<IsothermPoint> nitrogenBETIsotherm(std::span<const SimulatedIsothermPoint> points,
                                               double saturationPressure)
{
  std::vector<IsothermPoint> isotherm;
  isotherm.reserve(points.size());
  for (const SimulatedIsothermPoint& point : points)
  {
    const double x = point.pressure / saturationPressure;
    if (x > 0.0 && x < 1.0 - 1.e-12)
    {
      isotherm.push_back(IsothermPoint{x, point.moleculesPerCell});
    }
  }
  return isotherm;
}

bool supportsNitrogenTPlot(const Component& component, double temperature)
{
  std::string name = component.name;
  for (auto& c : name) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  return std::abs(temperature - 77.0) <= 0.5 && (name == "nitrogen" || name == "n2" || name == "probe-n2");
}

// Keep the singular endpoint out of the BET transform while using it for the liquid volume.
static double saturationLoading(std::span<const SimulatedIsothermPoint> points, double p0)
{
  const SimulatedIsothermPoint *below = nullptr, *above = nullptr;
  for (const auto& p : points)
  {
    if (std::abs(p.pressure - p0) <= 1.e-12 * p0) return p.moleculesPerCell;
    if (p.pressure < p0 && (!below || p.pressure > below->pressure)) below = &p;
    if (p.pressure > p0 && (!above || p.pressure < above->pressure)) above = &p;
  }
  if (!below || !above) return -1.0;
  return std::lerp(below->moleculesPerCell, above->moleculesPerCell,
                   (p0 - below->pressure) / (above->pressure - below->pressure));
}

BETSurfaceArea fitNitrogenBET(std::span<const SimulatedIsothermPoint> points, double mass, double cellVolume,
                              const BETProbeProperties& probe, bool nitrogenTPlot)
{
  return BETSurfaceArea::fromIsotherm(nitrogenBETIsotherm(points, probe.saturationPressure), mass, cellVolume,
                                      probe.crossSection, probe.liquidVolume, WindowReading::Points,
                                      nitrogenTPlot, saturationLoading(points, probe.saturationPressure));
}

BETSurfaceArea fitNitrogenBETFixedWindow(std::span<const SimulatedIsothermPoint> points, double mass, double cellVolume,
                                         double windowLow, double windowHigh, const BETProbeProperties& probe)
{
  return BETSurfaceArea::fromIsothermFixedWindow(nitrogenBETIsotherm(points, probe.saturationPressure), mass,
                                                 cellVolume, windowLow, windowHigh, probe.crossSection,
                                                 probe.liquidVolume, saturationLoading(points, probe.saturationPressure));
}

// The areas [m²/g] of all windows that are as valid as the fitted one, null without a valid fit.
static nlohmann::json validWindowsJson(const BETSurfaceArea& bet)
{
  if (!bet.validWindows) return nullptr;
  const auto& valid = *bet.validWindows;
  nlohmann::json result = {{"count", valid.count},
                           {"lowestArea", bet.gravimetricAreaOf(valid.lowestCapacity)},
                           {"highestArea", bet.gravimetricAreaOf(valid.highestCapacity)},
                           {"meanArea", bet.gravimetricAreaOf(valid.meanCapacity)}};
  if (valid.meanCapacityError) result["meanAreaError"] = bet.gravimetricAreaOf(*valid.meanCapacityError);
  return result;
}

// The monolayer point of a fit that has one, with the line through the window that is reported next to it.
static nlohmann::json monolayerPointJson(const BETSurfaceArea& bet)
{
  if (!bet.monolayerPoint) return nullptr;
  const auto& point = *bet.monolayerPoint;
  return {{"relativePressure", point.relativePressure},
          {"validWindows", point.windows},
          {"searchLow", point.searchLow},
          {"searchHigh", point.searchHigh},
          {"windowLineArea", bet.gravimetricAreaOf(point.windowCapacity)},
          {"windowLineCapacity", point.windowCapacity},
          {"windowLineCConstant", point.windowCConstant}};
}

std::optional<double> validWindowsMeanError(const BETSurfaceArea& bet,
                                            std::span<const std::vector<SimulatedIsothermPoint>> leaveOneOutIsotherms,
                                            double mass, double cellVolume, const BETProbeProperties& probe,
                                            std::size_t numberOfBlocks)
{
  if (!bet.validWindows || leaveOneOutIsotherms.size() < 3uz) return std::nullopt;
  std::vector<double> means;
  for (const auto& points : leaveOneOutIsotherms)
  {
    const auto fit = fitNitrogenBET(points, mass, cellVolume, probe);
    if (!fit.validWindows) return std::nullopt;
    means.push_back(fit.validWindows->meanCapacity);
  }
  const double error = jackknifeErrorEstimate(means, bet.validWindows->meanCapacity, numberOfBlocks);
  return isFiniteValue(error) ? std::optional(error) : std::nullopt;
}
BETSurfaceArea refitNitrogenBET(std::span<const SimulatedIsothermPoint> points, double mass, double cellVolume,
                                const BETSurfaceArea& fit, const BETProbeProperties& probe)
{
  if (!fit.monolayerPoint)
    return fitNitrogenBETFixedWindow(points, mass, cellVolume, fit.windowLow, fit.windowHigh, probe);
  return BETSurfaceArea::fromIsothermMonolayerPoint(nitrogenBETIsotherm(points, probe.saturationPressure), mass,
                                                    cellVolume, *fit.monolayerPoint, probe.crossSection,
                                                    probe.liquidVolume,
                                                    saturationLoading(points, probe.saturationPressure));
}

// The errors of the loadings themselves do not tell whether the conclusion is safe. IRMOF-10 has no valid window at
// 87 K, and 90 % of its loadings had to be known within 2 % before a run could say so. Between 1 and 10 Pa there is
// less than one atom in a cell: the error there was still 2.7 % after 90,000 cycles of WHAM, when it was below 0.7 %
// from 100 Pa up to the step at 8,500 Pa, and no check of that run counted.
bool noBETWindowWithinError(const BETSurfaceArea& bet, std::span<const SimulatedIsothermPoint> points,
                            std::span<const std::vector<SimulatedIsothermPoint>> leaveOneOutIsotherms, double mass,
                            double cellVolume, const BETProbeProperties& probe)
{
  if (bet.monolayerPressureConsistent || leaveOneOutIsotherms.size() < 3uz) return false;
  // The squared standard error of the jackknife is B - 1 times the mean squared difference between a leave-one-out
  // estimate and the pooled one, so that such a difference times sqrt(B - 1) is a deviation of one standard error.
  const auto degreesOfFreedom = leaveOneOutIsotherms.size() - 1uz;
  const double scale = studentTCriticalValue(degreesOfFreedom) * std::sqrt(static_cast<double>(degreesOfFreedom));
  for (const auto& omitted : leaveOneOutIsotherms)
  {
    if (omitted.size() != points.size()) return false;
    for (const double power : {scale, -scale})
    {
      std::vector<SimulatedIsothermPoint> edge(points.begin(), points.end());
      for (std::size_t i = 0; i < edge.size(); ++i)
      {
        // (as a ratio, so that no loading becomes negative)
        const double loading = points[i].moleculesPerCell, other = omitted[i].moleculesPerCell;
        if (other == loading) continue;
        edge[i].moleculesPerCell = loading * std::pow(other / loading, power);
        if (!(loading > 0.0 && other > 0.0) || !isFiniteValue(edge[i].moleculesPerCell)) return false;
      }
      if (fitNitrogenBET(edge, mass, cellVolume, probe).monolayerPressureConsistent) return false;
    }
  }
  return true;
}

void recordBETWindow(nlohmann::json& check, const BETSurfaceArea& bet)
{
  check["betStatus"] = bet.betStatus();
  check["betValidWindows"] = validWindowsJson(bet);
  check["betMonolayerPoint"] = monolayerPointJson(bet);
  if (!bet.monolayerPressureConsistent && bet.gravimetricArea > 0.0 && isFiniteValue(bet.gravimetricArea))
  {
    check["diagnosticBETArea"] = bet.gravimetricArea;
    if (!bet.plateauReading) check["diagnosticBETWindow"] = {bet.windowLow, bet.windowHigh};
  }
}

bool persistentInvalidBET(nlohmann::json& check, const nlohmann::json* prior, bool eligible)
{
  // Missing analysis or a failed jackknife on a valid window is not evidence
  // that the isotherm lacks a BET window.
  std::size_t count = 0uz;
  if (eligible && check.contains("betStatus") && check.at("betStatus") != "Valid" &&
      check.value("noBETWindowWithinError", false))
  {
    count = 1uz;
    if (prior && prior->value("cycles", 0uz) < check.at("cycles").get<std::size_t>() &&
        prior->value("betStatus", "") == check.at("betStatus") &&
        prior->value("estimator", "") == check.value("estimator", ""))
      count += prior->value("invalidBETChecks", 0uz);
  }
  check["invalidBETChecks"] = count;
  return count >= 3uz;
}

std::string_view noBETAreaReason(const nlohmann::json& check)
{
  return check.value("betStatus", "") == "NoMonolayerPoint" ? "NoMonolayerPoint" : "NoValidBETWindow";
}

std::string noBETAreaConclusion(std::string_view method, std::size_t cycles, const nlohmann::json& check)
{
  const auto reason = noBETAreaReason(check);
  const auto status = check.value("betStatus", "");
  return std::format(
      "{} finished after {} cycles: the isotherm has no BET area ({}).\n"
      "    {}\n"
      "    {} consecutive checks agree on this, each also at the edges of the 95% confidence interval of the isotherm.\n"
      "    An area that is reported below is a diagnostic only.\n",
      method, cycles, reason,
      reason == "NoMonolayerPoint"
          ? "Pressure windows meet the BET criteria, but none of them contains a maximum of n(1-x)^2."
          : std::format("No pressure window meets the BET criteria (BET status {}).", status),
      check.value("invalidBETChecks", 0uz));
}

static void writePostWindow(std::ostream& stream, const BETSurfaceArea& bet, std::string_view indent)
{
  if (!bet.postWindow) return;
  const auto& post = *bet.postWindow;
  std::print(stream, "{}    BET extrapolation through P/P0 = {:.5g} ({} pressures including window endpoint)\n"
                     "{}    Rouquerol overhang {:.4f}, BET excess {:.4f}, slope ratio {}\n",
             indent, post.lastPressure, post.points, indent, post.rouquerolOverhang, post.betExcess,
             post.slopeRatio ? std::format("{:.4f}", *post.slopeRatio) : "unavailable");
  if (post.partialSurfaceWarning)
    std::print(stream, "{}    Warning! Uptake above the window exceeds the infinite-layer BET extrapolation by {:.1f}%. "
                       "The fit may capture only a high-affinity part of the surface.\n",
               indent, 100.0 * (post.betExcess - 1.0));
}

void writeNitrogenBETSummary(std::ostream& stream, const BETSurfaceArea& bet, const BETProbeProperties& probe,
                             std::string_view indent, std::optional<double> gravimetricAreaError,
                             std::optional<double> monolayerCapacityError, std::optional<double> cConstantError)
{
  std::print(stream, "{}BET (Rouquerol consistency, P0 = {:.0f} Pa, σ = {:.1f} Å²)\n", indent,
             probe.saturationPressure, probe.crossSection);
  std::print(stream, "{}    BET status  {}{}\n", indent, bet.betStatus(),
             bet.monolayerPressureConsistent ? "" : " (diagnostic only)");
  if (!bet.monolayerPressureConsistent)
  {
    gravimetricAreaError.reset();
    monolayerCapacityError.reset();
    cConstantError.reset();
  }
  if (bet.plateauReading)
  {
    std::print(stream, "{}    no linear BET window: Type I reading (monolayer = plateau, C from Henry slope)\n",
               indent);
  }
  else if (bet.monolayerPointMissing)
  {
    std::print(stream,
               "{}    Windows meet all four Rouquerol criteria, but n (1 - P/P0)² has no maximum inside any of them:\n"
               "{}    the isotherm holds no BET monolayer there. Treat this area, from the line through a window, as\n"
               "{}    an estimate.\n",
               indent, indent, indent);
  }
  else if (!bet.monolayerPressureConsistent && bet.monolayerCapacity > 0.0)
  {
    std::print(stream,
               "{}    No window meets all four Rouquerol criteria with r² ≥ 0.99. Treat this area as an estimate.\n"
               "{}    The monolayer pressure must lie inside the window and agree with 1/(sqrt(C)+1) within 20%.\n",
               indent, indent);
  }
  if (gravimetricAreaError.has_value())
  {
    std::print(stream, "{}    BET area:              {:14.4f} ± {:.4f} [m²/g]   {:12.4f} [m²/cm³]\n", indent,
               bet.gravimetricArea, *gravimetricAreaError, bet.volumetricArea);
  }
  else
  {
    std::print(stream, "{}    BET area:              {:14.4f} [m²/g]   {:12.4f} [m²/cm³]\n", indent, bet.gravimetricArea,
               bet.volumetricArea);
  }
  if (monolayerCapacityError.has_value())
  {
    std::print(stream, "{}    monolayer n_m:         {:14.4f} ± {:.4f} [molecules / cell]\n", indent,
               bet.monolayerCapacity, *monolayerCapacityError);
  }
  else
  {
    std::print(stream, "{}    monolayer n_m:         {:14.4f} [molecules / cell]\n", indent, bet.monolayerCapacity);
  }
  if (cConstantError.has_value())
  {
    std::print(stream, "{}    C constant:            {:14.4f} ± {:.4f} [-]\n", indent, bet.cConstant, *cConstantError);
  }
  else
  {
    std::print(stream, "{}    C constant:            {:14.4f} [-]\n", indent, bet.cConstant);
  }
  if (bet.monolayerPoint)
  {
    const auto& point = *bet.monolayerPoint;
    std::print(stream,
               "{}    monolayer point:       P/P0 = {:.5g}, where n (1 - P/P0)² is largest: n_m is the loading\n"
               "{}                           there and C = (P0/P - 1)². {} valid windows contain it.\n",
               indent, point.relativePressure, indent, point.windows);
    std::print(stream, "{}    fit window:            {:.4g} -- {:.4g} in P/P0, r² = {:.5f}; its BET line gives\n"
                       "{}                           {:.4f} [m²/g], n_m = {:.4f}, C = {:.4f}\n",
               indent, bet.windowLow, bet.windowHigh, bet.rSquared, indent,
               bet.gravimetricAreaOf(point.windowCapacity), point.windowCapacity, point.windowCConstant);
  }
  else
  {
    std::print(stream, "{}    fit window:            {:.4g} -- {:.4g} in P/P0, r² = {:.5f}\n", indent, bet.windowLow,
               bet.windowHigh, bet.rSquared);
  }
  if (bet.validWindows)
  {
    const auto& valid = *bet.validWindows;
    std::print(stream, "{}    mean, valid windows:   {:14.4f}{} [m²/g] ({} windows)\n", indent,
               bet.gravimetricAreaOf(valid.meanCapacity),
               valid.meanCapacityError ? std::format(" ± {:.4f}", bet.gravimetricAreaOf(*valid.meanCapacityError)) : "",
               valid.count);
    std::print(stream, "{}    range, valid windows:  {:14.4f} -- {:.4f} [m²/g] by the choice of the window{}\n",
               indent, bet.gravimetricAreaOf(valid.lowestCapacity), bet.gravimetricAreaOf(valid.highestCapacity),
               bet.monolayerPoint ? ", for the lines through them" : "");
  }
  writePostWindow(stream, bet, indent);
  if (bet.microporeVolume > 0.0)
  {
    std::print(stream, "{}    micropore volume:      {:14.4f} [mL/g] (Gurvich, {:.4f} molecules / cell as liquid)\n",
               indent, bet.microporeVolume, bet.saturationLoading);
    if (bet.tPlotNumberOfPoints >= 3)
    {
      std::print(stream, "{}    t-plot micropore vol.: {:14.4f} [mL/g]\n", indent, bet.tPlotMicroporeVolume);
      std::print(stream, "{}    t-plot meso+external:  {:14.4f} [m²/g] ({} points, r² = {:.5f})\n", indent,
                 bet.tPlotExternalArea, bet.tPlotNumberOfPoints, bet.tPlotRSquared);
    }
  }
}

void writeNitrogenBETTable(std::ostream& stream, const BETSurfaceArea& bet, const BETProbeProperties& probe)
{
  std::print(stream, "# BET plot of the simulated isotherm (P0 = {:.0f} Pa, σ = {:.1f} Å²)\n",
             probe.saturationPressure, probe.crossSection);
  std::print(stream, "# BET status  {}{}\n", bet.betStatus(),
             bet.monolayerPressureConsistent ? "" : " (diagnostic only)");
  if (bet.plateauReading)
  {
    std::print(stream, "# Type I reading: no linear BET window, monolayer = plateau, C from Henry slope\n");
  }
  else
  {
    std::print(stream, "# Rouquerol window: {:.6g} -- {:.6g} in P/P0, r² = {:.5f}\n", bet.windowLow, bet.windowHigh,
               bet.rSquared);
    if (bet.monolayerPoint)
    {
      std::print(stream,
                 "# Monolayer point: P/P0 = {:.6g}, the maximum of n(1-x)²; the capacity is the loading there, "
                 "{:.6g} molecules / cell\n",
                 bet.monolayerPoint->relativePressure, bet.monolayerCapacity);
    }
    else if (bet.monolayerPointMissing)
    {
      std::print(stream, "# Estimate only. n(1-x)² has no maximum inside a window that meets all four criteria.\n");
    }
    else if (!bet.monolayerPressureConsistent)
    {
      std::print(stream, "# Estimate only. No window meets all four Rouquerol criteria with r² ≥ 0.99.\n");
    }
  }
  writePostWindow(stream, bet, "#");
  std::print(stream, "# column 5 is 1 inside the fitted window (the points the BET line is read from)\n");
  std::print(stream, "# {:>12} {:>16} {:>16} {:>16} {:>8}\n", "x = P/P0", "n [molec/cell]", "n(1-x)", "x/(n(1-x))",
             "window");
  for (const IsothermPoint& point : bet.isotherm)
  {
    const double g = point.moleculesPerCell * (1.0 - point.relativePressure);
    const double y = (g > 0.0) ? point.relativePressure / g : 0.0;
    const int inWindow =
        (!bet.plateauReading && point.relativePressure >= bet.windowLow && point.relativePressure <= bet.windowHigh)
            ? 1
            : 0;
    std::print(stream, "  {:>12.6g} {:>16.8g} {:>16.8g} {:>16.8g} {:>8d}\n", point.relativePressure,
               point.moleculesPerCell, g, y, inWindow);
  }
}

nlohmann::json nitrogenBETJson(const BETSurfaceArea& bet, const BETProbeProperties& probe)
{
  // Report the diagonal of the OLS projection matrix at the most influential
  // pressure. A log-spaced grid can leave a fit dependent on a single point.
  std::vector<double> x;
  if (!bet.plateauReading)
    for (const auto& p : bet.isotherm)
      if (p.relativePressure >= bet.windowLow && p.relativePressure <= bet.windowHigh &&
          p.moleculesPerCell > 0.0 && p.relativePressure < 1.0)
        x.push_back(p.relativePressure);
  nlohmann::json leverage = nullptr;
  if (x.size() >= 3uz)
  {
    const double count = static_cast<double>(x.size());
    const double mean = std::accumulate(x.begin(), x.end(), 0.0) / count;
    double sum = 0.0, largest = 0.0, pressure = 0.0;
    for (const double value : x)
    {
      const double square = (value - mean) * (value - mean);
      sum += square;
      if (square > largest)
      {
        largest = square;
        pressure = value;
      }
    }
    if (sum > 0.0)
      leverage = {{"points", x.size()}, {"maximum", 1.0 / count + largest / sum}, {"relativePressure", pressure}};
  }
  auto tPlot = [&](double value)
  {
    return bet.tPlotNumberOfPoints >= 3 ? nlohmann::json(value) : nlohmann::json(nullptr);
  };
  const auto& post = bet.postWindow;
  const nlohmann::json unavailable = nullptr;
  return nlohmann::json{{"betStatus", bet.betStatus()},
                        {"postWindowPoints", post ? post->points : 0uz},
                        {"postWindowEnd", post ? nlohmann::json(post->lastPressure) : unavailable},
                        {"postWindowRouquerolOverhang", post ? nlohmann::json(post->rouquerolOverhang) : unavailable},
                        {"postWindowBETExcess", post ? nlohmann::json(post->betExcess) : unavailable},
                        {"postWindowSlopeRatio",
                         post && post->slopeRatio ? nlohmann::json(*post->slopeRatio) : unavailable},
                        {"partialSurfaceWarning", post && post->partialSurfaceWarning},
                        {"diagnosticOnly", !bet.monolayerPressureConsistent},
                        {"validWindows", validWindowsJson(bet)},
                        {"monolayerPoint", monolayerPointJson(bet)},
                        {"fitLeverage", leverage},
                        {"gravimetricArea", bet.gravimetricArea},
                        {"volumetricArea", bet.volumetricArea},
                        {"monolayerCapacity", bet.monolayerCapacity},
                        {"cConstant", bet.cConstant},
                        {"windowLow", bet.windowLow},
                        {"windowHigh", bet.windowHigh},
                        {"rSquared", bet.rSquared},
                        {"plateauReading", bet.plateauReading},
                        {"monolayerPressureConsistent", bet.monolayerPressureConsistent},
                        {"saturationLoading", bet.saturationLoading},
                        {"microporeVolume", bet.microporeVolume},
                        {"tPlotMicroporeVolume", tPlot(bet.tPlotMicroporeVolume)},
                        {"tPlotExternalArea", tPlot(bet.tPlotExternalArea)},
                        {"tPlotRSquared", tPlot(bet.tPlotRSquared)},
                        {"tPlotAvailable", bet.tPlotNumberOfPoints >= 3},
                        {"tPlotNumberOfPoints", bet.tPlotNumberOfPoints},
                        {"saturationPressure", probe.saturationPressure},
                        {"crossSection", probe.crossSection},
                        {"liquidVolume", probe.liquidVolume}};
}

FiniteLayerBETFit fitNitrogenFiniteLayerBET(std::span<const SimulatedIsothermPoint> points, double mass,
                                            double cellVolume, const BETProbeProperties& probe)
{
  return fitFiniteLayerBET(nitrogenBETIsotherm(points, probe.saturationPressure), mass, cellVolume,
                           probe.crossSection, probe.liquidVolume);
}

FiniteLayerBETFit fitNitrogenFiniteLayerBETFixedLayers(std::span<const SimulatedIsothermPoint> points, double mass,
                                                       double cellVolume, double numberOfLayers, double windowLow,
                                                       double windowHigh, const BETProbeProperties& probe)
{
  return fitFiniteLayerBETFixedLayers(nitrogenBETIsotherm(points, probe.saturationPressure), mass, cellVolume,
                                      numberOfLayers, windowLow, windowHigh, probe.crossSection, probe.liquidVolume);
}

void writeNitrogenFiniteLayerBETSummary(std::ostream& stream, const FiniteLayerBETFit& fit,
                                        const BETProbeProperties& probe, std::string_view indent,
                                        std::optional<double> gravimetricAreaError,
                                        std::optional<double> monolayerCapacityError,
                                        std::optional<double> cConstantError,
                                        std::optional<double> numberOfLayersError)
{
  std::print(stream, "{}Finite-layer BET (n-layer / BDDT, P0 = {:.0f} Pa, σ = {:.1f} Å²)\n", indent,
             probe.saturationPressure, probe.crossSection);
  if (!fit.ok)
  {
    std::print(stream, "{}    (no admissible finite-layer fit)\n", indent);
    return;
  }
  if (gravimetricAreaError.has_value())
  {
    std::print(stream, "{}    BET area:              {:14.4f} ± {:.4f} [m²/g]   {:12.4f} [m²/cm³]\n", indent,
               fit.gravimetricArea, *gravimetricAreaError, fit.volumetricArea);
  }
  else
  {
    std::print(stream, "{}    BET area:              {:14.4f} [m²/g]   {:12.4f} [m²/cm³]\n", indent,
               fit.gravimetricArea, fit.volumetricArea);
  }
  if (monolayerCapacityError.has_value())
  {
    std::print(stream, "{}    monolayer n_m:         {:14.4f} ± {:.4f} [molecules / cell]\n", indent,
               fit.monolayerCapacity, *monolayerCapacityError);
  }
  else
  {
    std::print(stream, "{}    monolayer n_m:         {:14.4f} [molecules / cell]\n", indent, fit.monolayerCapacity);
  }
  if (cConstantError.has_value())
  {
    std::print(stream, "{}    C constant:            {:14.4f} ± {:.4f} [-]\n", indent, fit.cConstant, *cConstantError);
  }
  else
  {
    std::print(stream, "{}    C constant:            {:14.4f} [-]\n", indent, fit.cConstant);
  }
  if (numberOfLayersError.has_value())
  {
    std::print(stream, "{}    number of layers n:    {:14.4f} ± {:.4f} [-]\n", indent, fit.numberOfLayers,
               *numberOfLayersError);
  }
  else
  {
    std::print(stream, "{}    number of layers n:    {:14.0f} [-]\n", indent, fit.numberOfLayers);
  }
  std::print(stream, "{}    fit window:            {:.4g} -- {:.4g} in P/P0, r² = {:.5f}\n", indent, fit.windowLow,
             fit.windowHigh, fit.rSquared);
}

nlohmann::json nitrogenFiniteLayerBETJson(const FiniteLayerBETFit& fit, const BETProbeProperties& probe)
{
  return nlohmann::json{{"ok", fit.ok},
                        {"gravimetricArea", fit.gravimetricArea},
                        {"volumetricArea", fit.volumetricArea},
                        {"monolayerCapacity", fit.monolayerCapacity},
                        {"cConstant", fit.cConstant},
                        {"numberOfLayers", fit.numberOfLayers},
                        {"rSquared", fit.rSquared},
                        {"residualSumOfSquares", fit.residualSumOfSquares},
                        {"windowLow", fit.windowLow},
                        {"windowHigh", fit.windowHigh},
                        {"saturationPressure", probe.saturationPressure},
                        {"crossSection", probe.crossSection},
                        {"liquidVolume", probe.liquidVolume}};
}

namespace
{
constexpr double ladderBottomFillFraction = 1.0e-3;
// The bottom of the pressure ladder is never above this relative pressure P / P0.
constexpr double ladderBottomHighestRelativePressure = 1.0e-3;
constexpr double ladderSpacing = 5.0;
constexpr std::size_t minimumNumberOfPressures = 8;
constexpr std::size_t maximumNumberOfPressures = 32;
constexpr std::size_t reweightingPressurePointsPerDecade = 12;
constexpr std::size_t minimumNumberOfTMMCReweightingPressures = 100;
constexpr std::size_t numberOfWHAMReweightingPressures = 400;

// The scouts and the Widom insertions had fixed seeds. Every run of a framework then started from the same range,
// pressures and bias, whatever its 'RandomSeed', and a run with another seed did not test these. Mix the seed of the
// run with the purpose, as for the walkers: stream 0 is the Henry coefficient, the others are the scouts.
std::size_t setupSeed(std::uint64_t runSeed, std::uint64_t stream, bool denseStart = false)
{
  // seed_seq consumes 32-bit words. Keep both halves of the seed.
  std::seed_seq sequence{runSeed, runSeed >> 32, stream, std::uint64_t{denseStart}};
  std::array<std::uint32_t, 2> words;
  sequence.generate(words.begin(), words.end());
  return static_cast<std::size_t>((std::uint64_t{words[1]} << 32) | words[0]);
}

double henryCoefficientPerCell(System& system, double temperature, double cells, std::uint64_t runSeed)
{
  // The Widom insertions sample exp(-beta dU) at the system's own beta, and K_H is an infinite-dilution
  // property of the empty host: pin the system to the temperature K_H is asked at and remove the guests the
  // input created (CreateNumberOfMolecules), which would otherwise be inserted against.
  pinSystemTemperature(system, temperature);
  removeSwappableIntegerMolecules(system);

  RandomNumber rng(setupSeed(runSeed, 0));
  system.forceField.initializeAutomaticCutOff(system.simulationBox);
  system.forceField.initializeEwaldParameters(system.simulationBox);
  std::ostringstream discard;
  system.createExternalFieldInterpolationGrid(discard, 0);
  system.createFrameworkInterpolationGrids(discard);
  system.precomputeTotalRigidEnergy();
  system.runningEnergies = system.computeTotalEnergies();

  double sum = 0.0;
  for (std::size_t insertion = 0uz; insertion < nitrogenBETHenryInsertions; ++insertion)
  {
    // the adsorbate, not component 0: a framework with extra-framework cations lists them first
    sum += MC_Moves::WidomMove(rng, system, system.tmmcComponent());
  }
  const double averageRosenbluthWeight = sum / static_cast<double>(nitrogenBETHenryInsertions);

  return averageRosenbluthWeight * Units::AvogadroConstant * system.simulationBox.volume * Units::LengthUnit *
         Units::LengthUnit * Units::LengthUnit / (Units::MolarGasConstant * temperature * cells);
}

std::vector<double> pressureLadder(double lowestPressure, double highestPressure, std::size_t maximumThreads)
{
  const double logMin = std::log(lowestPressure);
  const double logMax = std::log(highestPressure);
  const std::size_t physicalRungs =
      std::clamp(static_cast<std::size_t>(std::ceil((logMax - logMin) / std::log(ladderSpacing))) + 1uz,
                 minimumNumberOfPressures, maximumNumberOfPressures);
  const std::size_t rungs =
      maximumThreads >= minimumNumberOfPressures
          ? std::clamp(maximumThreads, minimumNumberOfPressures, maximumNumberOfPressures)
          : physicalRungs;

  std::vector<double> pressures(rungs);
  for (std::size_t i = 0; i < rungs; ++i)
  {
    const double t = static_cast<double>(i) / static_cast<double>(rungs - 1);
    pressures[i] = std::exp(logMin + t * (logMax - logMin));
  }
  pressures.back() = highestPressure;
  return pressures;
}
}  // namespace

NitrogenBETPressurePlan planNitrogenBETPressures(System system, double temperature, std::uint64_t runSeed,
                                                 std::size_t numberOfThreads)
{
  if (!system.framework.has_value())
  {
    throw std::runtime_error(
        "[ComputeBET]: automatic pressure placement needs a framework (unit-cell volume for the "
        "Gurvich packing and a host for the Henry coefficient)\n");
  }
  if (system.components.empty())
  {
    throw std::runtime_error("[ComputeBET]: automatic pressure placement needs an adsorbate component\n");
  }

  const BETProbeProperties probe = requireBETProbeProperties(system.components[system.tmmcComponent()]);

  const int3 numberOfUnitCells = system.framework->numberOfUnitCells;
  const double cells =
      static_cast<double>(numberOfUnitCells.x * numberOfUnitCells.y * numberOfUnitCells.z);
  const double unitCellVolume = system.simulationBox.volume / cells;

  std::print("  Computing Henry coefficient ({} Widom insertions) for BET pressure placement...\n",
             nitrogenBETHenryInsertions);
  std::cout << std::flush;

  NitrogenBETPressurePlan plan;
  plan.probe = probe;
  plan.packingCapacity = unitCellVolume / probe.liquidVolume;
  plan.henryCoefficientPerCell = henryCoefficientPerCell(system, temperature, cells, runSeed);
  plan.highestPressure = probe.saturationPressure;
  // The bottom of the ladder is at most 1 Pa, and always below P0: the ceiling of 1 Pa is that of nitrogen and
  // argon at their boiling points (a relative pressure of 1e-5). A probe with a P0 of that size or below (a
  // 'SaturationPressure' is any positive number) had its ladder start at or above saturation: an inverted span,
  // sampling above P0, and a negative number of decades cast to a count below.
  const double highestLadderBottom = std::min(1.0, ladderBottomHighestRelativePressure * probe.saturationPressure);
  plan.lowestPressure = highestLadderBottom;
  if (plan.henryCoefficientPerCell > 0.0)
  {
    plan.lowestPressure =
        std::min(highestLadderBottom, ladderBottomFillFraction * plan.packingCapacity / plan.henryCoefficientPerCell);
  }

  double samplingHighest = std::max(plan.highestPressure, plan.lowestPressure * ladderSpacing);
  plan.samplingPressures = pressureLadder(plan.lowestPressure, samplingHighest, numberOfThreads);
  plan.whamReweightingNumberOfPressures = numberOfWHAMReweightingPressures;
  const double reweightingDecades = std::log10(plan.highestPressure / plan.lowestPressure);
  plan.tmmcReweightingNumberOfPressures = std::max(
      minimumNumberOfTMMCReweightingPressures,
      static_cast<std::size_t>(reweightingPressurePointsPerDecade * std::ceil(std::max(reweightingDecades, 0.0))));

  std::print("  Henry coefficient {:.4e} molecules/cell/Pa, pressures {:.4g} -- {:.4g} Pa\n",
             plan.henryCoefficientPerCell, plan.lowestPressure, plan.highestPressure);
  std::cout << std::flush;
  return plan;
}

void writeNitrogenBETPressurePlan(std::ostream& stream, const NitrogenBETPressurePlan& plan)
{
  std::print(stream, "BET pressure placement\n");
  std::print(stream, "    Henry coefficient:                     {:.6e} [molecules/cell/Pa] ({} Widom insertions)\n",
             plan.henryCoefficientPerCell, nitrogenBETHenryInsertions);
  std::print(stream, "    Cross-section σ:                       {:.2f} [Å²]\n", plan.probe.crossSection);
  std::print(stream, "    Liquid volume v_L:                     {:.2f} [Å³/molecule]\n", plan.probe.liquidVolume);
  std::print(stream, "    Saturation pressure P0:                {:.5e} [Pa]\n", plan.probe.saturationPressure);
  std::print(stream, "    Gurvich packing n_L:                   {:.4f} [molecules / cell]\n", plan.packingCapacity);
  std::print(stream, "    Pressure span:                         {:.5e} - {:.5e} [Pa]\n", plan.lowestPressure,
             plan.highestPressure);
  std::print(stream,
             "    (bottom is min(1 Pa, {:g} of packing / K_H); top is P0. A fixed 1 Pa bottom\n"
             "     puts every replica on the saturated plateau of a strongly binding framework.)\n"
             "    WHAM then scouts occupancy at Langmuir θ = 0.1, 0.5, 0.9, fits Langmuir vs\n"
             "     Langmuir–Freundlich vs Toth, and places rungs at equal Fisher overlap on a\n"
             "     log-spaced skeleton (a point at least every {:g}× equal-log steps, at most\n"
             "     {} extras per interval).\n\n",
             ladderBottomFillFraction, nitrogenBETMaxLogSpacingMultiplier, nitrogenBETMaxGradientExtrasPerInterval);
}

std::optional<double> locateEqualWeightPoint(double lower, double upper, std::size_t numberOfScanPoints,
                                             const std::function<MacrostateScanPoint(double)>& evaluate)
{
  if (numberOfScanPoints < 2uz || !(upper > lower)) return std::nullopt;

  std::vector<double> x(numberOfScanPoints);
  std::vector<MacrostateScanPoint> points;
  points.reserve(numberOfScanPoints);
  for (std::size_t i = 0; i < numberOfScanPoints; ++i)
  {
    x[i] = lower + static_cast<double>(i) * (upper - lower) / static_cast<double>(numberOfScanPoints - 1uz);
    points.push_back(evaluate(x[i]));
  }

  // two successive bimodal points with the liquid taking over between them
  std::optional<std::size_t> bracket;
  for (std::size_t i = 0; i + 1uz < numberOfScanPoints && !bracket.has_value(); ++i)
  {
    const std::optional<double>& left = points[i].weightDifference;
    const std::optional<double>& right = points[i + 1uz].weightDifference;
    if (left.has_value() && right.has_value() && left.value() < 0.0 && right.value() >= 0.0) bracket = i;
  }
  // otherwise the largest rise of <N> between two successive points that can have the transition between them
  if (!bracket.has_value())
  {
    double largestRise = 0.0;
    for (std::size_t i = 0; i + 1uz < numberOfScanPoints; ++i)
    {
      const std::optional<double>& left = points[i].weightDifference;
      const std::optional<double>& right = points[i + 1uz].weightDifference;
      if (left.has_value() && left.value() >= 0.0) continue;  // already liquid
      if (right.has_value() && right.value() < 0.0) continue;  // still vapor
      const double rise = points[i + 1uz].meanMolecules - points[i].meanMolecules;
      if (rise > largestRise)
      {
        largestRise = rise;
        bracket = i;
      }
    }
  }
  if (!bracket.has_value()) return std::nullopt;

  double lowerX = x[bracket.value()];
  double upperX = x[bracket.value() + 1uz];
  const double middleMolecules =
      0.5 * (points[bracket.value()].meanMolecules + points[bracket.value() + 1uz].meanMolecules);
  for (std::size_t iteration = 0; iteration < 100uz; ++iteration)
  {
    const double midpoint = 0.5 * (lowerX + upperX);
    const MacrostateScanPoint point = evaluate(midpoint);
    // The point of equal weights itself: returned as it is. The bracket was moved to it first and the middle of
    // the new bracket returned, a quarter of the old bracket away from the point just found. With an even number
    // of scan points on a range that is symmetric about the root, the first midpoint is the root, and what came
    // back was a quarter of a scan step off it, which can lie outside a narrow window of two phases.
    if (point.weightDifference.has_value() && std::abs(point.weightDifference.value()) < 1e-10) return midpoint;
    const bool liquidSide = point.weightDifference.has_value() ? point.weightDifference.value() >= 0.0
                                                               : point.meanMolecules >= middleMolecules;
    if (liquidSide)
    {
      upperX = midpoint;
    }
    else
    {
      lowerX = midpoint;
    }
    if (upperX - lowerX < 1e-13) break;
  }
  return 0.5 * (lowerX + upperX);
}

std::optional<std::pair<std::size_t, double>> findMacrostatePhaseSplit(std::span<const double> logProbability,
                                                                      double logZeroThreshold,
                                                                      double bimodalDepthThreshold)
{
  const std::size_t size = logProbability.size();
  if (size < 3uz) return std::nullopt;
  auto sampled = [&](std::size_t n) { return logProbability[n] > logZeroThreshold; };
  if (std::none_of(logProbability.begin(), logProbability.end(),
                   [&](double value) { return value > logZeroThreshold; }))
  {
    return std::nullopt;
  }

  // the nearest sampled value to the left of each N and to the right of it, carried along in two passes
  constexpr double none = 1e300;
  std::vector<double> fromLeft(size, none), fromRight(size, none);
  double carried = none;
  for (std::size_t n = 0; n < size; ++n)
  {
    if (sampled(n)) carried = logProbability[n];
    fromLeft[n] = carried;
  }
  carried = none;
  for (std::size_t n = size; n-- > 0uz;)
  {
    if (sampled(n)) carried = logProbability[n];
    fromRight[n] = carried;
  }
  std::vector<double> filled(size);
  for (std::size_t n = 0; n < size; ++n)
  {
    filled[n] = sampled(n) ? logProbability[n] : std::min(fromLeft[n], fromRight[n]);
  }

  std::vector<double> prefixMaximum(size), suffixMaximum(size);
  prefixMaximum[0] = filled[0];
  for (std::size_t n = 1; n < size; ++n) prefixMaximum[n] = std::max(prefixMaximum[n - 1], filled[n]);
  suffixMaximum[size - 1] = filled[size - 1];
  for (std::size_t n = size - 1; n > 0; --n) suffixMaximum[n - 1] = std::max(suffixMaximum[n], filled[n - 1]);

  std::size_t bestCut = 0uz;
  double bestDepth = -1e300;
  for (std::size_t cut = 1; cut + 1 < size; ++cut)
  {
    const double depth = std::min(prefixMaximum[cut - 1], suffixMaximum[cut + 1]) - filled[cut];
    if (depth > bestDepth)
    {
      bestDepth = depth;
      bestCut = cut;
    }
  }
  if (bestCut == 0uz || bestDepth < bimodalDepthThreshold) return std::nullopt;
  return std::make_pair(bestCut, bestDepth);
}

void pinSystemTemperature(System& system, double temperature)
{
  if (system.temperature == temperature && system.forceField.temperature == temperature)
  {
    return;
  }
  system.temperature = temperature;
  system.beta = 1.0 / (Units::KB * temperature);
  if (system.forceField.temperature != temperature)
  {
    system.forceField.temperature = temperature;
    system.forceField.preComputeDerivedParameters();
    system.forceField.preComputePotentialShift();
    system.forceField.preComputeTailCorrection();
  }
  for (Component& component : system.components) component.updateLnPartitionFunction(temperature);
  Preparation::prepareConformations(system);
}

void removeSwappableIntegerMolecules(System& system)
{
  for (std::size_t componentId = 0; componentId < system.components.size(); ++componentId)
  {
    if (!system.components[componentId].swappable) continue;
    // integer molecules follow the fractional ones of a component: remove from the back
    while (system.numberOfIntegerMoleculesPerComponent[componentId] > 0uz)
    {
      const std::size_t last = system.numberOfMoleculesPerComponent[componentId] - 1uz;
      system.deleteMolecule(componentId, last, system.spanOfMolecule(componentId, last));
    }
  }
}

void pinSystemPengRobinsonPressure(System& system, double pressurePa, bool vaporRoot)
{
  const double T = system.temperature;
  system.input_pressure = pressurePa;
  system.pressure = pressurePa / Units::PressureConversionFactor;
  system.input_pressureTensorDiagonal = double3(pressurePa, pressurePa, pressurePa);
  system.pressureTensorDiagonal = double3(system.pressure, system.pressure, system.pressure);
  for (Component& component : system.components)
  {
    // A 'FugacityCoefficient' given in the input is kept (an explicit ideal gas, say), as the
    // parallel-tempering driver keeps it. Every other one is computed again at this state point, that of a
    // component without critical constants included: on its own it is an ideal gas with a coefficient of one
    // whatever the pressure, but next to a component that has the constants the equation of state gives it the
    // coefficient of the mixture, and kept, that was the one of the pressure the system was made with.
    if (component.fugacityCoefficientGiven) continue;
    component.fugacityCoefficient = std::nullopt;
  }
  system.equationOfState =
      EquationOfState(EquationOfState::Type::PengRobinson, EquationOfState::MixingRules::VanDerWaals, T, pressurePa,
                      system.simulationBox, system.heliumVoidFraction, system.components, vaporRoot);
}

namespace
{
struct MonotonePCHIP
{
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> d;

  double operator()(double query) const
  {
    if (query <= x.front())
    {
      return y.front();
    }
    if (query >= x.back())
    {
      return y.back();
    }
    const auto upper = std::ranges::upper_bound(x, query);
    const std::size_t i = static_cast<std::size_t>(std::distance(x.begin(), upper) - 1);
    const double h = x[i + 1] - x[i];
    const double t = (query - x[i]) / h;
    const double t2 = t * t;
    const double t3 = t2 * t;
    const double h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
    const double h10 = t3 - 2.0 * t2 + t;
    const double h01 = -2.0 * t3 + 3.0 * t2;
    const double h11 = t3 - t2;
    return h00 * y[i] + h10 * h * d[i] + h01 * y[i + 1] + h11 * h * d[i + 1];
  }

  double invert(double target) const
  {
    const double loY = y.front();
    const double hiY = y.back();
    if (target <= loY)
    {
      return x.front();
    }
    if (target >= hiY)
    {
      return x.back();
    }
    double lo = x.front();
    double hi = x.back();
    for (std::size_t iteration = 0; iteration < 80uz; ++iteration)
    {
      const double mid = 0.5 * (lo + hi);
      if ((*this)(mid) < target)
      {
        lo = mid;
      }
      else
      {
        hi = mid;
      }
    }
    return 0.5 * (lo + hi);
  }
};

MonotonePCHIP makeMonotonePCHIP(std::vector<double> x, std::vector<double> y)
{
  const std::size_t n = x.size();
  std::vector<double> d(n, 0.0);
  if (n == 2uz)
  {
    const double slope = (y[1] - y[0]) / (x[1] - x[0]);
    d[0] = slope;
    d[1] = slope;
    return {std::move(x), std::move(y), std::move(d)};
  }

  std::vector<double> h(n - 1uz);
  std::vector<double> delta(n - 1uz);
  for (std::size_t i = 0; i + 1 < n; ++i)
  {
    h[i] = x[i + 1] - x[i];
    delta[i] = (y[i + 1] - y[i]) / h[i];
  }

  for (std::size_t i = 1; i + 1 < n; ++i)
  {
    if (delta[i - 1] * delta[i] <= 0.0)
    {
      d[i] = 0.0;
    }
    else
    {
      const double w1 = 2.0 * h[i] + h[i - 1];
      const double w2 = h[i] + 2.0 * h[i - 1];
      d[i] = (w1 + w2) / (w1 / delta[i - 1] + w2 / delta[i]);
    }
  }

  d[0] = ((2.0 * h[0] + h[1]) * delta[0] - h[0] * delta[1]) / (h[0] + h[1]);
  if (d[0] * delta[0] <= 0.0)
  {
    d[0] = 0.0;
  }
  else if (delta[0] * delta[1] < 0.0 && std::abs(d[0]) > std::abs(3.0 * delta[0]))
  {
    d[0] = 3.0 * delta[0];
  }

  d[n - 1] = ((2.0 * h[n - 2] + h[n - 3]) * delta[n - 2] - h[n - 2] * delta[n - 3]) / (h[n - 2] + h[n - 3]);
  if (d[n - 1] * delta[n - 2] <= 0.0)
  {
    d[n - 1] = 0.0;
  }
  else if (delta[n - 2] * delta[n - 3] < 0.0 && std::abs(d[n - 1]) > std::abs(3.0 * delta[n - 2]))
  {
    d[n - 1] = 3.0 * delta[n - 2];
  }

  return {std::move(x), std::move(y), std::move(d)};
}
}  // namespace

std::vector<double> placePressuresByEqualOccupancy(std::span<const double> pressures,
                                                   std::span<const double> occupancies)
{
  if (pressures.size() < 2uz || occupancies.size() != pressures.size())
  {
    return {pressures.begin(), pressures.end()};
  }

  std::vector<double> logP(pressures.size());
  std::vector<double> n(occupancies.begin(), occupancies.end());
  for (std::size_t i = 0; i < pressures.size(); ++i)
  {
    if (!(pressures[i] > 0.0))
    {
      return {pressures.begin(), pressures.end()};
    }
    logP[i] = std::log(pressures[i]);
    if (i > 0uz)
    {
      n[i] = std::max(n[i], n[i - 1]);
      if (!(logP[i] > logP[i - 1]))
      {
        return {pressures.begin(), pressures.end()};
      }
    }
  }

  const double nMin = n.front();
  const double nMax = n.back();
  if (!(nMax > nMin + 1.0e-12))
  {
    return {pressures.begin(), pressures.end()};
  }

  const MonotonePCHIP spline = makeMonotonePCHIP(logP, n);
  std::vector<double> placed(pressures.size());
  const std::size_t last = pressures.size() - 1uz;
  placed.front() = pressures.front();
  placed.back() = pressures.back();
  for (std::size_t k = 1; k < last; ++k)
  {
    const double nTarget = nMin + static_cast<double>(k) / static_cast<double>(last) * (nMax - nMin);
    placed[k] = std::exp(spline.invert(nTarget));
  }
  return placed;
}

double langmuirPressureAtCoverage(double coverage, double affinity)
{
  if (!(affinity > 0.0) || !(coverage > 0.0) || !(coverage < 1.0))
  {
    return 0.0;
  }
  return (coverage / (1.0 - coverage)) / affinity;
}

namespace
{
constexpr double sipsCoverageLow = 0.05;
constexpr double sipsCoverageHigh = 0.95;
constexpr double nSatScanFactor = 1.2;
constexpr std::size_t nSatScanSteps = 25;
constexpr double langmuirExponentTolerance = 0.15;
constexpr double hillRelativeTolerance = 0.4;
constexpr double tothLangmuirExponentLow = 0.85;
constexpr double tothLangmuirExponentHigh = 1.15;
constexpr std::size_t tothFisherTableSize = 1024;

std::vector<double> logSpacedPressures(double lo, double hi, std::size_t count)
{
  std::vector<double> pressures(count);
  const double logMin = std::log(lo);
  const double logMax = std::log(hi);
  for (std::size_t i = 0; i < count; ++i)
  {
    const double t = static_cast<double>(i) / static_cast<double>(count - 1);
    pressures[i] = std::exp(logMin + t * (logMax - logMin));
  }
  pressures.front() = lo;
  pressures.back() = hi;
  return pressures;
}

double sipsCoverage(double pressure, double affinity, double exponent)
{
  // (an argument that is no number is read off its bits: under -ffast-math it is not known to fail 'x > 0', and
  // went on to the finite test below, which gave a coverage of one for it)
  if (isNotANumber(pressure) || isNotANumber(affinity) || isNotANumber(exponent) || !(pressure > 0.0) ||
      !(affinity > 0.0) || !(exponent > 0.0))
  {
    return 0.0;
  }
  const double x = std::pow(affinity * pressure, exponent);
  // (the finite test reads the bits: under -ffast-math a NaN is not known to fail the bound)
  if (!isFiniteValue(x) || !(x < 1.0e300))
  {
    return 1.0;
  }
  return x / (1.0 + x);
}

double tothCoverage(double pressure, double affinity, double exponent)
{
  // (an argument that is no number is read off its bits, as in 'sipsCoverage')
  if (isNotANumber(pressure) || isNotANumber(affinity) || isNotANumber(exponent) || !(pressure > 0.0) ||
      !(affinity > 0.0) || !(exponent > 0.0))
  {
    return 0.0;
  }
  // (the finite tests read the bits, as in 'sipsCoverage': under -ffast-math a NaN or an infinity is not known to
  // fail a bound, and the product of an affinity and a pressure beyond the range of a double is an infinity)
  const double x = affinity * pressure;
  if (!isFiniteValue(x))
  {
    return 1.0;
  }
  const double xt = std::pow(x, exponent);
  if (!isFiniteValue(xt) || !(xt < 1.0e300))
  {
    return 1.0;
  }
  const double denominator = std::pow(1.0 + xt, 1.0 / exponent);
  if (isFiniteValue(denominator))
  {
    return x / denominator;
  }
  // The denominator is x (1 + x^-t)^(1/t): for a small exponent it is beyond the range of a double while x is
  // not, and the quotient, x over an infinity, was nought. Next to the largest numbers that is a coverage near
  // one given as none (t = 0.01 and x = 1.7e308: 0.92). (A build that is free to multiply by the reciprocal of
  // the power instead gave that one, and nought once the reciprocal was below the range: 2e-49 for t = 0.002
  // and x = 1e300. The quotient is therefore taken of a denominator that was looked at.) With x taken out of
  // both, the denominator is beyond the range only where the coverage is nought to every digit; below x = 1 it
  // is at most 2^(1/t), where the quotient is nought as well.
  if (x >= 1.0)
  {
    const double reduced = std::pow(1.0 + std::pow(x, -exponent), 1.0 / exponent);
    return isFiniteValue(reduced) ? 1.0 / reduced : 0.0;
  }
  return 0.0;
}

double modelCoverage(const NitrogenBETPreIsothermFit& fit, double pressure)
{
  switch (fit.model)
  {
    case NitrogenBETIsothermModel::Toth:
      return tothCoverage(pressure, fit.affinity, fit.exponent);
    case NitrogenBETIsothermModel::LangmuirFreundlich:
      return sipsCoverage(pressure, fit.affinity, fit.exponent);
    case NitrogenBETIsothermModel::Langmuir:
      return sipsCoverage(pressure, fit.affinity, 1.0);
  }
  return sipsCoverage(pressure, fit.affinity, 1.0);
}

double sipsPressureFromCoverage(double coverage, double affinity, double exponent)
{
  const double theta = std::min(std::max(coverage, 1.0e-15), 1.0 - 1.0e-15);
  return std::pow(theta / (1.0 - theta), 1.0 / exponent) / affinity;
}

double tothPressureFromCoverage(double coverage, double affinity, double exponent)
{
  const double theta = std::min(std::max(coverage, 1.0e-15), 1.0 - 1.0e-15);
  const double thetaT = std::pow(theta, exponent);
  if (!(1.0 - thetaT > 0.0))
  {
    return 0.0;
  }
  return std::pow(thetaT / (1.0 - thetaT), 1.0 / exponent) / affinity;
}

double modelPressureFromCoverage(const NitrogenBETPreIsothermFit& fit, double coverage)
{
  switch (fit.model)
  {
    case NitrogenBETIsothermModel::Toth:
      return tothPressureFromCoverage(coverage, fit.affinity, fit.exponent);
    case NitrogenBETIsothermModel::LangmuirFreundlich:
      return sipsPressureFromCoverage(coverage, fit.affinity, fit.exponent);
    case NitrogenBETIsothermModel::Langmuir:
      return sipsPressureFromCoverage(coverage, fit.affinity, 1.0);
  }
  return sipsPressureFromCoverage(coverage, fit.affinity, 1.0);
}

double sipsFisherCoordinate(double coverage)
{
  const double theta = std::min(std::max(coverage, 0.0), 1.0);
  return std::asin(std::sqrt(theta));
}

struct FisherTable
{
  std::vector<double> coverage{};
  std::vector<double> coordinate{};
};

FisherTable makeTothFisherTable(double thetaLo, double thetaHi, double exponent)
{
  FisherTable table;
  const double lo = std::min(std::max(thetaLo, 1.0e-12), 1.0 - 1.0e-12);
  const double hi = std::min(std::max(thetaHi, lo + 1.0e-12), 1.0 - 1.0e-12);
  table.coverage.resize(tothFisherTableSize);
  table.coordinate.resize(tothFisherTableSize);
  table.coverage.front() = lo;
  table.coordinate.front() = 0.0;
  // The integrand 1 / sqrt(theta (1 - theta^t)) goes as theta^(-1/2) at low coverage: on a grid uniform in theta
  // the first trapezoid, from a theta_lo of 1e-8 to 1e-3, was step / (2 sqrt(theta_lo)), hundreds against the pi
  // of the whole interval, and decades of pressure fell into that one interval of the table. With
  // theta = sin^2(u) the integral is that of 2 sqrt((1 - theta) / (1 - theta^t)) du, which is bounded (2 for
  // t = 1, and 2 / sqrt(t) at theta = 1).
  auto transformedIntegrand = [&](double u)
  {
    const double sine = std::sin(u);
    const double cosine = std::cos(u);
    const double complement = -std::expm1(exponent * std::log(sine * sine));  // 1 - theta^t
    if (!(complement > 0.0) || !(cosine > 0.0))
    {
      return 2.0 / std::sqrt(exponent);
    }
    return 2.0 * cosine / std::sqrt(complement);
  };
  const double uLo = std::asin(std::sqrt(lo));
  const double uHi = std::asin(std::sqrt(hi));
  const double step = (uHi - uLo) / static_cast<double>(tothFisherTableSize - 1);
  for (std::size_t i = 1; i < tothFisherTableSize; ++i)
  {
    const double previous = uLo + static_cast<double>(i - 1) * step;
    const double current = uLo + static_cast<double>(i) * step;
    const double sine = std::sin(current);
    table.coverage[i] = (i + 1 == tothFisherTableSize) ? hi : std::max(table.coverage[i - 1], sine * sine);
    table.coordinate[i] = table.coordinate[i - 1] +
                          0.5 * (transformedIntegrand(previous) + transformedIntegrand(current)) * step;
  }
  return table;
}

double interpolateMonotone(const std::vector<double>& x, const std::vector<double>& y, double query)
{
  if (query <= x.front())
  {
    return y.front();
  }
  if (query >= x.back())
  {
    return y.back();
  }
  const auto upper = std::ranges::upper_bound(x, query);
  const std::size_t i = static_cast<std::size_t>(std::distance(x.begin(), upper));
  const double t = (query - x[i - 1]) / (x[i] - x[i - 1]);
  return y[i - 1] + t * (y[i] - y[i - 1]);
}

struct LinearSipsFit
{
  double exponent{1.0};
  double intercept{0.0};
  double rSquared{0.0};
  double residualSum{0.0};
  double slopeError{0.0};
  std::size_t numberOfPoints{0};
};

LinearSipsFit fitLinearSips(std::span<const SimulatedIsothermPoint> probes, double nSat, double forcedExponent)
{
  LinearSipsFit fit;
  std::vector<double> x;
  std::vector<double> y;
  x.reserve(probes.size());
  y.reserve(probes.size());
  for (const SimulatedIsothermPoint& point : probes)
  {
    if (!(point.pressure > 0.0) || !(point.moleculesPerCell > sipsCoverageLow * nSat) ||
        !(point.moleculesPerCell < sipsCoverageHigh * nSat))
    {
      continue;
    }
    x.push_back(std::log(point.pressure));
    y.push_back(std::log(point.moleculesPerCell / (nSat - point.moleculesPerCell)));
  }
  fit.numberOfPoints = x.size();
  if (fit.numberOfPoints < 2uz)
  {
    return fit;
  }

  double sumX = 0.0;
  double sumY = 0.0;
  double sumXX = 0.0;
  double sumXY = 0.0;
  for (std::size_t i = 0; i < x.size(); ++i)
  {
    sumX += x[i];
    sumY += y[i];
    sumXX += x[i] * x[i];
    sumXY += x[i] * y[i];
  }
  const double n = static_cast<double>(x.size());
  const double det = n * sumXX - sumX * sumX;
  // When all the points are at one pressure the determinant is nought, and what is computed is what the rounding
  // of its two terms leaves, each of the size of n sum(x^2). The first carries n + 1 roundings of half an
  // epsilon (the squares, their sum, the product with n) and the second 2 n - 1 (the sum, which enters twice, and
  // the square; (sum |x|)^2 is at most n sum(x^2)): together 3 n / 2 epsilon of n sum(x^2). 2 n is taken, which
  // covers the terms of second order. A determinant within that bound is nought as far as the arithmetic can
  // tell. The fixed bound alone caught two probes at one pressure, whose two terms come out equal, and not
  // three: those left a remainder of the order of 1e-13 at 1e5 Pa, and the slope was one such remainder over
  // another, with an r^2 below nought.
  // (The sum of the squares goes into the bound through a volatile copy. Used directly, its product with n is
  // shared with the determinant, which changes the product that the compiler fuses into the difference there,
  // and with it the last digits of every fit.)
  volatile double sumOfSquares = sumXX;
  const double detRounding = 2.0 * n * std::numeric_limits<double>::epsilon() * (n * sumOfSquares);
  if (forcedExponent > 0.0)
  {
    fit.exponent = forcedExponent;
    fit.intercept = (sumY - fit.exponent * sumX) / n;
  }
  else if (std::abs(det) < 1.0e-18 || std::abs(det) <= detRounding)
  {
    // No line through points at one pressure: not fitted, and said so as below. With the count of the points
    // left in place the caller took the untouched result (m = 1, r^2 = 0) for a fit: the scan over n_sat kept
    // it as its best, and the fit at the given n_sat, which is there for a scan without a fit, was not tried.
    fit.numberOfPoints = 0;
    return fit;
  }
  else
  {
    fit.exponent = (n * sumXY - sumX * sumY) / det;
    fit.intercept = (sumY * sumXX - sumX * sumXY) / det;
  }
  // bounds rather than std::isfinite, which the fast-math build compiles away (an overflow to infinity compares
  // greater than any bound at run time)
  if (!isFiniteValue(fit.exponent) || !isFiniteValue(fit.intercept) ||
      !(std::abs(fit.exponent) < 1.0e300 && std::abs(fit.intercept) < 1.0e300))
  {
    fit.numberOfPoints = 0;
    return fit;
  }

  double ssRes = 0.0;
  double ssTot = 0.0;
  const double meanY = sumY / n;
  for (std::size_t i = 0; i < x.size(); ++i)
  {
    const double predicted = fit.exponent * x[i] + fit.intercept;
    ssRes += (y[i] - predicted) * (y[i] - predicted);
    ssTot += (y[i] - meanY) * (y[i] - meanY);
  }
  fit.residualSum = ssRes;
  fit.rSquared = (ssTot > 0.0) ? 1.0 - ssRes / ssTot : 1.0;
  if (forcedExponent <= 0.0 && x.size() > 2uz && det > 0.0)
  {
    const double mse = ssRes / static_cast<double>(x.size() - 2uz);
    const double sxx = sumXX - sumX * sumX / n;
    if (sxx > 0.0)
    {
      fit.slopeError = std::sqrt(mse / sxx);
    }
  }
  return fit;
}

double tothLoadingSumOfSquares(std::span<const SimulatedIsothermPoint> probes, double nSat, double affinity,
                               double exponent)
{
  double ss = 0.0;
  for (const SimulatedIsothermPoint& point : probes)
  {
    if (!(point.pressure > 0.0))
    {
      continue;
    }
    const double predicted = nSat * tothCoverage(point.pressure, affinity, exponent);
    const double residual = predicted - point.moleculesPerCell;
    ss += residual * residual;
  }
  return ss;
}

double fitTothExponent(std::span<const SimulatedIsothermPoint> probes, double nSat, double affinity)
{
  double bestT = 1.0;
  double bestSS = tothLoadingSumOfSquares(probes, nSat, affinity, 1.0);
  for (int i = 4; i <= 40; ++i)
  {
    const double t = 0.05 * static_cast<double>(i);
    const double ss = tothLoadingSumOfSquares(probes, nSat, affinity, t);
    if (ss < bestSS)
    {
      bestSS = ss;
      bestT = t;
    }
  }
  double lo = std::max(0.15, bestT - 0.05);
  double hi = std::min(2.0, bestT + 0.05);
  for (std::size_t refine = 0; refine < 20uz; ++refine)
  {
    const double left = lo + (hi - lo) / 3.0;
    const double right = hi - (hi - lo) / 3.0;
    if (tothLoadingSumOfSquares(probes, nSat, affinity, left) < tothLoadingSumOfSquares(probes, nSat, affinity, right))
    {
      hi = right;
    }
    else
    {
      lo = left;
    }
  }
  return 0.5 * (lo + hi);
}

double tothRSquared(std::span<const SimulatedIsothermPoint> probes, double nSat, double affinity, double exponent)
{
  double mean = 0.0;
  std::size_t count = 0uz;
  for (const SimulatedIsothermPoint& point : probes)
  {
    if (!(point.pressure > 0.0))
    {
      continue;
    }
    mean += point.moleculesPerCell;
    ++count;
  }
  if (count < 2uz)
  {
    return 0.0;
  }
  mean /= static_cast<double>(count);
  double ssTot = 0.0;
  for (const SimulatedIsothermPoint& point : probes)
  {
    if (!(point.pressure > 0.0))
    {
      continue;
    }
    ssTot += (point.moleculesPerCell - mean) * (point.moleculesPerCell - mean);
  }
  const double ssRes = tothLoadingSumOfSquares(probes, nSat, affinity, exponent);
  return (ssTot > 0.0) ? 1.0 - ssRes / ssTot : 1.0;
}

void hillExponents(std::span<const SimulatedIsothermPoint> probes, double nSat, double& low, double& high, bool& flat)
{
  std::vector<SimulatedIsothermPoint> valid;
  for (const SimulatedIsothermPoint& point : probes)
  {
    if (point.pressure > 0.0 && point.moleculesPerCell > sipsCoverageLow * nSat &&
        point.moleculesPerCell < sipsCoverageHigh * nSat)
    {
      valid.push_back(point);
    }
  }
  std::ranges::sort(valid, {}, &SimulatedIsothermPoint::pressure);
  flat = true;
  low = 1.0;
  high = 1.0;
  if (valid.size() < 3uz)
  {
    return;
  }
  auto yOf = [&](const SimulatedIsothermPoint& point)
  { return std::log(point.moleculesPerCell / (nSat - point.moleculesPerCell)); };
  // The plot compares two slopes, and two probes at one pressure have none between them: the three probes are
  // then reported as fewer than three are, flat with slopes of one. The slope was taken all the same, a division
  // by nought, and an infinity or no number went into the slopes and into the test for flatness, which
  // -ffast-math does not define for them. (The test is on the divisor itself: the logarithms of two pressures
  // that differ in their last digit can be equal.)
  const double logStep01 = std::log(valid[1].pressure) - std::log(valid[0].pressure);
  const double logStep12 = std::log(valid[2].pressure) - std::log(valid[1].pressure);
  if (!(logStep01 > 0.0) || !(logStep12 > 0.0))
  {
    return;
  }
  const double m01 = (yOf(valid[1]) - yOf(valid[0])) / logStep01;
  const double m12 = (yOf(valid[2]) - yOf(valid[1])) / logStep12;
  low = m01;
  high = m12;
  const double scale = std::max({std::abs(m01), std::abs(m12), 0.5});
  flat = std::abs(m01 - m12) <= hillRelativeTolerance * scale;
}

bool rejectLangmuirExponent(const LinearSipsFit& sips, const LinearSipsFit& langmuir)
{
  if (sips.numberOfPoints < 2uz || !(sips.rSquared >= 0.85) || !(sips.rSquared + 1.0e-6 >= langmuir.rSquared))
  {
    return false;
  }
  const double delta = std::abs(sips.exponent - 1.0);
  if (sips.numberOfPoints == 2uz)
  {
    return delta > langmuirExponentTolerance;
  }
  if (sips.slopeError > 0.0)
  {
    return delta > langmuirExponentTolerance && delta > 2.0 * sips.slopeError;
  }
  return delta > langmuirExponentTolerance;
}
}  // namespace

void NitrogenBETPressurePlan::sizeWHAMLadder(std::size_t requested, std::size_t maximumLoading)
{
  if (requested == 1uz || !(lowestPressure > 0.0 && highestPressure > lowestPressure))
    throw std::runtime_error("[WHAM]: pressure ladder requires at least two distinct positive pressures");
  if (requested == 0uz)
  {
    // At fixed T, d<N>/d ln f = Var(N). Cauchy-Schwarz bounds the Fisher
    // length by sqrt(delta N * delta ln f). Use the pressure span as a
    // proxy and budget about two length units per interval, in groups of 8.
    const double span = std::log(highestPressure) - std::log(lowestPressure);
    const double length = std::sqrt(static_cast<double>(maximumLoading) * span);
    requested = 8uz * static_cast<std::size_t>(std::clamp(std::ceil((1.0 + 0.5 * length) / 8.0), 2.0, 8.0));
  }
  samplingPressures = logSpacedPressures(lowestPressure, highestPressure, requested);
}

NitrogenBETPreIsothermFit fitNitrogenBETPreIsotherm(double henryCoefficientPerCell, double saturationLoadingPerCell,
                                                    double gurvichLoadingPerCell,
                                                    std::span<const SimulatedIsothermPoint> probes)
{
  NitrogenBETPreIsothermFit fit;
  fit.saturationLoadingPerCell = saturationLoadingPerCell;
  if (henryCoefficientPerCell > 0.0 && saturationLoadingPerCell > 0.0)
  {
    fit.affinity = henryCoefficientPerCell / saturationLoadingPerCell;
  }
  fit.exponent = 1.0;
  fit.model = NitrogenBETIsothermModel::Langmuir;
  fit.selectionReason = "Langmuir from K_H and n_sat";

  if (!(saturationLoadingPerCell > 0.0) || probes.empty())
  {
    return fit;
  }

  double maxProbe = 0.0;
  for (const SimulatedIsothermPoint& point : probes)
  {
    maxProbe = std::max(maxProbe, point.moleculesPerCell);
  }
  const double nSatMin = std::max(saturationLoadingPerCell, maxProbe * 1.02);
  double nSatMax = nSatMin;
  if (gurvichLoadingPerCell > nSatMin)
  {
    nSatMax = std::min(nSatScanFactor * saturationLoadingPerCell, gurvichLoadingPerCell);
    nSatMax = std::max(nSatMax, nSatMin);
  }

  LinearSipsFit bestSips;
  double bestNSat = saturationLoadingPerCell;
  for (std::size_t step = 0; step <= nSatScanSteps; ++step)
  {
    const double t = static_cast<double>(step) / static_cast<double>(nSatScanSteps);
    const double nSat = nSatMin + t * (nSatMax - nSatMin);
    const LinearSipsFit candidate = fitLinearSips(probes, nSat, 0.0);
    if (candidate.numberOfPoints >= 2uz &&
        (bestSips.numberOfPoints < 2uz || candidate.rSquared > bestSips.rSquared))
    {
      bestSips = candidate;
      bestNSat = nSat;
    }
  }
  if (bestSips.numberOfPoints < 2uz)
  {
    bestSips = fitLinearSips(probes, saturationLoadingPerCell, 0.0);
    bestNSat = saturationLoadingPerCell;
  }

  const LinearSipsFit langmuirLine = fitLinearSips(probes, bestNSat, 1.0);
  fit.langmuirRSquared = langmuirLine.rSquared;
  fit.rSquared = bestSips.rSquared;
  fit.langmuirRejected = rejectLangmuirExponent(bestSips, langmuirLine);

  bool hillFlat = true;
  hillExponents(probes, bestNSat, fit.hillExponentLow, fit.hillExponentHigh, hillFlat);
  fit.hillPlotFlat = hillFlat;

  if (!hillFlat && fit.affinity > 0.0)
  {
    const double t = fitTothExponent(probes, saturationLoadingPerCell, fit.affinity);
    fit.model = NitrogenBETIsothermModel::Toth;
    fit.saturationLoadingPerCell = saturationLoadingPerCell;
    fit.exponent = t;
    fit.rSquared = tothRSquared(probes, saturationLoadingPerCell, fit.affinity, t);
    if (t >= tothLangmuirExponentLow && t <= tothLangmuirExponentHigh && !fit.langmuirRejected)
    {
      fit.model = NitrogenBETIsothermModel::Langmuir;
      fit.exponent = 1.0;
      fit.rSquared = fit.langmuirRSquared;
      fit.selectionReason = "Toth exponent consistent with Langmuir";
    }
    else
    {
      fit.selectionReason = "Hill plot not flat; Toth with b = K_H / n_sat";
    }
    return fit;
  }

  if (fit.langmuirRejected && bestSips.exponent > 0.05 && bestSips.exponent < 4.0)
  {
    fit.model = NitrogenBETIsothermModel::LangmuirFreundlich;
    fit.saturationLoadingPerCell = bestNSat;
    fit.exponent = bestSips.exponent;
    fit.affinity = std::exp(bestSips.intercept / bestSips.exponent);
    fit.selectionReason = "Linearized Langmuir–Freundlich rejected m = 1";
    return fit;
  }

  return fit;
}

std::vector<double> placePressuresByPreIsothermFisher(double lowestPressure, double highestPressure,
                                                      std::size_t numberOfRungs, const NitrogenBETPreIsothermFit& fit)
{
  if (numberOfRungs < 2uz || !(lowestPressure > 0.0) || !(highestPressure > lowestPressure))
  {
    if (numberOfRungs == 0uz)
    {
      return {};
    }
    if (numberOfRungs == 1uz)
    {
      return {lowestPressure};
    }
    return logSpacedPressures(std::max(lowestPressure, 1.0e-30), std::max(highestPressure, lowestPressure * 1.000001),
                              numberOfRungs);
  }

  if (!(fit.affinity > 0.0) || !(fit.saturationLoadingPerCell > 0.0) || !(fit.exponent > 0.0))
  {
    return logSpacedPressures(lowestPressure, highestPressure, numberOfRungs);
  }

  const double thetaLo = modelCoverage(fit, lowestPressure);
  const double thetaHi = modelCoverage(fit, highestPressure);
  if (!(thetaHi > thetaLo + 1.0e-12))
  {
    return logSpacedPressures(lowestPressure, highestPressure, numberOfRungs);
  }

  FisherTable tothTable;
  const bool useToth = fit.model == NitrogenBETIsothermModel::Toth;
  if (useToth)
  {
    tothTable = makeTothFisherTable(thetaLo, thetaHi, fit.exponent);
  }

  auto fisherOfCoverage = [&](double theta)
  {
    if (useToth)
    {
      return interpolateMonotone(tothTable.coverage, tothTable.coordinate, theta);
    }
    return sipsFisherCoordinate(theta);
  };
  auto coverageOfFisher = [&](double coordinate)
  {
    if (useToth)
    {
      return interpolateMonotone(tothTable.coordinate, tothTable.coverage, coordinate);
    }
    const double chi = std::min(std::max(coordinate, 0.0), 0.5 * std::numbers::pi);
    return std::sin(chi) * std::sin(chi);
  };
  auto fisherOfPressure = [&](double pressure) { return fisherOfCoverage(modelCoverage(fit, pressure)); };
  auto invertFisher = [&](double coordinate)
  {
    const double theta = coverageOfFisher(coordinate);
    double pressure = modelPressureFromCoverage(fit, theta);
    // the inverse overflows to infinity close to saturation (and the Toth inverse returns 0 when 1 - theta^t
    // rounds to zero); a bound, as std::isfinite is compiled away. A failure near theta = 1 lies at the top of
    // the interval, one near theta = 0 at the bottom.
    if (!isFiniteValue(pressure) || !(pressure > 0.0 && pressure < 1.0e300))
    {
      pressure = (theta > 0.5) ? highestPressure : lowestPressure;
    }
    return pressure;
  };

  const std::size_t last = numberOfRungs - 1uz;
  const double logRange = std::log(highestPressure / lowestPressure);
  const double maxLogGap = nitrogenBETMaxLogSpacingMultiplier * logRange / static_cast<double>(last);
  const std::size_t skeletonIntervals =
      std::max(1uz, static_cast<std::size_t>(std::ceil(logRange / maxLogGap - 1.0e-12)));
  const std::size_t nSkeleton = std::min(numberOfRungs, skeletonIntervals + 1uz);
  std::vector<double> skeleton = logSpacedPressures(lowestPressure, highestPressure, nSkeleton);

  const std::size_t nIntervals = nSkeleton - 1uz;
  std::vector<double> fisherJump(nIntervals, 0.0);
  for (std::size_t i = 0; i < nIntervals; ++i)
  {
    fisherJump[i] = fisherOfPressure(skeleton[i + 1]) - fisherOfPressure(skeleton[i]);
  }

  std::vector<std::size_t> extra(nIntervals, 0uz);
  const std::size_t extrasToPlace = numberOfRungs - nSkeleton;
  for (std::size_t placedExtra = 0; placedExtra < extrasToPlace; ++placedExtra)
  {
    std::size_t best = nIntervals;
    double bestScore = -1.0;
    for (std::size_t i = 0; i < nIntervals; ++i)
    {
      if (extra[i] >= nitrogenBETMaxGradientExtrasPerInterval)
      {
        continue;
      }
      const double score = fisherJump[i] / static_cast<double>(extra[i] + 1uz);
      if (score > bestScore)
      {
        bestScore = score;
        best = i;
      }
    }
    if (best == nIntervals)
    {
      break;
    }
    ++extra[best];
  }

  std::vector<double> placed;
  placed.reserve(numberOfRungs);
  placed.push_back(skeleton.front());
  // Whether the extra rungs of an interval lie between its two ends in strictly increasing order.
  auto strictlyOrdered = [](double lo, std::span<const double> extras, double hi)
  {
    double previous = lo;
    for (const double pressure : extras)
    {
      if (!(pressure > previous))
      {
        return false;
      }
      previous = pressure;
    }
    return hi > previous;
  };
  std::vector<double> extras;
  for (std::size_t i = 0; i < nIntervals; ++i)
  {
    const double lo = skeleton[i];
    const double hi = skeleton[i + 1];
    const std::size_t k = extra[i];
    const double fLo = fisherOfPressure(lo);
    const double fHi = fisherOfPressure(hi);
    // Equal steps of the Fisher coordinate where it rises over the interval, of the logarithm of the pressure
    // where it does not.
    const bool rises = fHi > fLo + 1.0e-12;
    extras.clear();
    for (std::size_t j = 1; j <= k; ++j)
    {
      double pressure = 0.0;
      if (rises)
      {
        const double target = fLo + static_cast<double>(j) / static_cast<double>(k + 1uz) * (fHi - fLo);
        pressure = invertFisher(target);
      }
      else
      {
        const double t = static_cast<double>(j) / static_cast<double>(k + 1uz);
        pressure = std::exp(std::log(lo) + t * std::log(hi / lo));
      }
      extras.push_back(pressure);
    }
    // The inverse is kept where it gives rungs inside the interval in increasing order, as the exact inverse of
    // a coordinate between those of the two ends does. It does not where the coordinate still rises and the
    // coverage cannot be inverted: a coverage below 1e-15 (or within 1e-15 of one) is inverted as that bound, and
    // an inverse beyond the range of a double as an end of the whole ladder. Such rungs came out past an end of
    // the interval, or on one another, and each was moved to the double next to that end: a Sips isotherm with
    // m = 3 and b = 1.15e-9 / Pa on 1e-4 to 1e5 Pa (a coverage of 1.5e-12 at the top) gave sixteen rungs of which
    // two pairs were equal and three more pairs one double apart. An interval that the inverse does not divide
    // is divided as one without a rise of the coordinate.
    if (rises && !strictlyOrdered(lo, extras, hi))
    {
      for (std::size_t j = 1; j <= k; ++j)
      {
        const double t = static_cast<double>(j) / static_cast<double>(k + 1uz);
        extras[j - 1uz] = std::exp(std::log(lo) + t * std::log(hi / lo));
      }
    }
    // (an interval of a few doubles, in which the rounding of the logarithms puts the steps on one another or on
    // an end: the doubles next above the lower end, which are in order as long as the interval holds as many as
    // it has rungs to take)
    if (!strictlyOrdered(lo, extras, hi))
    {
      double previous = lo;
      for (double& pressure : extras)
      {
        pressure = std::nextafter(previous, hi);
        previous = pressure;
      }
    }
    placed.insert(placed.end(), extras.begin(), extras.end());
    placed.push_back(hi);
  }
  while (placed.size() < numberOfRungs)
  {
    std::size_t gap = 1;
    double largestLogGap = 0.0;
    for (std::size_t i = 1; i < placed.size(); ++i)
    {
      const double logGap = std::log(placed[i] / placed[i - 1]);
      if (logGap > largestLogGap)
      {
        largestLogGap = logGap;
        gap = i;
      }
    }
    placed.insert(placed.begin() + static_cast<std::ptrdiff_t>(gap),
                  std::exp(0.5 * (std::log(placed[gap - 1]) + std::log(placed[gap]))));
  }
  return placed;
}

namespace
{
// The probability distribution of the loading as a function of the pressure, ln Pi(N; P) = ln Pi(N; P0) + N ln(P / P0).
struct LoadingDistribution
{
  std::vector<double> loadings;        // the loadings that were visited, in increasing order
  std::vector<double> logProbability;  // ln Pi(N; P0)

  std::vector<double> at(double logPressure) const
  {
    std::vector<double> p(loadings.size());
    for (std::size_t k = 0; k < p.size(); ++k) p[k] = logProbability[k] + loadings[k] * logPressure;
    const double maximum = std::ranges::max(p);
    double sum = 0.0;
    for (double& value : p) sum += value = std::exp(value - maximum);
    for (double& value : p) value /= sum;
    return p;
  }

  std::pair<double, double> meanAndVariance(std::span<const double> p, std::span<const double> values) const
  {
    double mean = 0.0, variance = 0.0;
    for (std::size_t k = 0; k < p.size(); ++k) mean += p[k] * values[k];
    for (std::size_t k = 0; k < p.size(); ++k) variance += p[k] * (values[k] - mean) * (values[k] - mean);
    return {mean, variance};
  }
};

// The ratio of the probabilities of two loadings a < b follows from the counts of all state points together: given
// that state point i is at one of the two, it is at b with the probability R x_i / (1 + R x_i), x_i = (P_i / P0)^(b-a).
// The root of the likelihood in ln R is bracketed and unique. Loadings that were never visited are left out; the
// ratio across them is that of the visited loadings on both sides.
LoadingDistribution measuredLoadingDistribution(std::span<const double> logPressures,
                                                std::span<const std::vector<std::size_t>> histograms)
{
  std::size_t size = 0;
  for (const auto& histogram : histograms) size = std::max(size, histogram.size());
  auto count = [&](std::size_t i, std::size_t n)
  { return n < histograms[i].size() ? static_cast<double>(histograms[i][n]) : 0.0; };

  LoadingDistribution distribution;
  std::size_t previous = 0;
  for (std::size_t n = 0; n < size; ++n)
  {
    double total = 0.0;
    for (std::size_t i = 0; i < histograms.size(); ++i) total += count(i, n);
    if (!(total > 0.0)) continue;
    double logRatio = 0.0;
    if (!distribution.loadings.empty())
    {
      const double step = static_cast<double>(n - previous);
      const auto [lowest, highest] = std::ranges::minmax(logPressures);
      // (at the ends every state point is at one side with a probability of 1 - e^-60)
      double low = -step * highest - 60.0, high = -step * lowest + 60.0;
      while (high - low > 1.0e-6)
      {
        const double middle = 0.5 * (low + high);
        double excess = 0.0;
        for (std::size_t i = 0; i < histograms.size(); ++i)
        {
          // (bounded, as an overflow has no defined result with finite-math optimizations)
          const double exponent = std::min(-middle - step * logPressures[i], 700.0);
          excess += count(i, n) - (count(i, previous) + count(i, n)) / (1.0 + std::exp(exponent));
        }
        (excess > 0.0 ? low : high) = middle;
      }
      logRatio = distribution.logProbability.back() + 0.5 * (low + high);
    }
    distribution.loadings.push_back(static_cast<double>(n));
    distribution.logProbability.push_back(logRatio);
    previous = n;
  }
  return distribution;
}

// WHAM measures ln Pi with the information I = sum_i (diag(p_i) - p_i p_i^T) per sample of every state point. For a
// property with the gradient c, z = I^-1 c gives its variance c.z, and an extra state point j lowers it in
// proportion to the variance of z(N) under p_j. (I has rank loadings - 1: a constant in ln Pi is free, as the elements
// of c add up to zero.)
struct InformationSolution
{
  std::vector<double> z;
  double variance{0.0};
};

// The Woodbury identity reduces the solution to one equation per state point, L w = r with r_i = sum_N p_i c / D and
// D = sum_i p_i. L is the Laplacian of the graph that connects the state points i and j by the samples they share,
// a_ij = sum_N p_i p_j / D: what is off the diagonal is -a_ij and every row adds up to zero. The state points are
// eliminated one by one, and the diagonal is taken as the sum of the a_ij that are left (Grassmann, Taksar and Heyman),
// so that nothing is subtracted and every pivot has all its digits, however little two groups of state points share.
// Written as 1 - a_ii the diagonal has no digits left once they share less than 1e-16, as on the two sides of a
// condensation step between two pressures: the variance on such a ladder came out as NaN, or negative
// (-5.5e10 times that of the new ladder in place of 4.6e15), and the ladder with the gap was kept.
//
// Nothing is returned where two groups of state points share no samples at all: the ratio of their probabilities is not
// measured.
std::optional<InformationSolution> informationSolve(const std::vector<std::vector<double>>& states,
                                                    std::span<const double> gradient)
{
  const std::size_t m = states.size();
  const std::size_t size = gradient.size();
  std::vector<double> diagonal(size);
  for (const auto& p : states)
    for (std::size_t k = 0; k < size; ++k) diagonal[k] += p[k];
  // (loadings that no state point visits: the probabilities underflow)
  auto divided = [&](double value, std::size_t k) { return diagonal[k] > 0.0 ? value / diagonal[k] : 0.0; };

  std::vector<double> shared(m * m), right(m), pivot(m);
  for (std::size_t i = 0; i < m; ++i)
  {
    for (std::size_t j = 0; j < i; ++j)
    {
      double sum = 0.0;
      for (std::size_t k = 0; k < size; ++k) sum += states[i][k] * divided(states[j][k], k);
      shared[i * m + j] = shared[j * m + i] = sum;
    }
    for (std::size_t k = 0; k < size; ++k) right[i] += states[i][k] * divided(gradient[k], k);
  }

  InformationSolution solution;
  for (std::size_t k = 0; k < size; ++k) solution.variance += gradient[k] * divided(gradient[k], k);
  // (next to nothing counts as nothing: the squares below, divided by it, would leave the range of a double)
  constexpr double smallest = 1.0e-150;
  for (std::size_t n = m; n-- > 1;)
  {
    for (std::size_t j = 0; j < n; ++j) pivot[n] += shared[n * m + j];
    if (!(pivot[n] > smallest)) return std::nullopt;
    solution.variance += right[n] * right[n] / pivot[n];
    for (std::size_t i = 0; i < n; ++i)
    {
      const double part = shared[n * m + i] / pivot[n];
      right[i] += part * right[n];
      for (std::size_t j = 0; j < n; ++j)
        if (j != i) shared[i * m + j] += part * shared[n * m + j];
    }
  }
  // (the weight of the first state point is the free constant)
  std::vector<double> weights(m);
  for (std::size_t n = 1; n < m; ++n)
  {
    double sum = right[n];
    for (std::size_t j = 0; j < n; ++j) sum += shared[n * m + j] * weights[j];
    weights[n] = sum / pivot[n];
  }

  solution.z.resize(size);
  for (std::size_t k = 0; k < size; ++k)
  {
    double sum = gradient[k];
    for (std::size_t i = 0; i < m; ++i) sum += states[i][k] * weights[i];
    solution.z[k] = divided(sum, k);
  }
  return solution;
}
}  // namespace

std::optional<BETLadderPlacement> placePressuresForBETArea(std::span<const double> pressures,
                                                           std::span<const std::vector<std::size_t>> histograms,
                                                           double saturationPressure, double minimumOverlap)
{
  const std::size_t numberOfRungs = pressures.size();
  if (numberOfRungs < 3uz || histograms.size() != numberOfRungs) return std::nullopt;
  std::vector<double> present(numberOfRungs);
  for (std::size_t i = 0; i < numberOfRungs; ++i) present[i] = std::log(pressures[i] / saturationPressure);
  const LoadingDistribution distribution = measuredLoadingDistribution(present, histograms);
  if (distribution.loadings.size() < 3uz) return std::nullopt;

  // The isotherm on a fine grid: the monolayer point, and the length of the ladder in standard deviations of the
  // loading, d<N> / sigma = sigma d ln P. State points at equal distances have equal overlap.
  const std::size_t gridSize = 32uz * numberOfRungs;
  std::vector<double> grid(gridSize), length(gridSize);
  std::vector<SimulatedIsothermPoint> isotherm;
  isotherm.reserve(gridSize);
  std::size_t monolayer = 0;
  double largest = 0.0, previousDeviation = 0.0;
  for (std::size_t k = 0; k < gridSize; ++k)
  {
    grid[k] = std::lerp(present.front(), present.back(), static_cast<double>(k) / static_cast<double>(gridSize - 1uz));
    const auto [mean, variance] = distribution.meanAndVariance(distribution.at(grid[k]), distribution.loadings);
    const double deviation = std::sqrt(variance);
    if (k) length[k] = length[k - 1uz] + 0.5 * (deviation + previousDeviation) * (grid[k] - grid[k - 1uz]);
    previousDeviation = deviation;
    isotherm.push_back({saturationPressure * std::exp(grid[k]), mean});
    const double free = std::max(0.0, 1.0 - std::exp(grid[k]));
    if (mean * free * free > largest)
    {
      largest = mean * free * free;
      monolayer = k;
    }
  }
  // The largest maximum of all is not always the monolayer point, which is the largest one inside a valid BET window.
  // In COF-5 the pores fill above the BET region, and n(1 - x)^2 is higher after that step (155 at x = 0.25) than at
  // the monolayer point (124 at x = 0.12): half of the rungs went to the wrong one, and none of six model runs reached
  // 1 % in 300,000 cycles. The analysis that gives the area also gives the point, for any scale of the loading and the
  // area. An isotherm without a valid window keeps the largest maximum.
  const auto bet = fitNitrogenBET(
      isotherm, 1.0, 1.0, {.crossSection = 1.0, .liquidVolume = 1.0, .saturationPressure = saturationPressure});
  if (bet.monolayerPoint)
  {
    const double position =
        (std::log(bet.monolayerPoint->relativePressure) - present.front()) / (present.back() - present.front());
    monolayer = static_cast<std::size_t>(std::lround(position * static_cast<double>(gridSize - 1uz)));
  }
  if (monolayer == 0uz || monolayer + 1uz >= gridSize || !(length.back() > 0.0)) return std::nullopt;
  auto equalOverlap = [&](std::size_t intervals)
  {
    std::vector<double> placed(intervals + 1uz);
    const double step = length.back() / static_cast<double>(intervals);
    for (std::size_t i = 0; i <= intervals; ++i)
      placed[i] = interpolateMonotone(length, grid, step * static_cast<double>(i));
    placed.front() = present.front();
    placed.back() = present.back();
    return placed;
  };
  auto distributions = [&](const std::vector<double>& ladder)
  {
    std::vector<std::vector<double>> states;
    states.reserve(numberOfRungs);
    for (const double y : ladder) states.push_back(distribution.at(y));
    return states;
  };

  // The gradient with respect to ln Pi(N) of the loading at the monolayer point. The point is where
  // F = d ln(n(1 - x)^2) / d ln x = var(N) / n - 2x / (1 - x) is zero: it moves by -dF / F', which changes the loading
  // by var(N) times as much. F' vanishes for a flat maximum, and the position is then all that matters: the
  // gradient is taken times -F', as its length has no part in the placement.
  std::vector<double> gradient = distribution.at(grid[monolayer]);
  {
    const auto [mean, variance] = distribution.meanAndVariance(gradient, distribution.loadings);
    double third = 0.0;
    for (std::size_t k = 0; k < gradient.size(); ++k)
      third += gradient[k] * std::pow(distribution.loadings[k] - mean, 3);
    const double x = std::exp(grid[monolayer]);
    const double curvature = std::max(
        0.0, 2.0 * x / ((1.0 - x) * (1.0 - x)) + variance * variance / (mean * mean) - third / mean);
    for (std::size_t k = 0; k < gradient.size(); ++k)
    {
      const double d = distribution.loadings[k] - mean;
      gradient[k] *= curvature * d + variance * ((d * d - variance) / mean - variance * d / (mean * mean));
    }
  }

  // Half of the rungs for the overlap: with half of what the full ladder has for one purpose, its variance is at most
  // about twice as large, whatever the material.
  std::size_t overlapRungs = (numberOfRungs + 1uz) / 2uz;
  std::vector<std::vector<double>> states;
  std::vector<double> ladder;
  for (;; ++overlapRungs)
  {
    if (overlapRungs >= numberOfRungs) return std::nullopt;
    ladder = equalOverlap(overlapRungs - 1uz);
    states = distributions(ladder);
    double smallest = 1.0;
    for (std::size_t i = 1; i < states.size(); ++i)
    {
      double shared = 0.0;
      for (std::size_t k = 0; k < gradient.size(); ++k) shared += std::min(states[i - 1uz][k], states[i][k]);
      smallest = std::min(smallest, shared);
    }
    if (smallest >= minimumOverlap) break;
  }

  // Candidates at an eighth of the distance between the rungs of a full ladder, each used once: the added rungs
  // spread around the best position, which is known only as well as the isotherm is at this stage.
  std::vector<double> candidates = equalOverlap(8uz * numberOfRungs);
  candidates.pop_back();
  candidates.erase(candidates.begin());
  // (one that coincides with a rung of the overlap ladder up to rounding would not give an increasing ladder)
  std::erase_if(candidates, [&](double y)
                { return std::ranges::any_of(ladder, [y](double rung) { return std::abs(rung - y) < 1.0e-9; }); });
  std::vector<std::vector<double>> candidateStates = distributions(candidates);
  while (ladder.size() < numberOfRungs)
  {
    // (pressures so close together that every candidate coincides with a rung: there is nothing to choose from)
    if (candidates.empty()) return std::nullopt;
    const auto solution = informationSolve(states, gradient);
    if (!solution) return std::nullopt;
    std::size_t best = 0;
    double most = -1.0;
    for (std::size_t j = 0; j < candidates.size(); ++j)
    {
      const double gain = distribution.meanAndVariance(candidateStates[j], solution->z).second;
      if (gain > most)
      {
        most = gain;
        best = j;
      }
    }
    ladder.push_back(candidates[best]);
    states.push_back(std::move(candidateStates[best]));
    candidates.erase(candidates.begin() + static_cast<std::ptrdiff_t>(best));
    candidateStates.erase(candidateStates.begin() + static_cast<std::ptrdiff_t>(best));
  }

  BETLadderPlacement placement{.monolayerPressure = saturationPressure * std::exp(grid[monolayer]),
                               .overlapRungs = overlapRungs};
  // A present ladder in two parts that share nothing does not measure the isotherm across the gap, and a ladder that
  // does is better without bound. (The largest double stands for that: an infinity has no defined comparison with
  // finite-math optimizations, and no number in the JSON output.)
  const auto before = informationSolve(distributions(present), gradient);
  const auto after = informationSolve(states, gradient);
  if (!after || !(after->variance > 0.0)) return std::nullopt;
  placement.varianceRatio = before ? before->variance / after->variance : std::numeric_limits<double>::max();
  if (!(placement.varianceRatio > 1.0)) return std::nullopt;
  std::ranges::sort(ladder);
  for (const double y : ladder) placement.pressures.push_back(saturationPressure * std::exp(y));
  placement.pressures.front() = pressures.front();
  placement.pressures.back() = pressures.back();
  if (std::ranges::adjacent_find(placement.pressures, std::ranges::greater_equal{}) != placement.pressures.end())
    return std::nullopt;
  return placement;
}

std::vector<double> placePressuresByLangmuirEqualOccupancy(double lowestPressure, double highestPressure,
                                                          std::size_t numberOfRungs, double henryCoefficientPerCell,
                                                          double saturationLoadingPerCell)
{
  NitrogenBETPreIsothermFit fit;
  fit.model = NitrogenBETIsothermModel::Langmuir;
  fit.saturationLoadingPerCell = saturationLoadingPerCell;
  if (henryCoefficientPerCell > 0.0 && saturationLoadingPerCell > 0.0)
  {
    fit.affinity = henryCoefficientPerCell / saturationLoadingPerCell;
  }
  fit.exponent = 1.0;
  return placePressuresByPreIsothermFisher(lowestPressure, highestPressure, numberOfRungs, fit);
}

double nitrogenBETPreIsothermLoadingPerCell(const NitrogenBETPreIsothermFit& fit, double pressure)
{
  return fit.saturationLoadingPerCell * modelCoverage(fit, pressure);
}

namespace
{
constexpr std::size_t scoutBlockCycles = 1000;
constexpr std::size_t scoutStableBlocks = 3;
constexpr double scoutPlateauTolerance = 0.01;
constexpr double scoutUnconvergedMargin = 1.5;
constexpr double scoutSigmaMargin = 5.0;
constexpr double scoutMinimumMargin = 1.15;
constexpr double scoutGurvichMargin = 1.2;

std::size_t gurvichCapForSystem(const System& system, double liquidVolume)
{
  std::size_t gurvichCap = gurvichOccupancy(system.simulationBox.volume, liquidVolume);
  if (system.heliumVoidFraction > 0.0 && system.heliumVoidFraction < 1.0)
  {
    const double packed =
        scoutGurvichMargin * system.heliumVoidFraction * system.simulationBox.volume / liquidVolume;
    gurvichCap = std::max(1uz, static_cast<std::size_t>(std::ceil(packed)));
  }
  return gurvichCap;
}
bool fractionalMoleculesAreDecoupled(const Component& component)
{
  return component.lambdaGC.currentBin == 0uz && component.lambdaPairSwap.currentBin == 0uz &&
         component.lambdaPairSwapCB.currentBin == 0uz && component.lambdaGroupSwap.currentBin == 0uz &&
         component.lambdaGroupSwapCB.currentBin == 0uz && component.lambdaGibbs.currentBin == 0uz;
}

bool stableOccupancyTail(const std::array<double, 4>& means)
{
  const double early = 0.5 * (means[0] + means[1]);
  const double late = 0.5 * (means[2] + means[3]);
  const auto [low, high] = std::ranges::minmax(means);
  // the same lower bound as for successive blocks: a relative limit alone rejects the noise of a nearly empty box
  const double tolerance = scoutPlateauTolerance * std::max(1.0, early);
  return low > 0.0 && std::abs(late - early) <= tolerance && high - low <= 3.0 * tolerance;
}

// Keep consecutive block moments. A scout with no decoupled samples in a
// block must not bridge that gap when deciding whether the tail is stable.
struct OccupancyTail
{
  std::array<double, 4> means{};
  std::array<double, 4> secondMoments{};
  std::size_t count{};

  void add(double mean, double secondMoment)
  {
    std::ranges::rotate(means, means.begin() + 1);
    std::ranges::rotate(secondMoments, secondMoments.begin() + 1);
    means.back() = mean;
    secondMoments.back() = secondMoment;
    ++count;
  }
};

NitrogenBETScoutPoint scoutOccupancy(System system, double pressurePa, std::uint64_t runSeed,
                                      std::size_t maximumCycles, OccupancyTail* tail, bool startFromCurrent,
                                      bool vaporRoot, bool optimizeLambda)
{
  if (system.components.empty())
  {
    throw std::runtime_error("[ComputeBET]: occupancy scout needs an adsorbate component\n");
  }
  if (!(pressurePa > 0.0))
  {
    throw std::runtime_error("[ComputeBET]: occupancy scout needs a positive pressure\n");
  }
  if (maximumCycles == 0uz)
  {
    throw std::runtime_error("[ComputeBET]: occupancy scout needs a positive maximumCycles\n");
  }
  const std::size_t scoutMaximumCycles = std::max(scoutBlockCycles, maximumCycles);

  pinSystemPengRobinsonPressure(system, pressurePa, vaporRoot);
  system.tmmc.doTMMC = false;
  system.tmmc.rejectOutOfBound = false;
  // Clear a copied walker's adapted grid. The scout has its own lambda
  // histogram and samples without any TMMC bias or window.
  system.tmmc.lambdaGrid.clear();
  const auto probeId = system.tmmcComponent();
  const auto& adsorbate = system.components[probeId];
  if (optimizeLambda && adsorbate.hasFractionalMolecule && system.usesGCLambda(probeId) &&
      system.gcFractionalMoleculeIsActive(probeId))
  {
    initializeVDWProbeGrid(system);
    if (!system.tmmc.lambdaGrid.empty())
    {
      const auto molecule = system.indexOfFractionalMoleculeForMove(Move::Types::SwapCBCFCMC, probeId);
      const double coupling = system.tmmc.lambdaGrid.at(adsorbate.lambdaGC.currentBin);
      for (auto& atom : system.spanOfMolecule(probeId, molecule)) atom.setScaling(coupling);
    }
  }
  // Ordinary scouts start empty. A dense-start cross-check deliberately
  // retains the adsorbate and uses a separate random stream.
  if (!startFromCurrent) removeSwappableIntegerMolecules(system);

  const std::uint64_t stream =
      1uz + static_cast<std::uint64_t>(std::llround(std::abs(std::log(std::max(pressurePa, 1.0e-30))) * 1000.0));
  RandomNumber rng(setupSeed(runSeed, stream, startFromCurrent));
  system.forceField.initializeAutomaticCutOff(system.simulationBox);
  system.forceField.initializeEwaldParameters(system.simulationBox);
  std::ostringstream discard;
  system.createExternalFieldInterpolationGrid(discard, 0);
  system.createFrameworkInterpolationGrids(discard);
  // A dense restart can have just decoupled the fractional molecule.
  system.computeTailCorrectionCounts();
  system.invalidateCellList();
  system.precomputeTotalRigidEnergy();
  system.runningEnergies = system.computeTotalEnergies();

  const BETProbeProperties probe = requireBETProbeProperties(system.components[system.tmmcComponent()]);

  std::size_t fractionalMoleculeSystem = 0uz;
  NitrogenBETScoutPoint point;
  point.pressure = pressurePa;
  point.gurvichCap = gurvichCapForSystem(system, probe.liquidVolume);

  double previousBlockMean = 0.0;
  double previousBlockSumOfSquares = 0.0;
  bool hasPreviousBlock = false;
  std::size_t stableBlocks = 0uz;
  double plateauSum = 0.0;
  double plateauSumOfSquares = 0.0;
  std::size_t plateauCycles = 0uz;

  for (Component& component : system.components)
  {
    component.lambdaGC.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize);
  }
  // the probe is the adsorbate (System::tmmcComponent), which fixed extra-framework cations may precede; the
  // scout took component 0, and counted the cations of such a framework as the loading
  const std::size_t probeComponent = system.tmmcComponent();
  const bool hasFractionalAdsorbate = system.components[probeComponent].hasFractionalMolecule;

  std::print("  Scouting occupancy at {:.5e} Pa...\n", pressurePa);
  std::cout << std::flush;

  const auto& lambda = system.components[probeComponent].lambdaGC;
  const bool requireTravel = hasFractionalAdsorbate && lambda.numberOfSamplePoints > 1uz;
  unsigned insertions = 0, deletions = 0, coupled = 0;
  bool mobile = !requireTravel;
  while (point.cycles < scoutMaximumCycles)
  {
    insertions = (insertions << 1) & 15u;
    deletions = (deletions << 1) & 15u;
    coupled = (coupled << 1) & 15u;
    double blockSum = 0.0;
    double blockSumOfSquares = 0.0;
    double blockSamples = 0.0;
    std::size_t blockPeak = 0uz;
    for (std::size_t cycle = 0uz; cycle < scoutBlockCycles; ++cycle)
    {
      const std::size_t steps = std::max(system.numberOfMolecules(), 20uz) * system.numerOfAdsorbateComponents();
      for (std::size_t step = 0uz; step < steps; ++step)
      {
        const std::size_t selectedComponent = system.randomComponent(rng);
        const auto before = system.numberOfIntegerMoleculesPerComponent[probeComponent];
        MC_Moves::performRandomMoveInitialization(rng, system, system, selectedComponent, fractionalMoleculeSystem);
        if (requireTravel)
        {
          const auto after = system.numberOfIntegerMoleculesPerComponent[probeComponent];
          if (after > before) insertions |= 1u;
          if (after < before) deletions |= 1u;
          if (lambda.currentBin + 1uz == lambda.numberOfSamplePoints) coupled |= 1u;
        }
        system.components[selectedComponent].lambdaGC.WangLandauIteration(
            PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample,
            system.lambdaWangLandauIsActive(selectedComponent));

        // With a CFCMC fractional molecule the integer count is the grand-canonical N only where the
        // fractional molecule is decoupled: at lambda = 0 the bias, a function of lambda alone, is the same
        // for every N, and the conditional distribution of N is the unbiased one. At any other lambda the
        // configuration holds N molecules plus a partially coupled one.
        // Every lambda coordinate of the probe has to be there: next to the GC one it may carry the fractional
        // molecules of a pair or a group swap (a homodimer group, say), with histograms of their own (an unused
        // histogram stays at bin 0).
        if (hasFractionalAdsorbate && fractionalMoleculesAreDecoupled(system.components[probeComponent]))
        {
          const double occupancy = static_cast<double>(system.numberOfIntegerMoleculesPerComponent[probeComponent]);
          blockSum += occupancy;
          blockSumOfSquares += occupancy * occupancy;
          blockSamples += 1.0;
        }
      }
      if (!hasFractionalAdsorbate)
      {
        const double occupancy = static_cast<double>(system.numberOfIntegerMoleculesPerComponent[probeComponent]);
        blockSum += occupancy;
        blockSumOfSquares += occupancy * occupancy;
        blockSamples += 1.0;
      }
      blockPeak = std::max(blockPeak, system.numberOfIntegerMoleculesPerComponent[probeComponent]);
    }

    // A stationary count can also mean the fractional molecule is trapped.
    mobile = !requireTravel || (insertions && deletions && coupled);
    for (Component& component : system.components)
    {
      component.lambdaGC.WangLandauIteration(
          PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactorsWhenFlat);
    }

    // a block without a decoupled sample carries no information: it is not counted towards the plateau
    if (!(blockSamples > 0.0))
    {
      if (tail) tail->count = 0uz;
      stableBlocks = plateauCycles = 0uz;
      plateauSum = plateauSumOfSquares = 0.0;
      hasPreviousBlock = false;
      point.cycles += scoutBlockCycles;
      point.peakOccupancy = std::max(point.peakOccupancy, blockPeak);
      std::print("    {} cycles, no lambda = 0 sample in this block\n", point.cycles);
      std::cout << std::flush;
      continue;
    }
    // rescale the block sums to the per-cycle normalization the plateau statistics use
    const double toCycles = static_cast<double>(scoutBlockCycles) / blockSamples;
    blockSum *= toCycles;
    blockSumOfSquares *= toCycles;
    const double blockMean = blockSum / static_cast<double>(scoutBlockCycles);
    if (tail) tail->add(blockMean, blockSumOfSquares / static_cast<double>(scoutBlockCycles));
    // the first block with a sample, which blocks without a decoupled one may precede: counted by the cycles,
    // such a block was compared with a 'previous mean' of zero
    const bool isFirstBlock = !hasPreviousBlock;
    hasPreviousBlock = true;
    point.cycles += scoutBlockCycles;
    // the peak counts every block: a scout of a single block would otherwise report none
    point.peakOccupancy = std::max(point.peakOccupancy, blockPeak);

    if (!isFirstBlock)
    {
      // a plateau is a block mean that neither grows nor falls: taken one-sided, every block of a falling loading
      // (a relaxation after a jump of the lambda bias) counted as stable, and the scout stopped on the way down
      const double growth = blockMean - previousBlockMean;
      if (std::abs(growth) <= scoutPlateauTolerance * std::max(1.0, previousBlockMean))
      {
        ++stableBlocks;
        plateauSum += blockSum;
        plateauSumOfSquares += blockSumOfSquares;
        plateauCycles += scoutBlockCycles;
      }
      else
      {
        stableBlocks = 0uz;
        plateauSum = 0.0;
        plateauSumOfSquares = 0.0;
        plateauCycles = 0uz;
      }
    }
    previousBlockMean = blockMean;
    previousBlockSumOfSquares = blockSumOfSquares;
    std::print("    {} cycles, mean loading {:.1f}, peak {}\n", point.cycles, blockMean, point.peakOccupancy);
    std::cout << std::flush;

    // Consecutive changes below 1% can still add up to a steady drift.
    // Use the remaining scout budget to check that drift before stopping.
    if (mobile && stableBlocks >= scoutStableBlocks &&
        (!tail || (tail->count >= tail->means.size() && stableOccupancyTail(tail->means))))
    {
      point.converged = true;
      break;
    }
  }

  if (!mobile && tail) tail->count = 0uz;
  if (plateauCycles > 0uz)
  {
    const double inverseCycles = 1.0 / static_cast<double>(plateauCycles);
    point.meanOccupancy = plateauSum * inverseCycles;
    point.standardDeviation =
        std::sqrt(std::max(0.0, plateauSumOfSquares * inverseCycles - point.meanOccupancy * point.meanOccupancy));
  }
  else
  {
    // no plateau (a single block, or block means that kept moving): the last block, with its own fluctuations
    // (left at zero they took the sigma margin out of the filling ceiling)
    point.meanOccupancy = previousBlockMean;
    point.standardDeviation = std::sqrt(std::max(
        0.0, previousBlockSumOfSquares / static_cast<double>(scoutBlockCycles) - previousBlockMean * previousBlockMean));
  }
  return point;
}
}  // namespace

NitrogenBETScoutPoint scoutNitrogenBETOccupancy(System system, double pressurePa, std::uint64_t runSeed,
                                                std::size_t maximumCycles, bool startFromCurrent, bool vaporRoot,
                                                bool optimizeLambda)
{
  if (!startFromCurrent)
    return scoutOccupancy(std::move(system), pressurePa, runSeed, maximumCycles, nullptr, false, vaporRoot,
                          optimizeLambda);

  // A dense start relaxes from above, by less than the tolerance per block near the end. Require a plateau over the
  // last four blocks, and average those: the blocks on the way down do not belong to it.
  OccupancyTail tail;
  NitrogenBETScoutPoint point =
      scoutOccupancy(std::move(system), pressurePa, runSeed, maximumCycles, &tail, true, vaporRoot, optimizeLambda);
  if (point.converged)
  {
    const auto blocks = static_cast<double>(tail.means.size());
    point.meanOccupancy = std::accumulate(tail.means.begin(), tail.means.end(), 0.0) / blocks;
    const double second = std::accumulate(tail.secondMoments.begin(), tail.secondMoments.end(), 0.0) / blocks;
    point.standardDeviation = std::sqrt(std::max(0.0, second - point.meanOccupancy * point.meanOccupancy));
  }
  return point;
}

bool NitrogenBETFillingCeiling::applyStableTMMCTail(const std::array<double, 4>& means,
                                                   const std::array<double, 4>& secondMoments)
{
  if (!stableOccupancyTail(means)) return false;

  // Include between-block fluctuations. A fixed percentage of a large
  // filling can add many windows far beyond the observed density range.
  converged = true;
  meanOccupancy = std::accumulate(means.begin(), means.end(), 0.0) / 4.0;
  const double second = std::accumulate(secondMoments.begin(), secondMoments.end(), 0.0) / 4.0;
  standardDeviation = std::sqrt(std::max(0.0, second - meanOccupancy * meanOccupancy));
  const double peak = static_cast<double>(peakOccupancy);
  // Retain three spare states beyond the square-root margin. In slowly
  // filling pores the scout can underestimate even the equilibrium mean.
  const double upper = std::max(meanOccupancy + scoutSigmaMargin * standardDeviation, peak + std::sqrt(peak) + 3.0);
  maxMacrostate = std::min(gurvichCap, static_cast<std::size_t>(std::ceil(upper)));
  return true;
}

NitrogenBETFillingCeiling scoutNitrogenBETFillingCeiling(System system, std::uint64_t runSeed,
                                                         std::size_t maximumCycles, bool useTMMCTail, bool vaporRoot,
                                                         bool optimizeLambda)
{
  if (system.components.empty())
  {
    throw std::runtime_error(
        "[ComputeBET]: automatic filling ceiling needs an adsorbate component to scout occupancy at P0\n");
  }

  const BETProbeProperties probe = requireBETProbeProperties(system.components[system.tmmcComponent()]);

  std::print("  Scouting occupancy at P0 ({:.0f} Pa) for the filling ceiling N_max...\n",
             probe.saturationPressure);
  std::cout << std::flush;

  OccupancyTail tail;
  const NitrogenBETScoutPoint point =
      scoutOccupancy(std::move(system), probe.saturationPressure, runSeed, maximumCycles,
                     useTMMCTail ? &tail : nullptr, false, vaporRoot, optimizeLambda);
  NitrogenBETFillingCeiling ceiling;
  ceiling.meanOccupancy = point.meanOccupancy;
  ceiling.standardDeviation = point.standardDeviation;
  ceiling.peakOccupancy = point.peakOccupancy;
  ceiling.cycles = point.cycles;
  ceiling.converged = point.converged;
  ceiling.gurvichCap = point.gurvichCap;
  ceiling.saturationPressure = probe.saturationPressure;

  ceiling.maxMacrostate = ceiling.gurvichCap;
  if (useTMMCTail && tail.count >= tail.means.size() && ceiling.applyStableTMMCTail(tail.means, tail.secondMoments))
  {
    std::print("  TMMC filling ceiling from the last four stable blocks and the observed peak.\n");
  }
  else
  {
    const double occupancyCeiling = std::max(ceiling.meanOccupancy + scoutSigmaMargin * ceiling.standardDeviation,
                                             scoutMinimumMargin * ceiling.meanOccupancy);
    const std::size_t scouted = static_cast<std::size_t>(
        std::ceil(ceiling.converged ? occupancyCeiling : scoutUnconvergedMargin * occupancyCeiling));
    if (scouted > 0uz)
      ceiling.maxMacrostate = std::min(ceiling.gurvichCap, scouted + std::max(3uz, (scouted + 15uz) / 16uz));
  }
  ceiling.maxMacrostate = std::max(1uz, ceiling.maxMacrostate);

  std::print("  Filling ceiling N_max = {} (plateau mean {:.1f} ± {:.1f}, Gurvich cap {})\n", ceiling.maxMacrostate,
             ceiling.meanOccupancy, ceiling.standardDeviation, ceiling.gurvichCap);
  std::cout << std::flush;
  return ceiling;
}

void writeNitrogenBETFillingCeiling(std::ostream& stream, const NitrogenBETFillingCeiling& ceiling)
{
  std::print(stream, "BET filling ceiling (unbiased GCMC scout at P0 = {:.0f} Pa)\n", ceiling.saturationPressure);
  std::print(stream, "    Plateau mean occupancy:                {:.2f} ± {:.2f} [molecules]\n", ceiling.meanOccupancy,
             ceiling.standardDeviation);
  std::print(stream, "    Peak occupancy:                        {}\n", ceiling.peakOccupancy);
  std::print(stream, "    Scout cycles:                          {}{}\n", ceiling.cycles,
             ceiling.converged ? "" : " (did not plateau)");
  std::print(stream, "    Gurvich cap:                           {}\n", ceiling.gurvichCap);
  std::print(stream, "    Macrostate / cycle-length ceiling:     {} molecules\n\n", ceiling.maxMacrostate);
}

// The BET auto-setup state is part of a driver's binary restart: the scouts that produce it are not rerun on a
// restart (see the ParallelTMMC and ReweightedHistogram constructors), so the restart file carries their result.
Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const BETProbeProperties& probe)
{
  archive << probe.crossSection;
  archive << probe.liquidVolume;
  archive << probe.saturationPressure;
  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, BETProbeProperties& probe)
{
  archive >> probe.crossSection;
  archive >> probe.liquidVolume;
  archive >> probe.saturationPressure;
  return archive;
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const NitrogenBETPressurePlan& plan)
{
  archive << plan.henryCoefficientPerCell;
  archive << plan.packingCapacity;
  archive << plan.lowestPressure;
  archive << plan.highestPressure;
  archive << plan.samplingPressures;
  archive << plan.whamReweightingNumberOfPressures;
  archive << plan.tmmcReweightingNumberOfPressures;
  archive << plan.probe;
  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, NitrogenBETPressurePlan& plan)
{
  archive >> plan.henryCoefficientPerCell;
  archive >> plan.packingCapacity;
  archive >> plan.lowestPressure;
  archive >> plan.highestPressure;
  archive >> plan.samplingPressures;
  archive >> plan.whamReweightingNumberOfPressures;
  archive >> plan.tmmcReweightingNumberOfPressures;
  archive >> plan.probe;
  return archive;
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const NitrogenBETFillingCeiling& ceiling)
{
  archive << ceiling.maxMacrostate;
  archive << ceiling.meanOccupancy;
  archive << ceiling.standardDeviation;
  archive << ceiling.peakOccupancy;
  archive << ceiling.cycles;
  archive << ceiling.converged;
  archive << ceiling.gurvichCap;
  archive << ceiling.saturationPressure;
  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, NitrogenBETFillingCeiling& ceiling)
{
  archive >> ceiling.maxMacrostate;
  archive >> ceiling.meanOccupancy;
  archive >> ceiling.standardDeviation;
  archive >> ceiling.peakOccupancy;
  archive >> ceiling.cycles;
  archive >> ceiling.converged;
  archive >> ceiling.gurvichCap;
  archive >> ceiling.saturationPressure;
  return archive;
}
