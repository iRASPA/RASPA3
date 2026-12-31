module;

module mbx_autotune;

import std;

// (finite checks off the bits: the library is built with -ffast-math, which makes std::isfinite true for everything,
// and the checks below are what keeps a result that is not a number out of the comparison of two backends)
import finite_value;

import json;
import randomnumbers;
import system;
import framework;
import component;
import forcefield;
import simulationbox;
import atom;
import double3;
import units;
import running_energy;
import mc_moves;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_statistics;
import mc_moves_volume;
import graceful_shutdown;
import mbx_engine;
import mbx_state;
import mbx_monte_carlo;

namespace MBXTuning
{
namespace
{
using JSON = nlohmann::json;
using Options = MBXMCAcceleration;
using Value = Options::TunedValue;
using Changes = Options::TunedMap;

struct RouteContext
{
  bool useGPUPME{};
  bool flexibleWater{};
  bool rigidBulkWater{};
  bool fixedBulkWater{};
  bool flexibleBulkPCG{};
  bool rigidBulkPCG{};
  bool dedicatedGPU{};
  bool rigidDispersionBaseSupported{};
  bool warmStartEligible{};
};

bool warmStartToleranceAllowed(const System& system)
{
  constexpr double maxResidualSquared = 1.0e-22;
  const auto settings = JSON::parse(system.mbx.settings, nullptr, false);
  if (!settings.is_object() || !settings.contains("MBX") || !settings.at("MBX").is_object()) return false;
  const auto& mbx = settings.at("MBX");
  const auto tolerance = mbx.find("dipole_tolerance");
  if (tolerance == mbx.end() || !tolerance->is_number()) return false;
  const double limit = tolerance->get<double>();
  return isFiniteValue(limit) && limit > 0.0 && limit <= maxResidualSquared;
}

RouteContext routeContext(const System& system)
{
  const auto& opt = system.mbx.acceleration;
  RouteContext ctx{};
  ctx.useGPUPME = system.mbx.useGPUPME;
  ctx.flexibleWater = system.mbx.flexibleWater;
  const bool singleWater =
      system.components.size() == 1 && system.components.front().name == "h2o";
  const bool fixedPopulation =
      singleWater && !system.components.front().swappable;
  ctx.rigidBulkWater =
      !system.mbx.flexibleWater && !system.framework && !system.hasExternalField && singleWater &&
      system.components.front().rigid;
  ctx.fixedBulkWater =
      !system.framework && !system.hasExternalField && fixedPopulation &&
      (system.mbx.flexibleWater || system.components.front().rigid);
  const bool fullSolver =
      system.usesMBX() && system.mbx.useGPUPME && system.mbx.mutualInduction && !opt.genericElectrostatics &&
      !opt.mixedMolecularPCG;
  ctx.flexibleBulkPCG =
      fullSolver && system.mbx.flexibleWater && system.mbx.gpuFlexibleWaterElectrostatics && ctx.fixedBulkWater &&
      opt.gpuInductionMolecularPCG;
  ctx.rigidBulkPCG =
      fullSolver && ctx.rigidBulkWater && fixedPopulation && opt.gpuInductionMolecularPCG;
  const bool frameworkWater =
      system.framework && singleWater && system.components.front().rigid;
  const bool singleCO2 =
      system.components.size() == 1 && system.components.front().rigid &&
      (system.components.front().name == "co2" || system.components.front().name == "co2cm590");
  const bool dedicatedCO2 =
      singleCO2 && ((system.framework && system.framework->rigid) ||
                    (!system.framework && !system.hasExternalField && opt.gpuBulkCO2Electrostatics));
  ctx.dedicatedGPU = fullSolver && (ctx.flexibleBulkPCG || ctx.rigidBulkWater || frameworkWater || dedicatedCO2);
  ctx.rigidDispersionBaseSupported =
      ctx.rigidBulkWater && fixedPopulation &&
      MBXEngine::supportsWaterDispersionBase(system.mbx.settings, system.mbxHost());
  ctx.warmStartEligible =
      fullSolver && opt.gpuInductionMolecularPCG && !system.hasExternalField &&
      system.mbx.reuseStateEnergy.value_or(false) && configuredMBXBlockLength(system) == 0 &&
      !system.mbx.blockGuestEwald.value_or(false) && !opt.gpuFP32DefectCorrection && !opt.gpuHylleraasEnergy &&
      warmStartToleranceAllowed(system) &&
      (ctx.flexibleBulkPCG || ctx.rigidBulkPCG || frameworkWater || dedicatedCO2);
  return ctx;
}

JSON changesToJson(const Changes& changes)
{
  JSON out = JSON::object();
  for (const auto& [key, val] : changes) out[key] = Options::tunedToJson(val);
  return out;
}

struct EffectivePathSignature
{
  MBXEngine::Options::LocalEnergyModes modes{};
  bool cbmcReusePacking{};
  bool gpuCO2SplineReuse{};  // The spline workspace is outside the local energy cache key.
  bool operator==(const EffectivePathSignature&) const = default;
};

EffectivePathSignature effectiveSignature(const System& system, const Options& probeOpt)
{
  System copy(system);
  copy.mbx.acceleration = probeOpt;
  copy.forceField.mbxCBMC.gpuReusePacking = probeOpt.gpuCBMCReusePacking;
  return {copy.mbxEffectiveLocalEnergyModes(), copy.forceField.mbxCBMC.gpuReusePacking, probeOpt.gpuCO2SplineReuse};
}

struct Candidate
{
  std::string name{};
  std::string stage{"stage1"};
  Changes delta{};
  Changes stepDelta{};
  std::vector<double> timings{};
  std::string status{"pending"};  // "locked", "unsupported", "unexercised", "validation_failed", "measured"
  std::string rejection{};
  JSON firstMismatch{};
  double maxError{};
  double maxDispersionError{};
  double maxPCGError{};
  std::size_t evaluations{}, gpuCalls{};
  JSON executionSummary{};
};

Candidate makeRunnable(std::string name, std::string stage, Changes delta = {}, Changes stepDelta = {})
{
  Candidate c{};
  c.name = std::move(name);
  c.stage = std::move(stage);
  c.delta = std::move(delta);
  c.stepDelta = std::move(stepDelta);
  return c;
}

Candidate makeExcluded(std::string name, std::string stage, Changes delta, Changes stepDelta, std::string status,
                       std::string rejection)
{
  Candidate c{};
  c.name = std::move(name);
  c.stage = std::move(stage);
  c.delta = std::move(delta);
  c.stepDelta = std::move(stepDelta);
  c.status = std::move(status);
  c.rejection = std::move(rejection);
  return c;
}

Changes diffFromAuto(const Options& autoOpt, Options configured)
{
  Options baseline = autoOpt;
  const auto baseSlots = baseline.schedulingOptions();
  const auto nextSlots = configured.schedulingOptions();
  Changes out;
  for (const auto& [key, slot] : nextSlots)
  {
    const Value nextVal = Options::readTunedSlot(slot);
    const Value baseVal = Options::readTunedSlot(baseSlots.at(key));
    if (nextVal != baseVal) out.emplace(key, nextVal);
  }
  return out;
}

void registerCandidate(const System& system, const RouteContext& ctx, const Options& baseOpt,
                       std::vector<Candidate>& runnable, std::vector<Candidate>& excluded,
                       std::vector<EffectivePathSignature>& seenSignatures, const std::string& stage,
                       const std::string& name, const Changes& proposal)
{
  const Options& autoOpt = system.mbx.acceleration;
  // First check whether any proposed change relative to baseOpt (or autoOpt) touches a user-locked key.
  Options probe = baseOpt;
  const auto baseSlots = probe.schedulingOptions();
  for (const auto& [key, val] : proposal)
  {
    const auto it = baseSlots.find(key);
    if (it == baseSlots.end())
    {
      excluded.push_back(
          makeExcluded(name, stage, proposal, proposal, "unsupported", "Unknown scheduling option " + key));
      return;
    }
    if (autoOpt.locked(key) && Options::readTunedSlot(it->second) != val)
    {
      excluded.push_back(makeExcluded(name, stage, proposal, proposal, "locked", "Explicitly locked option " + key));
      return;
    }
  }
  std::string reason;
  bool wasLocked = false;
  if (!probe.applyTunedOverrides(proposal, ctx.useGPUPME, ctx.flexibleWater, ctx.flexibleBulkPCG, ctx.dedicatedGPU,
                                 ctx.rigidBulkPCG, ctx.rigidDispersionBaseSupported, &reason, &wasLocked))
  {
    excluded.push_back(makeExcluded(name, stage, proposal, proposal, wasLocked ? "locked" : "unsupported", reason));
    return;
  }
  if (std::holds_alternative<bool>(proposal.contains("MBXGPUInductionWarmStart")
                                       ? proposal.at("MBXGPUInductionWarmStart")
                                       : Value{false}) &&
      probe.gpuInductionWarmStart && !autoOpt.gpuInductionWarmStart && !ctx.warmStartEligible)
  {
    auto d = diffFromAuto(autoOpt, probe);
    excluded.push_back(
        makeExcluded(name, stage, d, d, "unsupported",
                     "MBXGPUInductionWarmStart requires MBXReuseStateEnergy and 0 < dipole_tolerance <= 1e-22"));
    return;
  }
  Changes normalized = diffFromAuto(autoOpt, probe);
  Changes relativeToBase = diffFromAuto(baseOpt, probe);
  if (normalized.empty() || relativeToBase.empty()) return;  // Identical to Auto or block baseline.
  if (std::ranges::any_of(runnable, [&](const Candidate& c) { return c.delta == normalized; })) return;
  const auto sig = effectiveSignature(system, probe);
  if (std::ranges::find(seenSignatures, sig) != seenSignatures.end())
  {
    excluded.push_back(makeExcluded(name, stage, std::move(normalized), std::move(relativeToBase), "unsupported",
                                    "Duplicate effective GPU execution path"));
    return;
  }
  seenSignatures.push_back(sig);
  runnable.push_back(makeRunnable(name, stage, std::move(normalized), std::move(relativeToBase)));
}

void buildStage1Candidates(const System& system, const RouteContext& ctx, std::vector<Candidate>& runnable,
                           std::vector<Candidate>& excluded, std::vector<EffectivePathSignature>& seenSignatures)
{
  const Options& opt = system.mbx.acceleration;
  runnable.push_back(makeRunnable("Auto", "stage1"));
  seenSignatures.push_back(effectiveSignature(system, opt));

  if (opt.tuneWater || (opt.tuneCO2 && opt.gpuInductionMolecularPCG))
  {
    std::vector<bool> warmValues{opt.gpuInductionWarmStart};
    if (!opt.gpuInductionWarmStart)
    {
      if (ctx.warmStartEligible)
        warmValues.push_back(true);
      else if (opt.locked("MBXGPUInductionWarmStart"))
        excluded.push_back(makeExcluded("Warm start ON", "stage1", {{"MBXGPUInductionWarmStart", true}},
                                        {{"MBXGPUInductionWarmStart", true}}, "locked",
                                        "Explicitly locked option MBXGPUInductionWarmStart"));
      else
        excluded.push_back(makeExcluded(
            "Warm start ON", "stage1", {{"MBXGPUInductionWarmStart", true}}, {{"MBXGPUInductionWarmStart", true}},
            "unsupported", "MBXGPUInductionWarmStart requires MBXReuseStateEnergy and 0 < dipole_tolerance <= 1e-22"));
    }
    else
    {
      warmValues.push_back(false);
    }

    struct ConvergenceOption
    {
      std::string label;
      Changes settings;
    };
    std::vector<ConvergenceOption> convOptions;
    // Device convergence ON + PollInterval 0 (retaining Auto's conditional graph on rigid PME, ordinary graph on ESP)
    convOptions.push_back(
        {"GPUconv",
         {{"MBXGPUInductionDeviceConvergence", true},
          {"MBXGPUInductionPollInterval", 0},
          {"MBXGPUInductionBatchedChecks", false},
          {"MBXGPUInductionConditionalGraph", opt.gpuInductionConditionalGraph && !opt.gpuWaterESP}}});
    // Revert-to-host convergence schedule: batched checks on flexible water, PollInterval 2 on rigid water / CO2
    if (ctx.flexibleWater)
    {
      convOptions.push_back({"HostBatched",
                             {{"MBXGPUInductionDeviceConvergence", false},
                              {"MBXGPUInductionPollInterval", 0},
                              {"MBXGPUInductionBatchedChecks", true},
                              {"MBXGPUInductionConditionalGraph", false}}});
    }
    else
    {
      convOptions.push_back({"HostPoll2",
                             {{"MBXGPUInductionDeviceConvergence", false},
                              {"MBXGPUInductionPollInterval", 2},
                              {"MBXGPUInductionBatchedChecks", false},
                              {"MBXGPUInductionConditionalGraph", false}}});
    }

    // A locked convergence schedule (e.g. host polling every iteration) can exclude
    // both presets. Keep the input schedule available for independent warm-start
    // and dispersion trials, without expanding the normal two-schedule grid.
    const Changes currentSchedule{{"MBXGPUInductionDeviceConvergence", opt.gpuInductionDeviceConvergence},
                                  {"MBXGPUInductionPollInterval", opt.gpuInductionPollInterval},
                                  {"MBXGPUInductionBatchedChecks", opt.gpuInductionBatchedChecks},
                                  {"MBXGPUInductionConditionalGraph", opt.gpuInductionConditionalGraph}};
    if (std::ranges::none_of(convOptions, [&](const auto& c) { return c.settings == currentSchedule; }))
      convOptions.push_back({"Configured", {}});

    std::vector<bool> dispValues{opt.gpuRigidWaterDispersionRebuilds};
    if (opt.tuneWater && !ctx.flexibleWater)
    {
      const bool altDisp = !opt.gpuRigidWaterDispersionRebuilds;
      if (!altDisp || (ctx.rigidDispersionBaseSupported && opt.gpuLocalRealDispersion))
      {
        dispValues.push_back(altDisp);
      }
      else if (opt.locked("MBXGPURigidWaterDispersionRebuilds"))
      {
        excluded.push_back(makeExcluded("Rigid GPU dispersion rebuilds ON", "stage1",
                                        {{"MBXGPURigidWaterDispersionRebuilds", true}},
                                        {{"MBXGPURigidWaterDispersionRebuilds", true}}, "locked",
                                        "Explicitly locked option MBXGPURigidWaterDispersionRebuilds"));
      }
      else
      {
        excluded.push_back(
            makeExcluded("Rigid GPU dispersion rebuilds ON", "stage1", {{"MBXGPURigidWaterDispersionRebuilds", true}},
                         {{"MBXGPURigidWaterDispersionRebuilds", true}}, "unsupported",
                         "Full-state GPU dispersion base unavailable for this companion or periodic cell"));
      }
    }

    for (bool warm : warmValues)
    {
      for (const auto& conv : convOptions)
      {
        for (bool disp : dispValues)
        {
          Changes combo = conv.settings;
          combo["MBXGPUInductionWarmStart"] = warm;
          if (opt.tuneWater && !ctx.flexibleWater) combo["MBXGPURigidWaterDispersionRebuilds"] = disp;
          std::string label = std::format("Core({},{}{})", warm ? "Warm" : "Cold", conv.label,
                                          (opt.tuneWater && !ctx.flexibleWater)
                                              ? (disp ? ",DispBaseGPU" : ",DispBaseCPU")
                                              : "");
          registerCandidate(system, ctx, opt, runnable, excluded, seenSignatures, "stage1", label, combo);
        }
      }
    }
  }
}

void buildStage2Candidates(const System& system, const RouteContext& ctx, const Options& baseOpt,
                           std::vector<Candidate>& runnable, std::vector<Candidate>& excluded,
                           std::vector<EffectivePathSignature>& seenSignatures)
{
  const auto add = [&](const std::string& name, const Changes& changes)
  {
    registerCandidate(system, ctx, baseOpt, runnable, excluded, seenSignatures, "stage2", name, changes);
  };

  if (baseOpt.tuneWater || (baseOpt.tuneCO2 && baseOpt.gpuInductionMolecularPCG))
  {
    add("Host poll interval 1",
        {{"MBXGPUInductionDeviceConvergence", false},
         {"MBXGPUInductionPollInterval", 1},
         {"MBXGPUInductionBatchedChecks", false},
         {"MBXGPUInductionConditionalGraph", false}});
    if (ctx.flexibleWater)
    {
      add("Host poll interval 2",
          {{"MBXGPUInductionDeviceConvergence", false},
           {"MBXGPUInductionPollInterval", 2},
           {"MBXGPUInductionBatchedChecks", false},
           {"MBXGPUInductionConditionalGraph", false}});
    }
    else
    {
      add("Batched convergence checks",
          {{"MBXGPUInductionDeviceConvergence", false},
           {"MBXGPUInductionPollInterval", 0},
           {"MBXGPUInductionBatchedChecks", true},
           {"MBXGPUInductionConditionalGraph", false}});
    }
  }

  if (baseOpt.tuneWater)
  {
    if (baseOpt.gpuInductionConditionalGraph)
    {
      add("Ordinary PCG graph", {{"MBXGPUInductionConditionalGraph", false}});
    }
    else
    {
      add("Conditional PCG graph",
          {{"MBXGPUInductionConditionalGraph", true},
           {"MBXGPUInductionPollInterval", 0},
           {"MBXGPUInductionBatchedChecks", false}});
    }
    add(baseOpt.gpuResidentWaterState ? "Disable resident water state" : "Resident water state",
        {{"MBXGPUResidentWaterState", !baseOpt.gpuResidentWaterState}});
    add(baseOpt.gpuWaterEvaluationGraph ? "Disable water evaluation graph" : "Water evaluation graph",
        {{"MBXGPUWaterEvaluationGraph", !baseOpt.gpuWaterEvaluationGraph}});
    add(baseOpt.gpuWaterTrialRollback ? "Disable water trial rollback" : "Water trial rollback",
        {{"MBXGPUWaterTrialRollback", !baseOpt.gpuWaterTrialRollback}});

    if (ctx.flexibleWater)
    {
      add(baseOpt.gpuWaterPermanentFieldOverlap ? "Disable water permanent-field overlap"
                                                : "Water permanent-field overlap",
          {{"MBXGPUWaterPermanentFieldOverlap", !baseOpt.gpuWaterPermanentFieldOverlap}});
    }
    else
    {
      const bool isLocked = system.mbx.acceleration.locked("MBXGPUWaterPermanentFieldOverlap");
      excluded.push_back(
          makeExcluded("Water permanent-field overlap", "stage2", {{"MBXGPUWaterPermanentFieldOverlap", true}},
                       {{"MBXGPUWaterPermanentFieldOverlap", true}}, isLocked ? "locked" : "unsupported",
                       isLocked ? "Explicitly locked option MBXGPUWaterPermanentFieldOverlap"
                                : "Rigid bulk water supports manual opt-in only; kept OFF in Auto/AutoTune until "
                                  "separately benchmarked"));
    }

    add("No field reuse", {{"MBXGPUWaterIncrementalField", false}, {"MBXGPUWaterPermanentPairReuse", false}});
    add("No incremental field", {{"MBXGPUWaterIncrementalField", false}});
    add("All dipole sites", {{"MBXGPUWaterPolarizableSitesOnly", false}});
    add("Separate PCG updates", {{"MBXGPUWaterPCGFusion", false}});
    if (baseOpt.gpuInductionStreamOverlap) add("Real space first", {{"MBXGPUWaterPMEFirst", false}});
    if (baseOpt.gpuWaterConcurrentPIP) add("Sequential PIPs", {{"MBXGPUWaterConcurrentPIP", false}});
    add("Individual transfers",
        {{"MBXGPUWaterConcurrentPIP", false},
         {"MBXGPUPackedTermResults", false},
         {"MBXGPUWaterEvaluationGraph", false}});
  }

  if (baseOpt.tuneWater || baseOpt.tuneCO2)
    add("Single stream", {{"MBXGPUInductionStreamOverlap", false}, {"MBXGPUWaterPMEFirst", false}});

  if (baseOpt.tuneCO2)
  {
    if (!baseOpt.gpuCO2ESP) add("Prelayout influence", {{"MBXGPUPrelayoutInfluence", true}});
    if (baseOpt.gpuInductionGraph) add("No graph reuse", {{"MBXGPUInductionGraphReuse", false}});
    if (!baseOpt.gpuCO2ESP && !std::getenv("MBX_GPU_CO2_SPLINE_REUSE"))
      add("Spline buffer reuse", {{"MBXGPUInductionGraphReuse", false}, {"MBXGPUCO2SplineReuse", true}});
    if (baseOpt.gpuFusedDimerRows && baseOpt.gpuLocalRealDispersion && baseOpt.gpuReciprocalDispersion &&
        baseOpt.localMonomerEnergy && baseOpt.localCO2Clusters)
      add(baseOpt.gpuPackedTermResults ? "Individual CO2 transfers" : "Packed CO2 transfers",
          {{"MBXGPUPackedTermResults", !baseOpt.gpuPackedTermResults}});
    // Match co2_pair_tensor_cache.cuh workspace limits (3 sites per CO2).
    if (baseOpt.tunePairs && system.numberOfIntegerMolecules() <= 965)
    {
      add("Pair tensor reuse", {{"MBXGPUCO2PairTensorReuse", true}});
      if (system.numberOfIntegerMolecules() <= 682)
        add("Pair and permanent reuse",
            {{"MBXGPUCO2PairTensorReuse", true}, {"MBXGPUCO2PermanentPairReuse", true}});
    }
  }

  if (system.forceField.mbxCBMC.gpuTrialEnergies && baseOpt.gpuCBMCReusePacking)
    add("Repack CBMC trials", {{"MBXGPUCBMCReusePacking", false}});
  if (baseOpt.tuneGeneric)
    add("Native cluster cache toggle", {{"MBXMixtureClusterCache", !baseOpt.genericLocalClusters}});
}

struct Step
{
  Move::Types move;
  std::size_t component, molecules, draws;
  double accepted, energy;
  std::optional<double> delta;
  std::optional<double> uniformDraw;
  std::optional<double> acceptanceProbability;
};

struct Replay
{
  std::vector<Step> trajectory;
  std::vector<double> coordinates;
  std::array<double, 7> terms{};
  double ms{};
  std::size_t warmSteps{};
  std::size_t evaluations{}, gpuCalls{}, fallback{}, reused{}, packed{}, cbmc{};
  MBXEngine::Statistics timedStats{};
  std::string error;
};

double acceptedCount(const MCMoveStatistics& stats, Move::Types move)
{
  if (move == Move::Types::Count) return 0;
  return std::visit(
      [](const auto& count) -> double
      {
        const auto a = count.totalAccepted;
        if constexpr (requires { a.x; })
          return a.x + a.y + a.z;
        else
          return a;
      },
      stats[move]);
}

// Each pilot has its own engine, TLS CUDA workspace, optional pinned window and
// RNG. Do not invoke the driver, output, property collection or step-size adaptation.
Replay runProbe(const System& initial, const RouteContext& ctx, const Changes& changes, std::size_t seed)
{
  Replay result;
  std::jthread worker(
      [&]
      {
        try
        {
          auto scratch = std::make_unique<System>(initial);
          System& s = *scratch;
          auto& a = s.mbx.acceleration;
          std::string applyError;
          if (!a.applyTunedOverrides(changes, ctx.useGPUPME, ctx.flexibleWater, ctx.flexibleBulkPCG, ctx.dedicatedGPU,
                                     ctx.rigidBulkPCG, ctx.rigidDispersionBaseSupported, &applyError))
            throw std::invalid_argument(applyError);
          s.forceField.mbxCBMC.gpuReusePacking = a.gpuCBMCReusePacking;
          s.writeEnergyLog = false;
          a.probing = true;
          s.mbx.engine.clear();
          s.mbx.engine.statistics = {};
          s.runningEnergies = s.computeTotalEnergies();
          RandomNumber rng(seed);
          std::size_t fractional{};
          const auto warm = std::min<std::size_t>(32, a.tuneSteps / 4);
          result.warmSteps = warm;
          result.trajectory.reserve(warm + a.tuneSteps);
          using Clock = std::chrono::steady_clock;
          Clock::time_point start{};
          MBXEngine::Statistics statsAtTimedStart{};
          const auto& counters = s.mbx.engine.statistics;
          {
            struct Pin
            {
              System* owner;
              ~Pin()
              {
                if (owner) owner->endMBXTrialWindow();
              }
            } pin{a.localMonomerEnergy && s.beginMBXTrialWindow() ? &s : nullptr};
            for (std::size_t i = 0; i < warm + a.tuneSteps; ++i)
            {
              if (i == warm)
              {
                statsAtTimedStart = counters;
                start = Clock::now();
              }
              (void)rng.randomPairAdjacentIntegers(1);
              const auto k = s.randomComponent(rng);
              a.probeDelta.reset();
              a.probeDraw.reset();
              a.probeAcceptance.reset();
              const auto move = MC_Moves::performRandomMoveProduction(rng, s, s, k, fractional, 0);
              if (i >= warm &&
                  (move == Move::Types::SwapCBMC || move == Move::Types::ReinsertionCBMC ||
                   move == Move::Types::SwapMultiTrialCBMC || move == Move::Types::ReinsertionMultiTrialCBMC))
                ++result.cbmc;
              const double energy = s.runningEnergies.potentialEnergy() * Units::EnergyToKCalPerMol;
              if (!isFiniteValue(energy)) throw std::runtime_error("nonfinite retained energy");
              result.trajectory.push_back(
                  {move, k, s.numberOfIntegerMolecules(), rng.count,
                   acceptedCount(s.mc_moves_statistics, move) +
                       acceptedCount(s.components[k].mc_moves_statistics, move),
                   energy, a.probeDelta, a.probeDraw, a.probeAcceptance});
            }
            result.ms = std::chrono::duration<double, std::milli>(Clock::now() - start).count() /
                        static_cast<double>(a.tuneSteps);
            result.timedStats = counters.since(statsAtTimedStart);
            // (the evaluations that reached MBX. The energies that were remembered are counted apart in 'exactHits' and
            // are no part of these: taken off here as well, a sample with as many of them as evaluations counted none,
            // and one with more wrapped around, so that a candidate was refused or taken for the wrong reason)
            result.evaluations = result.timedStats.exactCalls;
            result.gpuCalls = result.timedStats.gpuPMECalls;
            result.packed = result.timedStats.packedTermCalls;
            result.fallback =
                result.timedStats.gpuFrameworkFallbacks + result.timedStats.pairFallbacks +
                result.timedStats.realDispNativeBaseFallbacks + result.timedStats.realDispGPUFallbacks +
                result.timedStats.realDispGPUNative + result.timedStats.realDispUnsupported +
                result.timedStats.recipDispGPUFallbacks + result.timedStats.pcgGraphFallbacks +
                result.timedStats.evalGraphRejected;
            result.reused = result.timedStats.genericReused[0] + result.timedStats.genericReused[1];
          }
          for (const auto& atom : s.spanOfMoleculeAtoms())
            for (double xyz : {atom.position.x, atom.position.y, atom.position.z}) result.coordinates.push_back(xyz);
          for (const auto& row : s.simulationBox.cell.mm)
            for (int j = 0; j < 3; ++j) result.coordinates.push_back(row[j]);
          s.mbx.reuseStateEnergy = false;
          s.mbx.engine.clear();
          (void)s.mbxEnergy(0, {}, {}, &result.terms);
          if (!std::ranges::all_of(result.terms, [](double v) { return isFiniteValue(v); }))
            throw std::runtime_error("nonfinite MBX component");
        }
        catch (const std::exception& e)
        {
          result.error = e.what();
        }
        catch (...)
        {
          result.error = "probe failed";
        }
      });
  worker.join();
  return result;
}

JSON formatMismatch(std::size_t stepIndex, std::size_t warmSteps, const Step& refStep, const Step& trialStep,
                    std::string_view reason)
{
  JSON info = {{"step", stepIndex},
               {"phase", stepIndex < warmSteps ? "warmup" : "timed"},
               {"move", Move::moveNames[std::to_underlying(trialStep.move)]},
               {"reference_move", Move::moveNames[std::to_underlying(refStep.move)]},
               {"reference_rng_draws", refStep.draws},
               {"trial_rng_draws", trialStep.draws},
               {"reason", std::string(reason)}};
  const auto draw = trialStep.uniformDraw ? trialStep.uniformDraw : refStep.uniformDraw;
  const auto prob = trialStep.acceptanceProbability ? trialStep.acceptanceProbability : refStep.acceptanceProbability;
  info["uniform_draw"] = draw ? JSON(*draw) : JSON(nullptr);
  info["acceptance_probability"] = prob ? JSON(*prob) : JSON(nullptr);
  return info;
}

JSON summarizeTimedExecution(const Replay& r)
{
  const auto& st = r.timedStats;
  const std::size_t realFullCPU = st.realDispFull >= st.realDispGPUBases ? st.realDispFull - st.realDispGPUBases : 0uz;
  return {{"uncached_evaluations", r.evaluations},
          {"gpu_pme_calls", r.gpuCalls},
          {"pcg_calls", st.pcgCalls},
          {"pcg_iterations", st.pcgIterations},
          {"warm_start_hits", st.warmStartHits},
          {"warm_start_cold", st.warmStartCold},
          {"pcg_device_checks", st.pcgDeviceChecks},
          {"pcg_host_polls", st.pcgHostPolls},
          {"pcg_graph_captures", st.pcgGraphCaptures},
          {"pcg_graph_replays", st.pcgGraphReplays},
          {"conditional_graph_launches", st.condGraphLaunches},
          {"conditional_graph_active_steps", st.condGraphActiveSteps},
          {"evaluation_graph_launches", st.evalGraphLaunches},
          {"resident_partial_uploads", st.residentPartialUploads},
          {"resident_site_copies", st.residentSiteCopies},
          {"permanent_field_overlaps", st.permanentFieldOverlaps},
          {"trial_rollback_front", st.pairRetainedFront},
          {"trial_rollback_restored", st.pairRestoredSlots},
          {"real_dispersion_full_total", st.realDispFull},
          {"real_dispersion_full_cpu", realFullCPU},
          {"real_dispersion_full_gpu", st.realDispGPUBases},
          {"real_dispersion_gpu_attempted_fallbacks", st.realDispNativeBaseFallbacks},
          {"real_dispersion_incremental_updates", st.realDispUpdates},
          {"real_dispersion_incremental_gpu", st.realDispGPUDeltas},
          {"reciprocal_dispersion_gpu_deltas", st.recipDispGPUDeltas},
          {"reciprocal_dispersion_gpu_bases", st.recipDispGPUBases},
          {"reciprocal_dispersion_gpu_fallbacks", st.recipDispGPUFallbacks},
          {"packed_evaluations", st.packedEvaluations},
          {"packed_single_all_four", st.packedSingleAllFour}};
}

void compare(const Replay& ref, const Replay& trial, Candidate& c)
{
  const auto failValidation = [&](std::string msg, JSON mismatch = {})
  {
    c.status = "validation_failed";
    c.rejection = std::move(msg);
    if (!mismatch.empty() && c.firstMismatch.empty()) c.firstMismatch = std::move(mismatch);
  };
  const auto failUnexercised = [&](std::string msg)
  {
    c.status = "unexercised";
    c.rejection = std::move(msg);
  };

  if (!trial.error.empty()) return failValidation(trial.error);
  if (trial.trajectory.size() != ref.trajectory.size())
    return failValidation("trajectory step count changed");

  const Changes& activeDiff = c.stepDelta;
  const bool dispersionOnly =
      activeDiff.size() == 1 && activeDiff.contains("MBXGPURigidWaterDispersionRebuilds");
  const double energyGate = dispersionOnly ? 1.0e-11 : 1.0e-8;

  for (std::size_t i = 0; i < trial.trajectory.size(); ++i)
  {
    const auto& x = ref.trajectory[i];
    const auto& y = trial.trajectory[i];
    if (x.move != y.move || x.component != y.component)
      return failValidation("move or component mismatch",
                            formatMismatch(i, ref.warmSteps, x, y, "move or component diverged"));
    if (x.draws != y.draws)
      return failValidation("random number consumption mismatch",
                            formatMismatch(i, ref.warmSteps, x, y, "RNG draw count diverged"));
    if (x.accepted != y.accepted || x.molecules != y.molecules)
      return failValidation("step acceptance or particle count mismatch",
                            formatMismatch(i, ref.warmSteps, x, y, "step acceptance or molecule count diverged"));
    if (x.delta.has_value() != y.delta.has_value() ||
        (x.delta && (!isFiniteValue(*x.delta) || !isFiniteValue(*y.delta))))
      return failValidation("missing or nonfinite delayed-acceptance energy",
                            formatMismatch(i, ref.warmSteps, x, y, "missing or nonfinite DA delta U"));
    if (x.delta)
    {
      const double dErr = std::abs(*x.delta - *y.delta);
      c.maxError = std::max(c.maxError, dErr);
      if (dErr > energyGate && c.firstMismatch.empty())
        c.firstMismatch = formatMismatch(i, ref.warmSteps, x, y,
                                         std::format("|delta(dU)| = {:.4e} > {:.1e} kcal/mol", dErr, energyGate));
    }
    const double eErr = std::abs(x.energy - y.energy);
    c.maxError = std::max(c.maxError, eErr);
    if (eErr > energyGate && c.firstMismatch.empty())
      c.firstMismatch = formatMismatch(i, ref.warmSteps, x, y,
                                       std::format("|delta(E)| = {:.4e} > {:.1e} kcal/mol", eErr, energyGate));
  }

  if (trial.coordinates != ref.coordinates)
  {
    const auto& lastRef = ref.trajectory.back();
    const auto& lastTrial = trial.trajectory.back();
    return failValidation("final coordinates or cell mismatch",
                          formatMismatch(trial.trajectory.size() - 1, ref.warmSteps, lastRef, lastTrial,
                                         "final atomic coordinates or cell matrix diverged"));
  }
  if (trial.evaluations != ref.evaluations || trial.fallback > ref.fallback || trial.gpuCalls < ref.gpuCalls)
  {
    const auto& lastRef = ref.trajectory.back();
    const auto& lastTrial = trial.trajectory.back();
    return failValidation("MBX evaluation count, fallback count or device path changed",
                          formatMismatch(trial.trajectory.size() - 1, ref.warmSteps, lastRef, lastTrial,
                                         "uncached MBX evaluations, fallbacks or GPU call count changed"));
  }

  for (std::size_t i = 0; i < ref.terms.size(); ++i)
  {
    const double err = std::abs(ref.terms[i] - trial.terms[i]);
    c.maxError = std::max(c.maxError, err);
    if (err > energyGate && c.firstMismatch.empty())
    {
      // This cold evaluation is outside the trajectory and consumes no MC draw.
      c.firstMismatch = {{"phase", "final_cold_evaluation"},
                         {"term_index", i},
                         {"reference_kcal_mol", ref.terms[i]},
                         {"trial_kcal_mol", trial.terms[i]},
                         {"reason", std::format("MBX term {} error {:.4e} > {:.1e} kcal/mol", i, err, energyGate)}};
    }
  }
  c.maxDispersionError =
      std::max(c.maxDispersionError, std::abs(ref.terms[MBXEngine::Dispersion] - trial.terms[MBXEngine::Dispersion]));
  c.maxPCGError = std::max(
      {c.maxPCGError,
       std::abs(ref.terms[MBXEngine::PermanentElectrostatics] - trial.terms[MBXEngine::PermanentElectrostatics]),
       std::abs(ref.terms[MBXEngine::InducedElectrostatics] - trial.terms[MBXEngine::InducedElectrostatics]),
       std::abs((ref.terms[MBXEngine::PermanentElectrostatics] + ref.terms[MBXEngine::InducedElectrostatics]) -
                (trial.terms[MBXEngine::PermanentElectrostatics] + trial.terms[MBXEngine::InducedElectrostatics]))});

  if (c.maxError > 1.0e-8)
    return failValidation("energy mismatch exceeded 1e-8 kcal/mol/box", c.firstMismatch);
  if (dispersionOnly && (c.maxDispersionError > 1.0e-11 || c.maxError > 1.0e-11))
    return failValidation("dispersion-only energy mismatch exceeded 1e-11 kcal/mol/box", c.firstMismatch);

  c.executionSummary = summarizeTimedExecution(trial);
  if (activeDiff.empty())
  {
    c.status = "measured";
    return;
  }

  // Verify every changed code path actually executed during the timed window.
  const auto& st = trial.timedStats;
  const auto& rst = ref.timedStats;
  auto boolOpt = [&](const char* k) -> std::optional<bool>
  {
    const auto it = activeDiff.find(k);
    if (it == activeDiff.end() || !std::holds_alternative<bool>(it->second)) return std::nullopt;
    return std::get<bool>(it->second);
  };
  auto intOpt = [&](const char* k) -> std::optional<int>
  {
    const auto it = activeDiff.find(k);
    if (it == activeDiff.end() || !std::holds_alternative<int>(it->second)) return std::nullopt;
    return std::get<int>(it->second);
  };

  if (const auto warm = boolOpt("MBXGPUInductionWarmStart"))
  {
    if (*warm && st.warmStartHits == 0) return failUnexercised("no warm-start hit in timed sample");
    if (!*warm && rst.warmStartHits == 0) return failUnexercised("baseline had no warm-start hit in timed sample");
  }
  if (const auto disp = boolOpt("MBXGPURigidWaterDispersionRebuilds"))
  {
    if (st.realDispFull == 0) return failUnexercised("no full real-space dispersion rebuild in timed sample");
    if (st.realDispNativeBaseFallbacks > 0 || st.realDispUnsupported > 0)
      return failValidation("real-space dispersion full rebuild fell back to CPU");
    if (*disp && st.realDispGPUBases != st.realDispFull)
      return failUnexercised("GPU full real-space dispersion rebuild did not execute");
    if (!*disp && (rst.realDispGPUBases == 0 || st.realDispGPUBases != 0))
      return failUnexercised("baseline GPU full dispersion rebuild counter missing");
  }
  if (const auto devConv = boolOpt("MBXGPUInductionDeviceConvergence"))
  {
    if (st.pcgCalls == 0) return failUnexercised("no molecular PCG solve in timed sample");
    if (*devConv && st.pcgDeviceChecks == 0) return failUnexercised("no GPU convergence check in timed sample");
    if (!*devConv && rst.pcgDeviceChecks == 0)
      return failUnexercised("baseline had no GPU convergence check in timed sample");
  }
  if (const auto poll = intOpt("MBXGPUInductionPollInterval"))
  {
    if (st.pcgCalls == 0) return failUnexercised("no molecular PCG solve in timed sample");
    if (*poll > 0 && st.pcgHostPolls == 0)
      return failUnexercised("no host PCG poll executed in timed sample");
  }
  if (const auto cond = boolOpt("MBXGPUInductionConditionalGraph"))
  {
    if (*cond && st.condGraphLaunches == 0) return failUnexercised("no conditional PCG graph launch in timed sample");
    if (!*cond && (rst.condGraphLaunches == 0 || st.condGraphLaunches != 0))
      return failUnexercised("baseline conditional PCG graph toggle did not change launch path");
  }
  if (const auto res = boolOpt("MBXGPUResidentWaterState"))
  {
    if (*res && st.residentSiteCopies == 0 && st.residentPartialUploads == 0)
      return failUnexercised("no resident water state update in timed sample");
    if (!*res && ((rst.residentSiteCopies == 0 && rst.residentPartialUploads == 0) ||
                  st.residentSiteCopies != 0 || st.residentPartialUploads != 0))
      return failUnexercised("resident water state updates did not switch off in timed sample");
  }
  if (const auto evalGraph = boolOpt("MBXGPUWaterEvaluationGraph"))
  {
    if (*evalGraph && (st.evalGraphLaunches == 0 || st.evalGraphRejected > 0))
      return failUnexercised("no water evaluation graph launch in timed sample");
    if (!*evalGraph && (rst.evalGraphLaunches == 0 || st.evalGraphLaunches != 0))
      return failUnexercised("water evaluation graph launches did not switch off in timed sample");
  }
  if (const auto rollback = boolOpt("MBXGPUWaterTrialRollback"))
  {
    if (*rollback && (st.pairRetainedFront + st.pairRestoredSlots) == 0)
      return failUnexercised("no water trial rollback slot retained or restored in timed sample");
    if (!*rollback && ((rst.pairRetainedFront == 0 && rst.pairRestoredSlots == 0) ||
                       st.pairRetainedFront != 0 || st.pairRestoredSlots != 0))
      return failUnexercised("water trial rollback did not switch off in timed sample");
  }
  if (const auto permOverlap = boolOpt("MBXGPUWaterPermanentFieldOverlap"))
  {
    if (*permOverlap && st.permanentFieldOverlaps == 0)
      return failUnexercised("no permanent-field stream overlap in timed sample");
    if (!*permOverlap && (rst.permanentFieldOverlaps == 0 || st.permanentFieldOverlaps != 0))
      return failUnexercised("permanent-field stream overlap did not switch off in timed sample");
  }
  if (const auto packed = boolOpt("MBXGPUPackedTermResults"))
  {
    if (*packed && !trial.packed) return failUnexercised("no eligible packed energy transfer");
    if (!*packed && !ref.packed) return failUnexercised("baseline had no packed energy transfer");
  }
  if (activeDiff.contains("MBXGPUCBMCReusePacking") && !trial.cbmc)
    return failUnexercised("no CBMC trial in timed sample");
  if (const auto mix = boolOpt("MBXMixtureClusterCache"))
  {
    if (*mix && !trial.reused) return failUnexercised("no native cluster reuse");
    if (!*mix && !ref.reused) return failUnexercised("baseline had no native cluster reuse");
  }
  if (trial.evaluations == 0) return failUnexercised("no uncached MBX evaluation in timed sample");

  c.status = "measured";
}

double meanTiming(const Candidate& c)
{
  return c.timings.empty()
             ? 0.0
             : std::accumulate(c.timings.begin(), c.timings.end(), 0.0) / static_cast<double>(c.timings.size());
}

JSON candidateJson(const Candidate& c, const Candidate* baseline, std::size_t repeats)
{
  const bool eligible = c.status == "measured" && c.timings.size() == repeats;
  JSON item = {{"name", c.name},
               {"stage", c.stage},
               {"status", c.status},
               {"overrides", changesToJson(c.delta)},
               {"eligible", eligible},
               {"ms_per_step", c.timings},
               {"max_energy_error_kcal_mol", c.maxError},
               {"max_dispersion_error_kcal_mol", c.maxDispersionError},
               {"max_pcg_electrostatics_error_kcal_mol", c.maxPCGError},
               {"uncached_evaluations", c.evaluations},
               {"gpu_pme_calls", c.gpuCalls},
               {"exclusion", c.rejection}};
  if (!c.firstMismatch.empty()) item["first_mismatch"] = c.firstMismatch;
  if (!c.executionSummary.empty()) item["timed_execution"] = c.executionSummary;
  if (eligible)
  {
    item["mean_ms_per_step"] = meanTiming(c);
    if (baseline && baseline->timings.size() == repeats)
    {
      std::size_t wins = 0;
      for (std::size_t j = 0; j < repeats; ++j) wins += c.timings[j] < baseline->timings[j];
      item["faster_than_baseline_repeats"] = wins;
      if (baseline->delta.empty()) item["faster_than_auto_repeats"] = wins;
    }
  }
  return item;
}

bool runComparisonBlock(const System& system, const RouteContext& ctx, std::vector<Candidate>& entries,
                        std::size_t pilotSeed, std::size_t repeats, std::optional<Replay>& firstBaselineReplay,
                        std::string& fatalReason)
{
  std::optional<Replay> blockReference;
  for (std::size_t round = 0; round < repeats; ++round)
  {
    for (std::size_t i = 0; i < entries.size(); ++i)
    {
      auto& c = entries[round % 2 ? entries.size() - 1 - i : i];
      if (!c.rejection.empty()) continue;
      if (GracefulShutdown::requested())
      {
        fatalReason = "shutdown requested";
        return false;
      }
      const auto trial = runProbe(system, ctx, c.delta, pilotSeed);
      if (!blockReference)
      {
        if (!trial.error.empty())
        {
          fatalReason = "Auto trial failed: " + trial.error;
          return false;
        }
        const auto& opt = system.mbx.acceleration;
        if (trial.evaluations < 2 || ((opt.tuneWater || opt.tuneCO2) && !trial.gpuCalls))
        {
          fatalReason = std::format("Auto pilot needs at least two uncached MBX evaluations and active CUDA "
                                    "electrostatics for dedicated GPU routes (evaluations={}, GPU calls={})",
                                    trial.evaluations, trial.gpuCalls);
          return false;
        }
        blockReference = trial;
        if (!firstBaselineReplay) firstBaselineReplay = trial;
      }
      compare(*blockReference, trial, c);
      if (c.rejection.empty())
      {
        c.evaluations = trial.evaluations;
        c.gpuCalls = trial.gpuCalls;
        c.timings.push_back(trial.ms);
      }
    }
  }
  return entries.front().status == "measured" && entries.front().timings.size() == repeats;
}

// Separate isolated micro-probe for full real-space dispersion rebuilds when a short pilot had 0 full rebuilds.
// Never weighted arbitrarily into step winners and never treated as zero cost.
JSON measureDispersionRebuildProbe(const System& initial, const RouteContext& ctx, const Changes& baseChanges,
                                   std::size_t repeats)
{
  constexpr auto key = "MBXGPURigidWaterDispersionRebuilds";
  if (initial.mbx.acceleration.locked(key))
    return {{"status", "locked"}, {"reason", "Explicitly locked option MBXGPURigidWaterDispersionRebuilds"},
            {"weighted_into_step_winner", false}};

  struct SideMeasurement
  {
    bool ok{};
    std::string error;
    double meanPairMs{};
    std::vector<double> pairMs;
    std::size_t fullRebuilds{}, gpuBases{}, baseFallbacks{};
    std::vector<MBXEngine::Terms> terms;
  };

  auto measureSide = [&](bool gpuRebuilds) -> SideMeasurement
  {
    SideMeasurement out;
    std::jthread worker(
        [&]
        {
          try
          {
            auto scratch = std::make_unique<System>(initial);
            System& s = *scratch;
            auto& a = s.mbx.acceleration;
            Changes sideChanges = baseChanges;
            sideChanges["MBXGPURigidWaterDispersionRebuilds"] = gpuRebuilds;
            std::string reason;
            if (!a.applyTunedOverrides(sideChanges, ctx.useGPUPME, ctx.flexibleWater, ctx.flexibleBulkPCG,
                                       ctx.dedicatedGPU, ctx.rigidBulkPCG, ctx.rigidDispersionBaseSupported, &reason))
              throw std::invalid_argument(reason);
            s.writeEnergyLog = false;
            s.mbx.reuseStateEnergy = false;
            s.mbx.engine.clear();
            s.mbx.engine.statistics = {};
            std::array<double, 7> initialTerms{};
            // Populate identical initial caches on both sides before timing cell-change & restore rebuilds.
            (void)s.mbxEnergy(0, {}, {}, &initialTerms);

            double scale = a.gpuWaterESP ? (1.0 - 1.0e-4) : (1.0 + 1.0e-4);
            if (!MC_Moves::volumeTrialBoxFitsCutOffs(s, s.simulationBox.scaled(scale)))
              scale = a.gpuWaterESP ? (1.0 - 2.0e-5) : (1.0 + 2.0e-5);
            if (!MC_Moves::volumeTrialBoxFitsCutOffs(s, s.simulationBox.scaled(scale)))
              throw std::runtime_error("no valid isotropic cell perturbation fits cutoffs for dispersion probe");

            using Clock = std::chrono::steady_clock;
            const auto statsBefore = s.mbx.engine.statistics;
            out.terms.resize(2 * repeats);
            for (std::size_t r = 0; r < repeats; ++r)
            {
              const auto saved = MC_Moves::saveVolumeState(s);
              const SimulationBox strainedBox = s.simulationBox.scaled(scale);
              auto scaled = s.scaledCenterOfMassPositions(s.simulationBox, strainedBox);
              const auto t0 = Clock::now();
              s.simulationBox = strainedBox;
              s.moleculeData = std::move(scaled.first);
              std::ranges::copy(scaled.second, s.spanOfMoleculeAtoms().begin());
              (void)s.mbxEnergy(0, {}, {}, &out.terms[2 * r]);
              MC_Moves::restoreVolumeState(s, saved);
              (void)s.mbxEnergy(0, {}, {}, &out.terms[2 * r + 1]);
              const double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
              out.pairMs.push_back(ms);
            }
            const auto deltaStats = s.mbx.engine.statistics.since(statsBefore);
            out.fullRebuilds = deltaStats.realDispFull;
            out.gpuBases = deltaStats.realDispGPUBases;
            out.baseFallbacks = deltaStats.realDispNativeBaseFallbacks;
            out.meanPairMs =
                std::accumulate(out.pairMs.begin(), out.pairMs.end(), 0.0) / static_cast<double>(out.pairMs.size());
            out.ok = true;
          }
          catch (const std::exception& e)
          {
            out.error = e.what();
          }
          catch (...)
          {
            out.error = "dispersion rebuild probe failed";
          }
        });
    worker.join();
    return out;
  };

  const auto cpuOff = measureSide(false);
  const auto gpuOn = measureSide(true);
  JSON probe = {{"triggered_reason", "zero full real-space dispersion rebuilds during timed pilot window"},
                {"observed_pilot_full_rebuilds", 0},
                {"observed_pilot_rebuild_frequency_per_step", 0.0},
                {"weighted_into_step_winner", false},
                {"dispersion_gate_kcal_mol", 1.0e-11}};
  if (!cpuOff.ok || !gpuOn.ok)
  {
    probe["status"] = "failed";
    probe["cpu_off_error"] = cpuOff.error;
    probe["gpu_on_error"] = gpuOn.error;
    return probe;
  }
  // Compare both box states on every repetition. The retained MBX energy of
  // a rigid water box excludes 1B. A maximum over components is a different statistic.
  double dispErr = 0.0;
  double maxTotalErr = 0.0;
  double maxComponentErr = 0.0;
  for (std::size_t i = 0; i < cpuOff.terms.size(); ++i)
  {
    const auto& cpu = cpuOff.terms[i];
    const auto& gpu = gpuOn.terms[i];
    const double totalErr = std::abs(MBXEngine::retainedEnergy(cpu) - MBXEngine::retainedEnergy(gpu));
    if (!isFiniteValue(totalErr) || !std::ranges::all_of(cpu, [](double v) { return isFiniteValue(v); }) ||
        !std::ranges::all_of(gpu, [](double v) { return isFiniteValue(v); }))
    {
      probe["status"] = "validation_failed";
      probe["passed_accuracy_gate"] = false;
      probe["reason"] = "nonfinite dispersion probe energy";
      probe["failed_state_index"] = i;
      return probe;
    }
    maxTotalErr = std::max(maxTotalErr, totalErr);
    dispErr = std::max(dispErr, std::abs(cpu[MBXEngine::Dispersion] - gpu[MBXEngine::Dispersion]));
    for (std::size_t k = 0; k < cpu.size(); ++k)
      maxComponentErr = std::max(maxComponentErr, std::abs(cpu[k] - gpu[k]));
  }
  probe["compared_states"] = cpuOff.terms.size();
  probe["timing_scope"] = "cell update, two complete MBX evaluations and cell restoration";
  probe["max_component_error_kcal_mol"] = maxComponentErr;
  const bool countersValid = cpuOff.fullRebuilds >= 2 * repeats && cpuOff.gpuBases == 0 &&
                             gpuOn.fullRebuilds == cpuOff.fullRebuilds && gpuOn.gpuBases == gpuOn.fullRebuilds &&
                             gpuOn.baseFallbacks == 0;
  const bool accuracyOk = isFiniteValue(dispErr) && isFiniteValue(maxTotalErr) && dispErr <= 1.0e-11 &&
                          maxTotalErr <= 1.0e-8 && maxComponentErr <= 1.0e-8;
  probe["status"] = (countersValid && accuracyOk) ? "measured" : "validation_failed";
  probe["full_rebuilds_per_mode"] = gpuOn.fullRebuilds;
  probe["cpu_off"] = {{"full_rebuilds_cpu", cpuOff.fullRebuilds - cpuOff.gpuBases},
                      {"full_rebuilds_gpu", cpuOff.gpuBases},
                      {"cell_change_restore_ms", cpuOff.pairMs},
                      {"mean_cell_change_restore_ms", cpuOff.meanPairMs}};
  probe["gpu_on"] = {{"full_rebuilds_cpu", gpuOn.fullRebuilds - gpuOn.gpuBases},
                     {"full_rebuilds_gpu", gpuOn.gpuBases},
                     {"gpu_attempted_fallbacks", gpuOn.baseFallbacks},
                     {"cell_change_restore_ms", gpuOn.pairMs},
                     {"mean_cell_change_restore_ms", gpuOn.meanPairMs}};
  probe["max_dispersion_error_kcal_mol"] = dispErr;
  probe["max_total_error_kcal_mol"] = maxTotalErr;
  probe["passed_accuracy_gate"] = accuracyOk;
  return probe;
}

// Separate pressure estimator benchmark on an isolated clone calling System::updateMolecularPressureForMC().
// Uses the exact production sampling cadence of MonteCarlo::sampleProductionProperties (sampleIndex % 10 == 0 ||
// sampleIndex % printEvery == 0), distinct from NPT volume moves and never double-counted with move timings.
JSON measurePressure(const System& initial, std::size_t printEvery, std::size_t productionCycles)
{
  const auto& opt = initial.mbx.acceleration;
  const std::size_t periodPrint = std::max<std::size_t>(1, printEvery);
  const std::size_t lcmPeriod = std::lcm(std::size_t{10}, periodPrint);
  const double asymptoticSamplesPerCycle =
      (1.0 / 10.0) + (1.0 / static_cast<double>(periodPrint)) - (1.0 / static_cast<double>(lcmPeriod));
  std::size_t scheduledSamples = 0;
  if (productionCycles > 0)
  {
    const auto multiples = [&](std::size_t step) { return ((productionCycles - 1uz) / step) + 1uz; };
    scheduledSamples = multiples(10uz) + multiples(periodPrint) - multiples(lcmPeriod);
  }
  const double samplesPerCycle =
      productionCycles > 0 ? static_cast<double>(scheduledSamples) / static_cast<double>(productionCycles)
                           : asymptoticSamplesPerCycle;

  JSON out = {
      {"cadence_rule", "sampleIndex % 10 == 0 || sampleIndex % printEvery == 0 (once per matching cycle)"},
      {"print_every", periodPrint},
      {"production_cycles", productionCycles},
      {"scheduled_production_samples", scheduledSamples},
      {"samples_per_cycle", samplesPerCycle},
      {"asymptotic_samples_per_cycle", asymptoticSamplesPerCycle},
      {"volume_move_probability", initial.mc_moves_probabilities.getProbability(Move::Types::VolumeChange)},
      {"distinct_from_volume_moves", true},
      {"included_in_move_ms_per_step", false},
      {"auto_switch_requested", opt.autoTunePressure},
      {"applied", false},
      {"units",
       {{"pressure_pa", "Pa"},
        {"pressure_bar", "bar"},
        {"isotropic_virial_kcal_mol", "kcal/mol"},
        {"virial_trace_kcal_mol", "kcal/mol"}}}};

  if (!initial.usesMBX() || initial.framework.has_value() || !initial.mbx.mutualInduction ||
      initial.numberOfIntegerMolecules() == 0)
  {
    out["status"] = "skipped";
    out["reason"] = initial.framework.has_value()
                        ? "rigid framework reports no molecular pressure"
                        : "requires non-empty bulk MBX system with mutual induction";
    return out;
  }

  const bool bulkWater =
      !initial.hasExternalField && initial.components.size() == 1 && initial.components.front().name == "h2o";
  if (!bulkWater)
  {
    out["status"] = "skipped";
    out["reason"] = "GPU isotropic vs native pressure comparison applies to pure bulk MB-pol water";
    return out;
  }

  struct EstimatorSpec
  {
    std::string id;
    bool rigidGPU{};
    bool flexGPU{};
    bool activeInBaseline{};
  };
  std::vector<EstimatorSpec> specs;
  const bool baselineIsotropic = initial.usesIsotropicMBXPressure();

  if (opt.gpuWaterESP)
  {
    // ESP has no analytic tensor; never create a native gradient candidate on ESP.
    specs.push_back({"gpu_isotropic_esp", initial.mbx.gpuRigidWaterPressureVirial,
                     initial.mbx.gpuFlexibleWaterPressureVirial, true});
    out["native_gradient_candidate"] = "excluded (water ESP has no analytic gradient pressure)";
  }
  else
  {
    // PME: measure compatible GPU isotropic and native analytic estimators from the identical snapshot.
    bool canRunGPUIsotropic = false;
    if (initial.mbx.flexibleWater)
    {
      try
      {
        MBXEngine::requireGPUPME();
        const char* fullEnv = std::getenv("MBX_GPU_ELECTROSTATICS");
        canRunGPUIsotropic = fullEnv && std::string_view(fullEnv) == "1";
      }
      catch (const std::exception&)
      {
        canRunGPUIsotropic = false;
      }
    }
    else
    {
      canRunGPUIsotropic = initial.components.front().rigid && !initial.components.front().swappable &&
                           initial.mbx.useGPUPME && !opt.genericElectrostatics && !opt.mixedMolecularPCG;
    }
    if (canRunGPUIsotropic)
    {
      specs.push_back({"gpu_isotropic_pme", !initial.mbx.flexibleWater, initial.mbx.flexibleWater, baselineIsotropic});
    }
    specs.push_back({"native_analytic_pme", false, false, !baselineIsotropic});
  }

  struct SampledEstimator
  {
    std::string id;
    bool active{};
    bool ok{};
    std::string error;
    std::string backend;
    double firstMs{};
    std::vector<double> repeatMs;
    double repeatMeanMs{};
    double excessPa{}, excessBar{}, totalPa{}, totalBar{}, isoVirialKcalMol{}, virialTraceKcalMol{};
  };

  const std::size_t repeats = std::max<std::size_t>(2, opt.tuneRepeats);
  std::vector<SampledEstimator> measured;
  for (const auto& spec : specs)
  {
    SampledEstimator res{};
    res.id = spec.id;
    res.active = spec.activeInBaseline;
    std::jthread worker(
        [&]
        {
          try
          {
            auto scratch = std::make_unique<System>(initial);
            System& s = *scratch;
            s.writeEnergyLog = false;
            s.mbx.gpuRigidWaterPressureVirial = spec.rigidGPU;
            s.mbx.gpuFlexibleWaterPressureVirial = spec.flexGPU;
            s.mbx.engine.clear();
            s.mbx.pressureProbes = {};
            s.mbx.pressureTotals = {};
            using Clock = std::chrono::steady_clock;
            const auto tFirst = Clock::now();
            s.updateMolecularPressureForMC();
            res.firstMs = std::chrono::duration<double, std::milli>(Clock::now() - tFirst).count();
            for (std::size_t r = 0; r < repeats; ++r)
            {
              // Keep plans and allocations warm, but require a fresh energy at each endpoint.
              for (auto& probe : s.mbx.pressureProbes.side)
                if (probe) probe->forgetEnergies();
              const auto t0 = Clock::now();
              s.updateMolecularPressureForMC();
              res.repeatMs.push_back(std::chrono::duration<double, std::milli>(Clock::now() - t0).count());
            }
            res.repeatMeanMs = std::accumulate(res.repeatMs.begin(), res.repeatMs.end(), 0.0) /
                               static_cast<double>(res.repeatMs.size());
            res.backend = std::string(s.mbx.lastFlexiblePressureBackend);
            const double excessInternal =
                s.usesIsotropicMBXPressure() ? s.mbx.currentIsotropicExcessPressure.value_or(0.0)
                                             : (s.currentExcessPressureTensor.trace() / 3.0);
            const double idealInternal =
                static_cast<double>(s.numberOfIntegerMolecules()) / (s.beta * s.simulationBox.volume);
            const double totalInternal = idealInternal + excessInternal;
            res.excessPa = excessInternal * Units::PressureConversionFactor;
            res.excessBar = 1.0e-5 * res.excessPa;
            res.totalPa = totalInternal * Units::PressureConversionFactor;
            res.totalBar = 1.0e-5 * res.totalPa;
            res.isoVirialKcalMol = excessInternal * s.simulationBox.volume * Units::EnergyToKCalPerMol;
            res.virialTraceKcalMol = 3.0 * res.isoVirialKcalMol;
            res.ok = isFiniteValue(res.excessPa) && isFiniteValue(res.totalPa) && isFiniteValue(res.isoVirialKcalMol);
            if (!res.ok) res.error = "nonfinite pressure or virial";
          }
          catch (const std::exception& e)
          {
            res.error = e.what();
          }
          catch (...)
          {
            res.error = "pressure probe failed";
          }
        });
    worker.join();
    measured.push_back(std::move(res));
  }

  out["estimators"] = JSON::array();
  const SampledEstimator* activeEst = nullptr;
  const SampledEstimator* bestEst = nullptr;
  const SampledEstimator* gpuEst = nullptr;
  const SampledEstimator* cpuEst = nullptr;
  for (const auto& m : measured)
  {
    JSON row = {{"id", m.id},
                {"active_in_baseline", m.active},
                {"ok", m.ok},
                {"backend", m.backend},
                {"first_call_ms", m.firstMs},
                {"repeat_call_ms", m.repeatMs},
                {"repeat_mean_ms_per_sample", m.repeatMeanMs},
                {"estimated_ms_per_cycle", m.repeatMeanMs * samplesPerCycle},
                {"excess_pressure_pa", m.excessPa},
                {"excess_pressure_bar", m.excessBar},
                {"total_pressure_pa", m.totalPa},
                {"total_pressure_bar", m.totalBar},
                {"isotropic_virial_kcal_mol", m.isoVirialKcalMol},
                {"virial_trace_kcal_mol", m.virialTraceKcalMol}};
    if (!m.error.empty()) row["error"] = m.error;
    out["estimators"].push_back(std::move(row));
    if (m.active && m.ok) activeEst = &m;
    if (m.id.starts_with("gpu_isotropic") && m.ok && m.backend == "gpu_isotropic") gpuEst = &m;
    if (m.id.starts_with("native_analytic") && m.ok) cpuEst = &m;
    const bool usable = m.ok && (!m.id.starts_with("gpu_isotropic") || m.backend == "gpu_isotropic");
    if (usable && (!bestEst || m.repeatMeanMs < bestEst->repeatMeanMs)) bestEst = &m;
  }

  out["status"] = bestEst ? "measured" : "failed";
  if (gpuEst && cpuEst)
  {
    out["same_snapshot_difference"] = {
        {"gpu_minus_native_excess_pa", gpuEst->excessPa - cpuEst->excessPa},
        {"gpu_minus_native_excess_bar", gpuEst->excessBar - cpuEst->excessBar},
        {"abs_excess_pressure_pa", std::abs(gpuEst->excessPa - cpuEst->excessPa)},
        {"abs_excess_pressure_bar", std::abs(gpuEst->excessBar - cpuEst->excessBar)},
        {"abs_isotropic_virial_kcal_mol", std::abs(gpuEst->isoVirialKcalMol - cpuEst->isoVirialKcalMol)},
        {"abs_virial_trace_kcal_mol", std::abs(gpuEst->virialTraceKcalMol - cpuEst->virialTraceKcalMol)}};
  }

  if (bestEst)
  {
    const std::string optionKey =
        initial.mbx.flexibleWater ? "MBXGPUFlexibleWaterPressureVirial" : "MBXGPURigidWaterPressureVirial";
    const bool recommendGPU = bestEst->id.starts_with("gpu_isotropic");
    const bool meaningfulGain =
        !activeEst || (bestEst != activeEst && bestEst->repeatMeanMs < activeEst->repeatMeanMs * (1.0 - opt.tuneMinGain));
    const SampledEstimator* recommended = meaningfulGain ? bestEst : (activeEst ? activeEst : bestEst);
    const bool recGPU = recommended->id.starts_with("gpu_isotropic");
    out["recommended_estimator"] = recommended->id;
    out["recommended_backend"] = recommended->backend;
    if (!opt.gpuWaterESP)
      out["recommended_option"] = JSON::object({{optionKey, recGPU}});
    out["estimated_active_ms_per_cycle"] = activeEst ? activeEst->repeatMeanMs * samplesPerCycle : 0.0;
    out["estimated_recommended_ms_per_cycle"] = recommended->repeatMeanMs * samplesPerCycle;

    if (activeEst && recommended == activeEst)
    {
      out["hold_reason"] = "active pressure estimator is already fastest within minimum gain threshold";
    }
    else if (!opt.autoTunePressure)
    {
      out["hold_reason"] = "recommendation only (MBXAutoTunePressure is false)";
    }
    else if (opt.locked(optionKey))
    {
      out["hold_reason"] = "pressure estimator option " + optionKey + " is explicitly locked by input";
    }
    else
    {
      // raspakit defines no general box/state-independent verification tolerance between central dU/dlnV and analytic virial.
      out["hold_reason"] =
          "automatic estimator switch held: no general runtime pressure verification tolerance is defined; "
          "review same_snapshot_difference and set " +
          optionKey + " explicitly if acceptable";
    }
    (void)recommendGPU;
  }
  return out;
}
}  // namespace

void tune(System& system, std::size_t seed, bool singleSystem, std::size_t printEvery, std::size_t productionCycles)
{
  auto& opt = system.mbx.acceleration;
  if (!opt.autoTune || opt.tuneReport) return;
  using Clock = std::chrono::steady_clock;
  const auto start = Clock::now();
  auto result = std::make_shared<JSON>();
  opt.tuneReport = result;
  auto& report = *result;
  const char* flexTrace = std::getenv("RASPA_MBX_TRACE_FLEX_TRIALS");
  report = {{"status", "skipped"},
            {"production_flex_trial_trace", system.mbx.flexibleWater && flexTrace && std::string_view(flexTrace) == "1"},
            {"selected", "Auto"},
            {"steps_per_sample", opt.tuneSteps},
            {"warmup_steps", std::min<std::size_t>(32, opt.tuneSteps / 4)},
            {"repeats", opt.tuneRepeats},
            {"minimum_fractional_gain", opt.tuneMinGain},
            {"energy_gate_kcal_mol", 1.0e-8},
            {"dispersion_only_gate_kcal_mol", 1.0e-11},
            {"candidates", JSON::array()}};

  auto skip = [&](std::string reason)
  {
    report["reason"] = reason;
    opt.tuneElapsedSeconds = std::chrono::duration<double>(Clock::now() - start).count();
    report["elapsed_s"] = opt.tuneElapsedSeconds;
    std::println(std::cout, "MBX AutoTune kept Auto ({})", reason);
  };

  if (!singleSystem || configuredMBXBlockLength(system))
    return skip("single-system unblocked Monte Carlo required");
  if (system.numberOfIntegerMolecules() == 0)
    return skip("empty initial box has no representative guest configuration");
  for (const auto& component : system.components)
    for (std::size_t j = 0; j < std::to_underlying(Move::Types::Count); ++j)
    {
      const auto m = static_cast<Move::Types>(j);
      if (!(component.mc_moves_probabilities.getProbability(m) > 0)) continue;
      switch (m)
      {
        case Move::Types::Translation:
        case Move::Types::Rotation:
        case Move::Types::RandomTranslation:
        case Move::Types::RandomRotation:
        case Move::Types::VolumeChange:
        case Move::Types::Swap:
        case Move::Types::SwapCBMC:
        case Move::Types::ReinsertionCBMC:
        case Move::Types::PartialReinsertionCBMC:
        case Move::Types::BeadDisplacement:
        case Move::Types::SwapMultiTrialCBMC:
        case Move::Types::ReinsertionMultiTrialCBMC:
          break;
        default:
          return skip("unsupported move in the input");
      }
    }
  if (system.mbx.acceleration.espValidationEvery) return skip("CPU ESP validation enabled");

  const RouteContext ctx = routeContext(system);
  const std::size_t pilot = seed ^ std::size_t{0x68bf7af1};
  report["pilot_seed"] = pilot;

  struct Markers
  {
    Markers() { std::println(std::cerr, "MBX_AUTOTUNE_PILOT_BEGIN"); }
    ~Markers() { std::println(std::cerr, "MBX_AUTOTUNE_PILOT_END"); }
  } markers;

  // Always measure pressure estimators on an isolated clone (recommendation-only unless verified).
  report["pressure_probe"] = measurePressure(system, printEvery, productionCycles);

  std::vector<Candidate> stage1Runnable, stage2Runnable, excludedCandidates;
  std::vector<EffectivePathSignature> seenSignatures;
  buildStage1Candidates(system, ctx, stage1Runnable, excludedCandidates, seenSignatures);

  // Build Stage-2 candidates initially on Auto if Stage 1 has only Auto, so we know whether any runnable option exists.
  if (stage1Runnable.size() == 1)
  {
    buildStage2Candidates(system, ctx, opt, stage2Runnable, excludedCandidates, seenSignatures);
    if (stage2Runnable.empty())
    {
      for (const auto& ex : excludedCandidates)
        report["candidates"].push_back(candidateJson(ex, nullptr, opt.tuneRepeats));
      return skip("no compatible unlocked alternatives");
    }
  }

  std::optional<Replay> autoReplay;
  std::string fatalReason;

  // Stage 1: Evaluate core combinations (Guess x Convergence x Dispersion Rebuilds).
  Candidate stage1Champion = stage1Runnable.front();
  double autoMeanMs = 0.0;
  if (stage1Runnable.size() > 1)
  {
    if (!runComparisonBlock(system, ctx, stage1Runnable, pilot, opt.tuneRepeats, autoReplay, fatalReason))
    {
      for (const auto& c : stage1Runnable)
        report["candidates"].push_back(candidateJson(c, &stage1Runnable.front(), opt.tuneRepeats));
      for (const auto& ex : excludedCandidates)
        report["candidates"].push_back(candidateJson(ex, nullptr, opt.tuneRepeats));
      return skip(fatalReason.empty() ? "baseline replay failed validation" : fatalReason);
    }
    autoMeanMs = meanTiming(stage1Runnable.front());
    const Candidate* bestStage1 = &stage1Runnable.front();
    for (const auto& c : stage1Runnable)
    {
      report["candidates"].push_back(candidateJson(c, &stage1Runnable.front(), opt.tuneRepeats));
      if (c.delta.empty() || c.status != "measured" || c.timings.size() != opt.tuneRepeats) continue;
      std::size_t wins = 0;
      for (std::size_t j = 0; j < opt.tuneRepeats; ++j) wins += c.timings[j] < stage1Runnable.front().timings[j];
      if (wins > opt.tuneRepeats / 2 && meanTiming(c) < autoMeanMs * (1.0 - opt.tuneMinGain) &&
          meanTiming(c) < meanTiming(*bestStage1))
        bestStage1 = &c;
    }
    stage1Champion = *bestStage1;
  }

  // Build Stage 2 on top of the best Stage-1 configuration (if not already built on Auto above).
  Options stage1Opt = opt;
  if (!stage1Champion.delta.empty())
  {
    std::string unused;
    (void)stage1Opt.applyTunedOverrides(stage1Champion.delta, ctx.useGPUPME, ctx.flexibleWater, ctx.flexibleBulkPCG,
                                        ctx.dedicatedGPU, ctx.rigidBulkPCG, ctx.rigidDispersionBaseSupported, &unused);
  }
  if (stage1Runnable.size() > 1)
    buildStage2Candidates(system, ctx, stage1Opt, stage2Runnable, excludedCandidates, seenSignatures);

  Candidate selectedChampion = stage1Champion;
  bool stage2ChangedWinner = false;

  if (!stage2Runnable.empty())
  {
    std::vector<Candidate> stage2Block;
    stage2Block.push_back(makeRunnable(
        stage1Champion.delta.empty() ? "Auto" : stage1Champion.name + " [stage2-base]", "stage2_base",
        stage1Champion.delta));
    for (auto& c : stage2Runnable) stage2Block.push_back(std::move(c));

    if (!runComparisonBlock(system, ctx, stage2Block, pilot, opt.tuneRepeats, autoReplay, fatalReason))
    {
      for (std::size_t k = 1; k < stage2Block.size(); ++k)
        report["candidates"].push_back(candidateJson(stage2Block[k], &stage2Block.front(), opt.tuneRepeats));
      for (const auto& ex : excludedCandidates)
        report["candidates"].push_back(candidateJson(ex, nullptr, opt.tuneRepeats));
      return skip(fatalReason.empty() ? "stage-2 baseline replay failed validation" : fatalReason);
    }
    if (stage1Runnable.size() == 1)
    {
      // Auto was first timed as stage2Block[0].
      stage1Runnable.front() = stage2Block.front();
      stage1Runnable.front().name = "Auto";
      stage1Runnable.front().stage = "stage1";
      autoMeanMs = meanTiming(stage1Runnable.front());
      report["candidates"].push_back(candidateJson(stage1Runnable.front(), &stage1Runnable.front(), opt.tuneRepeats));
    }

    const Candidate& base2 = stage2Block.front();
    // Stage 2 times its own reference. Keep it separate from the stage-1 Auto row.
    report["stage2_baseline"] = candidateJson(base2, nullptr, opt.tuneRepeats);
    const Candidate* bestStage2 = &base2;
    for (std::size_t k = 1; k < stage2Block.size(); ++k)
    {
      const auto& c = stage2Block[k];
      report["candidates"].push_back(candidateJson(c, &base2, opt.tuneRepeats));
      if (c.status != "measured" || c.timings.size() != opt.tuneRepeats) continue;
      std::size_t wins = 0;
      for (std::size_t j = 0; j < opt.tuneRepeats; ++j) wins += c.timings[j] < base2.timings[j];
      if (wins > opt.tuneRepeats / 2 && meanTiming(c) < meanTiming(base2) * (1.0 - opt.tuneMinGain) &&
          meanTiming(c) < meanTiming(*bestStage2))
        bestStage2 = &c;
    }
    if (bestStage2 != &base2)
    {
      selectedChampion = *bestStage2;
      stage2ChangedWinner = !stage1Champion.delta.empty();
      // Even when stage1Champion was Auto, if stage1Runnable had >1 entry then bestStage2 was paired against
      // stage2Block[0] (Auto) directly; if stage1Champion was non-Auto, we must re-pair against original Auto!
      if (stage1Runnable.size() > 1 && stage1Champion.delta.empty())
      {
        autoMeanMs = meanTiming(base2);
      }
    }
  }

  // Append all locked / unsupported candidates so every considered option and exclusion reason is recorded.
  for (const auto& ex : excludedCandidates)
    report["candidates"].push_back(candidateJson(ex, nullptr, opt.tuneRepeats));

  // Stage 3: Final head-to-head re-pairing against original Auto whenever the candidate was not directly paired
  // against Auto in its winning block (or whenever Stage 2 stacked onto a non-Auto Stage-1 winner).
  if (!selectedChampion.delta.empty() && stage2ChangedWinner)
  {
    std::vector<Candidate> finalPair{
        makeRunnable("Auto", "final_verification"),
        makeRunnable(selectedChampion.name, "final_verification", selectedChampion.delta, selectedChampion.delta)};
    std::string finalFatal;
    if (runComparisonBlock(system, ctx, finalPair, pilot, opt.tuneRepeats, autoReplay, finalFatal) &&
        finalPair[1].status == "measured" && finalPair[1].timings.size() == opt.tuneRepeats)
    {
      const double pairAutoMean = meanTiming(finalPair[0]);
      const double pairCandMean = meanTiming(finalPair[1]);
      std::size_t wins = 0;
      for (std::size_t j = 0; j < opt.tuneRepeats; ++j) wins += finalPair[1].timings[j] < finalPair[0].timings[j];
      report["final_verification"] = {{"auto_ms_per_step", finalPair[0].timings},
                                      {"candidate_ms_per_step", finalPair[1].timings},
                                      {"auto_mean_ms_per_step", pairAutoMean},
                                      {"candidate_mean_ms_per_step", pairCandMean},
                                      {"faster_than_auto_repeats", wins},
                                      {"passed", wins > opt.tuneRepeats / 2 &&
                                                     pairCandMean < pairAutoMean * (1.0 - opt.tuneMinGain)}};
      autoMeanMs = pairAutoMean;
      if (wins > opt.tuneRepeats / 2 && pairCandMean < pairAutoMean * (1.0 - opt.tuneMinGain))
      {
        selectedChampion = finalPair[1];
      }
      else
      {
        selectedChampion = finalPair[0];
      }
    }
    else
    {
      report["final_verification"] = {{"passed", false}, {"reason", finalFatal.empty() ? finalPair[1].rejection : finalFatal}};
      selectedChampion = makeRunnable("Auto", "final_verification");
      selectedChampion.timings = stage1Runnable.front().timings;
      selectedChampion.status = "measured";
    }
  }

  // If the timed pilot had 0 full real-space dispersion rebuilds on eligible rigid bulk water, measure
  // cell-change/restore full rebuild cost separately (unweighted).
  if (opt.tuneWater && !ctx.flexibleWater && ctx.rigidDispersionBaseSupported && opt.gpuLocalRealDispersion &&
      autoReplay && autoReplay->timedStats.realDispFull == 0)
  {
    report["dispersion_full_rebuild_probe"] =
        measureDispersionRebuildProbe(system, ctx, selectedChampion.delta, opt.tuneRepeats);
  }

  if (!selectedChampion.delta.empty())
  {
    std::string applyReason;
    if (!opt.applyTunedOverrides(selectedChampion.delta, ctx.useGPUPME, ctx.flexibleWater, ctx.flexibleBulkPCG,
                                 ctx.dedicatedGPU, ctx.rigidBulkPCG, ctx.rigidDispersionBaseSupported, &applyReason))
      return skip("winner application failed: " + applyReason);
    for (const auto& [key, _] : selectedChampion.delta)
      if (std::ranges::find(opt.automaticOptions, key) == opt.automaticOptions.end())
        opt.automaticOptions.push_back(key);
    system.forceField.mbxCBMC.gpuReusePacking = opt.gpuCBMCReusePacking;
    system.mbx.engine.clear();
  }

  const double winnerMeanMs = selectedChampion.delta.empty() ? autoMeanMs : meanTiming(selectedChampion);
  if (autoReplay)
  {
    report["molecular_da_tests"] = std::ranges::count_if(
        autoReplay->trajectory.begin() + static_cast<std::ptrdiff_t>(autoReplay->warmSteps), autoReplay->trajectory.end(),
        [](const Step& s) { return s.move != Move::Types::VolumeChange && s.delta.has_value(); });
    report["baseline_timed_execution"] = summarizeTimedExecution(*autoReplay);
  }
  report["status"] = selectedChampion.delta.empty() ? "baseline" : "selected";
  report["selected"] = selectedChampion.delta.empty() ? "Auto" : selectedChampion.name;
  report["overrides"] = changesToJson(selectedChampion.delta);
  opt.tuneElapsedSeconds = std::chrono::duration<double>(Clock::now() - start).count();
  report["elapsed_s"] = opt.tuneElapsedSeconds;
  report["comparison_auto_mean_ms_per_step"] = autoMeanMs;
  report["comparison_selected_mean_ms_per_step"] = winnerMeanMs;
  report["gain_vs_auto"] = (autoMeanMs > 0.0 && !selectedChampion.delta.empty()) ? (1.0 - winnerMeanMs / autoMeanMs) : 0.0;
  opt.tuneSnapshot =
      JSON{{"selected", selectedChampion.delta.empty() ? "Auto" : selectedChampion.name},
           {"overrides", changesToJson(selectedChampion.delta)}}
          .dump();
  std::println(std::cout, "MBX AutoTune selected {} ({:.6f} ms/step, Auto {:.6f} ms/step, tuning {:.3f} s)",
               selectedChampion.delta.empty() ? "Auto" : selectedChampion.name, winnerMeanMs, autoMeanMs,
               opt.tuneElapsedSeconds);
}
}  // namespace MBXTuning
