// Included by monte_carlo.cpp after module imports. No tuning calls from the sampling loop.
namespace
{
namespace MBXTuning
{
using JSON = nlohmann::json;
using Options = System::MBXMCAcceleration;
using Changes = std::map<std::string, bool>;

struct Candidate
{
  std::string name;
  Changes delta;
  std::vector<double> timings;
  std::string rejection;
  double maxError{};
  std::size_t evaluations{}, gpuCalls{};
};

std::vector<Candidate> choices(const System& system)
{
  const Options& opt = system.mbxMCAcceleration;
  std::vector<Candidate> candidates{{"Auto", {}}};
  auto add = [&](const char* name, Changes changes)
  {
    Options probe = opt;
    const auto flags = probe.schedulingOptions();
    for (const auto& [key, on] : changes)
    {
      auto& field = *flags.at(key);
      if (field == on) continue;
      if (opt.locked(key)) return;  // Never turn off an explicit prerequisite.
      field = on;
    }
    if ((probe.gpuWaterPMEFirst && !probe.gpuInductionStreamOverlap) ||
        (probe.gpuWaterIncrementalField && !probe.gpuWaterPermanentPairReuse) ||
        (probe.gpuWaterPermanentPairReuse && !probe.gpuWaterPairTensorReuse) ||
        ((probe.gpuWaterConcurrentPIP || probe.gpuWaterEvaluationGraph) && !probe.gpuPackedTermResults) ||
        (probe.gpuCO2PermanentPairReuse && !probe.gpuCO2PairTensorReuse)) return;
    Options base = opt;
    const auto old = base.schedulingOptions();
    std::erase_if(changes, [&](const auto& item) { return item.second == *old.at(item.first); });
    if (!changes.empty() && std::ranges::none_of(candidates, [&](const auto& c) { return c.delta == changes; }))
      candidates.push_back({name, std::move(changes)});
  };
  if (opt.tuneWater)
  {
    add("No field reuse", {{"MBXGPUWaterIncrementalField",false},{"MBXGPUWaterPermanentPairReuse",false}});
    add("No incremental field", {{"MBXGPUWaterIncrementalField",false}});
    add("All dipole sites", {{"MBXGPUWaterPolarizableSitesOnly",false}});
    add("Separate PCG updates", {{"MBXGPUWaterPCGFusion",false}});
    if (opt.gpuInductionStreamOverlap) add("Real space first", {{"MBXGPUWaterPMEFirst",false}});
    if (opt.gpuWaterConcurrentPIP) add("Sequential PIPs", {{"MBXGPUWaterConcurrentPIP",false}});
    add("Individual transfers", {{"MBXGPUWaterConcurrentPIP",false},{"MBXGPUPackedTermResults",false}});
  }
  if (opt.tuneWater || opt.tuneCO2)
    add("Single stream", {{"MBXGPUInductionStreamOverlap",false},{"MBXGPUWaterPMEFirst",false}});
  if (opt.tuneCO2)
  {
    if (!opt.gpuCO2ESP) add("Prelayout influence", {{"MBXGPUPrelayoutInfluence",true}});
    if (opt.gpuInductionGraph)
      add("No graph reuse", {{"MBXGPUInductionGraphReuse",false}});
    if (!opt.gpuCO2ESP && !std::getenv("MBX_GPU_CO2_SPLINE_REUSE"))
      add("Spline buffer reuse", {{"MBXGPUInductionGraphReuse",false},{"MBXGPUCO2SplineReuse",true}});
    if (opt.gpuFusedDimerRows && opt.gpuLocalRealDispersion && opt.gpuReciprocalDispersion &&
        opt.localMonomerEnergy && opt.localCO2Clusters)
      add(opt.gpuPackedTermResults ? "Individual CO2 transfers" : "Packed CO2 transfers",
          {{"MBXGPUPackedTermResults",!opt.gpuPackedTermResults}});
    // Match co2_pair_tensor_cache.cuh workspace limits (3 sites per CO2).
    if (opt.tunePairs && system.numberOfIntegerMolecules()<=965)
    {
      add("Pair tensor reuse", {{"MBXGPUCO2PairTensorReuse",true}});
      if (system.numberOfIntegerMolecules()<=682) add("Pair and permanent reuse", {{"MBXGPUCO2PairTensorReuse",true},{"MBXGPUCO2PermanentPairReuse",true}});
    }
  }
  if (system.forceField.mbxGPUCBMCTrialEnergies && opt.gpuCBMCReusePacking)
    add("Repack CBMC trials", {{"MBXGPUCBMCReusePacking",false}});
  if (opt.tuneGeneric)
    add("Native cluster cache toggle", {{"MBXMixtureClusterCache",!opt.genericLocalClusters}});
  return candidates;
}

struct Step
{
  Move::Types move;
  std::size_t component, molecules, draws;
  double accepted, energy;
  std::optional<double> delta;
};

struct Replay
{
  std::vector<Step> trajectory;
  std::vector<double> coordinates;
  std::array<double,7> terms{};
  double ms{};
  std::size_t evaluations{}, gpuCalls{}, fallback{}, reused{}, packed{}, cbmc{};
  std::string error;
};

double acceptedCount(const MCMoveStatistics& stats, Move::Types move)
{
  if (move == Move::Types::Count) return 0;
  return std::visit([](const auto& count) -> double
  {
    const auto a = count.totalAccepted;
    if constexpr (requires { a.x; }) return a.x + a.y + a.z;
    else return a;
  }, stats[move]);
}

// Each pilot has its own engine, TLS CUDA workspace, optional pinned window and
// RNG. Do not invoke the driver, output, property collection or step-size adaptation.
Replay runProbe(const System& initial, const Changes& changes, std::size_t seed)
{
  Replay result;
  std::jthread worker([&]
  {
    try
    {
      auto scratch = std::make_unique<System>(initial);
      System& s = *scratch;
      auto& a = s.mbxMCAcceleration;
      const auto fields = a.schedulingOptions();
      for (const auto& [key, value] : changes) *fields.at(key) = value;
      s.forceField.gpuCBMCReusePacking = a.gpuCBMCReusePacking;
      s.writeEnergyLog = false;
      a.probing = true;
      s.mbx.clear();
      s.mbx.statistics = {};
      s.runningEnergies = s.computeTotalEnergies();
      RandomNumber rng(seed);
      std::size_t fractional{};
      const auto warm = std::min<std::size_t>(32, a.tuneSteps / 4);
      result.trajectory.reserve(warm + a.tuneSteps);
      using Clock = std::chrono::steady_clock;
      Clock::time_point start;
      const auto& counters = s.mbx.statistics;
      const auto calls = [&]() { return counters.exactCalls - counters.exactHits; };
      {
        struct Pin
        {
          System* owner;
          ~Pin() { if (owner) owner->endMBXTrialWindow(); }
        } pin{a.localMonomerEnergy && s.beginMBXTrialWindow() ? &s : nullptr};
        for (std::size_t i = 0; i < warm + a.tuneSteps; ++i)
        {
          if (i == warm)
          {
            result.evaluations = calls();
            result.gpuCalls = counters.gpuPMECalls;
            result.packed = counters.packedTermCalls;
            start = Clock::now();
          }
          (void)rng.randomPairAdjacentIntegers(1);
          const auto k = s.randomComponent(rng);
          a.probeDelta.reset();
          const auto move = MC_Moves::performRandomMoveProduction(rng, s, s, k, fractional, 0);
          if (i>=warm && (move==Move::Types::SwapCBMC || move==Move::Types::ReinsertionCBMC ||
              move==Move::Types::SwapMultiTrialCBMC || move==Move::Types::ReinsertionMultiTrialCBMC)) ++result.cbmc;
          const double energy = s.runningEnergies.potentialEnergy() * Units::EnergyToKCalPerMol;
          if (!std::isfinite(energy)) throw std::runtime_error("nonfinite retained energy");
          result.trajectory.push_back({move,k,s.numberOfIntegerMolecules(),rng.count,
            acceptedCount(s.mc_moves_statistics,move) + acceptedCount(s.components[k].mc_moves_statistics,move),energy,a.probeDelta});
        }
        result.ms = std::chrono::duration<double,std::milli>(Clock::now()-start).count()/a.tuneSteps;
        result.evaluations = calls() - result.evaluations;
        result.gpuCalls = counters.gpuPMECalls - result.gpuCalls;
        result.packed = counters.packedTermCalls - result.packed;
        result.fallback = counters.gpuFrameworkFallbacks + counters.pairFallbacks;
        result.reused = counters.genericReused[0] + counters.genericReused[1];
      }
      for (const auto& atom : s.spanOfMoleculeAtoms())
        for (double xyz : {atom.position.x,atom.position.y,atom.position.z}) result.coordinates.push_back(xyz);
      for (const auto& row : s.simulationBox.cell.mm)
        for (int j=0; j<3; ++j) result.coordinates.push_back(row[j]);
      s.mbxReuseStateEnergy = false;
      s.mbx.clear();
      (void)s.mbxEnergy(0, {}, {}, &result.terms);
      if (!std::ranges::all_of(result.terms, [](double v) { return std::isfinite(v); }))
        throw std::runtime_error("nonfinite MBX component");
    }
    catch (const std::exception& e) { result.error = e.what(); }
    catch (...) { result.error = "probe failed"; }
  });
  worker.join();
  return result;
}

void compare(const Replay& ref, const Replay& trial, Candidate& c)
{
  if (!trial.error.empty()) { c.rejection = trial.error; return; }
  if (trial.trajectory.size() != ref.trajectory.size() || trial.coordinates != ref.coordinates ||
      trial.evaluations != ref.evaluations || trial.fallback > ref.fallback ||
      trial.gpuCalls < ref.gpuCalls)
  {
    c.rejection = "coordinates, evaluation count or device path changed";
    return;
  }
  for (std::size_t i=0; i<trial.trajectory.size(); ++i)
  {
    const auto& x=ref.trajectory[i];
    const auto& y=trial.trajectory[i];
    if (x.move!=y.move || x.component!=y.component || x.draws!=y.draws ||
        x.accepted!=y.accepted || x.molecules!=y.molecules)
    {
      c.rejection = "move, random stream or acceptance mismatch";
      return;
    }
    if (x.delta.has_value()!=y.delta.has_value() ||
        (x.delta && (!std::isfinite(*x.delta) || !std::isfinite(*y.delta))))
    {
      c.rejection = "missing or nonfinite delayed-acceptance energy";
      return;
    }
    if (x.delta) c.maxError=std::max(c.maxError,std::abs(*x.delta-*y.delta));
    c.maxError = std::max(c.maxError, std::abs(x.energy-y.energy));
  }
  for (std::size_t i=0;i<ref.terms.size();++i)
    c.maxError = std::max(c.maxError, std::abs(ref.terms[i]-trial.terms[i]));
  if (c.maxError > 1.e-8) c.rejection = "energy mismatch";
  if (c.delta.contains("MBXGPUPackedTermResults") && c.delta.at("MBXGPUPackedTermResults") && !trial.packed)
    c.rejection = "no eligible packed energy transfer";
  if (c.delta.contains("MBXGPUCBMCReusePacking") && !trial.cbmc)
    c.rejection = "no CBMC trial in timed sample";
  if (c.delta.contains("MBXMixtureClusterCache") && c.delta.at("MBXMixtureClusterCache") && !trial.reused)
    c.rejection = "no native cluster reuse";
}

void tune(System& system, std::size_t seed, bool singleSystem)
{
  auto& opt=system.mbxMCAcceleration;
  if (!opt.autoTune || opt.tuneReport) return;
  using Clock = std::chrono::steady_clock;
  const auto start=Clock::now();
  auto result=std::make_shared<JSON>();
  opt.tuneReport=result;
  auto& report=*result;
  report={{"status","skipped"},{"selected","Auto"},{"steps_per_sample",opt.tuneSteps},
          {"warmup_steps",std::min<std::size_t>(32,opt.tuneSteps/4)},{"repeats",opt.tuneRepeats},
          {"minimum_fractional_gain",opt.tuneMinGain},{"energy_gate_kcal_mol",1.e-8},
          {"candidates",JSON::array()}};
  auto skip=[&](std::string reason)
  {
    report["reason"]=reason;
    report["elapsed_s"]=std::chrono::duration<double>(Clock::now()-start).count();
    std::println(std::cout,"MBX AutoTune kept Auto ({})",reason);
  };
  if (!singleSystem || configuredGrandBlockLength(system))
    return skip("single-system unblocked Monte Carlo required");
  if (system.numberOfIntegerMolecules()==0)
    return skip("empty initial box has no representative guest configuration");
  for (const auto& component:system.components)
    for (std::size_t j=0; j<std::to_underlying(Move::Types::Count); ++j)
    {
      const auto m=static_cast<Move::Types>(j);
      if (!(component.mc_moves_probabilities.getProbability(m)>0)) continue;
      switch (m)
      {
        case Move::Types::Translation: case Move::Types::Rotation:
        case Move::Types::RandomTranslation: case Move::Types::RandomRotation:
        case Move::Types::VolumeChange: case Move::Types::Swap:
        case Move::Types::SwapCBMC: case Move::Types::ReinsertionCBMC:
        case Move::Types::PartialReinsertionCBMC: case Move::Types::BeadDisplacement:
        case Move::Types::SwapMultiTrialCBMC: case Move::Types::ReinsertionMultiTrialCBMC: break;
        default:return skip("unsupported move in the input");
      }
    }
  if (system.mbxMCAcceleration.espValidationEvery)
    return skip("CPU ESP validation enabled");
  auto entries=choices(system);
  if (entries.size()<=1) return skip("no compatible unlocked alternatives");
  // The calibration stream is deterministic but independent of the simulation RNG.
  const std::size_t pilot=seed ^ std::size_t{0x68bf7af1};
  report["pilot_seed"]=pilot;
  // Native libraries may write thread-local counters at pilot thread teardown.
  struct Markers
  {
    Markers() { std::println(std::cerr, "MBX_AUTOTUNE_PILOT_BEGIN"); }
    ~Markers() { std::println(std::cerr, "MBX_AUTOTUNE_PILOT_END"); }
  } markers;
  std::optional<Replay> reference;
  for (std::size_t round=0; round<opt.tuneRepeats; ++round)
  {
    for (std::size_t i=0;i<entries.size();++i)
    {
      auto& c=entries[round%2 ? entries.size()-1-i : i];
      if (!c.rejection.empty()) continue;
      if (GracefulShutdown::requested()) return skip("shutdown requested");
      const auto trial=runProbe(system,c.delta,pilot);
      if (!reference)
      {
        if (!trial.error.empty()) return skip("Auto trial failed: "+trial.error);
        if (trial.evaluations<2 || ((opt.tuneWater || opt.tuneCO2) && !trial.gpuCalls))
          return skip("too few MBX evaluations or no CUDA electrostatics");
        reference=trial;
      }
      compare(*reference,trial,c);
      if (c.rejection.empty())
      {
        c.evaluations=trial.evaluations;
        c.gpuCalls=trial.gpuCalls;
        c.timings.push_back(trial.ms);
      }
    }
  }
  const auto mean=[](const Candidate& c)
  { return std::accumulate(c.timings.begin(),c.timings.end(),0.0)/static_cast<double>(c.timings.size()); };
  Candidate* winner=&entries.front();
  const bool stable=winner->rejection.empty() && winner->timings.size()==opt.tuneRepeats;
  for (auto& c:entries)
  {
    const bool eligible=stable && c.rejection.empty() && c.timings.size()==opt.tuneRepeats;
    JSON item={{"name",c.name},{"overrides",c.delta},{"eligible",eligible},{"ms_per_step",c.timings},
               {"max_energy_error_kcal_mol",c.maxError},{"uncached_evaluations",c.evaluations},
               {"gpu_pme_calls",c.gpuCalls},{"exclusion",c.rejection}};
    if (eligible)
    {
      item["mean_ms_per_step"]=mean(c);
      std::size_t wins=0;
      for (std::size_t j=0;j<opt.tuneRepeats;++j) wins+=c.timings[j]<entries[0].timings[j];
      item["faster_than_auto_repeats"]=wins;
      if (wins>opt.tuneRepeats/2 && mean(c)<mean(entries[0])*(1.0-opt.tuneMinGain) && mean(c)<mean(*winner))
        winner=&c;
    }
    report["candidates"].push_back(item);
  }
  if (!stable) return skip("baseline replay failed validation");
  const auto fields=opt.schedulingOptions();
  for (const auto& [key,value]:winner->delta)
  {
    *fields.at(key)=value;
    if (std::ranges::find(opt.automaticOptions,key)==opt.automaticOptions.end()) opt.automaticOptions.push_back(key);
  }
  system.forceField.gpuCBMCReusePacking=opt.gpuCBMCReusePacking;
  if (!winner->delta.empty()) system.mbx.clear();
  report["molecular_da_tests"]=std::ranges::count_if(reference->trajectory, [](const Step& s){ return s.delta.has_value(); });
  report["status"]=winner->delta.empty() ? "baseline" : "selected";
  report["selected"]=winner->name;
  report["overrides"]=winner->delta;
  report["elapsed_s"]=std::chrono::duration<double>(Clock::now()-start).count();
  report["gain_vs_auto"]=1.0-mean(*winner)/mean(entries.front());
  opt.tuneSnapshot=JSON{{"selected",winner->name},{"overrides",winner->delta}}.dump();
  std::println(std::cout,"MBX AutoTune selected {} ({:.6f} ms/step, Auto {:.6f} ms/step)",winner->name,
               mean(*winner),mean(entries.front()));
}
}  // namespace MBXTuning
}  // namespace
