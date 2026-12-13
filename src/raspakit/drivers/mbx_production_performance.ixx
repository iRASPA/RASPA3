export module mbx_production_performance;

import std;
import json;
import system;
import component;
import mbx_engine;
import mc_moves_move_types;
import mc_moves_statistics;
import mbx_proposal_performance;
import mbx_scope_diagnostics;

namespace MBXPerfDetail
{
using JSON = nlohmann::json;
using Stats = MBXEngine::Statistics;
using Clock = std::chrono::steady_clock;
constexpr std::array<std::string_view, 5> termNames{"two_body", "three_body", "four_body", "dispersion",
                                                    "electrostatics"};
constexpr auto nMoves = std::to_underlying(Move::Types::Count);

JSON quotient(double numerator, double denominator)
{
  if (denominator == 0.0) return nullptr;
  return numerator / denominator;
}
struct MoveCount
{
  double attempts{}, constructed{}, accepts{};
};
struct Sample
{
  Stats engine{};
  System::MBXPressureDiagnostics pressure{};
  std::array<MoveCount, nMoves> moves{};
  std::array<MoveCount, 4> swaps{};
  std::array<std::array<std::size_t, 2>, nMoves> corrected{};
};

template <class T>
double countChannels(T value)
{
  if constexpr (std::is_arithmetic_v<T>)
    return static_cast<double>(value);
  else
    return value.x + value.y + value.z;
}

Sample snapshot(std::span<System*> selected, std::span<System> allSystems)
{
  Sample result;
  MCMoveStatistics counts;
  for (const auto* s : selected)
  {
    result.engine += s->mbx.statistics;
    result.pressure.samples += s->mbxPressureTotals.samples;
    result.pressure.gpuIsotropic += s->mbxPressureTotals.gpuIsotropic;
    result.pressure.nativeAnalytic += s->mbxPressureTotals.nativeAnalytic;
    result.pressure.stencilFallbacks += s->mbxPressureTotals.stencilFallbacks;
    result.pressure.nonOrthorhombicFallbacks += s->mbxPressureTotals.nonOrthorhombicFallbacks;
    result.pressure.emptyBox += s->mbxPressureTotals.emptyBox;
    for (std::size_t i = 0; i < nMoves; ++i)
      for (std::size_t k = 0; k < 2; ++k) result.corrected[i][k] += s->mbxAcceptance[i][k];
  }
  for (const auto& s : allSystems)
  {
    counts += s.mc_moves_statistics;
    for (const auto& c : s.components) counts += c.mc_moves_statistics;
  }
  // Follow the native production report: each partner records the same Gibbs-volume attempt.
  counts.countPairedMovesOnce({Move::Types::GibbsVolume});
  for (std::size_t i = 0; i < nMoves; ++i)
    std::visit(
        [&](const auto& m)
        {
          result.moves[i] = {countChannels(m.totalCounts), countChannels(m.totalConstructed),
                             countChannels(m.totalAccepted)};
        },
        counts.stats[i]);
  for (std::size_t branch = 0; branch < 4; ++branch)
  {
    auto move = branch < 2 ? Move::Types::Swap : Move::Types::SwapCBMC;
    std::visit(
        [&](const auto& m)
        {
          if constexpr (requires { m.totalCounts.x; })
            result.swaps[branch] = {m.totalCounts[branch % 2], m.totalConstructed[branch % 2],
                                    m.totalAccepted[branch % 2]};
        },
        counts[move]);
  }
  return result;
}
}  // namespace MBXPerfDetail

export class MBXProductionMeter
{
  using Sample = MBXPerfDetail::Sample;
  using TimePoint = std::chrono::steady_clock::time_point;
  std::vector<System*> selected;
  std::vector<std::size_t> indices;
  std::span<System> allSystems{};
  std::vector<MBXProposalMeter> da;
  std::span<MBXProposalMeter> previous;
  Sample before{};
  MBXDiagnostics::Window engineWindow;
  std::size_t first{}, initialSteps{}, cycles{};
  TimePoint start{}, stop{};
  bool checked{}, resumed{}, bound{};

  void unbind()
  {
    if (!bound) return;
    mbxActiveProposalMeters = previous;
    bound = false;
  }

 public:
  MBXProductionMeter() = default;
  MBXProductionMeter(const MBXProductionMeter&) = delete;
  ~MBXProductionMeter() { unbind(); }
  void prepare(std::vector<System>& systems, std::size_t current, std::size_t steps, bool fromCheckpoint)
  {
    if (checked) return;
    checked = true;
    for (std::size_t i = 0; i < systems.size(); ++i)
    {
      auto& s = systems[i];
      if (!s.usesMBX()) continue;
      const auto opt = s.mbxMCAcceleration.requested.find("MBXPerformanceSummary");
      if (opt != s.mbxMCAcceleration.requested.end() && !opt->second) continue;
      selected.push_back(&s);
      indices.push_back(i);
      da.emplace_back().system = &s;
    }
    if (selected.empty()) return;
    resumed = fromCheckpoint;
    first = current;
    initialSteps = steps;
    allSystems = systems;
    before = MBXPerfDetail::snapshot(selected, allSystems);
    previous = mbxActiveProposalMeters;
    mbxActiveProposalMeters = da;
    bound = true;
    engineWindow.open(systems);
  }
  void enterCycle(TimePoint t)
  {
    if (bound && !cycles) start = t;
  }
  void leaveCycle(TimePoint t)
  {
    if (bound)
    {
      stop = t;
      ++cycles;
    }
  }

  nlohmann::json finish(std::size_t numberOfSteps)
  {
    if (!bound || !cycles) return nullptr;
    unbind();
    using namespace MBXPerfDetail;
    const auto after = snapshot(selected, allSystems);
    const auto& a = before.engine;
    const auto& b = after.engine;
    const double wall = std::chrono::duration<double>(stop - start).count();
    const auto steps = numberOfSteps - initialSteps;
    const auto exact = b.exactCalls - a.exactCalls, surrogate = b.surrogateCalls - a.surrogateCalls;
    const auto exactHits = b.exactHits - a.exactHits, surrogateHits = b.surrogateHits - a.surrogateHits;
    const auto gradients = b.gradientCalls - a.gradientCalls;
    const double exactWall = b.perfExactWallSeconds - a.perfExactWallSeconds;
    const double surrogateWall = b.perfSurrogateWallSeconds - a.perfSurrogateWallSeconds;
    const double gradientWall = b.perfGradientWallSeconds - a.perfGradientWallSeconds;
    const double hitWall = b.perfHitWallSeconds - a.perfHitWallSeconds;
    const auto mbxWall = exactWall + surrogateWall + gradientWall + hitWall;
    nlohmann::json report;
    report["scope"] = resumed ? "resumed production segment" : "production";
    report["system_indices"] = indices;
    report["move_count_scope"] = "all systems; inner-proposal acceptances include blocks subsequently rejected";
    report["energy_timing_scope"] =
        "enabled MBX systems; scalar terms use host elapsed times, including any wait charged to them";
    report["untracked_systems_in_residual"] = allSystems.size() != selected.size();
    report["first_cycle_one_based"] = first + 1;
    report["last_cycle_one_based"] = first + cycles;
    report["cycles"] = cycles;
    report["selected_mc_steps_all_systems"] = steps;
    report["production_wall_seconds"] = wall;
    double startupTuneSeconds = 0.0;
    for (const auto* s : selected) startupTuneSeconds += s->mbxMCAcceleration.tuneElapsedSeconds;
    report["startup_autotune_wall_seconds"] = startupTuneSeconds;
    report["startup_autotune_excluded_from_production_wall"] = true;
    double attempts{}, accepts{}, daSeconds{};
    std::size_t outerTrials{}, outerAccepted{};
    for (const auto& meter : da)
    {
      outerTrials += meter.outerTrials;
      outerAccepted += meter.outerAccepted;
    }
    for (std::size_t i = 0; i < nMoves; ++i)
    {
      const auto& m = after.moves[i];
      const auto& p = before.moves[i];
      const double tried = m.attempts - p.attempts, accepted = m.accepts - p.accepts;
      MBXProposalMeter::Stage stage{};
      for (const auto& meter : da)
      {
        const auto& d = meter.byMove[i];
        stage.entered += d.entered;
        stage.drawn += d.drawn;
        stage.passed += d.passed;
        stage.seconds += d.seconds;
      }
      const auto corrected = after.corrected[i][0] - before.corrected[i][0];
      const auto passed = after.corrected[i][1] - before.corrected[i][1];
      if (!tried && !corrected && !stage.entered) continue;
      auto& row = report["moves"][Move::moveNames[i]];
      row = {{"attempts", tried},
             {"constructed", m.constructed - p.constructed},
             {"accepted", accepted},
             {"acceptance", quotient(accepted, tried)},
             {"stage1_proposals", stage.entered},
             {"stage1_draws", stage.drawn},
             {"stage1_pre_draw_rejects", stage.entered - stage.drawn},
             {"stage1_passed", stage.passed},
             {"stage1_pass_per_proposal", quotient(stage.passed, stage.entered)},
             {"stage1_pass_per_draw", quotient(stage.passed, stage.drawn)},
             {"stage2_tests", corrected},
             {"stage2_accepted", passed},
             {"stage2_conditional_acceptance", quotient(passed, corrected)},
             {"classical_stage1_seconds", stage.seconds}};
      attempts += tried;
      accepts += accepted;
      daSeconds += stage.seconds;
    }
    for (std::size_t k = 0; k < 4; ++k)
    {
      const auto& old = before.swaps[k];
      const auto& now = after.swaps[k];
      const double tried = now.attempts - old.attempts, accepted = now.accepts - old.accepts;
      MBXProposalMeter::Stage d{};
      for (const auto& meter : da)
      {
        const auto& b = meter.swapBranches[k];
        d.entered += b.entered;
        d.drawn += b.drawn;
        d.passed += b.passed;
        d.corrected += b.corrected;
        d.accepted += b.accepted;
        d.seconds += b.seconds;
      }
      if (!tried && !d.entered) continue;
      const auto move = k < 2 ? Move::Types::Swap : Move::Types::SwapCBMC;
      report["moves"][Move::moveNames[std::to_underlying(move)]]["directions"][k % 2 ? "deletion" : "insertion"] = {
          {"attempts", tried},
          {"constructed", now.constructed - old.constructed},
          {"accepted", accepted},
          {"acceptance", quotient(accepted, tried)},
          {"stage1_proposals", d.entered},
          {"stage1_draws", d.drawn},
          {"stage1_pre_draw_rejects", d.entered - d.drawn},
          {"stage1_passed", d.passed},
          {"stage1_pass_per_proposal", quotient(d.passed, d.entered)},
          {"stage1_pass_per_draw", quotient(d.passed, d.drawn)},
          {"stage2_tests", d.corrected},
          {"stage2_accepted", d.accepted},
          {"stage2_conditional_acceptance", quotient(d.accepted, d.corrected)},
          {"classical_stage1_seconds", d.seconds}};
    }
    report["registered_move_attempts"] = attempts;
    report["registered_move_accepts_including_inner_block_moves"] = accepts;
    report["block_endpoints"] = {
        {"tested", outerTrials}, {"accepted", outerAccepted}, {"fraction", quotient(outerAccepted, outerTrials)}};
    report["evaluations"] = {{"uncached_exact_scalar", exact},
                             {"exact_hits", exactHits},
                             {"uncached_surrogate_scalar", surrogate},
                             {"surrogate_hits", surrogateHits},
                             {"gradients", gradients},
                             {"exact_hit_fraction", quotient(exactHits, exact + exactHits)},
                             {"surrogate_hit_fraction", quotient(surrogateHits, surrogate + surrogateHits)},
                             {"combined_scalar_hit_fraction",
                              quotient(exactHits + surrogateHits, exact + surrogate + exactHits + surrogateHits)}};
    report["engine_wall_seconds"] = {{"uncached_exact_scalar", exactWall},
                                     {"uncached_surrogate_scalar", surrogateWall},
                                     {"gradients", gradientWall},
                                     {"memo_hits", hitWall},
                                     {"total", mbxWall}};
    double fiveTerms{};
    auto addBucket = [&](std::string name, double seconds)
    {
      report["wall_breakdown"][name] = {{"seconds", seconds},
                                        {"ms_per_cycle", quotient(seconds * 1000, cycles)},
                                        {"percent", quotient(seconds * 100, wall)}};
    };
    for (std::size_t i = 0; i < termNames.size(); ++i)
    {
      double e = b.perfExactTermSeconds[i] - a.perfExactTermSeconds[i];
      double s = b.perfSurrogateTermSeconds[i] - a.perfSurrogateTermSeconds[i];
      double g = b.perfGradientTermSeconds[i] - a.perfGradientTermSeconds[i];
      std::string term(termNames[i]);
      report["term_seconds"][term] = {{"exact_scalar", e},
                                      {"surrogate_scalar", s},
                                      {"gradient", g},
                                      {"ms_per_uncached_exact_scalar", quotient(e * 1000, exact)}};
      fiveTerms += e + s;
      addBucket(term, e + s);
    }
    double exactTerms = 0;
    for (std::size_t i = 0; i < termNames.size(); ++i)
      exactTerms += b.perfExactTermSeconds[i] - a.perfExactTermSeconds[i];
    report["scalar_five_terms_exact_ms_per_uncached_exact"] = quotient(exactTerms * 1000, exact);
    report["inclusive_residual_after_five_scalar_terms_and_stage1_seconds"] = wall - fiveTerms - daSeconds;
    addBucket("other_uncached_scalar_mbx", exactWall + surrogateWall - fiveTerms);
    addBucket("memo_hits", hitWall);
    addBucket("mbx_gradients_inclusive", gradientWall);
    addBucket("classical_da_stage1_including_proposal", daSeconds);
    addBucket("remaining_mc_and_io", wall - mbxWall - daSeconds);
    double sum{}, minBucket = 0;
    for (const auto& row : report["wall_breakdown"])
    {
      const double s = row.at("seconds");
      sum += s;
      minBucket = std::min(minBucket, s);
    }
    report["closure"] = {
        {"sum_seconds", sum},
        {"error_seconds", sum - wall},
        {"min_bucket_seconds", minBucket},
        {"valid", std::abs(sum - wall) <= 1e-8 * std::max(wall, 1.0) && minBucket >= -1e-8 * std::max(wall, 1.0)}};
    report["rates"] = {{"wall_ms_per_cycle", quotient(1000 * wall, cycles)},
                       {"wall_ms_per_selected_step", quotient(1000 * wall, steps)},
                       {"wall_ms_per_registered_accept", quotient(1000 * wall, accepts)},
                       {"wall_ms_per_uncached_exact_scalar", quotient(1000 * wall, exact)},
                       {"exact_engine_ms_per_uncached_exact_scalar", quotient(1000 * exactWall, exact)},
                       {"exact_scalar_evaluations_per_cycle", quotient(exact, cycles)},
                       {"exact_scalar_evaluations_per_selected_step", quotient(exact, steps)},
                       {"exact_scalar_evaluations_per_registered_accept", quotient(exact, accepts)}};
    const auto solves = b.perfSCFSolves - a.perfSCFSolves, iterations = b.perfSCFIterations - a.perfSCFIterations;
    report["gpu_and_cache"] = {
        {"gpu_pme_calls", b.gpuPMECalls - a.gpuPMECalls},
        {"gpu_framework_calls", b.gpuFrameworkCalls - a.gpuFrameworkCalls},
        {"gpu_framework_fallbacks", b.gpuFrameworkFallbacks - a.gpuFrameworkFallbacks},
        {"host_field_builds", b.fieldBuilds - a.fieldBuilds},
        {"site_field_evaluations", b.siteEvaluations - a.siteEvaluations},
        {"site_field_hits", b.siteHits - a.siteHits},
        {"engine_rebuilds", b.rebuilds - a.rebuilds},
        {"engine_reuses", b.reuses - a.reuses},
        {"pair_gpu_updates", b.pairGpuUpdates - a.pairGpuUpdates},
        {"pair_gpu_rebuilds", b.pairGpuRebuilds - a.pairGpuRebuilds},
        {"pair_fallbacks", b.pairFallbacks - a.pairFallbacks},
        {"water_trimer_rebuilds", b.waterTrimerRebuilds - a.waterTrimerRebuilds},
        {"co2_cluster_rebuilds", b.co2ClusterRebuilds - a.co2ClusterRebuilds},
        {"water_trimer_updates", b.waterTrimerUpdates - a.waterTrimerUpdates},
        {"co2_cluster_updates", b.co2ClusterUpdates - a.co2ClusterUpdates},
        {"trial_windows_opened", b.perfPinWindows - a.perfPinWindows},
        {"pinned_trial_queries", b.perfPinnedQueries - a.perfPinnedQueries},
        {"pinned_trial_active", (b.perfPinWindows > a.perfPinWindows || b.perfPinnedQueries > a.perfPinnedQueries)},
        {"scf_counter_available", b.perfSCFCounterAvailable},
        {"monitored_scf_iterations_per_uncached_exact", solves ? quotient(iterations, exact) : JSON(nullptr)},
        {"monitored_scf_solves", b.perfSCFCounterAvailable ? JSON(solves) : JSON(nullptr)},
        {"monitored_scf_iterations", b.perfSCFCounterAvailable ? JSON(iterations) : JSON(nullptr)},
        {"iterations_per_monitored_solve", quotient(iterations, solves)}};
    const auto prodEngineStats = b.since(a);
    const auto prodPressureStats = after.pressure.since(before.pressure);
    if (!selected.empty())
    {
      report["effective_two_body_route"] = selected.front()->mbxEffectiveTwoBodyRoute();
      report["w512_diagnostics"] = selected.front()->jsonMBXW512Diagnostics(prodEngineStats, prodPressureStats);
      report["w512_diagnostics_text"] =
          selected.front()->formatMBXW512Diagnostics("production-only", prodEngineStats, prodPressureStats);
    }
    report["scope_diagnostics"] =
        engineWindow.finish(resumed ? "Production-only (resumed segment)" : "Production-only", wall, cycles, steps);
    return report;
  }
};

export std::string formatMBXProductionSummary(const nlohmann::json& j)
{
  auto number = [](const nlohmann::json& value)
  { return value.is_null() ? std::string{"n/a"} : std::format("{:.4f}", value.get<double>()); };
  std::ostringstream out;
  out << MBXDiagnostics::format(j.at("scope_diagnostics"), "[% of prod wall]");
  std::println(out, "Production MC cost breakdown");
  std::println(out, "{} cycles {}-{} | {} selected MC steps | {:.6f} s production wall (startup AutoTune: {:.6f} s, excluded)",
               j.at("scope").get<std::string>(),
               j.at("first_cycle_one_based").get<std::size_t>(), j.at("last_cycle_one_based").get<std::size_t>(),
               j.at("selected_mc_steps_all_systems").get<std::size_t>(), j.at("production_wall_seconds").get<double>(),
               j.value("startup_autotune_wall_seconds", 0.0));
  std::println(out, "{:<38} {:>12} {:>12} {:>12} {:>15}", "Disjoint wall-time category", "s", "ms/cycle", "% of wall",
               "exact ms/eval");
  for (const auto* label :
       {"two_body", "three_body", "four_body", "dispersion", "electrostatics", "other_uncached_scalar_mbx", "memo_hits",
        "mbx_gradients_inclusive", "classical_da_stage1_including_proposal", "remaining_mc_and_io"})
  {
    const auto& row = j.at("wall_breakdown").at(label);
    const auto& terms = j.at("term_seconds");
    std::string perExact = terms.contains(label) ? number(terms.at(label).at("ms_per_uncached_exact_scalar")) : "-";
    std::println(out, "{:<38} {:>12.6f} {:>12.3f} {:>12.3f} {:>15}", label, row.at("seconds").get<double>(),
                 row.at("ms_per_cycle").get<double>(), row.at("percent").get<double>(), perExact);
  }
  const auto& e = j.at("evaluations");
  const auto& r = j.at("rates");
  const auto& g = j.at("gpu_and_cache");
  std::println(out, "Uncached exact / surrogate / gradient evaluations: {} / {} / {}; exact memo hits: {} ({})",
               e.at("uncached_exact_scalar").get<std::size_t>(), e.at("uncached_surrogate_scalar").get<std::size_t>(),
               e.at("gradients").get<std::size_t>(), e.at("exact_hits").get<std::size_t>(),
               number(e.at("exact_hit_fraction")));
  std::println(out,
               "Wall ms per cycle / selected step / registered accept / uncached exact evaluation: {} / {} / {} / {}",
               number(r.at("wall_ms_per_cycle")), number(r.at("wall_ms_per_selected_step")),
               number(r.at("wall_ms_per_registered_accept")), number(r.at("wall_ms_per_uncached_exact_scalar")));
  std::println(out, "GPU PME calls: {} | pinned trial queries: {} | SCF iterations / monitored solve: {}",
               g.at("gpu_pme_calls").get<std::size_t>(), g.at("pinned_trial_queries").get<std::size_t>(),
               number(g.at("iterations_per_monitored_solve")));
  std::println(out,
               "Five scalar terms per actual uncached exact evaluation: {} ms/eval | residual after five scalar terms "
               "and Stage 1 (inclusive): {} s",
               number(j.at("scalar_five_terms_exact_ms_per_uncached_exact")),
               number(j.at("inclusive_residual_after_five_scalar_terms_and_stage1_seconds")));
  std::println(out, "Pair fallbacks: {} | water trimer rebuilds: {} | CO2 cluster rebuilds: {} | trial pin active: {}",
               g.at("pair_fallbacks").get<std::size_t>(), g.at("water_trimer_rebuilds").get<std::size_t>(),
               g.at("co2_cluster_rebuilds").get<std::size_t>(), g.at("pinned_trial_active").get<bool>());
  std::println(out, "GPU framework field / fallback: {} / {} | GPU pair updates / rebuilds: {} / {}",
               g.at("gpu_framework_calls").get<std::size_t>(), g.at("gpu_framework_fallbacks").get<std::size_t>(),
               g.at("pair_gpu_updates").get<std::size_t>(), g.at("pair_gpu_rebuilds").get<std::size_t>());
  std::println(out,
               "Water trimer updates / CO2 cluster updates: {} / {} | {} host-field builds, {} reused sites, {} site "
               "interpolations",
               g.at("water_trimer_updates").get<std::size_t>(), g.at("co2_cluster_updates").get<std::size_t>(),
               g.at("host_field_builds").get<std::size_t>(), g.at("site_field_hits").get<std::size_t>(),
               g.at("site_field_evaluations").get<std::size_t>());
  std::println(out, "Uncached exact scalars/cycle: {} | exact engine ms/eval: {} | engine wall total: {} s",
               number(r.at("exact_scalar_evaluations_per_cycle")),
               number(r.at("exact_engine_ms_per_uncached_exact_scalar")),
               number(j.at("engine_wall_seconds").at("total")));
  std::println(out,
               "Measured GPU SCF solves / iterations: {} / {} | measured GPU iterations per uncached exact scalar "
               "evaluation: {}",
               number(g.at("monitored_scf_solves")), number(g.at("monitored_scf_iterations")),
               number(g.at("monitored_scf_iterations_per_uncached_exact")));
  if (j.contains("w512_diagnostics_text") && j.at("w512_diagnostics_text").is_string())
    out << j.at("w512_diagnostics_text").get<std::string>();
  std::println(out,
               "MC acceptance by move (registered attempts include early exits; Stage 2 is conditional on Stage 1)");
  auto percent = [](const nlohmann::json& v)
  { return v.is_null() ? std::string{"n/a"} : std::format("{:.2f}%", 100.0 * v.get<double>()); };
  auto printMove = [&](std::string_view name, const nlohmann::json& r)
  {
    std::println(out,
                 "  {:<28} tried {:>9.0f} | accepted {:>9.0f} | Stage 1 passed/proposed {}/{} ({}, per draw {}) | "
                 "Stage 2 accepted/tested {}/{} ({})",
                 name, r.at("attempts").get<double>(), r.at("accepted").get<double>(),
                 r.at("stage1_passed").get<std::size_t>(), r.at("stage1_proposals").get<std::size_t>(),
                 percent(r.at("stage1_pass_per_proposal")), percent(r.at("stage1_pass_per_draw")),
                 r.at("stage2_accepted").get<std::size_t>(), r.at("stage2_tests").get<std::size_t>(),
                 percent(r.at("stage2_conditional_acceptance")));
  };
  if (j.contains("moves"))
    for (const auto& [name, r] : j.at("moves").items())
    {
      if (!r.contains("directions"))
        printMove(name, r);
      else
        for (const auto& [direction, branch] : r.at("directions").items()) printMove(name + " " + direction, branch);
    }
  return out.str();
}
