export module mbx_scope_diagnostics;

import std;
import json;
import system;
import mbx_engine;

export namespace MBXDiagnostics
{
using JSON = nlohmann::json;
using Stats = MBXEngine::Statistics;
using Clock = std::chrono::steady_clock;

inline bool enabled(const System& s)
{
  const auto& options = s.mbx.acceleration.requested;
  const auto option = options.find("MBXPerformanceSummary");
  return s.usesMBX() && (option == options.end() || option->second);
}

inline JSON ratio(double a, double b)
{
  if (b == 0.0) return nullptr;
  return a / b;
}

inline JSON summarize(const Stats& first, const Stats& last, double wall, std::size_t cycles, std::size_t steps)
{
  const auto exact = last.exactCalls - first.exactCalls;
  const auto hits = last.exactHits - first.exactHits;
  const auto surrogate = last.surrogateCalls - first.surrogateCalls;
  const auto surrogateHits = last.surrogateHits - first.surrogateHits;
  const auto gradients = last.gradientCalls - first.gradientCalls;
  // exactCalls is incremented on the uncached path after a memo miss.
  // A successful memo lookup increments exactHits and returns before exactCalls.
  const auto requests = exact + hits;
  const double exactSeconds = last.perfExactWallSeconds - first.perfExactWallSeconds;
  const double gradientSeconds = last.perfGradientWallSeconds - first.perfGradientWallSeconds;
  const double ms = 1000.0;
  const double n = static_cast<double>(exact), nGrad = static_cast<double>(gradients);
  const double nCycle = static_cast<double>(cycles);
  JSON report;
  report["wall_seconds"] = wall;
  report["cycles"] = cycles;
  report["selected_mc_steps_all_systems"] = steps;
  report["exact_requests"] = requests;
  report["uncached_exact"] = exact;
  report["exact_memo_hits"] = hits;
  report["exact_memo_hit_fraction"] = ratio(static_cast<double>(hits), static_cast<double>(requests));
  report["uncached_surrogate"] = surrogate;
  report["surrogate_requests"] = surrogate + surrogateHits;
  report["surrogate_memo_hits"] = surrogateHits;
  report["gradient_calls"] = gradients;
  report["gradient_wall_seconds"] = gradientSeconds;
  report["uncached_exact_wall_seconds"] = exactSeconds;
  report["uncached_surrogate_wall_seconds"] = last.perfSurrogateWallSeconds - first.perfSurrogateWallSeconds;
  report["memo_hit_wall_seconds"] = last.perfHitWallSeconds - first.perfHitWallSeconds;
  const auto emptyExact = last.perfEmptyExact - first.perfEmptyExact;
  const auto emptySurrogate = last.perfEmptySurrogate - first.perfEmptySurrogate;
  const auto emptyGradient = last.perfEmptyGradient - first.perfEmptyGradient;
  report["empty_configuration_returns"] = {
      {"exact", emptyExact}, {"surrogate", emptySurrogate}, {"gradient", emptyGradient}};
  report["all_scalar_requests_including_empty"] = requests + surrogate + surrogateHits + emptyExact + emptySurrogate;
  double termSeconds = 0.0;
  constexpr std::array<const char*, 5> names{"two_body", "three_body", "four_body", "dispersion", "electrostatics"};
  for (std::size_t i = 0; i < names.size(); ++i)
  {
    const double term = last.perfExactTermSeconds[i] - first.perfExactTermSeconds[i];
    termSeconds += term;
    auto& row = report["exact_terms"][names[i]];
    row = {{"seconds", term},
           {"ms_per_uncached_exact", ratio(ms * term, n)},
           {"percent_of_scope_wall", ratio(100.0 * term, wall)}};
    report["gradient_terms_seconds"][names[i]] = last.perfGradientTermSeconds[i] - first.perfGradientTermSeconds[i];
    report["surrogate_terms_seconds"][names[i]] = last.perfSurrogateTermSeconds[i] - first.perfSurrogateTermSeconds[i];
  }
  report["exact_five_term_seconds"] = termSeconds;
  report["metrics"] = {{"Wall time / cycle [ms/cycle]", ratio(ms * wall, nCycle)},
                       {"Wall time / MC step [ms/step]", ratio(ms * wall, static_cast<double>(steps))},
                       {"Uncached exact evals / cycle", ratio(n, nCycle)},
                       {"Amortized wall / uncached exact [ms/eval]", ratio(ms * wall, n)},
                       {"Pure MBX call wall / uncached exact [ms/eval]", ratio(ms * exactSeconds, n)},
                       {"MBX 5-term sum / uncached exact [ms/eval]", ratio(ms * termSeconds, n)},
                       {"Gradient/virial wall / grad call [ms/call]", ratio(ms * gradientSeconds, nGrad)}};
  return report;
}

struct Sample
{
  System* system;
  std::size_t index;
  Stats before;
  bool previousTracking;
};

class Window
{
  std::vector<Sample> samples;

 public:
  Window() = default;
  Window(const Window&) = delete;
  ~Window() { close(); }
  void open(std::span<System> systems)
  {
    for (std::size_t i = 0; i < systems.size(); ++i)
      if (enabled(systems[i]))
        samples.push_back(
            {&systems[i], i, systems[i].mbx.engine.statistics, systems[i].mbx.engine.performanceTracking});
    for (auto& s : samples) s.system->setMBXPerformanceTracking(true);
  }
  bool active() const { return !samples.empty(); }
  std::size_t firstSystem() const { return samples.front().index; }
  void close()
  {
    for (auto& s : samples) s.system->setMBXPerformanceTracking(s.previousTracking);
    samples.clear();
  }
  JSON finish(std::string_view scope, double wall, std::size_t cycles, std::size_t steps)
  {
    if (!active()) return nullptr;
    Stats begin{}, end{};
    JSON systems = JSON::array();
    for (const auto& s : samples)
    {
      const auto& now = s.system->mbx.engine.statistics;
      begin += s.before;
      end += now;
      // For separate engine counters, the denominator remains the same shared driver wall.
      auto entry = summarize(s.before, now, wall, cycles, steps);
      entry["system_index"] = s.index;
      systems.push_back(std::move(entry));
    }
    JSON result = summarize(begin, end, wall, cycles, steps);
    result["systems"] = std::move(systems);
    result["scope"] = std::string(scope);
    result["system_wall_denominator"] = "shared driver wall, counted once in the aggregate";
    close();
    return result;
  }
};

inline std::string format(const JSON& report, std::string_view fractionLabel)
{
  std::ostringstream out;
  const auto number = [](const JSON& value)
  { return value.is_null() ? std::string{"n/a"} : std::format("{:.6f}", value.get<double>()); };
  std::println(out, "\nMBX Performance Summary: {}", report.at("scope").get<std::string>());
  std::println(out, "Wall time [s]: {:.6f} | cycles: {} | selected MC steps: {}",
               report.at("wall_seconds").get<double>(), report.at("cycles").get<std::size_t>(),
               report.at("selected_mc_steps_all_systems").get<std::size_t>());
  constexpr std::array<const char*, 7> labels{"Wall time / cycle [ms/cycle]",
                                              "Wall time / MC step [ms/step]",
                                              "Uncached exact evals / cycle",
                                              "Amortized wall / uncached exact [ms/eval]",
                                              "Pure MBX call wall / uncached exact [ms/eval]",
                                              "MBX 5-term sum / uncached exact [ms/eval]",
                                              "Gradient/virial wall / grad call [ms/call]"};
  for (const auto* label : labels) std::println(out, "  {:<51} {}", label, number(report.at("metrics").at(label)));
  const auto& fraction = report.at("exact_memo_hit_fraction");
  const std::string hitRate = fraction.is_null() ? "n/a" : std::format("{:.3f}%", 100. * fraction.get<double>());
  std::println(out, "  Exact scalar requests: {} | uncached: {} | memo hits: {} ({}) | gradient calls: {}",
               report.at("exact_requests").get<std::size_t>(), report.at("uncached_exact").get<std::size_t>(),
               report.at("exact_memo_hits").get<std::size_t>(), hitRate,
               report.at("gradient_calls").get<std::size_t>());
  std::println(out, "  {:<20} {:>13} {:>15} {:>16}", "Uncached exact term", "[s]", "[ms/eval]", fractionLabel);
  for (const auto* name : {"two_body", "three_body", "four_body", "dispersion", "electrostatics"})
  {
    const auto& row = report.at("exact_terms").at(name);
    std::println(out, "  {:<20} {:>13.6f} {:>15} {:>16}", name, row.at("seconds").get<double>(),
                 number(row.at("ms_per_uncached_exact")), number(row.at("percent_of_scope_wall")));
  }
  return out.str();
}

/// The cycles and steps of one call of MonteCarlo::run per stage (transient: not in the binary restart).
struct RunCounters
{
  bool active{};
  std::array<std::size_t, 4> cycles{}, steps{};
  void count(std::size_t stage, std::size_t numberOfSteps)
  {
    ++cycles[stage];
    steps[stage] += numberOfSteps;
  }
};

inline JSON finishRun(Window& window, const RunCounters& counters, bool resumed, double elapsed)
{
  JSON report = window.finish(resumed ? "Total run (resumed process segment)" : "Total run", elapsed,
                              std::accumulate(counters.cycles.begin(), counters.cycles.end(), std::size_t{}),
                              std::accumulate(counters.steps.begin(), counters.steps.end(), std::size_t{}));
  constexpr std::array<const char*, 4> stages{"preinitialization", "initialization", "equilibration", "production"};
  for (std::size_t i = 0; i < stages.size(); ++i)
    report["stage_counts"][stages[i]] = {{"cycles", counters.cycles[i]}, {"mc_steps", counters.steps[i]}};
  report["boundaries"] =
      "MonteCarlo::run after counter setup through native teardown and log flush; final diagnostics serialization "
      "excluded";
  return report;
}
}  // namespace MBXDiagnostics
