// Private implementation of rectangular ParallelTMMC. This file is included in the
// parallel_tmmc module after JointWorker, the IPC and the stream-seed helpers.
namespace
{
using JointPair = std::array<std::size_t, 2>;
using JointInput = nlohmann::basic_json<nlohmann::raspa_map>;

struct JointTile
{
  JointPair index{}, lo{}, hi{}, start{};
  std::array<double, 2> scale{1.0, 1.0};
  std::array<double, 2> logRatio{};
  std::filesystem::path dir;
  std::filesystem::path warmStart;
  std::size_t visits{};
  std::vector<std::size_t> counts;
  std::vector<double> weight;
  int code{-1};
  std::chrono::steady_clock::time_point launched;

  std::size_t width() const { return hi[1] - lo[1] + 1; }
  std::size_t offset(std::size_t a, std::size_t b) const { return (a - lo[0]) * width() + b - lo[1]; }
  bool seen(std::size_t a, std::size_t b) const
  {
    return !counts.empty() && lo[0] <= a && a <= hi[0] && lo[1] <= b && b <= hi[1] && counts[offset(a, b)];
  }

  void read(bool replicated, std::size_t expectedVisits)
  {
    std::ifstream in(dir / (replicated ? "joint-tmmc" : "tmmc") / "tmmc_statistics.txt");
    std::string line;
    bool production = false;
    std::optional<std::size_t> performed;
    while (in.peek() == '#')
    {
      std::getline(in, line);
      if (line == "# equilibration: false") production = true;
      constexpr std::string_view prefix = "# performed: ";
      constexpr std::string_view suffix = " steps";
      if (line.starts_with(prefix) && line.ends_with(suffix) && line.size() > prefix.size() + suffix.size())
      {
        std::size_t parsedSteps{};
        const char* first = line.data() + prefix.size();
        const char* last = line.data() + line.size() - suffix.size();
        const auto [ptr, ec] = std::from_chars(first, last, parsedSteps);
        if (ec == std::errc{} && ptr == last) performed = parsedSteps;
      }
    }
    if (!production) throw std::runtime_error("Missing final joint production matrix in " + dir.string());
    const auto size = (hi[0] - lo[0] + 1) * width();
    visits = 0;
    counts.resize(size);
    weight.resize(size);
    for (std::size_t k = 0; k < size; ++k)
    {
      std::size_t state{}, a{}, b{};
      double dummy{}, bias{};
      if (!(in >> state >> a >> b >> dummy >> dummy >> dummy >> dummy >> dummy >> bias >> dummy >> counts[k] >>
            dummy) ||
          state != k || a != lo[0] + k / width() || b != lo[1] + k % width())
        throw std::runtime_error("Unexpected joint tile axes or incomplete row in " + dir.string());
      // Sampled density relative to the parent reservoir. A constant offset
      // per window cancels against its WHAM normalizer. Center to bound exp().
      const double shift = (double(a) - 0.5 * (double(lo[0]) + double(hi[0]))) * logRatio[0] +
                           (double(b) - 0.5 * (double(lo[1]) + double(hi[1]))) * logRatio[1];
      weight[k] = std::exp(bias + shift);
      if (!isFiniteValue(weight[k]) || !(weight[k] > 0.0)) throw std::runtime_error("Invalid joint bias");
      visits += counts[k];
    }
    if (!visits || (in >> line)) throw std::runtime_error("Unexpected joint production matrix length");
    if (!performed || *performed != visits || (expectedVisits && visits != expectedVisits))
      throw std::runtime_error("Incomplete joint production matrix in " + dir.string());
  }
};

#include "joint_tmmc_adaptive.inc"
#include "joint_tmmc_exchange.inc"

// Core slots are disjoint. Assign the larger half of an odd overlap to the right tile.
// The intersection at every interior boundary has exactly the requested number of integer states.
JointPair jointLimits(std::size_t lower, std::size_t extent, std::size_t windows, std::size_t overlap,
                      std::size_t index)
{
  const auto cut = [=](std::size_t k) { return k * (extent / windows) + std::min(k, extent % windows); };
  return {lower + cut(index) - (index ? (overlap + 1) / 2 : 0),
          lower + cut(index + 1) - 1 + (index + 1 < windows ? overlap / 2 : 0)};
}

void gridReport(const std::filesystem::path& root, const nlohmann::json& report)
{
  std::ofstream file(root / "grid.tmp");
  file.exceptions(std::ios::badbit | std::ios::failbit);
  file << report.dump(2) << '\n';
  file.close();
  std::filesystem::rename(root / "grid.tmp", root / "grid.json");
}

// Discrete WHAM for fixed, per-window bias b_i(s). The sampled density is
// p(s)*exp(b_i(s))/Z_i inside window i and zero outside. Never equate local lnPi offsets.
// Store only states with actual visits. Disconnected grids have no common normalization.
void stitchGrid(const std::filesystem::path& root, const std::vector<JointTile>& tiles,
                const TransitionMatrixMultidimensional& matrix, nlohmann::json& report)
{
  struct Link
  {
    std::size_t tile, state;
    double weight;
  };
  std::vector<Link> links;
  std::vector<std::size_t> counts(matrix.totalNumberOfStates);
  const auto global = [&](const JointTile& t, std::size_t k)
  {
    return (t.lo[0] + k / t.width() - matrix.minMacrostate[0]) * matrix.numberOfStates[1] + t.lo[1] + k % t.width() -
           matrix.minMacrostate[1];
  };
  for (const auto& t : tiles)
    for (std::size_t k = 0; k < t.counts.size(); ++k) counts[global(t, k)] += t.counts[k];
  for (std::size_t i = 0; i < tiles.size(); ++i)
    for (std::size_t k = 0; k < tiles[i].counts.size(); ++k)
    {
      const auto s = global(tiles[i], k);
      if (counts[s]) links.push_back({i, s, tiles[i].weight[k]});
    }
  std::vector<std::size_t> active;
  for (std::size_t i = 0; i < counts.size(); ++i)
    if (counts[i]) active.push_back(i);
  std::vector<double> probability(counts.size()), z(tiles.size(), 1.0), next(tiles.size());
  for (std::size_t step = 1; step <= 20000; ++step)
  {
    for (auto s : active) probability[s] = 0.0;
    for (const auto& l : links)
      probability[l.state] += static_cast<double>(tiles[l.tile].visits) * l.weight / z[l.tile];
    double total = 0;
    for (auto s : active)
    {
      probability[s] = static_cast<double>(counts[s]) / probability[s];
      total += probability[s];
    }
    if (!isFiniteValue(total) || !(total > 0.0)) throw std::runtime_error("Invalid WHAM normalization");
    for (auto s : active) probability[s] /= total;
    std::fill(next.begin(), next.end(), 0.0);
    for (const auto& l : links) next[l.tile] += probability[l.state] * l.weight;
    double change = 0.0;
    for (std::size_t i = 0; i < tiles.size(); ++i)
    {
      if (!(next[i] > 0.0) || !isFiniteValue(next[i])) throw std::runtime_error("Invalid window normalization");
      change = std::max(change, std::abs(std::log(next[i] / z[i])));
    }
    z.swap(next);
    if (change > 1.e-10) continue;
    report["wham_iterations"] = step;
    report["wham_max_log_change"] = change;
    report["normalizers"] = z;
    report["status"] = "stitched_on_observed_support";
    std::ofstream file(root / "distribution.tmp");
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file << "N0,N1,raw_visits,probability_on_observed_support\n";
    for (const auto s : active)
      std::print(file, "{},{},{},{:.17g}\n", matrix.minMacrostate[0] + s / matrix.numberOfStates[1],
                 matrix.minMacrostate[1] + s % matrix.numberOfStates[1], counts[s], probability[s]);
    file.close();
    std::filesystem::rename(root / "distribution.tmp", root / "distribution.csv");
    return;
  }
  report["status"] = "wham_iteration_limit";
}

void summarizeGrid(const std::filesystem::path& root, const std::vector<JointTile>& tiles, JointPair shape,
                   const TransitionMatrixMultidimensional& matrix, std::size_t failures, nlohmann::json& report,
                   const std::vector<JointTile>& ensembles)
{
  auto intersection = [&](std::initializer_list<std::size_t> ids)
  {
    const auto& a = tiles[*ids.begin()];
    std::size_t common = 0;
    for (std::size_t k = 0; k < a.counts.size(); ++k)
      if (a.counts[k] &&
          std::ranges::all_of(ids,
                              [&](auto j) { return tiles[j].seen(a.lo[0] + k / a.width(), a.lo[1] + k % a.width()); }))
        ++common;
    return common;
  };
  std::vector<std::vector<std::size_t>> adj(tiles.size());
  auto edge = [&](std::size_t i, std::size_t j, std::size_t axis)
  {
    const auto common = intersection({i, j});
    report["neighbors"].push_back({{"from", i}, {"to", j}, {"axis", axis}, {"shared_visited", common}});
    if (common)
    {
      adj[i].push_back(j);
      adj[j].push_back(i);
    }
  };
  for (std::size_t i = 0; i < tiles.size(); ++i)
  {
    const bool down = tiles[i].index[0] + 1 < shape[0], right = tiles[i].index[1] + 1 < shape[1];
    if (down) edge(i, i + shape[1], 0);
    if (right) edge(i, i + 1, 1);
    if (down && right)
      report["corners"].push_back(
          {{"origin", i}, {"common_visited", intersection({i, i + 1, i + shape[1], i + shape[1] + 1})}});
  }
  // Failed windows have no support. Exclude them from component sizes while
  // still requiring every window to finish before fitting a global distribution.
  std::vector<bool> seen(tiles.size(), false);
  std::size_t components = 0, largest = 0;
  for (std::size_t start = 0; start < tiles.size(); ++start)
  {
    if (seen[start] || tiles[start].code != 0) continue;
    ++components;
    std::vector<std::size_t> reached{start};
    seen[start] = true;
    for (std::size_t i = 0; i < reached.size(); ++i)
      for (auto j : adj[reached[i]])
        if (!seen[j])
        {
          seen[j] = true;
          reached.push_back(j);
        }
    largest = std::max(largest, reached.size());
  }
  report["connected_components"] = components;
  report["largest_component"] = largest;
  report["connected"] = largest == tiles.size();
  report["failed_windows"] = failures;
  if (failures || report.value("failed_helpers", 0uz))
    report["status"] = "incomplete";
  else if (largest != tiles.size())
    report["status"] = "disconnected";
  else if (report.value("ensemble_components", 1uz) != 1)
    report["status"] = "disconnected_ensembles";
  else
    stitchGrid(root, ensembles, matrix, report);
}

bool dispatchJointGrid(const InputReader& reader, const TransitionMatrixMultidimensional& matrix,
                       JointPair initialCounts, bool mobileHost, bool tetheredProtons, JointInput& input,
                       const std::filesystem::path& root, std::uint64_t seed)
{
  namespace fs = std::filesystem;
  const auto walkers = reader.jointTMMCWalkers;
  JointPair shape{1, 1}, overlap{0, 0};
  if (input.contains("NumberOfWindows")) shape = input.at("NumberOfWindows").get<JointPair>();
  if (input.contains("JointTMMCOverlap"))
  {
    const auto& item = input.at("JointTMMCOverlap");
    if (!item.is_array() || item.size() != 2 || !item[0].is_number_unsigned() || !item[1].is_number_unsigned())
      throw std::invalid_argument("JointTMMCOverlap must contain two nonnegative integer counts");
    overlap = item.get<JointPair>();
  }
  for (std::size_t k = 0; k < 2; ++k)
  {
    if (!shape[k] || shape[k] > matrix.numberOfStates[k]) throw std::invalid_argument("Invalid window count");
    const auto width = matrix.numberOfStates[k] / shape[k];
    if (shape[k] > 1 && !input.contains("JointTMMCOverlap")) overlap[k] = std::max(1uz, width / 5);
    if (shape[k] == 1 ? overlap[k] != 0 : (!overlap[k] || overlap[k] >= width))
      throw std::invalid_argument("Each split axis needs 1 to (core width - 1) shared states. Use 0 on unsplit axes");
  }
  std::size_t limit = walkers;
  if (input.contains("JointTMMCMaxWorkers"))
  {
    const auto& item = input.at("JointTMMCMaxWorkers");
    if (!item.is_number_unsigned() || item.get<std::size_t>() < walkers)
      throw std::invalid_argument("JointTMMCMaxWorkers must fit at least one complete window");
    limit = item.get<std::size_t>();
  }
  const auto budget = jointBudget(input, shape, reader, mobileHost, tetheredProtons);
  const auto exchange = parseJointExchange(input, shape, reader, mobileHost, tetheredProtons);
  input.erase("NumberOfWindows");
  input.erase("JointTMMCOverlap");
  input.erase("JointTMMCMaxWorkers");
  // Optional separable sampling reservoirs, one factor per row or column.
  // Require explicit unit coefficients so partial pressure equals fugacity.
  const bool reweight = input.contains("JointTMMCFugacityScales");
  std::array<std::vector<double>, 2> scales;
  std::array<double, 2> partial{};
  if (reweight)
  {
    const auto& factors = input.at("JointTMMCFugacityScales");
    if (shape[0] * shape[1] == 1 || !factors.is_array() || factors.size() != 2)
      throw std::invalid_argument("JointTMMCFugacityScales needs two arrays and a subdivided grid");
    if (!input.contains("Systems") || !input.at("Systems").is_array() || input.at("Systems").empty() ||
        !input.at("Systems").at(0).is_object())
      throw std::invalid_argument("Joint pressure ladders require one system object");
    const auto& sys0 = input.at("Systems").at(0);
    if (sys0.contains("ExternalPressureX") || sys0.contains("ExternalPressureY") || sys0.contains("ExternalPressureZ"))
      throw std::invalid_argument(
          "Joint pressure ladders require scalar ExternalPressure without ExternalPressureX/Y/Z");
    if (!sys0.contains("ExternalPressure") || !sys0.at("ExternalPressure").is_number())
      throw std::invalid_argument("Invalid target pressure");
    const double p = sys0.at("ExternalPressure").get<double>();
    if (!(p > 0.0 && isFiniteValue(p))) throw std::invalid_argument("Invalid target pressure");
    for (std::size_t k = 0; k < 2; ++k)
    {
      const auto& component = input.at("Components").at(k);
      if (!component.contains("FugacityCoefficient") || !component.at("FugacityCoefficient").is_number() ||
          component.at("FugacityCoefficient").get<double>() != 1.0)
        throw std::invalid_argument("Joint pressure ladders require explicit unit fugacity coefficients");
      if (!component.contains("MolFraction") || !component.at("MolFraction").is_number())
        throw std::invalid_argument("Check positive target fractions and ladder lengths");
      const double molFraction = component.at("MolFraction").get<double>();
      if (!isFiniteValue(molFraction) || !(molFraction > 0.0))
        throw std::invalid_argument("Check positive target fractions and ladder lengths");
      partial[k] = p * molFraction;
      if (!(partial[k] > 0.0) || !isFiniteValue(partial[k]) || !factors[k].is_array() || factors[k].size() != shape[k])
        throw std::invalid_argument("Check positive target fractions and ladder lengths");
      for (const auto& v : factors[k])
      {
        if (!v.is_number()) throw std::invalid_argument("Expected a numeric fugacity ratio");
        const double ratio = v.get<double>();
        if (!(ratio > 0.0 && isFiniteValue(ratio) && partial[k] * ratio > 0 && isFiniteValue(partial[k] * ratio)))
          throw std::invalid_argument("Invalid joint fugacity ratio");
        scales[k].push_back(ratio);
      }
    }
    if (std::abs((partial[0] + partial[1]) / p - 1.0) > 1.e-12)
      throw std::invalid_argument("Joint pressure ladders require mole fractions summing to one");
    input.erase("JointTMMCFugacityScales");
  }
  if (shape[0] == 1 && shape[1] == 1) return false;
  if (walkers == 1)
  {
    input.erase("JointTMMCWalkers");
    input["SimulationType"] = "MonteCarloTransitionMatrix";
  }
  input["NumberOfThreads"] = 1;
  input["WriteBinaryRestartEvery"] = 0;
  nlohmann::json report = {
      {"shape", shape}, {"overlap", overlap},   {"walkers_per_window", walkers},   {"max_workers", limit},
      {"seed", seed},   {"status", "sampling"}, {"equilibrium_established", false}};
  if (budget.rounds)
  {
    report["adaptive"] = {{"max_rounds", budget.rounds}, {"walkers_per_round", budget.batch},
                          {"cycles_per_walker", budget.cycles}, {"max_extra_walkers_per_window", budget.perWindow},
                          {"min_shared_visits_per_half", budget.shared}, {"min_round_trips", budget.trips}};
    report["helpers"] = nlohmann::json::array();
    if (budget.priorityAxis)
      report["adaptive"]["interface_sampling"] = {{"priority_axis", *budget.priorityAxis},
                                                  {"swap_multiplier", budget.swapFactor},
                                                  {"fugacity_multiplier", budget.fugacityFactor}};
  }
  const auto started = std::chrono::steady_clock::now();
  if (reweight)
  {
    report["target_partial_Pa"] = partial;
    report["fugacity_scales"] = scales;
  }
  std::vector<JointTile> tiles(shape[0] * shape[1]);
  for (std::size_t i = 0; i < tiles.size(); ++i)
  {
    auto& t = tiles[i];
    t.index = {i / shape[1], i % shape[1]};
    t.dir = root / std::format("window-{}-{}", t.index[0], t.index[1]);
    for (std::size_t k = 0; k < 2; ++k)
    {
      const auto bounds =
          jointLimits(matrix.minMacrostate[k], matrix.numberOfStates[k], shape[k], overlap[k], t.index[k]);
      t.lo[k] = bounds[0];
      t.hi[k] = bounds[1];
      t.start[k] = std::clamp(initialCounts[k], t.lo[k], t.hi[k]);
    }
    report["windows"].push_back({{"index", t.index}, {"lower", t.lo}, {"upper", t.hi}, {"initial", t.start}});
    if (reweight)
    {
      double bound = 0;
      std::array<double, 2> sample{};
      for (std::size_t k = 0; k < 2; ++k)
      {
        const double ratio = scales[k][t.index[k]];
        t.scale[k] = ratio;
        t.logRatio[k] = std::log(ratio);
        sample[k] = partial[k] * ratio;
        bound += std::abs(t.logRatio[k]) * double(t.hi[k] - t.lo[k]);
        if (budget.priorityAxis)
        {
          bound += std::log(budget.fugacityFactor) * double(t.hi[k] - t.lo[k]);
          if (!(sample[k] / budget.fugacityFactor > 0.0) ||
              !isFiniteValue(sample[k] * budget.fugacityFactor * 2.0))
            throw std::invalid_argument("Unsafe InterfaceSampling pressure range");
        }
      }
      if (bound > 200 || !isFiniteValue(sample[0] + sample[1]))
        throw std::invalid_argument("Reduce pressure contrast or use narrower joint windows");
      report["windows"][i]["sampling_partial_Pa"] = sample;
    }
  }
  // Create joint-tmmc/ only after all grid and fugacity-ladder validations succeed.
  if (!fs::create_directory(root)) throw std::runtime_error("Joint ParallelTMMC requires a fresh joint-tmmc directory");
  // Start dense windows early. Logical indices and random seeds never depend on completion order.
  std::vector<std::size_t> order(tiles.size());
  std::iota(order.begin(), order.end(), 0uz);
  auto cost = [&](std::size_t i) { return tiles[i].start[0] + tiles[i].start[1]; };
  std::stable_sort(order.begin(), order.end(), [&](auto i, auto j) { return cost(i) > cost(j); });
  report["launch_order"] = order;
  report["fixed_steps_per_cycle"] = reader.jointTMMCStepsPerCycle;
  gridReport(root, report);
  const auto devices = visibleCudaDevices();
  const auto primary = tiles.size();
  std::size_t failures = 0;
  auto runWave = [&](std::size_t first, std::size_t group, std::size_t cycles, nlohmann::json& entries,
                     std::uint64_t waveSeed)
  {
    // A window runs all its walkers together. A partial group would deadlock at a barrier.
    const auto slots = std::min(limit / group, order.size());
    std::vector<std::size_t> freeSlots(slots);
    std::iota(freeSlots.rbegin(), freeSlots.rend(), 0uz);
    std::map<std::size_t, std::pair<JointWorker, std::size_t>> jobs;
    std::size_t next = 0;
    const std::size_t expectedVisits =
        reader.jointTMMCStepsPerCycle ? group * cycles * reader.jointTMMCStepsPerCycle : 0uz;
    // Helper records span all rounds. Only the primary windows live in a different array.
    auto entry = [&](std::size_t id) -> nlohmann::json& { return entries[first ? id - primary : id]; };
    auto lastSnapshot = started;
    bool changed = false;
    while (!jobs.empty() || next < order.size())
    {
      if (GracefulShutdown::requested())
        throw std::runtime_error("Joint ParallelTMMC interrupted by termination signal");
      for (auto it = jobs.begin(); it != jobs.end();)
      {
        const auto i = it->first;
        auto& t = tiles[i];
        if (!it->second.first.finished(t.code))
        {
          ++it;
          continue;
        }
        freeSlots.push_back(it->second.second);
        it = jobs.erase(it);
        auto& record = entry(i);
        record["exit"] = t.code;
        record["elapsed_s"] = std::chrono::duration<double>(std::chrono::steady_clock::now() - t.launched).count();
        if (!t.code)
        {
          t.read(group > 1, expectedVisits);
          record["visits"] = t.visits;
          record["states"] = std::ranges::count_if(t.counts, [](auto n) { return n > 0; });
        }
        else
          ++failures;
        changed = true;
        std::cout << std::format("Window {} exit {} visits {}\n", i, t.code, t.visits) << std::flush;
      }
      while (jobs.size() < slots && next < order.size())
      {
        const auto i = order[next++];
        const auto slot = freeSlots.back();
        freeSlots.pop_back();
        auto& t = tiles[i];
        if (!fs::create_directory(t.dir)) throw std::runtime_error("Existing joint tile");
        // A restart path and the local reservoir belong only to this worker.
        auto child = input;
        for (std::size_t k = 0; k < 2; ++k)
        {
          auto& c = child["Components"][k];
          c["MinMacrostate"] = t.lo[k];
          c["MaxMacrostate"] = t.hi[k];
          c["CreateNumberOfMolecules"] = t.warmStart.empty() ? t.start[k] : 0uz;
        }
        if (!t.warmStart.empty())
        {
          entry(i)["input_frame"] = t.warmStart.lexically_relative(root).string();
          entry(i)["initial"] = t.start;
          fs::create_directory(t.dir / "joint-start");
          fs::copy_file(t.warmStart, t.dir / "joint-start/coordinates.json");
          child["Systems"][0]["RestartFileName"] = "joint-start/coordinates.json";
        }
        if (reweight)
        {
          const double p0 = partial[0] * t.scale[0];
          const double p1 = partial[1] * t.scale[1];
          if (!t.warmStart.empty()) entry(i)["sampling_partial_Pa"] = std::array<double, 2>{p0, p1};
          child["Systems"][0]["ExternalPressure"] = p0 + p1;
          child["Components"][0]["MolFraction"] = p0 / (p0 + p1);
          child["Components"][1]["MolFraction"] = p1 / (p0 + p1);
        }
        child["RandomSeed"] = i ? walkerSeed(waveSeed, i, 0) : waveSeed;
        entry(i)["seed"] = child["RandomSeed"].get<std::uint64_t>();
        writeJointInput(t.dir, child);
        std::string deviceSpec;
        if (!devices.empty())
        {
          if (group == 1)
            deviceSpec = devices[slot % devices.size()];
          else
          {
            for (std::size_t w = 0; w < group; ++w)
            {
              if (w) deviceSpec.push_back(',');
              deviceSpec += devices[(slot * group + w) % devices.size()];
            }
          }
        }
        t.launched = std::chrono::steady_clock::now();
        auto& job = jobs[i];
        job.second = slot;
        job.first.start(t.dir, deviceSpec, false, true, budget.priorityAxis.has_value() || exchange.rounds != 0);
        entry(i)["pid"] = job.first.pid;
        if (!deviceSpec.empty()) entry(i)["device"] = deviceSpec;
        changed = true;
        std::cout << std::format("Window {} start {} H0 [{},{}] H1 [{},{}]\n", i, job.first.pid, t.lo[0], t.hi[0],
                                 t.lo[1], t.hi[1])
                  << std::flush;
      }
      // Batch progress snapshots. Keep per-window output private and limit live process state to the pool.
      if (changed && (jobs.empty() || lastSnapshot == started ||
                      std::chrono::steady_clock::now() - lastSnapshot >= std::chrono::seconds(2)))
      {
        gridReport(root, report);
        lastSnapshot = std::chrono::steady_clock::now();
        changed = false;
      }
      if (!jobs.empty()) std::this_thread::sleep_for(std::chrono::milliseconds(50));
    }
  };
  if (exchange.rounds)
  {
    // The standalone driver's fixed-length measurement path gives us an exact step count
    // and a terminal frame. Its pre-equilibration matrices never enter the grid estimator.
    auto production = input;
    input.erase("JointTMMCAxisBias");
    input["UseTMMCBias"] = false;
    input["Systems"][0]["MacroStateUseBias"] = false;
    input["NumberOfPreInitializationCycles"] = 0;
    input["NumberOfInitializationCycles"] = 0;
    input["NumberOfEquilibrationCycles"] = 0;
    input["NumberOfProductionCycles"] = exchange.cycles;
    auto& info = report["exchange"];
    info = {{"enabled", exchange.enabled},
            {"cycles_per_round", exchange.cycles},
            {"rounds", exchange.rounds},
            {"first_axis", exchange.firstAxis},
            {"included_in_production", false}};
    for (std::size_t r = 0; r < exchange.rounds; ++r)
    {
      const auto dir = root / std::format("exchange-{}", r);
      fs::create_directory(dir);
      auto& stage = info["stages"].emplace_back();
      stage["windows"] = report["windows"];
      for (std::size_t i = 0; i < primary; ++i) tiles[i].dir = dir / std::format("window-{}", i);
      runWave(0, 1, exchange.cycles, stage["windows"], walkerSeed(seed, r + 1));
      if (failures)
      {
        report["status"] = "incomplete_exchange";
        gridReport(root, report);
        throw std::runtime_error("A joint exchange block failed. Check the worker logs");
      }
      exchangeJointEndpoints(tiles, shape, exchange, seed, r, stage);
      stage["wall_seconds"] = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
      gridReport(root, report);
    }
    for (auto& t : tiles) t.dir = root / std::format("window-{}-{}", t.index[0], t.index[1]);
    input = std::move(production);
  }
  runWave(0, walkers, reader.numberOfProductionCycles, report["windows"], seed);
  const auto primaryFailures = failures;
  std::vector<JointTile> pooled;
  if (budget.rounds && !failures)
  {
    pooled = tiles;
    for (auto& t : pooled) t.weight.clear();
    std::vector<JointEvidence> evidence(primary);
    std::size_t first = 0;
    input.erase("JointTMMCWalkers");
    input["SimulationType"] = "MonteCarloTransitionMatrix";
    input["NumberOfProductionCycles"] = budget.cycles;
    if (budget.priorityAxis)
    {
      auto& comp = input["Components"][*budget.priorityAxis];
      for (const char* swapKey : {"SwapProbability", "SwapConventionalProbability"})
        if (comp.contains(swapKey) && comp[swapKey].get<double>() > 0.0)
          comp[swapKey] = comp[swapKey].get<double>() * budget.swapFactor;
    }
    for (std::size_t round = 0;; ++round)
    {
      for (auto i = first; i < tiles.size(); ++i)
      {
        const auto& t = tiles[i];
        const auto id = t.index[0] * shape[1] + t.index[1];
        if (t.code) continue;
        evidence[id].add(t, first ? 1uz : walkers);
        if (budget.priorityAxis) evidence[id].collect(t, first ? 1uz : walkers);
        if (first)
        {
          for (std::size_t k = 0; k < t.counts.size(); ++k) pooled[id].counts[k] += t.counts[k];
          pooled[id].visits += t.visits;
          ++evidence[id].helpers;
        }
        auto& w = report["windows"][id];
        w["round_trips"] = evidence[id].trips;
        w["extra_walkers"] = evidence[id].helpers;
        w["total_visits"] = pooled[id].visits;
      }
      nlohmann::json snapshot;
      std::vector<JointTarget> targets;
      auto selected = planJointRound(pooled, evidence, shape, budget, snapshot, seed, targets);
      snapshot["after_round"] = round;
      snapshot["wall_seconds"] = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
      if (failures || selected.empty() || round == budget.rounds)
      {
        report["stop_reason"] = failures                         ? "worker_failed"
                                : snapshot["unmet_windows"] == 0 ? "targets_met"
                                : selected.empty()               ? "window_caps"
                                                                 : "round_limit";
        report["rounds"].push_back(snapshot);
        break;
      }
      snapshot["selected_windows"] = selected;
      report["rounds"].push_back(snapshot);
      first = tiles.size();
      order.clear();
      for (const auto id : selected)
      {
        const auto& parent = pooled[id];
        JointTile helper;
        helper.index = parent.index;
        helper.lo = parent.lo;
        helper.hi = parent.hi;
        helper.start = parent.start;
        helper.scale = parent.scale;
        helper.logRatio = parent.logRatio;
        helper.dir = root / std::format("helper-{}", tiles.size() - primary);
        report["helpers"].push_back({{"window", id}, {"round", round + 1}, {"path", helper.dir.filename().string()}});
        if (budget.priorityAxis)
        {
          const auto& target = targets[id];
          helper.start = target.origin.counts;
          helper.warmStart = target.origin.file;
          const auto direction = target.neighbor == id ? 0 : (target.neighbor > id ? 1 : -1);
          if (direction > 0)
            helper.scale[target.axis] *= budget.fugacityFactor;
          else if (direction < 0)
            helper.scale[target.axis] /= budget.fugacityFactor;
          helper.logRatio[target.axis] = std::log(helper.scale[target.axis]);
          report["helpers"].back()["handoff"] = {
              {"source", target.transfer ? target.neighbor : id}, {"target_neighbor", target.neighbor},
              {"axis", target.axis}, {"initial", helper.start}, {"source_step", target.origin.step},
              {"file", helper.warmStart.lexically_relative(root).string()}, {"log_fugacity_ratios", helper.logRatio}};
        }
        order.push_back(tiles.size());
        tiles.push_back(std::move(helper));
      }
      gridReport(root, report);
      runWave(first, 1, budget.cycles, report["helpers"], seed);
    }
    report["failed_helpers"] = failures - primaryFailures;
    if (!failures) report["ensemble_components"] = jointEnsembleComponents(tiles, matrix);
  }
  summarizeGrid(root, pooled.empty() ? tiles : pooled, shape, matrix, primaryFailures, report, tiles);
  report["wall_seconds"] = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
  gridReport(root, report);
  if (failures) throw std::runtime_error("Some joint windows failed. Check grid.json and individual walker logs");
  return true;
}
}  // namespace
