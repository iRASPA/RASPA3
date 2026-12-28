// Included after JointTile. Keep each independently learned bias as a separate WHAM ensemble.
// Only the scheduling diagnostics below pool counts from different ensembles.
struct JointBudget
{
  std::size_t rounds{}, batch{}, cycles{}, perWindow{}, shared{}, trips{};
  std::optional<std::size_t> priorityAxis;
  double swapFactor{1.0}, fugacityFactor{1.0};
};

JointBudget jointBudget(JointInput& input, JointPair shape, const InputReader& reader, bool mobileHost,
                        bool tetheredProtons)
{
  constexpr auto key = "JointTMMCAdaptiveWalkers";
  if (!input.contains(key)) return {};
  const auto& options = input.at(key);
  const bool transfer = options.contains("InterfaceSampling");
  if (!options.is_object() || options.size() != (transfer ? 7uz : 6uz) || shape[0] * shape[1] < 2 || !reader.jointTMMCStepsPerCycle ||
      !input.value("JointTMMCTrackCrossings", false))
    throw std::invalid_argument(
        "JointTMMCAdaptiveWalkers requires six controls, a split grid, "
        "JointTMMCStepsPerCycle and JointTMMCTrackCrossings=true");
  auto count = [&](const char* name)
  {
    if (!options.contains(name) || !options.at(name).is_number_unsigned() || !options.at(name).get<std::size_t>())
      throw std::invalid_argument(std::format("JointTMMCAdaptiveWalkers requires a positive integer {}", name));
    return options.at(name).get<std::size_t>();
  };
  JointBudget b{count("MaxRounds"),
                count("WalkersPerRound"),
                count("CyclesPerWalker"),
                count("MaxExtraWalkersPerWindow"),
                count("MinSharedVisitsPerHalf"),
                count("MinRoundTrips"), std::nullopt};
  if (transfer)
  {
    if (mobileHost || tetheredProtons)
      throw std::invalid_argument(
          "InterfaceSampling requires a rigid framework without mobile host atoms or tethered protons");
    const auto& cfg = options.at("InterfaceSampling");
    if (!cfg.is_object() || cfg.size() != 3 || !cfg.contains("PriorityAxis") ||
        !cfg.at("PriorityAxis").is_number_unsigned() || cfg.at("PriorityAxis").get<std::size_t>() > 1 ||
        !input.contains("JointTMMCFugacityScales") || !reader.numberOfEquilibrationCycles)
      throw std::invalid_argument("InterfaceSampling requires PriorityAxis 0 or 1, two multipliers, "
                                  "JointTMMCFugacityScales and re-equilibration");
    b.priorityAxis = cfg.at("PriorityAxis").get<std::size_t>();
    const auto factor = [&](const char* field)
    {
      if (!cfg.contains(field) || !cfg.at(field).is_number() || !isFiniteValue(cfg.at(field).get<double>()) ||
          cfg.at(field).get<double>() < 1.0)
        throw std::invalid_argument(std::format("InterfaceSampling {} must be finite and at least one", field));
      return cfg.at(field).get<double>();
    };
    b.swapFactor = factor("SwapMultiplier");
    b.fugacityFactor = factor("FugacityMultiplier");
    const auto& component = input.at("Components").at(*b.priorityAxis);
    bool hasPositiveSwap = false;
    for (const char* swapKey : {"SwapProbability", "SwapConventionalProbability"})
    {
      if (!component.contains(swapKey)) continue;
      if (!component.at(swapKey).is_number())
      {
        hasPositiveSwap = false;
        break;
      }
      const double w = component.at(swapKey).get<double>();
      if (!isFiniteValue(w) || w < 0.0 || !isFiniteValue(w * b.swapFactor))
      {
        hasPositiveSwap = false;
        break;
      }
      if (w > 0.0) hasPositiveSwap = true;
    }
    if (shape[*b.priorityAxis] == 1 || !hasPositiveSwap)
      throw std::invalid_argument(
          "InterfaceSampling needs a split priority axis with positive SwapProbability or SwapConventionalProbability");
  }
  // Check the entire grid's maximum histogram budget before creating the run directory.
  const auto n = shape[0] * shape[1];
  auto product = [](std::size_t a, std::size_t b)
  {
    if (a > std::numeric_limits<std::size_t>::max() / b)
      throw std::invalid_argument("JointTMMCAdaptiveWalkers budget overflow");
    return a * b;
  };
  const auto base = product(product(n, reader.jointTMMCWalkers), reader.numberOfProductionCycles);
  const auto extra = product(std::min(product(b.rounds, std::min(n, b.batch)), product(n, b.perWindow)), b.cycles);
  if (base > std::numeric_limits<std::size_t>::max() / reader.jointTMMCStepsPerCycle ||
      extra > std::numeric_limits<std::size_t>::max() / reader.jointTMMCStepsPerCycle - base)
    throw std::invalid_argument("JointTMMCAdaptiveWalkers budget overflow");
  input.erase(key);
  return b;
}

struct JointOrigin
{
  JointPair counts{};
  std::filesystem::path file;
  std::size_t step{};
};

struct JointEvidence
{
  JointPair trips{};
  std::size_t helpers{};
  std::vector<std::size_t> persistent;
  std::vector<JointOrigin> frames;

  void collect(const JointTile& tile, std::size_t walkers)
  {
    for (std::size_t w = 0; w < walkers; ++w)
    {
      const auto dir = (walkers == 1 ? tile.dir : tile.dir / "joint-tmmc" / std::format("walker-{}", w)) / "tmmc";
      if (!std::filesystem::is_regular_file(dir / "handoff.json"))
        throw std::runtime_error("Missing joint handoff manifest");
      const auto index = nlohmann::json::parse(std::ifstream(dir / "handoff.json"));
      for (std::size_t slot = 0; slot <= 4; ++slot)
      {
        const auto name = std::format("face-{}.json", slot);
        if (slot < 4 && !index.contains(name)) continue;
        if (!index.contains(name) || !std::filesystem::is_regular_file(dir / name))
          throw std::runtime_error("Invalid joint handoff manifest");
        const auto& raw = index.at(name);
        const auto n = raw.at("counts").get<JointPair>();
        const auto step = raw.at("step").get<std::size_t>();
        if (!tile.seen(n[0], n[1]) || !step || step > tile.visits / walkers ||
            (slot == 4 && step != tile.visits / walkers))
          throw std::runtime_error("Invalid joint handoff manifest");
        frames.push_back({n, dir / name, step});
      }
    }
  }

  // Read O(window area) counters once. Never replay or retain long travel traces in the coordinator.
  void add(const JointTile& tile, std::size_t walkers)
  {
    if (persistent.empty()) persistent.resize(tile.counts.size());
    auto remaining = tile.counts;
    for (std::size_t w = 0; w < walkers; ++w)
    {
      const auto path = walkers == 1 ? tile.dir : tile.dir / "joint-tmmc" / std::format("walker-{}", w);
      std::ifstream file(path / "tmmc" / "crossings.csv");
      const auto invalid = [&] { throw std::runtime_error("Invalid crossing counters in " + path.string()); };
      std::string line;
      if (!std::getline(file, line)) invalid();
      for (std::size_t a = 0; a < 2; ++a)
      {
        const auto label = std::format(",traversals{}=", a);
        const auto pos = line.find(label);
        if (pos == std::string::npos) invalid();
        std::size_t legs{};
        const auto end = line.data() + line.size();
        const auto [ptr, err] = std::from_chars(line.data() + pos + label.size(), end, legs);
        if (err != std::errc{} || (ptr != end && *ptr != ',') || legs > tile.visits / walkers) invalid();
        trips[a] += legs / 2;  // Two one-way paths from different walkers never make a return.
      }
      std::getline(file, line);
      std::getline(file, line);
      std::size_t samples = 0;
      for (std::size_t k = 0; k < persistent.size(); ++k)
      {
        if (!std::getline(file, line)) invalid();
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        std::size_t state{}, x{}, y{}, ignore{}, first{}, second{};
        if (!(row >> state >> x >> y >> ignore >> ignore >> ignore >> ignore >> first >> second) || state != k ||
            x != tile.lo[0] + k / tile.width() || y != tile.lo[1] + k % tile.width() || first > remaining[k] ||
            second > remaining[k] - first)
          invalid();
        remaining[k] -= first + second;
        samples += first + second;
        persistent[k] += std::min(first, second);
      }
      if (samples != tile.visits / walkers) invalid();
    }
    if (std::ranges::any_of(remaining, [](auto n) { return n != 0; }))
      throw std::runtime_error("Crossing totals disagree with joint histogram");
  }
};

// A helper may visit a disjoint island of its parent window. Check the actual ensemble graph
// before fitting WHAM, even when the pooled rectangular window graph looks connected.
std::size_t jointEnsembleComponents(const std::vector<JointTile>& ensembles,
                                    const TransitionMatrixMultidimensional& matrix)
{
  std::vector<std::size_t> owner(matrix.totalNumberOfStates, ensembles.size()), parent(ensembles.size());
  std::iota(parent.begin(), parent.end(), 0uz);
  auto root = [&](std::size_t i)
  {
    while (parent[i] != i) i = parent[i] = parent[parent[i]];
    return i;
  };
  std::size_t components = ensembles.size();
  for (std::size_t i = 0; i < ensembles.size(); ++i)
  {
    const auto& t = ensembles[i];
    for (std::size_t k = 0; k < t.counts.size(); ++k)
    {
      if (!t.counts[k]) continue;
      auto& prev = owner[(t.lo[0] + k / t.width() - matrix.minMacrostate[0]) * matrix.numberOfStates[1] + t.lo[1] +
                         k % t.width() - matrix.minMacrostate[1]];
      if (prev == ensembles.size())
        prev = i;
      else if (auto a = root(i), b = root(prev); a != b)
      {
        parent[a] = b;
        --components;
      }
    }
  }
  return components;
}

struct JointNeed
{
  std::size_t missing{}, weak{}, deficientAxes{};
  double deficit{};
};

#include "joint_tmmc_interfaces.inc"

std::vector<std::size_t> planJointRound(const std::vector<JointTile>& pooled,
                                        const std::vector<JointEvidence>& evidence, JointPair shape,
                                        const JointBudget& budget, nlohmann::json& snapshot, std::uint64_t seed,
                                        std::vector<JointTarget>& targets)
{
  std::vector<JointNeed> needs(pooled.size());
  std::vector<JointGap> gaps;
  JointPair shared{}, persistent{}, trips{};
  for (std::size_t i = 0; i < pooled.size(); ++i)
  {
    const auto& a = pooled[i];
    for (std::size_t axis = 0; axis < 2; ++axis)
    {
      trips[axis] += evidence[i].trips[axis];
      if (a.hi[axis] > a.lo[axis] && evidence[i].trips[axis] < budget.trips)
      {
        ++needs[i].deficientAxes;
        needs[i].deficit += 1.0 - double(evidence[i].trips[axis]) / double(budget.trips);
      }
      if (a.index[axis] + 1 == shape[axis]) continue;
      const auto j = i + (axis == 0 ? shape[1] : 1uz);
      const auto& b = pooled[j];
      bool common = false;
      std::size_t support = 0;
      for (auto x = b.lo[0]; x <= a.hi[0]; ++x)
        for (auto y = b.lo[1]; y <= a.hi[1]; ++y)
        {
          const auto u = a.offset(x, y), v = b.offset(x, y);
          if (!a.counts[u] || !b.counts[v]) continue;
          common = true;
          support = std::max(support, std::min(evidence[i].persistent[u], evidence[j].persistent[v]));
        }
      if (budget.priorityAxis) gaps.push_back({i, j, axis, support, !common});
      if (common) ++shared[axis];
      if (support >= budget.shared)
        ++persistent[axis];
      else
        for (auto id : {i, j})
        {
          if (!common) ++needs[id].missing;
          ++needs[id].weak;
          needs[id].deficit += 1.0 - double(support) / double(budget.shared);
        }
    }
  }
  std::vector<std::size_t> order;
  std::size_t unmet = 0;
  for (std::size_t i = 0; i < pooled.size(); ++i)
    if (needs[i].weak || needs[i].deficientAxes)
    {
      ++unmet;
      if (evidence[i].helpers < budget.perWindow) order.push_back(i);
    }
  auto rank = [&](std::size_t i)
  {
    // Temper repeated allocations to the same blocked tile. Break exact ties in grid order.
    const auto& s = needs[i];
    return (4.0 * double(s.missing) + s.deficit) / (1.0 + double(evidence[i].helpers));
  };
  std::stable_sort(order.begin(), order.end(), [&](auto i, auto j) { return rank(i) > rank(j); });
  snapshot = {{"shared_interfaces", shared},
              {"persistent_interfaces", persistent},
              {"round_trips", trips},
              {"unmet_windows", unmet}};
  if (budget.priorityAxis)
    return targetJointInterfaces(pooled, evidence, needs, gaps, budget, order, seed, targets);
  order.resize(std::min(order.size(), budget.batch));
  return order;
}
