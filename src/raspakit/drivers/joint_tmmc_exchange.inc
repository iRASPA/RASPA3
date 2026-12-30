// Synchronized replica exchange in pre-equilibration. A block advances every window
// independently; only its terminal state participates in the subsequent permutation.
struct JointExchange
{
  std::size_t rounds{}, cycles{}, firstAxis{};
  bool enabled{};
};

JointExchange parseJointExchange(JointInput& input, JointPair shape, const InputReader& reader, bool mobileHost,
                                 bool tetheredProtons)
{
  constexpr auto key = "JointTMMCReplicaExchange";
  if (!input.contains(key)) return {};
  if (mobileHost || tetheredProtons)
    throw std::invalid_argument(
        "JointTMMCReplicaExchange requires a rigid framework without mobile host atoms or tethered protons");
  const auto& options = input.at(key);
  if (!options.is_object() || options.size() != 4 || !options.contains("Enabled") ||
      !options.at("Enabled").is_boolean() || !options.contains("FirstAxis") ||
      !options.at("FirstAxis").is_number_unsigned() || options.at("FirstAxis").get<std::size_t>() > 1 ||
      !options.contains("Rounds") || !options.at("Rounds").is_number_unsigned() ||
      !options.contains("CyclesPerRound") || !options.at("CyclesPerRound").is_number_unsigned())
    throw std::invalid_argument(
        "JointTMMCReplicaExchange needs Enabled, FirstAxis (0 or 1), Rounds and CyclesPerRound");
  JointExchange e{options.at("Rounds").get<std::size_t>(), options.at("CyclesPerRound").get<std::size_t>(),
                  options.at("FirstAxis").get<std::size_t>(), options.at("Enabled").get<bool>()};
  if (!e.rounds || !e.cycles || shape[e.firstAxis] < 2 || reader.jointTMMCWalkers != 1 ||
      !reader.numberOfEquilibrationCycles || !reader.jointTMMCStepsPerCycle ||
      !input.value("JointTMMCTrackCrossings", false))
    throw std::invalid_argument(
        "JointTMMCReplicaExchange requires a split first axis, one primary walker, tracking, "
        "fixed steps, positive block lengths and final equilibration");
  if (e.rounds >
      std::numeric_limits<std::size_t>::max() / shape[0] / shape[1] / e.cycles / reader.jointTMMCStepsPerCycle)
    throw std::invalid_argument("JointTMMCReplicaExchange budget overflow");
  input.erase(key);
  return e;
}

// No exchange of archived hits. The two live block endpoints must both fit their
// destination. Temperature, framework and Hamiltonian are common, so their energy
// and molecular factorials cancel. The local log weights include the fugacity ladder.
void exchangeJointEndpoints(std::vector<JointTile>& tiles, JointPair shape, const JointExchange& mode,
                            std::uint64_t seed, std::size_t round, nlohmann::json& stage)
{
  std::vector<JointOrigin> live;
  std::vector<std::size_t> source(tiles.size());
  std::iota(source.begin(), source.end(), 0uz);
  for (const auto& t : tiles)
  {
    JointEvidence e;
    e.collect(t, 1);
    live.push_back(e.frames.back());
  }
  auto fits = [](const JointTile& tile, JointPair n)
  { return tile.lo[0] <= n[0] && n[0] <= tile.hi[0] && tile.lo[1] <= n[1] && n[1] <= tile.hi[1]; };
  JointPair attempts{}, eligible{}, accepted{};
  std::mt19937_64 rng(walkerSeed(seed, round, std::numeric_limits<std::uint64_t>::max()));
  for (std::size_t pass = 0; pass < 4; ++pass)
  {
    const auto axis = (mode.firstAxis + pass / 2) % 2, parity = (round + pass) % 2;
    const auto stride = axis == 0 ? shape[1] : 1uz;
    for (std::size_t i = 0; i < tiles.size(); ++i)
    {
      const auto& a = tiles[i];
      if (a.index[axis] % 2 != parity || a.index[axis] + 1 >= shape[axis]) continue;
      const auto j = i + stride;
      const auto& b = tiles[j];
      const auto x = live[i].counts, y = live[j].counts;
      ++attempts[axis];
      nlohmann::json event = {
          {"pass", pass},     {"axis", axis},      {"windows", {i, j}}, {"sources", {source[i], source[j]}},
          {"before", {x, y}}, {"eligible", false}, {"accepted", false}};
      if (fits(a, y) && fits(b, x))
      {
        ++eligible[axis];
        const double ratio = (double(y[0]) - double(x[0])) * (a.logRatio[0] - b.logRatio[0]) +
                             (double(y[1]) - double(x[1])) * (a.logRatio[1] - b.logRatio[1]);
        if (!isFiniteValue(ratio)) throw std::runtime_error("Invalid exchange acceptance ratio");
        const auto draw = std::generate_canonical<double, 53>(rng);
        const bool accept = mode.enabled && (ratio >= 0.0 || draw == 0.0 || std::log(draw) < ratio);
        event["eligible"] = true;
        event["log_ratio"] = ratio;
        event["uniform"] = draw;
        event["accepted"] = accept;
        if (accept)
        {
          ++accepted[axis];
          std::swap(live[i], live[j]);
          std::swap(source[i], source[j]);
        }
      }
      stage["pairs"].push_back(std::move(event));
    }
  }
  stage["attempts"] = attempts;
  stage["eligible"] = eligible;
  stage["accepted"] = accepted;
  stage["source_windows"] = source;
  for (std::size_t i = 0; i < tiles.size(); ++i)
  {
    auto& t = tiles[i];
    if (!fits(t, live[i].counts)) throw std::runtime_error("Out-of-bounds replica exchange");
    t.start = live[i].counts;
    t.warmStart = std::move(live[i].file);
    t.code = -1;
    t.visits = 0;
    t.counts.clear();
    t.logWeight.clear();
  }
}
