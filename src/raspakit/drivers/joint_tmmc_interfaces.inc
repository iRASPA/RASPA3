// Select directed interfaces after a complete pass. A donor must have actually visited
// the common state. A warm start has no statistical weight until re-equilibration ends.
struct JointGap
{
  std::size_t left, right, axis, support;
  bool missing;
};

struct JointTarget
{
  std::size_t window{}, neighbor{}, axis{};
  bool transfer{};
  JointOrigin origin;
};

std::vector<std::size_t> targetJointInterfaces(const std::vector<JointTile>& tiles,
                                               const std::vector<JointEvidence>& evidence,
                                               const std::vector<JointNeed>& needs,
                                               const std::vector<JointGap>& gaps, const JointBudget& budget,
                                               const std::vector<std::size_t>& eligible, std::uint64_t seed,
                                               std::vector<JointTarget>& targets)
{
  const auto n = tiles.size();
  std::vector<std::size_t> component(n);
  std::iota(component.begin(), component.end(), 0uz);
  auto root = [&](std::size_t i)
  {
    while (component[i] != i) i = component[i] = component[component[i]];
    return i;
  };
  for (const auto& g : gaps)
    if (!g.missing) component[root(g.right)] = root(g.left);

  struct Choice
  {
    double score;
    std::size_t tie;
    JointTarget target;
  };
  std::vector<Choice> candidates;
  for (const auto& g : gaps)
  {
    if (g.support >= budget.shared) continue;
    for (auto i : {g.left, g.right})
    {
      if (evidence[i].helpers >= budget.perWindow) continue;
      const auto j = i == g.left ? g.right : g.left;
      const auto& a = tiles[i];
      const auto& b = tiles[j];
      // Match both molecule counts. Prefer donor states with persistent support on the far
      // side and little evidence on this side. Never trim or add molecules to force a fit.
      const JointOrigin* best = nullptr;
      double quality = -1.0;
      for (const auto& f : evidence[j].frames)
      {
        const auto [x, y] = f.counts;
        if (x < a.lo[0] || x > a.hi[0] || y < a.lo[1] || y > a.hi[1]) continue;
        const auto u = a.offset(x, y), v = b.offset(x, y);
        const double q = (1.0 + double(std::min(evidence[j].persistent[v], budget.shared)) / double(budget.shared) +
                          0.5 * double(!a.counts[u])) /
                         (1.0 + double(evidence[i].persistent[u]));
        if (!best || q > quality || (q == quality && f.step > best->step))
        {
          best = &f;
          quality = q;
        }
      }
      const double score =
          (6.0 * double(g.axis == *budget.priorityAxis) + 3.0 * double(root(i) != root(j)) + 2.0 * double(g.missing) +
           (best ? 5.0 + quality : 0.0) + 1.0 - double(g.support) / double(budget.shared)) /
          (1.0 + double(evidence[i].helpers));
      const auto& origin = best ? *best : evidence[i].frames.back();
      candidates.push_back({score, walkerSeed(seed, i, j), {i, j, g.axis, best != nullptr, origin}});
    }
  }
  std::sort(candidates.begin(), candidates.end(),
            [](const auto& a, const auto& b) { return std::tie(a.score, a.tie) > std::tie(b.score, b.tie); });
  std::vector<std::size_t> order;
  std::vector<bool> used(n);
  targets.resize(n);
  for (const auto& c : candidates)
  {
    const auto& t = c.target;
    if (order.size() == budget.batch) break;
    if (used[t.window] || (used[t.neighbor] && targets[t.neighbor].neighbor == t.window)) continue;
    targets[t.window] = t;
    used[t.window] = true;
    order.push_back(t.window);
  }
  // If only a traversal deficit remains, start from a real terminal frame at unchanged fugacity.
  for (auto i : eligible)
  {
    if (order.size() == budget.batch) break;
    if (used[i] || !needs[i].deficientAxes) continue;
    targets[i] = {i, i, *budget.priorityAxis, false, evidence[i].frames.back()};
    order.push_back(i);
  }
  return order;
}
