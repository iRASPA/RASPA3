// State-specific PIP dimer energies. A proposal may use any geometrically verified parent;
// native or memo lookups can bypass this cache without requiring an acceptance callback.
#pragma once
#include <climits>
#include <memory>
#include <stdexcept>

#include "local_co2_clusters.hpp"
#include "potential/2b/x2b-v9x.h"
#include "potential/2b/x2b_A1B2_A1B2_v1x.h"

namespace raspa_pair_pip
{
#if defined(__ELF__) && (defined(__GNUC__) || defined(__clang__))
extern "C" void* raspa_pair_pip_create() __attribute__((weak));
extern "C" void raspa_pair_pip_destroy(void*) __attribute__((weak));
extern "C" int raspa_pair_pip_evaluate(void*, int, int, int, int, int, int, int, const double*, const double*,
                                       const double*, int, const int*, double*) __attribute__((weak));
#else
inline constexpr auto raspa_pair_pip_create = static_cast<void* (*)()>(nullptr);
inline constexpr auto raspa_pair_pip_destroy = static_cast<void (*)(void*)>(nullptr);
inline constexpr auto raspa_pair_pip_evaluate =
    static_cast<int (*)(void*, int, int, int, int, int, int, int, const double*, const double*, const double*, int,
                        const int*, double*)>(nullptr);
#endif
struct DeviceDelete
{
  void operator()(void* p) const
  {
    if (p && raspa_pair_pip_destroy) raspa_pair_pip_destroy(p);
  }
};
struct Term
{
  int first, second;
  double energy;
};
struct State
{
  std::vector<double> xyz;
  std::vector<Term> terms;
  double total{};
  int slot{-1};
};
inline std::vector<int> pairs(bblock::System& system, const std::vector<double>& xyz, int added, bool local,
                              double cutoff, const std::vector<double>& cell, const std::vector<double>& inverse)
{
  const std::size_t n = xyz.size() / 9;
  std::vector<std::size_t> list;
  if (n < 2 || (local && added < 0)) return {};
  if (!local)
    list = system.GetPairList(2, cutoff, 0, n, false);
  else
  {
    const auto centers = raspa_co2_clusters::candidateCenters(xyz, added, cutoff, inverse);
    std::vector<int> tags(3 * n);
    std::iota(tags.begin(), tags.end(), 1);
    systools::AddClusters(2, cutoff, centers, n, true, cell, inverse, xyz, raspa_co2_clusters::firstAtoms(n),
                          std::vector<std::size_t>(n, 1), tags, list, false);
  }
  std::vector<int> out;
  for (std::size_t i = 0; i < list.size(); i += 2)
  {
    const int a = static_cast<int>(list[i]), b = static_cast<int>(list[i + 1]);
    if (!local || a == added || b == added)
    {
      out.push_back(a);
      out.push_back(b);
    }
  }
  return out;
}

class Cache
{
  std::vector<State> states_;
  std::vector<double> cell_;
  double cutoff_{};
  bool water_{}, gpu_{};
  std::unique_ptr<void, DeviceDelete> device_;
  static int reindex(int k, int removed, int added)
  {
    if (k == removed) return -1;
    const int idx = k - (removed >= 0 && k > removed);
    return idx + (added >= 0 && idx >= added);
  }

 public:
  std::size_t rebuilds{}, updates{}, hits{}, oldPairsReused{}, newPairsEvaluated{}, gpuUpdates{}, gpuRebuilds{},
      fallbacks{};
  double evaluate(bblock::System& system, bool water, bool gpu)
  {
    const auto cell = system.GetBox(), inverse = InvertUnitCell(cell);
    const double cutoff = system.Get2bCutoff();
    if (cell_ != cell || cutoff != cutoff_ || water != water_ || gpu != gpu_)
    {
      states_.clear();
      cell_ = cell;
      cutoff_ = cutoff;
      water_ = water;
      gpu_ = gpu;
    }
    State trial;
    trial.xyz = system.GetRealXyz();
    const auto n = trial.xyz.size() / 9;
    if (!n) return 0;
    if (n > static_cast<std::size_t>(INT_MAX) / 9) throw std::length_error("PIP pair index overflow");
    systools::FixMonomerCoordinates(trial.xyz, cell, inverse, std::vector<std::size_t>(n, 3),
                                    raspa_co2_clusters::firstAtoms(n));
    system.SetPBC(cell);
    auto parent = states_.end();
    int removed = -1, added = -1;
    for (auto it = states_.begin(); it != states_.end(); ++it)
    {
      const auto change = raspa_co2_clusters::singleChange(it->xyz, trial.xyz);
      if (!change) continue;
      constexpr auto none = raspa_co2_clusters::noMolecule;
      if (change->removed == none && change->added == none)
      {
        std::rotate(states_.begin(), it, it + 1);
        ++hits;
        return states_.front().total;
      }
      if (parent == states_.end())
      {
        parent = it;
        removed = change->removed == none ? -1 : static_cast<int>(change->removed);
        added = change->added == none ? -1 : static_cast<int>(change->added);
      }
    }
    const bool local = parent != states_.end();
    if (local)
    {
      std::rotate(states_.begin(), parent, parent + 1);
      parent = states_.begin();
    }
    auto keys = pairs(system, trial.xyz, added, local, cutoff, cell, inverse);
    if (local)
    {
      trial.terms.reserve(parent->terms.size() + keys.size() / 2);
      for (const auto& prior : parent->terms)
      {
        int a = reindex(prior.first, removed, added), b = reindex(prior.second, removed, added);
        if (a >= 0 && b >= 0)
        {
          trial.terms.push_back({a, b, prior.energy});
          ++oldPairsReused;
        }
      }
    }
    else
      trial.terms.reserve(keys.size() / 2);
    double magnitude = 0;
    if (gpu)
    {
      if (!raspa_pair_pip_create || !raspa_pair_pip_evaluate || !raspa_pair_pip_destroy)
        throw std::runtime_error("Missing accepted-state PIP CUDA companion");
      if (!device_) device_.reset(raspa_pair_pip_create());
      if (!device_) throw std::runtime_error("PIP CUDA backend initialization failed");
      bool active[4] = {};
      for (const auto& st : states_) active[st.slot] = true;
      while (active[++trial.slot])
      {
      }
      double value[2]{};
      const double* incoming = (!local || added < 0) ? trial.xyz.data() : trial.xyz.data() + 9 * added;
      const int status =
          raspa_pair_pip_evaluate(device_.get(), water, trial.slot, local ? parent->slot : -1, static_cast<int>(n),
                                  local ? static_cast<int>(parent->xyz.size() / 9) : 0, removed, added, incoming,
                                  cell.data(), inverse.data(), static_cast<int>(keys.size() / 2), keys.data(), value);
      if (status) throw std::runtime_error("Accepted-state PIP CUDA evaluation failed");
      trial.total = value[0];
      magnitude = value[1];
      for (std::size_t k = 0; k < keys.size(); k += 2) trial.terms.push_back({keys[k], keys[k + 1], 0});
      if (local)
        ++gpuUpdates;
      else
        ++gpuRebuilds;
    }
    else
    {
      std::vector<double> first(9 * keys.size() / 2), second(first.size());
      for (std::size_t k = 0; k < keys.size() / 2; ++k)
      {
        std::copy_n(trial.xyz.data() + 9 * keys[2 * k], 9, first.data() + 9 * k);
        std::copy_n(trial.xyz.data() + 9 * keys[2 * k + 1], 9, second.data() + 9 * k);
      }
      if (!keys.empty())
        systools::GetCloseDimerImage(cell, inverse, 3, 3, keys.size() / 2, first.data(), second.data());
      static const x2b_A1B2_A1B2_deg5::x2b_A1B2_A1B2_v1x co2pot("co2", "co2");
      for (std::size_t k = 0; k < keys.size() / 2; ++k)
      {
        const double* a = first.data() + 9 * k;
        const double* b = second.data() + 9 * k;
        const double en = water ? x2o::x2b_v9x::eval(a, b, 1) : co2pot.eval(a, b, 1);
        trial.terms.push_back({keys[2 * k], keys[2 * k + 1], en});
      }
      // Canonical order makes recomputed totals independent of accepted/rejected path.
      std::sort(trial.terms.begin(), trial.terms.end(), [](const Term& a, const Term& b)
                { return a.first != b.first ? a.first < b.first : a.second < b.second; });
      long double sum = 0, absolute = 0;
      for (const auto& term : trial.terms)
      {
        sum += term.energy;
        absolute += std::abs(term.energy);
      }
      trial.total = static_cast<double>(sum);
      magnitude = static_cast<double>(absolute);
    }
    newPairsEvaluated += keys.size() / 2;
    if (!std::isfinite(trial.total) || !(64 * std::numeric_limits<double>::epsilon() * magnitude < 1e-8))
    {
      ++fallbacks;
      return system.TwoBodyEnergy(false);
    }
    if (local)
      ++updates;
    else
      ++rebuilds;
    if (states_.size() == 3) states_.pop_back();
    states_.insert(states_.begin(), std::move(trial));
    return states_.front().total;
  }
};
}  // namespace raspa_pair_pip
