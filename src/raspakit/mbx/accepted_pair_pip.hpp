#include "../raspa27_profile.hpp"
// State-specific PIP dimer energies. A proposal may use any geometrically verified parent;
// native or memo lookups can bypass this cache without requiring an acceptance callback.
#pragma once
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <stdexcept>

#include "local_co2_clusters.hpp"
#include "model_traits.hpp"
#include "potential/2b/x2b-v9x.h"
#include "potential/2b/x2b_A1B2_A1B2_v1x.h"

namespace raspa_pair_pip
{
// Non-negative values are part of the CUDA companion ABI.
enum class Model : int { Native = -1, CO2 = 0, Water = 1, CO2CM590 = 2 };

// Only guest monomers enter this PIP. Fixed framework charges enter the field separately.
constexpr Model specialization(raspa_mbx::ModelTraits model)
{
  if (model.water) return Model::Water;
  if (model.co2) return Model::CO2;
  if (model.cm590) return Model::CO2CM590;
  return Model::Native;
}

#if defined(__ELF__) && (defined(__GNUC__) || defined(__clang__))
extern "C" int raspa_pair_pip_supports_cm590() __attribute__((weak));
extern "C" void* raspa_pair_pip_create() __attribute__((weak));
extern "C" void raspa_pair_pip_destroy(void*) __attribute__((weak));
extern "C" int raspa_pair_pip_evaluate(void*, int, int, int, int, int, int, int, const double*, const double*,
                                       const double*, int, const int*, double*) __attribute__((weak));
#else
inline constexpr auto raspa_pair_pip_supports_cm590 = static_cast<int (*)()>(nullptr);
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
#if defined(__ELF__) && (defined(__GNUC__) || defined(__clang__))
extern "C" int raspa_pair_pip_evaluate_v2(void*, int, int, int, int, int, int, int, const double*, const double*,
                                          const double*, int, const int*, double, int, int, int*, double*, int*)
    __attribute__((weak));
#else
inline constexpr auto raspa_pair_pip_evaluate_v2 =
    static_cast<int (*)(void*, int, int, int, int, int, int, int, const double*, const double*, const double*, int,
                        const int*, double, int, int, int*, double*, int*)>(nullptr);
#endif
inline bool flag(const char* name)
{
  const char* value = std::getenv(name);
  return value && std::strcmp(value, "1") == 0;
}
struct Term
{
  int first, second;
  double energy;
};
struct State
{
  std::vector<double> xyz, identity;
  std::vector<Term> terms;
  double total{};
  // Long-double update limits cancellation when propagating individual trial totals.
  long double precise{}, magnitude{};
  double errorBound{};
  int slot{-1};
  unsigned depth{};  ///< Single-molecule updates since the last full evaluation.
};
inline std::vector<int> pairs(bblock::System& system, const std::vector<double>& xyz, int added, bool local,
                              double cutoff, const std::vector<double>& cell, const std::vector<double>& inverse)
{
  Raspa27Scope p27_dimers_host_native_search("dimers_host_native_search");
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

// A single-image sphere is guaranteed when 2*r is below all plane spacings.
// A boundary within the arithmetic guard delegates to MBX's spatial tree.
// The guard needs no term for the distance that a molecule has drifted: 'evaluate' has put the first atoms into
// the central cell (systools::FixMonomerCoordinates), so that no coordinate is larger than the cell vectors.
inline std::vector<int> linearPairs(const std::vector<double>& xyz, int moved, double cutoff,
                                    const std::vector<double>& box, const std::vector<double>& inv, bool& boundary)
{
  Raspa27Scope p27_dimers_host_linear_search("dimers_host_linear_search");
  std::vector<int> keys;
  if (moved < 0) return keys;
  double scale = cutoff * cutoff;
  for (double v : box) scale += v * v;
  const double guard = 256 * std::numeric_limits<double>::epsilon() * scale;
  for (int j = 0; j < static_cast<int>(xyz.size() / 9); j++)
  {
    if (j == moved) continue;
    double d[3], image[3];
    for (int c = 0; c < 3; c++) d[c] = xyz[9 * j + c] - xyz[9 * moved + c];
    for (int c = 0; c < 3; c++) image[c] = std::floor(inv[c] * d[0] + inv[c + 3] * d[1] + inv[c + 6] * d[2] + 0.5);
    for (int c = 0; c < 3; c++) d[c] -= box[c] * image[0] + box[c + 3] * image[1] + box[c + 6] * image[2];
    const double r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    boundary |= std::abs(r2 - cutoff * cutoff) <= guard;
    if (r2 < cutoff * cutoff)
    {
      keys.push_back(std::min(moved, j));
      keys.push_back(std::max(moved, j));
    }
  }
  return keys;
}
inline std::vector<int> membership(const std::vector<int>& keys, int n, int moved)
{
  std::vector<int> members(n);
  for (std::size_t k = 0; k < keys.size(); k += 2)
  {
    const auto j = keys[k] == moved ? keys[k + 1] : keys[k];
    ++members[j];
  }
  return members;
}
class Cache
{
  std::vector<State> states_;
  std::vector<double> cell_;
  double cutoff_{};
  Model model_{Model::Native};
  bool gpu_{};
  unsigned mode_{}, epochTrials_{};
  std::size_t retainedFront_{}, restoredSlot_{};
  bool verifyLists_{flag("MBX_VERIFY_GPU_DIMER_LIST")}, verifyEnergies_{flag("MBX_VERIFY_GPU_DIMER_UPDATES")};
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
  std::size_t skippedHostRecords{}, compactUpdates{};
  std::size_t linearUpdates{}, deviceListUpdates{}, incrementalUpdates{}, rebases{}, verifiedLists{},
      verifiedEnergies{};
  std::size_t retainedFront() const noexcept { return retainedFront_; }
  std::size_t restoredSlots() const noexcept { return restoredSlot_; }
  Cache() = default;
  Cache(Cache&&) noexcept = default;
  Cache& operator=(Cache&&) noexcept = default;
  ~Cache()
  {
    if ((retainedFront_ || restoredSlot_) && flag("MBX_DIMER_ROUTE_COUNTS"))
      std::fprintf(stderr, "MBX_GPU_RETAINED_PAIRS front=%zu restored=%zu\n", retainedFront_, restoredSlot_);
    if ((rebuilds || fallbacks) && flag("MBX_DIMER_ROUTE_COUNTS"))
      std::fprintf(stderr,
                   "PIP25 linear_updates=%zu device_list_updates=%zu incremental_updates=%zu rebases=%zu "
                   "verified_lists=%zu verified_energies=%zu fallbacks=%zu host_skip_updates=%zu compact_updates=%zu\n",
                   linearUpdates, deviceListUpdates, incrementalUpdates, rebases, verifiedLists, verifiedEnergies,
                   fallbacks, skippedHostRecords, compactUpdates);
  }
  double evaluate(bblock::System& system, Model model, bool gpu, bool modelCutoff = false, bool linear = false,
                  bool deviceList = false, bool incremental = false, bool skipHostRecords = false,
                  bool compactDeviceList = false, bool fusedRows = false,
                  const std::vector<double>& retained = {}, const std::vector<double>& candidate = {})
  {
    if (model == Model::Native) throw std::invalid_argument("No specialized accepted-dimer polynomial for this model");
    const bool water = model == Model::Water;
    if (gpu && model == Model::CO2CM590 && (!raspa_pair_pip_supports_cm590 || !raspa_pair_pip_supports_cm590()))
      throw std::invalid_argument("Selected CUDA companion lacks the co2cm590 dimer potential");
    const auto cell = system.GetBox(), inverse = InvertUnitCell(cell);
    // MBX 1.4.0 x2o::x2b_v9x::r2f, the O--O switch outer radius.
    // CO2 uses its configured search radius. Electrostatics/dispersion use their own settings.
    const double cutoff = (water && modelCutoff) ? std::min(6.5, system.Get2bCutoff()) : system.Get2bCutoff();
    deviceList &= gpu;
    incremental &= gpu;
    skipHostRecords &= gpu;
    compactDeviceList &= deviceList;
    const bool skipLedger = gpu && (skipHostRecords || deviceList || incremental);
    const unsigned mode = unsigned(modelCutoff) | (unsigned(linear) << 1) | (unsigned(deviceList) << 2) |
                          (unsigned(incremental) << 3) | (unsigned(skipHostRecords) << 4) |
                          (unsigned(compactDeviceList) << 5) | (unsigned(fusedRows) << 6);
    if (cell_ != cell || cutoff != cutoff_ || model != model_ || gpu != gpu_ || mode != mode_)
    {
      states_.clear();
      cell_ = cell;
      cutoff_ = cutoff;
      model_ = model;
      gpu_ = gpu;
      mode_ = mode;
      epochTrials_ = 0;
    }
    State trial;
    trial.identity = candidate;
    trial.xyz = system.GetRealXyz();
    const auto n = trial.xyz.size() / 9;
    if (!n) return 0;
    if (n > static_cast<std::size_t>(INT_MAX) / 9) throw std::length_error("PIP pair index overflow");
    systools::FixMonomerCoordinates(trial.xyz, cell, inverse, std::vector<std::size_t>(n, 3),
                                    raspa_co2_clusters::firstAtoms(n));
    system.SetPBC(cell);
    // Commit lazily, even across memo hits. The current accepted state is the authority,
    // never the last proposed state. Retaining one slot also releases speculative GPU rows.
    if (gpu && !retained.empty())
    {
      const auto selected = std::find_if(states_.begin(), states_.end(),
                                         [&](const auto& s) { return s.identity == retained; });
      if (selected != states_.end())
      {
        ++(selected == states_.begin() ? retainedFront_ : restoredSlot_);
        std::iter_swap(states_.begin(), selected);
        states_.resize(1);
      }
    }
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
      // The state with the least accumulated error: of a refused trial and the state it was made from, both one
      // molecule away (a second trial of that molecule), the state, which then is not dropped for the trials.
      // (the error is zero where the pairs are summed anew: the depth then tells the two apart)
      if (parent == states_.end() || it->errorBound < parent->errorBound ||
          (it->errorBound == parent->errorBound && it->depth < parent->depth))
      {
        parent = it;
        removed = change->removed == none ? -1 : static_cast<int>(change->removed);
        added = change->added == none ? -1 : static_cast<int>(change->added);
      }
    }
    // Reserve 128 fresh geometry IDs per epoch. Rebase after 96 new trials;
    // this also bounds accumulated finite-precision error across local updates.
    if (incremental && (parent == states_.end() || epochTrials_ >= 96))
    {
      if (!states_.empty()) ++rebases;
      states_.clear();
      parent = states_.end();
      epochTrials_ = 0;
    }
    const bool local = parent != states_.end();
    if (local)
    {
      std::rotate(states_.begin(), parent, parent + 1);
      parent = states_.begin();
      trial.depth = parent->depth + 1;
    }
    if ((linear || deviceList) && local)
    {
      for (int c = 0; c < 3; c++)
        if (!(2 * cutoff * std::hypot(inverse[c], inverse[c + 3], inverse[c + 6]) < 1))
        {
          ++fallbacks;
          states_.clear();
          return system.TwoBodyEnergy(false);
        }
    }
    bool boundary = false;
    const bool hostScan = linear && local && !deviceList;
    std::vector<int> keys;
    if (hostScan)
    {
      keys = linearPairs(trial.xyz, added, cutoff, cell, inverse, boundary);
      ++linearUpdates;
      if (boundary)
      {
        keys = pairs(system, trial.xyz, added, local, cutoff, cell, inverse);
        ++fallbacks;
      }
    }
    else if (!deviceList || !local)
      keys = pairs(system, trial.xyz, added, local, cutoff, cell, inverse);
    if (verifyLists_ && hostScan && added >= 0)
    {
      if (membership(keys, n, added) !=
          membership(pairs(system, trial.xyz, added, true, cutoff, cell, inverse), n, added))
        throw std::runtime_error("CPU dimer scan disagrees with native MBX membership");
      ++verifiedLists;
    }
    if (local && !skipLedger)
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
    else if (!skipLedger)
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
      double value[4]{};
      const double* incoming = (!local || added < 0) ? trial.xyz.data() : trial.xyz.data() + 9 * added;
      int newPairs = static_cast<int>(keys.size() / 2), status = 0;
      if (deviceList || incremental)
      {
        if (!raspa_pair_pip_evaluate_v2) throw std::runtime_error("Missing local dimer CUDA companion");
        std::vector<int> members;
        if (verifyLists_ && deviceList && local && added >= 0) members.resize(n);
        Raspa27Scope p27_device("dimers_GPU_search_and_PIP");
        try
        {
          status = raspa_pair_pip_evaluate_v2(device_.get(), static_cast<int>(model), trial.slot, local ? parent->slot : -1,
                                              static_cast<int>(n), local ? static_cast<int>(parent->xyz.size() / 9) : 0,
                                              removed, added, incoming, cell.data(), inverse.data(), newPairs,
                                              keys.data(), cutoff, (fusedRows && deviceList && !incremental && !compactDeviceList) ? 3 : (compactDeviceList ? 2 : int(deviceList)), incremental,
                                              members.empty() ? nullptr : members.data(), value, &newPairs);
        }
        catch (...)
        {
          // The companion may have consumed a geometry id before the failure. Drop every retained state,
          // so that the next call rebuilds the epoch instead of drifting towards an exhausted ledger.
          states_.clear();
          epochTrials_ = 0;
          throw;
        }
        p27_device.stop();
        // Status 1 on a local incremental update means the geometry epoch is full: rebuild like an overflow.
        if (status == 2 || (status == 1 && local && incremental))
        {
          ++fallbacks;
          states_.clear();
          epochTrials_ = 0;
          return system.TwoBodyEnergy(false);
        }
        if (status) throw std::runtime_error("CUDA dimer local evaluation failed");
        if (!members.empty())
        {
          if (members != membership(pairs(system, trial.xyz, added, true, cutoff, cell, inverse), n, added))
            throw std::runtime_error("GPU dimer scan disagrees with native MBX membership");
          ++verifiedLists;
        }
        if (deviceList && local && added >= 0)
        {
          ++deviceListUpdates;
          if (compactDeviceList) ++compactUpdates;
        }
      }
      else
      {
        status =
            raspa_pair_pip_evaluate(device_.get(), static_cast<int>(model), trial.slot, local ? parent->slot : -1, static_cast<int>(n),
                                    local ? static_cast<int>(parent->xyz.size() / 9) : 0, removed, added, incoming,
                                    cell.data(), inverse.data(), newPairs, keys.data(), value);
        if (status) throw std::runtime_error("Accepted-state PIP CUDA evaluation failed");
        if (!skipLedger)
          for (std::size_t k = 0; k < keys.size(); k += 2) trial.terms.push_back({keys[k], keys[k + 1], 0});
      }
      if (incremental && local)
      {
        trial.precise = parent->precise - static_cast<long double>(value[0]) + static_cast<long double>(value[2]);
        trial.magnitude = parent->magnitude - static_cast<long double>(value[1]) + static_cast<long double>(value[3]);
        const double additions = std::ceil(double(n + parent->xyz.size() / 9) / 128) + 12.0;
        trial.errorBound =
            parent->errorBound + std::numeric_limits<double>::epsilon() *
                                     (additions * (value[1] + value[3]) + 2 * std::abs(double(trial.precise)));
        ++incrementalUpdates;
        ++epochTrials_;
      }
      else
      {
        trial.precise = value[0];
        trial.magnitude = value[1];
      }
      trial.total = static_cast<double>(trial.precise);
      magnitude = std::abs(double(trial.magnitude));
      newPairsEvaluated += newPairs;
      if (skipLedger && local) ++skippedHostRecords;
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
      using CO2Dimer = x2b_A1B2_A1B2_deg5::x2b_A1B2_A1B2_v1x;
      const CO2Dimer* co2pot = nullptr;
      if (model == Model::CO2CM590)
      {
        static const CO2Dimer scaled("co2cm590", "co2cm590");
        co2pot = &scaled;
      }
      else if (!water)
      {
        static const CO2Dimer standard("co2", "co2");
        co2pot = &standard;
      }
      for (std::size_t k = 0; k < keys.size() / 2; ++k)
      {
        const double* a = first.data() + 9 * k;
        const double* b = second.data() + 9 * k;
        const double en = water ? x2o::x2b_v9x::eval(a, b, 1) : co2pot->eval(a, b, 1);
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
    if (!gpu) newPairsEvaluated += keys.size() / 2;
    if (!std::isfinite(trial.total) ||
        !(trial.errorBound + 64 * std::numeric_limits<double>::epsilon() * magnitude < 1e-8))
    {
      ++fallbacks;
      return system.TwoBodyEnergy(false);
    }
    if (verifyEnergies_)
    {
      const double reference = system.TwoBodyEnergy(false);
      if (!(std::abs(reference - trial.total) <= 1e-8))
      {
        std::fprintf(stderr, "PIP25 native %.17g trial %.17g\n", reference, trial.total);
        throw std::runtime_error("Dimer update disagrees with full native MBX energy");
      }
      ++verifiedEnergies;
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
