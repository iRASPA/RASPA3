// Local energy-only real-space dispersion for one all-local H2O or CO2 species.
#include "../electrostatics/raspa_model_traits.hpp"
#include <chrono>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>

#if defined(__ELF__) && (defined(__GNUC__) || defined(__clang__))
extern "C" int raspa_gpu_local_dispersion_delta(int, const unsigned*, const double*, int, int, const unsigned*,
                                                const double*, int, const double*, const double*, const double*,
                                                unsigned long long, double*) __attribute__((weak));
extern "C" int raspa_gpu_local_dispersion_base(int, const unsigned*, const double*, const double*, const double*,
                                               const double*, unsigned long long, double*) __attribute__((weak));
#else
inline constexpr auto raspa_gpu_local_dispersion_base =
    static_cast<int (*)(int, const unsigned*, const double*, const double*, const double*, const double*,
                        unsigned long long, double*)>(nullptr);
inline constexpr auto raspa_gpu_local_dispersion_delta =
    static_cast<int (*)(int, const unsigned*, const double*, int, int, const unsigned*, const double*, int,
                        const double*, const double*, const double*, unsigned long long, double*)>(nullptr);
#endif

namespace mc_local_dispersion
{
std::atomic<unsigned long long> next_epoch{1};
using Clock = std::chrono::steady_clock;
using Geometry = std::array<double, 9>;
using Id = std::uint32_t;
using Ids = std::vector<Id>;
const size_t missing = static_cast<size_t>(-1);
thread_local int mode = 0;
thread_local bool profile = false;

struct Metrics
{
  unsigned long long timed = 0, full = 0, updates = 0, hits = 0, checked = 0, pairs = 0, pair_hits = 0, unsupported = 0,
                     gpu_deltas = 0, gpu_fallbacks = 0, gpu_native = 0, gpu_bases = 0, gpu_base_fallbacks = 0;
  double real = 0, reciprocal_self = 0, max_error = 0;
  ~Metrics()
  {
    if (gpu_bases || gpu_base_fallbacks)
      std::fprintf(stderr, "MBX_GPU_REAL_DISPERSION_BASE gpu_bases=%llu native_bases=%llu\n", gpu_bases, gpu_base_fallbacks);
    if (timed || full || updates || hits || unsupported)
      std::fprintf(stderr,
                   "MBX_REAL_DISPERSION timed=%llu full=%llu updates=%llu hits=%llu checks=%llu pairs=%llu "
                   "pair_hits=%llu unsupported=%llu gpu_deltas=%llu gpu_fallbacks=%llu gpu_native=%llu "
                   "real_seconds=%.9f reciprocal_self_seconds=%.9f max_abs_error=%.12g\n",
                   timed, full, updates, hits, checked, pairs, pair_hits, unsupported, gpu_deltas, gpu_fallbacks,
                   gpu_native, real, reciprocal_self, max_error);
  }
};
thread_local Metrics metrics;
struct Params
{
  std::vector<double> box, inverse, c6, d6, c8, c10, q;
  double cut = 0, alpha = 0;
  std::array<bool, 9> intramolecular{};
  bool inter = false, intra_koide = false, inter_koide = false;
  std::array<double, 53> gpuFields() const
  {
    std::array<double, 53> fields{};
    std::copy(c6.begin(), c6.end(), fields.begin());
    std::copy(d6.begin(), d6.end(), fields.begin() + 9);
    std::copy(c8.begin(), c8.end(), fields.begin() + 18);
    std::copy(c10.begin(), c10.end(), fields.begin() + 27);
    std::copy(q.begin(), q.end(), fields.begin() + 36);
    std::copy(intramolecular.begin(), intramolecular.end(), fields.begin() + 39);
    fields[48] = inter;
    fields[49] = cut;
    fields[50] = alpha;
    fields[51] = intra_koide;
    fields[52] = inter_koide;
    return fields;
  }
  bool operator==(const Params& b) const
  {
    return box == b.box && inverse == b.inverse && c6 == b.c6 && d6 == b.d6 && c8 == b.c8 && c10 == b.c10 && q == b.q &&
           cut == b.cut && alpha == b.alpha && intramolecular == b.intramolecular && inter == b.inter &&
           intra_koide == b.intra_koide && inter_koide == b.inter_koide;
  }
};
struct Snapshot
{
  Ids ids;
  long double real;
  unsigned depth;
  long double rounding;  // at most this (kcal/mol) the additions of the updates since the last full sum lost
};
struct Cache
{
  static constexpr Id empty_bucket = std::numeric_limits<Id>::max();
  static constexpr std::uint64_t empty_pair_key = std::numeric_limits<std::uint64_t>::max();
  // By this much (kcal/mol) an updated energy may differ from the full sum.
  static constexpr double tolerance = 1e-8;
  // An overlap (kcal/mol, the limit of the CUDA companion as well).
  static constexpr long double overlap_energy = 1e6L;
  struct PairSlot
  {
    std::uint64_t key = empty_pair_key;
    double value = 0.0;
  };
  std::vector<Id> tag_buckets;
  std::vector<Geometry> geometries;
  std::vector<PairSlot> pair_buckets;
  size_t pair_count = 0;
  std::vector<Snapshot> history;
  std::vector<double> previous;
  Params params;
  unsigned long long epoch = 0, seen_forget = 0;

  static std::uint64_t hashGeometry(const Geometry& g)
  {
    std::uint64_t h = 0x9e3779b97f4a7c15ull;
    for (double v : g)
    {
      if (v == 0.0) v = 0.0;  // canonicalize -0.0 -> +0.0 to match std::map equivalence
      std::uint64_t bits = 0;
      std::memcpy(&bits, &v, sizeof(bits));
      bits ^= bits >> 30;
      bits *= 0xbf58476d1ce4e5b9ull;
      bits ^= bits >> 27;
      bits *= 0x94d049bb133111ebull;
      bits ^= bits >> 31;
      h ^= bits + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
    }
    return h;
  }

  static std::uint64_t hashPairKey(std::uint64_t k)
  {
    k ^= k >> 30;
    k *= 0xbf58476d1ce4e5b9ull;
    k ^= k >> 27;
    k *= 0x94d049bb133111ebull;
    return k ^ (k >> 31);
  }

  static bool hasNaN(const Geometry& g)
  {
    for (double v : g)
      if (std::isnan(v)) return true;
    return false;
  }

  void rehashTags(size_t new_size)
  {
    tag_buckets.assign(new_size, empty_bucket);
    const size_t mask = new_size - 1;
    for (size_t i = 0; i < geometries.size(); ++i)
    {
      if (hasNaN(geometries[i])) continue;
      size_t slot = static_cast<size_t>(hashGeometry(geometries[i])) & mask;
      while (tag_buckets[slot] != empty_bucket) slot = (slot + 1) & mask;
      tag_buckets[slot] = static_cast<Id>(i);
    }
  }

  Id tag(const Geometry& g)
  {
    if (hasNaN(g))
    {
      const Id id = static_cast<Id>(geometries.size());
      geometries.push_back(g);
      return id;
    }
    if (tag_buckets.empty())
      rehashTags(2048);
    else if ((geometries.size() + 1) * 2 > tag_buckets.size())
      rehashTags(tag_buckets.size() * 2);
    const size_t mask = tag_buckets.size() - 1;
    size_t slot = static_cast<size_t>(hashGeometry(g)) & mask;
    while (true)
    {
      const Id existing = tag_buckets[slot];
      if (existing == empty_bucket)
      {
        const Id id = static_cast<Id>(geometries.size());
        geometries.push_back(g);
        tag_buckets[slot] = id;
        return id;
      }
      if (geometries[existing] == g) return existing;
      slot = (slot + 1) & mask;
    }
  }

  void rehashPairs(size_t new_size)
  {
    std::vector<PairSlot> next(new_size);
    const size_t mask = new_size - 1;
    for (const auto& entry : pair_buckets)
    {
      if (entry.key == empty_pair_key) continue;
      size_t slot = static_cast<size_t>(hashPairKey(entry.key)) & mask;
      while (next[slot].key != empty_pair_key) slot = (slot + 1) & mask;
      next[slot] = entry;
    }
    pair_buckets.swap(next);
  }

  bool findPair(std::uint64_t key, double& out) const
  {
    if (pair_buckets.empty()) return false;
    const size_t mask = pair_buckets.size() - 1;
    size_t slot = static_cast<size_t>(hashPairKey(key)) & mask;
    while (true)
    {
      const auto& entry = pair_buckets[slot];
      if (entry.key == empty_pair_key) return false;
      if (entry.key == key)
      {
        out = entry.value;
        return true;
      }
      slot = (slot + 1) & mask;
    }
  }

  void insertPair(std::uint64_t key, double value)
  {
    if (pair_buckets.empty())
      rehashPairs(4096);
    else if ((pair_count + 1) * 2 > pair_buckets.size())
      rehashPairs(pair_buckets.size() * 2);
    const size_t mask = pair_buckets.size() - 1;
    size_t slot = static_cast<size_t>(hashPairKey(key)) & mask;
    while (true)
    {
      auto& entry = pair_buckets[slot];
      if (entry.key == empty_pair_key)
      {
        entry.key = key;
        entry.value = value;
        ++pair_count;
        return;
      }
      if (entry.key == key) return;
      slot = (slot + 1) & mask;
    }
  }

  // Return the index removed from the old state and added to the new state.
  // Unchanged records retain their order across both insertion and deletion.
  static bool change(const Ids& a, const Ids& b, size_t& removed, size_t& added)
  {
    if (a.size() > b.size() + 1 || b.size() > a.size() + 1) return false;
    const size_t n = std::min(a.size(), b.size());
    size_t i = 0;
    while (i < n && a[i] == b[i]) ++i;
    if (i == a.size() && i == b.size())
    {
      removed = added = missing;
      return true;
    }
    removed = a.size() >= b.size() ? i : missing;
    added = b.size() >= a.size() ? i : missing;
    return std::equal(a.begin() + i + (removed != missing), a.end(), b.begin() + i + (added != missing));
  }

  double pair(Id first, Id second, bool intra)
  {
    // Keep the orientation of the native monomer list; IDs include all nine coordinate values.
    const std::uint64_t key = (static_cast<std::uint64_t>(first) << 32) | second;
    // Coincident distinct monomers have different topology than a self pair. Never recycle their energy.
    const bool cacheable = (first != second || intra);
    double cached = 0.0;
    if (cacheable && findPair(key, cached))
    {
      ++metrics.pair_hits;
      return cached;
    }
    const auto& a = geometries[first];
    const auto& b = geometries[second];
    const auto& p = params;
    const double cutoff2 = p.cut * p.cut;
    double sum = 0;
    std::vector<double> x(3), y(3), gx(3), gy(3), phi(1), virial(9);
    const std::vector<size_t> local = {1, 1};
    for (size_t i = 0; i < 3; ++i)
    {
      for (size_t k = 0; k < 3; ++k) x[k] = a[3 * i + k];
      for (size_t j = intra ? i + 1 : 0; j < 3; ++j)
      {
        double dr[3], f[3], d2 = 0;
        for (size_t k = 0; k < 3; ++k)
        {
          y[k] = b[3 * j + k];
          dr[k] = x[k] - y[k];
        }
        for (size_t k = 0; k < 3; ++k)
        {
          f[k] = p.inverse[k] * dr[0] + p.inverse[k + 3] * dr[1] + p.inverse[k + 6] * dr[2];
          f[k] -= std::round(f[k]);
        }
        for (size_t k = 0; k < 3; ++k)
        {
          const double d = p.box[k] * f[0] + p.box[k + 3] * f[1] + p.box[k + 6] * f[2];
          d2 += d * d;
        }
        // The native neighbor list chooses strictly inside/outside for inter-monomer sites.
        // Near an image degeneracy or cutoff, let native evaluate the whole current state.
        if (std::abs(d2 - cutoff2) < 1e-8 || !(d2 > 1e-20)) return std::numeric_limits<double>::quiet_NaN();
        if (d2 > cutoff2) continue;
        double phi_i = 0;
        const size_t ij = 3 * i + j;
        sum += disp::disp6(p.c6[ij], p.d6[ij], p.c8[ij], p.c10[ij], intra ? p.intra_koide : p.inter_koide, p.q[i],
                           p.q[j], x, y, gx, gy, phi_i, phi, 1, 1, 0, 1, 0, 0, intra ? p.intramolecular[ij] : p.inter,
                           false, false, p.cut, p.alpha, p.box, p.inverse, false, local, 0, 1, &virial, 0);
      }
    }
    ++metrics.pairs;
    if (cacheable && std::isfinite(sum)) insertPair(key, sum);
    return sum;
  }

  // The pair energies of molecule m. An addition is rounded by at most half an epsilon of its result: the sizes of
  // the results are added to "sizes". A pair beyond the cutoff adds an exact zero.
  long double incident(const Ids& ids, size_t m, long double& sizes)
  {
    if (m == missing) return 0;
    long double value = pair(ids[m], ids[m], true);
    for (size_t i = 0; i < ids.size(); ++i)
    {
      if (i == m) continue;
      const double term = i < m ? pair(ids[i], ids[m], false) : pair(ids[m], ids[i], false);
      if (term == 0) continue;
      value += term;
      sizes += std::abs(value);
    }
    return value;
  }

  void remember(Ids ids, long double e, unsigned depth, long double rounding)
  {
    if (history.size() >= 3) history.pop_back();
    history.insert(history.begin(), Snapshot{std::move(ids), e, depth, rounding});
  }

  template <class Native>
  double evaluate(const std::vector<double>& xyz, const Params& p, Native native)
  {
    auto generation = mc_dispersion::forgotten.load();
    if (generation != seen_forget || !(p == params) || geometries.size() > 8192 || pair_count > 262144)
    {
      history.clear();
      std::fill(tag_buckets.begin(), tag_buckets.end(), empty_bucket);
      geometries.clear();
      if (!pair_buckets.empty()) std::fill(pair_buckets.begin(), pair_buckets.end(), PairSlot{});
      pair_count = 0;
      params = p;
      seen_forget = generation;
      epoch = next_epoch.fetch_add(1);
    }
    Ids ids;
    ids.reserve(xyz.size() / 9);
    for (size_t i = 0; i < xyz.size(); i += 9)
    {
      Geometry g;
      std::copy_n(xyz.begin() + i, 9, g.begin());
      ids.push_back(tag(g));
    }
    size_t removed = missing, added = missing, base = missing;
    for (size_t i = 0; i < history.size(); ++i)
    {
      size_t r, a;
      if (!change(history[i].ids, ids, r, a)) continue;
      if (r == missing && a == missing)
      {
        ++metrics.hits;
        std::rotate(history.begin(), history.begin() + i, history.begin() + i + 1);
        return static_cast<double>(history.front().real);
      }
      // The state of the least depth: of a trial that was refused and the state it was made from, both one
      // molecule away (a second trial of that molecule), the state. It then stays in front of the trials, and is
      // not the one that a third trial drops.
      if (history[i].depth < 32 && (base == missing || history[i].depth < history[base].depth))
      {
        base = i;
        removed = r;
        added = a;
      }
    }
    if (base != missing)
    {
      std::rotate(history.begin(), history.begin() + base, history.begin() + base + 1);
      const auto& parent = history.front();
      long double delta = 0, sizes = 0;
      bool valid = true, use_cpu = true;
      if (mode >= 3)
      {
        int rc = 0;
        if (raspa_gpu_local_dispersion_delta)
        {
          previous.resize(9 * parent.ids.size());
          double* dst = previous.data();
          for (const auto id : parent.ids)
          {
            std::memcpy(dst, geometries[id].data(), 9 * sizeof(double));
            dst += 9;
          }
          const auto fields = p.gpuFields();
          double d = 0;
          rc = raspa_gpu_local_dispersion_delta(static_cast<int>(parent.ids.size()), parent.ids.data(), previous.data(),
                                                removed == missing ? -1 : static_cast<int>(removed),
                                                static_cast<int>(ids.size()), ids.data(), xyz.data(),
                                                added == missing ? -1 : static_cast<int>(added), p.box.data(),
                                                p.inverse.data(), fields.data(), epoch, &d);
          if (rc == 1)
          {
            delta = d;
            valid = std::isfinite(d);
            use_cpu = false;
            if (valid)
              ++metrics.gpu_deltas;
            else
              ++metrics.gpu_native;
          }
          else if (rc == -2)
          {
            valid = false;
            use_cpu = false;
            ++metrics.gpu_native;
          }
          else if (rc != 0)
            throw std::runtime_error("GPU local real dispersion failed");
        }
        if (rc == 0) ++metrics.gpu_fallbacks;
      }
      if (use_cpu)
      {
        const long double old = incident(parent.ids, removed, sizes), fresh = incident(ids, added, sizes);
        delta = fresh - old;
        valid = std::isfinite(static_cast<double>(delta)) && std::abs(old) + std::abs(fresh) < overlap_energy;
      }
      const auto e = parent.real + delta;
      // The rounding adds up over the updates, and with long double no wider than double it is not small for every
      // energy: 32 updates that each bring a term just under the limit of an overlap lost 2.6e-8. For water and CO2
      // at liquid density (4096 molecules, 32 updates) this bound is 1.4e-10, so that it asks for no more full sums.
      // (What the CUDA companion loses within its own sum is not known here; it sums in a tree.)
      sizes += std::abs(delta) + std::abs(e);
      const long double rounding = parent.rounding + sizes * (std::numeric_limits<long double>::epsilon() / 2);
      if (valid && std::isfinite(static_cast<double>(e)) && rounding < tolerance)
      {
        const unsigned depth = parent.depth + 1;
        if (mode == 2 || mode == 4 || mode == 6)
        {
          const auto ref = native();
          const double err = std::abs(static_cast<double>(e) - ref);
          metrics.max_error = std::max(metrics.max_error, err);
          ++metrics.checked;
          if (!std::isfinite(ref) || err > tolerance)
            throw std::runtime_error("MBX local real dispersion: native energy mismatch");
        }
        ++metrics.updates;
        remember(std::move(ids), e, depth, rounding);
        return static_cast<double>(e);
      }
    }
    ++metrics.full;
    double e;
    if (mode >= 5)
    {
      const auto fields = p.gpuFields();
      const int rc = raspa_gpu_local_dispersion_base
                         ? raspa_gpu_local_dispersion_base(static_cast<int>(ids.size()), ids.data(), xyz.data(),
                                                           p.box.data(), p.inverse.data(), fields.data(), epoch, &e)
                         : 0;
      if (rc == 1)
      {
        ++metrics.gpu_bases;
        if (mode == 6)
        {
          const double ref = native(), err = std::abs(e - ref);
          metrics.max_error = std::max(metrics.max_error, err);
          ++metrics.checked;
          if (!std::isfinite(e) || !std::isfinite(ref) || err > tolerance)
            throw std::runtime_error("MBX full real GPU dispersion: native energy mismatch");
        }
      }
      else if (rc == 0 || rc == -2)
      {
        ++metrics.gpu_base_fallbacks;
        e = native();
      }
      else
        throw std::runtime_error("GPU full real dispersion failed");
    }
    else
      e = native();
    // The energy of an overlap (or one that is not a number) is the answer for this configuration, and no state to
    // update from: taking the overlap away again is a step that the test above refuses. It was kept, and chosen
    // before the accepted state because its depth is zero: the next trial of that molecule needed a full sum too.
    if (std::abs(e) < static_cast<double>(overlap_energy)) remember(std::move(ids), e, 0, 0);
    return e;
  }
};
thread_local Cache cache;
}  // namespace mc_local_dispersion

extern "C" int raspa_mbx_gpu_dispersion_base_available()
{
  return raspa_gpu_local_dispersion_base && raspa_gpu_local_dispersion_delta;
}
extern "C" int raspa_mbx_set_local_real_dispersion(int next)
{
  const int old = mc_local_dispersion::mode;
  mc_local_dispersion::mode = next;
  return old;
}
extern "C" int raspa_mbx_set_dispersion_profile(int next)
{
  const int old = mc_local_dispersion::profile;
  mc_local_dispersion::profile = next != 0;
  return old;
}
extern "C" void raspa_mbx_local_real_dispersion_counts(unsigned long long* values)
{
  if (!values) return;
  const auto& m = mc_local_dispersion::metrics;
  values[0] = m.full;
  values[1] = m.gpu_bases;
  values[2] = m.gpu_base_fallbacks;
  values[3] = m.updates;
  values[4] = m.gpu_deltas;
  values[5] = m.gpu_fallbacks;
  values[6] = m.gpu_native;
  values[7] = m.hits;
  values[8] = m.unsupported;
}
