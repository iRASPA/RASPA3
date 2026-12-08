// Accuracy and timing tables of the incremental guest Ewald sum (src/raspakit/mbx/guest_ewald.h) on one CPU thread.
// Every incremental energy difference is compared with two full evaluations that use the same wave vectors. A last
// table compares full evaluations at the precisions 1e-5 to 1e-8 with a reference at the precision 1e-13.
//
// System: the Mg-MOF-74 2x2x5 cell (a = b = 51.7456 A, c = 34.35 A, gamma = 120 deg) with 495 random rigid MBX co2
// molecules (d(C-O) = 1.16 A, no inter-molecular site pair closer than 2.8 A), real-space cutoff 9 A, alpha 0.4 and
// 0.6 1/A, wave-vector precision 1e-6.
//
// Build and run from the repository root:
//   c++ -std=c++20 -O2 benchmarks/guest-ewald/accuracy.cpp -o guest-ewald-accuracy
//   ./guest-ewald-accuracy [--samples N] [--chain N] [--seed N] [--alpha A]...
//
// Units: lengths in A, energies in kcal/mol, times in microseconds or milliseconds as labelled.

#include "../../src/raspakit/mbx/guest_ewald.h"

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <limits>
#include <optional>
#include <random>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace
{
using MBXGuestEwald::Settings;
using MBXGuestEwald::SiteParameters;
using MBXGuestEwald::Sum;
using Vec3 = std::array<double, 3>;
using Box = std::array<double, 9>;
using Clock = std::chrono::steady_clock;

constexpr double pi = 3.14159265358979323846;
constexpr double bondLength = 1.16;       // A
constexpr double minimumDistance = 2.8;   // A
constexpr double cutoff = 9.0;            // A
constexpr std::size_t molecules = 495;

struct Options
{
  int samples = 100;
  long chain = 100000;
  unsigned long long seed = 2024;
  std::vector<double> alphas;
};

std::vector<SiteParameters> co2Sites() { return {{0.502742, 1.2046}, {-0.251371, 0.6722}, {-0.251371, 0.6722}}; }

Box mgMof74Cell()
{
  const double a = 51.7456, c = 34.35, gamma = 120.0 * pi / 180.0;
  return {a, 0.0, 0.0, a * std::cos(gamma), a * std::sin(gamma), 0.0, 0.0, 0.0, c};
}

double seconds(Clock::time_point start, Clock::time_point end)
{
  return std::chrono::duration<double>(end - start).count();
}

class Random
{
 public:
  explicit Random(unsigned long long seed) : engine_(seed) {}
  double uniform() { return std::uniform_real_distribution<double>(0.0, 1.0)(engine_); }
  std::size_t index(std::size_t n) { return std::uniform_int_distribution<std::size_t>(0, n - 1)(engine_); }
  Vec3 unitVector()
  {
    const double z = 2.0 * uniform() - 1.0;
    const double phi = 2.0 * pi * uniform();
    const double s = std::sqrt(1.0 - z * z);
    return {s * std::cos(phi), s * std::sin(phi), z};
  }

 private:
  std::mt19937_64 engine_;
};

Vec3 latticePoint(const Box& box, double fa, double fb, double fc)
{
  return {fa * box[0] + fb * box[3] + fc * box[6], fa * box[1] + fb * box[4] + fc * box[7],
          fa * box[2] + fb * box[5] + fc * box[8]};
}

std::vector<double> co2At(const Vec3& center, const Vec3& axis)
{
  return {center[0],
          center[1],
          center[2],
          center[0] + bondLength * axis[0],
          center[1] + bondLength * axis[1],
          center[2] + bondLength * axis[2],
          center[0] - bondLength * axis[0],
          center[1] - bondLength * axis[1],
          center[2] - bondLength * axis[2]};
}

std::vector<double> randomCo2(const Box& box, Random& random)
{
  // Separate statements fix the order of the random numbers. The order of function arguments is not fixed.
  const double fa = random.uniform();
  const double fb = random.uniform();
  const double fc = random.uniform();
  const Vec3 axis = random.unitVector();
  return co2At(latticePoint(box, fa, fb, fc), axis);
}

std::vector<double> randomConfiguration(const Box& box, std::size_t n, Random& random)
{
  const MBXGuestEwald::detail::Cell cell(box);
  std::vector<double> xyz;
  while (xyz.size() < 9 * n)
  {
    const std::vector<double> molecule = randomCo2(box, random);
    bool free = true;
    for (std::size_t a = 0; a < 9 && free; a += 3)
    {
      for (std::size_t j = 0; j < xyz.size(); j += 3)
      {
        if (cell.nearestImageR2(molecule.data() + a, xyz.data() + j) < minimumDistance * minimumDistance)
        {
          free = false;
          break;
        }
      }
    }
    if (free) xyz.insert(xyz.end(), molecule.begin(), molecule.end());
  }
  return xyz;
}

std::vector<double> moleculeOf(const std::vector<double>& xyz, std::size_t i)
{
  return std::vector<double>(xyz.begin() + 9 * i, xyz.begin() + 9 * i + 9);
}

std::vector<double> replaced(std::vector<double> xyz, std::size_t i, const std::vector<double>& sites)
{
  std::copy(sites.begin(), sites.end(), xyz.begin() + 9 * i);
  return xyz;
}

std::vector<double> erased(std::vector<double> xyz, std::size_t i)
{
  xyz.erase(xyz.begin() + 9 * i, xyz.begin() + 9 * i + 9);
  return xyz;
}

std::vector<double> appended(std::vector<double> xyz, const std::vector<double>& sites)
{
  xyz.insert(xyz.end(), sites.begin(), sites.end());
  return xyz;
}

// Rotation about site 0 by 'angle' (radians) about the unit vector 'axis'.
std::vector<double> rotated(const std::vector<double>& sites, const Vec3& axis, double angle)
{
  const double c = std::cos(angle), s = std::sin(angle);
  std::vector<double> out(sites);
  for (std::size_t i = 3; i < sites.size(); i += 3)
  {
    const Vec3 v{sites[i] - sites[0], sites[i + 1] - sites[1], sites[i + 2] - sites[2]};
    const double dot = axis[0] * v[0] + axis[1] * v[1] + axis[2] * v[2];
    const Vec3 cross{axis[1] * v[2] - axis[2] * v[1], axis[2] * v[0] - axis[0] * v[2], axis[0] * v[1] - axis[1] * v[0]};
    for (int k = 0; k < 3; ++k) out[i + k] = sites[k] + v[k] * c + cross[k] * s + axis[k] * dot * (1.0 - c);
  }
  return out;
}

// Nearest-image vector of p - q (A): fractional rounding, then a search over the neighbour cells.
Vec3 nearestImageVector(const MBXGuestEwald::detail::Cell& cell, const double* p, const double* q)
{
  const Vec3 d{p[0] - q[0], p[1] - q[1], p[2] - q[2]};
  const std::array<double, 9>& inv = cell.inverse;
  Vec3 f{inv[0] * d[0] + inv[3] * d[1] + inv[6] * d[2], inv[1] * d[0] + inv[4] * d[1] + inv[7] * d[2],
         inv[2] * d[0] + inv[5] * d[1] + inv[8] * d[2]};
  for (double& value : f) value -= std::round(value);
  Vec3 best{};
  double bestR2 = std::numeric_limits<double>::max();
  for (int u = -1; u <= 1; ++u)
    for (int v = -1; v <= 1; ++v)
      for (int w = -1; w <= 1; ++w)
      {
        const Vec3 r = latticePoint(cell.box, f[0] + u, f[1] + v, f[2] + w);
        const double r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
        if (r2 < bestR2)
        {
          bestR2 = r2;
          best = r;
        }
      }
  return best;
}

// Error statistics of one row of the accuracy table.
struct Statistics
{
  long count{};
  double maximum{}, sumSquares{}, maximumAbsolute{}, sumMagnitude{};
  double trialSeconds{};
  void add(double error, double absoluteError, double magnitude)
  {
    ++count;
    maximum = std::max(maximum, std::fabs(error));
    sumSquares += error * error;
    maximumAbsolute = std::max(maximumAbsolute, std::fabs(absoluteError));
    sumMagnitude += std::fabs(magnitude);
  }
  double rms() const { return count ? std::sqrt(sumSquares / count) : 0.0; }
};

void printHeader()
{
  std::printf("  %-28s %7s %12s %12s %12s %12s %10s\n", "move", "samples", "max|ddE|", "rms ddE", "max|dE_abs|",
              "mean|dE|", "trial(us)");
}

void printRow(const char* name, const Statistics& s)
{
  std::printf("  %-28s %7ld %12.3e %12.3e %12.3e %12.3e %10.1f\n", name, s.count, s.maximum, s.rms(),
              s.maximumAbsolute, s.count ? s.sumMagnitude / s.count : 0.0,
              s.count ? 1.0e6 * s.trialSeconds / s.count : 0.0);
}

enum class Kind
{
  translation,
  rotation,
  reinsertion,
  insertion,
  deletion
};

struct Move
{
  std::optional<std::size_t> removed;
  std::vector<double> added;
  std::vector<double> next;
};

Move makeMove(Kind kind, const Box& box, const std::vector<double>& xyz, Random& random)
{
  const std::size_t n = xyz.size() / 9;
  Move move;
  switch (kind)
  {
    case Kind::translation:
    {
      const std::size_t i = random.index(n);
      move.removed = i;
      move.added = moleculeOf(xyz, i);
      const Vec3 shift{2.0 * random.uniform() - 1.0, 2.0 * random.uniform() - 1.0, 2.0 * random.uniform() - 1.0};
      for (std::size_t s = 0; s < 9; ++s) move.added[s] += shift[s % 3];
      move.next = replaced(xyz, i, move.added);
      break;
    }
    case Kind::rotation:
    {
      const std::size_t i = random.index(n);
      move.removed = i;
      const Vec3 axis = random.unitVector();
      const double angle = pi * (2.0 * random.uniform() - 1.0);
      move.added = rotated(moleculeOf(xyz, i), axis, angle);
      move.next = replaced(xyz, i, move.added);
      break;
    }
    case Kind::reinsertion:
    {
      const std::size_t i = random.index(n);
      move.removed = i;
      move.added = randomCo2(box, random);
      move.next = replaced(xyz, i, move.added);
      break;
    }
    case Kind::insertion:
      move.added = randomCo2(box, random);
      move.next = appended(xyz, move.added);
      break;
    case Kind::deletion:
    {
      const std::size_t i = random.index(n);
      move.removed = i;
      move.next = erased(xyz, i);
      break;
    }
  }
  return move;
}

// Kept configurations: the start configuration and its full energy.
struct Start
{
  std::vector<double> xyz;
  double energy{};
};

// One trial from the start state against two full evaluations. The state stays at the start configuration.
void sampleMove(Sum& sum, const Start& start, const Move& move, Statistics& statistics)
{
  const Clock::time_point t0 = Clock::now();
  const double trialEnergy = sum.trial(start.xyz, move.removed, move.added);
  const Clock::time_point t1 = Clock::now();
  statistics.trialSeconds += seconds(t0, t1);
  const double full = sum.evaluate(move.next);
  sum.discardTrial();
  const double incremental = trialEnergy - sum.energy();
  statistics.add(incremental - (full - start.energy), trialEnergy - full, full - start.energy);
}

void runAlpha(double alpha, const Options& options)
{
  const Box box = mgMof74Cell();
  const Settings settings{box, alpha, cutoff};
  Random random(options.seed);
  const MBXGuestEwald::detail::Cell cell(box);

  const Clock::time_point build0 = Clock::now();
  Start start;
  start.xyz = randomConfiguration(box, molecules, random);
  Sum sum(settings, co2Sites());
  const Clock::time_point build1 = Clock::now();
  const double rebuilt = sum.rebuild(start.xyz);
  start.energy = sum.evaluate(start.xyz);
  const Sum::Parts parts = sum.parts();

  const double tol = std::sqrt(-std::log(settings.precision * cutoff));
  const double tol1 =
      std::sqrt(-std::log(settings.precision * cutoff * (2.0 * tol * alpha) * (2.0 * tol * alpha)));
  std::printf("\n=== alpha = %.2f 1/A, cutoff = %.1f A, precision = %.0e, kmax = %.6f 1/A, %zu half-space wave vectors "
              "===\n",
              alpha, cutoff, settings.precision, 2.0 * alpha * tol1, sum.numberOfWaveVectors());
  std::printf("  %zu co2, E_gg = %.10f kcal/mol (reciprocal %.6f, real %.6f, constant %.6f); rebuild - evaluate = "
              "%.1e; configuration generation and Ewald setup %.2f s\n",
              start.xyz.size() / 9, start.energy, parts.reciprocal, parts.real, parts.constant, rebuilt - start.energy,
              seconds(build0, build1));

  // Table 1: single trials from the start state. ddE = (E_trial - E_current) - (E_full(new) - E_full(old)) and
  // dE_abs = E_trial - E_full(new), with the same wave vectors.
  std::printf("\n  Incremental difference against full re-evaluation (kcal/mol); %d samples per row\n",
              options.samples);
  printHeader();
  const std::array<Kind, 5> kinds{Kind::translation, Kind::rotation, Kind::reinsertion, Kind::insertion,
                                  Kind::deletion};
  const std::array<const char*, 5> names{"translation (|d| <= 1.73 A)", "rotation", "reinsertion", "insertion",
                                         "deletion"};
  std::array<Statistics, 5> rows{};
  for (std::size_t k = 0; k < kinds.size(); ++k)
  {
    for (int s = 0; s < options.samples; ++s) sampleMove(sum, start, makeMove(kinds[k], box, start.xyz, random), rows[k]);
    printRow(names[k], rows[k]);
  }

  // Moves that take one site pair across the cutoff, outward and inward by 0.3 A.
  {
    Statistics outward, inward;
    const std::size_t n = start.xyz.size() / 9;
    for (std::size_t m1 = 0; m1 < n && (outward.count < options.samples || inward.count < options.samples); ++m1)
    {
      for (std::size_t m2 = 0; m2 < n; ++m2)
      {
        if (m1 == m2) continue;
        for (std::size_t a = 0; a < 3; ++a)
        {
          for (std::size_t b = 0; b < 3; ++b)
          {
            const double* pa = start.xyz.data() + 9 * m1 + 3 * a;
            const double* pb = start.xyz.data() + 9 * m2 + 3 * b;
            const Vec3 d = nearestImageVector(cell, pa, pb);
            const double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
            double step = 0.0;
            if (r > cutoff - 0.25 && r < cutoff - 0.01 && outward.count < options.samples) step = 0.3;
            if (r > cutoff + 0.01 && r < cutoff + 0.25 && inward.count < options.samples) step = -0.3;
            if (step == 0.0) continue;
            Move move;
            move.removed = m1;
            move.added = moleculeOf(start.xyz, m1);
            for (std::size_t s = 0; s < 9; ++s) move.added[s] += step * d[s % 3] / r;
            const double after = std::sqrt(cell.nearestImageR2(move.added.data() + 3 * a, pb));
            if ((step > 0.0) != (after > cutoff)) continue;
            move.next = replaced(start.xyz, m1, move.added);
            sampleMove(sum, start, move, step > 0.0 ? outward : inward);
          }
        }
      }
    }
    printRow("cutoff crossing, outward", outward);
    printRow("cutoff crossing, inward", inward);
  }

  // Forward move, commit, reverse move, commit. ddE = dE_forward + dE_reverse (should be zero); dE_abs = the
  // forward energy against a full evaluation.
  {
    Statistics forwardReverse;
    std::vector<double> xyz = start.xyz;
    for (int s = 0; s < options.samples; ++s)
    {
      const Kind kind = kinds[static_cast<std::size_t>(s) % 3];
      const Move move = makeMove(kind, box, xyz, random);
      const std::vector<double> old = moleculeOf(xyz, *move.removed);
      const double e0 = sum.energy();
      const Clock::time_point t0 = Clock::now();
      const double e1 = sum.trial(xyz, move.removed, move.added);
      const Clock::time_point t1 = Clock::now();
      forwardReverse.trialSeconds += seconds(t0, t1);
      const double full = sum.evaluate(move.next);
      sum.commit();
      const double e2 = sum.trial(move.next, move.removed, old);
      sum.commit();
      forwardReverse.add((e1 - e0) + (e2 - e1), e1 - full, e1 - e0);
    }
    printRow("forward then reverse", forwardReverse);
    sum.rebuild(start.xyz);
  }

  // Empty cell to the first molecule and back. dE_abs of the first step is E_trial - E_full(one molecule).
  {
    Statistics first, back;
    Sum empty(settings, co2Sites());
    empty.rebuild(std::span<const double>{});
    for (int s = 0; s < options.samples; ++s)
    {
      const std::vector<double> molecule = randomCo2(box, random);
      Clock::time_point t0 = Clock::now();
      const double e1 = empty.trial(std::span<const double>{}, std::nullopt, molecule);
      Clock::time_point t1 = Clock::now();
      first.trialSeconds += seconds(t0, t1);
      const double full = empty.evaluate(molecule);
      first.add(e1 - full, e1 - full, full);
      empty.commit();
      t0 = Clock::now();
      const double e2 = empty.trial(molecule, 0, {});
      t1 = Clock::now();
      back.trialSeconds += seconds(t0, t1);
      back.add(e2 - 0.0, e2 - 0.0, e2 - e1);
      empty.commit();
    }
    printRow("empty cell -> first molecule", first);
    printRow("first molecule -> empty cell", back);
  }

  // Long chain of accepted moves with drift checks against full evaluations and a fresh rebuild.
  std::printf("\n  Chain of accepted moves (40%% translation, 30%% rotation, 10%% reinsertion, 10%% insertion, 10%% "
              "deletion; N kept in [475, 515])\n");
  std::printf("  %10s %14s %14s %14s %14s %14s %12s\n", "moves", "E_inc-E_full", "running-E_full", "probe max",
              "probe rms", "E_rebuilt-E_full", "us/move");
  {
    std::vector<double> xyz = start.xyz;
    sum.rebuild(xyz);
    double running = sum.energy();
    double chainSeconds = 0.0;
    long done = 0;
    long checkpoint = 1000;
    while (done < options.chain)
    {
      const long target = std::min(checkpoint, options.chain);
      for (; done < target; ++done)
      {
        const std::size_t n = xyz.size() / 9;
        const double u = random.uniform();
        Kind kind = Kind::translation;
        if (u > 0.4) kind = Kind::rotation;
        if (u > 0.7) kind = Kind::reinsertion;
        if (u > 0.8) kind = n < 515 ? Kind::insertion : Kind::deletion;
        if (u > 0.9) kind = n > 475 ? Kind::deletion : Kind::insertion;
        const Move move = makeMove(kind, box, xyz, random);
        const double before = sum.energy();
        const Clock::time_point t0 = Clock::now();
        const double after = sum.trial(xyz, move.removed, move.added);
        sum.commit();
        chainSeconds += seconds(t0, Clock::now());
        running += after - before;
        xyz = move.next;
      }
      // Effect of the drift of S: energy differences of probe insertions with the chained state and with a
      // fresh rebuild of the same configuration.
      const double full = sum.evaluate(xyz);
      Sum fresh(settings, co2Sites());
      const double rebuiltEnergy = fresh.rebuild(xyz);
      double probeMaximum = 0.0, probeSquares = 0.0;
      const int probes = 50;
      for (int p = 0; p < probes; ++p)
      {
        const std::vector<double> molecule = randomCo2(box, random);
        const double chained = sum.trial(xyz, std::nullopt, molecule) - sum.energy();
        const double clean = fresh.trial(xyz, std::nullopt, molecule) - fresh.energy();
        sum.discardTrial();
        probeMaximum = std::max(probeMaximum, std::fabs(chained - clean));
        probeSquares += (chained - clean) * (chained - clean);
      }
      std::printf("  %10ld %14.3e %14.3e %14.3e %14.3e %14.3e %12.1f\n", done, sum.energy() - full, running - full,
                  probeMaximum, std::sqrt(probeSquares / probes), rebuiltEnergy - full, 1.0e6 * chainSeconds / done);
      checkpoint = checkpoint > options.chain / 10 ? options.chain : checkpoint * 10;
    }
  }

  // Mean wall times.
  {
    sum.rebuild(start.xyz);
    const int repeats = 10;
    Clock::time_point t0 = Clock::now();
    double sink = 0.0;
    for (int r = 0; r < repeats; ++r) sink += sum.evaluate(start.xyz);
    Clock::time_point t1 = Clock::now();
    const double evaluateTime = seconds(t0, t1) / repeats;
    t0 = Clock::now();
    for (int r = 0; r < repeats; ++r) sink += sum.rebuild(start.xyz);
    t1 = Clock::now();
    const double rebuildTime = seconds(t0, t1) / repeats;
    const int trials = 1000;
    std::array<double, 5> trialTime{};
    for (std::size_t k = 0; k < kinds.size(); ++k)
    {
      std::vector<Move> moves;
      for (int r = 0; r < trials; ++r) moves.push_back(makeMove(kinds[k], box, start.xyz, random));
      t0 = Clock::now();
      for (const Move& move : moves) sink += sum.trial(start.xyz, move.removed, move.added);
      t1 = Clock::now();
      trialTime[k] = seconds(t0, t1) / trials;
    }
    sum.discardTrial();
    std::printf("\n  Mean wall time, one thread: evaluate() %.2f ms, rebuild() %.2f ms; trial(): translation %.1f us, "
                "rotation %.1f us, reinsertion %.1f us, insertion %.1f us, deletion %.1f us (check %.3g)\n",
                1.0e3 * evaluateTime, 1.0e3 * rebuildTime, 1.0e6 * trialTime[0], 1.0e6 * trialTime[1],
                1.0e6 * trialTime[2], 1.0e6 * trialTime[3], 1.0e6 * trialTime[4], sink);
  }

  // Effect of the wave-vector precision. The reference uses the precision 1e-13. The moves are 10 translations and
  // 10 reinsertions from the start configuration. These errors come from the truncation of the k sum. They do not
  // come from the incremental update.
  {
    const double referencePrecision = 1.0e-13;
    const Sum reference(Settings{box, alpha, cutoff, referencePrecision}, co2Sites());
    const double referenceEnergy = reference.evaluate(start.xyz);
    std::vector<std::vector<double>> next;
    std::vector<double> referenceChange;
    for (int s = 0; s < 20; ++s)
    {
      next.push_back(makeMove(s % 2 == 0 ? Kind::translation : Kind::reinsertion, box, start.xyz, random).next);
      referenceChange.push_back(reference.evaluate(next.back()) - referenceEnergy);
    }
    std::printf("\n  Wave-vector precision against a reference with precision %.0e (%zu half-space wave vectors, E_ref = "
                "%.10f kcal/mol); 20 moves (10 translations, 10 reinsertions)\n",
                referencePrecision, reference.numberOfWaveVectors(), referenceEnergy);
    std::printf("  %10s %10s %14s %14s %14s %14s\n", "precision", "vectors", "E_gg-E_ref", "max|dE err|", "rms dE err",
                "mean|dE|");
    for (double precision : {1.0e-5, 1.0e-6, 1.0e-7, 1.0e-8})
    {
      const Sum coarse(Settings{box, alpha, cutoff, precision}, co2Sites());
      const double energy = coarse.evaluate(start.xyz);
      double maximum = 0.0, squares = 0.0, magnitude = 0.0;
      for (std::size_t m = 0; m < next.size(); ++m)
      {
        const double error = (coarse.evaluate(next[m]) - energy) - referenceChange[m];
        maximum = std::max(maximum, std::fabs(error));
        squares += error * error;
        magnitude += std::fabs(referenceChange[m]);
      }
      const double count = static_cast<double>(next.size());
      std::printf("  %10.0e %10zu %14.3e %14.3e %14.3e %14.3e\n", precision, coarse.numberOfWaveVectors(),
                  energy - referenceEnergy, maximum, std::sqrt(squares / count), magnitude / count);
    }
  }
}

template <class T>
T number(std::string_view option, std::string_view text)
{
  T value{};
  const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), value);
  if (error != std::errc{} || end != text.data() + text.size())
    throw std::invalid_argument("Invalid value for " + std::string(option));
  return value;
}

Options parse(int argc, char** argv)
{
  Options options;
  for (int i = 1; i < argc; ++i)
  {
    const std::string_view option = argv[i];
    if (i + 1 == argc) throw std::invalid_argument("Missing value for " + std::string(option));
    const std::string_view value = argv[++i];
    if (option == "--samples")
      options.samples = number<int>(option, value);
    else if (option == "--chain")
      options.chain = number<long>(option, value);
    else if (option == "--seed")
      options.seed = number<unsigned long long>(option, value);
    else if (option == "--alpha")
    {
      const double alpha = number<double>(option, value);
      if (!std::isfinite(alpha) || alpha <= 0.0) throw std::invalid_argument("--alpha must be finite and positive");
      options.alphas.push_back(alpha);
    }
    else
      throw std::invalid_argument("Unknown option " + std::string(option));
  }
  if (options.samples < 1 || options.chain < 1) throw std::invalid_argument("--samples and --chain must be positive");
  if (options.alphas.empty()) options.alphas = {0.4, 0.6};
  return options;
}

}  // namespace

int main(int argc, char** argv) try
{
  const Options options = parse(argc, argv);
  const Clock::time_point start = Clock::now();
  std::printf("Guest Ewald accuracy: Mg-MOF-74 2x2x5 cell, %zu co2, seed %llu, %d samples per row, chain of %ld moves\n",
              molecules, options.seed, options.samples, options.chain);
  std::printf("Columns: ddE = incremental difference - full difference; dE_abs = trial energy - full energy of the new "
              "configuration; dE = full difference (scale)\n");
  for (double alpha : options.alphas) runAlpha(alpha, options);
  std::printf("\nTotal wall time %.1f s\n", seconds(start, Clock::now()));
  return 0;
}
catch (const std::exception& error)
{
  std::fprintf(stderr, "%s\nUsage: %s [--samples N] [--chain N] [--seed N] [--alpha A]...\n", error.what(), argv[0]);
  return 2;
}
