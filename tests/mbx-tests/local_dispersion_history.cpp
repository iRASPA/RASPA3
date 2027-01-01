#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

// The states that the real-space dispersion of MBX is updated from. The file under test is put into dispersion.cpp of
// MBX; here it is compiled by itself. Of MBX it needs the counter of forgotten caches and the energy of one pair of
// atoms, here -C6/r^6 without a damping or an image: an energy whose sum is known exactly.
namespace mc_dispersion
{
std::atomic<unsigned long long> forgotten{0};
}
namespace disp
{
template <class... Others>
double disp6(double c6, double, double, double, bool, double, double, const std::vector<double>& a,
             const std::vector<double>& b, Others&&...)
{
  const double x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2], r2 = x * x + y * y + z * z;
  return -c6 / (r2 * r2 * r2);
}
}  // namespace disp
#include "../../src/raspakit/mbx/gpu-pme/dispersion/local_real_dispersion.inc"

namespace
{
using Coordinates = std::vector<double>;
constexpr double box = 8192;
constexpr double cutoff = 8.5;

// Only the first atoms of two molecules have an energy.
mc_local_dispersion::Params parameters(double c6)
{
  mc_local_dispersion::Params p;
  p.box = {box, 0, 0, 0, box, 0, 0, 0, box};
  p.inverse = {1 / box, 0, 0, 0, 1 / box, 0, 0, 0, 1 / box};
  p.c6 = {c6, 0, 0, 0, 0, 0, 0, 0, 0};
  p.d6.assign(9, 0);
  p.c8.assign(9, 0);
  p.c10.assign(9, 0);
  p.q.assign(3, 0);
  p.cut = cutoff;
  p.inter = true;
  return p;
}

void append(Coordinates& x, double position)
{
  for (const double v : {position, 0., 0., position, 3., 0., position, 0., 3.}) x.push_back(v);
}

Coordinates moved(Coordinates x, std::size_t molecule, double position)
{
  for (std::size_t atom = 0; atom < 3; ++atom) x[9 * molecule + 3 * atom] = position;
  return x;
}

double fullSum(const Coordinates& x, double c6)
{
  double sum = 0;
  for (std::size_t i = 0; i < x.size(); i += 9)
  {
    for (std::size_t j = i + 9; j < x.size(); j += 9)
    {
      const double r = std::abs(x[i] - x[j]);
      if (r < cutoff) sum -= c6 / (r * r * r * r * r * r);
    }
  }
  return sum;
}

struct Evaluation
{
  double energy;
  bool full;
};

// A cache of its own for each test, updated by the terms of the host.
struct History
{
  mc_local_dispersion::Cache cache;
  int mode = raspa_mbx_set_local_real_dispersion(1);
  ~History() { raspa_mbx_set_local_real_dispersion(mode); }

  template <class Native>
  Evaluation operator()(const Coordinates& x, double c6, Native native)
  {
    bool full = false;
    const double energy = cache.evaluate(x, parameters(c6),
                                         [&]
                                         {
                                           full = true;
                                           return native();
                                         });
    return {energy, full};
  }
  Evaluation operator()(const Coordinates& x, double c6)
  {
    return (*this)(x, c6, [&] { return fullSum(x, c6); });
  }
};
}  // namespace

// The trial of an overlap needs a full sum. It was kept as a state to update from, and preferred to the accepted one:
// the next trial of the molecule needed a full sum too.
TEST(mbx_local_dispersion, later_trials_of_a_molecule_are_updates_after_an_overlap)
{
  constexpr double c6 = 500;
  for (const double distance : {0.0625, 0.0})  // -8.4e9 kcal/mol, and atoms on top of each other
  {
    Coordinates accepted;
    for (int i = 0; i < 20; ++i) append(accepted, 5.0 * i);
    History history;
    EXPECT_TRUE(history(accepted, c6).full);
    accepted = moved(accepted, 3, 15.5);
    EXPECT_FALSE(history(accepted, c6).full);

    for (std::size_t molecule = 5; molecule < 10; ++molecule)
    {
      EXPECT_TRUE(history(moved(accepted, molecule, accepted[0] + distance), c6).full);
      for (const double shift : {0.25, 0.5, 0.75, 1.0})
      {
        const Coordinates trial = moved(accepted, molecule, accepted[9 * molecule] + shift);
        const Evaluation trialEnergy = history(trial, c6);
        EXPECT_FALSE(trialEnergy.full) << "distance " << distance << " molecule " << molecule << " shift " << shift;
        EXPECT_NEAR(trialEnergy.energy, fullSum(trial, c6), 1e-8);
      }
      accepted = moved(accepted, molecule, accepted[9 * molecule] + 0.5);
      EXPECT_FALSE(history(accepted, c6).full);
    }

    // the same for an insertion
    Coordinates overlap = accepted;
    append(overlap, accepted[0] + distance);
    EXPECT_TRUE(history(overlap, c6).full);
    for (const double position : {-3.0, -4.0, -5.0})
    {
      Coordinates trial = accepted;
      append(trial, position);
      const Evaluation trialEnergy = history(trial, c6);
      EXPECT_FALSE(trialEnergy.full) << "distance " << distance << " position " << position;
      EXPECT_NEAR(trialEnergy.energy, fullSum(trial, c6), 1e-8);
    }
  }
}

// Each step brings two molecules together at 1 Angstrom, with an energy of exactly -C6 just under the limit of an
// overlap. The last digits of this C6 are nearly half a unit in the last place of a sum above 2^24 in double precision,
// so that each addition loses them: with a long double no wider than double, 32 updates lost 2.6e-8.
TEST(mbx_local_dispersion, the_rounding_of_successive_updates_stays_below_the_tolerance)
{
  const double c6 = 999999 + 15 * 0x1p-33;
  Coordinates x;
  for (int i = 0; i < 32; ++i)
  {
    append(x, 64 * i);
    append(x, 64 * i + 32);
  }
  History history;
  EXPECT_EQ(history(x, c6).energy, 0);
  int updates = 0;
  for (std::size_t step = 1; step <= 32; ++step)
  {
    x = moved(x, 2 * step - 1, 64 * static_cast<double>(step - 1) + 1);
    const Evaluation e = history(x, c6, [&] { return -static_cast<double>(step) * c6; });
    updates += !e.full;
    EXPECT_LT(std::abs(std::fma(static_cast<double>(step), c6, e.energy)), 1e-8) << "step " << step;
  }
  EXPECT_GT(updates, 0);
}

// With the energies of a large box of a liquid only the number of updates ends the chain.
TEST(mbx_local_dispersion, the_energies_of_a_liquid_allow_32_updates_between_full_sums)
{
  constexpr double c6 = 30;
  constexpr double others = -7.5e4;
  Coordinates x;
  for (int i = 0; i < 34; ++i)
  {
    append(x, 64 * i);
    append(x, 64 * i + 32);
  }
  History history;
  const auto evaluate = [&] { return history(x, c6, [&] { return others + fullSum(x, c6); }); };
  EXPECT_TRUE(evaluate().full);
  for (std::size_t step = 1; step <= 33; ++step)
  {
    x = moved(x, 2 * step - 1, 64 * static_cast<double>(step - 1) + 1);
    const Evaluation e = evaluate();
    EXPECT_EQ(e.full, step == 33) << "step " << step;
    EXPECT_NEAR(e.energy, others - static_cast<double>(step) * c6, 1e-8);
  }
}
