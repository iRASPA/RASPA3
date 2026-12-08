// Tests of the reciprocal dispersion energy that MBX gets from the sites that moved
// (src/raspakit/mbx/gpu-pme/dispersion/mc_dispersion.inc), against the dispersion of MBX itself. The tests call MBX
// through bblock::System. They do not use a RASPA System.
//
// Units: lengths in A, energies in kcal/mol.

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

#include "bblock/system.h"

#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef MBX_HAS_RASPA_MC_DISPERSION
extern "C" void raspa_mbx_mc_dispersion_counts(unsigned long long* values);
#ifndef MBX_HAS_RASPA_MC_DISPERSION_FORGET
#error "the prepared MBX has the energy of the moved sites without raspa_mbx_mc_dispersion_forget"
#endif

namespace
{
struct Counts
{
  unsigned long long incremental, renewals, whole;
};

Counts counts()
{
  unsigned long long values[3];
  raspa_mbx_mc_dispersion_counts(values);
  return {values[0], values[1], values[2]};
}

/// One thread for the scope. The sums of MBX over the pairs in real space are taken by its threads in an order of
/// their own: with more than one, the last bits of an energy are not the same from one call to the next.
struct OneThread
{
#ifdef _OPENMP
  OneThread() : before(omp_get_max_threads()) { omp_set_num_threads(1); }
  ~OneThread() { omp_set_num_threads(before); }
  int before;
#endif
};

/// A test starts without the bases of the tests before it. The thread keeps a base per cell, and what a base costs
/// afterwards depends on the configuration it was made at: the counts of a test were those of its place in the file.
struct NewBases
{
  NewBases() { raspa_mbx_mc_dispersion_forget(); }
};

struct Settings
{
  std::string species{"co2"};
  double alpha{0.4};
  double gridDensity{1.67};
  int splineOrder{6};
  std::vector<int> grid{};
  std::vector<double> cell{21.3, 0.0, 0.0, -3.1, 19.4, 0.0, 1.7, 2.2, 22.6};
};

using Molecule = std::array<double, 9>;

// A molecule at 'center' with a random orientation; the geometry only has to be one that MBX accepts.
Molecule molecule(const Settings& settings, std::mt19937_64& random, std::array<double, 3> center)
{
  std::normal_distribution<double> normal;
  std::array<double, 3> u{normal(random), normal(random), normal(random)};
  const double length = std::sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
  for (double& value : u) value /= length;
  // (a second axis, normal to the first)
  std::array<double, 3> v = std::abs(u[0]) < 0.9 ? std::array<double, 3>{1.0, 0.0, 0.0}
                                                 : std::array<double, 3>{0.0, 1.0, 0.0};
  const double dot = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
  for (std::size_t k = 0; k < 3; ++k) v[k] -= dot * u[k];
  const double norm = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
  for (double& value : v) value /= norm;
  Molecule result;
  for (std::size_t k = 0; k < 3; ++k)
  {
    result[k] = center[k];
    if (settings.species == "co2")
    {
      result[3 + k] = center[k] - 1.16 * u[k];
      result[6 + k] = center[k] + 1.16 * u[k];
    }
    else
    {
      result[3 + k] = center[k] + 0.9572 * u[k];
      result[6 + k] = center[k] - 0.23999 * u[k] + 0.9266 * v[k];
    }
  }
  return result;
}

Molecule randomMolecule(const Settings& settings, std::mt19937_64& random)
{
  std::uniform_real_distribution<double> uniform(0.0, 1.0);
  const std::array<double, 3> s{uniform(random), uniform(random), uniform(random)};
  const std::vector<double>& cell = settings.cell;
  return molecule(settings, random,
                  {s[0] * cell[0] + s[1] * cell[3] + s[2] * cell[6], s[0] * cell[1] + s[1] * cell[4] + s[2] * cell[7],
                   s[0] * cell[2] + s[1] * cell[5] + s[2] * cell[8]});
}

struct Energies
{
  double moved, whole;
};

// The energy that the Monte Carlo moves get, and the one of MBX itself with a mesh of its own.
Energies energies(const Settings& settings, const std::vector<Molecule>& molecules, bool withWhole = true)
{
  bblock::System system;
  int tag = 1;
  for (const Molecule& sites : molecules)
  {
    const std::vector<std::string> names = settings.species == "co2" ? std::vector<std::string>{"C", "O", "O"}
                                                                      : std::vector<std::string>{"O", "H", "H"};
    system.AddMonomer(std::vector<double>(sites.begin(), sites.end()), names, settings.species, 1, tag);
    tag += 3;
  }
  nlohmann::json parameters = nlohmann::json::object();
  nlohmann::json& mbx = parameters["MBX"];
  mbx["realspace_cutoff"] = 9.0;
  mbx["twobody_cutoff"] = 9.0;
  mbx["alpha_ewald_disp"] = settings.alpha;
  mbx["grid_density_disp"] = settings.gridDensity;
  mbx["spline_order_disp"] = settings.splineOrder;
  if (!settings.grid.empty()) mbx["grid_fftdim_disp"] = settings.grid;
  system.SetUpFromJson(parameters.dump());
  system.SetPBC(settings.cell);
  const double moved = raspa_mbx_mc_dispersion(&system);
  return {moved, withWhole ? system.Dispersion(false) : moved};
}

void expectEqual(const Settings& settings, const std::vector<Molecule>& molecules)
{
  const Energies result = energies(settings, molecules);
  EXPECT_TRUE(std::isfinite(result.whole));
  EXPECT_NEAR(result.moved, result.whole, 1.0e-10 * std::max(1.0, std::abs(result.whole)));
}

// A Monte Carlo run in miniature: trial moves of one molecule of which about half stay, molecules that come and
// go (in the middle of the list: the sites behind them change place), and a molecule replaced by another.
void walk(const Settings& settings, std::size_t numberOfMolecules, std::size_t steps, std::uint64_t seed)
{
  std::mt19937_64 random(seed);
  std::uniform_real_distribution<double> uniform(0.0, 1.0);
  std::vector<Molecule> molecules;
  for (std::size_t i = 0; i < numberOfMolecules; ++i) molecules.push_back(randomMolecule(settings, random));
  expectEqual(settings, molecules);

  const Counts before = counts();
  for (std::size_t step = 0; step < steps; ++step)
  {
    std::vector<Molecule> trial = molecules;
    const std::size_t selected = static_cast<std::size_t>(uniform(random) * static_cast<double>(trial.size()));
    switch (step % 7)
    {
      case 3:
        trial.insert(trial.begin() + static_cast<std::ptrdiff_t>(selected), randomMolecule(settings, random));
        break;
      case 5:
        trial.erase(trial.begin() + static_cast<std::ptrdiff_t>(selected));
        break;
      case 6:
        trial.erase(trial.begin() + static_cast<std::ptrdiff_t>(selected));
        trial.push_back(randomMolecule(settings, random));
        break;
      default:
      {
        const Molecule& old = trial[selected];
        trial[selected] = molecule(settings, random,
                                   {old[0] + uniform(random) - 0.5, old[1] + uniform(random) - 0.5,
                                    old[2] + uniform(random) - 0.5});
        break;
      }
    }
    expectEqual(settings, trial);
    if (uniform(random) < 0.5) molecules = std::move(trial);
  }
  const Counts after = counts();
  // (the energies came from the moved sites, with a new base now and then)
  EXPECT_GT(after.incremental - before.incremental, 3 * steps / 4);
  EXPECT_EQ(after.whole, before.whole);
}
}  // namespace

TEST(MBXDispersionMesh, moves_and_population_changes_of_carbon_dioxide_agree_with_mbx)
{
  const NewBases newBases;
  walk(Settings{}, 24, 120, 11);
}

TEST(MBXDispersionMesh, moves_and_population_changes_of_water_agree_with_mbx)
{
  const NewBases newBases;
  Settings settings;
  settings.species = "h2o";
  settings.alpha = 0.6;
  settings.gridDensity = 2.5;
  walk(settings, 30, 80, 12);
}

TEST(MBXDispersionMesh, a_mesh_that_is_given_and_splines_of_another_order_agree_with_mbx)
{
  const NewBases newBases;
  Settings settings;
  settings.grid = {40, 36, 44};
  settings.splineOrder = 5;
  walk(settings, 16, 60, 13);
}

// The base is renewed when the moves that stayed have added up: every energy before and after it is that of MBX.
TEST(MBXDispersionMesh, many_accepted_moves_renew_the_base)
{
  const NewBases newBases;
  Settings settings;
  // (a small mesh: little work pays for a new base)
  settings.grid = {16, 16, 16};
  settings.cell = {14.0, 0.0, 0.0, 0.0, 14.0, 0.0, 0.0, 0.0, 14.0};
  std::mt19937_64 random(14);
  std::vector<Molecule> molecules;
  for (std::size_t i = 0; i < 40; ++i) molecules.push_back(randomMolecule(settings, random));
  expectEqual(settings, molecules);
  const Counts before = counts();
  for (std::size_t step = 0; step < 150; ++step)
  {
    molecules[step % molecules.size()] = randomMolecule(settings, random);
    expectEqual(settings, molecules);
  }
  const Counts after = counts();
  EXPECT_GT(after.renewals - before.renewals, 2uz);
  EXPECT_GT(after.incremental - before.incremental, 75uz);
  EXPECT_EQ(after.whole, before.whole);
}

// Configurations that have no site in common (every molecule moved) go to the whole mesh, and the energies of
// single moves after them come from the moved sites again.
TEST(MBXDispersionMesh, configurations_without_common_sites_use_the_whole_mesh)
{
  const NewBases newBases;
  Settings settings;
  settings.grid = {16, 16, 16};
  settings.cell = {14.0, 0.0, 0.0, 0.0, 14.0, 0.0, 0.0, 0.0, 14.0};
  std::mt19937_64 random(15);
  std::vector<Molecule> molecules(60);
  const Counts before = counts();
  for (std::size_t step = 0; step < 40; ++step)
  {
    for (Molecule& sites : molecules) sites = randomMolecule(settings, random);
    expectEqual(settings, molecules);
  }
  const Counts between = counts();
  EXPECT_EQ(between.incremental, before.incremental);
  EXPECT_GT(between.whole - before.whole, 20uz);
  for (std::size_t step = 0; step < 600; ++step)
  {
    std::vector<Molecule> trial = molecules;
    trial[step % trial.size()] = randomMolecule(settings, random);
    if (step % 50 == 0) expectEqual(settings, trial);
    else energies(settings, trial);
  }
  EXPECT_GT(counts().incremental - between.incremental, 300uz);
}

// Moves of every molecule for a long time (hybrid Monte Carlo), and moves of one molecule that all stay after them.
// The whole mesh was used for a growing number of energies in the first part; the second part gets a base that is
// made after such a number of energies, one move away from the next configuration. (A base from before them was
// as many accepted moves away, shared no site, and the moved sites were never used again.)
TEST(MBXDispersionMesh, accepted_moves_after_moves_of_every_molecule_use_the_moved_sites_again)
{
  const NewBases newBases;
  Settings settings;
  settings.grid = {16, 16, 16};
  settings.cell = {14.0, 0.0, 0.0, 0.0, 14.0, 0.0, 0.0, 0.0, 14.0};
  std::mt19937_64 random(21);
  std::vector<Molecule> molecules(20);
  for (std::size_t step = 0; step < 700; ++step)
  {
    for (Molecule& sites : molecules) sites = randomMolecule(settings, random);
    if (step % 100 == 0) expectEqual(settings, molecules);
    else energies(settings, molecules, false);
  }
  const Counts before = counts();
  for (std::size_t step = 0; step < 700; ++step)
  {
    molecules[step % molecules.size()] = randomMolecule(settings, random);
    if (step % 100 == 99) expectEqual(settings, molecules);
    else energies(settings, molecules, false);
  }
  const Counts after = counts();
  // (at most 255 energies on the whole mesh before the base is made)
  EXPECT_GT(after.incremental - before.incremental, 400uz);
}

// Trials that are all rejected (insertions in a dense fluid) leave no work for a new base to save: the base stays,
// and the sites of the trials are let go when they have added up. The energies before and after are those of MBX.
TEST(MBXDispersionMesh, rejected_trials_keep_the_base_and_not_their_sites)
{
  const NewBases newBases;
  Settings settings;
  settings.grid = {16, 16, 16};
  settings.cell = {14.0, 0.0, 0.0, 0.0, 14.0, 0.0, 0.0, 0.0, 14.0};
  std::mt19937_64 random(17);
  std::vector<Molecule> molecules;
  for (std::size_t i = 0; i < 20; ++i) molecules.push_back(randomMolecule(settings, random));
  expectEqual(settings, molecules);
  const Counts before = counts();
  // (three sites for an insertion, six for a move: more than the 8192 sites that are kept)
  for (std::size_t step = 0; step < 2400; ++step)
  {
    std::vector<Molecule> trial = molecules;
    if (step % 2) trial.push_back(randomMolecule(settings, random));
    else trial[step % trial.size()] = randomMolecule(settings, random);
    if (step % 300 == 299) expectEqual(settings, trial);
    else energies(settings, trial, false);
  }
  const Counts after = counts();
  EXPECT_EQ(after.incremental - before.incremental, 2400uz);
  // (the one base: made at the second energy of the cell, for the configuration of the first)
  EXPECT_EQ(after.renewals - before.renewals, 1uz);
  EXPECT_EQ(after.whole, before.whole);
}

// A cell that changes and comes back (a volume move that is rejected) finds its mesh and base again.
TEST(MBXDispersionMesh, two_cells_in_turn_keep_their_bases)
{
  const NewBases newBases;
  Settings first, second;
  second.cell = {22.0, 0.0, 0.0, -3.2, 20.1, 0.0, 1.8, 2.3, 23.4};
  std::mt19937_64 random(16);
  std::vector<Molecule> molecules;
  for (std::size_t i = 0; i < 20; ++i) molecules.push_back(randomMolecule(first, random));
  expectEqual(first, molecules);
  expectEqual(second, molecules);
  const Counts before = counts();
  for (std::size_t step = 0; step < 30; ++step)
  {
    molecules[step % molecules.size()] = randomMolecule(first, random);
    expectEqual(step % 2 ? first : second, molecules);
  }
  const Counts after = counts();
  // (each cell meets the moves of two steps; a cell that lost its base would renew it at every step)
  EXPECT_GT(after.incremental - before.incremental, 20uz);
  EXPECT_EQ(after.whole, before.whole);
}

// Insertions that are all rejected, and nothing else: more of them than the sites that are kept.
TEST(MBXDispersionMesh, repeated_rejected_insertions_agree_with_mbx)
{
  const NewBases newBases;
  Settings settings;
  settings.grid = {16, 16, 16};
  settings.cell = {14.0, 0.0, 0.0, 0.0, 14.0, 0.0, 0.0, 0.0, 14.0};
  std::mt19937_64 random(18);
  std::vector<Molecule> molecules;
  for (std::size_t i = 0; i < 20; ++i) molecules.push_back(randomMolecule(settings, random));
  expectEqual(settings, molecules);
  const Counts before = counts();
  for (std::size_t step = 0; step < 3000; ++step)
  {
    std::vector<Molecule> trial = molecules;
    trial.push_back(randomMolecule(settings, random));
    if (step % 500 == 499) expectEqual(settings, trial);
    else energies(settings, trial, false);
  }
  // (the configuration that all of them were refused for)
  expectEqual(settings, molecules);
  const Counts after = counts();
  EXPECT_EQ(after.incremental - before.incremental, 3001uz);
  // (the one base: made at the second energy of the cell, for the configuration of the first)
  EXPECT_EQ(after.renewals - before.renewals, 1uz);
  EXPECT_EQ(after.whole, before.whole);
}

// After raspa_mbx_mc_dispersion_forget the energies are those of a process that starts there: the energy of a
// configuration does not depend, to the last bit, on the moves before the call. A run that continues from a restart
// file repeats the run that wrote it with this.
TEST(MBXDispersionMesh, forgetting_the_bases_gives_the_energies_of_a_new_process)
{
  const NewBases newBases;
  const OneThread oneThread;
  const Settings settings;
  std::mt19937_64 random(19);
  std::vector<Molecule> molecules;
  for (std::size_t i = 0; i < 20; ++i) molecules.push_back(randomMolecule(settings, random));
  std::vector<Molecule> moved = molecules;
  moved[3] = randomMolecule(settings, random);

  raspa_mbx_mc_dispersion_forget();
  const Counts start = counts();
  const double first = energies(settings, molecules, false).moved;
  const double firstMoved = energies(settings, moved, false).moved;
  // (the first energy made a base, the second came from the sites that moved)
  EXPECT_EQ(counts().renewals - start.renewals, 1uz);
  EXPECT_EQ(counts().incremental - start.incremental, 1uz);

  // another history: moves that stay, and with them a base that is not that of 'molecules'
  std::vector<Molecule> other = molecules;
  for (std::size_t step = 0; step < 40; ++step)
  {
    other[step % other.size()] = randomMolecule(settings, random);
    energies(settings, other, false);
  }
  // (from the sites that moved back: the energy of MBX, and not to the last bit that of the base)
  const double withHistory = energies(settings, molecules, false).moved;
  EXPECT_NEAR(withHistory, first, 1.0e-10 * std::abs(first));

  raspa_mbx_mc_dispersion_forget();
  const Counts again = counts();
  EXPECT_EQ(energies(settings, molecules, false).moved, first);
  EXPECT_EQ(energies(settings, moved, false).moved, firstMoved);
  EXPECT_EQ(counts().renewals - again.renewals, 1uz);
  expectEqual(settings, molecules);
}

// The last molecule leaves and a first one comes: the configurations with no site at all.
TEST(MBXDispersionMesh, an_empty_configuration_has_no_energy)
{
  const NewBases newBases;
  const Settings settings;
  std::mt19937_64 random(20);
  const std::vector<Molecule> one{randomMolecule(settings, random)};
  const std::vector<Molecule> two{one.front(), randomMolecule(settings, random)};
  for (std::size_t round = 0; round < 3; ++round)
  {
    expectEqual(settings, two);
    expectEqual(settings, one);
    const Energies empty = energies(settings, {});
    EXPECT_EQ(empty.moved, 0.0);
    EXPECT_EQ(empty.whole, 0.0);
    expectEqual(settings, one);
  }
}
#endif
