#include <gtest/gtest.h>

import std;

import energy_shared_well_surface;
import energy_shared_bet_surface_area;
import energy_shared_blocking_mask;
import energy_shared_ewald;
import blocking_spheres;
import unit_cell;
import uint3;
import double3;

// The BET fit, on samples whose isotherm is known in closed form.

namespace
{
SheetPatch patchOf(double area, double energy)
{
  SheetPatch patch;
  patch.area = area;
  patch.energy = {energy, energy, energy};
  return patch;
}
}  // namespace


// Homogeneous sites, Henry matched to n_m C. The BET plot is exactly linear and the fit recovers n_m and C.
TEST(energy_bet_area, homogeneous_sites_recover_capacity_and_C)
{
  const double nMono = 10.0;
  const double C = 80.0;
  const double thermalEnergy = 1.0;
  const double heatOfLiquefaction = 0.0;
  const double energy = -thermalEnergy * std::log(C);

  std::vector<SheetPatch> patches;
  patches.push_back(patchOf(nMono * nitrogenCrossSection, energy));

  const double henry = nMono * C;
  BETSurfaceArea bet =
      BETSurfaceArea::fromSamples(patches, {}, henry, thermalEnergy, heatOfLiquefaction, 1.0, 1000.0);

  EXPECT_NEAR(bet.henryAnchor, 1.0, 1.0e-6);
  EXPECT_NEAR(bet.monolayerCapacity, nMono, 0.05 * nMono);
  EXPECT_NEAR(bet.cConstant, C, 0.08 * C);
  EXPECT_GT(bet.rSquared, 0.999);
  EXPECT_NEAR(bet.filamentCapacity, 0.0, 1.0e-12);
  EXPECT_NEAR(bet.sheetCapacity, nMono, 1.0e-12);
  EXPECT_NEAR(bet.filamentFileCapacity, 0.0, 1.0e-12);
  EXPECT_NEAR(bet.filamentMidplaneCapacity, 0.0, 1.0e-12);
}


// A deep filament sitting next to a moderate sheet inflates the fitted n_m: the micropore filling is
// already saturated in the BET window and acts as a constant offset.
TEST(energy_bet_area, filament_inflates_the_monolayer_capacity)
{
  const double nSheet = 10.0;
  const double C = 80.0;
  const double thermalEnergy = 1.0;
  const double energy = -thermalEnergy * std::log(C);

  std::vector<SheetPatch> patches;
  patches.push_back(patchOf(nSheet * nitrogenCrossSection, energy));

  FilamentVoxel voxel;
  voxel.volume = 5.0 * nitrogenLiquidVolume;
  voxel.energy = -thermalEnergy * std::log(1.0e4);

  const double henrySheet = nSheet * C;
  const double henryFilament = (voxel.volume / nitrogenLiquidVolume) * 1.0e4;
  BETSurfaceArea withFilament = BETSurfaceArea::fromSamples(patches, std::span(&voxel, 1), henrySheet + henryFilament,
                                                            thermalEnergy, 0.0, 1.0, 1000.0);
  BETSurfaceArea sheetOnly =
      BETSurfaceArea::fromSamples(patches, {}, henrySheet, thermalEnergy, 0.0, 1.0, 1000.0);

  EXPECT_GT(withFilament.monolayerCapacity, sheetOnly.monolayerCapacity);
  EXPECT_NEAR(withFilament.filamentCapacity, 5.0, 1.0e-9);
  EXPECT_NEAR(withFilament.filamentBlobCapacity, 5.0, 1.0e-9);
  EXPECT_NEAR(withFilament.filamentFileCapacity, 0.0, 1.0e-12);
  EXPECT_NEAR(withFilament.filamentMidplaneCapacity, 0.0, 1.0e-12);
}


// A merged-well filament is a line of molecules. Length / v_L^{1/3} is how many fit; using the volume of
// the tube of centres would undercount by the factor by which that tube is thinner than a liquid N2.
TEST(energy_bet_area, filament_length_is_a_one_dimensional_file)
{
  const double thermalEnergy = 1.0;
  const double C = 1.0e4;
  const double length = 8.72;
  const double expectedCapacity = length / nitrogenLinearSpacing;

  FilamentVoxel voxel;
  voxel.volume = 3.33;
  voxel.length = length;
  voxel.energy = -thermalEnergy * std::log(C);

  const double henry = expectedCapacity * C;
  BETSurfaceArea bet =
      BETSurfaceArea::fromSamples({}, std::span(&voxel, 1), henry, thermalEnergy, 0.0, 721.002, 642.88);

  EXPECT_NEAR(bet.filamentCapacity, expectedCapacity, 1.0e-9);
  EXPECT_NEAR(bet.filamentFileCapacity, expectedCapacity, 1.0e-9);
  EXPECT_NEAR(bet.filamentMidplaneCapacity, 0.0, 1.0e-12);
  EXPECT_NEAR(bet.monolayerCapacity, expectedCapacity, 0.15 * expectedCapacity);
  EXPECT_GT(bet.cConstant, 100.0);
}


// A 1-D file whose Henry comes from the whole cell, as in BIK: many voxels of mixed depth must not
// fragment the Langmuir site, or the coldest one steals the Henry match and n_m collapses. One site
// has C = Henry / n_fil, the isotherm saturates at the filling, and the fit recovers that capacity.
TEST(energy_bet_area, a_filament_file_recovers_the_filling_as_n_m)
{
  const double thermalEnergy = 1.0;
  const double nFil = 2.2763;
  const double henry = 78.73;
  const double mass = 721.002;
  const double volume = 642.88;

  FilamentVoxel deep;
  deep.volume = 0.1;
  deep.length = 0.1 * nFil * nitrogenLinearSpacing;
  deep.energy = -20.0 * thermalEnergy;
  FilamentVoxel shallow;
  shallow.volume = 0.9;
  shallow.length = 0.9 * nFil * nitrogenLinearSpacing;
  shallow.energy = -0.1 * thermalEnergy;
  FilamentVoxel voxels[2] = {deep, shallow};

  BETSurfaceArea bet =
      BETSurfaceArea::fromSamples({}, voxels, henry, thermalEnergy, 0.0, mass, volume);

  EXPECT_NEAR(bet.filamentCapacity, nFil, 1.0e-6);
  EXPECT_NEAR(bet.monolayerCapacity, nFil, 0.15 * nFil);
  const double expectedArea = nFil * nitrogenCrossSection * 6.0221419947e3 / mass;
  EXPECT_NEAR(bet.gravimetricArea, expectedArea, 0.15 * expectedArea);
}


// A micropore-dominated sample, after Walton and Snurr (JACS 129, 8552 (2007)): the pores fill well below
// the conventional 0.05, so n(1-x) stops rising there and the window has to follow the filling step down.
// The fit over that window still recovers the total capacity, which is their central result.
TEST(energy_bet_area, micropore_filling_pulls_the_window_below_the_standard_range)
{
  const double thermalEnergy = 1.0;
  const double sheetCapacity = 10.0;
  const double sheetC = 2000.0;
  const double filamentCapacity = 10.0;
  const double filamentC = 1.0e5;

  std::vector<SheetPatch> patches;
  patches.push_back(patchOf(sheetCapacity * nitrogenCrossSection, -thermalEnergy * std::log(sheetC)));

  FilamentVoxel voxel;
  voxel.volume = filamentCapacity * nitrogenLiquidVolume;
  voxel.energy = -thermalEnergy * std::log(filamentC);

  const double henry = sheetCapacity * sheetC + filamentCapacity * filamentC;
  BETSurfaceArea bet =
      BETSurfaceArea::fromSamples(patches, std::span(&voxel, 1), henry, thermalEnergy, 0.0, 1.0, 1000.0);

  EXPECT_LT(bet.windowHigh, 0.05);
  EXPECT_GT(bet.windowHigh, 0.0);
  EXPECT_GT(bet.cConstant, 0.0);
  EXPECT_NEAR(bet.monolayerCapacity, sheetCapacity + filamentCapacity, 0.15 * (sheetCapacity + filamentCapacity));
}


// An ultramicropore, after Bae, Yazaydin and Snurr (Langmuir 26, 5475 (2010)): the pore volume holds only
// one monolayer, so the multilayer stack terminates, the isotherm turns type I and saturates at the filling
// step, and the consistent window drops orders of magnitude below the textbook 0.05-0.30 (their MFI window
// is 5e-5 to 1e-2). The fit over that low window still recovers the capacity.
TEST(energy_bet_area, finite_room_terminates_the_stack_and_the_window_follows_the_filling_step)
{
  const double thermalEnergy = 1.0;
  const double nMono = 10.0;
  const double C = 1.0e4;
  const double energy = -thermalEnergy * std::log(C);

  std::vector<SheetPatch> patches;
  patches.push_back(patchOf(nMono * nitrogenCrossSection, energy));

  const double henry = nMono * C;
  BETSurfaceArea unlimited =
      BETSurfaceArea::fromSamples(patches, {}, henry, thermalEnergy, 0.0, 1.0, 1000.0);
  BETSurfaceArea oneLayer =
      BETSurfaceArea::fromSamples(patches, {}, henry, thermalEnergy, 0.0, 1.0, 1000.0, 1.0);

  // With unlimited room the multilayer keeps n(1-x) rising and the window stays conventional.
  EXPECT_GT(unlimited.windowHigh, 0.05);

  // With room for a single layer the sample saturates at the filling step and the window follows it down.
  EXPECT_GT(oneLayer.windowHigh, 0.0);
  EXPECT_LT(oneLayer.windowHigh, 0.05);
  EXPECT_LT(oneLayer.windowLow, 0.01);
  EXPECT_GT(oneLayer.cConstant, 100.0);
  EXPECT_NEAR(oneLayer.monolayerCapacity, nMono, 0.15 * nMono);
}


// A 2-D merged well (a slit midplane) packs as area / 16.2, not as a 1-D file along the cylinder
// reconstruction of that pancake.
TEST(energy_bet_area, a_planar_filament_packs_as_area)
{
  const double thermalEnergy = 1.0;
  const double C = 1.0e4;
  const double nPlane = 8.0;

  FilamentVoxel voxel;
  voxel.volume = 1.0;
  voxel.area = nPlane * nitrogenCrossSection;
  voxel.energy = -thermalEnergy * std::log(C);

  const double henry = nPlane * C;
  BETSurfaceArea bet =
      BETSurfaceArea::fromSamples({}, std::span(&voxel, 1), henry, thermalEnergy, 0.0, 2050.664, 1954.33);

  EXPECT_NEAR(bet.filamentCapacity, nPlane, 1.0e-9);
  EXPECT_NEAR(bet.filamentMidplaneCapacity, nPlane, 1.0e-9);
  EXPECT_NEAR(bet.filamentFileCapacity, 0.0, 1.0e-12);
  EXPECT_NEAR(bet.monolayerCapacity, nPlane, 0.15 * nPlane);
  EXPECT_GT(bet.cConstant, 100.0);
}


// A deep 2-D core next to a moderate sheet must not steal the Henry match: the filament uses the
// sheet's C, both fill, and n_m is the sum.
TEST(energy_bet_area, a_deep_planar_filament_does_not_steal_the_sheet)
{
  const double thermalEnergy = 1.0;
  const double nSheet = 10.0;
  const double nPlane = 5.0;
  const double sheetC = 80.0;
  const double energy = -thermalEnergy * std::log(sheetC);

  std::vector<SheetPatch> patches;
  patches.push_back(patchOf(nSheet * nitrogenCrossSection, energy));

  FilamentVoxel voxel;
  voxel.volume = 1.0;
  voxel.area = nPlane * nitrogenCrossSection;
  voxel.energy = -20.0 * thermalEnergy;

  const double henry = (nSheet + nPlane) * sheetC;
  BETSurfaceArea bet =
      BETSurfaceArea::fromSamples(patches, std::span(&voxel, 1), henry, thermalEnergy, 0.0, 1.0, 1000.0);

  EXPECT_NEAR(bet.filamentCapacity, nPlane, 1.0e-9);
  EXPECT_NEAR(bet.filamentMidplaneCapacity, nPlane, 1.0e-9);
  EXPECT_NEAR(bet.sheetCapacity, nSheet, 1.0e-9);
  EXPECT_NEAR(bet.monolayerCapacity, nSheet + nPlane, 0.15 * (nSheet + nPlane));
}


TEST(energy_bet_area, deep_well_does_not_shift_the_activity_of_other_sites)
{
  const std::array<LatticeSite, 2> sites{{{1.0, -1008.0}, {5.0, -2.0}}};
  const auto model = latticeGasIsothermLogHenry(sites, 1000.0, 1.0, 8.0);
  EXPECT_NEAR(model.henryPrefactor, 1.0, 1.e-12);
  ASSERT_FALSE(model.isotherm.empty());
  EXPECT_GT(model.isotherm.back().moleculesPerCell, 5.75);
}

// The lattice-gas isotherm on geometric sites: Henry-anchored at x -> 0, and a well of depth U condenses
// at x = exp(U/kT)/f, filling to its capacity.
TEST(energy_bet_area, lattice_isotherm_is_henry_anchored_and_condenses_at_the_well_depth)
{
  const double kT = 1.0;
  const double qL = 8.0;  // W = -16, far below the mean-field critical point |W| = 4 kT
  const double capacity = 5.0;
  const double energy = -2.0;

  LatticeSite site{capacity, energy};
  // Pass the model's own bare Henry slope as the anchor, so the prefactor must come out as 1.
  const double henry = capacity * std::exp((-qL - energy) / kT);
  LatticeIsotherm model = latticeGasIsotherm(std::span(&site, 1), henry, kT, qL);

  EXPECT_NEAR(model.henryPrefactor, 1.0, 0.02);
  ASSERT_FALSE(model.isotherm.empty());
  EXPECT_NEAR(model.saturationCapacity, capacity, 1.0e-12);

  // Below the step the isotherm is the Henry line.
  const IsothermPoint &front = model.isotherm.front();
  EXPECT_NEAR(front.moleculesPerCell, henry * front.relativePressure, 0.05 * henry * front.relativePressure);

  // The step sits at x = exp(-2); by x = 0.35 the site is full.
  for (const IsothermPoint &point : model.isotherm)
  {
    if (point.relativePressure < 0.10) EXPECT_LT(point.moleculesPerCell, 0.05 * capacity);
    if (point.relativePressure > 0.20) EXPECT_GT(point.moleculesPerCell, 0.95 * capacity);
  }
}

// A site too weak to hold anything is on the Henry line all the way down: its occupancy is the activity times its own
// Boltzmann factor, however small that is. The occupancy was found by bisection from 1e-18 upwards, and below that it
// came back as 1e-18, a floor under every site that the Henry limit does not have.
TEST(energy_bet_area, the_lattice_isotherm_has_no_floor_under_an_occupancy_below_the_bracket)
{
  const double kT = 1.0;
  const double capacity = 3.0;
  // above and below the mean-field critical coupling |W| = 4 kT: the single branch, and the dilute branch of two
  for (const double qL : {1.0, 8.0})
  {
    // exp((-q_L - U) / kT) = exp(-38), so that the occupancy passes 1e-18 inside the pressure range
    const LatticeSite site{capacity, 38.0 - qL};
    const LatticeIsotherm model = latticeGasIsothermLogHenry(std::span(&site, 1), std::nullopt, kT, qL);
    ASSERT_FALSE(model.isotherm.empty());
    EXPECT_LT(model.isotherm.front().moleculesPerCell, 1.0e-18 * capacity);
    EXPECT_GT(model.isotherm.back().moleculesPerCell, 1.0e-18 * capacity);
    for (const IsothermPoint& point : model.isotherm)
    {
      const double henry = capacity * point.relativePressure * std::exp(-38.0);
      EXPECT_NEAR(point.moleculesPerCell, henry, 1.0e-6 * henry) << "x = " << point.relativePressure;
    }
  }
}

// The lattice gas on a graph, where the attraction is between sites. A site that holds several molecules is
// that many molecules in one place, alike in everything and no neighbours of each other, and that is all it
// is: the isotherm of a graph with such sites in it is the isotherm of the graph with each of them written
// out as its molecules. That holds only if a site counts for its capacity everywhere a molecule is counted,
// in the loading, in the field its neighbours feel and in the grand potential that picks between the dilute
// branch and the filled one. The capacities here are unequal, so that leaving them out of the grand
// potential is not just a scale on it, and the wells are of different depths.
namespace
{
struct LatticeGraph
{
  std::vector<LatticeSite> sites;
  std::vector<std::vector<std::uint32_t>> neighbours;
};

// Groups of sites, every site a neighbour of every site outside its own group and of none inside it. With
// `merged` each group is one site holding as many molecules as the group has; without it the group is
// written out, a site to a molecule.
LatticeGraph groupsOf(std::span<const std::size_t> sizes, std::span<const double> energies, bool merged)
{
  LatticeGraph graph;
  std::vector<std::size_t> groupOfSite;
  for (std::size_t group = 0; group < sizes.size(); ++group)
  {
    if (merged)
    {
      graph.sites.push_back(LatticeSite{static_cast<double>(sizes[group]), energies[group]});
      groupOfSite.push_back(group);
      continue;
    }
    for (std::size_t member = 0; member < sizes[group]; ++member)
    {
      graph.sites.push_back(LatticeSite{1.0, energies[group]});
      groupOfSite.push_back(group);
    }
  }
  graph.neighbours.resize(graph.sites.size());
  for (std::size_t i = 0; i < graph.sites.size(); ++i)
  {
    for (std::size_t j = 0; j < graph.sites.size(); ++j)
    {
      if (groupOfSite[i] != groupOfSite[j]) graph.neighbours[i].push_back(static_cast<std::uint32_t>(j));
    }
  }
  return graph;
}
}  // namespace

TEST(energy_bet_area, a_site_that_holds_several_molecules_is_that_many_sites_of_one)
{
  const double kT = 1.0;
  const double qL = 8.0;
  const std::vector<std::size_t> sizes{3, 1, 2, 1, 3, 2};
  const std::vector<double> energies{-4.0, -7.0, -5.0, -6.5, -4.5, -5.5};

  double henry = 0.0;
  for (std::size_t group = 0; group < sizes.size(); ++group)
  {
    henry += static_cast<double>(sizes[group]) * std::exp((-qL - energies[group]) / kT);
  }

  const LatticeGraph merged = groupsOf(sizes, energies, true);
  const LatticeGraph writtenOut = groupsOf(sizes, energies, false);
  ASSERT_EQ(merged.sites.size(), 6uz);
  ASSERT_EQ(writtenOut.sites.size(), 12uz);

  const LatticeIsotherm one = latticeGasIsotherm(merged.sites, henry, kT, qL, merged.neighbours);
  const LatticeIsotherm other = latticeGasIsotherm(writtenOut.sites, henry, kT, qL, writtenOut.neighbours);

  EXPECT_NEAR(one.saturationCapacity, 12.0, 1.0e-12);
  EXPECT_NEAR(other.saturationCapacity, 12.0, 1.0e-12);
  ASSERT_EQ(one.isotherm.size(), other.isotherm.size());
  ASSERT_FALSE(one.isotherm.empty());

  // There is a step in it, the graph being as well connected as a liquid: this is asked across a
  // transition, where the grand potential has a choice to make.
  double largestStep = 0.0;
  for (std::size_t k = 1; k < other.isotherm.size(); ++k)
  {
    largestStep = std::max(largestStep, other.isotherm[k].moleculesPerCell - other.isotherm[k - 1].moleculesPerCell);
  }
  EXPECT_GT(largestStep, 3.0);

  for (std::size_t k = 0; k < one.isotherm.size(); ++k)
  {
    EXPECT_DOUBLE_EQ(one.isotherm[k].relativePressure, other.isotherm[k].relativePressure);
    EXPECT_NEAR(one.isotherm[k].moleculesPerCell, other.isotherm[k].moleculesPerCell, 1.0e-6)
        << "at x = " << one.isotherm[k].relativePressure;
  }
}


// A site with no room in it holds nothing, and is as good as not there: it adds nothing to the loading, and
// nothing to the field of its neighbours or to the grand potential either, however deep its well.
TEST(energy_bet_area, a_site_with_no_room_in_it_changes_nothing_on_the_graph)
{
  const double kT = 1.0;
  const double qL = 8.0;
  const std::vector<std::size_t> sizes{1, 1, 1, 1, 1, 1, 1, 1};
  const std::vector<double> energies{-4.0, -7.0, -5.0, -6.5, -4.5, -5.5, -6.0, -5.0};

  double henry = 0.0;
  for (double energy : energies) henry += std::exp((-qL - energy) / kT);

  const LatticeGraph without = groupsOf(sizes, energies, true);

  // The same, and a site of no capacity in a deep well that is a neighbour of them all.
  LatticeGraph with = without;
  const std::uint32_t empty = static_cast<std::uint32_t>(with.sites.size());
  with.sites.push_back(LatticeSite{0.0, -9.0});
  with.neighbours.emplace_back();
  for (std::uint32_t i = 0; i < empty; ++i)
  {
    with.neighbours[i].push_back(empty);
    with.neighbours[empty].push_back(i);
  }

  const LatticeIsotherm one = latticeGasIsotherm(without.sites, henry, kT, qL, without.neighbours);
  const LatticeIsotherm other = latticeGasIsotherm(with.sites, henry, kT, qL, with.neighbours);

  ASSERT_EQ(one.isotherm.size(), other.isotherm.size());
  ASSERT_FALSE(one.isotherm.empty());
  EXPECT_GT(one.isotherm.back().moleculesPerCell, 7.0);  // filled by the top of the range, so across a step
  for (std::size_t k = 0; k < one.isotherm.size(); ++k)
  {
    EXPECT_NEAR(one.isotherm[k].moleculesPerCell, other.isotherm[k].moleculesPerCell, 1.0e-6)
        << "at x = " << one.isotherm[k].relativePressure;
  }
}


// A heterogeneous micropore (a spread of well depths) through the full pipeline: the isotherm is type I,
// the Rouquerol cap lands at the filling step, and the fitted n_m reads near the geometric capacity.
TEST(energy_bet_area, lattice_micropore_reads_the_filling_capacity_as_the_monolayer)
{
  const double kT = 1.0;
  const double qL = 8.0;
  const double mass = 1000.0;
  const double cellVolume = 1000.0;

  std::vector<LatticeSite> sites;
  double henryRaw = 0.0;
  double totalCapacity = 0.0;
  for (int i = 0; i < 20; ++i)
  {
    // Depths spread uniformly over [-9, -3] kT: condensation from x ~ 1e-4 up to x ~ 0.05.
    LatticeSite site;
    site.capacity = 0.5;
    site.energy = -9.0 + 6.0 * static_cast<double>(i) / 19.0;
    sites.push_back(site);
    totalCapacity += site.capacity;
    henryRaw += site.capacity * std::exp((-qL - site.energy) / kT);
  }
  LatticeIsotherm model = latticeGasIsotherm(sites, henryRaw, kT, qL);

  double previous = 0.0;
  for (const IsothermPoint &point : model.isotherm)
  {
    EXPECT_GE(point.moleculesPerCell, previous * (1.0 - 1.0e-9));
    previous = point.moleculesPerCell;
  }
  EXPECT_NEAR(model.saturationCapacity, totalCapacity, 1.0e-12);

  BETSurfaceArea bet = BETSurfaceArea::fromIsotherm(std::move(model.isotherm), mass, cellVolume, nitrogenCrossSection,
                                                    nitrogenLiquidVolume);

  EXPECT_LT(bet.windowHigh, 0.10);
  EXPECT_NEAR(bet.monolayerCapacity, totalCapacity, 0.35 * totalCapacity);
}


// Fixed-window refit keeps the Rouquerol bounds from the full search and tracks a loading shift.
TEST(energy_bet_area, fixed_window_refit_keeps_window_and_tracks_loading)
{
  const double mass = 100.0;
  const double cellVolume = 1000.0;
  const double nMono = 20.0;
  const double C = 100.0;

  auto classicalBET = [&](double x) {
    const double denom = (1.0 - x) * (1.0 - x + C * x);
    return nMono * C * x / denom;
  };

  std::vector<IsothermPoint> isotherm;
  for (int i = 0; i < 120; ++i)
  {
    const double logX = std::log(1.0e-6) + (std::log(0.2) - std::log(1.0e-6)) * static_cast<double>(i) / 119.0;
    const double x = std::exp(logX);
    isotherm.push_back(IsothermPoint{x, classicalBET(x)});
  }

  const BETSurfaceArea full =
      BETSurfaceArea::fromIsotherm(isotherm, mass, cellVolume, nitrogenCrossSection, nitrogenLiquidVolume);
  ASSERT_FALSE(full.plateauReading);
  ASSERT_GT(full.monolayerCapacity, 0.0);
  ASSERT_GT(full.windowHigh, full.windowLow);

  const BETSurfaceArea sameWindow = BETSurfaceArea::fromIsothermFixedWindow(
      isotherm, mass, cellVolume, full.windowLow, full.windowHigh, nitrogenCrossSection, nitrogenLiquidVolume);
  EXPECT_DOUBLE_EQ(sameWindow.windowLow, full.windowLow);
  EXPECT_DOUBLE_EQ(sameWindow.windowHigh, full.windowHigh);
  EXPECT_NEAR(sameWindow.monolayerCapacity, full.monolayerCapacity, 1.0e-6 * full.monolayerCapacity);
  EXPECT_NEAR(sameWindow.gravimetricArea, full.gravimetricArea, 1.0e-6 * full.gravimetricArea);

  std::vector<IsothermPoint> shifted = isotherm;
  for (IsothermPoint& point : shifted)
  {
    point.moleculesPerCell *= 1.02;
  }
  const BETSurfaceArea shiftedFit = BETSurfaceArea::fromIsothermFixedWindow(
      shifted, mass, cellVolume, full.windowLow, full.windowHigh, nitrogenCrossSection, nitrogenLiquidVolume);
  EXPECT_DOUBLE_EQ(shiftedFit.windowLow, full.windowLow);
  EXPECT_DOUBLE_EQ(shiftedFit.windowHigh, full.windowHigh);
  EXPECT_GT(shiftedFit.gravimetricArea, full.gravimetricArea);
  EXPECT_NEAR(shiftedFit.gravimetricArea / full.gravimetricArea, 1.02, 0.01);
}


namespace
{
// A micropore that fills and a second, weaker kind of site that goes on taking molecules after it: two Langmuir terms,
// not a BET line anywhere, so the area read off it depends on the window, and n(1-x) has its maximum inside the range
// a window is taken from, flat as a maximum is.
double fillingThenRising(double x) { return 14.0 * 1.0e4 * x / (1.0 + 1.0e4 * x) + 6.0 * 30.0 * x / (1.0 + 30.0 * x); }

// The same isotherm at `points` pressures evenly apart in ln x from 1e-5 up, begun `shift` of a step later.
std::vector<IsothermPoint> tabulated(std::size_t points, double shift)
{
  const double step = std::log(1.0 / 1.0e-5) / static_cast<double>(points - 1);
  std::vector<IsothermPoint> isotherm;
  for (std::size_t index = 0; index < points; ++index)
  {
    const double x = 1.0e-5 * std::exp(step * (static_cast<double>(index) + shift));
    if (x > 1.0) break;
    isotherm.push_back(IsothermPoint{x, fillingThenRising(x)});
  }
  return isotherm;
}
}  // namespace

// An isotherm is a curve and the pressures it is tabulated at are a choice, so the area read off it should not turn on
// the choice. Read off the curve it does not: the ceiling of the window is where n(1-x) has its maximum, wherever the
// pressures fall around it, and the area is the same to a part in ten thousand over grids begun a tenth of a step
// apart and grids of other sizes. Read off the points, the ceiling is one of the points, and moves with them.
TEST(energy_bet_area, a_window_read_off_the_curve_does_not_turn_on_where_the_pressures_fall)
{
  const double mass = 5768.0;
  const double cellVolume = 5332.0;

  double ceiling = 0.0;
  double highest = 0.0;
  for (double x = 0.01; x < 0.3; x += 1.0e-5)
  {
    if (fillingThenRising(x) * (1.0 - x) > highest)
    {
      highest = fillingThenRising(x) * (1.0 - x);
      ceiling = x;
    }
  }
  ASSERT_GT(ceiling, 0.02);
  ASSERT_LT(ceiling, 0.2);

  std::vector<std::vector<IsothermPoint>> tabulations;
  for (int tenth = 0; tenth < 10; ++tenth) tabulations.push_back(tabulated(80, 0.1 * static_cast<double>(tenth)));
  for (std::size_t points : {60uz, 100uz, 120uz}) tabulations.push_back(tabulated(points, 0.0));

  const BETSurfaceArea first = BETSurfaceArea::fromIsotherm(tabulations.front(), mass, cellVolume, nitrogenCrossSection,
                                                            nitrogenLiquidVolume, WindowReading::Curve);
  ASSERT_GT(first.gravimetricArea, 0.0);
  double lowestCeilingOffPoints = 1.0;
  double highestCeilingOffPoints = 0.0;
  for (const std::vector<IsothermPoint> &isotherm : tabulations)
  {
    const BETSurfaceArea offCurve = BETSurfaceArea::fromIsotherm(isotherm, mass, cellVolume, nitrogenCrossSection,
                                                               nitrogenLiquidVolume, WindowReading::Curve);
    EXPECT_FALSE(offCurve.plateauReading);
    EXPECT_NEAR(offCurve.windowHigh, ceiling, 0.01 * ceiling) << isotherm.size() << " points";
    EXPECT_NEAR(offCurve.gravimetricArea, first.gravimetricArea, 2.0e-4 * first.gravimetricArea)
        << isotherm.size() << " points from x = " << isotherm.front().relativePressure;

    const BETSurfaceArea offPoints =
        BETSurfaceArea::fromIsotherm(isotherm, mass, cellVolume, nitrogenCrossSection, nitrogenLiquidVolume);
    lowestCeilingOffPoints = std::min(lowestCeilingOffPoints, offPoints.windowHigh);
    highestCeilingOffPoints = std::max(highestCeilingOffPoints, offPoints.windowHigh);
  }
  EXPECT_GT(highestCeilingOffPoints, 1.05 * lowestCeilingOffPoints)
      << "the points have to move the other reading's ceiling for this to have asked anything";
}

// On an isotherm that is a BET line the curve reading finds the line: the monolayer and C it was drawn with, to what
// a straight line in ln x between neighbouring points leaves of them. And an isotherm handed in out of order of
// pressure (a desorption branch) is put in order first, and reads, either way, what the same points in order read.
TEST(energy_bet_area, the_curve_reading_recovers_a_classical_isotherm)
{
  const double nMono = 20.0;
  const double C = 100.0;
  std::vector<IsothermPoint> isotherm;
  for (int i = 0; i < 80; ++i)
  {
    const double x = std::exp(std::log(1.0e-5) + (std::log(0.9) - std::log(1.0e-5)) * static_cast<double>(i) / 79.0);
    isotherm.push_back(IsothermPoint{x, nMono * C * x / ((1.0 - x) * (1.0 - x + C * x))});
  }
  const BETSurfaceArea fit = BETSurfaceArea::fromIsotherm(isotherm, 100.0, 1000.0, nitrogenCrossSection,
                                                          nitrogenLiquidVolume, WindowReading::Curve);
  EXPECT_FALSE(fit.plateauReading);
  EXPECT_NEAR(fit.monolayerCapacity, nMono, 5.0e-4 * nMono);
  EXPECT_NEAR(fit.cConstant, C, 2.0e-3 * C);
  EXPECT_LE(fit.windowHigh, 0.30);

  std::vector<IsothermPoint> backwards(isotherm.rbegin(), isotherm.rend());
  const BETSurfaceArea forwardPoints =
      BETSurfaceArea::fromIsotherm(isotherm, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
  const BETSurfaceArea offPoints =
      BETSurfaceArea::fromIsotherm(backwards, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
  const BETSurfaceArea asked = BETSurfaceArea::fromIsotherm(backwards, 100.0, 1000.0, nitrogenCrossSection,
                                                            nitrogenLiquidVolume, WindowReading::Curve);
  EXPECT_GT(forwardPoints.monolayerCapacity, 0.0);
  EXPECT_DOUBLE_EQ(offPoints.monolayerCapacity, forwardPoints.monolayerCapacity);
  EXPECT_DOUBLE_EQ(offPoints.windowLow, forwardPoints.windowLow);
  EXPECT_DOUBLE_EQ(offPoints.windowHigh, forwardPoints.windowHigh);
  EXPECT_DOUBLE_EQ(asked.monolayerCapacity, fit.monolayerCapacity);
  EXPECT_DOUBLE_EQ(asked.windowHigh, fit.windowHigh);
  ASSERT_EQ(offPoints.isotherm.size(), isotherm.size());
  EXPECT_DOUBLE_EQ(offPoints.isotherm.front().relativePressure, isotherm.front().relativePressure);
}


// Finite-layer (n-layer) BET recovers n_m, C and n from a synthetic isotherm.
TEST(energy_bet_area, finite_layer_bet_recovers_synthetic_isotherm)
{
  const double mass = 100.0;
  const double cellVolume = 1000.0;
  const double nMono = 12.0;
  const double C = 80.0;
  const double nLayers = 4.0;

  std::vector<IsothermPoint> isotherm;
  for (int i = 0; i < 160; ++i)
  {
    const double logX = std::log(1.0e-5) + (std::log(0.85) - std::log(1.0e-5)) * static_cast<double>(i) / 159.0;
    const double x = std::exp(logX);
    isotherm.push_back(IsothermPoint{x, nMono * finiteLayerBETOccupancy(x, C, nLayers)});
  }

  const FiniteLayerBETFit fit =
      fitFiniteLayerBET(isotherm, mass, cellVolume, nitrogenCrossSection, nitrogenLiquidVolume);
  ASSERT_TRUE(fit.ok);
  EXPECT_NEAR(fit.numberOfLayers, nLayers, 0.5);
  EXPECT_NEAR(fit.monolayerCapacity, nMono, 0.05 * nMono);
  EXPECT_NEAR(fit.cConstant, C, 0.15 * C);
  EXPECT_GT(fit.rSquared, 0.999);
  EXPECT_NEAR(fit.gravimetricArea, nMono * nitrogenCrossSection * 6.0221419947e3 / mass, 1.0);

  const FiniteLayerBETFit frozen = fitFiniteLayerBETFixedLayers(
      isotherm, mass, cellVolume, fit.numberOfLayers, fit.windowLow, fit.windowHigh, nitrogenCrossSection,
      nitrogenLiquidVolume);
  ASSERT_TRUE(frozen.ok);
  EXPECT_DOUBLE_EQ(frozen.numberOfLayers, fit.numberOfLayers);
  EXPECT_NEAR(frozen.monolayerCapacity, fit.monolayerCapacity, 1.0e-6 * fit.monolayerCapacity);
  EXPECT_NEAR(frozen.gravimetricArea, fit.gravimetricArea, 1.0e-6 * fit.gravimetricArea);
}


// Geometric packing for a 1-D filament: L / λ sites, which is what an ultramicroporous channel needs
// (volume packing of the filament tube undercounts by orders of magnitude).
TEST(energy_bet_area, geometric_sites_pack_a_filament_by_length)
{
  FilamentVoxel voxel;
  voxel.volume = 3.0;  // tiny tube of centres
  voxel.length = 2.0 * nitrogenLinearSpacing;
  voxel.energy = -5.0;

  GeometricSites geometry = geometricAdsorptionSites({}, std::span(&voxel, 1));
  EXPECT_NEAR(geometry.filamentFileCapacity, 2.0, 1.0e-12);
  EXPECT_NEAR(geometry.filamentCapacity, 2.0, 1.0e-12);
  ASSERT_EQ(geometry.sites.size(), 1u);
  EXPECT_NEAR(geometry.sites.front().capacity, 2.0, 1.0e-12);
}

// An exact Langmuir isotherm of a micropore, one layer with its knee at a relative pressure of 1e-5, is fitted
// as what it is. Its monolayer is above every loading on it (the occupancy C x / (1 + C x) never reaches one),
// for which every such isotherm used to be refused, and its knee lies below the 9e-5 the window used to start at.
TEST(energy_bet_area, an_exact_langmuir_isotherm_of_a_micropore_is_fitted)
{
  const double monolayer = 10.0;
  const double c = 1.0e5;
  std::vector<IsothermPoint> isotherm;
  for (int i = 0; i <= 160; ++i)
  {
    const double x = std::pow(10.0, -8.0 + 0.05 * static_cast<double>(i));
    if (x > 0.95) break;
    isotherm.push_back(IsothermPoint{x, monolayer * c * x / (1.0 + c * x)});
  }

  const FiniteLayerBETFit oneLayer =
      fitFiniteLayerBETFixedLayers(isotherm, 1000.0, 1000.0, 1.0, 1.0e-7, 0.9, 16.2, 34.7);
  ASSERT_TRUE(oneLayer.ok);
  EXPECT_NEAR(oneLayer.monolayerCapacity, monolayer, 1.0e-3 * monolayer);
  EXPECT_NEAR(oneLayer.cConstant, c, 1.0e-2 * c);

  const FiniteLayerBETFit searched = fitFiniteLayerBET(isotherm, 1000.0, 1000.0, 16.2, 34.7);
  ASSERT_TRUE(searched.ok);
  EXPECT_LT(searched.windowLow, 1.0e-6);
  EXPECT_NEAR(searched.monolayerCapacity, monolayer, 2.0e-2 * monolayer);
}

// The ramp of a blocking sphere is written no lower than the energy that is there: a sphere reaches into the
// walls round its pocket, and the foot of the ramp, nought at the sphere's surface, used to replace the energy
// of the atoms' cores there, a rim of void inside the wall.
TEST(energy_bet_area, a_blocking_sphere_does_not_lower_the_energy_of_a_wall)
{
  const UnitCell box{20.0, 20.0, 20.0};
  const uint3 gridSize(20, 20, 20);
  const std::vector<BlockingSphere> spheres{BlockingSphere{double3(0.5, 0.5, 0.5), 5.0}};
  const double ceiling = 1.0e6;
  const double perAngstrom = 1.0e4;

  std::vector<float> wall(8000, static_cast<float>(ceiling));
  applyBlockingSpheresToEnergy(wall, gridSize, box, spheres, perAngstrom, ceiling);
  for (const float value : wall) EXPECT_EQ(value, static_cast<float>(ceiling));

  // an attractive pocket is raised to the ramp inside the sphere and left alone outside it
  std::vector<float> pocket(8000, -500.0f);
  applyBlockingSpheresToEnergy(pocket, gridSize, box, spheres, perAngstrom, ceiling);
  auto at = [&](std::size_t ix, std::size_t iy, std::size_t iz) { return pocket[(iz * 20 + iy) * 20 + ix]; };
  EXPECT_NEAR(at(10, 10, 10), 5.0 * perAngstrom, 1.0);
  EXPECT_NEAR(at(13, 10, 10), 2.0 * perAngstrom, 1.0);
  EXPECT_EQ(at(17, 10, 10), -500.0f);
}

// The Ewald split refuses what it cannot split: a precision that is no fraction, a cutoff of nought; and a
// neutral structure has no background whatever the volume.
TEST(energy_bet_area, the_ewald_split_refuses_a_precision_or_cutoff_it_cannot_use)
{
  EXPECT_THROW(ewaldSplit(12.0, 1.0), std::invalid_argument);
  EXPECT_THROW(ewaldSplit(12.0, 0.0), std::invalid_argument);
  EXPECT_THROW(ewaldSplit(12.0, 2.0), std::invalid_argument);
  EXPECT_THROW(ewaldSplit(0.0, 1.0e-6), std::invalid_argument);
  EXPECT_NO_THROW(ewaldSplit(12.0, 1.0e-6));
  EXPECT_EQ(neutralisingBackground(0.0, 0.0, 0.0), 0.0);
}


// A site bound deeply enough has a C at the edge of the range of a double. The occupancy has a limit there,
// the one the form approaches as C grows, and that is what has to come back: 1/(1 - x) of a monolayer without
// a limit on the layers, and with one the finite sum the limit of the form is. Above C x = 1 the quotient is
// taken with C x divided out of it, and the two ways of writing it have to meet where the one hands over to
// the other.
TEST(energy_bet_area, a_c_constant_at_the_edge_of_the_range_of_a_double_leaves_the_limiting_occupancy)
{
  const double beyond = std::numeric_limits<double>::max();
  for (double x : {1.0e-6, 1.0e-3, 0.1, 0.5, 0.9})
  {
    for (double C : {1.0e300, 0.5 * beyond, beyond})
    {
      const double unlimited = finiteLayerBETOccupancy(x, C, 0.0);
      EXPECT_NEAR(unlimited, 1.0 / (1.0 - x), 1.0e-9 / (1.0 - x)) << "x = " << x << ", C = " << C;

      const double layers = 4.0;
      const double xN = std::pow(x, layers);
      const double limit = (1.0 - (layers + 1.0) * xN + layers * xN * x) / ((1.0 - x) * (1.0 - xN));
      EXPECT_NEAR(finiteLayerBETOccupancy(x, C, layers), limit, 1.0e-9 * limit) << "x = " << x << ", C = " << C;
    }
  }

  // either side of C x = 1, where the one form hands over to the other
  for (double layers : {0.0, 1.0, 3.5})
  {
    const double x = 0.25;
    const double below = finiteLayerBETOccupancy(x, 4.0 * (1.0 - 1.0e-12), layers);
    const double above = finiteLayerBETOccupancy(x, 4.0 * (1.0 + 1.0e-12), layers);
    EXPECT_NEAR(below, above, 1.0e-9) << "layers = " << layers;
  }
}

// A hierarchical material: micropores that are full by x = 1e-3 and a mesopore step beyond 0.30. The maximum of
// n(1-x) over the whole isotherm is the step, so the ceiling stood at 0.30 and the windows under it ran along the
// micropore plateau, where n(1-x) falls (Rouquerol's first criterion).
TEST(energy_bet_area, the_window_of_a_hierarchical_isotherm_stays_where_n_one_minus_x_rises)
{
  std::vector<IsothermPoint> isotherm;
  for (int i = 0; i < 120; ++i)
  {
    const double x = std::exp(std::log(1.0e-7) + (std::log(0.95) - std::log(1.0e-7)) * static_cast<double>(i) / 119.0);
    const double micropores = 20.0 * 1.0e5 * x / (1.0 + 1.0e5 * x);
    const double mesopores = 60.0 / (1.0 + std::exp(-(x - 0.5) / 0.03));
    isotherm.push_back(IsothermPoint{x, micropores + mesopores});
  }
  for (const WindowReading reading : {WindowReading::Points, WindowReading::Curve})
  {
    const BETSurfaceArea fit =
        BETSurfaceArea::fromIsotherm(isotherm, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume, reading);
    ASSERT_FALSE(fit.plateauReading);
    EXPECT_LT(fit.windowHigh, 0.05);
    EXPECT_NEAR(fit.monolayerCapacity, 20.0, 1.0);
    double highest = 0.0;
    for (const IsothermPoint& point : fit.isotherm)
    {
      if (point.relativePressure < fit.windowLow || point.relativePressure > fit.windowHigh) continue;
      const double rise = point.moleculesPerCell * (1.0 - point.relativePressure);
      EXPECT_GE(rise, highest * (1.0 - 1.0e-2)) << point.relativePressure;
      highest = std::max(highest, rise);
    }
  }
}

// A Type III isotherm (C = 1/2): x / (n (1 - x)) is a straight line that falls. It has a positive intercept and a
// positive "capacity", and was taken as a BET line with r² = 1; no window of it is one.
TEST(energy_bet_area, a_falling_line_is_not_a_bet_line)
{
  const double nMono = 10.0;
  const double C = 0.5;
  std::vector<IsothermPoint> isotherm;
  for (int i = 0; i < 60; ++i)
  {
    const double x = std::exp(std::log(1.0e-4) + (std::log(0.6) - std::log(1.0e-4)) * static_cast<double>(i) / 59.0);
    isotherm.push_back(IsothermPoint{x, nMono * C * x / ((1.0 - x) * (1.0 - x + C * x))});
  }
  const BETSurfaceArea fit =
      BETSurfaceArea::fromIsotherm(isotherm, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
  EXPECT_TRUE(fit.plateauReading);
  EXPECT_FALSE(fit.monolayerPressureConsistent);

  const BETSurfaceArea fixed = BETSurfaceArea::fromIsothermFixedWindow(isotherm, 100.0, 1000.0, 0.05, 0.30,
                                                                       nitrogenCrossSection, nitrogenLiquidVolume);
  EXPECT_EQ(fixed.monolayerCapacity, 0.0);
}

// Rouquerol's third and fourth criterion on a classical isotherm: the window holds the pressure at which the
// isotherm reaches the monolayer, which is 1 / (sqrt(C) + 1).
TEST(energy_bet_area, the_window_of_a_classical_isotherm_holds_the_monolayer_pressure)
{
  const double nMono = 10.0;
  const double C = 80.0;
  std::vector<IsothermPoint> isotherm;
  for (int i = 0; i < 80; ++i)
  {
    const double x = std::exp(std::log(1.0e-4) + (std::log(0.8) - std::log(1.0e-4)) * static_cast<double>(i) / 79.0);
    isotherm.push_back(IsothermPoint{x, nMono * C * x / ((1.0 - x) * (1.0 - x + C * x))});
  }
  const BETSurfaceArea fit =
      BETSurfaceArea::fromIsotherm(isotherm, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
  ASSERT_FALSE(fit.plateauReading);
  EXPECT_TRUE(fit.monolayerPressureConsistent);
  const double monolayerPressure = 1.0 / (std::sqrt(C) + 1.0);
  EXPECT_LE(fit.windowLow, monolayerPressure);
  EXPECT_GE(fit.windowHigh, monolayerPressure);
  EXPECT_NEAR(fit.monolayerCapacity, nMono, 1.0e-6 * nMono);
  EXPECT_NEAR(fit.cConstant, C, 1.0e-6 * C);
}

// Local short NJW Ar WHAM-CBMC run at 87.302 K, seed 712611. The saved
// loadings cover indices 126..329 of 400 log-spaced pressures from 1 Pa
// to P0. The step cuts through every sixfold interval near the maximum.
// The dilute tail is straighter still, but fails the monolayer checks.
TEST(energy_bet_area, njw_finds_the_short_post_step_window_despite_a_flat_peak)
{
  constexpr double loading[] = {
      4.4840131, 4.5705688, 4.6575393, 4.7449072, 4.8326557, 4.9207682, 5.0092276, 5.0980166, 5.1871169,
      5.2765094, 5.3661741, 5.4560901, 5.5462357, 5.6365888, 5.727127, 5.817828, 5.9086701, 5.9996326,
      6.0906963, 6.1818438, 6.2730601, 6.364333, 6.4556535, 6.547016, 6.6384188, 6.7298642, 6.8213587,
      6.9129129, 7.0045421, 7.0962654, 7.1881064, 7.2800926, 7.3722554, 7.4646295, 7.557253, 7.6501666,
      7.7434138, 7.8370397, 7.9310913, 8.0256167, 8.1206645, 8.2162837, 8.3125232, 8.4094312, 8.5070552,
      8.6054414, 8.7046349, 8.804679, 8.9056156, 9.0074851, 9.1103262, 9.2141767, 9.3190731, 9.4250517,
      9.5321482, 9.6403991, 9.7498416, 9.8605146, 9.972459, 10.085719, 10.20034, 10.316374, 10.433876,
      10.552904, 10.673521, 10.795795, 10.919798, 11.045604, 11.173291, 11.302939, 11.43463, 11.568447,
      11.704474, 11.842794, 11.983494, 12.126659, 12.272376, 12.420736, 12.571834, 12.725767, 12.882641,
      13.042566, 13.205661, 13.372046, 13.541845, 13.715181, 13.892168, 14.072913, 14.257502, 14.445996,
      14.638432, 14.834811, 15.035104, 15.239254, 15.447176, 15.658777, 15.873959, 16.092637, 16.314756,
      16.540299, 16.769302, 17.001858, 17.238119, 17.478289, 17.722614, 17.971366, 18.224824, 18.483252,
      18.746886, 19.015917, 19.290485, 19.570683, 19.856567, 20.148181, 20.445581, 20.748872, 21.058241,
      21.373988, 21.696548, 22.026511, 22.364616, 22.711749, 23.068914, 23.437202, 23.817744, 24.211663,
      24.620016, 25.043741, 25.483608, 25.940184, 26.413814, 26.904646, 27.412683, 27.937907, 28.480453,
      29.04087, 29.620435, 30.221534, 30.848035, 31.505567, 32.201544, 32.944659, 33.743619, 34.605142,
      35.532134, 36.524691, 37.589096, 38.762931, 40.165909, 42.071759, 44.904043, 48.86499, 53.290538,
      57.067608, 59.840338, 61.942004, 63.735198, 65.390493, 66.938033, 68.3534, 69.612486, 70.711232,
      71.663168, 72.489924, 73.213609, 73.853143, 74.423461, 74.936047, 75.39982, 75.821898, 76.208157,
      76.563569, 76.892415, 77.198399, 77.484729, 77.754162, 78.00905, 78.251384, 78.482826, 78.704752,
      78.918286, 79.124342, 79.323655, 79.516817, 79.704308, 79.886527, 80.063821, 80.236504, 80.404884,
      80.569277, 80.730021, 80.887486, 81.042082, 81.194262, 81.344518, 81.493383, 81.641426, 81.789238,
      81.93743, 82.086616, 82.237398, 82.390356, 82.546024, 82.704873,
  };
  constexpr double mass = 112.0 * (28.0855 + 2.0 * 15.999);
  constexpr double crossSection = 14.2;
  for (const double tilt : {0.0, 0.003, -0.003})
  {
    SCOPED_TRACE(tilt);
    std::vector<IsothermPoint> points;
    for (std::size_t i = 0; i < std::size(loading); ++i)
    {
      const double x = std::pow(101325.0, static_cast<double>(i + 126) / 399.0 - 1.0);
      points.push_back({x, loading[i] * (1.0 + tilt * std::tanh((x - 0.07) / 0.02))});
    }
    const auto fit = BETSurfaceArea::fromIsotherm(points, mass, 9059.4, crossSection, 47.5, WindowReading::Points,
                                                 false, 91.89);
    EXPECT_FALSE(fit.plateauReading);
    EXPECT_GT(fit.rSquared, 0.997);
    EXPECT_GT(fit.windowLow, 0.038);
    EXPECT_LT(fit.windowHigh, 0.08);
    EXPECT_GE(fit.windowHigh / fit.windowLow, 1.8);
    EXPECT_LT(fit.windowHigh / fit.windowLow, 2.0);
    // The negative tilt moves the maximum to 0.0701. Two more points on
    // the flat peak suffice to recover a consistent post-step window.
    EXPECT_TRUE(fit.monolayerPressureConsistent);
    // The line through that window gives 990 to 1003 m²/g with the tilt. The area is read at the monolayer point,
    // which the window contains: 985.4 to 985.9 m²/g.
    ASSERT_TRUE(fit.monolayerPoint);
    EXPECT_LE(fit.windowLow, fit.monolayerPoint->relativePressure);
    EXPECT_GE(fit.windowHigh, fit.monolayerPoint->relativePressure);
    EXPECT_NEAR(fit.gravimetricAreaOf(fit.monolayerPoint->windowCapacity), 996.0, 7.0);
    EXPECT_NEAR(fit.gravimetricArea, 985.65, 0.35);
    if (tilt < 0.0) EXPECT_DOUBLE_EQ(fit.windowHigh, points[309 - 126].relativePressure);
    if (tilt == 0.0)
    {
      EXPECT_DOUBLE_EQ(fit.windowLow, points[289 - 126].relativePressure);
      EXPECT_DOUBLE_EQ(fit.windowHigh, points[310 - 126].relativePressure);
      EXPECT_NEAR(fit.monolayerPoint->windowCConstant, 209.85, 0.02);
      EXPECT_NEAR(fit.rSquared, 0.99906451, 1.e-7);

      // Sample every fourth pressure with each possible grid offset.
      // The post-step window spans only seven samples on these grids.
      for (std::size_t offset = 0; offset < 4; ++offset)
      {
        SCOPED_TRACE(offset);
        std::vector<IsothermPoint> sparse;
        for (std::size_t i = offset; i < points.size(); i += 4) sparse.push_back(points[i]);
        const auto coarse = BETSurfaceArea::fromIsotherm(sparse, mass, 9059.4, crossSection, 47.5,
                                                         WindowReading::Points, false, 91.89);
        EXPECT_TRUE(coarse.monolayerPressureConsistent);
        EXPECT_GT(coarse.windowLow, 0.038);
        EXPECT_NEAR(coarse.gravimetricArea, fit.gravimetricArea, 0.025 * fit.gravimetricArea);
      }
    }
    const auto fixed = BETSurfaceArea::fromIsothermFixedWindow(points, mass, 9059.4, fit.windowLow, fit.windowHigh,
                                                               crossSection, 47.5, 91.89);
    EXPECT_NEAR(fixed.monolayerCapacity, fit.monolayerPoint->windowCapacity, 1.e-9);
  }
}

// Repeated observations belong to the same pressure. They must neither
// satisfy the minimum count nor be split at the boundaries of a refit.
TEST(energy_bet_area, sampled_window_requires_five_distinct_pressures_and_a_sufficient_span)
{
  for (std::size_t count : {4uz, 5uz})
    for (double ratio : {1.79, 1.81})
    {
      std::vector<IsothermPoint> points;
      for (std::size_t i = 0; i < count; ++i)
      {
        const double x = 0.075 * std::pow(ratio, static_cast<double>(i) / static_cast<double>(count - 1));
        points.push_back({x, 10.0 * 81.0 * x / ((1.0 - x) * (1.0 + 80.0 * x))});
      }
      points.push_back(points.back());
      std::ranges::reverse(points);
      const auto fit = BETSurfaceArea::fromIsotherm(points, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
      EXPECT_EQ(fit.monolayerPressureConsistent, count == 5 && ratio >= 1.8);
      EXPECT_NEAR(fit.monolayerCapacity, 10.0, 1.e-10);
    }
}

// Both pockets give exact BET lines. The second has fewer points, but
// wins when it spans a wider pressure ratio. Equal ratios favor the first.
// That decided the area: 10 or 40 molecules, by the last digit of a pressure. Both pockets hold a maximum of
// n (1 - x)² inside their window, and the larger one is the monolayer point in all four cases: the monolayer of the
// whole surface. The window that is reported is the one around it. (The choice among the windows still decides
// which line an isotherm without a monolayer point is estimated from.)
TEST(energy_bet_area, sampled_window_breaks_ties_by_pressure_ratio_then_distinct_count)
{
  for (const auto &[high, wider] : {std::pair{0.125, false}, std::pair{std::nextafter(0.125, 1.0), false},
                                   std::pair{0.125 * (1.0 + 2.e-12), true}, std::pair{0.15625, true}})
  {
    std::vector<IsothermPoint> points;
    const auto addLine = [&](double low, double upper, int count, double capacity, double c)
    {
      for (int i = 0; i < count; ++i)
      {
        const double x = std::lerp(low, upper, static_cast<double>(i) / (count - 1));
        points.push_back({x, capacity * c * x / ((1.0 - x) * (1.0 + (c - 1.0) * x))});
      }
    };
    addLine(0.015625, 0.03125, 7, 10.0, 1681.0);
    addLine(0.0625, high, 5, 40.0, 81.0);
    const auto fit = BETSurfaceArea::fromIsotherm(points, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
    EXPECT_TRUE(fit.monolayerPressureConsistent);
    ASSERT_TRUE(fit.monolayerPoint) << wider;
    EXPECT_NEAR(fit.monolayerPoint->relativePressure, 0.1, 1.e-9);
    EXPECT_NEAR(fit.monolayerCapacity, 40.0, 1.e-7);
    EXPECT_DOUBLE_EQ(fit.windowLow, 0.0625);
    EXPECT_DOUBLE_EQ(fit.windowHigh, high);
    EXPECT_NEAR(fit.monolayerPoint->windowCapacity, 40.0, 1.e-7);
  }
}

// Argon in MRT: a plateau over 1.7 decades and a short shoulder below the
// Rouquerol peak both give lines with 1 - R² below 1e-6. Sampling noise in the
// seventh decimal of R² chose between them, and moved the area by 5%.
TEST(energy_bet_area, sampled_window_takes_the_most_precise_of_equally_straight_lines)
{
  // The short line has the highest R² in every case. The wide one bends up to twice as much, or clearly more.
  for (const auto &[error, wide] : {std::pair{4.5e-4, true}, std::pair{5.e-4, true}, std::pair{8.e-4, false},
                                   std::pair{1.e-2, false}})
  {
    std::vector<IsothermPoint> points;
    const auto addLine = [&](double low, double upper, int count, double capacity, double c, double noise)
    {
      for (int i = 0; i < count; ++i)
      {
        const double x = low * std::pow(upper / low, static_cast<double>(i) / (count - 1));
        const double n = capacity * c * x / ((1.0 - x) * (1.0 + (c - 1.0) * x));
        points.push_back({x, n * (1.0 + (i % 2 ? noise : -noise))});
      }
    };
    addLine(5.e-5, 5.e-3, 40, 8.0, 125000.0, error);
    addLine(0.0235, 0.05, 12, 8.4, 1650.0, 1.2e-4);
    const auto fit = BETSurfaceArea::fromIsotherm(points, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
    EXPECT_TRUE(fit.monolayerPressureConsistent);
    // The area no longer follows that choice. n (1 - x)² is 0.6% larger on the shoulder than on the plateau, so the
    // monolayer point is on the shoulder whichever line the search prefers, and the window around it is reported.
    // (With 1% of scatter the largest value is a point of the plateau: no rule reads a monolayer to better than the
    // scatter of the loadings that it is read from.)
    ASSERT_TRUE(fit.monolayerPoint) << error << " " << wide;
    if (error < 5.e-3)
    {
      EXPECT_NEAR(fit.monolayerCapacity, 8.4, 0.03) << error;
      EXPECT_GT(fit.windowLow, 0.01);
      EXPECT_NEAR(fit.monolayerPoint->windowCapacity, 8.4, 0.02) << error;
    }
    else
    {
      EXPECT_GT(fit.monolayerCapacity, 8.0);
      EXPECT_LT(fit.monolayerCapacity, 8.45);
    }
  }
}

// The same two lines. Which of them the fit takes turns on the noise, but not which windows are valid.
TEST(energy_bet_area, the_valid_windows_contain_the_area_on_either_side_of_a_jump_of_the_fit)
{
  std::vector<double> fitted, means;
  for (const double error : {5.e-4, 8.e-4})
  {
    std::vector<IsothermPoint> points;
    const auto addLine = [&](double low, double upper, int count, double capacity, double c, double noise)
    {
      for (int i = 0; i < count; ++i)
      {
        const double x = low * std::pow(upper / low, static_cast<double>(i) / (count - 1));
        const double n = capacity * c * x / ((1.0 - x) * (1.0 + (c - 1.0) * x));
        points.push_back({x, n * (1.0 + (i % 2 ? noise : -noise))});
      }
    };
    addLine(5.e-5, 5.e-3, 40, 8.0, 125000.0, error);
    addLine(0.0235, 0.05, 12, 8.4, 1650.0, 1.2e-4);
    const auto fit = BETSurfaceArea::fromIsotherm(points, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
    ASSERT_TRUE(fit.validWindows);
    const auto &valid = *fit.validWindows;
    EXPECT_LE(valid.lowestCapacity, 8.0 + 1.e-3);
    EXPECT_GE(valid.highestCapacity, 8.4 - 1.e-3);
    ASSERT_TRUE(fit.monolayerPoint);
    EXPECT_LE(valid.lowestCapacity, fit.monolayerPoint->windowCapacity);
    EXPECT_GE(valid.highestCapacity, fit.monolayerPoint->windowCapacity);
    EXPECT_NEAR(fit.gravimetricAreaOf(fit.monolayerCapacity), fit.gravimetricArea, 1.e-9 * fit.gravimetricArea);
    fitted.push_back(fit.monolayerCapacity);
    means.push_back(valid.meanCapacity);
  }
  // The line that the search prefers jumps from the plateau (8.0) to the shoulder (8.4) between these two. The area
  // is read at the monolayer point, on the shoulder in both, and does not jump with it.
  EXPECT_NEAR(fitted[0], 8.4, 0.03);
  EXPECT_DOUBLE_EQ(fitted[1], fitted[0]);
  EXPECT_NEAR(means[0], means[1], 0.01);
}

// On an exact BET isotherm the choice is free. On two kinds of sites it is not, and then a densely tabulated part of
// the isotherm may not dominate the spread or its mean. The mean of all windows with equal weights moves by 0.13 of
// the spread here. (What remains is from the lines themselves, which are fitted to more points in the dense part.)
TEST(energy_bet_area, the_spread_of_the_valid_windows_belongs_to_the_isotherm_and_not_to_its_grid)
{
  const auto tabulate = [](bool dense, double second)
  {
    std::vector<IsothermPoint> points;
    for (int i = 0; i <= 600; ++i)
    {
      const double x = 1.e-4 * std::pow(3000.0, i / 600.0);
      if (i % 5 && !(dense && x > 0.02)) continue;
      points.push_back({x, 10.0 * finiteLayerBETOccupancy(x, 200.0, 0.0) +
                               second * finiteLayerBETOccupancy(x, 5.0, 0.0)});
    }
    return BETSurfaceArea::fromIsotherm(points, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
  };
  const auto exact = tabulate(false, 0.0);
  ASSERT_TRUE(exact.validWindows);
  EXPECT_GT(exact.validWindows->count, 10uz);
  EXPECT_NEAR(exact.validWindows->lowestCapacity, 10.0, 1.e-8);
  EXPECT_NEAR(exact.validWindows->highestCapacity, 10.0, 1.e-8);
  EXPECT_NEAR(exact.validWindows->meanCapacity, 10.0, 1.e-8);

  const auto coarse = tabulate(false, 3.0), dense = tabulate(true, 3.0);
  ASSERT_TRUE(coarse.validWindows && dense.validWindows);
  const auto &a = *coarse.validWindows;
  const auto &b = *dense.validWindows;
  EXPECT_GT(b.count, 5 * a.count);
  const double spread = a.highestCapacity - a.lowestCapacity;
  EXPECT_GT(spread, 0.02 * a.meanCapacity);
  EXPECT_NEAR(a.lowestCapacity, b.lowestCapacity, 0.15 * spread);
  EXPECT_NEAR(a.highestCapacity, b.highestCapacity, 0.15 * spread);
  EXPECT_NEAR(a.meanCapacity, b.meanCapacity, 0.08 * spread);
}

// A pressure given twice, as by two runs, is one pressure: the windows weigh what they did with each given once. The
// width in ln x of a pressure was taken from the points next in the list, half of it at the first point of a pressure
// and half at the last, and none at the first or the last pressure of the isotherm.
TEST(energy_bet_area, the_valid_windows_weigh_a_repeated_pressure_as_one)
{
  const auto tabulate = [](int repeats)
  {
    std::vector<IsothermPoint> points;
    for (int i = 0; i <= 600; ++i)
    {
      const double x = 1.e-4 * std::pow(3000.0, i / 600.0);
      if (i % 5 && !(x > 0.02)) continue;
      for (int repeat = 0; repeat < repeats; ++repeat)
        points.push_back({x, 10.0 * finiteLayerBETOccupancy(x, 200.0, 0.0) + 3.0 * finiteLayerBETOccupancy(x, 5.0, 0.0)});
    }
    return BETSurfaceArea::fromIsotherm(points, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
  };
  const auto once = tabulate(1), twice = tabulate(2);
  ASSERT_TRUE(once.validWindows && twice.validWindows);
  EXPECT_EQ(once.validWindows->count, twice.validWindows->count);
  EXPECT_NEAR(once.validWindows->lowestCapacity, twice.validWindows->lowestCapacity, 1.e-8);
  EXPECT_NEAR(once.validWindows->highestCapacity, twice.validWindows->highestCapacity, 1.e-8);
  EXPECT_NEAR(once.validWindows->meanCapacity, twice.validWindows->meanCapacity, 1.e-8);
}

// Replicas at one pressure are one thickness of the reference film, and no line runs through one thickness. The
// determinant of the raw sums is then the rounding of a difference of equal numbers and not zero: the t-plot was
// fitted all the same, with an external area of hundreds of m^2/g of either sign.
TEST(energy_bet_area, the_t_plot_is_not_fitted_to_replicas_at_one_pressure)
{
  for (const double x : {0.06, 0.09, 0.12, 0.15, 0.17})
  {
    std::vector<IsothermPoint> points;
    for (int i = 0; i < 20; ++i)
    {
      const double low = 1.e-6 * std::pow(5.e3, i / 19.0);
      points.push_back({low, 10.0 * finiteLayerBETOccupancy(low, 200.0, 0.0)});
    }
    for (const double noise : {-0.01, 0.0, 0.004, 0.01})
      points.push_back({x, 10.0 * finiteLayerBETOccupancy(x, 200.0, 0.0) * (1.0 + noise)});
    const auto fit = BETSurfaceArea::fromIsotherm(points, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
    EXPECT_EQ(fit.tPlotNumberOfPoints, 0uz) << "x = " << x;
    EXPECT_EQ(fit.tPlotExternalArea, 0.0) << "x = " << x;
  }
}

TEST(energy_bet_area, only_a_valid_search_reports_other_windows)
{
  // The pressures of 'a_cumulative_bet_drop_cannot_reenter_through_the_sparse_fallback'
  std::vector<IsothermPoint> points;
  for (const auto [x, y] : {std::pair{0.02, 0.0015}, {0.05, 0.0032}, {0.10, 0.006}, {0.15, 0.0056}, {0.20, 0.0052}})
    points.push_back({x, x / ((1.0 - x) * y)});
  const auto fit = BETSurfaceArea::fromIsotherm(points, 100.0, 1000.0, 14.2, 47.5);
  EXPECT_FALSE(fit.monolayerPressureConsistent);
  EXPECT_FALSE(fit.validWindows);
  EXPECT_FALSE(BETSurfaceArea::fromIsothermFixedWindow(points, 100.0, 1000.0, 0.02, 0.20, 14.2, 47.5).validWindows);
}

// ERS geometry. A ratio of 1.78 at the penultimate point becomes 1.845
// at the last one. A small change in the highest ordinate must not clip it.
TEST(energy_bet_area, a_flat_peak_admits_the_next_pressure_until_a_real_drop)
{
  for (const double change : {-0.011, -0.001, 0.001})
  {
    std::vector<IsothermPoint> points;
    for (int i = 0; i < 10; ++i)
    {
      const double x = 0.05404 * std::pow(0.09617 / 0.05404, i / 9.0);
      points.push_back({x, 40.0 * 136.0 * x / ((1.0 - x) * (1.0 + 135.0 * x))});
    }
    const double peak = points.back().moleculesPerCell * (1.0 - points.back().relativePressure);
    points.push_back({0.09970, peak * (1.0 + change) / (1.0 - 0.09970)});
    const auto fit = BETSurfaceArea::fromIsotherm(points, 100.0, 1000.0, 14.2, 47.5);
    EXPECT_EQ(fit.monolayerPressureConsistent, change >= -0.01);
    if (change >= -0.01)
    {
      EXPECT_DOUBLE_EQ(fit.windowHigh, 0.09970);
      EXPECT_NEAR(fit.monolayerCapacity, 40.0, 0.15);
      ASSERT_TRUE(fit.postWindow);
      EXPECT_EQ(fit.postWindow->points, 1uz);
      EXPECT_FALSE(fit.postWindow->slopeRatio);
    }
  }
}

TEST(energy_bet_area, homogeneous_and_finite_layer_fits_do_not_warn_about_partial_coverage)
{
  for (const double c : {15.0, 100.0})
    for (const double layers : {0.0, 2.0, 3.0})
    {
      SCOPED_TRACE(std::format("C={} layers={}", c, layers));
      std::vector<IsothermPoint> points;
      for (int i = 1; i <= 350; ++i)
      {
        const double x = static_cast<double>(i) / 1000.0;
        points.push_back({x, 10.0 * finiteLayerBETOccupancy(x, c, layers)});
      }
      const auto fit = BETSurfaceArea::fromIsotherm(points, 100.0, 1000.0, 14.2, 47.5);
      ASSERT_EQ(fit.betStatus(), "Valid");
      ASSERT_TRUE(fit.postWindow);
      EXPECT_FALSE(fit.postWindow->partialSurfaceWarning);
      EXPECT_LE(fit.postWindow->betExcess, 1.0 + 1.e-10);
      if (fit.postWindow->slopeRatio) EXPECT_GE(*fit.postWindow->slopeRatio, 1.0 - 1.e-10);
    }
}

TEST(energy_bet_area, capillary_step_ends_the_post_window_scan)
{
  std::vector<IsothermPoint> points;
  for (int i = 1; i <= 22; ++i)
  {
    const double x = static_cast<double>(i) / 100.0;
    points.push_back({x, 10.0 * finiteLayerBETOccupancy(x, 80.0, 0.0)});
  }
  points.push_back({0.24, 50.0});
  points.push_back({0.26, 52.0});
  const auto fit = BETSurfaceArea::fromIsotherm(points, 100.0, 1000.0, 14.2, 47.5);
  ASSERT_EQ(fit.betStatus(), "Valid");
  ASSERT_TRUE(fit.postWindow);
  EXPECT_EQ(fit.postWindow->points, 1uz);
  EXPECT_DOUBLE_EQ(fit.postWindow->lastPressure, 0.22);
  EXPECT_FALSE(fit.postWindow->slopeRatio);
  EXPECT_FALSE(fit.postWindow->partialSurfaceWarning);
}

TEST(energy_bet_area, two_affinities_can_leave_no_post_window_span)
{
  // A mixture can remain nearly linear right up to the search cap.
  // Absence of a warning does not establish a homogeneous surface.
  for (bool logarithmic : {false, true})
  {
    std::vector<IsothermPoint> points;
    for (int i = 0; i < 200; ++i)
    {
      const double x = logarithmic ? 0.001 * std::pow(300.0, i / 199.0) : (i + 1) * 0.0015;
      points.push_back({x, finiteLayerBETOccupancy(x, 50.0, 0.0) + finiteLayerBETOccupancy(x, 3.0, 0.0)});
    }
    const auto fit = BETSurfaceArea::fromIsotherm(points, 100.0, 1000.0, 14.2, 47.5);
    ASSERT_EQ(fit.betStatus(), "Valid");
    ASSERT_TRUE(fit.postWindow);
    EXPECT_GT(fit.windowHigh, 0.28);
    EXPECT_FALSE(fit.postWindow->slopeRatio);
    EXPECT_FALSE(fit.postWindow->partialSurfaceWarning);
  }
}

TEST(energy_bet_area, a_cumulative_bet_drop_cannot_reenter_through_the_sparse_fallback)
{
  // Both individual drops are below 10%, but together they exceed it.
  std::vector<IsothermPoint> points;
  for (const auto [x, y] : {std::pair{0.02, 0.0015}, {0.05, 0.0032}, {0.10, 0.006}, {0.15, 0.0056}, {0.20, 0.0052}})
    points.push_back({x, x / ((1.0 - x) * y)});
  const auto fit = BETSurfaceArea::fromIsotherm(points, 100.0, 1000.0, 14.2, 47.5);
  EXPECT_EQ(fit.betStatus(), "CondensationLimited");
  EXPECT_FALSE(fit.postWindow);
  EXPECT_TRUE(fit.plateauReading);
  EXPECT_FALSE(fit.monolayerPressureConsistent);
  // A fixed-window refit checks the line's physical parameters only.
  const auto refit = BETSurfaceArea::fromIsothermFixedWindow(points, 100.0, 1000.0, 0.02, 0.20, 14.2, 47.5);
  EXPECT_GT(refit.gravimetricArea, 0.0);
}

TEST(energy_bet_area, a_valid_window_after_a_filling_step_takes_priority)
{
  std::vector<IsothermPoint> points{{0.001, 0.01}, {0.002, 0.02}};
  for (double x : {0.06, 0.08, 0.10, 0.12, 0.14})
    points.push_back({x, 810.0 * x / ((1.0 - x) * (1.0 + 80.0 * x))});
  const auto fit = BETSurfaceArea::fromIsotherm(points, 100.0, 1000.0, 14.2, 47.5);
  EXPECT_EQ(fit.betStatus(), "Valid");
  EXPECT_DOUBLE_EQ(fit.windowLow, 0.06);
  EXPECT_NEAR(fit.monolayerCapacity, 10.0, 1.e-10);
}

TEST(energy_bet_area, a_curved_window_can_pass_the_pressure_check_but_is_only_an_estimate)
{
  std::vector<IsothermPoint> points;
  for (int i = 0; i <= 4; ++i)
  {
    const double t = i / 4.0;
    const double x = 0.03 * std::pow(0.10 / 0.03, t);
    points.push_back({x, 140.0 * (1.0 - 0.24 * std::pow(1.0 - t, 8)) / (1.0 - x)});
  }
  const auto fit = BETSurfaceArea::fromIsotherm(points, 100.0, 1000.0, 14.2, 47.5);
  EXPECT_FALSE(fit.plateauReading);
  EXPECT_EQ(fit.betStatus(), "Inconsistent");
  EXPECT_NEAR(fit.rSquared, 0.98476, 0.00001);
  EXPECT_GT(fit.monolayerCapacity, points[3].moleculesPerCell);
  EXPECT_LT(fit.monolayerCapacity, points[4].moleculesPerCell);
  EXPECT_NEAR(1.0 / (1.0 + std::sqrt(fit.cConstant)), 0.08842, 0.2 * 0.08842);
  EXPECT_FALSE(fit.monolayerPressureConsistent);
}

// Two pockets with no fully consistent window. Both contain their fitted
// capacities. The dilute one has the straighter line but misses the observed
// monolayer pressure by over 300%, compared with about 20% for the second pocket.
TEST(energy_bet_area, the_fallback_penalizes_a_dilute_pockets_pressure_mismatch)
{
  std::vector<IsothermPoint> points;
  const auto addPocket = [&](double low, double high, double scale, double rise, double step)
  {
    for (int i : {0, 3, 8, 9, 10})
    {
      const double t = i / 10.0;
      const double x = low * std::pow(high / low, t);
      const double g = scale * (1.0 - rise * (1.0 - t) + step * std::max(0.0, (i - 8) / 2.0));
      points.push_back({x, g / (1.0 - x)});
    }
  };
  addPocket(0.0001, 0.0012, 15.0, 0.05, 0.07);
  points.push_back({0.02, 16.10});
  addPocket(0.03, 0.10, 115.0, 0.15, 0.15);
  points.push_back({0.25, 158.0});
  const auto fit = BETSurfaceArea::fromIsotherm(points, 100.0, 1000.0, 14.2, 47.5);
  EXPECT_FALSE(fit.plateauReading);
  EXPECT_FALSE(fit.monolayerPressureConsistent);
  EXPECT_DOUBLE_EQ(fit.windowLow, 0.03);
  EXPECT_DOUBLE_EQ(fit.windowHigh, 0.10);
  EXPECT_NEAR(fit.monolayerCapacity, 145.97, 0.01);
}

// The window of a curve is one of the pressures the curve has points at. A window asked for from below the first of
// them was fitted from that point on and written down from where it was asked for.
TEST(energy_bet_area, a_window_does_not_start_below_the_first_point)
{
  constexpr double capacity = 10.0, c = 100.0;
  const auto loading = [](double x) { return capacity * c * x / ((1.0 - x) * (1.0 + (c - 1.0) * x)); };
  std::vector<IsothermPoint> points;
  for (double x = 0.02; x < 0.9; x *= 1.05) points.push_back({.relativePressure = x, .moleculesPerCell = loading(x)});

  for (const WindowReading reading : {WindowReading::Curve, WindowReading::Model})
  {
    const BETSurfaceArea bet = BETSurfaceArea::fromIsotherm(points, 1000.0, 1000.0, 16.2, 57.7, reading, false);
    ASSERT_GT(bet.monolayerCapacity, 0.0);
    EXPECT_GE(bet.windowLow, points.front().relativePressure);
    EXPECT_LE(bet.windowHigh, points.back().relativePressure);
    EXPECT_LT(bet.windowLow, bet.windowHigh);
    EXPECT_NEAR(bet.monolayerCapacity, capacity, 0.02 * capacity);
    EXPECT_NEAR(bet.cConstant, c, 0.1 * c);
  }
}

// Two points make one chord, and the places the line is fitted at are all on it: any two points were a BET line
// of thirty-two places, whatever the isotherm did between them.
TEST(energy_bet_area, a_window_with_two_points_of_the_curve_is_no_fit)
{
  const std::vector<IsothermPoint> points{{.relativePressure = 0.05, .moleculesPerCell = 6.0},
                                          {.relativePressure = 0.25, .moleculesPerCell = 9.0},
                                          {.relativePressure = 0.90, .moleculesPerCell = 12.0}};
  const BETSurfaceArea bet =
      BETSurfaceArea::fromIsotherm(points, 1000.0, 1000.0, 16.2, 57.7, WindowReading::Curve, false);
  EXPECT_TRUE(bet.plateauReading);
  EXPECT_FALSE(bet.monolayerPressureConsistent);
}


// An isotherm given with its origin, the point of no pressure and no loading. It is no point of the BET plot and no
// neighbour in ln x: the fit, the windows and the reading of a Type I isotherm are those of the isotherm without
// it. Taken as the neighbour below, it left the lowest pressure a width of zero in ln x (and every window that
// begins there a weight of zero), and as the lowest point of a Type I isotherm it gave a C of zero.
TEST(energy_bet_area, the_origin_of_an_isotherm_is_no_point_of_it)
{
  {
    const double nMono = 10.0;
    const double C = 80.0;
    std::vector<IsothermPoint> isotherm;
    for (int i = 0; i < 80; ++i)
    {
      const double x = std::exp(std::log(1.0e-4) + (std::log(0.8) - std::log(1.0e-4)) * static_cast<double>(i) / 79.0);
      isotherm.push_back(IsothermPoint{x, nMono * C * x / ((1.0 - x) * (1.0 - x + C * x))});
    }
    std::vector<IsothermPoint> withOrigin{IsothermPoint{0.0, 0.0}};
    withOrigin.insert(withOrigin.end(), isotherm.begin(), isotherm.end());

    const BETSurfaceArea without =
        BETSurfaceArea::fromIsotherm(isotherm, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
    const BETSurfaceArea with =
        BETSurfaceArea::fromIsotherm(withOrigin, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
    ASSERT_FALSE(with.plateauReading);
    EXPECT_NEAR(with.monolayerCapacity, without.monolayerCapacity, 1.0e-9 * without.monolayerCapacity);
    EXPECT_NEAR(with.cConstant, without.cConstant, 1.0e-9 * without.cConstant);
    EXPECT_EQ(with.windowLow, without.windowLow);
    EXPECT_EQ(with.windowHigh, without.windowHigh);
    ASSERT_TRUE(without.validWindows.has_value());
    ASSERT_TRUE(with.validWindows.has_value());
    EXPECT_EQ(with.validWindows->count, without.validWindows->count);
    EXPECT_NEAR(with.validWindows->meanCapacity, without.validWindows->meanCapacity,
                1.0e-9 * without.validWindows->meanCapacity);
  }
  {
    // a Type I isotherm: the pore fills within a decade and is flat from there (a Langmuir step far below the
    // window), which is read off its plateau and its Henry slope
    std::vector<IsothermPoint> isotherm;
    for (int i = 0; i < 60; ++i)
    {
      const double x = std::exp(std::log(1.0e-9) + (std::log(0.9) - std::log(1.0e-9)) * static_cast<double>(i) / 59.0);
      isotherm.push_back(IsothermPoint{x, 9.0 * 1.0e7 * x / (1.0 + 1.0e7 * x)});
    }
    std::vector<IsothermPoint> withOrigin{IsothermPoint{0.0, 0.0}};
    withOrigin.insert(withOrigin.end(), isotherm.begin(), isotherm.end());

    const BETSurfaceArea without =
        BETSurfaceArea::fromIsotherm(isotherm, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
    const BETSurfaceArea with =
        BETSurfaceArea::fromIsotherm(withOrigin, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
    EXPECT_EQ(with.plateauReading, without.plateauReading);
    EXPECT_GT(without.cConstant, 0.0);
    EXPECT_NEAR(with.cConstant, without.cConstant, 1.0e-9 * without.cConstant);
    EXPECT_NEAR(with.monolayerCapacity, without.monolayerCapacity, 1.0e-9 * without.monolayerCapacity);
  }
}


// A sparse isotherm that resolves a line but no full window is fitted from its lowest pressure, which is the lowest
// pressure above zero where the isotherm is given with its origin: the window was reported as beginning at zero.
TEST(energy_bet_area, the_window_of_a_sparse_isotherm_does_not_begin_at_the_origin)
{
  const double nMono = 10.0;
  const double C = 80.0;
  std::vector<IsothermPoint> isotherm;
  for (const double x : {0.06, 0.12, 0.2, 0.28})
  {
    isotherm.push_back(IsothermPoint{x, nMono * C * x / ((1.0 - x) * (1.0 - x + C * x))});
  }
  std::vector<IsothermPoint> withOrigin{IsothermPoint{0.0, 0.0}};
  withOrigin.insert(withOrigin.end(), isotherm.begin(), isotherm.end());

  const BETSurfaceArea without =
      BETSurfaceArea::fromIsotherm(isotherm, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
  const BETSurfaceArea with =
      BETSurfaceArea::fromIsotherm(withOrigin, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
  EXPECT_GT(with.windowLow, 0.0);
  EXPECT_EQ(with.windowLow, without.windowLow);
  EXPECT_EQ(with.windowHigh, without.windowHigh);
  EXPECT_NEAR(with.monolayerCapacity, without.monolayerCapacity, 1.0e-9 * std::max(1.0, without.monolayerCapacity));
}

namespace
{
double classicalLoading(double x, double capacity, double c)
{
  return capacity * c * x / ((1.0 - x) * (1.0 + (c - 1.0) * x));
}

BETSurfaceArea readOffPoints(const std::vector<IsothermPoint> &points)
{
  return BETSurfaceArea::fromIsotherm(points, 100.0, 1000.0, nitrogenCrossSection, nitrogenLiquidVolume);
}
}  // namespace

// The capacity of an isotherm that is read off its points is its loading where n (1 - x)² is largest. For a BET
// isotherm that is its monolayer, at the pressure 1 / (sqrt(C) + 1), whatever C is and however few pressures there
// are: between them the isotherm is read in the coordinates of BET.
TEST(energy_bet_area, the_monolayer_point_of_a_bet_isotherm_holds_its_monolayer)
{
  for (const double c : {12.0, 80.0, 1500.0, 60000.0})
  {
    for (const int perDecade : {5, 10, 25})
    {
      std::vector<IsothermPoint> points;
      for (int i = 0;; ++i)
      {
        const double x = 1.e-6 * std::pow(10.0, static_cast<double>(i) / perDecade);
        if (x > 0.5) break;
        points.push_back({x, classicalLoading(x, 7.0, c)});
      }
      const auto fit = readOffPoints(points);
      ASSERT_TRUE(fit.monolayerPoint) << "C = " << c << ", " << perDecade << " pressures per decade";
      const auto &point = *fit.monolayerPoint;
      EXPECT_EQ(fit.betStatus(), "Valid");
      EXPECT_TRUE(fit.monolayerPressureConsistent);
      EXPECT_FALSE(fit.monolayerPointMissing);
      const double pressure = 1.0 / (std::sqrt(c) + 1.0);
      EXPECT_NEAR(point.relativePressure, pressure, 1.e-8 * pressure);
      EXPECT_NEAR(fit.monolayerCapacity, 7.0, 1.e-8);
      EXPECT_NEAR(fit.cConstant, c, 1.e-7 * c);
      EXPECT_NEAR(fit.gravimetricArea, fit.gravimetricAreaOf(7.0), 1.e-8 * fit.gravimetricArea);
      // The window that is reported is one that contains the point, and its line gives the same monolayer here.
      EXPECT_GT(point.windows, 0uz);
      EXPECT_LE(fit.windowLow, point.relativePressure);
      EXPECT_GE(fit.windowHigh, point.relativePressure);
      EXPECT_NEAR(point.windowCapacity, 7.0, 1.e-7);
      EXPECT_NEAR(point.windowCConstant, c, 1.e-5 * c);
    }
  }
}

// On two kinds of sites no line is the isotherm, and the capacity of a line follows its window: by more than 2% over
// the windows that pass here. The monolayer point is a property of the isotherm. It is the maximum of the function
// itself, to 1 in 10,000 on either grid, and it does not move when the pressures above 0.02 are tabulated five times
// as densely.
TEST(energy_bet_area, the_monolayer_point_follows_neither_the_window_nor_the_grid)
{
  const auto loading = [](double x) { return classicalLoading(x, 10.0, 200.0) + classicalLoading(x, 3.0, 5.0); };
  const auto tabulate = [&](bool dense)
  {
    std::vector<IsothermPoint> points;
    for (int i = 0; i <= 600; ++i)
    {
      const double x = 1.e-4 * std::pow(3000.0, i / 600.0);
      if (i % 5 && !(dense && x > 0.02)) continue;
      points.push_back({x, loading(x)});
    }
    return readOffPoints(points);
  };
  // The maximum of n (1 - x)² by a search in three parts.
  double low = 1.e-3, high = 0.3;
  const auto product = [&](double x) { return loading(x) * (1.0 - x) * (1.0 - x); };
  for (int step = 0; step < 200; ++step)
  {
    const double first = low + (high - low) / 3.0, second = high - (high - low) / 3.0;
    (product(first) < product(second) ? low : high) = product(first) < product(second) ? first : second;
  }
  const double pressure = 0.5 * (low + high);
  const double capacity = loading(pressure);
  ASSERT_GT(pressure, 0.02);
  ASSERT_LT(pressure, 0.25);

  const auto coarse = tabulate(false), dense = tabulate(true);
  ASSERT_TRUE(coarse.monolayerPoint && dense.monolayerPoint);
  EXPECT_EQ(coarse.betStatus(), "Valid");
  EXPECT_EQ(dense.betStatus(), "Valid");
  EXPECT_NEAR(coarse.monolayerCapacity, capacity, 1.e-4 * capacity);
  EXPECT_NEAR(dense.monolayerCapacity, capacity, 1.e-4 * capacity);
  EXPECT_NEAR(coarse.monolayerPoint->relativePressure, pressure, 2.e-3 * pressure);
  EXPECT_NEAR(dense.monolayerPoint->relativePressure, pressure, 2.e-3 * pressure);
  EXPECT_GT(dense.monolayerPoint->windows, coarse.monolayerPoint->windows);
  ASSERT_TRUE(coarse.validWindows);
  EXPECT_GT(coarse.validWindows->highestCapacity - coarse.validWindows->lowestCapacity, 0.02 * capacity);
}

// Pores that fill while the monolayer on their walls completes. Lines through the pressures below the filling pass
// all four criteria, and the isotherm holds no monolayer there: n (1 - x)² rises all the way into the filling, and it
// turns after it, where no line is a BET line. The area of such a window is an estimate and says so. (IRMOF-16 with
// argon at 87 K: 3580 m²/g from a window below the filling of the pores.)
TEST(energy_bet_area, pores_that_fill_before_the_monolayer_leave_no_monolayer_point)
{
  std::vector<IsothermPoint> points;
  for (int i = 0; i <= 160; ++i)
  {
    const double x = 1.e-5 * std::pow(0.4e5, i / 160.0);
    points.push_back({x, classicalLoading(x, 10.0, 100.0) + 100.0 / (1.0 + std::pow(0.15 / x, 12.0))});
  }
  const auto fit = readOffPoints(points);
  ASSERT_TRUE(fit.validWindows);
  EXPECT_GT(fit.validWindows->count, 0uz);
  EXPECT_FALSE(fit.monolayerPoint);
  EXPECT_TRUE(fit.monolayerPointMissing);
  EXPECT_FALSE(fit.monolayerPressureConsistent);
  EXPECT_EQ(fit.betStatus(), "NoMonolayerPoint");
  // The line through the window that was chosen stays as the estimate.
  EXPECT_NEAR(fit.monolayerCapacity, 10.0, 1.0);
  EXPECT_LT(fit.windowHigh, 0.15);
  EXPECT_GT(fit.gravimetricArea, 0.0);

  // Without the filling the same sites have their monolayer point.
  for (std::size_t i = 0; i < points.size(); ++i)
    points[i].moleculesPerCell = classicalLoading(points[i].relativePressure, 10.0, 100.0);
  const auto open = readOffPoints(points);
  ASSERT_TRUE(open.monolayerPoint);
  EXPECT_EQ(open.betStatus(), "Valid");
  EXPECT_NEAR(open.monolayerCapacity, 10.0, 1.e-7);
}

// A monolayer that completes long before the pores fill is read where it completes, as on a mesoporous solid with
// capillary condensation in the BET range. n (1 - x)² is larger after the filling, and no window contains that
// maximum: of the maxima the largest one inside a window that passes is the point.
TEST(energy_bet_area, a_monolayer_that_completes_before_the_pores_fill_is_read_below_the_filling)
{
  std::vector<IsothermPoint> points;
  for (int i = 0; i <= 160; ++i)
  {
    const double x = 1.e-5 * std::pow(0.4e5, i / 160.0);
    points.push_back({x, classicalLoading(x, 10.0, 3.0e4) + 100.0 / (1.0 + std::pow(0.15 / x, 12.0))});
  }
  const auto fit = readOffPoints(points);
  ASSERT_TRUE(fit.monolayerPoint);
  EXPECT_EQ(fit.betStatus(), "Valid");
  EXPECT_NEAR(fit.monolayerPoint->relativePressure, 1.0 / (std::sqrt(3.0e4) + 1.0), 1.e-5);
  EXPECT_NEAR(fit.monolayerCapacity, 10.0, 1.e-3);
  EXPECT_LT(fit.monolayerPoint->searchHigh, 0.15);
  // (the product after the filling is seven times that at the point)
  double largest = 0.0;
  for (const auto &point : points)
    largest = std::max(largest, point.moleculesPerCell * std::pow(1.0 - point.relativePressure, 2));
  EXPECT_GT(largest, 6.5 * fit.monolayerCapacity);
  EXPECT_LT(largest, 7.5 * fit.monolayerCapacity);
}

// A monolayer that completes beyond the BET range (C below 5.4) is not read: no window reaches beyond 0.30.
TEST(energy_bet_area, a_monolayer_beyond_the_bet_range_is_no_monolayer_point)
{
  std::vector<IsothermPoint> points;
  for (int i = 0; i <= 100; ++i)
  {
    const double x = 1.e-4 * std::pow(0.6e4, i / 100.0);
    points.push_back({x, classicalLoading(x, 10.0, 3.0)});
  }
  const auto fit = readOffPoints(points);
  EXPECT_FALSE(fit.monolayerPoint);
  EXPECT_FALSE(fit.monolayerPressureConsistent);
  EXPECT_NE(fit.betStatus(), "Valid");
}

// The points of an isotherm from separate simulations scatter. Where the isotherm is nearly flat that makes a maximum
// of n (1 - x)² at every other pressure, from 3% below the monolayer on in this isotherm. The largest value in the
// range is taken, and not the first maximum on the way up.
TEST(energy_bet_area, scatter_does_not_move_the_monolayer_point_to_an_earlier_maximum)
{
  const double c = 20000.0;
  std::vector<IsothermPoint> points;
  for (int i = 0; i <= 150; ++i)
  {
    const double x = 1.e-5 * std::pow(3.0e4, i / 150.0);
    points.push_back({x, classicalLoading(x, 9.0, c) * (1.0 + (i % 2 ? 1.e-3 : -1.e-3))});
  }
  // (the first maximum on the way up, for comparison)
  double first = 0.0;
  for (std::size_t i = 1; i + 1 < points.size() && first == 0.0; ++i)
  {
    const auto product = [&](std::size_t k)
    { return points[k].moleculesPerCell * std::pow(1.0 - points[k].relativePressure, 2); };
    if (product(i) > product(i - 1) && product(i) >= product(i + 1)) first = points[i].moleculesPerCell;
  }
  ASSERT_GT(first, 0.0);
  EXPECT_LT(first, 0.975 * 9.0);

  const auto fit = readOffPoints(points);
  ASSERT_TRUE(fit.monolayerPoint);
  EXPECT_NEAR(fit.monolayerCapacity, 9.0, 0.012 * 9.0);
}

// Maxima are compared by the product that was measured, not by that of the curve through three points. Here the
// isotherm is that of BET (n_m = 10, C = 81, monolayer at P/P0 = 0.1) up to 0.14, and beyond it rises 2.5% above it
// and falls back. That makes a second maximum at 0.16, where the measured product (8.086) is below that of the
// monolayer (8.1), and where the curve through the three kinked points reaches 8.12 at a capacity of 11.3.
TEST(energy_bet_area, the_curve_through_three_points_does_not_choose_between_maxima)
{
  std::vector<IsothermPoint> points;
  for (double x : {0.06, 0.08, 0.10, 0.12, 0.14}) points.push_back({x, classicalLoading(x, 10.0, 81.0)});
  points.push_back({0.16, 1.025 * classicalLoading(0.16, 10.0, 81.0)});
  points.push_back({0.18, 0.99 * classicalLoading(0.18, 10.0, 81.0)});
  points.push_back({0.20, 1.08 * classicalLoading(0.20, 10.0, 81.0)});
  points.push_back({0.22, 1.16 * classicalLoading(0.22, 10.0, 81.0)});

  const auto kinked = BETSurfaceArea::monolayerPointThrough(points[4], points[5], points[6]);
  ASSERT_TRUE(kinked);
  EXPECT_GT(kinked->capacity * std::pow(1.0 - kinked->relativePressure, 2), 8.1);

  const auto fit = readOffPoints(points);
  ASSERT_TRUE(fit.monolayerPoint);
  EXPECT_NEAR(fit.monolayerPoint->relativePressure, 0.1, 1.e-9);
  EXPECT_NEAR(fit.monolayerCapacity, 10.0, 1.e-8);
  EXPECT_NEAR(fit.cConstant, 81.0, 1.e-5);

  // The same choice where the point of another isotherm is looked for.
  const auto index = BETSurfaceArea::monolayerPointIndex(points, 0.06, 0.22);
  ASSERT_TRUE(index);
  EXPECT_EQ(*index, 2uz);
}

// The point of another isotherm is found without a search for windows: a loading that is 2% higher everywhere has
// its point at the same pressure, with 2% more in it. An isotherm without a maximum of n (1 - x)² gives no area.
TEST(energy_bet_area, the_monolayer_point_is_found_again_without_a_search_for_windows)
{
  const auto loading = [](double x) { return classicalLoading(x, 10.0, 200.0) + classicalLoading(x, 3.0, 5.0); };
  std::vector<IsothermPoint> points;
  for (int i = 0; i <= 120; ++i)
  {
    const double x = 1.e-4 * std::pow(3000.0, i / 120.0);
    points.push_back({x, loading(x)});
  }
  const auto full = readOffPoints(points);
  ASSERT_TRUE(full.monolayerPoint);
  const auto again = BETSurfaceArea::fromIsothermMonolayerPoint(points, 100.0, 1000.0, *full.monolayerPoint,
                                                                nitrogenCrossSection, nitrogenLiquidVolume);
  ASSERT_TRUE(again.monolayerPoint);
  EXPECT_FALSE(again.validWindows);
  EXPECT_DOUBLE_EQ(again.monolayerPoint->relativePressure, full.monolayerPoint->relativePressure);
  EXPECT_DOUBLE_EQ(again.monolayerCapacity, full.monolayerCapacity);
  EXPECT_DOUBLE_EQ(again.gravimetricArea, full.gravimetricArea);
  EXPECT_DOUBLE_EQ(again.volumetricArea, full.volumetricArea);
  EXPECT_DOUBLE_EQ(again.cConstant, full.cConstant);

  auto higher = points;
  for (auto &point : higher) point.moleculesPerCell *= 1.02;
  const auto shifted = BETSurfaceArea::fromIsothermMonolayerPoint(higher, 100.0, 1000.0, *full.monolayerPoint,
                                                                  nitrogenCrossSection, nitrogenLiquidVolume);
  ASSERT_TRUE(shifted.monolayerPoint);
  EXPECT_NEAR(shifted.monolayerPoint->relativePressure, full.monolayerPoint->relativePressure,
              1.e-12 * full.monolayerPoint->relativePressure);
  EXPECT_NEAR(shifted.gravimetricArea, 1.02 * full.gravimetricArea, 1.e-12 * full.gravimetricArea);

  // Henry's law: n (1 - x)² rises up to 1/3, beyond the pressures of the windows.
  std::vector<IsothermPoint> linear;
  for (int i = 1; i <= 50; ++i) linear.push_back({0.01 * i, 0.4 * i});
  const auto none = BETSurfaceArea::fromIsothermMonolayerPoint(linear, 100.0, 1000.0, *full.monolayerPoint,
                                                               nitrogenCrossSection, nitrogenLiquidVolume);
  EXPECT_FALSE(none.monolayerPoint);
  EXPECT_EQ(none.monolayerCapacity, 0.0);
  EXPECT_EQ(none.gravimetricArea, 0.0);
}

// Between three pressures the point is that of the BET line through them, when they lie on one, and the middle
// pressure itself when the three loadings give no such point.
TEST(energy_bet_area, the_monolayer_point_between_three_pressures)
{
  const double c = 50.0, pressure = 1.0 / (std::sqrt(c) + 1.0);
  const auto at = [&](double x) { return IsothermPoint{x, classicalLoading(x, 4.0, c)}; };
  for (const auto &[low, middle, high] : {std::array{0.6, 1.0, 1.9}, std::array{0.3, 0.95, 1.05}})
  {
    const auto point =
        BETSurfaceArea::monolayerPointThrough(at(low * pressure), at(middle * pressure), at(high * pressure));
    ASSERT_TRUE(point);
    EXPECT_NEAR(point->relativePressure, pressure, 1.e-10);
    EXPECT_NEAR(point->capacity, 4.0, 1.e-9);
    EXPECT_NEAR(point->weights[0] + point->weights[1] + point->weights[2], 1.0, 1.e-10);
  }

  // The weights are the derivatives of the logarithm of the capacity to the logarithms of the loadings, the shift of
  // the point included. Here the three loadings lie on no BET line.
  const std::array<IsothermPoint, 3> three{IsothermPoint{0.08, 3.80}, IsothermPoint{0.11, 4.05},
                                           IsothermPoint{0.16, 4.38}};
  const auto reference = BETSurfaceArea::monolayerPointThrough(three[0], three[1], three[2]);
  ASSERT_TRUE(reference);
  ASSERT_GT(reference->relativePressure, 0.08);
  ASSERT_LT(reference->relativePressure, 0.16);
  ASSERT_NE(reference->relativePressure, 0.11);
  EXPECT_NEAR(reference->weights[0] + reference->weights[1] + reference->weights[2], 1.0, 1.e-10);
  for (std::size_t j = 0; j < 3; ++j)
  {
    constexpr double step = 1.e-5;
    auto higher = three, lower = three;
    higher[j].moleculesPerCell *= std::exp(step);
    lower[j].moleculesPerCell *= std::exp(-step);
    const auto up = BETSurfaceArea::monolayerPointThrough(higher[0], higher[1], higher[2]);
    const auto down = BETSurfaceArea::monolayerPointThrough(lower[0], lower[1], lower[2]);
    ASSERT_TRUE(up && down);
    EXPECT_NE(up->relativePressure, down->relativePressure);
    // (the capacity bends with a loading: the difference quotient is good to 1e-6)
    EXPECT_NEAR(reference->weights[j], std::log(up->capacity / down->capacity) / (2.0 * step), 5.e-6) << j;
  }
  // The same loading at three pressures: the BET transform bends upwards and its parabola has no BET point between
  // them, so the middle pressure is the point.
  const auto flat = BETSurfaceArea::monolayerPointThrough({0.05, 4.0}, {0.10, 4.0}, {0.15, 4.0});
  ASSERT_TRUE(flat);
  EXPECT_DOUBLE_EQ(flat->relativePressure, 0.10);
  EXPECT_DOUBLE_EQ(flat->capacity, 4.0);
  EXPECT_EQ(flat->weights, (std::array{0.0, 1.0, 0.0}));
  // Pressures out of order give nothing.
  EXPECT_FALSE(BETSurfaceArea::monolayerPointThrough(at(0.2), at(0.1), at(0.3)));
}

// The lattice gas with neighbours is the solution of its equations, found by damped iteration from the empty and
// from the full lattice. The iteration stopped where the largest change of an occupancy was below 1e-10 as a
// number: at the pressures where every occupancy is below that it stopped after its first step, at four tenths of
// the occupancy. In that range the sites do not feel each other and the isotherm is that of the sites alone.
TEST(energy_bet_area, the_lattice_gas_with_neighbours_has_the_henry_limit_of_its_sites)
{
  const double kT = 1.0;
  const double qL = 1.0;
  // exp((-q_L - U) / kT) = exp(-38) and exp(-34): occupancies of 1e-17 to 1e-12 over the pressure range
  const std::array<LatticeSite, 3> sites{{{1.0, 38.0 - qL}, {1.0, 38.0 - qL}, {1.0, 34.0 - qL}}};
  const std::array<std::vector<std::uint32_t>, 3> neighbours{{{1u, 2u}, {0u, 2u}, {0u, 1u}}};

  const LatticeIsotherm alone = latticeGasIsothermLogHenry(sites, std::nullopt, kT, qL);
  const LatticeIsotherm coupled = latticeGasIsothermLogHenry(sites, std::nullopt, kT, qL, neighbours);
  ASSERT_FALSE(alone.isotherm.empty());
  ASSERT_EQ(coupled.isotherm.size(), alone.isotherm.size());
  for (std::size_t i = 0; i < alone.isotherm.size(); ++i)
  {
    ASSERT_EQ(coupled.isotherm[i].relativePressure, alone.isotherm[i].relativePressure);
    const double expected = alone.isotherm[i].moleculesPerCell;
    ASSERT_GT(expected, 0.0);
    ASSERT_LT(expected, 1.0e-10);
    EXPECT_NEAR(coupled.isotherm[i].moleculesPerCell, expected, 1.0e-6 * expected)
        << "x = " << alone.isotherm[i].relativePressure;
  }
}

// The monolayer point through three points divides by the three loadings. Only the middle one was asked to be an
// amount: with nought, a negative number or no number at either of the others the parabola was that of an infinity
// or of a negative ordinate, and a point came out of it.
TEST(energy_bet_area, the_monolayer_point_through_three_points_asks_for_three_loadings)
{
  const IsothermPoint below{0.05, 2.0};
  const IsothermPoint at{0.1, 3.0};
  const IsothermPoint above{0.2, 3.5};
  ASSERT_TRUE(BETSurfaceArea::monolayerPointThrough(below, at, above));

  const double infinity = std::bit_cast<double>(0x7ff0000000000000ull);
  const double noNumber = std::bit_cast<double>(0x7ff8000000000000ull);
  for (const double loading : {0.0, -1.0, infinity, -infinity, noNumber})
  {
    EXPECT_FALSE(BETSurfaceArea::monolayerPointThrough(IsothermPoint{0.05, loading}, at, above));
    EXPECT_FALSE(BETSurfaceArea::monolayerPointThrough(below, IsothermPoint{0.1, loading}, above));
    EXPECT_FALSE(BETSurfaceArea::monolayerPointThrough(below, at, IsothermPoint{0.2, loading}));
  }
  EXPECT_FALSE(BETSurfaceArea::monolayerPointThrough(below, at, IsothermPoint{noNumber, 3.5}));
}
