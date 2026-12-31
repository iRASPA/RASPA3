#include <gtest/gtest.h>

import std;

import finite_value;
import uint3;
import double3;
import unit_cell;
import randomnumbers;
import crystal;
import pair_interactions;
import blocking_spheres;
import energy_shared_linear_probe;
import energy_shared_well_field;
import energy_shared_well_surface;
import energy_shared_bet_surface_area;
import energy_shared_nldft;
import energy_shared_energy_backend;
import energy_shared_electrostatic_potential_grid;
import energy_shared_probe_energy_grid;
import energy_shared_molecular_energy_grid;
import energy_shared_molecular_void_fraction;
import energy_shared_molecular_surface_area;
import energy_shared_tessellation;
import energy_shared_isosurface;

// The BET analysis of an isotherm where it is not an ordinary one (loadings that tie, several loadings at one
// pressure, an isotherm that begins above the BET range), the lattice gas under a repulsion and with a filament whose
// shallowest voxel is a large one, and the reports of the energy-based routes for a cell without volume.

namespace
{
constexpr double mass = 100.0;
constexpr double cellVolume = 1000.0;

double classicalLoading(double x, double capacity, double c)
{
  return capacity * c * x / ((1.0 - x) * (1.0 + (c - 1.0) * x));
}

BETSurfaceArea readOffPoints(const std::vector<IsothermPoint> &points, WindowReading reading = WindowReading::Points)
{
  return BETSurfaceArea::fromIsotherm(points, mass, cellVolume, nitrogenCrossSection, nitrogenLiquidVolume, reading);
}

PairInteractions oneType()
{
  PairInteractions interactions{};
  interactions.numberOfTypes = 1;
  interactions.names = {"X"};
  interactions.charges = {0.0};
  interactions.parameters = {PairParameters{3.3, 0.3, 0.0}};
  return interactions;
}

LinearProbe oneSite()
{
  LinearProbe probe{};
  probe.name = "X";
  probe.sites = {{.type = 0, .offset = 0.0, .charge = 0.0, .name = "X"}};
  return probe;
}

// A cell of 10 Å with one atom in it. Without volume it is the same cell with the volume it carries set to nought:
// the lattice vectors stay, so that everything but the volume is as it was.
Crystal cellOfTenAngstrom(const std::string &name, bool withoutVolume)
{
  Crystal framework{};
  framework.name = name;
  framework.unitCell = UnitCell(10.0, 10.0, 10.0);
  if (withoutVolume) framework.unitCell.volume = 0.0;
  framework.mass = mass;
  framework.atoms.push_back(CrystalAtom{double3(0.0, 0.0, 0.0), 0.0, 0});
  framework.fractionalPositions.push_back(double3(0.0, 0.0, 0.0));
  return framework;
}

// A backend whose fields bind nowhere and have no surface (the well field is that of a cell that is wall all through,
// at the ceiling of the energy): every route that is given it is through at once, with the report of a framework in
// which nothing was found.
EnergyBackend backendOfFieldsThatBindNowhere()
{
  EnergyBackend backend{};
  backend.name = "test";
  backend.wellField = [](const PairInteractions &, const Crystal &framework, const LinearProbe &guest, uint3 size,
                         std::size_t orientations, double thermalEnergy, std::span<const BlockingSphere>, double,
                         double ceiling, const ElectrostaticPotentialGrid *, double)
  {
    WellField field{};
    field.gridSize = size;
    field.unitCell = framework.unitCell;
    field.probe = guest;
    field.thermalEnergy = thermalEnergy;
    field.numberOfOrientations = orientations;
    const std::size_t voxels = static_cast<std::size_t>(size.x) * size.y * size.z;
    field.energy.assign(voxels, static_cast<float>(ceiling));
    field.distance.assign(voxels, 1.0f);
    field.reliability.assign(voxels, 0.0f);
    return field;
  };
  backend.molecularEnergyGrid = [](const PairInteractions &, const Crystal &framework, const LinearProbe &guest,
                                   uint3 size, std::size_t orientations, double temperature,
                                   const ElectrostaticPotentialGrid *)
  {
    MolecularEnergyGrid grid{};
    grid.gridSize = size;
    grid.unitCell = framework.unitCell;
    grid.probe = guest;
    grid.numberOfOrientations = orientations;
    grid.temperature = temperature;
    grid.backend = "test";
    const std::size_t voxels = static_cast<std::size_t>(size.x) * size.y * size.z;
    grid.freeEnergy.assign(voxels, 0.0f);
    grid.minimumEnergy.assign(voxels, 0.0f);
    return grid;
  };
  backend.probeEnergyGrid = [](const PairInteractions &, const Crystal &framework, std::string probe, uint3 size)
  {
    ProbeEnergyGrid grid{};
    grid.gridSize = size;
    grid.unitCell = framework.unitCell;
    grid.probeName = probe;
    grid.backend = "test";
    const std::size_t voxels = static_cast<std::size_t>(size.x) * size.y * size.z;
    grid.energy.assign(voxels, 0.0f);
    grid.strongestAtom.assign(voxels, 0);
    return grid;
  };
  backend.isosurfaceArea = [](const Crystal &, std::span<const float>, uint3, double) { return IsosurfaceArea{}; };
  backend.isosurfaceTriangles = [](std::span<const float>, uint3, double) { return std::vector<double3>{}; };
  return backend;
}

// The line of a report that begins with the given words, and the report removed.
std::string lineOfReport(const std::string &path, std::string_view beginning)
{
  std::string found;
  {
    std::ifstream report(path);
    for (std::string line; std::getline(report, line);)
    {
      if (line.starts_with(beginning)) found = line;
    }
  }
  std::error_code ignored;
  std::filesystem::remove(path, ignored);
  return found;
}
}  // namespace

// The BET line of an isotherm with C = 1, n = n_m x / (1 - x), is level: x / (n (1 - x)) is 1 / n_m at every pressure.
// Points that lie on their line exactly have an r² of one. With all of them at one height the sum of squares that r²
// is divided by is nought, and it was left at nought: the best of lines was reported, and weighed among the windows,
// as the worst. (The pressures are powers of a half and the loadings whole numbers, so that every 1 / n_m here is
// the same number to the last digit.)
TEST(bet_window_and_lattice_fixes, a_level_bet_line_through_its_points_has_an_r_squared_of_one)
{
  const double capacity = 9765.0;
  const std::vector<IsothermPoint> points{{0.015625, 155.0}, {0.03125, 315.0}, {0.0625, 651.0}, {0.125, 1395.0},
                                          {0.25, 3255.0},    {0.5, 9765.0},    {0.75, 29295.0}};
  for (const IsothermPoint &point : points)
  {
    ASSERT_EQ(point.moleculesPerCell, capacity * point.relativePressure / (1.0 - point.relativePressure));
  }

  const BETSurfaceArea fixed = BETSurfaceArea::fromIsothermFixedWindow(points, mass, cellVolume, 0.01, 0.6,
                                                                       nitrogenCrossSection, nitrogenLiquidVolume);
  EXPECT_EQ(fixed.rSquared, 1.0);
  EXPECT_NEAR(fixed.monolayerCapacity, capacity, 1.0e-9 * capacity);
  EXPECT_NEAR(fixed.cConstant, 1.0, 1.0e-12);

  // The search finds the one window that there is below 0.30, with the same line. It is no valid window: the
  // monolayer of C = 1 completes at a pressure of a half.
  const BETSurfaceArea searched = readOffPoints(points);
  EXPECT_EQ(searched.windowLow, 0.015625);
  EXPECT_EQ(searched.windowHigh, 0.25);
  EXPECT_EQ(searched.rSquared, 1.0);
  EXPECT_NEAR(searched.monolayerCapacity, capacity, 1.0e-9 * capacity);
  EXPECT_FALSE(searched.monolayerPressureConsistent);
}

// Three points whose parabola in the coordinates of BET, h, is negative at a pressure of nought and at a pressure of
// one: y = 0.1, 0.15 and 0.1 at x = 0.1, 0.2 and 0.3 give h = 0.15 - 5 (x - 0.2)², which is -0.05 and -3.05 there.
// x (1 - x) / h then falls and rises again between the three, and the pressure 1 / (1 + sqrt(h(1) / h(0))) = 0.1135
// is where it is smallest. That was given as the monolayer point, with a loading of 1.137; the middle one of the
// three is, as for every three points that have no maximum between them.
TEST(bet_window_and_lattice_fixes, three_points_with_a_minimum_between_them_give_the_middle_one)
{
  const std::array<double, 3> x{0.1, 0.2, 0.3};
  const std::array<double, 3> y{0.1, 0.15, 0.1};
  std::array<IsothermPoint, 3> points{};
  for (std::size_t j = 0; j < 3; ++j) points[j] = {x[j], x[j] / (y[j] * (1.0 - x[j]))};

  const auto point = BETSurfaceArea::monolayerPointThrough(points[0], points[1], points[2]);
  ASSERT_TRUE(point);
  EXPECT_EQ(point->relativePressure, 0.2);
  EXPECT_EQ(point->capacity, points[1].moleculesPerCell);
  EXPECT_EQ(point->weights, (std::array<double, 3>{0.0, 1.0, 0.0}));

  // Three points of a BET isotherm around its monolayer keep their point between them: the monolayer itself.
  const double c = 50.0;
  const double monolayerPressure = 1.0 / (std::sqrt(c) + 1.0);
  const auto at = [&](double pressure) { return IsothermPoint{pressure, classicalLoading(pressure, 10.0, c)}; };
  const auto classical = BETSurfaceArea::monolayerPointThrough(at(0.08), at(0.12), at(0.18));
  ASSERT_TRUE(classical);
  EXPECT_NEAR(classical->relativePressure, monolayerPressure, 1.0e-9);
  EXPECT_NEAR(classical->capacity, 10.0, 1.0e-8);
}

// n (1 - x)² that is the same at two pressures and rises after them has a step there and no maximum, and one that is
// the same up to the last pressure has not been seen to turn. Both were taken for the monolayer point of an isotherm
// whose n (1 - x)² never falls. A level top that falls afterwards is a maximum, as it was. (The loadings are whole
// numbers at pressures that are sixteenths, so that the products are exact: 17.578125, 27.5625, 27.5625, and then
// 39.0625, 25 or nothing.)
TEST(bet_window_and_lattice_fixes, a_level_step_of_a_curve_that_goes_on_rising_is_no_monolayer_point)
{
  const std::vector<IsothermPoint> rising{{0.0625, 20.0}, {0.125, 36.0}, {0.25, 49.0}, {0.375, 100.0}};
  EXPECT_FALSE(BETSurfaceArea::monolayerPointIndex(rising, 0.0, 1.0));

  const std::vector<IsothermPoint> levelToTheEnd{{0.0625, 20.0}, {0.125, 36.0}, {0.25, 49.0}};
  EXPECT_FALSE(BETSurfaceArea::monolayerPointIndex(levelToTheEnd, 0.0, 1.0));

  const std::vector<IsothermPoint> levelTop{{0.0625, 20.0}, {0.125, 36.0}, {0.25, 49.0}, {0.375, 64.0}};
  const auto top = BETSurfaceArea::monolayerPointIndex(levelTop, 0.0, 1.0);
  ASSERT_TRUE(top);
  EXPECT_EQ(*top, 1uz);

  // three pressures at one height (110.25 / 4 is 27.5625 as well), and then down or up
  const std::vector<IsothermPoint> longTop{{0.0625, 20.0}, {0.125, 36.0}, {0.25, 49.0}, {0.5, 110.25}, {0.75, 400.0}};
  const auto longer = BETSurfaceArea::monolayerPointIndex(longTop, 0.0, 1.0);
  ASSERT_TRUE(longer);
  EXPECT_EQ(*longer, 1uz);
  const std::vector<IsothermPoint> longStep{{0.0625, 20.0}, {0.125, 36.0}, {0.25, 49.0}, {0.5, 110.25}, {0.75, 512.0}};
  EXPECT_FALSE(BETSurfaceArea::monolayerPointIndex(longStep, 0.0, 1.0));
}

// Two loadings at the pressure where n(1-x) is largest, a hundredth to either side of their mean, and behind that
// pressure a fall of 2% and a slow rise back: a valley, which no window may reach across. How far the level top runs is
// measured from the peak, the mean of the two loadings, in whatever order they come. It was measured from the one that
// came last, and then from the higher one.
TEST(bet_window_and_lattice_fixes, the_level_top_is_measured_from_the_mean_loading_at_the_peak_pressure)
{
  const auto tabulate = [](bool lowerLast)
  {
    std::vector<IsothermPoint> points;
    for (const double x : {0.02, 0.03, 0.04, 0.05}) points.push_back({x, classicalLoading(x, 40.0, 136.0)});
    const double top = classicalLoading(0.06, 40.0, 136.0) * (1.0 - 0.06);
    points.push_back({0.06, (lowerLast ? 1.01 : 0.99) * top / (1.0 - 0.06)});
    points.push_back({0.06, (lowerLast ? 0.99 : 1.01) * top / (1.0 - 0.06)});
    for (const auto [x, level] : {std::pair{0.07, 0.98}, {0.08, 0.981}, {0.10, 0.985}, {0.12, 0.99}, {0.16, 0.995}})
    {
      points.push_back({x, level * top / (1.0 - x)});
    }
    return points;
  };

  const BETSurfaceArea lowerFirst = readOffPoints(tabulate(false));
  const BETSurfaceArea lowerLast = readOffPoints(tabulate(true));
  for (const BETSurfaceArea *fit : {&lowerFirst, &lowerLast})
  {
    EXPECT_EQ(fit->windowLow, 0.02);
    EXPECT_EQ(fit->windowHigh, 0.06);
    EXPECT_NEAR(fit->monolayerCapacity, 40.0, 0.1);
  }
  EXPECT_NEAR(lowerLast.monolayerCapacity, lowerFirst.monolayerCapacity, 1.0e-9 * lowerFirst.monolayerCapacity);
  EXPECT_NEAR(lowerLast.gravimetricArea, lowerFirst.gravimetricArea, 1.0e-9 * lowerFirst.gravimetricArea);
}

// The level top takes a pressure with all of its loadings or not at all. The rise ends at 0.05, and at 0.06 one loading
// is half a percent below the peak and the other two percent. With the higher one first the windows ended on that one
// alone, a line that a refit in the same window, which has both, does not give; with the lower one first the rise was
// all there was. That is so in either order: four pressures, a line but no window of five.
TEST(bet_window_and_lattice_fixes, a_pressure_of_the_level_top_is_taken_with_all_of_its_loadings_or_not_at_all)
{
  const auto tabulate = [](std::array<double, 2> levels)
  {
    std::vector<IsothermPoint> points;
    for (const double x : {0.02, 0.03, 0.04, 0.05}) points.push_back({x, classicalLoading(x, 40.0, 1000.0)});
    const double top = classicalLoading(0.05, 40.0, 1000.0) * (1.0 - 0.05);
    for (const double level : levels) points.push_back({0.06, level * top / (1.0 - 0.06)});
    for (const double x : {0.08, 0.12, 0.2}) points.push_back({x, 0.97 * top / (1.0 - x)});
    return points;
  };

  for (const std::array<double, 2> levels : {std::array{0.995, 0.98}, std::array{0.98, 0.995}})
  {
    SCOPED_TRACE(levels[0]);
    const BETSurfaceArea fit = readOffPoints(tabulate(levels));
    EXPECT_EQ(fit.windowLow, 0.02);
    EXPECT_EQ(fit.windowHigh, 0.05);
    EXPECT_NEAR(fit.monolayerCapacity, 40.0, 1.0e-6);
    EXPECT_EQ(fit.betStatus(), "Inconsistent");
  }

  // With both of them within a hundredth of the peak the pressure belongs to the level top, and the window ends there.
  const BETSurfaceArea level = readOffPoints(tabulate({0.995, 0.998}));
  EXPECT_EQ(level.windowHigh, 0.06);
  EXPECT_EQ(level.betStatus(), "Valid");
}

// Whether n(1-x) goes on rising beyond 0.30 is seen at the first pressure above it, by the mean of the loadings given
// there. It was seen by the first of them: with the low one first the windows ended at the peak below 0.30, and with
// the high one first at 0.30.
TEST(bet_window_and_lattice_fixes, a_rise_beyond_the_bet_range_is_seen_in_whatever_order_its_loadings_come)
{
  // (the peak below 0.30 is at 4.8: the mean of the first two is above it, that of the last two below)
  for (const std::array<double, 2> levels :
       {std::array{4.3, 5.5}, std::array{5.5, 4.3}, std::array{4.0, 5.5}, std::array{5.5, 4.0}})
  {
    SCOPED_TRACE(std::format("{} {}", levels[0], levels[1]));
    const bool goesOn = 0.5 * (levels[0] + levels[1]) > 4.8;
    std::vector<IsothermPoint> points{{0.1, 4.5 / 0.9}, {0.2, 4.8 / 0.8}};
    for (const double level : levels) points.push_back({0.32, level / 0.68});
    points.push_back({0.5, 9.0});
    for (const WindowReading reading : {WindowReading::Points, WindowReading::Model})
    {
      const BETSurfaceArea fit = readOffPoints(points, reading);
      EXPECT_EQ(fit.windowLow, 0.1);
      EXPECT_EQ(fit.windowHigh, goesOn ? 0.30 : 0.2);
    }
  }
}

// Several runs of one isotherm put together, with loadings that scatter a few parts in a hundred about a BET isotherm of
// C = 100 and C = 400, twice and three times at each pressure. n(1-x) of the means rises as it does for the isotherm
// itself; from one loading to the next at the same pressure it falls by more than the hundredth that a window may fall
// by. Every window ended there: with 2% to either side there was none at all, in whatever order the loadings came, and
// with less than that whether one was found was a matter of their order.
TEST(bet_window_and_lattice_fixes, loadings_that_scatter_at_each_pressure_leave_the_windows_of_their_means)
{
  constexpr double capacity = 40.0;
  std::vector<double> pressures;
  for (int i = 0; i <= 24; ++i) pressures.push_back(0.004 * std::pow(75.0, static_cast<double>(i) / 24.0));

  for (const double c : {100.0, 400.0})
  {
    std::vector<IsothermPoint> exact;
    for (const double x : pressures) exact.push_back({x, classicalLoading(x, capacity, c)});
    const BETSurfaceArea reference = readOffPoints(exact);
    ASSERT_EQ(reference.betStatus(), "Valid");
    ASSERT_TRUE(reference.validWindows.has_value());

    // (the deviations of the loadings of a pressure, which add up to nought: their mean is that of the isotherm)
    const std::vector<std::vector<double>> scatters{
        {0.02, -0.02}, {-0.02, 0.02}, {0.006, -0.006}, {-0.006, 0.006}, {0.03, -0.01, -0.02}, {-0.02, 0.03, -0.01}};
    for (const std::vector<double> &scatter : scatters)
    {
      SCOPED_TRACE(std::format("C = {}, {} loadings, the first {} off", c, scatter.size(), scatter.front()));
      for (const bool alternating : {false, true})
      {
        std::vector<IsothermPoint> points;
        for (std::size_t i = 0; i < pressures.size(); ++i)
          for (const double deviation : scatter)
            points.push_back({pressures[i], exact[i].moleculesPerCell * (1.0 + (alternating && i % 2 ? -1.0 : 1.0) *
                                                                                   deviation)});
        const BETSurfaceArea fit = readOffPoints(points);
        EXPECT_EQ(fit.betStatus(), "Valid");
        ASSERT_TRUE(fit.monolayerPoint.has_value());
        EXPECT_NEAR(fit.monolayerPoint->relativePressure, reference.monolayerPoint->relativePressure, 1.0e-9);
        EXPECT_NEAR(fit.monolayerCapacity, reference.monolayerCapacity, 1.0e-9 * capacity);
        ASSERT_TRUE(fit.validWindows.has_value());
        // the line goes through every loading: x / (n (1 - x)) of two that are d to either side has a mean d² larger
        EXPECT_NEAR(fit.validWindows->meanCapacity, capacity, 2.0e-3 * capacity);
        // and the lines of the model reading, which have fixed ranges, are not refused for the scatter either
        EXPECT_NEAR(readOffPoints(points, WindowReading::Model).monolayerCapacity, capacity, 2.0e-3 * capacity);
      }
    }
  }
}

// The pressure that the isotherm reaches the monolayer at is read between the means of two pressures. It was read
// between two loadings that follow each other in the list and off their running maximum, so that it came out a tenth
// too low with the high loadings of a pressure first (0.0900 or lower) and too high with the low ones first, where the
// isotherm has it at 1 / (sqrt(100) + 1) = 0.0909; the prediction of the line is held to that pressure.
// With few pressures the search for windows turns on it: here the only windows are those around the monolayer.
TEST(bet_window_and_lattice_fixes, the_order_of_the_loadings_at_a_pressure_does_not_change_the_fit)
{
  RandomNumber random{std::optional<std::size_t>(5)};
  for (std::size_t draw = 0; draw < 200; ++draw)
  {
    SCOPED_TRACE(draw);
    const double c = std::pow(10.0, 1.0 + 2.0 * random.uniform());
    const auto pressures = 8 + static_cast<int>(12.0 * random.uniform());
    const double scatter = 0.05 * random.uniform();
    std::vector<IsothermPoint> up, down, means;
    for (int i = 0; i < pressures; ++i)
    {
      const double x = 0.01 * std::pow(35.0, static_cast<double>(i) / static_cast<double>(pressures - 1));
      const double loading = classicalLoading(x, 40.0, c) * (1.0 + 0.01 * (random.uniform() - 0.5));
      std::array<double, 2> pair{loading * (1.0 + scatter * (random.uniform() - 0.5)),
                                 loading * (1.0 + scatter * (random.uniform() - 0.5))};
      std::ranges::sort(pair);
      up.push_back({x, pair[0]});
      up.push_back({x, pair[1]});
      down.push_back({x, pair[1]});
      down.push_back({x, pair[0]});
      means.push_back({x, 0.5 * (pair[0] + pair[1])});
    }
    const BETSurfaceArea first = readOffPoints(up), second = readOffPoints(down), ofMeans = readOffPoints(means);
    EXPECT_EQ(first.betStatus(), second.betStatus());
    EXPECT_EQ(first.windowLow, second.windowLow);
    EXPECT_EQ(first.windowHigh, second.windowHigh);
    EXPECT_NEAR(first.monolayerCapacity, second.monolayerCapacity, 1.0e-9 * first.monolayerCapacity);
    // and the monolayer point is that of the means, wherever both have one
    if (first.monolayerPoint && ofMeans.monolayerPoint)
      EXPECT_NEAR(first.monolayerCapacity, ofMeans.monolayerCapacity, 1.0e-2 * ofMeans.monolayerCapacity);
  }
}

// An isotherm that begins above the BET range, every pressure above 0.30, has no pressure below the ceiling that the
// window ends at. It is read as other isotherms without a window are (the plateau, if it holds anything), and the
// window that is written has no width and stands at the ceiling, as that of an isotherm that begins at 0.30 does. It
// was one that begins at the lowest pressure and ends below it at 0.30.
TEST(bet_window_and_lattice_fixes, an_isotherm_that_begins_above_the_bet_range_has_no_window_that_ends_below_its_start)
{
  std::vector<IsothermPoint> points;
  for (const double x : {0.35, 0.45, 0.55, 0.65, 0.75, 0.85}) points.push_back({x, classicalLoading(x, 10.0, 100.0)});

  for (const WindowReading reading : {WindowReading::Points, WindowReading::Curve, WindowReading::Model})
  {
    SCOPED_TRACE(static_cast<int>(reading));
    const BETSurfaceArea fit = readOffPoints(points, reading);
    EXPECT_EQ(fit.windowLow, 0.30);
    EXPECT_EQ(fit.windowHigh, 0.30);
    // the reading itself is the one that it was
    EXPECT_EQ(fit.betStatus(), "PlateauFallback");
    EXPECT_EQ(fit.monolayerCapacity, points.back().moleculesPerCell);
    EXPECT_EQ(fit.rSquared, 0.0);

    // nothing adsorbed at any of the pressures: no reading, and no window either
    std::vector<IsothermPoint> empty = points;
    for (IsothermPoint &point : empty) point.moleculesPerCell = 0.0;
    const BETSurfaceArea nothing = readOffPoints(empty, reading);
    EXPECT_LE(nothing.windowLow, nothing.windowHigh);
    EXPECT_EQ(nothing.betStatus(), "Unavailable");

    // the same with the origin and pressures in the range, where n(1-x) is as large at a pressure of nought as anywhere
    const BETSurfaceArea fromTheOrigin = readOffPoints({{0.0, 0.0}, {0.1, 0.0}, {0.2, 0.0}}, reading);
    EXPECT_LE(fromTheOrigin.windowLow, fromTheOrigin.windowHigh);
    EXPECT_EQ(fromTheOrigin.betStatus(), "Unavailable");
  }

  std::vector<IsothermPoint> atTheCeiling = points;
  atTheCeiling.front().relativePressure = 0.30;
  const BETSurfaceArea neighbour = readOffPoints(atTheCeiling);
  EXPECT_EQ(neighbour.windowLow, 0.30);
  EXPECT_EQ(neighbour.windowHigh, 0.30);
  EXPECT_EQ(neighbour.betStatus(), "PlateauFallback");

  // An isotherm with its lowest pressure in the range keeps the window from that pressure to the ceiling.
  const BETSurfaceArea sparse = readOffPoints({{0.2, 5.0}, {0.5, 9.0}, {0.8, 30.0}});
  EXPECT_EQ(sparse.windowLow, 0.2);
  EXPECT_EQ(sparse.windowHigh, 0.30);
  EXPECT_TRUE(sparse.plateauReading);
}

// The sites of a filament are bins of equal capacity in order of depth, and a voxel that reaches past a bin is split.
// The shallowest voxel was not: all of it went into the bin that the deeper voxels had begun. Half a molecule at an
// energy of -20 and fifteen and a half at -5 came out as one site of sixteen at -5.47, with nothing left of the deep
// end of the channel. The bin of one molecule is filled up first, at -12.5, and the rest of the voxel is one site.
TEST(bet_window_and_lattice_fixes, the_shallowest_voxel_of_a_filament_first_fills_up_the_bin_of_the_deeper_ones)
{
  std::array<FilamentVoxel, 2> filament{};
  filament[0].length = 0.5 * nitrogenLinearSpacing;
  filament[0].energy = -20.0;
  filament[1].length = 15.5 * nitrogenLinearSpacing;
  filament[1].energy = -5.0;

  const GeometricSites geometry = geometricAdsorptionSites({}, filament);
  EXPECT_NEAR(geometry.filamentCapacity, 16.0, 1.0e-12);
  ASSERT_EQ(geometry.sites.size(), 2uz);
  EXPECT_NEAR(geometry.sites[0].capacity, 1.0, 1.0e-12);
  EXPECT_NEAR(geometry.sites[0].energy, -12.5, 1.0e-12);
  EXPECT_NEAR(geometry.sites[1].capacity, 15.0, 1.0e-12);
  EXPECT_NEAR(geometry.sites[1].energy, -5.0, 1.0e-12);

  // A filament of equal voxels, the last of which ends where the last bin does, is sixteen equal bins as before:
  // what is left for the last bin differs from its room by rounding at most, and is not split off.
  std::vector<FilamentVoxel> uniform(40);
  for (std::size_t i = 0; i < uniform.size(); ++i)
  {
    uniform[i].length = 0.3 * nitrogenLinearSpacing;
    uniform[i].energy = -10.0 + 0.1 * static_cast<double>(i);
  }
  const GeometricSites bins = geometricAdsorptionSites({}, uniform);
  ASSERT_EQ(bins.sites.size(), 16uz);
  double total = 0.0;
  for (const LatticeSite &site : bins.sites)
  {
    EXPECT_NEAR(site.capacity, 12.0 / 16.0, 1.0e-12);
    total += site.capacity;
  }
  EXPECT_NEAR(total, bins.filamentCapacity, 1.0e-12);
  EXPECT_TRUE(std::ranges::is_sorted(bins.sites, {}, &LatticeSite::energy));
}

// Under a repulsion between the molecules of a site (a heat of liquefaction below nought, W = -2 q_L above nought)
// the condition kT ln(theta / (1 - theta)) + W theta = t rises with theta all the way, and its one root is the
// occupancy. A coupling of more than 4 kT of either sign was given the two branches of a condensing site: at
// W = 10 kT the occupancy stopped at 0.1127, a spinodal of the attraction of that strength, where the root goes on
// to a half at t = W / 2.
TEST(bet_window_and_lattice_fixes, a_site_under_repulsion_has_the_one_occupancy_of_its_rising_condition)
{
  const double kT = 1.0;
  const double coupling = 10.0;
  // (mu = W / 2 + kT ln x without an anchor, so that t = mu - U is W / 2 at the last pressure, 0.35)
  const LatticeSite site{1.0, std::log(0.35)};
  const LatticeIsotherm model = latticeGasIsothermLogHenry(std::span(&site, 1), std::nullopt, kT, -0.5 * coupling);
  ASSERT_FALSE(model.isotherm.empty());

  for (const IsothermPoint &point : model.isotherm)
  {
    const double t = 0.5 * coupling + kT * std::log(point.relativePressure) - site.energy;
    double low = 0.0, high = 1.0;
    for (int iteration = 0; iteration < 100; ++iteration)
    {
      const double middle = 0.5 * (low + high);
      (kT * std::log(middle / (1.0 - middle)) + coupling * middle < t ? low : high) = middle;
    }
    EXPECT_NEAR(point.moleculesPerCell, 0.5 * (low + high), 1.0e-9) << "x = " << point.relativePressure;
  }
  EXPECT_NEAR(model.isotherm.back().moleculesPerCell, 0.5, 1.0e-9);
}

// An object that held a fit read off the points of an isotherm, with its monolayer point, its windows and its flags,
// and is then run on a framework: the run filled in the area, the window and the isotherm of its own fit and left
// those of the first standing next to them, and the status was made of the flags of the first.
TEST(bet_window_and_lattice_fixes, a_fit_that_is_run_again_keeps_nothing_of_the_fit_before)
{
  std::vector<IsothermPoint> points;
  for (int i = 0; i <= 40; ++i)
  {
    const double x = 1.0e-3 * std::pow(300.0, i / 40.0);
    points.push_back({x, classicalLoading(x, 10.0, 80.0)});
  }
  BETSurfaceArea bet = readOffPoints(points);
  ASSERT_TRUE(bet.monolayerPoint);
  ASSERT_TRUE(bet.validWindows);
  ASSERT_TRUE(bet.postWindow);
  bet.condensationLimited = true;
  bet.monolayerPointMissing = true;

  const Crystal framework = cellOfTenAngstrom("bet_fixes_run_again", false);
  bet.run(backendOfFieldsThatBindNowhere(), oneType(), framework, oneSite(), 0.0, uint3(4, 4, 4), 1uz, 77.355);
  std::error_code ignored;
  std::filesystem::remove(framework.name + ".X.energy.bet.txt", ignored);

  // nothing binds: no isotherm and no area, and nothing else either
  EXPECT_TRUE(bet.isotherm.empty());
  EXPECT_EQ(bet.monolayerCapacity, 0.0);
  EXPECT_FALSE(bet.monolayerPoint);
  EXPECT_FALSE(bet.validWindows);
  EXPECT_FALSE(bet.postWindow);
  EXPECT_FALSE(bet.condensationLimited);
  EXPECT_FALSE(bet.monolayerPointMissing);
  EXPECT_EQ(bet.betStatus(), "Unavailable");
}

// A cell without volume has no density, and nothing in it is a share of its volume. The reports divided by the
// volume as it came: a density of infinity, and a fraction that is no number.
TEST(bet_window_and_lattice_fixes, the_reports_of_a_cell_without_volume_have_no_density_and_no_fractions)
{
  const EnergyBackend backend = backendOfFieldsThatBindNowhere();
  const PairInteractions interactions = oneType();
  const LinearProbe probe = oneSite();
  const std::string density = "# Crystal density: 0 [kg/m³]";

  {
    const Crystal framework = cellOfTenAngstrom("bet_fixes_no_volume_bet", true);
    BETSurfaceArea bet;
    bet.run(backend, interactions, framework, probe, 0.0, uint3(4, 4, 4), 1uz, 77.355);
    EXPECT_EQ(lineOfReport(framework.name + ".X.energy.bet.txt", "# Crystal density:"), density);
    EXPECT_EQ(bet.volumetricArea, 0.0);
  }
  {
    const Crystal framework = cellOfTenAngstrom("bet_fixes_no_volume_wells", true);
    MolecularWellSurface wells;
    wells.run(backend, interactions, framework, probe, 0.0, uint3(4, 4, 4), 1uz, 77.355);
    EXPECT_EQ(lineOfReport(framework.name + ".X.energy.wells.txt", "# Crystal density:"), density);
  }
  {
    const Crystal framework = cellOfTenAngstrom("bet_fixes_no_volume_vf", true);
    MolecularVoidFraction fraction;
    fraction.run(backend, interactions, framework, probe, uint3(4, 4, 4), 1uz, 300.0);
    EXPECT_EQ(lineOfReport(framework.name + ".X.energy.vf.test.txt", "# Crystal density:"), density);
    EXPECT_EQ(fraction.boltzmannAverage, 1.0);
    EXPECT_TRUE(isFiniteValue(fraction.henryCoefficient));
    EXPECT_EQ(fraction.henryCoefficient, 0.0);
  }
  {
    const Crystal framework = cellOfTenAngstrom("bet_fixes_no_volume_sa", true);
    MolecularSurfaceArea area;
    area.run(backend, interactions, framework, probe, 0.0, uint3(4, 4, 4), 1uz, 300.0);
    EXPECT_EQ(lineOfReport(framework.name + ".X.energy.sa.test.txt", "# Crystal density:"), density);
  }
  forgetMolecularField();
  {
    // (the fluid of the density functional is held against a bulk: a probe with the name of nitrogen has the
    // measured one)
    LinearProbe nitrogen = oneSite();
    nitrogen.name = "N2";
    const Crystal framework = cellOfTenAngstrom("bet_fixes_no_volume_nldft", true);
    NLDFTIsotherm isotherm;
    isotherm.run(backend, interactions, framework, nitrogen, uint3(4, 4, 4), 1uz, 77.355);
    EXPECT_EQ(lineOfReport(framework.name + ".N2.energy.nldft.txt", "# Crystal density:"), density);
  }
  {
    const Crystal framework = cellOfTenAngstrom("bet_fixes_no_volume_shares", true);
    EnergyTessellation tessellation;
    tessellation.run(backend, interactions, framework, "X", 0.0, uint3(4, 4, 4));
    ASSERT_EQ(tessellation.atoms.size(), 1uz);
    EXPECT_EQ(tessellation.atoms.front().numberOfVoxels, 64uz);
    EXPECT_TRUE(isFiniteValue(tessellation.atoms.front().volumeFraction));
    EXPECT_EQ(tessellation.atoms.front().volumeFraction, 0.0);
    const std::string total = lineOfReport(framework.name + ".X.energy.shares.test.txt", "Total void at this level:");
    EXPECT_TRUE(total.ends_with(" 0.00000000")) << total;
    std::error_code ignored;
    std::filesystem::remove(framework.name + ".X.energy.tessellation.test.txt", ignored);
  }

  // The same cell with its volume has the density of its mass: 100 g/mol in 1000 Å³.
  {
    const Crystal framework = cellOfTenAngstrom("bet_fixes_with_volume_wells", false);
    MolecularWellSurface wells;
    wells.run(backend, interactions, framework, probe, 0.0, uint3(4, 4, 4), 1uz, 77.355);
    const std::string line = lineOfReport(framework.name + ".X.energy.wells.txt", "# Crystal density:");
    ASSERT_TRUE(line.starts_with("# Crystal density: 166.05"));
  }
}
