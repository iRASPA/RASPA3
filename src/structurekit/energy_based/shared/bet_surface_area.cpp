module;

module energy_shared_bet_surface_area;

import std;

import finite_value;

import double3;
import double3x3;
import unit_cell;
import crystal;
import energy_shared_well_field;
import energy_shared_well_surface;

// A finite-value test that survives -ffast-math ('isFiniteValue', read off the bits: the comparison with the
// largest double that stood here let a NaN through, a comparison with a NaN being whatever the optimiser makes of
// it).
static inline bool isBoundedValue(double value) { return isFiniteValue(value); }

BETSurfaceArea::BETSurfaceArea() {}

BETSurfaceArea::~BETSurfaceArea() {}


namespace
{
// Accumulate positive terms in log space, including the capacity of each site.
struct LogSum
{
  std::optional<double> value;

  void add(double capacity, double exponent)
  {
    if (!(capacity > 0.0)) return;
    const double term = std::log(capacity) + exponent;
    if (!value) value = term;
    else value = std::max(*value, term) + std::log1p(std::exp(-std::abs(*value - term)));
  }

  double anchor(double target) const
  {
    return value && target > 0.0 ? std::log(target) - *value : 0.0;
  }
};

// How many sites the filament is split into, in order of depth and with equal capacity each. Enough that
// the depth profile of a channel is resolved into a rise the BET line can be read off, few enough that
// every bin still carries a real share of the capacity rather than a single deep voxel.
constexpr std::size_t numberOfFilamentEnergyBins = 16;

// A volume per unit cell in Å³ over a molar mass in g/mol, read as a volume per gram in mL/g: Avogadro's
// number times the cubic Angstrom in cm³.
constexpr double cellVolumeToMillilitrePerGram = 0.60221419947;

// The n-layer BET occupancy per site (Brunauer, Emmett and Teller's finite form). At layers -> infinity it
// is the classical Cx/((1-x)(1-x+Cx)); at layers = 1 it collapses to Langmuir. Between pore walls the stack
// terminates when the pore is full, and it is that termination that turns the isotherm type I and stops
// n(1-x) rising at the filling step. `layers` need not be an integer: it interpolates the two forms.
double betOccupancy(double x, double C, double layers)
{
  return finiteLayerBETOccupancy(x, C, layers);
}

double langmuirOccupancy(double x, double C)
{
  if (!(x > 0.0)) return 0.0;
  // (as one less the vacancy: C x / (1 + C x) is infinity over infinity for a C beyond the range of a double)
  return 1.0 - 1.0 / (1.0 + C * x);
}

// The relative pressures the model isotherm is tabulated on. The grid has to start below the knee or the
// fit is handed nothing but the plateau: in the Henry limit n = K x, so the pores fill around
// x = n_sat / K, and a strongly binding micropore puts that far below the 1e-5 that a free surface wants.
// Four decades of headroom covers the rise and the lowest candidate window, which reaches a thousandth of
// its ceiling. The conventional start stands wherever the knee is above it, so an open surface is
// tabulated exactly as before.
std::vector<double> relativePressureGrid(double saturation, double henryMoleculesPerCell)
{
  constexpr double conventionalStart = 1.0e-5;
  constexpr double end = 0.35;

  double start = conventionalStart;
  if (henryMoleculesPerCell > 0.0 && saturation > 0.0)
  {
    const double knee = saturation / henryMoleculesPerCell;
    start = std::clamp(std::min(conventionalStart, 1.0e-4 * knee), 1.0e-30, conventionalStart);
  }

  // Enough points to keep the resolution per decade roughly what 200 points over 4.5 decades used to give.
  const double decades = std::log10(end / start);
  const int numberOfPoints = std::clamp(static_cast<int>(std::lround(45.0 * decades)), 200, 4000);

  const double logMin = std::log(start);
  const double logMax = std::log(end);
  std::vector<double> grid;
  grid.reserve(static_cast<std::size_t>(numberOfPoints));
  for (int i = 0; i < numberOfPoints; ++i)
  {
    grid.push_back(
        std::exp(logMin + (logMax - logMin) * static_cast<double>(i) / static_cast<double>(numberOfPoints - 1)));
  }
  return grid;
}

struct LinearFit
{
  double slope{0.0};
  double intercept{0.0};
  double rSquared{0.0};
  bool ok{false};
};

// Accumulate centered sums for every prefix starting at a given lower bound.
// This avoids subtracting nearly equal raw moments for a short window late in the grid.
struct LineSums
{
  std::size_t count{};
  double meanX{}, meanY{}, xx{}, xy{}, yy{};

  void add(double x, double y)
  {
    const double dx = x - meanX;
    const double dy = y - meanY;
    const double weight = 1.0 / static_cast<double>(++count);
    meanX += dx * weight;
    meanY += dy * weight;
    xx += dx * (x - meanX);
    xy += dx * (y - meanY);
    yy += dy * (y - meanY);
  }

  LinearFit line() const
  {
    if (count < 3 || !(xx > 0.0)) return {};
    LinearFit fit;
    fit.slope = xy / xx;
    fit.intercept = meanY - fit.slope * meanX;
    // Points that all have the same y (the sum of their squares about the mean is then exactly nought, and so is
    // the slope) lie on their line: r² is one, as it is for the t-plot and the finite-layer fit below. It was left
    // at nought, so that the level BET line of an isotherm with C = 1 was reported, and weighed in the search for a
    // window, as the worst of all lines.
    fit.rSquared = yy > 0.0 ? std::clamp(fit.slope * (xy / yy), 0.0, 1.0) : 1.0;
    fit.ok = isBoundedValue(fit.slope) && isBoundedValue(fit.intercept) && isBoundedValue(fit.rSquared);
    return fit;
  }
};

LinearFit fitLine(std::span<const IsothermPoint> points, double xLow, double xHigh)
{
  LineSums sums;
  for (const IsothermPoint &point : points)
  {
    const double x = point.relativePressure;
    // (a point at zero pressure is no point of the BET line: with a loading given there, x / (n (1 - x)) is zero,
    // and the line was pulled through the origin by it)
    if (x < xLow || x > xHigh || !(point.moleculesPerCell > 0.0) || !(x < 1.0) || !(x > 0.0)) continue;
    const double y = x / (point.moleculesPerCell * (1.0 - x));
    if (isBoundedValue(y)) sums.add(x, y);
  }
  return sums.line();
}

// The loading at a relative pressure between those tabulated, along the straight line in ln x through the two either
// side of it, which is how an isotherm over decades of pressure is drawn. The pressures have to rise.
double loadingOnCurve(std::span<const IsothermPoint> points, double x)
{
  if (x <= points.front().relativePressure) return points.front().moleculesPerCell;
  if (x >= points.back().relativePressure) return points.back().moleculesPerCell;
  const auto above = std::upper_bound(points.begin(), points.end(), x, [](double value, const IsothermPoint &point)
                                      { return value < point.relativePressure; });
  const IsothermPoint &high = *above;
  const IsothermPoint &low = *(above - 1);
  const double fraction = std::log(x / low.relativePressure) / std::log(high.relativePressure / low.relativePressure);
  return low.moleculesPerCell + fraction * (high.moleculesPerCell - low.moleculesPerCell);
}

// The BET line of a window, fitted to the curve through the points rather than to the points inside it: at the same
// number of places, evenly apart in ln x as the points of an isotherm are, wherever the window lies among them.
//
// The places are as many as are asked for, but what they carry is what the points do. A window that holds fewer than
// three of them has its places on one or two chords of the interpolation, whose straightness says nothing about the
// isotherm: such a window is as little a fit as one with fewer than three points is off the curve.
constexpr std::size_t placesOnCurve = 32;
LinearFit fitLineOnCurve(std::span<const IsothermPoint> points, double xLow, double xHigh)
{
  xLow = std::max(xLow, points.front().relativePressure);
  xHigh = std::min(xHigh, points.back().relativePressure);
  if (!(xHigh > xLow)) return {};
  const auto inside = std::ranges::count_if(points, [&](const IsothermPoint &point)
                                            {
                                              return point.relativePressure >= xLow &&
                                                     point.relativePressure <= xHigh;
                                            });
  if (inside < 3) return {};
  std::vector<IsothermPoint> places(placesOnCurve);
  const double logStep = std::log(xHigh / xLow) / static_cast<double>(placesOnCurve - 1);
  for (std::size_t place = 0; place < placesOnCurve; ++place)
  {
    const double x = place == 0                   ? xLow
                     : place + 1 == placesOnCurve ? xHigh
                                                  : xLow * std::exp(logStep * static_cast<double>(place));
    places[place] = IsothermPoint{x, loadingOnCurve(points, x)};
  }
  return fitLine(places, xLow, xHigh);
}

// Where n(1-x) is at its maximum, between the points: the top of the parabola in ln x through the highest of them
// and the two beside it. A maximum is flat, on silicalite to a part in a thousand over three points, so which point
// is the highest turns on the last digits of the loading, and the top of the curve through them does not.
double maximumOnCurve(std::span<const IsothermPoint> points)
{
  auto rise = [&](std::size_t index)
  { return points[index].moleculesPerCell * (1.0 - points[index].relativePressure); };
  std::size_t highest = 0;
  for (std::size_t index = 1; index < points.size(); ++index)
  {
    if (rise(index) > rise(highest)) highest = index;
  }
  if (highest == 0 || highest + 1 == points.size()) return points[highest].relativePressure;

  const double before = std::log(points[highest - 1].relativePressure);
  const double at = std::log(points[highest].relativePressure);
  const double after = std::log(points[highest + 1].relativePressure);
  const double fallBefore = rise(highest) - rise(highest - 1);
  const double fallAfter = rise(highest) - rise(highest + 1);
  const double denominator = (at - before) * fallAfter + (after - at) * fallBefore;
  if (!(denominator > 0.0)) return points[highest].relativePressure;
  const double numerator = (at - before) * (at - before) * fallAfter - (after - at) * (after - at) * fallBefore;
  return std::exp(std::clamp(at - 0.5 * numerator / denominator, before, after));
}

constexpr double angstromSquaredToSquareMetrePerMol = 6.0221419947e3;

// The statistical thickness of the nitrogen film that a relative pressure grows on non-porous silica, in
// Angstrom: the reference a t-plot reads a porous sample against. The four branches are the fit Galarneau
// et al. give for a measured silica reference (Catalysis Research 2 (2022) 29, eqs 2-5). Outside the range
// they cover the reference says nothing, and neither does the t-plot.
std::optional<double> statisticalFilmThickness(double x)
{
  auto polynomial = [x](std::initializer_list<double> coefficients)
  {
    double value = 0.0;
    double power = 1.0;
    for (const double coefficient : coefficients)
    {
      value += coefficient * power;
      power *= x;
    }
    return value;
  };

  if (x < 0.009 || x > 0.90) return std::nullopt;
  if (x <= 0.125)
  {
    return polynomial({1.62973, 76.4748, -2171.7914, 41734.77357, -465290.41181, 2.72432e6, -6.43708e6});
  }
  if (x <= 0.60) return 3.07721 + 5.64019 * x;
  if (x <= 0.75)
  {
    return polynomial({4592.05803, -38117.31548, 131602.19741, -241680.40239, 249079.8569, -136632.44762, 31182.4149});
  }
  return polynomial({2098.4, -10711.0, 18954.0, -9197.5, -10624.0, 14046.0, -4553.0});
}

// The t-plot: adsorbed volume against the film thickness the same relative pressure would have grown on a
// non-porous surface. A micropore fills long before the reference grows its first layer, so the plot rises
// steeply and then flattens, and the standard reading takes the intercept of the flat stretch as the
// micropore volume and its slope as the surface a film is still free to grow on --- the mesopore plus
// external area. Experimental work reads it over 3.2 to 4.2 Å of thickness.
//
// On a periodic crystal there is no external surface at all, so the slope is not a measurement of one: it
// says how far the reading is disturbed by the filling itself. That is the bias experimental work has to
// calibrate away with reference materials, and here it can simply be looked at.
void applyTPlot(BETSurfaceArea &result, double mass, double liquidVolume)
{
  constexpr double lowestThickness = 3.2;
  constexpr double highestThickness = 4.2;

  if (!(mass > 0.0) || !(liquidVolume > 0.0)) return;

  std::vector<std::pair<double, double>> plot;
  for (const IsothermPoint &point : result.isotherm)
  {
    const std::optional<double> thickness = statisticalFilmThickness(point.relativePressure);
    if (!thickness.has_value()) continue;
    if (thickness.value() < lowestThickness || thickness.value() > highestThickness) continue;
    plot.emplace_back(thickness.value(), point.moleculesPerCell * liquidVolume * cellVolumeToMillilitrePerGram / mass);
  }
  if (plot.size() < 3) return;

  // The sums about the means, as for the BET line. With the raw sums the determinant n sum(t^2) - (sum t)^2 of points
  // at one thickness (replicas at a single pressure) is the rounding of a difference of equal numbers, 1e-14 and not
  // zero, and the test for a singular fit let it through: an external area of hundreds of m^2/g of either sign, and
  // a negative R^2. About the means the spread of equal thicknesses is exactly zero. A line takes two of them.
  LineSums sums;
  for (const auto &[thickness, volume] : plot) sums.add(thickness, volume);
  const double count = static_cast<double>(plot.size());
  if (!(sums.xx > 1.0e-24 * count * sums.meanX * sums.meanX)) return;

  const double slope = sums.xy / sums.xx;
  const double intercept = sums.meanY - slope * sums.meanX;
  if (!isBoundedValue(slope) || !isBoundedValue(intercept)) return;

  double totalSquares = 0.0;
  double residualSquares = 0.0;
  const double mean = sums.meanY;
  for (const auto &[thickness, volume] : plot)
  {
    totalSquares += (volume - mean) * (volume - mean);
    residualSquares += (volume - slope * thickness - intercept) * (volume - slope * thickness - intercept);
  }

  result.tPlotMicroporeVolume = intercept;
  // A slope in mL/g per Angstrom is an area: a film of thickness t on S m²/g holds S t of volume.
  result.tPlotExternalArea = 1.0e4 * slope;
  result.tPlotRSquared = (totalSquares > 0.0) ? 1.0 - residualSquares / totalSquares : 1.0;
  result.tPlotNumberOfPoints = plot.size();
}

struct WindowFit
{
  LinearFit fit;
  double low{};
  double high{};
  bool consistent{};
};

double ordinate(const IsothermPoint &point) { return point.moleculesPerCell * (1.0 - point.relativePressure); }

// A falling BET line or a monolayer larger than the filled pore is not physical.
// Apply the same restrictions when refitting a fixed jackknife window.
bool physicalLine(const LinearFit &fit, double saturationLoading)
{
  if (!fit.ok || !(fit.intercept > 0.0) || fit.slope < 0.0) return false;
  const double capacity = 1.0 / (fit.slope + fit.intercept);
  const double c = 1.0 + fit.slope / fit.intercept;
  return capacity > 0.0 && isBoundedValue(capacity) && isBoundedValue(c) &&
         !(saturationLoading > 0.0 && capacity > saturationLoading);
}

// The loadings that were given for one pressure: 'number' points of the isotherm from 'first' on, and their mean. An
// isotherm can hold several (repeated runs, or both branches of a loop merged into one).
//
// Whatever is asked of the isotherm along the pressure, whether n (1 - x) rises, whether the BET plot turns down, at
// which pressure a loading is reached, is asked of the mean. Asked of the loadings one by one, the spread between
// two of them at one pressure counted as a fall of the isotherm: with loadings two parts in a hundred to either side
// of an exact BET isotherm there was no window left, and with smaller ones whether a window passed, and the pressure
// that a loading was read at, followed the order in which they were given. The line is fitted through all of them.
struct PressureGroup
{
  std::size_t first{};
  std::size_t number{};
  IsothermPoint mean{};
};

std::vector<PressureGroup> groupByPressure(std::span<const IsothermPoint> points)
{
  std::vector<PressureGroup> groups;
  for (std::size_t index = 0; index < points.size(); ++index)
  {
    const auto &point = points[index];
    if (groups.empty() || point.relativePressure != groups.back().mean.relativePressure)
      groups.push_back({index, 0, {point.relativePressure, 0.0}});
    auto &group = groups.back();
    group.mean.moleculesPerCell +=
        (point.moleculesPerCell - group.mean.moleculesPerCell) / static_cast<double>(++group.number);
  }
  return groups;
}

// The running maximum indexes the first crossing even if the loading dips.
// Interpolate using the two actual pressures bracketing the crossing, each with the mean of its loadings.
struct MonolayerPressure
{
  std::vector<IsothermPoint> points;
  std::vector<double> maximumLoading;

  explicit MonolayerPressure(std::span<const PressureGroup> groups)
  {
    points.reserve(groups.size());
    for (const auto &group : groups) points.push_back(group.mean);
    maximumLoading.reserve(points.size());
    for (const auto &point : points)
      maximumLoading.push_back(std::max(maximumLoading.empty() ? 0.0 : maximumLoading.back(), point.moleculesPerCell));
  }

  std::optional<double> at(double capacity) const
  {
    const auto above = std::ranges::lower_bound(maximumLoading, capacity);
    if (above == maximumLoading.end()) return std::nullopt;
    const auto index = static_cast<std::size_t>(above - maximumLoading.begin());
    const auto &point = points[index];
    double pressure = point.relativePressure;
    if (point.moleculesPerCell > capacity)
    {
      if (index == 0) return std::nullopt;
      const auto &below = points[index - 1];
      const double fraction = (capacity - below.moleculesPerCell) / (point.moleculesPerCell - below.moleculesPerCell);
      pressure = below.relativePressure > 0.0
                     ? below.relativePressure * std::pow(pressure / below.relativePressure, fraction)
                     : std::lerp(below.relativePressure, pressure, fraction);
    }
    if (!(pressure > 0.0) || !isBoundedValue(pressure)) return std::nullopt;
    return pressure;
  }
};

// A filling step can increase n(1-x) while turning the BET plot sharply down.
constexpr double minimumBETOrdinateFraction = 0.90;
constexpr double sampledFallTolerance = 1.0e-2;

// What a window of a sampled isotherm has to have to be a BET line.
constexpr double minimumRSquared = 0.99;
constexpr std::size_t minimumPoints = 5;
constexpr double minimumRatio = 1.8;
constexpr double monolayerPressureTolerance = 0.2;

// The maxima of n (1 - x)² along the points of an isotherm in order of pressure, see BETSurfaceArea::MonolayerPoint.
// For a BET isotherm n = n_m C x / ((1 - x) (1 + (C - 1) x)) this product is n_m C x (1 - x) / (1 + (C - 1) x), which
// is largest at x = 1 / (sqrt(C) + 1), where n = n_m: the monolayer capacity is read off the isotherm, without a line,
// a window or a tolerance. A pressure with a larger product than the pressures next below and above it gives a
// maximum between those three, see 'monolayerPointThrough'. The first and the last pressure give none: the product
// still falls or rises there.
struct MonolayerMaximum
{
  std::size_t index{};  // of the middle one of the three points
  // The product that was measured at that point. Maxima are compared by it, and not by the product of the pressure
  // and the capacity below: a curve through three points that are no BET isotherm can rise above all three of them,
  // and a later, lower maximum would then be taken for the monolayer.
  double product{};
  double pressure{};
  double capacity{};
  // The windows that contain it, filled in by 'findValidWindows': their number, the pressures that they span and the
  // straightest of them.
  std::size_t windows{};
  double low{};
  double high{};
  WindowFit straightest{};
};

// One loading per pressure, the mean of those that were given for it, where there is one between zero and saturation.
std::vector<IsothermPoint> onePerPressure(std::span<const PressureGroup> groups)
{
  std::vector<IsothermPoint> means;
  for (const auto &group : groups)
  {
    const auto [x, loading] = group.mean;
    if (!(x > 0.0) || !(x < 1.0) || !(loading > 0.0) || !isBoundedValue(loading)) continue;
    means.push_back({x, loading});
  }
  return means;
}

std::vector<MonolayerMaximum> monolayerMaxima(std::span<const IsothermPoint> means)
{
  // (each product is computed once and kept, so that all comparisons below are between the same rounded numbers)
  std::vector<double> product(means.size());
  for (std::size_t i = 0; i < means.size(); ++i)
  {
    product[i] = means[i].moleculesPerCell * (1.0 - means[i].relativePressure) * (1.0 - means[i].relativePressure);
  }
  std::vector<MonolayerMaximum> maxima;
  for (std::size_t i = 1; i + 1 < means.size(); ++i)
  {
    if (!(product[i] > product[i - 1]) || !(product[i] >= product[i + 1])) continue;
    // A product that the next pressures repeat is a maximum if it falls after them: a level top, counted once, at
    // the first of its pressures. If it rises after them it is a step on the way up, and if they run to the last
    // pressure it has not been seen to turn, like a product that still rises there (and like a level stretch from
    // the first pressure on, which gives none either). Equal products alone were taken for a maximum, so that a
    // curve that never falls had a monolayer point at such a step.
    std::size_t after = i + 1;
    while (after < means.size() && product[after] == product[i]) ++after;
    if (after == means.size() || !(product[after] < product[i])) continue;
    const auto point = BETSurfaceArea::monolayerPointThrough(means[i - 1], means[i], means[i + 1]);
    if (point) maxima.push_back({i, product[i], point->relativePressure, point->capacity});
  }
  return maxima;
}

// A nearly level maximum can move by a sample under very small changes
// in loading. Permit a contiguous extension past the peak, stopping at
// the first real fall. Never cross a valley to a later filling step.
// (The rise ends at the last of the first 'count' pressures, and the fall is measured from the mean there. A pressure
// of the level top is taken with all the loadings that were given for it, or not at all.)
std::span<const PressureGroup> risingWithPlateau(std::span<const PressureGroup> groups, std::size_t count)
{
  if (count == 0) return {};
  const double threshold = (1.0 - sampledFallTolerance) * ordinate(groups[count - 1].mean);
  while (count < groups.size() && groups[count].mean.relativePressure <= 0.30 &&
         ordinate(groups[count].mean) >= threshold)
    ++count;
  return groups.first(count);
}

// The points of a window that grows by one pressure at a time, and whether it can still be a BET line.
struct GrowingWindow
{
  std::span<const IsothermPoint> points;
  LineSums sums{};
  double highest{};   // of the n (1 - x) so far
  double highestY{};  // of the x / (n (1 - x)) so far
  double minLoading{};
  double maxLoading{};
  std::size_t distinct{};

  // Adds the next pressure with all the loadings that were given for it. False where the window cannot go on, and no
  // longer one with it: at a fall of n (1 - x) or of the BET plot (of the means, see 'PressureGroup'), or at a
  // loading that has no place in the plot.
  bool add(const PressureGroup &group)
  {
    const double x = group.mean.relativePressure;
    const double rise = ordinate(group.mean);
    if (!(rise > 0.0) || !isBoundedValue(rise) || rise < highest * (1.0 - sampledFallTolerance)) return false;
    const double y = x / rise;
    if (!isBoundedValue(y) || y < minimumBETOrdinateFraction * highestY) return false;
    // A fixed-window refit must select exactly the same samples, including ties.
    for (const auto &point : points.subspan(group.first, group.number))
    {
      const double single = ordinate(point);
      if (!(single > 0.0) || !isBoundedValue(x / single)) return false;
      sums.add(x, x / single);
    }
    highest = std::max(highest, rise);
    highestY = std::max(highestY, y);
    minLoading = distinct ? std::min(minLoading, group.mean.moleculesPerCell) : group.mean.moleculesPerCell;
    maxLoading = distinct ? std::max(maxLoading, group.mean.moleculesPerCell) : group.mean.moleculesPerCell;
    ++distinct;
    return true;
  }
};

// ('count' is the number of pressures up to the ceiling)
WindowFit sampledWindow(std::span<const IsothermPoint> points, std::span<const PressureGroup> groups,
                        std::size_t count, double saturationLoading)
{
  constexpr double roundoff = 1.e-12;
  if (count == 0) return {};
  const double peakPressure = groups[count - 1].mean.relativePressure;
  const auto rising = risingWithPlateau(groups, count);
  // A fallback line may reach its monolayer outside the search region.
  const MonolayerPressure monolayer(groups);
  // Each pair of endpoints costs one update to the regression and the largest
  // n(1-x) so far. A fall from that maximum also invalidates all longer prefixes.
  WindowFit chosen{};
  bool selectedCrossing = false;
  std::size_t selectedCount = 0;
  double selectedScore = 0.0;
  // Any smooth curve looks straight over a short range, and noise decides between nearly exact lines. The highest R²
  // therefore only sets the scale: lines bent at most twice as much count as equally straight, as in modelWindow.
  // Among those the most precise one is taken. Precision alone would reward the many points of a logarithmic grid
  // at low pressure, which hardly constrain the line. Keep the qualifying windows that no other one beats in both.
  struct Candidate
  {
    WindowFit window;
    double misfit;
    double variance;
  };
  std::vector<Candidate> candidates;
  const auto tolerated = [](double misfit) { return 2.0 * misfit + roundoff; };
  // The squared relative standard error of the slope, which sets the capacity.
  const auto relativeVariance = [](const LinearFit &fit, std::size_t samples)
  { return (1.0 - fit.rSquared) / (fit.rSquared * static_cast<double>(samples - 2)); };
  double selectedVariance = 0.0;
  for (std::size_t first = 0; first < rising.size(); ++first)
  {
    const double low = rising[first].mean.relativePressure;
    if (!(low > 0.0)) continue;
    GrowingWindow window{.points = points};
    for (std::size_t last = first; last < rising.size(); ++last)
    {
      const double high = rising[last].mean.relativePressure;
      if (chosen.consistent && high > std::max(peakPressure, chosen.high)) break;
      if (!window.add(rising[last])) break;
      const std::size_t distinct = window.distinct;
      if (distinct < minimumPoints || high < minimumRatio * low) continue;

      const LinearFit fit = window.sums.line();
      if (!physicalLine(fit, saturationLoading)) continue;
      const double capacity = 1.0 / (fit.slope + fit.intercept);

      // Among qualifying windows, use only as much of the plateau as
      // necessary, then compare the lines. A longer extension often gives a
      // straighter line simply by including more of the saturated tail.
      const bool lessExtension = chosen.consistent && chosen.high > peakPressure && high < chosen.high;
      const double gap = (capacity - std::clamp(capacity, window.minLoading, window.maxLoading)) / capacity;
      const bool eligible = fit.rSquared >= minimumRSquared && gap == 0.0;
      // Skip the crossing lookup if even zero pressure error cannot win.
      if (chosen.consistent && !eligible) continue;
      if (selectedCrossing && !lessExtension &&
          (chosen.consistent ? 1.0 - fit.rSquared > tolerated(1.0 - selectedScore)
                             : !eligible && fit.rSquared - gap * gap < selectedScore - roundoff)) continue;
      const auto observed = monolayer.at(capacity);
      if (!observed && selectedCrossing) continue;
      const double predicted = 1.0 / (1.0 + std::sqrt(1.0 + fit.slope / fit.intercept));
      const double error = observed ? std::fabs(predicted - *observed) / *observed : 0.0;
      const bool allFour = eligible && observed && low <= *observed && *observed <= high &&
                           error <= monolayerPressureTolerance;
      if (chosen.consistent && !allFour) continue;
      if (allFour)
      {
        if (lessExtension) candidates.clear();
        const double misfit = 1.0 - fit.rSquared;
        const double variance = relativeVariance(fit, window.sums.count);
        if (std::ranges::none_of(candidates, [&](const Candidate &other)
                                 { return other.misfit <= misfit && other.variance <= variance; }))
        {
          std::erase_if(candidates, [&](const Candidate &other)
                        { return misfit <= other.misfit && variance <= other.variance; });
          candidates.push_back({{fit, low, high, true}, misfit, variance});
        }
      }

      // A dilute pocket can contain the fitted capacity but predict a very
      // different monolayer pressure. Penalize both errors on fallback lines.
      const double score = allFour ? fit.rSquared : fit.rSquared - gap * gap - error * error;
      // Equal pressure ratios on a log grid can differ by a few ulps.
      const double reference = chosen.high * low;
      const double difference = high * chosen.low - reference;
      const double tolerance = roundoff * reference;
      const bool wider = difference > tolerance ||
                         (std::fabs(difference) <= tolerance && distinct > selectedCount);
      const bool better = !chosen.fit.ok || lessExtension || (allFour && !chosen.consistent) ||
                          (observed && !selectedCrossing) || score > selectedScore + roundoff ||
                          (std::fabs(score - selectedScore) <= roundoff && wider);
      if (!better) continue;
      chosen = {fit, low, high, allFour};
      selectedCrossing = observed.has_value();
      selectedScore = score;
      selectedCount = distinct;
      if (allFour) selectedVariance = relativeVariance(fit, window.sums.count);
    }
  }

  if (chosen.consistent)
  {
    // Exact lines keep the order of the search above.
    const double limit = tolerated(1.0 - chosen.fit.rSquared);
    for (const auto &candidate : candidates)
      if (candidate.misfit <= limit && candidate.variance < selectedVariance - roundoff)
      {
        selectedVariance = candidate.variance;
        chosen = candidate.window;
      }
  }
  return chosen;
}

// All windows with the properties that 'sampledWindow' asks of a consistent one. It takes the least extension past the
// peak and then the most precise of the straightest lines. That gives one number, but neither rule says that the
// others are wrong: which window ends up first can turn on a single pressure at a flat maximum, or on the last digits
// of R². Hence all of them count here, and with equal rights.
// Each of the 'maxima' of n (1 - x)² learns which of these windows contain it.
std::optional<BETSurfaceArea::ValidWindows> findValidWindows(std::span<const IsothermPoint> points,
                                                             std::span<const PressureGroup> groups, std::size_t count,
                                                             double saturationLoading,
                                                             std::span<MonolayerMaximum> maxima = {})
{
  const auto rising = risingWithPlateau(groups, count);
  const MonolayerPressure monolayer(groups);
  // The width in ln x that a pressure stands for, half of the way to either neighbour, whatever the number of the
  // loadings that were given for it.
  std::vector<double> width(rising.size());
  for (std::size_t i = 0; i < rising.size(); ++i)
  {
    const double here = rising[i].mean.relativePressure;
    // (a neighbour below at zero pressure, the origin of an isotherm that is given with it, is no neighbour in
    // ln x: the first positive pressure is then the lowest, as it is without that point. Taken as the neighbour,
    // it left that pressure a width of zero, and every window that begins there a weight of zero.)
    double low = i > 0 ? rising[i - 1].mean.relativePressure : here;
    if (!(low > 0.0)) low = here;
    const double high = i + 1 < rising.size() ? rising[i + 1].mean.relativePressure : here;
    width[i] = low > 0.0 && high > low ? 0.5 * std::log(high / low) : 0.0;
  }

  BETSurfaceArea::ValidWindows result{};
  double sum = 0.0, weights = 0.0;
  for (std::size_t first = 0; first < rising.size(); ++first)
  {
    const double low = rising[first].mean.relativePressure;
    if (!(low > 0.0)) continue;
    GrowingWindow window{.points = points};
    for (std::size_t last = first; last < rising.size(); ++last)
    {
      const double high = rising[last].mean.relativePressure;
      if (!window.add(rising[last])) break;
      if (window.distinct < minimumPoints || high < minimumRatio * low) continue;

      const LinearFit fit = window.sums.line();
      if (!physicalLine(fit, saturationLoading) || fit.rSquared < minimumRSquared) continue;
      const double capacity = 1.0 / (fit.slope + fit.intercept);
      if (capacity < window.minLoading || capacity > window.maxLoading) continue;
      const auto observed = monolayer.at(capacity);
      if (!observed || *observed < low || *observed > high) continue;
      const double predicted = 1.0 / (1.0 + std::sqrt(1.0 + fit.slope / fit.intercept));
      if (std::fabs(predicted - *observed) > monolayerPressureTolerance * *observed) continue;

      result.lowestCapacity = result.count ? std::min(result.lowestCapacity, capacity) : capacity;
      result.highestCapacity = std::max(result.highestCapacity, capacity);
      ++result.count;
      for (auto &maximum : maxima)
      {
        if (maximum.pressure < low || maximum.pressure > high) continue;
        maximum.low = maximum.windows ? std::min(maximum.low, low) : low;
        maximum.high = maximum.windows ? std::max(maximum.high, high) : high;
        if (!maximum.windows || fit.rSquared > maximum.straightest.fit.rSquared)
          maximum.straightest = {fit, low, high, true};
        ++maximum.windows;
      }
      const double weight = width[first] * width[last];
      sum += weight * capacity;
      weights += weight;
    }
  }
  if (!result.count || !(weights > 0.0)) return std::nullopt;
  result.meanCapacity = std::clamp(sum / weights, result.lowestCapacity, result.highestCapacity);
  return result;
}

// Preserve the calibrated pressure ranges for the synthetic site and lattice
// models and the interpolated NLDFT curve. These are independent of WHAM/TMMC.
WindowFit modelWindow(std::span<const IsothermPoint> points, std::span<const PressureGroup> groups,
                      double saturationLoading, double xCap, bool onCurve)
{
  std::vector<WindowFit> admissible;
  // Rouquerol's first criterion inside a window: n(1-x) does not fall between its points. The ceiling is the
  // maximum below 0.30, but n(1-x) need not rise all the way up to it (a micropore plateau below the step of a
  // small mesopore), and a window across such a fall is not a BET line whatever its r². A sampled isotherm has
  // noise on its points, a part in a hundred, which is not a fall; a curve has none.
  const double fallTolerance = onCurve ? 1.0e-3 : 1.0e-2;
  const auto risesWithin = [&](double low, double high)
  {
    double highest = -1.0;
    for (const PressureGroup &group : groups)
    {
      if (group.mean.relativePressure < low || group.mean.relativePressure > high) continue;
      const double rise = ordinate(group.mean);
      if (rise < highest * (1.0 - fallTolerance)) return false;
      highest = std::max(highest, rise);
    }
    return true;
  };
  const MonolayerPressure monolayer(groups);
  // A window is held to the pressures there are points at. One that began below the first of them was fitted from that
  // point on and written down with the pressure it asked for, and of two such windows, which are the same fit, the
  // one that asked for less was taken for the wider.
  if (points.empty()) return {};
  for (double highFraction : {1.0, 0.75, 0.5, 0.35, 0.25})
  {
    const double high = std::min(xCap * highFraction, points.back().relativePressure);
    for (double lowFraction : {1.0 / 6.0, 0.1, 1.0 / 30.0, 0.01, 1.0e-3})
    {
      const double low = std::max(high * lowFraction, points.front().relativePressure);
      if (!(high > low)) continue;
      LinearFit fit = onCurve ? fitLineOnCurve(points, low, high) : fitLine(points, low, high);
      if (!physicalLine(fit, saturationLoading) || !risesWithin(low, high)) continue;
      const auto observed = monolayer.at(1.0 / (fit.slope + fit.intercept));
      const double predicted = 1.0 / (1.0 + std::sqrt(1.0 + fit.slope / fit.intercept));
      const bool consistent = observed && *observed >= low && *observed <= high &&
                              std::fabs(predicted - *observed) <= 0.2 * *observed;
      admissible.push_back({fit, low, high, consistent});
    }
  }

  if (!admissible.empty())
  {
    double bestMisfit = 1.0;
    for (const WindowFit &candidate : admissible)
    {
      bestMisfit = std::min(bestMisfit, 1.0 - candidate.fit.rSquared);
    }
    const double tolerated = 2.0 * bestMisfit + 1.0e-12;
    // Among the windows that are straight, those that meet all four criteria, where there are any. A micropore
    // often has none: its isotherm is a Langmuir one, whose line bends, and the windows that hold the monolayer
    // pressure are the high ones where it has bent away (they read the capacity a fifth low). The windows that
    // meet the first two criteria are then what there is, as before; 'monolayerPressureConsistent' says which of
    // the two the area is from.
    const bool consistent = std::ranges::any_of(admissible, [&](const WindowFit &candidate)
                                                { return candidate.consistent &&
                                                         !(1.0 - candidate.fit.rSquared > tolerated); });
    const WindowFit *pick = nullptr;
    for (const WindowFit &candidate : admissible)
    {
      if (1.0 - candidate.fit.rSquared > tolerated) continue;
      if (consistent && !candidate.consistent) continue;
      if (pick == nullptr || candidate.high > pick->high ||
          (candidate.high == pick->high && candidate.low < pick->low))
      {
        pick = &candidate;
      }
    }
    return *pick;
  }
  return {};
}

// Compare the measured rise above the selected window with its extrapolated
// line. This probes model adequacy, independently of the in-window R².
std::optional<BETSurfaceArea::PostWindow> inspectPostWindow(std::span<const IsothermPoint> points,
                                                           double high, double cap, const LinearFit &fit)
{
  // The extrapolation stops sooner than the window search at a downturn.
  constexpr double minimumPostOrdinateFraction = 0.98;
  if (!(fit.slope > 0.0)) return std::nullopt;
  const auto first = std::ranges::lower_bound(points, high, {}, &IsothermPoint::relativePressure);
  if (first == points.end() || first->relativePressure != high) return std::nullopt;

  BETSurfaceArea::PostWindow result{};
  LineSums post;
  double reference = 0.0, highestG = 0.0, highestY = 0.0;
  // sampledWindow can extend just past a flat peak. Keep the anchor in
  // that case, with no higher-pressure samples for a slope estimate.
  const double end = std::max(cap, high);
  for (auto it = first; it != points.end() && it->relativePressure <= end;)
  {
    // Average repeated measurements at each pressure, including the anchor.
    const double x = it->relativePressure;
    double g = 0.0;
    std::size_t count = 0;
    do
    {
      g += (ordinate(*it) - g) / static_cast<double>(++count);
      ++it;
    } while (it != points.end() && it->relativePressure == x);
    if (!(g > 0.0) || !isBoundedValue(g) || g < highestG * (1.0 - sampledFallTolerance)) break;
    const double y = x / g;
    if (!(y > 0.0) || !isBoundedValue(y) || y < highestY * minimumPostOrdinateFraction) break;
    if (!post.count) reference = g;

    // n/n_BET = y_BET/y on the same loading basis. Use the actual fitted
    // coefficients to avoid a second transformation through n_m and C.
    const double ratio = (fit.intercept + fit.slope * x) / y;
    if (!isBoundedValue(ratio) || !isBoundedValue(g / reference)) break;
    highestG = std::max(highestG, g);
    highestY = std::max(highestY, y);
    result.lastPressure = x;
    result.betExcess = std::max(result.betExcess, ratio);
    post.add(x, y);
  }
  if (!post.count) return std::nullopt;
  result.points = post.count;
  result.rouquerolOverhang = highestG / reference;
  if (post.count >= 5 && result.lastPressure >= 1.2 * high)
  {
    const auto line = post.line();
    if (line.ok && isBoundedValue(line.slope / fit.slope))
    {
      result.slopeRatio = line.slope / fit.slope;
      // Screening thresholds only. The mechanism behind excess uptake
      // cannot be inferred from these three correlated measurements.
      result.partialSurfaceWarning =
          result.rouquerolOverhang >= 1.10 && result.betExcess >= 1.10 && *result.slopeRatio <= 0.75;
    }
  }
  return result;
}

void applyWindowFit(BETSurfaceArea &result, double mass, double cellVolume, double crossSection, double liquidVolume,
                    WindowReading reading, bool nitrogenTPlot = true, double loadingAtP0 = -1.0)
{
  if (result.isotherm.empty()) return;

  // The ceiling and the lowest pressure below are read off the isotherm in order of pressure, so one handed in
  // otherwise (a desorption branch, or points merged from several runs) is put in that order first: read as it
  // came, the ceiling was the first point to reach the maximum of n(1-x) in whatever order that was, and the
  // floor of every window the pressure of whichever point came first.
  const auto byPressure = [](const IsothermPoint &a, const IsothermPoint &b)
  { return a.relativePressure < b.relativePressure; };
  if (std::ranges::all_of(result.isotherm,
                          [](const IsothermPoint &point) { return isFiniteValue(point.relativePressure); }) &&
      !std::ranges::is_sorted(result.isotherm, byPressure))
  {
    std::ranges::stable_sort(result.isotherm, byPressure);
  }

  // A curve through the points needs them in order, at pressures a logarithm can be taken of. An isotherm that is not
  // is read off its points.
  bool onCurve = reading == WindowReading::Curve && result.isotherm.size() >= 3 &&
                 result.isotherm.front().relativePressure > 0.0;
  for (std::size_t index = 1; onCurve && index < result.isotherm.size(); ++index)
  {
    onCurve = result.isotherm[index].relativePressure > result.isotherm[index - 1].relativePressure;
  }

  // The Gurvich reading: whatever the isotherm holds where it has stopped rising, taken as liquid.
  // It is the number reported next to every BET area, and unlike the area it rests on no fit --- the pore
  // either holds that much liquid or it does not.
  result.saturationLoading = 0.0;
  for (const IsothermPoint &point : result.isotherm)
  {
    result.saturationLoading = std::max(result.saturationLoading, point.moleculesPerCell);
  }
  if (loadingAtP0 >= 0.0) result.saturationLoading = loadingAtP0;
  if (mass > 0.0 && liquidVolume > 0.0)
  {
    result.microporeVolume =
        result.saturationLoading * liquidVolume * cellVolumeToMillilitrePerGram / mass;
  }
  if (nitrogenTPlot) applyTPlot(result, mass, liquidVolume);

  // Stop at the maximum of n(1-x) in the BET region. Include one point
  // beyond 0.30 to detect a continued rise, but ignore later mesopore steps.
  // (Of the mean at each pressure, see 'PressureGroup': the highest of several loadings put the maximum where the
  // isotherm still rises.)
  const std::span<const IsothermPoint> points(result.isotherm);
  const std::vector<PressureGroup> groups = groupByPressure(points);
  const auto riseOf = [](const PressureGroup &group) { return ordinate(group.mean); };
  std::size_t count = 0;
  while (count < groups.size() && groups[count].mean.relativePressure <= 0.30) ++count;
  const auto region = std::span(groups).first(std::min(count + 1, groups.size()));
  const auto peak = std::ranges::max_element(region, {}, riseOf);
  // (a curve has one loading at each pressure, and its points are the groups)
  double xCap = onCurve ? maximumOnCurve(points.first(region.size())) : peak->mean.relativePressure;
  if (reading == WindowReading::Model)
  {
    // Preserve the model's convention of taking the start of a flat peak.
    const double threshold = 0.999 * riseOf(*peak);
    for (const auto &group : region)
      if (riseOf(group) >= threshold)
      {
        xCap = group.mean.relativePressure;
        break;
      }
  }
  xCap = std::min(xCap, 0.30);
  while (count > 0 && groups[count - 1].mean.relativePressure > xCap) --count;
  const auto rising = points.first(count ? groups[count - 1].first + groups[count - 1].number : 0uz);
  auto [chosen, xLow, xHigh, consistent] = onCurve || reading == WindowReading::Model
                                             ? modelWindow(points, groups, result.saturationLoading, xCap, onCurve)
                                             : sampledWindow(points, groups, count, result.saturationLoading);
  if (!consistent && !onCurve && reading != WindowReading::Model)
  {
    // Inspect only the original rise, excluding the tolerated plateau extension.
    // The sparse fallback below would otherwise fit straight across the step.
    double highestY = 0.0;
    for (const auto &group : std::span(groups).first(count))
    {
      const double rise = riseOf(group);
      if (!(rise > 0.0)) continue;
      const double y = group.mean.relativePressure / rise;
      if (!isBoundedValue(y)) continue;
      if (y < minimumBETOrdinateFraction * highestY)
      {
        result.condensationLimited = true;
        break;
      }
      highestY = std::max(highestY, y);
    }
  }
  if (!chosen.ok && !result.condensationLimited)
  {
    // Sparse measurements may resolve a line but no full search interval.
    // (From the lowest pressure above zero: the origin of an isotherm given with it is no point of the line, and
    // the window was reported as beginning at a pressure of zero.)
    const auto lowestPositive = std::ranges::find_if(result.isotherm, [](const IsothermPoint &point)
                                                     { return point.relativePressure > 0.0; });
    xLow = lowestPositive != result.isotherm.end() ? lowestPositive->relativePressure
                                                   : result.isotherm.front().relativePressure;
    xHigh = xCap;
    // (An isotherm that begins above the ceiling, with every pressure above 0.30, has no pressure in this window. Its
    // window has no width and stands at the ceiling, like that of an isotherm whose n(1-x) falls from its first
    // pressure on. It was written as one that begins at the lowest pressure and ends below it; so was that of an
    // isotherm with nothing adsorbed that is given with its origin, where the ceiling is at a pressure of nought.)
    xLow = std::min(xLow, xHigh);
    chosen = onCurve ? fitLineOnCurve(result.isotherm, xLow, xHigh) : fitLine(rising, xLow, xHigh);
  }

  if (physicalLine(chosen, result.saturationLoading))
  {
    result.monolayerCapacity = 1.0 / (chosen.slope + chosen.intercept);
    result.cConstant = 1.0 + chosen.slope / chosen.intercept;
    result.monolayerPressureConsistent = consistent;
    if (consistent && reading == WindowReading::Points)
    {
      // The capacity of an isotherm that is read off its points is the loading at its monolayer point: the largest
      // maximum of n (1 - x)² that a window with all four criteria contains. The line through a window gave a
      // capacity that follows the choice of the window, by 5 to 13% over the windows that pass in most argon
      // isotherms of zeolites and metal-organic frameworks, and which window came first could turn on the noise:
      // MRT gave 497 and 476 m²/g with two methods of sampling the same isotherm, and 493 and 491 m²/g at this point.
      const auto means = onePerPressure(groups);
      auto maxima = monolayerMaxima(means);
      result.validWindows = findValidWindows(points, groups, count, result.saturationLoading, maxima);
      std::erase_if(maxima, [](const MonolayerMaximum &maximum) { return !maximum.windows; });
      const auto point = std::ranges::max_element(maxima, {}, &MonolayerMaximum::product);
      if (point != maxima.end())
      {
        // The window that is reported contains the point: the one that was chosen above, and if that one does not,
        // the straightest of those that do.
        if (point->pressure < xLow || point->pressure > xHigh)
        {
          chosen = point->straightest.fit;
          xLow = point->straightest.low;
          xHigh = point->straightest.high;
        }
        result.monolayerPoint = BETSurfaceArea::MonolayerPoint{
            .relativePressure = point->pressure,
            .windows = point->windows,
            .searchLow = point->low,
            .searchHigh = point->high,
            .windowCapacity = 1.0 / (chosen.slope + chosen.intercept),
            .windowCConstant = 1.0 + chosen.slope / chosen.intercept};
        result.monolayerCapacity = point->capacity;
        const double ratio = 1.0 / point->pressure - 1.0;
        result.cConstant = ratio * ratio;
      }
      else
      {
        // Windows pass, and the isotherm does not hold a monolayer in the sense of BET in any of them: n (1 - x)²
        // turns elsewhere (after the pores have filled), or not at all. The line through the window that was chosen
        // stays as an estimate.
        result.monolayerPressureConsistent = false;
        result.monolayerPointMissing = true;
      }
      result.postWindow = inspectPostWindow(points, xHigh, xCap, chosen);
    }
  }

  // Still nothing: no line through this isotherm is a BET line, and the reason is always the same. The
  // pore fills within about a decade of x, so the ceiling Rouquerol's first criterion puts on the window
  // sits at the top of the step, everything below it is the step, and across a step x/(n(1-x)) falls
  // rather than rises. Mordenite's model isotherm goes from one molecule per cell to its full nine
  // between x = 1.6e-8 and 2e-7 and is then flat to x = 1, and every candidate window in it fits a
  // negative monolayer.
  //
  // Such an isotherm is not unreadable, though: it is Type I, and Type I has an exact BET reading in the
  // limit of large C. The monolayer is the plateau, because the pore fills once and stops, and C follows
  // from the other end of the isotherm, the Henry slope n/x as x -> 0, which for BET is n_m C. Both ends
  // are properties of the isotherm rather than of a fitted window, so nothing here depends on where the
  // window would have been put.
  if (result.monolayerCapacity <= 0.0 && result.saturationLoading > 0.0)
  {
    // (the lowest pressure above zero: an isotherm given with its origin has no Henry slope at the origin, and C
    // came out as zero)
    const auto firstPositive = std::ranges::find_if(result.isotherm, [](const IsothermPoint &point)
                                                    { return point.relativePressure > 0.0; });
    const IsothermPoint &lowest = firstPositive != result.isotherm.end() ? *firstPositive : result.isotherm.front();
    result.monolayerCapacity = result.saturationLoading;
    result.cConstant = (lowest.relativePressure > 0.0)
                           ? lowest.moleculesPerCell / (lowest.relativePressure * result.saturationLoading)
                           : 0.0;
    result.plateauReading = true;
    // (from the lowest pressure up to the ceiling, or at the ceiling without a width if the isotherm begins above it,
    // as for the sparse isotherm above)
    xHigh = xCap;
    xLow = std::min(lowest.relativePressure, xHigh);
    chosen.rSquared = 0.0;
  }

  result.windowLow = xLow;
  result.windowHigh = xHigh;
  result.rSquared = chosen.rSquared;

  double betArea = result.monolayerCapacity * crossSection;
  if (mass > 0.0)
  {
    result.gravimetricArea = betArea * angstromSquaredToSquareMetrePerMol / mass;
  }
  if (cellVolume > 0.0)
  {
    result.volumetricArea = 1.0e4 * betArea / cellVolume;
  }
}

// The grand potential of one lattice site at filling theta, in a field t = mu - U and a mean-field
// nitrogen-nitrogen coupling W (negative). The entropy term is the ideal lattice-gas mixing entropy.
double sitePotential(double theta, double t, double W, double kT)
{
  // (theta ln theta is nought at nought, where an occupancy below the smallest double lands)
  double mixing = (theta > 0.0 ? theta * std::log(theta) : 0.0) + (1.0 - theta) * std::log1p(-theta);
  return -t * theta + 0.5 * W * theta * theta + kT * mixing;
}

// Bisection for the stationarity condition kT ln(theta/(1-theta)) + W theta = t on an interval where the
// left side is increasing.
double solveOccupancyBranch(double lo, double hi, double t, double W, double kT)
{
  for (int iteration = 0; iteration < 80; ++iteration)
  {
    double mid = 0.5 * (lo + hi);
    double g = kT * std::log(mid / (1.0 - mid)) + W * mid - t;
    if (g < 0.0)
      lo = mid;
    else
      hi = mid;
  }
  return 0.5 * (lo + hi);
}

// The equilibrium occupancy of one site: the global minimiser of the grand potential. Below the mean-field
// critical temperature (an attraction W < -4 kT) the stationarity condition has a dilute and a filled branch; the
// Maxwell construction keeps whichever has the lower potential, which is the condensation approximation.
//
// Only an attraction has the two branches. The left side of the condition has the slope kT / (theta (1 - theta)) + W,
// at least 4 kT + W, so with any other coupling, a repulsion of whatever strength among them, it rises all the way
// and has the one root. The branches were taken wherever |W| > 4 kT: under a repulsion that strong the root between
// the two occupancies that are spinodals only of the attraction (theta = 1/2 at t = W/2, for one) was looked for
// below the lower of them, and the occupancy stayed at that one, 0.11 for W = 10 kT, until the root had passed the
// upper.
double latticeOccupancy(double t, double W, double kT)
{
  constexpr double edge = 1.0e-18;
  // 1.0 - 1.0e-18 rounds to 1.0, where the logarithms diverge; take the largest double below one
  constexpr double top = 1.0 - 0x1.0p-53;
  auto g = [&](double theta) { return kT * std::log(theta / (1.0 - theta)) + W * theta - t; };
  // The dilute root between the edge of the bracket and `hi`, or below the edge. There the bisection has nowhere to
  // go and gave the edge back, a floor of 1e-18 under the occupancy of every site, where the Henry limit has none:
  // the occupancy of a site the gas hardly reaches goes on falling with the pressure. Below the edge W theta is under
  // the last digit of t and 1 - theta is one, so the root is the ideal one, exp(t / kT).
  auto diluteRoot = [&](double hi)
  { return g(edge) >= 0.0 ? std::exp(t / kT) : solveOccupancyBranch(edge, hi, t, W, kT); };
  if (!(W < -4.0 * kT))
  {
    return diluteRoot(top);
  }
  double disc = std::sqrt(1.0 - 4.0 * kT / std::fabs(W));
  double thetaLow = 0.5 * (1.0 - disc);   // upper spinodal of the dilute branch
  double thetaHigh = 0.5 * (1.0 + disc);  // lower spinodal of the filled branch
  bool hasDilute = g(thetaLow) >= 0.0;
  bool hasFilled = g(thetaHigh) <= 0.0;
  if (hasDilute && hasFilled)
  {
    double dilute = diluteRoot(thetaLow);
    double filled = solveOccupancyBranch(thetaHigh, top, t, W, kT);
    return (sitePotential(dilute, t, W, kT) <= sitePotential(filled, t, W, kT)) ? dilute : filled;
  }
  if (hasFilled) return solveOccupancyBranch(thetaHigh, top, t, W, kT);
  return diluteRoot(thetaLow);
}

// What share of the filament is a pore the contact sheet has not already drawn. The two meshes bound the
// same merged well: the sheet is the part of its boundary where the field still crosses the level, the
// filament overlay is the whole of it. Where the channel is wide enough for a sheet the two areas coincide
// and the medial curve inside threads the very molecules the sheet has counted; where the well has closed
// over into a tube there is no sheet left and the curve is the only reading of the pore. MFI is the first
// case (335 Å² of sheet against 347 Å² of filament boundary, so 3% is new) and ferrierite the second
// (4 Å² against 115 Å², so 96% is). Areas rather than capacities, because this is a question about which
// surface was drawn, not about how molecules pack on it.
double unsheetedShareOfFilament(double sheetArea, double filamentBoundaryArea)
{
  if (!(filamentBoundaryArea > 0.0)) return 1.0;

  return std::max(0.0, 1.0 - std::min(1.0, sheetArea / filamentBoundaryArea));
}

}  // namespace


GeometricSites geometricAdsorptionSites(std::span<const SheetPatch> patches,
                                        std::span<const FilamentVoxel> filament, double filamentBoundaryArea)
{
  GeometricSites result;

  double sheetArea = 0.0;
  for (const SheetPatch &patch : patches)
  {
    if (!(patch.area > 0.0)) continue;
    LatticeSite site;
    site.capacity = patch.area / nitrogenCrossSection;
    site.energy = (patch.energy[0] + patch.energy[1] + patch.energy[2]) / 3.0;
    result.sites.push_back(site);
    result.sheetCapacity += site.capacity;
    sheetArea += patch.area;
  }

  bool geometricPacking = false;
  for (const FilamentVoxel &voxel : filament)
  {
    if (voxel.area > 0.0 || voxel.length > 0.0) geometricPacking = true;
  }

  struct Contribution
  {
    double capacity{0.0};
    double energy{0.0};
  };
  std::vector<Contribution> contributions;
  contributions.reserve(filament.size());

  for (const FilamentVoxel &voxel : filament)
  {
    if (!(voxel.volume > 0.0) && !(voxel.length > 0.0) && !(voxel.area > 0.0)) continue;
    // A 2-D merged well packs on its midplane (area / 16.2), a 1-D file along its length (L / v_L^{1/3}),
    // and volume / v_L is what remains when the caller knows only a blob of centres. The tube of centres
    // is not a bound on any of this: it is the locus a molecule's centre may occupy, which for a single
    // file is thinner than the molecule by whatever the channel leaves it, so bounding a file by
    // volume / v_L undercounts by that factor --- ferrierite's channels hold four molecules per cell
    // through a tube of 25 Å³, which reads as 0.44.
    double cap = 0.0;
    if (voxel.area > 0.0)
    {
      cap = voxel.area / nitrogenCrossSection;
      result.filamentMidplaneCapacity += cap;
    }
    else if (voxel.length > 0.0)
    {
      cap = voxel.length / nitrogenLinearSpacing;
      result.filamentFileCapacity += cap;
    }
    else if (!geometricPacking)
    {
      cap = voxel.volume / nitrogenLiquidVolume;
      result.filamentBlobCapacity += cap;
    }
    if (!(cap > 0.0)) continue;
    result.filamentCapacity += cap;
    contributions.push_back(Contribution{cap, voxel.energy});
  }

  // Only the part of the pore the sheet has not already drawn is the filament's to count.
  const double unsheeted = unsheetedShareOfFilament(sheetArea, filamentBoundaryArea);
  result.filamentCapacity *= unsheeted;
  result.filamentFileCapacity *= unsheeted;
  result.filamentMidplaneCapacity *= unsheeted;
  result.filamentBlobCapacity *= unsheeted;
  for (Contribution &contribution : contributions) contribution.capacity *= unsheeted;

  // The filament is a stretch of channel, not one adsorption site. Its voxels run from the level the well
  // surface is drawn at down to the deepest point of the channel, which in ferrierite is seventeen kT of
  // spread, and the contact sheet is a chain of triangles with the same kind of spread. Put the whole
  // filament capacity at one energy and it fills within a kT of that energy, and a vertical step has no
  // BET line through it: x/(n(1-x)) drops two decades across the step, every window containing it fits a
  // negative monolayer, and the fit retreats to whatever plateau lies below --- 0.07 of ferrierite's 4.09
  // molecules per cell. Binning by equal capacity keeps the spread that broadens the step into something
  // an isotherm can be read off, while leaving every bin enough capacity that no single deep voxel carries
  // the Henry match by itself, which is what per-voxel sites used to do.
  if (result.filamentCapacity > 0.0 && !contributions.empty())
  {
    std::ranges::sort(contributions, {}, &Contribution::energy);

    const double capacityPerBin = result.filamentCapacity / static_cast<double>(numberOfFilamentEnergyBins);
    double binCapacity = 0.0;
    double binEnergySum = 0.0;
    std::size_t numberOfBins = 0;  // (that have gone out as sites)
    for (std::size_t index = 0; index < contributions.size(); ++index)
    {
      double remaining = contributions[index].capacity;
      const double energy = contributions[index].energy;
      const bool last = (index + 1 == contributions.size());
      while (remaining > 0.0)
      {
        // A voxel that straddles a boundary is split between the two bins, so the bins hold equal capacity
        // however the voxel capacities happen to fall.
        //
        // The last voxel, the shallowest, closes the filament: what it holds past the bin that is being filled is
        // all at its own energy and goes out as one site, which is to an isotherm what that many equal bins at one
        // energy are. It first fills up that bin, though. All of it was put into the bin with the deeper voxels
        // that the bin already held, a site of several bins' capacity at an energy between theirs and its own:
        // a twentieth of the filament at an energy of -20 and the rest at -5 came out as the one site at -5.75.
        // Only in the last bin is there nothing to split: by the sum of the capacities the voxel holds what that
        // bin has room for, and where the two differ it is by the rounding of that sum.
        const double room = capacityPerBin - binCapacity;
        const bool closes = last && (binCapacity == 0.0 || numberOfBins + 1 >= numberOfFilamentEnergyBins);
        const double taken = (!closes && remaining > room) ? room : remaining;
        binCapacity += taken;
        binEnergySum += taken * energy;
        remaining -= taken;
        if (binCapacity >= capacityPerBin || (last && remaining <= 0.0))
        {
          LatticeSite site;
          site.capacity = binCapacity;
          site.energy = binEnergySum / binCapacity;
          result.sites.push_back(site);
          ++numberOfBins;
          binCapacity = 0.0;
          binEnergySum = 0.0;
        }
      }
    }
  }

  return result;
}


GeometricSites fieldAdsorptionSites(const WellField &field, double packingDistance)
{
  GeometricSites result;
  if (field.energy.empty()) return result;

  const std::size_t nx = static_cast<std::size_t>(field.gridSize.x);
  const std::size_t ny = static_cast<std::size_t>(field.gridSize.y);
  const std::size_t nz = static_cast<std::size_t>(field.gridSize.z);
  if (nx == 0uz || ny == 0uz || nz == 0uz) return result;

  const double3x3 cell = field.unitCell.cell;
  const double packingSquared = packingDistance * packingDistance;

  // Deepest first. The molecule that enters at infinite dilution sits at the bottom of the field, and each
  // one after it takes the deepest point still open to it, so the order molecules are placed in is the
  // order they adsorb in and the energy each carries is the energy of the point it took. Only the
  // attractive region is offered: a voxel the field does not bind at cannot hold a molecule at 77 K, and
  // the blocked pockets are already sitting at the blocked energy, well above zero.
  std::vector<std::uint32_t> order;
  for (std::uint32_t voxel = 0u; voxel < static_cast<std::uint32_t>(field.energy.size()); ++voxel)
  {
    if (field.energy[voxel] < 0.0f) order.push_back(voxel);
  }
  if (order.empty()) return result;
  std::ranges::sort(order, {}, [&](std::uint32_t voxel) { return field.energy[voxel]; });

  // Bins at least a packing distance across in every direction, so a molecule too close to the point being
  // tried has to be in one of the twenty-seven bins around it. In a cell narrow enough to hold fewer than
  // three bins across an axis the same bin is reached more than once; the indices are made unique first.
  const double3 widths = field.unitCell.perpendicularWidths();
  const std::size_t bx = std::max(1uz, static_cast<std::size_t>(widths.x / packingDistance));
  const std::size_t by = std::max(1uz, static_cast<std::size_t>(widths.y / packingDistance));
  const std::size_t bz = std::max(1uz, static_cast<std::size_t>(widths.z / packingDistance));

  std::vector<double3> placed;
  std::vector<std::vector<std::uint32_t>> bins(bx * by * bz);
  std::vector<std::size_t> neighbourhood;
  neighbourhood.reserve(27uz);

  for (std::uint32_t voxel : order)
  {
    const std::size_t i = voxel % nx;
    const std::size_t j = (voxel / nx) % ny;
    const std::size_t k = voxel / (nx * ny);
    const double3 point(static_cast<double>(i) / static_cast<double>(nx),
                        static_cast<double>(j) / static_cast<double>(ny),
                        static_cast<double>(k) / static_cast<double>(nz));

    const std::size_t ib = std::min(bx - 1uz, static_cast<std::size_t>(point.x * static_cast<double>(bx)));
    const std::size_t jb = std::min(by - 1uz, static_cast<std::size_t>(point.y * static_cast<double>(by)));
    const std::size_t kb = std::min(bz - 1uz, static_cast<std::size_t>(point.z * static_cast<double>(bz)));

    neighbourhood.clear();
    for (std::size_t dk = 0uz; dk < 3uz; ++dk)
    {
      const std::size_t kk = (kb + bz + dk - 1uz) % bz;
      for (std::size_t dj = 0uz; dj < 3uz; ++dj)
      {
        const std::size_t jj = (jb + by + dj - 1uz) % by;
        for (std::size_t di = 0uz; di < 3uz; ++di)
        {
          const std::size_t ii = (ib + bx + di - 1uz) % bx;
          neighbourhood.push_back((kk * by + jj) * bx + ii);
        }
      }
    }
    std::ranges::sort(neighbourhood);
    const auto duplicates = std::ranges::unique(neighbourhood);
    neighbourhood.erase(duplicates.begin(), duplicates.end());

    bool clash = false;
    for (std::size_t bin : neighbourhood)
    {
      for (std::uint32_t other : bins[bin])
      {
        // by the nearest copy of the other in Ångström, which is the one that can be too close
        const double3 dr = field.unitCell.applyPeriodicBoundaryConditions(cell * (point - placed[other]));
        if (dr.length_squared() < packingSquared)
        {
          clash = true;
          break;
        }
      }
      if (clash) break;
    }
    if (clash) continue;

    const std::size_t bin = (kb * by + jb) * bx + ib;
    bins[bin].push_back(static_cast<std::uint32_t>(placed.size()));
    placed.push_back(point);
    result.sites.push_back(LatticeSite{1.0, static_cast<double>(field.energy[voxel])});
  }

  // Who attracts whom. Every image within the coupling shell counts, not the nearest one only: in a cell
  // narrower than twice the shell a molecule really does have two neighbours in the same direction, and
  // the crystal is what is being modelled. The pairs are few --- a few hundred molecules to a cell --- so
  // they are found by looking at all of them.
  const std::ptrdiff_t reachX = static_cast<std::ptrdiff_t>(std::ceil(nitrogenCouplingDistance / widths.x));
  const std::ptrdiff_t reachY = static_cast<std::ptrdiff_t>(std::ceil(nitrogenCouplingDistance / widths.y));
  const std::ptrdiff_t reachZ = static_cast<std::ptrdiff_t>(std::ceil(nitrogenCouplingDistance / widths.z));
  const double couplingSquared = nitrogenCouplingDistance * nitrogenCouplingDistance;

  result.neighbours.assign(placed.size(), {});
  for (std::size_t i = 0uz; i < placed.size(); ++i)
  {
    for (std::size_t j = 0uz; j < placed.size(); ++j)
    {
      const double3 ds = placed[i] - placed[j];
      for (std::ptrdiff_t sz = -reachZ; sz <= reachZ; ++sz)
      {
        for (std::ptrdiff_t sy = -reachY; sy <= reachY; ++sy)
        {
          for (std::ptrdiff_t sx = -reachX; sx <= reachX; ++sx)
          {
            const double3 shifted(ds.x + static_cast<double>(sx), ds.y + static_cast<double>(sy),
                                  ds.z + static_cast<double>(sz));
            const double rr = (cell * shifted).length_squared();
            if (rr > 1e-12 && rr < couplingSquared) result.neighbours[i].push_back(static_cast<std::uint32_t>(j));
          }
        }
      }
    }
  }

  // One molecule to a site, so the capacity is the count. The mesh split into sheet and filament has no
  // meaning here --- nothing was drawn --- and the whole of it is reported as the blob term, which is what
  // the volume reading of the pore has always been called.
  result.filamentBlobCapacity = static_cast<double>(result.sites.size());
  result.filamentCapacity = result.filamentBlobCapacity;

  return result;
}


LatticeIsotherm latticeGasIsotherm(std::span<const LatticeSite> sites, double henryMoleculesPerCell,
                                   double thermalEnergy, double heatOfLiquefaction,
                                   std::span<const std::vector<std::uint32_t>> neighbours)
{
  std::optional<double> logHenry;
  if (henryMoleculesPerCell > 0.0) logHenry = std::log(henryMoleculesPerCell);
  return latticeGasIsothermLogHenry(sites, logHenry, thermalEnergy, heatOfLiquefaction, neighbours);
}

LatticeIsotherm latticeGasIsothermLogHenry(std::span<const LatticeSite> sites, std::optional<double> logHenry,
                                          double thermalEnergy, double heatOfLiquefaction,
                                          std::span<const std::vector<std::uint32_t>> neighbours)
{
  LatticeIsotherm model;
  if (sites.empty() || !(thermalEnergy > 0.0)) return model;

  const double kT = thermalEnergy;
  const double W = -2.0 * heatOfLiquefaction;

  // The bare lattice Henry slope, sum over sites of capacity exp((W/2 - U)/kT); the anchor scales the
  // activity so the model's x -> 0 slope is the exact grid limit. The shift absorbs the vibrational
  // prefactor the lattice entropy misses.
  LogSum henryRaw;
  double saturation = 0.0;
  for (const LatticeSite &site : sites)
  {
    if (!(site.capacity > 0.0)) continue;
    saturation += site.capacity;
    henryRaw.add(site.capacity, (0.5 * W - site.energy) / kT);
  }
  const double logF = logHenry && henryRaw.value ? *logHenry - *henryRaw.value : 0.0;
  model.henryPrefactor = std::exp(std::min(700.0, logF));
  model.saturationCapacity = saturation;

  // mu(x) = W/2 + kT ln(f x): coexistence of bulk liquid (U = 0, theta -> 1) with its vapour at x = 1,
  // shifted by the Henry anchor.
  auto chemicalPotential = [&](double x) { return 0.5 * W + kT * (logF + std::log(x)); };

  const bool coupled = (neighbours.size() == sites.size());

  auto totalAt = [&](double x)
  {
    const double mu = chemicalPotential(x);
    double n = 0.0;
    for (const LatticeSite &site : sites)
    {
      if (!(site.capacity > 0.0)) continue;
      n += site.capacity * latticeOccupancy(mu - site.energy, W, kT);
    }
    return n;
  };

  // The pair energy that makes a molecule with a liquid's worth of neighbours feel the liquid's binding:
  // the mean-field energy per molecule at coordination z_L is z_L epsilon / 2 = -q_L, which is also what
  // puts the coexistence of the bulk at mu = W/2, the same chemical potential the anchor above uses. A
  // site with fewer neighbours is bound by proportionately less and fills at a higher pressure.
  const double pairEnergy = W / nitrogenLiquidCoordination;

  // A site holds its capacity in molecules, all in the one place and all filled to the same degree, so it
  // counts for that many wherever a molecule is counted: in the loading, in the field its neighbours feel,
  // and in the grand potential, which is
  //
  //   sum_i c_i [(U_i - mu) theta_i + kT (theta_i ln theta_i + (1 - theta_i) ln(1 - theta_i))]
  //     + (epsilon / 2) sum_i sum_j c_i c_j theta_i theta_j,   j over the neighbours of i.
  //
  // The occupancies below are where that is stationary and the loading is minus its slope in mu. Counting
  // the capacity in the loading alone, as was done, left the three describing different systems as soon as
  // a capacity was not one. The lists of neighbours have to be mutual for any of this to hold, which those
  // of a packing are.
  auto fieldAt = [&](const std::vector<double> &theta, std::size_t i)
  {
    double field = 0.0;
    for (std::uint32_t j : neighbours[i]) field += sites[j].capacity * theta[j];
    return field;
  };

  auto relax = [&](std::vector<double> &theta, double mu)
  {
    // The iteration has converged where every occupancy is where its own equation puts it, to ten digits of that
    // occupancy. It was stopped where the largest change was below 1e-10 as a number: at the low pressures, where
    // every occupancy is below that, this held at the first pass, after one damped step, so that the dilute branch
    // was at 0.4 of its value coming up from nothing and stayed some percent off from point to point; the Henry
    // limit of the coupled model was then not that of the model without neighbours, which it is the same as.
    constexpr std::size_t maximumIterations = 1000uz;
    constexpr double mixing = 0.4;
    constexpr double tolerance = 1e-10;
    constexpr double smallest = 1e-300;  // (an occupancy below it is nought: the two are not told apart)
    for (std::size_t iteration = 0uz; iteration < maximumIterations; ++iteration)
    {
      bool converged = true;
      for (std::size_t i = 0uz; i < sites.size(); ++i)
      {
        const double field = fieldAt(theta, i);
        const double argument = std::clamp((mu - sites[i].energy - pairEnergy * field) / kT, -700.0, 700.0);
        const double target = 1.0 / (1.0 + std::exp(-argument));
        if (std::fabs(target - theta[i]) > tolerance * std::max({target, theta[i], smallest})) converged = false;
        theta[i] += mixing * (target - theta[i]);
      }
      if (converged) break;
    }
  };

  // Below the transition the equations have both a dilute and a filled solution and the iteration keeps
  // whichever it started nearest; the grand potential says which is the state and which the metastable
  // one, so both starts are relaxed and compared. This is the Maxwell construction of the per-site model,
  // done once for the whole graph instead of site by site.
  auto grandPotential = [&](const std::vector<double> &theta, double mu)
  {
    double omega = 0.0;
    for (std::size_t i = 0uz; i < sites.size(); ++i)
    {
      const double t = std::clamp(theta[i], 1e-300, 1.0 - 1e-16);
      const double capacity = sites[i].capacity;
      omega += capacity * (sites[i].energy - mu) * t;
      // (log1p: as log(1 - t) the second term is nought below t = 1e-16, where it is -t, of the size of the
      // first term over its logarithm)
      omega += capacity * kT * (t * std::log(t) + (1.0 - t) * std::log1p(-t));
      omega += 0.5 * pairEnergy * capacity * t * fieldAt(theta, i);
    }
    return omega;
  };

  // The pressure grid stops at 1e-30 even for the strongest binders.
  const std::vector<double> grid = relativePressureGrid(saturation, logHenry ? std::exp(std::min(*logHenry, 700.0)) : 0.0);
  model.isotherm.reserve(grid.size());

  if (!coupled)
  {
    for (double x : grid) model.isotherm.push_back(IsothermPoint{x, totalAt(x)});
    return model;
  }

  // Each branch is followed from the end where it is the only solution --- the dilute one from the bottom
  // of the pressure range upwards, the filled one from the top downwards --- so that neither is lost to
  // the other on the way through the transition. Every point then has both, and the one with the lower
  // grand potential is the state.
  const std::size_t points = grid.size();
  std::vector<double> ascendingLoading(points, 0.0);
  std::vector<double> ascendingPotential(points, 0.0);
  std::vector<double> descendingLoading(points, 0.0);
  std::vector<double> descendingPotential(points, 0.0);

  auto loadingOf = [&](const std::vector<double> &theta)
  {
    double n = 0.0;
    for (std::size_t i = 0uz; i < sites.size(); ++i) n += sites[i].capacity * theta[i];
    return n;
  };

  std::vector<double> theta(sites.size(), 0.0);
  for (std::size_t k = 0uz; k < points; ++k)
  {
    const double mu = chemicalPotential(grid[k]);
    relax(theta, mu);
    ascendingLoading[k] = loadingOf(theta);
    ascendingPotential[k] = grandPotential(theta, mu);
  }

  theta.assign(sites.size(), 1.0);
  for (std::size_t k = points; k-- > 0uz;)
  {
    const double mu = chemicalPotential(grid[k]);
    relax(theta, mu);
    descendingLoading[k] = loadingOf(theta);
    descendingPotential[k] = grandPotential(theta, mu);
  }

  for (std::size_t k = 0uz; k < points; ++k)
  {
    const bool dilute = ascendingPotential[k] <= descendingPotential[k];
    model.isotherm.push_back(IsothermPoint{grid[k], dilute ? ascendingLoading[k] : descendingLoading[k]});
  }

  return model;
}


BETSurfaceArea BETSurfaceArea::fromIsotherm(std::vector<IsothermPoint> isotherm, double mass, double cellVolume,
                                            double crossSection, double liquidVolume, WindowReading reading,
                                            bool nitrogenTPlot, double loadingAtP0)
{
  BETSurfaceArea result;
  result.isotherm = std::move(isotherm);
  applyWindowFit(result, mass, cellVolume, crossSection, liquidVolume, reading, nitrogenTPlot, loadingAtP0);
  return result;
}

BETSurfaceArea BETSurfaceArea::fromIsothermFixedWindow(std::vector<IsothermPoint> isotherm, double mass,
                                                       double cellVolume, double windowLow, double windowHigh,
                                                       double crossSection, double liquidVolume, double loadingAtP0)
{
  BETSurfaceArea result;
  result.isotherm = std::move(isotherm);
  if (result.isotherm.empty() || !(windowHigh > windowLow)) return result;

  result.saturationLoading = 0.0;
  for (const IsothermPoint &point : result.isotherm)
  {
    result.saturationLoading = std::max(result.saturationLoading, point.moleculesPerCell);
  }
  if (loadingAtP0 >= 0.0) result.saturationLoading = loadingAtP0;
  if (mass > 0.0 && liquidVolume > 0.0)
  {
    result.microporeVolume =
        result.saturationLoading * liquidVolume * cellVolumeToMillilitrePerGram / mass;
  }

  result.windowLow = windowLow;
  result.windowHigh = windowHigh;
  result.plateauReading = false;

  const LinearFit fit = fitLine(result.isotherm, windowLow, windowHigh);
  result.rSquared = fit.rSquared;
  if (!physicalLine(fit, result.saturationLoading)) return result;

  result.monolayerCapacity = 1.0 / (fit.slope + fit.intercept);
  result.cConstant = 1.0 + fit.slope / fit.intercept;
  const double betArea = result.monolayerCapacity * crossSection;
  if (mass > 0.0)
  {
    result.gravimetricArea = betArea * angstromSquaredToSquareMetrePerMol / mass;
  }
  if (cellVolume > 0.0)
  {
    result.volumetricArea = 1.0e4 * betArea / cellVolume;
  }
  return result;
}

// Between the three pressures the isotherm is read in the coordinates of BET: the parabola h(x) through the three
// values of y = x / (n (1 - x)). There n (1 - x)² = x (1 - x) / h(x), which is largest where
// (1 - 2 x) h = x (1 - x) h', and with h = h0 + h1 x + h2 x² that is (h1 + h2) x² + 2 h0 x - h0 = 0: at
//   x_m = 1 / (1 + sqrt(h(1) / h(0))),
// the BET expression with C = h(1) / h(0). For a BET isotherm h is its line and the point is exact, wherever the three
// pressures lie. (A parabola in logarithms through the same points gives the monolayer of a BET isotherm with C = 12
// that is tabulated at five pressures per decade 0.1% to 1.8% too low, depending on where the pressures fall.)
//
// A loading that changes by d ln n changes its y by -y d ln n, and h by that times its Lagrange polynomial L. With
// d x_m = -x_m (1 - x_m) / 2 (dh(1) / h(1) - dh(0) / h(0)) and the condition of the maximum,
//   d ln n_m = sum over the three of y [x_m (L(1) / h(1) - L(0) / h(0)) + L(x_m) / h(x_m)] d ln n.
std::optional<BETSurfaceArea::ThreePointMonolayer> BETSurfaceArea::monolayerPointThrough(const IsothermPoint &below,
                                                                                         const IsothermPoint &at,
                                                                                         const IsothermPoint &above)
{
  const std::array<double, 3> x{below.relativePressure, at.relativePressure, above.relativePressure};
  const std::array<double, 3> loading{below.moleculesPerCell, at.moleculesPerCell, above.moleculesPerCell};
  if (!(x[0] > 0.0) || !(x[2] < 1.0) || !(x[1] > x[0]) || !(x[2] > x[1])) return std::nullopt;
  // Three loadings that are amounts: each is divided by below. Only the middle one was looked at, and after the
  // division: a loading of nought or less, or one that is no number, at either of the two other pressures (the
  // isotherms that are read here have none, see 'onePerPressure'; a caller of this function may) gave a point
  // between the three out of an infinity or of a negative y.
  for (std::size_t j = 0; j < 3; ++j)
  {
    if (!isBoundedValue(x[j]) || !(loading[j] > 0.0) || !isBoundedValue(loading[j])) return std::nullopt;
  }
  std::array<double, 3> y{};
  for (std::size_t j = 0; j < 3; ++j) y[j] = x[j] / (loading[j] * (1.0 - x[j]));
  const auto lagrange = [&](double pressure)
  {
    return std::array<double, 3>{(pressure - x[1]) * (pressure - x[2]) / ((x[0] - x[1]) * (x[0] - x[2])),
                                 (pressure - x[0]) * (pressure - x[2]) / ((x[1] - x[0]) * (x[1] - x[2])),
                                 (pressure - x[0]) * (pressure - x[1]) / ((x[2] - x[0]) * (x[2] - x[1]))};
  };
  const auto h = [&](const std::array<double, 3> &basis)
  { return basis[0] * y[0] + basis[1] * y[1] + basis[2] * y[2]; };
  const auto atZero = lagrange(0.0), atOne = lagrange(1.0);

  // The point lies between the three pressures when the middle one holds the largest of the three products and h
  // stays positive there, and its loading lies between theirs. Otherwise the middle one is the point: three loadings
  // that scatter bend the parabola, and its point held up to 7% more than any of them.
  ThreePointMonolayer middle{x[1], loading[1], {0.0, 1.0, 0.0}};
  // The slope of x (1 - x) / h has the sign of h(0) (1 - x)² - h(1) x². It goes from positive to negative, at the
  // pressure that is computed below, only if h is positive at a pressure of nought and at a pressure of one. A
  // parabola through three positive values that is negative at both (the middle one of the three well above the two
  // others) has the same positive ratio, and that pressure is then where n (1 - x)² is smallest between the three:
  // it was given as the monolayer point. (That the middle product is the largest rules such a parabola out, so the
  // isotherms that are read here did not come to it; a caller with any three points did. A parabola that is
  // nought at a pressure of nought has no ratio to take.)
  if (!(h(atZero) > 0.0) || !(h(atOne) > 0.0)) return middle;
  const double ratio = h(atOne) / h(atZero);
  if (!(ratio > 0.0) || !isBoundedValue(ratio)) return middle;
  const double pressure = 1.0 / (1.0 + std::sqrt(ratio));
  if (!(pressure >= x[0]) || !(pressure <= x[2])) return middle;
  const auto atPoint = lagrange(pressure);
  const double value = h(atPoint);
  if (!(value > 0.0)) return middle;
  const double capacity = pressure / ((1.0 - pressure) * value);
  const auto [lowest, highest] = std::minmax({loading[0], loading[1], loading[2]});
  if (!(capacity >= lowest) || !(capacity <= highest)) return middle;

  ThreePointMonolayer point{pressure, capacity, {}};
  for (std::size_t j = 0; j < 3; ++j)
    point.weights[j] = y[j] * (pressure * (atOne[j] / h(atOne) - atZero[j] / h(atZero)) + atPoint[j] / value);
  return point;
}

std::optional<std::size_t> BETSurfaceArea::monolayerPointIndex(std::span<const IsothermPoint> points, double low,
                                                               double high)
{
  auto maxima = monolayerMaxima(points);
  std::erase_if(maxima, [&](const MonolayerMaximum &maximum)
                { return maximum.pressure < low || maximum.pressure > high; });
  const auto point = std::ranges::max_element(maxima, {}, &MonolayerMaximum::product);
  if (point == maxima.end()) return std::nullopt;
  return point->index;
}

BETSurfaceArea BETSurfaceArea::fromIsothermMonolayerPoint(std::vector<IsothermPoint> isotherm, double mass,
                                                          double cellVolume, const MonolayerPoint &reference,
                                                          double crossSection, double liquidVolume,
                                                          double loadingAtP0)
{
  BETSurfaceArea result;
  result.isotherm = std::move(isotherm);
  if (result.isotherm.empty() || !(reference.searchHigh > reference.searchLow)) return result;
  // (in order of pressure, as 'applyWindowFit' reads an isotherm)
  const auto byPressure = [](const IsothermPoint &a, const IsothermPoint &b)
  { return a.relativePressure < b.relativePressure; };
  if (std::ranges::all_of(result.isotherm,
                          [](const IsothermPoint &point) { return isFiniteValue(point.relativePressure); }) &&
      !std::ranges::is_sorted(result.isotherm, byPressure))
  {
    std::ranges::stable_sort(result.isotherm, byPressure);
  }

  result.saturationLoading = 0.0;
  for (const IsothermPoint &point : result.isotherm)
  {
    result.saturationLoading = std::max(result.saturationLoading, point.moleculesPerCell);
  }
  if (loadingAtP0 >= 0.0) result.saturationLoading = loadingAtP0;
  if (mass > 0.0 && liquidVolume > 0.0)
  {
    result.microporeVolume =
        result.saturationLoading * liquidVolume * cellVolumeToMillilitrePerGram / mass;
  }

  result.windowLow = reference.searchLow;
  result.windowHigh = reference.searchHigh;
  result.plateauReading = false;
  const auto means = onePerPressure(groupByPressure(result.isotherm));
  const auto index = monolayerPointIndex(means, reference.searchLow, reference.searchHigh);
  if (!index) return result;
  const auto point = monolayerPointThrough(means[*index - 1], means[*index], means[*index + 1]);
  if (!point) return result;

  result.monolayerPoint = reference;
  result.monolayerPoint->relativePressure = point->relativePressure;
  result.monolayerCapacity = point->capacity;
  const double ratio = 1.0 / point->relativePressure - 1.0;
  result.cConstant = ratio * ratio;
  const double betArea = result.monolayerCapacity * crossSection;
  if (mass > 0.0)
  {
    result.gravimetricArea = betArea * angstromSquaredToSquareMetrePerMol / mass;
  }
  if (cellVolume > 0.0)
  {
    result.volumetricArea = 1.0e4 * betArea / cellVolume;
  }
  return result;
}

double finiteLayerBETOccupancy(double relativePressure, double cConstant, double numberOfLayers)
{
  const double x = relativePressure;
  const double C = cConstant;
  const double layers = numberOfLayers;
  if (!(x > 0.0) || x >= 1.0) return 0.0;

  // Where C x is above one, both forms are taken with C x divided out of the numerator and the denominator, as
  // the Langmuir site above takes its own. C is a raw constant times the factor that anchors the model to the
  // Henry coefficient, the raw constant is held at the edge of the range of a double, and their product can
  // leave it: the quotient as written is then an infinity over an infinity. Divided through, C appears only
  // as (1 - x)/(C x), which goes quietly to nought.
  if (C * x > 1.0)
  {
    const double vacancy = (1.0 - x) / (C * x);
    if (!(layers > 0.0)) return 1.0 / ((1.0 - x) * (1.0 + vacancy));
    const double xN = std::pow(x, layers);
    const double denominator = (1.0 - x) * (vacancy + 1.0 - xN);
    if (!(denominator > 0.0)) return 0.0;
    return (1.0 - (layers + 1.0) * xN + layers * xN * x) / denominator;
  }

  if (!(layers > 0.0))
  {
    const double denom = (1.0 - x) * (1.0 - x + C * x);
    if (!(denom > 0.0)) return 0.0;
    return C * x / denom;
  }
  const double xN = std::pow(x, layers);
  const double numerator = C * x * (1.0 - (layers + 1.0) * xN + layers * xN * x);
  const double denominator = (1.0 - x) * (1.0 + (C - 1.0) * x - C * xN * x);
  if (!(std::fabs(denominator) > 0.0)) return 0.0;
  return numerator / denominator;
}

namespace
{
struct FiniteLayerCandidate
{
  double monolayer{0.0};
  double cConstant{0.0};
  // Finite sentinel: infinity comparisons are unsafe under this build's fast-math flags.
  double residual{1.0e300};
  bool ok{false};
};

FiniteLayerCandidate fitFiniteLayerAtFixedN(std::span<const IsothermPoint> points, double numberOfLayers,
                                            double saturationLoading)
{
  FiniteLayerCandidate best;
  if (points.size() < 3uz || !(numberOfLayers > 0.0)) return best;

  auto evaluate = [&](double c) -> FiniteLayerCandidate
  {
    FiniteLayerCandidate candidate;
    if (!(c > 0.0) || !isBoundedValue(c)) return candidate;

    double sumFN = 0.0;
    double sumFF = 0.0;
    double largestOccupancy = 0.0;
    for (const IsothermPoint &point : points)
    {
      const double f = finiteLayerBETOccupancy(point.relativePressure, c, numberOfLayers);
      if (!(f > 0.0) || !isBoundedValue(f)) return candidate;
      sumFN += f * point.moleculesPerCell;
      sumFF += f * f;
      largestOccupancy = std::max(largestOccupancy, f);
    }
    if (!(sumFF > 0.0)) return candidate;
    const double monolayer = sumFN / sumFF;
    if (!(monolayer > 0.0) || !isBoundedValue(monolayer)) return candidate;
    // A monolayer larger than the highest loading on the isotherm is unphysical, where the model has the
    // monolayer filled within the window. Where it has not (one layer: the Langmuir occupancy C x / (1 + C x) is
    // below one at every pressure) the monolayer is above every loading by construction, and held to this every
    // exact Langmuir isotherm was refused; there it is what the model puts at the top of the window that has to
    // stay under the highest loading.
    if (saturationLoading > 0.0 &&
        monolayer * std::min(1.0, largestOccupancy) > saturationLoading * (1.0 + 1.0e-9))
      return candidate;

    double residual = 0.0;
    for (const IsothermPoint &point : points)
    {
      const double f = finiteLayerBETOccupancy(point.relativePressure, c, numberOfLayers);
      const double delta = point.moleculesPerCell - monolayer * f;
      residual += delta * delta;
    }
    if (!isBoundedValue(residual)) return candidate;
    candidate.monolayer = monolayer;
    candidate.cConstant = c;
    candidate.residual = residual;
    candidate.ok = true;
    return candidate;
  };

  // Coarse log-grid over C, then ternary refine around the best decade.
  // Extra seeds near typical BET C values (fast-math + sparse log grids can miss a sharp n-layer minimum).
  constexpr int numberOfLogSteps = 120;
  const double logCMin = std::log(1.0e-2);
  const double logCMax = std::log(1.0e8);
  auto consider = [&](double c)
  {
    FiniteLayerCandidate candidate = evaluate(c);
    if (candidate.ok && (!best.ok || candidate.residual < best.residual))
    {
      best = candidate;
    }
  };
  for (int i = 0; i < numberOfLogSteps; ++i)
  {
    const double logC =
        logCMin + (logCMax - logCMin) * static_cast<double>(i) / static_cast<double>(numberOfLogSteps - 1);
    consider(std::exp(logC));
  }
  for (double cSeed : {0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 40.0, 60.0, 80.0, 100.0, 150.0, 200.0, 500.0, 1000.0,
                       5000.0, 1.0e4, 1.0e5})
  {
    consider(cSeed);
  }
  if (!best.ok) return best;

  // Refine from several starts (best coarse C and nearby decades).
  const double starts[3] = {best.cConstant, best.cConstant / 3.0, best.cConstant * 3.0};
  for (double start : starts)
  {
    if (!(start > 0.0)) continue;
    double low = std::max(1.0e-3, start / 10.0);
    double high = std::min(1.0e9, start * 10.0);
    for (int iter = 0; iter < 50; ++iter)
    {
      const double left = low + (high - low) / 3.0;
      const double right = high - (high - low) / 3.0;
      const FiniteLayerCandidate a = evaluate(left);
      const FiniteLayerCandidate b = evaluate(right);
      const double residualA = a.ok ? a.residual : 1.0e300;
      const double residualB = b.ok ? b.residual : 1.0e300;
      if (residualA < residualB)
      {
        high = right;
        if (a.ok && a.residual < best.residual) best = a;
      }
      else
      {
        low = left;
        if (b.ok && b.residual < best.residual) best = b;
      }
    }
  }
  return best;
}

double finiteLayerWindowCap(std::span<const IsothermPoint> isotherm)
{
  if (isotherm.empty()) return 0.0;
  double xMax = 0.0;
  for (const IsothermPoint &point : isotherm)
  {
    if (point.relativePressure > 0.0 && point.relativePressure < 1.0)
    {
      xMax = std::max(xMax, point.relativePressure);
    }
  }
  // Finite-layer BET needs the multilayer region; keep most of the tabulated span up to 0.90.
  return std::min(xMax, 0.90);
}

FiniteLayerBETFit finalizeFiniteLayerFit(const FiniteLayerCandidate &candidate, double numberOfLayers,
                                         double windowLow, double windowHigh, double mass, double cellVolume,
                                         double crossSection, std::span<const IsothermPoint> points)
{
  FiniteLayerBETFit result;
  if (!candidate.ok) return result;

  double mean = 0.0;
  for (const IsothermPoint &point : points)
  {
    mean += point.moleculesPerCell;
  }
  mean /= static_cast<double>(points.size());
  double totalSquares = 0.0;
  for (const IsothermPoint &point : points)
  {
    const double d = point.moleculesPerCell - mean;
    totalSquares += d * d;
  }

  result.ok = true;
  result.monolayerCapacity = candidate.monolayer;
  result.cConstant = candidate.cConstant;
  result.numberOfLayers = numberOfLayers;
  result.residualSumOfSquares = candidate.residual;
  result.rSquared = (totalSquares > 0.0) ? std::max(0.0, 1.0 - candidate.residual / totalSquares) : 1.0;
  result.windowLow = windowLow;
  result.windowHigh = windowHigh;

  const double betArea = result.monolayerCapacity * crossSection;
  if (mass > 0.0)
  {
    result.gravimetricArea = betArea * angstromSquaredToSquareMetrePerMol / mass;
  }
  if (cellVolume > 0.0)
  {
    result.volumetricArea = 1.0e4 * betArea / cellVolume;
  }
  return result;
}
}  // namespace

FiniteLayerBETFit fitFiniteLayerBET(std::span<const IsothermPoint> isotherm, double mass, double cellVolume,
                                    double crossSection, double liquidVolume)
{
  FiniteLayerBETFit result;
  if (isotherm.size() < 3uz || !(crossSection > 0.0)) return result;
  (void)liquidVolume;

  double saturationLoading = 0.0;
  double xMin = std::numeric_limits<double>::max();
  for (const IsothermPoint &point : isotherm)
  {
    saturationLoading = std::max(saturationLoading, point.moleculesPerCell);
    if (point.relativePressure > 0.0 && point.relativePressure < 1.0)
    {
      xMin = std::min(xMin, point.relativePressure);
    }
  }

  const double windowHigh = finiteLayerWindowCap(isotherm);
  if (!(windowHigh > 0.0) || !isBoundedValue(xMin)) return result;
  // Drop the deepest Henry decade so the residual is not dominated by the dilute wing. (A decade above the
  // lowest pressure, as said: taken as four decades below the top of the window, never below 9e-5, the knee of
  // a micropore that fills at 1e-6 was left out of the fit, and with it all that tells C from infinity.)
  const double windowLow = (10.0 * xMin < windowHigh) ? 10.0 * xMin : xMin;

  std::vector<IsothermPoint> points;
  points.reserve(isotherm.size());
  for (const IsothermPoint &point : isotherm)
  {
    if (point.relativePressure >= windowLow && point.relativePressure <= windowHigh &&
        point.moleculesPerCell > 0.0)
    {
      points.push_back(point);
    }
  }
  if (points.size() < 5uz) return result;

  // Cap n by how many monolayers the fill can hold. Langmuir n_m on a multilayer isotherm is only a
  // lower bound on n_max (it overestimates n_m), so keep a generous floor.
  FiniteLayerCandidate n1 = fitFiniteLayerAtFixedN(points, 1.0, saturationLoading);
  std::size_t nMax = 20uz;
  if (n1.ok && n1.monolayer > 0.0 && saturationLoading > 0.0)
  {
    nMax = static_cast<std::size_t>(
        std::clamp(std::ceil(2.0 * saturationLoading / n1.monolayer), 20.0, 40.0));
  }

  FiniteLayerCandidate best;
  double bestN = 0.0;
  for (std::size_t n = 1uz; n <= nMax; ++n)
  {
    FiniteLayerCandidate candidate = fitFiniteLayerAtFixedN(points, static_cast<double>(n), saturationLoading);
    if (candidate.ok && (!best.ok || candidate.residual < best.residual))
    {
      best = candidate;
      bestN = static_cast<double>(n);
    }
  }
  if (!best.ok) return result;
  return finalizeFiniteLayerFit(best, bestN, windowLow, windowHigh, mass, cellVolume, crossSection, points);
}

FiniteLayerBETFit fitFiniteLayerBETFixedLayers(std::span<const IsothermPoint> isotherm, double mass,
                                               double cellVolume, double numberOfLayers, double windowLow,
                                               double windowHigh, double crossSection, double liquidVolume)
{
  FiniteLayerBETFit result;
  if (isotherm.size() < 3uz || !(numberOfLayers > 0.0) || !(windowHigh > windowLow) || !(crossSection > 0.0))
  {
    return result;
  }
  (void)liquidVolume;

  double saturationLoading = 0.0;
  for (const IsothermPoint &point : isotherm)
  {
    saturationLoading = std::max(saturationLoading, point.moleculesPerCell);
  }

  std::vector<IsothermPoint> points;
  points.reserve(isotherm.size());
  for (const IsothermPoint &point : isotherm)
  {
    if (point.relativePressure >= windowLow && point.relativePressure <= windowHigh &&
        point.moleculesPerCell > 0.0)
    {
      points.push_back(point);
    }
  }
  if (points.size() < 3uz) return result;

  const FiniteLayerCandidate candidate = fitFiniteLayerAtFixedN(points, numberOfLayers, saturationLoading);
  return finalizeFiniteLayerFit(candidate, numberOfLayers, windowLow, windowHigh, mass, cellVolume, crossSection,
                                points);
}


BETSurfaceArea BETSurfaceArea::fromSamples(std::span<const SheetPatch> patches,
                                           std::span<const FilamentVoxel> filament, double henryMoleculesPerCell,
                                           double thermalEnergy, double heatOfLiquefaction, double mass,
                                           double cellVolume, double multilayerRoom, double filamentBoundaryArea)
{
  BETSurfaceArea result;
  result.multilayerRoom = multilayerRoom;

  struct Site
  {
    double capacity{0.0};
    double logRawC{0.0};
    bool multilayer{true};
  };

  std::vector<Site> sites;
  sites.reserve(patches.size() + filament.size());

  const double beta = (thermalEnergy > 0.0) ? 1.0 / thermalEnergy : 0.0;
  double sheetArea = 0.0;
  double sheetCapacity = 0.0;
  LogSum sheetHenryRaw;

  for (const SheetPatch &patch : patches)
  {
    if (!(patch.area > 0.0)) continue;
    Site site;
    site.capacity = patch.area / nitrogenCrossSection;
    site.multilayer = true;
    double energy = (patch.energy[0] + patch.energy[1] + patch.energy[2]) / 3.0;
    site.logRawC = (-energy - heatOfLiquefaction) * beta;
    sites.push_back(site);
    sheetArea += patch.area;
    sheetCapacity += site.capacity;
    sheetHenryRaw.add(site.capacity, site.logRawC);
  }

  bool geometricPacking = false;
  for (const FilamentVoxel &voxel : filament)
  {
    if (voxel.area > 0.0 || voxel.length > 0.0) geometricPacking = true;
  }

  LogSum filamentHenryRaw;
  bool filamentIsPlanar = false;
  for (const FilamentVoxel &voxel : filament)
  {
    if (!(voxel.volume > 0.0) && !(voxel.length > 0.0) && !(voxel.area > 0.0)) continue;
    // A 2-D merged well packs on the midplane (area / 16.2). A 1-D file packs along its length
    // (L / v_L^{1/3}). Volume / v_L is what remains when the caller only knows a blob of centres
    // (unit tests, or a filament that never grew a mesh). The tube of centres bounds none of them: it is
    // where a centre may sit, which along a file is thinner than the molecule itself.
    double cap = 0.0;
    if (voxel.area > 0.0)
    {
      cap = voxel.area / nitrogenCrossSection;
      filamentIsPlanar = true;
      result.filamentMidplaneCapacity += cap;
    }
    else if (voxel.length > 0.0)
    {
      cap = voxel.length / nitrogenLinearSpacing;
      result.filamentFileCapacity += cap;
    }
    else if (!geometricPacking)
    {
      cap = voxel.volume / nitrogenLiquidVolume;
      result.filamentBlobCapacity += cap;
    }
    if (!(cap > 0.0)) continue;
    result.filamentCapacity += cap;
    filamentHenryRaw.add(cap, (-voxel.energy - heatOfLiquefaction) * beta);
  }

  // The sheet and the filament read one pore two ways, so the filament keeps only the share of it the
  // sheet has not drawn. Without that, MFI's medial curve adds 30 molecules per cell of channel centre
  // line to the 21 its channel walls already carry and the model isotherm saturates at more than twice
  // the loading an explicit simulation reaches. The Henry weight shrinks with the capacity, so C is
  // unchanged and only the room behind it moves.
  const double unsheeted = unsheetedShareOfFilament(sheetArea, filamentBoundaryArea);
  result.filamentCapacity *= unsheeted;
  result.filamentFileCapacity *= unsheeted;
  result.filamentMidplaneCapacity *= unsheeted;
  result.filamentBlobCapacity *= unsheeted;

  if (result.filamentCapacity > 0.0)
  {
    // One merged-well site, one C. Per-voxel Langmuir lets the deepest voxel dominate henryRaw; f then
    // crushes every other voxel and the isotherm never saturates. A single site has C = Henry / n_fil
    // when there is no sheet, which is the Type I filling GCMC BET reads as n_m. Next to a contact
    // sheet the filament is more wall, not a deeper trap: using the sheet's C stops a core from
    // stealing the Henry match.
    Site site;
    site.capacity = result.filamentCapacity;
    site.multilayer = filamentIsPlanar && sheetArea > 0.0;
    site.logRawC = sheetCapacity > 0.0 ? *sheetHenryRaw.value - std::log(sheetCapacity)
                                       : *filamentHenryRaw.value + std::log(unsheeted) - std::log(site.capacity);
    sites.push_back(site);
  }

  LogSum henryRaw;
  for (const Site &site : sites) henryRaw.add(site.capacity, site.logRawC);
  const double logF = henryRaw.anchor(henryMoleculesPerCell);
  result.henryAnchor = std::exp(std::min(logF, 700.0));

  auto nOfX = [&](double x)
  {
    double n = 0.0;
    for (const Site &site : sites)
    {
      const double C = std::exp(std::min(700.0, logF + site.logRawC));
      n += site.capacity * (site.multilayer ? betOccupancy(x, C, multilayerRoom) : langmuirOccupancy(x, C));
    }
    return n;
  };

  double saturation = 0.0;
  for (const Site &site : sites) saturation += site.capacity;

  const std::vector<double> grid = relativePressureGrid(saturation, henryMoleculesPerCell);
  result.isotherm.reserve(grid.size());
  for (double x : grid)
  {
    result.isotherm.push_back(IsothermPoint{x, nOfX(x)});
  }

  applyWindowFit(result, mass, cellVolume, nitrogenCrossSection, nitrogenLiquidVolume, WindowReading::Model);

  auto gravimetricOf = [&](double molecules)
  {
    return (mass > 0.0) ? molecules * nitrogenCrossSection * angstromSquaredToSquareMetrePerMol / mass : 0.0;
  };
  result.sheetCapacity = sheetCapacity;
  result.sheetGravimetricArea = gravimetricOf(sheetCapacity);
  result.filamentFileGravimetricArea = gravimetricOf(result.filamentFileCapacity);
  result.filamentMidplaneGravimetricArea = gravimetricOf(result.filamentMidplaneCapacity);

  return result;
}
