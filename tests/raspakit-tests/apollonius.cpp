#include <gtest/gtest.h>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <format>
#include <functional>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <random>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

import double3;
import double3x3;
import int3;
import skapolloniusdiagram;
import skvoronoi;

namespace
{
// Clearance min_j(|x - x_j| - r_j) over every site and its 27 nearest images. The Apollonius
// diagram is defined entirely by this field, so it is the reference every test measures against.
double clearanceAt(const double3x3& cell, const std::vector<double3>& fractionalPositions,
                   const std::vector<double>& radii, const double3& fractional)
{
  double clearance = std::numeric_limits<double>::max();
  for (std::size_t j = 0; j < fractionalPositions.size(); ++j)
  {
    double3 delta = fractionalPositions[j] - fractional;
    delta -= double3(std::round(delta.x), std::round(delta.y), std::round(delta.z));
    clearance = std::min(clearance, (cell * delta).length() - radii[j]);
  }
  return clearance;
}

// Clearance without the minimum-image shortcut. Rounding the fractional difference finds the nearest
// image only in a cell that is not far from orthogonal, so in a skewed cell the images are scanned
// outright. Slow, and meant for checking a skewed cell against something that cannot itself be wrong.
double clearanceByScan(const double3x3& cell, const std::vector<double3>& fractionalPositions,
                       const std::vector<double>& radii, const double3& fractional, int reach)
{
  double clearance = std::numeric_limits<double>::max();
  for (std::size_t j = 0; j < fractionalPositions.size(); ++j)
    for (int dx = -reach; dx <= reach; ++dx)
      for (int dy = -reach; dy <= reach; ++dy)
        for (int dz = -reach; dz <= reach; ++dz)
        {
          double3 delta = fractionalPositions[j] + double3(dx, dy, dz) - fractional;
          clearance = std::min(clearance, (cell * delta).length() - radii[j]);
        }
  return clearance;
}

struct RandomSites
{
  double3x3 cell;
  std::vector<double3> fractionalPositions;
  std::vector<double> radii;
};

// Three sites on one line, the middle one then pushed across that line by `displacement`, so that zero gives
// exactly collinear centres and a small value gives nearly collinear ones. Their trisector is a circle about
// the line, or nearly one, and two further sites are laid against it to cut known arcs out, which leaves four
// vertices on it and two edges. The rest of the cell is filled in so that the diagram about the circle is a
// diagram and not a few sites in a void; no filler may come within reach of the circle, or it would cut it too.
//
// The circle is known in closed form when the centres are collinear. With the sites at -a, 0 and +a along the
// line and radii r, s and r, the outer two being alike puts the trisector in the plane through the middle
// site across the line, and equating the clearance to an outer site and to the middle one there fixes the
// radius as (a^2 - (r - s)^2) / 2(r - s).
struct CollinearSites
{
  double3x3 cell;
  std::vector<double3> fractionalPositions;
  std::vector<double> radii;
  double3 origin;  // the centre of the circle
  double circleRadius;
  double clearance;          // the clearance all along the circle
  std::vector<double> ends;  // azimuths of the four vertices, sorted
};

CollinearSites makeNearlyCollinearSites(double displacement)
{
  CollinearSites sites;
  double edge = 30.0;
  sites.cell = double3x3(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge));
  sites.origin = double3(15.0, 15.0, 15.0);

  double a = 3.0;
  double outer = 2.0;
  double middle = 1.0;
  sites.circleRadius = (a * a - (outer - middle) * (outer - middle)) / (2.0 * (outer - middle));
  sites.clearance = sites.circleRadius - middle;

  std::vector<double3> positions{sites.origin + double3(0.0, 0.0, -a), sites.origin + double3(0.0, displacement, 0.0),
                                 sites.origin + double3(0.0, 0.0, a)};
  sites.radii = {outer, middle, outer};

  // A site off the axis at azimuth `azimuth`, `reach` from the axis and `height` above the circle's plane,
  // stands nearer than the circle's own clearance over an arc about its azimuth, so it cuts that arc out and
  // leaves the two ends of it as vertices. Solving |x(angle) - site| = clearance + radius gives them.
  auto addCuttingSite = [&](double azimuth, double reach, double height, double radius)
  {
    positions.push_back(sites.origin + double3(reach * std::cos(azimuth), reach * std::sin(azimuth), height));
    sites.radii.push_back(radius);
    double tangent = sites.clearance + radius;
    double meeting = (sites.circleRadius * sites.circleRadius + reach * reach + height * height - tangent * tangent) /
                     (2.0 * sites.circleRadius);
    double half = std::acos(meeting / reach);
    sites.ends.push_back(azimuth - half);
    sites.ends.push_back(azimuth + half);
  };
  addCuttingSite(0.0, 6.0, 2.0, 1.0);
  addCuttingSite(std::numbers::pi, 6.5, -1.5, 1.1);
  std::sort(sites.ends.begin(), sites.ends.end());

  auto distanceToCircle = [&](const double3& point)
  {
    double smallest = std::numeric_limits<double>::max();
    for (int dx = -1; dx <= 1; ++dx)
      for (int dy = -1; dy <= 1; ++dy)
        for (int dz = -1; dz <= 1; ++dz)
        {
          double3 offset = point + sites.cell * double3(dx, dy, dz) - sites.origin;
          double across = std::sqrt(offset.x * offset.x + offset.y * offset.y) - sites.circleRadius;
          smallest = std::min(smallest, std::sqrt(across * across + offset.z * offset.z));
        }
    return smallest;
  };

  std::mt19937 engine(20260726u);
  std::uniform_real_distribution<double> coordinate(0.0, edge);
  std::uniform_real_distribution<double> size(0.8, 1.6);
  while (sites.radii.size() < 24)
  {
    double3 candidate(coordinate(engine), coordinate(engine), coordinate(engine));
    double radius = size(engine);
    if (distanceToCircle(candidate) < sites.clearance + radius + 0.3) continue;
    bool clear = true;
    for (std::size_t j = 0; j < sites.radii.size(); ++j)
    {
      double3 separation = candidate - positions[j];
      for (std::size_t k = 0; k < 3; ++k) separation[k] -= edge * std::round(separation[k] / edge);
      if (separation.length() < radius + sites.radii[j] + 0.3) clear = false;
    }
    if (!clear) continue;
    positions.push_back(candidate);
    sites.radii.push_back(radius);
  }

  for (const double3& position : positions) sites.fractionalPositions.push_back(sites.cell.inverse() * position);
  return sites;
}

// The points of a trisector at one clearance, solved independently of the module: two of the tangency
// conditions are subtracted to give planes, and the remaining sphere is intersected with their line.
// Used to confirm from outside that a reported ring really is a curve of equal clearance.
std::vector<double3> trisectorAtClearance(const std::array<double3, 3>& centres, const std::array<double, 3>& radii,
                                          double clearance)
{
  double reference = radii[0] + clearance;
  if (reference < 0.0) return {};

  std::array<double3, 2> normals;
  std::array<double, 2> offsets;
  for (std::size_t i = 0; i < 2; ++i)
  {
    normals[i] = 2.0 * (centres[i + 1] - centres[0]);
    offsets[i] = (double3::dot(centres[i + 1], centres[i + 1]) - radii[i + 1] * radii[i + 1]) -
                 (double3::dot(centres[0], centres[0]) - radii[0] * radii[0]) -
                 2.0 * (radii[i + 1] - radii[0]) * clearance;
  }

  double3 direction = double3::cross(normals[0], normals[1]);
  if (direction.length() < 1.0e-12) return {};
  double3x3 matrix(double3(normals[0].x, normals[1].x, direction.x), double3(normals[0].y, normals[1].y, direction.y),
                   double3(normals[0].z, normals[1].z, direction.z));
  double3 base = matrix.inverse() * double3(offsets[0], offsets[1], 0.0);

  double3 delta = base - centres[0];
  double a = double3::dot(direction, direction);
  double b = 2.0 * double3::dot(delta, direction);
  double c = double3::dot(delta, delta) - reference * reference;
  double discriminant = b * b - 4.0 * a * c;
  if (discriminant < 0.0) return {};

  double root = std::sqrt(discriminant);
  return {base + ((-b + root) / (2.0 * a)) * direction, base + ((-b - root) / (2.0 * a)) * direction};
}

// The bisector of two sites is one sheet of a hyperboloid of revolution about the axis through their
// centres, so it is parametrised by the shared clearance and an angle about that axis: at each clearance
// the two tangent spheres meet in a circle. This returns a point of that circle, or nothing where the
// clearance is below the apex and the circle does not exist.
std::optional<double3> bisectorPoint(const double3& firstCentre, double firstRadius, const double3& secondCentre,
                                     double secondRadius, double clearance, double angle)
{
  double firstDistance = firstRadius + clearance;
  double secondDistance = secondRadius + clearance;
  if (firstDistance < 0.0 || secondDistance < 0.0) return std::nullopt;

  double3 axis = secondCentre - firstCentre;
  double separation = axis.length();
  if (separation < 1.0e-12) return std::nullopt;
  axis = (1.0 / separation) * axis;

  double along = (separation * separation + firstDistance * firstDistance - secondDistance * secondDistance) /
                 (2.0 * separation);
  double radialSquared = firstDistance * firstDistance - along * along;
  if (radialSquared < 0.0) return std::nullopt;
  double radial = std::sqrt(radialSquared);

  double3 reference = std::abs(axis.x) < 0.9 ? double3(1.0, 0.0, 0.0) : double3(0.0, 1.0, 0.0);
  double3 first = double3::cross(axis, reference);
  first = (1.0 / first.length()) * first;
  double3 second = double3::cross(axis, first);

  return firstCentre + along * axis + (radial * std::cos(angle)) * first + (radial * std::sin(angle)) * second;
}

// How many separate regions of a pair's bisector sheet belong to the diagram, counted on the sheet itself
// rather than from the edges the diagram found. The sheet is swept in clearance and angle; a sample
// belongs to the diagram when no third site is nearer than the clearance the pair shares there. The
// regions are the connected components of those samples, with the angle wrapping and the whole apex row
// treated as the single point it is.
std::size_t bisectorRegions(const double3x3& cell, const std::vector<double3>& fractionalPositions,
                            const std::vector<double>& radii, std::size_t first, std::size_t second,
                            const int3& secondImage, double clearanceSpan, std::size_t clearanceSteps,
                            std::size_t angleSteps, bool& reachedSpanEnd)
{
  double3 firstCentre = cell * fractionalPositions[first];
  double3 secondCentre =
      cell * (fractionalPositions[second] + double3(secondImage.x, secondImage.y, secondImage.z));

  // The apex, where the circle shrinks to a point, is the lowest clearance the sheet reaches.
  double low = -std::min(radii[first], radii[second]);
  double high = low + clearanceSpan;
  if (!bisectorPoint(firstCentre, radii[first], secondCentre, radii[second], high, 0.0).has_value()) return 0;
  for (std::size_t step = 0; step < 60; ++step)
  {
    double middle = 0.5 * (low + high);
    if (bisectorPoint(firstCentre, radii[first], secondCentre, radii[second], middle, 0.0).has_value())
      high = middle;
    else
      low = middle;
  }
  double apex = high;

  std::vector<char> inside(clearanceSteps * angleSteps, 0);
  for (std::size_t row = 0; row < clearanceSteps; ++row)
  {
    double clearance = apex + clearanceSpan * static_cast<double>(row) / static_cast<double>(clearanceSteps - 1);
    for (std::size_t column = 0; column < angleSteps; ++column)
    {
      double angle = 2.0 * std::numbers::pi * static_cast<double>(column) / static_cast<double>(angleSteps);
      std::optional<double3> point =
          bisectorPoint(firstCentre, radii[first], secondCentre, radii[second], clearance, angle);
      if (!point.has_value()) continue;
      double3 fractional = cell.inverse() * point.value();
      if (clearanceAt(cell, fractionalPositions, radii, fractional) > clearance - 1.0e-9)
        inside[row * angleSteps + column] = 1;
    }
  }

  // If the sweep still finds the diagram on its last row it has not covered the whole sheet, and any
  // count taken from it would be meaningless.
  reachedSpanEnd = false;
  for (std::size_t column = 0; column < angleSteps; ++column)
    if (inside[(clearanceSteps - 1) * angleSteps + column]) reachedSpanEnd = true;

  std::vector<std::size_t> parent(inside.size());
  for (std::size_t node = 0; node < parent.size(); ++node) parent[node] = node;
  std::function<std::size_t(std::size_t)> find = [&](std::size_t node)
  {
    while (parent[node] != node) node = parent[node] = parent[parent[node]];
    return node;
  };
  auto join = [&](std::size_t left, std::size_t right)
  {
    if (!inside[left] || !inside[right]) return;
    std::size_t a = find(left);
    std::size_t b = find(right);
    if (a != b) parent[a] = b;
  };

  for (std::size_t row = 0; row < clearanceSteps; ++row)
    for (std::size_t column = 0; column < angleSteps; ++column)
    {
      std::size_t node = row * angleSteps + column;
      join(node, row * angleSteps + (column + 1) % angleSteps);
      if (row + 1 < clearanceSteps) join(node, (row + 1) * angleSteps + column);
      if (row == 0) join(node, 0);  // the apex row is one point
    }

  // A sample or two clinging to the rim of a region is the grid failing to resolve its boundary, not a
  // region of its own: such specks come and go as the grid is refined, while a real region grows with it.
  // Anything this small is therefore not counted.
  constexpr std::size_t smallestRegion = 4;
  std::map<std::size_t, std::size_t> sizes;
  for (std::size_t node = 0; node < inside.size(); ++node)
    if (inside[node]) ++sizes[find(node)];
  std::size_t regions = 0;
  for (const auto& [root, size] : sizes)
    if (size >= smallestRegion) ++regions;
  return regions;
}

RandomSites makeRandomSites(double edge, std::size_t count, unsigned seed, double minimumRadius, double maximumRadius)
{
  RandomSites sites;
  sites.cell = double3x3(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge));
  std::mt19937 generator(seed);
  std::uniform_real_distribution<double> uniform(0.0, 1.0);
  std::uniform_real_distribution<double> radius(minimumRadius, maximumRadius);
  for (std::size_t i = 0; i < count; ++i)
  {
    sites.fractionalPositions.push_back(double3(uniform(generator), uniform(generator), uniform(generator)));
    sites.radii.push_back(radius(generator));
  }
  return sites;
}
}  // namespace

// The tangent-sphere primitive, against an analytic reference.
TEST(apollonius, tangent_sphere_closed_form)
{
  // Regular tetrahedron of equal spheres: the tangent sphere sits at the circumcentre, here the
  // origin, with radius the circumradius less the common atom radius.
  std::array<double3, 4> centres{double3(1.0, 1.0, 1.0), double3(1.0, -1.0, -1.0), double3(-1.0, 1.0, -1.0),
                                 double3(-1.0, -1.0, 1.0)};
  std::array<double, 4> equal{0.5, 0.5, 0.5, 0.5};

  std::vector<SKApolloniusTangentSphere> spheres = skApolloniusTangentSpheres(centres, equal);
  ASSERT_EQ(spheres.size(), 1u);
  EXPECT_NEAR(spheres[0].radius, std::sqrt(3.0) - 0.5, 1.0e-12);
  EXPECT_NEAR(spheres[0].centre.length(), 0.0, 1.0e-12);

  // Unequal radii have no simple reference, so assert the defining property: the solution must
  // touch all four spheres from outside.
  std::array<double, 4> unequal{0.9, 0.4, 0.6, 0.25};
  std::vector<SKApolloniusTangentSphere> weighted = skApolloniusTangentSpheres(centres, unequal);
  EXPECT_FALSE(weighted.empty());
  for (const SKApolloniusTangentSphere& sphere : weighted)
    for (std::size_t i = 0; i < 4; ++i)
      EXPECT_NEAR((sphere.centre - centres[i]).length(), unequal[i] + sphere.radius, 1.0e-9);

  // Coplanar centres leave the tangent sphere undetermined along the plane normal.
  std::array<double3, 4> coplanar{double3(0.0, 0.0, 0.0), double3(1.0, 0.0, 0.0), double3(0.0, 1.0, 0.0),
                                  double3(1.0, 1.0, 0.0)};
  EXPECT_TRUE(skApolloniusTangentSpheres(coplanar, equal).empty());
}

// Points sampled along an edge must lie on the trisector curve of its three sites, meaning the
// sphere there touches all three. This is what makes edge geometry exact rather than interpolated.
TEST(apollonius, trisector_points_are_tangent_to_three_sites)
{
  std::array<double3, 3> centres{double3(0.0, 0.0, 0.0), double3(4.0, 0.0, 0.0), double3(1.5, 3.5, 0.0)};
  std::array<double, 3> radii{1.2, 0.7, 0.9};
  double3 from(1.8, 1.0, -2.5);
  double3 to(1.8, 1.0, 2.5);

  std::size_t sampled = 0;
  for (std::size_t s = 0; s <= 10; ++s)
  {
    double parameter = static_cast<double>(s) / 10.0;
    std::optional<SKApolloniusTangentSphere> point =
        skApolloniusTrisectorPoint(centres, radii, from, to, parameter);
    if (!point.has_value()) continue;
    ++sampled;
    for (std::size_t i = 0; i < 3; ++i)
      EXPECT_NEAR((point->centre - centres[i]).length(), radii[i] + point->radius, 1.0e-9);
  }
  EXPECT_GT(sampled, 8u);
}

// Every vertex must be exactly what it claims: tangent to its four sites, and empty of all others.
// Emptiness is the certification the construction promises, so it is checked here independently.
TEST(apollonius, every_vertex_is_tangent_and_empty)
{
  RandomSites sites = makeRandomSites(14.0, 40, 5, 0.4, 2.2);
  SKApolloniusDiagram diagram =
      SKApolloniusDiagram::create(sites.cell, sites.fractionalPositions, sites.radii);
  ASSERT_FALSE(diagram.vertices.empty());

  for (const SKApolloniusVertex& vertex : diagram.vertices)
  {
    // Four sites, or more where a sphere happens to touch more, and the tangency must hold for all of them.
    EXPECT_GE(vertex.siteIndices.size(), 4u);
    for (std::size_t s = 0; s < vertex.siteIndices.size(); ++s)
    {
      double3 image = sites.cell * (double3::fract(sites.fractionalPositions[vertex.siteIndices[s]]) +
                                    double3(vertex.siteImages[s].x, vertex.siteImages[s].y, vertex.siteImages[s].z));
      EXPECT_NEAR((vertex.position - image).length(), sites.radii[vertex.siteIndices[s]] + vertex.radius, 1.0e-7);
    }

    // The clearance at the vertex equals its radius exactly when nothing intrudes.
    double3 fractional = sites.cell.inverse() * vertex.position;
    EXPECT_NEAR(clearanceAt(sites.cell, sites.fractionalPositions, sites.radii, fractional), vertex.radius, 1.0e-7);
  }
}

// With equal radii the clearance and power orderings agree, so the Apollonius diagram is the
// ordinary Voronoi diagram. Its deepest vertex must then match the radical construction exactly,
// which ties the new code to the existing one at the point where they must agree.
TEST(apollonius, equal_radii_reduce_to_ordinary_voronoi)
{
  RandomSites sites = makeRandomSites(12.0, 30, 9, 1.0, 1.0);
  SKApolloniusDiagram diagram =
      SKApolloniusDiagram::create(sites.cell, sites.fractionalPositions, sites.radii);
  ASSERT_FALSE(diagram.vertices.empty());

  SKVoronoi radical(sites.cell, sites.fractionalPositions, sites.radii);
  std::vector<SKVoronoiCell> cells = radical.computeAllCells();

  double radicalDeepest = 0.0;
  for (const SKVoronoiCell& cell : cells)
    for (const double3& vertex : cell.verticesCartesian)
      radicalDeepest = std::max(radicalDeepest, vertex.length() - sites.radii[cell.siteIndex]);

  EXPECT_NEAR(diagram.largestEmptySphereRadius(), radicalDeepest, 1.0e-6);
}

// The complex closes as far as the free region permits.
//
// Three causes of earlier failures were found by following the literature, and are worth recording
// because each was a wrong model of the structure rather than a coding slip.
//
// First, a vertex is not identified by its four sites. A quadruple admits two tangent spheres, the
// two roots of the quadratic, and both can be empty, giving two distinct vertices: Kamarianakis
// ("Predicates of the 3D Apollonius Diagram", arXiv:2007.06658) writes them v_ijkl and v_ikjl and
// separates them by the orientation of the tetrahedron of tangency points, and Wang et al. ("Robust
// Computation of 3D Apollonius Diagrams", CGF 39(7) 2020) call the same thing a Type II quadruple in
// their Theorem 4. Keying on the sites alone collided the two and dropped one.
//
// Second, a triple does not carry exactly two vertices, so pairing them off arbitrarily is wrong.
// Kamarianakis analyses trisectors bounding three vertices (Section 2.7.6, Case C) and orders them
// with an Order predicate. Here the vertices are ordered along the trisector, which Wang et al.
// Theorem 5 shows is a planar curve, either an open branch or a closed loop, and consecutive ones are
// paired; which arcs are real is then settled by the direction each edge leaves its vertex, from the
// tangent of their Theorem 5 and the marching test of their Equations 26 to 27.
//
// Third, and the reason this test asserts a weaker identity than Euler's formula: only tangency
// solutions of non-negative radius are kept, since a probe cannot occupy a sphere of negative radius.
// That restricts the diagram to the free region and clips it against the boundary of the union of the
// spheres. On this input exactly one quadruple, whose two roots are -15.2 and -28.8, has its vertex
// inside the spheres; its four triples are therefore each left with one end, and the four vertices at
// the other ends are legitimately three-valent. Euler's formula counts that vertex and those arcs and
// so does not apply. `truncatedTriples` records the clipping.
TEST(apollonius, complex_closes_on_well_behaved_sites)
{
  RandomSites sites = makeRandomSites(14.0, 40, 5, 0.4, 2.2);
  SKApolloniusDiagram diagram =
      SKApolloniusDiagram::create(sites.cell, sites.fractionalPositions, sites.radii);

  EXPECT_EQ(diagram.verification.unpairedTriples, 0u);
  EXPECT_TRUE(diagram.verification.isComplete());

  // Every vertex is four-valent except where a clipped arc leaves it one short, and each clipped arc
  // accounts for exactly one such shortfall.
  EXPECT_EQ(diagram.verification.verticesOfFullValence + diagram.verification.truncatedTriples,
            diagram.verification.vertexCount);

  // An open face can only be one bordering a clipped arc, and an arc borders the three bisector
  // patches of the three pairs among its sites.
  EXPECT_LE(diagram.verification.unclosedFaces, diagram.verification.truncatedSheets);
}

// Over all of space nothing is clipped, so the identities that the free-region diagram can only
// satisfy up to its truncation must hold outright: no triple is left with one end, every vertex is
// four-valent, and Euler's formula closes on the 3-torus.
TEST(apollonius, entire_space_diagram_closes_exactly)
{
  RandomSites sites = makeRandomSites(14.0, 40, 5, 0.4, 2.2);
  SKApolloniusDiagram diagram = SKApolloniusDiagram::create(sites.cell, sites.fractionalPositions, sites.radii, 1,
                                                           SKApolloniusRegion::EntireSpace);

  EXPECT_EQ(diagram.verification.truncatedTriples, 0u);
  EXPECT_EQ(diagram.verification.unpairedTriples, 0u);
  EXPECT_EQ(diagram.verification.unclosedFaces, 0u);
  EXPECT_EQ(diagram.verification.verticesOfFullValence, diagram.verification.vertexCount);
  EXPECT_TRUE(diagram.verification.isComplete());

  // V - E + F - C = 0 for a cell complex on the 3-torus. Faces are stored once per owning site, so
  // each geometric patch is counted twice. These sites need no ring, so every edge here runs between two
  // vertices; the count holds with a ring too, as the test on those sites shows.
  EXPECT_EQ(diagram.verification.vertexlessLoops, 0u);
  std::size_t v = diagram.vertices.size();
  std::size_t e = diagram.edges.size();
  std::size_t f = diagram.faces.size() / 2;
  std::size_t c = 0;
  for (const SKApolloniusCell& cell : diagram.cells)
    if (!cell.isEmpty) ++c;
  // Four-valence everywhere forces exactly two edge-ends per vertex per pair, so this is exact.
  EXPECT_EQ(e, 2 * v);

  // A bisector patch carrying no vertex at all cannot appear in a structure assembled from vertices.
  // Wang et al. call these face humps and closed vertexless edges (Sections 4.2 and 5.5) and report
  // that their own sweep misses them as well. Their number is measured here independently of the
  // diagram, by sampling: the two sites of least clearance at a point are Apollonius neighbours there
  // and so must share a patch. Euler's formula then has to close once they are counted back in.
  // A patch is named by its two sites and the lattice shift between them, so that a patch between a
  // site and its own image counts too, and so that the naming does not depend on which end is read
  // first.
  using PatchKey = std::tuple<std::size_t, std::size_t, int, int, int>;
  auto canonicalPatch = [](std::size_t i, std::size_t j, int dx, int dy, int dz)
  {
    if (i < j) return PatchKey{i, j, dx, dy, dz};
    if (j < i) return PatchKey{j, i, -dx, -dy, -dz};
    if (std::make_tuple(dx, dy, dz) < std::make_tuple(-dx, -dy, -dz)) return PatchKey{i, i, -dx, -dy, -dz};
    return PatchKey{i, i, dx, dy, dz};
  };

  std::set<PatchKey> sampledPatches;
  std::mt19937 engine(7);
  std::uniform_real_distribution<double> uniform(0.0, 1.0);
  for (std::size_t sample = 0; sample < 20000; ++sample)
  {
    double3 point = sites.cell * double3(uniform(engine), uniform(engine), uniform(engine));
    double best = std::numeric_limits<double>::max();
    double second = std::numeric_limits<double>::max();
    std::size_t bestSite = 0;
    std::size_t secondSite = 0;
    int3 bestImage(0, 0, 0);
    int3 secondImage(0, 0, 0);
    for (std::size_t i = 0; i < sites.radii.size(); ++i)
      for (int dx = -1; dx <= 1; ++dx)
        for (int dy = -1; dy <= 1; ++dy)
          for (int dz = -1; dz <= 1; ++dz)
          {
            double3 centre = sites.cell * (sites.fractionalPositions[i] + double3(dx, dy, dz));
            double clearance = (point - centre).length() - sites.radii[i];
            if (clearance < best)
            {
              second = best;
              secondSite = bestSite;
              secondImage = bestImage;
              best = clearance;
              bestSite = i;
              bestImage = int3(dx, dy, dz);
            }
            else if (clearance < second)
            {
              second = clearance;
              secondSite = i;
              secondImage = int3(dx, dy, dz);
            }
          }
    sampledPatches.insert(canonicalPatch(bestSite, secondSite, secondImage.x - bestImage.x,
                                         secondImage.y - bestImage.y, secondImage.z - bestImage.z));
  }

  std::set<PatchKey> diagramPatches;
  for (const SKApolloniusFace& face : diagram.faces)
    diagramPatches.insert(
        canonicalPatch(face.site1, face.site2, face.site2Image.x, face.site2Image.y, face.site2Image.z));

  std::size_t vertexlessPatches = 0;
  for (const PatchKey& patch : sampledPatches)
    if (!diagramPatches.contains(patch)) ++vertexlessPatches;

  std::int64_t characteristic = static_cast<std::int64_t>(v) - static_cast<std::int64_t>(e) +
                                static_cast<std::int64_t>(f) - static_cast<std::int64_t>(c);
  EXPECT_EQ(vertexlessPatches, 0u);
  EXPECT_EQ(characteristic, 0);
}

// A trisector on which no fourth site ever intrudes is a closed curve carrying no vertex at all, so
// nothing that starts from vertices can reach it. These sites hold one: three overlapping spheres whose
// shared clearance runs from -1.7083 to -1.0515, a ring buried inside the spheres and therefore part of
// the diagram over the entire space but not of the free-region one.
TEST(apollonius, closed_trisector_without_vertices_is_found)
{
  double edge = 12.0;
  double3x3 cell(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge));
  std::vector<double3> positions{double3(9.971800, 4.331360, 8.432872),  double3(10.321425, 7.695810, 6.580359),
                                 double3(9.147761, 8.595773, 5.606025),  double3(6.869507, 8.955868, 0.762767),
                                 double3(7.762513, 8.832686, 4.785106),  double3(6.086190, 2.744648, 7.802330)};
  std::vector<double> radii{5.842063, 2.142922, 3.045569, 5.403876, 3.532705, 2.818056};

  std::vector<double3> fractionalPositions;
  for (const double3& position : positions) fractionalPositions.push_back((1.0 / edge) * position);

  SKApolloniusDiagram diagram =
      SKApolloniusDiagram::create(cell, fractionalPositions, radii, 1, SKApolloniusRegion::EntireSpace);

  EXPECT_EQ(diagram.verification.vertexlessLoops, 1u);
  EXPECT_EQ(diagram.verification.ringsOfUncertainFace, 0u);

  std::vector<std::size_t> loops;
  for (std::size_t e = 0; e < diagram.edges.size(); ++e)
    if (diagram.edges[e].isLoop) loops.push_back(e);
  ASSERT_EQ(loops.size(), 1u);

  const SKApolloniusEdge& ring = diagram.edges[loops.front()];
  EXPECT_EQ(ring.from, std::numeric_limits<std::size_t>::max());
  EXPECT_EQ(ring.to, std::numeric_limits<std::size_t>::max());
  EXPECT_GT(ring.length, 0.0);
  EXPECT_NEAR(ring.bottleneckRadius, -1.708260, 1.0e-6);

  // The ring is buried, so its clearance is negative throughout and no probe travels it. That is why it
  // belongs to the diagram over the entire space alone.
  EXPECT_LT(ring.bottleneckRadius, 0.0);

  std::array<double3, 3> centres;
  std::array<double, 3> ringRadii;
  for (std::size_t s = 0; s < 3; ++s)
  {
    centres[s] = positions[ring.siteIndices[s]] + cell * double3(ring.siteImages[s].x, ring.siteImages[s].y,
                                                                ring.siteImages[s].z);
    ringRadii[s] = radii[ring.siteIndices[s]];
  }

  // Confirm from outside that the curve is what the diagram claims: at its narrowest the two branches
  // have met, above that it has two points, and at every one of them the three sites share the clearance
  // and no other site undercuts it. That last part is what makes the ring vertexless.
  EXPECT_TRUE(trisectorAtClearance(centres, ringRadii, ring.bottleneckRadius - 1.0e-4).empty());

  // The ring is a hole in the region it borders, not a region of its own, and once it is recorded that way
  // the counts close: V - E + F - C = 0 as for any other cell complex here. Recording it as a face of its
  // own instead leaves the count one over, which is the check that caught that error.
  std::size_t v = diagram.vertices.size();
  std::size_t e = diagram.edges.size();
  std::size_t f = diagram.faces.size() / 2;
  std::size_t c = 0;
  for (const SKApolloniusCell& diagramCell : diagram.cells)
    if (!diagramCell.isEmpty) ++c;
  EXPECT_EQ(static_cast<std::int64_t>(v) - static_cast<std::int64_t>(e) + static_cast<std::int64_t>(f) -
                static_cast<std::int64_t>(c),
            0);
  EXPECT_EQ(e, 2 * v + 1);  // every vertex four-valent, plus the ring, which has no vertex

  std::size_t sampled = 0;
  for (std::size_t sample = 1; sample <= 24; ++sample)
  {
    double clearance = ring.bottleneckRadius + 0.6 * static_cast<double>(sample) / 24.0;
    for (const double3& point : trisectorAtClearance(centres, ringRadii, clearance))
    {
      for (std::size_t s = 0; s < 3; ++s) EXPECT_NEAR((point - centres[s]).length() - ringRadii[s], clearance, 1.0e-8);
      double3 fractional = cell.inverse() * point;
      EXPECT_GT(clearanceAt(cell, fractionalPositions, radii, fractional), clearance - 1.0e-7);
      ++sampled;
    }
  }
  EXPECT_GT(sampled, 20u);
}

// Faces are assembled from edges, so the question is whether a region of a bisector sheet can exist that
// no edge borders and that would therefore be missed. It cannot: a sheet is one branch of a hyperboloid
// of revolution and so is topologically a plane, other sites dominate it far from the pair, and the
// boundary of a bounded region on it consists of points equally near a third site, which is an edge. What
// can happen is that the only bounding edge is a closed trisector carrying no vertex, which is the ring
// handled above. This checks that reasoning against the sheets themselves: every sheet is swept in
// clearance and angle, its regions counted on the surface, and the count compared with the faces the
// diagram built from edges. The sites are the ones carrying the ring, the worst case available.
TEST(apollonius, every_bisector_region_is_a_face)
{
  double edge = 12.0;
  double3x3 cell(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge));
  std::vector<double3> positions{double3(9.971800, 4.331360, 8.432872),  double3(10.321425, 7.695810, 6.580359),
                                 double3(9.147761, 8.595773, 5.606025),  double3(6.869507, 8.955868, 0.762767),
                                 double3(7.762513, 8.832686, 4.785106),  double3(6.086190, 2.744648, 7.802330)};
  std::vector<double> radii{5.842063, 2.142922, 3.045569, 5.403876, 3.532705, 2.818056};

  std::vector<double3> fractionalPositions;
  for (const double3& position : positions) fractionalPositions.push_back((1.0 / edge) * position);

  SKApolloniusDiagram diagram =
      SKApolloniusDiagram::create(cell, fractionalPositions, radii, 1, SKApolloniusRegion::EntireSpace);

  // Faces are stored once per owning site, so a geometric region appears twice.
  using PairKey = std::tuple<std::size_t, std::size_t, int, int, int>;
  std::map<PairKey, std::size_t> faceCount;
  for (const SKApolloniusFace& face : diagram.faces)
    ++faceCount[PairKey{face.site1, face.site2, face.site2Image.x, face.site2Image.y, face.site2Image.z}];

  // Counting regions on a sampled surface is delicate: too coarse a grid can split one region across a
  // narrow neck, and can also bridge two across a narrow gap. So a disagreement is not taken at face value
  // but re-examined on a finer grid, and only a disagreement that survives refinement is a failure.
  std::size_t comparedPairs = 0;
  std::size_t regionsFound = 0;
  for (std::size_t first = 0; first < radii.size(); ++first)
    for (std::size_t second = 0; second < radii.size(); ++second)
      for (int dx = -1; dx <= 1; ++dx)
        for (int dy = -1; dy <= 1; ++dy)
          for (int dz = -1; dz <= 1; ++dz)
          {
            if (first == second && dx == 0 && dy == 0 && dz == 0) continue;

            std::size_t faces = faceCount[PairKey{first, second, dx, dy, dz}];
            std::size_t regions = 0;
            for (std::size_t resolution : {240u, 480u, 960u})
            {
              bool reachedSpanEnd = false;
              regions = bisectorRegions(cell, fractionalPositions, radii, first, second, int3(dx, dy, dz), 10.0,
                                        resolution, resolution, reachedSpanEnd);
              // A sweep that still sees the diagram at its far end has not covered the sheet.
              ASSERT_FALSE(reachedSpanEnd) << "pair " << first << "/" << second;
              if (regions == faces) break;
            }

            EXPECT_EQ(regions, faces) << "pair " << first << "/" << second << " image " << dx << "," << dy << "," << dz;
            regionsFound += regions;
            if (regions > 0 || faces > 0) ++comparedPairs;
          }

  EXPECT_GT(comparedPairs, 20u);
  EXPECT_GT(regionsFound, 20u);
}

// The diagram belongs to the crystal, not to the box drawn around it. Replacing the lattice basis by
// another basis of the same lattice, here a shear that leaves no cell angle at ninety degrees, describes
// the identical set of spheres in a triclinic cell, so every quantity that does not depend on which cell
// the points were wrapped into has to come out the same. Nothing else in these tests is triclinic, so this
// is what covers skewed cells: a formula that silently assumed orthogonality, such as reading the lattice
// vectors out of the cell matrix transposed, changes the answer here and nowhere else.
TEST(apollonius, diagram_is_independent_of_the_lattice_basis)
{
  RandomSites sites = makeRandomSites(14.0, 40, 5, 0.4, 2.2);

  // Columns a, a + b, a + b + c: an integer basis change of determinant one, so the same lattice seen in a
  // triclinic cell. Stronger shears are possible but describe a cell no one would use, and cost far more
  // to build without covering anything this does not.
  double3x3 shear(double3(1.0, 0.0, 0.0), double3(1.0, 1.0, 0.0), double3(1.0, 1.0, 1.0));
  double3x3 shearedCell = sites.cell * shear;
  double3x3 inverseShear = shear.inverse();
  std::vector<double3> shearedPositions;
  for (const double3& position : sites.fractionalPositions) shearedPositions.push_back(inverseShear * position);

  // Confirm the new cell really is triclinic before drawing conclusions from it.
  double3 a = shearedCell[0];
  double3 b = shearedCell[1];
  double3 c = shearedCell[2];
  EXPECT_GT(std::abs(double3::dot(a, b)), 1.0e-6);
  EXPECT_GT(std::abs(double3::dot(b, c)), 1.0e-6);
  EXPECT_GT(std::abs(double3::dot(a, c)), 1.0e-6);
  EXPECT_NEAR(std::abs(shearedCell.determinant()), std::abs(sites.cell.determinant()), 1.0e-9);

  for (SKApolloniusRegion region : {SKApolloniusRegion::FreeSpace, SKApolloniusRegion::EntireSpace})
  {
    SKApolloniusDiagram upright = SKApolloniusDiagram::create(sites.cell, sites.fractionalPositions, sites.radii, 1,
                                                             region);
    SKApolloniusDiagram skewed = SKApolloniusDiagram::create(shearedCell, shearedPositions, sites.radii, 1, region);

    ASSERT_EQ(skewed.vertices.size(), upright.vertices.size());
    EXPECT_EQ(skewed.edges.size(), upright.edges.size());
    EXPECT_EQ(skewed.faces.size(), upright.faces.size());
    EXPECT_EQ(skewed.verification.verticesOfFullValence, upright.verification.verticesOfFullValence);
    EXPECT_EQ(skewed.verification.unpairedTriples, upright.verification.unpairedTriples);
    EXPECT_EQ(skewed.verification.vertexlessLoops, upright.verification.vertexlessLoops);
    EXPECT_NEAR(skewed.largestEmptySphereRadius(), upright.largestEmptySphereRadius(), 1.0e-9);

    // Wrapping puts the vertices in different places in the two cells, so the comparison is of the
    // clearances themselves, which the choice of cell cannot touch.
    std::vector<double> uprightRadii;
    std::vector<double> skewedRadii;
    for (const SKApolloniusVertex& vertex : upright.vertices) uprightRadii.push_back(vertex.radius);
    for (const SKApolloniusVertex& vertex : skewed.vertices) skewedRadii.push_back(vertex.radius);
    std::sort(uprightRadii.begin(), uprightRadii.end());
    std::sort(skewedRadii.begin(), skewedRadii.end());
    for (std::size_t i = 0; i < uprightRadii.size(); ++i) EXPECT_NEAR(skewedRadii[i], uprightRadii[i], 1.0e-9);

    // The neighbour search bins sites by fractional coordinate and sizes its reach from the perpendicular
    // widths of the cell, which are the one place a skewed cell is easy to get wrong. Reading those widths
    // off the wrong axis makes the search too short and lets a sphere that is not actually empty through,
    // so every vertex is checked against a direct scan over images in the skewed cell.
    for (const SKApolloniusVertex& vertex : skewed.vertices)
    {
      double3 fractional = shearedCell.inverse() * vertex.position;
      EXPECT_GT(clearanceByScan(shearedCell, shearedPositions, sites.radii, fractional, 3), vertex.radius - 1.0e-6);
    }

    std::vector<double> uprightBottlenecks;
    std::vector<double> skewedBottlenecks;
    for (const SKApolloniusEdge& edge : upright.edges) uprightBottlenecks.push_back(edge.bottleneckRadius);
    for (const SKApolloniusEdge& edge : skewed.edges) skewedBottlenecks.push_back(edge.bottleneckRadius);
    std::sort(uprightBottlenecks.begin(), uprightBottlenecks.end());
    std::sort(skewedBottlenecks.begin(), skewedBottlenecks.end());
    ASSERT_EQ(skewedBottlenecks.size(), uprightBottlenecks.size());
    for (std::size_t i = 0; i < uprightBottlenecks.size(); ++i)
      EXPECT_NEAR(skewedBottlenecks[i], uprightBottlenecks[i], 1.0e-6);
  }
}

// A vertex belongs to four sites, but nothing stops a sphere from touching five, and then all five meet
// at that point in a vertex of degree higher than four.
//
// It has to come out as one vertex. Each of the five quadruples satisfies the tangency, so the vertex is
// constructed five times over, and left that way it would be five vertices at one point, each pairing
// along triples the others also claim, which wrecks the complex around it. So the test is that the
// diagram holds one vertex there carrying all five sites, that it has the six edges the geometry gives
// it, and that the complex still closes exactly as it does on a generic input.
//
// The degeneracy is implanted rather than searched for. A configuration known to close is taken, and one
// more site is laid exactly against the tangent sphere of one of its vertices, in a direction where it
// overlaps nothing. That sphere is still empty and still touches all four sites it did, and now touches
// five, so the vertex becomes degenerate while everything else stays as well conditioned as it was and
// the closure of the whole diagram remains a fair thing to demand.
TEST(apollonius, degenerate_vertex_is_one_vertex_of_higher_degree)
{
  RandomSites sites = makeRandomSites(14.0, 40, 5, 0.4, 2.2);
  SKApolloniusDiagram base = SKApolloniusDiagram::create(sites.cell, sites.fractionalPositions, sites.radii, 1,
                                                        SKApolloniusRegion::EntireSpace);
  ASSERT_TRUE(base.verification.isComplete());
  ASSERT_EQ(base.verification.degenerateVertices, 0u);

  double newRadius = 1.0;
  std::size_t chosen = base.vertices.size();
  double3 newCentre(0.0, 0.0, 0.0);
  for (std::size_t v = 0; v < base.vertices.size() && chosen == base.vertices.size(); ++v)
  {
    // A middling vertex, so that the new site lands neither on top of the four already touching the
    // sphere nor far across the cell.
    if (base.vertices[v].radius < 0.5 || base.vertices[v].radius > 2.5) continue;

    std::mt19937 generator(11 + v);
    std::normal_distribution<double> gaussian(0.0, 1.0);
    for (std::size_t attempt = 0; attempt < 200; ++attempt)
    {
      double3 direction(gaussian(generator), gaussian(generator), gaussian(generator));
      double length = direction.length();
      if (length < 1.0e-6) continue;
      double3 candidate = base.vertices[v].position + ((base.vertices[v].radius + newRadius) / length) * direction;
      if (clearanceAt(sites.cell, sites.fractionalPositions, sites.radii, sites.cell.inverse() * candidate) <
          newRadius + 0.15)
        continue;  // the new site would overlap, or come close enough to overlapping, one already there
      chosen = v;
      newCentre = candidate;
      break;
    }
  }
  ASSERT_LT(chosen, base.vertices.size());
  double3 degeneratePosition = base.vertices[chosen].position;
  double degenerateRadius = base.vertices[chosen].radius;

  std::vector<double3> fractionalPositions = sites.fractionalPositions;
  std::vector<double> radii = sites.radii;
  fractionalPositions.push_back(sites.cell.inverse() * newCentre);
  radii.push_back(newRadius);
  std::vector<double3> positions;
  for (const double3& fractional : fractionalPositions) positions.push_back(sites.cell * fractional);

  SKApolloniusDiagram diagram =
      SKApolloniusDiagram::create(sites.cell, fractionalPositions, radii, 1, SKApolloniusRegion::EntireSpace);

  // The sweep meets the degeneracy and one vertex comes of it rather than a cluster of copies. It takes no
  // special effort over it: five exactly cotangent sites cannot be separated however far a box around them
  // is refined, and the sweep does not try to, finishing a box as soon as few sites can be nearest in it and
  // solving those. So it never refines to the floor, which is what the count of degenerate boxes records.
  EXPECT_EQ(diagram.verification.degenerateSweepBoxes, 0u);
  EXPECT_EQ(diagram.verification.degenerateVertices, 1u);
  EXPECT_EQ(diagram.verification.coincidentVertices, 0u);

  std::size_t atVertex = 0;
  for (const SKApolloniusVertex& vertex : diagram.vertices)
  {
    if ((vertex.position - degeneratePosition).length() > 1.0e-6) continue;
    ++atVertex;

    // The sphere has not moved, and all five sites are on it.
    EXPECT_NEAR(vertex.radius, degenerateRadius, 1.0e-9);
    EXPECT_EQ(vertex.siteIndices.size(), 5u);
    for (std::size_t s = 0; s < vertex.siteIndices.size(); ++s)
    {
      const int3& image = vertex.siteImages[s];
      double3 centre = positions[vertex.siteIndices[s]] + sites.cell * double3(image.x, image.y, image.z);
      EXPECT_NEAR((vertex.position - centre).length() - radii[vertex.siteIndices[s]], vertex.radius, 1.0e-7);
    }

    // The tangency points of n sites in general position on the tangent sphere have a simplicial convex
    // hull, which by Euler has 2n - 4 triangles, and each is an edge leaving the vertex. So the degree is
    // 6 here, where it is 4 for the four sites of the general case.
    EXPECT_EQ(vertex.branches.size(), 2 * vertex.siteIndices.size() - 4);

    // Each branch heads off along the trisector of its three sites, which requires those three to stay
    // equally near while the others fall away.
    for (const SKApolloniusBranch& branch : vertex.branches)
    {
      double3 point = vertex.position + 1.0e-4 * branch.direction;
      std::vector<double> onBranch;
      std::vector<double> offBranch;
      for (std::size_t s = 0; s < vertex.siteIndices.size(); ++s)
      {
        const int3& image = vertex.siteImages[s];
        double3 centre = positions[vertex.siteIndices[s]] + sites.cell * double3(image.x, image.y, image.z);
        double clearance = (point - centre).length() - radii[vertex.siteIndices[s]];
        bool inTriple = std::find(branch.sites.begin(), branch.sites.end(), s) != branch.sites.end();
        (inTriple ? onBranch : offBranch).push_back(clearance);
      }
      ASSERT_EQ(onBranch.size(), 3u);
      for (double clearance : onBranch) EXPECT_NEAR(clearance, onBranch.front(), 1.0e-8);
      for (double clearance : offBranch) EXPECT_GT(clearance, onBranch.front() + 1.0e-9);
    }
  }
  EXPECT_EQ(atVertex, 1u);

  // Held as one vertex the complex closes just as it does without any degeneracy: every branch carries an
  // edge, every triple pairs, and Euler's formula gives zero on the 3-torus.
  EXPECT_EQ(diagram.verification.ambiguousBranches, 0u);
  EXPECT_EQ(diagram.verification.unpairedTriples, 0u);
  EXPECT_EQ(diagram.verification.truncatedTriples, 0u);
  EXPECT_EQ(diagram.verification.unclosedFaces, 0u);
  EXPECT_EQ(diagram.verification.verticesOfFullValence, diagram.verification.vertexCount);
  EXPECT_TRUE(diagram.verification.isComplete());

  std::size_t branchCount = 0;
  for (const SKApolloniusVertex& vertex : diagram.vertices) branchCount += vertex.branches.size();
  std::size_t arcs = 0;
  for (const SKApolloniusEdge& edge : diagram.edges)
    if (!edge.isLoop) ++arcs;
  EXPECT_EQ(branchCount, 2 * arcs);  // each arc consumes a branch at either end

  std::size_t v = diagram.vertices.size();
  std::size_t e = diagram.edges.size();
  std::size_t f = diagram.faces.size() / 2;  // faces are stored once per owning site
  std::size_t c = 0;
  for (const SKApolloniusCell& cell : diagram.cells)
    if (!cell.isEmpty) ++c;
  EXPECT_EQ(v + f, e + c);
}

// The full diagram must contain the free-region one: restricting to non-negative clearance may only
// remove vertices, never move or invent them, so the deepest vertex is the same in both.
TEST(apollonius, entire_space_diagram_extends_the_free_region_one)
{
  RandomSites sites = makeRandomSites(14.0, 40, 5, 0.4, 2.2);
  SKApolloniusDiagram free =
      SKApolloniusDiagram::create(sites.cell, sites.fractionalPositions, sites.radii, 1, SKApolloniusRegion::FreeSpace);
  SKApolloniusDiagram entire = SKApolloniusDiagram::create(sites.cell, sites.fractionalPositions, sites.radii, 1,
                                                          SKApolloniusRegion::EntireSpace);

  EXPECT_GT(entire.vertices.size(), free.vertices.size());
  EXPECT_NEAR(entire.largestEmptySphereRadius(), free.largestEmptySphereRadius(), 1.0e-9);

  // The extra vertices are exactly those of negative clearance, and the free diagram has none.
  std::size_t negative = 0;
  for (const SKApolloniusVertex& vertex : entire.vertices)
    if (vertex.radius < 0.0) ++negative;
  EXPECT_EQ(entire.vertices.size() - negative, free.vertices.size());
  for (const SKApolloniusVertex& vertex : free.vertices) EXPECT_GE(vertex.radius, 0.0);
}

// The diagram must report its own state rather than presenting a clipped complex as unconditionally
// finished, or a broken one as sound.
TEST(apollonius, verification_reports_incomplete_rather_than_hiding_it)
{
  RandomSites sites = makeRandomSites(14.0, 40, 5, 0.4, 2.2);
  SKApolloniusDiagram diagram =
      SKApolloniusDiagram::create(sites.cell, sites.fractionalPositions, sites.radii);

  EXPECT_GT(diagram.verification.vertexCount, 0u);
  EXPECT_EQ(diagram.verification.isComplete(),
            diagram.verification.branchesWithoutEdge <= diagram.verification.truncatedTriples &&
                diagram.verification.unpairedTriples == 0 &&
                diagram.verification.unclosedFaces <= diagram.verification.truncatedSheets);
}

// The deepest vertex of the diagram is the largest sphere that fits anywhere. Validated against a
// brute-force scan of the clearance field with local refinement from many starts.
TEST(apollonius, largest_empty_sphere_matches_brute_force)
{
  RandomSites sites = makeRandomSites(14.0, 40, 11, 0.4, 2.2);

  std::size_t resolution = 60;
  std::vector<std::pair<double, double3>> scan;
  for (std::size_t ix = 0; ix < resolution; ++ix)
    for (std::size_t iy = 0; iy < resolution; ++iy)
      for (std::size_t iz = 0; iz < resolution; ++iz)
      {
        double3 fractional(static_cast<double>(ix) / resolution, static_cast<double>(iy) / resolution,
                           static_cast<double>(iz) / resolution);
        scan.emplace_back(clearanceAt(sites.cell, sites.fractionalPositions, sites.radii, fractional), fractional);
      }

  std::size_t starts = 64;
  std::partial_sort(scan.begin(), scan.begin() + static_cast<std::ptrdiff_t>(starts), scan.end(),
                    [](const auto& lhs, const auto& rhs) { return lhs.first > rhs.first; });

  double reference = -std::numeric_limits<double>::max();
  for (std::size_t start = 0; start < starts; ++start)
  {
    double3 current = scan[start].second;
    double currentClearance = scan[start].first;
    for (double step = 1.0 / static_cast<double>(resolution); step > 1.0e-9; step *= 0.5)
    {
      bool improved = true;
      while (improved)
      {
        improved = false;
        for (int ix = -1; ix <= 1; ++ix)
          for (int iy = -1; iy <= 1; ++iy)
            for (int iz = -1; iz <= 1; ++iz)
            {
              double3 trial = current + step * double3(ix, iy, iz);
              double clearance = clearanceAt(sites.cell, sites.fractionalPositions, sites.radii, trial);
              if (clearance > currentClearance)
              {
                currentClearance = clearance;
                current = trial;
                improved = true;
              }
            }
      }
    }
    reference = std::max(reference, currentClearance);
  }

  SKApolloniusDiagram diagram =
      SKApolloniusDiagram::create(sites.cell, sites.fractionalPositions, sites.radii);

  // The diagram must be at least as deep as the scan. It is routinely deeper: a coordinate search
  // stalls on this field, which is a minimum of cones and so not smooth at its peak, whereas the
  // diagram solves for the peak exactly. So the binding check is not agreement with the scan but
  // that the reported radius is genuinely realised at the reported centre, which proves it is a
  // sphere that really fits rather than a number that merely came out large.
  EXPECT_GE(diagram.largestEmptySphereRadius(), reference - 1.0e-6);

  double3 fractional = sites.cell.inverse() * diagram.largestEmptySpherePosition();
  EXPECT_NEAR(clearanceAt(sites.cell, sites.fractionalPositions, sites.radii, fractional),
              diagram.largestEmptySphereRadius(), 1.0e-7);
}

// Equal radii are a case of their own, not merely an easy one.
//
// The bisector of two spheres is one sheet of a hyperboloid of revolution, and it degenerates to a plane
// exactly when the two radii match, so with equal radii every trisector is a straight line. Any ordering
// of the vertices along a trisector that appeals to the shape of the curve, such as the angle they subtend
// at a point inside it, has nothing to work with there. What makes that dangerous is that it breaks the
// complex while leaving every individual vertex perfectly correct, so a test that only checks vertices
// passes. And equal radii are no exotic input: it is the case that reduces to the ordinary Voronoi diagram.
//
// The second configuration is a small cluster in a large void, where the widest empty sphere is wider than
// the cell is long, so the arcs are long compared with the cell and the sites meeting at a vertex come from
// several different periodic images of the cluster.
TEST(apollonius, equal_radii_close_the_complex_too)
{
  std::vector<RandomSites> configurations{makeRandomSites(14.0, 40, 5, 1.0, 1.0)};
  {
    RandomSites clustered;
    double edge = 20.0;
    clustered.cell = double3x3(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge));
    double3 centre(10.0, 10.0, 10.0);
    std::vector<double3> directions{double3(1.0, 0.0, 0.0), double3(0.3, 0.95, 0.1), double3(-0.8, 0.4, 0.45),
                                    double3(-0.5, -0.7, 0.5), double3(0.2, -0.4, -0.9)};
    for (const double3& direction : directions)
    {
      clustered.fractionalPositions.push_back(clustered.cell.inverse() *
                                              (centre + (4.0 / direction.length()) * direction));
      clustered.radii.push_back(1.0);
    }
    configurations.push_back(clustered);
  }

  for (const RandomSites& sites : configurations)
  {
    SKApolloniusDiagram diagram = SKApolloniusDiagram::create(sites.cell, sites.fractionalPositions, sites.radii, 1,
                                                             SKApolloniusRegion::EntireSpace);
    ASSERT_FALSE(diagram.edges.empty());

    EXPECT_EQ(diagram.verification.unpairedTriples, 0u);
    EXPECT_EQ(diagram.verification.truncatedTriples, 0u);
    EXPECT_EQ(diagram.verification.unclosedFaces, 0u);
    EXPECT_EQ(diagram.verification.verticesOfFullValence, diagram.verification.vertexCount);
    EXPECT_TRUE(diagram.verification.isComplete());

    std::size_t branchCount = 0;
    for (const SKApolloniusVertex& vertex : diagram.vertices) branchCount += vertex.branches.size();
    std::size_t arcs = 0;
    for (const SKApolloniusEdge& edge : diagram.edges)
      if (!edge.isLoop) ++arcs;
    EXPECT_EQ(branchCount, 2 * arcs);

    std::size_t v = diagram.vertices.size();
    std::size_t e = diagram.edges.size();
    std::size_t f = diagram.faces.size() / 2;
    std::size_t c = 0;
    for (const SKApolloniusCell& cell : diagram.cells)
      if (!cell.isEmpty) ++c;
    EXPECT_EQ(v + f, e + c);

    // The arcs really are straight here, which is what makes this configuration the one it claims to be:
    // the midpoint of each arc sits on the chord between its endpoints rather than bulging off it.
    for (const SKApolloniusEdge& edge : diagram.edges)
    {
      if (edge.isLoop) continue;
      std::array<double3, 3> centres;
      std::array<double, 3> edgeRadii;
      for (std::size_t s = 0; s < 3; ++s)
      {
        centres[s] = sites.cell * (sites.fractionalPositions[edge.siteIndices[s]] +
                                   double3(edge.siteImages[s].x, edge.siteImages[s].y, edge.siteImages[s].z));
        edgeRadii[s] = sites.radii[edge.siteIndices[s]];
      }
      double3 from = diagram.vertices[edge.from].position;
      double3 to =
          diagram.vertices[edge.to].position + sites.cell * double3(edge.toImage.x, edge.toImage.y, edge.toImage.z);
      std::optional<SKApolloniusTangentSphere> middle = skApolloniusTrisectorPoint(centres, edgeRadii, from, to, 0.5);
      ASSERT_TRUE(middle.has_value());
      EXPECT_NEAR((middle->centre - 0.5 * (from + to)).length(), 0.0, 1.0e-9);
      EXPECT_NEAR(edge.length, (to - from).length(), 1.0e-9);
    }
  }
}

// Close packing is the configuration that is degenerate everywhere at once: every octahedral hole of a
// face-centred lattice of equal spheres has six of them cotangent and every tetrahedral hole four, and the
// holes sit on the faces and edges of the cell, so each is found many times over and in several wrappings.
// It is where both the sweep and the gathering of the copies are worked hardest, and the point of the test
// is that neither has to work hard: the sweep never refines to its floor, and the copies come together into
// as many vertices as the lattice has holes and no more.
TEST(apollonius, close_packing_is_degenerate_everywhere_and_costs_nothing_extra)
{
  double edge = 6.0;
  double3x3 latticeCell(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge));
  std::vector<double3> fractionalPositions{double3(0.0, 0.0, 0.0), double3(0.0, 0.5, 0.5),
                                           double3(0.5, 0.0, 0.5), double3(0.5, 0.5, 0.0)};
  std::vector<double> radii(fractionalPositions.size(), 1.0);

  SKApolloniusDiagram diagram =
      SKApolloniusDiagram::create(latticeCell, fractionalPositions, radii, 1, SKApolloniusRegion::EntireSpace);

  // Four octahedral holes and eight tetrahedral ones to the cell, which is what the lattice has.
  EXPECT_EQ(diagram.vertices.size(), 12u);
  std::size_t sixfold = 0;
  for (const SKApolloniusVertex& vertex : diagram.vertices)
    if (vertex.siteIndices.size() == 6) ++sixfold;
  EXPECT_EQ(sixfold, 4u);
  EXPECT_EQ(diagram.verification.degenerateVertices, 4u);

  // Nothing was left behind by the gathering, and nothing was left to the refinement floor.
  EXPECT_EQ(diagram.verification.coincidentVertices, 0u);
  EXPECT_EQ(diagram.verification.degenerateSweepBoxes, 0u);
  EXPECT_TRUE(diagram.verification.isComplete());

  std::size_t v = diagram.vertices.size();
  std::size_t e = diagram.edges.size();
  std::size_t f = diagram.faces.size() / 2;
  std::size_t c = 0;
  for (const SKApolloniusCell& cell : diagram.cells)
    if (!cell.isEmpty) ++c;
  EXPECT_EQ(v + f, e + c);
}

// An edge is the narrowest passage between its endpoints, so its bottleneck cannot exceed either
// endpoint, and a sphere of that size must fit everywhere along the arc.
TEST(apollonius, edge_bottleneck_is_the_narrowest_point_of_the_arc)
{
  RandomSites sites = makeRandomSites(14.0, 40, 5, 0.4, 2.2);
  SKApolloniusDiagram diagram =
      SKApolloniusDiagram::create(sites.cell, sites.fractionalPositions, sites.radii);
  ASSERT_FALSE(diagram.edges.empty());

  for (const SKApolloniusEdge& edge : diagram.edges)
  {
    EXPECT_LE(edge.bottleneckRadius, diagram.vertices[edge.from].radius + 1.0e-9);
    EXPECT_LE(edge.bottleneckRadius, diagram.vertices[edge.to].radius + 1.0e-9);
    EXPECT_GT(edge.length, 0.0);

    // The straight chord between the endpoints is a lower bound on the arc length.
    double3 from = diagram.vertices[edge.from].position;
    double3 to = diagram.vertices[edge.to].position +
                 sites.cell * double3(edge.toImage.x, edge.toImage.y, edge.toImage.z);
    EXPECT_GE(edge.length, (to - from).length() - 1.0e-9);

    // The bottleneck is a place on the arc and not only a number, which is what lets the window across
    // the passage be measured there. It is a point of the trisector at that clearance, so all three
    // sites of the arc stand at the bottleneck radius from it, and the direction kept with it is the
    // unit tangent of the arc.
    for (std::size_t s = 0; s < 3; ++s)
    {
      double3 centre = sites.cell * (sites.fractionalPositions[edge.siteIndices[s]] +
                                     double3(edge.siteImages[s].x, edge.siteImages[s].y, edge.siteImages[s].z));
      EXPECT_NEAR((edge.bottleneckPosition - centre).length() - sites.radii[edge.siteIndices[s]],
                  edge.bottleneckRadius, 1.0e-6);
    }
    EXPECT_NEAR(edge.bottleneckDirection.length(), 1.0, 1.0e-9);
  }
}

// Three collinear centres of unequal radii, which is the arrangement in which the trisector is neither a
// branch nor a line but a circle about the axis through the centres, of one clearance the whole way round.
// It defeats both halves of the machinery at once: the tangency solve cannot write the centre of the tangent
// sphere as a function of its radius, because two of its rows have parallel coefficients, and the clearance
// cannot order points of a curve it takes one value on. The configuration is laid out so that the circle is
// known in closed form and two sites cut known arcs from it, leaving four vertices and two edges to find.
TEST(apollonius, collinear_centres_meet_in_a_circle)
{
  CollinearSites sites = makeNearlyCollinearSites(0.0);
  const double3x3& cell = sites.cell;
  const std::vector<double3>& fractionalPositions = sites.fractionalPositions;
  const std::vector<double>& radii = sites.radii;
  const std::vector<double>& ends = sites.ends;
  double circleRadius = sites.circleRadius;
  double clearance = sites.clearance;
  ASSERT_NEAR(circleRadius, 4.0, 1.0e-12);
  ASSERT_NEAR(clearance, 3.0, 1.0e-12);
  ASSERT_EQ(ends.size(), 4u);

  auto onCircle = [&](double angle)
  { return sites.origin + circleRadius * double3(std::cos(angle), std::sin(angle), 0.0); };

  // The configuration is what it is claimed to be before anything is asked of the diagram: the ends of the
  // cut arcs stand at the circle's clearance, the arcs between them stay there, and the cut arcs fall below.
  for (double angle : ends)
    ASSERT_NEAR(clearanceByScan(cell, fractionalPositions, radii, cell.inverse() * onCircle(angle), 1), clearance,
                1.0e-9);
  ASSERT_NEAR(clearanceByScan(cell, fractionalPositions, radii, cell.inverse() * onCircle(0.5 * std::numbers::pi), 1),
              clearance, 1.0e-9);
  ASSERT_NEAR(clearanceByScan(cell, fractionalPositions, radii, cell.inverse() * onCircle(1.5 * std::numbers::pi), 1),
              clearance, 1.0e-9);
  ASSERT_LT(clearanceByScan(cell, fractionalPositions, radii, cell.inverse() * onCircle(0.0), 1), clearance - 0.1);
  ASSERT_LT(clearanceByScan(cell, fractionalPositions, radii, cell.inverse() * onCircle(std::numbers::pi), 1),
            clearance - 0.1);

  for (SKApolloniusRegion region : {SKApolloniusRegion::FreeSpace, SKApolloniusRegion::EntireSpace})
  {
    SKApolloniusDiagram diagram = SKApolloniusDiagram::create(cell, fractionalPositions, radii, 1, region);

    // Every end of a cut arc is a vertex, and each is tangent to all three collinear sites.
    for (double angle : ends)
    {
      std::size_t found = 0;
      for (const SKApolloniusVertex& vertex : diagram.vertices)
      {
        if ((vertex.position - onCircle(angle)).length() > 1.0e-7) continue;
        ++found;
        EXPECT_NEAR(vertex.radius, clearance, 1.0e-7);
        for (std::size_t site = 0; site < 3; ++site)
          EXPECT_NE(std::find(vertex.siteIndices.begin(), vertex.siteIndices.end(), site), vertex.siteIndices.end());
      }
      EXPECT_EQ(found, 1u);
    }

    // The circle contributes exactly the two arcs left over from the two cuts. Each runs at the circle's
    // clearance the whole way, so that is its bottleneck, and its length is the arc it subtends.
    std::vector<double> lengths;
    for (const SKApolloniusEdge& e : diagram.edges)
    {
      if (e.siteIndices[0] > 2 || e.siteIndices[1] > 2 || e.siteIndices[2] > 2) continue;
      bool home = true;
      for (const int3& image : e.siteImages)
        if (image.x != 0 || image.y != 0 || image.z != 0) home = false;
      if (!home) continue;

      EXPECT_FALSE(e.isLoop);
      EXPECT_NEAR(e.bottleneckRadius, clearance, 1.0e-7);
      lengths.push_back(e.length);

      // Both ends are ends of cut arcs, and they are the two ends of one and the same arc.
      double3 from = diagram.vertices[e.from].position;
      double3 to = diagram.vertices[e.to].position + cell * double3(e.toImage.x, e.toImage.y, e.toImage.z);
      std::size_t fromEnd = ends.size();
      std::size_t toEnd = ends.size();
      for (std::size_t k = 0; k < ends.size(); ++k)
      {
        if ((from - onCircle(ends[k])).length() < 1.0e-7) fromEnd = k;
        if ((to - onCircle(ends[k])).length() < 1.0e-7) toEnd = k;
      }
      ASSERT_LT(fromEnd, ends.size());
      ASSERT_LT(toEnd, ends.size());

      // Sorted by azimuth the ends run as the first cut's two, then the second cut's two, so the arcs the
      // cuts leave over are the ones from an odd end to the next end round the circle. Joining any other
      // pair would mean an arc that a cutting site has been shown to occupy.
      std::size_t lower = (fromEnd % 2u == 1u) ? fromEnd : toEnd;
      std::size_t upper = (fromEnd % 2u == 1u) ? toEnd : fromEnd;
      ASSERT_EQ(lower % 2u, 1u);
      ASSERT_EQ(upper, (lower + 1u) % ends.size());

      // Sampling the arc as a polyline falls a little short of the true length, and never over it.
      double sweep = ends[upper] - ends[lower] + ((upper < lower) ? 2.0 * std::numbers::pi : 0.0);
      double subtended = circleRadius * sweep;
      EXPECT_LE(e.length, subtended + 1.0e-9);
      EXPECT_GT(e.length, 0.999 * subtended);
    }
    EXPECT_EQ(lengths.size(), 2u);

    // And the diagram as a whole closes, so nothing was traded away to get the circle right.
    EXPECT_EQ(diagram.verification.unpairedTriples, 0u);
    EXPECT_EQ(diagram.verification.unclosedFaces, 0u);
    EXPECT_EQ(diagram.verification.verticesOfFullValence, diagram.vertices.size());
    EXPECT_TRUE(diagram.verification.isComplete());
  }
}

// Centres that are nearly but not exactly collinear, which is the harder half of the same problem. Their
// trisector is a closed curve very close to a circle, so the clearance does vary along it, but by so little
// that it carries no ordering: at the smaller displacements below, the four vertices on the curve stand at
// clearances agreeing to the last bits of a double, and any ordering of them by clearance is a coin toss.
// Nothing may turn on how nearly collinear the centres are, so the whole band is walked, from exactly
// collinear up to plainly not, and the complex is required to close at every step.
TEST(apollonius, nearly_collinear_centres_close_the_complex_too)
{
  for (double displacement : {0.0, 1.0e-12, 1.0e-9, 1.0e-6, 1.0e-4, 1.0e-2, 1.0e-1})
  {
    CollinearSites sites = makeNearlyCollinearSites(displacement);
    SKApolloniusDiagram diagram = SKApolloniusDiagram::create(sites.cell, sites.fractionalPositions, sites.radii, 1,
                                                              SKApolloniusRegion::EntireSpace);

    // The three near-collinear sites still meet in one closed curve with the two cut arcs taken out of it,
    // however little their centres depart from a line.
    std::vector<double> clearances;
    std::size_t arcs = 0;
    for (const SKApolloniusEdge& e : diagram.edges)
    {
      if (e.siteIndices[0] > 2 || e.siteIndices[1] > 2 || e.siteIndices[2] > 2) continue;
      bool home = true;
      for (const int3& image : e.siteImages)
        if (image.x != 0 || image.y != 0 || image.z != 0) home = false;
      if (!home) continue;
      ++arcs;
      clearances.push_back(diagram.vertices[e.from].radius);
      clearances.push_back(diagram.vertices[e.to].radius);
    }
    EXPECT_EQ(arcs, 2u) << "at displacement " << displacement;

    // How little the clearance has to work with here. It spreads across the four vertices by about four times
    // the displacement, so with the centres exactly on a line it is the same at all four to the last bit, and
    // a displacement of 1.0e-12 leaves it the same to a part in 1.0e12, which is as closely as the vertices
    // themselves are placed. Ordering by clearance is guesswork at this end of the band; the ordering has to
    // come from the shape of the curve instead.
    ASSERT_FALSE(clearances.empty());
    double spread = *std::max_element(clearances.begin(), clearances.end()) -
                    *std::min_element(clearances.begin(), clearances.end());
    if (displacement == 0.0) EXPECT_LT(spread, 1.0e-13) << "at displacement " << displacement;
    if (displacement <= 1.0e-12) EXPECT_LT(spread, 1.0e-11) << "at displacement " << displacement;

    EXPECT_EQ(diagram.verification.unpairedTriples, 0u) << "at displacement " << displacement;
    EXPECT_EQ(diagram.verification.unclosedFaces, 0u) << "at displacement " << displacement;
    EXPECT_EQ(diagram.verification.verticesOfFullValence, diagram.vertices.size())
        << "at displacement " << displacement;
    EXPECT_TRUE(diagram.verification.isComplete()) << "at displacement " << displacement;

    std::size_t cells = 0;
    for (const SKApolloniusCell& cell : diagram.cells)
      if (!cell.isEmpty) ++cells;
    EXPECT_EQ(static_cast<long long>(diagram.vertices.size()) - static_cast<long long>(diagram.edges.size()) +
                  static_cast<long long>(diagram.faces.size() / 2) - static_cast<long long>(cells),
              0)
        << "at displacement " << displacement;
  }
}


namespace
{
// What the faces of a diagram ought to be, worked out from its edges alone. A bisector surface lives in the frame
// of its owning site, with the other site at `site2Image` from it, and the corner of a face in that frame is a
// vertex together with the lattice image it is seen in. Different images of one vertex are different corners, which
// in a small cell the same surface meets many of.
struct LiftedFaces
{
  std::size_t corners{0};
  std::size_t cornersNotMetTwice{0};
  std::size_t expectedFaces{0};  // components of the lifted edges, over all the surfaces
  std::size_t actualFaces{0};    // faces of the diagram with such edges
  std::size_t surfacesSplitWrongly{0};
  std::vector<std::tuple<std::size_t, std::size_t, int, int, int>> surfacesWithFewerFaces;
};

LiftedFaces liftedFaces(const SKApolloniusDiagram& diagram)
{
  using Surface = std::tuple<std::size_t, std::size_t, int, int, int>;
  using Corner = std::tuple<std::size_t, int, int, int>;

  std::map<Surface, std::vector<std::pair<Corner, Corner>>> surfaces;
  for (const SKApolloniusEdge& edge : diagram.edges)
  {
    if (edge.isLoop) continue;
    // The sites of an edge are in cyclic order round it, and only neighbours in that order share a surface.
    const std::size_t count = edge.siteIndices.size();
    for (std::size_t s = 0; s < count; ++s)
      for (std::size_t o : {(s + 1) % count, (s + count - 1) % count})
      {
        const int3 owner = edge.siteImages[s];
        const int3 other = edge.siteImages[o];
        surfaces[{edge.siteIndices[s], edge.siteIndices[o], other.x - owner.x, other.y - owner.y, other.z - owner.z}]
            .push_back({Corner{edge.from, -owner.x, -owner.y, -owner.z},
                        Corner{edge.to, edge.toImage.x - owner.x, edge.toImage.y - owner.y, edge.toImage.z - owner.z}});
      }
  }

  std::map<Surface, std::size_t> actual;
  for (const SKApolloniusFace& face : diagram.faces)
  {
    bool hasCorners = false;
    for (std::size_t e : face.edgeIndices) hasCorners = hasCorners || !diagram.edges[e].isLoop;
    if (hasCorners) ++actual[{face.site1, face.site2, face.site2Image.x, face.site2Image.y, face.site2Image.z}];
  }

  LiftedFaces result;
  for (const auto& [surface, edges] : surfaces)
  {
    std::map<Corner, Corner> parent;
    std::map<Corner, std::size_t> degree;
    std::function<Corner(const Corner&)> find = [&](const Corner& corner) -> Corner
    {
      const Corner up = parent.at(corner);
      return up == corner ? corner : find(up);
    };
    for (const auto& [from, to] : edges)
    {
      parent.try_emplace(from, from);
      parent.try_emplace(to, to);
      ++degree[from];
      ++degree[to];
    }
    for (const auto& [from, to] : edges) parent[find(from)] = find(to);

    std::size_t components = 0;
    for (const auto& [corner, up] : parent)
      if (corner == up) ++components;
    for (const auto& [corner, count] : degree)
    {
      ++result.corners;
      if (count != 2) ++result.cornersNotMetTwice;
    }

    result.expectedFaces += components;
    const auto found = actual.find(surface);
    const std::size_t faces = found == actual.end() ? 0 : found->second;
    result.actualFaces += faces;
    if (faces != components) ++result.surfacesSplitWrongly;
    if (faces < components) result.surfacesWithFewerFaces.push_back(surface);
  }
  return result;
}
}  // namespace

// Symmetric lattices, whose corners are few in the quotient: one face of FCC, say, has its corners at different
// images of the same few vertices. Every one of those corners is met by two edges, so every face closes and the
// diagram is complete. Fluorite also carries regions on one surface that touch only different images of one vertex,
// which are separate faces, and without them Euler's formula on the 3-torus misses.
TEST(apollonius, faces_of_symmetric_lattices_close_on_their_own_images_of_a_vertex)
{
  const double a = 6.0;
  const double3x3 fcc(double3(0.0, a / 2.0, a / 2.0), double3(a / 2.0, 0.0, a / 2.0), double3(a / 2.0, a / 2.0, 0.0));
  const double3x3 hexagonal(double3(a, 0.0, 0.0), double3(-a / 2.0, a * std::sqrt(3.0) / 2.0, 0.0),
                            double3(0.0, 0.0, 1.633 * a));
  struct Lattice
  {
    const char* name;
    double3x3 cell;
    std::vector<double3> positions;
    std::vector<double> radii;
  };
  const std::vector<Lattice> lattices = {
      {"fcc", fcc, {double3(0.2, 0.3, 0.4)}, {1.0}},
      {"diamond", fcc, {double3(0.0, 0.0, 0.0), double3(0.25, 0.25, 0.25)}, {1.0, 1.0}},
      {"zincblende", fcc, {double3(0.0, 0.0, 0.0), double3(0.25, 0.25, 0.25)}, {1.3, 0.7}},
      {"hcp", hexagonal, {double3(1.0 / 3.0, 2.0 / 3.0, 0.25), double3(2.0 / 3.0, 1.0 / 3.0, 0.75)}, {1.0, 1.0}},
      {"fluorite",
       fcc,
       {double3(0.0, 0.0, 0.0), double3(0.25, 0.25, 0.25), double3(0.75, 0.75, 0.75)},
       {1.3, 0.7, 0.7}}};

  for (SKApolloniusRegion region : {SKApolloniusRegion::EntireSpace, SKApolloniusRegion::FreeSpace})
  {
    for (const Lattice& lattice : lattices)
    {
      SKApolloniusDiagram diagram = SKApolloniusDiagram::create(lattice.cell, lattice.positions, lattice.radii, 1, region);
      LiftedFaces lifted = liftedFaces(diagram);

      ASSERT_GT(lifted.corners, 0u) << lattice.name;
      EXPECT_EQ(lifted.cornersNotMetTwice, 0u) << lattice.name;
      EXPECT_EQ(lifted.surfacesSplitWrongly, 0u) << lattice.name;
      EXPECT_EQ(diagram.verification.unclosedFaces, 0u) << lattice.name;
      EXPECT_TRUE(diagram.verification.isComplete()) << lattice.name;
      for (const SKApolloniusFace& face : diagram.faces) EXPECT_TRUE(face.isClosed) << lattice.name;

      std::size_t cells = 0;
      for (const SKApolloniusCell& cell : diagram.cells)
        if (!cell.isEmpty) ++cells;
      EXPECT_EQ(static_cast<long long>(diagram.vertices.size()) - static_cast<long long>(diagram.edges.size()) +
                    static_cast<long long>(diagram.faces.size() / 2) - static_cast<long long>(cells),
                0)
          << lattice.name;
    }
  }
}

// Small cells with radii far apart cut a surface into several regions, and regions that are separate can still
// touch different images of one vertex. The faces have to be the connected components of the surface in the
// owner's frame, whatever the quotient makes of them.
TEST(apollonius, separate_regions_of_a_surface_stay_separate_faces_in_a_small_cell)
{
  std::mt19937 generator(11);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  std::size_t surfacesWithSeveralFaces = 0;

  for (SKApolloniusRegion region : {SKApolloniusRegion::EntireSpace, SKApolloniusRegion::FreeSpace})
  {
    for (std::size_t trial = 0; trial < 150; ++trial)
    {
      const double a = 4.0 + 5.0 * unit(generator);
      const double3x3 cell(double3(a, 0.0, 0.0), double3(0.0, a, 0.0), double3(0.0, 0.0, a));
      const std::size_t atoms = 2 + trial % 5;
      std::vector<double3> positions;
      std::vector<double> radii;
      for (std::size_t i = 0; i < atoms; ++i)
      {
        positions.push_back(double3(unit(generator), unit(generator), unit(generator)));
        radii.push_back(0.1 + 3.0 * unit(generator) * unit(generator));
      }

      SKApolloniusDiagram diagram = SKApolloniusDiagram::create(cell, positions, radii, 1, region);
      LiftedFaces lifted = liftedFaces(diagram);
      EXPECT_LE(lifted.actualFaces, lifted.expectedFaces) << "trial " << trial;

      // Fewer faces than boundaries is right only for a region with a hole in it, which the surface itself says.
      if (region == SKApolloniusRegion::EntireSpace)
      {
        for (const auto& [first, second, dx, dy, dz] : lifted.surfacesWithFewerFaces)
        {
          std::size_t faces = 0;
          for (const SKApolloniusFace& face : diagram.faces)
            if (face.site1 == first && face.site2 == second && face.site2Image.x == dx && face.site2Image.y == dy &&
                face.site2Image.z == dz)
              ++faces;
          bool reachedSpanEnd = false;
          EXPECT_EQ(bisectorRegions(cell, positions, radii, first, second, int3(dx, dy, dz), 20.0, 480, 480, reachedSpanEnd),
                    faces)
              << "trial " << trial;
        }
      }

      // A face closes exactly when its corners, taken in the frame of its owner, are met twice each; there is no
      // truncation to excuse a corner over the entire space.
      if (region == SKApolloniusRegion::EntireSpace && lifted.cornersNotMetTwice == 0)
        EXPECT_EQ(diagram.verification.unclosedFaces, 0u) << "trial " << trial;

      std::map<std::tuple<std::size_t, std::size_t, int, int, int>, std::size_t> perSurface;
      for (const SKApolloniusFace& face : diagram.faces)
        if (++perSurface[{face.site1, face.site2, face.site2Image.x, face.site2Image.y, face.site2Image.z}] == 2)
          ++surfacesWithSeveralFaces;
    }
  }
  // The search is only worth anything if regions on one surface do turn up.
  EXPECT_GT(surfacesWithSeveralFaces, 0u);
}

// Where four or more tangency points of a vertex lie on one circle, every triple of them names the same curve. It
// is one geometric arc, with every one of those sites at the same clearance along the whole of it, and it has to be
// held as one edge: the three lines through a simple cubic cell are three edges, not twelve, and the faces are the
// six sides of the cube rather than those and a dozen more between sites that only touch along a line.
TEST(apollonius, sites_on_one_curve_make_one_edge)
{
  const double a = 6.0;
  struct Lattice
  {
    const char* name;
    double3x3 cell;
    std::size_t vertices;
    std::size_t edges;
    std::size_t faces;  // stored, one per owning site
  };
  const std::vector<Lattice> lattices = {
      {"cubic", double3x3(double3(a, 0.0, 0.0), double3(0.0, a, 0.0), double3(0.0, 0.0, a)), 1, 3, 6},
      {"tetragonal", double3x3(double3(a, 0.0, 0.0), double3(0.0, a, 0.0), double3(0.0, 0.0, 1.3 * a)), 1, 3, 6},
      {"orthorhombic", double3x3(double3(a, 0.0, 0.0), double3(0.0, 1.1 * a, 0.0), double3(0.0, 0.0, 1.3 * a)), 1, 3, 6},
      {"hexagonal", double3x3(double3(a, 0.0, 0.0), double3(-a / 2.0, a * std::sqrt(3.0) / 2.0, 0.0), double3(0.0, 0.0, 1.2 * a)),
       2, 5, 8}};

  for (SKApolloniusRegion region : {SKApolloniusRegion::EntireSpace, SKApolloniusRegion::FreeSpace})
  {
    for (const Lattice& lattice : lattices)
    {
      SKApolloniusDiagram diagram = SKApolloniusDiagram::create(lattice.cell, {double3(0.2, 0.3, 0.4)}, {1.0}, 1, region);

      EXPECT_EQ(diagram.vertices.size(), lattice.vertices) << lattice.name;
      EXPECT_EQ(diagram.edges.size(), lattice.edges) << lattice.name;
      EXPECT_EQ(diagram.faces.size(), lattice.faces) << lattice.name;
      EXPECT_EQ(diagram.verification.ambiguousBranches, 0u) << lattice.name;
      EXPECT_EQ(diagram.verification.unclosedFaces, 0u) << lattice.name;
      EXPECT_TRUE(diagram.verification.isComplete()) << lattice.name;

      // V - E + F - C on the 3-torus.
      EXPECT_EQ(static_cast<long long>(lattice.vertices) - static_cast<long long>(lattice.edges) +
                    static_cast<long long>(lattice.faces / 2) - 1,
                0)
          << lattice.name;

      LiftedFaces lifted = liftedFaces(diagram);
      EXPECT_EQ(lifted.cornersNotMetTwice, 0u) << lattice.name;
      EXPECT_EQ(lifted.surfacesSplitWrongly, 0u) << lattice.name;
    }
  }

  // The cube's corner in full: eight sites, one branch per side of the cube, four sites to a branch.
  SKApolloniusDiagram cube = SKApolloniusDiagram::create(lattices[0].cell, {double3(0.2, 0.3, 0.4)}, {1.0});
  ASSERT_EQ(cube.vertices.size(), 1u);
  EXPECT_EQ(cube.vertices[0].siteIndices.size(), 8u);
  ASSERT_EQ(cube.vertices[0].branches.size(), 6u);
  for (const SKApolloniusBranch& branch : cube.vertices[0].branches) EXPECT_EQ(branch.sites.size(), 4u);
  for (const SKApolloniusEdge& edge : cube.edges)
  {
    ASSERT_EQ(edge.siteIndices.size(), 4u);
    EXPECT_NEAR(edge.length, a, 1.0e-9);
    EXPECT_NEAR(edge.bottleneckRadius, a * std::sqrt(2.0) / 2.0 - 1.0, 1.0e-9);
  }
}

// What holding them as one edge must not lose: every site an edge names really is at the edge's clearance at its
// narrowest point, in the frame the edge says, and neighbours in its order are the ones the cells actually
// separate. No two edges are one arc. Symmetric structures with radii that differ are the test of it, since there a
// site can be cotangent at a vertex and still leave the curve.
TEST(apollonius, every_site_of_an_edge_is_on_its_curve)
{
  const double a = 6.0;
  const double3x3 cubic(double3(a, 0.0, 0.0), double3(0.0, a, 0.0), double3(0.0, 0.0, a));
  const double3x3 fcc(double3(0.0, a / 2.0, a / 2.0), double3(a / 2.0, 0.0, a / 2.0), double3(a / 2.0, a / 2.0, 0.0));
  const double3x3 hexagonal(double3(a, 0.0, 0.0), double3(-a / 2.0, a * std::sqrt(3.0) / 2.0, 0.0),
                            double3(0.0, 0.0, 1.2 * a));
  struct Structure
  {
    const char* name;
    double3x3 cell;
    std::vector<double3> positions;
    std::vector<double> radii;
  };
  const std::vector<Structure> structures = {
      {"cubic", cubic, {double3(0.2, 0.3, 0.4)}, {1.0}},
      {"bcc", cubic, {double3(0.0, 0.0, 0.0), double3(0.5, 0.5, 0.5)}, {1.0, 1.0}},
      {"CsCl", cubic, {double3(0.0, 0.0, 0.0), double3(0.5, 0.5, 0.5)}, {1.3, 0.7}},
      {"rocksalt", fcc, {double3(0.0, 0.0, 0.0), double3(0.5, 0.5, 0.5)}, {1.3, 0.7}},
      {"hexagonal", hexagonal, {double3(0.2, 0.3, 0.4)}, {1.0}},
      {"two on a face", cubic, {double3(0.1, 0.1, 0.1), double3(0.6, 0.1, 0.1)}, {1.2, 0.5}},
      {"three on a line", cubic, {double3(0.0, 0.0, 0.0), double3(0.3, 0.0, 0.0), double3(0.6, 0.0, 0.0)}, {1.1, 0.4, 0.8}}};

  for (const Structure& structure : structures)
  {
    SKApolloniusDiagram diagram =
        SKApolloniusDiagram::create(structure.cell, structure.positions, structure.radii, 1, SKApolloniusRegion::EntireSpace);

    std::set<std::tuple<std::size_t, std::size_t, int, int, int, long long, long long>> arcs;
    for (const SKApolloniusEdge& edge : diagram.edges)
    {
      ASSERT_GE(edge.siteIndices.size(), 3u) << structure.name;
      ASSERT_EQ(edge.siteIndices.size(), edge.siteImages.size()) << structure.name;
      const double clearance = edge.bottleneckRadius;
      for (std::size_t s = 0; s < edge.siteIndices.size(); ++s)
      {
        const int3& image = edge.siteImages[s];
        double3 centre = structure.cell * (double3::fract(structure.positions[edge.siteIndices[s]]) +
                                           double3(image.x, image.y, image.z));
        EXPECT_NEAR((edge.bottleneckPosition - centre).length() - structure.radii[edge.siteIndices[s]], clearance, 1.0e-6)
            << structure.name << " site " << s << " of " << edge.siteIndices.size();
      }
      if (edge.isLoop) continue;
      const std::size_t low = std::min(edge.from, edge.to);
      const std::size_t high = std::max(edge.from, edge.to);
      const int sign = edge.from <= edge.to ? 1 : -1;
      EXPECT_TRUE(arcs.insert({low, high, sign * edge.toImage.x, sign * edge.toImage.y, sign * edge.toImage.z,
                               std::llround(edge.bottleneckRadius * 1.0e7), std::llround(edge.length * 1.0e6)})
                      .second)
          << structure.name << ": an arc held twice";
    }
  }
}

// Over all of space the complex closes on every arrangement, whatever it does: V - (E - L) + sum chi(face) - C = 0 on
// the 3-torus, a ring being a closed curve and so contributing nothing, and a face being a disc with holes, so that
// its characteristic is 2 less the number of its boundaries. It is what catches anything lost or counted twice. Small
// cells with radii far apart are where a vertex's two roots both survive with opposite signs and a region of a
// surface has a hole with vertices on it; orthogonal ones are where a sphere's own images make a cage.
TEST(apollonius, entire_space_closes_on_every_small_cell)
{
  for (bool skew : {false, true})
  {
    std::mt19937 generator(23);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    for (std::size_t atoms : {2uz, 3uz, 4uz, 6uz, 8uz})
    {
      for (std::size_t trial = 0; trial < 300; ++trial)
      {
        const double a = 4.0 + 5.0 * unit(generator);
        double3x3 cell = skew ? double3x3(double3(a, 0.0, 0.0),
                                          double3(0.13 * a + 0.2 * a * unit(generator), a * (0.9 + 0.3 * unit(generator)), 0.0),
                                          double3(0.11 * a + 0.2 * a * unit(generator), 0.07 * a + 0.2 * a * unit(generator),
                                                  a * (0.9 + 0.3 * unit(generator))))
                              : double3x3(double3(a, 0.0, 0.0), double3(0.0, a, 0.0), double3(0.0, 0.0, a));
        std::vector<double3> positions;
        std::vector<double> radii;
        for (std::size_t i = 0; i < atoms; ++i)
        {
          positions.push_back(double3(unit(generator), unit(generator), unit(generator)));
          radii.push_back(0.1 + 3.0 * unit(generator) * unit(generator));
        }

        SKApolloniusDiagram diagram = SKApolloniusDiagram::create(cell, positions, radii, 1, SKApolloniusRegion::EntireSpace);
        const SKApolloniusDiagram::Verification& verification = diagram.verification;
        const std::string where = std::format("skew {} atoms {} trial {}", skew, atoms, trial);

        EXPECT_EQ(verification.truncatedTriples, 0u) << where;
        EXPECT_EQ(verification.unpairedTriples, 0u) << where;
        EXPECT_EQ(verification.ambiguousBranches, 0u) << where;
        EXPECT_EQ(verification.unclosedFaces, 0u) << where;
        EXPECT_EQ(verification.verticesOfFullValence, verification.vertexCount) << where;
        EXPECT_TRUE(verification.isComplete()) << where;

        // Stored once per owning site, so everything over the faces counts twice.
        const std::size_t rings = verification.vertexlessLoops;
        std::size_t ringBoundaries = 0;
        for (const SKApolloniusFace& face : diagram.faces)
          for (std::size_t e : face.edgeIndices)
            if (diagram.edges[e].isLoop) ++ringBoundaries;
        std::size_t cells = 0;
        for (const SKApolloniusCell& cellOfSite : diagram.cells)
          if (!cellOfSite.isEmpty) ++cells;
        const long long characteristicOfFacesTwice = 2 * static_cast<long long>(diagram.faces.size()) -
                                                     static_cast<long long>(liftedFaces(diagram).expectedFaces) -
                                                     static_cast<long long>(ringBoundaries);
        EXPECT_EQ(2 * (static_cast<long long>(diagram.vertices.size()) - static_cast<long long>(diagram.edges.size()) +
                       static_cast<long long>(rings) - static_cast<long long>(cells)) +
                      characteristicOfFacesTwice,
                  0)
            << where;
      }
    }
  }
}

namespace
{
// The sites of `closed_trisector_without_vertices_is_found`, whose ring runs at clearances of about -1.7 to -1.05.
std::vector<double3> ringSitePositions()
{
  return {double3(9.971800, 4.331360, 8.432872), double3(10.321425, 7.695810, 6.580359),
          double3(9.147761, 8.595773, 5.606025), double3(6.869507, 8.955868, 0.762767),
          double3(7.762513, 8.832686, 4.785106), double3(6.086190, 2.744648, 7.802330)};
}
std::vector<double> ringSiteRadii() { return {5.842063, 2.142922, 3.045569, 5.403876, 3.532705, 2.818056}; }
}  // namespace

// How deep a ring runs inside the spheres is a matter for its own three sites. A far smaller site elsewhere does not
// come into it, and must not stop the search for the ring short of where the ring is.
TEST(apollonius, a_small_site_elsewhere_leaves_a_deep_ring_alone)
{
  const double edge = 12.0;
  const double3x3 cell(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge));
  const std::vector<double3> positions = ringSitePositions();
  std::vector<double> radii = ringSiteRadii();
  std::vector<double3> fractionalPositions;
  for (const double3& position : positions) fractionalPositions.push_back((1.0 / edge) * position);

  SKApolloniusDiagram alone = SKApolloniusDiagram::create(cell, fractionalPositions, radii, 1, SKApolloniusRegion::EntireSpace);
  ASSERT_EQ(alone.verification.vertexlessLoops, 1u);

  fractionalPositions.push_back(double3(0.05, 0.1, 0.25));
  radii.push_back(0.1);
  SKApolloniusDiagram withSmallSite =
      SKApolloniusDiagram::create(cell, fractionalPositions, radii, 1, SKApolloniusRegion::EntireSpace);
  ASSERT_EQ(withSmallSite.verification.vertexlessLoops, 1u);
  for (const SKApolloniusEdge& edgeOfDiagram : withSmallSite.edges)
    if (edgeOfDiagram.isLoop) EXPECT_NEAR(edgeOfDiagram.bottleneckRadius, -1.708260, 1.0e-6);
}

// A fourth site can lie on the very curve of a ring: the pencil of tangent spheres of the ring is the same for every
// site on a conic of centres, each with its own radius. Every triple of the four names the one curve, and it is one
// ring holding all four, not four rings.
TEST(apollonius, sites_on_one_closed_curve_make_one_ring)
{
  const double edge = 12.0;
  const double3x3 cell(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge));
  const std::vector<double3> positions = ringSitePositions();
  std::vector<double> radii = ringSiteRadii();
  std::vector<double3> fractionalPositions;
  for (const double3& position : positions) fractionalPositions.push_back((1.0 / edge) * position);

  SKApolloniusDiagram alone = SKApolloniusDiagram::create(cell, fractionalPositions, radii, 1, SKApolloniusRegion::EntireSpace);
  ASSERT_EQ(alone.verification.vertexlessLoops, 1u);
  const auto found = std::find_if(alone.edges.begin(), alone.edges.end(), [](const SKApolloniusEdge& e) { return e.isLoop; });
  ASSERT_NE(found, alone.edges.end());

  // The rows of the curve's two equations, about its first site; a further site is a combination of them whose
  // squared terms come out right as well, which leaves one quadratic for one coefficient given the other.
  std::array<double3, 3> centres;
  std::array<double, 3> ringRadii;
  for (std::size_t s = 0; s < 3; ++s)
  {
    const int3& image = found->siteImages[s];
    centres[s] = positions[found->siteIndices[s]] + cell * double3(image.x, image.y, image.z);
    ringRadii[s] = radii[found->siteIndices[s]];
  }
  const double3 first = centres[1] - centres[0];
  const double3 second = centres[2] - centres[0];
  const double firstRate = ringRadii[1] - ringRadii[0];
  const double secondRate = ringRadii[2] - ringRadii[0];
  const double firstConstant = double3::dot(first, first) - ringRadii[1] * ringRadii[1] + ringRadii[0] * ringRadii[0];
  const double secondConstant = double3::dot(second, second) - ringRadii[2] * ringRadii[2] + ringRadii[0] * ringRadii[0];

  std::optional<double3> fourthCentre;
  double fourthRadius = 0.0;
  for (double b = -1.5; b <= 1.5; b += 0.05)
  {
    if (std::abs(b) < 0.1 || std::abs(b - 1.0) < 0.1) continue;
    const double quadratic = double3::dot(first, first) - firstRate * firstRate;
    const double linear = 2.0 * b * double3::dot(first, second) - 2.0 * firstRate * (ringRadii[0] + b * secondRate) - firstConstant;
    const double constant = b * b * double3::dot(second, second) - (ringRadii[0] + b * secondRate) * (ringRadii[0] + b * secondRate) +
                            ringRadii[0] * ringRadii[0] - b * secondConstant;
    const double discriminant = linear * linear - 4.0 * quadratic * constant;
    if (discriminant < 0.0) continue;
    for (double sign : {1.0, -1.0})
    {
      const double a = (-linear + sign * std::sqrt(discriminant)) / (2.0 * quadratic);
      const double candidate = ringRadii[0] + a * firstRate + b * secondRate;
      if (candidate < 2.0 || std::abs(a) < 0.1 || std::abs(a - 1.0) < 0.1) continue;
      const double3 centre = centres[0] + a * first + b * second;
      if (std::abs((found->bottleneckPosition - centre).length() - candidate - found->bottleneckRadius) > 1.0e-9) continue;

      // The smallest there is, since its images have to keep off the ring as well.
      if (!fourthCentre.has_value() || candidate < fourthRadius)
      {
        fourthCentre = centre;
        fourthRadius = candidate;
      }
    }
  }
  ASSERT_TRUE(fourthCentre.has_value());

  fractionalPositions.push_back((1.0 / edge) * fourthCentre.value());
  radii.push_back(fourthRadius);
  SKApolloniusDiagram withFourth = SKApolloniusDiagram::create(cell, fractionalPositions, radii, 1, SKApolloniusRegion::EntireSpace);

  EXPECT_EQ(withFourth.verification.vertexlessLoops, 1u);
  std::size_t rings = 0;
  for (const SKApolloniusEdge& ring : withFourth.edges)
  {
    if (!ring.isLoop) continue;
    ++rings;
    EXPECT_EQ(ring.siteIndices.size(), 4u);
    EXPECT_NEAR(ring.bottleneckRadius, found->bottleneckRadius, 1.0e-6);
  }
  EXPECT_EQ(rings, 1u);
}

// The narrowest point of a ring and the direction it runs in there are read where its two branches meet, and whether
// they are seen to have met must not depend on how large the structure is. A ring is the same ring at any scale, with
// its pinch on the curve, its direction along the curve's tangent there, and every length in proportion.
TEST(apollonius, a_ring_measures_the_same_at_any_scale)
{
  std::optional<double> lengthAtOne;
  for (double scale : {1.0, 30.0})
  {
    const double edge = 12.0 * scale;
    const double3x3 cell(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge));
    std::vector<double3> fractionalPositions;
    for (const double3& position : ringSitePositions()) fractionalPositions.push_back((1.0 / 12.0) * position);
    std::vector<double> radii = ringSiteRadii();
    for (double& radius : radii) radius *= scale;

    SKApolloniusDiagram diagram = SKApolloniusDiagram::create(cell, fractionalPositions, radii, 1, SKApolloniusRegion::EntireSpace);
    ASSERT_EQ(diagram.verification.vertexlessLoops, 1u) << "scale " << scale;
    const auto ring = std::find_if(diagram.edges.begin(), diagram.edges.end(), [](const SKApolloniusEdge& e) { return e.isLoop; });
    ASSERT_NE(ring, diagram.edges.end());

    EXPECT_NEAR(ring->bottleneckRadius, -1.708260 * scale, 1.0e-6 * scale) << "scale " << scale;

    std::array<double3, 3> toSite;
    for (std::size_t s = 0; s < 3; ++s)
    {
      const int3& image = ring->siteImages[s];
      const double3 centre = cell * (fractionalPositions[ring->siteIndices[s]] + double3(image.x, image.y, image.z));
      const double3 offset = ring->bottleneckPosition - centre;
      EXPECT_NEAR(offset.length() - radii[ring->siteIndices[s]], ring->bottleneckRadius, 1.0e-6 * scale) << "scale " << scale;
      toSite[s] = (1.0 / offset.length()) * offset;
    }
    const double3 tangent = double3::normalize(double3::cross(toSite[0] - toSite[1], toSite[1] - toSite[2]));
    EXPECT_NEAR(std::abs(double3::dot(tangent, ring->bottleneckDirection)), 1.0, 1.0e-6) << "scale " << scale;

    if (!lengthAtOne.has_value()) lengthAtOne = ring->length;
    EXPECT_NEAR(ring->length, scale * lengthAtOne.value(), 1.0e-6 * scale * lengthAtOne.value()) << "scale " << scale;
  }
}


// The diagram's own tangency solve on four spheres standing on a table, one of them lifted off it by a little:
// the table is then a tangent sphere of enormous radius and the sphere nestled above the four is the small root
// of a quadratic whose leading coefficient the lift made tiny. Written out as (-b ± root) / 2a that root is a
// difference of two numbers nearly alike. It missed the four spheres by a millionth of an Ångström at a lift of
// 1e-10, and at 1e-12 it was not returned at all.
TEST(apollonius, the_tangent_sphere_is_as_exact_when_its_twin_is_nearly_a_plane)
{
  for (const double lift :
       {1.0e-2, 1.0e-4, 1.0e-6, 1.0e-8, 1.0e-10, 1.0e-11, 1.0e-12, 1.0e-13, 0.0, -1.0e-10, -1.0e-8})
  {
    const std::array<double, 4> radii{1.0, 1.3, 0.8, 1.1};
    const std::array<double3, 4> centres{double3(0.0, 0.0, radii[0]), double3(3.1, 0.2, radii[1]),
                                         double3(0.4, 2.9, radii[2]), double3(3.3, 3.4, radii[3] + lift)};

    std::size_t nestled = 0;
    for (const SKApolloniusTangentSphere& sphere : skApolloniusTangentSpheres(centres, radii))
    {
      if (sphere.radius > 100.0) continue;
      ++nestled;
      EXPECT_NEAR(sphere.radius, 21.7437, 2.3) << "lift " << lift;
      for (std::size_t i = 0; i < 4; ++i)
      {
        EXPECT_NEAR((sphere.centre - centres[i]).length(), radii[i] + sphere.radius, 1.0e-12)
            << "lift " << lift << ", sphere " << i;
      }
    }
    EXPECT_EQ(nestled, 1uz) << "lift " << lift;
  }
}

// A trisector that is a parabola, and the conics either side of it. Two equal spheres and a smaller one set so
// that the clearance changes along the plane of the curve at a rate of exactly one: the curve is then the
// parabola between an ellipse, at a rate just under one, and a hyperbola just over. The curve itself hardly
// moves as the smaller radius is changed in its thirteenth digit, so neither may the edge on it: its narrowest
// point is the parabola's own vertex, a^2 / 4L - r inside the spheres, and its length is what it is a millionth
// away. Both used to be read off points placed from the centre of the conic, which at a rate within 1e-12 of
// one is further off than the digits of a double reach, and on the ellipse's side there was no allowance for
// that at all: the narrowest point came out three hundredths of an Ångström wide of where it is, at the
// parabola itself included.
TEST(apollonius, an_edge_on_a_nearly_parabolic_trisector_does_not_move_as_the_curve_passes_through_the_parabola)
{
  const double edge = 40.0;
  const double3x3 cell(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge));
  const double3 middle(20.0, 14.0, 20.0);
  const double halfSeparation = 2.5;  // a: the two equal spheres stand this far either side of the curve's plane
  const double height = 2.0;          // L: how far along that plane the smaller sphere stands
  const double smallRadius = 1.0;     // r, the larger being r + L

  struct OnTheCurve
  {
    double bottleneck{0.0};
    double length{0.0};
    double3 position{};
    std::size_t edges{0};
  };
  auto edgeOnTheCurve = [&](double delta)
  {
    // The rate is L over the difference of the radii, so a difference of L (1 + delta) puts it delta under one.
    const std::vector<double3> positions{
        middle + double3(-halfSeparation, 0.0, 0.0), middle + double3(halfSeparation, 0.0, 0.0),
        middle + double3(0.0, height, 0.0),          middle + double3(0.3, 7.0, 3.5),
        middle + double3(-0.2, 7.5, -3.3),           middle + double3(0.4, 11.0, 0.3)};
    const double largeRadius = smallRadius + height;
    const std::vector<double> radii{largeRadius, largeRadius, largeRadius - height * (1.0 + delta),
                                    1.0,         1.1,         1.6};
    std::vector<double3> fractionalPositions;
    for (const double3& position : positions) fractionalPositions.push_back(position * (1.0 / edge));

    const SKApolloniusDiagram diagram = SKApolloniusDiagram::create(cell, fractionalPositions, radii);
    EXPECT_TRUE(diagram.verification.isComplete()) << "delta " << delta;

    OnTheCurve found;
    for (const SKApolloniusEdge& candidate : diagram.edges)
    {
      std::vector<std::size_t> sites = candidate.siteIndices;
      std::ranges::sort(sites);
      if (!std::ranges::includes(sites, std::vector<std::size_t>{0, 1, 2})) continue;
      ++found.edges;
      found.bottleneck = candidate.bottleneckRadius;
      found.length = candidate.length;
      found.position = candidate.bottleneckPosition;
    }
    return found;
  };

  // Far enough from the parabola that the curve is an ordinary conic, near enough that it has not moved.
  const OnTheCurve reference = edgeOnTheCurve(1.0e-9);
  ASSERT_EQ(reference.edges, 1uz);
  const double vertexClearance = halfSeparation * halfSeparation / (4.0 * height) - smallRadius;
  const double3 vertexOfTheParabola =
      middle + double3(0.0, height - halfSeparation * halfSeparation / (4.0 * height), 0.0);
  EXPECT_NEAR(reference.bottleneck, vertexClearance, 1.0e-7);
  EXPECT_LT((reference.position - vertexOfTheParabola).length(), 1.0e-5);

  for (const double delta : {1.0e-11, 1.0e-12, 3.0e-13, 1.0e-13, 1.0e-14, 1.0e-15, 0.0, -1.0e-15, -1.0e-14, -1.0e-13,
                             -3.0e-13, -1.0e-12, -1.0e-11, -1.0e-9})
  {
    const OnTheCurve found = edgeOnTheCurve(delta);
    ASSERT_EQ(found.edges, 1uz) << "delta " << delta;
    EXPECT_NEAR(found.bottleneck, reference.bottleneck, 1.0e-7) << "delta " << delta;
    EXPECT_NEAR(found.length, reference.length, 1.0e-6) << "delta " << delta;
    EXPECT_LT((found.position - reference.position).length(), 1.0e-5) << "delta " << delta;
  }
}

// Three sites on a line that nothing else comes near: their trisector is a circle about the line that no fourth
// site cuts, a ring without a vertex. With the outer two alike, at -a and +a with radius r, and the middle one of
// radius s, it stands in the plane across the middle at the distance (a^2 - (r - s)^2) / 2(r - s) from the line.
// The sweep of the clearance had nothing to hold on to there and the ring was not found; pushed off the line a
// little, its band of clearances fell between the clearances that were tried.
TEST(apollonius, uncut_ring_about_collinear_and_nearly_collinear_sites_is_found)
{
  const double edge = 30.0;
  const double3x3 cell(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge));
  const double3 origin(15.0, 15.0, 15.0);
  const std::vector<double> radii{1.0, 0.5, 1.0};
  const double circleRadius = (1.0 - 0.25) / (2.0 * 0.5);
  const double clearance = circleRadius - 0.5;

  for (const double displacement : {0.0, 1.0e-3, 2.0e-2})
  {
    const std::vector<double3> positions{origin + double3(-1.0, 0.0, 0.0), origin + double3(0.0, displacement, 0.0),
                                         origin + double3(1.0, 0.0, 0.0)};
    std::vector<double3> fractionalPositions;
    for (const double3& position : positions) fractionalPositions.push_back((1.0 / edge) * position);

    for (SKApolloniusRegion region : {SKApolloniusRegion::FreeSpace, SKApolloniusRegion::EntireSpace})
    {
      SKApolloniusDiagram diagram = SKApolloniusDiagram::create(cell, fractionalPositions, radii, 1, region);

      std::size_t found = 0;
      for (const SKApolloniusEdge& ring : diagram.edges)
      {
        if (!ring.isLoop || ring.siteIndices.size() != 3) continue;
        if (!std::ranges::all_of(ring.siteImages, [](const int3& image) { return image == int3(0, 0, 0); })) continue;
        ++found;
        // off the line the ring is no longer of one clearance: its narrowest point is within the displacement
        EXPECT_NEAR(ring.bottleneckRadius, clearance, 1.0e-9 + 2.0 * displacement) << "displacement " << displacement;
        EXPECT_NEAR(ring.length, 2.0 * std::numbers::pi * circleRadius, 1.0e-3 + 10.0 * displacement)
            << "displacement " << displacement;
      }
      EXPECT_EQ(found, 1u) << "displacement " << displacement;
    }
  }
}

// A region of a bisector bounded by two rings and no vertex. Four sites on one axis: between the first two the
// bisector is the plane across the middle, the small third site at its centre bites a disc out of it, and the
// large fourth one beyond takes everything outside a larger circle. What is left is an annulus between two rings,
// one face of each of the two cells; each ring was given a face of its own.
TEST(apollonius, annulus_between_two_rings_is_one_face)
{
  const double edge = 30.0;
  const double3x3 cell(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge));
  const double3 origin(15.0, 15.0, 15.0);
  const std::vector<double3> positions{origin + double3(0.0, 0.0, -2.0), origin + double3(0.0, 0.0, 2.0), origin,
                                       origin + double3(0.0, 0.0, 7.0)};
  const std::vector<double> radii{1.0, 1.0, 0.2, 3.8};
  std::vector<double3> fractionalPositions;
  for (const double3& position : positions) fractionalPositions.push_back((1.0 / edge) * position);

  SKApolloniusDiagram diagram =
      SKApolloniusDiagram::create(cell, fractionalPositions, radii, 1, SKApolloniusRegion::FreeSpace);

  // the hole at 2.1 from the axis (clearance 1.9), the rim where the fourth site is as near
  std::size_t facesOfTheFirst = 0;
  for (const SKApolloniusFace& face : diagram.faces)
  {
    if (face.site1 != 0 || face.site2 != 1 || !(face.site2Image == int3(0, 0, 0))) continue;
    ++facesOfTheFirst;
    ASSERT_EQ(face.edgeIndices.size(), 2u);
    std::vector<double> bottlenecks;
    for (std::size_t e : face.edgeIndices)
    {
      EXPECT_TRUE(diagram.edges[e].isLoop);
      bottlenecks.push_back(diagram.edges[e].bottleneckRadius);
    }
    std::ranges::sort(bottlenecks);
    EXPECT_NEAR(bottlenecks[0], 1.9, 1.0e-9);
    EXPECT_GT(bottlenecks[1], 5.0);
  }
  EXPECT_EQ(facesOfTheFirst, 1u);
}

// A ring that goes round the apex of its sheet and bounds a face of its own, with two holes in that face whose
// boundaries have vertices. Whether a ring bounds a face of its own was asked below the band of its clearances as
// well as above it, and below the band of a ring round the apex is the middle of its own disc: no such ring was
// taken to bound a face, the two holes were left as two faces, and the ring was put on the first of them.
TEST(apollonius, holes_with_vertices_in_the_disc_of_a_ring_round_the_apex_are_boundaries_of_one_face)
{
  const double edge = 50.0;
  const double3x3 cell(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge));
  const double3 origin(25.0, 25.0, 25.0);
  // two spheres of radius 5 on the axis, whose sheet is the plane between them (clearance 1 at its apex); a
  // sphere further up the axis that is as near at 7 from the axis, the ring; and two pairs of small spheres in
  // the plane at 2 from the axis on either side, each pair a hole between two vertices
  const std::vector<double3> positions{origin + double3(0.0, 0.0, -6.0),  origin + double3(0.0, 0.0, 6.0),
                                       origin + double3(0.0, 0.0, 10.0),  origin + double3(2.0, 0.3, 0.0),
                                       origin + double3(2.0, -0.3, 0.0),  origin + double3(-2.0, 0.3, 0.0),
                                       origin + double3(-2.0, -0.3, 0.0)};
  const double ringRadius = 7.0;
  const double third = 5.0 + std::sqrt(ringRadius * ringRadius + 100.0) - std::sqrt(ringRadius * ringRadius + 36.0);
  const std::vector<double> radii{5.0, 5.0, third, 0.2, 0.2, 0.2, 0.2};
  std::vector<double3> fractionalPositions;
  for (const double3& position : positions) fractionalPositions.push_back((1.0 / edge) * position);

  SKApolloniusDiagram diagram =
      SKApolloniusDiagram::create(cell, fractionalPositions, radii, 1, SKApolloniusRegion::FreeSpace);

  std::size_t facesOfTheFirst = 0;
  for (const SKApolloniusFace& face : diagram.faces)
  {
    if (face.site1 != 0 || face.site2 != 1 || !(face.site2Image == int3(0, 0, 0))) continue;
    ++facesOfTheFirst;
    // the ring and the two arcs of either hole
    EXPECT_EQ(face.edgeIndices.size(), 5u);
    std::size_t rings = 0;
    for (std::size_t e : face.edgeIndices)
    {
      if (!diagram.edges[e].isLoop) continue;
      ++rings;
      EXPECT_NEAR(diagram.edges[e].bottleneckRadius, std::sqrt(ringRadius * ringRadius + 36.0) - 5.0, 1.0e-9);
    }
    EXPECT_EQ(rings, 1u);
  }
  EXPECT_EQ(facesOfTheFirst, 1u);
}

// A slab with far more vacuum than 128 times the first radius the sites of a box are looked for within: the
// search was widened seven times and no further, the boxes in the middle of the vacuum found no site and were
// skipped, and with them the vertices there, those of the largest empty spheres of the cell.
// (Not run with the others: it takes minutes. A box far into the vacuum has the images of the slab over hundreds
// of Angstrom to either side to reckon with, thousands of sites, and there are thousands of such boxes.)
TEST(apollonius, DISABLED_the_vacuum_of_a_slab_cell_far_from_every_site_is_searched)
{
  const double height = 4000.0;
  const double3x3 cell(double3(10.0, 0.0, 0.0), double3(0.0, 10.0, 0.0), double3(0.0, 0.0, height));
  const std::vector<double3> positions{double3(1.0, 1.0, 1.0), double3(6.0, 2.0, 2.5), double3(3.0, 7.0, 1.5),
                                       double3(8.0, 8.0, 3.0), double3(5.0, 5.0, 4.0)};
  const std::vector<double> radii{1.0, 1.2, 0.9, 1.1, 1.0};
  std::vector<double3> fractionalPositions;
  for (const double3& position : positions)
    fractionalPositions.push_back(double3(position.x / 10.0, position.y / 10.0, position.z / height));

  SKApolloniusDiagram diagram =
      SKApolloniusDiagram::create(cell, fractionalPositions, radii, 1, SKApolloniusRegion::FreeSpace);

  // the empty spheres between the slab and its image, half the vacuum in radius
  double largest = 0.0;
  for (const SKApolloniusVertex& vertex : diagram.vertices) largest = std::max(largest, vertex.radius);
  EXPECT_GT(largest, 0.49 * (height - 4.0) - 2.0);
  EXPECT_LT(largest, 0.5 * height);
}

// Four spheres in a plane whose tangent sphere has its centre in that plane: a double root, whose discriminant
// is the rounding of a difference of equal numbers and of either sign. The sphere was lost where it fell below
// zero, which depends on how the four are turned and where they stand.
TEST(apollonius, tangent_sphere_in_the_plane_of_four_coplanar_centres)
{
  std::mt19937_64 generator(7);
  std::uniform_real_distribution<double> uniform(-1.0, 1.0);
  for (std::size_t n = 0; n < 2000; ++n)
  {
    const double3 normal = double3::normalize(double3(uniform(generator), uniform(generator), uniform(generator)));
    const double3 first = double3::normalize(double3::cross(normal, double3(0.3, 0.5, 0.8)));
    const double3 second = double3::cross(normal, first);
    const double3 shift(10.0 * uniform(generator), 10.0 * uniform(generator), 10.0 * uniform(generator));
    auto place = [&](double x, double y) { return shift + x * first + y * second; };
    const std::array<double3, 4> centres{place(2.0, 0.0), place(-2.0, 0.0), place(0.0, 2.8), place(0.0, -2.8)};

    const std::vector<SKApolloniusTangentSphere> spheres = skApolloniusTangentSpheres(centres, {1.0, 1.0, 1.8, 1.8});
    ASSERT_FALSE(spheres.empty()) << "orientation " << n;
    for (const SKApolloniusTangentSphere& sphere : spheres)
    {
      EXPECT_NEAR(sphere.radius, 1.0, 1.0e-5) << "orientation " << n;
      EXPECT_LT((sphere.centre - shift).length(), 1.0e-4) << "orientation " << n;
    }
  }
}

// Three overlapping spheres whose trisector is closed, lies partly inside them and carries no vertex outside
// them. Over the free region the part outside is an arc from the surface of the spheres to the surface of the
// spheres; it was closed by the chord through the atom into a ring with a bottleneck of zero, at a point inside
// the atom. It is the ring it is over all of space, with the negative bottleneck that no probe passes.
TEST(apollonius, a_ring_that_dips_into_the_spheres_keeps_its_negative_bottleneck_over_the_free_region)
{
  const double edge = 20.0;
  const double3x3 cell(double3(edge, 0, 0), double3(0, edge, 0), double3(0, 0, edge));
  const std::vector<double3> positions{double3(10, 10, 8.8) / edge, double3(10, 10.9, 10.0) / edge,
                                       double3(10, 10, 11.2) / edge};
  const std::vector<double> radii{2.0, 0.8, 2.0};

  const SKApolloniusDiagram entire =
      SKApolloniusDiagram::create(cell, positions, radii, 1, SKApolloniusRegion::EntireSpace);
  const SKApolloniusDiagram free = SKApolloniusDiagram::create(cell, positions, radii, 1, SKApolloniusRegion::FreeSpace);
  ASSERT_EQ(entire.verification.vertexlessLoops, 1u);
  ASSERT_EQ(free.verification.vertexlessLoops, 1u);

  const auto isLoop = [](const SKApolloniusEdge& e) { return e.isLoop; };
  const SKApolloniusEdge& ringOfAll = *std::find_if(entire.edges.begin(), entire.edges.end(), isLoop);
  const SKApolloniusEdge& ringOfFree = *std::find_if(free.edges.begin(), free.edges.end(), isLoop);
  EXPECT_LT(ringOfFree.bottleneckRadius, -0.1);
  EXPECT_NEAR(ringOfFree.bottleneckRadius, ringOfAll.bottleneckRadius, 1.0e-9);
  EXPECT_NEAR(ringOfFree.length, ringOfAll.length, 1.0e-9);
  // the bottleneck is where it is said to be
  EXPECT_NEAR(clearanceAt(cell, positions, radii, cell.inverse() * ringOfFree.bottleneckPosition),
              ringOfFree.bottleneckRadius, 1.0e-6);
}

// Every branch of a vertex that carries no edge is the surviving end of one clipped arc, and over all of space
// there is none: the clipped arcs are counted one for one against the branches, also on a curve that keeps
// more than one vertex outside the spheres, and a site with a vertex has a cell.
TEST(apollonius, clipped_arcs_account_for_the_branches_without_an_edge)
{
  for (unsigned seed = 1; seed <= 8; ++seed)
  {
    const RandomSites sites = makeRandomSites(12.0, 30, seed, 0.4, 2.4);
    const SKApolloniusDiagram free = SKApolloniusDiagram::create(sites.cell, sites.fractionalPositions, sites.radii);
    EXPECT_EQ(free.verification.branchesWithoutEdge, free.verification.truncatedTriples) << "seed " << seed;
    EXPECT_EQ(free.verification.unpairedTriples, 0u) << "seed " << seed;
    EXPECT_EQ(free.verification.unsampledArcs, 0u) << "seed " << seed;
    EXPECT_TRUE(free.verification.isComplete()) << "seed " << seed;
    for (const SKApolloniusCell& cellOfSite : free.cells)
    {
      if (!cellOfSite.vertexIndices.empty()) EXPECT_FALSE(cellOfSite.isEmpty) << "seed " << seed;
    }

    const SKApolloniusDiagram entire = SKApolloniusDiagram::create(sites.cell, sites.fractionalPositions, sites.radii, 1,
                                                                 SKApolloniusRegion::EntireSpace);
    EXPECT_EQ(entire.verification.branchesWithoutEdge, 0u) << "seed " << seed;
    EXPECT_EQ(entire.verification.truncatedTriples, 0u) << "seed " << seed;
    EXPECT_TRUE(entire.verification.isComplete()) << "seed " << seed;
  }
}


// A face hump off the axis of its sheet with a hole in it: the disc that the third site leaves of the sheet of the
// first two, and a fourth site nearer in the middle of that disc. Off the axis the ring of the disc has the third
// site nearer below and above its band of clearances, bounds a face of its own, and was given that face whatever
// was inside: the ring of the hole was a second face, and Euler's formula one over.
TEST(apollonius, a_hole_in_a_face_hump_off_the_axis_is_a_boundary_of_the_same_face)
{
  const double edge = 20.0;
  const double3x3 cell(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge));
  const double3 origin(10.0, 10.0, 10.0);
  const std::vector<double3> positions{origin, origin + double3(4.0, 0.0, 0.0), origin + double3(-2.0, 2.0, 0.0),
                                       origin + double3(0.17695448, -0.17659873, 0.0)};
  const std::vector<double> radii{0.5, 2.0, 3.15, 0.27};
  std::vector<double3> fractionalPositions;
  for (const double3& position : positions) fractionalPositions.push_back((1.0 / edge) * position);

  for (const SKApolloniusRegion region : {SKApolloniusRegion::EntireSpace, SKApolloniusRegion::FreeSpace})
  {
    const SKApolloniusDiagram diagram = SKApolloniusDiagram::create(cell, fractionalPositions, radii, 1, region);
    // every ring is on one face of each of the two sites of its sheet, and two rings of one sheet that are the rim
    // and the hole of one region are on the same face
    std::size_t facesOfRingsOfTheFirstPair = 0;
    std::size_t ringsOfTheFirstPair = 0;
    for (const SKApolloniusFace& face : diagram.faces)
    {
      if (face.site1 != 0 || face.site2 != 1 || !(face.site2Image == int3(0, 0, 0))) continue;
      std::size_t rings = 0;
      for (std::size_t e : face.edgeIndices)
        if (diagram.edges[e].isLoop) ++rings;
      if (rings > 0) ++facesOfRingsOfTheFirstPair;
      ringsOfTheFirstPair += rings;
    }
    // the rim of the disc and the rim of the hole in it
    ASSERT_EQ(ringsOfTheFirstPair, 2uz) << "region " << static_cast<int>(region);
    EXPECT_EQ(facesOfRingsOfTheFirstPair, 1uz) << "region " << static_cast<int>(region);
    EXPECT_EQ(diagram.verification.ringsOfUncertainFace, 0uz);
  }
}


// The same disc with three small sites round its middle: each is nearer in a lobe, the lobes meet at vertices and
// close a hole in the disc, and in the middle between them the two sites of the sheet are the nearest again, an
// island of the sheet inside the hole. The rim of the island is not a boundary of the disc. Every boundary inside
// the disc was put on its face: the island and the disc around the hole were one face, closed, and one short.
TEST(apollonius, an_island_in_a_hole_of_a_face_hump_is_a_face_of_its_own)
{
  const double edge = 20.0;
  const double3x3 cell(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge));
  const double3 origin(10.0, 10.0, 10.0);
  const std::vector<double3> positions{origin,
                                       origin + double3(4.0, 0.0, 0.0),
                                       origin + double3(-2.0, 2.0, 0.0),
                                       origin + double3(0.21376, -0.338092, 0.0),
                                       origin + double3(0.306495, -0.245654, 0.075597),
                                       origin + double3(0.306495, -0.245654, -0.075597)};
  const std::vector<double> radii{0.5, 2.0, 3.15, 0.111203, 0.111203, 0.111203};
  std::vector<double3> fractionalPositions;
  for (const double3& position : positions) fractionalPositions.push_back((1.0 / edge) * position);

  for (const SKApolloniusRegion region : {SKApolloniusRegion::EntireSpace, SKApolloniusRegion::FreeSpace})
  {
    const SKApolloniusDiagram diagram = SKApolloniusDiagram::create(cell, fractionalPositions, radii, 1, region);
    std::size_t facesWithTheRing = 0;
    std::size_t facesOfVerticesAlone = 0;
    for (const SKApolloniusFace& face : diagram.faces)
    {
      if (face.site1 != 0 || face.site2 != 1 || !(face.site2Image == int3(0, 0, 0))) continue;
      std::size_t rings = 0;
      for (std::size_t e : face.edgeIndices)
        if (diagram.edges[e].isLoop) ++rings;
      if (rings > 0)
      {
        ++facesWithTheRing;
        // the rim of the disc with the rim of the hole in it
        EXPECT_GT(face.edgeIndices.size(), rings);
      }
      else
      {
        ++facesOfVerticesAlone;
      }
    }
    EXPECT_EQ(facesWithTheRing, 1uz) << "region " << static_cast<int>(region);
    EXPECT_EQ(facesOfVerticesAlone, 1uz) << "region " << static_cast<int>(region);
    EXPECT_EQ(diagram.verification.ringsOfUncertainFace, 0uz);
  }
}

// The grid of the sites was built from the input before anything looked at whether it is finite (SKVoronoi does
// refuse such input, but it is made after the grid): the conversion of a position, a radius or a cell that is not
// a number to the index of a bin is anything at all, a bin before the first among them, and was written to. (The
// values are made from their bits: the tests are compiled with -ffast-math as the kits are.)
TEST(apollonius, inputs_that_are_not_finite_are_refused)
{
  const double notANumber = std::bit_cast<double>(std::uint64_t{0x7FF8000000000000ull});
  const double infinite = std::bit_cast<double>(std::uint64_t{0x7FF0000000000000ull});
  const double3x3 cubic(double3(6.0, 0.0, 0.0), double3(0.0, 6.0, 0.0), double3(0.0, 0.0, 6.0));
  const std::vector<double3> sites{double3(0.1, 0.2, 0.3), double3(0.6, 0.7, 0.8)};
  const std::vector<double> radii{1.0, 1.2};

  for (const double value : {notANumber, infinite, -infinite})
  {
    double3x3 cell = cubic;
    cell.by = value;
    EXPECT_THROW(SKApolloniusDiagram::create(cell, sites, radii), std::invalid_argument);

    std::vector<double3> moved = sites;
    moved[1].z = value;
    EXPECT_THROW(SKApolloniusDiagram::create(cubic, moved, radii), std::invalid_argument);

    EXPECT_THROW(SKApolloniusDiagram::create(cubic, sites, {1.0, value}), std::invalid_argument);
  }
  // a radius whose square is out of the range of a double, and a cell whose faces are
  EXPECT_THROW(SKApolloniusDiagram::create(cubic, sites, {1.0, 1.0e200}), std::invalid_argument);
  const double3x3 vast(double3(1.0e-150, 0.0, 0.0), double3(0.0, 1.0e200, 0.0), double3(0.0, 0.0, 1.0e200));
  EXPECT_THROW(SKApolloniusDiagram::create(vast, sites, radii), std::invalid_argument);

  // and what is finite is taken as before
  const SKApolloniusDiagram diagram = SKApolloniusDiagram::create(cubic, sites, radii);
  EXPECT_GT(diagram.largestEmptySphereRadius(), 0.0);
}

// A straight trisector whose clearance turns inside the spheres, with all of its vertices in the free region on
// one side of that turn. Three equal spheres around the line x = y = 10 leave a clearance of -0.5 where the line
// passes their plane, and two more spheres put vertices on it at z = 3.4, 8.4 and 9.1; the fourth, at z = 0.2,
// is inside the spheres and not in the diagram. The lowest vertex sends its edge down the line, into the spheres:
// a clipped arc. It runs outwards from the end of an open curve, and such an edge was always taken for one that
// is short of a vertex further out, where the clearance grows without bound: it does not grow this way. The arc
// was not counted with the clipped ones, and a diagram that is complete was reported as one that is not.
TEST(apollonius, an_arc_that_runs_from_the_end_of_an_open_trisector_into_the_spheres_is_clipped)
{
  const double edge = 20.0;
  const double3x3 cell(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge));
  const double third = 2.0 * std::numbers::pi / 3.0;
  std::vector<double3> positions;
  std::vector<double> radii;
  for (std::size_t k = 0; k < 3; ++k)
  {
    const double angle = third * static_cast<double>(k);
    positions.push_back(double3(10.0 + 4.5 * std::cos(angle), 10.0 + 4.5 * std::sin(angle), 0.0) / edge);
    radii.push_back(5.0);
  }
  positions.push_back(double3(11.15, 10.0, 3.5) / edge);
  radii.push_back(0.5);
  positions.push_back(double3(10.0, 10.0, 17.5) / edge);
  radii.push_back(3.2);

  const SKApolloniusDiagram diagram = SKApolloniusDiagram::create(cell, positions, radii);

  // the lowest vertex of the free region on the line, with the clearance the field itself has there
  bool found = false;
  for (const SKApolloniusVertex& vertex : diagram.vertices)
  {
    const double3 position = vertex.position;
    if (std::abs(position.x - 10.0) > 1.0e-6 || std::abs(position.y - 10.0) > 1.0e-6) continue;
    if (std::abs(position.z - 3.423) > 0.01) continue;
    found = true;
    EXPECT_NEAR(vertex.radius, clearanceAt(cell, positions, radii, position / edge), 1.0e-8);
  }
  EXPECT_TRUE(found);

  EXPECT_EQ(diagram.verification.unpairedTriples, 0u);
  EXPECT_GT(diagram.verification.truncatedTriples, 0u);
  EXPECT_LE(diagram.verification.branchesWithoutEdge, diagram.verification.truncatedTriples);
  EXPECT_LE(diagram.verification.unclosedFaces, diagram.verification.truncatedSheets);
  EXPECT_TRUE(diagram.verification.isComplete());
}
