module;

module voronoi_network;

import std;

import int3;
import double3;
import double3x3;
import unit_cell;
import skvoronoi;
import skapolloniusdiagram;

constexpr double mergeTolerance = 0.02;  // Å; zeo++ VOR_NODE_MERGE_THRESHOLD

// How far along the segment [a, b] its point nearest the origin is, from 0 at a to 1 at b.
double parameterNearestOriginOnSegment(const double3& a, const double3& b)
{
  double3 ab = b - a;
  double denominator = double3::dot(ab, ab);
  return (denominator > 0.0) ? std::clamp(-double3::dot(a, ab) / denominator, 0.0, 1.0) : 0.0;
}

// Squared distance from the origin to the segment [a, b].
double distanceSquaredOriginToSegment(const double3& a, const double3& b)
{
  double3 closest = a + parameterNearestOriginOnSegment(a, b) * (b - a);
  return double3::dot(closest, closest);
}

// At most two spheres are tangent to four, so the answer fits in a pair of them. Which matters
// because the walk below solves this millions of times and a vector would allocate at every one.
struct TangentSpheres
{
  std::array<ApolloniusSphere, 2> spheres{};
  std::size_t count{0};

  void add(const ApolloniusSphere& sphere) { spheres[count++] = sphere; }
  const ApolloniusSphere* begin() const { return spheres.data(); }
  const ApolloniusSphere* end() const { return spheres.data() + count; }
};

// `weights` are the |x_i|^2 - r_i^2 of the four, which depend on one sphere each and not on the
// quadruple, so the walk below works them out once per atom instead of once per quadruple it appears in.
TangentSpheres tangentSpheresOf(const std::array<double3, 4>& centres, const std::array<double, 4>& radii,
                                const std::array<double, 4>& weights)
{
  // A sphere of radius t centred at c that touches all four from outside satisfies
  // |c - x_i| = r_i + t. Squaring gives |c|^2 - 2 c.x_i + |x_i|^2 = t^2 + 2 r_i t + r_i^2, and
  // subtracting the i = 0 equation cancels both |c|^2 and t^2, leaving three equations that are
  // linear in c and t:
  //     2 (x_i - x_0) . c + 2 (r_i - r_0) t = (|x_i|^2 - r_i^2) - (|x_0|^2 - r_0^2)
  double3 rows[3]{2.0 * (centres[1] - centres[0]), 2.0 * (centres[2] - centres[0]),
                  2.0 * (centres[3] - centres[0])};
  double3 rightHandSide(weights[1] - weights[0], weights[2] - weights[0], weights[3] - weights[0]);
  double3 timeCoefficient(2.0 * (radii[1] - radii[0]), 2.0 * (radii[2] - radii[0]), 2.0 * (radii[3] - radii[0]));

  // Both unknowns are solved from the same three rows, by Cramer's rule written with cross products.
  // The two right-hand sides then share the three cofactor vectors and the one determinant, and the
  // whole solve costs a single division; forming the inverse matrix instead would compute the
  // determinant a second time and divide nine times, which the walk below cannot afford to do a
  // million times over.
  double3 cofactor0 = double3::cross(rows[1], rows[2]);
  double3 cofactor1 = double3::cross(rows[2], rows[0]);
  double3 cofactor2 = double3::cross(rows[0], rows[1]);
  double determinant = double3::dot(rows[0], cofactor0);

  // Coplanar or coincident centres leave the centre undetermined along a direction as a function of t,
  // and the solve below, which writes it as one, has nothing to divide by. The test is |det| < 1e-12 s^3
  // for s the longest row, squared throughout so that neither the row lengths nor the scale need a root
  // taken of them.
  //
  // That is not to say there is no tangent sphere. Four centres in a plane with radii that differ have a
  // pair of them, one either side of the plane and of one radius: the rows then fix t, and it is the centre
  // that is free, along the normal. Returning nothing for those took a stepping stone away from the walk
  // wherever four atoms of two kinds lie in a plane, which in a crystal is everywhere. They are handed to
  // the diagram's own solve, which takes the line of solutions from the null space of the rows and so has
  // no such case; it is slower, and is called for this arrangement and for a root of the solve below that
  // does not meet the conditions it was solved from.
  //
  // Neither solve gives out a sphere wider than 'widestSphere', from where on the numbers its radius and its
  // centre are written in are further apart than the millionth of an Angstrom a tangency is held to (below).
  // To four atoms such a sphere is a plane. For four spheres standing on a table the second tangent sphere is
  // the table, and rounding made a sphere of 1e13 A or more of it in some of the orientations the same four can
  // be given in, and not in the others.
  constexpr double widestSphere = 1.0e-6 / std::numeric_limits<double>::epsilon();
  const auto fromTheNullSpace = [&]()
  {
    TangentSpheres spheres;
    for (const SKApolloniusTangentSphere& sphere : skApolloniusTangentSpheres(centres, radii))
    {
      if (sphere.radius <= widestSphere) spheres.add(ApolloniusSphere{sphere.centre, sphere.radius});
    }
    return spheres;
  };
  double scaleSquared =
      std::max({rows[0].length_squared(), rows[1].length_squared(), rows[2].length_squared()});
  if (scaleSquared <= 0.0) return {};
  if (determinant * determinant < 1.0e-24 * scaleSquared * scaleSquared * scaleSquared) return fromTheNullSpace();

  double inverseDeterminant = 1.0 / determinant;
  // centre at t = 0
  double3 base = inverseDeterminant * (rightHandSide.x * cofactor0 + rightHandSide.y * cofactor1 +
                                       rightHandSide.z * cofactor2);
  // centre moves by -t * direction
  double3 direction = inverseDeterminant * (timeCoefficient.x * cofactor0 + timeCoefficient.y * cofactor1 +
                                            timeCoefficient.z * cofactor2);

  // Substituting c = base - t * direction into |c - x_0| = r_0 + t gives a quadratic in t.
  double3 offset = base - centres[0];
  double a = double3::dot(direction, direction) - 1.0;
  double b = -2.0 * (double3::dot(offset, direction) + radii[0]);
  double c = double3::dot(offset, offset) - radii[0] * radii[0];

  std::array<double, 2> roots{};
  std::size_t rootCount = 0;
  if (a == 0.0)
  {
    // The equation is linear only where it has no quadratic term at all: the centre then moves exactly as
    // fast as the radius grows, as for four spheres standing on a table, whose other tangent sphere is the
    // table itself. It was taken as linear wherever |a| < 1e-14, with b held to the same number although b is a
    // length. But -c / b is a root of the quadratic only where 4 a c is nothing beside b^2, and between the
    // two it is not one: four spheres with no tangent sphere (a > 0, b^2 < 4 a c) were given a sphere, and
    // the sphere there is when a < 0 < c, sqrt(-c / a) in radius, was left out or given as -c / b instead.
    // The formulas below need no help with a small a, taking each root from the sum that does not cancel.
    if (b != 0.0) roots[rootCount++] = -c / b;
  }
  else
  {
    double discriminant = b * b - 4.0 * a * c;
    // A double root is a discriminant of nought formed as the difference of two equal numbers, and comes out as
    // their rounding, of either sign: the one tangent sphere of four spheres that have just one was lost
    // whenever the rounding fell below nought, in about half of the orientations the same four can be given in,
    // and was two spheres a hair apart in the other half. What is nothing against the terms it is formed of is
    // taken as nothing, as in the solve of the diagram itself ('skApolloniusTangentSpheres'), by the two squares
    // that c is the difference of.
    const double discriminantScale =
        b * b + 4.0 * std::abs(a) * (double3::dot(offset, offset) + radii[0] * radii[0]);
    if (std::abs(discriminant) <= 1.0e-11 * discriminantScale) discriminant = 0.0;
    if (discriminant < 0.0) return {};

    // The two roots, (-b + root) / 2a first, each from the sum that does not cancel. Written out as
    // that formula, the root that stays finite as a goes to zero is a difference of two numbers nearly
    // alike, and it is the tangent sphere there is: the other is the one going off to infinity.
    double sum = -0.5 * (b + std::copysign(std::sqrt(discriminant), b));
    if (sum == 0.0)
    {
      roots[rootCount++] = 0.0;
    }
    else if (discriminant == 0.0)
    {
      // (the double root once: it was given twice, two spheres that are one)
      roots[rootCount++] = sum / a;
    }
    else
    {
      roots[rootCount++] = (b >= 0.0) ? c / sum : sum / a;
      roots[rootCount++] = (b >= 0.0) ? sum / a : c / sum;
    }
  }

  // Every root is held to the four conditions it was solved from, |c - x_i| = r_i + t, before it is given out.
  //
  // The solve above writes the centre as base - t * direction, and where the four centres are close to one
  // plane both of those are long, as one over the height of the fourth above the plane of the other three.
  // The centre is then the difference of two long vectors, and a, b and c are of the size of their squares,
  // with the discriminant a small difference of large ones. Well above the determinant at which the centres
  // count as coplanar, the two tangent spheres, one either side of the plane and nearly of one radius, were
  // taken for a double root and given as a single sphere standing in the plane, as far inside the four as the
  // two real ones stand off it (centres 4 A apart with the fourth 1e-6 A out of the plane of the others: one
  // sphere missing the fourth by 1.9 A), and above that the spheres were out by a rounding that grows as the
  // inverse square of the height. No bound on the determinant says where this begins, since it depends on
  // the radii as much as on the centres; the conditions themselves do.
  //
  // The tolerance is the one the diagram's own solve holds its roots to, a millionth of the tangent distance,
  // or of an Angstrom where that distance is less than one, so that a sphere is accepted by one rule whichever
  // solve found it. Where a root fails, all are taken from that solve, which reads the line of solutions off
  // the null space of the rows and does not lose its digits to centres near one plane. (Compared as squares,
  // which is the same comparison without a root taken: the distance is to lie between the tangent distance
  // less the tolerance and the tangent distance plus it.)
  TangentSpheres spheres;
  for (std::size_t r = 0; r < rootCount; ++r)
  {
    double t = roots[r];
    if (t < 0.0 || t > widestSphere) continue;
    const ApolloniusSphere sphere{base - t * direction, t};
    for (std::size_t i = 0; i < 4; ++i)
    {
      const double tangentDistance = radii[i] + t;
      const double allowed = 1.0e-6 * std::max(1.0, tangentDistance);
      const double nearest = tangentDistance - allowed;
      const double farthest = tangentDistance + allowed;
      const double distanceSquared = (sphere.centre - centres[i]).length_squared();
      if (tangentDistance < 0.0 || distanceSquared > farthest * farthest ||
          (nearest > 0.0 && distanceSquared < nearest * nearest))
      {
        return fromTheNullSpace();
      }
    }
    spheres.add(sphere);
  }
  return spheres;
}

std::vector<ApolloniusSphere> apolloniusTangentSpheres(const std::array<double3, 4>& centres,
                                                       const std::array<double, 4>& radii)
{
  std::array<double, 4> weights{};
  for (std::size_t i = 0; i < 4; ++i) weights[i] = double3::dot(centres[i], centres[i]) - radii[i] * radii[i];

  TangentSpheres spheres = tangentSpheresOf(centres, radii, weights);
  return std::vector<ApolloniusSphere>(spheres.begin(), spheres.end());
}

// Whether the clearance of the network's atoms peaks at a point where it is `radius`.
//
// It rises in a direction that turns away from every atom the free sphere there touches, or that is square to
// some of them and turns away from the rest, and falls in every other. So the point is a peak when there is no
// such direction, which is when the directions to the atoms touched have it inside their hull. The directions
// that turn away from all of a set that spans space, where there are any, fill a cone, and an edge of that cone
// is square to two of the set: so the normals of the pairs, either way round, are all that have to be tried. A
// set that lies in a plane has the normal of the plane itself for such a direction.
//
// Touching is told to a millionth of an Angstrom, which is what the tangent spheres above are held to, and the
// directions to a millionth as well. A point that is a peak by less than that is not said to be one.
static bool clearancePeaksAt(const VoronoiNetwork& network, const double3& point, double radius)
{
  constexpr double tolerance = 1.0e-6;
  const UnitCell& unitCell = network.unitCell;
  if (network.atomRadii.empty() || network.atomRadii.size() != network.atomPositionsFractional.size()) return false;

  // The images of an atom, from the one nearest in fractions on, that a sphere touching the free one can reach.
  const double farthest = radius + std::ranges::max(network.atomRadii) + tolerance;
  const double3 widths = unitCell.perpendicularWidths();
  const int nx = static_cast<int>(farthest / widths.x + 0.5);
  const int ny = static_cast<int>(farthest / widths.y + 0.5);
  const int nz = static_cast<int>(farthest / widths.z + 0.5);
  const double3 pointFractional = unitCell.inverseCell * point;
  std::vector<double3> touched;
  for (std::size_t j = 0; j < network.atomRadii.size(); ++j)
  {
    const double reach = radius + network.atomRadii[j] + tolerance;
    const double3 difference = network.atomPositionsFractional[j] - pointFractional;
    const double3 wrapped = difference - double3::rint(difference);
    for (int x = -nx; x <= nx; ++x)
      for (int y = -ny; y <= ny; ++y)
        for (int z = -nz; z <= nz; ++z)
        {
          const double3 way = unitCell.cell * (wrapped + double3(x, y, z));
          const double distanceSquared = double3::dot(way, way);
          if (distanceSquared > 0.0 && distanceSquared < reach * reach) touched.push_back(way.normalized());
        }
  }

  bool spansAPlane = false;
  for (std::size_t first = 0; first < touched.size(); ++first)
  {
    for (std::size_t second = first + 1; second < touched.size(); ++second)
    {
      double3 normal = double3::cross(touched[first], touched[second]);
      const double length = normal.length();
      if (length < tolerance) continue;
      normal = normal / length;
      spansAPlane = true;
      bool towards = false;
      bool away = false;
      for (const double3& direction : touched)
      {
        const double along = double3::dot(normal, direction);
        towards = towards || along > tolerance;
        away = away || along < -tolerance;
      }
      if (!towards || !away) return false;
    }
  }
  return spansAPlane;
}

// A slightly split vertex can form a plateau of numerically equal clearances.
// Merge such nodes first so an uphill exit disqualifies the whole plateau.
std::vector<std::size_t> VoronoiNetwork::roomMaxima() const
{
  std::vector<std::size_t> parent(nodes.size());
  std::iota(parent.begin(), parent.end(), 0uz);
  auto root = [&](std::size_t i)
  {
    while (parent[i] != i) i = parent[i] = parent[parent[i]];
    return i;
  };
  auto tolerance = [](double r) { return 1.0e-9 * std::max(1.0, r); };
  for (const auto& edge : edges)
  {
    const double a = nodes[edge.from].radius, b = nodes[edge.to].radius;
    const double peak = std::max(a, b);
    if (std::abs(a - b) > tolerance(peak) || edge.radius < peak - tolerance(peak)) continue;
    const auto i = root(edge.from), j = root(edge.to);
    if (nodes[i].maximalRadius < nodes[j].maximalRadius) parent[i] = j;
    else parent[j] = i;
  }
  std::vector<bool> rises(nodes.size());
  for (const auto& edge : edges)
  {
    for (const auto end : {edge.from, edge.to})
    {
      const auto other = end == edge.from ? edge.to : edge.from;
      const double r = nodes[end].radius;
      if (edge.radius >= r - tolerance(r) && nodes[other].radius > r + tolerance(r) &&
          root(end) != root(other)) rises[root(end)] = true;
    }
  }
  std::vector<std::size_t> rooms;
  for (std::size_t i = 0; i < nodes.size(); ++i)
  {
    if (parent[i] != i || rises[i] || nodes[i].maximalRadius <= 0.0) continue;
    if (std::fabs(unitCell.volume) > 0.0 && std::ranges::any_of(rooms, [&](std::size_t j)
        {
          return unitCell.shortestImage(nodes[i].maximalPosition - nodes[j].maximalPosition, nullptr).length() < 1.e-6;
        })) continue;
    rooms.push_back(i);
  }

  // All of the above asks it of the vertices, by `radius`, and what a node has for its room is the peak its walk
  // reached, `maximalRadius` at `maximalPosition`. The two are one in a network whose nodes are the peaks
  // themselves (the Apollonius and the sampled ones). In the radical one, where the radii of the atoms differ,
  // the vertex next to a peak stands off it, towards the larger atoms, and has less room than the peak and often
  // less than the window to the room next door. A room of 2.0 A whose vertex has 1.33 A, beside a room of 1.6 A
  // behind a window of 1.5 A, is then a node the clearance rises from, to the vertex of the smaller room along an
  // edge that is nowhere narrower than 1.33 A, and it was left out, the smaller room being listed alone. So was
  // one of two rooms whose vertices have one clearance and an edge between them that keeps it: a plateau of the
  // vertices, with peaks in two places.
  //
  // So a node that is left out above for its vertex is a room for its peak, where that is one the clearance falls
  // from every way, and where no node listed has walked to it. That it does fall has to be looked at. The peak
  // being higher than those of the nodes the vertex leads on to does not say so, as a walk can stop short of the
  // top, on a slope: a dozen nodes in a cell of MFI stopped half an Angstrom and more from the peak of a channel,
  // higher than any of the nodes they lead on to, where there is no room but the one that peak stands for. Two
  // peaks nearer each other than the vertices that are gathered into one node are one room.
  if (!(std::fabs(unitCell.volume) > 0.0)) return rooms;
  std::vector<char> listed(nodes.size(), 0);
  for (const std::size_t i : rooms) listed[i] = 1;
  for (std::size_t i = 0; i < nodes.size(); ++i)
  {
    const VoronoiNode& node = nodes[i];
    if (listed[i] || node.maximalRadius <= std::max(0.0, node.radius + tolerance(node.radius))) continue;
    if (std::ranges::any_of(rooms, [&](std::size_t j)
        {
          // (the clearance changes by no more than the distance gone, so peaks that differ by more are further apart)
          return std::abs(node.maximalRadius - nodes[j].maximalRadius) < mergeTolerance &&
                 unitCell.shortestImage(node.maximalPosition - nodes[j].maximalPosition, nullptr).length() <
                     mergeTolerance;
        })) continue;
    if (clearancePeaksAt(*this, node.maximalPosition, node.maximalRadius)) rooms.push_back(i);
  }
  std::ranges::sort(rooms);
  return rooms;
}

double VoronoiNetwork::largestIncludedSphereDiameter() const
{
  double maximum = 0.0;
  for (const VoronoiNode& node : nodes) maximum = std::max(maximum, node.maximalRadius);
  return 2.0 * maximum;
}

VoronoiNetwork VoronoiNetwork::create(const UnitCell& unitCell,
                                      const std::vector<double3>& fractionalPositions,
                                      const std::vector<double>& givenRadii)
{
  VoronoiNetwork network;
  network.unitCell = unitCell;
  // Empty radii ask the diagram for the ordinary, unweighted Voronoi construction. From here on there is
  // one radius per atom whatever was asked, since everything below and everything downstream indexes the
  // radii by atom and takes the largest of them, and an unweighted atom is one of radius zero.
  const std::vector<double> radii =
      givenRadii.empty() ? std::vector<double>(fractionalPositions.size(), 0.0) : givenRadii;
  network.atomRadii = radii;

  const double3x3 cell = unitCell.cell;
  const double3x3 inverseCell = unitCell.inverseCell;

  // Radical (power) Voronoi diagram: the tessellation depends on the atom radii, matching
  // zeo++/voro++ semantics for radii-dependent pore analysis.
  SKVoronoi voronoi(cell, fractionalPositions, radii);
  network.atomPositionsFractional = voronoi.positions();
  const std::size_t numberOfAtoms = network.atomPositionsFractional.size();
  network.atomNodeVectors.assign(numberOfAtoms, {});

  // Gathering the vertices of the cells into nodes, after zeo++/voro++ voronoi_network. A vertex of the
  // diagram is a vertex of every cell that meets there, four of them or more, each of which has worked
  // it out for itself; and where the structure is nearly symmetric, a vertex that symmetry would make
  // one comes apart into several a few hundredths of an Ångström from each other. Left as they are, a
  // split node drops the constricting atom from some of its edges, which overestimates bottleneck
  // radii (Df) and node radii (Di). So vertices nearer each other than mergeTolerance are one node.
  //
  // Nearer is a distance. zeo++ asks instead that each Cartesian component of the difference be less
  // than the tolerance, which is a cube round the node and reaches 1.7 times as far along its diagonals
  // as along the axes: two vertices 0.03 Å apart are then one node or two according to which way the
  // crystal happens to be turned.
  //
  // And one node is everything joined by such pairs, however many steps it takes to get from one vertex
  // of it to another. zeo++ maps each vertex onto the first node already made that is near enough, and
  // makes a node of it otherwise. That depends on the order the vertices come in: of three in a row,
  // each near the next and the ends not near each other, the middle one goes with whichever end came
  // first, and the node stands where its first vertex stood. The order is that of the atoms in the
  // input and of the corners within each cell, neither of which is anything about the crystal, so the
  // same crystal with its atoms listed otherwise, or turned, came out with another network. Joined up
  // instead, the nodes are a property of the vertices alone, and a node stands at the mean of its
  // vertices, which turns with the crystal.
  //
  // What that gives up is a bound on how far across a node can be: a row of vertices each within the
  // tolerance of the next is one node however long the row. There is no such row in a diagram short of
  // a vertex of very many cells come apart, and gathering that into one node is what the tolerance is
  // for.
  // (the size of it: a cell altered by hand can carry a sign, and the widths of the bins would have it too)
  double volume = std::fabs(unitCell.volume);
  double3 perpendicularWidths(volume / double3::cross(cell[1], cell[2]).length(),
                              volume / double3::cross(cell[2], cell[0]).length(),
                              volume / double3::cross(cell[0], cell[1]).length());
  // The number of bins along each axis for bins no narrower than 'width', and no more of them in all than
  // 'most', which is the number of things that are put in them. The bins of the vertices were 1 A wide whatever
  // the cell holds, as many as it has cubic Angstroms (a sparse cell of 1000 A has a thousand million of them,
  // a vector each, for a few thousand vertices), and the widths were converted to integers as they came, which
  // is not defined for one beyond the range of the integer. The bins are made wider, along the axis that has
  // the most of them, until there are no more of them than there are things: a bin wider than asked for holds
  // everything a narrower one would.
  const auto binsFor = [&](double width, std::size_t most)
  {
    constexpr double largest = 1048576.0;
    const auto along = [&](double extent)
    { return std::max(1, static_cast<std::int32_t>(std::min(extent / width, largest))); };
    int3 count(along(perpendicularWidths.x), along(perpendicularWidths.y), along(perpendicularWidths.z));
    const auto total = [&]()
    {
      return static_cast<std::size_t>(count.x) * static_cast<std::size_t>(count.y) *
             static_cast<std::size_t>(count.z);
    };
    while (total() > std::max(most, 1uz))
    {
      std::int32_t& widest = count.x >= count.y && count.x >= count.z ? count.x : (count.y >= count.z ? count.y : count.z);
      if (widest <= 1) break;
      widest = (widest + 1) / 2;
    }
    return count;
  };

  // With one or two bins along an axis the -1 and +1 offsets wrap onto bins that are already
  // covered, so the scan range is narrowed to visit each neighbouring bin exactly once.
  auto offsetLow = [](std::int32_t count) { return count >= 3 ? -1 : 0; };
  auto offsetHigh = [](std::int32_t count) { return count >= 2 ? 1 : 0; };

  std::vector<SKVoronoiCell> cells = voronoi.computeAllCells();

  // Every vertex of every cell, numbered through: those of cell i from firstVertexOfCell[i] on.
  std::vector<std::size_t> firstVertexOfCell(cells.size() + 1, 0);
  for (std::size_t i = 0; i < cells.size(); ++i)
  {
    firstVertexOfCell[i + 1] = firstVertexOfCell[i] + cells[i].verticesCartesian.size();
  }
  const std::size_t numberOfCellVertices = firstVertexOfCell.back();

  // Bins of 1 Å or wider (always > mergeTolerance), which keeps the ±1-bin neighbour search exact.
  const int3 binCount = binsFor(1.0, numberOfCellVertices);

  std::vector<double3> vertexWrapped(numberOfCellVertices);   // fractional, in the home cell
  std::vector<double> vertexClearance(numberOfCellVertices);  // to the surface of the cell's own atom
  std::vector<int3> vertexBin(numberOfCellVertices);
  std::vector<std::vector<std::size_t>> vertexBins(static_cast<std::size_t>(binCount.x) *
                                                   static_cast<std::size_t>(binCount.y) *
                                                   static_cast<std::size_t>(binCount.z));
  auto binIndex = [&](std::int32_t bx, std::int32_t by, std::int32_t bz) -> std::size_t
  {
    return static_cast<std::size_t>(bx) +
           static_cast<std::size_t>(binCount.x) *
               (static_cast<std::size_t>(by) + static_cast<std::size_t>(binCount.y) * static_cast<std::size_t>(bz));
  };
  for (std::size_t i = 0; i < cells.size(); ++i)
  {
    for (std::size_t v = 0; v < cells[i].verticesCartesian.size(); ++v)
    {
      const std::size_t vertex = firstVertexOfCell[i] + v;
      const double3& relative = cells[i].verticesCartesian[v];  // relative to the site
      const double3 wrapped = double3::fract(network.atomPositionsFractional[i] + inverseCell * relative);
      vertexWrapped[vertex] = wrapped;
      vertexClearance[vertex] = relative.length() - radii[i];
      vertexBin[vertex] = int3(std::min(binCount.x - 1, static_cast<std::int32_t>(wrapped.x * binCount.x)),
                               std::min(binCount.y - 1, static_cast<std::int32_t>(wrapped.y * binCount.y)),
                               std::min(binCount.z - 1, static_cast<std::int32_t>(wrapped.z * binCount.z)));
      vertexBins[binIndex(vertexBin[vertex].x, vertexBin[vertex].y, vertexBin[vertex].z)].push_back(vertex);
    }
  }

  // From one vertex to another of the same home cell by the shortest way round, in fractions. Rounding each
  // fraction to the nearest whole gives the shortest way for two points nearer than half the least width of the
  // cell, and for no others for certain: a lattice of 5 A given as a = (5,0,0), b = (1000,5,0), c = (0,0,5) is
  // 0.025 A wide across b and c, vertices 0.02 A apart are 0.8 of a apart in fractions, and rounded they were
  // 1 A apart: not joined, with their nodes and the shifts of the edges between them elsewhere.
  //
  // Whether rounding gave the shortest way is read off what it gave. A displacement shorter than half the least
  // width has every fraction below a half (a fraction is the displacement along the normal of a pair of faces
  // over the width between them), and two displacements with every fraction below a half that differ by whole
  // cell vectors are one. So a rounded way that comes out shorter than half the least width is the shortest,
  // and one that does not is at least that long by any image; then the shortest image is asked of the cell.
  //
  // It was decided once for the cell instead, by its least width being more than eight tolerances, on the
  // ground that the vertices of one node are nearer each other than that. Each is near the next, and that is
  // all: in a = (5,0,0), b = (145,5,0), c = (0,0,5), 0.172 A wide, a row of six vertices 0.019 A apart is one
  // node 0.095 A long, more than half the width, and the way from its first vertex to its last was rounded to
  // one a cell vector out: the node, the mean of its vertices, stood 0.9 A from them, and the edges to it were
  // up to 0.6 A longer or shorter than they are.
  const double halfLeastWidth =
      0.5 * std::min({perpendicularWidths.x, perpendicularWidths.y, perpendicularWidths.z});
  auto roundedWay = [](const double3& from, const double3& to)
  {
    double3 difference = to - from;
    difference.x -= std::round(difference.x);
    difference.y -= std::round(difference.y);
    difference.z -= std::round(difference.z);
    return difference;
  };
  auto shortestWay = [&](const double3& from, const double3& to)
  {
    const double3 rounded = roundedWay(from, to);
    const double3 cartesian = cell * rounded;
    if (double3::dot(cartesian, cartesian) < halfLeastWidth * halfLeastWidth) return rounded;
    return inverseCell * unitCell.shortestImage(cartesian, nullptr);
  };
  // Whether two vertices are nearer than the tolerance is settled by the rounded way alone where the tolerance
  // is within half the least width: shorter than the tolerance it is the shortest way, and otherwise no image
  // is nearer than half the least width, which is no nearer than the tolerance.
  const bool roundingSettlesNearness = mergeTolerance <= halfLeastWidth;

  // The vertices joined up: each pointing at another of its node until one points at itself.
  std::vector<std::size_t> joinedTo(numberOfCellVertices);
  std::iota(joinedTo.begin(), joinedTo.end(), std::size_t{0});
  auto headOf = [&](std::size_t vertex)
  {
    while (joinedTo[vertex] != vertex)
    {
      joinedTo[vertex] = joinedTo[joinedTo[vertex]];
      vertex = joinedTo[vertex];
    }
    return vertex;
  };
  for (std::size_t vertex = 0; vertex < numberOfCellVertices; ++vertex)
  {
    const int3& bin = vertexBin[vertex];
    for (std::int32_t dz = offsetLow(binCount.z); dz <= offsetHigh(binCount.z); ++dz)
      for (std::int32_t dy = offsetLow(binCount.y); dy <= offsetHigh(binCount.y); ++dy)
        for (std::int32_t dx = offsetLow(binCount.x); dx <= offsetHigh(binCount.x); ++dx)
        {
          std::size_t neighbouringBin =
              binIndex((bin.x + dx + binCount.x) % binCount.x, (bin.y + dy + binCount.y) % binCount.y,
                       (bin.z + dz + binCount.z) % binCount.z);
          for (std::size_t other : vertexBins[neighbouringBin])
          {
            // Each pair once, and none that is joined already.
            if (other >= vertex) continue;
            std::size_t head = headOf(vertex);
            std::size_t otherHead = headOf(other);
            if (head == otherHead) continue;

            double3 cartesian = cell * roundedWay(vertexWrapped[vertex], vertexWrapped[other]);
            if (!roundingSettlesNearness) cartesian = unitCell.shortestImage(cartesian, nullptr);
            if (double3::dot(cartesian, cartesian) < mergeTolerance * mergeTolerance)
            {
              // The lower number heads, so that a node is headed by the first of its vertices.
              joinedTo[std::max(head, otherHead)] = std::min(head, otherHead);
            }
          }
        }
  }

  // A node to each head, in the order of the heads, standing at the mean of its vertices. The mean is taken
  // of the ways from the head, which are short, so that a node lying across a face of the cell is not
  // averaged from both sides of it. Its radius is the least clearance any of its cells gave it.
  constexpr std::size_t noNode = std::numeric_limits<std::size_t>::max();
  std::vector<std::size_t> nodeOfVertex(numberOfCellVertices, noNode);
  std::vector<double3> meanWay;
  std::vector<std::size_t> numberOfVertices;
  for (std::size_t i = 0; i < cells.size(); ++i)
  {
    for (std::size_t vertex = firstVertexOfCell[i]; vertex < firstVertexOfCell[i + 1]; ++vertex)
    {
      const std::size_t head = headOf(vertex);
      if (nodeOfVertex[head] == noNode)
      {
        nodeOfVertex[head] = network.nodes.size();
        VoronoiNode node;
        node.radius = vertexClearance[vertex];
        network.nodes.push_back(std::move(node));
        meanWay.push_back(double3(0.0, 0.0, 0.0));
        numberOfVertices.push_back(0);
      }
      const std::size_t nodeIndex = nodeOfVertex[head];
      nodeOfVertex[vertex] = nodeIndex;

      VoronoiNode& node = network.nodes[nodeIndex];
      node.radius = std::min(node.radius, vertexClearance[vertex]);
      if (std::find(node.atomIndices.begin(), node.atomIndices.end(), i) == node.atomIndices.end())
      {
        node.atomIndices.push_back(i);
      }
      meanWay[nodeIndex] += shortestWay(vertexWrapped[head], vertexWrapped[vertex]);
      ++numberOfVertices[nodeIndex];
    }
  }
  for (std::size_t vertex = 0; vertex < numberOfCellVertices; ++vertex)
  {
    if (headOf(vertex) != vertex) continue;
    const std::size_t nodeIndex = nodeOfVertex[vertex];
    VoronoiNode& node = network.nodes[nodeIndex];
    node.fractional = double3::fract(vertexWrapped[vertex] +
                                     meanWay[nodeIndex] / static_cast<double>(numberOfVertices[nodeIndex]));
    node.position = cell * node.fractional;
  }
  // How far a node stands from the farthest of its vertices. An edge was measured between the vertices of a cell
  // and is laid between the nodes, each end moved by no more than this.
  std::vector<double> nodeSpread(network.nodes.size(), 0.0);
  for (std::size_t vertex = 0; vertex < numberOfCellVertices; ++vertex)
  {
    const std::size_t nodeIndex = nodeOfVertex[vertex];
    const double3 way = shortestWay(vertexWrapped[headOf(vertex)], vertexWrapped[vertex]) -
                        meanWay[nodeIndex] / static_cast<double>(numberOfVertices[nodeIndex]);
    nodeSpread[nodeIndex] = std::max(nodeSpread[nodeIndex], (cell * way).length());
  }

  // Undirected edges keyed by (min node, max node, oriented lattice shift). Every cell that
  // shares an edge registers its own bottleneck contribution, so entries are collected into a
  // flat vector and reduced afterwards. Keeping the shift as three separate key components
  // avoids packing them into one integer, and sorting once is cheaper than maintaining a tree
  // with an allocation per edge.
  struct EdgeEntry
  {
    std::array<std::int64_t, 5> key;  // from node, to node, and the three lattice shift components
    double radius;
    double length;
  };
  std::vector<EdgeEntry> edgeEntries;

  std::size_t numberOfFaceEdges = 0;
  for (const SKVoronoiCell& polyhedron : cells)
    for (const SKVoronoiFace& face : polyhedron.faces) numberOfFaceEdges += face.vertexIndices.size();
  edgeEntries.reserve(numberOfFaceEdges);

  for (std::size_t i = 0; i < cells.size(); ++i)
  {
    const SKVoronoiCell& polyhedron = cells[i];
    double3 siteFractional = network.atomPositionsFractional[i];
    double radiusI = radii[i];

    // The node of each vertex, and the whole cell vectors the vertex (unwrapped) stands from it: all of the
    // way from the node but the little a node is from its own vertices. Rounded where that settles it, as for
    // the ways between vertices above, and asked of the cell where it does not.
    std::vector<std::size_t> vertexNode(polyhedron.verticesCartesian.size());
    std::vector<int3> vertexCells(polyhedron.verticesCartesian.size());
    for (std::size_t v = 0; v < polyhedron.verticesCartesian.size(); ++v)
    {
      const double3& relative = polyhedron.verticesCartesian[v];  // relative to the site
      vertexNode[v] = nodeOfVertex[firstVertexOfCell[i] + v];

      const double3 fromNode = siteFractional + inverseCell * relative - network.nodes[vertexNode[v]].fractional;
      const double3 whole(std::round(fromNode.x), std::round(fromNode.y), std::round(fromNode.z));
      const double3 rest = cell * (fromNode - whole);
      vertexCells[v] = double3::dot(rest, rest) < halfLeastWidth * halfLeastWidth
                           ? int3(static_cast<std::int32_t>(std::lround(whole.x)),
                                  static_cast<std::int32_t>(std::lround(whole.y)),
                                  static_cast<std::int32_t>(std::lround(whole.z)))
                           : unitCell.translationToShortestImage(cell * fromNode);

      network.atomNodeVectors[i].push_back({vertexNode[v], relative});
    }

    for (const SKVoronoiFace& face : polyhedron.faces)
    {
      std::size_t count = face.vertexIndices.size();
      for (std::size_t k = 0; k < count; ++k)
      {
        std::size_t p = face.vertexIndices[k];
        std::size_t q = face.vertexIndices[(k + 1) % count];

        // Lattice shift between the two endpoint nodes along this edge. Using the merged
        // node positions (rather than floor() of each cell's unwrapped vertex coordinate)
        // makes the shift image-invariant, so all cells that share a Voronoi edge register
        // it under the same (node,node,shift) key. That is essential: the edge's bottleneck
        // radius is the minimum contribution over those cells, and a split key would drop
        // the constricting atom and overestimate the throat.
        //
        // Each end is whole cell vectors from its node, and the shift is the difference of the two. (It was
        // the difference of the two ways from the nodes, rounded: right while the little that each end is
        // from its node adds up to less than half a fraction, which in a thin cell two nodes of several
        // vertices each exceed between them when neither does alone.)
        const int3 delta(vertexCells[q].x - vertexCells[p].x, vertexCells[q].y - vertexCells[p].y,
                         vertexCells[q].z - vertexCells[p].z);

        double3 relativeP = polyhedron.verticesCartesian[p];
        double3 relativeQ = polyhedron.verticesCartesian[q];
        double length = (relativeQ - relativeP).length();

        // Drop degenerate self-edges. A self-loop with a non-zero lattice shift is a
        // legitimate periodic edge (e.g. every edge of a single-atom lattice), but only if
        // its two endpoints are geometrically distinct: when they merge to the same node
        // yet straddle a cell boundary the segment is (near) zero-length, which would
        // otherwise fake a wide percolating channel with bottleneck equal to the node
        // radius. Skip both the zero-shift case and the zero-length case.
        if (vertexNode[p] == vertexNode[q] &&
            ((delta.x == 0 && delta.y == 0 && delta.z == 0) || length < mergeTolerance))
          continue;

        // Bottleneck contribution of atom i: closest approach of the edge segment to the
        // atom centre (segment expressed relative to the atom).
        double bottleneck = std::sqrt(distanceSquaredOriginToSegment(relativeP, relativeQ)) - radiusI;

        std::size_t a = vertexNode[p];
        std::size_t b = vertexNode[q];
        int3 orientedDelta = delta;
        // one key per undirected edge: the lower node first, and for a periodic self-loop (a == b) the
        // lexicographically positive offset, so that its two orientations do not become two edges
        const bool negativeSelfLoop = a == b && std::tuple(delta.x, delta.y, delta.z) < std::tuple(0, 0, 0);
        if (a > b || negativeSelfLoop)
        {
          std::swap(a, b);
          orientedDelta = int3(-delta.x, -delta.y, -delta.z);
        }
        std::array<std::int64_t, 5> edgeKey{
            static_cast<std::int64_t>(a),               static_cast<std::int64_t>(b),
            static_cast<std::int64_t>(orientedDelta.x), static_cast<std::int64_t>(orientedDelta.y),
            static_cast<std::int64_t>(orientedDelta.z)};
        edgeEntries.push_back(EdgeEntry{edgeKey, bottleneck, length});
      }
    }
  }

  // A stable sort groups the contributions to each edge while leaving the first-registered one
  // at the front of its run, so the retained length is the one insertion order would have kept.
  std::stable_sort(edgeEntries.begin(), edgeEntries.end(),
                   [](const EdgeEntry& lhs, const EdgeEntry& rhs) { return lhs.key < rhs.key; });

  std::size_t numberOfUniqueEdges = 0;
  for (std::size_t i = 0; i < edgeEntries.size(); ++i)
    if (i == 0 || edgeEntries[i].key != edgeEntries[i - 1].key) ++numberOfUniqueEdges;
  network.edges.reserve(2 * numberOfUniqueEdges);

  for (std::size_t start = 0; start < edgeEntries.size();)
  {
    // The bottleneck is the tightest contribution over the cells that share the edge.
    std::size_t end = start;
    double radius = edgeEntries[start].radius;
    while (end < edgeEntries.size() && edgeEntries[end].key == edgeEntries[start].key)
    {
      radius = std::min(radius, edgeEntries[end].radius);
      ++end;
    }

    const std::array<std::int64_t, 5>& key = edgeEntries[start].key;
    std::size_t a = static_cast<std::size_t>(key[0]);
    std::size_t b = static_cast<std::size_t>(key[1]);
    int3 delta(static_cast<std::int32_t>(key[2]), static_cast<std::int32_t>(key[3]),
               static_cast<std::int32_t>(key[4]));
    double length = edgeEntries[start].length;

    network.edges.push_back(VoronoiEdge{a, b, delta, radius, length});
    network.edges.push_back(VoronoiEdge{b, a, int3(-delta.x, -delta.y, -delta.z), radius, length});

    start = end;
  }

  // Every radius above is a clearance to the atoms whose cells bound that node or edge. The
  // tessellation is radical, so adjacency is decided by the power distance |x-x_j|^2 - r_j^2
  // while the room for a probe is the clearance |x-x_j| - r_j; the two disagree once the radii
  // differ, and an atom that bounds nothing here can still be the nearest in clearance. Left
  // uncorrected the radii are therefore too large, and an edge can be reported as wider than a
  // sphere can actually pass. Recomputing each radius as a minimum over all nearby atoms makes
  // the bottlenecks a rigorous lower bound: a sphere of that radius really does fit everywhere
  // along the edge. For equal radii the radical diagram is the ordinary Voronoi diagram and the
  // bounding atoms are already the nearest ones, so this pass leaves the network untouched.
  double maximumAtomRadius = 0.0;
  for (double radius : radii) maximumAtomRadius = std::max(maximumAtomRadius, radius);

  // No clearance in a periodic structure exceeds half the cell's longest diagonal: every point
  // lies in some image of the cell, within that distance of one of its corners, and the images
  // of any one atom sit at the same offset from every corner. The bound keeps the searches below
  // finite, as a tangent sphere solved from four nearly coplanar atoms can be arbitrarily wide.
  double maximumClearance = 0.5 * unitCell.longestDiagonal();

  // Cell list over the atoms, sized for roughly four atoms per bin.
  double atomTargetBinSize = std::cbrt(volume / std::max(1.0, static_cast<double>(numberOfAtoms) / 4.0));
  // (no more bins than atoms: a cell that is long along one axis and thinner than a bin along the others had
  // as many bins as its length holds, whatever the number of atoms)
  const int3 atomBinCount = binsFor(atomTargetBinSize, numberOfAtoms);
  // (the index of a bin in the type the bins are counted in: it was worked out in 32-bit integers)
  const auto atomBinIndex = [&](std::int32_t bx, std::int32_t by, std::int32_t bz)
  {
    return (static_cast<std::size_t>(bz) * static_cast<std::size_t>(atomBinCount.y) + static_cast<std::size_t>(by)) *
               static_cast<std::size_t>(atomBinCount.x) +
           static_cast<std::size_t>(bx);
  };
  double3 atomBinWidth(perpendicularWidths.x / static_cast<double>(atomBinCount.x),
                       perpendicularWidths.y / static_cast<double>(atomBinCount.y),
                       perpendicularWidths.z / static_cast<double>(atomBinCount.z));

  std::vector<double3> atomPositionsCartesian(numberOfAtoms);
  std::vector<std::vector<std::size_t>> atomBins(static_cast<std::size_t>(atomBinCount.x) *
                                                 static_cast<std::size_t>(atomBinCount.y) *
                                                 static_cast<std::size_t>(atomBinCount.z));
  for (std::size_t j = 0; j < numberOfAtoms; ++j)
  {
    const double3& fractional = network.atomPositionsFractional[j];
    atomPositionsCartesian[j] = cell * fractional;
    std::int32_t bx = std::min(atomBinCount.x - 1, static_cast<std::int32_t>(fractional.x * atomBinCount.x));
    std::int32_t by = std::min(atomBinCount.y - 1, static_cast<std::int32_t>(fractional.y * atomBinCount.y));
    std::int32_t bz = std::min(atomBinCount.z - 1, static_cast<std::int32_t>(fractional.z * atomBinCount.z));
    atomBins[atomBinIndex(bx, by, bz)].push_back(j);
  }

  // Splits an out-of-range bin coordinate into a wrapped index and the image it came from.
  auto binAndImage = [](std::int32_t coordinate, std::int32_t extent)
  {
    std::int32_t image = (coordinate >= 0) ? coordinate / extent : -((-coordinate + extent - 1) / extent);
    return std::pair<std::int32_t, std::int32_t>{coordinate - image * extent, image};
  };

  // Half the longest diagonal of a bin, which is the radius of the sphere about a bin's centre that
  // contains it. Together with the centre it says how near a bin can come to a point, and so which
  // bins are worth looking inside. Stepping one bin along an axis moves by a fixed vector, so a bin's
  // centre is reached by adding whole steps rather than by a coordinate transform of its own.
  double binCircumradius = 0.0;
  double3 binStepX = cell * double3(1.0 / static_cast<double>(atomBinCount.x), 0.0, 0.0);
  double3 binStepY = cell * double3(0.0, 1.0 / static_cast<double>(atomBinCount.y), 0.0);
  double3 binStepZ = cell * double3(0.0, 0.0, 1.0 / static_cast<double>(atomBinCount.z));
  for (double sx : {-0.5, 0.5})
    for (double sy : {-0.5, 0.5})
      for (double sz : {-0.5, 0.5})
        binCircumradius = std::max(binCircumradius, (sx * binStepX + sy * binStepY + sz * binStepZ).length());

  // Visits every atom image whose centre lies within searchRadius of the given wrapped point.
  //
  // The bins enumerated are a box around the point, but the region asked for is a ball, and in a box
  // wide enough to hold a ball most of the bins are outside it. So each bin is measured before it is
  // opened, by the distance from the point to its centre less its circumradius, which is how near
  // anything in it can be. This is measured on the centre and circumradius rather than per axis
  // because the axes of a triclinic cell are not perpendicular, and a bound taken along them
  // separately would not bound the distance.
  //
  // That measurement has to be cheaper than the atoms it saves, or the box is merely paid for twice
  // over. So it is a squared length against a squared reach, with no root, and the centre it needs is
  // built by accumulating the axis steps down the loop nest, with no transform and nothing else per
  // bin. The wrapped bin index and image are only worked out for the bins that survive it.
  auto forEachAtomNear = [&](const double3& wrappedCentre, double searchRadius, auto&& visit)
  {
    double3 centreFractional = inverseCell * wrappedCentre;
    std::int32_t cx = std::min(atomBinCount.x - 1, static_cast<std::int32_t>(centreFractional.x * atomBinCount.x));
    std::int32_t cy = std::min(atomBinCount.y - 1, static_cast<std::int32_t>(centreFractional.y * atomBinCount.y));
    std::int32_t cz = std::min(atomBinCount.z - 1, static_cast<std::int32_t>(centreFractional.z * atomBinCount.z));

    // A displacement of searchRadius spans at most ceil(searchRadius / bin width) bins; the
    // extra bin absorbs the position of the centre within its own bin.
    int3 span(static_cast<std::int32_t>(std::ceil(searchRadius / atomBinWidth.x)) + 1,
              static_cast<std::int32_t>(std::ceil(searchRadius / atomBinWidth.y)) + 1,
              static_cast<std::int32_t>(std::ceil(searchRadius / atomBinWidth.z)) + 1);
    double binReach = searchRadius + binCircumradius;
    double binReachSquared = binReach * binReach;

    // The centre of the point's own bin, as seen from the point.
    double3 ownBinCentre = (static_cast<double>(cx) + 0.5) * binStepX + (static_cast<double>(cy) + 0.5) * binStepY +
                           (static_cast<double>(cz) + 0.5) * binStepZ - wrappedCentre;

    for (std::int32_t oz = -span.z; oz <= span.z; ++oz)
    {
      double3 alongZ = ownBinCentre + static_cast<double>(oz) * binStepZ;
      for (std::int32_t oy = -span.y; oy <= span.y; ++oy)
      {
        double3 alongZY = alongZ + static_cast<double>(oy) * binStepY;
        for (std::int32_t ox = -span.x; ox <= span.x; ++ox)
        {
          double3 binCentre = alongZY + static_cast<double>(ox) * binStepX;
          if (double3::dot(binCentre, binCentre) > binReachSquared) continue;

          auto [bx, lx] = binAndImage(cx + ox, atomBinCount.x);
          auto [by, ly] = binAndImage(cy + oy, atomBinCount.y);
          auto [bz, lz] = binAndImage(cz + oz, atomBinCount.z);
          std::size_t bin = atomBinIndex(bx, by, bz);
          if (atomBins[bin].empty()) continue;

          double3 imageShift =
              cell * double3(static_cast<double>(lx), static_cast<double>(ly), static_cast<double>(lz));
          for (std::size_t j : atomBins[bin])
          {
            visit(j, atomPositionsCartesian[j] + imageShift);
          }
        }
      }
    }
  };

  // The stored radius is an upper bound on the true clearance, so only atoms within
  // (radius + largest atom radius) of the feature can lower it.
  for (VoronoiNode& node : network.nodes)
  {
    double clearance = node.radius;
    forEachAtomNear(node.position, node.radius + maximumAtomRadius,
                    [&](std::size_t j, const double3& atomImage)
                    { clearance = std::min(clearance, (node.position - atomImage).length() - radii[j]); });
    node.radius = clearance;
  }

  // Edges were emitted as consecutive forward/backward pairs sharing one radius.
  for (std::size_t i = 0; i + 1 < network.edges.size(); i += 2)
  {
    VoronoiEdge& forward = network.edges[i];
    double3 p = network.nodes[forward.from].position;
    double3 q = network.nodes[forward.to].position + cell * double3(static_cast<double>(forward.delta.x),
                                                                    static_cast<double>(forward.delta.y),
                                                                    static_cast<double>(forward.delta.z));

    // The segment can leave the cell, so shift it to sit around its own wrapped midpoint.
    double3 midpoint = 0.5 * (p + q);
    double3 wrappedMidpoint = cell * double3::fract(inverseCell * midpoint);
    double3 shift = wrappedMidpoint - midpoint;
    double halfLength = 0.5 * (q - p).length();
    // The length is that of the edge between the two nodes. It was the distance between the two vertices as the
    // first cell to list the edge had them, before they were gathered into their nodes: off by up to twice the
    // distance vertices are gathered over, and by which cell came first, which is the order of the atoms.
    forward.length = 2.0 * halfLength;
    network.edges[i + 1].length = 2.0 * halfLength;

    // Where the edge is narrowest goes with how narrow it is. The radius is the least, over the atoms, of
    // the distance from an atom to the segment less its radius, and the least over the atoms of a least
    // over the segment is the least clearance anywhere on the segment: it is the clearance at the point of
    // the segment nearest the atom that sets it. So the edge has a narrowest point after all, and that
    // point is kept, with the direction of the segment, which is the way the passage runs there.
    //
    // The radius coming in was taken on the segment as each cell saw it, between its own vertices, and
    // this pass is on the segment between the nodes those vertices were gathered into. The two are the
    // same segment unless a node is several vertices, and then they differ by about the distance vertices
    // are gathered over and the radius kept is the smaller. So the clearance at the point kept is the
    // radius, or more than it by that little.
    double clearance = forward.radius;
    double narrowest = std::numeric_limits<double>::max();
    double along = 0.0;
    // (The atom that set the radius is that far, less its own radius, from the segment the cell measured, and
    // further from this one by as much as the ends were moved. Without that allowance it could be out of reach:
    // the radius stood, but the narrowest point was put at another atom, or nowhere.)
    forEachAtomNear(wrappedMidpoint,
                    halfLength + forward.radius + maximumAtomRadius +
                        std::max(nodeSpread[forward.from], nodeSpread[forward.to]),
                    [&](std::size_t j, const double3& atomImage)
                    {
                      double3 a = p + shift - atomImage;
                      double3 b = q + shift - atomImage;
                      double t = parameterNearestOriginOnSegment(a, b);
                      double distance = (a + t * (b - a)).length() - radii[j];
                      if (distance < narrowest)
                      {
                        narrowest = distance;
                        along = t;
                      }
                      clearance = std::min(clearance, distance);
                    });
    forward.radius = clearance;
    network.edges[i + 1].radius = clearance;

    // In the frame where `from` is in the home cell, which for the edge taken the other way round is one
    // lattice translation away and runs the other way.
    if (narrowest < std::numeric_limits<double>::max() && halfLength > 0.0)
    {
      VoronoiEdge& backward = network.edges[i + 1];
      forward.bottleneckPosition = p + along * (q - p);
      forward.bottleneckDirection = (q - p) / (2.0 * halfLength);
      forward.hasBottleneckGeometry = true;
      backward.bottleneckPosition = forward.bottleneckPosition - (q - network.nodes[forward.to].position);
      backward.bottleneckDirection = -forward.bottleneckDirection;
      backward.hasBottleneckGeometry = true;
    }
  }

  // The radii above are now honest, but they are measured at the radical vertices, and that is
  // not where the free space is widest. The clearance min_j(|x - x_j| - r_j) peaks at an
  // Apollonius vertex, the centre of a sphere tangent to four atoms; the two coincide only when
  // the surrounding radii are equal, which is why the correction above leaves Di short. Each node
  // therefore walks from its vertex to the peak of its own pocket, using the closed form above to
  // supply the steps.
  struct Candidate
  {
    double3 centre;
    double radius;
    double clearance;
    double weight;  // |x|^2 - r^2, which the tangency solve needs and which is the atom's alone
  };
  std::vector<Candidate> candidates;
  constexpr std::size_t maximumApolloniusIterations = 16;
  constexpr std::size_t apolloniusCandidateCount = 8;
  constexpr std::size_t apolloniusCandidateLimit = 20;  // the most taken once ties are let in
  constexpr double apolloniusCandidateTie = 1.0e-9;     // Å; nearer than this in clearance is as near
  constexpr double apolloniusConvergenceTolerance = 1.0e-12;

  // Whether the segment between two points lies in the void: no atom reaches it. Measured on the
  // atoms around its midpoint, as the edges' bottlenecks are.
  //
  // 'width' is the clearance the segment has to keep: half that of the vertex the walk started from. A segment
  // that merely touches no atom also threads a window far narrower than the sphere it carries, a pinhole between a
  // channel and a sealed cage: the vertex of the channel then took the peak of the cage for its own (the largest
  // free sphere of the channel that of a room it cannot reach), and the vertex of the cage a peak in the channel,
  // which left the cage without a blocking sphere. Half the clearance is what a jump inside one room always
  // keeps: from a point of clearance r to the centre of a free sphere of radius R that holds it, at distance D < R,
  // the clearance along the way is at least (R + r - D) / 2 > r / 2 (it falls by no more than the distance gone
  // from either end), so no ascent inside a pocket's free ball is turned back.
  auto segmentIsFree = [&](const double3& a, const double3& b, double width)
  {
    double3 midpoint = 0.5 * (a + b);
    double3 wrappedMidpoint = cell * double3::fract(inverseCell * midpoint);
    double3 shift = wrappedMidpoint - midpoint;
    double halfLength = 0.5 * (b - a).length();
    const double keep = std::max(0.0, width - 1.0e-9);
    bool free = true;
    forEachAtomNear(wrappedMidpoint, halfLength + maximumAtomRadius + keep,
                    [&](std::size_t j, const double3& atomImage)
                    {
                      if (!free) return;
                      double squared = distanceSquaredOriginToSegment(a + shift - atomImage, b + shift - atomImage);
                      const double reach = radii[j] + keep;
                      if (keep > 0.0 ? squared < reach * reach : squared <= reach * reach) free = false;
                    });
    return free;
  };

  // A vertex inside an atom is no place to start from: no segment out of it is free, so the walk
  // could not leave it, and the pocket it would have belonged to has its own vertices to walk from.
  for (VoronoiNode& node : network.nodes)
  {
    node.maximalRadius = node.radius;
    node.maximalPosition = node.position;
    if (node.radius <= 0.0) continue;

    // One solve is not enough: the four atoms tightest at the radical vertex are usually not the
    // four the maximal sphere ends up touching. So walk. Each step jumps to the Apollonius vertex
    // of the currently tightest four and keeps it only if the true clearance there is larger.
    //
    // Recording the clearance rather than the tangent radius is what makes this safe: a clearance
    // is by definition the radius of a sphere that touches nothing, so no step can ever claim
    // room that is not there, and no separate emptiness test is needed. Monotonicity does the
    // rest: the walk cannot cycle because the clearance strictly increases. What it does not do
    // by itself is keep the walk in its own pore, since a jump is a jump and not a path, and a
    // tangent sphere solved from atoms on this side of a wall can sit on the other side of it. So
    // a jump is taken only along a segment that stays clear of every atom, which keeps the walk
    // inside the free space it started in and lets it go as far as that space does. A bound on the
    // jump's length cannot do the same job: tied to the vertex's own clearance it stopped the walk
    // dead wherever a vertex sat near a wall, and the peak of a pocket is routinely several such
    // clearances from the vertices around it.
    //
    // The candidates are the atoms whose surfaces lie within the current clearance of the point,
    // and one more atom radius beyond that: the four the next sphere touches are not all within
    // reach of the point it is solved from, and a walk that only sees the atoms already touching
    // it has nothing to climb with. It halts at a point no tangent solve improves, the local peak.
    double3 point = node.position;
    for (std::size_t iteration = 0; iteration < maximumApolloniusIterations; ++iteration)
    {
      candidates.clear();
      forEachAtomNear(point, node.maximalRadius + 2.0 * maximumAtomRadius,
                      [&](std::size_t j, const double3& atomImage)
                      {
                        candidates.push_back(Candidate{atomImage, radii[j],
                                                       (point - atomImage).length() - radii[j],
                                                       double3::dot(atomImage, atomImage) - radii[j] * radii[j]});
                      });
      if (candidates.size() < 4) break;

      // Which four atoms the peak touches is not known in advance, and simply taking the four
      // tightest stalls short of it. Try every quadruple drawn from the nearest few instead; the
      // radius test below discards almost all of them before any real work is done.
      //
      // The nearest few are not cut off between two atoms that are equally near. Where the structure has
      // symmetry they come in shells, six at one clearance and six at the next, and a cut through a shell
      // takes whichever of its atoms rounding put first: the quadruple the peak needs is then among the
      // candidates or not by accident, and of six nodes that symmetry makes alike four reached their peak
      // and two stayed where they were. So an atom as near as the last one taken is taken too, up to a
      // limit that holds a shell of twelve beyond the first eight.
      std::size_t sorted = std::min(apolloniusCandidateLimit, candidates.size());
      std::partial_sort(candidates.begin(), candidates.begin() + static_cast<std::ptrdiff_t>(sorted),
                        candidates.end(),
                        [](const Candidate& lhs, const Candidate& rhs) { return lhs.clearance < rhs.clearance; });
      std::size_t considered = std::min(apolloniusCandidateCount, sorted);
      while (considered < sorted &&
             candidates[considered].clearance - candidates[considered - 1].clearance < apolloniusCandidateTie)
      {
        ++considered;
      }

      double bestClearance = node.maximalRadius;
      double3 bestPoint = point;
      for (std::size_t i0 = 0; i0 < considered; ++i0)
        for (std::size_t i1 = i0 + 1; i1 < considered; ++i1)
          for (std::size_t i2 = i1 + 1; i2 < considered; ++i2)
            for (std::size_t i3 = i2 + 1; i3 < considered; ++i3)
            {
              std::array<double3, 4> tangentCentres{candidates[i0].centre, candidates[i1].centre,
                                                    candidates[i2].centre, candidates[i3].centre};
              std::array<double, 4> tangentRadii{candidates[i0].radius, candidates[i1].radius, candidates[i2].radius,
                                                 candidates[i3].radius};
              std::array<double, 4> tangentWeights{candidates[i0].weight, candidates[i1].weight,
                                                   candidates[i2].weight, candidates[i3].weight};

              for (const ApolloniusSphere& sphere : tangentSpheresOf(tangentCentres, tangentRadii, tangentWeights))
              {
                // The sphere touches all four, so the clearance at its centre cannot exceed its
                // radius; a shorter radius cannot improve on what we already have.
                if (sphere.radius <= bestClearance) continue;
                // A sphere wider than any clearance the cell admits is not empty, and its centre is
                // that far from the atoms it was solved from: measuring the clearance there, over a
                // search ball that wide, would be a walk over the whole of space.
                if (sphere.radius > maximumClearance) continue;

                // Almost every sphere that gets this far is spoiled by an atom that is already in
                // hand, since the atoms tightest at the point the sphere was solved from are the
                // ones most likely to reach into it. A clearance over any set of atoms is an upper
                // bound on the clearance over all of them, so a bound that already fails to improve
                // settles the sphere without going to the grid for the rest.
                double reachable = sphere.radius;
                for (std::size_t s = 0; s < considered; ++s)
                  reachable =
                      std::min(reachable, (sphere.centre - candidates[s].centre).length() - candidates[s].radius);
                if (reachable <= bestClearance) continue;

                double3 wrappedCentre = cell * double3::fract(inverseCell * sphere.centre);
                double clearance = sphere.radius;
                forEachAtomNear(wrappedCentre, sphere.radius + maximumAtomRadius,
                                [&](std::size_t j, const double3& atomImage)
                                { clearance = std::min(clearance, (wrappedCentre - atomImage).length() - radii[j]); });

                // Only a sphere that improves is worth the walk to it, and only one that can be
                // walked to through the void is taken.
                if (clearance > bestClearance && segmentIsFree(point, sphere.centre, 0.5 * std::max(0.0, node.radius)))
                {
                  bestClearance = clearance;
                  bestPoint = wrappedCentre;
                }
              }
            }

      if (bestClearance <= node.maximalRadius + apolloniusConvergenceTolerance) break;
      node.maximalRadius = bestClearance;
      node.maximalPosition = bestPoint;
      point = bestPoint;
    }
  }

  return network;
}
