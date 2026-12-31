#include <gtest/gtest.h>

import std;

import int3;
import double3;
import double3x3;
import unit_cell;
import randomnumbers;
import voronoi_network;
import voronoi_pore_diameters;
import pore_window;

// The radical network and the windows measured on it, in the arrangements their arithmetic is weakest in: four atoms
// close to one plane, tangent spheres close to being planes, rooms whose vertex stands off their peak, and cells
// sheared until they are next to nothing wide.

namespace
{

// By how much a sphere fails to touch the worst of the four it is said to be tangent to.
double worstTangency(const std::array<double3, 4>& centres, const std::array<double, 4>& radii,
                     const ApolloniusSphere& sphere)
{
  double worst = 0.0;
  for (std::size_t i = 0; i < 4; ++i)
  {
    worst = std::max(worst, std::abs((sphere.centre - centres[i]).length() - (radii[i] + sphere.radius)));
  }
  return worst;
}

// A turn and a shift at random, the first of them none at all.
struct Frame
{
  double3 first{1.0, 0.0, 0.0};
  double3 second{0.0, 1.0, 0.0};
  double3 third{0.0, 0.0, 1.0};
  double3 shift{0.0, 0.0, 0.0};

  double3 operator()(const double3& point) const
  {
    return shift + point.x * first + point.y * second + point.z * third;
  }

  static Frame random(RandomNumber& random)
  {
    const auto vector = [&]()
    { return double3(random.uniform() - 0.5, random.uniform() - 0.5, random.uniform() - 0.5); };
    Frame frame;
    frame.first = vector().normalized();
    const double3 other = vector();
    frame.second = (other - double3::dot(other, frame.first) * frame.first).normalized();
    frame.third = double3::cross(frame.first, frame.second);
    frame.shift = 10.0 * vector();
    return frame;
  }
};

std::array<double3, 4> placed(const std::array<double3, 4>& centres, const Frame& frame)
{
  return {frame(centres[0]), frame(centres[1]), frame(centres[2]), frame(centres[3])};
}

}  // namespace

// Three spheres of one size and a smaller one over the middle of the longest side, out of their plane by anything
// from a tenth of an Angstrom to nothing. There are two tangent spheres throughout, one either side of the plane,
// 23/12 off it. The solve that writes the centre as a function of the radius loses its digits as the height goes down
// and took the two for a double root from some 3e-6 A on: a single sphere in the plane, 1.9 A short of the small one.
TEST(voronoi_network_and_window_fixes, four_centres_close_to_a_plane_keep_both_tangent_spheres)
{
  const std::array<double, 4> radii{2.0, 2.0, 2.0, 0.5};
  // The centre stands over (2, 2) at z, with 8 + z^2 = (2 + t)^2 to the three and |z - h| = 1/2 + t to the fourth.
  const auto offThePlane = [](double heightTowards)
  {
    const double g = 1.5 - heightTowards;
    return (8.0 - g * g) / (2.0 * g);
  };

  RandomNumber random(5uz);
  for (const double height : {1.0e-1, 1.0e-2, 1.0e-3, 1.0e-4, 1.0e-5, 3.0e-6, 1.0e-6, 1.0e-7, 1.0e-8, 1.0e-9, 1.0e-10,
                              1.0e-11, 1.0e-12, 0.0})
  {
    const std::array<double3, 4> centres{double3(0.0, 0.0, 0.0), double3(4.0, 0.0, 0.0), double3(0.0, 4.0, 0.0),
                                         double3(2.0, 2.0, height)};
    for (std::size_t turn = 0; turn < 20; ++turn)
    {
      const Frame frame = turn == 0 ? Frame{} : Frame::random(random);
      const std::array<double3, 4> turned = placed(centres, frame);
      const std::vector<ApolloniusSphere> spheres = apolloniusTangentSpheres(turned, radii);
      ASSERT_EQ(spheres.size(), 2uz) << "height " << height << ", turn " << turn;

      std::size_t above = 0;
      for (const ApolloniusSphere& sphere : spheres)
      {
        // (what every tangent sphere is held to, a millionth of the distance it touches at)
        EXPECT_LT(worstTangency(turned, radii, sphere), 3.5e-6) << "height " << height << ", turn " << turn;
        const double side = double3::dot(sphere.centre - frame.shift, frame.third);
        EXPECT_NEAR(std::abs(side), offThePlane(side > 0.0 ? height : -height), 1.0e-5)
            << "height " << height << ", turn " << turn;
        if (side > 0.0) ++above;
      }
      EXPECT_EQ(above, 1uz) << "height " << height << ", turn " << turn;
    }
  }
}

// Four spheres nearly on a plane they do not quite touch alike: the centre moves as fast as the radius grows but for a
// few 1e-15, and the quadratic for the radius has a term in its square of that size and next to none in the radius
// itself. With the one sign there is no tangent sphere, and with the other there is one of some ten million Angstrom,
// a radius the numbers still hold to a billionth. Solved without the square, both were given the root of the linear
// rest: a sphere of 1e10 A, which for the first is not there and for the second is not theirs, or none.
TEST(voronoi_network_and_window_fixes, a_nearly_linear_equation_for_the_radius_is_solved_with_its_square)
{
  // Three spheres at (p, q, s) from the first, of radius 2 - p (1 + drift), each at the s that puts it where the
  // constant term of the quadratic is one and the linear one twice `slope`.
  const auto quadruple = [](double drift, double slope)
  {
    const double radius = 2.0;
    std::pair<std::array<double3, 4>, std::array<double, 4>> made{{double3(0.0, 0.0, 0.0)}, {radius}};
    const std::array<double3, 3> places{double3(0.5, 1.0, 1.0), double3(-0.7, 0.6, -1.0), double3(0.3, 1.7, 1.0)};
    for (std::size_t i = 0; i < 3; ++i)
    {
      const double p = places[i].x, q = places[i].y;
      const double r = radius - p * (1.0 + drift);
      const double squared =
          1.0 + r * r - radius * radius + 2.0 * p * (radius + slope) - p * p - (1.0 - q) * (1.0 - q);
      made.first[i + 1] = double3(p, q, places[i].z * std::sqrt(squared));
      made.second[i + 1] = r;
    }
    return made;
  };

  for (const double drift : {4.0e-15, 6.0e-15, 1.0e-14})
  {
    for (const double slope : {-5.0e-11, 0.0, 5.0e-11})
    {
      const auto [centres, radii] = quadruple(drift, slope);
      EXPECT_TRUE(apolloniusTangentSpheres(centres, radii).empty()) << "drift " << drift << ", slope " << slope;
    }
  }
  for (const double drift : {-4.0e-15, -6.0e-15, -1.0e-14})
  {
    for (const double slope : {-5.0e-11, 0.0, 5.0e-11})
    {
      const auto [centres, radii] = quadruple(drift, slope);
      const std::vector<ApolloniusSphere> spheres = apolloniusTangentSpheres(centres, radii);
      ASSERT_EQ(spheres.size(), 1uz) << "drift " << drift << ", slope " << slope;
      // the root of one over twice the drift, as well as the drift is known in numbers near one
      EXPECT_GT(spheres.front().radius, 0.6 * std::sqrt(0.5 / std::abs(drift))) << "drift " << drift;
      EXPECT_LT(spheres.front().radius, 1.8 * std::sqrt(0.5 / std::abs(drift))) << "drift " << drift;
      EXPECT_LT(worstTangency(centres, radii, spheres.front()), 1.0e-6) << "drift " << drift << ", slope " << slope;
    }
  }
}

// Four spheres standing on a table have the sphere that rests on them and, for the other, the table. The table is not
// a sphere, and it came out as one of 1e13 A and more whenever rounding left the square of the radius a coefficient of
// the right sign: in some of the orientations the same four can be given in and not in the others.
TEST(voronoi_network_and_window_fixes, the_plane_four_spheres_stand_on_is_not_given_as_a_sphere)
{
  const std::array<double, 4> radii{1.0, 1.3, 0.8, 1.1};
  const std::array<double3, 4> centres{double3(0.0, 0.0, radii[0]), double3(3.1, 0.2, radii[1]),
                                       double3(0.4, 2.9, radii[2]), double3(3.3, 3.4, radii[3])};
  const double resting = apolloniusTangentSpheres(centres, radii).front().radius;
  EXPECT_NEAR(resting, 21.7437, 1.0e-3);

  RandomNumber random(7uz);
  for (std::size_t turn = 0; turn < 200; ++turn)
  {
    const std::array<double3, 4> turned = placed(centres, Frame::random(random));
    const std::vector<ApolloniusSphere> spheres = apolloniusTangentSpheres(turned, radii);
    ASSERT_EQ(spheres.size(), 1uz) << "turn " << turn;
    EXPECT_NEAR(spheres.front().radius, resting, 1.0e-6) << "turn " << turn;
    EXPECT_LT(worstTangency(turned, radii, spheres.front()), 1.0e-9) << "turn " << turn;
  }
}

namespace
{

// A large atom at one end, a ring of three small ones and a small one at the other end, all about the x axis: a room
// of 2.0 A at the origin, touched by the large one and the ring, and one of 1.6 A beyond the ring, whose middle is a
// window of 1.5 A between them. The vertex of the first room stands at -2/3, towards the large atom, with 4/3 A.
struct TwoRooms
{
  static constexpr double edge = 24.0;
  UnitCell box{edge, edge, edge};
  double3 middle{0.5 * edge, 0.5 * edge, 0.5 * edge};
  std::vector<double3> atoms;
  std::vector<double3> fractionalPositions;
  std::vector<double> radii;

  TwoRooms()
  {
    atoms.push_back(double3(-4.5, 0.0, 0.0));
    radii.push_back(2.5);
    for (int k = 0; k < 3; ++k)
    {
      const double angle = 2.0 * std::numbers::pi * k / 3.0;
      atoms.push_back(double3(1.5, 2.0 * std::cos(angle), 2.0 * std::sin(angle)));
      radii.push_back(0.5);
    }
    atoms.push_back(double3(4.2403, 0.0, 0.0));
    radii.push_back(0.5);
    for (const double3& atom : atoms) fractionalPositions.push_back(box.inverseCell * (atom + middle));
  }
};

}  // namespace

TEST(voronoi_network_and_window_fixes, a_room_is_listed_for_its_peak_where_its_vertex_has_less_room_than_the_one_next_door)
{
  const TwoRooms structure;
  const VoronoiNetwork whole =
      VoronoiNetwork::create(structure.box, structure.fractionalPositions, structure.radii);

  const auto nodeAt = [&](const double3& place)
  {
    std::size_t found = whole.nodes.size();
    for (std::size_t i = 0; i < whole.nodes.size(); ++i)
      if ((whole.nodes[i].position - structure.middle - place).length() < 1.0e-3) found = i;
    return found;
  };
  const std::size_t large = nodeAt(double3(-2.0 / 3.0, 0.0, 0.0));
  const std::size_t small = nodeAt(double3(2.1403, 0.0, 0.0));
  ASSERT_LT(large, whole.nodes.size());
  ASSERT_LT(small, whole.nodes.size());
  EXPECT_NEAR(whole.nodes[large].radius, 4.0 / 3.0, 1.0e-4);
  EXPECT_NEAR(whole.nodes[small].radius, 1.6, 1.0e-4);
  const auto between =
      std::ranges::find_if(whole.edges, [&](const VoronoiEdge& e) { return e.from == large && e.to == small; });
  ASSERT_NE(between, whole.edges.end());
  EXPECT_NEAR(between->radius, 4.0 / 3.0, 1.0e-4);

  // Nothing walls the two off in a cell this empty, and both vertices walk out into the open. In a crystal the rest
  // of its atoms keep them in, and each has the peak of its own room: the two nodes and the edge between them, with
  // the peaks they have there.
  VoronoiNetwork network;
  network.unitCell = whole.unitCell;
  network.atomPositionsFractional = whole.atomPositionsFractional;
  network.atomRadii = whole.atomRadii;
  network.nodes = {whole.nodes[large], whole.nodes[small]};
  network.nodes[0].maximalPosition = structure.middle;
  network.nodes[0].maximalRadius = 2.0;
  network.nodes[1].maximalPosition = whole.nodes[small].position;
  network.nodes[1].maximalRadius = whole.nodes[small].radius;
  VoronoiEdge forward = *between;
  forward.from = 0;
  forward.to = 1;
  VoronoiEdge backward = forward;
  std::swap(backward.from, backward.to);
  backward.delta = int3(-forward.delta.x, -forward.delta.y, -forward.delta.z);
  network.edges = {forward, backward};
  EXPECT_EQ(network.roomMaxima(), (std::vector<std::size_t>{0, 1}));

  // And with more room next door than it has itself: the window between them is still narrower than either. The
  // vertex still leads on, and the peak still falls every way.
  network.nodes[1].radius = network.nodes[1].maximalRadius = 2.4;
  EXPECT_EQ(network.roomMaxima(), (std::vector<std::size_t>{0, 1}));

  // A walk that stopped on the slope below the peak has no room of its own, however much higher it got than the
  // nodes its vertex leads on to.
  network.nodes[1].radius = network.nodes[1].maximalRadius = 1.6;
  network.nodes[0].maximalPosition = structure.middle + double3(0.2, 0.1, 0.0);
  network.nodes[0].maximalRadius = 1.8;
  EXPECT_EQ(network.roomMaxima(), (std::vector<std::size_t>{1}));
}

// In structures of atoms of two sizes: wherever a node has walked to a peak of the clearance, there is a room. And a
// room that is listed though its vertex leads on to a node with more room, which it can only be for its peak, is one.
TEST(voronoi_network_and_window_fixes, every_peak_a_node_has_walked_to_is_a_room)
{
  // Directions along a golden spiral: none is further than 0.09 from one of these.
  constexpr double spacing = 0.09;
  std::vector<double3> directions;
  for (std::size_t k = 0; k < 1000; ++k)
  {
    const double z = 1.0 - (2.0 * static_cast<double>(k) + 1.0) / 1000.0;
    const double angle = static_cast<double>(k) * std::numbers::pi * (3.0 - std::sqrt(5.0));
    const double across = std::sqrt(1.0 - z * z);
    directions.push_back(double3(across * std::cos(angle), across * std::sin(angle), z));
  }

  // The least, over those directions, that the clearance at the end of a node's walk falls by for a length gone: the
  // clearance falls as fast as the nearest of the atoms touched is walked towards. Between two directions it differs
  // by no more than the angle between them.
  const auto leastFall = [&](const VoronoiNetwork& network, const VoronoiNode& node)
  {
    std::vector<double3> touched;
    for (std::size_t j = 0; j < network.atomRadii.size(); ++j)
      for (int x = -2; x <= 2; ++x)
        for (int y = -2; y <= 2; ++y)
          for (int z = -2; z <= 2; ++z)
          {
            const double3 way =
                network.unitCell.cell * (network.atomPositionsFractional[j] + double3(x, y, z)) - node.maximalPosition;
            if (way.length() - network.atomRadii[j] < node.maximalRadius + 1.0e-6) touched.push_back(way.normalized());
          }
    double least = 1.0;
    for (const double3& direction : directions)
    {
      double fall = -1.0;
      for (const double3& atom : touched) fall = std::max(fall, double3::dot(atom, direction));
      least = std::min(least, fall);
    }
    return least;
  };

  std::size_t peaks = 0;
  std::size_t listedForTheirPeak = 0;
  for (std::size_t seed = 1; seed <= 16; ++seed)
  {
    RandomNumber placing{std::optional<std::size_t>(seed)};
    std::vector<double3> positions;
    std::vector<double> radii;
    for (std::size_t i = 0; i < 40; ++i)
    {
      positions.push_back(double3(placing.uniform(), placing.uniform(), placing.uniform()));
      radii.push_back(placing.uniform() < 0.5 ? 0.6 : 1.9);
    }
    const double degree = std::numbers::pi / 180.0;
    const UnitCell cell(12.0, 11.0, 13.0, 80.0 * degree, 105.0 * degree, 95.0 * degree);
    const VoronoiNetwork network = VoronoiNetwork::create(cell, positions, radii);
    const std::vector<std::size_t> rooms = network.roomMaxima();
    EXPECT_TRUE(std::ranges::is_sorted(rooms));

    for (const VoronoiNode& node : network.nodes)
    {
      // (a peak for certain: with a fall this large in all of them there is one in every direction between)
      if (node.maximalRadius <= 0.0 || leastFall(network, node) <= spacing) continue;
      ++peaks;
      EXPECT_TRUE(std::ranges::any_of(rooms, [&](std::size_t room)
          {
            const double3 way = node.maximalPosition - network.nodes[room].maximalPosition;
            return cell.shortestImage(way, nullptr).length() < 0.02;
          }))
          << "seed " << seed << ": a peak of " << node.maximalRadius << " Å is no room";
    }

    for (const std::size_t room : rooms)
    {
      const VoronoiNode& node = network.nodes[room];
      const bool leadsOn = std::ranges::any_of(network.edges, [&](const VoronoiEdge& edge)
          {
            return edge.from == room && edge.radius >= node.radius - 1.0e-9 &&
                   network.nodes[edge.to].radius > node.radius + 1.0e-9;
          });
      if (!leadsOn) continue;
      ++listedForTheirPeak;
      EXPECT_GT(leastFall(network, node), 0.0) << "seed " << seed << ": a room of " << node.maximalRadius
                                               << " Å on a slope";
    }
  }
  EXPECT_GT(peaks, 100uz);
  EXPECT_GT(listedForTheirPeak, 5uz);
}

// One lattice, a cube of 5 A, and one crystal, in the cube and in a cell of it sheared by twelve of its edges, which is
// 0.42 A wide. The atoms are fifteen rings round one axis, across that narrow way, placed so that the middle of their
// cage comes apart into a row of fourteen vertices, each 0.019 A from the next: one node, 0.247 A from end to end,
// which is more than half the width. Rounded, the way from the first of the row to the last was a cell vector out, and
// the node stood away from its vertices, with the edges to it as wrong.
TEST(voronoi_network_and_window_fixes, a_node_wider_than_half_of_a_strongly_sheared_cell_stands_among_its_vertices)
{
  constexpr double edge = 5.0;
  constexpr double apart = 0.019;
  const UnitCell cube(double3x3(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge)));
  const UnitCell sheared(double3x3(double3(edge, 0.0, 0.0), double3(12.0 * edge, edge, 0.0), double3(0.0, 0.0, edge)));
  const double3 widths = sheared.perpendicularWidths();
  ASSERT_LT(0.5 * widths.x, 13.0 * apart);

  // Of the rings at heights z along the axis, with the atoms at rho from it, a point at x of the axis is x^2 - 2 x z +
  // (z^2 + rho^2) from each in the square, so the rings are nearest in turn, and two of them equally near at half the
  // difference of the brackets over that of the heights: at 0.019 times -6.5, -5.5, ..., 6.5.
  const double3 axis = double3::cross(sheared.cell[1], sheared.cell[2]).normalized();
  const double3 across = double3::cross(axis, double3(0.0, 0.0, 1.0)).normalized();
  const double3 along = double3::cross(axis, across);
  const double3 middle(0.5 * edge, 0.5 * edge, 0.5 * edge);
  std::vector<double3> atoms;
  double bracket = 4.0;
  constexpr double rise = 2.4 / 14.0;
  for (int ring = 0; ring < 15; ++ring)
  {
    const double height = rise * (ring - 7);
    if (ring > 0) bracket += 2.0 * apart * (ring - 7.5) * rise;
    const double rho = std::sqrt(bracket - height * height);
    for (int k = 0; k < 3; ++k)
    {
      const double angle = 2.0 * std::numbers::pi * k / 3.0 + 0.9 * ring;
      atoms.push_back(middle + height * axis + rho * (std::cos(angle) * across + std::sin(angle) * along));
    }
  }
  // (atoms this large leave only the middle of the cage and a few places like it open)
  const std::vector<double> radii(atoms.size(), 1.4);

  std::vector<double3> inTheCube, inTheShearedCell;
  for (const double3& atom : atoms)
  {
    inTheCube.push_back(cube.inverseCell * atom);
    inTheShearedCell.push_back(sheared.inverseCell * atom);
  }
  const VoronoiNetwork one = VoronoiNetwork::create(cube, inTheCube, radii);
  const VoronoiNetwork other = VoronoiNetwork::create(sheared, inTheShearedCell, radii);

  // The node of the row is there, at its middle.
  EXPECT_TRUE(std::ranges::any_of(one.nodes, [&](const VoronoiNode& node)
                                  { return (node.position - middle).length() < 1.0e-6; }));

  ASSERT_EQ(one.nodes.size(), other.nodes.size());
  for (const VoronoiNode& node : other.nodes)
  {
    double nearest = std::numeric_limits<double>::max();
    for (const VoronoiNode& same : one.nodes)
      nearest = std::min(nearest, cube.shortestImage(node.position - same.position, nullptr).length());
    EXPECT_LT(nearest, 1.0e-6) << "a node of " << node.radius << " Å stands where the cube has none";
  }

  // An edge is laid from the one node to the image of the other that its shift says, so lengths that agree are shifts
  // that do.
  const auto lengths = [](const VoronoiNetwork& network)
  {
    std::vector<double> all;
    for (const VoronoiEdge& e : network.edges) all.push_back(e.length);
    std::ranges::sort(all);
    return all;
  };
  const std::vector<double> mine = lengths(one);
  const std::vector<double> theirs = lengths(other);
  ASSERT_EQ(mine.size(), theirs.size());
  for (std::size_t i = 0; i < mine.size(); ++i) EXPECT_NEAR(mine[i], theirs[i], 1.0e-6);

  const PoreDiameters first = PoreDiameters::compute(one);
  const PoreDiameters second = PoreDiameters::compute(other);
  EXPECT_NEAR(first.includedSphereDiameter, second.includedSphereDiameter, 1.0e-9);
  EXPECT_NEAR(first.freeSphereDiameter, second.freeSphereDiameter, 1.0e-9);
  EXPECT_NEAR(first.includedAlongFreePathDiameter, second.includedAlongFreePathDiameter, 1.0e-9);
  EXPECT_EQ(one.roomMaxima().size(), other.roomMaxima().size());
}

namespace
{

// A long window: a closed ring of atoms on an ellipse of semi-axes 2.2 and 5.7 A round the middle of a cell.
VoronoiNetwork longWindow(const UnitCell& cell, const double3& middle)
{
  VoronoiNetwork network;
  network.unitCell = cell;
  constexpr std::size_t ringSize = 24;
  for (std::size_t k = 0; k < ringSize; ++k)
  {
    const double angle = 2.0 * std::numbers::pi * static_cast<double>(k) / static_cast<double>(ringSize);
    const double3 atom = middle + double3(2.2 * std::cos(angle), 5.7 * std::sin(angle), 0.0);
    network.atomPositionsFractional.push_back(double3::fract(cell.inverseCell * atom));
    network.atomRadii.push_back(1.2);
  }
  return network;
}

void expectTheSameWindow(const PoreWindow& one, const PoreWindow& other)
{
  EXPECT_EQ(one.measured, other.measured);
  EXPECT_NEAR(one.freeRadius, other.freeRadius, 1.0e-9);
  EXPECT_NEAR(one.smallestFreeWidth, other.smallestFreeWidth, 1.0e-9);
  EXPECT_NEAR(one.largestFreeWidth, other.largestFreeWidth, 1.0e-9);
  EXPECT_NEAR(one.minorAxis, other.minorAxis, 1.0e-9);
  EXPECT_NEAR(one.majorAxis, other.majorAxis, 1.0e-9);
  EXPECT_NEAR(std::abs(double3::dot(one.majorAxisDirection, other.majorAxisDirection)), 1.0, 1.0e-9);
  EXPECT_EQ(one.clipped, other.clipped);
  EXPECT_EQ(one.boundingAtoms, other.boundingAtoms);
}

}  // namespace

// A window is followed half the way to the nearest of its images, which is a length of the lattice and not of the three
// vectors it is given by. It was half the least width of the cell: 7 A in the box here, and 1.4 A in the cell of the
// same lattice sheared by five of its edges. There the least a window is followed, three times its free radius, was
// all that was left, and this one was cut off at 3 A as if it were open along its length.
TEST(voronoi_network_and_window_fixes, a_window_is_the_same_in_every_cell_of_the_lattice)
{
  const double3 a(14.0, 0.0, 0.0), b(0.0, 14.0, 0.0), c(0.0, 0.0, 10.0);
  const double3 middle(7.0, 7.0, 5.0);
  const double3 normal(0.0, 0.0, 1.0);

  const PoreWindow inTheBox = PoreWindow::measure(longWindow(UnitCell(double3x3(a, b, c)), middle), middle, normal);
  ASSERT_TRUE(inTheBox.measured);
  EXPECT_FALSE(inTheBox.clipped);
  EXPECT_NEAR(inTheBox.smallestFreeWidth, 2.0, 1.0e-6);
  // (along the ellipse it is not the atoms at its ends that stop it, but the ones beside them, 15 degrees on)
  const double beside = std::numbers::pi * 75.0 / 180.0;
  const double off = 2.2 * std::cos(beside);
  EXPECT_NEAR(inTheBox.largestFreeWidth, 2.0 * (5.7 * std::sin(beside) - std::sqrt(1.2 * 1.2 - off * off)), 1.0e-6);

  for (const double3x3& sheared :
       {double3x3(a, b + 5.0 * a, c), double3x3(a, b, c + 3.0 * a - 4.0 * b), double3x3(a + 2.0 * b, b, c),
        double3x3(b, a, c), double3x3(a, b - 7.0 * a, c + 2.0 * b)})
  {
    expectTheSameWindow(PoreWindow::measure(longWindow(UnitCell(sheared), middle), middle, normal), inTheBox);
  }
}

// The volume of a cell is what its three vectors span, whatever a cell altered or put together by hand says of it. One
// below nought made the widths of the cell negative, and the search for the atom nearest the window, which starts at
// half the least of them and doubles, never ended.
TEST(voronoi_network_and_window_fixes, a_cell_that_carries_its_volume_with_a_sign_is_measured_as_any_other)
{
  const double3 middle(7.0, 7.0, 5.0);
  const double3 normal(0.0, 0.0, 1.0);
  const UnitCell box(14.0, 14.0, 10.0);
  const PoreWindow expected = PoreWindow::measure(longWindow(box, middle), middle, normal);
  ASSERT_TRUE(expected.measured);

  UnitCell signedVolume = box;
  signedVolume.volume = -box.volume;
  expectTheSameWindow(PoreWindow::measure(longWindow(signedVolume, middle), middle, normal), expected);

  // Nothing but the vectors, their inverse and that volume.
  UnitCell byHand;
  byHand.cell = box.cell;
  byHand.inverseCell = box.inverseCell;
  byHand.volume = -box.volume;
  expectTheSameWindow(PoreWindow::measure(longWindow(byHand, middle), middle, normal), expected);

  // A volume that its vectors, all in one plane, do not have leaves nothing to measure.
  UnitCell flat = box;
  flat.cell = double3x3(double3(14.0, 0.0, 0.0), double3(0.0, 14.0, 0.0), double3(14.0, 14.0, 0.0));
  EXPECT_FALSE(PoreWindow::measure(longWindow(flat, middle), middle, normal).measured);

  // And the network built in such a cell is the one of the cell.
  const std::vector<double3> positions{double3(0.1, 0.2, 0.3), double3(0.6, 0.7, 0.8), double3(0.4, 0.9, 0.1),
                                       double3(0.8, 0.3, 0.6)};
  const std::vector<double> radii{1.0, 1.4, 1.2, 1.7};
  const VoronoiNetwork one = VoronoiNetwork::create(box, positions, radii);
  const VoronoiNetwork other = VoronoiNetwork::create(signedVolume, positions, radii);
  ASSERT_EQ(one.nodes.size(), other.nodes.size());
  ASSERT_EQ(one.edges.size(), other.edges.size());
  for (std::size_t i = 0; i < one.nodes.size(); ++i)
  {
    EXPECT_NEAR(one.nodes[i].radius, other.nodes[i].radius, 1.0e-12);
    EXPECT_NEAR(one.nodes[i].maximalRadius, other.nodes[i].maximalRadius, 1.0e-12);
  }
  for (std::size_t i = 0; i < one.edges.size(); ++i) EXPECT_NEAR(one.edges[i].radius, other.edges[i].radius, 1.0e-12);
  EXPECT_EQ(one.roomMaxima(), other.roomMaxima());
}
