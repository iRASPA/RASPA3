#include <gtest/gtest.h>

import std;

import double3;
import int3;
import unit_cell;
import voronoi_network;
import pore_accessibility;
import exact_boundary_components;
import exact_surface_patches;
import exact_solvent_excluded;
import exact_void_split;
import exact_pore_size_distribution;
import brute_force_solvent_excluded;

// The exact routes of the surface, the volume and the pore sizes, at the places where a tolerance or a piece of
// bookkeeping decides the answer: the planes of a probe resting on four atoms or more of which two are all but
// opposite, the point a patch is represented by on a sliver of a sphere, the patch a point of a circle is put on,
// the shell over pieces whose surface is not known, a cluster of atoms standing far from the middle of the pocket
// it is in, and the open void among the bare atoms.

namespace
{

PoreAccessibility inflatedAtoms(const UnitCell& box, const std::vector<double3>& positions,
                                const std::vector<double>& bareRadii, double probeRadius)
{
  std::vector<double3> fractionalPositions;
  for (const double3& position : positions)
  {
    fractionalPositions.push_back(double3::fract(box.inverseCell * position));
  }
  return PoreAccessibility::create(box, fractionalPositions, bareRadii, probeRadius);
}

std::vector<double3> unitDirections(std::vector<double3> directions)
{
  for (double3& direction : directions) direction = direction.normalized();
  return directions;
}

// The solid angle the planes leave, by the sweep the exact surface measures a concave patch with: the part of the
// sphere in front of every plane. No plane at all is the whole sphere.
double solidAngleInFrontOf(const std::vector<double3>& normals)
{
  std::vector<SphericalCap> caps;
  for (const double3& normal : normals) caps.push_back({-normal, 0.0});
  return regionOutsideCaps(caps).solidAngle;
}

bool holdsThePair(const std::vector<std::pair<std::size_t, std::size_t>>& pairs, std::size_t first, std::size_t second)
{
  return std::ranges::any_of(pairs, [&](const std::pair<std::size_t, std::size_t>& pair)
                             { return (pair.first == first && pair.second == second) ||
                                      (pair.first == second && pair.second == first); });
}

// the smallest height of a contact over a plane it is not one of the two contacts of
double lowestOverThePlanes(const std::vector<double3>& contacts, const std::vector<double3>& normals,
                           const std::vector<std::pair<std::size_t, std::size_t>>& pairs)
{
  double lowest = std::numeric_limits<double>::max();
  for (std::size_t plane = 0; plane < normals.size(); ++plane)
  {
    for (std::size_t contact = 0; contact < contacts.size(); ++contact)
    {
      if (contact == pairs[plane].first || contact == pairs[plane].second) continue;
      lowest = std::min(lowest, double3::dot(normals[plane], contacts[contact]));
    }
  }
  return lowest;
}

// The angle of a direction about the x axis, from +y towards +z.
double angleAboutX(const double3& direction) { return std::atan2(direction.z, direction.y); }

// The centres of atoms walling in a row of overlapping balls. They are spread over the spheres about the same
// centres that are larger by `wallRadius`, the radius of a wall atom with the probe's, one atom to `areaPerAtom` of
// sphere, and those inside another of the spheres are left out: what is left is the outside of the union of the
// larger spheres, and the centre of a probe inside it has the union of the balls to move in, all but the creases.
std::vector<double3> wallRoundBalls(const std::vector<double3>& centres, const std::vector<double>& radii,
                                    double wallRadius, double areaPerAtom)
{
  std::vector<double3> positions;
  const double golden = std::numbers::pi * (1.0 + std::sqrt(5.0));
  for (std::size_t ball = 0; ball < centres.size(); ++ball)
  {
    const double radius = radii[ball] + wallRadius;
    const std::size_t count =
        static_cast<std::size_t>(std::ceil(4.0 * std::numbers::pi * radius * radius / areaPerAtom));
    for (std::size_t i = 0; i < count; ++i)
    {
      const double cosinePolar = 1.0 - 2.0 * (static_cast<double>(i) + 0.5) / static_cast<double>(count);
      const double sinePolar = std::sqrt(std::max(0.0, 1.0 - cosinePolar * cosinePolar));
      const double azimuth = golden * (static_cast<double>(i) + 0.5);
      const double3 position = centres[ball] + double3(radius * cosinePolar, radius * sinePolar * std::cos(azimuth),
                                                       radius * sinePolar * std::sin(azimuth));
      bool inside = false;
      for (std::size_t other = 0; other < centres.size(); ++other)
      {
        if (other != ball && (position - centres[other]).length() < radii[other] + wallRadius) inside = true;
      }
      if (!inside) positions.push_back(position);
    }
  }
  return positions;
}

}  // namespace


// A probe pinched between two atoms, all but opposite each other and both a little to the side that two or three
// other atoms are on. The two are corners of the hull of the contacts, half a circle apart, and the patch is the
// wedge about their axis between the other contacts furthest to either side: the plane through the two, whichever
// way it turns with their last digits, is where the probe at the other end of the crease between the two atoms
// takes over. The side between the two was left out for being through two directions closer to opposite than they
// are known: with four contacts two planes were left, which is no patch, and with five the three that were left
// are all but one plane, and the patch was a hemisphere. The wedge is the same however little the two lean, down
// to opposite in every digit.
TEST(exact_surface_and_void_split_fixes, a_probe_pinched_between_two_atoms_keeps_the_wedge_between_its_other_contacts)
{
  for (const double lift : {1.9e-7, 1.0e-7, 1.0e-9, 1.0e-12, 1.0e-14, 0.0})
  {
    const std::vector<std::vector<double3>> cases = {
        unitDirections({{1.0, 0.0, lift}, {-1.0, 0.0, lift}, {0.5, 0.7, 0.5099}, {-0.5, 0.5, 0.7071}}),
        unitDirections(
            {{1.0, 0.0, lift}, {-1.0, 0.0, lift}, {0.6, 0.6, 0.52915}, {-0.6, 0.6, 0.52915}, {0.0, 0.2, 0.9798}})};
    for (const std::vector<double3>& contacts : cases)
    {
      std::vector<double3> normals;
      std::vector<std::pair<std::size_t, std::size_t>> pairs;
      ASSERT_TRUE(BruteForceSolventExcluded::planesOfManyContacts(contacts, 1.0e-7, normals, pairs))
          << contacts.size() << " contacts, lifted by " << lift;
      ASSERT_EQ(normals.size(), pairs.size());
      ASSERT_GE(normals.size(), 3uz);
      EXPECT_FALSE(holdsThePair(pairs, 0, 1)) << contacts.size() << " contacts, lifted by " << lift;
      // (the two are within their lift of the planes, which go through their axis, and the others are in front)
      EXPECT_GT(lowestOverThePlanes(contacts, normals, pairs), -1.0e-13 - lift);

      // the third contact is the lowest of the others about the axis in both cases, and the last the highest
      const double wedge = 2.0 * (angleAboutX(contacts.back()) - angleAboutX(contacts[2]));
      EXPECT_NEAR(solidAngleInFrontOf(normals), wedge, 1.0e-6) << contacts.size() << " contacts, lifted by " << lift;
    }
  }

  // Two that lean by more than their directions are known have their own plane, and the hull is as the numbers
  // have it: from that plane, a quarter turn about the axis, to the lowest of the others.
  const std::vector<double3> contacts =
      unitDirections({{1.0, 0.0, 1.0e-5}, {-1.0, 0.0, 1.0e-5}, {0.5, 0.7, 0.5099}, {-0.5, 0.5, 0.7071}});
  std::vector<double3> normals;
  std::vector<std::pair<std::size_t, std::size_t>> pairs;
  ASSERT_TRUE(BruteForceSolventExcluded::planesOfManyContacts(contacts, 1.0e-7, normals, pairs));
  EXPECT_TRUE(holdsThePair(pairs, 0, 1));
  EXPECT_NEAR(solidAngleInFrontOf(normals), 2.0 * (0.5 * std::numbers::pi - angleAboutX(contacts[2])), 1.0e-4);
}


// The same four atoms as a structure, through the exact surface. Two large atoms that all but touch, and two more
// through the point where they do: the probe is pinched there, at one end of a crease of next to no length. The
// concave area of the structure is that of the wedge between the two other contacts and of the two corners on the
// far side of the atoms, where the probe rests on three of them; and it is the same whether the two atoms overlap
// by enough for the two ends of the crease to be two corners that clip one another, by so little that they are one
// corner, or not at all. The pinched corner was dropped where the plane through its two opposite contacts was left
// out, with a discarded corner in the count: the area was a wedge short where the ends are one corner, and where
// they are two the other end kept all of its own triangle, twice the wedge.
TEST(exact_surface_and_void_split_fixes, the_concave_area_at_two_atoms_that_all_but_touch_is_the_wedge_between_the_others)
{
  const double probe = 0.5;
  const double bare = 9.5;
  const double reach = bare + probe;
  const UnitCell box(80.0, 80.0, 80.0);
  const double3 vertex(40.0, 40.0, 40.0);

  // the area of the spherical triangle between three unit directions
  const auto triangle = [](const double3& a, const double3& b, const double3& c)
  {
    return 2.0 * std::atan2(std::abs(double3::dot(a, double3::cross(b, c))),
                            1.0 + double3::dot(a, b) + double3::dot(b, c) + double3::dot(c, a));
  };

  for (const double lift : {1.5e-7, 4.0e-8, 1.0e-9, 0.0})
  {
    const std::vector<double3> contacts =
        unitDirections({{1.0, 0.0, lift}, {-1.0, 0.0, lift}, {0.5, 0.7, 0.5099}, {-0.5, 0.5, 0.7071}});
    std::vector<double3> positions;
    for (const double3& contact : contacts) positions.push_back(vertex + contact * reach);

    const PoreAccessibility accessibility = inflatedAtoms(box, positions, std::vector<double>(4, bare), probe);
    const SolventExcludedGeometry geometry = solventExcludedGeometry(accessibility, probe);

    EXPECT_EQ(geometry.diagnostics.discardedCorners, 0uz) << lift;
    EXPECT_EQ(geometry.diagnostics.degenerateVertices, 1uz) << lift;

    // The corners on the far side are the mirror images of the pinched one in the planes of three centres, so the
    // triangles there are those of the same three directions.
    const double wedge = 2.0 * (angleAboutX(contacts[3]) - angleAboutX(contacts[2]));
    const double expected = wedge + triangle(contacts[0], contacts[2], contacts[3]) +
                            triangle(contacts[1], contacts[2], contacts[3]);
    EXPECT_NEAR(geometry.area.concave / (probe * probe), expected, 1.0e-5 * expected) << lift;
  }
}


// Four contacts within the tolerance of one plane, at 0, 60 and 120 degrees and at half a turn less 5e-8: all the
// way round by the numbers, by less than the directions are known. The plane through the first and the last, which
// is the side of the hull across that gap, was left out and the three others kept, all but the plane of the ring:
// a hemisphere, where the planes of the contacts as they are bound a little over half of one, and where the same
// contacts with the last a hair further round are an open arc with opposite ends, which has no patch. It has none
// on either side of half a turn; a gap that is short of it by more than the directions are known has its plane.
TEST(exact_surface_and_void_split_fixes, a_ring_closed_by_less_than_its_contacts_are_known_bounds_no_hemisphere)
{
  const double height = 1.5e-7;
  const double third = std::numbers::pi / 3.0;
  const auto ring = [&](double last)
  {
    std::vector<double3> contacts;
    for (const double angle : {0.0, third, 2.0 * third, last})
    {
      contacts.push_back(double3(std::cos(angle), std::sin(angle), height).normalized());
    }
    return contacts;
  };

  for (const double beyond : {5.0e-8, 2.0e-9, 0.0, -5.0e-8})
  {
    std::vector<double3> normals;
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    EXPECT_FALSE(BruteForceSolventExcluded::planesOfManyContacts(ring(std::numbers::pi + beyond), 1.0e-7, normals,
                                                                 pairs))
        << "the last contact " << beyond << " beyond half a turn";
  }

  const std::vector<double3> contacts = ring(std::numbers::pi + 1.0e-6);
  std::vector<double3> normals;
  std::vector<std::pair<std::size_t, std::size_t>> pairs;
  ASSERT_TRUE(BruteForceSolventExcluded::planesOfManyContacts(contacts, 1.0e-7, normals, pairs));
  ASSERT_EQ(normals.size(), 4uz);
  EXPECT_TRUE(holdsThePair(pairs, 3, 0));
  EXPECT_GT(lowestOverThePlanes(contacts, normals, pairs), -1.0e-13);
  // the plane across the gap leans by twice the height over what the gap is short of half a turn
  EXPECT_NEAR(solidAngleInFrontOf(normals), 2.0 * (std::numbers::pi - std::atan2(2.0 * height, 1.0e-6)), 1.0e-5);
}


namespace
{

// How far a direction is from the nearest of the caps on a sphere, in the cosine to the cap's axis: more than
// nought outside all of them.
double roomOutsideTheCaps(const SphereBoundary& boundary, const double3& direction)
{
  double least = std::numeric_limits<double>::max();
  for (const SphereCircle& circle : boundary.circles)
  {
    least = std::min(least, circle.cosineHalfAngle - double3::dot(direction, circle.axis));
  }
  return least;
}

}  // namespace


// An atom of 2.5 A between two others, 3 A from it on either side, that leave a belt of its sphere uncovered. The
// belt is one patch, between two loops, and the points it is known by are taken a little way in from each. They were
// taken a fixed 1e-6 radians in: across a narrower belt that is inside the atom on the other side, 6e-7 radians
// deep for a belt of 4e-7. Half the width of the belt is a point of it however narrow it is; and a belt that is
// wide enough has its points where they were.
TEST(exact_surface_and_void_split_fixes, a_patch_narrower_than_the_inset_is_represented_by_a_point_of_it)
{
  const UnitCell box(40.0, 40.0, 40.0);
  const double radius = 2.5;
  const double distance = 3.0;
  const auto neighbourOfCap = [&](double halfAngle)
  { return std::sqrt(radius * radius + distance * distance - 2.0 * radius * distance * std::cos(halfAngle)); };

  for (const double width : {4.0e-7, 1.5e-6, 1.0e-7, 1.0e-8, 1.0e-3})
  {
    const PoreAccessibility accessibility = PoreAccessibility::create(
        box, {double3(0.5, 0.5, 0.5), double3(0.575, 0.5, 0.5), double3(0.425, 0.5, 0.5)},
        {radius, neighbourOfCap(1.7), neighbourOfCap(std::numbers::pi - 1.7 - width)}, 0.0);
    for (const LoopMerge rule : {LoopMerge::nesting, LoopMerge::paths})
    {
      const BoundaryComponents components = boundaryComponents(accessibility, rule);
      const SphereBoundary& belt = components.atoms[0];
      ASSERT_EQ(belt.circles.size(), 2uz) << width;
      EXPECT_NEAR(belt.circles[0].halfAngle + belt.circles[1].halfAngle, std::numbers::pi - width, 1.0e-13);
      // (a search for a path between the two loops can fail, and leaves the belt cut in two)
      if (rule == LoopMerge::nesting) EXPECT_EQ(belt.numberOfPatches, 1uz) << width;

      // halfway across, or the inset in from the circle, and by as much in from the other
      const double inset = std::min(1.0e-6, 0.5 * width);
      ASSERT_FALSE(belt.patchRepresentative.empty());
      for (const double3& representative : belt.patchRepresentative)
      {
        EXPECT_NEAR(roomOutsideTheCaps(belt, representative), inset * std::sin(1.7), 0.01 * inset) << width;
        EXPECT_GT(accessibility.clearance(accessibility.atomPositions[0] + representative * radius), -1.0e-12) << width;
      }
      for (const double3& wayPoint : belt.wayPoints) EXPECT_GT(roomOutsideTheCaps(belt, wayPoint), 0.0) << width;
    }
  }
}


// Four atoms at the corners of a tetrahedron that all but meet at its middle: the void between them is a cavity a
// millionth of an Angstrom across, and its walls are patches narrower than the inset. Every point they were known by
// was inside the atom on the other side, so that the surface could be asked nothing: it was left undecided, and its
// area was that of no side. The network has a node in the middle, which decides it.
TEST(exact_surface_and_void_split_fixes, the_wall_of_a_cavity_narrower_than_the_inset_is_decided)
{
  const UnitCell box(40.0, 40.0, 40.0);
  const double corner = 2.5 / std::sqrt(3.0);
  const double3 middle(20.0, 20.0, 20.0);
  const std::vector<double3> positions = {
      middle + double3(corner, corner, corner), middle + double3(corner, -corner, -corner),
      middle + double3(-corner, corner, -corner), middle + double3(-corner, -corner, corner)};

  for (const double room : {2.0e-7, 5.0e-8, 1.0e-3})
  {
    const PoreAccessibility accessibility = inflatedAtoms(box, positions, std::vector<double>(4, 2.5 - room), 0.0);
    const BoundaryComponents components = boundaryComponents(accessibility);
    const std::vector<ComponentVerdict> verdicts = boundaryComponentVerdicts(accessibility, components);
    ASSERT_EQ(components.numberOfComponents, 2uz) << room;  // the cavity and the outside

    std::size_t sealed = 0;
    for (std::size_t component = 0; component < components.numberOfComponents; ++component)
    {
      EXPECT_TRUE(verdicts[component].decided) << room;
      if (verdicts[component].decided && !verdicts[component].accessible) ++sealed;
      for (const auto& [atom, patch] : components.componentCandidates[component])
      {
        EXPECT_GT(roomOutsideTheCaps(components.atoms[atom], components.atoms[atom].patchRepresentative[patch]), 0.0)
            << room;
      }
    }
    EXPECT_EQ(sealed, 1uz) << room;

    const MeasuredPatches patches = exactAccessibleSurfaceAreaByComponent(
        accessibility, components, verdicts, 1, SurfaceMoments::volume, SurfaceSidePolicy::network);
    EXPECT_EQ(patches.undecided, 0.0) << room;
  }
}


// A corner of two circles that a third one passes through, covered on either side of the corner. The point of the
// corner, carried a rounding error past the ends of the two exposed arcs, lies on a covered arc of all three, and
// the third is the one it is nearest to. The patch is that of the two arcs that end there. The next exposed arc of
// the third circle was taken without being asked how far off it is: here more than two radians away, on the edge of
// another patch.
TEST(exact_surface_and_void_split_fixes, a_corner_is_put_on_the_patch_that_ends_there_and_not_on_one_across_the_sphere)
{
  const double3 corner = double3(0.3, -0.4, 0.8).normalized();
  const double pi = std::numbers::pi;

  // a circle of the given half angle through the corner but for `off`, and the angle the corner is at along it
  const auto throughTheCorner = [&](const double3& across, double halfAngle, double off)
  {
    SphereCircle circle;
    const double3 sideways = (across - double3::dot(across, corner) * corner).normalized();
    circle.axis = corner * std::cos(halfAngle) + sideways * std::sin(halfAngle);
    circle.halfAngle = halfAngle + off;
    circle.cosineHalfAngle = std::cos(circle.halfAngle);
    circle.sineHalfAngle = std::sin(circle.halfAngle);
    circle.first = perpendicularTo(circle.axis);
    circle.second = double3::cross(circle.axis, circle.first);
    return circle;
  };
  // the arcs of a circle, from the angle each begins at
  const auto cutInto = [&](SphereCircle circle, std::vector<std::pair<double, std::int32_t>> arcs)
  {
    for (auto& [begin, patch] : arcs) begin -= 2.0 * pi * std::floor(begin / (2.0 * pi));
    std::ranges::sort(arcs);
    for (const auto& [begin, patch] : arcs)
    {
      circle.cornerAngles.push_back(begin);
      circle.arcPatch.push_back(patch);
    }
    return circle;
  };

  const SphereCircle first = throughTheCorner(double3(1.0, 0.0, 0.0), 1.1, 1.0e-10);
  const SphereCircle second = throughTheCorner(double3(0.0, 1.0, 0.0), 0.8, -2.0e-10);
  const SphereCircle third = throughTheCorner(double3(-1.0, -1.0, 0.3), 1.0, 0.0);
  const double onFirst = first.angleOf(corner);
  const double onSecond = second.angleOf(corner);
  const double onThird = third.angleOf(corner);

  for (const double past : {1.0e-9, 1.0e-8})
  {
    BoundaryComponents components;
    components.atoms.resize(1);
    SphereBoundary& boundary = components.atoms[0];
    boundary.numberOfPatches = 2;
    boundary.circles = {
        cutInto(first, {{onFirst - 1.0, 0}, {onFirst - past, -1}}),
        cutInto(second, {{onSecond + past, 0}, {onSecond + 0.7, -1}}),
        cutInto(third, {{onThird - past, -1}, {onThird + 2.33, 1}, {onThird + 3.0, -1}})};
    ASSERT_EQ(components.patchOfCirclePoint(0, boundary.circles[0].direction(onFirst - 0.5)), 0);
    ASSERT_EQ(components.patchOfCirclePoint(0, boundary.circles[2].direction(onThird + 2.5)), 1);

    EXPECT_EQ(components.patchOfCirclePoint(0, corner), 0) << past;

    // and with nothing exposed that ends there, on neither
    boundary.circles[0].arcPatch.assign(2, -1);
    boundary.circles[1].arcPatch.assign(2, -1);
    EXPECT_EQ(components.patchOfCirclePoint(0, corner), -1) << past;
  }
}


// Sites without a radius (massless charge sites, at a probe of no size) placed on the surface of an atom, at its
// radius from the centre to the last digit or two. A point cuts no cap on a sphere: each atom is one whole sphere
// with no circle on it, and there is no arc between two atoms anywhere. The cosine of the cap of such a neighbour
// is one, and rounded to just under one it was taken for a cap of 1e-8 radians: a circle on the atom, and an arc
// shared with a site that has no surface. Which of the radii and directions round that way is a matter of the last
// digit, so there are several of each; with the division done by a reciprocal one in seven of these did.
TEST(exact_surface_and_void_split_fixes, a_site_without_a_radius_on_the_surface_of_an_atom_cuts_no_cap_on_it)
{
  const UnitCell box(64.0, 64.0, 64.0);
  const std::vector<double> sizes = {1.75, 1.85, 1.2, 1.3, 1.52, 1.7, 1.1, 2.0, 1.55, 1.8, 1.47, 1.35};
  const std::vector<double3> directions = {double3(1.0, 0.0, 0.0),  double3(0.0, 1.0, 0.0), double3(0.0, 0.0, 1.0),
                                           double3(0.6, 0.8, 0.0),  double3(0.0, 0.6, 0.8), double3(-1.0, 0.0, 0.0)};

  // the atoms 8 apart on a grid, each with its own site, so that no two atoms meet
  std::vector<double3> fractionalPositions;
  std::vector<double> radii;
  for (std::size_t d = 0; d < directions.size(); ++d)
  {
    for (std::size_t s = 0; s < sizes.size(); ++s)
    {
      const double3 centre(4.0 + 8.0 * static_cast<double>(s % 6),
                           4.0 + 8.0 * static_cast<double>(s / 6 + 2 * (d % 3)),
                           4.0 + 8.0 * static_cast<double>(d / 3));
      fractionalPositions.push_back(box.inverseCell * centre);
      radii.push_back(sizes[s]);
      fractionalPositions.push_back(box.inverseCell * (centre + directions[d] * sizes[s]));
      radii.push_back(0.0);
    }
  }
  const PoreAccessibility accessibility = PoreAccessibility::create(box, fractionalPositions, radii, 0.0);

  const BoundaryComponents components = boundaryComponents(accessibility);

  const std::size_t numberOfAtoms = directions.size() * sizes.size();
  ASSERT_EQ(components.atoms.size(), 2 * numberOfAtoms);
  for (std::size_t i = 0; i < components.atoms.size(); i += 2)
  {
    EXPECT_TRUE(components.atoms[i].circles.empty()) << "the atom of radius " << radii[i] << ", number " << i / 2;
    EXPECT_FALSE(components.atoms[i].buried);
    EXPECT_EQ(components.atoms[i].numberOfPatches, 1uz);
    EXPECT_EQ(components.atoms[i + 1].numberOfPatches, 0uz);
  }
  EXPECT_EQ(components.numberOfPatches, numberOfAtoms);
  EXPECT_EQ(components.numberOfComponents, numberOfAtoms);
  EXPECT_EQ(components.looseEdges, 0uz);

  const SolventExcludedGeometry geometry = solventExcludedGeometry(accessibility, 0.0);
  EXPECT_EQ(geometry.diagnostics.numberOfArcs, 0uz);
  EXPECT_EQ(geometry.diagnostics.numberOfVertices, 0uz);
}


// The shell over a piece of the surface that is on no known surface is undecided volume, as its area and its share
// of the derivative are undecided. The accessible pore volume is what the sealed and the undecided leave of the
// whole, so a shell entered in neither was accessible volume by default. A piece is on no surface where the
// look-up of its patch fails, which no structure does on request: here the patches are taken off their surfaces
// by hand, in the decomposition the sweep and the excluded volume are given.
//
// Two atoms apart from one another, the second on no surface: there are no arcs and no corners, and the undecided
// volume is the shell of that atom, between its own sphere and the sphere the probe's centre is kept out of.
TEST(exact_surface_and_void_split_fixes, the_shell_over_a_patch_on_no_surface_is_undecided_pore_volume)
{
  const UnitCell box(30.0, 30.0, 30.0);
  const double probe = 1.4;
  const std::vector<double> bare = {1.6, 2.0};
  const PoreAccessibility accessibility =
      inflatedAtoms(box, {double3(8.0, 8.0, 8.0), double3(20.0, 20.0, 20.0)}, bare, probe);

  BoundaryComponents components = boundaryComponents(accessibility);
  const std::vector<ComponentVerdict> verdicts = boundaryComponentVerdicts(accessibility, components);
  ASSERT_EQ(components.numberOfComponents, 2uz);
  ASSERT_EQ(components.componentOfPatch[1].size(), 1uz);

  const double ballOfTheFirst = 4.0 * std::numbers::pi / 3.0 * bare[0] * bare[0] * bare[0];
  const double ballOfTheSecond = 4.0 * std::numbers::pi / 3.0 * bare[1] * bare[1] * bare[1];
  const double reach = bare[1] + probe;
  const double shellOfTheSecond = 4.0 * std::numbers::pi / 3.0 * reach * reach * reach - ballOfTheSecond;

  // as the decomposition has it, everything is placed
  {
    const MeasuredPatches patches = exactAccessibleSurfaceAreaByComponent(accessibility, components, verdicts);
    const SolventExcludedGeometry geometry =
        solventExcludedGeometry(accessibility, probe, components, verdicts, patches);
    EXPECT_EQ(patches.diagnostics.unplacedArcs, 0uz);
    EXPECT_EQ(geometry.undecidedPoreVolume, 0.0);
    EXPECT_NEAR(geometry.accessiblePoreVolume, box.volume - ballOfTheFirst - ballOfTheSecond, 1.0e-8);
  }

  components.componentOfPatch[1][0] = -1;
  const MeasuredPatches patches = exactAccessibleSurfaceAreaByComponent(accessibility, components, verdicts);
  const SolventExcludedGeometry geometry = solventExcludedGeometry(accessibility, probe, components, verdicts, patches);

  ASSERT_GT(patches.diagnostics.unplacedArcs, 0uz);
  EXPECT_NEAR(patches.undecided, 4.0 * std::numbers::pi * reach * reach, 1.0e-9);

  EXPECT_NEAR(geometry.poreVolume, box.volume - ballOfTheFirst - ballOfTheSecond, 1.0e-8);
  EXPECT_NEAR(geometry.undecidedPoreVolume, shellOfTheSecond, 1.0e-8);
  EXPECT_NEAR(geometry.inaccessiblePoreVolume, 0.0, 1.0e-12);
  EXPECT_NEAR(geometry.accessiblePoreVolume, box.volume - ballOfTheFirst - ballOfTheSecond - shellOfTheSecond, 1.0e-8);

  // and the sphere of the atom itself, which was in no area at all
  const double sphereOfTheFirst = 4.0 * std::numbers::pi * bare[0] * bare[0];
  const double sphereOfTheSecond = 4.0 * std::numbers::pi * bare[1] * bare[1];
  EXPECT_NEAR(geometry.undecidedArea.convex, sphereOfTheSecond, 1.0e-9);
  EXPECT_NEAR(geometry.area.convex, sphereOfTheFirst + sphereOfTheSecond, 1.0e-9);
}


// Three atoms in a triangle, which the probe rolls over as one surface with three creases and two corners. With
// every patch on no surface, no piece of the shell is on one: the toroidal pieces over the creases and the concave
// ones at the corners are undecided with the patches they join, and what is left as accessible for certain is the
// room for the probe's centre. With the patches of one atom alone taken off, every piece of the shell is either
// in the account of the surface or undecided, and none in neither.
TEST(exact_surface_and_void_split_fixes, the_shell_over_creases_and_corners_on_no_surface_is_undecided_pore_volume)
{
  const UnitCell box(30.0, 30.0, 30.0);
  const double probe = 1.4;
  const double side = 3.2;
  const std::vector<double3> positions = {double3(10.0, 10.0, 10.0), double3(10.0 + side, 10.0, 10.0),
                                          double3(10.0 + 0.5 * side, 10.0 + 0.5 * std::sqrt(3.0) * side, 10.0)};
  const PoreAccessibility accessibility = inflatedAtoms(box, positions, {1.6, 1.6, 1.6}, probe);

  const BoundaryComponents whole = boundaryComponents(accessibility);
  const std::vector<ComponentVerdict> verdicts = boundaryComponentVerdicts(accessibility, whole);
  ASSERT_EQ(whole.numberOfComponents, 1uz);

  const SolventExcludedGeometry placed = solventExcludedGeometry(
      accessibility, probe, whole, verdicts, exactAccessibleSurfaceAreaByComponent(accessibility, whole, verdicts));
  ASSERT_EQ(placed.diagnostics.numberOfArcs, 3uz);
  ASSERT_EQ(placed.diagnostics.numberOfVertices, 2uz);
  EXPECT_EQ(placed.undecidedPoreVolume, 0.0);
  EXPECT_NEAR(placed.componentShellVolume[0], placed.shellVolume, 1.0e-9);

  for (const std::size_t taken : {1uz, 3uz})
  {
    BoundaryComponents components = whole;
    for (std::size_t atom = 0; atom < taken; ++atom)
    {
      for (std::int32_t& component : components.componentOfPatch[atom]) component = -1;
    }
    const MeasuredPatches patches = exactAccessibleSurfaceAreaByComponent(accessibility, components, verdicts);
    const SolventExcludedGeometry geometry =
        solventExcludedGeometry(accessibility, probe, components, verdicts, patches);

    // the surface is the same surface, measured the same
    EXPECT_NEAR(geometry.shellVolume, placed.shellVolume, 1.0e-10) << taken;
    EXPECT_NEAR(geometry.area.convex, placed.area.convex, 1.0e-10) << taken;
    EXPECT_NEAR(geometry.poreVolume, placed.poreVolume, 1.0e-10) << taken;

    EXPECT_NEAR(geometry.undecidedPoreVolume + geometry.componentShellVolume[0], geometry.shellVolume, 1.0e-9) << taken;
    EXPECT_NEAR(geometry.accessiblePoreVolume + geometry.inaccessiblePoreVolume + geometry.undecidedPoreVolume,
                geometry.poreVolume, 1.0e-9)
        << taken;
    if (taken == 3uz)
    {
      EXPECT_NEAR(geometry.componentShellVolume[0], 0.0, 1.0e-12);
      EXPECT_NEAR(geometry.undecidedPoreVolume, placed.shellVolume, 1.0e-9);
      EXPECT_NEAR(geometry.accessiblePoreVolume, box.volume - geometry.accessibleVolume, 1.0e-9);
      // (and the area and the derivative of the same pieces, which were undecided before)
      EXPECT_NEAR(geometry.undecidedArea.saddle, placed.area.saddle, 1.0e-10);
      EXPECT_NEAR(geometry.undecidedArea.concave, placed.area.concave, 1.0e-10);
      EXPECT_NEAR(geometry.undecidedArea.convex, placed.area.convex, 1.0e-10);
      EXPECT_NEAR(geometry.undecidedDistribution, placed.distribution, 1.0e-10);
    }
    else
    {
      // more than the patch of the one atom: the creases it owns are with it
      const double reach = 1.6 + probe;
      const double shellOfThePatch = patches.atomArea[0] * reach / 3.0 * (1.0 - std::pow(1.6 / reach, 3));
      EXPECT_GT(geometry.undecidedPoreVolume, shellOfThePatch + 1.0e-3);
      EXPECT_LT(geometry.undecidedPoreVolume, placed.shellVolume - 1.0e-3);
    }
  }
}


// A sealed pocket with a wide room at one end, a narrow one at the other and a passage between them, and an atom
// standing in the middle of the narrow room, more than half the cell from the centroid of the pocket. What the
// atom takes out of the pocket is its own ball, about its own centre: the volume is the wall's less the ball, the
// first moment the wall's less the ball's, and the wall alone is measured by the same structure without the atom.
// The copy of the atom nearest the wall's centroid was taken for the one inside the wall. Here that is the copy
// on the other side, a cell away from the narrow room, and the centroid moved towards the narrow room, where the
// room was taken out, instead of away from it: off by the length of the cell times the ball's share of the volume,
// 0.85 A, and the clearance at the centre with it.
TEST(exact_surface_and_void_split_fixes, a_cluster_far_from_the_centroid_of_its_pocket_is_taken_out_where_it_stands)
{
  const double probe = 1.0;
  const double wallBare = 2.0;
  const double clusterBare = 1.0;
  const double cellLength = 44.7;
  const UnitCell box(cellLength, 30.0, 30.0);

  std::vector<double3> balls = {double3(10.25, 15.0, 15.0)};
  std::vector<double> ballRadii = {7.0};
  for (std::size_t i = 0; i < 9; ++i)
  {
    balls.push_back(double3(18.25 + 2.0 * static_cast<double>(i), 15.0, 15.0));
    ballRadii.push_back(1.2);
  }
  balls.push_back(double3(38.25, 15.0, 15.0));
  ballRadii.push_back(3.2);
  const double3 cluster = balls.back();

  std::vector<double3> positions = wallRoundBalls(balls, ballRadii, wallBare + probe, 6.5);
  std::vector<double> radii(positions.size(), wallBare);

  const ExactVoidSplit wall = exactVoidSplitByComponents(inflatedAtoms(box, positions, radii, probe), box.volume);
  ASSERT_TRUE(wall.reliable) << wall.rejection;
  ASSERT_EQ(wall.pockets.size(), 1uz);
  ASSERT_EQ(wall.numberOfEnclosedSolids, 0uz);
  const PocketGeometry& empty = wall.pockets.front();
  // (the case this is about: the nearest copy of the atom is not the one in the pocket)
  ASSERT_GT(cluster.x - empty.centre.x, 0.5 * cellLength);
  ASSERT_LT(cluster.x - empty.centre.x, empty.coveringRadius);

  positions.push_back(cluster);
  radii.push_back(clusterBare);
  const PoreAccessibility accessibility = inflatedAtoms(box, positions, radii, probe);
  const ExactVoidSplit split = exactVoidSplitByComponents(accessibility, box.volume);
  ASSERT_TRUE(split.reliable) << split.rejection;
  ASSERT_EQ(split.pockets.size(), 1uz);
  ASSERT_EQ(split.numberOfEnclosedSolids, 1uz);
  EXPECT_EQ(split.unplacedSolids, 0uz);
  const PocketGeometry& pocket = split.pockets.front();

  const double reach = clusterBare + probe;
  const double ball = 4.0 * std::numbers::pi / 3.0 * reach * reach * reach;
  const double volume = empty.volume - ball;
  const double3 centre = (empty.centre * empty.volume - cluster * ball) * (1.0 / volume);

  EXPECT_NEAR(pocket.volume, volume, 1.0e-7);
  EXPECT_NEAR(split.inaccessibleVolume, volume, 1.0e-7);
  EXPECT_NEAR(pocket.area, empty.area + 4.0 * std::numbers::pi * reach * reach, 1.0e-7);
  EXPECT_NEAR(pocket.equivalentRadius, std::cbrt(3.0 * volume / (4.0 * std::numbers::pi)), 1.0e-9);
  EXPECT_NEAR(pocket.centre.x, centre.x, 1.0e-7);
  EXPECT_NEAR(pocket.centre.y, centre.y, 1.0e-7);
  EXPECT_NEAR(pocket.centre.z, centre.z, 1.0e-7);
  // away from the narrow room, and so further into the wide one
  EXPECT_LT(pocket.centre.x, empty.centre.x);
  EXPECT_FALSE(pocket.centreInChannel);
  EXPECT_NEAR(pocket.freeRadius, accessibility.clearance(centre), 1.0e-6);
  EXPECT_GT(pocket.freeRadius, empty.freeRadius);
}


// A cluster that takes up more room than the pocket it is charged to holds does not stand in that pocket. A long
// sealed tube has a reach of half its length about its centroid, and the ball of that reach holds much of the
// open void beside the tube: an atom standing there, larger than the tube holds, is charged to the tube once the
// network is taken to say that the void round it is sealed (which no network says of this one: the answer is
// changed by hand). The charge is undone and the cluster counted with those that could be charged to no pocket,
// on which the blocking spheres are refused, and the tube is the pocket its wall gives. It was left with the
// volume of the subtraction, less than nothing, and the area of both, about the centre and with the radii of the
// wall, and nothing counted. A cage elsewhere keeps the total positive, so that nothing else rejects the split.
TEST(exact_surface_and_void_split_fixes, a_cluster_larger_than_the_pocket_it_was_charged_to_is_not_taken_out_of_it)
{
  const double probe = 1.0;
  const double wallBare = 2.0;
  const double clusterBare = 3.0;
  const UnitCell box(50.0, 36.0, 56.0);

  std::vector<double3> balls;
  std::vector<double> ballRadii;
  for (std::size_t i = 0; i < 17; ++i)
  {
    balls.push_back(double3(6.0 + 2.0 * static_cast<double>(i), 12.0, 15.0));
    ballRadii.push_back(1.2);
  }
  std::vector<double3> positions = wallRoundBalls(balls, ballRadii, wallBare + probe, 6.5);
  const std::vector<double3> cage = wallRoundBalls({double3(25.0, 18.0, 41.0)}, {4.5}, wallBare + probe, 6.5);
  positions.insert(positions.end(), cage.begin(), cage.end());
  std::vector<double> radii(positions.size(), wallBare);

  // beside the middle of the tube, clear of its wall by more than the probe
  const std::size_t cluster = positions.size();
  positions.push_back(double3(22.0, 23.8, 15.0));
  radii.push_back(clusterBare);

  const PoreAccessibility accessibility = inflatedAtoms(box, positions, radii, probe);
  const BoundaryComponents components = boundaryComponents(accessibility);
  std::vector<ComponentVerdict> verdicts = boundaryComponentVerdicts(accessibility, components);
  ASSERT_EQ(components.componentOfPatch[cluster].size(), 1uz);
  const std::size_t surfaceOfTheCluster = static_cast<std::size_t>(components.componentOfPatch[cluster][0]);
  ASSERT_TRUE(verdicts[surfaceOfTheCluster].decided);
  ASSERT_TRUE(verdicts[surfaceOfTheCluster].accessible);

  const ExactVoidSplit asItIs = exactVoidSplitByComponents(
      accessibility, components, verdicts,
      exactAccessibleSurfaceAreaByComponent(accessibility, components, verdicts, 1, SurfaceMoments::andCentre),
      box.volume);
  ASSERT_TRUE(asItIs.reliable) << asItIs.rejection;
  ASSERT_EQ(asItIs.pockets.size(), 2uz);
  ASSERT_EQ(asItIs.numberOfEnclosedSolids, 0uz);

  // the tube is the pocket that is not round
  const std::size_t tube = (asItIs.pockets[0].coveringRadius > asItIs.pockets[1].coveringRadius) ? 0 : 1;
  const double reach = clusterBare + probe;
  const double ball = 4.0 * std::numbers::pi / 3.0 * reach * reach * reach;
  ASSERT_GT(ball, asItIs.pockets[tube].volume);
  ASSERT_LT(asItIs.pockets[tube].volume + asItIs.pockets[1 - tube].volume - ball, asItIs.voidVolume);
  ASSERT_GT(asItIs.pockets[tube].volume + asItIs.pockets[1 - tube].volume, ball + 1.0);

  verdicts[surfaceOfTheCluster].accessible = false;
  verdicts[surfaceOfTheCluster].poreId = -1;
  const ExactVoidSplit split = exactVoidSplitByComponents(
      accessibility, components, verdicts,
      exactAccessibleSurfaceAreaByComponent(accessibility, components, verdicts, 1, SurfaceMoments::andCentre),
      box.volume);

  ASSERT_EQ(split.pockets.size(), 2uz);
  EXPECT_EQ(split.numberOfEnclosedSolids, 1uz);
  EXPECT_EQ(split.unplacedSolids, 1uz);
  // (the total has the room of the cluster out of it either way)
  EXPECT_TRUE(split.reliable) << split.rejection;
  EXPECT_NEAR(split.inaccessibleVolume, asItIs.inaccessibleVolume - ball, 1.0e-7);

  for (const std::size_t p : {tube, 1 - tube})
  {
    const PocketGeometry& pocket = split.pockets[p];
    const PocketGeometry& before = asItIs.pockets[p];
    EXPECT_GT(pocket.volume, 0.0);
    EXPECT_NEAR(pocket.volume, before.volume, 1.0e-9);
    EXPECT_NEAR(pocket.area, before.area, 1.0e-9);
    EXPECT_NEAR(pocket.equivalentRadius, std::cbrt(3.0 * pocket.volume / (4.0 * std::numbers::pi)), 1.0e-9);
    EXPECT_NEAR((pocket.centre - before.centre).length(), 0.0, 1.0e-9);
    EXPECT_NEAR(pocket.coveringRadius, before.coveringRadius, 1.0e-9);
    EXPECT_NEAR(pocket.freeRadius, before.freeRadius, 1.0e-9);
  }
}


namespace
{

// Atoms on a simple cubic lattice, three by three by two of them 4 A apart, without the column of two at the
// corner of the cell. The atoms overlap enough to close the faces of the cubes, and not to fill the middles: the
// cubes round the missing column are a channel along it, and the ten others are cavities, each sealed. Every node in
// a sealed cavity can be left without room for a probe, as a node that several vertices were gathered into is when
// one of them has none: the surfaces then have no node to be asked of but the channel's.
struct ChannelAmongCavities
{
  static constexpr double spacing = 4.0;
  UnitCell box{12.0, 12.0, 8.0};
  double atomRadius;
  bool nodesInTheCavities;

  PoreAccessibility operator()(double probeRadius) const
  {
    std::vector<double3> fractionalPositions;
    for (int x = 0; x < 3; ++x)
    {
      for (int y = 0; y < 3; ++y)
      {
        if (x == 0 && y == 0) continue;
        for (int z = 0; z < 2; ++z)
          fractionalPositions.push_back(double3(x / 3.0, y / 3.0, z / 2.0));
      }
    }
    PoreAccessibility whole = PoreAccessibility::create(
        box, fractionalPositions, std::vector<double>(fractionalPositions.size(), atomRadius), probeRadius);
    if (nodesInTheCavities) return whole;

    VoronoiNetwork network = std::move(whole.network);
    for (VoronoiNode& node : network.nodes)
    {
      const double3 fromTheColumn = box.applyPeriodicBoundaryConditions(node.position);
      const bool inTheChannel = std::abs(fromTheColumn.x) < spacing && std::abs(fromTheColumn.y) < spacing;
      if (!inTheChannel) node.radius = 0.0;
    }
    return PoreAccessibility::createFromNetwork(std::move(network), PoreAccessibility::Metric::Power, probeRadius);
  }
};

// The two curves of one structure: every volume of the one is that of the other. (Not the rooms: the sweep looks for
// those at the radii the nodes have, so that where one closes is found less sharply without them.)
void expectTheSameVolumes(const PoreSizeDistributionCurve& found, const PoreSizeDistributionCurve& expected)
{
  EXPECT_NEAR(found.voidVolume, expected.voidVolume, 1.0e-9);
  EXPECT_NEAR(found.probeAccessibleVolume, expected.probeAccessibleVolume, 1.0e-9);
  ASSERT_EQ(found.points.size(), expected.points.size());
  for (std::size_t row = 0; row < expected.points.size(); ++row)
  {
    EXPECT_NEAR(found.points[row].poreVolume, expected.points[row].poreVolume, 1.0e-9) << "row " << row;
    EXPECT_NEAR(found.points[row].distribution, expected.points[row].distribution, 1.0e-9) << "row " << row;
    EXPECT_NEAR(found.points[row].probeAccessiblePoreVolume, expected.points[row].probeAccessiblePoreVolume, 1.0e-9)
        << "row " << row;
  }
}

}  // namespace


// The open network of that structure is the channel, whatever nodes the cavities have. Without nodes of their own
// they were taken for the channel next door, by the network, where the void split of the same atoms seals them by
// their surfaces: the volume the curve is normalised by, and every row up to their size, was larger by all ten.
TEST(exact_surface_and_void_split_fixes, cavities_without_a_node_are_no_part_of_the_open_network)
{
  const double atomRadius = 2.9;
  const double roomOfACavity = 2.0 * std::sqrt(3.0) - atomRadius;
  const ChannelAmongCavities complete{.atomRadius = atomRadius, .nodesInTheCavities = true};
  const ChannelAmongCavities incomplete{.atomRadius = atomRadius, .nodesInTheCavities = false};

  const PoreAccessibility bare = incomplete(0.0);
  const SolventExcludedGeometry geometry = solventExcludedGeometry(bare, 0.0);
  ASSERT_GT(geometry.inaccessiblePoreVolume, 1.0);
  ASSERT_GT(geometry.accessiblePoreVolume, 1.0);
  ASSERT_GT(exactVoidSplitByComponents(bare, bare.unitCell.volume).signDisagreements, 0uz)
      << "the network has the cavities sealed, and there is nothing to test";

  const auto curveOf = [&](const ChannelAmongCavities& build, double maximumDiameter, std::size_t bins)
  { return exactPoreSizeDistribution(build, build.box.volume, maximumDiameter, bins, 1, 0.0, 0.0, 2, true); };

  const PoreSizeDistributionCurve curve = curveOf(incomplete, 6.0, 6);
  EXPECT_NEAR(curve.voidVolume, geometry.accessiblePoreVolume, 1.0e-9);
  for (const PoreSizeDistributionPoint& row : curve.points) EXPECT_LE(row.poreVolume, curve.voidVolume + 1.0e-9);
  expectTheSameVolumes(curve, curveOf(complete, 6.0, 6));

  // A row at the very diameter the cavities close at, where a probe is held in the middle of each and there is no
  // surface round it to ask.
  ASSERT_EQ(solventExcludedGeometry(incomplete(roomOfACavity), roomOfACavity).heldProbes.size(), 10uz);
  const PoreSizeDistributionCurve closing = curveOf(incomplete, 4.0 * roomOfACavity, 1);
  ASSERT_NEAR(closing.points[0].diameter, 2.0 * roomOfACavity, 1.0e-12);
  expectTheSameVolumes(closing, curveOf(complete, 4.0 * roomOfACavity, 1));
}


// The same cavities, sealed to a probe and not to a point: the atoms are smaller by the radius of the probe. What a
// probe of that size reaches is the channel, at the probe's own radius and at every larger one.
TEST(exact_surface_and_void_split_fixes, cavities_without_a_node_are_out_of_reach_of_the_probe_they_are_sealed_to)
{
  const double probe = 0.6;
  const ChannelAmongCavities complete{.atomRadius = 2.3, .nodesInTheCavities = true};
  const ChannelAmongCavities incomplete{.atomRadius = 2.3, .nodesInTheCavities = false};

  for (const double floor : {probe, 0.7})
  {
    const auto curveOf = [&](const ChannelAmongCavities& build)
    { return exactPoreSizeDistribution(build, build.box.volume, 7.0, 5, 1, probe, floor, 2); };
    const PoreSizeDistributionCurve curve = curveOf(incomplete);

    if (floor == probe)
    {
      const SolventExcludedGeometry geometry = solventExcludedGeometry(incomplete(probe), probe);
      ASSERT_GT(geometry.inaccessiblePoreVolume, 1.0);
      EXPECT_NEAR(curve.probeAccessibleVolume, geometry.accessiblePoreVolume, 1.0e-9);
    }
    EXPECT_LT(curve.probeAccessibleVolume, curve.voidVolume - 1.0);
    expectTheSameVolumes(curve, curveOf(complete));
  }
}
