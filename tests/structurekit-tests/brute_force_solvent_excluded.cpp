#include <gtest/gtest.h>

import std;

import double3;
import unit_cell;
import randomnumbers;
import brute_force_structure;
import brute_force_voxels;
import brute_force_surface_area;
import brute_force_solvent_excluded;
import brute_force_validation;
import pair_interactions;
import crystal;

// The solvent-excluded surface as the brute force measures it: the concave patches, where a probe wedged
// against three atoms has part of its own surface on the boundary.

TEST(brute_force_solvent_excluded, a_concave_patch_reaching_past_a_right_angle_from_its_middle_is_all_sampled)
{
  // A probe wedged against three atoms, two of them further than a right angle from the mean direction to the
  // three. The patch is the spherical triangle between the three contact directions, and its side between those
  // two swings out beyond them, further from the middle than any contact is. The probe's mirror position on the
  // other side of the atoms is wedged just the same, and the two probes each cover part of the other's patch;
  // that is the only burial there is here, the surface sample being left empty, and it is worked out below
  // from the geometry alone. A draw confined to the cap that reaches only the contacts misses the swing.
  const double probe = 1.0;
  const double atomRadius = 1.5;
  const double reach = atomRadius + probe;
  const UnitCell box(30.0, 30.0, 30.0);
  const double3 centre(15.0, 15.0, 15.0);

  const std::array<double3, 3> contacts{double3(-0.6, 0.0, 0.8), double3(0.3, 0.933, -0.2), double3(0.3, -0.933, -0.2)};
  std::vector<double3> positions;
  std::vector<double> bare;
  std::vector<double> inflatedRadii;
  for (const double3 &contact : contacts)
  {
    positions.push_back(centre + reach * ((1.0 / contact.length()) * contact));
    bare.push_back(atomRadius);
    inflatedRadii.push_back(reach);
  }
  BruteForceStructure structure = BruteForceStructure::create("corner", box, positions, bare);
  BruteForceStructure inflated = BruteForceStructure::create("corner inflated", box, positions, inflatedRadii);
  BruteForceSurfaceArea surface;  // no rolling probe positions: only the two wedged ones

  BruteForceSolventExcluded excluded =
      BruteForceSolventExcluded::compute(structure, inflated, surface, probe, 64, 256, 400000);
  ASSERT_EQ(excluded.numberOfCorners, 2uz);

  // The patch of the probe at `centre`: inside the three great circles, each oriented to hold the third
  // contact, and not within a probe radius of the mirror position. The mirror probe's patch is its reflection.
  std::array<double3, 3> unit;
  for (std::size_t i = 0; i < 3; ++i) unit[i] = (1.0 / contacts[i].length()) * contacts[i];
  std::array<double3, 3> edges;
  for (std::size_t i = 0; i < 3; ++i)
  {
    double3 normal = double3::cross(unit[i], unit[(i + 1) % 3]);
    normal = (1.0 / normal.length()) * normal;
    if (double3::dot(normal, unit[(i + 2) % 3]) < 0.0) normal = -1.0 * normal;
    edges[i] = normal;
  }
  double3 planeNormal = double3::cross(positions[1] - positions[0], positions[2] - positions[0]);
  planeNormal = (1.0 / planeNormal.length()) * planeNormal;
  double height = double3::dot(centre - positions[0], planeNormal);
  double3 mirror = centre - 2.0 * height * planeNormal;

  RandomNumber random{std::optional<std::size_t>(3)};
  const std::size_t draws = 4000000;
  std::size_t inside = 0;
  for (std::size_t draw = 0; draw < draws; ++draw)
  {
    double z = 2.0 * random.uniform() - 1.0;
    double ring = std::sqrt(std::max(0.0, 1.0 - z * z));
    double angle = 2.0 * std::numbers::pi * random.uniform();
    double3 direction(ring * std::cos(angle), ring * std::sin(angle), z);
    bool inPatch = std::ranges::all_of(edges, [&](const double3 &normal) { return double3::dot(normal, direction) >= 0.0; });
    if (!inPatch) continue;
    if ((centre + probe * direction - mirror).length() < probe - 1.0e-7) continue;
    ++inside;
  }
  const double expected = 2.0 * 4.0 * std::numbers::pi * probe * probe * static_cast<double>(inside) /
                          static_cast<double>(draws);

  EXPECT_NEAR(excluded.concaveArea, expected, 0.01 * expected);
}


// Without a probe the surface is the atoms' own, all of it convex, and the cloud of probe positions is never asked
// a question: it is made with one bin (it was made with 256 a side, the reach it is binned by being nothing).
// A probe on ten atoms all but in one plane, a little above it: the directions to the atoms are on a circle just
// off a great one. With the atom opposite the crowd at 181 degrees they go all the way round and the patch is the
// hemisphere they lean to; at 170 degrees they leave more than half the circle open and the patch is the sliver
// they are the corners of. Either way every plane has every contact on the side its normal faces. Which way round
// was taken from the heights over the plane through two of the contacts, which is tilted: the planes of the
// second case faced the sliver opposite, with every contact behind them. (The routine is the one of the exact
// surface, whose test measures the sign of the patch; here the planes themselves are looked at.)
TEST(brute_force_solvent_excluded, the_planes_of_contacts_all_but_in_one_plane_face_the_contacts)
{
  const double degree = std::numbers::pi / 180.0;
  for (const double lone : {181.0, 170.0})
  {
    for (const double height : {7.5e-8, 1.5e-7, -1.5e-7})
    {
      std::vector<double3> contacts;
      for (const double angle : {0.0, 90.0, lone, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0})
      {
        const double ring = std::sqrt(1.0 - height * height);
        contacts.push_back(double3(ring * std::cos(angle * degree), ring * std::sin(angle * degree), height));
      }
      std::vector<double3> normals;
      std::vector<std::pair<std::size_t, std::size_t>> pairs;
      ASSERT_TRUE(BruteForceSolventExcluded::planesOfManyContacts(contacts, 1.0e-7, normals, pairs));
      ASSERT_EQ(normals.size(), pairs.size());
      ASSERT_GE(normals.size(), 3uz) << "lone " << lone << ", height " << height;
      std::size_t inFront = 0;
      for (std::size_t plane = 0; plane < normals.size(); ++plane)
      {
        for (std::size_t contact = 0; contact < contacts.size(); ++contact)
        {
          if (contact == pairs[plane].first || contact == pairs[plane].second) continue;
          const double side = double3::dot(normals[plane], contacts[contact]);
          EXPECT_GT(side, -1.0e-13) << "lone " << lone << ", height " << height << ", plane " << plane
                                    << ", contact " << contact;
          if (side > 1.0e-12) ++inFront;
        }
      }
      // (they are in front of the planes, not in them)
      EXPECT_GT(inFront, normals.size());
    }
  }
}

TEST(brute_force_solvent_excluded, without_a_probe_the_surface_is_the_atoms_own)
{
  const double atomRadius = 1.5;
  const UnitCell box(30.0, 30.0, 30.0);
  const std::vector<double3> positions{double3(15.0, 15.0, 15.0)};
  BruteForceStructure structure = BruteForceStructure::create("atom", box, positions, {atomRadius});
  BruteForceSurfaceArea surface;

  BruteForceSolventExcluded excluded = BruteForceSolventExcluded::compute(structure, structure, surface, 0.0, 256);
  EXPECT_NEAR(excluded.convexArea, 4.0 * std::numbers::pi * atomRadius * atomRadius, 1.0e-9);
  EXPECT_EQ(excluded.saddleArea, 0.0);
  EXPECT_EQ(excluded.concaveArea, 0.0);
  EXPECT_EQ(excluded.numberOfCorners, 0uz);
}


// An atom listed twice, the second time in another image of the cell, is one sphere: a point of it is on both
// copies and inside neither, and what is summed atom by atom took it once for each. Two overlapping atoms, and the
// same two with the first given again, have the same surface: the exposed area of the atoms, the convex patches
// under a probe, and the one crease between them.
TEST(brute_force_solvent_excluded, an_atom_listed_twice_has_its_surface_once)
{
  const double probe = 1.0;
  const double atomRadius = 1.5;
  const UnitCell box(30.0, 30.0, 30.0);
  const double3 first(14.0, 15.0, 15.0);
  const double3 second(16.0, 15.0, 15.0);

  struct Measured
  {
    BruteForceSurfaceArea surface;
    BruteForceSolventExcluded excluded;
  };
  auto measure = [&](const std::vector<double3> &positions)
  {
    const std::vector<double> bare(positions.size(), atomRadius);
    const std::vector<double> inflatedRadii(positions.size(), atomRadius + probe);
    BruteForceStructure structure = BruteForceStructure::create("atoms", box, positions, bare);
    BruteForceStructure inflated = BruteForceStructure::create("atoms inflated", box, positions, inflatedRadii);
    BruteForceVoxels voxels = BruteForceVoxels::build(structure, 1.0);
    Measured measured;
    measured.surface = BruteForceSurfaceArea::compute(structure, voxels, 4096, false);
    measured.excluded = BruteForceSolventExcluded::compute(structure, inflated, BruteForceSurfaceArea{}, probe, 40000, 64, 1024);
    return measured;
  };

  const Measured once = measure({first, second});
  const Measured twice = measure({first, second, first + double3(30.0, 0.0, 0.0)});

  // (the directions thrown at an atom are its own, by its place in the list, so these are the same numbers)
  EXPECT_GT(once.surface.totalArea, 0.0);
  EXPECT_EQ(twice.surface.totalArea, once.surface.totalArea);
  ASSERT_EQ(twice.surface.areaOfAtom.size(), 3uz);
  EXPECT_EQ(twice.surface.areaOfAtom[2], 0.0);

  // (the convex patches are sampled by streams that the number of atoms is in: the same to the sampling error,
  // 0.1 Å² an atom, where a second copy added the 19 Å² of the first)
  EXPECT_NEAR(twice.excluded.convexArea, once.excluded.convexArea, 1.0);
  EXPECT_EQ(twice.excluded.numberOfPairs, once.excluded.numberOfPairs);
  EXPECT_NEAR(twice.excluded.saddleArea, once.excluded.saddleArea, 1.0e-9);
  EXPECT_EQ(twice.excluded.numberOfCorners, 0uz);
}


// A validation run a second time is that second run alone. Only its checks were started afresh: the parts a run
// skips stayed as the run before had left them, and were written into the report of the second as its own.
TEST(brute_force_validation, a_second_run_keeps_nothing_of_the_first)
{
  PairInteractions interactions;
  interactions.numberOfTypes = 2;
  interactions.names = {"X", "P"};
  interactions.charges = {0.0, 0.0};
  interactions.parameters = {PairParameters{4.0, 1.0, 0.0}, PairParameters{3.2, 1.0, 0.0},
                             PairParameters{3.2, 1.0, 0.0}, PairParameters{2.4, 1.0, 0.0}};

  // a simple cubic lattice the inflated atoms of which overlap along the cell edges
  Crystal framework;
  framework.name = "brute-force-validation-run-twice";
  framework.unitCell = UnitCell(6.0, 6.0, 6.0);
  framework.mass = 1.0;
  framework.atoms.push_back(CrystalAtom{double3(3.0, 3.0, 3.0), 0.0, 0});
  framework.fractionalPositions.push_back(double3(0.5, 0.5, 0.5));

  BruteForceSettings settings;
  settings.spacing = 0.5;
  settings.samplesPerAtom = 500;
  settings.volumePoints = 2000;
  settings.creaseSteps = 16;
  settings.cornerSamples = 64;
  settings.skipPoreSpikes = true;

  BruteForceValidation validation;
  validation.run(interactions, framework, "P", "P", settings);
  const std::size_t checksOfTheFirst = validation.checks.size();
  EXPECT_GT(validation.solventExcluded.numberOfPairs, 0uz);
  EXPECT_GT(validation.solventExcluded.convexArea, 0.0);

  settings.skipSolventExcluded = true;
  validation.run(interactions, framework, "P", "P", settings);
  EXPECT_LT(validation.checks.size(), checksOfTheFirst);
  EXPECT_EQ(validation.solventExcluded.numberOfPairs, 0uz);
  EXPECT_EQ(validation.solventExcluded.convexArea, 0.0);

  std::filesystem::remove(framework.name + ".brute-force.txt");
}

namespace
{
// contacts at the given angles (in degrees) round the z axis and heights over the plane z = 0
std::vector<double3> contactsAt(const std::vector<std::pair<double, double>>& anglesAndHeights)
{
  std::vector<double3> contacts;
  for (const auto& [angle, height] : anglesAndHeights)
  {
    const double ring = std::sqrt(1.0 - height * height);
    const double radians = angle * std::numbers::pi / 180.0;
    contacts.push_back(double3(ring * std::cos(radians), ring * std::sin(radians), height));
  }
  return contacts;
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
}  // namespace

// Three contacts in one plane all the way round and a fourth a little off it, opposite one of the three: the patch
// is the hemisphere the fourth is in. Which way the planes face was summed over the triples of contacts that have
// every gap below half a turn; the fourth is half a turn from the one opposite in every triple that goes round, so
// that only the three in the plane were asked, which lean to neither side: the planes kept the order the contacts
// came in, and faced the other hemisphere for one of the two signs of the height. The fourth contact itself is
// inside the hull of the three and is no corner of it.
TEST(brute_force_solvent_excluded, a_contact_off_the_plane_and_opposite_another_decides_the_hemisphere)
{
  for (const double height : {1.5e-7, -1.5e-7, 7.5e-8, -7.5e-8})
  {
    for (const double opposite : {180.0, 300.0, 60.0})
    {
      const std::vector<double3> contacts = contactsAt({{0.0, 0.0}, {120.0, 0.0}, {240.0, 0.0}, {opposite, height}});
      std::vector<double3> normals;
      std::vector<std::pair<std::size_t, std::size_t>> pairs;
      ASSERT_TRUE(BruteForceSolventExcluded::planesOfManyContacts(contacts, 1.0e-7, normals, pairs));
      ASSERT_EQ(normals.size(), pairs.size());
      ASSERT_GE(normals.size(), 3uz) << "height " << height << ", opposite " << opposite;
      for (std::size_t plane = 0; plane < normals.size(); ++plane)
      {
        EXPECT_GT(double3::dot(normals[plane], contacts.back()), 0.0)
            << "height " << height << ", opposite " << opposite << ", plane " << plane;
        EXPECT_NE(pairs[plane].first, 3uz);
        EXPECT_NE(pairs[plane].second, 3uz);
      }
      EXPECT_GT(lowestOverThePlanes(contacts, normals, pairs), -1.0e-13) << height << " " << opposite;
    }
  }
}

// Contacts along half a circle, the first and the last opposite each other: their hull is a sliver between two half
// circles from one end to the other, of no width to the digits the contacts are known to. The plane through the two
// ends, which closes it, was left out (two opposite directions give no plane) and the planes of the others were
// kept: all of them all but the plane of the contacts, and what they bound is a hemisphere. There is no patch. With
// the ends a degree short of opposite the sliver has its closing plane and every contact in front of every plane.
TEST(brute_force_solvent_excluded, contacts_along_half_a_circle_bound_no_hemisphere)
{
  for (const double height : {0.0, 7.5e-8})
  {
    const std::vector<double3> contacts = contactsAt(
        {{0.0, height}, {180.0, height}, {30.0, height}, {60.0, height}, {90.0, height}, {120.0, height}});
    std::vector<double3> normals;
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    EXPECT_FALSE(BruteForceSolventExcluded::planesOfManyContacts(contacts, 1.0e-7, normals, pairs)) << height;
  }

  const double height = 1.5e-7;
  const std::vector<double3> contacts =
      contactsAt({{0.0, height}, {179.0, height}, {30.0, height}, {60.0, height}, {90.0, height}, {120.0, height}});
  std::vector<double3> normals;
  std::vector<std::pair<std::size_t, std::size_t>> pairs;
  ASSERT_TRUE(BruteForceSolventExcluded::planesOfManyContacts(contacts, 1.0e-7, normals, pairs));
  ASSERT_EQ(normals.size(), contacts.size());
  EXPECT_TRUE(std::ranges::any_of(pairs, [](const std::pair<std::size_t, std::size_t>& pair)
                                  { return (pair.first == 0 && pair.second == 1) || (pair.first == 1 && pair.second == 0); }));
  EXPECT_GT(lowestOverThePlanes(contacts, normals, pairs), -1.0e-13);
}

// Contacts that leave half the circle open are the corners of a sliver only where their heights are convex along
// the arc. With heights that go up and down, the plane through two contacts next to each other is a diagonal of the
// sliver and has contacts on both sides: the sides are those of the convex hull, and a contact inside it is no
// corner. The same holds for contacts that go all the way round with one of them leaning more than those next to it.
TEST(brute_force_solvent_excluded, the_planes_of_contacts_with_uneven_heights_are_those_of_their_hull)
{
  // an open arc
  {
    const std::vector<double3> contacts = contactsAt(
        {{0.0, 5.0e-8}, {30.0, 1.5e-7}, {60.0, 5.0e-8}, {90.0, 1.5e-7}, {120.0, 5.0e-8}, {150.0, 1.5e-7}});
    std::vector<double3> normals;
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    ASSERT_TRUE(BruteForceSolventExcluded::planesOfManyContacts(contacts, 1.0e-7, normals, pairs));
    ASSERT_EQ(normals.size(), pairs.size());
    ASSERT_GE(normals.size(), 3uz);
    EXPECT_LT(normals.size(), contacts.size());
    EXPECT_GT(lowestOverThePlanes(contacts, normals, pairs), -1.0e-13);
  }
  // all the way round: seen from the side they lean to, a contact at five times the height of the others is at a
  // fifth of their distance, inside the line between the two next to it (at cos 72 degrees of that distance)
  {
    const std::vector<double3> contacts = contactsAt(
        {{0.0, 3.0e-8}, {72.0, 3.0e-8}, {144.0, 1.5e-7}, {216.0, 3.0e-8}, {288.0, 3.0e-8}});
    std::vector<double3> normals;
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    ASSERT_TRUE(BruteForceSolventExcluded::planesOfManyContacts(contacts, 1.0e-7, normals, pairs));
    ASSERT_EQ(normals.size(), 4uz);
    for (const std::pair<std::size_t, std::size_t>& pair : pairs)
    {
      EXPECT_NE(pair.first, 2uz);
      EXPECT_NE(pair.second, 2uz);
    }
    EXPECT_GT(lowestOverThePlanes(contacts, normals, pairs), -1.0e-13);
  }
}

// Contacts of an open arc at one angle and different heights: the hull was a chain over the contacts in the order
// of their angles, which says nothing of two at one angle, with the triple product for a turn. In the order the
// sort left them in the chain went back on itself, with a contact in it twice and others 1e-7 behind its planes.
// The hull is that of the points in the plane they are projected on, sorted by both coordinates.
TEST(brute_force_solvent_excluded, contacts_of_an_open_arc_at_one_angle_are_taken_by_their_heights)
{
  const std::array<double, 3> heights{2.0e-7, -1.0e-7, 3.0e-7};
  std::array<std::size_t, 3> order{0, 1, 2};
  do
  {
    for (const double angle : {30.0, 0.5 * 180.0 / std::numbers::pi})
    {
      // the two ends in the plane, and three contacts at one angle between them
      std::vector<std::pair<double, double>> anglesAndHeights{{0.0, 0.0}};
      for (const std::size_t which : order) anglesAndHeights.emplace_back(angle, heights[which]);
      anglesAndHeights.emplace_back(90.0, 0.0);
      const std::vector<double3> contacts = contactsAt(anglesAndHeights);

      std::vector<double3> normals;
      std::vector<std::pair<std::size_t, std::size_t>> pairs;
      ASSERT_TRUE(BruteForceSolventExcluded::planesOfManyContacts(contacts, 1.0e-7, normals, pairs));
      ASSERT_EQ(normals.size(), pairs.size());
      const std::string label = std::format("angle {}, order {} {} {}", angle, order[0], order[1], order[2]);
      // the two ends, the lowest and the highest of the three: the one between them is no corner
      EXPECT_EQ(normals.size(), 4uz) << label;
      std::vector<std::size_t> starts(contacts.size(), 0uz);
      for (const std::pair<std::size_t, std::size_t>& pair : pairs) ++starts[pair.first];
      for (std::size_t contact = 0; contact < contacts.size(); ++contact)
      {
        EXPECT_LE(starts[contact], 1uz) << label << ", contact " << contact;
        if (contact >= 1 && contact <= 3 && heights[order[contact - 1]] == 2.0e-7)
        {
          EXPECT_EQ(starts[contact], 0uz) << label;
        }
      }
      EXPECT_GT(lowestOverThePlanes(contacts, normals, pairs), -1.0e-13) << label;
    }
  } while (std::ranges::next_permutation(order).found);
}

// The same asked of contacts drawn at random, all but in one plane: along an open arc with heights of both signs,
// and all the way round leaning to one side; some of them at the angle of another one. Every contact is in front of
// every plane or in it, and no contact is the start of two planes.
TEST(brute_force_solvent_excluded, the_planes_of_random_contacts_all_but_in_one_plane_are_those_of_their_hull)
{
  RandomNumber random(11uz);
  std::size_t patches = 0;
  for (std::size_t draw = 0; draw < 4000; ++draw)
  {
    const bool round = draw % 2 == 1;
    const std::size_t count = 4 + static_cast<std::size_t>(6.0 * random.uniform());
    std::vector<std::pair<double, double>> anglesAndHeights;
    if (round)
    {
      // one in every third of the circle, so that no gap is half a turn
      for (std::size_t i = 0; i < count; ++i)
      {
        const double angle = i < 3 ? 120.0 * (static_cast<double>(i) + 0.8 * random.uniform()) : 360.0 * random.uniform();
        anglesAndHeights.emplace_back(angle, 2.0e-8 + 8.0e-8 * random.uniform());
      }
    }
    else
    {
      const double span = 100.0 + 75.0 * random.uniform();
      anglesAndHeights.emplace_back(0.0, 1.0e-7 * (2.0 * random.uniform() - 1.0));
      anglesAndHeights.emplace_back(span, 1.0e-7 * (2.0 * random.uniform() - 1.0));
      for (std::size_t i = 2; i < count; ++i)
      {
        anglesAndHeights.emplace_back(span * random.uniform(), 1.0e-7 * (2.0 * random.uniform() - 1.0));
      }
    }
    // (a contact at the angle of another one, at a height of its own)
    if (random.uniform() < 0.5)
    {
      const std::size_t twin = static_cast<std::size_t>(static_cast<double>(count) * random.uniform()) % count;
      anglesAndHeights.emplace_back(anglesAndHeights[twin].first,
                                    (round ? 2.0e-8 : -1.0e-7) + (round ? 8.0e-8 : 2.0e-7) * random.uniform());
    }
    const std::vector<double3> contacts = contactsAt(anglesAndHeights);

    std::vector<double3> normals;
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    if (!BruteForceSolventExcluded::planesOfManyContacts(contacts, 1.0e-7, normals, pairs)) continue;
    ASSERT_EQ(normals.size(), pairs.size());
    if (normals.empty()) continue;
    ++patches;
    std::vector<std::size_t> starts(contacts.size(), 0uz);
    for (const std::pair<std::size_t, std::size_t>& pair : pairs) ++starts[pair.first];
    EXPECT_LE(std::ranges::max(starts), 1uz) << "draw " << draw;
    EXPECT_GT(lowestOverThePlanes(contacts, normals, pairs), -1.0e-12) << "draw " << draw << (round ? ", round" : ", arc");
  }
  EXPECT_GT(patches, 3000uz);
}

// Four contacts round a ring that is buckled by more than the tolerance of the contacts. A diagonal of the ring has
// one of the two other contacts 6e-6 in front of its plane and the other 3e-7 behind it, which is within the
// tolerance the sides were asked at: the diagonal counted as an edge of the hull, and its plane is all but opposite
// to the planes of the sides of the ring, so that the patch, close to half a sphere, was the sliver between them.
// The planes are those of the hull: every contact is in front of every plane or in it.
TEST(brute_force_solvent_excluded, a_diagonal_of_a_buckled_ring_of_contacts_is_no_edge_of_their_hull)
{
  const std::vector<std::vector<std::pair<double, double>>> rings = {
      {{0.843, 3.53e-6}, {87.627, 2.25e-7}, {267.600, 1.30e-7}, {290.327, 6.54e-6}},
      {{0.843, -3.53e-6}, {87.627, -2.25e-7}, {267.600, -1.30e-7}, {290.327, -6.54e-6}},
      {{290.327, 6.54e-6}, {267.600, 1.30e-7}, {87.627, 2.25e-7}, {0.843, 3.53e-6}},
  };
  for (std::size_t ring = 0; ring < rings.size(); ++ring)
  {
    const std::vector<double3> contacts = contactsAt(rings[ring]);
    std::vector<double3> normals;
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    ASSERT_TRUE(BruteForceSolventExcluded::planesOfManyContacts(contacts, 1.0e-7, normals, pairs)) << "ring " << ring;
    ASSERT_EQ(normals.size(), pairs.size());
    ASSERT_GE(normals.size(), 3uz) << "ring " << ring;
    EXPECT_GT(lowestOverThePlanes(contacts, normals, pairs), -1.0e-12) << "ring " << ring;
    // no two planes face each other: the patch is not a sliver
    for (std::size_t a = 0; a < normals.size(); ++a)
    {
      for (std::size_t b = a + 1; b < normals.size(); ++b)
      {
        EXPECT_GT(double3::dot(normals[a], normals[b]), -0.999) << "ring " << ring << ", planes " << a << " and " << b;
      }
    }
  }
}

// The same ring with one contact put any small distance behind the plane of a diagonal, or in it: the edges of the
// hull were the pairs with no contact behind their plane by more than a tolerance, 1e-10 at the finest, and a
// contact 5e-11 behind a diagonal left that diagonal for an edge as one 3e-7 behind it had. The planes are those of
// the hull of the contacts, which has no tolerance.
//
// The diagonal, its contact and the one moved are all but on one great circle, all the way round it, and the first
// contact is 1e-5 to one side: with the one moved on the same side the hull is a cone all but as wide as the
// hemisphere, with it on the circle to the rounding the hemisphere is asked with (1e-10) the hemisphere, and with
// it on the other side by more the contacts are in no hemisphere and the patch is the whole sphere.
TEST(brute_force_solvent_excluded, a_contact_a_hair_behind_a_diagonal_of_a_buckled_ring_leaves_the_hull_whole)
{
  for (const double behind : {-5.0e-11, 5.0e-11, -1.0e-12, 1.0e-12, 0.0, -3.0e-10, 3.0e-10, -2.0e-9})
  {
    // the height of the third contact that puts it 'behind' from the plane of the second and the fourth
    std::vector<std::pair<double, double>> ring = {{0.843, 3.53e-6}, {87.627, 0.0}, {267.600, 0.0}, {290.327, 6.54e-6}};
    const auto distance = [&](double height)
    {
      ring[2].second = height;
      const std::vector<double3> contacts = contactsAt(ring);
      return double3::dot(double3::cross(contacts[1], contacts[3]).normalized(), contacts[2]);
    };
    double lower = -1.0e-4, upper = 1.0e-4;
    const bool rising = distance(upper) > distance(lower);
    for (std::size_t step = 0; step < 200; ++step)
    {
      const double middle = 0.5 * (lower + upper);
      ((distance(middle) < behind) == rising ? lower : upper) = middle;
    }
    ASSERT_NEAR(distance(0.5 * (lower + upper)), behind, 1.0e-15);
    const std::vector<double3> contacts = contactsAt(ring);
    const double ofTheFirst = double3::dot(double3::cross(contacts[1], contacts[3]).normalized(), contacts[0]);
    ASSERT_GT(std::abs(ofTheFirst), 1.0e-6);
    const bool acrossFromTheFirst = behind * ofTheFirst < 0.0;

    std::vector<double3> normals;
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    ASSERT_TRUE(BruteForceSolventExcluded::planesOfManyContacts(contacts, 1.0e-7, normals, pairs)) << behind;
    ASSERT_EQ(normals.size(), pairs.size());
    if (acrossFromTheFirst && std::abs(behind) > 1.0e-10)
    {
      EXPECT_TRUE(normals.empty()) << behind;
      continue;
    }
    ASSERT_GE(normals.size(), 3uz) << behind;
    EXPECT_GT(lowestOverThePlanes(contacts, normals, pairs), acrossFromTheFirst ? -1.0e-10 : -1.0e-12) << behind;
    std::vector<std::size_t> starts(contacts.size(), 0uz);
    for (const std::pair<std::size_t, std::size_t>& pair : pairs) ++starts[pair.first];
    EXPECT_LE(std::ranges::max(starts), 1uz) << behind;
    for (std::size_t a = 0; a < normals.size(); ++a)
    {
      for (std::size_t b = a + 1; b < normals.size(); ++b)
      {
        EXPECT_GT(double3::dot(normals[a], normals[b]), -0.999) << behind << ", planes " << a << " and " << b;
      }
    }
  }
}

// Contacts in an open hemisphere that are in no one plane, drawn at random in a cap, and rings of them buckled by
// more than the tolerance and leaning to one side: the planes are those of the edges of their hull, once round.
// Every contact is in front of every plane or in it, no contact is the start of two planes, and the edges are the
// pairs that have every other contact in front of their plane.
TEST(brute_force_solvent_excluded, the_planes_of_random_contacts_in_a_hemisphere_are_those_of_their_hull)
{
  RandomNumber random(23uz);
  std::size_t patches = 0;
  for (std::size_t draw = 0; draw < 4000; ++draw)
  {
    const std::size_t count = 4 + static_cast<std::size_t>(6.0 * random.uniform());
    std::vector<double3> contacts;
    if (draw % 2 == 0)
    {
      // in a cap of up to 85 degrees about an axis
      const double3 axis = double3(random.uniform() - 0.5, random.uniform() - 0.5, random.uniform() - 0.5).normalized();
      const double3 u = double3::cross(axis, std::abs(axis.x) < 0.5 ? double3(1.0, 0.0, 0.0) : double3(0.0, 1.0, 0.0))
                            .normalized();
      const double3 v = double3::cross(axis, u);
      const double lowestCosine = std::cos((5.0 + 80.0 * random.uniform()) * std::numbers::pi / 180.0);
      for (std::size_t i = 0; i < count; ++i)
      {
        const double cosine = 1.0 - random.uniform() * (1.0 - lowestCosine);
        const double sine = std::sqrt(1.0 - cosine * cosine);
        const double angle = 2.0 * std::numbers::pi * random.uniform();
        contacts.push_back(cosine * axis + sine * std::cos(angle) * u + sine * std::sin(angle) * v);
      }
    }
    else
    {
      // all the way round a ring, at heights between 1e-6 and 1e-4 over its plane
      std::vector<std::pair<double, double>> anglesAndHeights;
      for (std::size_t i = 0; i < count; ++i)
      {
        const double angle = i < 3 ? 120.0 * (static_cast<double>(i) + 0.8 * random.uniform()) : 360.0 * random.uniform();
        anglesAndHeights.emplace_back(angle, std::pow(10.0, -6.0 + 2.0 * random.uniform()));
      }
      contacts = contactsAt(anglesAndHeights);
    }

    std::vector<double3> normals;
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    ASSERT_TRUE(BruteForceSolventExcluded::planesOfManyContacts(contacts, 1.0e-7, normals, pairs)) << "draw " << draw;
    ASSERT_EQ(normals.size(), pairs.size());
    ASSERT_GE(normals.size(), 3uz) << "draw " << draw;
    ++patches;
    std::vector<std::size_t> starts(contacts.size(), 0uz);
    std::vector<std::size_t> ends(contacts.size(), 0uz);
    for (const std::pair<std::size_t, std::size_t>& pair : pairs)
    {
      ++starts[pair.first];
      ++ends[pair.second];
    }
    EXPECT_LE(std::ranges::max(starts), 1uz) << "draw " << draw;
    EXPECT_EQ(starts, ends) << "draw " << draw;
    EXPECT_GT(lowestOverThePlanes(contacts, normals, pairs), -1.0e-12) << "draw " << draw;

    // the pairs with every other contact clear of their plane on one side, and those with every other contact
    // on one side of it or in it
    std::size_t clear = 0, atMost = 0;
    for (std::size_t a = 0; a + 1 < contacts.size(); ++a)
    {
      for (std::size_t b = a + 1; b < contacts.size(); ++b)
      {
        const double3 normal = double3::cross(contacts[a], contacts[b]).normalized();
        double lowest = 1.0, highest = -1.0;
        for (std::size_t c = 0; c < contacts.size(); ++c)
        {
          if (c == a || c == b) continue;
          lowest = std::min(lowest, double3::dot(normal, contacts[c]));
          highest = std::max(highest, double3::dot(normal, contacts[c]));
        }
        if (lowest > 1.0e-12 || highest < -1.0e-12) ++clear;
        if (lowest > -1.0e-12 || highest < 1.0e-12) ++atMost;
      }
    }
    EXPECT_GE(pairs.size(), clear) << "draw " << draw;
    EXPECT_LE(pairs.size(), atMost) << "draw " << draw;
  }
  EXPECT_EQ(patches, 4000uz);
}

// A ring of contacts in one plane with one of them a hair out of it: the patch is the hemisphere on the side of that
// one, and every plane faces it. The contact out of the plane has the others for its neighbours with a gap of less
// than half a turn, and so is no corner of the hull; of the ones that are left, which are in one plane to the last
// digits, another was then taken out by the rounding of a product that is nought, and with three left within less than
// half a circle the plane that closed them faced the other side.
TEST(brute_force_solvent_excluded, the_planes_of_a_ring_with_one_contact_out_of_it_all_face_that_one)
{
  const double3 axis = double3::normalize(double3(0.3, -0.5, 0.8));
  const double3 acrossTheAxis = double3::normalize(double3::cross(axis, double3(0.2, 1.0, 0.1)));
  const double3 alongTheOther = double3::cross(axis, acrossTheAxis);
  for (const std::size_t atoms : {3uz, 4uz, 5uz, 6uz, 7uz, 8uz, 12uz})
  {
    for (const double height : {1.0e-7, -1.0e-7, 5.0e-8, 2.0e-7})
    {
      for (std::size_t turn = 0; turn < 36; ++turn)
      {
        SCOPED_TRACE(std::format("{} contacts, height {}, turned by {} degrees", atoms, height, turn));
        std::vector<std::pair<double, double>> anglesAndHeights;
        for (std::size_t i = 0; i < atoms; ++i)
          anglesAndHeights.push_back({static_cast<double>(turn) + 360.0 * static_cast<double>(i) /
                                                                      static_cast<double>(atoms),
                                      i == 0 ? height : 0.0});
        std::vector<double3> contacts = contactsAt(anglesAndHeights);
        // (seen along no axis: in the plane z = 0 itself the products are nought without a rounding)
        for (double3& contact : contacts)
          contact = contact.x * acrossTheAxis + contact.y * alongTheOther + contact.z * axis;
        std::vector<double3> normals;
        std::vector<std::pair<std::size_t, std::size_t>> pairs;
        ASSERT_TRUE(BruteForceSolventExcluded::planesOfManyContacts(contacts, 1.0e-7, normals, pairs));
        // (an even number of contacts has pairs of them opposite each other, as the two on either side of the one out
        // of the plane are for four. Two opposite directions give no plane, and where they are left next to each other
        // the two planes of the third corner bound the hemisphere)
        ASSERT_GE(normals.size(), atoms % 2 == 0 ? 2uz : 3uz);
        for (const double3& normal : normals) EXPECT_GT(double3::dot(normal, axis) * height, 0.0);
        EXPECT_GT(lowestOverThePlanes(contacts, normals, pairs), -1.0e-13);
      }
    }
  }
}

// A ring of atoms that the probe all but fits through, as in the test of the exact surface: the patches of its two
// places cover each other but for a band. Where the two are nearer to each other than two corners are told apart
// there is one of them, whose half sphere, or both halves, counted in full. An atom over the ring that keeps the probe
// from the other side leaves one place, and its half sphere is part of the surface, however little the atom is out of
// touch of the probe there.
TEST(brute_force_solvent_excluded, a_ring_that_opens_has_no_patch_unless_it_is_closed_on_one_side)
{
  const UnitCell cell(40.0, 40.0, 40.0);
  const double3 centre(20.0, 20.0, 20.0);
  const double bare = 1.0;
  const double probe = 1.0;
  const double reach = bare + probe;
  const double halfASphere = 2.0 * std::numbers::pi * probe * probe;

  const auto concaveAreaOf = [&](std::size_t atoms, double half, double lift, std::optional<double> gap)
  {
    const double ring = std::sqrt(reach * reach - half * half);
    std::vector<double3> positions;
    for (std::size_t i = 0; i < atoms; ++i)
    {
      const double angle = 2.0 * std::numbers::pi * static_cast<double>(i) / static_cast<double>(atoms);
      positions.push_back(centre + double3(ring * std::cos(angle), ring * std::sin(angle), i == 0 ? lift : 0.0));
    }
    // (over the lower place of the probe, further off than touching by 'gap')
    if (gap) positions.push_back(centre + double3(0.0, 0.0, reach - half + *gap));
    const BruteForceStructure structure =
        BruteForceStructure::create("ring", cell, positions, std::vector<double>(positions.size(), bare));
    const BruteForceStructure inflated =
        BruteForceStructure::create("ring", cell, positions, std::vector<double>(positions.size(), reach));
    return BruteForceSolventExcluded::compute(structure, inflated, BruteForceSurfaceArea{}, probe, 64, 64, 20000)
        .concaveArea;
  };

  for (const std::size_t atoms : {4uz, 5uz, 6uz})
  {
    for (const double lift : {0.0, 2.0e-7})
    {
      for (const double half : {1.0e-3, 1.0e-5, 4.0e-6, 1.0e-6, 1.0e-7, 0.0})
      {
        SCOPED_TRACE(std::format("{} atoms, one {} out of the plane, the two places {} apart", atoms, lift, 2.0 * half));
        EXPECT_LT(concaveAreaOf(atoms, half, lift, std::nullopt), 0.03 * halfASphere);
      }
      // (the gap is less than the two places are apart, so that the upper one is taken by the atom)
      const double closed = concaveAreaOf(atoms, 1.0e-3, lift, 1.0e-3);
      EXPECT_GT(closed, 0.9 * halfASphere);
      EXPECT_NEAR(concaveAreaOf(atoms, 2.0e-6, lift, 2.0e-6), closed, 0.02 * halfASphere) << atoms << " " << lift;
    }
  }
}
