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
