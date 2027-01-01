#include <gtest/gtest.h>

import std;

import int3;
import double3;
import unit_cell;
import randomnumbers;
import brute_force_structure;
import brute_force_voxels;
import brute_force_diameters;

// The widest way through a crystal, and what is read off the piece of the void it belongs to.
//
// The crystal is a stack of layers of spheres on a square lattice, wide enough to touch along the sides of
// the squares. Each square of four is a window, the stack of windows over one another is a tube along z, and
// between the layers the tubes see each other only through narrower windows across. So at the width of its
// windows a tube is a channel that runs one way, and only at a lower width does the void run every way.

namespace
{

constexpr double sphereRadius = 4.5;
constexpr double capRadius = 2.2;

// `across` tubes along x and along y. The tubes listed in `capped` have a sphere in one of their windows,
// which seals them: a tube with a window shut is a pocket, from that window to its next image.
BruteForceStructure tubes(std::int32_t across, const std::vector<int3> &capped)
{
  double side = 8.0 * static_cast<double>(across);
  std::vector<double3> positions;
  std::vector<double> radii;
  for (std::int32_t a = 0; a < across; ++a)
  {
    for (std::int32_t b = 0; b < across; ++b)
    {
      for (double z : {3.0, 9.0})
      {
        positions.push_back(double3(4.0 + 8.0 * a, 4.0 + 8.0 * b, z));
        radii.push_back(sphereRadius);
      }
    }
  }
  for (const int3 &tube : capped)
  {
    positions.push_back(double3(8.0 * tube.x, 8.0 * tube.y, 3.0));
    radii.push_back(capRadius);
  }
  return BruteForceStructure::create("tubes", UnitCell(side, side, 12.0), positions, radii);
}

BruteForceDiameters diametersOf(const BruteForceStructure &structure)
{
  BruteForceVoxels voxels = BruteForceVoxels::build(structure, 0.5);
  return BruteForceDiameters::compute(structure, voxels);
}

// The room at the centre of a tube, between two layers: the centre of a cube of eight spheres.
const double tubeRoom = std::sqrt(41.0) - sphereRadius;
// A window as the grid sees it: the voxel centres sit a quarter spacing off the tube's axis.
const double gridWindow = std::sqrt(3.75 * 3.75 + 3.75 * 3.75 + 0.25 * 0.25) - sphereRadius;

}  // namespace


TEST(brute_force_diameters, a_channel_that_runs_one_way_at_its_bottleneck_is_reported_as_running_one_way)
{
  BruteForceDiameters diameters = diametersOf(tubes(2, {}));

  ASSERT_TRUE(diameters.percolates);
  EXPECT_EQ(diameters.dimensionality, 1uz);
  EXPECT_NEAR(diameters.freeSphereDiameter, 2.0 * gridWindow, 1.0e-5);
  EXPECT_NEAR(diameters.includedSphereDiameter, 2.0 * tubeRoom, 1.0e-6);
  EXPECT_NEAR(diameters.includedAlongFreePathDiameter, 2.0 * tubeRoom, 1.0e-6);
}


TEST(brute_force_diameters, a_pocket_as_wide_at_one_point_as_the_bottleneck_is_not_where_the_path_goes)
{
  // Fifteen tubes sealed, one open. Each sealed tube keeps a window exactly as wide as the open tube's, and
  // which of all those tied hops sorts last is nobody's choice; Dif is to come from the open tube whichever
  // it is. Which tube is the open one changes the order the hops are generated in, and with it the order
  // the ties come out in.
  for (std::int32_t open = 0; open < 4; ++open)
  {
    std::vector<int3> capped;
    for (std::int32_t a = 0; a < 4; ++a)
    {
      for (std::int32_t b = 0; b < 4; ++b)
      {
        if (!(a == open && b == open)) capped.push_back(int3(a, b, 0));
      }
    }

    BruteForceDiameters diameters = diametersOf(tubes(4, capped));

    ASSERT_TRUE(diameters.percolates) << "open tube " << open;
    EXPECT_EQ(diameters.dimensionality, 1uz) << "open tube " << open;
    EXPECT_NEAR(diameters.freeSphereDiameter, 2.0 * gridWindow, 1.0e-5) << "open tube " << open;
    EXPECT_NEAR(diameters.includedAlongFreePathDiameter, 2.0 * tubeRoom, 1.0e-6) << "open tube " << open;
  }
}


TEST(brute_force_diameters, the_guaranteed_width_allows_for_the_longest_hop_between_slanted_voxels)
{
  // One atom in a hexagonal cell, so the void runs away every way. The guaranteed width is the width less half
  // the longest hop, and the hops are the thirteen steps to neighbouring voxels, the longest of which runs
  // along a voxel's long diagonal: on a cell with an obtuse angle that is longer than the voxel's edges in
  // quadrature, and longer again than the widths across it.
  const double right = 0.5 * std::numbers::pi;
  UnitCell box(12.0, 12.0, 12.0, right, right, 2.0 * std::numbers::pi / 3.0);
  BruteForceStructure structure = BruteForceStructure::create("one atom", box, {double3(0.0, 0.0, 0.0)}, {2.0});
  BruteForceVoxels voxels = BruteForceVoxels::build(structure, 0.5);
  BruteForceDiameters diameters = BruteForceDiameters::compute(structure, voxels);

  ASSERT_TRUE(diameters.percolates);

  const std::array<int3, 13> steps{int3(1, 0, 0),  int3(0, 1, 0),  int3(0, 0, 1),   int3(1, 1, 0),   int3(1, -1, 0),
                                   int3(1, 0, 1),  int3(1, 0, -1), int3(0, 1, 1),   int3(0, 1, -1),  int3(1, 1, 1),
                                   int3(1, 1, -1), int3(1, -1, 1), int3(1, -1, -1)};
  double longestHop = 0.0;
  for (const int3 &step : steps)
  {
    double3 hop = box.cell * double3(static_cast<double>(step.x) / static_cast<double>(voxels.counts.x),
                                     static_cast<double>(step.y) / static_cast<double>(voxels.counts.y),
                                     static_cast<double>(step.z) / static_cast<double>(voxels.counts.z));
    longestHop = std::max(longestHop, hop.length());
  }
  EXPECT_NEAR(diameters.guaranteedFreeSphereDiameter, diameters.freeSphereDiameter - longestHop, 1.0e-9);
}


// Two tubes that never meet at the width of their windows, the same windows in both, and in one of them a small
// sphere at the middle of the room. Whichever tube that is, the other still has the whole room, and it is reachable
// at the bottleneck's width, so that is Dif. Which tube's loop the sort put first must not decide it.
TEST(brute_force_diameters, the_room_of_either_tube_tied_at_the_bottleneck_is_on_the_path)
{
  for (const int3 &smaller : {int3(0, 0, 0), int3(1, 1, 0)})
  {
    double side = 16.0;
    std::vector<double3> positions;
    std::vector<double> radii;
    for (std::int32_t a = 0; a < 2; ++a)
    {
      for (std::int32_t b = 0; b < 2; ++b)
      {
        for (double z : {3.0, 9.0})
        {
          positions.push_back(double3(4.0 + 8.0 * a, 4.0 + 8.0 * b, z));
          radii.push_back(sphereRadius);
        }
      }
    }
    // Only one tube of each pair round the lattice is left whole.
    for (const int3 &filled : {smaller, int3(smaller.x, 1 - smaller.y, 0), int3(1 - smaller.x, smaller.y, 0)})
    {
      // A tube has two rooms to a period, between the layers on either side.
      for (double z : {0.0, 6.0})
      {
        positions.push_back(double3(8.0 * filled.x, 8.0 * filled.y, z));
        radii.push_back(0.05);
      }
    }
    BruteForceStructure structure = BruteForceStructure::create("tubes", UnitCell(side, side, 12.0), positions, radii);
    BruteForceDiameters diameters = diametersOf(structure);

    ASSERT_TRUE(diameters.percolates);
    EXPECT_EQ(diameters.dimensionality, 1uz);
    EXPECT_NEAR(diameters.freeSphereDiameter, 2.0 * gridWindow, 1.0e-5);
    EXPECT_NEAR(diameters.includedAlongFreePathDiameter, 2.0 * tubeRoom, 1.0e-6) << "smaller from " << smaller.x;
  }
}

// One piece that runs one way and one that runs two, tied at the same width. The widest path can run two ways, and
// that is what is reported, wherever the sort puts them. Nor do two pieces add up: see the two straws below.
TEST(brute_force_diameters, the_dimensionality_at_a_tie_is_that_of_the_piece_that_runs_most_ways)
{
  BruteForceStructure structure = tubes(2, {});
  BruteForceVoxels voxels = BruteForceVoxels::build(structure, 0.5);
  const float width = 1.0f;
  auto carve = [&](auto &&isOpen)
  {
    std::size_t open = 0;
    for (std::int32_t k = 0; k < voxels.counts.z; ++k)
      for (std::int32_t j = 0; j < voxels.counts.y; ++j)
        for (std::int32_t i = 0; i < voxels.counts.x; ++i)
        {
          std::size_t voxel = voxels.indexOf(i, j, k);
          const bool keep = isOpen(i, j, k);
          voxels.regionOf[voxel] = keep ? 0 : -1;
          voxels.clearance[voxel] = keep ? width : 0.0f;
          if (keep) ++open;
        }
    voxels.numberOfVoidVoxels = open;
  };

  // Hops are met from the bottom of the grid up, so a straw along x low down closes before a sheet higher up, and a
  // sheet low down before a straw above it. Both ways round the answer is the sheet's.
  carve([&](std::int32_t i, std::int32_t j, std::int32_t k) { return (j == 2 && k == 2) || (k == 20 && (i == 8 || j == 8)); });
  EXPECT_EQ(BruteForceDiameters::compute(structure, voxels).dimensionality, 2uz);

  carve([&](std::int32_t i, std::int32_t j, std::int32_t k) { return (j == 26 && k == 26) || (k == 4 && (i == 8 || j == 8)); });
  EXPECT_EQ(BruteForceDiameters::compute(structure, voxels).dimensionality, 2uz);

  // Two straws along different directions that never touch run one way each.
  carve([&](std::int32_t i, std::int32_t j, std::int32_t k) { return (i == 2 && j == 2) || (j == 16 && k == 12); });
  EXPECT_EQ(BruteForceDiameters::compute(structure, voxels).dimensionality, 1uz);
}


// The roomiest place along the widest way through is found by walking uphill from the roomiest few voxels of
// that part of the void, as the roomiest place anywhere is from the roomiest few of all of it. The room at the
// middle of a voxel is short of the room at the peak beside it by as much as the peak is off the middle, so
// which cavity has the roomiest voxel is settled by where the grid fell and not by which is the larger, wherever
// two are within a voxel of each other in size. Walked from the one roomiest voxel alone, the roomiest place on
// the path came out smaller than the largest sphere of the crystal in crystals where that sphere is on the path:
// by a quarter of an Ångström in the last of these.
TEST(brute_force_diameters, the_roomiest_place_on_the_path_is_walked_to_from_more_than_one_voxel)
{
  // Atoms of several sizes scattered in a cell, on a grid coarse enough for neighbouring cavities to be told
  // apart wrongly by their voxels. In each the largest cavity is on the widest way through.
  struct Case
  {
    std::size_t seed;
    double fromOneVoxel;  // what the walk from the roomiest voxel alone came to, as a diameter
  };
  for (const Case &entry : {Case{23, 6.311101}, Case{38, 6.331454}, Case{44, 6.417676}})
  {
    RandomNumber random{std::optional<std::size_t>(entry.seed)};
    const UnitCell cell(11.0, 12.0, 13.0);
    std::vector<double3> positions;
    std::vector<double> radii;
    for (std::size_t i = 0; i < 26; ++i)
    {
      positions.push_back(cell.cell * double3(random.uniform(), random.uniform(), random.uniform()));
      radii.push_back(0.9 + 0.9 * random.uniform());
    }
    BruteForceStructure structure = BruteForceStructure::create("scattered", cell, positions, radii);
    BruteForceVoxels voxels = BruteForceVoxels::build(structure, 0.4);
    const BruteForceDiameters diameters = BruteForceDiameters::compute(structure, voxels);

    ASSERT_TRUE(diameters.percolates) << "seed " << entry.seed;
    EXPECT_NEAR(diameters.includedAlongFreePathDiameter, diameters.includedSphereDiameter, 1.0e-9)
        << "seed " << entry.seed;
    EXPECT_GT(diameters.includedAlongFreePathDiameter, entry.fromOneVoxel + 0.05) << "seed " << entry.seed;

    // And it is where it is said to be: the room there is half the diameter.
    EXPECT_NEAR(2.0 * structure.clearance(diameters.includedAlongFreePathCentre),
                diameters.includedAlongFreePathDiameter, 1.0e-9)
        << "seed " << entry.seed;
  }
}


// A shut cell with a wall thinner than the diagonal of a voxel. The wall x = y runs through the voxels of the
// diagonal, and the ones on either side of such a voxel are both clear of it: the line between them goes through the
// wall. With the walls y = 0.25 and z = 0.25 it shuts one cage to a unit cell, so what lies on the other side is the
// image of the same cage. Taken for as wide as the room at its ends, that step made the cage run through the crystal.
TEST(brute_force_diameters, a_diagonal_step_does_not_cut_through_a_thin_wall)
{
  constexpr double side = 4.0;
  constexpr double wall = 0.34;  // the voxels are 0.5 apart: 0.354 from the plane of a diagonal to the next voxel
  std::vector<double3> positions;
  for (std::size_t height = 0; height < 10; ++height)
  {
    for (std::size_t along = 0; along < 14; ++along)
    {
      const double t = side * static_cast<double>(along) / 14.0;
      positions.push_back(double3(t, t, 0.4 * static_cast<double>(height)));
    }
    for (std::size_t along = 0; along < 10; ++along)
    {
      positions.push_back(double3(0.4 * static_cast<double>(along), 0.4 * static_cast<double>(height), 0.25));
      positions.push_back(double3(0.4 * static_cast<double>(along), 0.25, 0.4 * static_cast<double>(height)));
    }
  }
  const std::vector<double> radii(positions.size(), wall);
  const BruteForceStructure structure =
      BruteForceStructure::create("shut cell", UnitCell(side, side, side), positions, radii);
  const BruteForceVoxels voxels = BruteForceVoxels::build(structure, 0.5);
  ASSERT_EQ(voxels.counts.x, 8);

  // the two voxels beside a voxel of the wall are void, and what lies between them is not
  const double3 before(0.75, 1.25, 2.25), after(1.25, 0.75, 2.25);
  ASSERT_GT(structure.segmentClearance(before, double3(0.0, 0.0, 0.0)), 0.0);
  ASSERT_GT(structure.segmentClearance(after, double3(0.0, 0.0, 0.0)), 0.0);
  ASSERT_LT(structure.segmentClearance(before, after - before), 0.0);

  const BruteForceDiameters diameters = BruteForceDiameters::compute(structure, voxels);
  EXPECT_FALSE(diameters.percolates);
  EXPECT_EQ(diameters.dimensionality, 0uz);
  EXPECT_EQ(diameters.freeSphereDiameter, 0.0);
}


// A shut cage with walls thinner than a voxel: three sheets of small atoms, each midway between two planes of voxel
// centres, so that the voxels on either side of a sheet both have room and the step between them, a step between
// face neighbours, goes through the sheet. Such a step was taken with nothing asked about the line between its
// ends, by the flood of the voxels and by the widest way through alike, and the cage ran through the crystal by way
// of its own images.
TEST(brute_force_diameters, a_step_between_face_neighbours_does_not_cut_through_a_thin_wall)
{
  constexpr double side = 4.0;
  constexpr double wall = 0.15;  // the atoms of a sheet are 0.2 apart: 0.141 from the middle of four to each
  std::vector<double3> positions;
  for (std::size_t a = 0; a < 20; ++a)
  {
    for (std::size_t b = 0; b < 20; ++b)
    {
      const double u = 0.2 * static_cast<double>(a);
      const double v = 0.2 * static_cast<double>(b);
      positions.push_back(double3(2.0, u, v));
      positions.push_back(double3(u, 2.0, v));
      positions.push_back(double3(u, v, 2.0));
    }
  }
  const std::vector<double> radii(positions.size(), wall);
  const BruteForceStructure structure =
      BruteForceStructure::create("thin walls", UnitCell(side, side, side), positions, radii);
  const BruteForceVoxels voxels = BruteForceVoxels::build(structure, 1.0);
  ASSERT_EQ(voxels.counts.x, 4);

  // the two voxels beside a sheet are void, and what lies between them is not
  const double3 before(1.5, 0.5, 0.5), after(2.5, 0.5, 0.5);
  ASSERT_GT(structure.clearance(before), 0.3);
  ASSERT_GT(structure.clearance(after), 0.3);
  ASSERT_LT(structure.segmentClearance(before, after - before), 0.0);

  // one cage to the cell, every voxel of it void, and no way out of it
  EXPECT_EQ(voxels.numberOfVoidVoxels, 64uz);
  ASSERT_EQ(voxels.regions.size(), 1uz);
  EXPECT_FALSE(voxels.regions.front().percolates);
  EXPECT_EQ(voxels.numberOfChannels, 0uz);
  EXPECT_EQ(voxels.numberOfPockets, 1uz);

  const BruteForceDiameters diameters = BruteForceDiameters::compute(structure, voxels);
  EXPECT_FALSE(diameters.percolates);
  EXPECT_EQ(diameters.dimensionality, 0uz);
  EXPECT_EQ(diameters.freeSphereDiameter, 0.0);
}


// The same shut cage with a hole in one of its sheets, half a voxel away from every line between face neighbours:
// those lines all meet the sheet, so the flood crosses it nowhere, and the way through is along the diagonal from a
// voxel on one side to one on the other. Lines between voxels of different pieces, or of a piece and its own image,
// are tried from the voxels against a wall, and a voxel was against a wall where one of its six neighbours has no
// room. Beside a sheet that stands between two planes of voxel centres every neighbour has room: no voxel was
// against it, no line was tried, and the cage stayed shut. A step the flood did not take is a wall as well.
TEST(brute_force_diameters, a_hole_in_a_thin_wall_between_face_neighbours_is_found_along_a_diagonal)
{
  constexpr double side = 4.0;
  constexpr double wall = 0.15;
  std::vector<double3> positions;
  for (std::size_t a = 0; a < 20; ++a)
  {
    for (std::size_t b = 0; b < 20; ++b)
    {
      const double u = 0.2 * static_cast<double>(a);
      const double v = 0.2 * static_cast<double>(b);
      // (the hole: the nine atoms of the sheet across x about y = z = 1, midway between four lines of the grid)
      if (!(a >= 4 && a <= 6 && b >= 4 && b <= 6)) positions.push_back(double3(2.0, u, v));
      positions.push_back(double3(u, 2.0, v));
      positions.push_back(double3(u, v, 2.0));
    }
  }
  const std::vector<double> radii(positions.size(), wall);
  const BruteForceStructure structure =
      BruteForceStructure::create("thin walls, one hole", UnitCell(side, side, side), positions, radii);
  const BruteForceVoxels voxels = BruteForceVoxels::build(structure, 1.0);
  ASSERT_EQ(voxels.counts.x, 4);
  ASSERT_EQ(voxels.numberOfVoidVoxels, 64uz);

  // every line between face neighbours across the sheet meets it, the four round the hole as well, and the
  // diagonal through the hole does not
  for (double y : {0.5, 1.5})
  {
    for (double z : {0.5, 1.5})
    {
      ASSERT_LT(structure.segmentClearance(double3(1.5, y, z), double3(1.0, 0.0, 0.0)), 0.0);
    }
  }
  ASSERT_GT(structure.segmentClearance(double3(1.5, 0.5, 0.5), double3(1.0, 1.0, 1.0)), 0.1);

  // one cage to the cell, which runs on into its own image through the hole: a channel along x
  EXPECT_GT(voxels.necksTried, 0uz);
  EXPECT_GT(voxels.necksProved, 0uz);
  ASSERT_EQ(voxels.regions.size(), 1uz);
  EXPECT_TRUE(voxels.regions.front().percolates);
  EXPECT_EQ(voxels.numberOfChannels, 1uz);
  EXPECT_EQ(voxels.numberOfPockets, 0uz);
}

// Spheres of radius 5 on a lattice of 6 x 6 x 8 Å: the cage about the centre of the cell, 0.83 Å in radius, meets its
// image along x and along y in one point, at a distance of sqrt(3^2 + 4^2) from the spheres on either side. No sphere
// passes there, and the cage is shut. The pass joined it to its image at a width of zero, and gave a crystal that
// percolates with a Df of zero and the diameter of the cage for Dif. Slightly smaller spheres leave a way through.
TEST(brute_force_diameters, a_cage_that_touches_its_image_in_a_point_does_not_percolate)
{
  const double cage = std::sqrt(34.0);
  for (const double radius : {5.0, 4.99})
  {
    const BruteForceStructure structure =
        BruteForceStructure::create("touching", UnitCell(6.0, 6.0, 8.0), {double3(0.0, 0.0, 0.0)}, {radius});
    // (an odd number of voxels along x and z, for a line between voxel centres through the point of contact)
    const BruteForceVoxels voxels = BruteForceVoxels::build(structure, 8.0 / 9.0);
    ASSERT_EQ(voxels.counts.x, 7);
    ASSERT_EQ(voxels.counts.z, 9);
    ASSERT_EQ(structure.segmentClearance(double3(3.0, -0.5, 4.0), double3(0.0, 1.0, 0.0)), 5.0 - radius);

    const BruteForceDiameters diameters = BruteForceDiameters::compute(structure, voxels);
    EXPECT_NEAR(diameters.includedSphereDiameter, 2.0 * (cage - radius), 1.0e-6);
    const bool open = radius < 5.0;
    EXPECT_EQ(diameters.percolates, open) << radius;
    EXPECT_EQ(diameters.dimensionality, open ? 2uz : 0uz) << radius;
    EXPECT_NEAR(diameters.freeSphereDiameter, 2.0 * (5.0 - radius), 1.0e-6) << radius;
    EXPECT_NEAR(diameters.includedAlongFreePathDiameter, open ? 2.0 * (cage - radius) : 0.0, 1.0e-6) << radius;
  }
}
