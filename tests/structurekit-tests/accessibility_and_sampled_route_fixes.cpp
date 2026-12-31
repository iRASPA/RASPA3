#include <gtest/gtest.h>

import std;

import int3;
import double3;
import double3x3;
import unit_cell;
import randomnumbers;
import crystal;
import pair_interactions;
import voronoi_network;
import pore_accessibility;
import channel_analysis;
import sampled_structure;
import sampled_roadmap;
import mc_pore_volume;
import mc_backend;
import voronoi_accessible_volume;
import voronoi_surface_area;
import exact_surface_patches;
import exact_union_volume;
import exact_void_split;
import exact_pore_size_distribution;
import voronoi_pore_size_distribution;
import apollonius_pore_size_distribution;
import brute_force_structure;
import brute_force_voxels;
import brute_force_pore_spikes;

// The classifier of sample points and three of the routes that lean on it or stand beside it: the atoms of a
// network that was handed in with positions outside the home cell, the sampled volume and area where no node of
// the network has room for the probe, the route the pore-size drivers take for a floor below nought, and the
// spikes of two families of pores a little more than the merging distance apart.

namespace
{

// The image of each neighbour named, against the position the classifier keeps for the atom.
void expectTheImagesToBeOfTheAtomsKept(const PoreAccessibility& accessibility, const double3& point,
                                       const std::vector<NeighbourImage>& neighbours)
{
  for (const NeighbourImage& neighbour : neighbours)
  {
    const double3 centre = accessibility.atomPositions[neighbour.index] +
                           accessibility.unitCell.cell * double3(static_cast<double>(neighbour.image.x),
                                                                 static_cast<double>(neighbour.image.y),
                                                                 static_cast<double>(neighbour.image.z));
    EXPECT_LT((centre - point - neighbour.delta).length(), 1.0e-9)
        << "atom " << neighbour.index << " image " << neighbour.image.x << " " << neighbour.image.y << " "
        << neighbour.image.z;
  }
}

}  // namespace

// A cell list has bins for the things that are in it and not for the length of the cell. A needle of a cell, long along
// one axis and thinner than a bin along the two others, had a bin for every few hundredths of an Ångström of it, and a
// cell longer than that more of them than an integer counts. The counts of an ordinary cell are what they were.
TEST(accessibility_and_sampled_route_fixes, a_needle_of_a_cell_has_no_more_bins_than_atoms)
{
  const auto total = [](const int3& counts)
  { return static_cast<std::size_t>(counts.x) * static_cast<std::size_t>(counts.y) * static_cast<std::size_t>(counts.z); };

  // (a bin of the width that holds four atoms on average, as the lists take it)
  for (const double3 lengths : {double3(1.0e9, 1.0e-2, 1.0e-2), double3(1.0e-4, 1.0e11, 1.0e-4),
                                double3(1.0e6, 1.0e6, 1.0e-6), double3(3000.0, 3.0, 3.0)})
  {
    const UnitCell needle(lengths.x, lengths.y, lengths.z);
    for (const std::size_t atoms : {1uz, 4uz, 100uz})
    {
      const double width = std::cbrt(needle.volume / std::max(1.0, static_cast<double>(atoms) / 4.0));
      const int3 counts = needle.binCounts(width, atoms);
      EXPECT_LE(total(counts), atoms) << lengths.x << " " << lengths.y << " " << lengths.z;
      EXPECT_GE(std::min({counts.x, counts.y, counts.z}), 1);
    }
  }
  // nothing that can be counted by: one bin
  EXPECT_EQ(total(UnitCell(10.0, 10.0, 10.0).binCounts(0.0, 100)), 1uz);

  const int3 ordinary = UnitCell(20.0, 30.0, 42.0).binCounts(5.0, 1000);
  EXPECT_EQ(ordinary.x, 4);
  EXPECT_EQ(ordinary.y, 6);
  EXPECT_EQ(ordinary.z, 8);

  // The place of a bin in the list is worked out in the type of the list: past 2^31 it was a negative number.
  const int3 many(1048576, 1048576, 4);
  EXPECT_EQ(UnitCell::binIndex(7, 5, 3, many), (3uz * 1048576uz + 5uz) * 1048576uz + 7uz);

  // The two lists that were without a limit, over a cell that a search still gets across: the answers are those of
  // the distances to the atoms.
  const UnitCell box(3000.0, 3.0, 3.0);
  const std::vector<double3> fractional{double3(0.1, 0.5, 0.5), double3(0.4, 0.5, 0.5)};
  VoronoiNetwork network;
  network.unitCell = box;
  network.atomPositionsFractional = fractional;
  network.atomRadii = {1.0, 1.0};
  network.atomNodeVectors.assign(2, {});
  const PoreAccessibility accessibility =
      PoreAccessibility::createFromNetwork(std::move(network), PoreAccessibility::Metric::Clearance);
  EXPECT_LE(total(accessibility.gridSize), 2uz);
  EXPECT_EQ(accessibility.bins.size(), total(accessibility.gridSize));
  EXPECT_NEAR(accessibility.clearance(double3(310.0, 1.5, 1.5)), 9.0, 1.0e-9);

  SampledStructure structure;
  structure.name = "needle";
  structure.unitCell = box;
  structure.positions = {box.cell * fractional[0], box.cell * fractional[1]};
  structure.radii = {1.0, 1.0};
  // (as seen by the second atom, whose own sphere is passed over)
  EXPECT_TRUE(structure.overlaps(double3(300.5, 1.5, 1.5), 1));
  EXPECT_FALSE(structure.overlaps(double3(310.0, 1.5, 1.5), 1));
  EXPECT_LE(total(structure.neighborGrid.gridSize), 2uz);
}

// The lift a point of a pocket is in, in a sheared cell: a = (5, 0, 0), b = (145, 5, 0), c = (0, 0, 5). A node made of
// several vertices stands a little off the copy that decides the point, here 0.09 Å along y, a tenth of an Ångström
// being what vertices are gathered over. In fractions of the cell that is (-0.522, 0.018, 0): rounded one by one they
// gave the vector -a, and the piece of the pocket was put a cell vector away from the rest.
TEST(accessibility_and_sampled_route_fixes, a_small_way_off_a_node_is_no_lattice_vector_in_a_sheared_cell)
{
  const UnitCell sheared(double3x3(double3(5.0, 0.0, 0.0), double3(145.0, 5.0, 0.0), double3(0.0, 0.0, 5.0)));
  const double3 centre(2.5, 2.5, 2.5);
  const double3 beside(1.3, 1.2, 1.1);
  const auto pocketAbout = [&](const double3& offTheNode)
  {
    // One atom in the corner of the cell and one node in the middle, which is a pocket: no edge leaves it. The atom
    // sees the vertex the node was made of 'offTheNode' away from where the node stands.
    VoronoiNetwork network;
    network.unitCell = sheared;
    network.atomPositionsFractional = {double3::fract(sheared.inverseCell * double3(0.0, 0.0, 0.0))};
    network.atomRadii = {1.0};
    network.nodes = {VoronoiNode{.position = centre,
                                 .fractional = double3::fract(sheared.inverseCell * centre),
                                 .radius = 3.0,
                                 .maximalRadius = 3.0,
                                 .maximalPosition = centre,
                                 .atomIndices = {0}}};
    network.atomNodeVectors = {{{0uz, centre + offTheNode}}};
    return PoreAccessibility::createFromNetwork(std::move(network), PoreAccessibility::Metric::Clearance);
  };

  // the way of 0.09 Å is more than half of the first cell vector in the fractions of it
  ASSERT_GT(std::abs((sheared.inverseCell * double3(0.0, 0.09, 0.0)).x), 0.5);
  std::optional<int3> atTheNode;
  for (const double3 offTheNode : {double3(0.0, 0.0, 0.0), double3(0.0, 0.09, 0.0), double3(0.0, -0.09, 0.0)})
  {
    SCOPED_TRACE(offTheNode.y);
    PoreAccessibility accessibility = pocketAbout(offTheNode);
    ASSERT_EQ(accessibility.channels.pores.size(), 1uz);
    ASSERT_FALSE(accessibility.channels.pores.front().isChannel);
    // (without the free ball of the node the point is decided by what its nearest atom sees)
    accessibility.nodeClearance.assign(1, 0.0);
    accessibility.nodeBinMaximumClearance.assign(accessibility.nodeBinMaximumClearance.size(), 0.0);
    accessibility.maximumNodeClearance = 0.0;
    const PointClassification here = accessibility.classify(beside);
    ASSERT_EQ(here.poreId, 0);
    if (!atTheNode) atTheNode = here.latticeOffset;
    // the point is next to the node as it stands in the home cell: no cell vector is between them
    EXPECT_EQ(here.latticeOffset, *atTheNode);
    EXPECT_EQ(here.latticeOffset, int3(0, 0, 0));
    // and the copies of the point in other cells answer with those cells
    for (const int3 cells : {int3(0, 0, 0), int3(1, 0, 0), int3(-2, 1, 0)})
    {
      const double3 shift = sheared.cell * double3(static_cast<double>(cells.x), static_cast<double>(cells.y),
                                                   static_cast<double>(cells.z));
      const PointClassification classification = accessibility.classify(beside + shift);
      ASSERT_EQ(classification.poreId, 0);
      EXPECT_EQ(classification.latticeOffset, -cells);
    }
  }
}

// Two atoms in a cell of ten Ångström: one of radius one that the network has two cells below the home cell, at
// the fraction -1.3, and a small one at 0.65. The copy of the first in the home cell is at 7 Å, and a point
// there is at its centre. Two atoms have one bin between them, and the walk over the shells of bins looks one cell
// around before the small atom, half an Ångström off, ends it: the first atom was kept where the network had it,
// 20 Å away and in none of the copies looked at, and the point was 0.4 Å clear of everything.
TEST(accessibility_and_sampled_route_fixes, an_atom_given_outside_the_home_cell_is_found_from_the_points_by_its_copy)
{
  VoronoiNetwork network;
  network.unitCell = UnitCell(10.0, 10.0, 10.0);
  network.atomPositionsFractional = {double3(-1.3, 0.0, 0.0), double3(0.65, 0.0, 0.0)};
  network.atomRadii = {1.0, 0.1};
  network.atomNodeVectors.assign(2, {});
  const PoreAccessibility accessibility =
      PoreAccessibility::createFromNetwork(network, PoreAccessibility::Metric::Power, 0.0);

  // kept in the home cell, as the nodes are
  ASSERT_EQ(accessibility.atomPositions.size(), 2uz);
  EXPECT_NEAR(accessibility.atomPositions[0].x, 7.0, 1.0e-12);
  EXPECT_NEAR(accessibility.atomPositions[1].x, 6.5, 1.0e-12);

  const double3 point(7.0, 0.0, 0.0);
  EXPECT_NEAR(accessibility.clearance(point), -1.0, 1.0e-12);
  EXPECT_TRUE(accessibility.overlapsAtom(point, 2));
  EXPECT_TRUE(accessibility.classify(point).inside);

  const std::vector<NeighbourImage> neighbours = accessibility.neighbourAtomImages(point, 1.5);
  EXPECT_TRUE(std::ranges::any_of(neighbours, [](const NeighbourImage& neighbour)
                                  { return neighbour.index == 0 && neighbour.delta.length() < 1.0e-12; }));
  expectTheImagesToBeOfTheAtomsKept(accessibility, point, neighbours);

  // and the same from the copy of the point in another cell
  const double3 elsewhere = point + double3(-30.0, 20.0, 10.0);
  EXPECT_NEAR(accessibility.clearance(elsewhere), -1.0, 1.0e-12);
  EXPECT_TRUE(accessibility.overlapsAtom(elsewhere, 2));
  expectTheImagesToBeOfTheAtomsKept(accessibility, elsewhere, accessibility.neighbourAtomImages(elsewhere, 1.5));
}

// The same of a structure with bins enough for an atom one cell out to be missed: sixty-four atoms, each moved by
// a lattice vector of its own in the network, answer every question as they do from the home cell.
TEST(accessibility_and_sampled_route_fixes, atoms_moved_by_lattice_vectors_answer_as_from_the_home_cell)
{
  const UnitCell box{12.0, 13.0, 14.0};
  RandomNumber random{std::optional<std::size_t>(11)};
  std::vector<double3> fractionalPositions;
  std::vector<double> radii;
  for (std::size_t i = 0; i < 64; ++i)
  {
    fractionalPositions.push_back(double3(random.uniform(), random.uniform(), random.uniform()));
    radii.push_back(random.uniform() < 0.5 ? 0.8 : 1.6);
  }
  const PoreAccessibility home = PoreAccessibility::create(box, fractionalPositions, radii, 0.3);
  ASSERT_GE(home.gridSize.x, 2);

  VoronoiNetwork moved = home.network;
  for (std::size_t i = 0; i < moved.atomPositionsFractional.size(); ++i)
  {
    const double3 shift(static_cast<double>(i % 3) - 1.0, static_cast<double>(i % 2), -static_cast<double>(i % 4 / 2));
    moved.atomPositionsFractional[i] = moved.atomPositionsFractional[i] + shift;
  }
  const PoreAccessibility shifted =
      PoreAccessibility::createFromNetwork(std::move(moved), PoreAccessibility::Metric::Power, 0.3);

  for (std::size_t i = 0; i < home.atomPositions.size(); ++i)
  {
    EXPECT_LT((shifted.atomPositions[i] - home.atomPositions[i]).length(), 1.0e-9) << "atom " << i;
  }

  std::size_t inside = 0;
  std::size_t inAPore = 0;
  for (std::size_t s = 0; s < 4000; ++s)
  {
    const double3 point = box.cell * double3(random.uniform(), random.uniform(), random.uniform());
    ASSERT_NEAR(shifted.clearance(point), home.clearance(point), 1.0e-9) << "point " << s;

    const PointClassification expected = home.classify(point);
    const PointClassification found = shifted.classify(point);
    ASSERT_EQ(found.inside, expected.inside) << "point " << s;
    ASSERT_EQ(found.resample, expected.resample) << "point " << s;
    ASSERT_EQ(found.accessible, expected.accessible) << "point " << s;
    ASSERT_EQ(found.poreId, expected.poreId) << "point " << s;
    if (expected.inside) ++inside;
    if (expected.poreId >= 0) ++inAPore;

    ASSERT_EQ(shifted.neighbourAtoms(point, 3.0).size(), home.neighbourAtoms(point, 3.0).size()) << "point " << s;
    const std::vector<NeighbourImage> neighbours = shifted.neighbourAtomImages(point, 3.0);
    ASSERT_EQ(neighbours.size(), home.neighbourAtomImages(point, 3.0).size()) << "point " << s;
    if (s < 200) expectTheImagesToBeOfTheAtomsKept(shifted, point, neighbours);
  }
  EXPECT_GT(inside, 500uz);
  EXPECT_GT(inAPore, 500uz);

  // on the spheres, where a sweep for area asks whether another atom buries the point
  std::size_t buried = 0;
  for (std::size_t atom = 0; atom < home.atomPositions.size(); ++atom)
  {
    for (std::size_t s = 0; s < 40; ++s)
    {
      const double3 point = home.atomPositions[atom] + home.atomRadii[atom] * random.randomVectorOnUnitSphere();
      const bool expected = home.overlapsAtom(point, atom);
      ASSERT_EQ(shifted.overlapsAtom(point, atom), expected) << "atom " << atom << " point " << s;
      if (expected) ++buried;
    }
  }
  EXPECT_GT(buried, 200uz);
}

namespace
{

// Atoms of a simple cubic lattice, eight cells of it, each moved a few thousandths of an Ångström so that no
// two vertices of the diagram coincide, and wide enough to close every window between the holes at the middle
// of each cube: the void is eight sealed pockets and nothing else.
struct SealedPockets
{
  UnitCell box{8.0, 8.0, 8.0};
  std::vector<double3> fractionalPositions;
  std::vector<double> radii;

  SealedPockets()
  {
    RandomNumber random{std::optional<std::size_t>(0)};
    for (int x = 0; x < 2; ++x)
    {
      for (int y = 0; y < 2; ++y)
      {
        for (int z = 0; z < 2; ++z)
        {
          fractionalPositions.push_back(double3((x + 0.25 + 0.001 * (random.uniform() - 0.5)) / 2.0,
                                                (y + 0.25 + 0.001 * (random.uniform() - 0.5)) / 2.0,
                                                (z + 0.25 + 0.001 * (random.uniform() - 0.5)) / 2.0));
          radii.push_back(2.9);
        }
      }
    }
  }
};

}  // namespace

// A network in which no node has room for the probe, over atoms that leave void: what a node that several
// vertices were gathered into comes to when one of them had no room, here made by taking the room from every
// node of a network that had it. The classifier leaves every point outside the atoms undecided, and the sampled
// routes took an undecided point for solid: no void and no area, where the measured routes, which take both from
// the atoms and not from the nodes, have the void of the pockets and their walls, all of it inaccessible.
TEST(accessibility_and_sampled_route_fixes, void_that_no_node_decides_is_sampled_as_void_that_cannot_be_reached)
{
  const SealedPockets lattice;
  const double cellVolume = lattice.box.volume;
  const PoreAccessibility decided =
      PoreAccessibility::create(lattice.box, lattice.fractionalPositions, lattice.radii, 0.0);

  VoronoiNetwork network = decided.network;
  for (VoronoiNode& node : network.nodes) node.radius = 0.0;
  const PoreAccessibility undecided =
      PoreAccessibility::createFromNetwork(std::move(network), PoreAccessibility::Metric::Power, 0.0);
  ASSERT_TRUE(std::ranges::all_of(undecided.channels.nodePoreId, [](std::int32_t pore) { return pore < 0; }));

  // the middle of a cube, half an Ångström clear of its eight atoms
  const double3 middle = lattice.box.cell * double3(0.375, 0.375, 0.375);
  ASSERT_GT(undecided.clearance(middle), 0.4);
  const PointClassification classification = undecided.classify(middle);
  ASSERT_FALSE(classification.inside);
  ASSERT_TRUE(classification.resample);

  // What the measured routes make of it: the void is the cell less the union of the atoms, and every surface
  // closes around void.
  const ExactVoidSplit split = exactVoidSplitByComponents(undecided, cellVolume, 1);
  const double measuredVoid = cellVolume - unionOfBallsVolume(undecided, 1);
  ASSERT_GT(measuredVoid, 0.01 * cellVolume);
  ASSERT_TRUE(split.reliable) << split.rejection;
  EXPECT_NEAR(split.voidVolume, measuredVoid, 1.0e-6 * cellVolume);
  EXPECT_NEAR(split.inaccessibleVolume, measuredVoid, 1.0e-6 * cellVolume);
  EXPECT_NEAR(split.accessibleVolume, 0.0, 1.0e-6 * cellVolume);

  const MeasuredPatches measuredArea = exactAccessibleSurfaceAreaByComponent(undecided, 1);
  ASSERT_GT(measuredArea.total(), 1.0);
  EXPECT_NEAR(measuredArea.inaccessible, measuredArea.total(), 1.0e-9 * measuredArea.total());

  // The sampled volume: some three thousand of the points land in the void, so its fraction is known to a
  // fiftieth of itself, and five times that is allowed.
  constexpr std::size_t samples = 100000;
  const VolumeSample volume = sampleAccessibleVolume(undecided, samples);
  const double voidFraction = measuredVoid / cellVolume;
  const double sigma = std::sqrt(voidFraction * (1.0 - voidFraction) / static_cast<double>(samples));
  EXPECT_EQ(volume.accessibleFraction, 0.0);
  EXPECT_NEAR(volume.inaccessibleFraction, voidFraction, 5.0 * sigma);

  // The sampled area, likewise, at a hundred points to the square Ångström.
  constexpr std::size_t density = 100;
  const SurfaceAreaSample area = sampleAccessibleSurfaceArea(undecided, density);
  const double exposedPoints = measuredArea.total() * static_cast<double>(density);
  EXPECT_EQ(area.accessible, 0.0);
  EXPECT_NEAR(area.inaccessible, measuredArea.total(), 5.0 * measuredArea.total() / std::sqrt(exposedPoints));

  // And nothing moves where the nodes do decide: the same structure with its nodes as they were.
  const VolumeSample volumeDecided = sampleAccessibleVolume(decided, samples);
  EXPECT_EQ(volumeDecided.accessibleFraction, 0.0);
  EXPECT_NEAR(volumeDecided.inaccessibleFraction, voidFraction, 5.0 * sigma);
}

namespace
{

// One atom to a cubic cell, wide enough to close the windows of the cell's faces and not the hole at its
// middle: sealed pockets and no channel. The probe is a point.
constexpr double edge = 6.0;
constexpr double atomRadius = 4.3;

PairInteractions atomAndPointProbe()
{
  PairInteractions interactions;
  interactions.numberOfTypes = 2;
  interactions.names = {"O", "point"};
  interactions.charges = {0.0, 0.0};
  interactions.parameters = {PairParameters{2.0 * atomRadius, 100.0, 0.0}, PairParameters{atomRadius, 100.0, 0.0},
                             PairParameters{atomRadius, 100.0, 0.0}, PairParameters{0.0, 0.0, 0.0}};
  return interactions;
}

Crystal sealedLattice(const std::string& name)
{
  Crystal framework;
  framework.name = name;
  framework.unitCell = UnitCell(edge, edge, edge);
  framework.mass = 16.0;
  framework.atoms.push_back(CrystalAtom{double3(0.0, 0.0, 0.0), 0.0, 0});
  framework.fractionalPositions.push_back(double3(0.0, 0.0, 0.0));
  return framework;
}

// The report a driver left behind, without the line of the time it took, and removed.
std::vector<std::string> takeReport(const std::string& name, const char* diagram, const char* kind)
{
  const std::string path = std::format("{}.{}.{}.txt", name, diagram, kind);
  std::vector<std::string> lines;
  {
    std::ifstream report(path);
    for (std::string line; std::getline(report, line);)
    {
      if (!line.starts_with("# Seconds:")) lines.push_back(line);
    }
  }
  std::error_code ignored;
  std::filesystem::remove(path, ignored);
  return lines;
}

// A floor below nought under a probe of no size is no floor short of the probe: the sweeps take it for nought,
// and the route is the one a floor of nought takes. It went by the hybrid, which sweeps the open network and
// strikes out everything where nothing runs through the crystal, and was reported as the whole void.
template <typename Driver>
void expectAFloorBelowNoughtToBeNoFloor(const char* diagram, bool peaksOnly)
{
  const char* kind = peaksOnly ? "psd-peaks" : "psd";
  constexpr double maximumDiameter = 3.0;
  constexpr std::size_t bins = 30;

  Driver withoutFloor;
  withoutFloor.run(atomAndPointProbe(), sealedLattice("floor_of_nought"), "point", maximumDiameter, bins, 1, 0.0,
                   peaksOnly);
  const std::vector<std::string> reportWithoutFloor = takeReport("floor_of_nought", diagram, kind);

  Driver belowNought;
  belowNought.run(atomAndPointProbe(), sealedLattice("floor_of_nought"), "point", maximumDiameter, bins, 1, -1.0,
                  peaksOnly);
  const std::vector<std::string> reportBelowNought = takeReport("floor_of_nought", diagram, kind);

  const PoreSizeDistributionCurve& expected = withoutFloor.curve;
  const PoreSizeDistributionCurve& found = belowNought.curve;

  // the pockets are there, and are the whole of the void
  ASSERT_GT(expected.voidVolume, 1.0);
  ASSERT_FALSE(hybridCurve(expected));

  EXPECT_FALSE(hybridCurve(found));
  EXPECT_EQ(found.probeRadius, 0.0);
  EXPECT_EQ(found.floorRadius, 0.0);
  EXPECT_DOUBLE_EQ(found.voidVolume, expected.voidVolume);
  EXPECT_DOUBLE_EQ(found.probeAccessibleVolume, expected.probeAccessibleVolume);
  EXPECT_DOUBLE_EQ(found.largestDiameter, expected.largestDiameter);
  EXPECT_DOUBLE_EQ(found.singularWeight, expected.singularWeight);
  ASSERT_EQ(found.spikes.size(), expected.spikes.size());
  ASSERT_FALSE(expected.spikes.empty());
  ASSERT_EQ(found.points.size(), expected.points.size());
  for (std::size_t i = 0; i < expected.points.size(); ++i)
  {
    EXPECT_DOUBLE_EQ(found.points[i].poreVolume, expected.points[i].poreVolume) << "row " << i;
    EXPECT_DOUBLE_EQ(found.points[i].cumulative, expected.points[i].cumulative) << "row " << i;
  }

  // and the report says of it what it says of a floor of nought
  ASSERT_FALSE(reportWithoutFloor.empty());
  EXPECT_EQ(reportBelowNought, reportWithoutFloor);
}

}  // namespace

TEST(accessibility_and_sampled_route_fixes, a_floor_below_nought_under_a_point_probe_is_none_to_the_radical_driver)
{
  expectAFloorBelowNoughtToBeNoFloor<VoronoiPoreSizeDistribution>("voronoi", false);
  expectAFloorBelowNoughtToBeNoFloor<VoronoiPoreSizeDistribution>("voronoi", true);
}

TEST(accessibility_and_sampled_route_fixes, a_floor_below_nought_under_a_point_probe_is_none_to_the_apollonius_driver)
{
  expectAFloorBelowNoughtToBeNoFloor<ApolloniusPoreSizeDistribution>("apollonius", false);
  expectAFloorBelowNoughtToBeNoFloor<ApolloniusPoreSizeDistribution>("apollonius", true);
}

namespace
{

// A solid block of atoms on a cubic lattice, overlapping enough to leave no room anywhere, with single atoms taken
// out. What is left where one was is a hole whose widest sphere is set by the radii of the six atoms around it,
// and the holes are nothing else's business: the void is the holes, and each has the ball of that sphere for
// the part of it whose pore size is the sphere's.
struct BlockWithHoles
{
  std::array<std::int32_t, 3> sites;
  double spacing;      // Å, between the sites: a multiple of the half Ångström of the voxels
  double solidRadius;  // Å

  std::map<std::array<std::int32_t, 3>, double> radiusAt{};
  std::set<std::array<std::int32_t, 3>> holes{};

  void hole(std::array<std::int32_t, 3> site, double room)
  {
    holes.insert(site);
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
      for (std::int32_t step : {-1, 1})
      {
        std::array<std::int32_t, 3> neighbour = site;
        neighbour[axis] = (neighbour[axis] + step + sites[axis]) % sites[axis];
        radiusAt[neighbour] = spacing - room;
      }
    }
  }

  BruteForceStructure structure() const
  {
    std::vector<double3> positions;
    std::vector<double> radii;
    for (std::int32_t k = 0; k < sites[2]; ++k)
    {
      for (std::int32_t j = 0; j < sites[1]; ++j)
      {
        for (std::int32_t i = 0; i < sites[0]; ++i)
        {
          const std::array<std::int32_t, 3> site{i, j, k};
          if (holes.contains(site)) continue;
          // a quarter of an Ångström off the lattice, which puts the middle of a voxel on every site
          positions.push_back(double3(spacing * i + 0.25, spacing * j + 0.25, spacing * k + 0.25));
          const auto found = radiusAt.find(site);
          radii.push_back(found == radiusAt.end() ? solidRadius : found->second);
        }
      }
    }
    return BruteForceStructure::create(
        "block", UnitCell(spacing * sites[0], spacing * sites[1], spacing * sites[2]), positions, radii);
  }
};

}  // namespace

// Two holes, with spheres 6.00012 Å and 6.00000 Å across. The diameters differ by more than the 1e-4 Å within
// which maximal spheres are one family, so they are two, each with the ball of its own hole for its void. A
// sphere of a family was looked for down to the whole of that distance below the family's radius, twice what
// parts the two in radius, so the wider family was held to have every point of the narrower hole as well: one
// spike of twice its weight, and none for the other.
TEST(accessibility_and_sampled_route_fixes, two_families_just_over_the_merging_distance_apart_each_keep_their_own_void)
{
  constexpr double wideRoom = 3.00006;
  constexpr double narrowRoom = 3.00000;
  BlockWithHoles block{{4, 4, 4}, 6.0, 5.4};
  block.hole({0, 0, 0}, wideRoom);
  block.hole({2, 2, 2}, narrowRoom);
  const BruteForceStructure structure = block.structure();
  const BruteForceVoxels voxels = BruteForceVoxels::build(structure, 0.5);

  const BruteForcePoreSpikes spikes = BruteForcePoreSpikes::compute(structure, voxels, 200000, 8);
  ASSERT_GE(spikes.families.size(), 2uz) << "the narrower hole has no family";
  const BruteForceSpikeFamily& wide = spikes.families[0];
  const BruteForceSpikeFamily& narrow = spikes.families[1];
  EXPECT_NEAR(wide.diameter, 2.0 * wideRoom, 1.0e-6);
  EXPECT_NEAR(narrow.diameter, 2.0 * narrowRoom, 1.0e-6);

  // Each holds the ball of its own hole, nothing wider fitting in either: some sixteen hundred points of the
  // draw apiece, so known to a fortieth, and the two balls differ by six parts in a hundred thousand.
  const double ball = 4.0 * std::numbers::pi / 3.0 * std::pow(narrowRoom, 3);
  EXPECT_NEAR(wide.weight * spikes.voidVolume, ball, 0.1 * ball);
  EXPECT_NEAR(narrow.weight * spikes.voidVolume, ball, 0.1 * ball);
  EXPECT_NEAR(wide.weight, narrow.weight, 5.0 * (wide.weightError + narrow.weightError));
}

// The same of two rooms that are not exact in single precision, 2.9 Å and a hundred-millionth more than the
// merging distance above it, with the middle of a voxel at the centre of each hole. The grid has the room there
// rounded to a float, a tenth of a millionth above what it is, and that was believed over the radius asked of
// the wider family, which lies between the two rooms.
TEST(accessibility_and_sampled_route_fixes, the_rounding_of_the_grid_does_not_give_a_family_the_void_of_the_one_below)
{
  constexpr double narrowRoom = 2.9;
  constexpr double wideRoom = narrowRoom + 5.0e-5 + 1.0e-8;
  ASSERT_GT(static_cast<double>(static_cast<float>(narrowRoom)), narrowRoom + 5.0e-8);

  BlockWithHoles block{{4, 4, 4}, 6.0, 5.4};
  block.hole({0, 0, 0}, wideRoom);
  block.hole({2, 2, 2}, narrowRoom);
  const BruteForceStructure structure = block.structure();
  const BruteForceVoxels voxels = BruteForceVoxels::build(structure, 0.5);

  const BruteForcePoreSpikes spikes = BruteForcePoreSpikes::compute(structure, voxels, 200000, 8);
  ASSERT_GE(spikes.families.size(), 2uz) << "the narrower hole has no family";
  EXPECT_NEAR(spikes.families[0].diameter, 2.0 * wideRoom, 1.0e-9);
  EXPECT_NEAR(spikes.families[1].diameter, 2.0 * narrowRoom, 1.0e-9);

  const double ball = 4.0 * std::numbers::pi / 3.0 * std::pow(narrowRoom, 3);
  EXPECT_NEAR(spikes.families[0].weight * spikes.voidVolume, ball, 0.1 * ball);
  EXPECT_NEAR(spikes.families[1].weight * spikes.voidVolume, ball, 0.1 * ball);
}

// The two families at the head of fourteen, and the widest alone asked for. There are then more families than
// are weighed in full without a first look, and the full draw is of the widest only: the family just below it
// is not in that draw, and the widest keeps clear of it all the same. What it holds is what it holds with every
// family drawn, to the point, the stream of points being the same.
TEST(accessibility_and_sampled_route_fixes, a_family_keeps_clear_of_the_one_below_when_that_one_is_left_out_of_the_draw)
{
  constexpr double wideRoom = 1.30006;
  constexpr double narrowRoom = 1.30000;
  BlockWithHoles block{{9, 9, 6}, 3.0, 2.7};
  block.hole({0, 0, 0}, wideRoom);
  block.hole({3, 0, 0}, narrowRoom);
  for (std::int32_t slot = 2; slot < 14; ++slot)
  {
    block.hole({3 * (slot % 3), 3 * ((slot / 3) % 3), 3 * (slot / 9)}, 1.27 - 0.02 * static_cast<double>(slot - 2));
  }
  const BruteForceStructure structure = block.structure();
  const BruteForceVoxels voxels = BruteForceVoxels::build(structure, 0.5);

  constexpr std::size_t points = 60000;
  const BruteForcePoreSpikes all = BruteForcePoreSpikes::compute(structure, voxels, points, 64);
  ASSERT_GE(all.numberOfFamilies, 14uz);
  ASSERT_GE(all.families.size(), 14uz);
  EXPECT_NEAR(all.families[0].diameter, 2.0 * wideRoom, 1.0e-6);
  EXPECT_NEAR(all.families[1].diameter, 2.0 * narrowRoom, 1.0e-6);
  // a hole each, of the same size to a part in twenty thousand, with some forty points of the draw apiece
  EXPECT_GT(all.families[1].weight, 0.5 * all.families[0].weight);
  EXPECT_GT(all.families[0].weight, 0.5 * all.families[1].weight);

  const BruteForcePoreSpikes widest = BruteForcePoreSpikes::compute(structure, voxels, points, 1);
  ASSERT_EQ(widest.numberOfFamilies, all.numberOfFamilies);
  ASSERT_EQ(widest.families.size(), 1uz);
  EXPECT_NEAR(widest.families[0].diameter, 2.0 * wideRoom, 1.0e-6);
  EXPECT_DOUBLE_EQ(widest.families[0].weight, all.families[0].weight);
}

// What the sample could not place is counted, and not what the fractions leave over: with every point settled the
// difference was some 1e-16 of the cell, on either side of nought.
TEST(accessibility_and_sampled_route_fixes, a_sample_that_is_settled_leaves_no_volume_over)
{
  const std::filesystem::path directory = std::filesystem::current_path() / "settled_pore_volume";
  std::filesystem::create_directories(directory);
  const std::filesystem::path before = std::filesystem::current_path();
  std::filesystem::current_path(directory);

  // one atom in a cell with room all round it
  SampledStructure structure;
  structure.name = "settled";
  structure.unitCell = UnitCell(12.0, 12.0, 12.0);
  structure.positions = {double3(6.0, 6.0, 6.0)};
  structure.radii = {3.0};
  std::size_t settled = 0;
  for (std::size_t samples = 500; samples < 520; ++samples)
  {
    MC_PoreVolume volume;
    volume.run(structure, SampledRoadmap::build(structure, samplingBackendCPU(), samples, 20));
    const std::size_t nodes = volume.roadmap.numberOfVolumeNodes();
    std::size_t left = 0;
    for (std::size_t node = 0; node < nodes; ++node)
      left += volume.roadmap.isReachable(node) || volume.roadmap.isShutIn(node) ? 0uz : 1uz;
    EXPECT_GE(volume.unsettledVolumeFraction, 0.0);
    EXPECT_NEAR(volume.unsettledVolumeFraction,
                volume.voidFraction * static_cast<double>(left) / static_cast<double>(nodes), 1.0e-15);
    if (left == 0)
    {
      ++settled;
      EXPECT_EQ(volume.unsettledVolumeFraction, 0.0) << samples;
    }
  }
  EXPECT_GT(settled, 0uz);

  std::filesystem::current_path(before);
  std::filesystem::remove_all(directory);
}
