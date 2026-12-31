#include <gtest/gtest.h>

import std;

import double3;
import unit_cell;
import randomnumbers;
import pore_accessibility;
import voronoi_network;
import voronoi_blocking_spheres;
import crystal;
import pair_interactions;
import apollonius_blocking_spheres;
import apollonius_accessible_volume;
import voronoi_accessible_volume;
import sampled_structure;
import sampling_backend;
import mc_backend;
import sampled_roadmap;
import mc_blocking_pockets;

// The sampled blocking spheres, and the allowances made for the sampling.
//
// A sphere may reach no nearer the channel than the nearest accessible sample, less how far that sample can
// stand off the channel's edge, which is the spacing of the accessible samples. The samples are thrown over the
// whole cell, so that spacing is set by the cell's volume and the number thrown, and not by how much of the
// cell turned out to be accessible.

namespace
{

struct Lattice
{
  UnitCell box{20.0, 20.0, 20.0};
  std::vector<double3> fractionalPositions;
  std::vector<double> radii;

  void add(const double3& cartesian, double radius)
  {
    this->fractionalPositions.push_back(double3::fract(this->box.inverseCell * cartesian));
    this->radii.push_back(radius);
  }
};

// A sealed cage of `count` spheres on a shell about `centre`, placed on the Fibonacci spiral.
std::vector<double3> fibonacciShell(const double3& centre, double shellRadius, std::size_t count)
{
  std::vector<double3> positions;
  const double golden = std::numbers::pi * (1.0 + std::sqrt(5.0));
  for (std::size_t i = 0; i < count; ++i)
  {
    double fraction = (static_cast<double>(i) + 0.5) / static_cast<double>(count);
    double cosinePolar = 1.0 - 2.0 * fraction;
    double sinePolar = std::sqrt(std::max(0.0, 1.0 - cosinePolar * cosinePolar));
    double azimuth = golden * (static_cast<double>(i) + 0.5);
    positions.push_back(centre + double3(shellRadius * sinePolar * std::cos(azimuth),
                                         shellRadius * sinePolar * std::sin(azimuth), shellRadius * cosinePolar));
  }
  return positions;
}

const double3 cageCentre(10.0, 10.0, 10.0);
constexpr double atomRadius = 1.8;
constexpr double probe = 0.5;

// A cage in the middle of the cell, with the void round it as the channel. With `filledBeyond` set, the
// corners of the cell farther than that from the cage's centre are packed solid, which takes away a good
// part of the channel but none of it anywhere near the cage.
Lattice cageInACell(std::optional<double> filledBeyond)
{
  Lattice lattice;
  for (const double3& position : fibonacciShell(cageCentre, 6.0, 128)) lattice.add(position, atomRadius);
  if (filledBeyond.has_value())
  {
    for (int i = 0; i < 10; ++i)
      for (int j = 0; j < 10; ++j)
        for (int k = 0; k < 10; ++k)
        {
          double3 position(2.0 * i, 2.0 * j, 2.0 * k);
          double3 delta = lattice.box.applyPeriodicBoundaryConditions(position - cageCentre);
          if (delta.length() >= filledBeyond.value()) lattice.add(position, atomRadius);
        }
  }
  return lattice;
}

std::vector<BlockingSphere> spheresOf(const Lattice& lattice, std::size_t samples)
{
  PoreAccessibility accessibility =
      PoreAccessibility::create(lattice.box, lattice.fractionalPositions, lattice.radii, probe);
  return computeBlockingSpheres(accessibility, samples);
}

// What the spheres of a simulation do to the positions of the probe in 'cageInACell': the share of those in the cage of
// which the whole ball of the probe is inside one sphere, and how far a sphere reaches into a ball in the channel.
struct Blocked
{
  double shareOfCage{0.0};
  double depthInChannel{-std::numeric_limits<double>::max()};
};

double largestRadius(const std::vector<BlockingSphere>& spheres)
{
  double radius = 0.0;
  for (const BlockingSphere& sphere : spheres) radius = std::max(radius, sphere.radius);
  return radius;
}

Blocked blockedBy(const Lattice& lattice, const std::vector<BlockingSphere>& spheres)
{
  RandomNumber random(3uz);
  std::size_t inCage = 0, held = 0, inChannel = 0;
  Blocked blocked;
  for (std::size_t i = 0; i < 100000; ++i)
  {
    const double3 position(20.0 * random.uniform(), 20.0 * random.uniform(), 20.0 * random.uniform());
    double clearance = std::numeric_limits<double>::max();
    for (std::size_t atom = 0; atom < lattice.radii.size(); ++atom)
    {
      const double3 delta = lattice.box.applyPeriodicBoundaryConditions(
          position - lattice.box.cell * lattice.fractionalPositions[atom]);
      clearance = std::min(clearance, delta.length() - lattice.radii[atom]);
    }
    if (clearance < probe) continue;

    double depth = -std::numeric_limits<double>::max();
    for (const BlockingSphere& sphere : spheres)
    {
      const double3 delta =
          lattice.box.applyPeriodicBoundaryConditions(position - lattice.box.cell * sphere.centerFractional);
      depth = std::max(depth, sphere.radius - delta.length());
    }
    if ((position - cageCentre).length() < 6.0)
    {
      ++inCage;
      if (depth >= probe - 1.0e-9) ++held;
    }
    else
    {
      ++inChannel;
      blocked.depthInChannel = std::max(blocked.depthInChannel, depth + probe);
    }
  }
  EXPECT_GT(inCage, 500uz);
  EXPECT_GT(inChannel, 500uz);
  blocked.shareOfCage = static_cast<double>(held) / static_cast<double>(std::max(inCage, 1uz));
  return blocked;
}

}  // namespace

// A simulation tests the centres of atoms, which can be smaller than the probe the pocket was found with: its spheres
// hold the whole ball of the probe at every position in the cage, and touch no such ball in the channel. (A sphere
// that holds the positions of the probe's centre only is short by the probe's radius.)
TEST(blocking_spheres, a_simulation_blocks_the_whole_cavity_and_nothing_of_the_channel)
{
  const Lattice lattice = cageInACell(std::nullopt);
  VoronoiBlockingSpheres measured;
  measured.compute(lattice.box, lattice.fractionalPositions, lattice.radii, probe);
  ASSERT_TRUE(measured.measured) << measured.fallbackReason;
  ASSERT_EQ(measured.cavities.size(), 1uz);
  EXPECT_NEAR(measured.cavities[0].radius, measured.spheres[0].radius + probe, 1.0e-9);

  EXPECT_LT(blockedBy(lattice, measured.spheres).shareOfCage, 0.9);
  EXPECT_DOUBLE_EQ(blockedBy(lattice, measured.cavities).shareOfCage, 1.0);
  EXPECT_LE(blockedBy(lattice, measured.cavities).depthInChannel, 1.0e-9);

  const PoreAccessibility accessibility =
      PoreAccessibility::create(lattice.box, lattice.fractionalPositions, lattice.radii, probe);
  const std::size_t samples = 100000;
  const std::vector<BlockingSphere> centres = computeBlockingSpheres(accessibility, samples);
  const std::vector<BlockingSphere> sampled = cavityBlockingSpheres(accessibility, samples, probe, centres);
  // (the allowance for the distance between the samples can cover the cage without the probe's radius)
  EXPECT_NEAR(largestRadius(sampled), largestRadius(centres) + probe, 0.2 * probe);
  EXPECT_GT(blockedBy(lattice, sampled).shareOfCage, 0.99);
  EXPECT_LE(blockedBy(lattice, sampled).depthInChannel, 1.0e-9);
}

// The same for the pockets that are found by sampling the void.
TEST(blocking_spheres, the_sampled_void_blocks_the_whole_cavity_and_nothing_of_the_channel)
{
  const Lattice lattice = cageInACell(std::nullopt);
  SampledStructure structure;
  structure.name = "blocking_spheres_sampled_void_test";
  structure.unitCell = lattice.box;
  structure.probeRadius = probe;
  for (std::size_t i = 0; i < lattice.radii.size(); ++i)
  {
    structure.positions.push_back(lattice.box.cell * lattice.fractionalPositions[i]);
    structure.radii.push_back(lattice.radii[i] + probe);
  }

  MC_BlockingPockets pockets;
  pockets.run(structure, SampledRoadmap::build(structure, samplingBackendCPU(), 160000, 50));
  for (const char* extension : {".block", ".mc.block.cpu.txt"}) std::filesystem::remove(structure.name + extension);

  ASSERT_FALSE(pockets.spheres.empty());
  // The probe's radius comes on top of the allowance for the distance between the samples, which would hide that it is
  // missing. (The farthest sample falls a little short of the end of the pocket.)
  VoronoiBlockingSpheres measured;
  measured.compute(lattice.box, lattice.fractionalPositions, lattice.radii, probe);
  ASSERT_EQ(measured.spheres.size(), 1uz);
  EXPECT_GT(largestRadius(pockets.spheres), measured.spheres[0].radius + pockets.resolution + 0.3 * probe);
  EXPECT_GT(blockedBy(lattice, pockets.spheres).shareOfCage, 0.98);
  EXPECT_LE(blockedBy(lattice, pockets.spheres).depthInChannel, 1.0e-9);
}

TEST(blocking_spheres, the_channel_margin_is_the_spacing_of_the_samples_and_not_of_the_accessible_ones)
{
  // Few enough samples that the margin, and not the far wall of the cavity, is what bounds the sphere.
  const std::size_t samples = 300;

  std::vector<BlockingSphere> open = spheresOf(cageInACell(std::nullopt), samples);
  std::vector<BlockingSphere> cramped = spheresOf(cageInACell(12.0), samples);

  ASSERT_FALSE(open.empty());
  ASSERT_EQ(cramped.size(), open.size());

  // The same samples land in the cavity and the same ones land just outside it, so the spheres are the same.
  // Taking the spacing from the count of accessible samples alone instead would have widened the margin by the
  // cube root of the part of the cell the corners took away, and held the sphere short by that.
  for (std::size_t i = 0; i < open.size(); ++i)
  {
    EXPECT_NEAR(cramped[i].radius, open[i].radius, 1.0e-6) << "sphere " << i;
    EXPECT_NEAR((cramped[i].centerFractional - open[i].centerFractional).length(), 0.0, 1.0e-6) << "sphere " << i;
  }

  // And the sphere is bounded by the channel, not by the free ball at its centre or by its own far wall: it
  // reaches past the cavity's room, and stops short of the cage's outer surface.
  const double room = 6.0 - atomRadius - probe;
  EXPECT_GT(open.front().radius, room + 1.0);
  EXPECT_LT(open.front().radius, 6.0 + atomRadius + probe);
}

// A channel too thin for the samples to find. The sampled limit of a sphere is the nearest accessible sample, and with
// none there was no limit: the sphere of a pocket went on to the pocket's far end and the spacing of the samples past
// it, across whatever channel lay within that. The diagram has the channel however thin it is, as it has the pockets.

namespace
{

// A packing of spheres on a grid of 2 Å, solid to the probe, with two things cut from it. A gallery, a block of two
// columns by two left out over seven layers and shut at both ends, which is a pocket 13 Å long and little over 1 Å
// wide to the probe's centre. And, with one column of the packing between them, a single column left out the whole
// height of the cell: a tunnel that leaves the centre of this probe 0.05 Å at its narrowest and 0.3 Å at its widest,
// two parts in ten thousand of the cell.
constexpr double thinProbe = 0.15;

Lattice galleryBesideAHairlineTunnel()
{
  Lattice lattice;
  for (int i = 0; i < 10; ++i)
    for (int j = 0; j < 10; ++j)
      for (int k = 0; k < 10; ++k)
      {
        const bool inGallery = (i == 4 || i == 5) && (j == 4 || j == 5) && k >= 2 && k <= 8;
        const bool inTunnel = i == 7 && j == 5;
        if (inGallery || inTunnel) continue;
        lattice.add(double3(2.0 * i, 2.0 * j, 2.0 * k), atomRadius);
      }
  return lattice;
}

}  // namespace

TEST(blocking_spheres, no_sphere_reaches_a_channel_the_samples_did_not_find)
{
  const Lattice lattice = galleryBesideAHairlineTunnel();
  const PoreAccessibility accessibility =
      PoreAccessibility::create(lattice.box, lattice.fractionalPositions, lattice.radii, thinProbe);
  ASSERT_EQ(accessibility.channels.numberOfChannels, 1uz);
  ASSERT_GE(accessibility.channels.numberOfPockets, 1uz);

  // from a few points, where no throw finds any channel, to enough to fill the gallery and still miss the tunnel
  for (const std::size_t samples : {1uz, 16uz, 256uz, 2048uz})
  {
    const std::vector<BlockingSphere> spheres = computeBlockingSpheres(accessibility, samples);
    ASSERT_FALSE(spheres.empty()) << samples << " samples";
    for (const BlockingSphere& sphere : spheres)
    {
      const double3 centre = lattice.box.cell * sphere.centerFractional;
      for (std::size_t node = 0; node < accessibility.network.nodes.size(); ++node)
      {
        if (accessibility.nodeAccessible[node] == 0) continue;
        const VoronoiNode& vertex = accessibility.network.nodes[node];
        const double separation = lattice.box.applyPeriodicBoundaryConditions(centre - vertex.position).length();
        // the free ball at a vertex of the channel is room the probe's centre reaches
        ASSERT_GE(separation - sphere.radius, vertex.radius - 1.0e-9)
            << samples << " samples: a sphere of radius " << sphere.radius << " reaches into the tunnel";
      }
    }

    // the gallery is still shut: its deepest point is in a sphere whatever the tunnel held the spheres to
    const double3 middle(9.0, 9.0, 10.0);
    EXPECT_TRUE(std::ranges::any_of(spheres,
                                    [&](const BlockingSphere& sphere)
                                    {
                                      const double3 centre = lattice.box.cell * sphere.centerFractional;
                                      return lattice.box.applyPeriodicBoundaryConditions(centre - middle).length() <
                                             sphere.radius;
                                    }))
        << samples << " samples";
  }
}

// The same spheres wanted among the bare atoms, where a pocket's cavity goes on a probe radius past the
// outermost position of the probe's centre. A sampled position then stands for the ball of that radius about
// it, and is dealt with when that ball is inside a sphere, not when the position is.

namespace
{

constexpr double thinAtomRadius = 1.2;
constexpr double wideProbe = 1.0;

// A cage the shape of a capsule along x: a tube of rings closed by two half shells. A sphere at its middle
// that reaches the ends would reach through the sides, so the channel outside holds it short and the ends are
// left for further spheres.
Lattice capsuleCage()
{
  Lattice lattice;
  lattice.box = UnitCell(26.0, 16.0, 16.0);
  const double3 middle(13.0, 8.0, 8.0);
  const double tube = 4.0;
  const double half = 5.0;
  for (int ring = -2; ring <= 2; ++ring)
  {
    for (int k = 0; k < 13; ++k)
    {
      const double angle = 2.0 * std::numbers::pi * (k + 0.5 * (ring & 1)) / 13.0;
      lattice.add(middle + double3(2.0 * ring, tube * std::cos(angle), tube * std::sin(angle)), thinAtomRadius);
    }
  }
  for (const double3& position : fibonacciShell(double3(0.0, 0.0, 0.0), tube, 60))
  {
    // The shell is wound about z, and the half of it on either side of x = 0 closes that end of the tube.
    lattice.add(middle + position + double3(position.x >= 0.0 ? half : -half, 0.0, 0.0), thinAtomRadius);
  }
  return lattice;
}

// A cage of few enough atoms that its wall is open between them and shut only to the probe: the channel
// outside comes within a probe's width of the cavity at every gap.
Lattice thinWalledCage()
{
  Lattice lattice;
  lattice.box = UnitCell(22.0, 22.0, 22.0);
  for (const double3& position : fibonacciShell(double3(11.0, 11.0, 11.0), 6.0, 54))
  {
    lattice.add(position, thinAtomRadius);
  }
  return lattice;
}

struct BareCover
{
  std::vector<BlockingSphere> spheres;
  double resolution{0.0};
  std::size_t pocketPositions{0};
  std::size_t roomyPositions{0};      // of those, the ones with more room than the samples are apart
  std::size_t standingOut{0};         // positions whose ball of the probe's radius is inside no one sphere
  std::size_t roomyStandingOut{0};
  double nearestCentres{std::numeric_limits<double>::max()};
  double nearestToAChannelPosition{std::numeric_limits<double>::max()};  // surface of a sphere to a position
};

BareCover bareCoverOf(const Lattice& lattice, const std::vector<BlockingSphere>& spheres, double resolution)
{
  PoreAccessibility accessibility =
      PoreAccessibility::create(lattice.box, lattice.fractionalPositions, lattice.radii, wideProbe);

  BareCover cover;
  cover.spheres = spheres;
  cover.resolution = resolution;

  std::vector<double3> centres;
  for (const BlockingSphere& sphere : cover.spheres) centres.push_back(lattice.box.cell * sphere.centerFractional);
  auto apart = [&](const double3& a, const double3& b)
  { return lattice.box.applyPeriodicBoundaryConditions(a - b).length(); };

  for (std::size_t i = 0; i < centres.size(); ++i)
  {
    for (std::size_t j = i + 1; j < centres.size(); ++j)
    {
      cover.nearestCentres = std::min(cover.nearestCentres, apart(centres[i], centres[j]));
    }
  }

  RandomNumber random{std::optional<std::size_t>(99)};
  for (std::size_t s = 0; s < 200000; ++s)
  {
    const double3 position = lattice.box.cell * double3(random.uniform(), random.uniform(), random.uniform());
    const PointClassification classification = accessibility.classify(position);
    if (classification.inside || classification.resample) continue;

    bool held = false;
    for (std::size_t k = 0; k < centres.size(); ++k)
    {
      const double distance = apart(position, centres[k]);
      if (distance + wideProbe < cover.spheres[k].radius) held = true;
      if (classification.accessible)
      {
        cover.nearestToAChannelPosition =
            std::min(cover.nearestToAChannelPosition, distance - cover.spheres[k].radius);
      }
    }
    if (classification.accessible) continue;

    const bool roomy = accessibility.clearance(position) > cover.resolution;
    ++cover.pocketPositions;
    if (roomy) ++cover.roomyPositions;
    if (!held)
    {
      ++cover.standingOut;
      if (roomy) ++cover.roomyStandingOut;
    }
  }
  return cover;
}

BareCover bareCoverOf(const Lattice& lattice, std::size_t samples)
{
  const PoreAccessibility accessibility =
      PoreAccessibility::create(lattice.box, lattice.fractionalPositions, lattice.radii, wideProbe);
  return bareCoverOf(lattice, computeBlockingSpheres(accessibility, samples, wideProbe),
                     std::cbrt(lattice.box.volume / static_cast<double>(samples)));
}

}  // namespace

// The spheres of the pockets that are found by sampling the void follow the same rule. Their points were struck off as
// soon as the point itself was in a sphere, and a sphere held short by the channel went a probe radius into the room of
// the molecules there.
TEST(blocking_spheres, the_sampled_void_covers_a_position_when_its_whole_ball_is)
{
  const Lattice lattice = capsuleCage();
  SampledStructure structure;
  structure.name = "blocking_spheres_sampled_capsule_test";
  structure.unitCell = lattice.box;
  structure.probeRadius = wideProbe;
  for (std::size_t i = 0; i < lattice.radii.size(); ++i)
  {
    structure.positions.push_back(lattice.box.cell * lattice.fractionalPositions[i]);
    structure.radii.push_back(lattice.radii[i] + wideProbe);
  }
  MC_BlockingPockets pockets;
  pockets.run(structure, SampledRoadmap::build(structure, samplingBackendCPU(), 160000, 50));
  for (const char* extension : {".block", ".mc.block.cpu.txt"}) std::filesystem::remove(structure.name + extension);

  const BareCover cover = bareCoverOf(lattice, pockets.spheres, pockets.resolution);
  ASSERT_GT(cover.pocketPositions, 3000uz);
  EXPECT_GT(cover.spheres.size(), 2uz);
  EXPECT_LT(100 * cover.standingOut, cover.pocketPositions);
  EXPECT_EQ(cover.roomyStandingOut, 0uz);
  // (the channel is known by its samples, which are a spacing apart)
  EXPECT_GE(cover.nearestToAChannelPosition, wideProbe - pockets.resolution);
  for (const BlockingSphere& sphere : cover.spheres) EXPECT_GT(sphere.radius, 0.0);
}

TEST(blocking_spheres, among_the_bare_atoms_a_position_is_covered_when_its_whole_ball_is)
{
  // The sphere at the middle of the capsule is held short by the channel beside it. The positions in the last
  // probe radius of it have their balls standing out of it, and used to be struck off as covered all the same,
  // with nothing centred beyond to take them in: one position in twelve of the pocket at the coarser sampling
  // here, and one in sixty at the finer.
  const BareCover coarse = bareCoverOf(capsuleCage(), 20000);
  ASSERT_GT(coarse.pocketPositions, 3000uz);
  EXPECT_GT(coarse.spheres.size(), 2uz);
  EXPECT_LT(100 * coarse.standingOut, coarse.pocketPositions);
  EXPECT_EQ(coarse.roomyStandingOut, 0uz);

  const BareCover fine = bareCoverOf(capsuleCage(), 300000);
  EXPECT_LT(500 * fine.standingOut, fine.pocketPositions);
  EXPECT_EQ(fine.roomyStandingOut, 0uz);

  // And no sphere comes within a probe radius of a position the probe can take from the channel, which is
  // where the bare cavity of the channel begins.
  EXPECT_GE(coarse.nearestToAChannelPosition, wideProbe);
  EXPECT_GE(fine.nearestToAChannelPosition, wideProbe);
}

TEST(blocking_spheres, among_the_bare_atoms_a_thin_wall_does_not_draw_a_sphere_at_every_sample)
{
  // With the channel a probe's width away at every gap in the wall, the sphere over the middle is held well
  // short and the rest is left to spheres of little more than the room at their own centres. Those are never
  // thinner than the probe, so a test of their radius against the spacing of the samples lets every one of
  // them through, one at each sample along the rim and as close together as the samples are. Held to how far
  // they reach among the positions instead, the ones that reach less than a sample's spacing are not written,
  // and no two centres are nearer than that.
  for (std::size_t samples : {20000uz, 300000uz})
  {
    const BareCover cover = bareCoverOf(thinWalledCage(), samples);
    ASSERT_GT(cover.pocketPositions, 3000uz) << samples << " samples";
    EXPECT_GT(cover.spheres.size(), 1uz) << samples << " samples";
    EXPECT_GE(cover.nearestCentres, cover.resolution) << samples << " samples";
    EXPECT_EQ(cover.roomyStandingOut, 0uz) << samples << " samples";
    // None of them reaches through a gap in the wall: what a position of the probe in the channel needs is the ball of
    // the probe about it. With the room among the bare atoms for their least radius they came to 0.85 of it. (Where
    // the channel is comes from the samples, and the coarser ones are too far apart to hold a sphere to this.)
    if (samples > 100000uz)
    {
      EXPECT_GE(cover.nearestToAChannelPosition, wideProbe);
    }
  }
}


// Three cages in a row, each shell cut where it enters a neighbour, so that the three cavities are one long pocket:
// its far ends lie further from its centroid than the channel outside its middle does. The one sphere about the
// centroid is capped at that channel and leaves the two end cavities open, and it was written as the measured
// blocking of the pocket. A simulation is given the several spheres of the sampled route instead, which reach
// the ends.
TEST(blocking_spheres, a_pocket_longer_than_its_distance_to_the_channel_is_not_blocked_by_one_capped_sphere)
{
  const double edge = 24.0;
  const double probe = 0.5;
  const double shellRadius = 3.0;
  const double atomRadius = 1.0;

  Lattice chain;
  chain.box = UnitCell(edge, edge, edge);
  const std::vector<double3> centres = {double3(8.0, 12.0, 12.0), double3(12.0, 12.0, 12.0),
                                        double3(16.0, 12.0, 12.0)};
  for (std::size_t cage = 0; cage < centres.size(); ++cage)
  {
    for (const double3& position : fibonacciShell(centres[cage], shellRadius, 64))
    {
      bool insideAnother = false;
      for (std::size_t other = 0; other < centres.size(); ++other)
      {
        if (other != cage && (position - centres[other]).length() < shellRadius - 1.0e-9) insideAnother = true;
      }
      if (!insideAnother) chain.add(position, atomRadius);
    }
  }

  VoronoiBlockingSpheres blocking;
  blocking.compute(chain.box, chain.fractionalPositions, chain.radii, probe, 200000uz);
  EXPECT_FALSE(blocking.measured);
  EXPECT_FALSE(blocking.fallbackReason.empty());
  ASSERT_GT(blocking.spheres.size(), 1uz);

  const auto blocked = [&](const double3& point)
  {
    return std::ranges::any_of(blocking.spheres, [&](const BlockingSphere& sphere)
                               {
                                 const double3 delta = chain.box.applyPeriodicBoundaryConditions(
                                     point - chain.box.cell * sphere.centerFractional);
                                 return delta.length() < sphere.radius;
                               });
  };
  // the middle of every cavity, the two at the ends included, and no point of the channel outside
  for (const double3& centre : centres) EXPECT_TRUE(blocked(centre)) << centre.x;
  EXPECT_FALSE(blocked(double3(2.0, 2.0, 2.0)));
  EXPECT_FALSE(blocked(double3(12.0, 12.0, 20.0)));
}


// An object used a second time reports the second run alone: what a run that samples does not set was left from a run
// that measured, the flag that says so and the pockets it measured included.
TEST(blocking_spheres, a_second_run_does_not_keep_the_pockets_of_the_first)
{
  PairInteractions interactions;
  interactions.numberOfTypes = 2;
  interactions.names = {"probe", "O"};
  interactions.charges = {0.0, 0.0};
  interactions.parameters = {PairParameters{1.0, 1.0, 0.0}, PairParameters{2.3, 1.0, 0.0},
                             PairParameters{2.3, 1.0, 0.0}, PairParameters{3.6, 1.0, 0.0}};
  const auto crystalOf = [](const std::vector<double3>& positions, const UnitCell& cell)
  {
    Crystal crystal;
    crystal.name = "blocking_spheres_second_run";
    crystal.unitCell = cell;
    crystal.mass = 100.0;
    for (const double3& position : positions)
    {
      crystal.atoms.push_back(CrystalAtom{position, 0.0, 1});
      crystal.fractionalPositions.push_back(double3::fract(crystal.unitCell.inverseCell * position));
    }
    return crystal;
  };
  const Crystal sealed = crystalOf(fibonacciShell(double3(6.0, 6.0, 6.0), 3.0, 32), UnitCell(12.0, 12.0, 12.0));
  // four such cavities in a row, open to each other: a pocket longer than its distance to the channel beside it, which
  // one sphere cannot block, so that the spheres are found by sampling
  std::vector<double3> row;
  const std::vector<double3> centres{double3(6.0, 6.0, 6.0), double3(10.0, 6.0, 6.0), double3(14.0, 6.0, 6.0),
                                     double3(18.0, 6.0, 6.0)};
  for (const double3& centre : centres)
  {
    for (const double3& position : fibonacciShell(centre, 3.0, 32))
    {
      if (std::ranges::none_of(centres, [&](const double3& other)
                               { return (position - other).length() < 3.0 - 1.0e-9; }))
        row.push_back(position);
    }
  }
  const Crystal chain = crystalOf(row, UnitCell(24.0, 12.0, 12.0));

  // (as a first run that measured leaves the object)
  ApolloniusBlockingSpheres spheres;
  spheres.measured = true;
  spheres.pockets.emplace_back();
  spheres.run(interactions, chain, "probe", 20000uz);
  EXPECT_FALSE(spheres.fallbackReason.empty());
  EXPECT_FALSE(spheres.measured);
  EXPECT_TRUE(spheres.pockets.empty());

  const auto measuredThenSampled = [&]<typename Volume>(Volume volume)
  {
    volume.splitMeasured = true;
    volume.pockets.emplace_back();
    volume.run(interactions, sealed, "probe", Volume::Method::Sampled, 20000uz);
    EXPECT_FALSE(volume.splitMeasured);
    EXPECT_TRUE(volume.pockets.empty());
    EXPECT_GT(volume.inaccessibleVolume, 0.0);
  };
  measuredThenSampled(ApolloniusAccessibleVolume{});
  measuredThenSampled(VoronoiAccessibleVolume{});

  for (const std::filesystem::directory_entry& entry : std::filesystem::directory_iterator("."))
  {
    if (entry.path().filename().string().starts_with(sealed.name)) std::filesystem::remove(entry.path());
  }
}


// One radius to an atom. Fewer radii than atoms left the atoms in the bins and the radii short of them, and every
// query read past their end; no radii at all are atoms of no radius, inflated by the probe like any others.
TEST(blocking_spheres, the_radii_of_an_accessibility_are_one_to_an_atom)
{
  const Lattice lattice = cageInACell(std::nullopt);
  std::vector<double> short_ = lattice.radii;
  short_.pop_back();
  EXPECT_THROW(PoreAccessibility::create(lattice.box, lattice.fractionalPositions, short_, probe),
               std::invalid_argument);

  const PoreAccessibility points = PoreAccessibility::create(lattice.box, lattice.fractionalPositions, {}, probe);
  ASSERT_EQ(points.atomRadii.size(), lattice.fractionalPositions.size());
  for (const double radius : points.atomRadii) EXPECT_DOUBLE_EQ(radius, probe);
}
