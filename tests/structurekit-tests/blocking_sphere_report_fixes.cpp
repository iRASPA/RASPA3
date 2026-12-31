#include <gtest/gtest.h>

import std;

import double3;
import blocking_spheres;
import exact_void_split;
import voronoi_blocking_spheres;

// The account written beside a `.block` file, and what it says of a sphere that does not hold its cavity.
//
// The sphere written for a simulation goes out to the atoms, the covering radius and the probe's together, unless a
// channel stops it first at the channel radius less the probe's. The table had a mark for a sphere stopped short,
// tied to the pocket of the probe's centre not being covered, which is a split both routes refuse before they write:
// so it was never printed, and the sphere that is stopped short among the atoms was written without a word.

namespace
{

PocketGeometry pocket(double covering, double channel)
{
  PocketGeometry geometry{};
  geometry.centreFractional = double3(0.25, 0.5, 0.75);
  geometry.volume = 1.0;
  geometry.coveringRadius = covering;
  geometry.channelRadius = channel;
  return geometry;
}

std::vector<std::string> reportLines(const std::string& name, const std::vector<PocketGeometry>& pockets,
                                     double probeRadius)
{
  std::vector<BlockingSphere> spheres;
  for (const PocketGeometry& geometry : pockets)
  {
    spheres.push_back(BlockingSphere{geometry.centreFractional, cavityBlockingRadius(geometry, probeRadius)});
  }
  writeBlockingSpheres(name, "voronoi", "probe-He", probeRadius, spheres, pockets, "");

  std::vector<std::string> lines;
  {
    std::ifstream report(std::format("{}.voronoi.block.txt", name));
    for (std::string line; std::getline(report, line);) lines.push_back(line);
  }
  std::filesystem::remove(std::format("{}.voronoi.block.txt", name));
  std::filesystem::remove(std::format("{}.block", name));
  return lines;
}

std::vector<std::string> sphereLines(const std::vector<std::string>& lines)
{
  std::vector<std::string> spheres;
  for (const std::string& line : lines)
  {
    if (line.starts_with("Sphere:")) spheres.push_back(line);
  }
  return spheres;
}

const std::string heldShort = "held short of the atoms by a channel";

}  // namespace

TEST(blocking_sphere_report, a_sphere_that_a_channel_holds_short_of_the_atoms_is_marked)
{
  const double probeRadius = 1.3;

  // a pocket of the probe's centre of 1.0 Å with the channel at 2.0 Å: the cavity goes to 2.3 Å, and the sphere may
  // go no further than 0.7 Å for the channel, so it is the 1.0 Å that holds the positions of the probe's centre
  const PocketGeometry capped = pocket(1.0, 2.0);
  ASSERT_TRUE(capped.coversPocket());
  ASSERT_FALSE(bareSphereHoldsThePocket(capped, probeRadius));
  ASSERT_DOUBLE_EQ(cavityBlockingRadius(capped, probeRadius), 1.0);
  ASSERT_LT(cavityBlockingRadius(capped, probeRadius), capped.coveringRadius + probeRadius);

  const std::vector<std::string> lines = reportLines("held_short_report", {capped}, probeRadius);
  const std::vector<std::string> spheres = sphereLines(lines);
  ASSERT_EQ(spheres.size(), 1uz);
  EXPECT_TRUE(spheres[0].contains(heldShort)) << spheres[0];

  // and the heading counts it, so that the mark is explained where it is first met
  EXPECT_TRUE(std::ranges::any_of(lines, [](const std::string& line)
                                  { return line.starts_with("# 1 of 1 pockets are marked"); }));
}

TEST(blocking_sphere_report, a_sphere_taken_out_to_the_atoms_is_not_marked)
{
  const double probeRadius = 1.3;

  // the channel is far enough for the sphere to go out to the atoms (3.7 - 1.3 is past 1.0 + 1.3), and a structure
  // of sealed cages only has no channel to stop it at all
  const PocketGeometry reached = pocket(1.0, 3.7);
  const PocketGeometry sealed = pocket(1.0, std::numeric_limits<double>::max());
  ASSERT_TRUE(bareSphereHoldsThePocket(reached, probeRadius));
  ASSERT_TRUE(bareSphereHoldsThePocket(sealed, probeRadius));
  ASSERT_DOUBLE_EQ(cavityBlockingRadius(reached, probeRadius), 2.3);
  ASSERT_DOUBLE_EQ(cavityBlockingRadius(sealed, probeRadius), 2.3);

  const std::vector<std::string> lines = reportLines("reached_report", {reached, sealed}, probeRadius);
  const std::vector<std::string> spheres = sphereLines(lines);
  ASSERT_EQ(spheres.size(), 2uz);
  for (const std::string& line : lines)
  {
    EXPECT_FALSE(line.contains("held short")) << line;
    EXPECT_FALSE(line.contains("capped short")) << line;
  }
}

TEST(blocking_sphere_report, only_the_pockets_held_short_are_marked_and_counted)
{
  const double probeRadius = 1.3;

  // the two limits meet with the channel at 3.6 Å: a tenth of an Ångström past that, and a tenth short of it
  const PocketGeometry reached = pocket(1.0, 3.7);
  const PocketGeometry capped = pocket(1.0, 3.5);
  const PocketGeometry sealed = pocket(2.0, std::numeric_limits<double>::max());
  ASSERT_FALSE(bareSphereHoldsThePocket(capped, probeRadius));

  const std::vector<std::string> lines = reportLines("mixed_report", {reached, capped, sealed}, probeRadius);
  const std::vector<std::string> spheres = sphereLines(lines);
  ASSERT_EQ(spheres.size(), 3uz);
  EXPECT_FALSE(spheres[0].contains(heldShort)) << spheres[0];
  EXPECT_TRUE(spheres[1].contains(heldShort)) << spheres[1];
  EXPECT_FALSE(spheres[2].contains(heldShort)) << spheres[2];
  EXPECT_TRUE(std::ranges::any_of(lines, [](const std::string& line)
                                  { return line.starts_with("# 1 of 3 pockets are marked"); }));
}

TEST(blocking_sphere_report, a_pocket_of_the_probe_centre_that_is_not_covered_keeps_its_own_mark)
{
  const double probeRadius = 1.3;

  // the channel nearer the centroid than the far end of the pocket: the routes refuse such a split and sample, but
  // the writer is exported, and what it is handed it must still describe as it did
  const PocketGeometry uncovered = pocket(2.0, 1.5);
  ASSERT_FALSE(uncovered.coversPocket());

  const std::vector<std::string> lines = reportLines("uncovered_report", {uncovered}, probeRadius);
  const std::vector<std::string> spheres = sphereLines(lines);
  ASSERT_EQ(spheres.size(), 1uz);
  EXPECT_TRUE(spheres[0].contains("capped short of the pocket")) << spheres[0];
  EXPECT_FALSE(spheres[0].contains(heldShort)) << spheres[0];
}
