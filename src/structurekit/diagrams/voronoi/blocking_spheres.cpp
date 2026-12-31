module;

module voronoi_blocking_spheres;

import std;

import int3;
import double3;
import double3x3;
import unit_cell;
import randomnumbers;
import crystal;
import pair_interactions;
import pore_accessibility;
import voronoi_network;
import structure_parallel;
import exact_void_split;

std::vector<BlockingSphere> exactBlockingSpheres(const ExactVoidSplit& split)
{
  std::vector<BlockingSphere> spheres;
  spheres.reserve(split.pockets.size());
  for (const PocketGeometry& pocket : split.pockets)
  {
    if (pocket.blockingRadius() <= 0.0) continue;
    spheres.push_back(BlockingSphere{pocket.centreFractional, pocket.blockingRadius()});
  }
  return spheres;
}

std::vector<BlockingSphere> bareBlockingSpheres(const ExactVoidSplit& split, double probeRadius)
{
  std::vector<BlockingSphere> spheres;
  spheres.reserve(split.pockets.size());
  for (const PocketGeometry& pocket : split.pockets)
  {
    const double holds = pocket.coveringRadius + probeRadius;
    const double clear = pocket.hasChannel() ? pocket.channelRadius - probeRadius : holds;
    const double radius = std::min(holds, clear);
    if (radius <= 0.0) continue;
    spheres.push_back(BlockingSphere{pocket.centreFractional, radius});
  }
  return spheres;
}

bool bareSphereHoldsThePocket(const PocketGeometry& pocket, double probeRadius)
{
  return !pocket.hasChannel() || pocket.channelRadius - probeRadius >= pocket.coveringRadius + probeRadius;
}

double cavityBlockingRadius(const PocketGeometry& pocket, double probeRadius)
{
  // The probe's radius is not counted twice here. The framework atoms of the split are already larger by it, so
  // `coveringRadius` ends where the probe's *centre* does, a probe radius before the atoms. Adding it reaches them.
  // Without it the sodalite cage of FAU got a sphere of 1.9 Å instead of 3.2 Å, and small or partly coupled (CFCMC)
  // atoms were put in the shell around it. `channelRadius` ends at a centre in the same way: there it is subtracted,
  // to keep the whole probe in the channel free. See the header for the reasoning.
  const double holds = pocket.coveringRadius + probeRadius;
  const double clear = pocket.hasChannel() ? pocket.channelRadius - probeRadius : holds;
  return std::max(pocket.blockingRadius(), std::min(holds, clear));
}

std::vector<BlockingSphere> cavityBlockingSpheres(const ExactVoidSplit& split, double probeRadius)
{
  std::vector<BlockingSphere> spheres;
  spheres.reserve(split.pockets.size());
  for (const PocketGeometry& pocket : split.pockets)
  {
    const double radius = cavityBlockingRadius(pocket, probeRadius);
    if (radius <= 0.0) continue;
    spheres.push_back(BlockingSphere{pocket.centreFractional, radius});
  }
  return spheres;
}

std::vector<BlockingSphere> cavityBlockingSpheres(const PoreAccessibility& accessibility, std::size_t numberOfSamples,
                                                  double probeRadius, const std::vector<BlockingSphere>& spheres)
{
  // Where a channel is near, the spheres among the bare atoms can be smaller than those of the probe's centre: both.
  std::vector<BlockingSphere> cavities = computeBlockingSpheres(accessibility, numberOfSamples, probeRadius);
  cavities.insert(cavities.end(), spheres.begin(), spheres.end());
  return withoutContainedSpheres(accessibility.unitCell, std::move(cavities));
}

namespace
{
// How far a sphere about `centre` may reach, and no further than `limit`, before it meets the channels of the graph of
// `accessibility`: the free balls at the vertices a probe reaches from a channel and the tube swept along each edge
// between two of them, in every periodic copy. The graph is cut on the inflated atoms, so these are positions of the
// probe's centre; `allowance` is held off them as well, the probe's radius where the whole probe is to be kept clear.
//
// It is a bound from the diagram alone, whatever a sampling or a reading of the surface made of the channel.
double channelGraphLimit(const PoreAccessibility& accessibility, const double3& centre, double limit, double allowance)
{
  const auto& graph = accessibility.network;
  const auto& cell = graph.unitCell;
  const double3 widths = cell.perpendicularWidths();
  for (std::size_t i = 0; i < graph.nodes.size(); ++i)
  {
    if (!accessibility.nodeAccessible[i]) continue;
    const auto& vertex = graph.nodes[i];
    // The free ball at the vertex is the larger of the two accounts of it: the radius of the diagram, and the room
    // measured there against the atoms (`nodeClearance`, a ball that provably holds none). A vertex gathered from
    // several carries the least of their radii, by up to the distance they are gathered over below the room there is.
    const double freeRadius = i < accessibility.nodeClearance.size()
                                  ? std::max(vertex.radius, accessibility.nodeClearance[i])
                                  : vertex.radius;
    limit = std::min(limit, cell.shortestImage(centre - vertex.position, nullptr).length() - freeRadius - allowance);
    if (vertex.maximalRadius > 0.0)
      limit = std::min(limit, cell.shortestImage(centre - vertex.maximalPosition, nullptr).length() -
                                  vertex.maximalRadius - allowance);
  }
  auto protectSegment = [&](const double3& a, const double3& b, double radius)
  {
    const double3 ab = b - a;
    const double rr = double3::dot(ab, ab);
    if (!(rr > 0.0)) return;
    // A closer segment must have its midpoint within this distance of the centre.
    const double reach = limit + radius + 0.5 * std::sqrt(rr);
    const double3 mid = cell.inverseCell * (a + 0.5 * ab - centre);
    const double3 wrapped = mid - double3::rint(mid);
    const int nx = static_cast<int>(reach / widths.x + 0.5);
    const int ny = static_cast<int>(reach / widths.y + 0.5);
    const int nz = static_cast<int>(reach / widths.z + 0.5);
    for (int i = -nx; i <= nx; ++i)
      for (int j = -ny; j <= ny; ++j)
        for (int k = -nz; k <= nz; ++k)
        {
          const double3 offset = cell.cell * (wrapped + double3(i, j, k));
          const double t = std::clamp(double3::dot(offset, ab) / rr, -0.5, 0.5);
          limit = std::min(limit, (offset - t * ab).length() - radius);
        }
  };
  for (const auto& edge : graph.edges)
  {
    if (limit <= 0.0) break;
    if (edge.from > edge.to || !accessibility.nodeAccessible[edge.from] || !accessibility.nodeAccessible[edge.to] ||
        edge.radius <= 0.0)
      continue;
    const double3 a = graph.nodes[edge.from].position;
    const double3 b = graph.nodes[edge.to].position + cell.cell * double3(edge.delta.x, edge.delta.y, edge.delta.z);
    // Apollonius arcs can bend away from the straight chord at their narrowest point.
    if (edge.hasBottleneckGeometry)
    {
      protectSegment(a, edge.bottleneckPosition, edge.radius + allowance);
      protectSegment(edge.bottleneckPosition, b, edge.radius + allowance);
    }
    else
      protectSegment(a, b, edge.radius + allowance);
  }
  return limit;
}
}  // namespace

std::vector<BlockingSphere> untouchedRoomSpheres(const PoreAccessibility& probeAccessibility,
                                                 const PoreAccessibility& bare, double probeRadius)
{
  const VoronoiNetwork& network = bare.network;

  // With no channel of the probe anywhere there is nothing for a room to be reached from, and nothing is left
  // open to measure: the drivers report no accessible void for such a structure (`hybridWithNothingReachable`).
  if (std::ranges::none_of(probeAccessibility.channels.pores, [](const auto& pore) { return pore.isChannel; }))
  {
    return {};
  }

  // The rooms of the bare void: the nodes the clearance does not rise from along any passage that meets there
  // (the passage it rises along is as wide at its narrowest as the node it leaves).
  const auto rooms = network.roomMaxima();

  std::vector<double3> centres;
  centres.reserve(rooms.size());
  for (auto index : rooms) centres.push_back(network.nodes[index].maximalPosition);
  const auto distances = channelSurfaceDistances(probeAccessibility, centres);

  auto reachable = [&](const double3& point)
  {
    const PointClassification classification = probeAccessibility.classify(point);
    return !classification.inside && !classification.resample && classification.accessible;
  };

  // Bound the sphere independently of the surface classification. Protect the free balls at channel
  // vertices and the tube swept along each channel edge, including periodic copies.
  // The graph uses inflated atoms. Add the probe radius back to protect the entire probe.
  auto channelLimit = [&](const double3& centre, double limit)
  { return channelGraphLimit(probeAccessibility, centre, limit, probeRadius); };

  std::vector<double> blockingRadius(rooms.size(), 0.0);
  forEachIndex(rooms.size(), workersAvailable(),
               [&](std::size_t, std::size_t index)
               {
                 const VoronoiNode& node = network.nodes[rooms[index]];
                 const double3 centre = node.maximalPosition;
                 if (reachable(centre)) return;
                 // If the probe reaches even part of the free ball, the room is wall corrugation.
                 // With no surface to measure, only fill the free ball itself.
                 const double clear = distances[index] < 0.5 * std::numeric_limits<double>::max()
                                          ? distances[index] - probeRadius : node.maximalRadius;
                 if (clear < node.maximalRadius) return;
                 const double cap = channelLimit(centre, clear);
                 if (cap >= node.maximalRadius) blockingRadius[index] = cap;
               });

  std::vector<BlockingSphere> spheres;
  for (std::size_t index = 0; index < rooms.size(); ++index)
  {
    if (!(blockingRadius[index] > 0.0)) continue;
    const double3 centre = network.nodes[rooms[index]].maximalPosition;
    spheres.push_back(BlockingSphere{double3::fract(bare.unitCell.inverseCell * centre), blockingRadius[index]});
  }
  return spheres;
}

std::vector<BlockingSphere> hybridBlockedBalls(const PoreAccessibility& probeAccessibility,
                                               const ExactVoidSplit& split,
                                               const std::vector<double3>& fractionalPositions,
                                               const std::vector<double>& radii, double probeRadius,
                                               std::size_t numberOfSamples, const PoreAccessibility* bare)
{
  std::vector<BlockingSphere> spheres = measuredSpheresRefused(split).empty()
                                            ? bareBlockingSpheres(split, probeRadius)
                                            : computeBlockingSpheres(probeAccessibility, numberOfSamples, probeRadius);

  // One sphere about the centroid holds the cavity of a pocket among the bare atoms where it can be taken out to
  // the wall (the covering radius and the probe's) before it comes within the probe's radius of a position of
  // the probe in a channel (the channel radius less the probe's). Where it cannot, it is capped at the channel,
  // or left out altogether where the channel is within the probe's radius of the centroid, and it was taken as
  // it is, by the argument that the rows inflate it. They do, by their own radius, while the cavity shrinks by
  // it: a cage of 3 A behind a window that just holds the probe back, with a sphere capped at 2.2 A, is all
  // inside the sphere from the row of 0.4 A on, and below that row the shell between the two is open, joined to
  // the channel through the window (which the rows below its width pass) and counted with the void the probe
  // reaches. A pocket that is long, or beside a channel, has that at both of its ends, and one behind a window
  // close to its centroid in all of it. Such pockets are covered by the several spheres of the sampled route
  // as well, which keep the same distance from the channel.
  if (measuredSpheresRefused(split).empty() &&
      std::ranges::any_of(split.pockets, [&](const PocketGeometry& pocket)
                          { return !bareSphereHoldsThePocket(pocket, probeRadius); }))
  {
    std::vector<BlockingSphere> sampled = computeBlockingSpheres(probeAccessibility, numberOfSamples, probeRadius);
    spheres.insert(spheres.end(), sampled.begin(), sampled.end());
  }

  if (bare != nullptr)
  {
    std::vector<BlockingSphere> rooms = untouchedRoomSpheres(probeAccessibility, *bare, probeRadius);
    spheres.insert(spheres.end(), rooms.begin(), rooms.end());
  }

  // A ball wholly inside another adds nothing to the union the blocked diagram measures, and its centre can
  // coincide exactly with the centre of the ball holding it: sealed symmetric structures put pocket centroids
  // on special positions, which is where another pocket's centroid, or a framework atom, may sit to machine
  // precision, and the diagram refuses coinciding sites. The combined list of atoms and spheres is filtered
  // down to the balls with surface of their own.
  std::vector<BlockingSphere> balls;
  balls.reserve(fractionalPositions.size() + spheres.size());
  for (std::size_t i = 0; i < fractionalPositions.size(); ++i)
  {
    balls.push_back(BlockingSphere{fractionalPositions[i], radii[i]});
  }
  balls.insert(balls.end(), spheres.begin(), spheres.end());
  return withoutContainedSpheres(probeAccessibility.unitCell, std::move(balls));
}

std::string measuredSpheresRefused(const ExactVoidSplit& split)
{
  if (!split.reliable) return split.rejection;

  // Both radii are distances from the centroid, so they say what they say about the region the centroid is in.
  // Where that is not the pocket but the void beyond it, the sphere would be centred in a channel, and there is
  // no radius small enough to make that safe.
  std::size_t adrift = static_cast<std::size_t>(
      std::ranges::count_if(split.pockets, [](const PocketGeometry& pocket) { return pocket.centreInChannel; }));
  if (adrift > 0)
  {
    return std::format("{} of {} pockets have their centroid in a channel", adrift, split.pockets.size());
  }

  // A cluster charged to no pocket leaves its room in one of them, and that pocket's centre and radii are
  // then those of a region larger than it is.
  if (split.unplacedSolids > 0)
  {
    return std::format("{} of {} clusters inside the pockets could not be charged to one of them",
                       split.unplacedSolids, split.numberOfEnclosedSolids);
  }
  return {};
}

std::string blockingSpheresRefused(const ExactVoidSplit& split)
{
  std::string refused = measuredSpheresRefused(split);
  if (!refused.empty()) return refused;

  // One sphere about the centroid blocks a pocket only where it holds all of it: where a channel is nearer the
  // centroid than the far end of the pocket, the sphere is capped at the channel and what lies beyond it is left
  // open, to be filled by insertion as if it could be reached. That is a long pocket, or one beside a channel; and
  // a pocket bent round a wall, whose centroid lies in the framework nearer a channel than the pocket itself, was
  // given a sphere that holds none of it. These were written as measured all the same. They are covered by several
  // spheres instead, which the sampled route places.
  std::size_t uncovered = static_cast<std::size_t>(
      std::ranges::count_if(split.pockets, [](const PocketGeometry& pocket) { return !pocket.coversPocket(); }));
  if (uncovered > 0)
  {
    return std::format("{} of {} pockets reach further from their centroid than the nearest channel is", uncovered,
                       split.pockets.size());
  }

  // What is tested above is the pocket of the probe's centre, and that is all a measured split is refused on. The
  // sphere written for a simulation is taken out to the atoms (`cavityBlockingRadius`), and a channel can hold that
  // one short where it is nearer than the covering radius and twice the probe's (`bareSphereHoldsThePocket` fails).
  // The sphere then still holds every position of the probe's centre, which is what makes the region a pocket, and
  // what it leaves is a shell of the cavity, at most the probe's radius thick, that only atoms smaller than the probe
  // fit in. Part of that shell is within the probe's radius of a position the probe takes in the channel, where such
  // an atom of a molecule in the channel may be, so no single sphere can take all of it. The pocket is therefore
  // accepted as measured, and it is `writeBlockingSpheres` that says so in the report, which had a mark for the case
  // that could never be printed. (The hybrid pore-size routes add the sampled spheres there, `hybridBlockedBalls`;
  // doing the same here would change the spheres a simulation is given.)
  return {};
}

double periodicDistance(const UnitCell& unitCell, const double3& a, const double3& b)
{
  double3 delta = unitCell.applyPeriodicBoundaryConditions(a - b);
  return delta.length();
}

std::vector<BlockingSphere> withoutContainedSpheres(const UnitCell& unitCell, std::vector<BlockingSphere> spheres)
{
  // Widest first, so a sphere only ever needs to be checked against ones already kept.
  std::ranges::stable_sort(spheres,
                           [](const BlockingSphere& a, const BlockingSphere& b) { return a.radius > b.radius; });

  std::vector<BlockingSphere> kept;
  kept.reserve(spheres.size());
  for (const BlockingSphere& sphere : spheres)
  {
    const double3 centre = unitCell.cell * sphere.centerFractional;
    bool contained = false;
    for (const BlockingSphere& wider : kept)
    {
      double separation = periodicDistance(unitCell, centre, unitCell.cell * wider.centerFractional);
      // (the margin is wider than the distance below which a diagram takes two sites for one, 1e-8 Å: two
      // spheres nearer than that used to be both kept, and the diagram built on them refused them as coinciding)
      if (separation + sphere.radius <= wider.radius + 1.0e-7)
      {
        contained = true;
        break;
      }
    }
    if (!contained) kept.push_back(sphere);
  }
  return kept;
}

std::vector<BlockingSphere> computeBlockingSpheres(const PoreAccessibility& accessibility,
                                                   std::size_t numberOfSamples, double bareAllowance)
{
  RandomNumber random{samplingSeed};
  const UnitCell& unitCell = accessibility.unitCell;
  std::vector<BlockingSphere> spheres;

  std::size_t samples = std::max<std::size_t>(1, numberOfSamples);

  // Sample the void: points a probe can reach on one side, points it cannot grouped by pocket on the
  // other. Each pocket point carries the room left for the probe's centre there, which sets both the
  // order they are covered in and a radius that is safe whatever the sampling.
  struct PocketPoint
  {
    double3 position;
    double clearance;
  };
  std::vector<double3> accessiblePoints;
  std::map<std::int32_t, std::vector<PocketPoint>> pocketPoints;

  // Every pocket starts from the diagram's own account of it, its nodes, so that no pocket depends on
  // the sampling to be discovered at all. A cavity only just wide enough to hold the probe's centre has
  // almost no volume for a sample to land in -- MON's eight cages leave 0.04 Å of room and would be
  // missed every time -- but the diagram has a node sitting in each one.
  for (std::size_t pore = 0; pore < accessibility.channels.pores.size(); ++pore)
  {
    if (accessibility.channels.pores[pore].isChannel) continue;
    for (std::size_t node : accessibility.channels.pores[pore].nodeIndices)
    {
      pocketPoints[static_cast<std::int32_t>(pore)].push_back(
          {accessibility.network.nodes[node].position, accessibility.nodeClearance[node]});
    }
  }

  for (std::size_t s = 0; s < samples; ++s)
  {
    double3 point;
    PointClassification classification;
    for (std::size_t attempt = 0; attempt < resampleLimit; ++attempt)
    {
      point = unitCell.cell * double3(random.uniform(), random.uniform(), random.uniform());
      classification = accessibility.classify(point);
      if (!classification.resample) break;
    }
    if (classification.inside || classification.resample) continue;
    if (classification.accessible)
      accessiblePoints.push_back(point);
    else if (classification.poreId >= 0)
      pocketPoints[classification.poreId].push_back({point, accessibility.clearance(point)});
  }

  // Every sample here is a position for the probe's *centre*, so distances between them are already in
  // those terms and a radius read off them needs no further allowance for the probe's size. What does
  // need allowing for is the resolution of the sampling, and these are the two lengths that set it.
  //
  // The first is the mean spacing of the samples, the finest detail the sampling can resolve. A sphere
  // reaches this far past the outermost point it covers, so that the point is inside it rather than on
  // it, and a sphere thinner than this is not written at all: it would block less than the volume of a
  // single sample.
  double resolution = std::cbrt(unitCell.volume / static_cast<double>(samples));

  // The second is the mean spacing of the accessible samples alone, which is how far the distance to
  // the nearest of them can overstate the distance to the accessible region itself. It is held off the
  // cap below. The samples were thrown over the whole cell, so the ones that landed in the accessible
  // region are as dense there as the sampling is everywhere, and their spacing is the resolution above:
  // the cell's volume over their own count is not it, being larger by the cube root of the accessible
  // fraction, and a margin of that size held every pocket's spheres short of the channel by the more the
  // less of the cell was accessible. Both lengths fall away as the sampling densifies, which is what keeps
  // the radii a property of the structure rather than of the number of samples drawn.
  double channelMargin = accessiblePoints.empty() ? 0.0 : resolution;

  for (auto& [poreId, points] : pocketPoints)
  {
    // Deepest point first, so each pocket is covered from the inside out and the widest sphere is placed
    // while there is still the most left to cover.
    std::sort(points.begin(), points.end(),
              [](const PocketPoint& a, const PocketPoint& b) { return a.clearance > b.clearance; });

    std::vector<char> covered(points.size(), 0);
    bool first = true;
    for (std::size_t i = 0; i < points.size(); ++i)
    {
      if (covered[i] != 0) continue;
      const double3 center = points[i].position;

      // Refuse the sphere if this point turns out to be in a channel after all. The pocket it was
      // assigned to came from the diagram's connectivity, and where that is wrong -- a strongly
      // degenerate diagram can leave a stretch of channel joined to nothing and so counted as a pocket
      // -- a sphere here would block part of the pore. The free ball of an accessible node holding the
      // point settles it against the diagram, since the ball is free space and connected. Only points
      // that would otherwise become sphere centres are checked, which is a few hundred at most.
      if (accessibility.provablyAccessible(center))
      {
        covered[i] = 1;
        continue;
      }

      double furthestPocket = 0.0;
      for (std::size_t j = i; j < points.size(); ++j)
      {
        if (covered[j] == 0)
          furthestPocket = std::max(furthestPocket, periodicDistance(unitCell, center, points[j].position));
      }

      double closestChannel = std::numeric_limits<double>::max();
      for (const double3& p : accessiblePoints)
        closestChannel = std::min(closestChannel, periodicDistance(unitCell, center, p));

      // Reaching the outermost point left to cover is all that is wanted, and there is nothing to gain
      // by going further. Among the bare atoms the cavity goes on a probe radius past the outermost
      // position of the probe's centre, which is the allowance.
      double wanted = furthestPocket + resolution + bareAllowance;

      // A sphere may not reach a position the probe can occupy from a channel, or the simulation loses
      // part of its pore rather than a pocket. Nothing else constrains it: swallowing the atoms around
      // the pocket is harmless, and so is swallowing a neighbouring pocket, since no molecule belongs in
      // either. That is why a pocket with no channel anywhere in the structure gets a single sphere over
      // the whole of it.
      double admissible = accessiblePoints.empty() ? std::numeric_limits<double>::max()
                                                   : closestChannel - channelMargin - bareAllowance;

      // The samples say where the channel is only as finely as they fall, and a channel can be too thin to hold any:
      // a passage a few hundredths of an Ångström wide in the positions of the probe's centre, or any channel at all
      // where few points are thrown. With no accessible sample there was no limit, and with none in that passage none
      // from it, and the sphere went on to the far end of its pocket straight across the channel. The diagram has
      // every channel however thin, as it has every pocket: the free balls at its accessible vertices and the
      // passages between them are positions the probe reaches, with no margin to allow for, and no sphere is taken
      // into them. (Looked for no further than the sphere is wanted, which is as far as it goes in any case.) A
      // structure with no channel has no such vertex, and its pockets keep their one sphere over the whole of each.
      admissible = std::min(admissible, channelGraphLimit(accessibility, center, wanted, bareAllowance));

      // Whatever the two above say, a sphere of the clearance at the centre is always safe among the
      // positions of the probe's centre: it holds no atom, so it lies in the free space, and being
      // connected it cannot cross the neck that made this a pocket, so it is inside the pocket by
      // construction. That floor is what keeps a pocket from being abandoned when the sampling puts an
      // accessible point improbably close to its centre.
      //
      // Among the bare atoms the same argument gives the clearance less the allowance. No position the
      // probe can take from a channel is nearer than the clearance, and the ball of the probe about it
      // comes the allowance nearer. The floor used to be the clearance and the allowance together, which
      // is the room among the bare atoms: but those are open where the wall is shut to the probe only, and
      // through such a window the sphere reached into the channel, past the limit just worked out.
      double radius = std::max(points[i].clearance - bareAllowance, std::min(wanted, admissible));

      // How far the sphere reaches among the positions of the probe's centre, which is what the points
      // are. Among the bare atoms a position stands for the whole ball of the probe's radius about it, the
      // cavity going on that far past it, and the sphere holds that ball only where the position is the
      // allowance short of the sphere's surface. So that is how far the sphere counts, below, both for
      // whether it is worth writing and for which points it has dealt with. With no allowance it is the
      // radius.
      double reach = radius - bareAllowance;

      // a sphere of no radius blocks nothing (the first sphere of a pocket is otherwise written whatever its size)
      if (!(radius > 0.0))
      {
        covered[i] = 1;
        continue;
      }

      // Near the rim of a pocket there is no room for a sphere worth writing, and the classification
      // there is the least certain anyway. Leaving those points uncovered is what bounds the count: the
      // clearance falls to zero at the boundary, so insisting on covering the last of it would take
      // unboundedly many ever smaller spheres. What is given up are positions where the probe is already
      // touching an atom. The first sphere of a pocket is exempt, since a pocket narrow throughout is
      // still a pocket and closing it is the whole point.
      //
      // It is the reach that is held to the resolution and not the radius. A sphere among the bare atoms
      // that deals with any position at all is thicker than the allowance, so its radius would pass every
      // time, and a sphere at each point of the rim then follows, as near to the last as the samples are to
      // each other: sites a diagram is then asked to tell apart. Held to its reach, a sphere written deals
      // with every point within a sample's spacing of it, and no later centre is nearer than that.
      if (reach < resolution && !first)
      {
        covered[i] = 1;
        continue;
      }
      first = false;

      spheres.push_back(BlockingSphere{double3::fract(unitCell.inverseCell * center), radius});

      // A point is dealt with once its whole ball is inside the sphere. Counting it as soon as the point
      // itself was inside left, wherever the channel had held the sphere short, a rind of the cavity as
      // thick as the allowance outside every sphere: the points in the last of the sphere were struck off
      // with their balls standing out of it, and nothing was ever centred there to take them in.
      for (std::size_t j = i; j < points.size(); ++j)
      {
        if (covered[j] == 0 && periodicDistance(unitCell, center, points[j].position) < reach) covered[j] = 1;
      }
    }
  }

  return spheres;
}

void writeBlockingSpheres(const std::string& frameworkName, const std::string& diagramName,
                          const std::string& probeName, double probeRadius,
                          const std::vector<BlockingSphere>& spheres, const std::vector<PocketGeometry>& pockets,
                          const std::string& fallbackReason)
{
  writeBlockFile(frameworkName, spheres);

  std::ofstream report;
  report.open(std::format("{}.{}.block.txt", frameworkName, diagramName));
  std::print(report, "# Blocking spheres ({}, {})\n", diagramName,
             fallbackReason.empty() ? "measured" : "sampled");
  std::print(report, "# Crystal: {}\n", frameworkName);
  std::print(report, "# Probe atom: {} radius: {} [Å]\n", probeName, probeRadius);
  std::print(report, "# Spheres written to {}.block: {}\n", frameworkName, spheres.size());
  if (!fallbackReason.empty())
  {
    std::print(report, "# The measured pockets were refused ({}); the spheres are sampled\n", fallbackReason);
  }
  else
  {
    std::print(report, "# One sphere per pocket, at the centroid of the pocket. Two radii are measured for the\n");
    std::print(report, "# centre of the probe:\n");
    std::print(report, "#   `covering`, how far the pocket's own wall gets from that centre, which holds all\n");
    std::print(report, "#     positions of the probe in the pocket; and\n");
    std::print(report, "#   `channel`, how near the boundary of the accessible void comes, past which a sphere\n");
    std::print(report, "#     would block part of a pore. `none` where the structure has no channel at all.\n");
    std::print(report, "# Both are extrema over the same patches of the same surfaces, in closed form.\n");
    std::print(report, "# `radius` is the sphere written for a simulation. It blocks the whole cavity up to the\n");
    std::print(report, "# atoms: the covering radius plus that of the probe, but no further than the channel\n");
    std::print(report, "# radius less that of the probe, and never less than the lesser of the two measured radii.\n");
    // The mark on a line was `capped short of the pocket` where the pocket of the probe's centre is not covered. Both
    // routes that write this table refuse such a split first (`blockingSpheresRefused`), so the mark was never
    // printed, while the case that does reach the table had none: a sphere that a channel holds short of the atoms.
    // That one is `bareSphereHoldsThePocket` failing, which is exactly where `cavityBlockingRadius` is less than the
    // covering radius and the probe's together. A report without such a pocket reads as it did.
    const auto heldShort = [&](const PocketGeometry& pocket)
    { return pocket.coversPocket() && !bareSphereHoldsThePocket(pocket, probeRadius); };
    const std::size_t numberHeldShort = static_cast<std::size_t>(std::ranges::count_if(pockets, heldShort));
    if (numberHeldShort > 0)
    {
      std::print(report, "# {} of {} pockets are marked `held short of the atoms by a channel`: a channel is nearer\n",
                 numberHeldShort, pockets.size());
      std::print(report, "# than the covering radius and twice the probe's. The sphere holds every position of the\n");
      std::print(report, "# centre of the probe and leaves a shell of the cavity, at most the radius of the probe\n");
      std::print(report, "# thick, open to atoms smaller than the probe.\n");
    }
    std::print(report, "#     s_a         s_b         s_c      volume [Å³]  covering [Å]  channel [Å]  radius [Å]\n");
    for (const PocketGeometry& pocket : pockets)
    {
      std::print(report, "Sphere: {:11.7f} {:11.7f} {:11.7f} {:11.5f} {:9.4f} {:>12} {:9.4f}{}\n",
                 pocket.centreFractional.x, pocket.centreFractional.y, pocket.centreFractional.z, pocket.volume,
                 pocket.coveringRadius, pocket.hasChannel() ? std::format("{:9.4f}", pocket.channelRadius) : "none",
                 cavityBlockingRadius(pocket, probeRadius),
                 !pocket.coversPocket() ? "  (capped short of the pocket)"
                 : heldShort(pocket)    ? "  (held short of the atoms by a channel)"
                                        : "");
    }
  }
  report.close();
}


void VoronoiBlockingSpheres::compute(const PairInteractions& interactions, const Crystal& framework,
                                     std::string probePseudoAtom, std::optional<std::size_t> numberOfSamples)
{
  std::optional<std::size_t> probeType = interactions.findType(probePseudoAtom);
  if (!probeType.has_value())
  {
    throw std::runtime_error("VoronoiBlockingSpheres: Unknown probe-atom type\n");
  }
  std::vector<double3> fractionalPositions;
  std::vector<double> radii;
  for (const CrystalAtom& atom : framework.atoms)
  {
    fractionalPositions.push_back(framework.unitCell.inverseCell * atom.position);
    std::size_t type = atom.type;
    radii.push_back(interactions.radius(type));
  }

  compute(framework.unitCell, fractionalPositions, radii, interactions.radius(probeType.value()),
          numberOfSamples);
}

void VoronoiBlockingSpheres::compute(const UnitCell& unitCell, const std::vector<double3>& fractionalPositions,
                                     const std::vector<double>& radii, double probeRadius,
                                     std::optional<std::size_t> numberOfSamples)
{
  this->probeRadius = probeRadius;
  // (an object used a second time kept the pockets of the first when the second fell back to sampling)
  measured = false;
  pockets.clear();

  PoreAccessibility accessibility =
      PoreAccessibility::create(unitCell, fractionalPositions, radii, probeRadius);

  double volume = unitCell.volume;

  // The pockets come from the surface around them, which also says how far each may be blocked. Sampling is
  // what is left where that has to be refused: for the reasons the void fraction's division is refused, which
  // are surface the decomposition could not place and boundaries that did not close, or for the one reason
  // particular to a sphere, a centre that turns out to lie in a channel, or the one particular to a single
  // sphere, a pocket that reaches further from its centre than the nearest channel is.
  ExactVoidSplit split = exactVoidSplitByComponents(accessibility, volume);
  fallbackReason = blockingSpheresRefused(split);
  if (fallbackReason.empty())
  {
    measured = true;
    pockets = split.pockets;
    spheres = exactBlockingSpheres(split);
    cavities = cavityBlockingSpheres(split, probeRadius);
  }
  else
  {
    std::size_t samples = numberOfSamples.value_or(static_cast<std::size_t>(200.0 * volume));
    spheres = computeBlockingSpheres(accessibility, samples);
    cavities = cavityBlockingSpheres(accessibility, samples, probeRadius, spheres);
  }
}

void VoronoiBlockingSpheres::run(const PairInteractions& interactions, const Crystal& framework,
                                 std::string probePseudoAtom, std::optional<std::size_t> numberOfSamples)
{
  compute(interactions, framework, probePseudoAtom, numberOfSamples);

  writeBlockingSpheres(framework.name, "voronoi", probePseudoAtom, probeRadius, cavities, pockets, fallbackReason);
}
