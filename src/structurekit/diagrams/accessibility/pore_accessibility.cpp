module;

module pore_accessibility;

import std;

import finite_value;
import int3;
import double3;
import double3x3;
import unit_cell;
import voronoi_network;
import channel_analysis;

// Splits a possibly out-of-range bin coordinate into a wrapped bin index and the periodic
// image it came from.
std::pair<int, int> binAndImage(int coordinate, int gridExtent)
{
  int image = (coordinate >= 0) ? coordinate / gridExtent : -((-coordinate + gridExtent - 1) / gridExtent);
  return {coordinate - image * gridExtent, image};
}

int3 binOfFractional(const double3& fractional, const int3& gridSize)
{
  // (clamped from below as well: a fractional coordinate that was not wrapped indexed before the first bin)
  return int3(std::clamp(static_cast<int>(fractional.x * static_cast<double>(gridSize.x)), 0, gridSize.x - 1),
              std::clamp(static_cast<int>(fractional.y * static_cast<double>(gridSize.y)), 0, gridSize.y - 1),
              std::clamp(static_cast<int>(fractional.z * static_cast<double>(gridSize.z)), 0, gridSize.z - 1));
}

// A fractional position split into the cell it is in and the place in that cell, so that the two always add up
// to it. Taken apart as the floor and as double3::fract, they do not for a coordinate just below zero (from
// -2^-54, which is where an atom on a face of the cell lands after a round trip through a skewed cell): the floor
// is -1, and the place 1 - 2^-54 rounds to 1 and is put back to 0 by fract, so that the point was held to be one
// cell away from where it was wrapped to.
double3 wrapFractional(const double3& unwrapped, int3& wrap)
{
  auto component = [](double value, std::int32_t& cellIndex)
  {
    const double floor = std::floor(value);
    double place = value - floor;
    cellIndex = static_cast<std::int32_t>(floor);
    if (place >= 1.0)
    {
      place = 0.0;
      ++cellIndex;
    }
    return place;
  };
  double3 fractional;
  fractional.x = component(unwrapped.x, wrap.x);
  fractional.y = component(unwrapped.y, wrap.y);
  fractional.z = component(unwrapped.z, wrap.z);
  return fractional;
}

PoreAccessibility PoreAccessibility::create(const UnitCell& unitCell,
                                                  const std::vector<double3>& fractionalPositions,
                                                  const std::vector<double>& radii, double probeRadius)
{
  // Inflate atoms by the probe radius; the network's node radii then measure the room
  // available to the probe's centre.
  // One radius to an atom. No radii at all are atoms of no radius, as the network takes them, and they are inflated
  // like any others: handed on as no radii, the probe was not in the network (points for its centre) at all. Any
  // other number of them is a mistake of the caller, and the queries read the radius of every atom.
  if (!radii.empty() && radii.size() != fractionalPositions.size())
  {
    throw std::invalid_argument(std::format("PoreAccessibility: {} radii for {} atoms", radii.size(),
                                            fractionalPositions.size()));
  }
  std::vector<double> inflatedRadii(fractionalPositions.size(), probeRadius);
  for (std::size_t i = 0; i < radii.size(); ++i) inflatedRadii[i] = radii[i] + probeRadius;

  return createFromNetwork(VoronoiNetwork::create(unitCell, fractionalPositions, inflatedRadii), Metric::Power,
                           probeRadius);
}

PoreAccessibility PoreAccessibility::createFromNetwork(VoronoiNetwork network, Metric metric, double probeRadius)
{
  PoreAccessibility accessibility;
  const UnitCell unitCell = network.unitCell;
  // a cell without volume has bins of no width, and the walks over shells of bins, which stop once a shell is
  // further off than what they look for, would never stop
  if (!(unitCell.volume > 0.0))
  {
    throw std::invalid_argument("PoreAccessibility: the unit cell has no volume");
  }
  // every query reads the radius of each atom it finds in the bins, and the vectors to the nodes of its cell
  if (network.atomRadii.size() != network.atomPositionsFractional.size() ||
      network.atomNodeVectors.size() != network.atomPositionsFractional.size())
  {
    throw std::invalid_argument(std::format(
        "PoreAccessibility: a network of {} atoms with {} radii and the nodes of {} cells",
        network.atomPositionsFractional.size(), network.atomRadii.size(), network.atomNodeVectors.size()));
  }
  accessibility.unitCell = unitCell;
  accessibility.metric = metric;
  accessibility.probeRadius = probeRadius;
  accessibility.atomRadii = network.atomRadii;
  accessibility.maximumAtomRadius =
      network.atomRadii.empty() ? 0.0 : *std::max_element(network.atomRadii.begin(), network.atomRadii.end());
  accessibility.network = std::move(network);

  // With inflated atoms, any node with positive radius has room for the probe centre, so
  // channels are detected at probe radius zero.
  accessibility.channels = ChannelAnalysis::compute(accessibility.network, 0.0);

  accessibility.nodeAccessible.assign(accessibility.network.nodes.size(), 0);
  for (std::size_t i = 0; i < accessibility.network.nodes.size(); ++i)
  {
    std::int32_t poreId = accessibility.channels.nodePoreId[i];
    if (poreId >= 0 && accessibility.channels.pores[static_cast<std::size_t>(poreId)].isChannel)
    {
      accessibility.nodeAccessible[i] = 1;
    }
  }

  // The atoms brought into the home cell, as the nodes are below: a bin says which part of the cell an atom is in
  // only for the copy of the atom that lies in the cell, and the walks over the shells of bins end once a shell is
  // further off than what they look for, which they know from the bins alone. The builders of the networks wrap
  // the positions they are given, but a network need not have come from one of them. An atom outside the cell was
  // put in the bin at the edge its coordinate was clamped to and kept its position: in a bin it did not lie in, so
  // that the walks ended before they came to it, and it was missing from the clearance, the neighbours and the
  // overlaps of the points next to its copy in the cell.
  std::vector<double3> homeFractional;
  homeFractional.reserve(accessibility.network.atomPositionsFractional.size());
  accessibility.atomPositions.reserve(accessibility.network.atomPositionsFractional.size());
  for (const double3& fractional : accessibility.network.atomPositionsFractional)
  {
    homeFractional.push_back(double3::fract(fractional));
    accessibility.atomPositions.push_back(unitCell.cell * homeFractional.back());
  }

  // Cell list over the fractional unit cube (same construction as SKVoronoi): roughly
  // four atoms per bin, bin counts proportional to the perpendicular widths so that the
  // bins are approximately metrically cubic.
  const double3x3 cell = unitCell.cell;
  double volume = unitCell.volume;
  double3 a = double3(cell[0].x, cell[0].y, cell[0].z);
  double3 b = double3(cell[1].x, cell[1].y, cell[1].z);
  double3 c = double3(cell[2].x, cell[2].y, cell[2].z);
  double3 perpendicularWidths = double3(volume / double3::cross(b, c).length(),
                                        volume / double3::cross(c, a).length(),
                                        volume / double3::cross(a, b).length());
  std::size_t numberOfAtoms = accessibility.atomPositions.size();
  double targetBinSize = std::cbrt(volume / std::max(1.0, static_cast<double>(numberOfAtoms) / 4.0));
  // (and no more bins than atoms, see 'UnitCell::binCounts')
  accessibility.gridSize = unitCell.binCounts(targetBinSize, numberOfAtoms);
  accessibility.minimumBinWidth =
      std::min({perpendicularWidths.x / static_cast<double>(accessibility.gridSize.x),
                perpendicularWidths.y / static_cast<double>(accessibility.gridSize.y),
                perpendicularWidths.z / static_cast<double>(accessibility.gridSize.z)});
  // (the searches go outward shell by shell, each as many of these widths away, until what they look for cannot be
  // further off: with a width that is nought or no number they never get there)
  if (!isFiniteValue(accessibility.minimumBinWidth) || !(accessibility.minimumBinWidth > 0.0))
  {
    throw std::invalid_argument("PoreAccessibility: the unit cell is too flat or too large to bin");
  }

  const int3 gridSize = accessibility.gridSize;
  accessibility.bins.assign(static_cast<std::size_t>(gridSize.x) * static_cast<std::size_t>(gridSize.y) *
                                static_cast<std::size_t>(gridSize.z),
                            {});
  for (std::size_t i = 0; i < numberOfAtoms; ++i)
  {
    int3 bin = binOfFractional(homeFractional[i], gridSize);
    accessibility.bins[UnitCell::binIndex(bin.x, bin.y, bin.z, gridSize)].push_back(i);
  }

  // Needs the cell list, so it comes last.
  accessibility.nodeClearance.reserve(accessibility.network.nodes.size());
  for (const VoronoiNode& node : accessibility.network.nodes)
  {
    accessibility.nodeClearance.push_back(accessibility.clearance(node.position));
  }

  // The nodes into the same bins, for the containment test. Nodes too narrow for the probe are left out:
  // they carry no pore and so can say nothing about a point that lands in one of them.
  accessibility.wrappedNodePositions.reserve(accessibility.network.nodes.size());
  for (const VoronoiNode& node : accessibility.network.nodes)
  {
    accessibility.wrappedNodePositions.push_back(unitCell.cell * double3::fract(unitCell.inverseCell * node.position));
  }
  accessibility.nodeBins.assign(accessibility.bins.size(), {});
  accessibility.nodeBinMaximumClearance.assign(accessibility.bins.size(), 0.0);
  for (std::size_t i = 0; i < accessibility.network.nodes.size(); ++i)
  {
    if (accessibility.channels.nodePoreId[i] < 0) continue;
    int3 bin = binOfFractional(unitCell.inverseCell * accessibility.wrappedNodePositions[i], gridSize);
    std::size_t index = UnitCell::binIndex(bin.x, bin.y, bin.z, gridSize);
    accessibility.nodeBins[index].push_back(i);
    accessibility.nodeBinMaximumClearance[index] =
        std::max(accessibility.nodeBinMaximumClearance[index], accessibility.nodeClearance[i]);
    accessibility.maximumNodeClearance = std::max(accessibility.maximumNodeClearance, accessibility.nodeClearance[i]);
  }

  return accessibility;
}

PointClassification PoreAccessibility::classify(const double3& point) const
{
  PointClassification classification;

  // Work with the wrapped point; the configuration is periodic so the classification of
  // the wrapped point equals that of the original. The translation that wrapping removed is kept, since
  // the frame the answer refers to is the caller's point and not the wrapped one.
  double3 unwrappedFractional = unitCell.inverseCell * point;
  int3 wrap(0, 0, 0);
  double3 fractional = wrapFractional(unwrappedFractional, wrap);
  double3 wrappedPoint = unitCell.cell * fractional;
  const int3 pointBin = binOfFractional(fractional, gridSize);

  // The pore of the node that decides the point, and the lift of that pore the point sits next to: the copy of
  // the pore that the deciding copy of the node is in, 'toNode' being the way from the wrapped point to that
  // copy. Each test below decides by one copy of a node, the one whose ball holds the point, the one the point
  // sees past its nearest atom, or the one whose ball comes nearest, and what puts the point in the pore of the
  // node puts it in that copy of the pore.
  //
  // The lift was looked for again once the pore was known, as that of the copy with a ball that comes nearest to
  // holding the point ('nearestLift'). For a point no ball holds, in a corner of a pocket by the wall it shares
  // with the next copy, that can be a lobe of the next copy across the wall and not the cavity the point was
  // decided by, and its piece of the surface was carried a lattice vector away from the rest of the pocket.
  auto decideFrom = [&](std::size_t nodeIndex, const double3& toNode)
  {
    classification.accessible = nodeAccessible[nodeIndex] != 0;
    classification.poreId = channels.nodePoreId[nodeIndex];
    // The lift is that of a bounded pore. A channel has none (it runs on into its own copies, and the offset
    // "says nothing" of it), and nothing reads one.
    const bool bounded = classification.poreId >= 0 &&
                         !channels.pores[static_cast<std::size_t>(classification.poreId)].isChannel;
    int3 lift(0, 0, 0);
    if (bounded && nodeIndex < channels.nodeLatticeOffset.size())
    {
      // where the node sits in the lift the pore is assembled in; the deciding copy is a lattice vector from it
      // (to the distance that vertices are merged into a node at). That vector is the one that leaves the shortest
      // difference. The three fractions of the difference rounded one by one are not that vector in a sheared cell,
      // where a small distance can be more than half of a fraction: with a = (5, 0, 0) and b = (145, 5, 0) the
      // 0.09 Angstrom along y that a merged node can be off is 0.52 of a, and the copy was put a cell vector away.
      const int3& offset = channels.nodeLatticeOffset[nodeIndex];
      const double3 assembled = network.nodes[nodeIndex].position +
                                unitCell.cell * double3(static_cast<double>(offset.x), static_cast<double>(offset.y),
                                                        static_cast<double>(offset.z));
      lift = unitCell.translationToShortestImage(wrappedPoint + toNode - assembled);
    }
    classification.latticeOffset = -lift - wrap;
  };

  // With no atoms there is no cell for the point to fall in and no atom for it to be inside, and the walk
  // below, which goes on until it has found an atom and no nearer one can follow, would never return. All
  // that is left to ask is whether a node's free ball holds the point, and a network of no atoms has no
  // nodes either unless it was made by hand; failing that there is nothing to decide it with.
  if (atomPositions.empty())
  {
    double3 toHolder(0.0, 0.0, 0.0);
    if (std::optional<std::size_t> holder = containingNode(wrappedPoint, false, &toHolder); holder.has_value())
      decideFrom(holder.value(), toHolder);
    else
      classification.resample = true;
    return classification;
  }

  // The cell containing the point is the one nearest in the metric the network's cells are cut by:
  // the power distance |x-x_i|^2 - r_i^2 for a radical diagram, the clearance |x-x_i| - r_i for an
  // Apollonius diagram. Picking the Euclidean-nearest atom instead can land on a site whose cell is
  // empty, which either diagram allows, leaving no vertices for the line-of-sight test below.
  //
  // Search via the cell list: walk bin shells outward (wrapping periodically); all atoms in
  // shell k are at least (k-1)·(minimum bin width) away, so their distance in either metric is at
  // least what that bound gives, and the walk stops once that lower bound exceeds the best found.
  std::size_t nearestAtom = 0;
  double nearestDistance = std::numeric_limits<double>::max();
  double3 nearestDelta(0.0, 0.0, 0.0);
  bool found = false;
  for (int k = 0;; ++k)
  {
    double lowerBound = static_cast<double>(k - 1) * minimumBinWidth;
    double reachable = (metric == Metric::Power) ? lowerBound * lowerBound - maximumAtomRadius * maximumAtomRadius
                                                 : lowerBound - maximumAtomRadius;
    if (k > 0 && found && lowerBound > 0.0 && reachable > nearestDistance) break;

    for (int ox = -k; ox <= k; ++ox)
    {
      for (int oy = -k; oy <= k; ++oy)
      {
        for (int oz = -k; oz <= k; ++oz)
        {
          if (std::max({std::abs(ox), std::abs(oy), std::abs(oz)}) != k) continue;

          auto [bx, lx] = binAndImage(pointBin.x + ox, gridSize.x);
          auto [by, ly] = binAndImage(pointBin.y + oy, gridSize.y);
          auto [bz, lz] = binAndImage(pointBin.z + oz, gridSize.z);

          double3 imageShift =
              unitCell.cell * double3(static_cast<double>(lx), static_cast<double>(ly), static_cast<double>(lz)) -
              wrappedPoint;

          for (std::size_t j : bins[UnitCell::binIndex(bx, by, bz, gridSize)])
          {
            double3 delta = atomPositions[j] + imageShift;
            double distance = (metric == Metric::Power) ? double3::dot(delta, delta) - atomRadii[j] * atomRadii[j]
                                                        : delta.length() - atomRadii[j];
            if (distance < nearestDistance)
            {
              nearestDistance = distance;
              nearestAtom = j;
              nearestDelta = delta;
              found = true;
            }
          }
        }
      }
    }
  }
  double3 nearestAtomImage = wrappedPoint + nearestDelta;  // nearest periodic image of the atom

  // A negative distance in either metric means the point lies inside that inflated atom, and it is inside where
  // it is so by more than 1e-8 A. That is a length, and it was held against the distance of the metric, which
  // for the radical diagram is the square of a length, |x - x_i|^2 - r_i^2: a depth of 1e-8 / (2 r) A for an atom
  // of radius r, and none at all for a site of a radius below 1e-4 A, whose own centre was outside it. The depth
  // is asked as a length there, over all atoms (the nearest in the power is not the one a point is deepest in),
  // as 'clearance' and 'overlapsAtom' have it.
  const bool insideAnAtom = metric == Metric::Power
                                ? nearestDistance < 0.0 && clearance(wrappedPoint) < -1.0e-8
                                : nearestDistance < -1.0e-8;
  if (insideAnAtom)
  {
    classification.inside = true;
    return classification;
  }

  // A node whose free ball holds the point settles the question outright, so that is asked first. It is
  // the only test here that proves rather than infers, and asking it second was how the Apollonius route
  // came to write blocking spheres in the middle of a channel in YFI: a point with over an \si{\angstrom}
  // of room to spare, held by any number of channel nodes, was handed to a pocket because the diagram's
  // account of which nodes surround the nearest atom is incomplete on a strongly degenerate structure.
  double3 toHolder(0.0, 0.0, 0.0);
  if (std::optional<std::size_t> holder = containingNode(wrappedPoint, false, &toHolder); holder.has_value())
  {
    decideFrom(holder.value(), toHolder);
    return classification;
  }

  // Line-of-sight test against the Voronoi nodes of the nearest atom's cell, for the points no ball
  // holds: those nearer to an atom than any node has room, which is most of a surface-area sweep.
  //
  // A node too narrow for the probe carries no pore and is passed over here as it is in the two other
  // tests. Geometry all but does that already: a vertex beyond the point as seen from the atom is further
  // from the atom than the point is, so outside that atom, and a vertex of an atom's cell that is outside
  // its own atom is outside every atom and has room. What geometry does not cover is a node several
  // vertices were merged into, which has the least room of them and may have none while the cell's own
  // vertex still has a little. A point in the sliver between was then decided by a node of no pore, and
  // came back as void that is in no pore at all, which nothing downstream has a place for.
  double3 sampleRay = wrappedPoint - nearestAtomImage;
  double bestDistanceSquared = std::numeric_limits<double>::max();
  bool decided = false;
  std::size_t bestNode = 0;
  double3 toBestNode(0.0, 0.0, 0.0);
  for (const auto& [nodeIndex, vertexRelative] : network.atomNodeVectors[nearestAtom])
  {
    if (channels.nodePoreId[nodeIndex] < 0) continue;
    double3 nodePosition = nearestAtomImage + vertexRelative;
    double3 otherRay = wrappedPoint - nodePosition;
    double distanceSquared = double3::dot(otherRay, otherRay);

    if (double3::dot(sampleRay, otherRay) <= 0.0 && distanceSquared < bestDistanceSquared)
    {
      bestDistanceSquared = distanceSquared;
      bestNode = nodeIndex;
      toBestNode = -otherRay;
      decided = true;
    }
  }
  if (decided)
  {
    decideFrom(bestNode, toBestNode);
    return classification;
  }

  // In a compact cage every node of the cell can sit forward of the sample point, and then nothing
  // passes the test above. What settles it then is the node whose own free ball comes nearest to holding
  // the point: distance to the node, less the room for the probe's centre there. A point inside such a
  // ball is provably in the same channel or pocket as its node, the ball being free and connected, so
  // the measure is negative exactly when the answer is certain and otherwise says by how much it falls
  // short. Every node is a candidate, not just those of the nearest atom's cell, because on a strongly
  // degenerate diagram the cell of an atom lining a cage need not carry any of that cage's nodes -- and
  // then a search confined to the cell can only return a node in the channel next door.
  //
  // What this replaces is the nearest node of the cell, taken with no regard for how much room it has.
  // That guess went wrong in one direction: the nearest node of an atom in the wall between a cage and a
  // channel is as likely to be on the channel side as not, so a sealed cage was reported as reachable
  // and its pocket never blocked. It is the whole reason the Apollonius route lost LTA's sodalite cage.
  // Drawing another point instead is no answer either: the points that cannot be decided are the ones
  // inside cages, so replacing them costs a cage the volume it should have been counted for.
  //
  // This runs over every node and only points that get this far pay for it, which is few enough that it
  // does not show in the cost of a sweep.
  double bestReach = std::numeric_limits<double>::max();
  std::size_t reachNode = 0;
  double3 toReachNode(0.0, 0.0, 0.0);
  for (std::size_t nodeIndex = 0; nodeIndex < network.nodes.size(); ++nodeIndex)
  {
    if (channels.nodePoreId[nodeIndex] < 0) continue;  // too narrow for the probe, so it says nothing
    double3 delta = unitCell.applyPeriodicBoundaryConditions(wrappedPoint - network.nodes[nodeIndex].position);
    double reach = delta.length() - nodeClearance[nodeIndex];
    if (reach < bestReach)
    {
      bestReach = reach;
      reachNode = nodeIndex;
      toReachNode = -delta;
      decided = true;
    }
  }

  if (decided)
  {
    decideFrom(reachNode, toReachNode);
    return classification;
  }

  // No node anywhere has room for the probe, so there is nothing here to decide it with.
  classification.resample = true;
  return classification;
}

std::optional<std::size_t> PoreAccessibility::containingNode(const double3& point, bool accessibleOnly,
                                                             double3* toNode) const
{
  // No nodes, no ball to hold the point; and a classifier that was never built has no bins to look in.
  if (network.nodes.empty() || nodeBins.empty()) return std::nullopt;
  // With no atoms every active node's free ball contains the entire periodic cell.
  if (atomPositions.empty())
  {
    for (std::size_t i = 0; i < network.nodes.size(); ++i)
    {
      if (channels.nodePoreId[i] >= 0 && (!accessibleOnly || nodeAccessible[i]))
      {
        if (toNode) *toNode = unitCell.applyPeriodicBoundaryConditions(network.nodes[i].position - point);
        return i;
      }
    }
    return std::nullopt;
  }

  double3 fractional = double3::fract(unitCell.inverseCell * point);
  double3 wrappedPoint = unitCell.cell * fractional;
  const int3 pointBin = binOfFractional(fractional, gridSize);

  std::optional<std::size_t> best;
  double deepest = 0.0;
  for (int k = 0;; ++k)
  {
    // Nothing in shell k is nearer than this, so once even the largest free ball anywhere falls short of
    // it there is nothing left to find.
    double lowerBound = static_cast<double>(k - 1) * minimumBinWidth;
    if (k > 0 && lowerBound >= maximumNodeClearance) break;

    for (int ox = -k; ox <= k; ++ox)
    {
      for (int oy = -k; oy <= k; ++oy)
      {
        for (int oz = -k; oz <= k; ++oz)
        {
          if (std::max({std::abs(ox), std::abs(oy), std::abs(oz)}) != k) continue;

          auto [bx, lx] = binAndImage(pointBin.x + ox, gridSize.x);
          auto [by, ly] = binAndImage(pointBin.y + oy, gridSize.y);
          auto [bz, lz] = binAndImage(pointBin.z + oz, gridSize.z);
          std::size_t index = UnitCell::binIndex(bx, by, bz, gridSize);
          if (nodeBinMaximumClearance[index] <= lowerBound) continue;

          double3 imageShift =
              unitCell.cell * double3(static_cast<double>(lx), static_cast<double>(ly), static_cast<double>(lz)) -
              wrappedPoint;

          for (std::size_t nodeIndex : nodeBins[index])
          {
            if (accessibleOnly && nodeAccessible[nodeIndex] == 0) continue;
            double3 delta = wrappedNodePositions[nodeIndex] + imageShift;
            double reach = delta.length() - nodeClearance[nodeIndex];
            if (reach < deepest)
            {
              deepest = reach;
              best = nodeIndex;
              if (toNode) *toNode = delta;
            }
          }
        }
      }
    }
  }
  return best;
}

int3 PoreAccessibility::nearestLift(const double3& point, std::int32_t poreId) const
{
  if (poreId < 0) return int3(0, 0, 0);
  const VoronoiPore& pore = channels.pores[static_cast<std::size_t>(poreId)];

  int3 best(0, 0, 0);
  double nearest = std::numeric_limits<double>::max();
  for (std::size_t nodeIndex : pore.nodeIndices)
  {
    // Where this node sits in the lift the pore is assembled in, and the translation carrying that to the
    // copy of it nearest the point: the shortest image, which the cell finds, and which in a skewed cell is
    // not the one nearest in fractions.
    const int3& offset = channels.nodeLatticeOffset[nodeIndex];
    double3 assembled = network.nodes[nodeIndex].position +
                        unitCell.cell * double3(static_cast<double>(offset.x), static_cast<double>(offset.y),
                                                     static_cast<double>(offset.z));
    // The copy of the pore the point is in is the one whose free balls come nearest to holding it: the distance
    // to a node less the room there, the measure the classifier settles the pore by, which is negative exactly
    // where the ball holds the point. It was the distance to the centre of the node alone, and a pocket has
    // nodes of every size: a point in the wide part of a pocket, next to the wall it shares with the next copy,
    // can be nearer the centre of a small lobe of that copy across the wall than the centre of the cavity it is
    // in, and its piece of the surface was carried a lattice vector away from the rest, which leaves the
    // boundary of the pocket open.
    int3 translation(0, 0, 0);
    double distance = unitCell.shortestImage(point - assembled, &translation).length();
    if (nodeIndex < nodeClearance.size()) distance -= nodeClearance[nodeIndex];
    if (distance < nearest)
    {
      nearest = distance;
      best = translation;
    }
  }
  return best;
}

bool PoreAccessibility::provablyAccessible(const double3& point) const
{
  return containingNode(point, true).has_value();
}

double PoreAccessibility::clearance(const double3& point) const
{
  // Nothing to be near. The walk below stops once it has an atom and no shell left can hold a nearer one,
  // so with no atom at all it would not stop.
  if (atomPositions.empty()) return std::numeric_limits<double>::max();

  double3 fractional = double3::fract(unitCell.inverseCell * point);
  double3 wrappedPoint = unitCell.cell * fractional;
  const int3 pointBin = binOfFractional(fractional, gridSize);

  double best = std::numeric_limits<double>::max();
  bool found = false;
  for (int k = 0;; ++k)
  {
    // Atoms in shell k are at least (k-1)·(minimum bin width) away, so the smallest clearance they can
    // contribute is that less the largest radius; stop once even that cannot beat what is in hand.
    double lowerBound = static_cast<double>(k - 1) * minimumBinWidth;
    if (k > 0 && found && lowerBound - maximumAtomRadius > best) break;

    for (int ox = -k; ox <= k; ++ox)
    {
      for (int oy = -k; oy <= k; ++oy)
      {
        for (int oz = -k; oz <= k; ++oz)
        {
          if (std::max({std::abs(ox), std::abs(oy), std::abs(oz)}) != k) continue;

          auto [bx, lx] = binAndImage(pointBin.x + ox, gridSize.x);
          auto [by, ly] = binAndImage(pointBin.y + oy, gridSize.y);
          auto [bz, lz] = binAndImage(pointBin.z + oz, gridSize.z);

          double3 imageShift =
              unitCell.cell * double3(static_cast<double>(lx), static_cast<double>(ly), static_cast<double>(lz)) -
              wrappedPoint;

          for (std::size_t j : bins[UnitCell::binIndex(bx, by, bz, gridSize)])
          {
            double3 delta = atomPositions[j] + imageShift;
            best = std::min(best, delta.length() - atomRadii[j]);
            found = true;
          }
        }
      }
    }
  }
  return found ? best : std::numeric_limits<double>::max();
}

std::vector<std::pair<double3, double>> PoreAccessibility::neighbourAtoms(const double3& point, double reach) const
{
  if (atomPositions.empty()) return {};

  double3 fractional = double3::fract(unitCell.inverseCell * point);
  double3 wrappedPoint = unitCell.cell * fractional;
  const int3 pointBin = binOfFractional(fractional, gridSize);

  std::vector<std::pair<double3, double>> neighbours;
  for (int k = 0;; ++k)
  {
    // Nothing in shell k is nearer to the point than this, so once that passes the reach there is
    // nothing left to collect. The walk is over the shells of the same cell list the other queries
    // use, and wraps, so a reach larger than the cell returns the images as separate entries.
    double lowerBound = static_cast<double>(k - 1) * minimumBinWidth;
    if (k > 0 && lowerBound > reach) break;

    for (int ox = -k; ox <= k; ++ox)
    {
      for (int oy = -k; oy <= k; ++oy)
      {
        for (int oz = -k; oz <= k; ++oz)
        {
          if (std::max({std::abs(ox), std::abs(oy), std::abs(oz)}) != k) continue;

          auto [bx, lx] = binAndImage(pointBin.x + ox, gridSize.x);
          auto [by, ly] = binAndImage(pointBin.y + oy, gridSize.y);
          auto [bz, lz] = binAndImage(pointBin.z + oz, gridSize.z);

          double3 imageShift =
              unitCell.cell * double3(static_cast<double>(lx), static_cast<double>(ly), static_cast<double>(lz)) -
              wrappedPoint;

          for (std::size_t j : bins[UnitCell::binIndex(bx, by, bz, gridSize)])
          {
            double3 delta = atomPositions[j] + imageShift;
            if (delta.length() <= reach) neighbours.emplace_back(delta, atomRadii[j]);
          }
        }
      }
    }
  }
  return neighbours;
}


std::vector<NeighbourImage> PoreAccessibility::neighbourAtomImages(const double3& point, double reach) const
{
  if (atomPositions.empty()) return {};

  // The same walk as `neighbourAtoms`, keeping what that one drops: which atom each image is of, and
  // which image. The bin walk knows both -- the atom by its index in the bin, the image by how far the
  // shell reached outside the cell -- and the only correction is the wrap the query point itself went
  // through on the way in, since the translations are wanted relative to the point as given.
  double3 unwrappedFractional = unitCell.inverseCell * point;
  int3 wrap(0, 0, 0);
  double3 fractional = wrapFractional(unwrappedFractional, wrap);
  double3 wrappedPoint = unitCell.cell * fractional;
  const int3 pointBin = binOfFractional(fractional, gridSize);

  std::vector<NeighbourImage> neighbours;
  for (int k = 0;; ++k)
  {
    double lowerBound = static_cast<double>(k - 1) * minimumBinWidth;
    if (k > 0 && lowerBound > reach) break;

    for (int ox = -k; ox <= k; ++ox)
    {
      for (int oy = -k; oy <= k; ++oy)
      {
        for (int oz = -k; oz <= k; ++oz)
        {
          if (std::max({std::abs(ox), std::abs(oy), std::abs(oz)}) != k) continue;

          auto [bx, lx] = binAndImage(pointBin.x + ox, gridSize.x);
          auto [by, ly] = binAndImage(pointBin.y + oy, gridSize.y);
          auto [bz, lz] = binAndImage(pointBin.z + oz, gridSize.z);

          double3 imageShift =
              unitCell.cell * double3(static_cast<double>(lx), static_cast<double>(ly), static_cast<double>(lz)) -
              wrappedPoint;

          for (std::size_t j : bins[UnitCell::binIndex(bx, by, bz, gridSize)])
          {
            double3 delta = atomPositions[j] + imageShift;
            if (delta.length() > reach) continue;

            NeighbourImage neighbour;
            neighbour.delta = delta;
            neighbour.radius = atomRadii[j];
            neighbour.index = j;
            neighbour.image = int3(lx + wrap.x, ly + wrap.y, lz + wrap.z);
            neighbours.push_back(neighbour);
          }
        }
      }
    }
  }
  return neighbours;
}

bool PoreAccessibility::overlapsAtom(const double3& point, std::size_t excludedAtom) const
{
  if (atomPositions.empty()) return false;

  // The point is drawn on the home-cell image of `excludedAtom` and may spill over a face of the cell.
  // Once it is wrapped back by the lattice translation `wrap`, that image is no longer the one at lattice
  // shift zero but the one at `-wrap`, and that is the image to leave out. Leaving out shift zero instead
  // lets a sphere bury the points on its own surface that lie outside the cell, half of them by
  // round-off, and a sampled area comes out short by the part of every boundary-crossing sphere that
  // pokes out.
  double3 unwrappedFractional = unitCell.inverseCell * point;
  int3 wrap(0, 0, 0);
  double3 fractional = wrapFractional(unwrappedFractional, wrap);
  const int3 excludedImage(-wrap.x, -wrap.y, -wrap.z);
  double3 wrappedPoint = unitCell.cell * fractional;
  const int3 pointBin = binOfFractional(fractional, gridSize);

  // Only atoms within the largest inflated radius can contain the point.
  for (int k = 0;; ++k)
  {
    double lowerBound = static_cast<double>(k - 1) * minimumBinWidth;
    if (lowerBound > maximumAtomRadius) break;

    for (int ox = -k; ox <= k; ++ox)
    {
      for (int oy = -k; oy <= k; ++oy)
      {
        for (int oz = -k; oz <= k; ++oz)
        {
          if (std::max({std::abs(ox), std::abs(oy), std::abs(oz)}) != k) continue;

          auto [bx, lx] = binAndImage(pointBin.x + ox, gridSize.x);
          auto [by, ly] = binAndImage(pointBin.y + oy, gridSize.y);
          auto [bz, lz] = binAndImage(pointBin.z + oz, gridSize.z);

          double3 imageShift =
              unitCell.cell * double3(static_cast<double>(lx), static_cast<double>(ly), static_cast<double>(lz)) -
              wrappedPoint;

          for (std::size_t j : bins[UnitCell::binIndex(bx, by, bz, gridSize)])
          {
            // Ignore only the image of the atom the point was drawn on; other images of that atom must
            // still be tested when 2r exceeds a cell edge.
            if (j == excludedAtom && lx == excludedImage.x && ly == excludedImage.y && lz == excludedImage.z) continue;
            double3 delta = atomPositions[j] + imageShift;
            if (double3::dot(delta, delta) < atomRadii[j] * atomRadii[j]) return true;
          }
        }
      }
    }
  }
  return false;
}
