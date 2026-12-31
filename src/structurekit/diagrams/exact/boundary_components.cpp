module;

module exact_boundary_components;

import std;

import int3;
import double3;
import unit_cell;
import pore_accessibility;
import voronoi_channels;
import exact_sphere_sweep;

namespace
{

// Crossings closer together than this along a circle are the same crossing. Several circles through one
// point is again the ordinary case, and left alone it would leave arcs of no length between them.
constexpr double angleTolerance = 1.0e-9;

// How far in from an edge a patch is represented, where the patch is wide enough for it. Far enough that the point
// is strictly inside and the arithmetic below has a margin, and near enough to be next to that edge.
constexpr double insetAngle = 1.0e-6;


bool coveredDirection(const std::vector<SphereCircle>& circles, const double3& direction, std::size_t skipFirst,
                      std::size_t skipSecond)
{
  for (std::size_t c = 0; c < circles.size(); ++c)
  {
    if (c == skipFirst || c == skipSecond) continue;
    if (double3::dot(direction, circles[c].axis) > circles[c].cosineHalfAngle + capCoverTolerance) return true;
  }
  return false;
}


// A little way into the exposed region from the point of circle `c` at angle `t`, where that circle is exposed:
// the same point rotated away from the circle's axis, which is the direction the region lies in.
//
// By the inset above, or by half the width of the region there where that is less. The way out from the circle is
// a great circle, exposed up to where it enters the cap of another circle, or comes round to this same one from the
// other side: the region goes no further, and halfway there is the point of it with the most room to either side.
// The inset was taken whatever the width. On a sliver narrower than it (two caps that all but cover the sphere
// between them, or the corner of a patch) the point was then inside the cap across the sliver: a patch was
// represented by a point it does not hold, inside an atom, from which no path over the patch could start and which
// no pore could be found for.
double3 insetFromCircle(const std::vector<SphereCircle>& circles, std::size_t c, double t)
{
  const SphereCircle& circle = circles[c];
  const double3 outward = circle.first * std::cos(t) + circle.second * std::sin(t);
  const double3 edge = circle.direction(t);
  const double3 across = outward * circle.cosineHalfAngle - circle.axis * circle.sineHalfAngle;

  double width = 2.0 * (std::numbers::pi - circle.halfAngle);
  for (std::size_t k = 0; k < circles.size(); ++k)
  {
    if (k == c) continue;

    // The height above another axis changes along the way by no more than the angle gone, so a cap that stands
    // off by more than two insets is entered past the point where the width still matters.
    const double atEdge = double3::dot(edge, circles[k].axis);
    if (atEdge + 2.0 * insetAngle < circles[k].cosineHalfAngle) continue;

    // That height is `atEdge cos s + rise sin s`, one sinusoid, and the cap is entered where it comes up to the
    // height of the circle. Where it never does the cap is not entered at all.
    const double rise = double3::dot(across, circles[k].axis);
    const double amplitude = std::hypot(atEdge, rise);
    if (amplitude <= std::abs(circles[k].cosineHalfAngle)) continue;
    double entered = std::atan2(rise, atEdge) - std::acos(circles[k].cosineHalfAngle / amplitude);

    // Behind the start: the next time round, unless the way leads into the cap at once. The edge is then in that
    // cap already, by no more than the tolerance it was found exposed with, and there is no way into the region.
    if (entered < 0.0) entered = (rise > 0.0) ? 0.0 : entered + 2.0 * std::numbers::pi;
    width = std::min(width, entered);
  }

  const double angle = circle.halfAngle + std::min(insetAngle, 0.5 * width);
  return circle.axis * std::cos(angle) + outward * std::sin(angle);
}


struct UnionFind
{
  std::vector<std::size_t> parent;

  explicit UnionFind(std::size_t count) : parent(count)
  {
    for (std::size_t i = 0; i < count; ++i) parent[i] = i;
  }

  std::size_t find(std::size_t i)
  {
    while (parent[i] != i)
    {
      parent[i] = parent[parent[i]];
      i = parent[i];
    }
    return i;
  }

  void join(std::size_t i, std::size_t j)
  {
    std::size_t a = find(i);
    std::size_t b = find(j);
    if (a != b) parent[b] = a;
  }
};


// The circles cutting one atom's sphere, with the neighbour each belongs to, and the frame each is
// parameterised in. Returns false when some neighbour swallows the sphere whole, in which case the atom
// carries no surface at all.
bool boundingCircles(const PoreAccessibility& accessibility, std::size_t atomIndex,
                     std::vector<SphereCircle>& circles)
{
  circles.clear();
  const bool exposed =
      eachCapCoveringAtom(accessibility, atomIndex,
                          [&](const double3& axis, double cosineHalfAngle, std::size_t neighbourIndex, int3 image)
                          {
                            SphereCircle circle;
                            circle.axis = axis;
                            circle.cosineHalfAngle = cosineHalfAngle;
                            circle.halfAngle = std::acos(cosineHalfAngle);
                            circle.sineHalfAngle = std::sin(circle.halfAngle);
                            circle.neighbourIndex = neighbourIndex;
                            circle.neighbourImage = image;
                            circle.first = perpendicularTo(circle.axis);
                            circle.second = double3::cross(circle.axis, circle.first);
                            circles.push_back(circle);
                          });
  if (!exposed) return false;

  // A circle whose disc lies inside another's bounds nothing and covers nothing of its own. Dropping it is
  // no loss of an edge: the surface the two atoms share is buried under the third, on both of their spheres
  // alike, so there is no piece of boundary there to join anything across.
  pruneContainedDiscs(circles);
  return true;
}


// Where a corner sits in a circle's own list of corner angles, the angles having been merged and sorted.
std::optional<std::size_t> cornerIndex(const SphereCircle& circle, const double3& direction)
{
  double angle = circle.angleOf(direction);
  for (std::size_t i = 0; i < circle.cornerAngles.size(); ++i)
  {
    double difference = std::abs(circle.cornerAngles[i] - angle);
    difference = std::min(difference, 2.0 * std::numbers::pi - difference);
    if (difference < 1.0e-7) return i;
  }
  return std::nullopt;
}


// The arc of `circle` holding the angle `t`.
std::size_t arcHolding(const SphereCircle& circle, double t)
{
  if (circle.cornerAngles.empty()) return 0;
  for (std::size_t k = 0; k < circle.cornerAngles.size(); ++k)
  {
    double begin = circle.cornerAngles[k];
    double end = circle.cornerAngles[(k + 1) % circle.cornerAngles.size()];
    double width = end - begin;
    if (width <= 0.0) width += 2.0 * std::numbers::pi;
    double offset = t - begin;
    if (offset < 0.0) offset += 2.0 * std::numbers::pi;
    if (offset <= width) return k;
  }
  return 0;
}


// How far a direction is from being covered: the least room it has to spare against any of the circles.
// Positive is exposed, and the larger it is the further into the open the direction points.
double exposureMargin(const std::vector<SphereCircle>& circles, const double3& direction)
{
  double margin = std::numeric_limits<double>::max();
  for (const SphereCircle& circle : circles)
  {
    margin = std::min(margin, circle.cosineHalfAngle - double3::dot(direction, circle.axis));
  }
  return margin;
}


// Directions in the exposed region to try as a way point between two of its points. Away from each
// neighbour is where the room is, so the reversed axes are the natural candidates, together with the
// directions between pairs of them and the coordinate axes for the cases where neither serves. Only the
// most open of them are kept: they are tried in turn, and the cost of that has to stay bounded.
std::vector<double3> exposedWayPoints(const std::vector<SphereCircle>& circles)
{
  constexpr std::size_t limit = 16;

  std::vector<double3> candidates;
  candidates.reserve(circles.size() * 2 + 6);
  for (const SphereCircle& circle : circles) candidates.push_back(circle.axis * -1.0);
  for (std::size_t i = 0; i < circles.size(); ++i)
  {
    for (std::size_t j = i + 1; j < circles.size(); ++j)
    {
      double3 between = circles[i].axis * -1.0 + circles[j].axis * -1.0;
      double length = between.length();
      if (length > 1.0e-6) candidates.push_back(between * (1.0 / length));
    }
  }
  candidates.push_back(double3(1.0, 0.0, 0.0));
  candidates.push_back(double3(-1.0, 0.0, 0.0));
  candidates.push_back(double3(0.0, 1.0, 0.0));
  candidates.push_back(double3(0.0, -1.0, 0.0));
  candidates.push_back(double3(0.0, 0.0, 1.0));
  candidates.push_back(double3(0.0, 0.0, -1.0));

  std::vector<std::pair<double, double3>> ranked;
  for (const double3& candidate : candidates)
  {
    double margin = exposureMargin(circles, candidate);
    if (margin > capCoverTolerance) ranked.emplace_back(margin, candidate);
  }
  std::sort(ranked.begin(), ranked.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
  if (ranked.size() > limit) ranked.resize(limit);

  std::vector<double3> wayPoints;
  wayPoints.reserve(ranked.size());
  for (const auto& [margin, direction] : ranked) wayPoints.push_back(direction);
  return wayPoints;
}


// Going from `direction` along the great circle toward the axis of `circles[reference]`, the point where
// the first of the circles is crossed.
//
// That point is on the edge of the patch holding `direction`, and it is the whole of what a lookup needs:
// the path up to it crosses nothing, so it stays in the exposed region, so the patch it lands on the edge of
// is the one it started in. There is always such a point, the axis of a circle being inside its own cap, and
// finding it is a root of a sinusoid per circle rather than a search over paths.
std::optional<double3> firstCrossingToward(const std::vector<SphereCircle>& circles, const double3& direction,
                                          std::size_t reference)
{
  const double3 axis = circles[reference].axis;
  double alignment = double3::dot(direction, axis);
  double3 tangent = axis - direction * alignment;
  double length = tangent.length();
  if (length < 1.0e-9) return std::nullopt;  // the direction is that axis: this circle says nothing
  tangent = tangent * (1.0 / length);

  // Along the path the height above any axis is `a cos t + b sin t`, so a crossing is where that sinusoid
  // reaches the circle's own height. The path is followed only as far as the reference axis, which is
  // covered, so the first crossing is at or before it.
  const double limit = std::acos(std::clamp(alignment, -1.0, 1.0));
  double first = limit;
  for (const SphereCircle& circle : circles)
  {
    double a = double3::dot(direction, circle.axis);
    double b = double3::dot(tangent, circle.axis);
    double amplitude = std::hypot(a, b);
    // The axis of this circle is the pole of the path's own great circle: the height above it is nothing all along
    // the path, which crosses the circle nowhere, or, where the circle is a great circle too (a height of nothing),
    // runs along it. That last case passed the test below, nothing not being less than nothing, and the quotient
    // further down was 0/0: a root that is no number, compared with the others under a compiler told there are none.
    if (amplitude <= 0.0) continue;
    // This sinusoid never reaches that height: from below, or, for a cap wider than a hemisphere (a negative
    // height), from above, the whole path inside the cap. Without the absolute value the second case went on, and
    // the clamp below made two roots of it half a turn from the phase. A direction that is exposed is outside
    // every cap and cannot be in that case; one within the tolerance of a circle can.
    if (amplitude < std::abs(circle.cosineHalfAngle)) continue;

    // Standing on this circle and heading into its cap, the crossing is where the path starts. The roots below
    // are taken from past the start, which is right for a circle the path is leaving and passed this one over:
    // the first crossing found was then where the path came out of the cap on its far side, on the edge of
    // whatever patch lies there.
    if (std::abs(a - circle.cosineHalfAngle) <= 1.0e-12 && b > 0.0) return direction;

    double phase = std::atan2(b, a);
    double half = std::acos(std::clamp(circle.cosineHalfAngle / amplitude, -1.0, 1.0));
    for (double root : {phase - half, phase + half, phase - half + 2.0 * std::numbers::pi,
                        phase + half + 2.0 * std::numbers::pi})
    {
      if (root > 1.0e-12 && root < first) first = root;
    }
  }
  return direction * std::cos(first) + tangent * std::sin(first);
}


// The way points of one sphere, grouped by which of them a single arc joins to which. A group is then a
// piece of the exposed region reachable within itself, and two points that both reach one group are joined
// through it however many legs that takes.
void groupWayPoints(SphereBoundary& boundary)
{
  const std::size_t count = boundary.wayPoints.size();
  boundary.wayPointGroup.assign(count, -1);

  UnionFind together(count);
  for (std::size_t i = 0; i < count; ++i)
  {
    for (std::size_t j = i + 1; j < count; ++j)
    {
      if (exposedGreatCircleArc(boundary.circles, boundary.wayPoints[i], boundary.wayPoints[j]))
      {
        together.join(i, j);
      }
    }
  }

  std::unordered_map<std::size_t, std::int32_t> numbering;
  for (std::size_t i = 0; i < count; ++i)
  {
    auto [entry, inserted] = numbering.try_emplace(together.find(i), static_cast<std::int32_t>(numbering.size()));
    boundary.wayPointGroup[i] = entry->second;
  }
}


// Whether the point `x` of the exposed region lies on the interior side of a loop, in the sense of Quan and
// Stamm: the side the exposed surface the loop bounds is on.
//
// Among the circles carrying the loop's arcs, take the one whose circle is nearest to `x` along the sphere,
// and the point of it the shortest path lands on. That path crosses none of those circles --- crossing one
// would have reached it sooner --- so `x` and the landing point are on the same side of the loop, the loop
// being made of arcs of those very circles. So it is enough to see where the path lands: on an arc of the
// loop is the interior side, on a stretch of the same circle that some other sphere covers is the exterior.
// Nothing is searched for and nothing can fail to be found.
bool insideLoop(const SphereBoundary& boundary, const std::vector<std::size_t>& arcBase,
                const std::vector<std::int32_t>& loopOfArc, const std::vector<std::size_t>& loopCircles,
                std::int32_t loop, const double3& x)
{
  double nearest = std::numeric_limits<double>::max();
  std::size_t landedOn = 0;
  double3 landing(0.0, 0.0, 0.0);

  for (std::size_t c : loopCircles)
  {
    const SphereCircle& circle = boundary.circles[c];
    double alignment = std::clamp(double3::dot(x, circle.axis), -1.0, 1.0);
    double distance = std::abs(std::acos(alignment) - circle.halfAngle);
    if (distance >= nearest) continue;

    double3 perpendicular = x - circle.axis * alignment;
    double length = perpendicular.length();
    nearest = distance;
    landedOn = c;
    if (length < 1.0e-12)
    {
      // `x` is on that axis, where every point of the circle is as near and every meridian a shortest path:
      // any of them serves. The circle used to be passed over, and with it the only circle of a loop made of
      // one, so that the point opposite a single cap was outside the loop round that cap.
      landing = circle.direction(0.0);
      continue;
    }

    perpendicular = perpendicular * (1.0 / length);
    landing = circle.axis * circle.cosineHalfAngle + perpendicular * circle.sineHalfAngle;
  }
  if (nearest == std::numeric_limits<double>::max()) return false;

  const SphereCircle& circle = boundary.circles[landedOn];
  std::size_t arc = arcHolding(circle, circle.angleOf(landing));
  return loopOfArc[arcBase[landedOn] + arc] == loop;
}


// The middle of arc `k` of `circle`, as an angle.
double arcMidAngle(const SphereCircle& circle, std::size_t k)
{
  if (circle.cornerAngles.empty()) return 0.0;
  double begin = circle.cornerAngles[k];
  double end = circle.cornerAngles[(k + 1) % circle.cornerAngles.size()];
  double width = end - begin;
  if (width <= 0.0) width += 2.0 * std::numbers::pi;
  return begin + 0.5 * width;
}

}  // namespace


bool exposedGreatCircleArc(const std::vector<SphereCircle>& circles, const double3& from, const double3& to)
{
  double alignment = std::clamp(double3::dot(from, to), -1.0, 1.0);
  double span = std::acos(alignment);
  if (span < 1.0e-12) return true;

  double3 perpendicular = to - from * alignment;
  double length = perpendicular.length();
  if (length < 1.0e-14) return false;  // antipodal: no arc is determined
  perpendicular = perpendicular * (1.0 / length);

  for (const SphereCircle& circle : circles)
  {
    // Along the arc the height above the circle's axis is `atStart cos t + atPerpendicular sin t`, one
    // sinusoid, so its largest value over the arc is at an end or at the single interior turning point.
    double atStart = double3::dot(from, circle.axis);
    double atPerpendicular = double3::dot(perpendicular, circle.axis);
    double highest = std::max(atStart, atStart * std::cos(span) + atPerpendicular * std::sin(span));
    double phase = std::atan2(atPerpendicular, atStart);
    if (phase >= 0.0 && phase <= span)
    {
      highest = std::max(highest, std::sqrt(atStart * atStart + atPerpendicular * atPerpendicular));
    }
    if (highest > circle.cosineHalfAngle) return false;
  }
  return true;
}


bool connectedOnSphere(const SphereBoundary& boundary, const double3& from, const double3& to)
{
  if (exposedGreatCircleArc(boundary.circles, from, to)) return true;

  // Otherwise through the way points, which have already been grouped by the arcs among themselves: a group
  // both ends reach is a path between them of as many legs as that group takes.
  std::vector<std::uint8_t> fromEnd, toEnd;
  for (std::size_t w = 0; w < boundary.wayPoints.size(); ++w)
  {
    std::size_t group = static_cast<std::size_t>(boundary.wayPointGroup[w]);
    if (group >= fromEnd.size())
    {
      fromEnd.resize(group + 1, 0);
      toEnd.resize(group + 1, 0);
    }
    if (exposedGreatCircleArc(boundary.circles, from, boundary.wayPoints[w])) fromEnd[group] = 1;
    if (exposedGreatCircleArc(boundary.circles, boundary.wayPoints[w], to)) toEnd[group] = 1;
  }
  for (std::size_t group = 0; group < fromEnd.size(); ++group)
  {
    if (fromEnd[group] != 0 && toEnd[group] != 0) return true;
  }
  return false;
}


std::int32_t BoundaryComponents::patchOfDirection(std::size_t atomIndex, const double3& unitDirection) const
{
  const SphereBoundary& boundary = atoms[atomIndex];
  if (boundary.buried) return -1;
  if (boundary.numberOfPatches == 1) return 0;
  if (boundary.circles.empty()) return -1;

  // Walk to the edge of the patch and read the patch off there. The circles are tried as the direction to
  // walk in from the nearest outward, which is where the edge is likely to be closest; each gives an edge
  // point of the same patch, so the first that yields one is as good as any.
  std::vector<std::pair<double, std::size_t>> byNearest;
  byNearest.reserve(boundary.circles.size());
  for (std::size_t c = 0; c < boundary.circles.size(); ++c)
  {
    byNearest.emplace_back(-double3::dot(unitDirection, boundary.circles[c].axis), c);
  }
  std::sort(byNearest.begin(), byNearest.end());

  for (const auto& [nearness, c] : byNearest)
  {
    std::optional<double3> edge = firstCrossingToward(boundary.circles, unitDirection, c);
    if (!edge.has_value()) continue;
    std::int32_t patch = patchOfCirclePoint(atomIndex, edge.value());
    if (patch >= 0) return patch;
  }

  // Nothing was found on an edge. What is left is to join the direction to a patch by an arc of a great
  // circle, which proves the same thing where it works and is all that is left where the walk did not.
  for (std::size_t patch = 0; patch < boundary.patchRepresentative.size(); ++patch)
  {
    if (connectedOnSphere(boundary, unitDirection, boundary.patchRepresentative[patch]))
    {
      return static_cast<std::int32_t>(patch);
    }
  }
  return -1;
}


std::int32_t BoundaryComponents::patchOfCirclePoint(std::size_t atomIndex, const double3& unitDirection) const
{
  const SphereBoundary& boundary = atoms[atomIndex];
  if (boundary.buried) return -1;
  if (boundary.circles.empty() || boundary.numberOfPatches == 1) return boundary.numberOfPatches == 1 ? 0 : -1;

  // Which circle the point is on. Several may pass through it, so they are tried nearest first: the point
  // comes from the sweep's own arithmetic rather than from the circle's, and agrees with it only to
  // rounding, for which this is the allowance, in parts of the radius of the sphere.
  constexpr double onCircleTolerance = 1.0e-6;
  // (one circle, two at a corner; a per-thread buffer, cleared, so the many calls of a sweep allocate nothing)
  thread_local std::vector<std::pair<double, std::size_t>> onCircle;
  onCircle.clear();
  for (std::size_t c = 0; c < boundary.circles.size(); ++c)
  {
    double residual = std::abs(double3::dot(unitDirection, boundary.circles[c].axis) -
                               boundary.circles[c].cosineHalfAngle);
    if (residual < onCircleTolerance) onCircle.emplace_back(residual, c);
  }
  std::sort(onCircle.begin(), onCircle.end());

  // A circle that holds the point on an exposed arc says which patch it is, and every circle through the point
  // is asked that before any is asked for a neighbouring arc. At a corner of two circles the nearer one may hold
  // the point on its buried arc: its neighbouring arcs were then tried, the far one included, which can bound
  // another patch on the other side of the sphere, without the second circle, which holds the point on the
  // exposed arc itself, being looked at.
  for (const auto& [residual, c] : onCircle)
  {
    const SphereCircle& circle = boundary.circles[c];
    if (circle.arcPatch.empty()) continue;
    const std::size_t arc = arcHolding(circle, circle.angleOf(unitDirection));
    if (circle.arcPatch[arc] >= 0) return circle.arcPatch[arc];
  }

  // Every circle through the point has it on a buried arc. The point is then a corner of the exposed region that
  // rounding has carried past the end of the exposed arcs that meet there, and it belongs to the exposed arc whose
  // end is nearest to it, the two on either side of a buried arc being able to bound different patches.
  //
  // Nearest over all of the circles, and no further along a circle than the point may be off it: rounding carries
  // it no further one way than the other. The arcs next to the buried one were taken as they came instead, of the
  // first circle that had an exposed one, however far off that was. Where a third circle passes through a corner
  // of two others and is buried on both sides of it, its next exposed arc can be half the sphere away on the edge
  // of another patch, and with that circle the nearest to the point by a rounding error the point was put there,
  // the two circles the corner is of not being looked at. A point with no exposed arc within the allowance is on
  // no edge known here, and that is the answer: a caller can ask in another way, or leave the point on no surface.
  double nearest = onCircleTolerance;
  std::int32_t patch = -1;
  for (const auto& [residual, c] : onCircle)
  {
    const SphereCircle& circle = boundary.circles[c];
    if (circle.cornerAngles.empty()) continue;  // (one arc all the way round, which would have held the point)
    const double t = circle.angleOf(unitDirection);
    const std::size_t count = circle.arcPatch.size();
    for (std::size_t arc = 0; arc < count; ++arc)
    {
      if (circle.arcPatch[arc] < 0) continue;
      for (const double corner : {circle.cornerAngles[arc], circle.cornerAngles[(arc + 1) % count]})
      {
        double difference = std::abs(t - corner);
        difference = std::min(difference, 2.0 * std::numbers::pi - difference);
        const double distance = difference * circle.sineHalfAngle;
        if (distance < nearest)
        {
          nearest = distance;
          patch = circle.arcPatch[arc];
        }
      }
    }
  }
  return patch;
}


std::vector<ComponentVerdict> boundaryComponentVerdicts(const PoreAccessibility& accessibility,
                                                        const BoundaryComponents& components,
                                                        const PoreAccessibility* reference)
{
  // The walk out from the surface. Each step is kept inside the free ball about the point it starts from,
  // so the whole of it is void: a node ball reached this way holds a point connected to the surface through
  // the void, and that settles which pore the surface faces without appealing to any nearness heuristic.
  constexpr double firstStep = 1.0e-3;   // to get off the surface, where the clearance is zero
  constexpr double stepFraction = 0.9;   // of the room at each point, leaving the step strictly inside
  constexpr std::size_t stepLimit = 64;
  constexpr double reachLimit = 32.0;    // no cavity in a framework is wider than this

  // The walk is taken through the void these surfaces bound, so it is this accessibility's atoms it has to
  // stay clear of. Which pore the point it arrives at belongs to is a separate question, and a caller after
  // the pores of another probe asks it of that probe's network instead: a point clear of these atoms is clear
  // of the smaller ones of a smaller probe too, so the same walk answers for either.
  const PoreAccessibility& pores = (reference != nullptr) ? *reference : accessibility;

  std::vector<ComponentVerdict> verdicts(components.numberOfComponents);
  for (std::size_t component = 0; component < components.numberOfComponents; ++component)
  {
    ComponentVerdict& answer = verdicts[component];
    double3 bestSurface(0.0, 0.0, 0.0);
    bool haveSurface = false;

    for (const auto& [atomIndex, patch] : components.componentCandidates[component])
    {
      const SphereBoundary& boundary = components.atoms[atomIndex];
      if (patch >= boundary.patchRepresentative.size()) continue;

      const double3 outward = boundary.patchRepresentative[patch];
      const double3 surface = accessibility.atomPositions[atomIndex] + outward * accessibility.atomRadii[atomIndex];
      if (!haveSurface)
      {
        bestSurface = surface;
        haveSurface = true;
      }

      // The step off the surface is the one step that is not inside a free ball, the clearance being zero where it
      // starts, and it is void only if nothing else comes within it. Where a window has just closed, the atoms
      // that close it overlap by next to nothing and the wall between the pocket and the channel is thinner than
      // the step (5e-4 A across for an overlap of 1e-8 A of atoms of 3 A): a step taken there landed beyond the
      // wall, in the channel, and the pocket was proved open. The ball about the middle of the step holds the whole
      // step, and is free when the clearance there is half the step, which it is with this atom alone in reach.
      // Where it is not, a shorter step is tried, and a surface point that nothing certifies is left to the next.
      double walked = firstStep;
      while (walked >= firstStep / 1024.0 &&
             accessibility.clearance(surface + outward * (0.5 * walked)) < 0.5 * walked * (1.0 - 1.0e-6))
      {
        walked *= 0.5;
      }
      if (walked < firstStep / 1024.0) continue;
      for (std::size_t step = 0; step < stepLimit && walked < reachLimit; ++step)
      {
        double3 point = surface + outward * walked;
        double room = accessibility.clearance(point);
        if (room <= 0.0) break;  // the ray has run into another atom; the walk cannot be continued

        answer.steps = step + 1;
        answer.walked = walked;
        if (std::optional<std::size_t> holder = pores.containingNode(point); holder.has_value())
        {
          std::size_t node = holder.value();
          answer.decided = true;
          answer.proved = true;
          answer.poreId = pores.channels.nodePoreId[node];
          answer.accessible = pores.nodeAccessible[node] != 0;
          break;
        }
        walked += stepFraction * room;
      }
      if (answer.proved) break;
    }

    if (answer.proved || !haveSurface) continue;

    // No ball was reached from any of them: fall back on what the classifier makes of a point on the
    // surface. This is the per-arc route, but taken once for the whole surface, so it can still be wrong
    // about which pore and no longer wrong about only part of a pocket's boundary.
    PointClassification classification = pores.classify(bestSurface);
    if (classification.inside || classification.resample) continue;
    answer.decided = true;
    answer.accessible = classification.accessible;
    answer.poreId = classification.poreId;
  }
  return verdicts;
}


namespace
{

// Cutting one sphere into its patches, step by step. The steps run in the order they are declared below and
// each reads what the ones before it left; what they share is the numbering of the arcs, which is why they
// are gathered here rather than passed a handful of vectors each.
struct SphereDecomposition
{
  SphereBoundary& boundary;
  const std::vector<CapCrossing>& crossings;

  // The arcs are numbered across the whole sphere, circle `c`'s own beginning at `arcBase[c]`, so that one
  // union-find over the numbers settles which of them bound the same patch whichever circles they lie on.
  std::vector<std::size_t> arcBase;
  std::size_t totalArcs{0};
  std::vector<std::uint8_t> exposed;
  UnionFind bound{0};

  // One arc out of each loop of edges the walk left separate, and a point just inside each of them.
  std::vector<std::size_t> roots;
  std::unordered_map<std::size_t, std::size_t> loopRepresentative;
  std::vector<double3> loopPoint;

  SphereDecomposition(SphereBoundary& sphere, const std::vector<CapCrossing>& uncovered)
      : boundary(sphere), crossings(uncovered)
  {
  }

  std::size_t circleOfArc(std::size_t arc) const
  {
    return static_cast<std::size_t>(std::upper_bound(arcBase.begin(), arcBase.end(), arc) - arcBase.begin() - 1);
  }

  double3 insetOfArc(std::size_t arc) const
  {
    const std::size_t c = circleOfArc(arc);
    return insetFromCircle(boundary.circles, c, arcMidAngle(boundary.circles[c], arc - arcBase[c]));
  }

  void cutCirclesAtCrossings();
  void numberAndMarkArcs();
  void joinArcsAcrossCrossings();
  void collectLoops();
  void mergeLoopsByPaths();
  void mergeLoopsByNesting();
  void numberPatches();
};


// The crossings on each circle, merged where they coincide and sorted, cut it into arcs.
void SphereDecomposition::cutCirclesAtCrossings()
{
  for (SphereCircle& circle : boundary.circles) circle.cornerAngles.clear();
  for (const CapCrossing& crossing : crossings)
  {
    boundary.circles[crossing.firstCircle].cornerAngles.push_back(
        boundary.circles[crossing.firstCircle].angleOf(crossing.direction));
    boundary.circles[crossing.secondCircle].cornerAngles.push_back(
        boundary.circles[crossing.secondCircle].angleOf(crossing.direction));
  }
  for (SphereCircle& circle : boundary.circles)
  {
    std::sort(circle.cornerAngles.begin(), circle.cornerAngles.end());
    circle.cornerAngles.erase(std::unique(circle.cornerAngles.begin(), circle.cornerAngles.end(),
                                          [](double a, double b) { return std::abs(a - b) < angleTolerance; }),
                              circle.cornerAngles.end());
    // The first and last can also be the same crossing, the circle closing on itself.
    if (circle.cornerAngles.size() > 1 &&
        2.0 * std::numbers::pi - (circle.cornerAngles.back() - circle.cornerAngles.front()) < angleTolerance)
    {
      circle.cornerAngles.pop_back();
    }
  }
}


// The arcs numbered across the sphere, and which of them are exposed. Exposure is judged in the middle of an
// arc: between two consecutive crossings the answer cannot change, a crossing being the only place where the
// boundary of the covered part can cross the circle.
void SphereDecomposition::numberAndMarkArcs()
{
  arcBase.assign(boundary.circles.size(), 0);
  totalArcs = 0;
  for (std::size_t c = 0; c < boundary.circles.size(); ++c)
  {
    arcBase[c] = totalArcs;
    totalArcs += boundary.circles[c].numberOfArcs();
  }

  exposed.assign(totalArcs, 0);
  bound = UnionFind(totalArcs);
  for (std::size_t c = 0; c < boundary.circles.size(); ++c)
  {
    SphereCircle& circle = boundary.circles[c];
    circle.arcPatch.assign(circle.numberOfArcs(), -1);
    for (std::size_t k = 0; k < circle.numberOfArcs(); ++k)
    {
      double3 middle = circle.direction(arcMidAngle(circle, k));
      if (!coveredDirection(boundary.circles, middle, c, c)) exposed[arcBase[c] + k] = 1;
    }
  }
}


// At an uncovered crossing the exposed region takes exactly one of the four quadrants, so of the two arcs of
// each circle that end there exactly one is exposed, and those two bound the same patch.
void SphereDecomposition::joinArcsAcrossCrossings()
{
  for (const CapCrossing& crossing : crossings)
  {
    std::array<std::optional<std::size_t>, 2> incident;
    const std::array<std::size_t, 2> circleIndices = {crossing.firstCircle, crossing.secondCircle};
    for (std::size_t side = 0; side < 2; ++side)
    {
      const SphereCircle& circle = boundary.circles[circleIndices[side]];
      std::optional<std::size_t> corner = cornerIndex(circle, crossing.direction);
      if (!corner.has_value()) continue;

      std::size_t after = corner.value();
      std::size_t before = (after + circle.cornerAngles.size() - 1) % circle.cornerAngles.size();
      bool afterExposed = exposed[arcBase[circleIndices[side]] + after] != 0;
      bool beforeExposed = exposed[arcBase[circleIndices[side]] + before] != 0;
      if (afterExposed && !beforeExposed) incident[side] = arcBase[circleIndices[side]] + after;
      else if (beforeExposed && !afterExposed) incident[side] = arcBase[circleIndices[side]] + before;
    }
    if (incident[0].has_value() && incident[1].has_value())
    {
      bound.join(incident[0].value(), incident[1].value());
    }
  }
}


// What the walk round the edges left separate, one arc standing for each of them.
void SphereDecomposition::collectLoops()
{
  for (std::size_t arc = 0; arc < totalArcs; ++arc)
  {
    if (exposed[arc] == 0) continue;
    std::size_t root = bound.find(arc);
    if (loopRepresentative.emplace(root, arc).second) roots.push_back(root);
  }

  loopPoint.reserve(roots.size());
  for (std::size_t root : roots) loopPoint.push_back(insetOfArc(loopRepresentative[root]));
}


// Two loops bound the same patch where a path through the exposed region joins them. Finding one is a proof;
// not finding one is not a proof of the contrary, so this can leave a patch cut in two.
void SphereDecomposition::mergeLoopsByPaths()
{
  // A little way in from every exposed edge, along with the most open directions of the region. The edge
  // points are what a region that winds through a crevice needs: it may hold none of the open directions at
  // all, but it is bounded by its own edges everywhere, so consecutive points along them are a leg apart.
  // These are found only where there is something to merge, the walk round the edges having already settled a
  // region bounded by a single loop.
  boundary.wayPoints = exposedWayPoints(boundary.circles);
  for (std::size_t arc = 0; arc < totalArcs; ++arc)
  {
    if (exposed[arc] != 0) boundary.wayPoints.push_back(insetOfArc(arc));
  }
  groupWayPoints(boundary);

  for (std::size_t i = 0; i < roots.size(); ++i)
  {
    for (std::size_t j = i + 1; j < roots.size(); ++j)
    {
      if (bound.find(loopRepresentative[roots[i]]) == bound.find(loopRepresentative[roots[j]])) continue;
      if (connectedOnSphere(boundary, loopPoint[i], loopPoint[j]))
      {
        bound.join(loopRepresentative[roots[i]], loopRepresentative[roots[j]]);
      }
    }
  }
}


// Two loops bound the same patch where each lies inside the other, in the sense of Quan and Stamm, and no third
// loop has them on different sides of it. This decides rather than searches; see `LoopMerge::nesting`.
//
// Each loop on its own says little. The exposed patches and the covered regions of a sphere meet along the loops
// in a tree, the sphere having no way round, and the inside of a loop is everything on its patch's side of that
// edge. A loop round an island in a patch has the whole of the rest of the sphere inside it, so two such loops, in
// two patches kept apart by a belt of caps, each lie inside the other. What keeps them apart is on the path between
// them in the tree: the loop where the belt meets either patch, which has one of them inside it and not the other.
// Two loops of one patch are never parted like that, a patch lying wholly on one side of any loop it does not
// cross, so the two conditions together are exact.
void SphereDecomposition::mergeLoopsByNesting()
{
  constexpr std::size_t sampleLimit = 8;

  // The loops as the walk round the edges left them, which is what the nesting test is about and has to be
  // taken down before any merging moves the roots.
  std::unordered_map<std::size_t, std::int32_t> loopOfRoot;
  for (std::size_t i = 0; i < roots.size(); ++i) loopOfRoot.emplace(roots[i], static_cast<std::int32_t>(i));

  std::vector<std::int32_t> loopOfArc(totalArcs, -1);
  std::vector<std::vector<std::size_t>> loopCircles(roots.size());
  std::vector<std::vector<double3>> loopSamples(roots.size());
  for (std::size_t arc = 0; arc < totalArcs; ++arc)
  {
    if (exposed[arc] == 0) continue;
    std::int32_t loop = loopOfRoot.at(bound.find(arc));
    loopOfArc[arc] = loop;
    loopCircles[static_cast<std::size_t>(loop)].push_back(circleOfArc(arc));
    loopSamples[static_cast<std::size_t>(loop)].push_back(insetOfArc(arc));
  }
  for (std::size_t i = 0; i < roots.size(); ++i)
  {
    std::sort(loopCircles[i].begin(), loopCircles[i].end());
    loopCircles[i].erase(std::unique(loopCircles[i].begin(), loopCircles[i].end()), loopCircles[i].end());
  }

  // One point of a loop decides it, the two loops not crossing, except where they run along a circle they
  // share: there the nearest point of it is the asking loop's own arc rather than the asked loop's, and the
  // test says no to a pair it has nothing to say about. Asking at a few points round the loop rather than at
  // one costs a few more of a cheap test and leaves that case to the points elsewhere on it.
  auto anyPointInside = [&](std::int32_t loop, std::int32_t of)
  {
    const std::vector<double3>& samples = loopSamples[static_cast<std::size_t>(of)];
    const std::size_t stride = std::max<std::size_t>(1, samples.size() / sampleLimit);
    for (std::size_t s = 0; s < samples.size(); s += stride)
    {
      if (insideLoop(boundary, arcBase, loopOfArc, loopCircles[static_cast<std::size_t>(loop)], loop, samples[s]))
      {
        return true;
      }
    }
    return false;
  };

  // Every pair is wanted, each third loop being asked about the two it might part.
  const std::size_t numberOfLoops = roots.size();
  std::vector<std::uint8_t> inside(numberOfLoops * numberOfLoops, 0);
  for (std::size_t loop = 0; loop < numberOfLoops; ++loop)
  {
    for (std::size_t of = 0; of < numberOfLoops; ++of)
    {
      if (loop == of) continue;
      inside[loop * numberOfLoops + of] =
          anyPointInside(static_cast<std::int32_t>(loop), static_cast<std::int32_t>(of)) ? 1 : 0;
    }
  }

  auto separated = [&](std::size_t i, std::size_t j)
  {
    for (std::size_t k = 0; k < numberOfLoops; ++k)
    {
      if (k == i || k == j) continue;
      if (inside[k * numberOfLoops + i] != inside[k * numberOfLoops + j]) return true;
    }
    return false;
  };

  for (std::size_t i = 0; i < numberOfLoops; ++i)
  {
    for (std::size_t j = i + 1; j < numberOfLoops; ++j)
    {
      if (bound.find(loopRepresentative[roots[i]]) == bound.find(loopRepresentative[roots[j]])) continue;
      if (inside[i * numberOfLoops + j] != 0 && inside[j * numberOfLoops + i] != 0 && !separated(i, j))
      {
        bound.join(loopRepresentative[roots[i]], loopRepresentative[roots[j]]);
      }
    }
  }
}


// Number the patches and record where each is to be asked about.
void SphereDecomposition::numberPatches()
{
  std::unordered_map<std::size_t, std::int32_t> patchOfRoot;
  for (std::size_t arc = 0; arc < totalArcs; ++arc)
  {
    if (exposed[arc] == 0) continue;
    std::size_t root = bound.find(arc);
    auto [entry, inserted] = patchOfRoot.try_emplace(root, static_cast<std::int32_t>(boundary.numberOfPatches));
    if (inserted)
    {
      ++boundary.numberOfPatches;
      boundary.patchRepresentative.push_back(insetOfArc(arc));
    }
    const std::size_t c = circleOfArc(arc);
    boundary.circles[c].arcPatch[arc - arcBase[c]] = entry->second;
  }
}


// The exposed surface of one atom's sphere, cut into its patches.
void decomposeSphere(const PoreAccessibility& accessibility, std::size_t atomIndex, LoopMerge rule,
                     BoundaryComponents& result)
{
  SphereBoundary& boundary = result.atoms[atomIndex];
  if (!boundingCircles(accessibility, atomIndex, boundary.circles))
  {
    boundary.buried = true;
    return;
  }

  // A sphere no neighbour reaches is one patch with no edges at all.
  if (boundary.circles.empty())
  {
    boundary.numberOfPatches = 1;
    boundary.patchRepresentative.push_back(double3(0.0, 0.0, 1.0));
    return;
  }

  const std::vector<CapCrossing> crossings = uncoveredCrossings(boundary.circles);
  boundary.crossings.reserve(crossings.size());
  for (const CapCrossing& crossing : crossings) boundary.crossings.push_back(crossing.direction);

  SphereDecomposition sphere(boundary, crossings);
  sphere.cutCirclesAtCrossings();
  sphere.numberAndMarkArcs();
  sphere.joinArcsAcrossCrossings();
  sphere.collectLoops();

  // What the walk round the edges leaves separate is either a patch of its own or another loop of the same
  // patch, a patch with a hole in it having more than one. Which of the two it is is what `rule` decides;
  // where it cannot, the patch is left cut in two, which costs a second classification of the same surface
  // but cannot mislabel it. It is the one step here that can be done in more than one way, so it is the one
  // worth timing.
  const std::chrono::steady_clock::time_point mergeBegan = std::chrono::steady_clock::now();
  if (sphere.roots.size() > 1)
  {
    if (rule == LoopMerge::paths)
      sphere.mergeLoopsByPaths();
    else
      sphere.mergeLoopsByNesting();
  }
  result.mergeSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - mergeBegan).count();
  result.loopsToMerge += (sphere.roots.size() > 1) ? sphere.roots.size() : 0;

  sphere.numberPatches();
}


// One side of an edge between two patches: the patch across it, and the translation carrying this patch's
// frame into that one's.
struct PatchEdge
{
  std::size_t to{0};
  int3 offset{0, 0, 0};
};


// The graph of patches, joined across the circles they share. Patches are numbered over all the atoms at
// once, atom i's own beginning at `patchBase[i]`.
std::vector<std::vector<PatchEdge>> patchAdjacency(const PoreAccessibility& accessibility,
                                                   const std::vector<std::size_t>& patchBase,
                                                   BoundaryComponents& result)
{
  const std::size_t numberOfAtoms = result.atoms.size();
  std::vector<std::vector<PatchEdge>> adjacency(patchBase[numberOfAtoms]);

  for (std::size_t atomIndex = 0; atomIndex < numberOfAtoms; ++atomIndex)
  {
    const SphereBoundary& boundary = result.atoms[atomIndex];
    if (boundary.buried) continue;
    const double radius = accessibility.atomRadii[atomIndex];
    const double3 centre = accessibility.atomPositions[atomIndex];

    for (const SphereCircle& circle : boundary.circles)
    {
      const std::size_t neighbourIndex = circle.neighbourIndex;
      const int3 image = circle.neighbourImage;
      const SphereBoundary& other = result.atoms[neighbourIndex];
      if (other.buried) continue;

      // The same circle on the neighbour's own sphere: it sees this atom in the opposite image.
      const SphereCircle* mirror = nullptr;
      for (const SphereCircle& candidate : other.circles)
      {
        if (candidate.neighbourIndex == atomIndex && candidate.neighbourImage.x == -image.x &&
            candidate.neighbourImage.y == -image.y && candidate.neighbourImage.z == -image.z)
        {
          mirror = &candidate;
          break;
        }
      }

      for (std::size_t k = 0; k < circle.numberOfArcs(); ++k)
      {
        if (circle.arcPatch[k] < 0) continue;
        std::size_t here = patchBase[atomIndex] + static_cast<std::size_t>(circle.arcPatch[k]);

        if (mirror == nullptr)
        {
          ++result.looseEdges;
          continue;
        }

        // Where the middle of this arc is, seen from the neighbour's home sphere. The point is on both
        // spheres, so its direction there lands on the mirror circle, and the arc of that circle holding it
        // is the patch on the other side of this edge.
        double3 point = centre + circle.direction(arcMidAngle(circle, k)) * radius;
        double3 shifted = point - accessibility.unitCell.cell * double3(static_cast<double>(image.x),
                                                                            static_cast<double>(image.y),
                                                                            static_cast<double>(image.z));
        double3 direction = shifted - accessibility.atomPositions[neighbourIndex];
        double length = direction.length();
        if (length < 1.0e-12)
        {
          ++result.looseEdges;
          continue;
        }
        direction = direction * (1.0 / length);

        std::size_t farArc = arcHolding(*mirror, mirror->angleOf(direction));
        if (mirror->arcPatch.empty() || mirror->arcPatch[farArc] < 0)
        {
          ++result.looseEdges;
          continue;
        }
        std::size_t there = patchBase[neighbourIndex] + static_cast<std::size_t>(mirror->arcPatch[farArc]);

        // The neighbour's home sphere carries this piece of surface a translation `image` away from where
        // this atom carries it, so bringing the two into one frame is that translation.
        adjacency[here].push_back(PatchEdge{there, image});
        adjacency[there].push_back(PatchEdge{here, int3(-image.x, -image.y, -image.z)});
      }
    }
  }
  return adjacency;
}


// The connected surfaces of the patch graph, and the translations each of them closes on itself by.
void assignComponents(const std::vector<std::size_t>& patchBase,
                      const std::vector<std::vector<PatchEdge>>& adjacency, BoundaryComponents& result)
{
  const std::size_t numberOfAtoms = result.atoms.size();
  const std::size_t totalPatches = patchBase[numberOfAtoms];

  result.componentOfPatch.assign(numberOfAtoms, {});
  result.offsetOfPatch.assign(numberOfAtoms, {});
  for (std::size_t atomIndex = 0; atomIndex < numberOfAtoms; ++atomIndex)
  {
    result.componentOfPatch[atomIndex].assign(result.atoms[atomIndex].numberOfPatches, -1);
    result.offsetOfPatch[atomIndex].assign(result.atoms[atomIndex].numberOfPatches, int3(0, 0, 0));
  }

  // Over every patch of every atom at once, which is what the walk runs on; `result` keeps the same two per
  // atom, and they are copied across once the walk is done. The lift of a patch is the translation carrying
  // it into the frame its own surface closes in.
  std::vector<std::int32_t> surfaceOfPatch(totalPatches, -1);
  std::vector<int3> liftOfPatch(totalPatches, int3(0, 0, 0));
  for (std::size_t seed = 0; seed < totalPatches; ++seed)
  {
    if (surfaceOfPatch[seed] >= 0) continue;
    std::int32_t component = static_cast<std::int32_t>(result.numberOfComponents++);
    result.componentPercolates.push_back(0);
    result.componentTranslations.emplace_back();

    // The translations this surface closes on itself by, kept down to a basis of them. A framework of any size
    // returns to an already lifted patch thousands of times, and all but the first few say the same thing, so
    // one is kept only when it says something the ones before it did not.
    std::vector<int3>& translations = result.componentTranslations.back();
    auto remember = [&translations](const int3& translation)
    {
      if (latticeVectorRank(translations) == 3) return;
      std::vector<int3> extended = translations;
      extended.push_back(translation);
      if (latticeVectorRank(extended) > latticeVectorRank(translations)) translations.push_back(translation);
    };

    surfaceOfPatch[seed] = component;
    liftOfPatch[seed] = int3(0, 0, 0);
    std::vector<std::size_t> queue{seed};
    while (!queue.empty())
    {
      std::size_t patch = queue.back();
      queue.pop_back();
      for (const PatchEdge& edge : adjacency[patch])
      {
        int3 carried(liftOfPatch[patch].x + edge.offset.x, liftOfPatch[patch].y + edge.offset.y,
                     liftOfPatch[patch].z + edge.offset.z);
        if (surfaceOfPatch[edge.to] < 0)
        {
          surfaceOfPatch[edge.to] = component;
          liftOfPatch[edge.to] = carried;
          queue.push_back(edge.to);
        }
        else if (liftOfPatch[edge.to].x != carried.x || liftOfPatch[edge.to].y != carried.y ||
                 liftOfPatch[edge.to].z != carried.z)
        {
          // The surface has come back to a patch it had already reached, in a different copy of the cell: it
          // closes on a translate of itself and so runs away in that direction. The disagreement is that
          // translation, and over all such edges these generate every translation the surface has.
          result.componentPercolates[static_cast<std::size_t>(component)] = 1;
          remember(int3(carried.x - liftOfPatch[edge.to].x, carried.y - liftOfPatch[edge.to].y,
                        carried.z - liftOfPatch[edge.to].z));
        }
      }
    }
  }

  result.componentDimensionality.reserve(result.numberOfComponents);
  for (const std::vector<int3>& translations : result.componentTranslations)
  {
    result.componentDimensionality.push_back(latticeVectorRank(translations));
  }

  auto atomOfPatch = [&](std::size_t patch)
  {
    return static_cast<std::size_t>(std::upper_bound(patchBase.begin(), patchBase.end(), patch) - patchBase.begin() -
                                    1);
  };

  for (std::size_t patch = 0; patch < totalPatches; ++patch)
  {
    std::size_t atomIndex = atomOfPatch(patch);
    std::size_t local = patch - patchBase[atomIndex];
    result.componentOfPatch[atomIndex][local] = surfaceOfPatch[patch];
    result.offsetOfPatch[atomIndex][local] = liftOfPatch[patch];
    if (adjacency[patch].empty()) ++result.unjoinedPatches;
  }
}


// Where each surface is to be asked which pore it faces.
//
// Any patch of the surface would answer for all of it, but not equally well: a patch in a crevice has little
// room in front of it and the room is what a classification can be proved from. So the patch with the most
// room is taken, measured by stepping out along the normal and asking how large a free ball fits. A handful
// are kept rather than one: the room in front of a patch says how likely a free ball is to be reachable from
// it, but not that it is, and trying the next costs one more walk.
void chooseComponentRepresentatives(const PoreAccessibility& accessibility, BoundaryComponents& result)
{
  constexpr std::size_t candidateLimit = 6;

  std::vector<std::vector<std::pair<double, std::pair<std::size_t, std::size_t>>>> ranked(
      result.numberOfComponents);
  for (std::size_t atomIndex = 0; atomIndex < result.atoms.size(); ++atomIndex)
  {
    const SphereBoundary& boundary = result.atoms[atomIndex];
    for (std::size_t patch = 0; patch < boundary.numberOfPatches; ++patch)
    {
      std::int32_t component = result.componentOfPatch[atomIndex][patch];
      if (component < 0) continue;

      double3 outward = boundary.patchRepresentative[patch];
      double3 point = accessibility.atomPositions[atomIndex] + outward * accessibility.atomRadii[atomIndex];
      // This is a ranking and no more: which pore a surface faces is proved by the walk of
      // 'boundaryComponentVerdicts', every step of which stays in the void, so that a ray ranked high for room
      // that lies beyond a wall is tried, stops at the wall, and costs a walk. The ray is followed no further
      // than the first of these points that is inside an atom, which keeps the room behind a wall it is seen to
      // cross out of the ranking (a wall thinner than the spacing of the points is not seen, and need not be).
      double room = 0.0;
      for (double step : {0.25, 0.5, 1.0, 2.0})
      {
        const double clearance = accessibility.clearance(point + outward * step);
        if (clearance <= 0.0) break;
        room = std::max(room, clearance);
      }

      auto& candidates = ranked[static_cast<std::size_t>(component)];
      candidates.emplace_back(room, std::pair<std::size_t, std::size_t>{atomIndex, patch});

      // Kept sorted and short, so that this stays linear in the patches rather than in their number times
      // their number.
      if (candidates.size() > 2 * candidateLimit)
      {
        std::partial_sort(candidates.begin(), candidates.begin() + candidateLimit, candidates.end(),
                          [](const auto& a, const auto& b) { return a.first > b.first; });
        candidates.resize(candidateLimit);
      }
    }
  }

  result.componentRepresentative.assign(result.numberOfComponents, {0, 0});
  result.componentCandidates.assign(result.numberOfComponents, {});
  for (std::size_t component = 0; component < result.numberOfComponents; ++component)
  {
    auto& candidates = ranked[component];
    std::sort(candidates.begin(), candidates.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
    if (candidates.size() > candidateLimit) candidates.resize(candidateLimit);
    for (const auto& [room, where] : candidates) result.componentCandidates[component].push_back(where);
    if (!candidates.empty()) result.componentRepresentative[component] = candidates.front().second;
  }
}

}  // namespace


BoundaryComponents boundaryComponents(const PoreAccessibility& accessibility, LoopMerge rule)
{
  const std::size_t numberOfAtoms = accessibility.atomPositions.size();
  BoundaryComponents result;
  result.atoms.assign(numberOfAtoms, SphereBoundary{});

  for (std::size_t atomIndex = 0; atomIndex < numberOfAtoms; ++atomIndex)
  {
    decomposeSphere(accessibility, atomIndex, rule, result);
  }

  std::vector<std::size_t> patchBase(numberOfAtoms + 1, 0);
  for (std::size_t atomIndex = 0; atomIndex < numberOfAtoms; ++atomIndex)
  {
    patchBase[atomIndex + 1] = patchBase[atomIndex] + result.atoms[atomIndex].numberOfPatches;
  }
  result.numberOfPatches = patchBase[numberOfAtoms];

  const std::vector<std::vector<PatchEdge>> adjacency = patchAdjacency(accessibility, patchBase, result);
  assignComponents(patchBase, adjacency, result);
  chooseComponentRepresentatives(accessibility, result);
  return result;
}
