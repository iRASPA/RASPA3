module;

module exact_solvent_excluded;

import std;

import double2;
import double3;
import int3;
import unit_cell;
import pore_accessibility;
import exact_boundary_components;
import exact_sphere_sweep;
import exact_surface_patches;
import exact_union_volume;

// How near a sphere has to pass to a vertex to count as touching it. The three spheres that put the vertex
// there pass through it to round-off, and a fourth either passes through it exactly, which a framework's own
// symmetry arranges often enough, or misses it by a length the structure sets. There is no scale in between,
// so the tolerance is not a parameter of the answer.
constexpr double touchTolerance = 1.0e-7;

// Two vertices nearer than this are the same vertex, seen from two of the atoms it lies on or in two lifts of
// the cell. Same argument: the copies agree to round-off and distinct vertices do not come this close.
constexpr double vertexTolerance = 1.0e-7;


SphericalRegion regionOutsideCaps(const std::vector<SphericalCap>& caps, std::size_t subdivisions)
{
  SphericalRegion region;

  std::vector<SweepCircle> circles;
  std::vector<double3> axes;
  for (const SphericalCap& cap : caps)
  {
    std::optional<SweepCircle> circle = makeSweepCircle(cap.axis, cap.cosineHalfAngle);
    if (!circle.has_value()) continue;                        // the cap covers nothing
    if (circle->cosineHalfAngle <= -1.0) return region;       // it covers the whole sphere, leaving nothing

    circles.push_back(circle.value());
    axes.push_back(circle->axis);
  }

  if (circles.empty())
  {
    region.solidAngle = 4.0 * std::numbers::pi;
    return region;
  }

  // A cap inside another covers nothing of its own and only adds latitudes at which nothing happens.
  if (circles.size() > 1)
  {
    pruneContainedDiscs(circles);
    axes.clear();
    for (const SweepCircle& circle : circles) axes.push_back(circle.axis);
  }

  const std::array<double3, 3> frame = sweepFrame(axes);
  const double3 firstAxis = frame[0];
  const double3 secondAxis = frame[1];
  const double3 polarAxis = frame[2];

  // Nothing has been over these caps before: they are the hull planes of one vertex and the probes around it,
  // assembled here and thrown away again, so the crossings among them have to be looked for.
  SweepWorkspace work;
  sweepExposedLatitudes(circles, frame, nullptr, subdivisions, work,
                        [&](const LatitudeGap& gap)
                        {
                          region.solidAngle += gap.sineLatitude * gap.span * gap.weight;
                          double3 normalIntegral =
                              firstAxis * (gap.sineLatitude * (gap.sineEnd - gap.sineBegin)) +
                              secondAxis * (gap.sineLatitude * (gap.cosineBegin - gap.cosineEnd)) +
                              polarAxis * (gap.cosineLatitude * gap.span);
                          region.moment += normalIntegral * (gap.sineLatitude * gap.weight);
                        });

  return region;
}


// One connected stretch of the circle in which two inflated spheres cut one another, that no third sphere
// covers. It is the curve the probe's centre follows as it rolls in the crease between the two atoms, so it
// carries one toroidal patch of the excluded surface.
struct ExposedArc
{
  double radius{0.0};          // s, the radius of the rolling circle
  double firstOffset{0.0};     // from the first atom's centre to the circle's plane, along the axis
  double secondOffset{0.0};    // from that plane on to the second atom's centre
  double separation{0.0};      // between the two centres
  double firstInflated{0.0};   // R_i
  double firstBare{0.0};       // r_i
  double secondBare{0.0};      // r_j
  double extent{0.0};          // the angle the stretch subtends about the axis
  std::int32_t component{-1};  // the connected surface it belongs to
};


// Whether the sphere of `atom` is the side of the circle toward (`neighbour`, `image`) that owns it, the two
// sides finding the same circle: the one that comes first as an atom of the home cell and a lift of it. Read
// from either side the answer is the same, which is what makes the circle counted once.
bool ownsCircle(std::size_t atom, std::size_t neighbour, const int3& image)
{
  if (atom != neighbour) return atom < neighbour;
  if (image.x != 0) return image.x > 0;
  if (image.y != 0) return image.y > 0;
  return image.z > 0;
}


std::vector<ExposedArc> exposedArcs(const PoreAccessibility& accessibility, double probeRadius,
                                    const BoundaryComponents& components)
{
  std::vector<ExposedArc> arcs;
  const double twoPi = 2.0 * std::numbers::pi;

  for (std::size_t i = 0; i < accessibility.atomPositions.size(); ++i)
  {
    const SphereBoundary& boundary = components.atoms[i];
    if (boundary.buried) continue;

    const double firstInflated = accessibility.atomRadii[i];
    const double3 centre = accessibility.atomPositions[i];

    for (const SphereCircle& circle : boundary.circles)
    {
      // The circle lies on both spheres it cuts, and each sphere's sweep finds it, so it is taken from the
      // side that owns it. That the two sides agree on which stretches are exposed is not an assumption --
      // covered by a third sphere is a statement about a point of space, not about which sphere it is looked
      // at from.
      if (!ownsCircle(i, circle.neighbourIndex, circle.neighbourImage)) continue;

      const double3 neighbourCentre =
          accessibility.atomPositions[circle.neighbourIndex] +
          accessibility.unitCell.cell * double3(static_cast<double>(circle.neighbourImage.x),
                                                     static_cast<double>(circle.neighbourImage.y),
                                                     static_cast<double>(circle.neighbourImage.z));

      ExposedArc common;
      common.radius = firstInflated * circle.sineHalfAngle;
      common.firstOffset = firstInflated * circle.cosineHalfAngle;
      common.separation = (neighbourCentre - centre).length();
      common.secondOffset = common.separation - common.firstOffset;
      common.firstInflated = firstInflated;
      common.firstBare = firstInflated - probeRadius;
      common.secondBare = accessibility.atomRadii[circle.neighbourIndex] - probeRadius;
      if (common.radius <= 1.0e-12 || common.separation <= 1.0e-12) continue;

      const std::size_t count = circle.numberOfArcs();
      for (std::size_t k = 0; k < count && k < circle.arcPatch.size(); ++k)
      {
        std::int32_t patch = circle.arcPatch[k];
        if (patch < 0) continue;  // the stretch is covered and carries no surface

        double extent = twoPi;
        if (!circle.cornerAngles.empty())
        {
          double begin = circle.cornerAngles[k];
          double end = (k + 1 < circle.cornerAngles.size()) ? circle.cornerAngles[k + 1] : circle.cornerAngles[0] + twoPi;
          extent = end - begin;
        }
        if (extent <= 1.0e-14) continue;

        ExposedArc arc = common;
        arc.extent = extent;
        arc.component = components.componentOfPatch[i][static_cast<std::size_t>(patch)];
        arcs.push_back(arc);
      }
    }
  }

  return arcs;
}


// One stretch of the turn through the crease that carries excluded surface.
struct TurnStretch
{
  double begin{0.0};
  double end{0.0};
};

// The turn the toroidal patch of one arc is traced through, in the angle psi measured from the point of the
// rolling probe nearest the axis, and clipped to where the patch is a surface at all.
//
// The probe's surface is at a distance s - r cos psi from the axis, and the toroidal patch is what it sweeps
// between the two tangency directions, psi from -first to second. When the rolling circle is wider than the
// probe that whole turn is a surface. When it is not, the probe reaches across the axis and the sweep folds
// back through it: the distance above goes negative for |psi| < acos(s/r), and there the sweep traces the
// inside of the spindle, which is solid and not boundary. So the turn is cut at that cusp on either side, and
// what is left is one stretch, or two, or none.
std::size_t toroidalTurn(const ExposedArc& arc, double probeRadius, std::array<TurnStretch, 2>& turns)
{
  const double begin = -std::atan2(arc.firstOffset, arc.radius);
  const double end = std::atan2(arc.secondOffset, arc.radius);
  if (end <= begin) return 0uz;

  if (arc.radius > probeRadius)
  {
    turns[0] = {begin, end};
    return 1uz;
  }

  const double cusp = std::acos(std::clamp(arc.radius / probeRadius, -1.0, 1.0));
  std::size_t pieces = 0uz;
  if (begin < -cusp) turns[pieces++] = {begin, std::min(-cusp, end)};
  if (end > cusp) turns[pieces++] = {std::max(cusp, begin), end};
  return pieces;
}


// The shell between the accessible and the excluded surface, over the piece belonging to one arc. It is the
// solid swept by the segment from a point of the arc to the excluded surface as the point runs along the arc
// and the segment turns through the crease, and the integral over the turn is elementary: the triangle the
// segment sweeps through dpsi, by Pappus, with its centroid two thirds of the way out. Where the rolling
// circle is smaller than the probe the segment reaches across the axis for |psi| < acos(s/r), and there the
// solid is only the part on this side of the axis: the segment cut at the axis, of length s / cos psi, with
// its centroid a third of the way out, which over the whole of that stretch is the wedge between the cusp
// circle and the axis. The turn is the same as the toroidal patch's: with unequal atoms the circle's plane
// can lie behind one centre, the turn then starts beyond the cusp on that side and crosses the axis nowhere.
double shellArcVolume(const ExposedArc& arc, double probeRadius)
{
  const double s = arc.radius;
  const double r = probeRadius;
  std::array<TurnStretch, 2> turns;
  const std::size_t pieces = toroidalTurn(arc, r, turns);

  double total = 0.0;
  for (std::size_t piece = 0; piece < pieces; ++piece)
  {
    total += r * r *
             (0.5 * s * (turns[piece].end - turns[piece].begin) -
              r / 3.0 * (std::sin(turns[piece].end) - std::sin(turns[piece].begin)));
  }

  if (s <= r)
  {
    const double begin = -std::atan2(arc.firstOffset, s);
    const double end = std::atan2(arc.secondOffset, s);
    const double cusp = std::acos(std::clamp(s / r, -1.0, 1.0));
    const double lower = std::max(begin, -cusp);
    const double upper = std::min(end, cusp);
    if (upper > lower) total += s * s * s / 6.0 * (std::tan(upper) - std::tan(lower));
  }
  return arc.extent * total;
}


// The area of the toroidal patch of one arc, which is the same turn with the surface element (s - r cos psi) r
// dphi dpsi integrated over it rather than a speed or a volume.
double toroidalPatchArea(const ExposedArc& arc, double probeRadius)
{
  std::array<TurnStretch, 2> turns;
  const std::size_t pieces = toroidalTurn(arc, probeRadius, turns);

  double total = 0.0;
  for (std::size_t piece = 0; piece < pieces; ++piece)
  {
    total += arc.radius * (turns[piece].end - turns[piece].begin) -
             probeRadius * (std::sin(turns[piece].end) - std::sin(turns[piece].begin));
  }
  return arc.extent * probeRadius * total;
}


// The arc's share of the derivative of the excluded volume, which is the integral of the normal speed of its
// toroidal patch. With the rolling circle at radius s(r) and offset t(r) from the first centre,
//
//   x = c + (t + r sin psi) e + (s - r cos psi) rho ,   n = cos psi rho - sin psi e ,
//   v_n = s' cos psi - t' sin psi - 1 ,                 dA = (s - r cos psi) r dphi dpsi ,
//
// and t' = (r_i - r_j)/d is constant while s' = (R_i - t t')/s, so the integral over the turn is elementary.
// The same cusp cuts the turn into the same pieces as the volume above.
double toroidalNormalSpeed(const ExposedArc& arc, double probeRadius)
{
  const double s = arc.radius;
  const double r = probeRadius;
  if (r <= 0.0) return 0.0;

  const double offsetSpeed = (arc.firstBare - arc.secondBare) / arc.separation;
  const double radiusSpeed = (arc.firstInflated - arc.firstOffset * offsetSpeed) / s;

  auto antiderivative = [&](double turn)
  {
    return s * radiusSpeed * std::sin(turn) - 0.5 * r * radiusSpeed * (turn + std::sin(turn) * std::cos(turn)) +
           s * offsetSpeed * std::cos(turn) + 0.5 * r * offsetSpeed * std::sin(turn) * std::sin(turn) - s * turn +
           r * std::sin(turn);
  };

  std::array<TurnStretch, 2> turns;
  const std::size_t pieces = toroidalTurn(arc, r, turns);

  double total = 0.0;
  for (std::size_t piece = 0; piece < pieces; ++piece)
  {
    total += antiderivative(turns[piece].end) - antiderivative(turns[piece].begin);
  }
  return arc.extent * r * total;
}


// One vertex of the accessible surface: a position at which the probe's centre touches three or more atoms at
// once, and so a corner where three or more toroidal patches meet. It carries the concave patch of the
// excluded surface.
struct SasVertex
{
  double3 position;
  std::size_t owner{0};  // the atom of the home cell whose sweep found it, and whose lift it is in
  std::vector<double3> contacts;     // Cartesian offsets to the same centres
  std::vector<double3> tangents;     // unit, from the vertex toward each touching atom's centre
  std::vector<double3> hullNormals;  // the region on the probe's sphere is where all of these are met
  double3 velocity{0.0, 0.0, 0.0};   // how the vertex moves as the probe grows
  // Whether it moves at all: false for a vertex that is there at this radius only (see 'solveVertexVelocity')
  bool smooth{true};
  std::int32_t component{-1};
};


// Solves a three by three system by Cramer's rule, returning false where the matrix is too near singular for
// the answer to mean anything.
bool solveThreeByThree(const std::array<double3, 3>& rows, const double3& right, double3& answer)
{
  double determinant = double3::dot(rows[0], double3::cross(rows[1], rows[2]));
  double scale = rows[0].length() * rows[1].length() * rows[2].length();
  if (scale <= 0.0 || std::abs(determinant) < vertexTolerance * scale) return false;

  std::array<double3, 3> columns = {double3(rows[0].x, rows[1].x, rows[2].x), double3(rows[0].y, rows[1].y, rows[2].y),
                                    double3(rows[0].z, rows[1].z, rows[2].z)};
  answer = double3(double3::dot(right, double3::cross(columns[1], columns[2])),
                   double3::dot(columns[0], double3::cross(right, columns[2])),
                   double3::dot(columns[0], double3::cross(columns[1], right))) *
           (1.0 / determinant);
  return true;
}


// Which connected surface a vertex is on, as far as one of the atoms it touches can say, added to `votes`.
//
// `direction` is the vertex as a unit direction from that atom's centre, and the vertex is a corner of the
// atom's exposed region: a crossing of two of its bounding circles that no third sphere covers. Of the two
// stretches of a circle meeting at such a crossing exactly one is exposed, since crossing the second circle
// takes the first into that sphere or out of it, and the exposed one carries the patch the corner belongs to.
// That is index arithmetic on the stretches of one circle, with no angle compared against another.
//
// The reason to ask every atom and every circle through the point rather than one of them is symmetry. Where
// four or more spheres meet in a point, as a framework's own symmetry arranges over and over, several
// crossings coincide there, and a stretch on either side of one of them can be covered by one of the others:
// that corner then names no patch at all. The probe resting in a six-ring of LTA touches six atoms and is
// such a corner on thirty circles, of which twelve answer.
//
// The answers agree, and not by luck: every patch meeting at a vertex is joined to the others across the arcs
// running into it, so they are all one surface and any of them names it. Placing the vertex from its position
// instead, as the fallback at the caller does, is not the same thing and not as good. That asks which stretch
// of a circle holds an angle which is the endpoint of two of them, so round-off decides, and an atom in the
// wall of a cage has one patch facing the cage and another facing the pore outside it: the decision can put a
// vertex of the one on the other, carrying the whole of that vertex's shell through the wall.
void gatherComponentVotes(const BoundaryComponents& components, std::size_t atomIndex, const double3& direction,
                          std::vector<std::pair<std::int32_t, std::size_t>>& votes)
{
  const SphereBoundary& boundary = components.atoms[atomIndex];
  if (boundary.buried) return;

  for (const SphereCircle& circle : boundary.circles)
  {
    if (circle.arcPatch.empty()) continue;

    // On this circle, and then at a corner of it. Both comparisons rest on the argument the tolerances are
    // named for: a point of the surface is on a circle of an atom it touches, and at a corner of it, either
    // exactly to round-off or not at all.
    if (std::abs(double3::dot(direction, circle.axis) - circle.cosineHalfAngle) > touchTolerance) continue;

    const double angle = circle.angleOf(direction);
    for (std::size_t corner = 0; corner < circle.cornerAngles.size(); ++corner)
    {
      double difference = std::abs(circle.cornerAngles[corner] - angle);
      difference = std::min(difference, 2.0 * std::numbers::pi - difference);
      if (difference > vertexTolerance) continue;

      // Stretch `corner` begins at this angle and the one before it ends there.
      const std::size_t stretches = circle.arcPatch.size();
      const std::int32_t after = circle.arcPatch[corner];
      const std::int32_t patch = (after >= 0) ? after : circle.arcPatch[(corner + stretches - 1) % stretches];
      if (patch < 0) continue;

      const std::int32_t component = components.componentOfPatch[atomIndex][static_cast<std::size_t>(patch)];
      if (component < 0) continue;
      auto found = std::find_if(votes.begin(), votes.end(), [&](const auto& vote) { return vote.first == component; });
      if (found != votes.end())
        ++found->second;
      else
        votes.emplace_back(component, 1uz);
    }
  }
}


// Every corner of the decomposition, once each rather than once per description of it, with nothing filled in
// but where it is and which atom's sweep found it.
//
// A corner is a crossing of two of the circles bounding one sphere that no third sphere covers, which is
// exactly a point on three spheres and inside none: a vertex of the accessible surface. Each is found once
// from every sphere it lies on and every circle through it, in as many lifts of the cell, so the copies are
// gathered here by position. They agree to round-off, so only the bins around a candidate are searched, and
// the search wraps because a corner on the face of the cell folds to either side of it.
std::vector<SasVertex> distinctCorners(const PoreAccessibility& accessibility,
                                       const BoundaryComponents& components)
{
  const UnitCell& unitCell = accessibility.unitCell;
  const int3 gridSize = accessibility.gridSize;

  auto binIndex = [&](const double3& fractional)
  {
    int3 bin(std::min(gridSize.x - 1, static_cast<int>(fractional.x * static_cast<double>(gridSize.x))),
             std::min(gridSize.y - 1, static_cast<int>(fractional.y * static_cast<double>(gridSize.y))),
             std::min(gridSize.z - 1, static_cast<int>(fractional.z * static_cast<double>(gridSize.z))));
    return std::make_pair(bin, UnitCell::binIndex(bin.x, bin.y, bin.z, gridSize));
  };

  const std::size_t numberOfBins =
      static_cast<std::size_t>(gridSize.x) * static_cast<std::size_t>(gridSize.y) * static_cast<std::size_t>(gridSize.z);
  std::vector<std::vector<std::size_t>> bins(numberOfBins);

  std::vector<SasVertex> corners;
  std::vector<double3> wrapped;  // the same positions folded into the cell, for the comparison

  for (std::size_t i = 0; i < accessibility.atomPositions.size(); ++i)
  {
    const SphereBoundary& boundary = components.atoms[i];
    if (boundary.buried) continue;
    const double radius = accessibility.atomRadii[i];
    const double3 centre = accessibility.atomPositions[i];

    for (const SphereCircle& circle : boundary.circles)
    {
      for (double angle : circle.cornerAngles)
      {
        double3 position = centre + circle.direction(angle) * radius;
        double3 fractional = double3::fract(unitCell.inverseCell * position);
        double3 folded = unitCell.cell * fractional;
        auto [bin, index] = binIndex(fractional);

        bool seen = false;
        for (int ox = -1; ox <= 1 && !seen; ++ox)
        {
          for (int oy = -1; oy <= 1 && !seen; ++oy)
          {
            for (int oz = -1; oz <= 1 && !seen; ++oz)
            {
              int bx = (bin.x + ox + gridSize.x) % gridSize.x;
              int by = (bin.y + oy + gridSize.y) % gridSize.y;
              int bz = (bin.z + oz + gridSize.z) % gridSize.z;
              for (std::size_t other : bins[UnitCell::binIndex(bx, by, bz, gridSize)])
              {
                double3 delta = unitCell.applyPeriodicBoundaryConditions(folded - wrapped[other]);
                if (delta.length() < vertexTolerance)
                {
                  seen = true;
                  break;
                }
              }
            }
          }
        }
        if (seen) continue;

        SasVertex vertex;
        vertex.position = position;
        vertex.owner = i;
        bins[index].push_back(corners.size());
        corners.push_back(vertex);
        wrapped.push_back(folded);
      }
    }
  }

  return corners;
}


// The directions from a vertex to the centres of the atoms it touches, asked of the structure rather than
// remembered from the corner the vertex came from. That is what makes a vertex on four spheres or more come
// out right without being a case of its own: it is one vertex with four tangent directions.
//
// False where the point is not on the surface after all --- buried under an atom, or touching fewer than
// three. `votes` collects what each touching atom can say about which connected surface the vertex is on.
bool gatherTangents(const PoreAccessibility& accessibility, const BoundaryComponents& components,
                    SasVertex& vertex, std::vector<std::pair<std::int32_t, std::size_t>>& votes)
{
  votes.clear();
  for (const NeighbourImage& image :
       accessibility.neighbourAtomImages(vertex.position, accessibility.maximumAtomRadius + touchTolerance))
  {
    double distance = image.delta.length();
    if (distance < image.radius - touchTolerance) return false;  // buried after all, and on no surface

    if (distance < image.radius + touchTolerance && distance > 1.0e-12 &&
        !components.atoms[image.index].buried)  // a sphere with no surface touches nothing
    {
      vertex.contacts.push_back(image.delta);
      vertex.tangents.push_back(image.delta * (1.0 / distance));
      gatherComponentVotes(components, image.index, image.delta * (-1.0 / distance), votes);
    }
  }
  return vertex.tangents.size() >= 3;
}


// The convex hull of contact directions that are all in front of one plane through the centre of the probe, the
// one that 'middle' is the normal of: the contacts that are its corners, once round, counter-clockwise as seen from
// outside, so that the plane through the centre and two corners in a row, taken in that order, faces the hull. It
// is the hull of points in a plane, the one the directions are projected on from the centre, with 'rightwards' and
// 'upwards' for its axes ('rightwards', 'upwards' and 'middle' a right-handed frame): three directions in front of
// the plane turn as their three points do. False where a contact is not in front of the plane.
//
// The points are sorted by their two coordinates and the turn is that of those same numbers: taken in the order of
// their angles round a pole with the triple product for a turn, two contacts at one angle and different heights
// (or at angles that differ in the last digit) came in the order the sort left them in, and the chain then went
// back on itself, with a contact in it twice and others 1e-7 behind its planes. The turns are taken as the numbers
// have them, and a contact on a side of the hull is no corner of it.
bool hullInFrontOf(const std::vector<double3>& t, const double3& rightwards, const double3& upwards,
                   const double3& middle, std::vector<std::size_t>& hull)
{
  struct Point
  {
    double x{};
    double y{};
    std::size_t contact{};
  };
  std::vector<Point> points;
  points.reserve(t.size());
  for (std::size_t contact = 0; contact < t.size(); ++contact)
  {
    const double depth = double3::dot(t[contact], middle);
    if (!(depth > 0.0)) return false;
    points.push_back({double3::dot(t[contact], rightwards) / depth, double3::dot(t[contact], upwards) / depth, contact});
  }
  std::ranges::sort(points, [](const Point& a, const Point& b) { return a.x < b.x || (a.x == b.x && a.y < b.y); });
  const auto turn = [](const Point& a, const Point& b, const Point& c)
  { return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x); };

  std::vector<Point> corners;
  const auto addSide = [&](const auto& side)
  {
    const std::size_t base = corners.size();
    for (const Point& point : side)
    {
      while (corners.size() >= base + 2 && turn(corners[corners.size() - 2], corners.back(), point) <= 0.0)
      {
        corners.pop_back();
      }
      corners.push_back(point);
    }
    corners.pop_back();  // the last one of a side is the first one of the next
  };
  addSide(points);
  addSide(std::views::reverse(points));
  hull.clear();
  for (const Point& corner : corners) hull.push_back(corner.contact);
  return true;
}

// The planes bounding the patch of a probe pinched between two atoms: the contacts 'a' and 'b' are all but opposite
// and corners in a row of the hull of the contacts, every other contact being to one side of the plane through the
// two. The patch is the wedge about the axis of the two from the other contact furthest round it one way to the one
// furthest the other way, each of its two planes given once with either of the two. False where that wedge has no
// width: fewer than two other contacts apart from the axis, or all of them at one angle about it.
//
// The plane through the two is a side of the hull, and it turns about their axis with their last digits: it goes
// through the direction both lean to, the sum of two directions that all but cancel. Whatever it is, it is not what
// bounds the surface. The two atoms cut one another in a circle of all but no radius about their axis, the crease
// the probe rolls in between them, and this corner is one end of the stretch of it that no other atom covers. The
// other end is a hair away, where the crease runs into the first of the other atoms, and the probe resting there
// takes from this one's patch all that is beyond the plane halfway between the two positions, as this one does
// from that one's ('vertexTerms'). That plane goes through the axis, the two positions being on a circle about it,
// and through the direction to that atom, being as far from its centre the one as the other. What the two patches
// keep between them is the wedge between the other contacts, whichever way the plane through the two faces; and
// with the two exactly opposite that wedge is the hull itself (the edges 'from the one to the other by the
// contacts furthest to either side', at the end of 'hullOfManyContacts').
//
// The clipping cannot be left to the other end. Where the crease is short enough that the plane through the two
// is not known, the other end is the same corner to the tolerance corners are told apart by, or a corner that is
// dropped for resting on three atoms too near one plane; so the wedge is given here, and a corner that is kept at
// the other end takes nothing from it and keeps nothing itself.
//
// 'towards' is a direction the other contacts are in front of and the axis is all but square to: the angles about
// the axis are taken from it, and are within a quarter turn of it either way.
bool wedgeBetweenOpposite(const std::vector<double3>& t, std::size_t a, std::size_t b, const double3& towards,
                          double pairTolerance, std::vector<double3>& normals,
                          std::vector<std::pair<std::size_t, std::size_t>>& pairs)
{
  normals.clear();
  pairs.clear();

  const double3 axis = (t[a] - t[b]).normalized();
  const double3 reference = (towards - double3::dot(towards, axis) * axis).normalized();
  const double3 sideways = double3::cross(axis, reference);

  std::size_t first = a;
  std::size_t last = a;
  double least = std::numeric_limits<double>::max();
  double most = -std::numeric_limits<double>::max();
  for (std::size_t c = 0; c < t.size(); ++c)
  {
    if (c == a || c == b) continue;
    const double3 across = t[c] - double3::dot(t[c], axis) * axis;
    if (across.length() < pairTolerance) continue;  // (all but in the direction of one of the two)
    const double angle = std::atan2(double3::dot(across, sideways), double3::dot(across, reference));
    if (angle < least)
    {
      least = angle;
      first = c;
    }
    if (angle > most)
    {
      most = angle;
      last = c;
    }
  }
  if (first == last) return false;

  // (the angles go up counter-clockwise about the axis: a direction between the two is in front of both planes)
  const double3 fromFirst = double3::cross(axis, t[first]).normalized();
  const double3 uptoLast = double3::cross(t[last], axis).normalized();
  for (const std::size_t end : {a, b})
  {
    normals.push_back(fromFirst);
    pairs.emplace_back(end, first);
  }
  for (const std::size_t end : {a, b})
  {
    normals.push_back(uptoLast);
    pairs.emplace_back(end, last);
  }
  return true;
}

// The planes bounding the concave patch of a probe resting on four atoms or more: the great circles through the
// pairs of contact directions that are edges of their spherical convex hull, each facing the hull. False where the
// directions bound no patch; true with no plane at all where they lie in no hemisphere (a probe held between atoms
// on every side, four at the corners of a tetrahedron for one): every pair then has contacts on both sides, the
// triangles between the contacts cover the probe's sphere, and the patch is all of it.
//
// A fourth sphere counts as touching within 'contactTolerance' of the vertex, so its direction is known to about
// that, and the side of a plane a contact lies on is decided no finer ('sideTolerance'). It was decided at 1e-9, a
// hundredth of what the contacts are gathered at: four contacts within 1e-7 of one plane, alternately above and
// below it, left every pair with a contact on either side, no edge at all, and no patch. Contacts all within the
// tolerance of one plane are taken in order round it, each plane facing the way the contacts lean as a whole (by
// the triples of them that go all the way round, or by all of them against all the planes where none do, see
// below), as three contacts are taken round their cycle: the patch is the hemisphere where they go all the way
// round and a sliver where they leave more than half the circle open; contacts that are on both sides of the
// plane all the same, and all the way round, are in no hemisphere, and are asked for first. Contacts that are not
// within the tolerance of one plane have the hull of their points in the plane they are projected on from the
// centre, which has no tolerance (see there). The plane through two directions all but parallel turns with the
// last digits of them, and is left out: the two are one corner of the hull, and the planes of the corners next to
// it bound the same patch to what the directions are known. Two directions all but opposite that are corners in a
// row are another matter: the plane through them turns with their last digits too, but it is a side of the hull,
// half a circle long, that nothing else stands in for. The probe is pinched between two atoms there, and the patch
// is the wedge about the axis of the two between the other contacts ('wedgeBetweenOpposite'), which has no width
// where the contacts are all within the tolerance of one plane: no patch.
bool hullOfManyContacts(const std::vector<double3>& t, double contactTolerance, std::vector<double3>& normals,
                        std::vector<std::pair<std::size_t, std::size_t>>& pairs)
{
  const double sideTolerance = 4.0 * contactTolerance;
  // Two directions closer to parallel or opposite than the directions are known to have no plane of their own. The
  // bound was 1e-5, a hundred times that: four contacts on half a circle, lifted by 2e-6 out of its plane, have
  // their first and last 4e-6 from opposite, and the plane through those two, which closes the patch, was left
  // out. The patch was then the hemisphere over the three other planes, twice the quarter of the sphere it is.
  const double pairTolerance = sideTolerance;
  // The side of a plane taken as it is computed, for the question that the tolerance must not decide (below): the
  // contacts of a framework that are in one plane by its symmetry are in it to the last digits, and are not taken
  // for contacts on both sides of it.
  constexpr double strictTolerance = 1.0e-10;
  const std::size_t touching = t.size();

  // the plane of the two directions furthest from parallel
  double3 pole(0.0, 0.0, 0.0);
  double longest = 0.0;
  std::size_t first = 0;
  for (std::size_t a = 0; a + 1 < touching; ++a)
  {
    for (std::size_t b = a + 1; b < touching; ++b)
    {
      const double3 normal = double3::cross(t[a], t[b]);
      const double length = normal.length();
      if (length > longest)
      {
        longest = length;
        pole = normal * (1.0 / length);
        first = a;
      }
    }
  }
  if (longest < pairTolerance) return false;

  bool coplanar = true;
  for (const double3& direction : t)
  {
    const double side = double3::dot(pole, direction);
    if (std::abs(side) > sideTolerance) coplanar = false;
  }
  // Contacts on both sides of every plane through two of them, and all the way round, lie in no hemisphere: four
  // at the corners of a flattened tetrahedron, alternately 1.5e-7 above and below a plane, hold the probe as those
  // of a regular one do, and the patch is the whole sphere. Taken round the plane as below they gave half of it,
  // and, where the vertex is asked how it moves, a velocity of one over the flattening. They lie in no hemisphere
  // where no plane through two of them has the others on one side, which is asked here as the numbers have it and
  // not within the tolerance. It is asked of every set of contacts and not of those within the tolerance of one
  // plane only: with one pair lifted by 1e-5 and the other let down by 1.5e-7 the contacts are not within it, and
  // in the search for the edges of the hull below, which is within the tolerance, the pair let down counted as on
  // the plane of the pair lifted: an edge, and a hemisphere for the whole sphere.
  {
    bool inNoHemisphere = true;
    for (std::size_t a = 0; a + 1 < touching && inNoHemisphere; ++a)
    {
      for (std::size_t b = a + 1; b < touching && inNoHemisphere; ++b)
      {
        double3 normal = double3::cross(t[a], t[b]);
        const double length = normal.length();
        if (length < pairTolerance) continue;
        normal = normal * (1.0 / length);
        bool anyPositive = false;
        bool anyNegative = false;
        for (std::size_t c = 0; c < touching; ++c)
        {
          if (c == a || c == b) continue;
          const double side = double3::dot(normal, t[c]);
          if (side > strictTolerance) anyPositive = true;
          if (side < -strictTolerance) anyNegative = true;
        }
        if (!(anyPositive && anyNegative)) inNoHemisphere = false;
      }
    }
    if (inNoHemisphere) return true;  // no plane: the whole sphere
  }

  if (coplanar)
  {
    const double3 u = t[first];
    const double3 v = double3::cross(pole, u);
    std::vector<std::size_t> order(touching);
    std::iota(order.begin(), order.end(), 0uz);
    std::vector<double> angle(touching);
    for (std::size_t i = 0; i < touching; ++i) angle[i] = std::atan2(double3::dot(t[i], v), double3::dot(t[i], u));
    std::ranges::sort(order, [&](std::size_t a, std::size_t b) { return angle[a] < angle[b]; });

    // The way round. The pole was turned to the side the contacts lean to, by the sum of their heights over the
    // plane; but that plane is the one through two of the contacts and not the one they are nearest to, so it is
    // tilted, and the heights of contacts crowded on one side of the circle are all of the sign of the tilt. Four
    // contacts at 0, 45, 90 and 190 degrees, 6e-8 below the plane of the first and third at 45 and 3e-8 above it at
    // 190, are all on the upper side of a plane tilted by 1e-7, and their heights sum to less than nothing: the
    // planes then faced the lower hemisphere, the patch was the wrong half of the probe's sphere, and with it the
    // sign of everything the vertex carries. Three contacts in order that go all the way round (each less than
    // half a turn from the next) have a triple product of the sign of the side they lean to whatever the tilt,
    // since a tilt adds to the heights a combination of the two other coordinates, which a determinant does not
    // see, so those triples decide, all of one sign where the contacts are in a hemisphere at all.
    //
    // Contacts that leave half the circle open have no such triple, and were still taken by the sum of the heights.
    // They bound a sliver, the thin polygon they are the corners of, and which way round decides whether the
    // planes face that sliver or the one opposite it on the sphere: for contacts on a circle a little off the
    // great one (all at one small height, the plain case) the heights over the tilted plane are below it between
    // the two contacts it goes through and above it outside them, and their sum had the wrong sign more often
    // than not. Their planes were then turned to face the contacts as a whole: the sum over the planes of the
    // heights of all the contacts over each, sum_i (t_i x t_i+1) . sum_k t_k, the closing plane among them. That
    // is a sum of triple products as well, which the tilt does not enter, every one of them of the sign of the
    // height where the contacts are the corners of their sliver in the order they are taken in.
    //
    // Whether the contacts go all the way round is the widest gap between two of them in a row being less than
    // half a turn. It was asked as whether three of them have every gap less than half a turn, which four at the
    // corners of a square do not, the gaps of any three of them being a quarter, a quarter and a half; and the
    // triples that decide were those same ones, so that a contact out of the plane and opposite another one on
    // the circle, half a turn from it in every triple it is in, decided nothing: with three contacts in the plane
    // all the way round the sum was nought, the order was left as it came, and the planes faced the hemisphere the
    // fourth contact is not in. A triple with a gap of half a turn has a triple product of the sign of the lean
    // like the others (it is the heights weighted with the sines of the gaps, one of which is then nought), so
    // those are counted too.
    //
    // Contacts that leave half the circle open are not taken round in the order of their angles at all. They are
    // the corners of a sliver only where their heights are convex along the arc: with heights that go up and down
    // the plane through two contacts next to each other is a diagonal of the sliver, with contacts on both sides
    // of it. Its sides are the edges of the convex hull of the contacts, which is found below.
    double3 around = pole;  // the direction the contacts go round counter-clockwise in the order they are taken in
    {
      // (an angle is known to the rounding of 'atan2': a gap of half a turn is one within this of it)
      constexpr double rounding = 1.0e-9;
      std::size_t afterWidest = 0;
      double widest = -1.0;
      for (std::size_t i = 0; i < touching; ++i)
      {
        const std::size_t next = (i + 1) % touching;
        const double gap = angle[order[next]] - angle[order[i]] + (next == 0 ? 2.0 * std::numbers::pi : 0.0);
        if (gap > widest)
        {
          widest = gap;
          afterWidest = next;
        }
      }

      if (widest >= std::numbers::pi - rounding)
      {
        // The contacts along their arc, from one end to the other, and their convex hull: they are in one open
        // hemisphere, where the triple product of three directions is the turn of the three points in the plane
        // the hemisphere is projected on from the centre, so that the hull is that of points in a plane, the lower
        // side along the arc and the upper side back. Taken counter-clockwise as seen from outside, the plane of
        // each edge faces the hull. The turns are taken as the numbers have them: contacts in one plane to the
        // last digits are the two ends of the arc and nothing between, a sliver of no width.
        std::vector<std::size_t> along(touching);
        for (std::size_t i = 0; i < touching; ++i) along[i] = order[(afterWidest + i) % touching];
        // Ends that are opposite each other are in no open hemisphere, and the plane through them, which closes
        // the sliver, turns with their last digits. It was left out and the planes of the others kept: those are
        // all but one plane, and what they bound without the one that closes them is a hemisphere, for contacts
        // whose hull is a sliver between two half circles from one end to the other. There is no patch to bound.
        if (double3::cross(t[along.front()], t[along.back()]).length() < pairTolerance) return false;

        // The hull is taken of the points themselves, in the plane they are projected on from the centre
        // ('hullInFrontOf'): the one that faces the middle of the arc, with one axis along the chord from end to
        // end and the other along the pole.
        const double3 chord = t[along.back()] - t[along.front()];
        const double3 alongTheChord = (chord - double3::dot(chord, pole) * pole).normalized();
        const double3 middle = double3::cross(alongTheChord, pole);
        const double3 upwards = double3::cross(middle, alongTheChord);
        // A contact that is not in front of that plane: the arc is half a circle to the digits its angles are
        // known to, with ends that the heights alone keep from being opposite. As for opposite ends, the hull
        // is a sliver of no width, and there is no patch.
        std::vector<std::size_t> hull;
        if (!hullInFrontOf(t, alongTheChord, upwards, middle, hull)) return false;

        for (std::size_t i = 0; i < hull.size(); ++i)
        {
          const std::size_t a = hull[i];
          const std::size_t b = hull[(i + 1) % hull.size()];
          const double3 normal = double3::cross(t[a], t[b]);
          const double length = normal.length();
          if (length < pairTolerance)
          {
            // Two corners in a row that are all but opposite, a contact next to one end with the other end: as for
            // two ends that are opposite, there is no patch. Left out like two contacts in one direction, the
            // planes that were kept bounded a hemisphere.
            if (double3::dot(t[a], t[b]) < 0.0) return false;
            continue;  // (two contacts all but in one direction)
          }
          normals.push_back(normal * (1.0 / length));
          pairs.emplace_back(a, b);
        }
        return !normals.empty();
      }

      // Contacts that go all the way round by less than their directions are known. Whether the widest gap is
      // half a turn is asked above to the rounding of an angle, 1e-9, and the directions are known to no better
      // than 'pairTolerance', four hundred times that: in between, the two contacts across the gap are closer to
      // opposite than they are known, and the ring is closed by the numbers and open for all that is known of it.
      // The plane through the two, which is the side of the hull across the gap, was left out and the others
      // kept, which are all but the plane of the ring: a hemisphere, for four contacts at 0, 60, 120 and 180
      // degrees less 5e-8, all 1.5e-7 above the plane, and with it a share of the derivative for a vertex that
      // moves at one over that height. The probe is pinched between the two, and its patch is the wedge about
      // their axis between the other contacts ('wedgeBetweenOpposite'): those are all to one side of the two and
      // within the tolerance of one plane with them, a wedge of no width. There is no patch, as for the ends of an
      // open arc that are opposite, and it is asked in the same way, by the plane of the two and not by the gap.
      // For two contacts at heights h and h' over the plane of the ring and a gap g between their angles round it,
      //
      //   |t x t'|^2 = sin^2 g + sin^2 (h + h')    (to the squares of the heights, for g near half a turn),
      //
      // so that a pair closer to opposite than 'pairTolerance' has a gap within 'pairTolerance' of half a turn,
      // on either side of it, and a gap further than that from half a turn has a plane that is known. Which side
      // of half a turn the rounding puts such a gap on therefore decides nothing: it is refused here and there.
      for (std::size_t i = 0; i < touching; ++i)
      {
        const double3& here = t[order[i]];
        const double3& next = t[order[(i + 1) % touching]];
        if (double3::dot(here, next) < 0.0 && double3::cross(here, next).length() < pairTolerance) return false;
      }

      double sense = 0.0;
      for (std::size_t i = 0; i + 2 < touching; ++i)
      {
        for (std::size_t j = i + 1; j + 1 < touching; ++j)
        {
          for (std::size_t k = j + 1; k < touching; ++k)
          {
            const double toSecond = angle[order[j]] - angle[order[i]];
            const double toThird = angle[order[k]] - angle[order[j]];
            if (toSecond <= std::numbers::pi + rounding && toThird <= std::numbers::pi + rounding &&
                toSecond + toThird >= std::numbers::pi - rounding)
            {
              sense += double3::dot(t[order[i]], double3::cross(t[order[j]], t[order[k]]));
            }
          }
        }
      }
      // (contacts in one plane to the last digit lean to neither side by their triples; the planes then face
      // the contacts as a whole)
      if (sense == 0.0)
      {
        double3 planes(0.0, 0.0, 0.0);
        double3 contacts(0.0, 0.0, 0.0);
        for (std::size_t i = 0; i < touching; ++i)
        {
          planes = planes + double3::cross(t[order[i]], t[order[(i + 1) % touching]]);
          contacts = contacts + t[order[i]];
        }
        sense = double3::dot(planes, contacts);
      }
      if (sense < 0.0)
      {
        std::ranges::reverse(order);
        around = -pole;
      }
    }

    // The contacts that go all the way round, in the order of their angles, are the corners of a polygon around
    // the direction they lean to, and its sides are the planes only where it is convex. A contact that leans more
    // than the two next to it is inside the hull of the others: the planes through it had those others behind
    // them, by the difference of the leans. Such a corner turns the other way (the triple product of the one
    // before it, itself and the one after it is negative, as in the hull of an open arc above) and is taken out,
    // until none is left: a polygon around a point inside it that has no such corner is the convex hull of its
    // corners. Corners in one plane with those next to them stay, their turn being nought.
    //
    // The turn of a corner can only be a wrong one where the way from the one before it to the one after it is less
    // than half a turn round the ring. With more than that the triple product is the sum of the three leans, each
    // times a sine that is not negative, and for corners of no lean, a ring that is in one plane to the last digits,
    // it is the rounding of nought and of either sign. Four of five contacts in one plane and the fifth 1e-7 above
    // it lost the fifth, as they should, and then one of the four to a rounding: the three that were left were
    // within less than half a circle, and the plane that closed them faced the other hemisphere than the two others.
    const auto withinHalfATurn = [&](std::size_t before, std::size_t after)
    {
      const double across = double3::dot(double3::cross(t[before], t[after]), around);
      // (two at one angle are no way apart, to the rounding of it)
      return across > (double3::dot(t[before], t[after]) > 0.0 ? -1.0e-9 : 0.0);
    };
    std::vector<std::size_t> corners(order.begin(), order.begin() + static_cast<std::ptrdiff_t>(touching));
    for (bool removed = true; removed && corners.size() > 3;)
    {
      removed = false;
      for (std::size_t i = 0; i < corners.size() && corners.size() > 3; ++i)
      {
        const std::size_t before = corners[(i + corners.size() - 1) % corners.size()];
        const std::size_t after = corners[(i + 1) % corners.size()];
        if (withinHalfATurn(before, after) &&
            double3::dot(t[before], double3::cross(t[corners[i]], t[after])) < 0.0)
        {
          corners.erase(corners.begin() + static_cast<std::ptrdiff_t>(i));
          removed = true;
          break;
        }
      }
    }

    for (std::size_t i = 0; i < corners.size(); ++i)
    {
      const std::size_t a = corners[i];
      const std::size_t b = corners[(i + 1) % corners.size()];
      const double3 normal = double3::cross(t[a], t[b]);
      const double length = normal.length();
      // Two contacts all but in one direction, which are one corner. Two all but opposite come here as well, but
      // only with a corner taken out between them, no two in a row round the ring being that (they were refused
      // above). That corner is above the side from the one to the other where the side passes it: with the two at
      // heights h and h' over the plane of the ring, a gap g apart, and the corner at height k, an angle f on from
      // the first, k sin g > (h + h') sin f. The side leans from the plane of the ring by (h + h') / sin g, away
      // from that corner, which is therefore less than k / sin f, the tolerance the contacts are in one plane by:
      // the plane left out is the plane of the ring to what is known, and the planes of the other corners bound
      // the same hemisphere without it. (Opposite to the last digit, in a ring that is in one plane by symmetry,
      // the corner is taken out by the sign of a rounding error and the plane has no digits at all.)
      if (length < pairTolerance) continue;
      normals.push_back(normal * (1.0 / length));
      pairs.emplace_back(a, b);
    }
    return !normals.empty();
  }

  // Contacts that are not within the tolerance of one plane, in an open hemisphere: their hull is that of points
  // in a plane, as the hull of an open arc is above. The plane is the one that faces the middle of the smallest
  // cap that holds the contacts, which has two of them or three of them on its rim, so the middle is looked for
  // between every two and behind every three.
  //
  // Every pair was asked instead whether the other contacts are on one side of its plane, within the tolerance of
  // the contacts at first and within 1e-10 after. Of four contacts round a ring that is buckled by more than the
  // tolerance, a diagonal can have one of the two others 1e-5 in front of its plane and the other 3e-7 behind it,
  // or 5e-11 behind it. That one counted as in the plane and the diagonal as an edge, and its plane, which faces
  // the contact in front of it, is all but opposite to the planes of the sides of the ring: the patch, half a
  // sphere, was the sliver between them, 1e-5 of it, and where two diagonals passed and no side did, there were
  // two planes and no patch. A contact can be within a tolerance however fine it is. The hull of the points asks
  // for none: its corners are taken once round, and every contact is in front of every plane or in it.
  {
    double3 inside(0.0, 0.0, 0.0);
    double depth = 0.0;
    const auto consider = [&](const double3& direction)
    {
      const double length = direction.length();
      if (!(length > 1.0e-12)) return;
      const double3 unit = direction * (1.0 / length);
      double lowest = 1.0;
      for (const double3& contact : t) lowest = std::min(lowest, double3::dot(unit, contact));
      if (lowest > depth)
      {
        depth = lowest;
        inside = unit;
      }
    };
    double3 all(0.0, 0.0, 0.0);
    for (const double3& contact : t) all = all + contact;
    consider(all);
    for (std::size_t a = 0; a + 1 < touching; ++a)
    {
      for (std::size_t b = a + 1; b < touching; ++b)
      {
        consider(t[a] + t[b]);
        for (std::size_t c = b + 1; c < touching; ++c)
        {
          const double3 axis = double3::cross(t[b] - t[a], t[c] - t[a]);
          consider(axis);
          consider(-axis);
        }
      }
    }

    if (depth > 0.0)
    {
      const double3 least = std::abs(inside.x) <= std::abs(inside.y) && std::abs(inside.x) <= std::abs(inside.z)
                                ? double3(1.0, 0.0, 0.0)
                                : (std::abs(inside.y) <= std::abs(inside.z) ? double3(0.0, 1.0, 0.0)
                                                                            : double3(0.0, 0.0, 1.0));
      const double3 rightwards = double3::cross(least, inside).normalized();
      const double3 upwards = double3::cross(inside, rightwards);
      std::vector<std::size_t> hull;
      if (hullInFrontOf(t, rightwards, upwards, inside, hull))
      {
        for (std::size_t i = 0; i < hull.size(); ++i)
        {
          const std::size_t a = hull[i];
          const std::size_t b = hull[(i + 1) % hull.size()];
          const double3 normal = double3::cross(t[a], t[b]);
          const double length = normal.length();
          if (length < pairTolerance)
          {
            if (double3::dot(t[a], t[b]) > 0.0) continue;  // (two contacts all but in one direction)
            // Two corners in a row that are all but opposite, both on the rim of the cap: the side between them
            // is half a great circle, the one side of this hull that has every other contact in front of it. It
            // was left out like two contacts all but in one direction. Of (1, 0, 1e-7), (-1, 0, 1e-7),
            // (0.5, 0.7, 0.51) and (-0.5, 0.5, 0.71), a hull of three corners, two planes were left, too few, and
            // the vertex was dropped with its shell; with a fifth contact three planes were left, all but one
            // plane, and the patch was a hemisphere. It is the wedge between the other contacts: 0.65 steradians
            // of the first (between the third contact and the fourth), which is what the two ends of the crease
            // between the two atoms carry together where they are far enough apart to be two corners.
            return wedgeBetweenOpposite(t, a, b, inside, pairTolerance, normals, pairs);
          }
          normals.push_back(normal * (1.0 / length));
          pairs.emplace_back(a, b);
        }
        // (fewer than three planes: a hull of no width, and no patch)
        return normals.size() >= 3;
      }
    }
  }

  // Contacts in a hemisphere and in no open one, to the digits they have: some of them go all the way round its
  // rim, or two of them are opposite each other. There is no plane to project those on.
  //
  // The hemisphere is the one of the plane through two contacts that has the others furthest in front of it, or
  // least behind it: none of them is behind it by more than the rounding the hemisphere was asked with above.
  // Where the contacts in that plane, to the same rounding, go all the way round it, the hull is the hemisphere,
  // and that one plane bounds it, given once for every two of those contacts in a row. The planes were those of
  // the pairs with no contact behind them, each plane worked out from its own two contacts: two contacts on the
  // rim that are all but opposite, 0.03 degrees from it, have a plane that turns by 1e-7 where one of them is
  // 5e-11 off the rim, which put a third contact of the rim behind it and left two planes of the three.
  {
    double3 rimNormal(0.0, 0.0, 0.0);
    double leastBehind = -std::numeric_limits<double>::max();
    for (std::size_t a = 0; a + 1 < touching; ++a)
    {
      for (std::size_t b = a + 1; b < touching; ++b)
      {
        double3 normal = double3::cross(t[a], t[b]);
        const double length = normal.length();
        if (length < pairTolerance) continue;
        normal = normal * (1.0 / length);
        double lowest = std::numeric_limits<double>::max();
        double highest = -std::numeric_limits<double>::max();
        for (std::size_t c = 0; c < touching; ++c)
        {
          if (c == a || c == b) continue;
          const double side = double3::dot(normal, t[c]);
          lowest = std::min(lowest, side);
          highest = std::max(highest, side);
        }
        if (lowest > leastBehind)
        {
          leastBehind = lowest;
          rimNormal = normal;
        }
        if (-highest > leastBehind)
        {
          leastBehind = -highest;
          rimNormal = -normal;
        }
      }
    }

    std::vector<std::size_t> rim;
    for (std::size_t c = 0; c < touching; ++c)
    {
      if (double3::dot(rimNormal, t[c]) <= strictTolerance) rim.push_back(c);
    }
    if (leastBehind >= -strictTolerance && rim.size() >= 3)
    {
      const double3 u = (t[rim.front()] - double3::dot(t[rim.front()], rimNormal) * rimNormal).normalized();
      const double3 v = double3::cross(rimNormal, u);
      std::vector<double> angle(touching, 0.0);
      for (const std::size_t c : rim) angle[c] = std::atan2(double3::dot(t[c], v), double3::dot(t[c], u));
      std::ranges::sort(rim, [&](std::size_t a, std::size_t b) { return angle[a] < angle[b]; });
      // (an angle is known to the rounding of 'atan2': a gap of half a turn is one within this of it)
      constexpr double rounding = 1.0e-9;
      double widest = 0.0;
      for (std::size_t i = 0; i < rim.size(); ++i)
      {
        const std::size_t next = (i + 1) % rim.size();
        widest = std::max(widest, angle[rim[next]] - angle[rim[i]] + (next == 0 ? 2.0 * std::numbers::pi : 0.0));
      }
      if (widest < std::numbers::pi - rounding)
      {
        for (std::size_t i = 0; i < rim.size(); ++i)
        {
          normals.push_back(rimNormal);
          pairs.emplace_back(rim[i], rim[(i + 1) % rim.size()]);
        }
        return true;
      }
    }
  }

  // What is left has two contacts opposite each other, or all but: the edges of the hull run from the one to the
  // other by the contacts furthest to either side, and the other contacts are well clear of the planes of those:
  // the pairs that have no contact behind their plane.
  for (std::size_t a = 0; a + 1 < touching; ++a)
  {
    for (std::size_t b = a + 1; b < touching; ++b)
    {
      double3 normal = double3::cross(t[a], t[b]);
      const double length = normal.length();
      if (length < pairTolerance) continue;
      normal = normal * (1.0 / length);

      // (the side of each other contact as the numbers have it, as where it is asked whether the contacts lie in
      // a hemisphere at all, above)
      bool anyPositive = false;
      bool anyNegative = false;
      double sides = 0.0;
      for (std::size_t c = 0; c < touching; ++c)
      {
        if (c == a || c == b) continue;
        const double side = double3::dot(normal, t[c]);
        sides += side;
        if (side > strictTolerance) anyPositive = true;
        if (side < -strictTolerance) anyNegative = true;
      }
      if (anyPositive && anyNegative) continue;  // not an edge of the hull
      // with every other direction within the tolerance of the plane, the side they lean to as a whole
      const bool flip = anyNegative || (!anyPositive && sides < 0.0);
      normals.push_back(flip ? -normal : normal);
      pairs.emplace_back(a, b);
    }
  }
  // no edge at all: the contacts lie in no hemisphere, and the patch is the whole sphere
  return normals.empty() || normals.size() >= 3;
}


// Whether the contacts are a ring round the probe: all within 'tolerance' of one plane through its centre, and all
// the way round it. 'normals' are the planes of the patch they bound ('hullOfManyContacts'), which face one way for a
// ring that leans to one side, and are none where some of its contacts are above the plane and others below it so
// that they lie in no hemisphere; contacts along an arc have a plane that closes their sliver from the other side.
// 'axis' is the normal of the plane of the ring, to the side the patch faces.
//
// A ring of atoms that the probe all but fits through has two places for it, one on either side of the plane of the
// ring and each the mirror image of the other. The patch of each is half its sphere, on the side the other one is on,
// and the other covers it but for a band as wide as the two are apart: as the ring opens their area goes to nothing,
// and it is nothing for a ring the probe goes through.
bool contactsAreARing(const std::vector<double3>& contacts, const std::vector<double3>& normals, double tolerance,
                      double3& axis)
{
  axis = double3(0.0, 0.0, 0.0);
  for (const double3& normal : normals) axis = axis + normal;
  if (normals.empty())
  {
    // (the plane of the two contacts furthest from parallel)
    for (std::size_t a = 0; a + 1 < contacts.size(); ++a)
    {
      for (std::size_t b = a + 1; b < contacts.size(); ++b)
      {
        const double3 normal = double3::cross(contacts[a], contacts[b]);
        if (normal.length() > axis.length()) axis = normal;
      }
    }
  }
  const double length = axis.length();
  if (!(length > tolerance)) return false;
  axis = axis * (1.0 / length);
  return std::ranges::all_of(normals, [&](const double3& normal) { return double3::dot(normal, axis) > 0.0; }) &&
         std::ranges::all_of(contacts, [&](const double3& contact)
                             { return std::abs(double3::dot(contact, axis)) <= tolerance; });
}


// The planes bounding the concave patch on the probe's sphere. It is bounded by the great circles through
// pairs of tangent directions, and for more than three of them by those pairs that are edges of their
// spherical convex hull: the pair whose plane leaves every other direction on one side. False where the
// directions bound no patch; true without a plane where the patch is the whole sphere ('hullOfManyContacts').
bool gatherHullNormals(SasVertex& vertex)
{
  constexpr double coplanarTolerance = vertexTolerance;

  const std::size_t touching = vertex.tangents.size();

  // Three directions are oriented together, by the sign of their triple product taken around the cycle
  // (0,1), (1,2), (2,0), which is what flipping each plane by the side of the third comes to wherever that side
  // is clear of the tolerance. Within it, flipping by side left the anti-cyclic pair (0,2) facing the other
  // hemisphere from the two others on a vertex all but coplanar with its contacts, and a patch of about half
  // the probe's sphere came out as none. An exactly coplanar triple is taken in the positive sense.
  if (touching == 3)
  {
    const std::array<double3, 3> t = {vertex.tangents[0], vertex.tangents[1], vertex.tangents[2]};
    const double orientation = double3::dot(t[0], double3::cross(t[1], t[2])) < 0.0 ? -1.0 : 1.0;
    // in the order the pairs were always visited: (0,1), (0,2) taken as (2,0), (1,2)
    const std::array<std::pair<std::size_t, std::size_t>, 3> cycle = {{{0, 1}, {2, 0}, {1, 2}}};
    for (const auto& [a, b] : cycle)
    {
      double3 normal = double3::cross(t[a], t[b]);
      double length = normal.length();
      if (length < coplanarTolerance) continue;
      vertex.hullNormals.push_back(normal * (orientation / length));
    }
    return vertex.hullNormals.size() >= 3;
  }

  std::vector<std::pair<std::size_t, std::size_t>> pairs;
  if (!hullOfManyContacts(vertex.tangents, touchTolerance, vertex.hullNormals, pairs)) return false;

  // The two vertices of a ring ('contactsAreARing') are not told apart where they are within the tolerance the
  // contacts are gathered at, or one of them is found and the other is not, and the one that was left had half its
  // sphere, or all of it, with nothing to cover it: an area of 2 pi r^2 or 4 pi r^2 that is not there, and an
  // excluded volume short by as much as a ball of the probe. Of three contacts such a pair is told by how it moves
  // ('solveVertexVelocity'), and so it was of more; but the best of their triples can be one that is tilted by an
  // atom 2e-7 Angstrom out of the plane of the others, which passed. There is no patch here. (The tolerance is the
  // one that contacts are in one plane to in 'hullOfManyContacts'. An atom that closes the ring on one side is a
  // contact, and out of the plane; one further off than a contact is has vertices of its own with the ring.)
  double3 axis;
  return !contactsAreARing(vertex.tangents, vertex.hullNormals, 4.0 * touchTolerance, axis);
}


// How the vertex moves as the probe grows, from |x - c_m|^2 = (r_m + r)^2 differentiated: the tangency
// conditions (x - c_m).x' = R_m, three of which fix it. Where more than three atoms meet by the symmetry of the
// framework the conditions are consistent, and the best conditioned triple is taken. False where no triple is far
// enough from coplanar to solve.
//
// They need not be consistent: more than three atoms also meet at a vertex that is there at one radius only, the
// probe passing from one set of three to another. Five contacts along +x, -x, +y, -y and +z ask for a velocity
// with a component of minus one along x and along -x at once. The velocity of the best triple was taken all the
// same, (-1, -1, -1) there, and with it a negative term, -pi r^2, in a derivative that has none; four contacts all
// but opposite in pairs gave a term of one over what they lack. Such a vertex keeps its patch and its part of the
// shell, which are those of the surface at this radius, and takes no part in the derivative ('smooth'), as a held
// probe takes none.
bool solveVertexVelocity(SasVertex& vertex)
{
  const std::size_t touching = vertex.tangents.size();
  bool moves = false;
  double bestScale = 0.0;
  for (std::size_t a = 0; a + 2 < touching; ++a)
  {
    for (std::size_t b = a + 1; b + 1 < touching; ++b)
    {
      for (std::size_t c = b + 1; c < touching; ++c)
      {
        std::array<double3, 3> rows = {vertex.tangents[a], vertex.tangents[b], vertex.tangents[c]};
        double scale = std::abs(double3::dot(rows[0], double3::cross(rows[1], rows[2])));
        if (scale <= bestScale) continue;
        // The two centres touching this triple are reflected in its plane.
        // Compare their separation in Angstrom to the corner merge tolerance.
        const auto& d = vertex.contacts;
        const double3 normal = double3::cross(d[b] - d[a], d[c] - d[a]);
        if (2.0 * std::abs(double3::dot(d[a], normal)) <= vertexTolerance * normal.length()) continue;
        // Dividing (x - c_m).x' = R_m through by R_m turns each row into the unit direction from the vertex
        // toward that centre, which points the other way, so the right-hand side is minus one.
        double3 velocity;
        if (!solveThreeByThree(rows, double3(-1.0, -1.0, -1.0), velocity)) continue;
        bestScale = scale;
        vertex.velocity = velocity;
        moves = true;
      }
    }
  }
  if (moves && touching > 3)
  {
    // (the directions are known to about the tolerance the contacts are gathered at: the conditions of a vertex
    // that moves hold to that times the velocity, those of one that does not are out by the order of one)
    // The allowance stays well below the one that the conditions of a vertex that does not move are out by: left
    // to grow with the velocity it passed two itself at a velocity of 2e4, and four contacts within 1e-5 of one
    // plane, of which the fourth has the condition out by two, moved at 1e5.
    const double allowed = std::min(0.1, 1.0e-4 * std::max(1.0, vertex.velocity.length()));
    for (const double3& tangent : vertex.tangents)
    {
      if (std::abs(double3::dot(tangent, vertex.velocity) + 1.0) > allowed) vertex.smooth = false;
    }
    if (!vertex.smooth) vertex.velocity = double3(0.0, 0.0, 0.0);
  }
  return moves;
}


// Which connected surface the vertex is on: the surface the atoms it touches agree that it is on, and failing
// that the one a search from its own position lands on. See `gatherComponentVotes` for why the first is both
// the usual answer and the better one.
void placeOnSurface(const PoreAccessibility& accessibility, const BoundaryComponents& components,
                    const std::vector<std::pair<std::int32_t, std::size_t>>& votes, SasVertex& vertex)
{
  std::size_t mostVotes = 0;
  for (const auto& [component, votesFor] : votes)
  {
    if (votesFor > mostVotes)
    {
      mostVotes = votesFor;
      vertex.component = component;
    }
  }
  if (vertex.component >= 0) return;

  const double radius = accessibility.atomRadii[vertex.owner];
  double3 direction = (vertex.position - accessibility.atomPositions[vertex.owner]) * (1.0 / radius);
  std::int32_t patch = components.patchOfCirclePoint(vertex.owner, direction);
  if (patch >= 0) vertex.component = components.componentOfPatch[vertex.owner][static_cast<std::size_t>(patch)];
}


// The vertices of the accessible surface, one per position rather than one per description of it, each with
// the concave patch of the excluded surface it carries.
struct SurfaceVertices
{
  std::vector<SasVertex> vertices;

  // Vertices where more than three inflated spheres meet, which a framework's own symmetry produces rather
  // than a coincidence. Handled like any other and counted because a structure full of them is one to look
  // at twice.
  std::size_t onManySpheres{0};

  // Corners that turned out not to be vertices of the surface at all: buried under an atom after all, or
  // touching too few, or with the directions to them too nearly coplanar for the patch or for the way the
  // vertex moves to mean anything.
  std::size_t discarded{0};
};


SurfaceVertices surfaceVertices(const PoreAccessibility& accessibility, const BoundaryComponents& components)
{
  SurfaceVertices result;
  std::vector<SasVertex> corners = distinctCorners(accessibility, components);
  result.vertices.reserve(corners.size());

  std::vector<std::pair<std::int32_t, std::size_t>> votes;
  for (SasVertex& vertex : corners)
  {
    if (!gatherTangents(accessibility, components, vertex, votes))
    {
      ++result.discarded;
      continue;
    }

    // Counted here rather than below, so that the count is of the vertices a structure has and not of the
    // ones that also came through the two steps after this.
    if (vertex.tangents.size() > 3) ++result.onManySpheres;

    if (!gatherHullNormals(vertex) || (!vertex.hullNormals.empty() && !solveVertexVelocity(vertex)))
    {
      ++result.discarded;
      continue;
    }

    placeOnSurface(accessibility, components, votes, vertex);
    result.vertices.push_back(std::move(vertex));
  }
  return result;
}


// A cell list over the vertices, so that the probes near one probe are found without a scan. It is laid over
// the same bins as the atoms, which are already sized to the structure.
struct VertexGrid
{
  const UnitCell* unitCell{nullptr};
  int3 gridSize{1, 1, 1};
  double minimumBinWidth{0.0};
  std::vector<std::vector<std::size_t>> bins;
  std::vector<double3> folded;

  // Every image of every vertex, its own images included but not itself, whose position lies within `reach` of
  // `point`, as positions in the lift the point is in.
  std::vector<double3> within(const double3& point, double reach) const
  {
    double3 fractional = double3::fract(unitCell->inverseCell * point);
    double3 wrappedPoint = unitCell->cell * fractional;
    int3 pointBin(std::min(gridSize.x - 1, static_cast<int>(fractional.x * static_cast<double>(gridSize.x))),
                  std::min(gridSize.y - 1, static_cast<int>(fractional.y * static_cast<double>(gridSize.y))),
                  std::min(gridSize.z - 1, static_cast<int>(fractional.z * static_cast<double>(gridSize.z))));

    std::vector<double3> found;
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

            auto wrap = [](int coordinate, int extent)
            {
              int image = (coordinate >= 0) ? coordinate / extent : -((-coordinate + extent - 1) / extent);
              return std::make_pair(coordinate - image * extent, image);
            };
            auto [bx, lx] = wrap(pointBin.x + ox, gridSize.x);
            auto [by, ly] = wrap(pointBin.y + oy, gridSize.y);
            auto [bz, lz] = wrap(pointBin.z + oz, gridSize.z);

            double3 imageShift = unitCell->cell * double3(static_cast<double>(lx), static_cast<double>(ly),
                                                               static_cast<double>(lz)) -
                                 wrappedPoint;

            for (std::size_t j : bins[UnitCell::binIndex(bx, by, bz, gridSize)])
            {
              double3 delta = folded[j] + imageShift;
              double distance = delta.length();
              if (distance > vertexTolerance && distance <= reach) found.push_back(point + delta);
            }
          }
        }
      }
    }
    return found;
  }
};


VertexGrid buildVertexGrid(const PoreAccessibility& accessibility, const std::vector<SasVertex>& vertices)
{
  VertexGrid grid;
  grid.unitCell = &accessibility.unitCell;
  grid.gridSize = accessibility.gridSize;
  grid.minimumBinWidth = accessibility.minimumBinWidth;
  grid.bins.assign(static_cast<std::size_t>(grid.gridSize.x) * static_cast<std::size_t>(grid.gridSize.y) *
                       static_cast<std::size_t>(grid.gridSize.z),
                   {});
  grid.folded.reserve(vertices.size());

  for (std::size_t i = 0; i < vertices.size(); ++i)
  {
    double3 fractional = double3::fract(accessibility.unitCell.inverseCell * vertices[i].position);
    grid.folded.push_back(accessibility.unitCell.cell * fractional);
    int3 bin(std::min(grid.gridSize.x - 1, static_cast<int>(fractional.x * static_cast<double>(grid.gridSize.x))),
             std::min(grid.gridSize.y - 1, static_cast<int>(fractional.y * static_cast<double>(grid.gridSize.y))),
             std::min(grid.gridSize.z - 1, static_cast<int>(fractional.z * static_cast<double>(grid.gridSize.z))));
    grid.bins[UnitCell::binIndex(bin.x, bin.y, bin.z, grid.gridSize)].push_back(i);
  }
  return grid;
}


// What one vertex contributes to the shell and to the derivative of the excluded volume.
//
// Both come from the concave patch there, the part of the probe's own sphere at the vertex that is not reached
// into by a probe at any other vertex. That is a region of a sphere cut out by caps twice over: by the three
// or more great circles through pairs of tangent directions, which are where the concave patch runs into the
// toroidal ones, and by one cap per neighbouring vertex within two probe radii. The second is Theorem 5.1 of
// Quan and Stamm, and it is a cap because both points are at the probe's radius from their own vertex: the
// probe at x' reaches x_m + r w exactly where w leans further toward x' than the plane halfway between them,
// so clipping against the ball and taking the nearer vertex are the same clip.
//
// The shell piece is the cone from the vertex over its own boundary. Its lateral faces all pass through the
// vertex and contribute nothing, which leaves the concave patch at the probe's radius and the flat faces the
// neighbouring probes leave on those halfway planes, each a disc cut by half planes.
struct VertexTerms
{
  double shell{0.0};
  double normalSpeed{0.0};

  // The concave patch's own area, which is the solid angle left to it on the probe's sphere at the radius the
  // probe is resting at. The clipping is already done for the shell, so this costs a multiplication.
  double area{0.0};

  bool clipped{false};
  bool vanished{false};
};

VertexTerms vertexTerms(const SasVertex& vertex, double probeRadius, const std::vector<double3>& neighbours,
                        std::size_t subdivisions)
{
  VertexTerms terms;
  const double radius = probeRadius;
  if (radius <= 0.0) return terms;

  std::vector<SphericalCap> caps;
  caps.reserve(vertex.hullNormals.size() + neighbours.size());
  for (const double3& normal : vertex.hullNormals) caps.push_back({-normal, 0.0});
  for (const double3& other : neighbours)
  {
    double3 delta = other - vertex.position;
    double separation = delta.length();
    if (separation >= 2.0 * radius) continue;
    caps.push_back({delta * (1.0 / separation), separation / (2.0 * radius)});
    terms.clipped = true;
  }

  SphericalRegion region = regionOutsideCaps(caps, subdivisions);
  if (region.solidAngle <= 0.0)
  {
    // Nothing is left of the concave patch: the neighbouring probes have taken all of the sphere. The cell of
    // the vertex is still there, the cone closed off by the flat faces alone, and its volume is that of the
    // pyramids over them below. Returning here left it out, a drop in the shell at the radius where the patch
    // goes, which the pore-size distribution took for a room.
    terms.vanished = true;
  }
  else
  {
    terms.shell = region.solidAngle * radius * radius * radius / 3.0;
    // A held probe disappears in a discrete volume jump and has no smooth velocity; neither has a vertex whose
    // contacts do not agree on one ('solveVertexVelocity').
    if (!vertex.hullNormals.empty() && vertex.smooth)
      terms.normalSpeed = -radius * radius * (double3::dot(vertex.velocity, region.moment) + region.solidAngle);
    terms.area = region.solidAngle * radius * radius;
  }

  // The flat faces. Each lies halfway to a neighbouring probe, is a disc of what the probe's sphere leaves
  // there, and is cut back by the same hull planes as the concave patch and by the halfway planes to the other
  // neighbours.
  std::vector<double2> normals;
  std::vector<double> offsets;
  for (const double3& other : neighbours)
  {
    double3 delta = other - vertex.position;
    double separation = delta.length();
    if (separation >= 2.0 * radius) continue;

    double half = 0.5 * separation;
    double discRadius = std::sqrt(std::max(radius * radius - half * half, 0.0));
    if (discRadius <= 0.0) continue;

    double3 axis = delta * (1.0 / separation);
    double3 first = perpendicularTo(axis);
    double3 second = double3::cross(axis, first);

    const double3 discCentre = vertex.position + axis * half;

    normals.clear();
    offsets.clear();
    for (const double3& normal : vertex.hullNormals)
    {
      // The disc keeps the side of the hull plane the patch is on, which is `(p - x_m).normal >= 0`.
      normals.emplace_back(-double3::dot(first, normal), -double3::dot(second, normal));
      offsets.push_back(half * double3::dot(axis, normal));
    }
    for (const double3& third : neighbours)
    {
      double3 towards = third - vertex.position;
      if ((towards - delta).length() < vertexTolerance) continue;  // this face's own neighbour
      if (towards.length() >= 2.0 * radius) continue;

      // Nearer to this vertex than to that one: `(p - midpoint).towards <= 0`.
      double3 midpoint = vertex.position + towards * 0.5;
      normals.emplace_back(double3::dot(first, towards), double3::dot(second, towards));
      offsets.push_back(double3::dot(midpoint - discCentre, towards));
    }

    terms.shell += clippedDiscArea(discRadius, normals, offsets) * half / 3.0;
  }

  return terms;
}


namespace
{

// Where a piece of the excluded surface puts what it measures.
//
// The surface is made of three kinds of piece --- the convex patches on the atoms, the toroidal ones along the
// arcs, the concave ones at the vertices --- and each of them contributes an area, a volume of shell, and a
// derivative in the probe radius. Every one of those has to land in three places at once: the total, the
// surface the piece belongs to, and the side of the structure that surface faces. This is that routing, in one
// place rather than repeated at each of the three sites.
//
// A piece whose surface is not known, which is what a negative component means, still counts towards the
// totals. It is the per-surface accounts it cannot be entered in, and with them the side of any surface: its
// area, its share of the derivative and its shell are all three undecided.
struct SurfaceTotals
{
  SolventExcludedGeometry& result;
  const std::vector<SurfaceSide>& sides;

  int sideOf(std::int32_t component) const
  {
    return (component >= 0 && static_cast<std::size_t>(component) < sides.size())
               ? sides[static_cast<std::size_t>(component)].side
               : 0;
  }

  // The derivative of the excluded volume in the probe radius.
  void addDistribution(std::int32_t component, double amount)
  {
    result.distribution += amount;
    if (component >= 0 && static_cast<std::size_t>(component) < result.componentDistribution.size())
    {
      result.componentDistribution[static_cast<std::size_t>(component)] += amount;
    }
    const int side = sideOf(component);
    if (side > 0)
      result.accessibleDistribution += amount;
    else if (side < 0)
      result.inaccessibleDistribution += amount;
    else
      result.undecidedDistribution += amount;
  }

  // The volume between the accessible surface and the excluded one over this piece.
  //
  // The shell over a surface goes with what that surface encloses, to the side the surface is on, where the pore
  // volume is divided at the end. A piece on no known surface is in none of those accounts, and the accessible
  // pore volume is what the sealed and the undecided leave of the whole: left out here, the shell of a piece
  // that could not be placed was accessible volume, while its area and its derivative were undecided.
  void addShell(std::int32_t component, double amount)
  {
    result.shellVolume += amount;
    if (component >= 0 && static_cast<std::size_t>(component) < result.componentShellVolume.size())
    {
      result.componentShellVolume[static_cast<std::size_t>(component)] += amount;
    }
    else
    {
      result.undecidedPoreVolume += amount;
    }
  }

  // Area, of whichever of the three kinds this piece is.
  void addArea(std::int32_t component, double ExcludedSurfaceAreas::* kind, double amount)
  {
    result.area.*kind += amount;
    const int side = sideOf(component);
    if (side > 0)
      result.accessibleArea.*kind += amount;
    else if (side < 0)
      result.inaccessibleArea.*kind += amount;
    else
      result.undecidedArea.*kind += amount;
  }
};

}  // namespace


SolventExcludedGeometry solventExcludedGeometry(const PoreAccessibility& accessibility, double probeRadius,
                                                const BoundaryComponents& components,
                                                const std::vector<ComponentVerdict>& verdicts, std::size_t subdivisions)
{
  // One sweep of the spheres serves four purposes: the area of each atom's own patch, which the shell wants; the
  // radius weighted area, which the volume of the union wants; the same patches on the bare spheres, which are
  // the convex part of the excluded surface; and the moments of each surface, which say which side it faces.
  return solventExcludedGeometry(
      accessibility, probeRadius, components, verdicts,
      exactAccessibleSurfaceAreaByComponent(accessibility, components, verdicts, subdivisions), subdivisions);
}


SolventExcludedGeometry solventExcludedGeometry(const PoreAccessibility& accessibility, double probeRadius,
                                                const BoundaryComponents& components,
                                                const std::vector<ComponentVerdict>& verdicts,
                                                const MeasuredPatches& patches, std::size_t subdivisions,
                                                const PoreAccessibility* reachability)
{
  SolventExcludedGeometry result;
  result.probeRadius = probeRadius;
  result.accessibleVolume = unionOfBallsVolume(accessibility, patches, components);

  // The same division of the surfaces the area was split by, by the same rule (the area may have been split by
  // the network alone, under a smaller reachability probe), so that a volume and an area of this structure
  // never disagree about which side a surface is on.
  const std::vector<SurfaceSide> sides = surfaceSides(components, patches, verdicts, patches.sidePolicy);
  result.componentSide.assign(components.numberOfComponents, 0);
  for (std::size_t component = 0; component < components.numberOfComponents; ++component)
  {
    result.componentSide[component] = sides[component].side;
  }
  result.componentDistribution.assign(components.numberOfComponents, 0.0);
  result.componentEnclosedVolume.assign(components.numberOfComponents, 0.0);

  // The shell over each surface's own patches, which the sweep accumulated patch by patch. The arcs and the
  // vertices add theirs below, where they are visited anyway.
  result.componentShellVolume.assign(components.numberOfComponents, 0.0);
  const std::size_t measured = std::min(components.numberOfComponents, patches.components.size());
  for (std::size_t component = 0; component < measured; ++component)
  {
    result.componentShellVolume[component] = patches.components[component].shellVolume;
  }

  SurfaceTotals totals{result, sides};

  // The patches. Each contributes the shell between the bare sphere and the inflated one over its own solid
  // angle, and nothing to the derivative: the bare spheres do not move as the probe grows. Its area on the
  // excluded surface is its own accessible area brought down onto the bare sphere, which the sweep has already
  // done atom by atom and surface by surface.
  //
  // Summed over the atoms rather than over the arcs. The bare radius is the one the sweep itself carried the
  // patches down by, taken from `accessibility` rather than from `probeRadius`: the two say the same thing
  // for any caller that inflated these atoms by this probe, and reading it from the same place as the sweep
  // is what leaves this total and the per-surface ones the sweep accumulated in step by construction.
  double patchShell = 0.0;
  double patchConvex = 0.0;  // and the area on the bare spheres likewise, which the unplaced patches want below
  for (std::size_t i = 0; i < accessibility.atomPositions.size(); ++i)
  {
    const double inflated = accessibility.atomRadii[i];
    if (inflated <= 0.0 || i >= patches.atomArea.size()) continue;
    const double ratio = accessibility.bareRadius(i) / inflated;
    patchShell += patches.atomArea[i] * inflated / 3.0 * (1.0 - ratio * ratio * ratio);
    patchConvex += patches.atomArea[i] * ratio * ratio;
  }
  result.shellVolume = patchShell;

  // The same of the patches the sweep could put on no surface. Their area is in the area of their atoms, so their
  // shell is in the sum above, and it is in the shell of no surface: it is what the sum over the atoms has more
  // than the sum over the surfaces, both being sums of the same arcs with the same weight, each atom's own. (The
  // unplaced area itself cannot be turned into a volume: it is one number for atoms of different radii.) Taken
  // only where the sweep counted such an arc, so that the rounding of two sums that should agree is not entered
  // as volume where every arc was placed. Their area on the bare spheres is found in the same way: added up
  // surface by surface below, it was missing from the undecided convex area and from the whole of it.
  if (patches.diagnostics.unplacedArcs > 0)
  {
    double placedShell = 0.0;
    double placedConvex = 0.0;
    for (const BoundaryMoments& moments : patches.components)
    {
      placedShell += moments.shellVolume;
      placedConvex += moments.convexArea;
    }
    result.undecidedPoreVolume += std::max(0.0, patchShell - placedShell);
    totals.addArea(-1, &ExcludedSurfaceAreas::convex, std::max(0.0, patchConvex - placedConvex));
  }
  for (std::size_t component = 0; component < patches.components.size(); ++component)
  {
    totals.addArea(static_cast<std::int32_t>(component), &ExcludedSurfaceAreas::convex,
                   patches.components[component].convexArea);
  }

  // The arcs, which carry the toroidal patches.
  const std::vector<ExposedArc> arcs = exposedArcs(accessibility, probeRadius, components);
  result.diagnostics.numberOfArcs = arcs.size();
  for (const ExposedArc& arc : arcs)
  {
    if (arc.radius <= probeRadius) ++result.diagnostics.cuspedArcs;
    totals.addShell(arc.component, shellArcVolume(arc, probeRadius));
    double speed = toroidalNormalSpeed(arc, probeRadius);
    result.toroidalDistribution += speed;
    totals.addDistribution(arc.component, speed);
    totals.addArea(arc.component, &ExcludedSurfaceAreas::saddle, toroidalPatchArea(arc, probeRadius));
  }

  // The vertices, which carry the concave patches.
  const SurfaceVertices found = surfaceVertices(accessibility, components);
  const std::vector<SasVertex>& vertices = found.vertices;
  result.diagnostics.degenerateVertices = found.onManySpheres;
  result.diagnostics.discardedCorners = found.discarded;
  result.diagnostics.numberOfVertices = vertices.size();
  const VertexGrid grid = buildVertexGrid(accessibility, vertices);

  for (const SasVertex& vertex : vertices)
  {
    std::vector<double3> neighbours = grid.within(vertex.position, 2.0 * probeRadius);
    VertexTerms terms = vertexTerms(vertex, probeRadius, neighbours, subdivisions);
    if (terms.clipped) ++result.diagnostics.clippedVertices;
    if (terms.vanished) ++result.diagnostics.vanishedVertices;

    if (vertex.hullNormals.empty())
    {
      // A probe held on every side, its patch the whole of its sphere ('hullOfManyContacts'). It can move nowhere,
      // so the room it stands in is sealed whatever surface the atoms round it are on, and is the ball of the
      // probe itself: a cage at the radius it closes at has no surface left to enclose it and be charged with it.
      // Entered under the surface of those atoms, which is the wall of the channel outside, the ball was open
      // void for the one radius, and the pore-size distribution read a room of the channels there.
      //
      // Sealed to this probe, that is. Where the surfaces are divided by what a smaller probe reaches (the
      // network rule, with that probe's network handed in), a cage this probe cannot leave is on the reachable
      // side when the smaller probe gets to it, and a held probe is such a cage closed down to one position:
      // it is put to that network by where it stands, as 'Sampler::splitByReference' puts it for the pore-size
      // distribution. Taken for sealed whatever the network said, its sphere was inaccessible area, and its ball
      // inaccessible volume, in a room whose every other surface was reported reachable.
      int side = -1;
      if (reachability != nullptr && patches.sidePolicy == SurfaceSidePolicy::network)
      {
        const PointClassification classification = reachability->classify(vertex.position);
        if (classification.resample)
          side = 0;
        else if (!classification.inside && classification.accessible)
          side = 1;
      }
      result.shellVolume += terms.shell;
      result.concaveDistribution += terms.normalSpeed;
      result.distribution += terms.normalSpeed;
      result.area.concave += terms.area;
      if (side > 0)
      {
        // (its ball stays in the accessible pore volume, which is what the sealed and the undecided leave)
        result.accessibleDistribution += terms.normalSpeed;
        result.accessibleArea.concave += terms.area;
      }
      else if (side == 0)
      {
        result.undecidedPoreVolume += terms.shell;
        result.undecidedDistribution += terms.normalSpeed;
        result.undecidedArea.concave += terms.area;
      }
      else
      {
        result.inaccessiblePoreVolume += terms.shell;
        result.heldProbes.push_back({vertex.position, terms.shell, terms.normalSpeed});
        result.inaccessibleDistribution += terms.normalSpeed;
        result.inaccessibleArea.concave += terms.area;
      }
      continue;
    }

    totals.addShell(vertex.component, terms.shell);
    result.concaveDistribution += terms.normalSpeed;
    totals.addDistribution(vertex.component, terms.normalSpeed);
    totals.addArea(vertex.component, &ExcludedSurfaceAreas::concave, terms.area);
  }

  result.excludedVolume = result.accessibleVolume - result.shellVolume;
  result.poreVolume = accessibility.unitCell.volume - result.excludedVolume;

  // What each bounded surface holds, and with it the division of the pore volume. A surface that closes
  // encloses room for the probe's centre, which the divergence theorem gives from the same arcs, and the probe
  // reaches out from that room as far as the shell over the surface: the two together are the volume this
  // probe opens up behind that surface. A surface that runs away encloses nothing and is left at zero, its
  // pore's volume being what the sealed ones leave of the total.
  for (std::size_t component = 0; component < components.numberOfComponents; ++component)
  {
    if (component >= patches.components.size()) continue;
    const BoundaryMoments& moments = patches.components[component];
    if (moments.area <= 0.0 || components.componentPercolates[component] != 0) continue;

    const double enclosed = -(moments.radiusWeightedArea + moments.originWeighted) / 3.0;
    result.componentEnclosedVolume[component] = enclosed;

    // A surface that closes around atoms, a cluster that floats in the void, encloses a negative volume: with its
    // shell, minus the volume the cluster excludes. In a pocket that is room taken out of the pocket; in open void
    // it is nothing, the cluster being no part of the pore volume to begin with. Where the network could not say
    // which, it was entered as undecided volume all the same: a negative undecided volume, and an accessible
    // volume above the pore volume by the volume of the cluster. It is left out, as in the void split: the
    // undecided volume is void that could not be placed, and is not negative.
    if (sides[component].side < 0)
      result.inaccessiblePoreVolume += enclosed + result.componentShellVolume[component];
    else if (sides[component].side == 0 && enclosed > 0.0)
      result.undecidedPoreVolume += enclosed + result.componentShellVolume[component];
  }
  result.accessiblePoreVolume = result.poreVolume - result.inaccessiblePoreVolume - result.undecidedPoreVolume;
  return result;
}


SolventExcludedGeometry solventExcludedGeometry(const PoreAccessibility& accessibility, double probeRadius,
                                                std::size_t subdivisions)
{
  BoundaryComponents components = boundaryComponents(accessibility);
  std::vector<ComponentVerdict> verdicts = boundaryComponentVerdicts(accessibility, components);
  return solventExcludedGeometry(accessibility, probeRadius, components, verdicts, subdivisions);
}
