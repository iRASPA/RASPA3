module;

module brute_force_solvent_excluded;

import std;

import int3;
import double3;
import double3x3;
import unit_cell;
import randomnumbers;
import brute_force_structure;
import brute_force_voxels;
import brute_force_surface_area;
import structure_parallel;

namespace
{
// The sampled accessible surface, in bins, so that "is there a probe centre nearer than the probe's radius"
// is a question about a handful of neighbouring bins rather than about every point of the cloud.
class ProbeCentreCloud
{
 public:
  ProbeCentreCloud(const BruteForceStructure &structure, const std::vector<double3> &points, double reach)
      : unitCell(structure.unitCell)
  {
    double3 widths = this->unitCell.perpendicularWidths();

    // (with no reach nothing is ever looked for, and one bin holds it: no probe is a reach of nothing, which over
    // the guard against dividing by it made 256 bins a side, sixteen million of them and three arrays as long,
    // some 400 MiB filled and thrown away for a cloud that is not asked a single question)
    auto along = [&](double width)
    {
      if (!(reach > 0.0)) return std::int32_t{1};
      return static_cast<std::int32_t>(std::clamp(std::floor(width / std::max(reach, 1.0e-6)), 1.0, 256.0));
    };
    this->counts = int3(along(widths.x), along(widths.y), along(widths.z));

    std::size_t numberOfBins = static_cast<std::size_t>(this->counts.x) * static_cast<std::size_t>(this->counts.y) *
                               static_cast<std::size_t>(this->counts.z);

    this->wrapped.reserve(points.size());
    std::vector<std::size_t> bin;
    bin.reserve(points.size());

    std::vector<std::size_t> tally(numberOfBins, 0);
    for (const double3 &point : points)
    {
      double3 s = structure.wrappedFractional(point);
      this->wrapped.push_back(this->unitCell.cell * s);

      std::size_t index = this->binOf(s);
      bin.push_back(index);
      ++tally[index];
    }

    this->start.assign(numberOfBins + 1, 0);
    std::partial_sum(tally.begin(), tally.end(), this->start.begin() + 1);

    std::vector<std::size_t> cursor(this->start.begin(), this->start.end() - 1);
    this->contents.resize(points.size());
    for (std::size_t i = 0; i < points.size(); ++i) this->contents[cursor[bin[i]]++] = i;
  }

  // Whether some sampled probe centre is nearer to `position` than `distance`. A point of a generated patch
  // with one of those in reach is inside the space the probe can occupy, and so is not on its surface.
  bool anyWithin(const BruteForceStructure &structure, const double3 &position, double distance) const
  {
    // nothing is nearer than no distance at all (the distances are compared squared, and a negative one, as a probe
    // of under the whisker held off its radius gives, came out as a positive reach)
    if (!(distance > 0.0)) return false;

    double3 s = structure.wrappedFractional(position);
    double3 home = this->unitCell.cell * s;

    auto axis = [](double coordinate, std::int32_t count)
    {
      return std::clamp(static_cast<std::int32_t>(coordinate * static_cast<double>(count)), std::int32_t{0},
                        count - 1);
    };
    int3 centre(axis(s.x, this->counts.x), axis(s.y, this->counts.y), axis(s.z, this->counts.z));

    for (std::int32_t dk = -1; dk <= 1; ++dk)
    {
      for (std::int32_t dj = -1; dj <= 1; ++dj)
      {
        for (std::int32_t di = -1; di <= 1; ++di)
        {
          std::int32_t i = ((centre.x + di) % this->counts.x + this->counts.x) % this->counts.x;
          std::int32_t j = ((centre.y + dj) % this->counts.y + this->counts.y) % this->counts.y;
          std::int32_t k = ((centre.z + dk) % this->counts.z + this->counts.z) % this->counts.z;

          std::size_t index =
              (static_cast<std::size_t>(k) * static_cast<std::size_t>(this->counts.y) + static_cast<std::size_t>(j)) *
                  static_cast<std::size_t>(this->counts.x) +
              static_cast<std::size_t>(i);

          for (std::size_t slot = this->start[index]; slot < this->start[index + 1]; ++slot)
          {
            double3 dr = structure.nearestImage(home, this->wrapped[this->contents[slot]]);
            if (double3::dot(dr, dr) < distance * distance) return true;
          }
        }
      }
    }

    return false;
  }

 private:
  std::size_t binOf(const double3 &fractional) const
  {
    auto axis = [](double coordinate, std::int32_t count)
    {
      return std::clamp(static_cast<std::int32_t>(coordinate * static_cast<double>(count)), std::int32_t{0},
                        count - 1);
    };

    std::int32_t i = axis(fractional.x, this->counts.x);
    std::int32_t j = axis(fractional.y, this->counts.y);
    std::int32_t k = axis(fractional.z, this->counts.z);

    return (static_cast<std::size_t>(k) * static_cast<std::size_t>(this->counts.y) + static_cast<std::size_t>(j)) *
               static_cast<std::size_t>(this->counts.x) +
           static_cast<std::size_t>(i);
  }

  UnitCell unitCell;
  int3 counts{1, 1, 1};
  std::vector<double3> wrapped;
  std::vector<std::size_t> start;
  std::vector<std::size_t> contents;
};

// Where the corners found so far are, in bins over the cell, so that "have we been here already" is a
// question about a handful of neighbouring bins rather than about every corner found.
//
// It has to be a question about distance and not about a rounded coordinate. A corner is reached once from
// each atom it rests on and once for each triple of them, and the arithmetic that places it differs in the
// last bit or two between those routes; rounding the position and comparing the rounded value keeps a
// corner twice whenever the two routes fall either side of a rounding boundary. A crystal is exactly where
// that happens, because it puts its corners on the symmetry planes, and rounding boundaries lie on planes
// too. A corner kept twice is not a small error either: two probe centres a hair apart do not bury each
// other, so the patch there is laid down twice over.
class CornerBins
{
 public:
  CornerBins(const BruteForceStructure &structure, double binSize)
  {
    double3 widths = structure.unitCell.perpendicularWidths();

    auto along = [&](double width)
    { return static_cast<std::int32_t>(std::clamp(std::floor(width / binSize), 1.0, 128.0)); };
    this->counts = int3(along(widths.x), along(widths.y), along(widths.z));

    this->contents.resize(static_cast<std::size_t>(this->counts.x) * static_cast<std::size_t>(this->counts.y) *
                          static_cast<std::size_t>(this->counts.z));
  }

  // Whether `centre` is a corner not kept before. Asking and keeping are two steps ('keep' below): a position was
  // remembered as soon as it was asked about, before it was known to be a corner at all, and one placed by three
  // spheres all but in a line with it, out by more than the contacts are gathered at and so dropped for touching
  // fewer than three, then stood in the way of the same corner reached by a better conditioned triple.
  bool isNew(const BruteForceStructure &structure, const double3 &centre, double tolerance) const
  {
    double3 s = structure.wrappedFractional(centre);
    int3 home = this->cellOf(s);

    for (std::int32_t dk = -1; dk <= 1; ++dk)
    {
      for (std::int32_t dj = -1; dj <= 1; ++dj)
      {
        for (std::int32_t di = -1; di <= 1; ++di)
        {
          for (const double3 &kept : this->contents[this->indexOf(home.x + di, home.y + dj, home.z + dk)])
          {
            double3 dr = structure.nearestImage(centre, kept);
            if (double3::dot(dr, dr) < tolerance * tolerance) return false;
          }
        }
      }
    }

    return true;
  }

  // Remembers a corner that was kept.
  void keep(const BruteForceStructure &structure, const double3 &centre)
  {
    int3 home = this->cellOf(structure.wrappedFractional(centre));
    this->contents[this->indexOf(home.x, home.y, home.z)].push_back(centre);
  }

 private:
  int3 cellOf(const double3 &fractional) const
  {
    auto axis = [](double coordinate, std::int32_t count)
    {
      return std::clamp(static_cast<std::int32_t>(coordinate * static_cast<double>(count)), std::int32_t{0},
                        count - 1);
    };
    return int3(axis(fractional.x, this->counts.x), axis(fractional.y, this->counts.y),
                axis(fractional.z, this->counts.z));
  }

  std::size_t indexOf(std::int32_t i, std::int32_t j, std::int32_t k) const
  {
    i = (i % this->counts.x + this->counts.x) % this->counts.x;
    j = (j % this->counts.y + this->counts.y) % this->counts.y;
    k = (k % this->counts.z + this->counts.z) % this->counts.z;

    return (static_cast<std::size_t>(k) * static_cast<std::size_t>(this->counts.y) +
            static_cast<std::size_t>(j)) *
               static_cast<std::size_t>(this->counts.x) +
           static_cast<std::size_t>(i);
  }

  int3 counts{1, 1, 1};
  std::vector<std::vector<double3>> contents;
};

// An atom of some image, as the pair and triple sweeps see it.
struct Neighbour
{
  std::size_t atom;
  double3 centre;   // Cartesian, the image's own position
  double radius;    // Å, inflated
  int3 translation;
};

// Whichever way round, one of the two vectors perpendicular to `axis`.
double3 somePerpendicular(const double3 &axis)
{
  double3 trial = std::abs(axis.x) < 0.9 ? double3(1.0, 0.0, 0.0) : double3(0.0, 1.0, 0.0);
  double3 out = trial - double3::dot(trial, axis) * axis;
  return (1.0 / out.length()) * out;
}

// How much surface one turn of the probe about a crease lays down, per unit angle turned: the integral of
// the area element across the arc from one contact to the other,
//
//   int (rho - r cos theta) r dtheta  =  r (rho theta - r sin theta) ,
//
// which is worth doing in closed form rather than in steps. What the steps were costing was not the
// smooth part of the sweep but the ends of it, where the probe stops being free partway through a step,
// and that is handled by finding the ends themselves instead.
double sweptAcrossArc(double circleRadius, double probeRadius, double from, double to)
{
  auto integral = [&](double theta)
  { return probeRadius * (circleRadius * theta - probeRadius * std::sin(theta)); };

  if (to < from) std::swap(from, to);

  // A circle of probe centres narrower than the probe folds the swept surface through the axis. The
  // surface stops where it reaches the axis, which is a gap in the middle of the arc.
  if (circleRadius >= probeRadius) return integral(to) - integral(from);

  double cusp = std::acos(std::clamp(circleRadius / probeRadius, -1.0, 1.0));

  double swept = 0.0;
  if (from < -cusp) swept += integral(std::min(to, -cusp)) - integral(from);
  if (to > cusp) swept += integral(to) - integral(std::max(from, cusp));
  return swept;
}
}  // namespace

namespace
{
// The least of m . u over the directions u in front of every one of the planes through the centre of the sphere,
// which is how far from 'm' the patch they bound reaches. It is found where the patch holds the direction opposite
// 'm', and is -1 there, or on its boundary: at the lowest point of one of the great circles, or where two of them
// cross, whichever of those points are in front of the other planes. It is asked of the planes, which are what a
// sample is held against, and not of the arcs between the contacts: a plane that is left out of the hull of the
// contacts, that of two of them all but in one direction or all but opposite, leaves the arcs an open chain, and
// the patch goes on past its ends.
double lowestInFrontOf(const double3 &m, const std::vector<double3> &normals)
{
  // (a point that belongs to the patch but for the rounding makes the reach no smaller than it is)
  constexpr double rounding = 1.0e-9;
  double lowest = 1.0;
  const auto consider = [&](const double3 &direction)
  {
    const double length = direction.length();
    if (!(length > 1.0e-12)) return;
    const double3 u = (1.0 / length) * direction;
    if (std::ranges::all_of(normals, [&](const double3 &normal) { return double3::dot(normal, u) >= -rounding; }))
    {
      lowest = std::min(lowest, double3::dot(m, u));
    }
  };

  consider(-m);
  for (std::size_t a = 0; a < normals.size(); ++a)
  {
    const double3 opposite = double3::dot(m, normals[a]) * normals[a] - m;
    // (all of a circle that 'm' is the axis of is at a right angle from it, and has no lowest point)
    if (opposite.length() < rounding) lowest = std::min(lowest, 0.0);
    consider(opposite);
    for (std::size_t b = a + 1; b < normals.size(); ++b)
    {
      const double3 crossing = double3::cross(normals[a], normals[b]);
      consider(crossing);
      consider(-crossing);
    }
  }
  return lowest;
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
bool contactsAreARing(const std::vector<double3> &contacts, const std::vector<double3> &normals, double tolerance,
                      double3 &axis)
{
  axis = double3(0.0, 0.0, 0.0);
  for (const double3 &normal : normals) axis = axis + normal;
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
  return std::ranges::all_of(normals, [&](const double3 &normal) { return double3::dot(normal, axis) > 0.0; }) &&
         std::ranges::all_of(contacts, [&](const double3 &contact)
                             { return std::abs(double3::dot(contact, axis)) <= tolerance; });
}

}  // namespace

bool BruteForceSolventExcluded::planesOfManyContacts(const std::vector<double3> &contacts, double contactTolerance,
                                                     std::vector<double3> &normals,
                                                     std::vector<std::pair<std::size_t, std::size_t>> &pairs)
{
  return hullOfManyContacts(contacts, contactTolerance, normals, pairs);
}

BruteForceSolventExcluded BruteForceSolventExcluded::compute(const BruteForceStructure &structure,
                                                             const BruteForceStructure &inflated,
                                                             const BruteForceSurfaceArea &surface,
                                                             double probeRadius, std::size_t samplesPerAtom,
                                                             std::size_t creaseSteps, std::size_t cornerSamples)
{
  // no samples is an area of nought times an infinity per sample
  if (samplesPerAtom == 0)
  {
    throw std::invalid_argument("BruteForceSolventExcluded: the number of samples per atom must be at least one\n");
  }
  std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();

  BruteForceSolventExcluded self;
  self.probeRadius = probeRadius;

  std::size_t numberOfAtoms = structure.size();
  const double3x3 &cell = structure.unitCell.cell;

  // A probe centre is free when it is clear of every inflated atom. Generated centres sit exactly on one
  // inflated sphere, so the test is against rounding rather than against zero, and with the tolerance a sphere
  // counts as touching with below: a fourth sphere tangent at a corner, reached up to the rounding of the
  // trilateration, is a contact of that corner and not an overlap that drops it.
  constexpr double contactTolerance = 1.0e-7;
  auto freeProbeCentre = [&](const double3& centre) { return inflated.hasRoomFor(centre, -contactTolerance); };

  // Who is near enough to whom for a probe to touch both, and for three of them to meet. Everything that
  // follows is local, so this is what keeps the sweeps below from being over every pair and triple there
  // is.
  //
  // An atom listed twice is one sphere ('repeatedAtoms'), and its second copy is no atom here: it has no convex
  // patch of its own, is no neighbour and has none, so that a crease or a corner is found from the one copy. With
  // both in, the atom's own surface and every crease it is on were laid down twice.
  const std::vector<std::uint8_t> repeated = structure.repeatedAtoms();

  std::vector<std::vector<Neighbour>> neighboursOf(numberOfAtoms);
  if (probeRadius > 0.0)
  {
    for (std::size_t atom = 0; atom < numberOfAtoms; ++atom)
    {
      if (repeated[atom] != 0) continue;
      double3 home = cell * structure.fractional()[atom];

      for (std::size_t other = 0; other < numberOfAtoms; ++other)
      {
        if (repeated[other] != 0) continue;
        double3 elsewhere = cell * structure.fractional()[other];

        // Every image of the other atom is its nearest one plus a lattice translation, and the nearest is
        // no further off than that translation is long, so the walk stops where it can no longer reach.
        double3 base = structure.nearestImage(home, elsewhere);
        const double reach = inflated.radii[atom] + inflated.radii[other] + 2.0 * contactTolerance;

        for (const BruteForceStructure::Image &image : inflated.images())
        {
          if (image.distance - base.length() > reach) break;

          double3 dr = base + image.translation;

          double distanceSquared = double3::dot(dr, dr);
          if (distanceSquared > reach * reach || distanceSquared < 1.0e-12) continue;

          double3 centre = home + dr;

          double3 s = structure.unitCell.inverseCell * (centre - elsewhere);
          int3 translation(static_cast<std::int32_t>(std::lround(s.x)),
                           static_cast<std::int32_t>(std::lround(s.y)),
                           static_cast<std::int32_t>(std::lround(s.z)));

          neighboursOf[atom].push_back(Neighbour{
              .atom = other, .centre = centre, .radius = inflated.radii[other], .translation = translation});
        }
      }
    }
  }

  // A corner and every direction in which the probe there is touching something. Three of them come from
  // the triple that found it; a fourth atom arriving at exactly the same distance is a corner the probe
  // rests on more heavily, and the patch there is bounded by all of them and not by three.
  struct Corner
  {
    double3 centre;
    std::vector<double3> contact;
    double reach{0.0};  // the largest of the distances to the atoms it touches
  };

  // Corners closer together than this are one, see 'seen' below.
  constexpr double sameCorner = 1.0e-5;

  std::vector<Corner> corners;
  if (probeRadius > 0.0)
  {
    CornerBins seen(structure, 0.5);

    for (std::size_t atom = 0; atom < numberOfAtoms; ++atom)
    {
      double3 first = cell * structure.fractional()[atom];
      double firstRadius = inflated.radii[atom];

      const std::vector<Neighbour> &around = neighboursOf[atom];

      for (std::size_t a = 0; a < around.size(); ++a)
      {
        for (std::size_t b = a + 1; b < around.size(); ++b)
        {
          const Neighbour &second = around[a];
          const Neighbour &third = around[b];

          // Trilateration in the frame of the three centres: the probe centre lies where three spheres meet.
          double3 ex = second.centre - first;
          double distance = ex.length();
          if (distance <= 0.0) continue;
          ex = (1.0 / distance) * ex;

          double3 toThird = third.centre - first;
          double i = double3::dot(ex, toThird);

          double3 ey = toThird - i * ex;
          double eyLength = ey.length();
          if (eyLength <= 1.0e-9) continue;  // three centres in a line have no corner
          ey = (1.0 / eyLength) * ey;

          double3 ez = double3::cross(ex, ey);
          double j = double3::dot(ey, toThird);

          double x = (firstRadius * firstRadius - second.radius * second.radius + distance * distance) /
                     (2.0 * distance);
          double y = (firstRadius * firstRadius - third.radius * third.radius + i * i + j * j - 2.0 * i * x) /
                     (2.0 * j);

          double zSquared = firstRadius * firstRadius - x * x - y * y;
          if (zSquared <= 0.0) continue;

          double z = std::sqrt(zSquared);

          for (double sign : {1.0, -1.0})
          {
            double3 centre = first + x * ex + y * ey + (sign * z) * ez;

            if (!freeProbeCentre(centre)) continue;

            // The same corner is reached from each of its atoms and from each triple of them, so it is kept
            // once, by where it is rather than by any rounding of where it is.
            if (!seen.isNew(structure, centre, sameCorner)) continue;

            // Everything the probe is touching there, not only the three that placed it. Missing a fourth
            // would leave the patch bounded by too few great circles and so too large.
            Corner corner;
            corner.centre = centre;

            for (const Neighbour &touching : around)
            {
              double3 to = touching.centre - centre;
              if (std::abs(to.length() - touching.radius) > contactTolerance) continue;
              corner.contact.push_back((1.0 / touching.radius) * to);
              corner.reach = std::max(corner.reach, touching.radius);
            }
            {
              double3 to = first - centre;
              if (std::abs(to.length() - firstRadius) <= contactTolerance)
              {
                corner.contact.push_back((1.0 / firstRadius) * to);
                corner.reach = std::max(corner.reach, firstRadius);
              }
            }

            if (corner.contact.size() < 3) continue;
            seen.keep(structure, centre);
            corners.push_back(std::move(corner));
          }
        }
      }
    }
  }

  self.numberOfCorners = corners.size();
  for (const Corner &corner : corners)
  {
    std::size_t touching = std::min(corner.contact.size(), self.cornersByContacts.size() - 1);
    ++self.cornersByContacts[touching];
  }

  // How near two corners come to each other. A wedge the arithmetic reached by two nearly equal routes
  // would appear twice and lay down its patch twice, so this is measured rather than assumed away.
  {
    // Every corner is held against every other, so each stretch of them costs the same and a worker takes a
    // stretch. What comes out is a smallest distance and a count, neither of which depends on the order they
    // were arrived at.
    const std::size_t workers = workersAvailable();
    std::vector<double> closestOfWorker(workers, std::numeric_limits<double>::max());
    std::vector<std::size_t> crowdedOfWorker(workers, 0);

    forEachBlock(corners.size(), workers,
                 [&](std::size_t worker, std::size_t begin, std::size_t end)
                 {
                   for (std::size_t index = begin; index < end; ++index)
                   {
                     double nearest = std::numeric_limits<double>::max();

                     for (std::size_t other = 0; other < corners.size(); ++other)
                     {
                       if (other == index) continue;

                       double3 dr = structure.nearestImage(corners[index].centre, corners[other].centre);
                       nearest = std::min(nearest, dr.length());
                     }

                     closestOfWorker[worker] = std::min(closestOfWorker[worker], nearest);
                     if (nearest < 1.0e-3) ++crowdedOfWorker[worker];
                   }
                 });

    double closest = std::ranges::min(closestOfWorker);
    std::size_t crowded = std::reduce(crowdedOfWorker.begin(), crowdedOfWorker.end());

    self.crowdedCorners = crowded;
    self.closestCorners = corners.size() > 1 ? closest : 0.0;
  }

  // Where the probe can be, as a cloud of points to hold every generated patch against.
  //
  // Two kinds of place go into it. The first is the accessible surface, sampled already by the surface-area
  // check, which is where the probe sits when it is touching the framework and rolling. The second is the
  // corners, which is where it sits when it is wedged and cannot roll at all -- and those have to be put in
  // by hand, because a corner is a single point of that surface and no sampling of an area will ever land
  // on one. Leaving them out is not a small omission: a concave patch is cut back mostly by the probes at
  // the corners next to it, so a cloud without them finds almost none of the burial there is.
  std::vector<double3> reachable = surface.exposedPoints;
  reachable.reserve(reachable.size() + corners.size());
  for (const Corner &corner : corners) reachable.push_back(corner.centre);

  ProbeCentreCloud cloud(structure, reachable, probeRadius);

  // A generated point is buried when a probe can be put over it. The comparison is made a whisker inside
  // the probe's radius: the centre that generates the point is itself at exactly that distance, and is not
  // evidence that the point is covered.
  const double burialDistance = probeRadius - 1.0e-7;
  auto buried = [&](const double3 &point)
  { return probeRadius > 0.0 && cloud.anyWithin(structure, point, burialDistance); };

  // The convex patches: each atom's own surface, wherever a probe resting against it there is free.
  {
    std::vector<double> convexOfAtom(numberOfAtoms, 0.0);
    std::vector<double> buriedOfAtom(numberOfAtoms, 0.0);
    std::vector<double> varianceOfAtom(numberOfAtoms, 0.0);

    forEachIndex(numberOfAtoms, workersAvailable(),
                 [&](std::size_t, std::size_t atom)
                 {
                   if (repeated[atom] != 0) return;

                   double radius = structure.radii[atom];
                   double sphereArea = 4.0 * std::numbers::pi * radius * radius;
                   double perSample = sphereArea / static_cast<double>(samplesPerAtom);

                   RandomNumber random{numberOfAtoms + atom};

                   std::size_t kept = 0;
                   std::size_t lost = 0;

                   for (std::size_t sample = 0; sample < samplesPerAtom; ++sample)
                   {
                     double3 direction = random.randomVectorOnUnitSphere();

                     double3 centre = structure.positions[atom] + (radius + probeRadius) * direction;
                     if (!freeProbeCentre(centre)) continue;

                     double3 point = structure.positions[atom] + radius * direction;
                     if (buried(point))
                     {
                       ++lost;
                       continue;
                     }

                     ++kept;
                   }

                   convexOfAtom[atom] = static_cast<double>(kept) * perSample;
                   buriedOfAtom[atom] = static_cast<double>(lost) * perSample;

                   double fraction = static_cast<double>(kept) / static_cast<double>(samplesPerAtom);
                   varianceOfAtom[atom] =
                       sphereArea * sphereArea * fraction * (1.0 - fraction) / static_cast<double>(samplesPerAtom);
                 });

    double variance = 0.0;
    for (std::size_t atom = 0; atom < numberOfAtoms; ++atom)
    {
      self.convexArea += convexOfAtom[atom];
      self.buriedConvexArea += buriedOfAtom[atom];
      variance += varianceOfAtom[atom];
    }
    self.convexAreaError = std::sqrt(variance);
  }

  if (probeRadius <= 0.0)
  {
    // With no probe there is nothing to roll: the surface is the atoms' own and has no other kind of patch.
    std::chrono::duration<double> timing = std::chrono::steady_clock::now() - begin;
    self.seconds = timing.count();
    return self;
  }

  // The saddle patches: a probe rolling along a pair of atoms sweeps part of a torus about the line between
  // them. Each unordered pair is taken once, by fixing the first atom in the home cell and ordering what
  // may stand as the second.
  {
    const std::size_t aroundTheCircle = std::max<std::size_t>(16, creaseSteps);
    const std::size_t acrossTheArc = std::max<std::size_t>(8, creaseSteps / 4);

    std::vector<double> saddleOfAtom(numberOfAtoms, 0.0);
    std::vector<double> buriedOfAtom(numberOfAtoms, 0.0);
    std::vector<std::size_t> pairsOfAtom(numberOfAtoms, 0);

    forEachIndex(numberOfAtoms, workersAvailable(),
                 [&](std::size_t, std::size_t atom)
                 {
                   double3 first = cell * structure.fractional()[atom];
                   double firstInflated = inflated.radii[atom];

                   for (const Neighbour &neighbour : neighboursOf[atom])
                   {
                     // Once per pair: the higher-numbered atom, or the same atom in a later image.
                     bool ordered = neighbour.atom > atom;
                     if (neighbour.atom == atom)
                     {
                       const int3 &t = neighbour.translation;
                       ordered = t.x > 0 || (t.x == 0 && (t.y > 0 || (t.y == 0 && t.z > 0)));
                     }
                     if (!ordered) continue;

                     double3 along = neighbour.centre - first;
                     double distance = along.length();
                     if (distance <= 0.0) continue;

                     double3 axis = (1.0 / distance) * along;

                     // Where along the line the circle of probe centres sits, and how wide it is.
                     double offset =
                         (distance * distance + firstInflated * firstInflated - neighbour.radius * neighbour.radius) /
                         (2.0 * distance);
                     double squared = firstInflated * firstInflated - offset * offset;
                     if (squared <= 0.0) continue;

                     double circleRadius = std::sqrt(squared);
                     double3 circleCentre = first + offset * axis;

                     double3 u = somePerpendicular(axis);
                     double3 v = double3::cross(axis, u);

                     ++pairsOfAtom[atom];

                     // The arc of the probe's own surface between the two contacts, in the plane through the axis: the
                     // angle is measured from the direction straight in towards the axis, so that the point at angle
                     // theta stands off the axis by circleRadius - probeRadius cos theta.
                     double toFirst = std::atan2(-offset, circleRadius);
                     double toSecond = std::atan2(distance - offset, circleRadius);

                     // Where the swept surface would fold through the axis, it stops instead. A circle of probe centres
                     // narrower than the probe leaves a gap about the middle of the arc.
                     double cusp = circleRadius < probeRadius
                                       ? std::acos(std::clamp(circleRadius / probeRadius, -1.0, 1.0))
                                       : 0.0;

                     double perTurn = sweptAcrossArc(circleRadius, probeRadius, toFirst, toSecond);
                     if (perTurn <= 0.0) continue;

                     double stepPhi = 2.0 * std::numbers::pi / static_cast<double>(aroundTheCircle);

                     auto centreAt = [&](double phi)
                     { return circleCentre + circleRadius * (std::cos(phi) * u + std::sin(phi) * v); };

                     // Where round the circle the probe can go is a set of arcs, and the ends of them are where the
                     // probe first meets a third atom. Stepping round and taking whole steps as free or not would put
                     // each end wrong by up to half a step, which on a crystal is a systematic error rather than a
                     // wobble, the ends of the crease sitting at the same place on every symmetry-related pair. So the
                     // ends are found instead, by halving the interval the change happened in.
                     auto boundaryBetween = [&](double open, double shut)
                     {
                       for (int refine = 0; refine < 40; ++refine)
                       {
                         double middle = 0.5 * (open + shut);
                         (freeProbeCentre(centreAt(middle)) ? open : shut) = middle;
                       }
                       return 0.5 * (open + shut);
                     };

                     // How much of the turn the probe is free for, taken interval by interval so that the walk cannot
                     // wrap past itself or count a stretch twice. Each step contributes all of itself, none of itself,
                     // or the part of itself on the free side of the crossing found within it.
                     double turned = 0.0;
                     // (the free part of each step, kept for the burial below)
                     std::vector<std::pair<double, double>> freeStretches;

                     bool freeHere = freeProbeCentre(centreAt(0.0));
                     bool freeAtStart = freeHere;

                     for (std::size_t step = 0; step < aroundTheCircle; ++step)
                     {
                       double from = static_cast<double>(step) * stepPhi;
                       double to = from + stepPhi;

                       bool freeThere = (step + 1 == aroundTheCircle) ? freeAtStart : freeProbeCentre(centreAt(to));

                       if (freeHere && freeThere)
                       {
                         turned += stepPhi;
                         freeStretches.emplace_back(from, to);
                       }
                       else if (freeHere != freeThere)
                       {
                         double crossing = boundaryBetween(freeHere ? from : to, freeHere ? to : from);
                         turned += freeHere ? crossing - from : to - crossing;
                         if (freeHere)
                           freeStretches.emplace_back(from, crossing);
                         else
                           freeStretches.emplace_back(crossing, to);
                       }

                       freeHere = freeThere;
                     }

                     turned = std::clamp(turned, 0.0, 2.0 * std::numbers::pi);

                     double swept = turned * perTurn;
                     if (swept <= 0.0) continue;

                     // What is left to sample for is not how much surface there is but how much of it is buried under a
                     // probe that can reach it from elsewhere, which is a fraction and needs far fewer points than the
                     // area itself would. The points are weighted by how much surface each stands for, the area element
                     // varying across the arc, so that the fraction is of area and not of points.
                     //
                     // The points are laid where the surface is: at the middle of the free part of each step round the
                     // circle, and across the arc over the stretches the cusp leaves, each with at least one point.
                     // They were the middles of the whole steps, wherever the probe is free there, and of the whole arc
                     // cut into equal parts, wherever that is clear of the cusp: a free stretch narrower than a step with
                     // no middle in it, and a strip beside the cusp narrower than a part of the arc, had no point at
                     // all, and a crease with nothing but those was taken for not buried anywhere; a step free in part
                     // counted for a whole one or for none.
                     double weighed = 0.0;
                     double lost = 0.0;

                     std::array<std::pair<double, double>, 2> strips;
                     std::size_t numberOfStrips = 0;
                     if (cusp > 0.0)
                     {
                       if (std::min(toSecond, -cusp) > toFirst) strips[numberOfStrips++] = {toFirst, std::min(toSecond, -cusp)};
                       if (toSecond > std::max(toFirst, cusp)) strips[numberOfStrips++] = {std::max(toFirst, cusp), toSecond};
                     }
                     else if (toSecond > toFirst)
                     {
                       strips[numberOfStrips++] = {toFirst, toSecond};
                     }

                     for (const auto &[fromPhi, toPhi] : freeStretches)
                     {
                       if (!(toPhi > fromPhi)) continue;
                       double phi = 0.5 * (fromPhi + toPhi);
                       double3 radial = std::cos(phi) * u + std::sin(phi) * v;
                       double3 centre = circleCentre + circleRadius * radial;

                       if (!freeProbeCentre(centre)) continue;

                       for (std::size_t strip = 0; strip < numberOfStrips; ++strip)
                       {
                         const auto &[fromTheta, toTheta] = strips[strip];
                         const std::size_t parts = std::max<std::size_t>(
                             1, static_cast<std::size_t>(std::llround(static_cast<double>(acrossTheArc) *
                                                                     (toTheta - fromTheta) / (toSecond - toFirst))));
                         const double part = (toTheta - fromTheta) / static_cast<double>(parts);

                         for (std::size_t across = 0; across < parts; ++across)
                         {
                           double theta = fromTheta + (static_cast<double>(across) + 0.5) * part;

                           double standOff = circleRadius - probeRadius * std::cos(theta);
                           if (standOff <= 0.0) continue;

                           // (the surface this point stands for: its part of the arc, round its part of the turn)
                           const double weight = standOff * part * (toPhi - fromPhi);
                           weighed += weight;
                           if (buried(centre + probeRadius * (-std::cos(theta) * radial + std::sin(theta) * axis)))
                           {
                             lost += weight;
                           }
                         }
                       }
                     }

                     double buriedShare = weighed > 0.0 ? lost / weighed : 0.0;

                     saddleOfAtom[atom] += swept * (1.0 - buriedShare);
                     buriedOfAtom[atom] += swept * buriedShare;
                   }
                 });

    for (std::size_t atom = 0; atom < numberOfAtoms; ++atom)
    {
      self.saddleArea += saddleOfAtom[atom];
      self.buriedSaddleArea += buriedOfAtom[atom];
      self.numberOfPairs += pairsOfAtom[atom];
    }

    // The sweep is a quadrature rather than a sample, so it has no statistical error; what it has is a
    // discretisation error, and halving the steps is how that is seen.
    self.saddleAreaError = 0.0;
  }

  // The concave patches: where a free probe settles against three atoms at once it stops, and the piece of
  // its own surface facing into the corner is part of the boundary. Those positions are found by putting a
  // sphere at the right distance from three atoms at a time, which has at most two solutions.
  {
    // A corner and every direction in which the probe there is touching something. Three of them come from
    // the triple that found it; a fourth atom arriving at exactly the same distance is a corner the probe
    // rests on more heavily, and the patch there is bounded by all of them and not by three.
    const std::size_t samplesPerCorner = std::max<std::size_t>(256, cornerSamples);

    std::vector<double> concaveOfCorner(corners.size(), 0.0);
    std::vector<double> buriedOfCorner(corners.size(), 0.0);
    std::vector<double> varianceOfCorner(corners.size(), 0.0);

    forEachIndex(corners.size(), workersAvailable(),
                 [&](std::size_t, std::size_t index)
                 {
                   const Corner &corner = corners[index];

                   // The patch is bounded by the great circles through pairs of contact directions -- but only by those
                   // pairs that leave every other contact on one side, which for three contacts is all of them and for
                   // four or more is the edges of their spherical convex hull. Bounding it by every pair would cut the
                   // patch down to nothing wherever the probe rests on more than three atoms.
                   std::vector<double3> edges;
                   std::vector<std::pair<std::size_t, std::size_t>> edgePairs;
                   if (corner.contact.size() == 3)
                   {
                     // Three contacts are oriented together, by the sign of their triple product around the cycle
                     // (0,1), (1,2), (2,0): flipping each plane by the side of the third, as below, left the
                     // anti-cyclic pair (0,2) facing the other hemisphere wherever that side was within the
                     // tolerance, and a corner all but coplanar with its contacts lost about half the sphere.
                     const std::vector<double3> &t = corner.contact;
                     const double orientation = double3::dot(t[0], double3::cross(t[1], t[2])) < 0.0 ? -1.0 : 1.0;
                     const std::array<std::pair<std::size_t, std::size_t>, 3> cycle = {{{0, 1}, {2, 0}, {1, 2}}};
                     for (const auto &[a, b] : cycle)
                     {
                       double3 normal = double3::cross(t[a], t[b]);
                       double length = normal.length();
                       if (length < 1.0e-9) continue;
                       edges.push_back((orientation / length) * normal);
                       edgePairs.emplace_back(a, b);
                     }
                   }
                   else if (!hullOfManyContacts(corner.contact, contactTolerance, edges, edgePairs))
                   {
                     return;
                   }
                   // Three contacts bound a patch with three planes. Four or more can bound one with fewer: of
                   // contacts all but in one plane and all the way round, a side between two of them that are all
                   // but opposite is left out, and the one or two planes that are left are those of the
                   // hemisphere ('hullOfManyContacts'). Such a corner was passed over. With no plane at all the
                   // contacts lie in no hemisphere and the patch is the whole sphere.
                   if (corner.contact.size() == 3 && edges.size() < 3) return;

                   // The two corners of a ring ('contactsAreARing') that are closer together than 'sameCorner' are
                   // found as one, and that one had half its sphere, or all of it, with nothing to cover it: an area
                   // of 2 pi r^2 or 4 pi r^2 that is not there. It stands for both of them. A probe that is moved by
                   // that distance along the axis of the ring clears all of its atoms, the contacts being that close
                   // to one plane, and covers what the patch has on that side, unless another atom is in its way: the
                   // ring is closed on that side then, there is one corner, and its patch is part of the surface.
                   double3 axis;
                   const bool isRing =
                       contactsAreARing(corner.contact, edges, 0.5 * sameCorner / corner.reach, axis);
                   const bool coveredAbove = isRing && freeProbeCentre(corner.centre + sameCorner * axis);
                   const bool coveredBelow = isRing && freeProbeCentre(corner.centre - sameCorner * axis);

                   // Drawing over the whole sphere to find a small patch is mostly waste, so the draw is confined to a
                   // cap that holds it and the cap's own area is what the fraction is taken of. The cap is about the
                   // mean contact direction and has to reach the farthest point of the patch from there, which is not
                   // always a contact: the sides of the patch are arcs of great circles, and an arc between two
                   // contacts that both lie beyond a right angle from the middle swings further out than either of
                   // them, the chord between them passing nearer the centre of the sphere than its ends do
                   // ('lowestInFrontOf'). Contacts that lean nowhere, those of a regular ring in one plane, have no
                   // mean direction, and their corner was passed over: the cap is then about the way the planes face.
                   double3 middle(0.0, 0.0, 0.0);
                   for (const double3 &contact : corner.contact) middle += contact;

                   double middleLength = middle.length();
                   if (!(middleLength > 1.0e-12))
                   {
                     middle = double3(0.0, 0.0, 0.0);
                     for (const double3 &normal : edges) middle += normal;
                     middleLength = middle.length();
                   }
                   middle = middleLength > 1.0e-12 ? (1.0 / middleLength) * middle : double3(0.0, 0.0, 1.0);

                   const double cosine = std::clamp(lowestInFrontOf(middle, edges) - 1.0e-6, -1.0, 1.0);

                   double capArea = 2.0 * std::numbers::pi * probeRadius * probeRadius * (1.0 - cosine);

                   double3 u = somePerpendicular(middle);
                   double3 v = double3::cross(middle, u);

                   RandomNumber random{index};

                   std::size_t kept = 0;
                   std::size_t lost = 0;

                   for (std::size_t sample = 0; sample < samplesPerCorner; ++sample)
                   {
                     // Uniform on the cap: the height is uniform and the angle about the axis is uniform.
                     double height = cosine + (1.0 - cosine) * random.uniform();
                     double ring = std::sqrt(std::max(1.0 - height * height, 0.0));
                     double angle = 2.0 * std::numbers::pi * random.uniform();

                     double3 direction = height * middle + (ring * std::cos(angle)) * u + (ring * std::sin(angle)) * v;

                     bool inside = std::ranges::all_of(
                         edges, [&](const double3 &normal) { return double3::dot(normal, direction) >= 0.0; });
                     if (!inside) continue;

                     if ((double3::dot(direction, axis) >= 0.0 ? coveredAbove : coveredBelow) ||
                         buried(corner.centre + probeRadius * direction))
                       ++lost;
                     else
                       ++kept;
                   }

                   double perSample = capArea / static_cast<double>(samplesPerCorner);
                   concaveOfCorner[index] = static_cast<double>(kept) * perSample;
                   buriedOfCorner[index] = static_cast<double>(lost) * perSample;

                   double fraction = static_cast<double>(kept) / static_cast<double>(samplesPerCorner);
                   varianceOfCorner[index] =
                       capArea * capArea * fraction * (1.0 - fraction) / static_cast<double>(samplesPerCorner);
                 });

    double variance = 0.0;
    for (std::size_t corner = 0; corner < corners.size(); ++corner)
    {
      self.concaveArea += concaveOfCorner[corner];
      self.buriedConcaveArea += buriedOfCorner[corner];
      variance += varianceOfCorner[corner];

      std::size_t touching = std::min(corners[corner].contact.size(), self.concaveByContacts.size() - 1);
      self.concaveByContacts[touching] += concaveOfCorner[corner];
    }
    self.concaveAreaError = std::sqrt(variance);
  }

  std::chrono::duration<double> timing = std::chrono::steady_clock::now() - begin;
  self.seconds = timing.count();

  return self;
}
