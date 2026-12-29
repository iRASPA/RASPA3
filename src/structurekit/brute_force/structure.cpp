module;

module brute_force_structure;

import std;

import int3;
import double3;
import double3x3;
import unit_cell;

BruteForceStructure BruteForceStructure::create(std::string name, const UnitCell &unitCell,
                                                std::vector<double3> positions, std::vector<double> radii)
{
  BruteForceStructure structure;
  structure.name = std::move(name);
  structure.unitCell = unitCell;
  structure.positions = std::move(positions);
  structure.radii = std::move(radii);
  structure.prepare();
  return structure;
}

void BruteForceStructure::prepare()
{
  const double3x3 &cell = this->unitCell.cell;

  this->fractionalPositions.clear();
  this->fractionalPositions.reserve(this->positions.size());
  for (const double3 &position : this->positions)
  {
    this->fractionalPositions.push_back(this->wrappedFractional(position));
  }

  this->maximumRadius = this->radii.empty() ? 0.0 : *std::ranges::max_element(this->radii);

  double3 a(cell[0][0], cell[0][1], cell[0][2]);
  double3 b(cell[1][0], cell[1][1], cell[1][2]);
  double3 c(cell[2][0], cell[2][1], cell[2][2]);

  // A difference of fractional coordinates brought into [-1/2, 1/2) along each axis is a Cartesian vector
  // no longer than this. It is the largest the ordinary nearest-image displacement can be, and so also a
  // bound on the distance to the nearest atom.
  this->spread = 0.5 * (a.length() + b.length() + c.length());

  // Which images can hold the nearest atom at all. The nearest one is at most `spread` away, so an image
  // translated by L puts every atom at least |L| - spread away and is worth searching only while that,
  // less the largest radius, is under `spread` as well.
  double reach = 2.0 * this->spread + this->maximumRadius;

  // Which images can be in contact with an atom, which is a question the same list has to answer for whatever
  // walks the pairs: an atom's nearest image of another is within half a cell along each axis or a little more on an
  // oblique cell, and from there the contact reaches on by the two radii. That is not limited the way the search for
  // the nearest atom is. A cell thin along one axis has an image in contact every step along it for as far as the
  // radii reach, and it can have plenty of void around all of them.
  const double contact = 2.0 * this->maximumRadius + this->spread;

  double3 widths = this->unitCell.perpendicularWidths();
  auto along = [&](double width)
  {
    const double safeWidth = std::max(width, 1.0e-9);
    // not capped: a cell thin along an axis needs that many steps along it before an image is surely farther than
    // the nearest atom (a cap of eight missed nearer images and over-reported the clearance)
    return static_cast<std::int32_t>(
        std::max({std::ceil(reach / safeWidth), 1.0, std::ceil(contact / safeWidth) + 1.0}));
  };

  this->shell = int3(along(widths.x), along(widths.y), along(widths.z));

  this->imageList.clear();
  for (std::int32_t nc = -this->shell.z; nc <= this->shell.z; ++nc)
  {
    for (std::int32_t nb = -this->shell.y; nb <= this->shell.y; ++nb)
    {
      for (std::int32_t na = -this->shell.x; na <= this->shell.x; ++na)
      {
        double3 translation =
            cell * double3(static_cast<double>(na), static_cast<double>(nb), static_cast<double>(nc));

        this->imageList.push_back(Image{.translation = translation, .distance = translation.length()});
      }
    }
  }

  std::ranges::sort(this->imageList, {}, &Image::distance);

  // An image left out is at least one step past the shell along some axis, which is that many widths of the
  // cell away, and an atom in it is nearer by no more than the ordinary displacement and its own radius.
  const double nearestLeftOut = std::min({static_cast<double>(this->shell.x + 1) * widths.x,
                                          static_cast<double>(this->shell.y + 1) * widths.y,
                                          static_cast<double>(this->shell.z + 1) * widths.z});
  this->covered = nearestLeftOut - this->spread - this->maximumRadius;
}

// At each turn the twenty-six lattice directions about the current point are tried at the current step, and
// so are the directions the nearest atoms single out. The lattice directions alone are not enough. The
// clearance is the least of the distances to the atoms, so where two or three of them are equally near it
// rises only along the crease between them: for two, the plane they are equidistant from, and for three, the
// line. A crease that lies between the lattice directions is one no lattice step climbs, since every such
// step brings one of the atoms nearer faster than it takes the walk along the crease, and the walk stops on
// the crease short of the vertex at its top, reporting a sphere smaller than the one that fits. So the
// bisector of each pair of the nearest atoms and the line along which each triple of them stays equidistant
// are tried as well, each with the sign that moves away from the atoms; along those the clearance rises until
// the next atom joins in, and at a vertex, where four do, nothing rises and the walk is done. Deterministic,
// so that two runs of the check agree with each other as well as with what they are checking.
std::pair<double3, double> BruteForceStructure::walkUphill(const double3 &from, double startingStep, double minimumSegmentClearance) const
{
  double3 best = from;
  double bestClearance = this->clearance(best);
  // A path width rounded to float can be just above the clearance at its starting point.
  const double floor = std::min(minimumSegmentClearance, bestClearance) -
                       1.0e-12 * std::max(1.0, std::abs(bestClearance));
  double step = startingStep;

  std::vector<double3> directions;
  std::vector<std::pair<double, double3>> nearest;  // the room past an atom, and the unit vector away from it
  std::vector<Neighbour> within;

  while (step > 1.0e-10)
  {
    directions.clear();
    for (std::int32_t k = -1; k <= 1; ++k)
    {
      for (std::int32_t j = -1; j <= 1; ++j)
      {
        for (std::int32_t i = -1; i <= 1; ++i)
        {
          if (i == 0 && j == 0 && k == 0) continue;
          double3 direction(static_cast<double>(i), static_cast<double>(j), static_cast<double>(k));
          directions.push_back((1.0 / direction.length()) * direction);
        }
      }
    }

    // The atoms within a step of being the nearest, the four nearest of them, and an atom here is a copy of
    // one: two copies of the same atom bound the room as two atoms do, and the ridge between them is a ridge.
    // Taking each atom by its nearest copy alone left those ridges out, and in a cell of one atom, or of few,
    // where the room at a point is bounded by copies of the same one, a walk that came onto such a ridge had
    // only the fixed directions to follow it by and stopped wherever none of them ran near enough along it:
    // in a cubic cell of one atom turned off the axes, one walk in nine stopped short, by up to a quarter of
    // the room at the peak.
    nearest.clear();
    if (this->atomsWithin(best, bestClearance + step, within))
    {
      for (const Neighbour &atom : within)
      {
        double length = atom.fromCentre.length();
        if (length <= 0.0) continue;
        nearest.emplace_back(length - atom.radius, (1.0 / length) * atom.fromCentre);
      }
    }
    else
    {
      // Further than the copies kept reach, which is further than any walk in a void goes: each atom by its
      // nearest copy, as before.
      for (std::size_t j = 0; j < this->positions.size(); ++j)
      {
        double3 away = -1.0 * this->nearestImage(best, this->positions[j]);
        double length = away.length();
        if (length <= 0.0) continue;
        double room = length - this->radii[j];
        if (room > bestClearance + step) continue;
        nearest.emplace_back(room, (1.0 / length) * away);
      }
    }
    std::ranges::sort(nearest, [](const auto &a, const auto &b) { return a.first < b.first; });
    if (nearest.size() > 4) nearest.resize(4);

    for (std::size_t a = 0; a < nearest.size(); ++a)
    {
      for (std::size_t b = a + 1; b < nearest.size(); ++b)
      {
        double3 bisector = nearest[a].second + nearest[b].second;
        double bisectorLength = bisector.length();
        if (bisectorLength > 1.0e-12) directions.push_back((1.0 / bisectorLength) * bisector);

        for (std::size_t c = b + 1; c < nearest.size(); ++c)
        {
          double3 crease = double3::cross(nearest[a].second - nearest[b].second, nearest[a].second - nearest[c].second);
          double creaseLength = crease.length();
          if (creaseLength <= 1.0e-12) continue;
          crease = (1.0 / creaseLength) * crease;
          if (double3::dot(crease, nearest[a].second) < 0.0) crease = -1.0 * crease;
          directions.push_back(crease);
        }
      }
    }

    bool moved = false;
    for (const double3 &direction : directions)
    {
      double3 trial = best + step * direction;
      double clearance = this->clearance(trial);
      if (clearance > bestClearance &&
          (minimumSegmentClearance < 0.0 || segmentClearance(best, trial - best) >= floor))
      {
        bestClearance = clearance;
        best = trial;
        moved = true;
      }
    }
    if (!moved) step *= 0.5;
  }

  return {best, bestClearance};
}

double3 BruteForceStructure::wrappedFractional(const double3 &position) const
{
  double3 s = this->unitCell.inverseCell * position;
  return double3::fract(s);
}

// The displacement to `position` from atom `j`, the position less the atom, with the fractional difference
// brought into [-1/2, 1/2) along each axis. From every other image of that atom it is this plus a lattice
// translation. Which way it runs matters wherever a direction is laid against it: the atom is at minus this
// from the position.
double3 BruteForceStructure::baseDisplacement(const double3 &fractional, std::size_t j) const
{
  double3 ds = fractional - this->fractionalPositions[j];
  ds = double3(ds.x - std::rint(ds.x), ds.y - std::rint(ds.y), ds.z - std::rint(ds.z));
  return this->unitCell.cell * ds;
}

double BruteForceStructure::clearance(const double3 &position) const
{
  double3 s = this->unitCell.inverseCell * position;

  double smallest = std::numeric_limits<double>::max();

  for (std::size_t j = 0; j < this->positions.size(); ++j)
  {
    double3 base = this->baseDisplacement(s, j);
    double reach = base.length() + this->radii[j];

    for (const Image &image : this->imageList)
    {
      // Every image from here on is at least this far off, and they are in order.
      if (image.distance - reach >= smallest) break;

      double3 dr = base + image.translation;
      smallest = std::min(smallest, dr.length() - this->radii[j]);
    }
  }

  return smallest;
}

bool BruteForceStructure::atomsWithin(const double3 &position, double reach, std::vector<Neighbour> &found) const
{
  found.clear();
  if (reach > this->covered) return false;

  double3 s = this->unitCell.inverseCell * position;

  for (std::size_t j = 0; j < this->positions.size(); ++j)
  {
    double3 base = this->baseDisplacement(s, j);
    double nearest = base.length() + this->radii[j];

    for (const Image &image : this->imageList)
    {
      // Every image from here on is at least this far off, and they are in order.
      if (image.distance - nearest > reach) break;

      double3 dr = base + image.translation;
      if (dr.length() - this->radii[j] <= reach) found.push_back(Neighbour{dr, this->radii[j]});
    }
  }

  return true;
}

bool BruteForceStructure::hasRoomFor(const double3 &position, double bound) const
{
  double3 s = this->unitCell.inverseCell * position;

  for (std::size_t j = 0; j < this->positions.size(); ++j)
  {
    double3 base = this->baseDisplacement(s, j);
    double reach = base.length() + this->radii[j];
    double limit = this->radii[j] + bound;

    for (const Image &image : this->imageList)
    {
      if (image.distance - reach >= bound) break;

      double3 dr = base + image.translation;
      // a zero-radius site with a negative bound has a negative limit: nothing is within it (squared, it was not)
      if (limit > 0.0 && double3::dot(dr, dr) < limit * limit) return false;
    }
  }

  return true;
}

double3 BruteForceStructure::nearestImage(const double3 &from, const double3 &to) const
{
  double3 ds = this->unitCell.inverseCell * (to - from);
  ds = double3(ds.x - std::rint(ds.x), ds.y - std::rint(ds.y), ds.z - std::rint(ds.z));

  double3 base = this->unitCell.cell * ds;
  double reach = base.length();

  double3 best = base;
  double bestSquared = double3::dot(best, best);

  for (const Image &image : this->imageList)
  {
    if (image.distance - reach >= std::sqrt(bestSquared)) break;

    double3 dr = base + image.translation;
    double squared = double3::dot(dr, dr);
    if (squared < bestSquared)
    {
      bestSquared = squared;
      best = dr;
    }
  }

  return best;
}

double BruteForceStructure::segmentClearance(const double3 &origin, const double3 &displacement) const
{
  double lengthSquared = double3::dot(displacement, displacement);
  double length = std::sqrt(lengthSquared);

  // The images kept are those that can hold what is nearest a point, and the far end of a segment is another
  // point: an atom of an image left out is at least `covered` from the start, so at least that less the length
  // from the segment, and the answer found among the images kept stands only while it is no more than that.
  // It is never more than `spread`, the room at the start being no more, so a segment no longer than `covered`
  // less `spread` is safe as it is and a longer one is taken in pieces of that length, each from its own start.
  // Taken whole, a segment of a cell or more read the room along its far end from atoms that were not the
  // nearest there.
  const double safeLength = this->covered - this->spread;
  if (safeLength > 0.0 && length > safeLength)
  {
    const std::size_t pieces = static_cast<std::size_t>(std::ceil(length / safeLength));
    const double3 step = displacement / static_cast<double>(pieces);
    double least = std::numeric_limits<double>::max();
    for (std::size_t piece = 0; piece < pieces; ++piece)
    {
      least = std::min(least, this->segmentClearance(origin + static_cast<double>(piece) * step, step));
    }
    return least;
  }

  double3 s = this->unitCell.inverseCell * origin;

  double smallest = std::numeric_limits<double>::max();

  for (std::size_t j = 0; j < this->positions.size(); ++j)
  {
    double3 base = this->baseDisplacement(s, j);

    // The segment reaches `length` beyond its start, so an image is out of reach only by that much more.
    double reach = base.length() + this->radii[j] + length;

    for (const Image &image : this->imageList)
    {
      if (image.distance - reach >= smallest) break;

      // The atom is at `-(base + translation)` relative to the start of the segment.
      double3 toAtom = -1.0 * (base + image.translation);

      double t = lengthSquared > 0.0
                     ? std::clamp(double3::dot(toAtom, displacement) / lengthSquared, 0.0, 1.0)
                     : 0.0;
      double3 closest = toAtom - t * displacement;

      smallest = std::min(smallest, closest.length() - this->radii[j]);
    }
  }

  return smallest;
}

std::vector<std::uint8_t> BruteForceStructure::repeatedAtoms() const
{
  constexpr double same = 1.0e-9;  // Å, the tolerance a point on its own sphere is taken as not inside another by

  std::vector<std::uint8_t> repeated(this->positions.size(), 0);
  for (std::size_t atom = 1; atom < this->positions.size(); ++atom)
  {
    for (std::size_t earlier = 0; earlier < atom; ++earlier)
    {
      if (std::abs(this->radii[atom] - this->radii[earlier]) > same) continue;

      // (by the fractions first, which tell all but a few pairs apart without a product)
      double3 apart = this->fractionalPositions[atom] - this->fractionalPositions[earlier];
      apart = apart - double3(std::round(apart.x), std::round(apart.y), std::round(apart.z));
      if (std::abs(apart.x) > 1.0e-6 || std::abs(apart.y) > 1.0e-6 || std::abs(apart.z) > 1.0e-6) continue;

      if ((this->unitCell.cell * apart).length() <= same)
      {
        repeated[atom] = 1;
        break;
      }
    }
  }
  return repeated;
}

std::optional<double> BruteForceStructure::firstExit(const double3 &origin, const double3 &direction,
                                                     double limit) const
{
  // A ray of no length is its origin, outside every atom or not, and one of less than none is nothing to be
  // outside of anything: with no stretch of it read below, no atom was found in the way, and the answer was a
  // distance of nought for an origin in the middle of an atom as for one in the void.
  if (!(limit > 0.0))
  {
    if (limit == 0.0 && !this->insideAnAtom(origin)) return 0.0;
    return std::nullopt;
  }

  // Every atom the ray passes through gives the interval of the ray that is inside it. Sorted and merged,
  // the first gap is the first place the ray is outside everything.
  std::vector<std::pair<double, double>> intervals;

  // The images kept hold every atom within `covered` of a point and no further, so the ray is read a stretch
  // of that length at a time, each from its own start. Read whole from the origin, a ray longer than that
  // passed through atoms of images that were not kept, and came out of the framework where it was still in it.
  const double stretch = this->covered > 0.0 ? this->covered : limit;
  for (double start = 0.0; start < limit; start += stretch)
  {
    const double3 s = this->unitCell.inverseCell * (origin + start * direction);
    const double within = std::min(stretch, limit - start);

    for (std::size_t j = 0; j < this->positions.size(); ++j)
    {
      double3 base = this->baseDisplacement(s, j);
      double reach = base.length() + this->radii[j] + within;

      for (const Image &image : this->imageList)
      {
        if (image.distance >= reach) break;

        // From the atom to the stretch's start, which is the way the displacement already runs. Turned round,
        // as it was here, it is from the start to the atom, and the ray laid along it below is the ray sent
        // the other way: the distance came back for the direction opposite the one asked.
        double3 toOrigin = base + image.translation;

        // |toOrigin + t d|² = r², solved for t.
        double b = double3::dot(toOrigin, direction);
        double c = double3::dot(toOrigin, toOrigin) - this->radii[j] * this->radii[j];

        double discriminant = b * b - c;
        if (discriminant <= 0.0) continue;

        double root = std::sqrt(discriminant);
        double enter = -b - root;
        double leave = -b + root;

        if (leave <= 0.0 || enter >= within) continue;

        intervals.emplace_back(start + std::max(enter, 0.0), start + std::min(leave, within));
      }
    }
  }

  if (intervals.empty()) return 0.0;

  std::ranges::sort(intervals);

  double reached = 0.0;
  for (const auto &[enter, leave] : intervals)
  {
    if (enter > reached) return reached;
    reached = std::max(reached, leave);
    if (reached >= limit) return std::nullopt;
  }

  return reached < limit ? std::optional<double>{reached} : std::nullopt;
}
