module;

module sksymmetrycell;

import std;
import finite_value;

import int3;
import int3x3;
import double3;
import double3x3;
import double4x3;

import skdefinitions;
import skrotationmatrix;
import skpointgroup;
import skpointsymmetryset;
import sktransformationmatrix;

namespace
{
using Atom = std::tuple<double3, std::size_t, double>;

// A fractional position without its whole cells: the same point of the crystal, with every coordinate between -1 and 1
// and of the sign it had. A coordinate less its integer part is exact, and one between -1 and 1 is left as it is.
//
// This is taken before anything is done with a position. The further a coordinate is from the cell the fewer digits
// it has after the point, and a position that is moved is rounded to those: at 2^50 a translation of 0.1 is lost,
// from 2^53 on every one is, and the image of the atom was then the atom itself. Any translation was a symmetry of
// such an atom, and the atom was the match of the images of others in its bin. (Taking the fraction of the image, or of
// both sides of a difference, comes too late for that.) Nor can what is left leave the range of a double: the sum
// of two such coordinates did, in a rotation with a row 1, 1, 0, and a symmetry was none.
// (Each is read back from memory. The file is compiled with -ffast-math, and in a difference of two positions the
// compiler took the difference of the coordinates first and the whole cells off that, which is what this is to avoid.)
double3 withoutWholeCells(const double3& position)
{
  const auto fraction = [](double coordinate)
  {
    const volatile double exact = coordinate - std::trunc(coordinate);
    return exact;
  };
  return double3(fraction(position.x), fraction(position.y), fraction(position.z));
}

std::vector<Atom> withoutWholeCells(std::vector<Atom> atoms)
{
  for (Atom& atom : atoms) std::get<0>(atom) = withoutWholeCells(std::get<0>(atom));
  return atoms;
}

// The atoms binned by their wrapped fractional position. The tests of a candidate symmetry operation ask, for every
// atom, whether an atom of its type lies within the precision of the atom's image, and read that from the bin of
// the image and the bins around it instead of from a pass over every atom, which made each test cost the square of
// the atom count. A bin is at least the grid's tolerance wide measured across the cell (the perpendicular width of
// the cell along an axis over the number of bins along it), so that two points within that tolerance of each other,
// by the component-wise wrapped difference the tests take, are in the same or in adjacent bins; and about an atom's
// share of the volume wide, so that few atoms are looked at. A query may ask for any tolerance up to the grid's.
struct AtomGrid
{
  std::vector<Atom> atoms;  // without their whole cells: the images are made of these
  double3x3 unitCell;
  std::array<std::int32_t, 3> bins{1, 1, 1};
  // how near a bin's face, in bins, a point has to be for a match of it to lie in the bin beyond that face
  std::array<double, 3> margin{0.0, 0.0, 0.0};
  std::vector<std::size_t> first;    // where each bin's atoms start in 'ordered', with one entry past the last bin
  std::vector<std::size_t> ordered;  // the atom indices, bin by bin

  AtomGrid(const std::vector<Atom>& given, const double3x3& unitCell, double tolerance)
      : atoms(withoutWholeCells(given)), unitCell(unitCell)
  {
    // A cell or a tolerance that is not a finite number is binned as a cell without volume is: in one bin, which
    // every query then goes through. The volume was only compared with zero, which says nothing of a NaN or an
    // infinity here (the file is compiled with -ffast-math), and the number of bins along an axis was converted
    // to an integer whatever it was: the conversion of a NaN is anything at all, no bins among them, after which
    // the atoms were written outside the two arrays below.
    const double volume = std::fabs(unitCell.determinant());
    if (isFiniteValue(volume) && isFiniteValue(tolerance) && volume > 0.0 && !atoms.empty())
    {
      const double3x3 inverse = unitCell.inverse();
      const double width = std::max(tolerance, std::cbrt(volume / double(atoms.size())));
      for (std::size_t k = 0; k < 3; ++k)
      {
        // the perpendicular width of the cell along axis k is one over the length of row k of the inverse
        const double rowLength =
            std::sqrt(inverse[0][k] * inverse[0][k] + inverse[1][k] * inverse[1][k] + inverse[2][k] * inverse[2][k]);
        // (a finite cell can still have an inverse that is not: one bin along that axis)
        const double count = std::floor(1.0 / (rowLength * width));
        if (!isFiniteValue(count)) continue;
        // at most 64 along an axis, a quarter of a million bins in all; beyond that the bins hold more than an atom
        bins[k] = static_cast<std::int32_t>(std::clamp(count, 1.0, 64.0));
        // the tolerance across the cell in bins, with a little to spare for the rounding of the comparisons
        margin[k] = (1.01 * tolerance * rowLength + 1.0e-12) * bins[k];
      }
    }

    first.assign(
        static_cast<std::size_t>(bins[0]) * static_cast<std::size_t>(bins[1]) * static_cast<std::size_t>(bins[2]) + 1,
        0);
    for (const Atom& atom : atoms) ++first[binOf(cellOf(std::get<0>(atom))) + 1];
    for (std::size_t b = 1; b < first.size(); ++b) first[b] += first[b - 1];
    std::vector<std::size_t> next(first.begin(), first.end() - 1);
    ordered.resize(atoms.size());
    for (std::size_t i = 0; i < atoms.size(); ++i) ordered[next[binOf(cellOf(std::get<0>(atoms[i])))]++] = i;
  }

  // Whether a position has a bin. One that is not finite wraps to a coordinate that is not a number, and the
  // conversion of that to the index of a bin is anything at all, a bin before the first among them, where the grid
  // then wrote and read. (It is asked before the position is wrapped, which compares it with one, and is read off the
  // bits, 'isFiniteValue': a comparison with a NaN is whatever the optimiser makes of it under -ffast-math. The three
  // coordinates are asked one by one: the sum of their magnitudes, which was asked in their place, is beyond the
  // range for some that are within it.)
  static bool hasBin(const double3& position)
  {
    return isFiniteValue(position.x) && isFiniteValue(position.y) && isFiniteValue(position.z);
  }

  // The bin along an axis of 'count' bins of a wrapped coordinate times that count, held to the bins there are at
  // both ends (it was from above only), and before it is converted.
  static std::int32_t binAlongAxis(double scaled, std::int32_t count)
  {
    return static_cast<std::int32_t>(std::clamp(scaled, 0.0, static_cast<double>(count - 1)));
  }

  // (an atom without a bin is filed in the first: the functions that make a grid give it no such atom)
  std::array<std::int32_t, 3> cellOf(const double3& position) const
  {
    if (!hasBin(position)) return {0, 0, 0};
    const double3 wrapped = double3::fract(position);
    return {binAlongAxis(wrapped.x * bins[0], bins[0]), binAlongAxis(wrapped.y * bins[1], bins[1]),
            binAlongAxis(wrapped.z * bins[2], bins[2])};
  }

  std::size_t binOf(const std::array<std::int32_t, 3>& cell) const
  {
    return static_cast<std::size_t>((cell[2] * bins[1] + cell[1]) * bins[0] + cell[0]);
  }

  // The offset, atom minus position wrapped component-wise, to the nearest atom within the tolerance, of the type
  // unless any type will do.
  std::optional<double3> nearest(const double3& position, std::size_t type, bool anyType, double tolerance) const
  {
    // a point that is not a number is near no atom (its distances, not numbers either, compared as a match)
    if (!hasBin(position)) return std::nullopt;

    // the bins to look in along each axis: the point's own, and the one beyond each face of it that the point is
    // within the margin of. A match is within the tolerance of the point on every axis, so a point further than
    // that from a face has its matches on its own side of it; the bins are wider than the tolerance, so for most
    // points that is one bin, where visiting all twenty-seven around the point cost more than the atoms in them.
    const double3 wrapped = double3::fract(position);
    std::array<std::array<std::int32_t, 3>, 3> around;
    std::array<std::size_t, 3> counts;
    for (std::size_t k = 0; k < 3; ++k)
    {
      const std::int32_t n = bins[k];
      const double scaled = wrapped[k] * n;
      const std::int32_t centre = binAlongAxis(scaled, n);
      const std::int32_t lower = (centre + n - 1) % n;
      const std::int32_t upper = (centre + 1) % n;
      around[k][0] = centre;
      counts[k] = 1;
      if (lower != centre && scaled - centre < margin[k]) around[k][counts[k]++] = lower;
      if (upper != centre && (upper != lower || counts[k] == 1) && 1.0 - (scaled - centre) < margin[k])
      {
        around[k][counts[k]++] = upper;
      }
    }

    double closestDistanceSquared = tolerance * tolerance;
    std::optional<double3> closest;
    for (std::size_t iz = 0; iz < counts[2]; ++iz)
    {
      for (std::size_t iy = 0; iy < counts[1]; ++iy)
      {
        for (std::size_t ix = 0; ix < counts[0]; ++ix)
        {
          const std::size_t bin = binOf({around[0][ix], around[1][iy], around[2][iz]});
          for (std::size_t slot = first[bin]; slot < first[bin + 1]; ++slot)
          {
            const Atom& atom = atoms[ordered[slot]];
            if (!anyType && std::get<1>(atom) != type) continue;
            double3 dr = std::get<0>(atom) - position;
            dr.x -= std::rint(dr.x);
            dr.y -= std::rint(dr.y);
            dr.z -= std::rint(dr.z);
            const double distanceSquared = (unitCell * dr).length_squared();
            // (that of a cell whose products leave the range is no distance; asked last, of the few that compare)
            if (distanceSquared < closestDistanceSquared && isFiniteValue(distanceSquared))
            {
              closestDistanceSquared = distanceSquared;
              closest = dr;
            }
          }
        }
      }
    }
    return closest;
  }
};

bool isFinite(const double3& vector)
{
  return isFiniteValue(vector.x) && isFiniteValue(vector.y) && isFiniteValue(vector.z);
}

bool isFinite(const double3x3& matrix) { return isFinite(matrix[0]) && isFinite(matrix[1]) && isFinite(matrix[2]); }

// Whether a search over the atoms is made with numbers: the cell, the tolerance and the positions of the atoms. On
// anything else the test of an operation has no answer. Its comparisons, of a distance that is not a number with
// the tolerance, are whatever the optimiser makes of them under -ffast-math, and they came out as a match: a
// translation was a symmetry of an atom without a position, and was refined to a translation that is not a number.
// The values are read off their bits ('isFiniteValue').
bool isFiniteInput(const double3x3& unitCell, double tolerance, const std::vector<Atom>& atoms)
{
  return isFinite(unitCell) && isFiniteValue(tolerance) &&
         std::ranges::all_of(atoms, [](const Atom& atom) { return isFinite(std::get<0>(atom)); });
}

// Whether two points are within the tolerance of each other, from the square of their distance. They are not where
// the distance or the tolerance is not a finite number, which compared as a match (see 'isFiniteInput'). That is
// asked last, so that only the few pairs that compare as a match pay for it.
bool isWithin(double distanceSquared, double tolerance)
{
  return distanceSquared < tolerance * tolerance && isFiniteValue(distanceSquared) && isFiniteValue(tolerance);
}

// Whether the image of every atom under an operation lies within the precision of an atom of its type (of any atom,
// when partial occupancies are allowed).
template <typename Image>
bool everyImageOnAnAtom(const AtomGrid& grid, Image&& image, bool allowPartialOccupancies, double precision)
{
  for (const Atom& atom : grid.atoms)
  {
    if (!grid.nearest(image(std::get<0>(atom)), std::get<1>(atom), allowPartialOccupancies, precision)) return false;
  }
  return true;
}

// The translation of a symmetry operation averaged over all atoms: each atom's image under the rotation and the
// given translation is matched to the nearest atom of its type within the tolerance, and the mean of the remaining
// offsets is added to the translation. Without a match for every atom there is no refinement.
std::optional<double3> refinedTranslationOn(const AtomGrid& grid, const double3& translationVector,
                                            const SKRotationMatrix& rotationMatrix, bool allowPartialOccupancies,
                                            double tolerance)
{
  // without atoms there is nothing to refine on; the mean below was 0 / 0
  if (grid.atoms.empty()) return translationVector;

  const double3 translation = withoutWholeCells(translationVector);
  double3 offsetSum(0.0, 0.0, 0.0);
  for (const Atom& atom : grid.atoms)
  {
    const std::optional<double3> closest = grid.nearest(rotationMatrix * std::get<0>(atom) + translation,
                                                        std::get<1>(atom), allowPartialOccupancies, tolerance);
    if (!closest) return std::nullopt;
    offsetSum += *closest;
  }
  return translationVector + offsetSum / double(grid.atoms.size());
}

// Whether a transformed metric describes the cell within the precision: the lengths first, since most candidates
// fail on them, and the angles, which take arc-cosines, only for the ones that pass.
bool metricsSimilar(const SKSymmetryCell& metricCell, const double3x3& transformedMetricTensor,
                    double symmetryPrecision)
{
  const double3 lengthDifference(std::fabs(metricCell.a() - std::sqrt(transformedMetricTensor[0][0])),
                                 std::fabs(metricCell.b() - std::sqrt(transformedMetricTensor[1][1])),
                                 std::fabs(metricCell.c() - std::sqrt(transformedMetricTensor[2][2])));
  if (lengthDifference.length() > symmetryPrecision)
  {
    return false;
  }

  // The angles are compared as the lengths are, by a distance: the chord 2 sin(d / 2) of the difference d of an
  // angle, times the length of the two cell vectors that enclose it (their geometric mean, of both cells, as in
  // spglib), against the precision, which is a length. It was sin(d) against the precision: an angle against a
  // length, the same for a cell of 1 and of 100 Angstrom (a corner of the latter 1 Angstrom out of place passed
  // at a precision of 0.01), and not a measure that grows with d, back at zero for angles that add up to 180
  // degrees.
  const SKSymmetryCell transformedMetricCell = SKSymmetryCell::createFromMetricTensor(transformedMetricTensor);
  const auto chord = [](double first, double second) { return 2.0 * std::sin(0.5 * std::fabs(first - second)); };
  const auto meanLength = [](double first, double second, double third, double fourth)
  { return 0.5 * std::sqrt((first + second) * (third + fourth)); };
  const double3 angleDifference(
      chord(metricCell.alpha(), transformedMetricCell.alpha()) *
          meanLength(metricCell.b(), transformedMetricCell.b(), metricCell.c(), transformedMetricCell.c()),
      chord(metricCell.beta(), transformedMetricCell.beta()) *
          meanLength(metricCell.a(), transformedMetricCell.a(), metricCell.c(), transformedMetricCell.c()),
      chord(metricCell.gamma(), transformedMetricCell.gamma()) *
          meanLength(metricCell.a(), transformedMetricCell.a(), metricCell.b(), transformedMetricCell.b()));
  if (std::max({angleDifference.x, angleDifference.y, angleDifference.z}) > symmetryPrecision)
  {
    return false;
  }
  return true;
}
}  // namespace

SKSymmetryCell::SKSymmetryCell() {}

SKSymmetryCell::SKSymmetryCell(double a, double b, double c, double alpha, double beta, double gamma)
{
  _a = a;
  _b = b;
  _c = c;
  _alpha = alpha * std::numbers::pi / 180.0;
  _beta = beta * std::numbers::pi / 180.0;
  _gamma = gamma * std::numbers::pi / 180.0;
}

SKSymmetryCell SKSymmetryCell::createFromMetricTensor(double3x3 metricTensor)
{
  double A = metricTensor[0][0];
  double B = metricTensor[1][1];
  double C = metricTensor[2][2];

  SKSymmetryCell cell;
  cell._a = std::sqrt(A);
  cell._b = std::sqrt(B);
  cell._c = std::sqrt(C);
  // round-off can put the cosine a little beyond +-1 for (nearly) collinear axes, where acos gives NaN
  cell._alpha = std::acos(std::clamp(metricTensor[1][2] / (cell._b * cell._c), -1.0, 1.0));
  cell._beta = std::acos(std::clamp(metricTensor[0][2] / (cell._a * cell._c), -1.0, 1.0));
  cell._gamma = std::acos(std::clamp(metricTensor[0][1] / (cell._a * cell._b), -1.0, 1.0));
  return cell;
}

SKSymmetryCell SKSymmetryCell::createFromUnitCell(double3x3 unitCell)
{
  double3 column1 = unitCell[0];
  double3 column2 = unitCell[1];
  double3 column3 = unitCell[2];
  double length1 = column1.length();
  double length2 = column2.length();
  double length3 = column3.length();

  SKSymmetryCell cell;
  cell._a = length1;
  cell._b = length2;
  cell._c = length3;
  cell._alpha = std::acos(std::clamp(double3::dot(column2, column3) / (length2 * length3), -1.0, 1.0));
  cell._beta = std::acos(std::clamp(double3::dot(column1, column3) / (length1 * length3), -1.0, 1.0));
  cell._gamma = std::acos(std::clamp(double3::dot(column1, column2) / (length1 * length2), -1.0, 1.0));
  return cell;
}

SKSymmetryCell SKSymmetryCell::idealized(std::size_t pointGroupNumber, std::string qualifier)
{
  // int pointGroupNumber = spaceGroup.spaceGroupSetting().pointGroupNumber();
  Holohedry holohedry = SKPointGroup::pointGroupData[pointGroupNumber].holohedry();
  switch (holohedry)
  {
    case Holohedry::none:
      return *this;
    case Holohedry::triclinic:
    {
      double cg = std::cos(_gamma);
      double cb = std::cos(_beta);
      double ca = std::cos(_alpha);
      double sg = std::sin(_gamma);
      // (clamped: the rounding of a nearly flat cell puts the radicand below zero)
      double temp = _c * std::sqrt(std::max(0.0, 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg)) / sg;
      return SKSymmetryCell::createFromUnitCell(double3x3(double3(_a, 0.0, 0.0), double3(_b * cg, _b * sg, 0.0),
                                                          double3(_c * cb, _c * (ca - cb * cg) / sg, temp)));
    }
    case Holohedry::monoclinic:
    {
      // The free angle is that of the unique axis of the setting, the first letter of its qualifier ("a1",
      // "-c2", ...; none: b). Taken as beta for all of them, a cell with unique axis a or c (beta = 90 degrees)
      // was idealized to an orthorhombic one.
      const std::size_t letter = (!qualifier.empty() && qualifier.front() == '-') ? 1uz : 0uz;
      const char uniqueAxis = letter < qualifier.size() ? qualifier[letter] : 'b';
      if (uniqueAxis == 'a')
      {
        return SKSymmetryCell::createFromUnitCell(
            double3x3(double3(_a, 0.0, 0.0), double3(0.0, _b, 0.0),
                      double3(0.0, _c * std::cos(_alpha), _c * std::sin(_alpha))));
      }
      if (uniqueAxis == 'c')
      {
        return SKSymmetryCell::createFromUnitCell(
            double3x3(double3(_a, 0.0, 0.0), double3(_b * std::cos(_gamma), _b * std::sin(_gamma), 0.0),
                      double3(0.0, 0.0, _c)));
      }
      return SKSymmetryCell::createFromUnitCell(double3x3(double3(_a, 0.0, 0.0), double3(0.0, _b, 0.0),
                                                          double3(_c * std::cos(_beta), 0.0, _c * std::sin(_beta))));
    }
    case Holohedry::orthorhombic:
      return SKSymmetryCell::createFromUnitCell(
          double3x3(double3(_a, 0.0, 0.0), double3(0.0, _b, 0.0), double3(0.0, 0.0, _c)));
    case Holohedry::tetragonal:
      return SKSymmetryCell::createFromUnitCell(
          double3x3(double3(0.5 * (_a + _b), 0.0, 0.0), double3(0.0, 0.5 * (_a + _b), 0.0), double3(0.0, 0.0, _c)));
    case Holohedry::trigonal:
      if (qualifier == "R")
      // if (spaceGroup.spaceGroupSetting().qualifier() == "R")
      {
        double avg = (_a + _b + _c) / 3.0;
        double angle = std::acos(std::clamp((std::cos(_gamma) + std::cos(_beta) + std::cos(_alpha)) / 3.0, -1.0, 1.0));
        // Reference, https://homepage.univie.ac.at/michael.leitner/lattice/struk/rgr.html
        double ahex = 2.0 * avg * std::sin(0.5 * angle);
        // (clamped: for a flat cell, angle near 120 degrees, rounding puts the radicand below zero)
        double chex = (_a + _b + _c) / 3.0 * std::sqrt(std::max(0.0, 3.0 * (1.0 + 2.0 * std::cos(angle))));
        return SKSymmetryCell::createFromUnitCell(
            double3x3(double3(ahex / 2.0, -ahex / (2.0 * std::sqrt(3.0)), chex / 3.0),
                      double3(0.0, ahex / std::sqrt(3.0), chex / 3.0),
                      double3(-ahex / 2.0, -ahex / (2.0 * std::sqrt(3.0)), chex / 3.0)));
      }
      return SKSymmetryCell::createFromUnitCell(
          double3x3(double3(0.5 * (_a + _b), 0.0, 0.0),
                    double3(-(_a + _b) / 4.0, (_a + _b) / 4.0 * std::sqrt(3.0), 0.0), double3(0.0, 0.0, _c)));
    case Holohedry::hexagonal:
      return SKSymmetryCell::createFromUnitCell(
          double3x3(double3(0.5 * (_a + _b), 0.0, 0.0),
                    double3(-(_a + _b) / 4.0, (_a + _b) / 4.0 * std::sqrt(3.0), 0.0), double3(0.0, 0.0, _c)));
    case Holohedry::cubic:
    {
      double edge = (_a + _b + _c) / 3.0;
      return SKSymmetryCell::createFromUnitCell(
          double3x3(double3(edge, 0.0, 0.0), double3(0.0, edge, 0.0), double3(0.0, 0.0, edge)));
    }
    default:
      return SKSymmetryCell::createFromUnitCell(double3x3());
  }
}

double3x3 SKSymmetryCell::unitCell() const
{
  // exact zeros for right angles (see 'double3x3::fromCellParameters')
  return double3x3::fromCellParameters(_a, _b, _c, _alpha, _beta, _gamma);
}

double3x3 SKSymmetryCell::metricTensor()
{
  double half_xi = _b * _c * std::cos(_alpha);
  double half_eta = _a * _c * std::cos(_beta);
  double half_zeta = _a * _b * std::cos(_gamma);

  double3 v1 = double3(_a * _a, half_zeta, half_eta);
  double3 v2 = double3(half_zeta, _b * _b, half_xi);
  double3 v3 = double3(half_eta, half_xi, _c * _c);
  return double3x3(v1, v2, v3);
}

double SKSymmetryCell::volume()
{
  double cosAlpha = std::cos(_alpha);
  double cosBeta = std::cos(_beta);
  double cosGamma = std::cos(_gamma);
  double temp =
      1.0 - cosAlpha * cosAlpha - cosBeta * cosBeta - cosGamma * cosGamma + 2.0 * cosAlpha * cosBeta * cosGamma;
  return _a * _b * _c * std::sqrt(std::max(0.0, temp));
}

bool SKSymmetryCell::isOverlap(double3 a, double3 b, double3x3 lattice, double symmetryPrecision = 1e-2)
{
  // the signed fractional difference: a component-wise absolute value before the wrap flips the relative signs of
  // the components (0.01, -0.99 wraps to 0.01, 0.01 but |.| gives 0.01, 0.99 and then 0.01, -0.01), which in a
  // non-orthogonal cell changes the Cartesian distance
  double3 dr = withoutWholeCells(a) - withoutWholeCells(b);
  dr.x -= std::rint(dr.x);
  dr.y -= std::rint(dr.y);
  dr.z -= std::rint(dr.z);
  if (isWithin((lattice * dr).length_squared(), symmetryPrecision))
  {
    return true;
  }
  return false;
}

double3x3 SKSymmetryCell::findSmallestPrimitiveCell(
    const std::vector<std::tuple<double3, std::size_t, double>>& reducedAtoms,
    const std::vector<std::tuple<double3, std::size_t, double>>& atoms, double3x3 unitCell,
    bool allowPartialOccupancies, double symmetryPrecision = 1e-2)
{
  // A cell, a precision or a position that is not a finite number has no translations to look for: the cell comes
  // back as it was given, as it does when there are no atoms to compare.
  if (!isFiniteInput(unitCell, symmetryPrecision, atoms) || !isFiniteInput(unitCell, symmetryPrecision, reducedAtoms))
  {
    return unitCell;
  }

  // Two points closer than the precision are found by taking their fractional difference to the nearest integer,
  // component by component. That is the nearest image as long as every perpendicular width of the cell is more
  // than twice the precision (a component of the difference of two such points is their distance over that width
  // at most, below one half). A cell sheared far enough has a width below that: a cubic 2x1x1 supercell written
  // on a basis that long was 6 Angstrom "apart" from its own translation copy, the primitive translation was not
  // found, and the symmetry of the lattice was lost. Such a cell is taken on its Delaunay-reduced basis, which
  // spans the same lattice with the widths as large as they get; the cell that is returned is a cell of the
  // lattice, and does not depend on the basis the atoms were given on.
  {
    const auto smallestWidth = [](const double3x3& cell)
    {
      const double volume = std::fabs(cell.determinant());
      const double largestFace = std::max({double3::cross(cell[1], cell[2]).length(),
                                           double3::cross(cell[2], cell[0]).length(),
                                           double3::cross(cell[0], cell[1]).length()});
      return largestFace > 0.0 ? volume / largestFace : 0.0;
    };
    const double width = smallestWidth(unitCell);
    if (width > 0.0 && width < 2.0 * symmetryPrecision)
    {
      const std::optional<double3x3> reduced = computeDelaunayReducedCell(unitCell, symmetryPrecision);
      // (a lattice with a vector shorter than twice the precision has no basis that is wider: left as it is)
      if (reduced.has_value() && smallestWidth(reduced.value()) > 1.5 * width)
      {
        const double3x3 toReduced = reduced->inverse() * unitCell;
        const auto onReducedBasis = [&](const std::vector<std::tuple<double3, std::size_t, double>>& given)
        {
          std::vector<std::tuple<double3, std::size_t, double>> moved = given;
          for (auto& atom : moved)
          {
            std::get<0>(atom) = double3::fract(toReduced * withoutWholeCells(std::get<0>(atom)));
          }
          return moved;
        };
        return findSmallestPrimitiveCell(onReducedBasis(reducedAtoms), onReducedBasis(atoms), reduced.value(),
                                         allowPartialOccupancies, symmetryPrecision);
      }
    }
  }

  std::vector<double3> translationVectors{};

  if (reducedAtoms.size() > 0)
  {
    // wide enough for the refinement at twice the precision below
    const AtomGrid grid(atoms, unitCell, 2.0 * symmetryPrecision);
    const double3 origin = withoutWholeCells(std::get<0>(reducedAtoms[0]));

    for (std::size_t i = 1; i < reducedAtoms.size(); i++)
    {
      // The translation read off one pair of atoms carries the errors of both positions, and it was tested as it
      // is: two atoms a centring translation apart, displaced by a quarter to a half of the precision in opposite
      // directions, give that translation with twice their displacement, and the image of the one under it is
      // then four times the displacement from the other, more than the precision, while the translation itself
      // puts every atom within the precision of another. The centring of a body-centred cell with two such atoms
      // was not found, the conventional cell was taken for primitive, and the group found was a tetragonal
      // subgroup of the cubic one. The translation is averaged over all atoms first, at the precision and where
      // the pair misses that by its own error at twice the precision, and then held to the precision, as the
      // translations of the other operations are ('primitiveTranslationVectors').
      double3 vec = withoutWholeCells(std::get<0>(reducedAtoms[i])) - origin;
      std::optional<double3> refined =
          refinedTranslationOn(grid, vec, SKRotationMatrix::identity, allowPartialOccupancies, symmetryPrecision);
      if (!refined)
      {
        refined = refinedTranslationOn(grid, vec, SKRotationMatrix::identity, allowPartialOccupancies,
                                       2.0 * symmetryPrecision);
        if (refined && !everyImageOnAnAtom(
                           grid, [&](const double3& position) { return position + *refined; },
                           allowPartialOccupancies, symmetryPrecision))
        {
          refined = std::nullopt;
        }
      }

      if (refined)
      {
        vec = *refined;
        double3 a = double3(vec.x - std::rint(vec.x), vec.y - std::rint(vec.y), vec.z - std::rint(vec.z));
        if (a.x < 0.0 - 1e-10)
        {
          a.x += 1.0;
        }
        if (a.y < 0.0 - 1e-10)
        {
          a.y += 1.0;
        }
        if (a.z < 0.0 - 1e-10)
        {
          a.z += 1.0;
        }
        // Mixed species at one site give the same lattice translation.
        const auto coincides = [&](const double3& b)
        {
          const double3 delta = a - b;
          return (unitCell * (delta - double3::rint(delta))).length() <= symmetryPrecision;
        };
        if (!coincides(double3{}) && !std::ranges::any_of(translationVectors, coincides))
          translationVectors.push_back(a);
      }
    }

    translationVectors.push_back(double3(1.0, 0.0, 0.0));
    translationVectors.push_back(double3(0.0, 1.0, 0.0));
    translationVectors.push_back(double3(0.0, 0.0, 1.0));
  }

  std::size_t size = translationVectors.size();

  double3x3 smallestCell = unitCell;
  // the volume, not the signed determinant: a left-handed cell gave a negative minimum that no candidate undercut
  double initialVolume = std::fabs(unitCell.determinant());
  double minimumVolume = initialVolume;
  // a cell of lattice translations holds at least one atom, so anything smaller than half of that volume is a
  // (nearly) coplanar triple rather than a cell; the former absolute threshold of 1 Angstrom^3 rejected the
  // primitive cell of small or reduced-unit cells
  const double smallestPossibleVolume = initialVolume / static_cast<double>(std::max(std::size_t{1}, atoms.size()));

  for (std::size_t i = 0; i < size; i++)
  {
    const double3 tmpv1 = unitCell * translationVectors[i];
    for (std::size_t j = i + 1; j < size; j++)
    {
      const double3 tmpv2 = unitCell * translationVectors[j];
      const double faceArea12 = double3::cross(tmpv1, tmpv2).length();
      for (std::size_t k = j + 1; k < size; k++)
      {
        double3 tmpv3 = unitCell * translationVectors[k];
        double3x3 cell = double3x3(tmpv1, tmpv2, tmpv3);
        double volume = std::fabs(cell.determinant());

        // a translation, another and (nearly) their sum, read off noisy coordinates, span a sliver whose volume
        // passed the threshold below when the given basis was long and skewed: its smallest height, the volume over
        // the largest face, is within the precision, where no cell of a structure resolved at that precision is
        const double largestFaceArea =
            std::max({faceArea12, double3::cross(tmpv2, tmpv3).length(), double3::cross(tmpv1, tmpv3).length()});
        if (volume < 2.0 * symmetryPrecision * largestFaceArea) continue;

        if ((volume > 0.5 * smallestPossibleVolume) && (volume < minimumVolume))
        {
          minimumVolume = volume;
          smallestCell = double3x3(tmpv1, tmpv2, tmpv3);

          // initialVolume/volume is nearly integer
          if (std::size_t(std::rint(initialVolume / volume)) == (size - 2))
          {
            double3x3 relativeLattice = double3x3(translationVectors[i], translationVectors[j], translationVectors[k]);

            // inverse is nearly integer
            double3x3 temp = relativeLattice.inverse();
            const int3x3 temp2 = temp.toInt3x3();

            // The cell that is returned is the given one divided by those integers, and it is the primitive cell
            // only when their determinant is the number of lattice points that the volume stands for. Translations
            // read off noisy positions at a loose precision need not span a lattice, and the inverse is then not
            // nearly integer: with (0.81, 0.51, 0), (0.51, 0.73, 0) and c, a third of the volume, it is 2.20, -1.54,
            // -1.54, 2.45 in the plane, which rounds to 2, -2, -2, 2, a matrix without an inverse. The division was
            // made whatever the integers were, and the cell came back as infinities and NaNs, or, where the
            // determinant was another integer, as a cell of another volume. Such a triple is not divided out: it
            // stays the smallest cell of translations found so far, which is what the search ends with when no
            // smaller triple has integers that fit, as it does when no triple has the volume.
            // (The determinant is taken in 64 bits: an entry is at most the number of lattice points, and a
            // product of three of them is beyond 32 bits from some hundreds of lattice points on.)
            const auto wide = [](int entry) { return static_cast<std::int64_t>(entry); };
            const std::int64_t determinant =
                wide(temp2.m11) * (wide(temp2.m22) * wide(temp2.m33) - wide(temp2.m23) * wide(temp2.m32)) -
                wide(temp2.m12) * (wide(temp2.m21) * wide(temp2.m33) - wide(temp2.m23) * wide(temp2.m31)) +
                wide(temp2.m13) * (wide(temp2.m21) * wide(temp2.m32) - wide(temp2.m22) * wide(temp2.m31));
            if (static_cast<std::size_t>(determinant < 0 ? -determinant : determinant) == (size - 2))
            {
              return unitCell * double3x3(temp2).inverse();
            }
          }
        }
      }
    }
  }
  return smallestCell;
}

bool SKSymmetryCell::testTranslationalSymmetry(double3 translationVector,
                                               const std::vector<std::tuple<double3, std::size_t, double>>& atoms,
                                               double3x3 unitCell, bool allowPartialOccupancies,
                                               double precision = 1e-2)
{
  // (what is not a finite number is no symmetry: see 'isFiniteInput')
  if (!isFinite(translationVector) || !isFiniteInput(unitCell, precision, atoms)) return false;

  const AtomGrid grid(atoms, unitCell, precision);
  const double3 translation = withoutWholeCells(translationVector);
  return everyImageOnAnAtom(
      grid, [&translation](const double3& position) { return position + translation; },
      allowPartialOccupancies, precision);
}

bool SKSymmetryCell::testSymmetry(double3 translationVector, SKRotationMatrix rotationMatrix,
                                  const std::vector<std::tuple<double3, std::size_t, double>>& atoms,
                                  double3x3 unitCell, bool allowPartialOccupancies, double precision = 1e-2)
{
  // (what is not a finite number is no symmetry: see 'isFiniteInput')
  if (!isFinite(translationVector) || !isFiniteInput(unitCell, precision, atoms)) return false;

  const AtomGrid grid(atoms, unitCell, precision);
  const double3 translation = withoutWholeCells(translationVector);
  return everyImageOnAnAtom(
      grid, [&](const double3& position) { return rotationMatrix * position + translation; },
      allowPartialOccupancies, precision);
}

/// Computes translation vectors for symmetry operations
///
/// - parameter unitCell:            the unit cell
/// - parameter fractionalPositions: the fractional positions of the atomic configuration
/// - parameter rotationMatrix:      the symmetry elements
/// - parameter symmetryPrecision:   the precision of the search (default: 1e-2)
///
/// - returns: the list of translation vectors, including (0,0,0)
std::vector<double3> SKSymmetryCell::primitiveTranslationVectors(
    double3x3 unitCell, const std::vector<std::tuple<double3, std::size_t, double>>& reducedAtoms,
    const std::vector<std::tuple<double3, std::size_t, double>>& atoms, SKRotationMatrix rotationMatrix,
    bool allowPartialOccupancies, double symmetryPrecision = 1e-2)
{
  std::vector<double3> translationVectors{};

  // (no translations where the cell, the precision or a position is not a finite number, as where there are no
  // atoms: see 'isFiniteInput')
  if (!isFiniteInput(unitCell, symmetryPrecision, atoms) || !isFiniteInput(unitCell, symmetryPrecision, reducedAtoms))
  {
    return translationVectors;
  }

  if (reducedAtoms.size() > 0)
  {
    // wide enough for the refinement at twice the precision below
    const AtomGrid grid(atoms, unitCell, 2.0 * symmetryPrecision);
    const double3 origin = rotationMatrix * withoutWholeCells(std::get<0>(reducedAtoms[0]));

    for (std::size_t i = 0; i < reducedAtoms.size(); i++)
    {
      // the translation read off one pair of atoms carries the positional errors of both; averaged over every atom
      // it carries a fraction of them, which keeps the found operations, and the origin derived from them,
      // within the precision for noisy coordinates. A pair whose translation misses the precision by its own error
      // is refined at twice the precision first and then held to the precision.
      //
      // The refinement at the precision has a value exactly when every atom's image has an atom of its type within
      // the precision, which is the test of the operation; a separate test used to run the same search once more.
      double3 vec = withoutWholeCells(std::get<0>(reducedAtoms[i])) - origin;
      std::optional<double3> refined =
          refinedTranslationOn(grid, vec, rotationMatrix, allowPartialOccupancies, symmetryPrecision);
      if (!refined)
      {
        refined = refinedTranslationOn(grid, vec, rotationMatrix, allowPartialOccupancies, 2.0 * symmetryPrecision);
        if (refined && !everyImageOnAnAtom(
                           grid, [&](const double3& position) { return rotationMatrix * position + *refined; },
                           allowPartialOccupancies, symmetryPrecision))
        {
          refined = std::nullopt;
        }
      }
      if (refined)
      {
        translationVectors.push_back(*refined);
      }
    }
  }
  return translationVectors;
}

std::optional<double3> SKSymmetryCell::refinedTranslation(
    double3 translationVector, SKRotationMatrix rotationMatrix,
    const std::vector<std::tuple<double3, std::size_t, double>>& atoms, double3x3 unitCell,
    bool allowPartialOccupancies, double tolerance)
{
  // (nothing to refine on what is not a finite number: see 'isFiniteInput')
  if (!isFinite(translationVector) || !isFiniteInput(unitCell, tolerance, atoms)) return std::nullopt;

  return refinedTranslationOn(AtomGrid(atoms, unitCell, tolerance), translationVector, rotationMatrix,
                              allowPartialOccupancies, tolerance);
}

/// Compute the Delaunay reduced cell
///
/// - parameter unitCell:          the original unit cell
/// - parameter symmetryPrecision: the precision of the cell
///
/// - returns: the Delaunay cell
///
///   We start with a lattice basis (b_i) 1≤ i ≤ n (n=2,3). This basis is extended by a factor b_n+1 = -(b_1 + ... + b_n
///   ) All scalar products  b_i . b_k (1 ≤ i < k ≤ n+1) are considered. The reduction is performed by mnimizing the
///   sum: sum = b_1^2 + ... + b_n+1^2. It can be shown that this sum can be reduced as long as one of the scalar
///   products is still positive. If e.g. the scalar product b_1 . b_2 is still positive, a transformation can be
///   performed such that the sum sum' of the transformed b_i^2 is smaller than sum: b_1' = -b_1 b_2' = b_2 b_3' = b_1 +
///   b_3 b_4' = b+1 + b_4
///
///   If all the scalar products are less than or equal to zero, the three shortest vectors forming the reduced basis
///   are contained in the set V = {b_1, b_2, b_3, b_4, b_1 + b_2, b_2 + b_3, b_3 + b_1} which corresponds to the
///   maximal set of faces of the Dirichlet domain (14 faces).
///
///   Reference: International Tables for Crystallography, Vol.A: Space Group Symmetry, page 747
namespace
{
// Sorts vectors by length, with lengths within 1e-10 (squared) of each other counting as equal. The vectors are
// ranked by exact length, consecutive ranks closer than the tolerance form one group, and std::sort then orders
// the vectors by group: a strict weak ordering that decides every pair as the former comparator "a + 1e-10 < b"
// did whenever that one was consistent, so the arrangement of equal lengths is unchanged. The former comparator
// was not a strict weak ordering (intransitive for lengths in steps smaller than the tolerance), which std::sort
// may answer with garbage.
void sortByLengthWithinTolerance(std::vector<double3>& vectors)
{
  std::vector<std::size_t> ranked(vectors.size());
  std::iota(ranked.begin(), ranked.end(), 0uz);
  std::sort(ranked.begin(), ranked.end(), [&vectors](std::size_t a, std::size_t b)
            { return vectors[a].length_squared() < vectors[b].length_squared(); });
  std::vector<std::size_t> group(vectors.size());
  for (std::size_t i = 1; i < ranked.size(); ++i)
  {
    const bool separate = vectors[ranked[i]].length_squared() - vectors[ranked[i - 1]].length_squared() >= 1e-10;
    group[ranked[i]] = group[ranked[i - 1]] + (separate ? 1 : 0);
  }
  std::vector<std::pair<std::size_t, double3>> keyed;
  keyed.reserve(vectors.size());
  for (std::size_t i = 0; i < vectors.size(); ++i) keyed.emplace_back(group[i], vectors[i]);
  std::sort(keyed.begin(), keyed.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
  for (std::size_t i = 0; i < vectors.size(); ++i) vectors[i] = keyed[i].second;
}
}  // namespace

std::optional<double3x3> SKSymmetryCell::computeDelaunayReducedCell(double3x3 unitCell, double symmetryPrecision = 1e-2)
{
  // (what is not a finite number has no reduced cell: the comparisons below say nothing of it)
  if (!isFinite(unitCell) || !isFiniteValue(symmetryPrecision)) return std::nullopt;

  double3 additionalBasisVector = -(unitCell[0] + unitCell[1] + unitCell[2]);
  double4x3 extendedBasis = double4x3(unitCell[0], unitCell[1], unitCell[2], additionalBasisVector);

  // A step of the reduction lowers the sum of the squared lengths of the four vectors by 2 b_i . b_j, and the
  // reduction ends because that sum can not fall for ever. In floating point it can stop falling while a product is
  // still found positive: in a cell sheared by 1e16 a step adds a vector of length one to one of length 1e16, which
  // does not change it, and the loop went back and forth between two bases without end. A step that does not lower
  // the sum is the end of what the numbers can tell: there is no reduced cell to give. The products are compared
  // with the rounding of their own terms as well (a product of 1 between vectors of lengths 1e16 and 1 is noise),
  // and the number of steps, which grows with the shear, has a bound.
  //
  // The change of the sum is taken from the two vectors the step changes, as (new - old) . (new + old) of each: the
  // sum itself holds the squares of all four, and for a cell with one long axis, ((1,0,0), (1,1,0), (0,0,1e9)), a
  // step that lowers it by 2 is lost in its rounding (2e18, a spacing of 256), so that a cell that reduces in one
  // step was given up. The difference of the squares has no such term: where the long vector takes up the short one
  // the change is that of the short one, and where it does not (the sheared cell above) it is zero or positive.
  // (i,j) in (0,1), (0,2), (0,3), (1,2), (1,3), (2,3); k,l denote the other two vectors
  static constexpr std::array<std::array<std::size_t, 4>, 6> basisIndices{
      {{0, 1, 2, 3}, {0, 2, 1, 3}, {0, 3, 1, 2}, {1, 2, 0, 3}, {1, 3, 0, 2}, {2, 3, 0, 1}}};
  constexpr std::size_t maximumNumberOfSteps = 1000000;
  constexpr double rounding = 16.0 * std::numeric_limits<double>::epsilon();

  bool somePositive = false;
  std::size_t numberOfSteps = 0;
  double changeOfSum = 0.0;
  do
  {
    somePositive = false;
    for (const auto& [i, j, k, l] : basisIndices)
    {
      // (the precision is a length: for vectors shorter than the unit length the product of two is compared with
      // the precision scaled by their lengths, so that a small cell is reduced like a large one)
      const double lengths = extendedBasis[i].length() * extendedBasis[j].length();
      if (double3::dot(extendedBasis[i], extendedBasis[j]) >
          std::max(symmetryPrecision * std::min(1.0, lengths), rounding * lengths))
      {
        const double3 oldK = extendedBasis[k];
        const double3 oldL = extendedBasis[l];
        extendedBasis[k] += extendedBasis[i];
        extendedBasis[l] += extendedBasis[i];
        changeOfSum = double3::dot(extendedBasis[k] - oldK, extendedBasis[k] + oldK) +
                      double3::dot(extendedBasis[l] - oldL, extendedBasis[l] + oldL);

        extendedBasis[i] = -extendedBasis[i];

        // start over (until all dotproducts are negative or zero)
        somePositive = true;
        break;
      }
    }
    if (somePositive && (!(changeOfSum < 0.0) || ++numberOfSteps > maximumNumberOfSteps)) return std::nullopt;
  } while (somePositive);

  // Search in the array {b1, b2, b3, b4, b1+b2, b2+b3, b3+b1}, sorted by length
  std::vector<double3> b = {extendedBasis[0],
                            extendedBasis[1],
                            extendedBasis[2],
                            extendedBasis[3],
                            extendedBasis[0] + extendedBasis[1],
                            extendedBasis[1] + extendedBasis[2],
                            extendedBasis[2] + extendedBasis[0]};

  sortByLengthWithinTolerance(b);

  // take the first two vectors, combined with a vector that has a non-zero, positive volume
  for (std::size_t i = 2; i < 7; i++)
  {
    double3x3 trialUnitCell = double3x3(b[0], b[1], b[i]);
    double volume = trialUnitCell.determinant();

    // (a volume against a length: scaled for vectors shorter than the unit length, where a valid cubic cell of
    // edge 0.2 has a volume of 0.008 and was refused as flat, and with it every space-group search on it)
    if (std::fabs(volume) > symmetryPrecision * std::min(1.0, b[0].length() * b[1].length() * b[i].length()))
    {
      return (volume > 0) ? trialUnitCell : -trialUnitCell;
    }
  }

  return std::nullopt;
}

std::optional<double3x3> SKSymmetryCell::computeDelaunayReducedCell2D(double3x3 unitCell,
                                                                      double symmetryPrecision = 1e-2)
{
  // (as in three dimensions)
  if (!isFinite(unitCell) || !isFiniteValue(symmetryPrecision)) return std::nullopt;

  double3x3 lattice2D = double3x3();
  lattice2D[0] = unitCell[0];
  lattice2D[1] = unitCell[2];

  double3x3 extendedBasis = double3x3(lattice2D[0], lattice2D[1], -(lattice2D[0] + lattice2D[1]));

  // (as in three dimensions, see 'computeDelaunayReducedCell': a step lowers the sum of the squared lengths of the
  // three vectors by 4 b_i . b_j, and one that does not is the end of what the numbers can tell; the change is
  // taken from the vector the step changes, so that it is not lost in the square of a long third axis)
  // (i,j) in (0,1), (0,2), (1,2); k denotes the other vector
  static constexpr std::array<std::array<std::size_t, 3>, 3> basisIndices{{{0, 1, 2}, {0, 2, 1}, {1, 2, 0}}};
  constexpr std::size_t maximumNumberOfSteps = 1000000;
  constexpr double rounding = 16.0 * std::numeric_limits<double>::epsilon();

  bool somePositive = false;
  std::size_t numberOfSteps = 0;
  double changeOfSum = 0.0;
  do
  {
    somePositive = false;
    for (const auto& [i, j, k] : basisIndices)
    {
      // (the precision is a length: for vectors shorter than the unit length the product of two is compared with
      // the precision scaled by their lengths, so that a small cell is reduced like a large one)
      const double lengths = extendedBasis[i].length() * extendedBasis[j].length();
      if (double3::dot(extendedBasis[i], extendedBasis[j]) >
          std::max(symmetryPrecision * std::min(1.0, lengths), rounding * lengths))
      {
        const double3 oldK = extendedBasis[k];
        extendedBasis[k] += 2.0 * extendedBasis[i];
        changeOfSum = double3::dot(extendedBasis[k] - oldK, extendedBasis[k] + oldK);
        extendedBasis[i] = -extendedBasis[i];

        // start over (until all dotproducts are negative or zero)
        somePositive = true;
        break;
      }
    }
    if (somePositive && (!(changeOfSum < 0.0) || ++numberOfSteps > maximumNumberOfSteps)) return std::nullopt;
  } while (somePositive);

  // Search in the set {b1, b2, b3, b1+b2}
  std::vector<double3> b = {extendedBasis[0], extendedBasis[1], extendedBasis[2], extendedBasis[0] + extendedBasis[1]};
  sortByLengthWithinTolerance(b);

  for (std::size_t i = 1; i < 4; i++)
  {
    double3x3 tmpmat = double3x3(b[0], unitCell[1], b[i]);

    if (std::fabs(tmpmat.determinant()) >
        symmetryPrecision * std::min(1.0, b[0].length() * unitCell[1].length() * b[i].length()))
    {
      extendedBasis[0] = b[0];
      extendedBasis[1] = b[i];
      break;
    }
  }

  double3x3 basis = double3x3();
  basis[0] = extendedBasis[0];
  basis[1] = unitCell[1];
  basis[2] = extendedBasis[1];

  double volume = basis.determinant();

  if (std::fabs(volume) <
      symmetryPrecision * std::min(1.0, basis[0].length() * basis[1].length() * basis[2].length()))
  {
    return std::nullopt;
  }

  if (volume < 0.0)
  {
    basis[1] = -basis[1];
  }

  return basis;
}

// Determining the lattice symmetry is equivalent to determining the Bravais type.
// Note: no default precision here. The definition carried '= 3.0', which no caller could see (the declaration has
// none), and which would have made checkMetricSimilarity's angle test, sin(|angle difference|) > precision, impossible
// to fail.
SKPointSymmetrySet SKSymmetryCell::findLatticeSymmetry(double3x3 reducedLattice, double symmetryPrecision)
{
  const std::vector<int3> latticeAxes = {
      int3(1, 0, 0),   int3(0, 1, 0),    int3(0, 0, 1),  int3(-1, 0, 0),  int3(0, -1, 0),  int3(0, 0, -1),
      int3(0, 1, 1),   int3(1, 0, 1),    int3(1, 1, 0),  int3(0, -1, -1), int3(-1, 0, -1), int3(-1, -1, 0),
      int3(0, 1, -1),  int3(-1, 0, 1),   int3(1, -1, 0), int3(0, -1, 1),  int3(1, 0, -1),  int3(-1, 1, 0),
      int3(1, 1, 1),   int3(-1, -1, -1), int3(-1, 1, 1), int3(1, -1, 1),  int3(1, 1, -1),  int3(1, -1, -1),
      int3(-1, 1, -1), int3(-1, -1, 1)};

  std::vector<SKRotationMatrix> pointSymmetries{};

  double3x3 latticeMetricMatrix = reducedLattice.transpose() * reducedLattice;
  // (no symmetries of a metric or a precision that is not a finite number: all of the 6960 compared as one)
  if (!isFinite(latticeMetricMatrix) || !isFiniteValue(symmetryPrecision)) return SKPointSymmetrySet(pointSymmetries);

  // the cell of the lattice's metric, which every candidate is compared with, derived once: it used to be derived
  // again, with its square roots and arc-cosines, for each of the 6960 candidates
  const SKSymmetryCell metricCell = SKSymmetryCell::createFromMetricTensor(latticeMetricMatrix);

  // uses a stored list of all possible lattice vectors and loop over all possible permutations
  for (const int3& firstAxis : latticeAxes)
  {
    for (const int3& secondAxis : latticeAxes)
    {
      for (const int3& thirdAxis : latticeAxes)
      {
        SKRotationMatrix axes = SKRotationMatrix(firstAxis, secondAxis, thirdAxis);
        int determinant = axes.determinant();

        // if the determinant is 1 or -1 we have a (proper) rotation  (6960 proper rotations)
        if (determinant == 1 || determinant == -1)
        {
          double3x3 transformationMatrix = double3x3(axes.int3x3_m);

          // the inverse of a rotation matrix is its transpose, so we use the transpose here
          double3x3 newLattice = reducedLattice * transformationMatrix;
          double3x3 transformedLatticeMetricMatrix = newLattice.transpose() * newLattice;

          if (metricsSimilar(metricCell, transformedLatticeMetricMatrix, symmetryPrecision))
          {
            pointSymmetries.push_back(axes);
          }
        }
      }
    }
  }

  // distinct axis triples are distinct matrices; the former conjugation by lattice^-1 * lattice was the identity
  // up to inversion noise, rounded back to the same integers
  return SKPointSymmetrySet(pointSymmetries);
}

bool SKSymmetryCell::checkMetricSimilarity(double3x3 transformedMetricTensor, double3x3 metricTensor,
                                           double symmetryPrecision = 1e-2)
{
  // (as above: what is not a finite number is similar to nothing)
  if (!isFinite(transformedMetricTensor) || !isFinite(metricTensor) || !isFiniteValue(symmetryPrecision)) return false;

  return metricsSimilar(SKSymmetryCell::createFromMetricTensor(metricTensor), transformedMetricTensor,
                        symmetryPrecision);
}

std::vector<std::tuple<double3, std::size_t, double>> SKSymmetryCell::trim(
    const std::vector<std::tuple<double3, std::size_t, double>>& atoms, double3x3 from, double3x3 to,
    [[maybe_unused]] bool allowPartialOccupancies, double symmetryPrecision = 1e-2)
{
  double3x3 changeOfBasis = to.inverse() * from;

  std::vector<std::tuple<double3, std::size_t, double>> trimmedAtoms{};
  std::transform(
      atoms.begin(), atoms.end(), std::back_inserter(trimmedAtoms),
      [changeOfBasis](const std::tuple<double3, std::size_t, double>& atom) -> std::tuple<double3, std::size_t, double>
      {
        return std::make_tuple(double3::fract(changeOfBasis * withoutWholeCells(std::get<0>(atom))), std::get<1>(atom),
                               std::get<2>(atom));
      });

  std::vector<std::size_t> overlapTable = std::vector<std::size_t>(trimmedAtoms.size());
  std::fill(overlapTable.begin(), overlapTable.end(), -1);

  std::vector<std::tuple<double3, std::size_t, double>> result{};

  for (std::size_t i = 0; i < trimmedAtoms.size(); i++)
  {
    overlapTable[i] = i;
    for (std::size_t j = 0; j < trimmedAtoms.size(); j++)
    {
      // only atoms of one type are translation copies of each other. Partial occupancies let the symmetry search
      // (testTranslationalSymmetry, testSymmetry) treat a site shared by several elements as one site, but the
      // primitive cell must keep every element on it
      if (std::get<1>(trimmedAtoms[i]) == std::get<1>(trimmedAtoms[j]))
      {
        // signed difference, see isOverlap: an absolute value here changes the distance in a non-orthogonal cell
        double3 dr = std::get<0>(trimmedAtoms[i]) - std::get<0>(trimmedAtoms[j]);
        dr.x -= std::rint(dr.x);
        dr.y -= std::rint(dr.y);
        dr.z -= std::rint(dr.z);
        // (an atom whose position is not a number is a copy of no other: it was left out as a copy of the first of
        // its type, and the space group found was that of the structure without it)
        if (isWithin((to * dr).length_squared(), symmetryPrecision))
        {
          if (overlapTable[j] == j)
          {
            overlapTable[i] = j;
            break;
          }
        }
      }
    }
  }

  for (std::size_t i = 0; i < trimmedAtoms.size(); i++)
  {
    if (overlapTable[i] == i)
    {
      result.push_back(trimmedAtoms[i]);
    }
  }

  return result;
}

const double epsilon = 1.0e-5;

bool SKSymmetryCell::isSmallerThen(double x, double y) { return x < (y - epsilon); }

bool SKSymmetryCell::isLargerThen(double x, double y) { return isSmallerThen(y, x); }

bool SKSymmetryCell::isSmallerEqualThen(double x, double y) { return !(y < (x - epsilon)); }

bool SKSymmetryCell::isLargerEqualThen(double x, double y) { return !(x < (y - epsilon)); }

bool SKSymmetryCell::isEqualTo(double x, double y) { return !((x < (y - epsilon)) || (y < (x - epsilon))); }

bool SKSymmetryCell::isLargerThenZeroXiEtaZeta(double xi, double eta, double zeta)
{
  std::size_t n_positive = 0;
  std::size_t n_zero = 0;

  if (isSmallerThen(0, xi))
  {
    n_positive += 1;
  }
  else if (!isSmallerThen(xi, 0.0))
  {
    n_zero += 1;
  }

  if (isSmallerThen(0.0, eta))
  {
    n_positive += 1;
  }
  else if (!isSmallerThen(eta, 0.0))
  {
    n_zero += 1;
  }

  if (isSmallerThen(0.0, zeta))
  {
    n_positive += 1;
  }
  else if (!isSmallerThen(zeta, 0.0))
  {
    n_zero += 1;
  }

  return ((n_positive == 3) || (n_zero == 0 && n_positive == 1));
}

/// Ref: I. Krivy, B. Gruber,  "A Unified Algorithm for Determining the Reduced (Niggli) Cell",  Acta Cryst. (1976).
/// A32, 297-298
///    R. W. Grosse-Kunstleve, N. K. Sauter and P. D. Adams, "Numerically stable algorithms for the computation of
///    reduced unit cells", Acta Cryst. (2004). A60, 1-6
std::optional<std::pair<SKSymmetryCell, SKTransformationMatrix>>
SKSymmetryCell::computeReducedNiggliCellAndChangeOfBasisMatrix()
{
  int counter = 0;

  // step 0:
  double A = (_a * _a);
  double B = (_b * _b);
  double C = (_c * _c);
  double xi = (2.0 * _b * _c * std::cos(_alpha));
  double eta = (2.0 * _a * _c * std::cos(_beta));
  double zeta = (2.0 * _a * _b * std::cos(_gamma));

  // Every branch condition below is homogeneous of degree one in (A, B, C, xi, eta, zeta), so scaling all six
  // quantities by a common positive factor leaves the chosen integer change-of-basis matrices unchanged. We
  // normalize by a characteristic squared length so that the fixed absolute tolerance `epsilon` behaves as a
  // relative tolerance. Grosse-Kunstleve et al. (2004) take that length from the cell volume, V^(2/3), which is
  // the same for every basis of the lattice. The geometric mean (A B C)^(1/3) of the basis handed in is not: on a
  // skewed basis (long vectors that span a small volume, a reciprocal cell of the band path for one) it is far
  // larger than V^(2/3), and the reduced cell normalized by it shrinks to the size of epsilon, where every
  // comparison is a tie. V^2 is the determinant of the metric tensor.
  // The scale is only used for the comparisons; the metric quantities are restored to absolute units before
  // constructing the reduced cell, and the returned change-of-basis matrix is unaffected.
  // the determinant is a difference of terms of the size A B C: what is left of it below their rounding error (a
  // basis skewed beyond what the cell lengths and angles resolve) is replaced by that error, the largest V^2 the
  // basis can still have
  const double volumeSquared =
      std::max(A * B * C + 0.25 * (xi * eta * zeta - A * xi * xi - B * eta * eta - C * zeta * zeta),
               16.0 * std::numeric_limits<double>::epsilon() * A * B * C);
  double scale = std::cbrt(volumeSquared);
  if (!(scale > 0.0) || !isFiniteValue(scale))
  {
    scale = 1.0;
  }
  A /= scale;
  B /= scale;
  C /= scale;
  xi /= scale;
  eta /= scale;
  zeta /= scale;

  // The change-of-basis matrix is a product of integer matrices held in 32-bit integers: a reduction that does not
  // converge grows its entries without bound. Each factor below has entries in {-1, 0, 1}, so a product stays in
  // range as long as the entries of the matrix it multiplies are below a third of the largest integer.
  const auto entriesInRange = [](const SKTransformationMatrix& matrix)
  {
    const int limit = std::numeric_limits<int>::max() / 4;
    for (int entry : matrix.transformation.m)
    {
      if (entry > limit || entry < -limit) return false;
    }
    return true;
  };

  SKTransformationMatrix changeOfBasisMatrix = SKTransformationMatrix::identity;

algorithmStart:
{
  counter += 1;
  if (counter > 10000 || !entriesInRange(changeOfBasisMatrix))
  {
    return std::nullopt;
  }
  if (!(A > 0.0) || !(B > 0.0) || !(C > 0.0))
  {
    // a squared length that is not positive: the metric lost its meaning to rounding
    return std::nullopt;
  }

  // One tolerance for every comparison of a pass, and one below the smallest squared length. The fixed 1e-5 is a
  // relative tolerance on a cell of the shape of a cube only: on a plate or a needle the smallest of A, B and C,
  // divided by V^(2/3), is itself below it, and an entry that is +A or -A in full then "is zero" as well. A
  // tolerance per step did not mend that, it set the steps against each other: step 4 took an entry eta = +A
  // below 1e-5 for zero and left its sign, step 6 took it for +A and reduced it, and the two went round for ever;
  // and step 5, with a tolerance relative to B that had grown beyond A, found xi "equal to -B" at a distance at
  // which the steps before it had told it apart, and added to C what the next steps took away again. With the
  // one tolerance, an entry within it of -B (of -A) is negative for every step alike.
  const double tolerance = epsilon * std::min({1.0, A, B, C});
  const auto smaller = [tolerance](double x, double y) { return x < (y - tolerance); };
  const auto larger = [tolerance](double x, double y) { return y < (x - tolerance); };
  const auto equal = [tolerance](double x, double y) { return !((x < (y - tolerance)) || (y < (x - tolerance))); };
  // step 3 applies when the three are positive, or one is and none is zero
  const auto allPositiveOrOne = [&](double first, double second, double third)
  {
    std::size_t positive = 0;
    std::size_t zero = 0;
    for (const double value : {first, second, third})
    {
      if (smaller(0.0, value))
      {
        positive += 1;
      }
      else if (!smaller(value, 0.0))
      {
        zero += 1;
      }
    }
    return positive == 3 || (zero == 0 && positive == 1);
  };

  // step 1
  if (larger(A, B) ||
      (equal(A, B) && (larger(std::fabs(xi), std::fabs(eta)))))
  {
    SKTransformationMatrix matrixC = SKTransformationMatrix(int3(0, -1, 0), int3(-1, 0, 0), int3(0, 0, -1));
    // assert(matrixC.determinant() == 1);
    changeOfBasisMatrix = changeOfBasisMatrix * matrixC;

    // Swap x, y and ensures proper sign of determinant
    std::swap(A, B);
    std::swap(xi, eta);
  }

  // step 2
  if (larger(B, C) ||
      (equal(B, C) && (larger(std::fabs(eta), std::fabs(zeta)))))
  {
    SKTransformationMatrix matrixC = SKTransformationMatrix(int3(-1, 0, 0), int3(0, 0, -1), int3(0, -1, 0));
    // assert(matrixC.determinant() == 1);
    changeOfBasisMatrix = changeOfBasisMatrix * matrixC;

    // Swap y, z and ensures proper sign of determinant
    std::swap(B, C);
    std::swap(eta, zeta);

    goto algorithmStart;
  }

  // step 3
  if (allPositiveOrOne(xi, eta, zeta))
  {
    std::array<int, 3> f = {1, 1, 1};
    if (smaller(xi, 0.0))
    {
      f[0] = -1;
    }
    if (smaller(eta, 0.0))
    {
      f[1] = -1;
    }
    if (smaller(zeta, 0.0))
    {
      f[2] = -1;
    }
    SKTransformationMatrix matrixC = SKTransformationMatrix(int3(f[0], 0, 0), int3(0, f[1], 0), int3(0, 0, f[2]));
    // assert(matrixC.determinant() == 1);
    changeOfBasisMatrix = changeOfBasisMatrix * matrixC;

    // the metric of the basis with the flipped vectors (a congruence): xi = 2 b.c picks up the signs of b and c
    xi *= f[1] * f[2];
    eta *= f[0] * f[2];
    zeta *= f[0] * f[1];
  }
  else  // step 4:
  {
    std::size_t p = 0;
    std::array<int, 3> f = {1, 1, 1};
    if (larger(xi, 0.0))
    {
      f[0] = -1;
    }
    else if (!smaller(xi, 0.0))
    {
      p = 0;
    }
    if (larger(eta, 0.0))
    {
      f[1] = -1;
    }
    else if (!smaller(eta, 0.0))
    {
      p = 1;
    }
    if (larger(zeta, 0.0))
    {
      f[2] = -1;
    }
    else if (!smaller(zeta, 0.0))
    {
      p = 2;
    }
    if (f[0] * f[1] * f[2] < 0)
    {
      f[p] = -1;
    }
    SKTransformationMatrix matrixC = SKTransformationMatrix(int3(f[0], 0, 0), int3(0, f[1], 0), int3(0, 0, f[2]));
    // assert(matrixC.determinant() == 1);
    changeOfBasisMatrix = changeOfBasisMatrix * matrixC;

    // the metric of the basis with the flipped vectors (a congruence). Taking -|xi|, -|eta|, -|zeta| instead
    // turned an entry in (0, epsilon], one that counts as zero and whose vectors were not flipped, negative
    // without a change of basis behind it: the metric then no longer belonged to the matrix that is returned
    xi *= f[1] * f[2];
    eta *= f[0] * f[2];
    zeta *= f[0] * f[1];
  }

  // Steps 5, 6 and 7 take away (s = 1) or add (s = -1) one basis vector to another. The sign was sign(xi), of an
  // entry found equal to B or to -B within the absolute tolerance, and on a cell far from cubic the two do not
  // agree: with the smallest squared length below the tolerance (A / V^(2/3) <= 1e-5: a cell of 0.01 by 10 by 1000
  // Angstrom), a small positive eta is "equal to -A" and was reduced with s = +1, the step of the other case, and
  // the reduction went back and forth between two bases until it gave up. And where an entry had cancelled to
  // exactly zero, sign(0) = 0 left the change-of-basis matrix as it was while A was added to B or C all the same:
  // the metric no longer belonged to the matrix. Each case now has its own sign (Grosse-Kunstleve et al., 2004),
  // and "equal to B" is taken with the tolerance of the pass, which is below A, B and C, so that it implies the
  // sign of the entry.

  // step 5
  {
    int s = 0;
    if (xi > B + tolerance || (std::fabs(xi - B) <= tolerance && smaller(2.0 * eta, zeta)))
    {
      s = 1;
    }
    else if (xi < -B - tolerance || (std::fabs(xi + B) <= tolerance && smaller(zeta, 0.0)))
    {
      s = -1;
    }
    if (s != 0)
    {
      SKTransformationMatrix matrixC = SKTransformationMatrix(int3(1, 0, 0), int3(0, 1, 0), int3(0, -s, 1));
      // assert(matrixC.determinant() == 1);
      changeOfBasisMatrix = changeOfBasisMatrix * matrixC;

      C = B + C - xi * s;
      eta = eta - zeta * s;
      xi = xi - 2.0 * B * s;

      goto algorithmStart;
    }
  }

  // step 6
  {
    int s = 0;
    if (eta > A + tolerance || (std::fabs(eta - A) <= tolerance && smaller(2.0 * xi, zeta)))
    {
      s = 1;
    }
    else if (eta < -A - tolerance || (std::fabs(eta + A) <= tolerance && smaller(zeta, 0.0)))
    {
      s = -1;
    }
    if (s != 0)
    {
      SKTransformationMatrix matrixC = SKTransformationMatrix(int3(1, 0, 0), int3(0, 1, 0), int3(-s, 0, 1));
      // assert(matrixC.determinant() == 1);
      changeOfBasisMatrix = changeOfBasisMatrix * matrixC;

      C = A + C - eta * s;
      xi = xi - zeta * s;
      eta = eta - 2.0 * A * s;

      goto algorithmStart;
    }
  }

  // step7
  {
    int s = 0;
    if (zeta > A + tolerance || (std::fabs(zeta - A) <= tolerance && smaller(2.0 * xi, eta)))
    {
      s = 1;
    }
    else if (zeta < -A - tolerance || (std::fabs(zeta + A) <= tolerance && smaller(eta, 0.0)))
    {
      s = -1;
    }
    if (s != 0)
    {
      SKTransformationMatrix matrixC = SKTransformationMatrix(int3(1, 0, 0), int3(-s, 1, 0), int3(0, 0, 1));
      // assert(matrixC.determinant() == 1);
      changeOfBasisMatrix = changeOfBasisMatrix * matrixC;

      B = A + B - zeta * s;
      xi = xi - eta * s;
      zeta = zeta - 2.0 * A * s;

      goto algorithmStart;
    }
  }

  // step 8
  if (smaller(xi + eta + zeta + A + B, 0.0) ||
      (equal(xi + eta + zeta + A + B, 0.0) &&
       larger(2.0 * (A + eta) + zeta, 0.0)))
  {
    SKTransformationMatrix matrixC = SKTransformationMatrix(int3(1, 0, 0), int3(0, 1, 0), int3(1, 1, 1));
    // assert(matrixC.determinant() == 1);
    changeOfBasisMatrix = changeOfBasisMatrix * matrixC;

    C = A + B + C + xi + eta + zeta;
    xi = 2.0 * B + xi + zeta;
    eta = 2.0 * A + eta + zeta;

    goto algorithmStart;
  }
}

  // Restore absolute (squared-length) units. Angles are scale-invariant, but lengths must be rescaled.
  A *= scale;
  B *= scale;
  C *= scale;
  xi *= scale;
  eta *= scale;
  zeta *= scale;

  auto safeAcosDegrees = [](double cosine)
  { return std::acos(std::clamp(cosine, -1.0, 1.0)) * 180.0 / std::numbers::pi; };

  SKSymmetryCell cell = SKSymmetryCell(std::sqrt(A), std::sqrt(B), std::sqrt(C),
                                       safeAcosDegrees(xi / (2.0 * std::sqrt(B) * std::sqrt(C))),
                                       safeAcosDegrees(eta / (2.0 * std::sqrt(A) * std::sqrt(C))),
                                       safeAcosDegrees(zeta / (2.0 * std::sqrt(A) * std::sqrt(B))));

  return std::make_pair(cell, changeOfBasisMatrix);
}
