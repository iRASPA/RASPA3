module;

module skcell;

import std;
import finite_value;

import int3;
import bool3;
import double3;
import float4;
import double3x3;
import skboundingbox;

namespace
{
// The number of replicas along each axis: none where the maximum is below the minimum. The setters take any pair,
// and the count as 'maximum - minimum + 1' was then zero or negative: a full cell without volume or turned inside
// out, with an inverse that is not a number, and a total, the product of the three, that was negative or, with two
// such axes, a positive number of replicas that are not there. 'setBox' and 'replicaFromIndex' took such a range
// for no replica already; the others do so now.
int3 replicaCounts(const int3& minimum, const int3& maximum)
{
  return int3(std::max(maximum.x - minimum.x + 1, 0), std::max(maximum.y - minimum.y + 1, 0),
              std::max(maximum.z - minimum.z + 1, 0));
}

// (a cell spans at least itself: an axis without replicas is that of the unit cell, as in 'setBox')
double3 cellMultiples(const int3& minimum, const int3& maximum)
{
  const int3 counts = replicaCounts(minimum, maximum);
  return double3(double(std::max(counts.x, 1)), double(std::max(counts.y, 1)), double(std::max(counts.z, 1)));
}

// exact 0 and 1 for right angles (see 'double3x3::cosCellAngle')
// The transformation that takes the canonical frame of double3x3::fromCellParameters (a along x, b in the xy-plane)
// to the frame the cell is actually in: the identity for a cell in the canonical frame (kept exactly, so that its
// zeros stay exact), otherwise the cell times the inverse of its canonical form. Axes rebuilt from new lattice
// parameters are carried over with it, so that a rotated cell keeps its orientation.
double3x3 orientation(const SKCell& cell)
{
  const double3x3 unitCell = cell.unitCell();
  // only a triangular cell with a positive diagonal is the canonical form: a triangular one with a negative diagonal
  // entry is rotated (by 180 degrees about an axis) or left-handed, and keeps that orientation through the product
  if (unitCell.ay == 0.0 && unitCell.az == 0.0 && unitCell.bz == 0.0 && unitCell.ax > 0.0 && unitCell.by > 0.0 &&
      unitCell.cz > 0.0)
  {
    return double3x3::identity();
  }
  return unitCell *
         double3x3::fromCellParameters(cell.a(), cell.b(), cell.c(), cell.alpha(), cell.beta(), cell.gamma()).inverse();
}
}  // namespace

SKCell::SKCell()
{
  double a = 20.0;
  double b = 20.0;
  double c = 20.0;
  double alpha = 90.0 * std::numbers::pi / 180.0;
  double beta = 90.0 * std::numbers::pi / 180.0;
  double gamma = 90.0 * std::numbers::pi / 180.0;

  _unitCell = double3x3::fromCellParameters(a, b, c, alpha, beta, gamma);

  _inverseUnitCell = _unitCell.inverse();
  _fullCell = _unitCell;

  int dx = _maximumReplica.x - _minimumReplica.x + 1;
  int dy = _maximumReplica.y - _minimumReplica.y + 1;
  int dz = _maximumReplica.z - _minimumReplica.z + 1;

  _fullCell.ax *= dx;
  _fullCell.bx *= dy;
  _fullCell.cx *= dz;
  _fullCell.ay *= dx;
  _fullCell.by *= dy;
  _fullCell.cy *= dz;
  _fullCell.az *= dx;
  _fullCell.bz *= dy;
  _fullCell.cz *= dz;

  _inverseFullCell = _fullCell.inverse();

  _boundingBox = enclosingBoundingBox();
}

SKCell::SKCell(double3 v1, double3 v2, double3 v3)
{
  _unitCell = double3x3(v1, v2, v3);
  _inverseUnitCell = _unitCell.inverse();

  _fullCell = _unitCell;
  _inverseFullCell = _fullCell.inverse();

  _boundingBox = enclosingBoundingBox();
}

SKCell::SKCell(double3x3 m)
{
  _unitCell = m;
  _inverseUnitCell = _unitCell.inverse();

  _fullCell = m;
  _inverseFullCell = _fullCell.inverse();

  _boundingBox = enclosingBoundingBox();
}

SKCell::SKCell(double a, double b, double c, double alpha, double beta, double gamma)
{
  // exact zeros for right angles (see 'double3x3::fromCellParameters')
  _unitCell = double3x3::fromCellParameters(a, b, c, alpha, beta, gamma);

  _inverseUnitCell = _unitCell.inverse();
  _fullCell = _unitCell;

  int dx = _maximumReplica.x - _minimumReplica.x + 1;
  int dy = _maximumReplica.y - _minimumReplica.y + 1;
  int dz = _maximumReplica.z - _minimumReplica.z + 1;

  _fullCell.ax *= dx;
  _fullCell.bx *= dy;
  _fullCell.cx *= dz;
  _fullCell.ay *= dx;
  _fullCell.by *= dy;
  _fullCell.cy *= dz;
  _fullCell.az *= dx;
  _fullCell.bz *= dy;
  _fullCell.cz *= dz;

  _inverseFullCell = _fullCell.inverse();

  _boundingBox = enclosingBoundingBox();
}

// An axis brought to a length. An axis of no length has no direction to keep, and takes the given one (the ratio
// of the lengths was a division by zero, and the cell not a number).
static double3 scaledAxis(const double3& axis, double length, const double3& fallback)
{
  const double current = axis.length();
  return current > 0.0 ? (length / current) * axis : length * fallback;
}

SKCell::SKCell(SKBoundingBox boundingBox)
{
  _minimumReplica = int3(0, 0, 0);
  _maximumReplica = int3(0, 0, 0);

  double3 v1 = double3(std::fabs(boundingBox.maximum().x - boundingBox.minimum().x), 0.0, 0.0);
  double3 v2 = double3(0.0, std::fabs(boundingBox.maximum().y - boundingBox.minimum().y), 0.0);
  double3 v3 = double3(0.0, 0.0, std::fabs(boundingBox.maximum().z - boundingBox.minimum().z));

  // a flat box, that of a planar molecule, is given a thickness: a cell without volume has no inverse
  constexpr double minimumThickness = 1.0e-6;
  v1.x = std::max(v1.x, minimumThickness);
  v2.y = std::max(v2.y, minimumThickness);
  v3.z = std::max(v3.z, minimumThickness);

  _unitCell = double3x3(v1, v2, v3);
  _inverseUnitCell = _unitCell.inverse();
  _fullCell = _unitCell;
  _inverseFullCell = _fullCell.inverse();
  _boundingBox = enclosingBoundingBox();
}

SKCell::SKCell(SKCell superCell, int3 minimumReplica, int3 maximumReplica)
{
  const double3 multiples = cellMultiples(minimumReplica, maximumReplica);
  double3 v1 = multiples.x * superCell._unitCell[0];
  double3 v2 = multiples.y * superCell._unitCell[1];
  double3 v3 = multiples.z * superCell._unitCell[2];
  _unitCell = double3x3(v1, v2, v3);
  _inverseUnitCell = _unitCell.inverse();
  _fullCell = _unitCell;
  _inverseFullCell = _fullCell.inverse();

  _minimumReplica = int3(0, 0, 0);
  _maximumReplica = int3(0, 0, 0);
  _boundingBox = enclosingBoundingBox();
}

std::shared_ptr<SKCell> SKCell::superCell() const
{
  const double3 multiples = cellMultiples(_minimumReplica, _maximumReplica);
  double3 v1 = multiples.x * _unitCell[0];
  double3 v2 = multiples.y * _unitCell[1];
  double3 v3 = multiples.z * _unitCell[2];
  return std::make_shared<SKCell>(v1, v2, v3);
}

void SKCell::setUnitCell(const double3x3& unitCell)
{
  _unitCell = unitCell;

  _inverseUnitCell = _unitCell.inverse();
  updateFullCell();
}

int3 SKCell::minimumReplicas() const { return _minimumReplica; }

void SKCell::setMinimumReplicas(const int3& minimumReplicas)
{
  _minimumReplica = minimumReplicas;
  updateFullCell();
}

int3 SKCell::maximumReplicas() const { return _maximumReplica; }

void SKCell::setMaximumReplicas(const int3& maximumReplicas)
{
  _maximumReplica = maximumReplicas;
  updateFullCell();
}

SKBoundingBox SKCell::enclosingBoundingBox()
{
  // (the far corner is that of the full cell: the minimum plus the number of cells along each axis, which is
  // 'maximum + 1' for a range that is not inverted)
  const double3 lower(double(_minimumReplica.x), double(_minimumReplica.y), double(_minimumReplica.z));
  const double3 upper = lower + cellMultiples(_minimumReplica, _maximumReplica);
  double3 c0 = _unitCell * double3(lower.x, lower.y, lower.z);
  double3 c1 = _unitCell * double3(upper.x, lower.y, lower.z);
  double3 c2 = _unitCell * double3(upper.x, upper.y, lower.z);
  double3 c3 = _unitCell * double3(lower.x, upper.y, lower.z);
  double3 c4 = _unitCell * double3(lower.x, lower.y, upper.z);
  double3 c5 = _unitCell * double3(upper.x, lower.y, upper.z);
  double3 c6 = _unitCell * double3(upper.x, upper.y, upper.z);
  double3 c7 = _unitCell * double3(lower.x, upper.y, upper.z);

  double listx[] = {c0.x, c1.x, c2.x, c3.x, c4.x, c5.x, c6.x, c7.x};
  double listy[] = {c0.y, c1.y, c2.y, c3.y, c4.y, c5.y, c6.y, c7.y};
  double listz[] = {c0.z, c1.z, c2.z, c3.z, c4.z, c5.z, c6.z, c7.z};
  double3 minimum = double3(*std::min_element(listx, listx + 8), *std::min_element(listy, listy + 8),
                            *std::min_element(listz, listz + 8));
  double3 maximum = double3(*std::max_element(listx, listx + 8), *std::max_element(listy, listy + 8),
                            *std::max_element(listz, listz + 8));

  return SKBoundingBox(minimum, maximum);
}

std::array<double3, 8> SKCell::corners()
{
  std::array<double3, 8> temp = {{double3(0.0, 0.0, 0.0), double3(1.0, 0.0, 0.0), double3(1.0, 1.0, 0.0),
                                  double3(0.0, 1.0, 0.0), double3(0.0, 0.0, 1.0), double3(1.0, 0.0, 1.0),
                                  double3(1.0, 1.0, 1.0), double3(0.0, 1.0, 1.0)}};
  return temp;
}

int3 SKCell::replicaFromIndex(int index)
{
  int dx = _maximumReplica.x - _minimumReplica.x + 1;
  int dy = _maximumReplica.y - _minimumReplica.y + 1;
  int dz = _maximumReplica.z - _minimumReplica.z + 1;
  int n = dx * dy * dz;

  // no replicas (a maximum below a minimum) is a division by zero, and a negative index a negative remainder
  if (dx <= 0 || dy <= 0 || dz <= 0) return _minimumReplica;
  const int wrapped = ((index % n) + n) % n;

  // the order of renderTranslationVectors: x fastest, z slowest (it used to be decoded the other way round)
  int k1 = wrapped % dx + _minimumReplica.x;
  int k2 = (wrapped / dx) % dy + _minimumReplica.y;
  int k3 = (wrapped / (dx * dy)) + _minimumReplica.z;

  return int3(k1, k2, k3);
}

double3x3 SKCell::box() const { return _fullCell; }
void SKCell::setBox(const double3x3& fullCell)
{
  _fullCell = fullCell;
  _inverseFullCell = _fullCell.inverse();

  int dx = _maximumReplica.x - _minimumReplica.x + 1;
  int dy = _maximumReplica.y - _minimumReplica.y + 1;
  int dz = _maximumReplica.z - _minimumReplica.z + 1;
  // a maximum below a minimum is no replica to divide over
  dx = std::max(dx, 1);
  dy = std::max(dy, 1);
  dz = std::max(dz, 1);

  // the unit cell is the box divided over the replicas
  _unitCell = fullCell;
  _unitCell.ax /= double(dx);
  _unitCell.bx /= double(dy);
  _unitCell.cx /= double(dz);
  _unitCell.ay /= double(dx);
  _unitCell.by /= double(dy);
  _unitCell.cy /= double(dz);
  _unitCell.az /= double(dx);
  _unitCell.bz /= double(dy);
  _unitCell.cz /= double(dz);

  _inverseUnitCell = _unitCell.inverse();
  _boundingBox = enclosingBoundingBox();
}

int SKCell::totalNumberOfReplicas() const
{
  const int3 counts = replicaCounts(_minimumReplica, _maximumReplica);
  return counts.x * counts.y * counts.z;
}

int SKCell::minimumReplicaX() const { return _minimumReplica.x; }

void SKCell::setMinimumReplicaX(const int newValue)
{
  _minimumReplica.x = newValue;
  updateFullCell();
}

int SKCell::maximumReplicaX() const { return _maximumReplica.x; }

void SKCell::setMaximumReplicaX(const int newValue)
{
  _maximumReplica.x = newValue;
  updateFullCell();
}

int SKCell::minimumReplicaY() const { return _minimumReplica.y; }

void SKCell::setMinimumReplicaY(const int newValue)
{
  _minimumReplica.y = newValue;
  updateFullCell();
}

int SKCell::maximumReplicaY() const { return _maximumReplica.y; }

void SKCell::setMaximumReplicaY(const int newValue)
{
  _maximumReplica.y = newValue;
  updateFullCell();
}

int SKCell::minimumReplicaZ() const { return _minimumReplica.z; }

void SKCell::setMinimumReplicaZ(const int newValue)
{
  _minimumReplica.z = newValue;
  updateFullCell();
}

int SKCell::maximumReplicaZ() const { return _maximumReplica.z; }

void SKCell::setMaximumReplicaZ(const int newValue)
{
  _maximumReplica.z = newValue;
  updateFullCell();
}

int3 SKCell::numberOfReplicas() { return replicaCounts(_minimumReplica, _maximumReplica); }

double SKCell::a() const { return _unitCell[0].length(); }

// The full cell is the unit cell scaled by the replica counts, and the bounding box encloses it; every change of
// the unit cell or the replicas has to carry both along (the a/b/c and alpha/beta/gamma setters failed to do so for
// the full cell, and no setter did for the bounding box).
void SKCell::updateFullCell()
{
  const double3 multiples = cellMultiples(_minimumReplica, _maximumReplica);
  _fullCell = double3x3(multiples.x * _unitCell[0], multiples.y * _unitCell[1], multiples.z * _unitCell[2]);
  _inverseFullCell = _fullCell.inverse();
  _boundingBox = enclosingBoundingBox();
}

void SKCell::a(const double& newValue)
{
  _unitCell = double3x3(scaledAxis(_unitCell[0], newValue, double3(1.0, 0.0, 0.0)), _unitCell[1], _unitCell[2]);
  _inverseUnitCell = _unitCell.inverse();
  updateFullCell();
}

void SKCell::setLengthA(double value)
{
  _unitCell = double3x3(scaledAxis(_unitCell[0], value, double3(1.0, 0.0, 0.0)), _unitCell[1], _unitCell[2]);
  _inverseUnitCell = _unitCell.inverse();

  updateFullCell();
}

double SKCell::b() const { return _unitCell[1].length(); }
void SKCell::b(const double& newValue)
{
  _unitCell = double3x3(_unitCell[0], scaledAxis(_unitCell[1], newValue, double3(0.0, 1.0, 0.0)), _unitCell[2]);
  _inverseUnitCell = _unitCell.inverse();
  updateFullCell();
}

void SKCell::setLengthB(double value)
{
  _unitCell = double3x3(_unitCell[0], scaledAxis(_unitCell[1], value, double3(0.0, 1.0, 0.0)), _unitCell[2]);
  _inverseUnitCell = _unitCell.inverse();

  updateFullCell();
}

double SKCell::c() const { return _unitCell[2].length(); }

void SKCell::setLengthC(double value)
{
  _unitCell = double3x3(_unitCell[0], _unitCell[1], scaledAxis(_unitCell[2], value, double3(0.0, 0.0, 1.0)));
  _inverseUnitCell = _unitCell.inverse();

  updateFullCell();
}

void SKCell::c(const double& newValue)
{
  _unitCell = double3x3(_unitCell[0], _unitCell[1], scaledAxis(_unitCell[2], newValue, double3(0.0, 0.0, 1.0)));
  _inverseUnitCell = _unitCell.inverse();
  updateFullCell();
}
double SKCell::alpha() const
{
  double3 column2 = _unitCell[1];
  double3 column3 = _unitCell[2];
  double length2 = column2.length();
  double length3 = column3.length();

  // clamped: round-off puts the cosine of (nearly) collinear axes a little beyond +-1, where acos gives NaN
  return std::acos(std::clamp(double3::dot(column2, column3) / (length2 * length3), -1.0, 1.0));
}
void SKCell::alpha(const double& newValue) { setAlphaAngle(newValue); }

void SKCell::setAlphaAngle(double value)
{
  // all three axes from the lattice parameters, carried into the frame the cell is in: the setter used to put
  // the new c (and b) axis in the canonical frame while leaving the a axis where it was, which bent the angles
  // of a rotated cell
  _unitCell = orientation(*this) * double3x3::fromCellParameters(a(), b(), c(), value, beta(), gamma());
  _inverseUnitCell = _unitCell.inverse();
  updateFullCell();
}

double SKCell::beta() const
{
  double3 column1 = _unitCell[0];
  double3 column3 = _unitCell[2];
  double length1 = column1.length();
  double length3 = column3.length();

  // clamped: round-off puts the cosine of (nearly) collinear axes a little beyond +-1, where acos gives NaN
  return std::acos(std::clamp(double3::dot(column1, column3) / (length1 * length3), -1.0, 1.0));
}

void SKCell::setBetaAngle(double value)
{
  // see setAlphaAngle
  _unitCell = orientation(*this) * double3x3::fromCellParameters(a(), b(), c(), alpha(), value, gamma());
  _inverseUnitCell = _unitCell.inverse();
  updateFullCell();
}

void SKCell::beta(const double& newValue) { setBetaAngle(newValue); }
double SKCell::gamma() const
{
  double3 column1 = _unitCell[0];
  double3 column2 = _unitCell[1];
  double length1 = column1.length();
  double length2 = column2.length();

  // clamped: round-off puts the cosine of (nearly) collinear axes a little beyond +-1, where acos gives NaN
  return std::acos(std::clamp(double3::dot(column1, column2) / (length1 * length2), -1.0, 1.0));
}

void SKCell::setGammaAngle(double value)
{
  // see setAlphaAngle
  _unitCell = orientation(*this) * double3x3::fromCellParameters(a(), b(), c(), alpha(), beta(), value);
  _inverseUnitCell = _unitCell.inverse();
  updateFullCell();
}

void SKCell::gamma(const double& newValue) { setGammaAngle(newValue); }

bool SKCell::orthorhombic() const
{
  return (std::fabs(alpha() - std::numbers::pi / 2.0) < 0.001) &&
         (std::fabs(beta() - std::numbers::pi / 2.0) < 0.001) && (std::fabs(gamma() - std::numbers::pi / 2.0) < 0.001);
}

double SKCell::volume() const
{
  double3 column1 = _unitCell[0];
  double3 column2 = _unitCell[1];
  double3 column3 = _unitCell[2];

  double3 v2 = double3::cross(column2, column3);

  // the triple product is signed: a left-handed cell has a negative determinant but the same volume
  return std::fabs(double3::dot(column1, v2));
}

double3 SKCell::perpendicularWidths() const
{
  double3 column1 = _unitCell[0];
  double3 column2 = _unitCell[1];
  double3 column3 = _unitCell[2];

  double3 v1 = double3::cross(column1, column2);
  double3 v2 = double3::cross(column2, column3);
  double3 v3 = double3::cross(column3, column1);

  // the widths are distances between opposite faces, so the signed triple product of a left-handed cell is not
  // taken as it is (the widths came out negative)
  double volume = std::fabs(double3::dot(column1, v2));

  return double3(volume / v2.length(), volume / v3.length(), volume / v1.length());
}

double3 SKCell::applyFullCellBoundaryCondition(double3 dr)
{
  // convert from xyz to abc
  double3 s = _inverseFullCell * dr;

  // apply boundary condition
  s.x -= std::rint(s.x);
  s.y -= std::rint(s.y);
  s.z -= std::rint(s.z);

  // convert from abc to xyz and return value
  return _fullCell * s;
}

double3 SKCell::applyUnitCellBoundaryCondition(double3 dr)
{
  // convert from xyz to abc
  double3 s = _inverseUnitCell * dr;

  // apply boundary condition
  s.x -= std::rint(s.x);
  s.y -= std::rint(s.y);
  s.z -= std::rint(s.z);

  // convert from abc to xyz and return value
  return _unitCell * s;
}

int3 SKCell::numberOfReplicas(double cutoff)
{
  double3 column1 = _unitCell[0];
  double3 column2 = _unitCell[1];
  double3 column3 = _unitCell[2];

  double3 v1 = double3::cross(column1, column2);
  double3 v2 = double3::cross(column2, column3);
  double3 v3 = double3::cross(column3, column1);

  // as in perpendicularWidths: a left-handed cell gave negative widths and so zero or negative replica counts
  double volume = std::fabs(double3::dot(column1, v2));

  double3 perpendicularWith = double3(volume / v2.length(), volume / v3.length(), volume / v1.length());

  // (as SimulationBox::smallestNumberOfUnitCellsForMinimumImagesConvention: a width added to in the denominator gave
  // one replica too few to a cell just narrower than a multiple of twice the cut-off)
  //
  // At least the cell itself along every axis, as UnitCell::smallestNumberOfUnitCellsForMinimumImagesConvention has
  // it: a cut-off of nought came out as no replica, and one below nought as a negative number of them. The number
  // is held to what an int counts before it is converted. Where it is no number at all (a cell without a width
  // along the axis, 0 / 0 for a cut-off of nought and an infinity for any other, or a cut-off that is not finite)
  // the conversion is anything at all: no number of replicas does for such a cell, and it is left at the cell
  // itself, as an axis without replicas is elsewhere in this class. (It is read off its bits: a comparison with a
  // NaN is whatever the optimiser makes of it under -ffast-math.)
  const auto replicasAlong = [cutoff](double width)
  {
    const double count = std::ceil(2.0 * cutoff / width);
    if (!isFiniteValue(count)) return 1;
    return static_cast<int>(std::clamp(count, 1.0, static_cast<double>(std::numeric_limits<int>::max())));
  };
  int3 replicas =
      int3(replicasAlong(perpendicularWith.x), replicasAlong(perpendicularWith.y), replicasAlong(perpendicularWith.z));

  return replicas;
}

std::vector<float4> SKCell::renderTranslationVectors()
{
  std::vector<float4> vectors{};

  for (int k3 = _minimumReplica.z; k3 <= _maximumReplica.z; k3++)
  {
    for (int k2 = _minimumReplica.y; k2 <= _maximumReplica.y; k2++)
    {
      for (int k1 = _minimumReplica.x; k1 <= _maximumReplica.x; k1++)
      {
        vectors.push_back(float4{float(k1), float(k2), float(k3), 0.0f});
      }
    }
  }

  return vectors;
}
