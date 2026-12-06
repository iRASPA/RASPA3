module;

module simulationbox;

import std;

import randomnumbers;
import double3x3;
import double3;
import int3;
import archive;
import units;
import stringutils;
import json;

SimulationBox::SimulationBox(double a, double b, double c) : type(Type::Rectangular)
{
  lengthA = a;
  lengthB = b;
  lengthC = c;
  angleAlpha = std::numbers::pi * 90.0 / 180.0;
  angleBeta = std::numbers::pi * 90.0 / 180.0;
  angleGamma = std::numbers::pi * 90.0 / 180.0;
  formCellMatrix();
}

SimulationBox::SimulationBox(double a, double b, double c, double alpha, double beta, double gamma)
    : lengthA(a), lengthB(b), lengthC(c), angleAlpha(alpha), angleBeta(beta), angleGamma(gamma), type(Type::Triclinic)
{
  // Rectangular only where the tilt of the cell matrix is negligible: the minimum image of a rectangular box reads its
  // diagonal alone. Within 1e-5 rad of a right angle (as it was) the tilt of a 30 A box is 3e-4 A, which that minimum
  // image left out; 1e-12 still takes a right angle given in degrees, an ulp or so off pi / 2.
  if (((std::fabs(angleAlpha - 0.5 * std::numbers::pi)) < 1e-12) &&
      ((std::fabs(angleBeta - 0.5 * std::numbers::pi)) < 1e-12) &&
      ((std::fabs(angleGamma - 0.5 * std::numbers::pi)) < 1e-12))
  {
    type = Type::Rectangular;
  }
  formCellMatrix();
}

SimulationBox::SimulationBox(double a, double b, double c, double alpha, double beta, double gamma, Type type)
    : lengthA(a), lengthB(b), lengthC(c), angleAlpha(alpha), angleBeta(beta), angleGamma(gamma), type(type)
{
  formCellMatrix();
}

SimulationBox::SimulationBox(double3x3 m) : type(Type::Triclinic)
{
  this->cell = m;
  this->inverseCell = m.inverse();
  this->volume = m.determinant();

  double3 column1 = cell[0];
  double3 column2 = cell[1];
  double3 column3 = cell[2];
  this->lengthA = column1.length();
  this->lengthB = column2.length();
  this->lengthC = column3.length();

  angleAlpha = std::acos(std::clamp(double3::dot(column2, column3) / (this->lengthB * this->lengthC), -1.0, 1.0));
  angleBeta = std::acos(std::clamp(double3::dot(column1, column3) / (this->lengthA * this->lengthC), -1.0, 1.0));
  angleGamma = std::acos(std::clamp(double3::dot(column1, column2) / (this->lengthA * this->lengthB), -1.0, 1.0));

  // The rectangular minimum image reads only the diagonal of the cell, so right angles are not enough: the cell
  // vectors have to lie along the positive axes. A rotated orthogonal cell (after a symmetric strain, or under a
  // flexible barostat) keeps right angles with non-zero off-diagonal elements, and is triclinic here.
  const bool rightAngles = std::fabs(angleAlpha - 0.5 * std::numbers::pi) < 1e-5 &&
                           std::fabs(angleBeta - 0.5 * std::numbers::pi) < 1e-5 &&
                           std::fabs(angleGamma - 0.5 * std::numbers::pi) < 1e-5;
  const bool alongTheAxes = cell.ax > 0.0 && cell.by > 0.0 && cell.cz > 0.0 && std::fabs(cell.ay) <= 1e-10 * cell.ax &&
                            std::fabs(cell.az) <= 1e-10 * cell.ax && std::fabs(cell.bx) <= 1e-10 * cell.by &&
                            std::fabs(cell.bz) <= 1e-10 * cell.by && std::fabs(cell.cx) <= 1e-10 * cell.cz &&
                            std::fabs(cell.cy) <= 1e-10 * cell.cz;
  if (rightAngles && alongTheAxes)
  {
    type = Type::Rectangular;
  }
}

SimulationBox::SimulationBox(double3x3 m, Type type) : type(type)
{
  this->cell = m;
  this->inverseCell = m.inverse();
  this->volume = m.determinant();

  double3 column1 = cell[0];
  double3 column2 = cell[1];
  double3 column3 = cell[2];
  this->lengthA = column1.length();
  this->lengthB = column2.length();
  this->lengthC = column3.length();

  angleAlpha = std::acos(std::clamp(double3::dot(column2, column3) / (this->lengthB * this->lengthC), -1.0, 1.0));
  angleBeta = std::acos(std::clamp(double3::dot(column1, column3) / (this->lengthA * this->lengthC), -1.0, 1.0));
  angleGamma = std::acos(std::clamp(double3::dot(column1, column2) / (this->lengthA * this->lengthB), -1.0, 1.0));
}

double3 SimulationBox::randomPosition(RandomNumber& random) const
{
  return cell * double3(random.uniform(), random.uniform(), random.uniform());
}

double3 SimulationBox::perpendicularWidths() const
{
  double3 c1 = double3::cross(cell[0], cell[1]);
  double3 c2 = double3::cross(cell[1], cell[2]);
  double3 c3 = double3::cross(cell[0], cell[2]);

  double v = std::fabs(cell[0].x * c2.x + cell[0].y * c2.y + cell[0].z * c2.z);

  // calculate cell perpendicular widths
  return double3(v / std::sqrt(double3::dot(c2, c2)), v / std::sqrt(double3::dot(c3, c3)),
                 v / std::sqrt(double3::dot(c1, c1)));
}

int3 SimulationBox::smallestNumberOfUnitCellsForMinimumImagesConvention(double cutOff) const
{
  double3 widths = perpendicularWidths();
  return int3(static_cast<std::int32_t>(std::ceil(2.0 * cutOff / widths.x)),
              static_cast<std::int32_t>(std::ceil(2.0 * cutOff / widths.y)),
              static_cast<std::int32_t>(std::ceil(2.0 * cutOff / widths.z)));
}

void SimulationBox::setBoxLengths(double3 lengths)
{
  // a rotated cell (see rotated()) keeps its orientation: its columns are scaled to the new lengths, as in
  // scaleLengths (rebuilt from the lengths and the angles, it snapped into the canonical orientation)
  const double3 current = this->lengths();
  if (rotated() && current.x > 0.0 && current.y > 0.0 && current.z > 0.0)
  {
    cell = double3x3((lengths.x / current.x) * cell[0], (lengths.y / current.y) * cell[1],
                     (lengths.z / current.z) * cell[2]);
    inverseCell = cell.inverse();
    volume = cell.determinant();
    lengthA = lengths.x;
    lengthB = lengths.y;
    lengthC = lengths.z;
    return;
  }
  lengthA = lengths.x;
  lengthB = lengths.y;
  lengthC = lengths.z;
  formCellMatrix();
}

void SimulationBox::setBoxAngles(double3 angles)
{
  angleAlpha = angles.x;
  angleBeta = angles.y;
  angleGamma = angles.z;
  // the minimum image of a rectangular box ignores the off-diagonal cell elements: the type follows the angles (to the
  // tolerance of the constructor from the lengths and the angles)
  const bool rightAngles = std::fabs(angleAlpha - 0.5 * std::numbers::pi) < 1e-12 &&
                           std::fabs(angleBeta - 0.5 * std::numbers::pi) < 1e-12 &&
                           std::fabs(angleGamma - 0.5 * std::numbers::pi) < 1e-12;
  type = rightAngles ? Type::Rectangular : Type::Triclinic;
  const double3 edgeLengths = this->lengths();
  lengthA = edgeLengths.x;
  lengthB = edgeLengths.y;
  lengthC = edgeLengths.z;
  formCellMatrix();
}

double3 SimulationBox::lengths() const { return double3(cell[0].length(), cell[1].length(), cell[2].length()); }

double3 SimulationBox::angles() const
{
  double3 column1 = cell[0];
  double3 column2 = cell[1];
  double3 column3 = cell[2];
  double length1 = column1.length();
  double length2 = column2.length();
  double length3 = column3.length();

  // (clamped as in the constructors: a rounding above one is the arccosine of nothing)
  return double3(std::acos(std::clamp(double3::dot(column2, column3) / (length2 * length3), -1.0, 1.0)),
                 std::acos(std::clamp(double3::dot(column1, column3) / (length1 * length3), -1.0, 1.0)),
                 std::acos(std::clamp(double3::dot(column1, column2) / (length1 * length2), -1.0, 1.0)));
}

std::string SimulationBox::printStatus() const
{
  std::ostringstream stream;

  std::print(stream, "Box:     {:9.5f} {:9.5f} {:9.5f}\n", cell.ax, cell.bx, cell.cx);
  std::print(stream, "         {:9.5f} {:9.5f} {:9.5f}\n", cell.ay, cell.by, cell.cy);
  std::print(stream, "         {:9.5f} {:9.5f} {:9.5f}\n", cell.az, cell.bz, cell.cz);
  std::print(stream, "Lengths: {:9.5f} {:9.5f} {:9.5f}\n", lengthA, lengthB, lengthC);
  double conv = 180.0 / std::numbers::pi;
  std::print(stream, "Angles:  {:9.5f} {:9.5f} {:9.5f}\n", conv * angleAlpha, conv * angleBeta, conv * angleGamma);
  if (type == Type::Rectangular)
    std::print(stream, "Rectangular boundary conditions\n");
  else
    std::print(stream, "Triclinic boundary conditions\n");

  double3 widths = perpendicularWidths();
  std::print(stream, "Perpendicular widths:  {:9.5f} {:9.5f} {:9.5f}\n\n", widths.x, widths.y, widths.z);

  return stream.str();
}

nlohmann::json SimulationBox::jsonStatus() const
{
  nlohmann::json box;
  box["box"] = cell;
  box["boxLengths"] = {lengthA, lengthB, lengthC};
  double conv = 180.0 / std::numbers::pi;
  box["boxAngles"] = {conv * angleAlpha, conv * angleBeta, conv * angleGamma};
  return box;
}

std::string SimulationBox::printStatus(const SimulationBox& average, [[maybe_unused]] const SimulationBox& error) const
{
  std::ostringstream stream;
  std::print(stream, "Box:     {:9.5f} {:9.5f} {:9.5f}  Average: {:9.5f} {:9.5f} {:9.5f}\n", cell.ax, cell.bx, cell.cx,
             average.cell.ax, average.cell.bx, average.cell.cx);
  std::print(stream, "         {:9.5f} {:9.5f} {:9.5f}           {:9.5f} {:9.5f} {:9.5f}\n", cell.ay, cell.by, cell.cy,
             average.cell.ay, average.cell.by, average.cell.cy);
  std::print(stream, "         {:9.5f} {:9.5f} {:9.5f}           {:9.5f} {:9.5f} {:9.5f}\n", cell.az, cell.bz, cell.cz,
             average.cell.az, average.cell.bz, average.cell.cz);
  std::print(stream, "Lengths: {:9.5f} {:9.5f} {:9.5f}  Average: {:9.5f} {:9.5f} {:9.5f}\n", lengthA, lengthB, lengthC,
             average.lengthA, average.lengthB, average.lengthC);

  double conv = 180.0 / std::numbers::pi;
  std::print(stream, "Angles:  {:9.5f} {:9.5f} {:9.5f}  Average: {:9.5f} {:9.5f} {:9.5f}\n", conv * angleAlpha,
             conv * angleBeta, conv * angleGamma, conv * average.angleAlpha, conv * average.angleBeta,
             conv * average.angleGamma);

  if (type == Type::Rectangular)
    std::print(stream, "Rectangular boundary conditions\n");
  else
    std::print(stream, "Triclinic boundary conditions\n");

  return stream.str();
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const SimulationBox& box)
{
  archive << box.versionNumber;

  archive << box.lengthA;
  archive << box.lengthB;
  archive << box.lengthC;
  archive << box.angleAlpha;
  archive << box.angleBeta;
  archive << box.angleGamma;
  archive << box.cell;
  archive << box.inverseCell;
  archive << box.volume;
  archive << box.type;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, SimulationBox& box)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > box.versionNumber)
  {
    const std::source_location& location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'SimulationBox' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> box.lengthA;
  archive >> box.lengthB;
  archive >> box.lengthC;
  archive >> box.angleAlpha;
  archive >> box.angleBeta;
  archive >> box.angleGamma;
  archive >> box.cell;
  archive >> box.inverseCell;
  archive >> box.volume;
  archive >> box.type;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("SimulationBox: Error in binary restart\n"));
  }
#endif

  return archive;
}
