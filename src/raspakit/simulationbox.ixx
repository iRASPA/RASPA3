module;

export module simulationbox;

import std;

import finite_value;

import archive;

import double3;
import int3;
import double3x3;
import randomnumbers;
import units;
import json;

#if defined(__GNUC__)
#define ALWAYS_INLINE __attribute__((__always_inline__))
#elif defined(_MSC_VER)
#define ALWAYS_INLINE __forceinline
#endif

/**
 * \brief Represents a simulation box used in simulations.
 *
 * The SimulationBox struct defines the dimensions and angles of the simulation box.
 * It supports different types, such as rectangular and triclinic, and contains
 * information about the cell matrix and its inverse, as well as the volume of the box.
 */
export struct SimulationBox
{
  /**
   * \brief Enumeration for the type of the simulation box.
   */
  enum class Type : int
  {
    Rectangular = 0,
    Triclinic = 1
  };

  /**
   * \brief Default constructor for the SimulationBox class.
   *
   * Initializes a SimulationBox with all lengths and angles set to zero,
   * and sets the cell matrices to zero matrices.
   */
  SimulationBox()
      : lengthA(0.0),
        lengthB(0.0),
        lengthC(0.0),
        angleAlpha(0.0),
        angleBeta(0.0),
        angleGamma(0.0),
        cell(double3x3(double3(0.0, 0.0, 0.0), double3(0.0, 0.0, 0.0), double3(0.0, 0.0, 0.0))),
        inverseCell(double3x3(double3(0.0, 0.0, 0.0), double3(0.0, 0.0, 0.0), double3(0.0, 0.0, 0.0))),
        volume(0.0) {};

  bool operator==(SimulationBox const&) const = default;

  /**
   * \brief Constructs a rectangular SimulationBox with given lengths.
   *
   * Initializes a rectangular SimulationBox with the specified lengths for the sides.
   * Sets the angles to 90 degrees and computes the cell matrices and volume.
   *
   * \param a Length of side A.
   * \param b Length of side B.
   * \param c Length of side C.
   */
  explicit SimulationBox(double a, double b, double c);

  /**
   * \brief Constructs a SimulationBox with given lengths and angles.
   *
   * Initializes a SimulationBox with the specified lengths for the sides and angles.
   * Computes the cell matrices and volume based on the provided dimensions.
   *
   * \param a Length of side A.
   * \param b Length of side B.
   * \param c Length of side C.
   * \param alpha Angle between sides B and C (in radians).
   * \param beta Angle between sides A and C (in radians).
   * \param gamma Angle between sides A and B (in radians).
   */
  explicit SimulationBox(double a, double b, double c, double alpha, double beta, double gamma);
  /**
   * \brief Constructs a SimulationBox with given lengths, angles, and type.
   *
   * Initializes a SimulationBox with the specified lengths, angles, and box type.
   * Computes the cell matrices and volume based on the provided dimensions.
   *
   * \param a Length of side A.
   * \param b Length of side B.
   * \param c Length of side C.
   * \param alpha Angle between sides B and C (in radians).
   * \param beta Angle between sides A and C (in radians).
   * \param gamma Angle between sides A and B (in radians).
   * \param type The type of the simulation box (Rectangular or Triclinic).
   */
  explicit SimulationBox(double a, double b, double c, double alpha, double beta, double gamma, Type type);

  /**
   * \brief Constructs a SimulationBox with a given cell matrix.
   *
   * Initializes a SimulationBox with the specified cell matrix.
   * Computes the lengths and angles from the cell matrix, as well as the inverse cell matrix and volume.
   *
   * \param m The cell matrix defining the box dimensions and angles.
   */
  explicit SimulationBox(double3x3 m);
  /**
   * \brief Constructs a SimulationBox with a given cell matrix and type.
   *
   * Initializes a SimulationBox with the specified cell matrix and box type.
   * Computes the lengths and angles from the cell matrix, as well as the inverse cell matrix and volume.
   *
   * \param m The cell matrix defining the box dimensions and angles.
   * \param type The type of the simulation box (Rectangular or Triclinic).
   */
  explicit SimulationBox(double3x3 m, Type type);

  /**
   * \brief Applies periodic boundary conditions to a displacement vector.
   *
   * Adjusts the displacement vector \p dr to account for periodic boundary conditions,
   * ensuring that it lies within the primary simulation cell.
   * For rectangular boxes, the method is optimized for performance.
   *
   * \param dr The displacement vector to be adjusted.
   * \return The adjusted displacement vector within the primary simulation cell.
   */
  ALWAYS_INLINE inline double3 applyPeriodicBoundaryConditions(const double3& dr) const
  {
    switch (type)
    {
      case SimulationBox::Type::Rectangular:
      {
        double3 s;
        s.x = dr.x - static_cast<double>(static_cast<std::make_signed_t<std::size_t>>(dr.x * inverseCell.ax +
                                                                                      ((dr.x >= 0.0) ? 0.5 : -0.5))) *
                         cell.ax;
        s.y = dr.y - static_cast<double>(static_cast<std::make_signed_t<std::size_t>>(dr.y * inverseCell.by +
                                                                                      ((dr.y >= 0.0) ? 0.5 : -0.5))) *
                         cell.by;
        s.z = dr.z - static_cast<double>(static_cast<std::make_signed_t<std::size_t>>(dr.z * inverseCell.cz +
                                                                                      ((dr.z >= 0.0) ? 0.5 : -0.5))) *
                         cell.cz;
        return s;
      }
      default:
      {
        double3 s = inverseCell * dr;
        s.x -= static_cast<double>(static_cast<std::make_signed_t<std::size_t>>(s.x + ((s.x >= 0.0) ? 0.5 : -0.5)));
        s.y -= static_cast<double>(static_cast<std::make_signed_t<std::size_t>>(s.y + ((s.y >= 0.0) ? 0.5 : -0.5)));
        s.z -= static_cast<double>(static_cast<std::make_signed_t<std::size_t>>(s.z + ((s.z >= 0.0) ? 0.5 : -0.5)));

        // compute value in variable first to avoid microsoft compiler bug
        double3 r = cell * s;
        return r;
      }
    }
  }

  /// The square of half the smallest perpendicular width of the cell: up to that length the image
  /// 'applyPeriodicBoundaryConditions' gives is the shortest one.
  double minimumImageRangeSquared() const
  {
    const double3 widths = perpendicularWidths();
    const double half = 0.5 * std::min({widths.x, widths.y, widths.z});
    return half * half;
  }

  /// The squared length of the shortest periodic image of 'dr'. Rounding the fractional coordinates
  /// (applyPeriodicBoundaryConditions) finds it only within half the smallest perpendicular width
  /// ('rangeSquared', from minimumImageRangeSquared): beyond that a skewed cell can hold a shorter image in a
  /// neighbouring cell (a hexagonal cell of 5 A has a range of 2.2 A, less than a contact radius), which the
  /// images around the rounded one give.
  /// An image n of the rounded one lies at least (|n_k| - 1/2) w_k away, with w_k the perpendicular width along
  /// axis k, so the images that can be shorter than the rounded one of length R are those with
  /// |n_k| <= floor(R / w_k + 1/2). In a reduced cell that is the shell of nearest neighbours; in a cell that is
  /// not reduced (a long skewed axis over a small width) it reaches further, and the nearest shell alone missed
  /// the shortest image there: a covalent bond or a blocked pocket across such a cell went unseen.
  double shortestImageDistanceSquared(const double3& dr, double rangeSquared) const
  {
    return shortestImage(dr, rangeSquared).length_squared();
  }

  /// With a zero threshold also return the actual shortest displacement for bond construction.
  double3 shortestImage(const double3& dr, double rangeSquared = 0.0) const
  {
    const double3 wrapped = applyPeriodicBoundaryConditions(dr);
    double3 best = wrapped;
    double shortest = double3::dot(wrapped, wrapped);
    if (type == SimulationBox::Type::Rectangular || shortest <= rangeSquared) return best;
    const double3 widths = perpendicularWidths();
    const double length = std::sqrt(shortest);
    const auto shells = [length](double width)
    {
      // (a cell without width has no shortest image to find; the nearest shell, as a cell that is reduced)
      const double count = std::floor(length / width + 0.5);
      // (read off the bits: under -ffast-math std::isfinite is true of everything, and the count of a cell without
      // width, infinite or not a number, went on to the clamp and the cast)
      return (width > 0.0 && isFiniteValue(count)) ? static_cast<int>(std::clamp(count, 1.0, 1.0e3)) : 1;
    };
    const int3 n(shells(widths.x), shells(widths.y), shells(widths.z));
    for (int i = -n.x; i <= n.x; ++i)
    {
      for (int j = -n.y; j <= n.y; ++j)
      {
        for (int k = -n.z; k <= n.z; ++k)
        {
          if (i == 0 && j == 0 && k == 0) continue;
          const double3 image =
              wrapped + cell * double3(static_cast<double>(i), static_cast<double>(j), static_cast<double>(k));
          const double squared = image.length_squared();
          if (squared < shortest)
          {
            shortest = squared;
            best = image;
          }
        }
      }
    }
    return best;
  }

  ALWAYS_INLINE inline double3 mapToBox(const double3& dr) const
  {
    double3 s = inverseCell * dr;
    s.x -= static_cast<double>(static_cast<std::make_signed_t<std::size_t>>(s.x + ((s.x >= 0.0) ? 0.5 : -0.5)));
    s.y -= static_cast<double>(static_cast<std::make_signed_t<std::size_t>>(s.y + ((s.y >= 0.0) ? 0.5 : -0.5)));
    s.z -= static_cast<double>(static_cast<std::make_signed_t<std::size_t>>(s.z + ((s.z >= 0.0) ? 0.5 : -0.5)));

    s.x -= std::rint(s.x);
    s.y -= std::rint(s.y);
    s.z -= std::rint(s.z);
    if (s.x < 0.0) s.x += 1.0;
    if (s.y < 0.0) s.y += 1.0;
    if (s.z < 0.0) s.z += 1.0;

    // compute value in variable first to avoid microsoft compiler bug
    double3 r = cell * s;
    return r;
  }

  /**
   * \brief Sets the lengths of the simulation box.
   *
   * Updates the lengths of the box and recalculates the cell matrix,
   * inverse cell matrix, and volume based on the new lengths.
   *
   * \param lengths A double3 containing the new lengths (lengthA, lengthB, lengthC).
   */
  void setBoxLengths(double3 lengths);
  /**
   * \brief Sets the angles of the simulation box.
   *
   * Updates the angles of the box and recalculates the cell matrix,
   * inverse cell matrix, and volume based on the new angles.
   * Angles are provided in radians.
   *
   * \param angles A double3 containing the new angles (angleAlpha, angleBeta, angleGamma).
   */
  void setBoxAngles(double3 angles);
  /**
   * \brief Retrieves the lengths of the simulation box.
   *
   * Returns the lengths of the sides of the simulation box.
   *
   * \return A double3 containing the lengths (lengthA, lengthB, lengthC).
   */
  double3 lengths() const;
  /**
   * \brief Retrieves the angles of the simulation box.
   *
   * Returns the angles between the sides of the simulation box.
   *
   * \return A double3 containing the angles (angleAlpha, angleBeta, angleGamma) in radians.
   */
  double3 angles() const;
  /**
   * \brief Generates a random position within the simulation box.
   *
   * Generates a random position within the simulation box using the provided random number generator.
   *
   * \param random A random number generator.
   * \return A double3 representing a random position within the box.
   */
  double3 randomPosition(RandomNumber& random) const;
  /**
   * \brief Calculates the perpendicular widths of the simulation box.
   *
   * Computes the perpendicular widths (shortest distances) along each axis of the box.
   *
   * \return A double3 containing the perpendicular widths along x, y, and z axes.
   */
  double3 perpendicularWidths() const;

  int3 smallestNumberOfUnitCellsForMinimumImagesConvention(double cutOff) const;

  /**
   * \brief Returns a string representation of the simulation box.
   *
   * Generates a string that includes the cell matrix, lengths, angles, and boundary conditions type.
   *
   * \return A string representing the simulation box.
   */
  std::string printStatus() const;
  /**
   * \brief Returns a string representation of the simulation box with averages and errors.
   *
   * Generates a string that includes the cell matrix, lengths, angles, and boundary conditions type,
   * along with average values and errors for comparison.
   *
   * \param average The average simulation box for comparison.
   * \param error The error simulation box for comparison.
   * \return A string representing the simulation box with averages and errors.
   */
  std::string printStatus(const SimulationBox& average, const SimulationBox& error) const;

  /**
   * \brief Returns a JSON representation of the simulation box.
   *
   * Generates a JSON object containing the cell matrix, lengths, and angles of the box.
   *
   * \return A JSON object representing the simulation box.
   */
  nlohmann::json jsonStatus() const;

  std::uint64_t versionNumber{1};
  double lengthA;
  double lengthB;
  double lengthC;
  double angleAlpha;
  double angleBeta;
  double angleGamma;
  double3x3 cell;
  double3x3 inverseCell;
  double volume;
  Type type{Type::Rectangular};

  inline SimulationBox& operator+=(const SimulationBox& b)
  {
    lengthA += b.lengthA;
    lengthB += b.lengthB;
    lengthC += b.lengthC;
    angleAlpha += b.angleAlpha;
    angleBeta += b.angleBeta;
    angleGamma += b.angleGamma;
    cell += b.cell;
    volume += b.volume;

    return *this;
  }

  /**
   * \brief Rebuilds 'cell', 'inverseCell' and 'volume' from the lengths and the angles.
   *
   * Right angles give exact zeros in the cell matrix ('double3x3::fromCellParameters'). Forming the matrix
   * with std::cos(pi/2) leaves off-diagonal elements of about 1e-15; a wrap through such a matrix
   * ('cell * fract(inverse * r)') then moves a coordinate by one ulp on every application, and the Monte
   * Carlo cell list, which stores one such wrap, later rejects the atom when a fresh wrap no longer
   * matches it. An exactly diagonal matrix also lets the cell lists take their orthorhombic paths.
   */
  void formCellMatrix()
  {
    cell = double3x3::fromCellParameters(lengthA, lengthB, lengthC, angleAlpha, angleBeta, angleGamma);
    if (lengthA != 0.0 && lengthB != 0.0 && lengthC != 0.0)
    {
      inverseCell = cell.inverse();
      volume = cell.determinant();
    }
    else
    {
      volume = 0.0;
    }
  }

  /// Whether 'cell' is rotated out of the orientation that 'formCellMatrix' builds from the lengths and the angles (a
  /// along x, b in the xy-plane): a cell taken as a matrix, after a symmetric-strain cell minimization or under a
  /// flexible barostat. The canonical cell also has a positive diagonal: a rotation by 180 degrees about x, y or z
  /// (diag(1, -1, -1), diag(-1, 1, -1), diag(-1, -1, 1)) keeps the upper elements zero and turns two diagonal elements
  /// negative, and was taken for no rotation.
  bool rotated() const
  {
    return cell.ay != 0.0 || cell.az != 0.0 || cell.bz != 0.0 || cell.ax < 0.0 || cell.by < 0.0 || cell.cz < 0.0;
  }

  /// Multiplies the lengths of a, b and c by 'factors': a rotated cell by scaling its columns, which keeps its
  /// orientation (rebuilt from the lengths and the angles it snapped into the canonical one, without the positions
  /// of the framework or the molecules turning along), every other cell through 'formCellMatrix'.
  void scaleLengths(double3 factors)
  {
    lengthA *= factors.x;
    lengthB *= factors.y;
    lengthC *= factors.z;
    if (rotated())
    {
      cell = double3x3(factors.x * cell[0], factors.y * cell[1], factors.z * cell[2]);
      inverseCell = cell.inverse();
      volume = cell.determinant();
      return;
    }
    formCellMatrix();
  }

  /**
   * \brief Scales the simulation box by a scalar factor.
   *
   * Multiplies the lengths of the box by the given scalar and recalculates
   * the cell matrix, inverse cell matrix, and volume.
   *
   * \param scale The scalar factor to scale the box by.
   */
  void scale(double factor) { scaleLengths(double3(factor, factor, factor)); }

  /**
   * \brief Scales the simulation box by integer factors along each axis.
   *
   * Multiplies the lengths of the box by the given integer factors along x, y, and z axes,
   * and recalculates the cell matrix, inverse cell matrix, and volume.
   *
   * \param scale An int3 containing the scaling factors along each axis.
   */
  void scale(int3 scale)
  {
    scaleLengths(double3(static_cast<double>(scale.x), static_cast<double>(scale.y), static_cast<double>(scale.z)));
  }

  /**
   * \brief Returns a new SimulationBox scaled by a scalar factor.
   *
   * Creates a new SimulationBox with lengths multiplied by the given scalar,
   * and recalculates the cell matrix, inverse cell matrix, and volume.
   *
   * \param scale The scalar factor to scale the box by.
   * \return A new scaled SimulationBox.
   */
  SimulationBox scaled(double scale)
  {
    SimulationBox v = *this;
    v.scaleLengths(double3(scale, scale, scale));
    return v;
  }

  /**
   * \brief Returns a new SimulationBox scaled by factors along each lattice vector length.
   *
   * Creates a new SimulationBox with lengths multiplied by the given factors along a, b, and c,
   * keeping the angles fixed, and recalculates the cell matrix, inverse cell matrix, and volume.
   *
   * \param scale Scaling factors for lengths a, b, and c.
   * \return A new scaled SimulationBox.
   */
  SimulationBox scaled(double3 scale) const
  {
    SimulationBox v = *this;
    v.scaleLengths(scale);
    return v;
  }

  /**
   * \brief Returns a new SimulationBox scaled by integer factors along each axis.
   *
   * Creates a new SimulationBox with lengths multiplied by the given integer factors,
   * and recalculates the cell matrix, inverse cell matrix, and volume.
   *
   * \param scale An int3 containing the scaling factors along each axis.
   * \return A new scaled SimulationBox.
   */
  SimulationBox scaled(int3 scale) const
  {
    SimulationBox v = *this;
    v.scaleLengths(double3(static_cast<double>(scale.x), static_cast<double>(scale.y), static_cast<double>(scale.z)));
    return v;
  }

  friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const SimulationBox& box);
  friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, SimulationBox& box);
  friend void to_json(nlohmann::json&, const SimulationBox&);
  friend void from_json(const nlohmann::json&, SimulationBox&);
};

export inline SimulationBox operator+(const SimulationBox& a, const SimulationBox& b)
{
  SimulationBox m;

  m.lengthA = a.lengthA + b.lengthA;
  m.lengthB = a.lengthB + b.lengthB;
  m.lengthC = a.lengthC + b.lengthC;
  m.angleAlpha = a.angleAlpha + b.angleAlpha;
  m.angleBeta = a.angleBeta + b.angleBeta;
  m.angleGamma = a.angleGamma + b.angleGamma;
  m.cell = a.cell + b.cell;
  m.volume = a.volume + b.volume;

  return m;
}

export inline SimulationBox operator-(const SimulationBox& a, const SimulationBox& b)
{
  SimulationBox m;

  m.lengthA = a.lengthA - b.lengthA;
  m.lengthB = a.lengthB - b.lengthB;
  m.lengthC = a.lengthC - b.lengthC;
  m.angleAlpha = a.angleAlpha - b.angleAlpha;
  m.angleBeta = a.angleBeta - b.angleBeta;
  m.angleGamma = a.angleGamma - b.angleGamma;
  m.cell = a.cell - b.cell;
  m.volume = a.volume - b.volume;

  return m;
}

export inline SimulationBox operator*(const SimulationBox& a, const SimulationBox& b)
{
  SimulationBox m;

  m.lengthA = a.lengthA * b.lengthA;
  m.lengthB = a.lengthB * b.lengthB;
  m.lengthC = a.lengthC * b.lengthC;
  m.angleAlpha = a.angleAlpha * b.angleAlpha;
  m.angleBeta = a.angleBeta * b.angleBeta;
  m.angleGamma = a.angleGamma * b.angleGamma;
  m.cell = double3x3::multiplyElementWise(a.cell, b.cell);
  m.volume = a.volume * b.volume;
  return m;
}

export inline SimulationBox operator*(const double& a, const SimulationBox& b)
{
  SimulationBox m;

  m.lengthA = a * b.lengthA;
  m.lengthB = a * b.lengthB;
  m.lengthC = a * b.lengthC;
  m.angleAlpha = a * b.angleAlpha;
  m.angleBeta = a * b.angleBeta;
  m.angleGamma = a * b.angleGamma;
  m.cell = a * b.cell;
  m.volume = a * b.volume;
  return m;
}

export inline SimulationBox operator/(const SimulationBox& a, const double& b)
{
  SimulationBox m;

  double temp = 1.0 / b;
  m.lengthA = a.lengthA * temp;
  m.lengthB = a.lengthB * temp;
  m.lengthC = a.lengthC * temp;
  m.angleAlpha = a.angleAlpha * temp;
  m.angleBeta = a.angleBeta * temp;
  m.angleGamma = a.angleGamma * temp;
  m.cell = a.cell * temp;
  m.volume = a.volume * temp;
  return m;
}

/**
 * \brief Computes the square root of each component of a SimulationBox.
 *
 * Returns a new SimulationBox where each component is the square root of the corresponding component of \p a.
 *
 * \param a The SimulationBox.
 * \return A new SimulationBox with square-rooted components.
 */
export inline SimulationBox sqrt(const SimulationBox& a)
{
  SimulationBox m;

  m.lengthA = std::sqrt(a.lengthA);
  m.lengthB = std::sqrt(a.lengthB);
  m.lengthC = std::sqrt(a.lengthC);
  m.angleAlpha = std::sqrt(a.angleAlpha);
  m.angleBeta = std::sqrt(a.angleBeta);
  m.angleGamma = std::sqrt(a.angleGamma);
  m.cell = sqrt(a.cell);
  m.volume = std::sqrt(a.volume);

  return m;
}

/**
 * \brief Computes the component-wise maximum of two SimulationBoxes.
 *
 * Returns a new SimulationBox where each component is the maximum of the corresponding components of \p a and \p b.
 *
 * \param a The first SimulationBox.
 * \param b The second SimulationBox.
 * \return A new SimulationBox with maximum components.
 */
export inline SimulationBox max(const SimulationBox& a, const SimulationBox& b)
{
  SimulationBox c = SimulationBox(std::max(a.lengthA, b.lengthA), std::max(a.lengthB, b.lengthB),
                                  std::max(a.lengthC, b.lengthC), std::max(a.angleAlpha, b.angleAlpha),
                                  std::max(a.angleBeta, b.angleBeta), std::max(a.angleGamma, b.angleGamma));

  if (a.type == SimulationBox::Type::Triclinic || b.type == SimulationBox::Type::Triclinic)
  {
    c.type = SimulationBox::Type::Triclinic;
  }

  return c;
}

export inline SimulationBox operator*(const double3x3& a, const SimulationBox& b) { return SimulationBox(a * b.cell); }

export void to_json(nlohmann::json& j, const SimulationBox& b)
{
  j = nlohmann::json{{"length-a", b.lengthA},
                     {"length-b", b.lengthB},
                     {"length-c", b.lengthC},
                     {"angle-alpha", b.angleAlpha * Units::RadiansToDegrees},
                     {"angle-beta", b.angleBeta * Units::RadiansToDegrees},
                     {"angle-gamma", b.angleGamma * Units::RadiansToDegrees}};
  // a rotated cell (see SimulationBox::rotated) is not the one its lengths and angles rebuild: its matrix, by columns
  if (b.rotated())
  {
    j["cell"] = {{b.cell.ax, b.cell.ay, b.cell.az}, {b.cell.bx, b.cell.by, b.cell.bz}, {b.cell.cx, b.cell.cy, b.cell.cz}};
  }
}

export void from_json(const nlohmann::json& j, SimulationBox& b)
{
  if (j.contains("cell"))
  {
    const auto column = [&](std::size_t i)
    { return double3(j["cell"][i][0].get<double>(), j["cell"][i][1].get<double>(), j["cell"][i][2].get<double>()); };
    b = SimulationBox(double3x3(column(0), column(1), column(2)));
    return;
  }
  j.at("length-a").get_to(b.lengthA);
  j.at("length-b").get_to(b.lengthB);
  j.at("length-c").get_to(b.lengthC);
  j.at("angle-alpha").get_to(b.angleAlpha);
  j.at("angle-beta").get_to(b.angleBeta);
  j.at("angle-gamma").get_to(b.angleGamma);
  b.angleAlpha *= Units::DegreesToRadians;
  b.angleBeta *= Units::DegreesToRadians;
  b.angleGamma *= Units::DegreesToRadians;

  // the type was not stored: rectangular when every angle is a right angle (as the cell-matrix constructor decides)
  // (to the tolerance of the constructor from the lengths and the angles)
  const bool rightAngles = std::fabs(b.angleAlpha - 0.5 * std::numbers::pi) < 1e-12 &&
                           std::fabs(b.angleBeta - 0.5 * std::numbers::pi) < 1e-12 &&
                           std::fabs(b.angleGamma - 0.5 * std::numbers::pi) < 1e-12;
  b.type = rightAngles ? SimulationBox::Type::Rectangular : SimulationBox::Type::Triclinic;
  b.formCellMatrix();
}
