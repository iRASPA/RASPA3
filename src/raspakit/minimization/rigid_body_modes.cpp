module;

module minimization_rigid_body_modes;

import std;

import double3;
import atom;
import molecule;
import component;
import system;
import minimization_dof_layout;

std::vector<std::vector<double>> rigidBodyModes(const System& system, const MinimizationDofLayout& layout)
{
  // the points that move (free atoms and centers of mass of rigid bodies), each with its first degree of freedom
  struct Point
  {
    std::size_t dof;
    double3 position;
    bool oriented;
  };
  std::vector<Point> points;
  std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  for (std::size_t m = 0; m < system.moleculeData.size(); ++m)
  {
    const Molecule& molecule = system.moleculeData[m];
    for (std::size_t atom = 0; atom < molecule.numberOfAtoms; ++atom)
    {
      if (const auto dof = layout.flexibleAtomDof(m, atom, MinimizationDofAxis::X))
      {
        points.push_back({*dof, atoms[molecule.atomIndex + atom].position, false});
      }
    }
  }
  for (const RigidBodyDofInfo& body : layout.rigidBodies())
  {
    if (body.isFramework) continue;
    const Molecule& molecule = system.moleculeData[body.moleculeIndex];
    const double3 center =
        body.wholeMolecule
            ? molecule.centerOfMassPosition
            : system.components[molecule.componentId]
                  .deriveFragmentState(body.groupIndex, atoms.subspan(molecule.atomIndex, molecule.numberOfAtoms))
                  .centerOfMassPosition;
    points.push_back({body.base, center, true});
  }
  if (points.empty()) return {};

  double3 origin{};
  for (const Point& point : points) origin += point.position;
  origin = origin / static_cast<double>(points.size());

  std::vector<std::vector<double>> modes;
  const std::array<double3, 3> axes = {double3(1.0, 0.0, 0.0), double3(0.0, 1.0, 0.0), double3(0.0, 0.0, 1.0)};
  for (const bool rotation : {false, true})
  {
    for (const double3& axis : axes)
    {
      std::vector<double> mode(layout.numDofs(), 0.0);
      for (const Point& point : points)
      {
        const double3 shift = rotation ? double3::cross(axis, point.position - origin) : axis;
        for (std::size_t k = 0; k < 3; ++k)
        {
          mode[point.dof + k] = (&shift.x)[k];
          // (the orientation is displaced by a rotation vector in the frame of the laboratory)
          if (rotation && point.oriented) mode[point.dof + 3 + k] = (&axis.x)[k];
        }
      }
      const auto norm = [&mode] { return std::sqrt(std::inner_product(mode.begin(), mode.end(), mode.begin(), 0.0)); };
      const double original = norm();
      // (twice: once leaves a rounding error when the modes are nearly parallel)
      for (std::size_t pass = 0; pass < 2; ++pass)
      {
        for (const std::vector<double>& other : modes)
        {
          const double overlap = std::inner_product(mode.begin(), mode.end(), other.begin(), 0.0);
          for (std::size_t i = 0; i < mode.size(); ++i) mode[i] -= overlap * other[i];
        }
      }
      // the rotation of atoms on a line about that line, or of a single atom, moves nothing
      const double remaining = norm();
      if (remaining <= 1.0e-6 * std::max(1.0, original)) continue;
      for (double& value : mode) value /= remaining;
      modes.push_back(std::move(mode));
    }
  }
  return modes;
}

void projectOutModes(std::span<double> hessian, std::span<const std::vector<double>> modes)
{
  for (const std::vector<double>& mode : modes)
  {
    const std::size_t n = mode.size();
    if (hessian.size() != n * n)
    {
      throw std::invalid_argument("projectOutModes: Hessian and mode extents do not match");
    }
    // the modes are orthonormal, so that P H P follows from one mode after the other:
    // H - v (v^T H) - (H v) v^T + (v^T H v) v v^T
    std::vector<double> left(n, 0.0), right(n, 0.0);
    for (std::size_t row = 0; row < n; ++row)
    {
      for (std::size_t column = 0; column < n; ++column)
      {
        left[column] += mode[row] * hessian[row * n + column];
        right[row] += hessian[row * n + column] * mode[column];
      }
    }
    const double curvature = std::inner_product(mode.begin(), mode.end(), right.begin(), 0.0);
    for (std::size_t row = 0; row < n; ++row)
    {
      for (std::size_t column = 0; column < n; ++column)
      {
        hessian[row * n + column] +=
            curvature * mode[row] * mode[column] - mode[row] * left[column] - right[row] * mode[column];
      }
    }
  }
}
