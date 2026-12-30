module;

module blocking_pockets;

import std;

import finite_value;
import stringutils;
import double3;
import double4;
import atom;
import forcefield;
import vdwparameters;
import framework;
import structure_input;

import unit_cell;
import voronoi_blocking_spheres;

namespace BlockingPockets
{

namespace
{
// A blocking sphere needs a centre that is somewhere and a radius that is a length. The radius is squared where
// the spheres are tested, so that a negative one blocked as its absolute value did, and a value that is not
// finite made a sphere that blocks everything or nothing; both were taken as they came.
// A pair that is zero at every distance: no van der Waals form at all, a Lennard-Jones pair of a sigma of nought
// (whatever its epsilon) or A / r^12 - B / r^6 with neither term. It is told by the parameters as they were given
// and not by the size derived from them, which is nought as well for forms that do interact and have no distance
// at which they cross zero. The rule is that of the pore-size distribution ('BanVlugtPoreSizeDistribution::run').
bool hasNoVanDerWaalsInteraction(const VDWParameters &self)
{
  return self.type == VDWParameters::Type::None ||
         (VDWParameters::isLennardJonesForm(self.type) && self.parameters.y == 0.0) ||
         (self.type == VDWParameters::Type::Potential12_6 && self.parameters.x == 0.0 && self.parameters.y == 0.0);
}

void requireSphere(const double4 &sphere, const std::string &where)
{
  if (!isFiniteValue(sphere.x) || !isFiniteValue(sphere.y) || !isFiniteValue(sphere.z))
  {
    throw std::runtime_error(
        std::format("[Blocking pockets]: {}: the fractional position of a sphere must be finite\n", where));
  }
  if (!isFiniteValue(sphere.w) || !(sphere.w >= 0.0))
  {
    throw std::runtime_error(std::format(
        "[Blocking pockets]: {}: the radius of a sphere must be finite and not negative, got {}\n", where,
        sphere.w));
  }
}
}  // namespace

Specification parse(const nlohmann::basic_json<nlohmann::raspa_map> &item)
{
  if (item.is_string())
  {
    const std::string value = item.get<std::string>();
    if (caseInSensStringCompare(value, "auto"))
    {
      return Specification{.pockets = {}, .automatic = true};
    }
    return Specification{.pockets = readBlockingPocketFile(value), .automatic = false};
  }

  // A list is the only other form. An object was walked through value by value as if it were one, and a number,
  // a boolean or null has no items, so that it gave no spheres and no error.
  if (!item.is_array())
  {
    throw std::runtime_error(
        std::format("[Blocking pockets]: 'BlockingPockets' must be a list of spheres (each the fractional "
                    "positions s_x, s_y, s_z and a radius in Angstrom), or the string 'auto', or the name of a "
                    "'.block' file; got {}\n",
                    item.dump()));
  }

  Specification specification{};
  for (const auto &[_, sphere] : item.items())
  {
    if (!sphere.is_array() || sphere.size() != 4 ||
        !std::all_of(sphere.begin(), sphere.end(), [](const auto &value) { return value.is_number(); }))
    {
      throw std::runtime_error(
          std::format("[Blocking pockets]: item {} must be an array with four elements, the fractional positions "
                      "s_x, s_y, s_z and a radius in Angstrom; 'BlockingPockets' as a whole must be a list of "
                      "those, or the string 'auto', or the name of a '.block' file\n",
                      sphere.dump()));
    }

    const std::vector<double> data = sphere.get<std::vector<double>>();
    const double4 pocket(data[0], data[1], data[2], data[3]);
    requireSphere(pocket, std::format("item {}", sphere.dump()));
    specification.pockets.push_back(pocket);
  }

  return specification;
}

std::vector<double4> readBlockingPocketFile(const std::string &fileName)
{
  std::istringstream stream{readFileContent(fileName, ".block")};

  std::size_t numberOfSpheres{};
  if (!(stream >> numberOfSpheres))
  {
    throw std::runtime_error(std::format(
        "[Blocking pockets]: file '{}' does not start with the number of spheres in it\n", fileName));
  }

  std::vector<double4> pockets;
  pockets.reserve(numberOfSpheres);
  for (std::size_t i = 0; i != numberOfSpheres; ++i)
  {
    double3 center{};
    double radius{};
    if (!(stream >> center.x >> center.y >> center.z >> radius))
    {
      throw std::runtime_error(
          std::format("[Blocking pockets]: file '{}' says it holds {} spheres but only {} could be read; each "
                      "sphere is a line of the fractional positions s_x, s_y, s_z and a radius in Angstrom\n",
                      fileName, numberOfSpheres, i));
    }
    const double4 pocket(center.x, center.y, center.z, radius);
    requireSphere(pocket, std::format("file '{}', sphere {}", fileName, i));
    pockets.push_back(pocket);
  }

  return pockets;
}

std::vector<double4> compute(const Framework &framework, const ForceField &forceField)
{
  const UnitCell unitCell = StructureInput::makeUnitCell(framework.simulationBox);

  // The atoms that the probe is kept away from are those with a van der Waals size. A site without a van der
  // Waals interaction (a site that carries a charge only, a dummy site) was kept as a sphere of radius zero, which
  // the analysis widens by the radius of the probe like any other: the helium was kept 1.32 Angstrom away from a
  // point that it does not feel, which narrows a window that such a site sits in and can close a cavity that is
  // open. Such sites are left out. An atom that does interact and has no size (a Buckingham or Morse pair, which
  // has no distance at which it crosses zero) was the same point of radius zero wherever one other atom had a
  // size; the room around an atom of unknown size is not known, so that is refused.
  const std::vector<double3> allFractionalPositions = framework.fractionalAtomPositionsUnitCell();
  std::vector<double3> fractionalPositions;
  std::vector<double> radii;
  fractionalPositions.reserve(framework.unitCellAtoms.size());
  radii.reserve(framework.unitCellAtoms.size());
  for (std::size_t i = 0; i != framework.unitCellAtoms.size(); ++i)
  {
    const std::size_t type = static_cast<std::size_t>(framework.unitCellAtoms[i].type);
    const VDWParameters &self = forceField(type, type);
    if (hasNoVanDerWaalsInteraction(self)) continue;
    const double size = self.sizeParameter();
    if (!isFiniteValue(size) || !(size > 0.0))
    {
      throw std::runtime_error(std::format(
          "[Blocking pockets]: atom {} of framework '{}' (pseudo-atom '{}') has a van der Waals interaction "
          "without a size: its form has no distance at which it crosses zero, or its size parameter is not "
          "positive. The pockets are found between hard atoms of half their Lennard-Jones size; list the blocking "
          "pockets instead of asking for 'auto'\n",
          i, framework.name, type < forceField.pseudoAtoms.size() ? forceField.pseudoAtoms[type].name : "?"));
    }
    fractionalPositions.push_back(allFractionalPositions[i]);
    radii.push_back(0.5 * size);
  }

  // A framework of points has no pocket in it, and reporting none would be read as a framework with none.
  // The force fields this happens with are not broken: giving a framework atom no size of its own and naming
  // every framework-guest pair outright is how several of the zeolite models are written, and they simulate
  // correctly. It is only the geometry that cannot be taken from them, and only sizes it is missing, so what
  // is wanted is the sentence that says which.
  if (radii.empty())
  {
    throw std::runtime_error(std::format(
        "[Blocking pockets]: the force field gives no van der Waals size to any atom of framework '{}', so it "
        "describes a framework of points, in which no cavity is closed to anything. Force fields that leave the "
        "framework atoms without self-interactions and name every framework-guest pair outright are of this kind. "
        "Give the framework atoms self-interactions, or list the blocking pockets instead of asking for 'auto'\n",
        framework.name));
  }

  // Helium, at the size the force field gives it where it has one and at the standard size where it does
  // not, which is the case for every force field written for a simulation rather than for an analysis.
  // A 'probe-He' that the force field names without a self-interaction (it is listed among the pseudo-atoms for
  // another analysis, or its pairs with the framework are named outright) has no size there either, and was taken
  // as a probe of radius zero: a point passes every window, so that no cavity was closed and no sphere made, with
  // no message. It gets the standard size then; one that interacts without a size is refused, as an atom is.
  std::optional<std::size_t> probeType = forceField.findPseudoAtom(std::string(heliumProbeName));
  double probeSize = heliumProbeSizeParameter;
  if (probeType.has_value())
  {
    const VDWParameters &probeSelf = forceField(probeType.value(), probeType.value());
    if (!hasNoVanDerWaalsInteraction(probeSelf))
    {
      probeSize = probeSelf.sizeParameter();
      if (!isFiniteValue(probeSize) || !(probeSize > 0.0))
      {
        throw std::runtime_error(std::format(
            "[Blocking pockets]: the pseudo-atom '{}' has a van der Waals interaction without a size: its form has "
            "no distance at which it crosses zero, or its size parameter is not positive. Give it a Lennard-Jones "
            "self-interaction, or leave it out for helium of {} Angstrom\n",
            heliumProbeName, heliumProbeSizeParameter));
      }
    }
  }
  const double probeRadius = 0.5 * probeSize;

  VoronoiBlockingSpheres blocking{};
  blocking.compute(unitCell, fractionalPositions, radii, probeRadius);

  std::vector<double4> pockets;
  // The whole cavity up to the atoms ('cavities'), not only where the centre of the helium can be ('spheres'): a
  // molecule has smaller atoms and, in the CFCMC moves, partly coupled ones, which fit around a sphere of the latter.
  // The test 'the_automatic_pockets_are_the_whole_cavities' fails with 'spheres'.
  pockets.reserve(blocking.cavities.size());
  for (const BlockingSphere &sphere : blocking.cavities)
  {
    pockets.push_back(
        double4(sphere.centerFractional.x, sphere.centerFractional.y, sphere.centerFractional.z, sphere.radius));
  }

  return pockets;
}

}  // namespace BlockingPockets
