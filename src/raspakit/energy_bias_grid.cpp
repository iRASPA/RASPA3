module;

module energy_bias_grid;

import std;

import archive;
import int3;
import uint3;
import double3;
import double3x3;
import double4;
import randomnumbers;
import units;
import threadpool;
import atom;
import running_energy;
import simulationbox;
import forcefield;
import framework;
import component;
import fragment;
import interpolation_energy_grid;
import mc_cell_list;
import ewald_structure_factor;
import interactions_framework_molecule;
import interactions_external_field;
import interactions_ewald;
import mbx_engine;
import finite_double;
import atom_dynamics;
import interactions_pair_kernel;

// The whole-molecule orientation terms of the MBX target (angular Morse and Gaussian rows of the force field).
#include "mbx/host_orientation.inc"

namespace
{
/// Builds a proper 3x3 rotation matrix from a unit quaternion (w, x, y, z).
double3x3 rotationFromUnitQuaternion(double qw, double qx, double qy, double qz) noexcept
{
  const double xx = qx * qx, yy = qy * qy, zz = qz * qz;
  const double xy = qx * qy, xz = qx * qz, yz = qy * qz;
  const double wx = qw * qx, wy = qw * qy, wz = qw * qz;
  // double3x3 constructor takes column-major entries: (m11, m21, m31, m12, m22, m32, m13, m23, m33)
  return double3x3(1.0 - 2.0 * (yy + zz), 2.0 * (xy + wz), 2.0 * (xz - wy), 2.0 * (xy - wz), 1.0 - 2.0 * (xx + zz),
                   2.0 * (yz + wx), 2.0 * (xz + wy), 2.0 * (yz - wx), 1.0 - 2.0 * (xx + yy));
}

/// Builds a proper 3x3 rotation matrix mapping unit vector 'from' onto unit vector 'to' without antiparallel NaN.
double3x3 rotationAligningUnitVectors(const double3& from, const double3& to) noexcept
{
  const double c = double3::dot(from, to);
  if (c > 1.0 - 1.0e-14)
  {
    return double3x3::identity();
  }
  if (c < -1.0 + 1.0e-14)
  {
    // 180-degree rotation around any unit axis orthogonal to 'from'
    double3 ortho = (std::abs(from.x) < 0.9) ? double3::cross(from, double3(1.0, 0.0, 0.0))
                                             : double3::cross(from, double3(0.0, 1.0, 0.0));
    ortho = double3::normalize(ortho);
    return rotationFromUnitQuaternion(0.0, ortho.x, ortho.y, ortho.z);
  }
  const double3 v = double3::cross(from, to);
  const double s = std::sqrt(2.0 * (1.0 + c));
  const double invS = 1.0 / s;
  return rotationFromUnitQuaternion(0.5 * s, v.x * invS, v.y * invS, v.z * invS);
}

/// Deterministic quasi-uniform orientations:
///  - 1 identity matrix for single-site probes;
///  - N Fibonacci-sphere axis rotations on S^2 for linear probes;
///  - N Super-Fibonacci spiral rotations on SO(3) (Alexa, CVPR 2022) for non-linear multi-site probes.
std::vector<double3x3> buildProbeOrientations(std::span<const double3> offsets, bool isLinear,
                                              std::size_t requestedOrientations)
{
  if (offsets.size() <= 1)
  {
    return {double3x3::identity()};
  }

  if (isLinear)
  {
    const std::size_t count = requestedOrientations > 0 ? requestedOrientations : 12uz;
    double3 axis(0.0, 0.0, 1.0);
    double maxLenSq = 0.0;
    for (const double3& d : offsets)
    {
      const double lenSq = d.length_squared();
      if (lenSq > maxLenSq)
      {
        maxLenSq = lenSq;
        axis = double3::normalize(d);
      }
    }
    if (maxLenSq <= 1.0e-20 || count == 1uz)
    {
      return {double3x3::identity()};
    }

    std::vector<double3x3> matrices;
    matrices.reserve(count);
    constexpr double goldenAngle = std::numbers::pi * (3.0 - 2.23606797749978969641);
    for (std::size_t m = 0; m < count; ++m)
    {
      const double z = 1.0 - (2.0 * static_cast<double>(m) + 1.0) / static_cast<double>(count);
      const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
      const double phi = goldenAngle * static_cast<double>(m);
      const double3 dir(r * std::cos(phi), r * std::sin(phi), z);
      matrices.push_back(rotationAligningUnitVectors(axis, dir));
    }
    return matrices;
  }

  const std::size_t count = requestedOrientations > 0 ? requestedOrientations : 16uz;
  if (count == 1uz)
  {
    return {double3x3::identity()};
  }

  // Super-Fibonacci spirals on SO(3): psi_1 = sqrt(2), psi_2 = real root of x^5 = x + 4.
  constexpr double psi1 = 1.41421356237309504880;
  constexpr double psi2 = 1.53375116875520428812;
  std::vector<double3x3> matrices;
  matrices.reserve(count);
  for (std::size_t m = 0; m < count; ++m)
  {
    const double s = static_cast<double>(m) + 0.5;
    const double t = s / static_cast<double>(count);
    const double d = 2.0 * std::numbers::pi * s;
    const double r = std::sqrt(t);
    const double R = std::sqrt(std::max(0.0, 1.0 - t));
    const double alpha = d / psi1;
    const double beta = d / psi2;
    const double qw = r * std::sin(alpha);
    const double qx = r * std::cos(alpha);
    const double qy = R * std::sin(beta);
    const double qz = R * std::cos(beta);
    matrices.push_back(rotationFromUnitQuaternion(qw, qx, qy, qz));
  }
  return matrices;
}

bool insideFrameworkBlockingPockets(const Framework& framework, const Component& component,
                                    std::span<const Atom> probeAtoms) noexcept
{
  if (component.blockingPockets.empty()) return false;
  const double rangeSquared = framework.simulationBox.minimumImageRangeSquared();
  for (const double4& pocket : component.blockingPockets)
  {
    const double radiusSquared = pocket.w * pocket.w;
    const double3 center = framework.simulationBox.cell * double3(pocket.x, pocket.y, pocket.z);
    for (const Atom& atom : probeAtoms)
    {
      const double3 dr = atom.position - center;
      const double rr = framework.simulationBox.shortestImageDistanceSquared(dr, rangeSquared);
      if (rr < atom.scalingVDW * radiusSquared)
      {
        return true;
      }
    }
  }
  return false;
}

ForceField makeVDWOnlyForceField(ForceField retained)
{
  retained.useCharge = false;
  retained.omitInterInteractions = true;
  retained.omitEwaldFourier = true;
  return retained;
}

MBXEngine::Host buildMBXHost(const SimulationBox& superCellBox, std::span<const Atom> frameworkAtoms)
{
  MBXEngine::Host host;
  for (std::size_t i = 0; i < 3; ++i)
  {
    for (std::size_t j = 0; j < 3; ++j)
    {
      host.cell[3 * i + j] = superCellBox.cell.mm[i][j];
    }
  }
  host.xyz.reserve(3 * frameworkAtoms.size());
  host.charges.reserve(frameworkAtoms.size());
  for (const Atom& atom : frameworkAtoms)
  {
    host.xyz.insert(host.xyz.end(), {atom.position.x, atom.position.y, atom.position.z});
    host.charges.push_back(atom.charge);
  }
  return host;
}
}  // namespace

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const EnergyBiasSettings& s)
{
  archive << s.versionNumber;
  archive << s.enabled;
  archive << static_cast<std::uint8_t>(s.mode);
  archive << s.spacing;
  archive << s.gridSize;
  archive << s.numberOfOrientations;
  archive << s.tempering;
  archive << s.floorFraction;
  archive << s.boundaryEnvelope;
  archive << s.temperingSpecified;
  archive << s.rebuildEveryFrameworkMoves;
  archive << s.rebuildRMSDrift;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);
#endif

  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, EnergyBiasSettings& s)
{
  std::uint64_t versionNumber{};
  archive >> versionNumber;
  if (versionNumber == 0 || versionNumber > s.versionNumber)
  {
    const std::source_location& location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'EnergyBiasSettings' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }
  archive >> s.enabled;
  std::uint8_t modeByte{};
  archive >> modeByte;
  if (modeByte > static_cast<std::uint8_t>(EnergyBiasMode::MBXFull))
  {
    throw std::runtime_error("Invalid EnergyBiasMode value in binary restart");
  }
  s.mode = static_cast<EnergyBiasMode>(modeByte);
  archive >> s.spacing;
  archive >> s.gridSize;
  archive >> s.numberOfOrientations;
  archive >> s.tempering;
  archive >> s.floorFraction;
  archive >> s.boundaryEnvelope;
  // (the settings are new since RASPA 3.1.0 and have one version, with all of their fields)
  archive >> s.temperingSpecified;
  archive >> s.rebuildEveryFrameworkMoves;
  archive >> s.rebuildRMSDrift;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber{};
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error("EnergyBiasSettings: Error in binary restart\n");
  }
#endif

  return archive;
}

void EnergyBiasGrid::build(std::ostream& stream, const BuildInput& input)
{
  const auto tStart = std::chrono::steady_clock::now();

  const Component& component = input.allComponents[input.componentId];
  const bool mobileFramework = input.framework.hasMobileAtoms() || input.hasDynamicFramework;
  fullSuperCellGrid = mobileFramework;
  referenceSuperCellBox = input.superCellBox;
  // On a flexible or mixed framework, thermal motion breaks translational equivalence between unit cells in a
  // supercell, so the bias grid spans the live supercell directly in fractional coordinates.
  unitCellBox = mobileFramework ? input.superCellBox : input.framework.simulationBox;
  numberOfUnitCells = mobileFramework ? int3(1, 1, 1) : input.framework.numberOfUnitCells;

  resolvedMode = input.settings.mode;
  if (resolvedMode == EnergyBiasMode::Auto)
  {
    resolvedMode = input.usesMBX ? EnergyBiasMode::MBXDirectPolarization : EnergyBiasMode::Classical;
  }
  if ((resolvedMode == EnergyBiasMode::MBXDirectPolarization || resolvedMode == EnergyBiasMode::MBXFull) &&
      !input.usesMBX)
  {
    throw std::invalid_argument(std::format("[EnergyBiasGrid]: EnergyBiasMode '{}' requires UseMBX=true in Systems[]",
                                            energyBiasModeName(resolvedMode)));
  }

  const bool useMBXBackend =
      (resolvedMode == EnergyBiasMode::MBXDirectPolarization || resolvedMode == EnergyBiasMode::MBXFull);

  const double defaultSpacing = mobileFramework ? (useMBXBackend ? 0.50 : 0.32) : (useMBXBackend ? 0.40 : 0.25);
  const double targetSpacing = input.settings.spacing.value_or(defaultSpacing);
  if (input.settings.gridSize.has_value())
  {
    dimensions = uint3(std::max<std::size_t>(1uz, input.settings.gridSize->x),
                       std::max<std::size_t>(1uz, input.settings.gridSize->y),
                       std::max<std::size_t>(1uz, input.settings.gridSize->z));
  }
  else
  {
    const double3 widths = unitCellBox.perpendicularWidths();
    dimensions = uint3(std::max<std::size_t>(1uz, static_cast<std::size_t>(std::ceil(widths.x / targetSpacing))),
                       std::max<std::size_t>(1uz, static_cast<std::size_t>(std::ceil(widths.y / targetSpacing))),
                       std::max<std::size_t>(1uz, static_cast<std::size_t>(std::ceil(widths.z / targetSpacing))));
  }

  const std::size_t totalVoxels = dimensions.x * dimensions.y * dimensions.z;

  // Build the probe template anchored at component.startingBead.
  //  - Mode B (MBX) always evaluates the complete monomer so MBX receives all monomer sites.
  //  - Mode A (Classical) evaluates the full molecule when rigid (or <= 4 sites, e.g. flexible water), else the
  //    rigid root fragment containing startingBead (or startingBead alone for purely flexible chains).
  const std::size_t anchor = component.startingBead;
  const double3 anchorRef = component.atoms[anchor].position;

  std::vector<Atom> templateAtoms{};
  std::vector<double3> templateOffsets{};
  bool probeIsFullMolecule = false;

  if (useMBXBackend || component.rigid || component.atoms.size() <= 4uz)
  {
    probeIsFullMolecule = true;
    templateAtoms = component.atoms;
  }
  else if (!component.fragmentGraph.fragments.empty() &&
           component.fragmentGraph.rootFragment < component.fragmentGraph.fragments.size() &&
           component.fragmentGraph.fragments[component.fragmentGraph.rootFragment].isRigidBody())
  {
    const Fragment& rootFrag = component.fragmentGraph.fragments[component.fragmentGraph.rootFragment];
    templateAtoms.reserve(rootFrag.atoms.size());
    for (std::size_t idx : rootFrag.atoms)
    {
      templateAtoms.push_back(component.atoms[idx]);
    }
    probeIsFullMolecule = (templateAtoms.size() == component.atoms.size());
  }
  else
  {
    templateAtoms.push_back(component.atoms[anchor]);
    probeIsFullMolecule = (component.atoms.size() == 1uz);
  }

  templateOffsets.reserve(templateAtoms.size());
  bool probeCarriesCharges = false;
  for (Atom& atom : templateAtoms)
  {
    atom.moleculeId = 0u;
    atom.componentId = static_cast<std::uint8_t>(input.componentId);
    atom.groupId = 0;
    atom.isFractional = 0;
    atom.setScaling(1.0);
    templateOffsets.push_back(atom.position - anchorRef);
    if (std::abs(atom.charge) > 1.0e-15) probeCarriesCharges = true;
  }

  const bool isLinearProbe =
      (probeIsFullMolecule && component.shapeType == Component::Shape::Linear) || (templateAtoms.size() == 2uz);
  const std::vector<double3x3> orientations =
      buildProbeOrientations(templateOffsets, isLinearProbe, input.settings.numberOfOrientations);
  orientationsUsed = orientations.size();

  // Prepare force-field / Ewald / MBX evaluation contexts (isolated from live System MC caches and statistics).
  // Flexible frameworks never read static unit-cell interpolationGrids.
  const ForceField vdwOnlyFF = useMBXBackend ? makeVDWOnlyForceField(input.forceField) : input.forceField;
  const std::vector<std::optional<InterpolationEnergyGrid>> emptyGrids{};
  const auto& activeGrids = (useMBXBackend || mobileFramework) ? emptyGrids : input.interpolationGrids;

  const bool evaluateClassicalEwaldFourier = !useMBXBackend && probeIsFullMolecule && probeCarriesCharges &&
                                             input.forceField.useCharge && !input.forceField.omitEwaldFourier;
  EwaldStructureFactor baseFrameworkEik{};
  if (evaluateClassicalEwaldFourier && input.forceField.usesEwaldFourier())
  {
    std::vector<std::complex<double>> eik_x, eik_y, eik_z, eik_xy;
    Interactions::precomputeEwaldFourierRigid(eik_x, eik_y, eik_z, eik_xy, baseFrameworkEik, input.forceField,
                                              input.superCellBox, input.frameworkAtoms);
  }

  MBXEngine warmMBX{};
  MBXEngine::Host mbxHost{};
  MBXEngine::Options mbxOptions{};
  MBXEngine::DirectPolarizationProbe directProbe{};
  std::vector<std::string> mbxSiteNames{};
  if (useMBXBackend)
  {
    mbxHost = buildMBXHost(input.superCellBox, input.frameworkAtoms);
    mbxOptions.withoutInduction = (resolvedMode == EnergyBiasMode::MBXDirectPolarization);
    mbxOptions.hostField = !mbxHost.charges.empty();
    mbxOptions.reuseSiteFields = false;
    mbxOptions.reuseEnergies = false;
    mbxOptions.localWaterClusters = false;
    mbxOptions.flexibleWater = input.mbxFlexibleWater;

    mbxSiteNames.resize(component.atoms.size());
    for (std::size_t s = 0; s < component.atoms.size(); ++s)
    {
      mbxSiteNames[s] = std::to_string(static_cast<std::size_t>(component.atoms[s].type));
    }

    if (resolvedMode == EnergyBiasMode::MBXDirectPolarization && templateOffsets.size() == component.atoms.size())
    {
      std::array<double, 9> ucCell{}, ucInv{};
      for (std::size_t i = 0; i < 3; ++i)
      {
        for (std::size_t j = 0; j < 3; ++j)
        {
          ucCell[3 * i + j] = unitCellBox.cell.mm[i][j];
          ucInv[3 * i + j] = unitCellBox.inverseCell.mm[i][j];
        }
      }
      std::vector<double> orientedOffsets;
      orientedOffsets.reserve(orientations.size() * templateOffsets.size() * 3uz);
      for (const double3x3& rot : orientations)
      {
        for (const double3& d : templateOffsets)
        {
          const double3 rd = rot * d;
          orientedOffsets.insert(orientedOffsets.end(), {rd.x, rd.y, rd.z});
        }
      }
      directProbe = MBXEngine::buildDirectPolarizationProbe(input.mbxSettings, mbxHost, ucCell, ucInv, component.name,
                                                            mbxSiteNames, orientedOffsets, orientations.size(),
                                                            input.mbxFlexibleWater);
    }

    // Pre-build the host PME field mesh once on 'warmMBX' when per-pose MBXEngine::energy calls are needed.
    if (!directProbe.valid && mbxOptions.hostField)
    {
      MBXEngine::Configuration oneMol{};
      oneMol.runs.push_back({component.name, mbxSiteNames, 1uz});
      oneMol.xyz.resize(3uz * component.atoms.size(), 0.0);
      std::vector<Atom> warmAtoms(templateAtoms);
      bool warmed = false;
      for (std::size_t ix = 0; ix < 4uz && !warmed; ++ix)
      {
        for (std::size_t iy = 0; iy < 4uz && !warmed; ++iy)
        {
          for (std::size_t iz = 0; iz < 4uz && !warmed; ++iz)
          {
            const double3 fracCenter =
                (ix == 0 && iy == 0 && iz == 0)
                    ? double3(0.5, 0.5, 0.5)
                    : double3((static_cast<double>(ix) + 0.375) * 0.25, (static_cast<double>(iy) + 0.375) * 0.25,
                              (static_cast<double>(iz) + 0.375) * 0.25);
            const double3 center = unitCellBox.cell * fracCenter;
            for (std::size_t s = 0; s < warmAtoms.size(); ++s)
            {
              warmAtoms[s].position = center + templateOffsets[s];
            }
            const std::optional<RunningEnergy> screen =
                input.frameworkCellList
                    ? Interactions::computeFrameworkMoleculeEnergyDifference(
                          vdwOnlyFF, input.superCellBox, activeGrids, std::optional<Framework>(input.framework),
                          *input.frameworkCellList, input.frameworkAtoms, warmAtoms, {})
                    : Interactions::computeFrameworkMoleculeEnergyDifference(vdwOnlyFF, input.superCellBox, activeGrids,
                                                                             std::optional<Framework>(input.framework),
                                                                             input.frameworkAtoms, warmAtoms, {});
            if (!screen.has_value()) continue;
            for (std::size_t s = 0; s < component.atoms.size(); ++s)
            {
              const double3 p = center + templateOffsets[s];
              oneMol.xyz[3uz * s] = p.x;
              oneMol.xyz[3uz * s + 1uz] = p.y;
              oneMol.xyz[3uz * s + 2uz] = p.z;
            }
            try
            {
              (void)warmMBX.energy(input.mbxSettings, mbxHost, input.mbxFrameworkPermanentEnergy, oneMol, mbxOptions);
              warmed = true;
            }
            catch (const std::exception&)
            {
            }
          }
        }
      }
    }
  }

  // Soften default inverse-temperature bias on flexible frameworks (alpha = 0.5 when unspecified) so thermal linker
  // fluctuations between periodic rebuilds stay inside a smooth proposal envelope without importance-weight spikes.
  effectiveTempering =
      input.settings.temperingSpecified ? input.settings.tempering : (mobileFramework ? 0.5 : input.settings.tempering);
  const double betaBias = input.beta * effectiveTempering;
  // The MBX target adds the orientation rows of the force field to each whole triatomic guest
  // ('System::computeMBXEnergies'). Without them the map lacks the well of an angular-Morse site and keeps
  // only its radial wall: the proposal would then avoid the sites the guests occupy.
  // The guest is one centre and two terminal sites in any order: that is what the check of the definitions asks
  // ('System::validateMBXComponentDefinitions') and what 'frameworkOrientation' finds the three sites by. Here
  // the centre had to be the first atom, so that the map of a guest written terminal, centre, terminal was built
  // without the rows.
  const auto sitesOfType = [&](std::size_t type)
  {
    return std::ranges::count_if(templateAtoms,
                                 [&](const Atom &atom) { return static_cast<std::size_t>(atom.type) == type; });
  };
  const bool addOrientationTerms =
      input.usesMBX && probeIsFullMolecule && templateAtoms.size() == 3uz &&
      !input.forceField.orientationRows.empty() &&
      sitesOfType(input.forceField.orientationRows.front().center) == 1 &&
      sitesOfType(input.forceField.orientationRows.front().terminal) == 2;
  std::vector<double> rawLogRho(totalVoxels, 0.0);
  std::vector<std::uint8_t> voxelValid(totalVoxels, 0u);

  auto evaluateVoxelRange = [&](std::size_t beginVoxel, std::size_t endVoxel) -> std::optional<double>
  {
    std::vector<Atom> probe(templateAtoms);
    std::vector<double> logTerms;
    logTerms.reserve(orientations.size());

    std::vector<std::complex<double>> eik_x, eik_y, eik_z, eik_xy;
    EwaldStructureFactor localStoredEik = baseFrameworkEik;
    EwaldStructureFactor localTrialEik = baseFrameworkEik;

    MBXEngine localMBX{};
    MBXEngine::Configuration localConfig{};
    if (useMBXBackend && !directProbe.valid)
    {
      localMBX = warmMBX;
      localConfig.runs.push_back({component.name, mbxSiteNames, 1uz});
      localConfig.xyz.resize(3uz * templateAtoms.size(), 0.0);
    }

    std::optional<double> localMinEnergy{};
    const std::size_t ny = dimensions.y;
    const std::size_t nz = dimensions.z;
    const double invNx = 1.0 / static_cast<double>(dimensions.x);
    const double invNy = 1.0 / static_cast<double>(dimensions.y);
    const double invNz = 1.0 / static_cast<double>(dimensions.z);

    for (std::size_t idx = beginVoxel; idx < endVoxel; ++idx)
    {
      const std::size_t iz = idx % nz;
      const std::size_t tmp = idx / nz;
      const std::size_t iy = tmp % ny;
      const std::size_t ix = tmp / ny;

      const double3 fracCenter((static_cast<double>(ix) + 0.5) * invNx, (static_cast<double>(iy) + 0.5) * invNy,
                               (static_cast<double>(iz) + 0.5) * invNz);
      const double3 centerPos = unitCellBox.cell * fracCenter;

      logTerms.clear();
      for (std::size_t orientIdx = 0; orientIdx < orientations.size(); ++orientIdx)
      {
        const double3x3& rot = orientations[orientIdx];
        for (std::size_t k = 0; k < probe.size(); ++k)
        {
          probe[k].position = centerPos + rot * templateOffsets[k];
        }

        if (insideFrameworkBlockingPockets(input.framework, component, probe))
        {
          continue;
        }

        double totalEnergy = 0.0;
        if (input.hasExternalField)
        {
          const std::optional<RunningEnergy> extEnergy = Interactions::computeExternalFieldEnergyDifference(
              true, input.forceField, input.superCellBox, input.externalFieldInterpolationGrid, probe, {});
          if (!extEnergy.has_value()) continue;
          totalEnergy += extEnergy->potentialEnergy();
        }

        const std::optional<RunningEnergy> fwEnergy =
            input.frameworkCellList
                ? Interactions::computeFrameworkMoleculeEnergyDifference(
                      vdwOnlyFF, input.superCellBox, activeGrids, std::optional<Framework>(input.framework),
                      *input.frameworkCellList, input.frameworkAtoms, probe, {})
                : Interactions::computeFrameworkMoleculeEnergyDifference(vdwOnlyFF, input.superCellBox, activeGrids,
                                                                         std::optional<Framework>(input.framework),
                                                                         input.frameworkAtoms, probe, {});
        if (!fwEnergy.has_value())
        {
          continue;
        }
        totalEnergy += fwEnergy->potentialEnergy();
        if (addOrientationTerms)
        {
          // (an overlap, like those of the classical terms above: it comes as a finite energy, and the orientation
          // would be counted with a weight of next to nothing)
          const double orientationEnergy =
              frameworkOrientation(input.forceField, input.superCellBox, input.frameworkAtoms, probe);
          if (orientationEnergy >= input.forceField.energyOverlapCriteria) continue;
          totalEnergy += orientationEnergy;
        }

        if (useMBXBackend)
        {
          double mbxKcal = 0.0;
          if (directProbe.valid)
          {
            mbxKcal = directProbe.evaluate(orientIdx, centerPos.x, centerPos.y, centerPos.z);
          }
          else
          {
            for (std::size_t k = 0; k < probe.size(); ++k)
            {
              localConfig.xyz[3uz * k] = probe[k].position.x;
              localConfig.xyz[3uz * k + 1uz] = probe[k].position.y;
              localConfig.xyz[3uz * k + 2uz] = probe[k].position.z;
            }
            try
            {
              const MBXEngine::Terms terms = localMBX.energy(
                  input.mbxSettings, mbxHost, input.mbxFrameworkPermanentEnergy, localConfig, mbxOptions);
              mbxKcal = MBXEngine::retainedEnergy(terms, input.mbxFlexibleWater);
            }
            catch (const std::exception&)
            {
              continue;
            }
          }
          if (!isFiniteDouble(mbxKcal)) continue;
          totalEnergy += mbxKcal * Units::KCalPerMolToEnergy;
        }
        else if (evaluateClassicalEwaldFourier)
        {
          const RunningEnergy fourierDiff = Interactions::energyDifferenceEwaldFourier(
              eik_x, eik_y, eik_z, eik_xy, localStoredEik, localTrialEik, input.forceField, input.superCellBox,
              input.allComponents, probe, {}, input.netChargeFramework, {});
          totalEnergy += fourierDiff.potentialEnergy();
        }

        if (!isFiniteDouble(totalEnergy)) continue;
        localMinEnergy = localMinEnergy.has_value() ? std::min(*localMinEnergy, totalEnergy) : totalEnergy;
        logTerms.push_back(-betaBias * totalEnergy);
      }

      if (!logTerms.empty())
      {
        const double maxLog = *std::ranges::max_element(logTerms);
        double sumExp = 0.0;
        for (double val : logTerms) sumExp += std::exp(val - maxLog);
        rawLogRho[idx] = maxLog + std::log(sumExp) - std::log(static_cast<double>(orientations.size()));
        voxelValid[idx] = 1u;
      }
    }
    return localMinEnergy;
  };

  auto mergeMinEnergy = [](std::optional<double>& acc, const std::optional<double>& candidate) noexcept
  {
    if (candidate.has_value())
    {
      acc = acc.has_value() ? std::min(*acc, *candidate) : *candidate;
    }
  };

  std::optional<double> globalMinEnergy{};
  auto& pool = ThreadPool::ThreadPool<ThreadPool::details::default_function_type, std::jthread>::instance();
  const std::size_t helperThreads =
      (pool.getThreadingType() == ThreadPool::ThreadingType::ThreadPool) ? pool.getThreadCount() : 0uz;

  if (helperThreads > 0uz && totalVoxels >= 64uz)
  {
    const std::size_t workers = std::min(helperThreads + 1uz, totalVoxels);
    const std::size_t chunk = totalVoxels / workers;
    const std::size_t rem = totalVoxels % workers;
    std::vector<std::future<std::optional<double>>> futures;
    futures.reserve(workers - 1uz);
    std::size_t cursor = 0uz;
    for (std::size_t w = 0; w + 1uz < workers; ++w)
    {
      const std::size_t nextCursor = cursor + chunk + (w < rem ? 1uz : 0uz);
      futures.push_back(pool.enqueue(evaluateVoxelRange, cursor, nextCursor));
      cursor = nextCursor;
    }
    mergeMinEnergy(globalMinEnergy, evaluateVoxelRange(cursor, totalVoxels));
    for (auto& fut : futures)
    {
      mergeMinEnergy(globalMinEnergy, fut.get());
    }
  }
  else
  {
    globalMinEnergy = evaluateVoxelRange(0uz, totalVoxels);
  }

  // Normalize in log-shifted space so exp(rawLogRho - maxLogRho) lies strictly in [0, 1] without overflow.
  std::optional<double> maxLogRho{};
  accessibleVoxels = 0uz;
  for (std::size_t v = 0; v < totalVoxels; ++v)
  {
    if (voxelValid[v] && isFiniteDouble(rawLogRho[v]))
    {
      ++accessibleVoxels;
      maxLogRho = maxLogRho.has_value() ? std::max(*maxLogRho, rawLogRho[v]) : rawLogRho[v];
    }
  }
  accessibleFraction = static_cast<double>(accessibleVoxels) / static_cast<double>(totalVoxels);
  minimumEnergyKelvin = globalMinEnergy.has_value() ? (*globalMinEnergy * Units::EnergyToKelvin) : 0.0;

  std::vector<double> rhoRaw(totalVoxels, 0.0);
  if (accessibleVoxels == 0uz || !maxLogRho.has_value())
  {
    std::ranges::fill(rhoRaw, 1.0);
  }
  else
  {
    for (std::size_t v = 0; v < totalVoxels; ++v)
    {
      if (voxelValid[v] && isFiniteDouble(rawLogRho[v]))
      {
        rhoRaw[v] = std::exp(rawLogRho[v] - *maxLogRho);
      }
    }
  }

  // Optional 3x3x3 periodic neighbor envelope to eliminate high-variance importance spikes in wall-straddling voxels.
  std::vector<double> rho(totalVoxels, 0.0);
  if (input.settings.boundaryEnvelope && accessibleVoxels > 0uz && totalVoxels > 1uz)
  {
    const std::size_t nx = dimensions.x, ny = dimensions.y, nz = dimensions.z;
    for (std::size_t ix = 0; ix < nx; ++ix)
    {
      const std::array<std::size_t, 3> xs{(ix + nx - 1uz) % nx, ix, (ix + 1uz) % nx};
      for (std::size_t iy = 0; iy < ny; ++iy)
      {
        const std::array<std::size_t, 3> ys{(iy + ny - 1uz) % ny, iy, (iy + 1uz) % ny};
        for (std::size_t iz = 0; iz < nz; ++iz)
        {
          const std::array<std::size_t, 3> zs{(iz + nz - 1uz) % nz, iz, (iz + 1uz) % nz};
          const std::size_t centerIdx = (ix * ny + iy) * nz + iz;
          double localMax = rhoRaw[centerIdx];
          for (std::size_t nxIdx : xs)
          {
            for (std::size_t nyIdx : ys)
            {
              const std::size_t rowOffset = (nxIdx * ny + nyIdx) * nz;
              for (std::size_t nzIdx : zs)
              {
                localMax = std::max(localMax, rhoRaw[rowOffset + nzIdx]);
              }
            }
          }
          rho[centerIdx] = 0.5 * rhoRaw[centerIdx] + 0.5 * localMax;
        }
      }
    }
  }
  else
  {
    rho = rhoRaw;
  }

  // Apply strict positive floor to guarantee reversibility / ergodicity of deletions everywhere in the cell.
  double sumEnv = 0.0;
  for (double val : rho) sumEnv += val;
  const double meanEnv = (sumEnv > 0.0) ? (sumEnv / static_cast<double>(totalVoxels)) : 1.0;
  const double rhoFloor = std::max(std::numeric_limits<double>::min() * 1.0e30, input.settings.floorFraction * meanEnv);

  double sumFinal = 0.0;
  for (double& val : rho)
  {
    val = std::max(val, rhoFloor);
    sumFinal += val;
  }
  const double meanRho = sumFinal / static_cast<double>(totalVoxels);
  const double logMeanRho = std::log(meanRho);

  logWeights.resize(totalVoxels);
  minLogImportanceWeight = 0.0;
  maxLogImportanceWeight = 0.0;
  std::vector<double> scaledProb(totalVoxels);
  for (std::size_t v = 0; v < totalVoxels; ++v)
  {
    const double lw = logMeanRho - std::log(rho[v]);
    logWeights[v] = lw;
    if (v == 0uz)
    {
      minLogImportanceWeight = lw;
      maxLogImportanceWeight = lw;
    }
    else
    {
      minLogImportanceWeight = std::min(minLogImportanceWeight, lw);
      maxLogImportanceWeight = std::max(maxLogImportanceWeight, lw);
    }
    scaledProb[v] = rho[v] / meanRho;
  }

  // Construct Vose-Walker O(1) alias table over the M unit-cell voxels.
  aliasProb.assign(totalVoxels, 1.0);
  aliasIndex.resize(totalVoxels);
  std::vector<std::size_t> small;
  std::vector<std::size_t> large;
  small.reserve(totalVoxels);
  large.reserve(totalVoxels);
  for (std::size_t v = 0; v < totalVoxels; ++v)
  {
    aliasIndex[v] = v;
    if (scaledProb[v] < 1.0)
      small.push_back(v);
    else
      large.push_back(v);
  }
  while (!small.empty() && !large.empty())
  {
    const std::size_t s = small.back();
    small.pop_back();
    const std::size_t l = large.back();
    large.pop_back();

    aliasProb[s] = scaledProb[s];
    aliasIndex[s] = l;
    scaledProb[l] = (scaledProb[l] + scaledProb[s]) - 1.0;
    if (scaledProb[l] < 1.0)
      small.push_back(l);
    else
      large.push_back(l);
  }
  for (std::size_t l : large)
  {
    aliasProb[l] = 1.0;
    aliasIndex[l] = l;
  }
  for (std::size_t s : small)
  {
    aliasProb[s] = 1.0;
    aliasIndex[s] = s;
  }

  const auto tEnd = std::chrono::steady_clock::now();
  buildWallSeconds = std::chrono::duration<double>(tEnd - tStart).count();

  if (input.verbose)
  {
    std::print(stream,
               "Generating an energy-bias insertion grid ({}x{}x{}, {}) for component '{}' [mode: {}]\n"
               "======================================================================================================="
               "=================\n"
               "Orientations per voxel:                 {}\n"
               "Tempering / floor / envelope:           {:.3f} / {:.2e} / {}\n"
               "Non-overlapping voxels:                 {} / {} ({:.2f}%)\n"
               "Minimum probe host-guest energy:        {:.2f} [K]\n"
               "Log importance weight range [min, max]: [{:.3f}, {:.3f}]\n"
               "Grid build wall time:                   {:.4f} [s]\n\n",
               dimensions.x, dimensions.y, dimensions.z, fullSuperCellGrid ? "flexible supercell" : "rigid unit cell",
               component.name, energyBiasModeName(resolvedMode), orientationsUsed, effectiveTempering,
               input.settings.floorFraction, input.settings.boundaryEnvelope ? "on" : "off", accessibleVoxels,
               totalVoxels, 100.0 * accessibleFraction, minimumEnergyKelvin, minLogImportanceWeight,
               maxLogImportanceWeight, buildWallSeconds);
  }
}

std::size_t EnergyBiasGrid::voxelIndex(const double3& pos, const SimulationBox& currentSuperCellBox) const noexcept
{
  const double3 sSuper = double3::fract(currentSuperCellBox.inverseCell * pos);
  const double lx = static_cast<double>(std::max(1, numberOfUnitCells.x));
  const double ly = static_cast<double>(std::max(1, numberOfUnitCells.y));
  const double lz = static_cast<double>(std::max(1, numberOfUnitCells.z));
  const double3 s = double3::fract(double3(sSuper.x * lx, sSuper.y * ly, sSuper.z * lz));
  const std::size_t ix =
      std::min(static_cast<std::size_t>(s.x * static_cast<double>(dimensions.x)), dimensions.x - 1uz);
  const std::size_t iy =
      std::min(static_cast<std::size_t>(s.y * static_cast<double>(dimensions.y)), dimensions.y - 1uz);
  const std::size_t iz =
      std::min(static_cast<std::size_t>(s.z * static_cast<double>(dimensions.z)), dimensions.z - 1uz);
  return (ix * dimensions.y + iy) * dimensions.z + iz;
}

std::size_t EnergyBiasGrid::voxelIndex(const double3& pos) const noexcept
{
  return voxelIndex(pos, referenceSuperCellBox);
}

double EnergyBiasGrid::logImportanceWeight(const double3& pos, const SimulationBox& currentSuperCellBox) const noexcept
{
  if (logWeights.empty()) return 0.0;
  return logWeights[voxelIndex(pos, currentSuperCellBox)];
}

double EnergyBiasGrid::logImportanceWeight(const double3& pos) const noexcept
{
  if (logWeights.empty()) return 0.0;
  return logWeights[voxelIndex(pos, referenceSuperCellBox)];
}

EnergyBiasGrid::Sample EnergyBiasGrid::samplePosition(RandomNumber& random,
                                                      const SimulationBox& superCellBox) const noexcept
{
  if (logWeights.empty())
  {
    return {superCellBox.randomPosition(random), 0.0};
  }

  const std::size_t totalVoxels = logWeights.size();
  const std::size_t col = random.integer(0uz, totalVoxels - 1uz);
  const std::size_t chosen = (random.uniform() < aliasProb[col]) ? col : aliasIndex[col];

  const std::size_t iz = chosen % dimensions.z;
  const std::size_t tmp = chosen / dimensions.z;
  const std::size_t iy = tmp % dimensions.y;
  const std::size_t ix = tmp / dimensions.y;

  const std::size_t lx = static_cast<std::size_t>(std::max(1, numberOfUnitCells.x));
  const std::size_t ly = static_cast<std::size_t>(std::max(1, numberOfUnitCells.y));
  const std::size_t lz = static_cast<std::size_t>(std::max(1, numberOfUnitCells.z));

  const std::size_t cx = (lx > 1uz) ? random.integer(0uz, lx - 1uz) : 0uz;
  const std::size_t cy = (ly > 1uz) ? random.integer(0uz, ly - 1uz) : 0uz;
  const std::size_t cz = (lz > 1uz) ? random.integer(0uz, lz - 1uz) : 0uz;

  const double ux = random.uniform();
  const double uy = random.uniform();
  const double uz = random.uniform();

  const double sx = (static_cast<double>(cx) + (static_cast<double>(ix) + ux) / static_cast<double>(dimensions.x)) /
                    static_cast<double>(lx);
  const double sy = (static_cast<double>(cy) + (static_cast<double>(iy) + uy) / static_cast<double>(dimensions.y)) /
                    static_cast<double>(ly);
  const double sz = (static_cast<double>(cz) + (static_cast<double>(iz) + uz) / static_cast<double>(dimensions.z)) /
                    static_cast<double>(lz);

  const double3 pos = superCellBox.cell * double3(sx, sy, sz);
  return {pos, logWeights[chosen]};
}
