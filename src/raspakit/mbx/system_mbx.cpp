module;
#include <cstdio>
#include <cstdlib>

#include "mbx/model_traits.hpp"
#include "raspa27_profile.hpp"

module system;

import std;

import archive;
import finite_double;
import randomnumbers;
import double3;
import skelement;
import double3x3;
import simd_quatd;
import atom;
import molecule;
import vdwparameters;
import double4;
import framework;
import component;
import simulationbox;
import forcefield;
import units;
import running_energy;
import energy_dudlambda;
import energy_status;
import energy_status_inter;
import energy_status_intra;
import property_pressure;
import mc_moves_move_types;
import mc_moves_acceptance;
import interactions_framework_molecule;
import interactions_intermolecular;
import interactions_ewald;
import interactions_external_field;
import interactions_internal;
import interactions_pair_kernel;
import json;
import mbx_engine;
import mbx_state;

#include "mbx/host_guest_log.inc"
#include "mbx/host_orientation.inc"
#include "mbx/uff_host.inc"
namespace
{
// The energy of the bare host for an evaluation that subtracts it. While the joint HMC of a UFF host has put its
// evaluation off (the host is then taken from its field, which needs none) there is no such number, and nothing
// may go on with the zero that stands in its place.
double availableBareHostEnergy(const MBXState& mbx)
{
  if (mbx.frameworkPermanentEnergyDeferred)
    throw std::runtime_error("[MBX]: the energy of the bare host was deferred and is asked for");
  return mbx.frameworkPermanentEnergy;
}
}  // namespace
#ifdef RASPA_UFF_CUDA
extern "C" int raspa_uff_hg_endpoint(int, int, const double*, const int*, const double*, int, double, const double*,
                                     double*, int*) noexcept;
namespace
{
bool fullJointHG(const ForceField& ff, const SimulationBox& box, std::span<const Atom> host, std::span<const Atom> gas,
                 double& e, bool& hit)
{
  const std::size_t nt = ff.pseudoAtoms.size(), n = host.size() + gas.size();
  if (host.empty() || gas.empty() || n > 1000000 || nt == 0 || nt > 256 || ff.cutOffFrameworkVDW != 10. ||
      box.type != SimulationBox::Type::Triclinic)
    return false;
  std::vector<double> xyz, pair(4 * nt * nt);
  std::vector<int> types;
  std::vector<bool> a(nt), b(nt);
  xyz.reserve(n * 3);
  types.reserve(n);
  auto push = [&](const Atom& atom, std::vector<bool>& active)
  {
    if (atom.type >= nt || atom.scalingVDW != 1. || atom.groupId != 0) return false;
    active[atom.type] = true;
    types.push_back(int(atom.type));
    xyz.push_back(atom.position.x);
    xyz.push_back(atom.position.y);
    xyz.push_back(atom.position.z);
    return true;
  };
  for (const auto& atom : host)
    if (!push(atom, a)) return false;
  for (const auto& atom : gas)
    if (!push(atom, b)) return false;
  for (std::size_t i = 0; i < nt; ++i)
    if (a[i])
      for (std::size_t j = 0; j < nt; ++j)
        if (b[j])
        {
          const auto& p = ff(j, i);
          if ((p.type != VDWParameters::Type::LennardJones && p.type != VDWParameters::Type::Morse &&
               p.type != VDWParameters::Type::None) ||
              p.shift != 0.)
            return false;
          auto t = pair.data() + 4 * (j * nt + i);
          t[0] = p.parameters.x;
          t[1] = p.parameters.y;
          t[2] = p.parameters.z;
          t[3] = double(int(p.type));
        }
  const auto& c = box.cell;
  const auto& d = box.inverseCell;
  const double h[18] = {c.ax, c.ay, c.az, c.bx, c.by, c.bz, c.cx, c.cy, c.cz,
                        d.ax, d.ay, d.az, d.bx, d.by, d.bz, d.cx, d.cy, d.cz};
  int rejected = 0;
  const int rc = raspa_uff_hg_endpoint(int(host.size()), int(n), xyz.data(), types.data(), pair.data(), int(nt),
                                       ff.energyOverlapCriteria, h, &e, &rejected);
  if (rc == -1 || rc == -2) return false;
  if (rc || !isFiniteDouble(e)) throw std::runtime_error(std::format("CUDA host-guest evaluation failed {}", rc));
  hit = rejected != 0;
  return true;
}
}  // namespace
#endif

// The part of System that evaluates, validates and reports the MBX many-body potential. The members are declared
// in system.ixx; everything that is not specific to MBX stays in system.cpp and system_output.cpp.

// The MBX PME settings of simulation.json. Each call gives the key of simulation.json, the key that it
// replaces in the "MBX" object of the MBX settings, and the value of the input.
template <typename NumberFunction, typename OrderFunction>
static void forEachMBXSettingOverride(const MBXSettingOverrides& overrides, NumberFunction&& number,
                                      OrderFunction&& order)
{
  number("MBXEwaldAlphaElectrostatics", "alpha_ewald_elec", overrides.ewaldAlphaElectrostatics);
  number("MBXGridDensityElectrostatics", "grid_density_elec", overrides.gridDensityElectrostatics);
  order("MBXSplineOrderElectrostatics", "spline_order_elec", overrides.splineOrderElectrostatics);
  number("MBXEwaldAlphaDispersion", "alpha_ewald_disp", overrides.ewaldAlphaDispersion);
  number("MBXGridDensityDispersion", "grid_density_disp", overrides.gridDensityDispersion);
  order("MBXSplineOrderDispersion", "spline_order_disp", overrides.splineOrderDispersion);
}

// Returns the parsed MBX settings. The text must be a JSON object that contains an "MBX" object.
static nlohmann::json parseMBXSettings(const std::string& settings, const std::string& source)
{
  nlohmann::json document;
  try
  {
    document = nlohmann::json::parse(settings);
  }
  catch (const nlohmann::json::exception& error)
  {
    throw std::runtime_error(std::format("[System MBX settings]: {} is not valid JSON: {}", source, error.what()));
  }
  if (!document.is_object() || !document.contains("MBX") || !document.at("MBX").is_object())
  {
    throw std::runtime_error(
        std::format("[System MBX settings]: {} must be a JSON object that contains an \"MBX\" object", source));
  }
  return document;
}

std::string System::mbxSettingsWithOverrides(std::string settings) const
{
  // Without a value from simulation.json the text of the settings file stays unchanged.
  if (!mbx.settingOverrides.any()) return settings;

  const std::string source = std::format("MBXSettingsFile '{}'", mbx.settingsFilePath);
  nlohmann::json document = parseMBXSettings(settings, source);
  nlohmann::json& mbxObject = document.at("MBX");

  // MBX ignores the grid density when the settings file gives the dimensions of the mesh.
  const auto fixesMesh = [&mbxObject](const std::string& settingsKey)
  {
    return mbxObject.contains(settingsKey) && mbxObject.at(settingsKey).is_array() &&
           !mbxObject.at(settingsKey).empty();
  };
  if (mbx.settingOverrides.gridDensityElectrostatics && fixesMesh("grid_fftdim_elec"))
  {
    throw std::runtime_error(std::format(
        "[System MBX settings]: 'MBXGridDensityElectrostatics' has no effect, because {} sets the mesh with "
        "'grid_fftdim_elec'. Remove 'MBXGridDensityElectrostatics' or the values of 'grid_fftdim_elec'.",
        source));
  }
  if (mbx.settingOverrides.gridDensityDispersion && fixesMesh("grid_fftdim_disp"))
  {
    throw std::runtime_error(
        std::format("[System MBX settings]: 'MBXGridDensityDispersion' has no effect, because {} sets the mesh with "
                    "'grid_fftdim_disp'. Remove 'MBXGridDensityDispersion' or the values of 'grid_fftdim_disp'.",
                    source));
  }

  // MBX keeps its default when the type of a value is wrong. The alpha and the grid density are written as
  // JSON numbers. The spline order is written as a JSON integer.
  const auto writeValue = [&mbxObject](const std::string&, const std::string& settingsKey, const auto& value)
  {
    if (value) mbxObject[settingsKey] = *value;
  };
  forEachMBXSettingOverride(mbx.settingOverrides, writeValue, writeValue);
  return document.dump(2);
}

void System::requireMBXSettingOverrides(const MBXSettingOverrides& requested) const
{
  if (!requested.any()) return;
  if (!usesMBX())
    throw std::runtime_error("[System MBX settings]: the MBX PME settings of simulation.json require an MBX system");

  const nlohmann::json document = parseMBXSettings(mbx.settings, "the MBX settings text of the binary restart");
  const nlohmann::json& mbxObject = document.at("MBX");

  // A different PME setting changes the energy function. The running energies of a continued run would then
  // contain two energy functions.
  const auto refuse =
      [&mbxObject](const std::string& inputKey, const std::string& settingsKey, const std::string& value)
  {
    const std::string stored = mbxObject.contains(settingsKey)
                                   ? std::format("'{}' = {}", settingsKey, mbxObject.at(settingsKey).dump())
                                   : std::format("no value for '{}'", settingsKey);
    throw std::runtime_error(std::format(
        "[System MBX settings]: '{}' is {} in simulation.json, but the MBX settings of the binary restart have {}. "
        "A continued run keeps the PME settings of the first run. Remove '{}' from simulation.json or give the "
        "stored value.",
        inputKey, value, stored, inputKey));
  };
  forEachMBXSettingOverride(
      requested,
      [&](const std::string& inputKey, const std::string& settingsKey, const std::optional<double>& value)
      {
        if (!value) return;
        // Each JSON number is a permitted stored value.
        const bool same = mbxObject.contains(settingsKey) && mbxObject.at(settingsKey).is_number() &&
                          mbxObject.at(settingsKey).get<double>() == *value;
        if (!same) refuse(inputKey, settingsKey, std::format("{}", *value));
      },
      [&](const std::string& inputKey, const std::string& settingsKey, const std::optional<std::size_t>& value)
      {
        if (!value) return;
        // MBX reads a stored spline order such as 6 or 6.0 as an integer. Accept both forms of the same value.
        bool same = false;
        if (mbxObject.contains(settingsKey))
        {
          const auto& stored = mbxObject.at(settingsKey);
          if (stored.is_number_unsigned())
            same = stored.get<std::size_t>() == *value;
          else if (stored.is_number_float())
            same = stored.get<double>() == static_cast<double>(*value);
        }
        if (!same) refuse(inputKey, settingsKey, std::format("{}", *value));
      });
}

void System::requireWithoutMBX(std::span<const System> systems, std::string_view driver)
{
  if (std::ranges::any_of(systems, [](const System& system) { return system.usesMBX(); }))
  {
    throw std::runtime_error(
        std::format("[{}]: MBX systems are unsupported; UseMBX requires MonteCarlo, EnergyEvaluation, fixed-cell "
                    "Minimization or single-box "
                    "MonteCarloTransitionMatrix\n",
                    driver));
  }
}

void System::validateMBX() const
{
  if (!usesMBX()) return;
  if (mbx.minimizationCluster)
    throw std::invalid_argument("MBXMinimizationBoundary Cluster is supported only by Minimization");
  if (!mbxAvailable()) throw std::runtime_error("This system requires RASPA built with -DBUILD_MBX=ON");
  if (Units::unitSystem == Units::System::ReducedUnits) throw std::runtime_error("MBX requires physical RASPA units");
  if (forceField.computePolarization || !crossLinks.empty() || !polymerLinks.empty() || !reactions.list.empty() ||
      propertyRadialDistributionFunction)
    throw std::runtime_error(
        "MBX supplies its own polarization. "
        "Reactions, cross-links and force-based RDF sampling are unsupported.");
  if (framework && framework->hasMobileAtoms())
  {
    if (mbx.cbmcBlockLength.value_or(0) > 0 || mbx.blockGuestEwald.value_or(false))
      throw std::runtime_error("MBXCBMCBlockLength and MBXBlockGuestEwald require a rigid framework");
    if (!mbxPolarizationEnabled()) throw std::runtime_error("MBXPolarization=false requires a rigid framework");
  }
  // (the overlap screen of the moves is the classical energy of the molecules with each other: without it a
  // molecule reaches the short distances where the polynomials of MBX are not meant to be used)
  if (forceField.omitInterInteractions)
    throw std::runtime_error("MBX requires the interactions between the molecules: 'OmitInterInteractions' is "
                             "unsupported with MBX");
  if (!mbx.mutualInduction)
  {
    // (a block proposes on the energy without mutual induction and decides on the one with it; hybrid Monte Carlo
    // follows the gradients of the sampled energy on rigid/bulk systems, whereas flexible frameworks integrate with
    // the conservative classical guiding force field and decide on the exact MBX Hamiltonian)
    if (mbx.cbmcBlockLength.value_or(0) > 0)
      throw std::runtime_error("'MBXCBMCBlockLength' needs the mutual induction: it is unsupported with "
                               "'MBXMutualInduction' false");
    if (mc_moves_probabilities.getProbability(Move::Types::HybridMC) > 0.0 &&
        !(framework && framework->hasMobileAtoms()) && !MBXEngine::gradientsWithoutMutualInduction())
      throw std::runtime_error(
          "Move 'HybridMC' with 'MBXMutualInduction' false requires direct polarization "
          "gradients from MBX prepared by RASPA");
  }
  if (mbx.flexibleWater && mbx.useGPUPME != mbx.gpuFlexibleWaterElectrostatics)
    throw std::invalid_argument(
        "Use MBXGPUFlexibleWaterElectrostatics to select scalar GPU electrostatics "
        "for flexible MB-pol water; MBXUseGPUPME must agree when supplied.");
  if (mbx.gpuFlexibleWaterElectrostatics)
  {
    if (!mbx.flexibleWater || !mbx.useGPUPME)
      throw std::invalid_argument("MBXGPUFlexibleWaterElectrostatics requires flexible water and CUDA PME.");
    const char* full = std::getenv("MBX_GPU_ELECTROSTATICS");
    if (!full || std::string_view(full) != "1")
      throw std::invalid_argument("Set MBX_GPU_ELECTROSTATICS=1 when using MBXGPUFlexibleWaterElectrostatics.");
  }
  if (mbx.acceleration.gpuBulkCO2Electrostatics)
  {
    if (framework || hasExternalField || !mbx.useGPUPME || !mbx.mutualInduction || components.size() != 1 ||
        !components.front().rigid || !raspa_mbx::modelTraits(components.front().name).carbonDioxide())
      throw std::invalid_argument(
          "MBXGPUBulkCO2Electrostatics requires single-component rigid bulk CO2 or co2cm590 with CUDA PME and mutual "
          "induction.");
    const char* full = std::getenv("MBX_GPU_ELECTROSTATICS");
    if (!full || std::string_view(full) != "1")
      throw std::invalid_argument("Set MBX_GPU_ELECTROSTATICS=1 when using MBXGPUBulkCO2Electrostatics.");
  }
  // The strained energies of the GPU pressure estimator use full CUDA water electrostatics even with CPU trial
  // energies: refuse here what the first pressure sample of the production would refuse.
  if (mbx.gpuRigidWaterPressureVirial &&
      (mbx.flexibleWater || !mbx.useGPUPME || !mbx.mutualInduction || framework || hasExternalField || tmmc.doTMMC ||
       components.size() != 1 || components.front().swappable || !components.front().rigid ||
       components.front().name != "h2o" || mbx.acceleration.genericElectrostatics ||
       mbx.acceleration.mixedMolecularPCG))
    throw std::invalid_argument("Rigid GPU pressure requires fixed-N bulk MB-pol water with full CUDA induction.");
  // The same for water ESP, whose only pressure is the isotropic one from strained energies: that estimator is
  // for a box without an external field ('waterIsotropicMBXVirial'). The run was started and equilibrated, and
  // stopped at the first pressure sample of the production.
  if (mbx.acceleration.gpuWaterESP && hasExternalField)
    throw std::invalid_argument("MBXGPUWaterESP requires bulk water without an external field.");
  if (usesIsotropicMBXPressure())
  {
    const char* full = std::getenv("MBX_GPU_ELECTROSTATICS");
    if (!full || std::string_view(full) != "1")
      throw std::invalid_argument("Set MBX_GPU_ELECTROSTATICS=1 when using GPU isotropic water pressure.");
  }
  if (mbx.flexibleWater && (framework || hasExternalField || tmmc.doTMMC || !mbx.mutualInduction ||
                            mbx.cbmcBlockLength.value_or(0) > 0 || mbx.blockGuestEwald.value_or(false)))
    throw std::invalid_argument(
        "MBXFlexibleWater requires bulk water with mutual induction and fixed-N, "
        "unblocked sampling.");
  for (std::size_t i = 0; i < std::to_underlying(Move::Types::Count); ++i)
  {
    const auto move = static_cast<Move::Types>(i);
    if (mbx.flexibleWater)
    {
      if (move == Move::Types::Translation || move == Move::Types::Rotation || move == Move::Types::BeadDisplacement ||
          move == Move::Types::PartialReinsertionCBMC || move == Move::Types::VolumeChange)
        continue;
    }
    else if (move == Move::Types::Translation || move == Move::Types::Rotation || move == Move::Types::Swap ||
             move == Move::Types::SwapCBMC || move == Move::Types::ReinsertionCBMC || move == Move::Types::Widom ||
             move == Move::Types::HybridMC ||
             (move == Move::Types::VolumeChange && !tmmc.doTMMC && !framework && !hasExternalField))
      continue;
    if (mc_moves_probabilities.getProbability(move) > 0.0 ||
        std::ranges::any_of(components,
                            [move](const Component& c) { return c.mc_moves_probabilities.getProbability(move) > 0.0; }))
      throw std::runtime_error(std::format("Move '{}' is unsupported with MBX", Move::moveNames[i]));
  }
  validateMBXComponentDefinitions();
}

namespace
{
double3x3 alignMinimizationHost(MBXEngine::Host& host, const double3x3& cell)
{
  if (cell.ay == 0.0 && cell.az == 0.0 && cell.bz == 0.0) return double3x3::identity();
  const double3 x = cell.v[0].normalized();
  const double3 z = double3::cross(x, cell.v[1]).normalized();
  const double3x3 frame(x, double3::cross(z, x), z);
  const double3x3 aligned = frame.transpose() * cell;
  host.cell = {aligned.ax, 0.0, 0.0, aligned.bx, aligned.by, 0.0, aligned.cx, aligned.cy, aligned.cz};
  return frame;
}
}  // namespace

void System::prepareMBXMinimizationMeshes()
{
  auto document = parseMBXSettings(mbx.settings, mbx.settingsFilePath);
  auto host = mbxHost();
  alignMinimizationHost(host, simulationBox.cell);
  const auto meshes = MBXEngine::minimizationMeshes(mbx.settings, host);
  mbx.numericalShear = !MBXEngine::symmetricDipoleVirial();
  if (meshes[0][0] > 0) document["MBX"]["grid_fftdim_elec"] = meshes[0];
  if (meshes[1][0] > 0) document["MBX"]["grid_fftdim_disp"] = meshes[1];
  mbx.settings = document.dump();
}

std::string System::mbxMinimizationMeshesJSON() const
{
  const auto cfg = parseMBXSettings(mbx.settings, mbx.settingsFilePath).at("MBX");
  return nlohmann::json{{"electrostatics", cfg.value("grid_fftdim_elec", nlohmann::json::array())},
                        {"dispersion", cfg.value("grid_fftdim_disp", nlohmann::json::array())}}
      .dump();
}

void System::validateMBXMinimization() const
{
  if (!usesMBX()) return;
  if (!mbxAvailable()) throw std::runtime_error("MBX minimization requires RASPA built with -DBUILD_MBX=ON");
  if (Units::unitSystem == Units::System::ReducedUnits)
    throw std::invalid_argument("MBX minimization requires physical RASPA units");
  if (framework || hasExternalField || forceField.computePolarization || !crossLinks.empty() || !polymerLinks.empty() ||
      !reactions.list.empty())
    throw std::invalid_argument(
        "MBX minimization uses the full native MBX molecular potential and requires a box "
        "without a framework, external field, classical polarization, cross-links or reactions");
  if (!mbx.mutualInduction || mbx.cbmcBlockLength.value_or(0) || mbx.useGPUPME)
    throw std::invalid_argument(
        "MBX minimization uses native energy and gradients with full mutual induction; "
        "the MC block and GPU PME modes are unsupported");
  if (mbx.cacheFrameworkField.value_or(false) || mbx.reuseStateEnergy.value_or(false) ||
      mbx.reuseFrameworkSiteFields.value_or(false) || mbx.blockGuestEwald.value_or(false) ||
      mbx.blockDuringEquilibration.value_or(false) || mbx.delayedAcceptanceInput.value_or(false) ||
      mbx.acceleration.gpuCO2ESP || computeZeroLoadingHeatOfAdsorption || hasCustomEnergyBiasConfig())
    throw std::invalid_argument(
        "MC proposal, scalar cache and surrogate options cannot be used for native MBX minimization");
  for (const auto& [name, enabled] : mbx.acceleration.requested)
    if (enabled) throw std::invalid_argument(std::format("MBX minimization does not use the MC option '{}'", name));
  if ((mbx.minimizationGPUWater || mbx.minimizationWaterTerms) &&
      (mbx.minimizationCluster || components.size() != 1 || components.front().name != "h2o"))
    throw std::invalid_argument("MBXMinimizationGPUWater requires a periodic box of pure MB-pol water");
  if (mbx.minimizationCluster)
  {
    const auto config = parseMBXSettings(mbx.settings, mbx.settingsFilePath).at("MBX");
    if (config.contains("box") && (!config.at("box").is_array() || !config.at("box").empty()))
      throw std::invalid_argument(
          "MBXMinimizationBoundary Cluster requires an empty or omitted 'MBX.box' in MBXSettingsFile");
  }
  validateMBXComponentDefinitions(true);
}

void System::validateMBXComponentDefinitions(bool allowFlexible) const
{
  if (!forceField.orientationRows.empty())
  {
    if (!usesMBX() || !framework || components.size() != 1 || !components.front().rigid ||
        components.front().definedAtoms.size() != 3 || mbx.cbmcBlockLength.value_or(0) != 0 || allowFlexible)
      throw std::invalid_argument(
          "Orientational host terms require a single rigid triatomic MBX guest, a framework and m=0");
    const auto& a = components.front().definedAtoms;
    for (const auto& row : forceField.orientationRows)
    {
      const std::size_t nCenter =
          (a[0].first.type == row.center) + (a[1].first.type == row.center) + (a[2].first.type == row.center);
      const std::size_t nTerm =
          (a[0].first.type == row.terminal) + (a[1].first.type == row.terminal) + (a[2].first.type == row.terminal);
      if (nCenter != 1 || nTerm != 2 || row.p[row.angular ? 9 : 4] > forceField.cutOffFrameworkVDW ||
          !std::ranges::any_of(spanOfFrameworkAtoms(), [&](const Atom& site) { return site.type == row.host; }))
        throw std::invalid_argument("Invalid framework angular site mapping or cutoff");
    }
  }
  if (!usesMBX()) return;
  if (mbx.flexibleWater && (components.size() != 1 || components.front().name != "h2o" || components.front().rigid))
    throw std::invalid_argument("MBXFlexibleWater requires one flexible h2o component in MBX order O,H,H.");
  for (const Component& component : components)
  {
    if (component.hasFractionalMolecule || component.fixedLambdaBin)
      throw std::runtime_error("MBX requires integer molecules");
    if (!component.rigid && !mbx.flexibleWater && !allowFlexible)
      throw std::runtime_error(
          std::format("[System MBX validation]: flexible component '{}' requires "
                      "MBXFlexibleWater and the h2o model.",
                      component.name));
    if (mbx.flexibleWater && component.displaceableBeads().size() != 3)
      throw std::invalid_argument(
          "MBXFlexibleWater requires three displaceable sites without rigid fragments "
          "or fixed intramolecular coordinates.");

    // Unregistered monomers use the installed database and the supplied site order.
    const auto model = raspa_mbx::modelTraits(component.name);
    if (!model.known()) continue;
    if (component.definedAtoms.size() != model.atoms)
    {
      throw std::runtime_error(
          std::format("[System MBX validation]: monomer '{}' requires {} physical sites in MBX database order",
                      component.name, model.atoms));
    }
    for (std::size_t site = 0; site < model.atoms; ++site)
    {
      const std::size_t type = static_cast<std::size_t>(component.definedAtoms[site].first.type);
      if (type >= forceField.pseudoAtoms.size() ||
          forceField.pseudoAtoms[type].atomicNumber != model.atomicNumber(site))
      {
        throw std::runtime_error(
            std::format("[System MBX validation]: monomer '{}' site {} must have atomic number {}; "
                        "use C,O,O for co2 and O,H,H for h2o, including coordinate restart files",
                        component.name, site, model.atomicNumber(site)));
      }
    }
  }
}

void System::validateMBXMonteCarloConfiguration(bool transitionMatrixDriver) const
{
  if (!usesMBX()) return;
  validateMBX();
  if (mbx.flexibleWater &&
      components.front().mc_moves_probabilities.getProbability(Move::Types::PartialReinsertionCBMC) > 0.0)
  {
    const auto& water = components.front();
    if (water.numberOfTrialMolecules == 0)
      throw std::invalid_argument("Flexible water CBMC requires NumberOfTrialMolecules >= 1");
    for (const auto& fixed : water.partialReinsertionFixedAtoms)
      if (fixed.size() != 2 || std::min(fixed[0], fixed[1]) != 0 || std::max(fixed[0], fixed[1]) < 1 ||
          std::max(fixed[0], fixed[1]) > 2)
        throw std::invalid_argument("Flexible water CBMC fixes O and one H. Use [0,1] or [0,2].");
  }
  if (mbx.flexibleWater &&
      components.front().mc_moves_probabilities.getProbability(Move::Types::BeadDisplacement) == 0.0)
    throw std::invalid_argument(
        "MC with MBXFlexibleWater requires a positive BeadDisplacementProbability "
        "to sample both O-H lengths and the H-O-H angle.");
  if (tmmc.doTMMC != transitionMatrixDriver)
    throw std::runtime_error("MBX TMMC requires the MonteCarloTransitionMatrix driver");
}

namespace
{
bool reuseMBXEnergies(const System& system);

struct PinnedMBXTrial
{
  const System* owner{};
  MBXEngine::Host host;
  MBXEngine::Configuration kept;
  std::optional<double> retained;
  std::optional<double> pending;
  std::array<double, 9> candidate{};
  // Warm-start content keys of 'kept' and of the pending candidate configuration.
  std::uint64_t key{}, pendingKey{};

  void clearState()
  {
    retained.reset();
    pending.reset();
    key = pendingKey = 0;
  }
};

thread_local PinnedMBXTrial pinnedMBXTrial;

// Content keys of MBX configurations for the accepted-state warm start: a sum over molecules of a strong 64-bit
// mix of (index, nine coordinates), seeded by the cell and the molecule count. An in-place replacement updates a
// key in O(1). A collision only changes the initial PCG iterate, never the converged tolerance.
std::uint64_t mixWarmKey(std::uint64_t z)
{
  z += 0x9e3779b97f4a7c15ull;
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
  return z ^ (z >> 31);
}
std::uint64_t moleculeWarmKey(std::size_t index, const double* xyz)
{
  std::uint64_t h = mixWarmKey(0xd1b54a32d192ed03ull * (index + 1));
  for (std::size_t k = 0; k < 9; ++k) h = mixWarmKey(h ^ std::bit_cast<std::uint64_t>(xyz[k]));
  return h;
}
std::uint64_t cellWarmKey(const std::array<double, 9>& cell, std::size_t molecules)
{
  std::uint64_t h = mixWarmKey(0x8cb92ba72f3d8dd7ull ^ molecules);
  for (const double x : cell) h = mixWarmKey(h ^ std::bit_cast<std::uint64_t>(x));
  return h;
}
std::uint64_t configurationWarmKey(std::span<const double> xyz, const std::array<double, 9>& cell)
{
  const std::size_t n = xyz.size() / 9;
  std::uint64_t key = cellWarmKey(cell, n);
  for (std::size_t i = 0; i < n; ++i) key += moleculeWarmKey(i, xyz.data() + 9 * i);
  return key;
}
}  // namespace

double System::waterDeformationDifference(std::span<const Atom> trial, std::span<const Atom> current) const
{
  // A local proposal energy only. Leave both the target energy and its ledger untouched.
  const auto monomer = [&](std::span<const Atom> atoms)
  {
    if (atoms.size() != 3) throw std::logic_error("Water deformation needs O,H,H");
    std::array<double, 9> xyz{};
    for (std::size_t h = 1; h < 3; ++h)
    {
      const double3 d = simulationBox.applyPeriodicBoundaryConditions(atoms[h].position - atoms[0].position);
      xyz[3 * h] = d.x;
      xyz[3 * h + 1] = d.y;
      xyz[3 * h + 2] = d.z;
    }
    return MBXEngine::waterDeformation(xyz);
  };
  return (monomer(trial) - monomer(current)) / Units::EnergyToKCalPerMol;
}

bool System::beginMBXTrialWindow() const
{
  if (!mbx.acceleration.localMonomerEnergy || !usesMBX() || !mbx.delayedAcceptance || mbx.blockSurrogate ||
      mbx.blockGuestEwaldActive || tmmc.doTMMC || tmmc.joint || components.size() != 1 ||
      (!components[0].rigid && !(mbx.flexibleWater && components[0].name == "h2o")) ||
      components[0].hasFractionalMolecule || components[0].atoms.size() != 3 || !reuseMBXEnergies(*this) ||
      (framework && framework->hasMobileAtoms()) ||
      (components[0].name != "co2" && components[0].name != "co2cm590" && components[0].name != "h2o") ||
      pinnedMBXTrial.owner)
    return false;
  // Isotropic volume moves release the molecular trial window before changing the cell
  // and reopen it with the accepted or restored cell after the decision.
  for (std::size_t i = 0; i < std::to_underlying(Move::Types::Count); ++i)
  {
    const auto move = static_cast<Move::Types>(i);
    // Flexible water submits all three OHH positions, including the two unchanged atoms.
    // Its accepted full energy includes the updated 1B deformation energy.
    if ((mbx.flexibleWater && (move == Move::Types::BeadDisplacement || move == Move::Types::PartialReinsertionCBMC)) ||
        move == Move::Types::Translation || move == Move::Types::Rotation || move == Move::Types::ReinsertionCBMC ||
        move == Move::Types::Swap || move == Move::Types::SwapCBMC || move == Move::Types::VolumeChange)
      continue;
    if (components.front().mc_moves_probabilities.getProbability(move) > 0.0 ||
        mc_moves_probabilities.getProbability(move) > 0.0)
      return false;
  }
  pinnedMBXTrial.host = mbxHost();
  pinnedMBXTrial.clearState();
  pinnedMBXTrial.owner = this;
  if (mbx.engine.performanceTracking) ++mbx.engine.statistics.perfPinWindows;
  return true;
}

bool System::endMBXTrialWindow() const
{
  if (pinnedMBXTrial.owner != this) return false;
  pinnedMBXTrial = {};
  return true;
}

RunningEnergy System::mbxTrialDifference(std::size_t component, std::optional<std::size_t> replacedMolecule,
                                         std::span<const Atom> trial, const RunningEnergy& shortRange,
                                         std::array<double, 7>* terms, std::string* deferredRow) const
{
  Raspa27Scope p27_trial_difference("trial_difference");
  RunningEnergy result;
  result.externalFieldVDW = shortRange.externalFieldVDW;
  result.externalFieldCharge = shortRange.externalFieldCharge;
  result.frameworkMoleculeVDW = shortRange.frameworkMoleculeVDW;
  if (!forceField.orientationRows.empty())
  {
    const auto old = replacedMolecule ? spanOfMolecule(component, *replacedMolecule) : std::span<const Atom>{};
    const auto host = spanOfFrameworkAtoms();
    const bool log = !forceField.logMorseSite.empty();
    if (log) result.hostGuest = shortRange.hostGuest;
    RunningEnergy::HGValues removed{};
    const double addedEnergy = frameworkOrientation(forceField, simulationBox, host, trial, {}, nullptr,
                                                    log ? &result.hostGuestValues() : nullptr);
    const double oldEnergy =
        frameworkOrientation(forceField, simulationBox, host, old, {}, nullptr, log ? &removed : nullptr);
    const double delta = addedEnergy - oldEnergy;
    if (log)
    {
      auto& v = result.hostGuestValues();
      for (std::size_t i = RunningEnergy::XMorse; i <= RunningEnergy::LinkP2; ++i) v[i] -= removed[i];
    }
    result.frameworkMoleculeVDW += delta;
    if (const char* trace = std::getenv("RASPA_VERIFY_ORIENTATION"); trace && std::string_view(trace) == "1")
    {
      const auto gas = spanOfMoleculeAtoms();
      std::vector<Atom> next(gas.begin(), gas.end());
      if (replacedMolecule)
      {
        const auto offset = old.data() - gas.data();
        next.erase(next.begin() + offset, next.begin() + offset + 3);
      }
      next.insert(next.end(), trial.begin(), trial.end());
      const double full = frameworkOrientation(forceField, simulationBox, host, next) -
                          frameworkOrientation(forceField, simulationBox, host, gas);
      const double err = std::abs(full - delta) * Units::EnergyToKCalPerMol;
      std::println(std::cout, "ORIENTATION_CHECK old={} new={} delta_kcal={:.14g} error_kcal={:.12g}", old.size(),
                   trial.size(), delta * Units::EnergyToKCalPerMol, err);
      if (!(isFiniteDouble(err) && err < 1.e-8)) throw std::runtime_error("Inconsistent orientation trial energy");
    }
  }
  // Translation, rotation and regrowth preserve the number and type of sites in the box.
  if (!replacedMolecule || trial.empty())
  {
    auto old = replacedMolecule ? spanOfMolecule(component, *replacedMolecule) : std::span<const Atom>{};
    result.tail = Interactions::computeFrameworkMoleculeTailEnergyDifference(forceField, simulationBox,
                                                                             spanOfFrameworkAtoms(), trial, old)
                      .tail;
  }
  // Both ends must be evaluated by the same physical model, including within a surrogate block.
  // The old-state cache can supply this value even if an accumulated or restored total has drifted.
  auto& window = pinnedMBXTrial;
  // Pair only the current trial with its actual parent. An adjacent energy log entry can be
  // another rejected proposal or pressure probe. The live atoms here still represent the parent.
  auto& diagnostics = mbx.engine.statistics;
  auto& sink = energyTermsLogSink;
  MBXEngine::FieldSplit split;
  auto* splitOutput = result.hostGuest ? &split : nullptr;
  std::array<double, 7> loggedTerms{};
  if (result.hostGuest && !terms) terms = &loggedTerms;
  const auto recordMBXDifference = [&]
  {
    if (!result.hostGuest) return;
    if (!runningEnergies.hostGuest) throw std::runtime_error("Missing retained host-guest energy breakdown");
    for (std::size_t i = 1; i < terms->size(); ++i)
    {
      const auto k = RunningEnergy::MBX2 + i - 1;
      (*result.hostGuest)[k] = (*terms)[i] / Units::EnergyToKCalPerMol - (*runningEnergies.hostGuest)[k];
    }
    recordFieldComponents(*result.hostGuest, split, &*runningEnergies.hostGuest);
  };
  const auto trace = [&](std::size_t previousSamples, std::size_t previousSolves)
  {
    // Trace the actual molecular trial, including pinned evaluations, without altering its energy path.
    if (mbx.flexibleWater && !mbx.acceleration.probing && terms && replacedMolecule && trial.size() == 3)
    {
      const char* enabled = std::getenv("RASPA_MBX_TRACE_FLEX_TRIALS");
      if (enabled && std::string_view(enabled) == "1")
        std::println(std::cerr,
                     "FLEX_TRIAL {} {:.17g} {:.17g} {:.17g} {:.17g} {:.17g} {:.17g} "
                     "{:.17g} {:.17g} {:.17g} {:.17g} {:.17g} {:.17g}",
                     *replacedMolecule, result.potentialEnergy() * Units::EnergyToKCalPerMol,
                     (*terms)[MBXEngine::PermanentElectrostatics], (*terms)[MBXEngine::InducedElectrostatics],
                     trial[0].position.x, trial[0].position.y, trial[0].position.z, trial[1].position.x,
                     trial[1].position.y, trial[1].position.z, trial[2].position.x, trial[2].position.y,
                     trial[2].position.z);
    }
    if (!sink.numerical) return;
    const bool checked = diagnostics.espDeltaU.samples != previousSamples;
    const bool solved = diagnostics.experimentalPCGSolves != previousSolves;
    const auto every = mbx.acceleration.pcgLogEvery;
    const bool traceSolver = every && solved && ++sink.pcgTrials % every == 0;
    if (!checked && !traceSolver) return;
    const double du = result.potentialEnergy() * Units::EnergyToKCalPerMol;
    std::string line = std::format("{},{},{},{},{},{},{:.17g},", sink.phase, sink.cycle, sink.step, component,
                                   diagnostics.espEligible, checked, du);
    if (checked)
      line += std::format("{:.17g},{:.17g},{:.17g},{:.17g},{:.17g},{:.17g},{},", du - diagnostics.espDeltaU.last,
                          diagnostics.espDeltaU.last, diagnostics.espEnergy.last, diagnostics.espPermanent.last,
                          diagnostics.espInduced.last, mbx.acceleration.espWarningThreshold,
                          std::abs(diagnostics.espDeltaU.last) > mbx.acceleration.espWarningThreshold);
    else
      line += ",,,,,,,";
    if (solved)
      line += std::format("{:.17g},{:.17g},", diagnostics.lastTrialResidual2, diagnostics.lastTrialEnergyCorrection);
    else
      line += ",,";
    if (deferredRow)
      *deferredRow = std::move(line);
    else
    {
      std::println(*sink.numerical, "{}direct,,,,,,", line);
      if (!*sink.numerical) throw std::runtime_error("Failed to write " + sink.numericalPath);
      ++sink.rows;
    }
  };
  const auto checkTrial = [&](std::size_t previousSamples, double oldEnergy)
  {
    if (diagnostics.espEnergy.samples == previousSamples) return;
    const auto start = std::chrono::steady_clock::now();
    try
    {
      const auto reference = MBXEngine::referencePME(mbx.settings, mbxHost(), availableBareHostEnergy(mbx),
                                                     mbxConfiguration(spanOfMoleculeAtoms()), mbx.flexibleWater);
      const double parentError =
          oldEnergy * Units::EnergyToKCalPerMol - MBXEngine::retainedEnergy(reference, mbx.flexibleWater);
      const double error = diagnostics.espEnergy.last - parentError;
      if (!isFiniteDouble(error)) throw std::runtime_error("non-finite trial error in ESP validation");
      diagnostics.espDeltaU.observe(error, mbx.acceleration.espWarningThreshold);
      if (std::abs(error) > mbx.acceleration.espWarningThreshold && diagnostics.espDeltaU.aboveThreshold == 1)
        std::println(std::cerr,
                     "MBX ESP validation warning: signed trial delta U error {:.9e} kcal/mol exceeds "
                     "the absolute threshold {:.9e} kcal/mol",
                     error, mbx.acceleration.espWarningThreshold);
    }
    catch (const std::exception& e)
    {
      if (++diagnostics.espReferenceFailures == 1)
        std::println(std::cerr, "MBX ESP validation warning: CPU PME reference failed ({})", e.what());
    }
    diagnostics.espReferenceSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  };
  if (window.owner == this && component == 0 && replacedMolecule && trial.size() == 3)
  {
    if (mbx.engine.performanceTracking) ++mbx.engine.statistics.perfPinnedQueries;
    if (!window.retained)
    {
      window.kept = mbxConfiguration(spanOfMoleculeAtoms());
      const auto molecules = static_cast<int>(window.kept.xyz.size() / 9);
      window.key = configurationWarmKey(window.kept.xyz, window.host.cell);
      const MBXWarmKey self{window.key, window.key, molecules, -1, -1};
      window.retained = mbxEnergyPrepared(0, {}, {}, nullptr, false, &window.host, &window.kept, &self);
    }
    if (*replacedMolecule >= window.kept.xyz.size() / 9)
      throw std::out_of_range("MBX trial molecule is outside the pinned configuration");
    auto xyz = window.kept.xyz.begin() + 9 * *replacedMolecule;
    std::array<double, 9> saved;
    std::copy_n(xyz, 9, saved.begin());
    for (std::size_t i = 0; i < 3; ++i)
    {
      window.candidate[3 * i] = trial[i].position.x;
      window.candidate[3 * i + 1] = trial[i].position.y;
      window.candidate[3 * i + 2] = trial[i].position.z;
    }
    const auto previousSamples = diagnostics.espEnergy.samples;
    const auto previousPairs = diagnostics.espDeltaU.samples;
    const auto previousSolves = diagnostics.experimentalPCGSolves;
    std::copy(window.candidate.begin(), window.candidate.end(), xyz);
    const auto molecule = static_cast<int>(*replacedMolecule);
    window.pendingKey = window.key - moleculeWarmKey(*replacedMolecule, saved.data()) +
                        moleculeWarmKey(*replacedMolecule, window.candidate.data());
    const MBXWarmKey moveKey{window.key, window.pendingKey, static_cast<int>(window.kept.xyz.size() / 9), molecule,
                             molecule};
    try
    {
      window.pending = mbxEnergyPrepared(component, replacedMolecule, trial, terms, false, &window.host, &window.kept,
                                         &moveKey, splitOutput);
    }
    catch (...)
    {
      std::copy(saved.begin(), saved.end(), xyz);
      window.clearState();
      throw;
    }
    std::copy(saved.begin(), saved.end(), xyz);
    result.mbxEnergy = *window.pending - *window.retained;
    recordMBXDifference();
    if (mbx.acceleration.espValidationEvery) checkTrial(previousSamples, *window.retained);
    trace(previousPairs, previousSolves);
    return result;
  }
  // Population-changing proposals re-establish the exact parent from live atoms.
  if (window.owner == this) window.clearState();
  const double oldMBXEnergy = mbxEnergy();
  const auto previousSamples = diagnostics.espEnergy.samples;
  const auto previousPairs = diagnostics.espDeltaU.samples;
  const auto previousSolves = diagnostics.experimentalPCGSolves;
  result.mbxEnergy =
      mbxEnergyPrepared(component, replacedMolecule, trial, terms, false, nullptr, nullptr, nullptr, splitOutput) -
      oldMBXEnergy;
  recordMBXDifference();
  if (mbx.acceleration.espValidationEvery) checkTrial(previousSamples, oldMBXEnergy);
  trace(previousPairs, previousSolves);
  return result;
}

void System::configureMBX(const std::string& path)
{
  if (!mbxAvailable()) throw std::runtime_error("UseMBX requires RASPA built with -DBUILD_MBX=ON");
  if (mbx.useGPUPME) MBXEngine::requireGPUPME();
  std::ifstream input(path, std::ios::binary);
  if (!input) throw std::runtime_error("Could not open MBXSettingsFile '" + path + "'");
  std::ostringstream buffer;
  buffer << input.rdbuf();
  std::string settings = std::move(buffer).str();
  if (!input || !buffer || settings.empty()) throw std::runtime_error("Could not read MBX settings");
  mbx.settingsFilePath = path;
  mbx.settings = mbxSettingsWithOverrides(std::move(settings));
  refreshMBXFrameworkEnergy();
}

void System::refreshMBXFrameworkEnergy()
{
  // The number is the energy of the bare host again, if its evaluation had been put off: once it has been evaluated,
  // and not before. An evaluation that throws leaves the zero that stands in its place, and the flag that says so
  // (it was cleared first, and the zero then passed for the energy, in the evaluations and in a restart file).
  if (!framework)
  {
    mbx.frameworkPermanentEnergy = 0.0;
    mbx.frameworkPermanentEnergyDeferred = false;
    mbx.frameworkPermanentEnergyValid = true;
    mbx.frameworkEnergyHostCell = {};
    mbx.frameworkEnergyHostXYZ.clear();
    return;
  }
  const MBXEngine::Host currentHost = mbxHost();
  mbx.frameworkPermanentEnergy = mbx.engine.bareHostEnergy(mbx.settings, currentHost);
  mbx.frameworkPermanentEnergyDeferred = false;
  mbx.frameworkEnergyHostCell = currentHost.cell;
  mbx.frameworkEnergyHostXYZ = currentHost.xyz;
  mbx.frameworkPermanentEnergyValid = true;
}

void System::ensureCurrentMBXFrameworkEnergy(const MBXEngine::Host& currentHost) const
{
  if (uffHost)
  {
    return;
  }
  if (!framework)
  {
    mbx.frameworkPermanentEnergy = 0.0;
    mbx.frameworkPermanentEnergyValid = true;
    return;
  }
  if (mbx.frameworkPermanentEnergyValid && mbx.frameworkEnergyHostCell == currentHost.cell &&
      mbx.frameworkEnergyHostXYZ == currentHost.xyz)
  {
    return;
  }
  if (!mbx.frameworkPermanentEnergyValid && !framework->hasMobileAtoms())
  {
    // Restored rigid-framework checkpoint: latch current host coordinates without re-evaluating bareHostEnergy.
    mbx.frameworkEnergyHostCell = currentHost.cell;
    mbx.frameworkEnergyHostXYZ = currentHost.xyz;
    mbx.frameworkPermanentEnergyValid = true;
    return;
  }
  mbx.frameworkPermanentEnergy = mbx.engine.bareHostEnergy(mbx.settings, currentHost);
  mbx.frameworkEnergyHostCell = currentHost.cell;
  mbx.frameworkEnergyHostXYZ = currentHost.xyz;
  mbx.frameworkPermanentEnergyValid = true;
}

MBXEngine::Host System::mbxHost() const
{
  MBXEngine::Host host;
  for (std::size_t i = 0; i < 3; ++i)
  {
    for (std::size_t j = 0; j < 3; ++j) host.cell[3 * i + j] = simulationBox.cell.mm[i][j];
  }
  if (!framework) return host;
  const std::span<const Atom> frameworkAtoms = spanOfFrameworkAtoms();
  host.xyz.reserve(3 * frameworkAtoms.size());
  host.charges.reserve(frameworkAtoms.size());
  for (const Atom& atom : frameworkAtoms)
  {
    host.xyz.insert(host.xyz.end(), {atom.position.x, atom.position.y, atom.position.z});
    host.charges.push_back(atom.charge);
  }
  return host;
}

MBXEngine::Configuration System::mbxConfiguration(std::span<const Atom> atoms, std::size_t component,
                                                  std::optional<std::size_t> replacedMolecule,
                                                  std::span<const Atom> trial) const
{
  if ((replacedMolecule || !trial.empty()) && component >= components.size())
    throw std::out_of_range("MBX trial component is outside the system");
  if (replacedMolecule && *replacedMolecule >= numberOfMoleculesPerComponent.at(component))
    throw std::out_of_range("MBX trial molecule is outside the component");
  if (!trial.empty() && trial.size() != components[component].atoms.size())
  {
    throw std::runtime_error(std::format("[MBX]: component '{}' expects {} atoms per monomer, received {}",
                                         components[component].name, components[component].atoms.size(),
                                         trial.size()));
  }

  MBXEngine::Configuration configuration;
  configuration.xyz.reserve(3 * (atoms.size() + trial.size()));
  const auto append = [&configuration](std::span<const Atom> molecule)
  {
    for (const Atom& atom : molecule)
    {
      configuration.xyz.insert(configuration.xyz.end(), {atom.position.x, atom.position.y, atom.position.z});
    }
  };

  // The trial takes the place of the molecule it replaces and an inserted molecule comes behind the last one of
  // its component, where the system puts them when the move is accepted: the configuration of an accepted trial
  // is the configuration of the system afterwards.
  std::size_t offset = 0;
  for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
  {
    const std::size_t size = components[componentId].atoms.size();
    const std::size_t count = numberOfMoleculesPerComponent[componentId];
    if (offset > atoms.size() || (size != 0 && count > (atoms.size() - offset) / size))
    {
      throw std::runtime_error(std::format("[MBX]: molecule atom storage is too short for component '{}'",
                                           components[componentId].name));
    }
    std::size_t numberOfMolecules = 0;
    for (std::size_t molecule = 0; molecule < count; ++molecule)
    {
      const bool replaced = componentId == component && replacedMolecule == molecule;
      if (replaced && trial.empty()) continue;
      append(replaced ? trial : atoms.subspan(offset + molecule * size, size));
      ++numberOfMolecules;
    }
    if (componentId == component && !replacedMolecule && !trial.empty())
    {
      append(trial);
      ++numberOfMolecules;
    }
    offset += size * count;
    if (numberOfMolecules == 0) continue;

    // the RASPA-MBX settings and database name an MBX site by the number of the RASPA pseudo-atom type
    std::vector<std::string> siteNames(size);
    for (std::size_t site = 0; site < size; ++site)
    {
      siteNames[site] = std::to_string(static_cast<std::size_t>(components[componentId].atoms[site].type));
    }
    configuration.runs.push_back({components[componentId].name, std::move(siteNames), numberOfMolecules});
  }
  if (offset != atoms.size())
  {
    throw std::runtime_error(
        std::format("[MBX]: molecule atom storage has {} unaccounted atoms", atoms.size() - offset));
  }
  return configuration;
}

namespace
{
bool blockUsesHostField(const System& system)
{
  static const bool fromEnvironment = []
  {
    const char* value = std::getenv("RASPA_MBX_HOST_CACHE");
    return value && std::string_view(value) == "1";
  }();
  return system.mbx.cacheFrameworkField.value_or(fromEnvironment);
}

bool reuseMBXEnergies(const System& system)
{
  static const bool fromEnvironment = []
  {
    const char* value = std::getenv("RASPA_MBX_OLD_CACHE");
    return !value || std::string_view(value) == "1";
  }();
  return system.mbx.reuseStateEnergy.value_or(fromEnvironment);
}

std::string guestEwaldIneligibility(const System& system, const MBXEngine::Host& host)
{
  if (!system.usesMBX()) return "MBX is not configured";
  if (!system.mbx.mutualInduction) return "the target has no mutual induction";
  if (system.components.size() != 1) return "the system does not have exactly one component";
  const Component& c = system.components.front();
  if (!c.rigid || c.atoms.size() != 3 || (c.name != "co2" && (system.framework || c.name != "h2o")))
    return "the guest is not rigid MBX CO2 or bulk MB-pol water";
  if (!system.framework && system.hasExternalField) return "the bulk box has an external field";
  if (system.framework &&
      (system.framework->hasMobileAtoms() || system.spanOfFrameworkAtoms().empty() || !blockUsesHostField(system)))
    return "the framework field cache is off or the framework is not fixed";
  MBXEngine::Configuration molecule;
  MBXEngine::Run run{c.name, {}, 1};
  for (const Atom& atom : c.atoms)
  {
    run.siteNames.push_back(std::to_string(static_cast<std::size_t>(atom.type)));
    molecule.xyz.insert(molecule.xyz.end(), {atom.position.x, atom.position.y, atom.position.z});
  }
  molecule.runs.push_back(std::move(run));
  return system.mbx.engine.prepareGuestEwald(system.mbx.settings, host, molecule, system.mbx.useGPUPME);
}
}  // namespace

std::string System::mbxGuestEwaldIneligibility() const { return guestEwaldIneligibility(*this, mbxHost()); }

MBXGuestEwaldGap System::mbxGuestEwaldGap() const
{
  const auto host = mbxHost();
  if (const auto reason = guestEwaldIneligibility(*this, host); !reason.empty()) throw std::runtime_error(reason);
  const auto configuration = mbxConfiguration(spanOfMoleculeAtoms());
  const MBXEngine::Options options{
      .hostField = blockUsesHostField(*this),
      .reuseSiteFields = mbx.reuseFrameworkSiteFields.value_or(false),
      .reuseEnergies = reuseMBXEnergies(*this),
      .gpuPME = mbx.useGPUPME,
      .flexibleWater = mbx.flexibleWater,
      .gpuFlexibleWaterElectrostatics = mbx.gpuFlexibleWaterElectrostatics,
      .localWaterClusters = mbx.acceleration.localWaterClusters,
      .gpuWaterTwoBody = mbx.acceleration.gpuWaterTwoBody,
      .gpuWaterTwoBodyRebuilds = mbx.acceleration.gpuWaterTwoBodyRebuilds,
      .waterTrimerCache = mbx.acceleration.waterTrimerCache,
      .localCO2Clusters = mbx.acceleration.localCO2Clusters,
      .genericLocalClusters = mbx.acceleration.genericLocalClusters,
      .genericElectrostatics = mbx.acceleration.genericElectrostatics,
      .generatedPIPs = mbx.acceleration.generatedPIPs,
      .mixedMolecularPCG = mbx.acceleration.mixedMolecularPCG,
      .gpuMixedDipoleField = mbx.acceleration.gpuMixedDipoleField,
      .acceptedDimerCache = mbx.acceleration.acceptedDimerCache,
      .gpuAcceptedDimerCache = mbx.acceleration.gpuAcceptedDimerCache,
      .localRealDispersion = mbx.acceleration.localRealDispersion,
      .gpuLocalRealDispersion = mbx.acceleration.gpuLocalRealDispersion,
      .gpuRigidWaterDispersionRebuilds = mbx.acceleration.gpuRigidWaterDispersionRebuilds,
      .profileRealDispersion = mbx.acceleration.profileRealDispersion,
      .verifyLocalRealDispersion = mbx.acceleration.verifyLocalRealDispersion,
      .gpuReciprocalDispersion = mbx.acceleration.gpuReciprocalDispersion,
      .gpuCO2Trimers = mbx.acceleration.gpuCO2Trimers,
      .dimerModelCutoff = mbx.acceleration.dimerModelCutoff,
      .dimerLinearSearch = mbx.acceleration.dimerLinearSearch,
      .gpuDimerList = mbx.acceleration.gpuDimerList,
      .gpuIncrementalDimerSum = mbx.acceleration.gpuIncrementalDimerSum,
      .dimerSkipHostPairRecords = mbx.acceleration.dimerSkipHostPairRecords,
      .gpuCompactDimerList = mbx.acceleration.gpuCompactDimerList,
      .gpuInductionMolecularPCG = mbx.acceleration.gpuInductionMolecularPCG,
      .gpuFP32DefectCorrection = mbx.acceleration.gpuFP32DefectCorrection,
      .gpuHylleraasEnergy = mbx.acceleration.gpuHylleraasEnergy,
      .espValidationEvery = mbx.acceleration.espValidationEvery,
      .espWarningThreshold = mbx.acceleration.espWarningThreshold,
      .gpuInductionStreamOverlap = mbx.acceleration.gpuInductionStreamOverlap,
      .gpuInductionGeometryGuess = mbx.acceleration.gpuInductionGeometryGuess,
      .gpuInductionGraph = mbx.acceleration.gpuInductionGraph,
      .gpuInductionPollInterval = mbx.acceleration.gpuInductionPollInterval,
      .gpuWaterTrimers = mbx.acceleration.gpuWaterTrimers,
      .gpuCO2ESP = mbx.acceleration.gpuCO2ESP,
      .gpuCO2PairTensorReuse = mbx.acceleration.gpuCO2PairTensorReuse,
      .gpuCO2PermanentPairReuse = mbx.acceleration.gpuCO2PermanentPairReuse,
      .gpuCO2PCGFusion = mbx.acceleration.gpuCO2PCGFusion,
      .gpuCO2DampingTable = mbx.acceleration.gpuCO2DampingTable,
      .gpuBulkCO2Electrostatics = mbx.acceleration.gpuBulkCO2Electrostatics,
      .gpuWaterDampingTable = mbx.acceleration.gpuWaterDampingTable,
      .gpuPrelayoutInfluence = mbx.acceleration.gpuPrelayoutInfluence,
      .gpuInductionGraphReuse = mbx.acceleration.gpuInductionGraphReuse,
      .waterTrimerIncidentList = mbx.acceleration.waterTrimerIncidentList,
      .gpuWaterTrimerParallelPIP = mbx.acceleration.gpuWaterTrimerParallelPIP,
      .gpuPackedTermResults = mbx.acceleration.gpuPackedTermResults,
      .gpuFusedDimerRows = mbx.acceleration.gpuFusedDimerRows,
      .localMonomerEnergy = mbx.acceleration.localMonomerEnergy,
      .gpuWaterPairTensorReuse = mbx.acceleration.gpuWaterPairTensorReuse,
      .gpuWaterPermanentPairReuse = mbx.acceleration.gpuWaterPermanentPairReuse,
      .gpuInductionWarmStart = mbx.acceleration.gpuInductionWarmStart,
      .gpuInductionDeviceConvergence = mbx.acceleration.gpuInductionDeviceConvergence,
      .gpuInductionBlockCache = mbx.acceleration.gpuInductionBlockCache,
      .gpuWaterElectrostaticNeighborList = mbx.acceleration.gpuWaterElectrostaticNeighborList,
      .gpuOptimizedPMEInterpolation = mbx.acceleration.gpuOptimizedPMEInterpolation,
      .gpuWaterPMEFirst = mbx.acceleration.gpuWaterPMEFirst,
      .gpuWaterPolarizableSitesOnly = mbx.acceleration.gpuWaterPolarizableSitesOnly,
      .gpuWaterConcurrentPIP = mbx.acceleration.gpuWaterConcurrentPIP,
      .gpuWaterPCGFusion = mbx.acceleration.gpuWaterPCGFusion,
      .gpuWaterDimerWarps = mbx.acceleration.gpuWaterDimerWarps,
      .gpuResidentWaterState = mbx.acceleration.gpuResidentWaterState,
      .gpuWaterEvaluationGraph = mbx.acceleration.gpuWaterEvaluationGraph,
      .gpuWaterTrialRollback = mbx.acceleration.gpuWaterTrialRollback,
      .gpuWaterIncrementalField = mbx.acceleration.gpuWaterIncrementalField,
      .gpuWaterESP = mbx.acceleration.gpuWaterESP,
      .gpuInductionConditionalGraph = mbx.acceleration.gpuInductionConditionalGraph,
      .gpuWaterPermanentFieldOverlap = mbx.acceleration.gpuWaterPermanentFieldOverlap,
      .gpuInductionNeighborPreconditioner = mbx.acceleration.gpuInductionNeighborPreconditioner,
      .gpuWaterCuFFTDx = mbx.acceleration.gpuWaterCuFFTDx,
      .gpuWaterMixedGuess = mbx.acceleration.gpuWaterMixedGuess,
      .gpuWaterESPGuess = mbx.acceleration.gpuWaterESPGuess,
      .gpuRealSpaceCellList = mbx.acceleration.gpuRealSpaceCellList,
      .gpuOverlapNonElectrostatics = mbx.acceleration.gpuOverlapNonElectrostatics,
      .overlapPolicySpecified = mbx.acceleration.overlapPolicySpecified,
      .gpuInductionBatchedChecks = mbx.acceleration.gpuInductionBatchedChecks,
      .gpuCO2SplineReuse = mbx.acceleration.gpuCO2SplineReuse};
  MBXGuestEwaldGap result;
  const auto full =
      mbx.engine.energy(mbx.settings, host, availableBareHostEnergy(mbx), configuration, options, &result.hostGuestMBX);
  const auto [guest, hostEnergy] = mbx.engine.guestEwaldEndpoint(configuration);
  result.induction = full[MBXEngine::InducedElectrostatics];
  result.permanent = full[MBXEngine::PermanentElectrostatics];
  result.guestGuestDirect = guest;
  result.hostGuestReference = hostEnergy;
  result.guestGuestPME = result.permanent - result.hostGuestMBX;
  result.gap = result.permanent + result.induction - hostEnergy - guest;
  return result;
}

double System::mbxEnergy(std::size_t component, std::optional<std::size_t> replacedMolecule,
                         std::span<const Atom> trial, std::array<double, 7>* terms, bool directPolarizationOnly) const
{
  return mbxEnergyPrepared(component, replacedMolecule, trial, terms, directPolarizationOnly, nullptr, nullptr);
}

MBXEngine::Options System::mbxScalarOptions(bool directPolarizationOnly) const
{
  MBXEngine::Options options{.withoutInduction = mbx.blockSurrogate || !mbx.mutualInduction || directPolarizationOnly,
                             .hostField = blockUsesHostField(*this),
                             .reuseSiteFields = mbx.reuseFrameworkSiteFields.value_or(false),
                             .reuseEnergies = reuseMBXEnergies(*this),
                             .gpuPME = mbx.useGPUPME,
                             .flexibleWater = mbx.flexibleWater,
                             .gpuFlexibleWaterElectrostatics = mbx.gpuFlexibleWaterElectrostatics,
                             .localWaterClusters = mbx.acceleration.localWaterClusters,
                             .gpuWaterTwoBody = mbx.acceleration.gpuWaterTwoBody,
                             .gpuWaterTwoBodyRebuilds = mbx.acceleration.gpuWaterTwoBodyRebuilds,
                             .waterTrimerCache = mbx.acceleration.waterTrimerCache,
                             .localCO2Clusters = mbx.acceleration.localCO2Clusters,
                             .genericLocalClusters = mbx.acceleration.genericLocalClusters,
                             .genericElectrostatics = mbx.acceleration.genericElectrostatics,
                             .generatedPIPs = mbx.acceleration.generatedPIPs,
                             .mixedMolecularPCG = mbx.acceleration.mixedMolecularPCG,
                             .gpuMixedDipoleField = mbx.acceleration.gpuMixedDipoleField,
                             .acceptedDimerCache = mbx.acceleration.acceptedDimerCache,
                             .gpuAcceptedDimerCache = mbx.acceleration.gpuAcceptedDimerCache,
                             .localRealDispersion = mbx.acceleration.localRealDispersion,
                             .gpuLocalRealDispersion = mbx.acceleration.gpuLocalRealDispersion,
                             .gpuRigidWaterDispersionRebuilds = mbx.acceleration.gpuRigidWaterDispersionRebuilds,
                             .profileRealDispersion = mbx.acceleration.profileRealDispersion,
                             .verifyLocalRealDispersion = mbx.acceleration.verifyLocalRealDispersion,
                             .gpuReciprocalDispersion = mbx.acceleration.gpuReciprocalDispersion,
                             .gpuCO2Trimers = mbx.acceleration.gpuCO2Trimers,
                             .dimerModelCutoff = mbx.acceleration.dimerModelCutoff,
                             .dimerLinearSearch = mbx.acceleration.dimerLinearSearch,
                             .gpuDimerList = mbx.acceleration.gpuDimerList,
                             .gpuIncrementalDimerSum = mbx.acceleration.gpuIncrementalDimerSum,
                             .dimerSkipHostPairRecords = mbx.acceleration.dimerSkipHostPairRecords,
                             .gpuCompactDimerList = mbx.acceleration.gpuCompactDimerList,
                             .gpuInductionMolecularPCG = mbx.acceleration.gpuInductionMolecularPCG,
                             .gpuFP32DefectCorrection = mbx.acceleration.gpuFP32DefectCorrection,
                             .gpuHylleraasEnergy = mbx.acceleration.gpuHylleraasEnergy,
                             .espValidationEvery = mbx.acceleration.espValidationEvery,
                             .espWarningThreshold = mbx.acceleration.espWarningThreshold,
                             .gpuInductionStreamOverlap = mbx.acceleration.gpuInductionStreamOverlap,
                             .gpuInductionGeometryGuess = mbx.acceleration.gpuInductionGeometryGuess,
                             .gpuInductionGraph = mbx.acceleration.gpuInductionGraph,
                             .gpuInductionPollInterval = mbx.acceleration.gpuInductionPollInterval,
                             .gpuWaterTrimers = mbx.acceleration.gpuWaterTrimers,
                             .gpuCO2ESP = mbx.acceleration.gpuCO2ESP,
                             .gpuCO2PairTensorReuse = mbx.acceleration.gpuCO2PairTensorReuse,
                             .gpuCO2PermanentPairReuse = mbx.acceleration.gpuCO2PermanentPairReuse,
                             .gpuCO2PCGFusion = mbx.acceleration.gpuCO2PCGFusion,
                             .gpuCO2DampingTable = mbx.acceleration.gpuCO2DampingTable,
                             .gpuBulkCO2Electrostatics = mbx.acceleration.gpuBulkCO2Electrostatics,
                             .gpuWaterDampingTable = mbx.acceleration.gpuWaterDampingTable,
                             .gpuPrelayoutInfluence = mbx.acceleration.gpuPrelayoutInfluence,
                             .gpuInductionGraphReuse = mbx.acceleration.gpuInductionGraphReuse,
                             .waterTrimerIncidentList = mbx.acceleration.waterTrimerIncidentList,
                             .gpuWaterTrimerParallelPIP = mbx.acceleration.gpuWaterTrimerParallelPIP,
                             .gpuPackedTermResults = mbx.acceleration.gpuPackedTermResults,
                             .gpuFusedDimerRows = mbx.acceleration.gpuFusedDimerRows,
                             .localMonomerEnergy = mbx.acceleration.localMonomerEnergy,
                             .gpuWaterPairTensorReuse = mbx.acceleration.gpuWaterPairTensorReuse,
                             .gpuWaterPermanentPairReuse = mbx.acceleration.gpuWaterPermanentPairReuse,
                             .gpuInductionWarmStart = mbx.acceleration.gpuInductionWarmStart,
                             .gpuInductionDeviceConvergence = mbx.acceleration.gpuInductionDeviceConvergence,
                             .gpuInductionBlockCache = mbx.acceleration.gpuInductionBlockCache,
                             .gpuWaterElectrostaticNeighborList = mbx.acceleration.gpuWaterElectrostaticNeighborList,
                             .gpuOptimizedPMEInterpolation = mbx.acceleration.gpuOptimizedPMEInterpolation,
                             .gpuWaterPMEFirst = mbx.acceleration.gpuWaterPMEFirst,
                             .gpuWaterPolarizableSitesOnly = mbx.acceleration.gpuWaterPolarizableSitesOnly,
                             .gpuWaterConcurrentPIP = mbx.acceleration.gpuWaterConcurrentPIP,
                             .gpuWaterPCGFusion = mbx.acceleration.gpuWaterPCGFusion,
                             .gpuWaterDimerWarps = mbx.acceleration.gpuWaterDimerWarps,
                             .gpuResidentWaterState = mbx.acceleration.gpuResidentWaterState,
                             .gpuWaterEvaluationGraph = mbx.acceleration.gpuWaterEvaluationGraph,
                             .gpuWaterTrialRollback = mbx.acceleration.gpuWaterTrialRollback,
                             .gpuWaterIncrementalField = mbx.acceleration.gpuWaterIncrementalField,
                             .gpuWaterESP = mbx.acceleration.gpuWaterESP,
                             .gpuInductionConditionalGraph = mbx.acceleration.gpuInductionConditionalGraph,
                             .gpuWaterPermanentFieldOverlap = mbx.acceleration.gpuWaterPermanentFieldOverlap,
                             .gpuInductionNeighborPreconditioner = mbx.acceleration.gpuInductionNeighborPreconditioner,
                             .gpuWaterCuFFTDx = mbx.acceleration.gpuWaterCuFFTDx,
                             .gpuWaterMixedGuess = mbx.acceleration.gpuWaterMixedGuess,
                             .gpuWaterESPGuess = mbx.acceleration.gpuWaterESPGuess,
                             .gpuRealSpaceCellList = mbx.acceleration.gpuRealSpaceCellList,
                             .gpuOverlapNonElectrostatics = mbx.acceleration.gpuOverlapNonElectrostatics,
                             .overlapPolicySpecified = mbx.acceleration.overlapPolicySpecified,
                             .gpuInductionBatchedChecks = mbx.acceleration.gpuInductionBatchedChecks,
                             .gpuCO2SplineReuse = mbx.acceleration.gpuCO2SplineReuse};
  return options;
}

double System::mbxEnergyPrepared(std::size_t component, std::optional<std::size_t> replacedMolecule,
                                 std::span<const Atom> trial, std::array<double, 7>* terms, bool directPolarizationOnly,
                                 const MBXEngine::Host* preparedHost, const MBXEngine::Configuration* prepared,
                                 const MBXWarmKey* warm, MBXEngine::FieldSplit* split) const
{
  std::optional<Raspa27Scope> call;
  if (!prepared) call.emplace("mbx_call");
  auto options = mbxScalarOptions(directPolarizationOnly);
  options.fieldSplit = split;
  std::optional<MBXEngine::Host> freshHost;
  std::optional<MBXEngine::Configuration> freshConfiguration;
  const auto& host = preparedHost ? *preparedHost : freshHost.emplace(mbxHost());
  const auto& next =
      prepared
          ? *prepared
          : freshConfiguration.emplace(mbxConfiguration(spanOfMoleculeAtoms(), component, replacedMolecule, trial));
  // The pinned configuration may already contain the trial. Trial rollback reads the retained atoms to
  // disambiguate rejection, memo hits and interleaved energy requests. The warm start uses content keys.
  std::optional<MBXEngine::Configuration> acceptedWater;
  if (options.gpuWaterTrialRollback && replacedMolecule && trial.size() == 3 && !options.withoutInduction)
  {
    acceptedWater.emplace(mbxConfiguration(spanOfMoleculeAtoms()));
    if (acceptedWater->xyz.size() == next.xyz.size()) options.acceptedWaterXYZ = acceptedWater->xyz.data();
  }
  // Content keys identify the accepted parent and this configuration, so a saved PCG solution is reused only
  // after the MC chain reached it (never after a rejection, memo hit or interleaved request).
  if (options.gpuInductionWarmStart && !options.withoutInduction && !mbx.blockGuestEwaldActive)
  {
    if (warm)
    {
      options.warmParent = warm->parent;
      options.warmToken = warm->token;
      options.warmParentMolecules = warm->parentMolecules;
      options.warmRemoved = warm->removed;
      options.warmAdded = warm->added;
    }
    else if (next.xyz.size() % 9 == 0 &&
             std::ranges::all_of(components, [](const Component& c) { return c.atoms.size() == 3; }))
    {
      const auto atoms = spanOfMoleculeAtoms();
      const std::size_t parentMolecules = atoms.size() / 3;
      std::uint64_t parent = cellWarmKey(host.cell, parentMolecules);
      std::array<double, 9> molecule{};
      for (std::size_t i = 0; i < parentMolecules; ++i)
      {
        for (std::size_t a = 0; a < 3; ++a)
        {
          const double3 r = atoms[3 * i + a].position;
          molecule[3 * a] = r.x;
          molecule[3 * a + 1] = r.y;
          molecule[3 * a + 2] = r.z;
        }
        parent += moleculeWarmKey(i, molecule.data());
      }
      std::size_t offset = 0;
      for (std::size_t c = 0; c < component && c < numberOfMoleculesPerComponent.size(); ++c)
        offset += numberOfMoleculesPerComponent[c];
      const int count = component < numberOfMoleculesPerComponent.size()
                            ? static_cast<int>(numberOfMoleculesPerComponent[component])
                            : 0;
      int removed = -1, added = -1;
      if (replacedMolecule) removed = static_cast<int>(offset + *replacedMolecule);
      if (replacedMolecule && !trial.empty()) added = removed;
      if (!replacedMolecule && !trial.empty()) added = static_cast<int>(offset) + count;
      options.warmParent = parent;
      options.warmToken = configurationWarmKey(next.xyz, host.cell);
      options.warmParentMolecules = static_cast<int>(parentMolecules);
      options.warmRemoved = removed;
      options.warmAdded = added;
    }

    // An evaluation of the accepted state itself (no trial molecule) starts cold for every topology: seeding it
    // from its own cached solution would return a value that differs from the accepted energy at the level of
    // the solver tolerance (for example with MBXReuseStateEnergy off). The cold solve still populates the cache.
    if (options.warmAdded < 0 && options.warmRemoved < 0)
    {
      options.warmParent = 0;
    }
    // An in-place water trial preserves the site's identity. Reuse its full
    // accepted correction as an initial guess, including the reciprocal field.
    // Keep both content keys and the exact PCG stopping criterion unchanged.
    else if (!framework && !hasExternalField && components.size() == 1 && components.front().name == "h2o" &&
             (components.front().rigid || mbx.flexibleWater) && options.warmParentMolecules >= 0 &&
             next.xyz.size() == 9 * static_cast<std::size_t>(options.warmParentMolecules) && options.warmAdded >= 0 &&
             options.warmAdded == options.warmRemoved)
    {
      options.warmRemoved = -1;
      options.warmAdded = -1;
    }
  }
  if (mbx.blockGuestEwaldActive && !directPolarizationOnly)
  {
    // The rigid template determines the MB-pol charges, including when the live molecule coordinates have not changed.
    if (const auto reason = guestEwaldIneligibility(*this, host); !reason.empty()) throw std::runtime_error(reason);
    if (!replacedMolecule && trial.empty())
      options.guestEwaldPermanent = mbx.engine.guestEwaldTrial(next, next, {}, {});
    else
    {
      std::vector<double> added;
      for (const Atom& atom : trial) added.insert(added.end(), {atom.position.x, atom.position.y, atom.position.z});
      options.guestEwaldPermanent =
          mbx.engine.guestEwaldTrial(mbxConfiguration(spanOfMoleculeAtoms()), next, replacedMolecule, added);
    }
  }
  ensureCurrentMBXFrameworkEnergy(host);
  // While the energy of the bare host is deferred a zero stands in its place, and MBX is told so: it refuses an
  // evaluation that would subtract it. (A value that is not a number stood there before; the flags of this file
  // do not allow one to be passed on.)
  options.bareHostEnergyDeferred = mbx.frameworkPermanentEnergyDeferred;
  const auto result = mbx.engine.energy(mbx.settings, host, mbx.frameworkPermanentEnergy, next, options);
  if (terms) *terms = result;
  return MBXEngine::retainedEnergy(result, mbx.flexibleWater) / Units::EnergyToKCalPerMol;
}

std::optional<double> System::waterIsotropicMBXVirial(double logVolumeStep, std::string_view& backend) const
{
  const bool rigidWater = !mbx.flexibleWater && components.size() == 1 && components.front().rigid;
  if (!usesMBX() || !mbx.mutualInduction || framework || hasExternalField || components.size() != 1 ||
      components.front().name != "h2o" ||
      (!mbx.flexibleWater && !(rigidWater && (mbx.acceleration.gpuWaterESP || mbx.gpuRigidWaterPressureVirial ||
                                              (mbx.gpuFlexibleWaterPressureVirial && mbx.useGPUPME)))))
    throw std::invalid_argument(
        "An isotropic GPU molecular virial requires fully polarizable bulk MB-pol water. Rigid water requires ESP, "
        "MBXGPURigidWaterPressureVirial or MBXGPUFlexibleWaterPressureVirial with CUDA electrostatics.");
  // (off the bits, as everywhere in this file: the build's flags make std::isfinite true for everything)
  if (!isFiniteDouble(logVolumeStep) || !(logVolumeStep > 0.0))
    throw std::invalid_argument("The logarithmic volume step must be positive and finite.");
  backend = "gpu_isotropic";
  if (moleculeData.empty())
  {
    backend = "empty";
    return 0.0;
  }
  const auto original = mbxHost();
  // A sheared cell uses the native analytic virial. The scalar solver checks
  // storage and indexing for the actual water population at each endpoint.
  for (const std::size_t j : {1uz, 2uz, 3uz, 5uz, 6uz, 7uz})
    if (!(std::abs(original.cell[j]) <= 1.e-10))
    {
      backend = "native_non_orthorhombic";
      return std::nullopt;
    }

  // Each strained evaluation scales molecular centers, keeping the two OH lengths and HOH angle fixed.
  // One persistent engine per endpoint keeps its settings, MBX slots and local cluster caches across
  // samples. Neither probe is a trial from the accepted state: it never feeds the dipole predictor,
  // the scalar energy memo or ESP validation statistics.
  MBXEngine::Options options{};
  const auto detachFromTrials = [&]
  {
    if (options.withoutInduction || mbx.blockGuestEwaldActive)
      throw std::runtime_error("The isotropic GPU water pressure requires the full mutual-induction energy.");
    // Resident sites, rollback slots and the evaluation graph belong to the MC chain.
    options.gpuResidentWaterState = false;
    options.gpuWaterTrialRollback = false;
    options.gpuWaterEvaluationGraph = false;
    options.espValidationEvery = 0;
    options.gpuInductionWarmStart = false;
    options.acceptedWaterXYZ = nullptr;
    options.reuseEnergies = false;
    options.guestEwaldPermanent.reset();
    // The single-slot, thread-local delta caches of the CUDA solver key on one geometry. Strained endpoints
    // would overwrite the state of the MC chain and force a cold rebuild on its next trial.
    options.gpuWaterPairTensorReuse = options.gpuWaterPermanentPairReuse = options.gpuWaterIncrementalField = false;
    options.gpuInductionBlockCache = options.gpuWaterElectrostaticNeighborList = false;
  };
  if (mbx.acceleration.gpuWaterESP || mbx.gpuRigidWaterPressureVirial)
  {
    // Use the sampled PME or ESP operator and induction settings on both sides.
    options = mbxScalarOptions(false);
    detachFromTrials();
    if (mbx.acceleration.gpuWaterESP) options.espMeshCell = original.cell.data();
  }
  else
  {
    // PME: the local GPU cluster, trimer and dispersion route on both strained sides. Flexible water may use
    // GPU pressure independently of the trial energy backend; rigid water requires CUDA trial energies.
    options.gpuPME = true;
    options.flexibleWater = mbx.flexibleWater;
    options.gpuFlexibleWaterElectrostatics = mbx.flexibleWater;
    options.allowNativeWaterClusters = true;
    options.gpuInductionMolecularPCG = mbx.acceleration.gpuInductionMolecularPCG;
    options.gpuFP32DefectCorrection = mbx.acceleration.gpuFP32DefectCorrection;
    options.gpuHylleraasEnergy = mbx.acceleration.gpuHylleraasEnergy;
    options.localWaterClusters = true;
    options.gpuWaterTwoBody = options.gpuWaterTwoBodyRebuilds = true;
    options.waterTrimerCache = options.gpuWaterTrimers = true;
    options.localRealDispersion = options.gpuLocalRealDispersion = true;
    options.gpuRigidWaterDispersionRebuilds = mbx.acceleration.gpuRigidWaterDispersionRebuilds;
    options.gpuReciprocalDispersion = true;
    // With CUDA trial energies, add only the per-call solver schedules. Graph capture, the prearranged
    // influence function and the pair, field and block caches key on one cell and would be rebuilt at both
    // strained cells and again on the next MC trial.
    if (mbx.useGPUPME && options.gpuInductionMolecularPCG)
    {
      const auto& t = mbx.acceleration;
      options.gpuInductionGeometryGuess = t.gpuInductionGeometryGuess;
      options.gpuWaterDampingTable = t.gpuWaterDampingTable;
      options.gpuInductionStreamOverlap = t.gpuInductionStreamOverlap;
      options.gpuWaterPMEFirst = t.gpuWaterPMEFirst && t.gpuInductionStreamOverlap;
      options.gpuWaterPCGFusion = t.gpuWaterPCGFusion;
      options.gpuWaterPolarizableSitesOnly = t.gpuWaterPolarizableSitesOnly;
      options.gpuOptimizedPMEInterpolation = t.gpuOptimizedPMEInterpolation;
      options.gpuInductionBatchedChecks = t.gpuInductionBatchedChecks;
      options.gpuInductionDeviceConvergence = t.gpuInductionDeviceConvergence;
      options.gpuInductionPollInterval = t.gpuInductionPollInterval;
    }
  }

  const auto unstrainedSettings = parseMBXSettings(mbx.settings, mbx.settingsFilePath);
  const std::array scales{std::exp(logVolumeStep / 3.0), std::exp(-logVolumeStep / 3.0)};
  std::array endpoints{original, original};
  for (std::size_t side = 0; side < 2; ++side)
    for (double& x : endpoints[side].cell) x *= scales[side];
  const auto stencil = MBXEngine::pressureStencil(mbx.settings, original, endpoints, !mbx.acceleration.gpuWaterESP);
  if (!stencil.fallback.empty())
  {
    backend = stencil.fallback;
    return std::nullopt;
  }
  const auto endpoint = [&](std::size_t side)
  {
    auto settings = unstrainedSettings;
    auto& cfg = settings.at("MBX");
    cfg["grid_density_elec"] = stencil.densities[side][0];
    cfg["grid_density_disp"] = stencil.densities[side][1];
    const auto [molecules, atoms] = scaledCenterOfMassPositions(scales[side]);
    auto& probe = mbx.pressureProbes.side[side];
    if (!probe) probe = std::make_unique<MBXEngine>();
    const auto terms = probe->energy(settings.dump(), endpoints[side], 0.0, mbxConfiguration(atoms), options);
    return MBXEngine::retainedEnergy(terms, mbx.flexibleWater);
  };
  const double plus = endpoint(0);
  const double minus = endpoint(1);
  return -(plus - minus) * Units::KCalPerMolToEnergy / (2.0 * logVolumeStep);
}

void System::updateMBXPressureForMC(double logVolumeStep)
{
  std::optional<double> mbxVirial;
  mbx.lastFlexiblePressureBackend = "native_cpu";
  const char* trace = std::getenv("RASPA_MBX_TIME_FLEX_VIRIAL");
  const bool timeSample = (mbx.flexibleWater || usesIsotropicMBXPressure()) && trace && std::string_view(trace) == "1";
  const auto start = timeSample ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
  if (usesIsotropicMBXPressure()) mbxVirial = waterIsotropicMBXVirial(logVolumeStep, mbx.lastFlexiblePressureBackend);
  if (mbx.acceleration.gpuWaterESP && !mbxVirial)
    throw std::runtime_error("A water ESP pressure stencil is unavailable. Refusing an analytic PME substitution.");
  // A declined stencil uses the central analytic gradients, molecular COM correction and force-field virial.
  auto [energy, virial] = computeMolecularPressureImpl(true, mbxVirial.has_value());
  if (timeSample)
  {
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::fprintf(stderr, "FLEX_PRESSURE_TIME backend=%s seconds=%.12g\n", mbx.lastFlexiblePressureBackend.data(),
                 seconds);
  }
  currentEnergyStatus = std::move(energy);
  if (!hasMolecularPressure())
  {
    // Keep the scalar energy for MC without counting an incomplete virial as a pressure sample.
    mbx.currentIsotropicExcessPressure.reset();
    currentExcessPressureTensor = PressureData::unavailableTensor();
    mbx.lastFlexiblePressureBackend = "unavailable";
    return;
  }
  if (usesIsotropicMBXPressure())
  {
    mbx.currentIsotropicExcessPressure = (virial.trace() / 3.0 + mbxVirial.value_or(0.0)) / simulationBox.volume;
    currentExcessPressureTensor = PressureData::unavailableTensor();
  }
  else
  {
    mbx.currentIsotropicExcessPressure.reset();
    currentExcessPressureTensor = virial / simulationBox.volume;
  }

  ++mbx.pressureTotals.samples;
  if (usesIsotropicMBXPressure())
  {
    if (mbxVirial.has_value())
    {
      if (mbx.lastFlexiblePressureBackend == "empty")
        ++mbx.pressureTotals.emptyBox;
      else
        ++mbx.pressureTotals.gpuIsotropic;
    }
    else
    {
      ++mbx.pressureTotals.nativeAnalytic;
      if (mbx.lastFlexiblePressureBackend == "native_non_orthorhombic")
        ++mbx.pressureTotals.nonOrthorhombicFallbacks;
      else
        ++mbx.pressureTotals.stencilFallbacks;
    }
  }
  else
  {
    ++mbx.pressureTotals.nativeAnalytic;
  }
}

void System::addMBXMolecularPressure(std::pair<EnergyStatus, double3x3>& pressureInfo,
                                     std::span<AtomDynamics> pressureDynamics, bool separateMBXVirial) const
{
  // Only the retained energy terms enter averages and heats.
  auto& status = pressureInfo.first;
  for (auto& entry : status.interComponentEnergies) entry.zero();
  for (auto& entry : status.intraComponentEnergies) entry.zero();
  for (auto& entry : status.frameworkComponentEnergies)
  {
    entry.CoulombicReal = EnergyDuDlambda(0.0, 0.0);
    entry.CoulombicFourier = EnergyDuDlambda(0.0, 0.0);
  }
  if (!(framework && framework->hasMobileAtoms()))
  {
    status.frameworkEnergy = EnergyDuDlambda(uffInternalEnergy(), 0.0);
  }
  if (!forceField.orientationRows.empty())
    status.frameworkComponentEnergy(0, 0).VanDerWaals +=
        EnergyDuDlambda(frameworkOrientation(forceField, simulationBox, spanOfFrameworkAtoms(), spanOfMoleculeAtoms(),
                                             pressureDynamics, &pressureInfo.second),
                        0.0);
  // (the gradients take part in the atomic-to-molecular correction of the rigid molecules by the caller)
  // With a rigid framework no pressure is reported: the gradients and virial of MBX (an evaluation of all its
  // terms with the framework as explicit charges, on the CPU) would be made for nothing at every sample. The
  // energy is then the one the moves sample, which the engine remembers.
  if (separateMBXVirial || !hasMolecularPressure())
    status.mbxEnergy = EnergyDuDlambda(mbxEnergy(), 0.0);
  else
    status.mbxEnergy =
        EnergyDuDlambda(mbxGradients(spanOfMoleculeAtoms(), pressureDynamics, &pressureInfo.second).mbxEnergy, 0.0);
}

std::string System::mbxPressureEstimator() const
{
  if (mbx.acceleration.gpuWaterESP)
    return "isotropic molecular virial from central dU/dlnV at fixed ESP and dispersion mesh dimensions";
  if (mbx.gpuFlexibleWaterPressureVirial || mbx.gpuRigidWaterPressureVirial)
    return "isotropic molecular virial: central dU/dlnV on fixed GPU PME grids, with a native analytic "
           "central-cell virial at mesh or cutoff boundaries and for explicit grids";
  if (framework.has_value() && framework->rigid)
    return "not computed: no pressure is reported with a rigid framework";
  return mbx.mutualInduction || MBXEngine::gradientsWithoutMutualInduction()
             ? "molecular virial of the sampled energy (MBX gradients and virial)"
             : "not computed: the linked MBX lacks direct polarization gradients";
}

std::string System::mbxEffectiveTwoBodyRoute() const
{
  const auto& a = mbx.acceleration;
  if (a.gpuAcceptedDimerCache)
  {
    std::string mode = a.gpuDimerList
                           ? (a.gpuFusedDimerRows ? "fused_device_rows"
                                                  : (a.gpuCompactDimerList ? "compact_device_list" : "device_list"))
                           : "host_pair_list";
    if (a.gpuIncrementalDimerSum) mode += "+incremental_sum";
    return "gpu_accepted_dimer_cache(" + mode + "; takes precedence over MBXGPUWaterTwoBody)";
  }
  if (a.acceptedDimerCache) return "cpu_accepted_dimer_cache";
  const bool singleWater = components.size() == 1 && components.front().name == "h2o";
  if (a.localWaterClusters && singleWater)
  {
    if (a.gpuWaterTwoBody && a.gpuWaterTwoBodyRebuilds) return "local_water_clusters(gpu_updates,gpu_rebuilds)";
    if (a.gpuWaterTwoBody) return "local_water_clusters(gpu_updates,cpu_rebuilds)";
    if (a.gpuWaterTwoBodyRebuilds) return "local_water_clusters(cpu_updates,gpu_rebuilds)";
    return "local_water_clusters(cpu_updates,cpu_rebuilds)";
  }
  const bool singleCO2 =
      components.size() == 1 && (components.front().name == "co2" || components.front().name == "co2cm590");
  if (a.localCO2Clusters && singleCO2) return "local_co2_clusters(cpu)";
  if (a.generatedPIPs && a.genericLocalClusters) return "generic_cluster_ledger_with_gpu_generated_pips";
  if (a.generatedPIPs) return "gpu_generated_pips";
  if (a.genericLocalClusters) return "generic_native_cluster_ledger(cpu)";
  return "native_mbx_two_body(cpu)";
}

nlohmann::json System::jsonMBXW512Diagnostics(const MBXEngine::Statistics& st, const MBXPressureDiagnostics& pd) const
{
  const auto& a = mbx.acceleration;
  const std::size_t realFullCPU =
      st.realDispFull >= st.realDispGPUBases ? (st.realDispFull - st.realDispGPUBases) : 0uz;
  const std::size_t realIncCPU =
      st.realDispUpdates >= st.realDispGPUDeltas ? (st.realDispUpdates - st.realDispGPUDeltas) : 0uz;
  nlohmann::json packedFourFraction =
      st.packedEvaluations
          ? nlohmann::json(static_cast<double>(st.packedSingleAllFour) / static_cast<double>(st.packedEvaluations))
          : nlohmann::json(nullptr);
  return {{"effective_two_body_route", mbxEffectiveTwoBodyRoute()},
          {"two_body",
           {{"pair_updates", st.pairUpdates},
            {"pair_rebuilds", st.pairRebuilds},
            {"pair_gpu_updates", st.pairGpuUpdates},
            {"pair_gpu_rebuilds", st.pairGpuRebuilds},
            {"pair_fallbacks", st.pairFallbacks},
            {"trial_rollback_retained_front", st.pairRetainedFront},
            {"trial_rollback_restored_slots", st.pairRestoredSlots},
            {"legacy_water_cluster_updates", st.waterClusterUpdates},
            {"legacy_water_cluster_rebuilds", st.waterClusterRebuilds},
            {"legacy_water_gpu_rebuilds", st.waterGPURebuilds}}},
          {"graphs",
           {{"regular_pcg_graph",
             {{"enabled", a.gpuInductionGraph},
              {"captures", st.pcgGraphCaptures},
              {"replays", st.pcgGraphReplays},
              {"capture_fallbacks", st.pcgGraphFallbacks}}},
            {"conditional_pcg_graph",
             {{"enabled", a.gpuInductionConditionalGraph},
              {"captures", st.condGraphCaptures},
              {"launches", st.condGraphLaunches},
              {"active_steps", st.condGraphActiveSteps},
              {"residual_readbacks", st.condGraphReadbacks}}},
            {"water_evaluation_graph",
             {{"enabled", a.gpuWaterEvaluationGraph},
              {"builds", st.evalGraphBuilds},
              {"launches", st.evalGraphLaunches},
              {"replays", st.evalGraphReplays},
              {"partial_stream_launches", st.evalGraphPartial},
              {"errors", st.evalGraphRejected}}}}},
          {"molecular_pcg",
           {{"calls", st.pcgCalls},
            {"iterations", st.pcgIterations},
            {"residual_replacements", st.pcgResidualReplacements},
            {"warm_hits", st.warmStartHits},
            {"warm_cold", st.warmStartCold},
            {"warm_bgs_predicted", st.warmStartPredicted},
            {"device_convergence_checks", st.pcgDeviceChecks},
            {"host_polls", st.pcgHostPolls},
            {"poll_interval", a.gpuInductionPollInterval},
            {"resident_partial_uploads", st.residentPartialUploads},
            {"resident_site_copies", st.residentSiteCopies},
            {"permanent_field_overlaps", st.permanentFieldOverlaps}}},
          {"real_space_dispersion",
           {{"mode", a.gpuLocalRealDispersion ? ((mbx.flexibleWater || a.gpuRigidWaterDispersionRebuilds)
                                                     ? (a.verifyLocalRealDispersion ? 6 : 5)
                                                     : (a.verifyLocalRealDispersion ? 4 : 3))
                                              : (a.localRealDispersion ? (a.verifyLocalRealDispersion ? 2 : 1) : 0)},
            {"full_total", st.realDispFull},
            {"full_cpu", realFullCPU},
            {"full_gpu", st.realDispGPUBases},
            {"native_bases_gpu_attempted_fallbacks", st.realDispNativeBaseFallbacks},
            {"incremental_total", st.realDispUpdates},
            {"incremental_gpu", st.realDispGPUDeltas},
            {"incremental_cpu", realIncCPU},
            {"incremental_gpu_fallbacks", st.realDispGPUFallbacks + st.realDispGPUNative},
            {"memo_hits", st.realDispHits},
            {"unsupported_fallbacks", st.realDispUnsupported}}},
          {"reciprocal_dispersion",
           {{"enabled_gpu", a.gpuReciprocalDispersion},
            {"incremental_total", st.recipDispIncremental},
            {"rebases_total", st.recipDispRebases},
            {"whole_mesh_total", st.recipDispWhole},
            {"gpu_deltas", st.recipDispGPUDeltas},
            {"gpu_bases", st.recipDispGPUBases},
            {"gpu_whole", st.recipDispGPUWhole},
            {"gpu_fallbacks", st.recipDispGPUFallbacks},
            {"gpu_self_terms", st.recipDispGPUSelf}}},
          {"packed_transfers",
           {{"enabled", a.gpuPackedTermResults},
            {"packed_calls", st.packedTermCalls},
            {"evaluations", st.packedEvaluations},
            {"single_transfer", st.packedSingleTransfer},
            {"single_all_four_terms", st.packedSingleAllFour},
            {"single_all_four_fraction", packedFourFraction},
            {"empty_transfers", st.packedEmpty},
            {"multiple_transfers", st.packedMultipleTransfers}}},
          {"pressure_backend",
           {{"configured_estimator", mbxPressureEstimator()},
            {"last_backend", std::string(mbx.lastFlexiblePressureBackend)},
            {"samples", pd.samples},
            {"gpu_isotropic", pd.gpuIsotropic},
            {"native_analytic", pd.nativeAnalytic},
            {"stencil_fallbacks", pd.stencilFallbacks},
            {"non_orthorhombic_fallbacks", pd.nonOrthorhombicFallbacks},
            {"empty_box", pd.emptyBox}}}};
}

std::string System::formatMBXW512Diagnostics(std::string_view label, const MBXEngine::Statistics& st,
                                             const MBXPressureDiagnostics& pd) const
{
  const auto& a = mbx.acceleration;
  const std::size_t realFullCPU =
      st.realDispFull >= st.realDispGPUBases ? (st.realDispFull - st.realDispGPUBases) : 0uz;
  const std::size_t realIncCPU =
      st.realDispUpdates >= st.realDispGPUDeltas ? (st.realDispUpdates - st.realDispGPUDeltas) : 0uz;
  const std::string fourPct = st.packedEvaluations
                                  ? std::format("{:.2f}%", 100.0 * static_cast<double>(st.packedSingleAllFour) /
                                                               static_cast<double>(st.packedEvaluations))
                                  : std::string{"n/a"};
  std::ostringstream out;
  std::println(out, "MBX GPU/execution diagnostics ({})", label);
  std::println(out, "  Effective 2B route: {}", mbxEffectiveTwoBodyRoute());
  std::println(out,
               "  CUDA Graphs: regular={} (captures={}, replays={}, fallbacks={}) | conditional={} "
               "(captures={}, launches={}, active_steps={}, readbacks={}) | eval_graph={} (builds={}, "
               "launches={}, replays={}, partial={}, errors={})",
               a.gpuInductionGraph, st.pcgGraphCaptures, st.pcgGraphReplays, st.pcgGraphFallbacks,
               a.gpuInductionConditionalGraph, st.condGraphCaptures, st.condGraphLaunches, st.condGraphActiveSteps,
               st.condGraphReadbacks, a.gpuWaterEvaluationGraph, st.evalGraphBuilds, st.evalGraphLaunches,
               st.evalGraphReplays, st.evalGraphPartial, st.evalGraphRejected);
  std::println(out,
               "  Molecular PCG: calls={} | iterations={} | warm_hits={} | warm_cold={} | device_checks={} | "
               "host_polls={} (poll_interval={}) | residual_replacements={} | resident_uploads/sites={}/{} | "
               "permanent_overlaps={}",
               st.pcgCalls, st.pcgIterations, st.warmStartHits, st.warmStartCold, st.pcgDeviceChecks, st.pcgHostPolls,
               a.gpuInductionPollInterval, st.pcgResidualReplacements, st.residentPartialUploads, st.residentSiteCopies,
               st.permanentFieldOverlaps);
  std::println(out,
               "  Real-space dispersion: full_cpu={} (full={} - gpu_bases={}) | full_gpu={} | "
               "native_bases(gpu_attempted_fallbacks)={} | incremental_gpu={} | incremental_cpu={} | "
               "inc_gpu_fallbacks={} | hits={} | unsupported={}",
               realFullCPU, st.realDispFull, st.realDispGPUBases, st.realDispGPUBases, st.realDispNativeBaseFallbacks,
               st.realDispGPUDeltas, realIncCPU, st.realDispGPUFallbacks + st.realDispGPUNative, st.realDispHits,
               st.realDispUnsupported);
  std::println(out,
               "  Reciprocal dispersion: gpu_enabled={} | incremental={} (gpu_deltas={}) | rebases={} "
               "(gpu_bases={}) | whole={} (gpu_whole={}) | gpu_fallbacks={} | gpu_self={}",
               a.gpuReciprocalDispersion, st.recipDispIncremental, st.recipDispGPUDeltas, st.recipDispRebases,
               st.recipDispGPUBases, st.recipDispWhole, st.recipDispGPUWhole, st.recipDispGPUFallbacks,
               st.recipDispGPUSelf);
  std::println(out,
               "  Packed transfers: enabled={} | calls={} | evaluations={} | single={} | single_all_four={} ({}) "
               "| empty={} | multiple={}",
               a.gpuPackedTermResults, st.packedTermCalls, st.packedEvaluations, st.packedSingleTransfer,
               st.packedSingleAllFour, fourPct, st.packedEmpty, st.packedMultipleTransfers);
  std::println(out,
               "  Pressure backend: samples={} | gpu_isotropic={} | native_analytic={} | stencil_fallbacks={} | "
               "non_orthorhombic_fallbacks={} | last_backend={}",
               pd.samples, pd.gpuIsotropic, pd.nativeAnalytic, pd.stencilFallbacks, pd.nonOrthorhombicFallbacks,
               mbx.lastFlexiblePressureBackend.empty() ? "none" : mbx.lastFlexiblePressureBackend);
  return out.str();
}

bool System::mbxPolarizationEnabled() const
{
  if (mbx.settings.find("raspa_permanent_only") == std::string::npos) return true;
  return !parseMBXSettings(mbx.settings, mbx.settingsFilePath).at("MBX").value("raspa_permanent_only", false);
}

double System::mbxDirectPolarization() const
{
  if (!mbxPolarizationEnabled()) return 0.0;
  std::array<double, 7> terms{};
  (void)mbxEnergy(0, {}, {}, &terms, true);
  return terms[MBXEngine::InducedElectrostatics];
}

RunningEnergy System::mbxGradients(std::span<const Atom> moleculeAtoms, std::span<AtomDynamics> moleculeDynamics,
                                   double3x3* strainDerivative) const
{
  if (mbx.acceleration.gpuWaterESP)
    throw std::invalid_argument("Analytic MBX gradients do not implement water ESP. Use GPU isotropic pressure.");
  if (mbx.acceleration.gpuCO2ESP)
    throw std::invalid_argument("MBXGPUCO2ESP supports scalar MC energies. Its gradients and virial are unavailable.");
  if (moleculeDynamics.size() != moleculeAtoms.size())
    throw std::invalid_argument("[MBX]: the gradients require an entry per atom of the molecules");

  const MBXEngine::Configuration configuration = mbxConfiguration(moleculeAtoms);
  const MBXEngine::Host currentHost = mbxHost();
  ensureCurrentMBXFrameworkEnergy(currentHost);
  std::vector<double> gradients(configuration.xyz.size());
  std::array<double, 9> virial{};
  const MBXEngine::Terms terms =
      mbx.engine.energyAndGradients(mbx.settings, currentHost, availableBareHostEnergy(mbx), configuration, gradients,
                                    virial, !mbx.mutualInduction, strainDerivative != nullptr, mbx.flexibleWater);
  for (std::size_t i = 0; i < moleculeDynamics.size(); ++i)
  {
    moleculeDynamics[i].gradient +=
        Units::KCalPerMolToEnergy * double3(gradients[3 * i], gradients[3 * i + 1], gradients[3 * i + 2]);
  }
  if (strainDerivative)
  {
    // the virial of MBX is minus the derivative with respect to the strain
    *strainDerivative -= Units::KCalPerMolToEnergy * double3x3(virial[0], virial[3], virial[6], virial[1], virial[4],
                                                               virial[7], virial[2], virial[5], virial[8]);
  }
  RunningEnergy result{};
  result.mbxEnergy = MBXEngine::retainedEnergy(terms, mbx.flexibleWater) / Units::EnergyToKCalPerMol;
  return result;
}

double System::mbxMinimizationEnergyGradient(double3x3* strainDerivative)
{
  auto dynamics = spanOfMoleculeDynamics();
  auto configuration = mbxConfiguration(spanOfMoleculeAtoms());
  auto host = mbxHost();
  double3x3 frame = double3x3::identity();

  // A shear can rotate the lattice away from helPME's XAligned convention. Express the
  // cell and all coordinates in a common frame, then rotate the derivatives back.
  const double3x3& cell = simulationBox.cell;
  if (!mbx.minimizationCluster && (cell.ay != 0.0 || cell.az != 0.0 || cell.bz != 0.0))
  {
    frame = alignMinimizationHost(host, cell);
    auto& xyz = configuration.xyz;
    for (std::size_t i = 0; i < xyz.size(); i += 3)
    {
      const double3 position = frame.transpose() * double3(xyz[i], xyz[i + 1], xyz[i + 2]);
      xyz[i] = position.x;
      xyz[i + 1] = position.y;
      xyz[i + 2] = position.z;
    }
  }
  std::vector<double> gradient(configuration.xyz.size());
  std::array<double, 9> virial{};
  const double total = mbx.engine.fullEnergyAndGradients(
      mbx.settings, host, configuration, gradient, mbx.minimizationCluster, mbx.minimizationGPUWaterTrimerCalls.get(),
      strainDerivative ? &virial : nullptr, mbx.minimizationGPUWater, mbx.minimizationWaterTerms,
      &mbx.waterDerivativeStats);
  for (std::size_t i = 0; i < dynamics.size(); ++i)
    dynamics[i].gradient =
        Units::KCalPerMolToEnergy * (frame * double3(gradient[3 * i], gradient[3 * i + 1], gradient[3 * i + 2]));
  if (strainDerivative)
  {
    const double3x3 atomicVirial(virial[0], virial[3], virial[6], virial[1], virial[4], virial[7], virial[2], virial[5],
                                 virial[8]);
    *strainDerivative = -Units::KCalPerMolToEnergy * (frame * atomicVirial * frame.transpose());
  }
  return total * Units::KCalPerMolToEnergy;
}

ForceField System::mbxRetainedForceField() const
{
  ForceField retained = forceField;
  retained.useCharge = false;
  retained.omitInterInteractions = true;
  retained.omitEwaldFourier = true;
  return retained;
}

bool System::acceptMBX(RandomNumber& random, Move::Types move, std::size_t component,
                       std::optional<std::size_t> replacedMolecule, std::span<const Atom> trial,
                       const RunningEnergy& shortRange, double classicalEnergyDifference,
                       RunningEnergy& energyDifference, std::array<double, 7>* terms, double* acceptanceProbability)
{
  // The classical block corrects the entire path with one endpoint decision.
  if (!usesMBX() || mbx.blockClassicalActive || mbxSingleTest(move, component)) return true;
  if (raspa27_da) raspa27_da(2);
  Raspa27Scope p27_correction("DA2_evaluation");
  std::string numericalRow;
  const auto before = mbx.engine.statistics.espDeltaU.samples;

  const RunningEnergy sampledDifference = MC_Moves::timed(
      *this, components[component], move, Move::Timing::MBX,
      [&] { return mbxTrialDifference(component, replacedMolecule, trial, shortRange, terms, &numericalRow); });

  if (mbx.acceleration.probing)
    mbx.acceleration.probeDelta = sampledDifference.potentialEnergy() * Units::EnergyToKCalPerMol;
  if (raspa27_active && raspa27_active() && std::getenv("RASPA28_DA_TRACE"))
    std::fprintf(stderr, "R28_DA %d %.17g\n", static_cast<int>(move),
                 (sampledDifference.potentialEnergy() - classicalEnergyDifference) * Units::EnergyToKCalPerMol);
  // the classical test accepted on exp(-beta dU_classical); this one makes the product exact for dU_sampled
  const double probability =
      MC_Moves::boundedExp(-beta * (sampledDifference.potentialEnergy() - classicalEnergyDifference));
  if (acceptanceProbability)
    *acceptanceProbability = std::min(1.0, *acceptanceProbability) * std::min(1.0, probability);
  std::array<std::size_t, 2>& counts = mbx.acceptance[std::to_underlying(move)];
  ++counts[0];
  const double draw = random.uniform();
  if (mbx.acceleration.probing)
  {
    mbx.acceleration.probeAcceptance = std::min(1.0, probability);
    mbx.acceleration.probeDraw = draw;
  }
  if (!numericalRow.empty())
  {
    auto& sink = energyTermsLogSink;
    // Reuse the actual stage-two draw without touching the MC chain or its random stream.
    std::print(*sink.numerical, "{}\"{}\",{:.17g},{:.17g},{},", numericalRow, Move::moveNames[std::to_underlying(move)],
               draw, std::min(1.0, probability), draw < probability);
    if (mbx.engine.statistics.espDeltaU.samples != before)
    {
      const double referenceGap = sampledDifference.potentialEnergy() - classicalEnergyDifference -
                                  mbx.engine.statistics.espDeltaU.last / Units::EnergyToKCalPerMol;
      const double p = std::min(1.0, MC_Moves::boundedExp(-beta * referenceGap));
      const bool changed = (draw < probability) != (draw < p);
      std::println(*sink.numerical, "{:.17g},{},{}", p, draw < p, changed);
      ++sink.compared;
      if (changed) ++sink.flips;
    }
    else
      std::println(*sink.numerical, ",,");
    if (!*sink.numerical) throw std::runtime_error("Failed to write " + sink.numericalPath);
    ++sink.rows;
  }
  if (draw >= probability)
  {
    if (pinnedMBXTrial.owner == this) pinnedMBXTrial.pending.reset();
    if (raspa27_da) raspa27_da(3);
    return false;
  }
  if (raspa27_da) raspa27_da(4);
  ++counts[1];
  if (pinnedMBXTrial.owner == this && pinnedMBXTrial.pending && replacedMolecule)
  {
    auto& window = pinnedMBXTrial;
    const auto xyz = window.kept.xyz.begin() + 9 * *replacedMolecule;
    std::copy(window.candidate.begin(), window.candidate.end(), xyz);
    window.retained = window.pending;
    window.key = window.pendingKey;
    window.pending.reset();
  }
  energyDifference = sampledDifference;
  return true;
}

std::string System::writeMBXStatistics() const
{
  if (!usesMBX()) return {};
  std::ostringstream stream;
  if (mbx.delayedAcceptance)
  {
    std::print(stream, "MBX acceptance of the moves the classical force field accepted\n");
    std::print(stream, "===============================================================================\n\n");
  }
  for (std::size_t move = 0; move < mbx.acceptance.size(); ++move)
  {
    if (mbx.acceptance[move][0] == 0) continue;
    std::print(stream, "{:<32} tested: {:>12} accepted: {:>12} ({:8.4f} [%])\n", Move::moveNames[move],
               mbx.acceptance[move][0], mbx.acceptance[move][1],
               100.0 * static_cast<double>(mbx.acceptance[move][1]) / static_cast<double>(mbx.acceptance[move][0]));
  }
  const MBXEngine::Statistics& statistics = mbx.engine.statistics;
  std::print(stream, "\nMBX evaluations\n");
  std::print(stream, "===============================================================================\n\n");
  std::print(stream, "Energies:                 {:>12} (remembered: {:>12})\n", statistics.exactCalls,
             statistics.exactHits);
  std::print(stream, "Energies, direct only:    {:>12} (remembered: {:>12})\n", statistics.surrogateCalls,
             statistics.surrogateHits);
  std::print(stream, "Energies with gradients:  {:>12}\n", statistics.gradientCalls);
  if (mbx.acceleration.gpuFP32DefectCorrection || mbx.acceleration.gpuHylleraasEnergy)
  {
    std::print(stream, "Experimental molecular PCG (run totals)\n");
    std::print(stream, "  Solves: {}  FP32 inner steps: {}  corrections: {}  FP64 fallbacks: {}\n",
               statistics.experimentalPCGSolves, statistics.fp32InnerSteps, statistics.fp32Corrections,
               statistics.fp32Fallbacks);
    if (statistics.experimentalPCGSolves)
      std::print(stream, "  Max true residual squared: {:.8e}  Max |Hylleraas correction|: {:.8e} [kcal/mol]\n",
                 statistics.experimentalMaxResidual2, statistics.maxAbsHylleraasCorrection);
  }
  if (mbx.acceleration.espValidationEvery)
  {
    std::print(stream, "ESP validation (run totals, ESP - native CPU PME, kcal/mol of box)\n");
    std::print(stream,
               "  Every {} uncached full ESP evaluations, {} eligible, {} reference failures, {:.6f} s "
               "reference overhead\n",
               mbx.acceleration.espValidationEvery, statistics.espEligible, statistics.espReferenceFailures,
               statistics.espReferenceSeconds);
    std::print(stream, "  Absolute warning threshold: {:.8e} [kcal/mol]\n", mbx.acceleration.espWarningThreshold);
    std::print(stream, "  {:<25} {:>9} {:>15} {:>15} {:>15} {:>10}\n", "Observable", "Samples", "Signed mean", "RMS",
               "Max abs", "Warnings");
    const auto row = [&](std::string_view label, const auto& error)
    {
      if (error.samples)
        std::print(stream, "  {:<25} {:9} {:15.7e} {:15.7e} {:15.7e} {:10}\n", label, error.samples, error.mean(),
                   error.rms(), error.maximum, error.aboveThreshold);
      else
        std::print(stream, "  {:<25} {:9}  not sampled\n", label, 0);
    };
    row("Retained MBX energy", statistics.espEnergy);
    row("Permanent electrostatics", statistics.espPermanent);
    row("Induced electrostatics", statistics.espInduced);
    row("Molecular trial delta U", statistics.espDeltaU);
    if (statistics.espDeltaU.aboveThreshold)
      std::print(stream, "  WARNING: sampled molecular trial energy differences exceeded the ESP threshold.\n");
    if (statistics.espReferenceFailures)
      std::print(stream, "  WARNING: unsuccessful CPU PME references were excluded from the error statistics.\n");
  }
  if (const auto& sink = energyTermsLogSink; sink.numerical)
    std::print(stream, "MBX numerical trial log: {} ({} rows, {} stage-two comparisons, {} different decisions)\n",
               sink.numericalPath, sink.rows, sink.compared, sink.flips);
  std::print(stream, "MBX systems built:        {:>12} (used again: {:>12})\n", statistics.rebuilds,
             statistics.reuses);
  std::print(stream, "Framework field meshes:   {:>12} (evaluations with it: {:>12})\n", statistics.fieldBuilds,
             statistics.fieldCalls);
  constexpr std::array<std::string_view, 5> termNames{"two-body", "three-body", "four-body", "dispersion",
                                                      "electrostatics"};
  for (std::size_t term = 0; term < termNames.size(); ++term)
  {
    std::print(stream, "{:<25} {:14f} [s]\n", std::format("Time {}:", termNames[term]), statistics.seconds[term]);
  }
  if (!mbx.acceleration.planNotes.empty())
  {
    std::print(stream, "\nMBX plan notes:\n");
    for (const auto& note : mbx.acceleration.planNotes) std::print(stream, "  - {}\n", note);
  }
  if (mbx.acceleration.tuneReport)
  {
    const auto& tr = *mbx.acceleration.tuneReport;
    std::print(stream, "\nMBX AutoTune summary (startup calibration elapsed: {:.6f} [s], excluded from production)\n",
               tr.value("elapsed_s", mbx.acceleration.tuneElapsedSeconds));
    std::print(stream, "  Status: {} | Selected: {} | Gain vs Auto: {:.4f}\n",
               tr.value("status", std::string{"unknown"}), tr.value("selected", std::string{"Auto"}),
               tr.value("gain_vs_auto", 0.0));
    if (tr.contains("reason")) std::print(stream, "  Reason: {}\n", tr.at("reason").get<std::string>());
    if (tr.contains("overrides")) std::print(stream, "  Selected overrides: {}\n", tr.at("overrides").dump());
    if (tr.contains("candidates") && tr.at("candidates").is_array())
    {
      for (const auto& c : tr.at("candidates"))
      {
        const double meanMs = c.value("mean_ms_per_step", 0.0);
        std::print(stream,
                   "  Candidate {:<34} status={:<17} mean_ms={:>10.5f} max_err={:.3e} disp_err={:.3e} "
                   "pcg_err={:.3e} overrides={}",
                   c.value("name", std::string{}), c.value("status", std::string{}), meanMs,
                   c.value("max_energy_error_kcal_mol", 0.0), c.value("max_dispersion_error_kcal_mol", 0.0),
                   c.value("max_pcg_electrostatics_error_kcal_mol", 0.0),
                   c.contains("overrides") ? c.at("overrides").dump() : "{}");
        if (const auto excl = c.value("exclusion", std::string{}); !excl.empty())
          std::print(stream, " exclusion=\"{}\"", excl);
        if (c.contains("first_mismatch")) std::print(stream, " first_mismatch={}", c.at("first_mismatch").dump());
        std::print(stream, "\n");
      }
    }
    if (tr.contains("pressure_probe"))
    {
      const auto& pp = tr.at("pressure_probe");
      std::print(stream, "  Pressure probe: status={} samples/cycle={:.6f} recommended={} applied={} reason=\"{}\"\n",
                 pp.value("status", std::string{}), pp.value("samples_per_cycle", 0.0),
                 pp.value("recommended_estimator", std::string{"n/a"}), pp.value("applied", false),
                 pp.value("hold_reason", pp.value("reason", std::string{})));
    }
    if (tr.contains("dispersion_full_rebuild_probe"))
    {
      const auto& dp = tr.at("dispersion_full_rebuild_probe");
      std::print(stream, "  Dispersion full-rebuild probe (unweighted): status={}", dp.value("status", std::string{}));
      if (dp.contains("max_dispersion_error_kcal_mol") && dp.at("max_dispersion_error_kcal_mol").is_number())
        std::print(stream, " disp_err={:.3e} kcal/mol", dp.at("max_dispersion_error_kcal_mol").get<double>());
      if (dp.contains("reason")) std::print(stream, " {}", dp.value("reason", std::string{}));
      std::print(stream, "\n");
    }
  }
  std::print(stream, "\n{}", formatMBXW512Diagnostics("run-total lifetime", statistics, mbx.pressureTotals));
  std::print(stream, "\n");
  return stream.str();
}

bool System::mbxBlockUsesHostField() const { return blockUsesHostField(*this); }

RunningEnergy System::computeMBXEnergies(bool* overlap, std::span<double> mbxEnergyTerms, bool deferClassical,
                                         bool hmcGPU, bool probeHG)
{
  validateMBXComponentDefinitions();
  if (!mbxEnergyTerms.empty() && mbxEnergyTerms.size() != 7)
    throw std::invalid_argument("MBX energy decomposition requires a configured MBX system and seven terms");
  if (!deferClassical && fixedFrameworkStoredEik.empty())
  {
    precomputeTotalRigidEnergy();
  }

  const auto host = spanOfFrameworkAtoms();
  const auto guests = spanOfMoleculeAtoms();
  RunningEnergy result;
  if (uffHost) result.frameworkInternal = uffInternalEnergy();
  if (framework && framework->hasMobileAtoms())
  {
    result += Interactions::computeFrameworkIntraMolecularEnergy(forceField, *framework, simulationBox, host);
    if (forceField.useCharge)
    {
      EwaldStructureFactor frameworkOnlyEik{};
      result += Interactions::computeEwaldFourierEnergy(
          eik_x, eik_y, eik_z, eik_xy, fixedFrameworkStoredEik, frameworkOnlyEik, forceField, simulationBox, components,
          numberOfMoleculesPerComponent, std::span<const Atom>{}, netChargeFramework, framework, host);
    }
  }
  Interactions::computeExternalFieldEnergy(hasExternalField, forceField, simulationBox, guests, result,
                                           externalFieldInterpolationGrid, overlap);
  bool usedGPU = false, hitHG = false;
#ifdef RASPA_UFF_CUDA
  if (hmcGPU && uffHost && framework && !hasExternalField)
    usedGPU = fullJointHG(forceField, simulationBox, host, guests, result.frameworkMoleculeVDW, hitHG);
#endif
  if (!usedGPU || (hmcGPU && probeHG))
  {
    bool refHit = false;
    const auto ref = Interactions::computeFrameworkMoleculeEnergy(forceField, simulationBox, interpolationGrids,
                                                                  framework, host, guests, &refHit);
    result.hostGuest = ref.hostGuest;
    if (usedGPU)
    {
      const double diff = std::abs(ref.frameworkMoleculeVDW - result.frameworkMoleculeVDW) * Units::EnergyToKCalPerMol;
      std::println(std::cout, "ENDPOINT_GPU_CHECK N={} delta_kcal={:.10g} overlap={} cpu={}",
                   numberOfIntegerMolecules(), diff, hitHG, refHit);
      // (the difference off its bits first: under the flags of this file one that is not a number passes '<')
      if (hitHG != refHit || (!hitHG && !(isFiniteDouble(diff) && diff < 1.e-7)))
        throw std::runtime_error("HMC GPU host-guest mismatch");
    }
    else
    {
      result.frameworkMoleculeVDW = ref.frameworkMoleculeVDW;
      hitHG = refHit;
      if (hmcGPU) std::println(std::cout, "ENDPOINT_CPU_FALLBACK N={}", numberOfIntegerMolecules());
    }
  }
  if (overlap && hitHG) *overlap = true;
  result.tail = Interactions::computeFrameworkMoleculeTailEnergy(forceField, simulationBox, host, guests).tail;
  // The classical overlap between the molecules is no part of the sampled energy, but it is the support of the
  // chain: every move of a molecule refuses a trial with a pair above the overlap criterion, which keeps the
  // configurations out of the short distances the polynomials of MBX were not fitted for. A move that asks for the
  // overlap of a whole configuration (hybrid Monte Carlo, the volume move) is held to the same support; it took a
  // trajectory into such a hole on a lower energy. Tested per pair, not on the sum.
  // The moves of a molecule test the trial state only, not the old one: the chain starts inside the support and no
  // accepted move leaves it, so the old state has no overlap, and a test of it would be spent on a foregone answer.
  if (overlap && !*overlap)
  {
    const std::optional<RunningEnergy> screening =
        Interactions::computeInterMolecularEnergyWithOverlapCheck(forceField, simulationBox, guests);
    if (!screening.has_value() || !isFiniteDouble(screening->moleculeMoleculeVDW)) *overlap = true;
  }
  // A configuration with an overlap is refused by the move that asked: MBX is not given it (it can refuse sites
  // that are this close with an exception, which ended the run where the move only had to be rejected).
  if (overlap && *overlap) return result;
  if (!forceField.orientationRows.empty())
    result.frameworkMoleculeVDW +=
        frameworkOrientation(forceField, simulationBox, host, guests, {}, nullptr,
                             forceField.logMorseSite.empty() ? nullptr : &result.hostGuestValues());
  // The classical force field proposes the next trial with these reciprocal-space structure factors.
  if (!deferClassical)
    (void)Interactions::computeEwaldFourierEnergy(eik_x, eik_y, eik_z, eik_xy, fixedFrameworkStoredEik, storedEik,
                                                  forceField, simulationBox, components, numberOfMoleculesPerComponent,
                                                  guests, netChargeFramework, framework, host);
  std::array<double, 7> terms{};
  MBXEngine::FieldSplit split;
  auto* logged = mbxEnergyTerms.empty() && !result.hostGuest ? nullptr : &terms;
  result.mbxEnergy =
      mbxEnergyPrepared(0, {}, {}, logged, false, nullptr, nullptr, nullptr, result.hostGuest ? &split : nullptr);
  if (result.hostGuest)
  {
    for (std::size_t i = 1; i < terms.size(); ++i)
      (*result.hostGuest)[RunningEnergy::MBX2 + i - 1] = terms[i] / Units::EnergyToKCalPerMol;
    recordFieldComponents(*result.hostGuest, split);
  }
  if (!mbxEnergyTerms.empty()) std::ranges::copy(terms, mbxEnergyTerms.begin());
  return result;
}

std::string System::writeMBXStatus() const
{
  if (!usesMBX()) return {};

  const double frameworkPermanentInternal = mbx.frameworkPermanentEnergy / Units::EnergyToKCalPerMol;
  const std::string energyTermsDestination =
      !writeEnergyLog ? std::string{"disabled"}
                      : (energyTermsLogSink.filePath.empty() ? std::string{"enabled"} : energyTermsLogSink.filePath);
  const bool hasConventionalWidom = std::ranges::any_of(components, [](const Component& component) {
    return component.mc_moves_probabilities.getProbability(Move::Types::Widom) > 0.0;
  });
  const std::string widomEnergyTermsDestination =
      !writeEnergyLog || !hasConventionalWidom
          ? std::string{"disabled"}
          : (energyTermsLogSink.widomFilePath.empty() ? std::string{"enabled"}
                                                       : energyTermsLogSink.widomFilePath);
  // The settings that simulation.json replaced, with the keys of the MBX settings file.
  std::string settingOverrides;
  const auto listOverride = [&settingOverrides](const std::string&, const std::string& settingsKey, const auto& value)
  {
    if (!value) return;
    if (!settingOverrides.empty()) settingOverrides += ", ";
    settingOverrides += std::format("{}={}", settingsKey, *value);
  };
  forEachMBXSettingOverride(mbx.settingOverrides, listOverride, listOverride);
  if (settingOverrides.empty()) settingOverrides = "none";
  const std::string uffInfo =
      (uffHost && uffHost->mdSteps)
          ? std::format(
                "Joint HMC (UFF + rigid guests) | {} atoms, {} MD steps per attempt, dt {} fs, 1 attempt per "
                "equilibration cycle, {} attempts per production cycle, backend CUDA\n",
                uffHost->map.size(), uffHost->mdSteps, uffHost->dtFs, uffHost->steps)
      : uffHost ? std::format(
                      "Framework MC (UFF) | {} atoms, 1 attempt per equilibration cycle, {} attempts per production "
                      "cycle, max displacement per axis {} A, backend {}\n",
                      uffHost->map.size(), uffHost->steps, uffHost->amplitude, uffHost->gpu ? "CUDA" : "CPU")
                : "";
  return uffInfo + std::format(
                       "MBX energy model\n"
                       "===============================================================================\n"
                       "Settings file: {}\n"
                       "PME settings from simulation.json: {}\n"
                       "Guest electrostatic PME device: {}\n"
                       "Accepted-move energy terms: {}\n"
                       "Widom-trial energy terms: {}\n"
                       "Zero-loading Widom heat: {}\n"
                       "Acceptance: {}\n"
                       "Induction: {}\n"
                       "{}Pressure estimator: {}\n"
                       "Current retained MBX guest energy: {: .6e} [{}]\n"
                       "Bare-framework permanent electrostatics removed from MBX: {: .6e} [{}]\n\n",
                       mbx.settingsFilePath, settingOverrides,
                       mbx.gpuFlexibleWaterElectrostatics
                           ? "CUDA (flexible-water permanent and induced energies; native CPU forces)"
                           : (mbx.useGPUPME ? "CUDA (supported reciprocal terms)" : "CPU"),
                       energyTermsDestination, widomEnergyTermsDestination,
                       computeZeroLoadingHeatOfAdsorption ? "enabled" : "disabled",
                       mbx.blockClassicalReference.value_or(false)
                           ? "classical block proposals with a full MBX endpoint correction"
                       : mbx.delayedAcceptance ? (mbx.volumeDelayedAcceptance.value_or(false)
                                                      ? "delayed for molecular and isotropic volume moves"
                                                      : "delayed for molecular moves; single MBX test for volume moves")
                                               : "single test on the MBX energy",
                       !mbxPolarizationEnabled() ? "off (permanent charges only, no induced dipoles)"
                       : mbx.mutualInduction
                           ? "full (the induced dipoles polarize each other; solved iteratively)"
                           : "direct polarization only (MBXMutualInduction false): the dipoles follow the field of "
                             "the permanent charges, without mutual induction. NOT the full MBX potential",
                       mbx.flexibleWater ? "Flexible water: MB-pol one-body deformation energy included\n" : "",
                       mbxPressureEstimator() + ".", runningEnergies.mbxEnergy * Units::EnergyToKelvin,
                       Units::displayedUnitOfEnergyString, frameworkPermanentInternal * Units::EnergyToKelvin,
                       Units::displayedUnitOfEnergyString);
}

nlohmann::json System::jsonMBXMCExecution() const
{
  nlohmann::json result = {
      {"MBXMCInputOverrides", mbx.acceleration.requested},
      {"MBXGPUWaterPairTensorReuse", mbx.acceleration.gpuWaterPairTensorReuse},
      {"MBXGPUWaterPermanentPairReuse", mbx.acceleration.gpuWaterPermanentPairReuse},
      {"MBXWaterOneBodyDA", mbx.acceleration.waterOneBodyDA},
      {"MBXWaterCBMCSharedNeighbors", mbx.acceleration.waterCBMCSharedNeighbors},
      {"MBXGPUWaterTwoBody", mbx.acceleration.gpuWaterTwoBody},
      {"MBXGPUWaterTwoBodyRebuilds", mbx.acceleration.gpuWaterTwoBodyRebuilds},
      {"MBXWaterTrimerCache", mbx.acceleration.waterTrimerCache},
      {"MBXLocalCO2Clusters", mbx.acceleration.localCO2Clusters},
      {"MBXAcceptedDimerCache", mbx.acceleration.acceptedDimerCache},
      {"MBXGPUAcceptedDimerCache", mbx.acceleration.gpuAcceptedDimerCache},
      {"MBXLocalRealSpaceDispersion", mbx.acceleration.localRealDispersion},
      {"MBXGPULocalRealSpaceDispersion", mbx.acceleration.gpuLocalRealDispersion},
      {"MBXGPURigidWaterDispersionRebuilds", mbx.acceleration.gpuRigidWaterDispersionRebuilds},
      {"MBXProfileRealSpaceDispersion", mbx.acceleration.profileRealDispersion},
      {"MBXVerifyLocalRealSpaceDispersion", mbx.acceleration.verifyLocalRealDispersion},
      {"MBXGPUReciprocalDispersion", mbx.acceleration.gpuReciprocalDispersion},
      {"MBXGPUCO2Trimers", mbx.acceleration.gpuCO2Trimers},
      {"MBXDimerModelCutoff", mbx.acceleration.dimerModelCutoff},
      {"MBXDimerLinearSearch", mbx.acceleration.dimerLinearSearch},
      {"MBXGPUDimerList", mbx.acceleration.gpuDimerList},
      {"MBXGPUIncrementalDimerSum", mbx.acceleration.gpuIncrementalDimerSum},
      {"MBXProfileCBMC", mbx.acceleration.profileCBMC},
      {"MBXDimerSkipHostPairRecords", mbx.acceleration.dimerSkipHostPairRecords},
      {"MBXGPUCompactDimerList", mbx.acceleration.gpuCompactDimerList},
      {"MBXGPUInductionMolecularPCG", mbx.acceleration.gpuInductionMolecularPCG},
      {"MBXGPUFP32DefectCorrection", mbx.acceleration.gpuFP32DefectCorrection},
      {"MBXGPUHylleraasEnergy", mbx.acceleration.gpuHylleraasEnergy},
      {"MBXESPValidationEvery", mbx.acceleration.espValidationEvery},
      {"MBXPCGLogEvery", mbx.acceleration.pcgLogEvery},
      {"MBXESPWarningThreshold", mbx.acceleration.espWarningThreshold},
      {"MBXGPUInductionStreamOverlap", mbx.acceleration.gpuInductionStreamOverlap},
      {"MBXGPUInductionGraph", mbx.acceleration.gpuInductionGraph},
      {"MBXGPUInductionPollInterval", mbx.acceleration.gpuInductionPollInterval},
      {"MBXGPUWaterTrimers", mbx.acceleration.gpuWaterTrimers},
      {"MBXGPUCO2ESP", mbx.acceleration.gpuCO2ESP},
      {"MBXGPUCO2PairTensorReuse", mbx.acceleration.gpuCO2PairTensorReuse},
      {"MBXGPUCO2PermanentPairReuse", mbx.acceleration.gpuCO2PermanentPairReuse},
      {"MBXGPUCO2PCGFusion", mbx.acceleration.gpuCO2PCGFusion},
      {"MBXGPUCO2DampingTable", mbx.acceleration.gpuCO2DampingTable},
      {"MBXGPUBulkCO2Electrostatics", mbx.acceleration.gpuBulkCO2Electrostatics},
      {"MBXGPUWaterDampingTable", mbx.acceleration.gpuWaterDampingTable},
      {"MBXGPUPrelayoutInfluence", mbx.acceleration.gpuPrelayoutInfluence},
      {"MBXGPUInductionGraphReuse", mbx.acceleration.gpuInductionGraphReuse},
      {"MBXWaterTrimerIncidentList", mbx.acceleration.waterTrimerIncidentList},
      {"MBXGPUWaterTrimerParallelPIP", mbx.acceleration.gpuWaterTrimerParallelPIP},
      {"MBXGPUPackedTermResults", mbx.acceleration.gpuPackedTermResults},
      {"MBXGPUFusedDimerRows", mbx.acceleration.gpuFusedDimerRows},
      {"MBXKeepCacheOnCheckpointWrite", mbx.acceleration.keepCacheOnCheckpointWrite},
      {"MBXBufferedEnergyLog", mbx.acceleration.bufferedEnergyLog},
      {"MBXLocalMonomerEnergy", mbx.acceleration.localMonomerEnergy},
      {"MBXGPUFrameworkPairDifference", mbx.acceleration.gpuFrameworkPairDifference},
      {"MBXGPUCBMCReusePacking", mbx.acceleration.gpuCBMCReusePacking},
      {"MBXGPUCBMCTrialGeometry", mbx.acceleration.mbxGPUCBMCTrialGeometry},
      {"MBXGPUCBMCInlineRotations", forceField.mbxCBMC.gpuInlineRotations},
      {"MBXGPUInductionWarmStart", mbx.acceleration.gpuInductionWarmStart},
      {"MBXGPUInductionDeviceConvergence", mbx.acceleration.gpuInductionDeviceConvergence},
      {"MBXGPUInductionBlockCache", mbx.acceleration.gpuInductionBlockCache},
      {"MBXGPUWaterElectrostaticNeighborList", mbx.acceleration.gpuWaterElectrostaticNeighborList},
      {"MBXGPUOptimizedPMEInterpolation", mbx.acceleration.gpuOptimizedPMEInterpolation},
      {"MBXGPUWaterPMEFirst", mbx.acceleration.gpuWaterPMEFirst},
      {"MBXGPUWaterPolarizableSitesOnly", mbx.acceleration.gpuWaterPolarizableSitesOnly},
      {"MBXGPUWaterConcurrentPIP", mbx.acceleration.gpuWaterConcurrentPIP},
      {"MBXGPUWaterPCGFusion", mbx.acceleration.gpuWaterPCGFusion},
      {"MBXGPUWaterDimerWarps", mbx.acceleration.gpuWaterDimerWarps},
      {"MBXGPUResidentWaterState", mbx.acceleration.gpuResidentWaterState},
      {"MBXGPUWaterEvaluationGraph", mbx.acceleration.gpuWaterEvaluationGraph},
      {"MBXGPUWaterTrialRollback", mbx.acceleration.gpuWaterTrialRollback},
      {"MBXGPUWaterIncrementalField", mbx.acceleration.gpuWaterIncrementalField},
      {"MBXGPUWaterESP", mbx.acceleration.gpuWaterESP},
      {"MBXGPUInductionConditionalGraph", mbx.acceleration.gpuInductionConditionalGraph},
      {"MBXGPUWaterPermanentFieldOverlap", mbx.acceleration.gpuWaterPermanentFieldOverlap},
      {"MBXGPUInductionNeighborPreconditioner", mbx.acceleration.gpuInductionNeighborPreconditioner},
      {"MBXGPUWaterCuFFTDx", mbx.acceleration.gpuWaterCuFFTDx},
      {"MBXGPUWaterMixedGuess", mbx.acceleration.gpuWaterMixedGuess},
      {"MBXGPUWaterESPGuess", mbx.acceleration.gpuWaterESPGuess},
      {"MBXGPURealSpaceCellList", mbx.acceleration.gpuRealSpaceCellList},
      {"MBXGPUOverlapNonElectrostatics", mbx.acceleration.overlapPolicySpecified
                                             ? mbx.acceleration.gpuOverlapNonElectrostatics
                                             : mbx.acceleration.gpuPackedTermResults},
      {"OverlapPolicyExplicit", mbx.acceleration.overlapPolicySpecified},
      {"MBXGPUInductionGeometryGuess", mbx.acceleration.gpuInductionGeometryGuess},
      {"MBXLocalWaterClusters", mbx.acceleration.localWaterClusters},
      {"MBXGPUInductionBatchedChecks", mbx.acceleration.gpuInductionBatchedChecks},
      {"MBXGPUCO2SplineReuse", mbx.acceleration.gpuCO2SplineReuse},
      {"MBXAutoTunePressure", mbx.acceleration.autoTunePressure},
      {"MBXAutoTuneStartupSeconds", mbx.acceleration.tuneElapsedSeconds},
      {"MBXEffectiveTwoBodyRoute", mbxEffectiveTwoBodyRoute()},
      {"MBXLifetimeDiagnostics", jsonMBXW512Diagnostics(mbx.engine.statistics, mbx.pressureTotals)},
      {"MBXGPUCBMCTrialEnergies", forceField.mbxCBMC.gpuTrialEnergies},
      {"MBXGPUCBMCBufferedTransfers", forceField.mbxCBMC.gpuBufferedTransfers},
      {"MBXGPUCBMCResidentGuests", forceField.mbxCBMC.gpuResidentGuests},
      {"MBXParallelCO2CBMC", forceField.mbxCBMC.parallelCO2.value_or(false)}};
  for (const auto& [intKey, intVal] : mbx.acceleration.requestedInts)
  {
    result["MBXMCInputOverrides"][intKey] = intVal;
  }
  if (!mbx.acceleration.planNotes.empty()) result["MBXPlanNotes"] = mbx.acceleration.planNotes;
  const auto& diagnostics = mbx.engine.statistics;
  if (const auto& sink = energyTermsLogSink; sink.numerical)
  {
    result["MBXNumericalDiagnostics"]["trial_log"] = {{"file", sink.numericalPath},
                                                      {"rows", sink.rows},
                                                      {"da2_replayed", sink.compared},
                                                      {"da2_decision_differences", sink.flips}};
  }
  if (mbx.acceleration.gpuFP32DefectCorrection || mbx.acceleration.gpuHylleraasEnergy)
  {
    auto& solver = result["MBXNumericalDiagnostics"]["molecular_pcg_run"];
    solver = {{"solves", diagnostics.experimentalPCGSolves},
              {"fp32_inner_steps", diagnostics.fp32InnerSteps},
              {"corrections", diagnostics.fp32Corrections},
              {"fp64_fallbacks", diagnostics.fp32Fallbacks}};
    if (diagnostics.experimentalPCGSolves)
    {
      solver["max_true_residual_squared"] = diagnostics.experimentalMaxResidual2;
      solver["max_abs_hylleraas_correction_kcal_mol"] = diagnostics.maxAbsHylleraasCorrection;
    }
  }
  if (mbx.acceleration.espValidationEvery)
  {
    const auto values = [](const auto& d)
    {
      nlohmann::json row = {{"samples", d.samples}, {"above_threshold", d.aboveThreshold}};
      if (d.samples)
      {
        row["signed_mean"] = d.mean();
        row["rms"] = d.rms();
        row["max_abs"] = d.maximum;
      }
      return row;
    };
    result["MBXNumericalDiagnostics"]["esp_validation_run"] = {
        {"difference", "ESP minus native CPU PME, kcal/mol of box"},
        {"every", mbx.acceleration.espValidationEvery},
        {"threshold_kcal_mol", mbx.acceleration.espWarningThreshold},
        {"eligible", diagnostics.espEligible},
        {"reference_failures", diagnostics.espReferenceFailures},
        {"reference_seconds", diagnostics.espReferenceSeconds},
        {"retained_energy", values(diagnostics.espEnergy)},
        {"permanent_electrostatics", values(diagnostics.espPermanent)},
        {"induced_electrostatics", values(diagnostics.espInduced)},
        {"molecular_trial_delta_u", values(diagnostics.espDeltaU)}};
  }
  if (!mbx.acceleration.accelerationPlan.empty() || mbx.acceleration.genericLocalClusters ||
      mbx.acceleration.mixedMolecularPCG || mbx.acceleration.generatedPIPs || mbx.acceleration.generatedPIPGradients)
  {
    result["MBXAccelerationPlan"] = mbx.acceleration.accelerationPlan;
    if (mbx.acceleration.tuneReport) result["MBXAutoTune"] = *mbx.acceleration.tuneReport;
    result["MBXAutomaticOptions"] = mbx.acceleration.automaticOptions;
    result["MBXGPUPackedTermCalls"] = mbx.engine.statistics.packedTermCalls;
    result["MBXGPUGeneratedPIPs"] = mbx.acceleration.generatedPIPs;
    result["MBXGPUGeneratedPIPGradients"] = mbx.acceleration.generatedPIPGradients;
    result["MBXMolecularPCG"] = mbx.acceleration.mixedMolecularPCG;
    result["MBXGPUMixedDipoleField"] = mbx.acceleration.gpuMixedDipoleField;
    result["MBXLocalUpdatesNative"] = mbx.acceleration.genericLocalClusters;
    result["MBXUseGPUPME"] = mbx.useGPUPME;
    result["MBXNativeClusterTotals"] = {{"reused_2b_3b", mbx.engine.statistics.genericReused},
                                        {"evaluated_2b_3b", mbx.engine.statistics.genericEvaluated},
                                        {"generated_2b_3b", mbx.engine.statistics.genericGenerated},
                                        {"generated_gradient_calls", mbx.engine.statistics.generatedGradientCalls},
                                        {"mixed_pcg_calls", mbx.engine.statistics.mixedPCGCalls},
                                        {"mixed_pcg_fallbacks", mbx.engine.statistics.mixedPCGFallbacks},
                                        {"mixed_pcg_iterations", mbx.engine.statistics.mixedPCGIterations},
                                        {"mixed_pcg_gpu_matvecs", mbx.engine.statistics.mixedGPUCalls},
                                        {"mixed_pcg_gpu_fallbacks", mbx.engine.statistics.mixedGPUFallbacks},
                                        {"fallbacks_2b_3b", mbx.engine.statistics.genericFallbacks}};
    for (const auto& flag : mbx.acceleration.automaticOptions) result["MBXMCInputOverrides"].erase(flag);
  }
  return result;
}

namespace
{
// The MBX state of a system in the binary restart, in the order of the file. Both directions visit this one list,
// so that the reader cannot get out of step with the writer. Device handles, caches and the options that are read
// from the input of every run are not part of it.
template <typename SystemType, typename Visitor>
void visitMBXArchive(SystemType& s, Visitor&& visit)
{
  visit(s.mbx.settings, s.mbx.frameworkPermanentEnergy, s.mbx.settingsFilePath, s.mbx.flexibleWater,
        s.mbx.mutualInduction, s.mbx.useGPUPME, s.mbx.gpuFlexibleWaterElectrostatics, s.mbx.minimizationCluster);
  visit(s.mbx.cacheFrameworkField, s.mbx.reuseStateEnergy, s.mbx.reuseFrameworkSiteFields);
  visit(s.mbx.delayedAcceptance, s.mbx.volumeDelayedAcceptance, s.mbx.cbmcBlockLength, s.mbx.blockDuringEquilibration,
        s.mbx.blockClassicalReference);
  visit(s.mbx.currentIsotropicExcessPressure, s.mbx.gpuFlexibleWaterPressureVirial, s.mbx.gpuRigidWaterPressureVirial);

  auto& mc = s.mbx.acceleration;
  // the solver of the induced dipoles
  visit(mc.genericElectrostatics, mc.mixedMolecularPCG, mc.gpuMixedDipoleField, mc.gpuInductionMolecularPCG,
        mc.gpuFP32DefectCorrection, mc.gpuHylleraasEnergy, mc.gpuInductionStreamOverlap, mc.gpuInductionGeometryGuess,
        mc.gpuInductionGraph, mc.gpuInductionGraphReuse, mc.gpuInductionPollInterval, mc.gpuInductionBatchedChecks,
        mc.gpuInductionConditionalGraph, mc.gpuInductionNeighborPreconditioner, mc.gpuInductionWarmStart,
        mc.gpuInductionDeviceConvergence, mc.gpuPrelayoutInfluence, mc.gpuRealSpaceCellList);
  // the electrostatics of CO2 and water
  visit(mc.gpuCO2ESP, mc.gpuBulkCO2Electrostatics, mc.gpuCO2PairTensorReuse, mc.gpuCO2PermanentPairReuse,
        mc.gpuWaterESP, mc.gpuWaterDampingTable, mc.gpuWaterPermanentFieldOverlap, mc.gpuWaterCuFFTDx,
        mc.gpuWaterMixedGuess, mc.gpuWaterESPGuess, mc.gpuResidentWaterState, mc.gpuWaterEvaluationGraph,
        mc.gpuWaterTrialRollback, mc.espValidationEvery, mc.espWarningThreshold);
  // the many-body polynomials
  visit(mc.generatedPIPs, mc.generatedPIPGradients, mc.genericLocalClusters, mc.localMonomerEnergy,
        mc.localWaterClusters, mc.gpuWaterTwoBody, mc.gpuWaterTwoBodyRebuilds, mc.waterTrimerCache,
        mc.waterTrimerIncidentList, mc.gpuWaterTrimers, mc.gpuWaterTrimerParallelPIP, mc.gpuWaterDimerWarps,
        mc.gpuWaterConcurrentPIP, mc.localCO2Clusters, mc.gpuCO2Trimers);
  // the dimers
  visit(mc.acceptedDimerCache, mc.gpuAcceptedDimerCache, mc.dimerModelCutoff, mc.dimerLinearSearch, mc.gpuDimerList,
        mc.gpuIncrementalDimerSum, mc.dimerSkipHostPairRecords, mc.gpuCompactDimerList, mc.gpuFusedDimerRows,
        mc.gpuPackedTermResults, mc.overlapPolicySpecified, mc.gpuOverlapNonElectrostatics);
  // the dispersion
  visit(mc.localRealDispersion, mc.gpuLocalRealDispersion, mc.gpuRigidWaterDispersionRebuilds,
        mc.profileRealDispersion, mc.verifyLocalRealDispersion, mc.gpuReciprocalDispersion);
  // CBMC and the tuning
  visit(mc.profileCBMC, mc.gpuFrameworkPairDifference, mc.gpuCBMCReusePacking, mc.mbxGPUCBMCTrialGeometry,
        s.forceField.mbxCBMC.gpuBufferedTransfers, mc.autoTunePressure, mc.tuneSnapshot);
  // (whether the trials of CBMC are scored on the device. It was not written, and a continuation that does not
  // name it took it from the buffered transfers, which need it: a run with the scoring and without the buffered
  // transfers was continued without the scoring, or refused where another option of the input asks for it.)
  visit(s.forceField.mbxCBMC.gpuTrialEnergies);
  // the schedules
  visit(mc.gpuCO2PCGFusion, mc.gpuCO2DampingTable, mc.gpuCO2SplineReuse, mc.gpuWaterPairTensorReuse,
        mc.gpuWaterPermanentPairReuse, mc.waterOneBodyDA, mc.waterCBMCSharedNeighbors, mc.gpuInductionBlockCache,
        mc.gpuWaterElectrostaticNeighborList, mc.gpuOptimizedPMEInterpolation, mc.gpuWaterPMEFirst,
        mc.gpuWaterPolarizableSitesOnly, mc.gpuWaterPCGFusion, mc.gpuWaterIncrementalField);
}
}  // namespace

void System::releaseMBXCachesForCheckpoint() const
{
  if (!usesMBX()) return;
  // Execution caches are never serialized. A reader always starts cold.
  if (mbx.acceleration.keepCacheOnCheckpointWrite)
    ++retainedCacheCheckpointWrites;
  else
    mbx.engine.forgetEnergies();
}

void System::writeMBXArchive(Archive<std::ofstream>& archive) const
{
  // (the flag of a deferred energy is not in the file, so that its zero would be read back as the energy of the bare
  // host: a system that an exception left in that state is not written)
  (void)availableBareHostEnergy(mbx);
  visitMBXArchive(*this, [&archive](const auto&... fields) { ((archive << fields), ...); });
}

// 'inArchive': the file has the MBX state, which every version after RASPA 3.1.0 has (one layout: the system has one
// version number per release).
void System::readMBXArchive(Archive<std::ifstream>& archive, bool inArchive, bool forMinimization)
{
  // Everything that is not in the file starts from its default, also in a system that was in use.
  mbx.acceleration = {};
  mbx.frameworkPermanentEnergyValid = false;
  mbx.frameworkPermanentEnergyDeferred = false;
  mbx.frameworkEnergyHostCell = {};
  mbx.frameworkEnergyHostXYZ.clear();
  mbx.blockSurrogate = false;
  mbx.blockGuestEwald.reset();
  mbx.blockGuestEwaldActive = false;
  mbx.blockClassicalActive = false;
  mbx.settingOverrides = {};
  mbx.minimizationBoundarySpecified = false;
  mbx.minimizationGPUWaterTrimerCalls.reset();
  retainedCacheCheckpointWrites = 0;

  if (inArchive)
  {
    visitMBXArchive(*this, [&archive](auto&... fields) { ((archive >> fields), ...); });
  }
  else
  {
    mbx.settings.clear();
    mbx.frameworkPermanentEnergy = 0.0;
    mbx.settingsFilePath.clear();
    mbx.flexibleWater = false;
    mbx.mutualInduction = true;
    mbx.useGPUPME = false;
    mbx.gpuFlexibleWaterElectrostatics = false;
    mbx.minimizationCluster = false;
    mbx.cacheFrameworkField.reset();
    mbx.reuseStateEnergy.reset();
    mbx.reuseFrameworkSiteFields.reset();
    mbx.delayedAcceptance = true;
    mbx.volumeDelayedAcceptance.reset();
    mbx.cbmcBlockLength.reset();
    mbx.blockDuringEquilibration.reset();
    mbx.blockClassicalReference.reset();
    mbx.currentIsotropicExcessPressure.reset();
    mbx.gpuFlexibleWaterPressureVirial = false;
    mbx.gpuRigidWaterPressureVirial = false;
    forceField.mbxCBMC.gpuBufferedTransfers = false;
    forceField.mbxCBMC.gpuTrialEnergies = false;
  }
  // (a pressure from volume perturbations is a scalar: the tensor has no values)
  if (usesIsotropicMBXPressure()) currentExcessPressureTensor = PressureData::unavailableTensor();

  const MBXMCAcceleration& mc = mbx.acceleration;
  if ((mc.gpuFP32DefectCorrection || mc.gpuHylleraasEnergy) &&
      !(usesMBX() && mbx.useGPUPME && mc.gpuInductionMolecularPCG && mbx.mutualInduction))
    throw std::invalid_argument("Archived induction options require molecular PCG with full CUDA induction.");
  if ((mc.espValidationEvery && !(usesMBX() && (mc.gpuCO2ESP || mc.gpuWaterESP))) ||
      !isFiniteDouble(mc.espWarningThreshold) || !(mc.espWarningThreshold > 0.0))
    throw std::invalid_argument("Invalid archived ESP validation settings.");
  if (mbx.minimizationCluster && (!forMinimization || !usesMBX()))
    throw std::invalid_argument("An isolated MBX cluster checkpoint requires the minimization driver");

  if (inArchive)
  {
    if (forMinimization)
      validateMBXMinimization();
    else
      validateMBX();
  }
  forceField.mbxCBMC.gpuTrialGeometry = mc.mbxGPUCBMCTrialGeometry;
  forceField.mbxCBMC.gpuFrameworkPairDifference = mc.gpuFrameworkPairDifference;
  forceField.mbxCBMC.gpuReusePacking = mc.gpuCBMCReusePacking;
  forceField.mbxCBMC.profile = mc.profileCBMC;
  // the kept MBX systems and energies belong to the state that was replaced
  mbx.engine.clear();
  mbx.pressureProbes = {};
}
