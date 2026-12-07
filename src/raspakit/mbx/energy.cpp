module;
#include "../interactions/mbx_host_field.h"
#include "bblock/system.h"
#ifdef BUILD_MBX_GPU_PME
#include "potential/electrostatics/guest_pme_cuda.h"
#endif
#include <cstdio>
#include <cstdlib>

module system;

import std;
import finite_double;
import atom;
import component;
import framework;
import simulationbox;
import units;

namespace
{
#ifdef BUILD_MBX_GPU_PME
struct GuestPMEScope
{
  explicit GuestPMEScope(bool useGPU) : previous(mbx_gpu_pme_set_enabled(useGPU)) {}
  ~GuestPMEScope() { mbx_gpu_pme_set_enabled(previous); }
  GuestPMEScope(const GuestPMEScope&) = delete;
  GuestPMEScope& operator=(const GuestPMEScope&) = delete;
  int previous;
};
#endif

struct MBXEnergyTerms
{
  double oneBody{};
  double twoBody{};
  double threeBody{};
  double fourBody{};
  double dispersion{};
  double permanentElectrostatics{};
  double inducedElectrostatics{};

  [[nodiscard]] double includedEnergy() const noexcept
  {
    // RASPA-MBX intentionally delegates guest interactions to the many-body terms below. The MBX 1B,
    // Buckingham, Lennard-Jones, and bare-framework permanent electrostatics are not part of this energy.
    return twoBody + threeBody + fourBody + dispersion + permanentElectrostatics + inducedElectrostatics;
  }
};

bool enabled(const char* name)
{
  const char* value = std::getenv(name);
  return value && std::string_view(value) == "1";
}

// A proposal may append the replaced molecule last. Preserve species, site labels and
// intramolecular order, while treating permutations of identical monomers as the same state.
struct MonomerKey
{
  std::string id;
  std::vector<std::string> siteNames;
  std::vector<double> xyz;
  auto operator<=>(const MonomerKey&) const = default;
};
using Coordinates = std::vector<MonomerKey>;
struct CachedEnergy
{
  Coordinates coordinates;
  MBXEnergyTerms terms;
};
struct Cache
{
  const bool hostRequested = enabled("RASPA_MBX_HOST_CACHE");
  const bool oldRequested = enabled("RASPA_MBX_OLD_CACHE");
  const bool report = enabled("RASPA_MBX_CACHE_STATS");
  bool configured{};
  bool hostEnabled{};
  bool gpuPME{};
  unsigned long long gpuPMECalls{};
  const System* system{};
  std::string settings;
  std::vector<double> box, hostCoordinates, hostCharges;
  double bareEnergy{};
  std::unique_ptr<MBXHost::Field> field;
  // The host potential and field depend only on the site position for this fixed host and mesh.
  // Key the exact coordinate bits, independently of MBX monomer order and trial acceptance.
  using SiteKey = std::array<std::uint64_t, 3>;
  struct SiteEntry
  {
    SiteKey key;
    MBXHost::Values values;
  };
  std::vector<SiteEntry> siteFields;
  std::size_t siteEvaluations{}, siteHits{};
  // Cache the full and reference potential energies separately for the current and proposed configurations.
  std::array<std::array<std::optional<CachedEnergy>, 2>, 2> energies;
  std::size_t exactCalls{}, surrogateCalls{}, exactHits{}, surrogateHits{}, fieldBuilds{}, fieldCalls{};
  ~Cache()
  {
    if (report)
      std::fprintf(stderr, "MBX_CACHE_STATS exact_calls=%zu surrogate_calls=%zu exact_hits=%zu surrogate_hits=%zu host_builds=%zu host_calls=%zu site_evaluations=%zu site_hits=%zu gpu_pme_calls=%llu\n",
                   exactCalls, surrogateCalls, exactHits, surrogateHits, fieldBuilds, fieldCalls, siteEvaluations, siteHits,
                   gpuPMECalls);
  }

  void synchronize(const System& nextSystem, const std::string& nextSettings, const std::vector<double>& nextBox,
                   std::span<const Atom> atoms, double nextBareEnergy, bool useHost)
  {
    bool same = configured && hostEnabled == useHost && gpuPME == nextSystem.mbxUseGPUPME && system == &nextSystem && settings == nextSettings && box == nextBox &&
                bareEnergy == nextBareEnergy && hostCharges.size() == atoms.size();
    for (std::size_t i=0; same && i<atoms.size(); ++i)
    {
      const auto& a = atoms[i];
      same = hostCharges[i] == a.charge && hostCoordinates[3*i] == a.position.x &&
             hostCoordinates[3*i+1] == a.position.y && hostCoordinates[3*i+2] == a.position.z;
    }
    if (same) return;
    field.reset();
    siteFields.clear();
    energies = {};
    system = &nextSystem;
    configured = true;
    hostEnabled = useHost;
    gpuPME = nextSystem.mbxUseGPUPME;
    settings = nextSettings;
    box = nextBox;
    bareEnergy = nextBareEnergy;
    hostCoordinates.resize(3*atoms.size());
    hostCharges.resize(atoms.size());
    for (std::size_t i=0; i<atoms.size(); ++i)
    {
      hostCharges[i] = atoms[i].charge;
      hostCoordinates[3*i] = atoms[i].position.x;
      hostCoordinates[3*i+1] = atoms[i].position.y;
      hostCoordinates[3*i+2] = atoms[i].position.z;
    }
  }
};
thread_local Cache cache;

Coordinates makeKey(bblock::System& mbx, const std::vector<double>& xyz)
{
  auto ids = mbx.GetMonId();
  const auto counts = mbx.GetSitesVector();
  const auto siteNames = mbx.GetAtomNames();
  Coordinates key;
  key.reserve(ids.size());
  std::size_t first = 0;
  for (std::size_t i = 0; i < ids.size(); ++i)
  {
    const std::size_t end = first + counts[i];
    key.push_back({std::move(ids[i]), {siteNames.begin() + first, siteNames.begin() + end},
                                      {xyz.begin() + 3 * first, xyz.begin() + 3 * end}});
    first = end;
  }
  std::sort(key.begin(), key.end());
  return key;
}

void setPeriodicCell(bblock::System& mbx, const SimulationBox& simulationBox)
{
  std::vector<double> box{simulationBox.cell.mm[0][0], simulationBox.cell.mm[0][1], simulationBox.cell.mm[0][2],
                          simulationBox.cell.mm[1][0], simulationBox.cell.mm[1][1], simulationBox.cell.mm[1][2],
                          simulationBox.cell.mm[2][0], simulationBox.cell.mm[2][1], simulationBox.cell.mm[2][2]};

  for (double& value : box)
  {
    if (std::abs(value) < 1.0e-10) value = 0.0;
  }
  mbx.SetPBC(box);
}

void advanceTag(int& nextTag, std::size_t numberOfAtoms)
{
  if (numberOfAtoms > static_cast<std::size_t>(std::numeric_limits<int>::max() - nextTag))
  {
    throw std::overflow_error("[MBX]: atom tags exceed the range supported by MBX");
  }
  nextTag += static_cast<int>(numberOfAtoms);
}

void addMonomer(bblock::System& mbx, const Component& component, std::span<const Atom> atoms, int& nextTag)
{
  if (atoms.size() != component.atoms.size())
  {
    throw std::runtime_error("[MBX]: component '" + component.name + "' expects " + std::to_string(component.atoms.size()) +
                             " atoms per monomer, received " + std::to_string(atoms.size()));
  }

  std::vector<double> coordinates(3 * atoms.size());
  std::vector<std::string> atomNames(atoms.size());
  for (std::size_t atomIndex = 0; atomIndex < atoms.size(); ++atomIndex)
  {
    coordinates[3 * atomIndex] = atoms[atomIndex].position.x;
    coordinates[3 * atomIndex + 1] = atoms[atomIndex].position.y;
    coordinates[3 * atomIndex + 2] = atoms[atomIndex].position.z;
    // The RASPA-MBX settings/database convention uses the numeric RASPA pseudo-atom type as the MBX site name.
    atomNames[atomIndex] = std::to_string(static_cast<std::size_t>(atoms[atomIndex].type));
  }

  mbx.AddMonomer(std::move(coordinates), std::move(atomNames), component.name, 1, nextTag);
  advanceTag(nextTag, atoms.size());
}

void addSystemMonomers(bblock::System& mbx, const System& system, const std::vector<Component>& components,
                       std::span<const Atom> moleculeAtoms, int& nextTag,
                       std::optional<std::pair<std::size_t, std::size_t>> excludedMolecule = std::nullopt)
{
  if (components.size() != system.numberOfMoleculesPerComponent.size())
  {
    throw std::runtime_error("[MBX]: component and molecule-count arrays have inconsistent sizes");
  }

  std::size_t moleculeOffset{};
  for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
  {
    const std::size_t atomsPerMolecule = components[componentId].atoms.size();
    const std::size_t moleculeCount = system.numberOfMoleculesPerComponent[componentId];
    if (atomsPerMolecule == 0 && moleculeCount != 0)
    {
      throw std::runtime_error(
          "[MBX]: component '" + components[componentId].name + "' has molecules but no atoms");
    }
    if (moleculeOffset > moleculeAtoms.size() ||
        (atomsPerMolecule != 0 && moleculeCount > (moleculeAtoms.size() - moleculeOffset) / atomsPerMolecule))
    {
      throw std::runtime_error(
          "[MBX]: molecule atom storage is too short for component '" + components[componentId].name + "'");
    }

    for (std::size_t moleculeId = 0; moleculeId < moleculeCount; ++moleculeId)
    {
      if (excludedMolecule == std::pair{componentId, moleculeId}) continue;
      const std::size_t base = moleculeOffset + moleculeId * atomsPerMolecule;
      addMonomer(mbx, components[componentId], moleculeAtoms.subspan(base, atomsPerMolecule), nextTag);
    }
    moleculeOffset += atomsPerMolecule * moleculeCount;
  }

  if (moleculeOffset != moleculeAtoms.size())
  {
    throw std::runtime_error(
        "[MBX]: molecule atom storage has " + std::to_string(moleculeAtoms.size() - moleculeOffset) + " unaccounted atoms");
  }
}

void addFrameworkCharges(bblock::System& mbx, const std::optional<Framework>& framework,
                         std::span<const Atom> frameworkAtoms, int& nextTag)
{
  if (!framework.has_value())
  {
    if (!frameworkAtoms.empty())
    {
      throw std::runtime_error("[MBX]: framework atoms were supplied without a framework");
    }
    return;
  }
  if (frameworkAtoms.empty()) return;

  std::vector<double> coordinates(3 * frameworkAtoms.size());
  std::vector<double> charges(frameworkAtoms.size());
  std::vector<std::size_t> isLocal(frameworkAtoms.size(), 1);
  std::vector<int> tags(frameworkAtoms.size());
  for (std::size_t atomIndex = 0; atomIndex < frameworkAtoms.size(); ++atomIndex)
  {
    coordinates[3 * atomIndex] = frameworkAtoms[atomIndex].position.x;
    coordinates[3 * atomIndex + 1] = frameworkAtoms[atomIndex].position.y;
    coordinates[3 * atomIndex + 2] = frameworkAtoms[atomIndex].position.z;
    charges[atomIndex] = frameworkAtoms[atomIndex].charge;
    tags[atomIndex] = nextTag;
    advanceTag(nextTag, 1);
  }
  mbx.SetExternalChargesAndPositions(std::move(charges), std::move(coordinates), std::move(isLocal), std::move(tags));
}

[[nodiscard]] MBXEnergyTerms evaluateMBX(bblock::System& mbx, double bareFrameworkPermanentEnergy, bool usedHost,
                                         bool useBlockSurrogate)
{
  if (mbx.GetNumMon() == 0) return {};

  constexpr bool calculateGradients{false};
  MBXEnergyTerms terms;
  terms.oneBody = mbx.OneBodyEnergy(calculateGradients);
  terms.twoBody = mbx.TwoBodyEnergy(calculateGradients);
  terms.threeBody = mbx.ThreeBodyEnergy(calculateGradients);
  terms.fourBody = mbx.FourBodyEnergy(calculateGradients);
  terms.dispersion = mbx.Dispersion(calculateGradients);
  // Buckingham and Lennard-Jones are deliberately neither evaluated nor included: RASPA supplies only
  // the framework-guest VDW term, while MBX supplies the retained many-body guest terms.
  if (useBlockSurrogate)
  {
    // The permanent term is independent of induced dipoles. The stock iterative solver exits before its
    // first dipole-field FFT for finite trial fields at this tolerance. Its trial dipoles are discarded.
    mbx.SetDipoleMethod("iter");
    mbx.SetDipoleTol(1.e60);
  }
  mbx.Electrostatics(calculateGradients);
  terms.permanentElectrostatics = mbx.GetPermanentElectrostaticEnergy() +
      (usedHost ? mbx.GetPermanentElectrostaticEnergyExternalFieldContribution() : -bareFrameworkPermanentEnergy);
  terms.inducedElectrostatics = useBlockSurrogate ? 0.0 : mbx.GetInducedElectrostaticEnergy();
  return terms;
}

MBXEnergyTerms finishEvaluation(bblock::System& mbx, const System& system,
                                const SimulationBox& simulationBox, const std::optional<Framework>& framework,
                                std::span<const Atom> frameworkAtoms, int& nextTag)
{
  const std::string& settings = system.mbxSettings;
  const bool useBlockSurrogate = system.mbxBlockSurrogate;
  mbx.SetUpFromJson(settings);
  const bool useHost = system.mbxCacheFrameworkField.value_or(cache.hostRequested);
  const bool useOld = system.mbxReuseStateEnergy.value_or(cache.oldRequested);
  // Custom external parameter files can change independently of the main configuration.
  bool eligible = false;
  bool automaticGrid = false;
  if (useOld || (useHost && !frameworkAtoms.empty()))
  {
    const auto config = mbx.GetJsonConfig().at("MBX");
    eligible = config.at("monomers_file") == "" && config.at("nonbonded_file") == "" && config.at("connectivity_file") == "";
    automaticGrid = config.at("grid_fftdim_elec").empty();
  }
  bool usedHost = false;
  std::vector<double> xyz;
  Coordinates key;
  bool useMemo = false;
  auto& entries = cache.energies[useBlockSurrogate ? 1 : 0];
  if (eligible)
  {
    // This installs the physical cell even for the first lookup after a restart, or after a volume change.
    setPeriodicCell(mbx, simulationBox);
    const auto box = mbx.GetBox();
    cache.synchronize(system, settings, box, frameworkAtoms, system.mbxFrameworkPermanentEnergy, useHost);
    // SetPBC rebuilt the virtual sites (including the MB-pol M site). GetXyz returns every
    // electrostatic site in the same input order expected by the external-field setter.
    xyz = mbx.GetXyz();
    useMemo = useOld && std::ranges::all_of(xyz, isFiniteDouble);
    if (useMemo)
    {
      key = makeKey(mbx, xyz);
      if (entries[1] && entries[1]->coordinates == key) std::swap(entries[0], entries[1]);
      if (entries[0] && entries[0]->coordinates == key)
      {
        ++(useBlockSurrogate ? cache.surrogateHits : cache.exactHits);
        return entries[0]->terms;
      }
    }
    double alpha{}, density{};
    std::size_t order{};
    mbx.GetEwaldParamsElectrostatics(alpha, density, order);
    const double cutoff = mbx.GetRealspaceCutoff();
    if (useHost && automaticGrid && framework && !frameworkAtoms.empty() && !xyz.empty() &&
        alpha > 0.0 && density > 0.0 && order >= 2 && MBXHost::Field::supports(box, cutoff))
    {
      if (!cache.field)
      {
        cache.field = std::make_unique<MBXHost::Field>(box, cache.hostCoordinates, cache.hostCharges, alpha,
                                                       density, static_cast<int>(order), cutoff);
        ++cache.fieldBuilds;
      }
      const bool reuseSites = system.mbxReuseFrameworkSiteFields.value_or(false);
      std::vector<Cache::SiteEntry> nextSites;
      if (reuseSites) nextSites.reserve(xyz.size() / 3);
      std::vector<double> phi(xyz.size() / 3), field(xyz.size());
      for (std::size_t i = 0; i < phi.size(); ++i)
      {
        const MBXHost::Vec position{xyz[3*i], xyz[3*i+1], xyz[3*i+2]};
        const auto siteKey = std::bit_cast<Cache::SiteKey>(position);
        auto previous = cache.siteFields.end();
        if (reuseSites)
          previous = std::lower_bound(cache.siteFields.begin(), cache.siteFields.end(), siteKey,
                                      [](const Cache::SiteEntry& entry, const Cache::SiteKey& key) { return entry.key < key; });
        MBXHost::Values values;
        if (previous != cache.siteFields.end() && previous->key == siteKey)
        {
          values = previous->values;
          ++cache.siteHits;
        }
        else
        {
          values = cache.field->sample(position);
          ++cache.siteEvaluations;
        }
        if (reuseSites) nextSites.push_back({siteKey, values});
        phi[i] = values[0];
        std::copy_n(values.begin() + 1, 3, field.begin() + 3*i);
      }
      mbx.SetExternalElectrostaticPotentialAndFieldInSites(std::move(phi), std::move(field));
      // A rejected trial can safely supply an identical position. Keep just the latest probe set.
      std::sort(nextSites.begin(), nextSites.end(),
                [](const Cache::SiteEntry& a, const Cache::SiteEntry& b) { return a.key < b.key; });
      cache.siteFields = std::move(nextSites);
      usedHost = true;
      ++cache.fieldCalls;
    }
  }
  if (!usedHost)
  {
    addFrameworkCharges(mbx, framework, frameworkAtoms, nextTag);
    setPeriodicCell(mbx, simulationBox);
  }
  if (mbx.GetNumMon()) ++(useBlockSurrogate ? cache.surrogateCalls : cache.exactCalls);
#ifdef BUILD_MBX_GPU_PME
  const GuestPMEScope device(system.mbxUseGPUPME);
  const auto callsBefore = mbx_gpu_pme_call_count();
#endif
  const auto terms = evaluateMBX(mbx, system.mbxFrameworkPermanentEnergy, usedHost, useBlockSurrogate);
#ifdef BUILD_MBX_GPU_PME
  cache.gpuPMECalls += mbx_gpu_pme_call_count() - callsBefore;
#endif
  if (useMemo)
  {
    entries[1] = std::move(entries[0]);
    entries[0] = CachedEnergy{std::move(key), terms};
  }
  return terms;
}

}  // namespace

bool System::mbxAvailable() { return true; }

double System::mbxEnergy(std::size_t component, std::optional<std::size_t> replacedMolecule,
                         std::span<const Atom> trial, std::array<double, 7>* terms) const
{
  if ((replacedMolecule || !trial.empty()) && component >= components.size())
    throw std::out_of_range("MBX trial component is outside the system");
  if (replacedMolecule && *replacedMolecule >= numberOfMoleculesPerComponent.at(component))
    throw std::out_of_range("MBX trial molecule is outside the component");
  bblock::System mbx;
  int nextTag = 1;
  std::optional<std::pair<std::size_t, std::size_t>> excluded;
  if (replacedMolecule) excluded.emplace(component, *replacedMolecule);
  addSystemMonomers(mbx, *this, components, spanOfMoleculeAtoms(), nextTag, excluded);
  if (!trial.empty()) addMonomer(mbx, components.at(component), trial, nextTag);
  const auto energy = finishEvaluation(mbx, *this, simulationBox, framework, spanOfFrameworkAtoms(), nextTag);
  if (terms)
    *terms = {energy.oneBody,
              energy.twoBody,
              energy.threeBody,
              energy.fourBody,
              energy.dispersion,
              energy.permanentElectrostatics,
              energy.inducedElectrostatics};
  return energy.includedEnergy() / Units::EnergyToKCalPerMol;
}

void System::configureMBX(const std::string& path)
{
  if (mbxUseGPUPME)
  {
#ifdef BUILD_MBX_GPU_PME
    if (mbx_gpu_pme_hook_version() != 1)
      throw std::runtime_error("Incompatible MBX CUDA PME extension");
    mbx_gpu_pme_require_device();
#else
    throw std::runtime_error("MBXUseGPUPME requires RASPA built with -DBUILD_MBX_GPU_PME=ON");
#endif
  }
  std::ifstream input(path, std::ios::binary);
  if (!input) throw std::runtime_error("Could not open MBXSettingsFile '" + path + "'");
  std::ostringstream buffer;
  buffer << input.rdbuf();
  std::string settings = std::move(buffer).str();
  if (!input || !buffer || settings.empty()) throw std::runtime_error("Could not read MBX settings");
  if (framework && framework->hasMobileAtoms()) throw std::runtime_error("MBX requires a fixed framework");
  mbxSettingsFilePath = path;
  mbxSettings = std::move(settings);
  refreshMBXFrameworkEnergy();
}

void System::refreshMBXFrameworkEnergy()
{
  bblock::System bare;
  bare.SetUpFromJson(mbxSettings);
  double permanentEnergy = 0.0;
  if (framework)
  {
    int nextTag = 1;
    addFrameworkCharges(bare, framework, spanOfFrameworkAtoms(), nextTag);
    setPeriodicCell(bare, simulationBox);
    bare.Electrostatics(false);
    permanentEnergy = bare.GetPermanentElectrostaticEnergy();
  }
  mbxFrameworkPermanentEnergy = permanentEnergy;
}
