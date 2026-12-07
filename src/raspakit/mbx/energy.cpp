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
  // The sum of the included terms in kcal/mol. evaluateMBX calculates it one time. A reused energy then has the
  // same bits as the energy of the evaluation that stored it, also with -ffast-math.
  double included{};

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

bool disabled(const char* name)
{
  const char* value = std::getenv(name);
  return value && std::string_view(value) == "0";
}

// The key of a configuration holds one record for each molecule: the component, then the type and the
// exact coordinate bits of each atom in intramolecular order. MBX receives the same data, so equal keys
// give equal energies. A proposal may append the replaced molecule last. The records are therefore
// sorted, which treats permutations of identical molecules as the same state.
using MoleculeKey = std::vector<std::uint64_t>;
using Coordinates = std::vector<MoleculeKey>;
struct CachedEnergy
{
  Coordinates coordinates;
  MBXEnergyTerms terms;
};
struct Cache
{
  const bool hostRequested = enabled("RASPA_MBX_HOST_CACHE");
  // Reuse of state energies is the default. RASPA_MBX_OLD_CACHE=0 turns it off.
  const bool oldRequested = !disabled("RASPA_MBX_OLD_CACHE");
  const bool report = enabled("RASPA_MBX_CACHE_STATS");
  // The default looks up the state before MBX setup. Use 0 to measure a lookup after setup.
  const bool early = !disabled("RASPA_MBX_EARLY_MEMO");
  std::size_t earlyExact{}, earlyReference{};
  bool configured{};
  bool hostEnabled{};
  bool gpuPME{};
  unsigned long long gpuPMECalls{};
  const System* system{};
  std::string settings;
  // Properties of the settings text that MBX parsed last.
  std::string parsedSettings;
  bool parsed{};
  bool builtIn{};        // No external parameter file. Such a file can change independently of the settings.
  bool automaticGrid{};  // MBX derives the electrostatic mesh from the grid density.
  std::vector<double> box, hostCoordinates, hostCharges;
  // MBX identifies a monomer by the component name. The key of a configuration holds the component index.
  std::vector<std::string> species;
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
      std::fprintf(stderr, "MBX_EARLY_MEMO exact_hits=%zu reference_hits=%zu enabled=%d\n", earlyExact, earlyReference,
                   int(early));
    if (report)
      std::fprintf(stderr,
                   "MBX_CACHE_STATS exact_calls=%zu surrogate_calls=%zu exact_hits=%zu surrogate_hits=%zu "
                   "host_builds=%zu host_calls=%zu site_evaluations=%zu site_hits=%zu gpu_pme_calls=%llu\n",
                   exactCalls, surrogateCalls, exactHits, surrogateHits, fieldBuilds, fieldCalls, siteEvaluations,
                   siteHits, gpuPMECalls);
  }

  // MBX reports the parsed configuration. Parse each settings text once, on an empty system.
  void learn(const std::string& text)
  {
    if (parsed && parsedSettings == text) return;
    parsed = false;
    bblock::System probe;
    probe.SetUpFromJson(text);
    const auto config = probe.GetJsonConfig().at("MBX");
    builtIn =
        config.at("monomers_file") == "" && config.at("nonbonded_file") == "" && config.at("connectivity_file") == "";
    automaticGrid = config.at("grid_fftdim_elec").empty();
    parsedSettings = text;
    parsed = true;
  }

  // Each model keeps two entries: the current and the proposed configuration.
  const MBXEnergyTerms* find(bool surrogate, const Coordinates& key)
  {
    auto& entries = energies[surrogate ? 1 : 0];
    if (entries[1] && entries[1]->coordinates == key) std::swap(entries[0], entries[1]);
    if (entries[0] && entries[0]->coordinates == key)
    {
      ++(surrogate ? surrogateHits : exactHits);
      if (early) ++(surrogate ? earlyReference : earlyExact);
      return &entries[0]->terms;
    }
    return nullptr;
  }

  void store(bool surrogate, Coordinates key, const MBXEnergyTerms& terms)
  {
    auto& entries = energies[surrogate ? 1 : 0];
    entries[1] = std::move(entries[0]);
    entries[0] = CachedEnergy{std::move(key), terms};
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
    same = same && species.size() == nextSystem.components.size();
    for (std::size_t i = 0; same && i < species.size(); ++i) same = species[i] == nextSystem.components[i].name;
    if (same) return;
    field.reset();
    siteFields.clear();
    energies = {};
    species.clear();
    for (const Component& component : nextSystem.components) species.push_back(component.name);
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

void appendMoleculeKey(Coordinates& key, std::size_t componentId, std::span<const Atom> atoms, bool& finite)
{
  MoleculeKey molecule;
  molecule.reserve(1 + 4 * atoms.size());
  molecule.push_back(static_cast<std::uint64_t>(componentId));
  for (const Atom& atom : atoms)
  {
    molecule.push_back(static_cast<std::uint64_t>(atom.type));
    for (const double value : {atom.position.x, atom.position.y, atom.position.z})
    {
      finite = finite && isFiniteDouble(value);
      molecule.push_back(std::bit_cast<std::uint64_t>(value));
    }
  }
  key.push_back(std::move(molecule));
}

// The key describes the molecules that addSystemMonomers and addMonomer give to MBX, without an MBX system.
// No key is returned when the configuration cannot be described exactly. The evaluation then reports the error.
std::optional<Coordinates> makeKey(const System& system, std::span<const Atom> moleculeAtoms,
                                   std::optional<std::pair<std::size_t, std::size_t>> excludedMolecule,
                                   std::size_t trialComponent, std::span<const Atom> trial)
{
  const std::vector<Component>& components = system.components;
  if (components.size() != system.numberOfMoleculesPerComponent.size()) return std::nullopt;
  if (!trial.empty() && trial.size() != components[trialComponent].atoms.size()) return std::nullopt;

  Coordinates key;
  bool finite = true;
  std::size_t moleculeOffset{};
  for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
  {
    const std::size_t atomsPerMolecule = components[componentId].atoms.size();
    const std::size_t moleculeCount = system.numberOfMoleculesPerComponent[componentId];
    if (atomsPerMolecule == 0 && moleculeCount != 0) return std::nullopt;
    if (moleculeOffset > moleculeAtoms.size() ||
        (atomsPerMolecule != 0 && moleculeCount > (moleculeAtoms.size() - moleculeOffset) / atomsPerMolecule))
      return std::nullopt;

    for (std::size_t moleculeId = 0; moleculeId < moleculeCount; ++moleculeId)
    {
      if (excludedMolecule == std::pair{componentId, moleculeId}) continue;
      const std::size_t base = moleculeOffset + moleculeId * atomsPerMolecule;
      appendMoleculeKey(key, componentId, moleculeAtoms.subspan(base, atomsPerMolecule), finite);
    }
    moleculeOffset += atomsPerMolecule * moleculeCount;
  }
  if (moleculeOffset != moleculeAtoms.size()) return std::nullopt;
  if (!trial.empty()) appendMoleculeKey(key, trialComponent, trial, finite);
  if (!finite) return std::nullopt;
  std::sort(key.begin(), key.end());
  return key;
}

std::vector<double> periodicCell(const SimulationBox& simulationBox)
{
  std::vector<double> box{simulationBox.cell.mm[0][0], simulationBox.cell.mm[0][1], simulationBox.cell.mm[0][2],
                          simulationBox.cell.mm[1][0], simulationBox.cell.mm[1][1], simulationBox.cell.mm[1][2],
                          simulationBox.cell.mm[2][0], simulationBox.cell.mm[2][1], simulationBox.cell.mm[2][2]};

  for (double& value : box)
  {
    if (std::abs(value) < 1.0e-10) value = 0.0;
  }
  return box;
}

void setPeriodicCell(bblock::System& mbx, const SimulationBox& simulationBox)
{
  mbx.SetPBC(periodicCell(simulationBox));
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
#ifdef MBX_HAS_RASPA_MC_DISPERSION
  terms.dispersion = calculateGradients ? mbx.Dispersion(true) : raspa_mbx_mc_dispersion(&mbx);
#else
  terms.dispersion = mbx.Dispersion(calculateGradients);
#endif
  // Buckingham and Lennard-Jones are deliberately neither evaluated nor included: RASPA supplies only
  // the framework-guest VDW term, while MBX supplies the retained many-body guest terms.
  if (useBlockSurrogate)
  {
    // The permanent term is independent of induced dipoles. The stock iterative solver exits before its
    // first dipole-field FFT for finite trial fields at this tolerance. Its trial dipoles are discarded.
    mbx.SetDipoleMethod("iter");
    mbx.SetDipoleTol(1.e60);
  }
#if defined(BUILD_MBX_GPU_PME) && defined(MBX_HAS_RASPA_MC_ELECTROSTATICS)
  if constexpr (calculateGradients)
    mbx.Electrostatics(true);
  else
    raspa_mbx_mc_electrostatics(&mbx);
#else
  mbx.Electrostatics(calculateGradients);
#endif
  terms.permanentElectrostatics = mbx.GetPermanentElectrostaticEnergy() +
      (usedHost ? mbx.GetPermanentElectrostaticEnergyExternalFieldContribution() : -bareFrameworkPermanentEnergy);
  terms.inducedElectrostatics = useBlockSurrogate ? 0.0 : mbx.GetInducedElectrostaticEnergy();
  terms.included = terms.includedEnergy();
  return terms;
}

// The caller synchronized the cache with this system when useHostField is true.
MBXEnergyTerms finishEvaluation(bblock::System& mbx, const System& system,
                                const SimulationBox& simulationBox, const std::optional<Framework>& framework,
                                std::span<const Atom> frameworkAtoms, int& nextTag, bool useHostField)
{
  const bool useBlockSurrogate = system.mbxBlockSurrogate;
  bool usedHost = false;
  if (useHostField)
  {
    // This installs the physical cell even for the first evaluation after a restart, or after a volume change.
    setPeriodicCell(mbx, simulationBox);
    const auto box = mbx.GetBox();
    // SetPBC rebuilt the virtual sites (including the MB-pol M site). GetXyz returns every
    // electrostatic site in the same input order expected by the external-field setter.
    const std::vector<double> xyz = mbx.GetXyz();
    double alpha{}, density{};
    std::size_t order{};
    mbx.GetEwaldParamsElectrostatics(alpha, density, order);
    const double cutoff = mbx.GetRealspaceCutoff();
    if (!xyz.empty() && alpha > 0.0 && density > 0.0 && order >= 2 && MBXHost::Field::supports(box, cutoff))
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
  std::optional<std::pair<std::size_t, std::size_t>> excluded;
  if (replacedMolecule) excluded.emplace(component, *replacedMolecule);
  const auto report = [terms](const MBXEnergyTerms& energy)
  {
    if (terms)
      *terms = {energy.oneBody,
                energy.twoBody,
                energy.threeBody,
                energy.fourBody,
                energy.dispersion,
                energy.permanentElectrostatics,
                energy.inducedElectrostatics};
    return energy.included / Units::EnergyToKCalPerMol;
  };

  const std::span<const Atom> frameworkAtoms = spanOfFrameworkAtoms();
  if (!framework && !frameworkAtoms.empty())
    throw std::runtime_error("[MBX]: framework atoms were supplied without a framework");
  const bool useBlockSurrogate = mbxBlockSurrogate;
  const bool useHost = mbxCacheFrameworkField.value_or(cache.hostRequested);
  const bool useOld = mbxReuseStateEnergy.value_or(cache.oldRequested);
  // Custom external parameter files can change independently of the main configuration.
  bool eligible = false;
  if (useOld || (useHost && !frameworkAtoms.empty()))
  {
    cache.learn(mbxSettings);
    eligible = cache.builtIn;
  }
  std::optional<Coordinates> key;
  if (eligible)
  {
    cache.synchronize(*this, mbxSettings, periodicCell(simulationBox), frameworkAtoms, mbxFrameworkPermanentEnergy,
                      useHost);
    // Look for the energy of this configuration before MBX builds its system. A match costs one
    // comparison of the sorted molecule records when the previous state is in the memo.
    if (useOld) key = makeKey(*this, spanOfMoleculeAtoms(), excluded, component, trial);
    if (key && cache.early)
      if (const auto* known = cache.find(useBlockSurrogate, *key)) return report(*known);
  }

  bblock::System mbx;
  int nextTag = 1;
  addSystemMonomers(mbx, *this, components, spanOfMoleculeAtoms(), nextTag, excluded);
  if (!trial.empty()) addMonomer(mbx, components.at(component), trial, nextTag);
  mbx.SetUpFromJson(mbxSettings);
  if (key && !cache.early)
  {
    setPeriodicCell(mbx, simulationBox);
    if (const auto* known = cache.find(useBlockSurrogate, *key)) return report(*known);
  }
  const bool useHostField =
      eligible && useHost && cache.automaticGrid && framework.has_value() && !frameworkAtoms.empty();
  const MBXEnergyTerms energy =
      finishEvaluation(mbx, *this, simulationBox, framework, frameworkAtoms, nextTag, useHostField);
  if (key) cache.store(useBlockSurrogate, std::move(*key), energy);
  return report(energy);
}

void System::configureMBX(const std::string& path)
{
  if (mbxUseGPUPME)
  {
#ifdef BUILD_MBX_GPU_PME
    if (mbx_gpu_pme_hook_version() != 1) throw std::runtime_error("Incompatible MBX CUDA PME extension");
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
  mbxSettings = mbxSettingsWithOverrides(std::move(settings));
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
