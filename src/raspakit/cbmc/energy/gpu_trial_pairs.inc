// Optional FP64 CUDA path for the eligible rigid-molecule Rosenbluth candidates.
// The caller alone generates the candidates, orders the weights, and draws the selected direction.
namespace
{
using GPUTrialSet = std::span<const std::span<const Atom>>;
using GPUTrialEnergies = std::vector<std::optional<RunningEnergy>>;

bool cbmcFlag(const char* key)
{
  const char* value = std::getenv(key);
  return value && std::string_view(value) == "1";
}

struct GPUTrialCounts
{
  std::size_t batches{}, trials{}, fallbacks{}, verified{};
  double maxDifference{};
  std::map<std::string, std::size_t> verifiedByComponent;
  ~GPUTrialCounts()
  {
    if ((batches || fallbacks) && cbmcFlag("RASPA_MBX_CACHE_STATS"))
      std::fprintf(stderr, "RASPA_GPU_CBMC_TRIALS batches=%zu trials=%zu fallbacks=%zu verified=%zu max_abs_internal=%.16g\n",
                   batches, trials, fallbacks, verified, maxDifference);
    if (cbmcFlag("RASPA_MBX_CACHE_STATS"))
      for (const auto& [name, count] : verifiedByComponent)
        std::fprintf(stderr, "RASPA_GPU_CBMC_COMPONENT name=%s verified=%zu\n", name.c_str(), count);
  }
};

struct CBMCProfile
{
  using Clock = std::chrono::steady_clock;
  std::size_t batches{}, trials{};
  double pack{}, device[3]{}, unpack{};
  std::size_t frameworkHits{}, frameworkMisses{};
  ~CBMCProfile()
  {
    if (batches) std::fprintf(stderr, "RASPA_CBMC_PROFILE batches=%zu trials=%zu host_pack_s=%.9f upload_s=%.9f gpu_score_s=%.9f readback_s=%.9f host_unpack_s=%.9f\n",
                              batches,trials,pack,device[0],device[1],device[2],unpack);
    if (batches) std::fprintf(stderr,"RASPA_CBMC_HOST_FRAMEWORK hits=%zu misses=%zu\n",frameworkHits,frameworkMisses);
  }
};

bool gpuTrialPairs(const CBMC::GrowContext& context, const Component& component, GPUTrialSet sets,
                   GPUTrialEnergies& energies, bool* oldGuestOverlap)
{
  Raspa27Scope p27_cbmc_GPU_pack("cbmc_GPU_pack");
  using namespace raspa_cbmc_device;
  const auto& ff = context.forceField;
  thread_local CBMCProfile profile;
  const bool timed = ff.mbxCBMC.profile;
  auto tick = timed ? CBMCProfile::Clock::now() : CBMCProfile::Clock::time_point{};
  const auto& box = context.simulationBox;
  if (context.hasExternalField || sets.empty() || sets.size()>65535 ||
      sets.front().empty() || sets.front().size()>3 || ff.numberOfPseudoAtoms==0 || ff.numberOfPseudoAtoms>256 ||
      ff.data.size()!=ff.numberOfPseudoAtoms*ff.numberOfPseudoAtoms ||
      (ff.useCharge && ff.chargeMethod != ForceField::ChargeMethod::Ewald)) return false;
  const double cutoff = std::max({context.cutOffFrameworkVDW, context.cutOffMoleculeVDW,
                                  ff.useCharge ? context.cutOffCoulomb : 0.0});
  if (cutoff*cutoff >= box.minimumImageRangeSquared()) return false;
  if (context.skipBackgroundMolecule && *context.skipBackgroundMolecule>std::numeric_limits<unsigned int>::max())
    return false;

  const auto inputGuests = ff.omitInterInteractions ? std::span<const Atom>{} : context.moleculeAtoms;
  if (context.frameworkAtoms.size()+inputGuests.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()-256))
    return false;
  auto pack = [&ff](const Atom& a, std::vector<Site>& out)
  {
    if (a.type>=ff.numberOfPseudoAtoms || a.scalingVDW!=1.0 || a.scalingCoulomb!=1.0 || a.groupId!=0) return false;
    out.push_back({a.position.x,a.position.y,a.position.z,a.charge,
                   static_cast<unsigned int>(a.type),static_cast<unsigned int>(a.moleculeId)});
    return true;
  };
  thread_local std::vector<Site> framework, guests, candidates;
  // Packed sites depend on the complete input atom values and on type-range eligibility.
  thread_local std::vector<std::byte> frameworkSnapshot;
  thread_local std::size_t frameworkTypes{};
  thread_local const MCCellList* cachedFrameworkCellList{};
  thread_local std::uint64_t cachedFrameworkCellGen{};
  thread_local const Atom* cachedFrameworkData{};
  thread_local std::size_t cachedFrameworkSize{};
  thread_local std::size_t cachedFrameworkTypes{};
  thread_local unsigned long long packedFrameworkVersion{};
  static std::atomic<unsigned long long> nextPackedFrameworkVersion{1};
  guests.clear(); candidates.clear();
  // Only trial columns were validated in rigidTrialGPUCompatible. Ensure
  // partial regrowth and reordered candidates cannot access another column.
  std::array<bool, 256> trialTypes{};
  for (const auto& site : component.atoms) trialTypes[site.type] = true;
  for (auto set : sets)
  {
    if (set.size()!=sets.front().size()) return false;
    for (const Atom& a : set)
      if (a.type >= trialTypes.size() || !trialTypes[a.type] ||
          readsFrameworkGrid(context,a) || !pack(a,candidates)) return false;
  }
  static_assert(std::is_trivially_copyable_v<Atom>);
  const auto frameworkBytes = std::as_bytes(std::span<const Atom>(context.frameworkAtoms));
  // System::frameworkCellList() is valid iff all framework atoms are rigid; its monotonic generation
  // bumps on every build, invalidation, box change, or cutoff change.
  const bool versionedFramework =
      ff.mbxCBMC.gpuReusePacking && !context.frameworkAtoms.empty() && context.frameworkCellList &&
      context.frameworkCellList->valid && context.frameworkCellList->generation != 0 &&
      context.frameworkCellList->numberOfAtoms == context.frameworkAtoms.size();
  const bool reuseFramework = [&]
  {
    if (versionedFramework)
      return packedFrameworkVersion != 0 && cachedFrameworkCellList == context.frameworkCellList &&
             cachedFrameworkCellGen == context.frameworkCellList->generation &&
             cachedFrameworkData == context.frameworkAtoms.data() &&
             cachedFrameworkSize == context.frameworkAtoms.size() &&
             cachedFrameworkTypes == ff.numberOfPseudoAtoms;
    return ff.mbxCBMC.gpuReusePacking && packedFrameworkVersion != 0 && frameworkTypes == ff.numberOfPseudoAtoms &&
           frameworkSnapshot.size() == frameworkBytes.size() &&
           (frameworkBytes.empty() ||
            std::memcmp(frameworkSnapshot.data(), frameworkBytes.data(), frameworkBytes.size()) == 0);
  }();
  unsigned long long frameworkVersion = 0;
  if (reuseFramework)
  {
    frameworkVersion = packedFrameworkVersion;
  }
  else
  {
    // Invalidate before packing: an ineligible trial or a partial failure must not publish its entries.
    frameworkTypes = 0;
    frameworkSnapshot.clear();
    cachedFrameworkCellList = nullptr;
    cachedFrameworkCellGen = 0;
    cachedFrameworkData = nullptr;
    cachedFrameworkSize = 0;
    cachedFrameworkTypes = 0;
    packedFrameworkVersion = 0;
    framework.clear();
    framework.reserve(context.frameworkAtoms.size());
    for (const Atom& a : context.frameworkAtoms) if (!pack(a,framework)) return false;
    if (versionedFramework)
    {
      cachedFrameworkCellList = context.frameworkCellList;
      cachedFrameworkCellGen = context.frameworkCellList->generation;
      cachedFrameworkData = context.frameworkAtoms.data();
      cachedFrameworkSize = context.frameworkAtoms.size();
      cachedFrameworkTypes = ff.numberOfPseudoAtoms;
      packedFrameworkVersion = nextPackedFrameworkVersion.fetch_add(1, std::memory_order_relaxed);
      frameworkVersion = packedFrameworkVersion;
    }
    else if (ff.mbxCBMC.gpuReusePacking)
    {
      frameworkSnapshot.resize(frameworkBytes.size());
      if (!frameworkBytes.empty())
        std::memcpy(frameworkSnapshot.data(),frameworkBytes.data(),frameworkBytes.size());
      frameworkTypes = ff.numberOfPseudoAtoms;
      packedFrameworkVersion = nextPackedFrameworkVersion.fetch_add(1, std::memory_order_relaxed);
      frameworkVersion = packedFrameworkVersion;
    }
  }
  for (const Atom& a : inputGuests) if (!pack(a,guests)) return false;

  thread_local std::vector<Potential> potentials;
  thread_local unsigned long long cachedPotentialsVersion{};
  thread_local std::size_t cachedPotentialsTypes{};
  const unsigned long long potentialsVersion = static_cast<unsigned long long>(ff.dataVersion);
  const bool reusePotentials = potentialsVersion != 0 && cachedPotentialsVersion == potentialsVersion &&
                               cachedPotentialsTypes == ff.numberOfPseudoAtoms &&
                               potentials.size() == ff.data.size();
  if (!reusePotentials)
  {
    cachedPotentialsVersion = 0;
    cachedPotentialsTypes = 0;
    potentials.clear();
    potentials.reserve(ff.data.size());
    for (const auto& p : ff.data)
    {
      Potential entry{};
      if (p.type==VDWParameters::Type::LennardJones)
      {
        const double sigma2=p.parameters.y*p.parameters.y;
        entry={4*p.parameters.x,sigma2*sigma2*sigma2,0.0,p.shift,1,0};
      }
      else if (p.type==VDWParameters::Type::Morse)
        entry={p.parameters.x,p.parameters.y,p.parameters.z,p.shift,2,0};
      // Other columns retain a zero placeholder. They cannot be indexed by this batch.
      potentials.push_back(entry);
    }
    if (potentialsVersion != 0)
    {
      cachedPotentialsVersion = potentialsVersion;
      cachedPotentialsTypes = ff.numberOfPseudoAtoms;
    }
  }
  const auto& a=box.cell;
  const auto& b=box.inverseCell;
  const auto& t=ff.ewaldRealSpaceTable;
  const bool table=ff.useCharge && ff.useEwaldRealSpaceTable && t.alpha==ff.EwaldAlpha && !t.coefficients.empty();
  if (table && t.coefficients.size()>static_cast<std::size_t>(std::numeric_limits<int>::max())) return false;
  const unsigned long long tableVersion = table ? static_cast<unsigned long long>(t.version) : 0ull;
  const Settings settings{
      {a.m11,a.m12,a.m13,a.m21,a.m22,a.m23,a.m31,a.m32,a.m33},
      {b.m11,b.m12,b.m13,b.m21,b.m22,b.m23,b.m31,b.m32,b.m33},
      context.cutOffFrameworkVDW*context.cutOffFrameworkVDW,context.cutOffMoleculeVDW*context.cutOffMoleculeVDW,
      ff.useCharge ? context.cutOffCoulomb*context.cutOffCoulomb : 0.0,ff.energyOverlapCriteria,
      ff.EwaldAlpha,Units::CoulombicConversionFactor,t.rrMin,t.rrMax,t.inverseSpacing,
      static_cast<int>(ff.numberOfPseudoAtoms),box.type==SimulationBox::Type::Rectangular,
      static_cast<unsigned int>(context.skipBackgroundMolecule.value_or(0)),context.skipBackgroundMolecule.has_value()};
  thread_local std::vector<Result> results;
  results.resize(sets.size());
  const auto packed = timed ? CBMCProfile::Clock::now() : CBMCProfile::Clock::time_point{};
  p27_cbmc_GPU_pack.next("cbmc_GPU_dispatch_and_return");
  double phaseSeconds[3]{};
  if (!raspa_device_cbmc_pairs_versioned(&settings,framework.data(),static_cast<int>(framework.size()),
                            guests.data(),static_cast<int>(guests.size()),candidates.data(),static_cast<int>(sets.size()),
                            static_cast<int>(sets.front().size()),potentials.data(),t.coefficients.data(),
                            table ? static_cast<int>(t.coefficients.size()) : 0,results.data(),ff.mbxCBMC.gpuResidentGuests,
                            context.acceptedGuestOwner, timed ? phaseSeconds : nullptr, ff.mbxCBMC.gpuBufferedTransfers,
                            frameworkVersion, potentialsVersion, tableVersion)) return false;
  if (timed)
  {
    if (reuseFramework) ++profile.frameworkHits; else ++profile.frameworkMisses;
    profile.pack += std::chrono::duration<double>(packed - tick).count();
    for (int i=0;i<3;++i) profile.device[i] += phaseSeconds[i];
    tick = CBMCProfile::Clock::now();
  }
  p27_cbmc_GPU_pack.next("cbmc_GPU_unpack");
  if (oldGuestOverlap) *oldGuestOverlap=false;
  for (std::size_t i=0;i<sets.size();++i)
  {
    const auto& v=results[i];
    // A framework or pocket overlap takes precedence over the old guest overlap in a retrace.
    if (CBMC::insideBlockedPockets(context.framework,component,sets[i]) || v.hostClash) continue;
    if (v.guestClash)
    {
      if (i==0 && oldGuestOverlap) *oldGuestOverlap=true;
      continue;
    }
    auto& e=energies[i].emplace();
    e.frameworkMoleculeVDW=v.frameworkVdw; e.frameworkMoleculeCharge=v.frameworkCharge;
    e.moleculeMoleculeVDW=v.guestVdw; e.moleculeMoleculeCharge=v.guestCharge;
  }
  if (timed)
  {
    ++profile.batches;
    profile.trials += sets.size();
    profile.unpack += std::chrono::duration<double>(CBMCProfile::Clock::now() - tick).count();
  }
  return true;
}

void verifyGPUTrialPairs(const CBMC::GrowContext& context, const Component& component, GPUTrialSet sets,
                         const GPUTrialEnergies& energies, const bool* oldGuestOverlap, GPUTrialCounts& counts)
{
  for (std::size_t i=0;i<sets.size();++i)
  {
    bool clash=false;
    auto ref=CBMC::computeExternalNonOverlappingEnergy(context,component,sets[i],{},
                                                        i==0 && oldGuestOverlap ? &clash : nullptr);
    bool valid=ref.has_value()==energies[i].has_value() && !(i==0 && oldGuestOverlap && clash!=*oldGuestOverlap);
    if (ref && energies[i])
      for (auto term : {&RunningEnergy::frameworkMoleculeVDW,&RunningEnergy::frameworkMoleculeCharge,
                        &RunningEnergy::moleculeMoleculeVDW,&RunningEnergy::moleculeMoleculeCharge})
      {
        const double x=(*ref).*term, y=(*energies[i]).*term;
        const double diff=std::abs(x-y);
        counts.maxDifference=std::max(counts.maxDifference,diff);
        valid=valid && diff<=1.e-6+1.e-11*std::max(std::abs(x),std::abs(y));
      }
    if (!valid)
    {
      std::fprintf(stderr,"GPU CBMC verification failed at trial %zu (valid CPU/GPU %d/%d, max residual %.16g)\n",
                   i,static_cast<int>(ref.has_value()),static_cast<int>(energies[i].has_value()),counts.maxDifference);
      std::abort();
    }
    ++counts.verified;
  }
  counts.verifiedByComponent[component.name] += sets.size();
}
} // namespace
