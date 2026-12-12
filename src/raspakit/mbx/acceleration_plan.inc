// Included in the input reader after module imports. Resolve once at startup,
// from the *declared* species, never from the instantaneous GCMC population.
namespace
{
struct MBXPlan
{
  bool enabled{}, strict{}, gpu{}, local{}, cache{}, full{}, esp{}, nativeClusters{}, generic{};
  std::string solver, route;
  std::vector<std::string> automatic;

  void set(auto& input, const char* key, auto value)
  {
    if (input.contains(key)) return;  // Existing fine-grained overrides win.
    input[key] = value;
    automatic.emplace_back(key);
  }

  static bool flag(const auto& input, const char* key, bool fallback = false)
  {
    if (!input.contains(key)) return fallback;
    if (!input.at(key).is_boolean()) throw std::invalid_argument(std::string(key) + " must be boolean");
    return input.at(key).template get<bool>();
  }

  static bool environment(const char* name)
  {
    const char* value = std::getenv(name);
    return value && std::string_view(value) == "1";
  }

  void prepare(auto& input, bool mc, bool framework)
  {
    if (!(input.contains("MBXAcceleration") || input.contains("MBXDevice") || input.contains("MBXElectrostatics") ||
          input.contains("MBXPolarizationSolver") || input.contains("MBXLocalUpdates") || input.contains("MBXCache")))
      return;
    if (!mc) throw std::invalid_argument("MBX acceleration settings require UseMBX and MonteCarlo");
    const auto choice = [&](const char* name, std::initializer_list<std::string_view> choices)
    {
      if (!input.contains(name)) return std::string(*choices.begin());
      if (input.at(name).is_string())
      {
        const auto s = input.at(name).template get<std::string>();
        for (auto c : choices)
          if (caseInSensStringCompare(s, std::string(c))) return std::string(c);
      }
      throw std::invalid_argument(std::string("Invalid setting for ") + name);
    };
    const auto policy = choice("MBXAcceleration", {"Auto", "Strict", "Custom"});
    if (policy == "Custom")
    {
      for (auto k : {"MBXDevice", "MBXElectrostatics", "MBXPolarizationSolver", "MBXLocalUpdates", "MBXCache"})
        if (input.contains(k)) throw std::invalid_argument("Custom requires the original individual MBX options");
      return;
    }
    enabled = true;
    strict = policy == "Strict";
    solver = choice("MBXPolarizationSolver", {"Auto", "Native", "MolecularPCG"});
    const auto device = choice("MBXDevice", {"Auto", "CPU", "CUDA"});
    const auto electrostatics = choice("MBXElectrostatics", {"PME", "ESP"});
    const bool requestedESP = flag(input, "MBXGPUCO2ESP");
    esp = electrostatics == "ESP" || requestedESP;
    if (requestedESP && input.contains("MBXElectrostatics") && electrostatics == "PME")
      throw std::invalid_argument("Conflicting MBX electrostatics options");
    if ((device == "CPU" && flag(input, "MBXUseGPUPME")) || (device == "CUDA" && !flag(input, "MBXUseGPUPME", true)))
      throw std::invalid_argument("MBXDevice conflicts with MBXUseGPUPME");
    const bool explicitGPU = device == "CUDA" || flag(input, "MBXUseGPUPME") || esp;
    const bool flexible = flag(input, "MBXFlexibleWater");
    const bool flexibleGPU = flag(input, "MBXGPUFlexibleWaterElectrostatics");
    if (flexible && flexibleGPU && (device == "CPU" || !flag(input, "MBXUseGPUPME", true)))
      throw std::invalid_argument("Flexible water electrostatics conflicts with the selected MBX device");
    gpu = device != "CPU" && flag(input, "MBXUseGPUPME", true);
    if (gpu)
    {
      try
      {
        MBXEngine::requireGPUPME();
      }
      catch (const std::exception&)
      {
        if (explicitGPU || flexibleGPU || strict) throw;
        gpu = false;
      }
    }
    full = gpu && environment("MBX_GPU_ELECTROSTATICS") && (!framework || environment("MBX_GPU_FRAMEWORK_FIELD"));
    // Flexible MB-pol requires the full CUDA path. A reciprocal-only device would
    // conflict with the flexible-water settings validated by System.
    if (flexible)
    {
      if (!full || !flag(input, "MBXGPUFlexibleWaterElectrostatics", true))
      {
        if (explicitGPU || flexibleGPU || (strict && gpu))
          throw std::invalid_argument("Flexible GPU water requires MBX_GPU_ELECTROSTATICS=1 and full water support");
        gpu = full = false;
      }
      set(input, "MBXGPUFlexibleWaterElectrostatics", full);
    }
    if (esp && !full)
      throw std::invalid_argument("Requested electrostatics requires the full CUDA path and corresponding environment");
    cache = choice("MBXCache", {"Auto", "Off"}) != "Off";
    local = flag(input, "MBXLocalUpdates", cache);
    set(input, "MBXUseGPUPME", gpu);
    set(input, "MBXReuseStateEnergy", cache);
    if (framework)
    {
      set(input, "MBXCacheFrameworkField", cache);
      set(input, "MBXReuseFrameworkSiteFields", cache && flag(input, "MBXCacheFrameworkField"));
    }
  }

  // A missing pair and a deliberately disabled pair both become Type::None.
  // Check the original declarations once for every CBMC guest, even at N=0.
  static bool usesCBMC(const Component& c)
  {
    for (auto m : {Move::Types::SwapCBMC, Move::Types::ReinsertionCBMC, Move::Types::PartialReinsertionCBMC,
                   Move::Types::SwapMultiTrialCBMC, Move::Types::ReinsertionMultiTrialCBMC,
                   Move::Types::GibbsSwapCBMC, Move::Types::PairSwapCBMC, Move::Types::GroupSwapCBMC, Move::Types::Widom})
      if (c.mc_moves_probabilities.getProbability(m) > 0) return true;
    return false;
  }

  static void checkProposalParameters(const System& system, const Component& c)
  {
    const auto& ff = system.forceField;
    // A non-regrown guest still contributes to the trial's real-space Coulomb energy.
    // Component-level charges override the pseudoatom defaults.
    auto requireCharge = [&](const Component& partner)
    {
      if (ff.useCharge && partner.missingChargeType)
        throw std::invalid_argument("CBMC requires a charge on " + ff.pseudoAtoms.at(*partner.missingChargeType).name +
                                    " in force_field.json or the component, including explicit zero (component " +
                                    partner.name + ", trial " + c.name + ")");
    };
    if (ff.omitInterInteractions) requireCharge(c);
    else
      for (const auto& partner : system.components) requireCharge(partner);
    if (ff.declaredVDW.empty()) return;  // Programmatically constructed table.
    const auto n = ff.numberOfPseudoAtoms;
    std::set<std::size_t> sources, partners;
    for (const auto& site : c.atoms) sources.insert(site.type);
    if (!ff.omitInterInteractions)
      for (const auto& other : system.components)
        for (const auto& site : other.atoms) partners.insert(site.type);
    for (const auto& site : system.spanOfFrameworkAtoms()) partners.insert(site.type);
    for (auto i : sources)
      for (auto j : partners)
        if (!ff.declaredVDW.at(i * n + j))
          throw std::invalid_argument("Missing CBMC pair " + ff.pseudoAtoms.at(i).name + " / " +
            ff.pseudoAtoms.at(j).name + " for " + c.name + " in force_field.json. Provide self interactions and mixing, "
            "or explicit BinaryInteractions (type none and parameters [] to disable a pair).");
  }

  void selectTrials(auto& input, const System& system)
  {
    for (const auto& component : system.components)
      if (usesCBMC(component)) checkProposalParameters(system, component);
    if (!gpu || system.hasExternalField || (system.framework && !system.framework->rigid)) return;
    // Enable the backend for the system if any trial can use it. The scoring path
    // rechecks each actual component and box, also after an NPT volume change.
    bool trialGPU = false;
    for (const auto& c : system.components)
    {
      if (!CBMC::rigidTrialGPUCompatible(system.forceField, c, system.simulationBox)) continue;
      if (std::ranges::any_of(c.atoms, [&](const auto& site)
          { return site.type < system.interpolationGrids.size() && system.interpolationGrids[site.type].has_value(); }))
        continue;
      if (system.framework) set(input,"MBXGPUFrameworkPairDifference",true);
      if (!usesCBMC(c)) continue;
      trialGPU = true;
      if (CBMC::rigidCO2Composition(system.forceField, c)) set(input,"MBXParallelCO2CBMC",true);
    }
    if (!trialGPU) return;
    set(input,"MBXGPUCBMCTrialEnergies",true);
    if (flag(input,"MBXGPUCBMCTrialEnergies"))
    {
      set(input, "MBXGPUCBMCBufferedTransfers", true);
      set(input, "MBXGPUCBMCReusePacking", true);
    }
  }

  void resolve(auto& input, System& system)
  {
    if (!enabled) return;
    const bool single = system.components.size() == 1;
    const bool framework = system.framework.has_value();
    const auto model = single ? raspa_mbx::modelTraits(system.components.front().name) : raspa_mbx::ModelTraits{};
    // An empty adsorption box can acquire this species on the first insertion.
    const auto n = std::max(std::size_t{1}, system.numberOfIntegerMolecules());
    const auto cap = raspa_mbx::electrostaticsCapabilities(model, n, framework);
    // The flexible implementation has its own coordinate and solver checks.
    // Do not enable rigid-water guesses, pair tensors or graph settings here.
    if (system.mbxFlexibleWater && gpu)
    {
      if (!cap.water || esp) throw std::invalid_argument("Flexible CUDA water requires supported bulk water with PME");
      const bool pcg = flag(input, "MBXGPUInductionMolecularPCG", solver == "MolecularPCG");
      if (solver != "Auto" && pcg != (solver == "MolecularPCG"))
        throw std::invalid_argument("Conflicting flexible water solver switches");
      set(input, "MBXGPUInductionMolecularPCG", pcg);
      if (!local) set(input, "MBXLocalWaterClusters", false);
      route = "Flexible water CUDA PME";
      selectTrials(input, system);
      return;
    }
    const bool compatible = single &&
                            (!framework || (system.framework->rigid && flag(input, "MBXCacheFrameworkField"))) &&
                            system.components.front().rigid && flag(input, "MBXMutualInduction", true);
    // Never switch from the dedicated kernel to a different operator as
    // populations change, including the 512 -> 513 water boundary.
    const bool variableWater = cap.water && system.components.front().swappable;
    const bool exactGPU = !flag(input, "MBXMolecularPCG") && full && compatible && !variableWater && (cap.water || cap.carbonDioxide()) &&
                          MBXEngine::supportsClusterDefault(system.mbxSettings, system.mbxHost(), framework, cap.cm590);
    generic = !exactGPU;
    if (gpu && local && MBXEngine::supportsReciprocalDispersion()) set(input, "MBXGPUReciprocalDispersion", true);
    if (strict && gpu && !exactGPU) throw std::invalid_argument("No dedicated CUDA electrostatics for this system");
    // A full CUDA kernel is optional. Generic molecular PCG preconditions
    // the actual MBX operator, including virtual sites and exclusions.
    const bool nativePCG = solver == "MolecularPCG" && !exactGPU;
    if ((nativePCG && !flag(input, "MBXMolecularPCG", true)) ||
        (solver == "Native" && flag(input, "MBXMolecularPCG")))
      throw std::invalid_argument("Conflicting molecular polarization solver switches");
    if (nativePCG) set(input, "MBXMolecularPCG", true);
    const bool wantPCG = exactGPU && (solver == "MolecularPCG" || (solver == "Auto" && cap.defaultPCG()));
    const bool pcg = flag(input, "MBXGPUInductionMolecularPCG", wantPCG);
    if ((solver != "Auto" && pcg != wantPCG) || (pcg && !(exactGPU && cap.molecularPCG)))
      throw std::invalid_argument("Requested molecular PCG is unavailable or conflicts with the explicit solver");
    if (esp && (!exactGPU || !cap.supportsESP(pcg)))
      throw std::invalid_argument("Requested ESP is unsupported for the model, ensemble or solver");
    if (input.contains("MBXElectrostatics") || esp)
    {
      const char* key = "MBXGPUCO2ESP";
      if (flag(input, key, esp) != esp) throw std::invalid_argument("Conflicting ESP switch");
      set(input, key, esp);
    }
    nativeClusters = local && single && !model.known() && system.components.front().rigid;
    route = !gpu        ? "Native MBX"
            : !exactGPU ? "Native MBX + eligible reciprocal PME"
                        : (cap.water ? "Water CUDA" : "Framework guest CUDA");
    if (exactGPU) route += esp ? " ESP" : " PME";
    if (flag(input, "MBXMolecularPCG")) route += " + molecular PCG";
    if (!local)
    {
      for (auto k : {"MBXLocalWaterClusters", "MBXLocalCO2Clusters", "MBXWaterTrimerCache"}) set(input, k, false);
    }
    // Classical trial scoring does not depend on the MBX induction solver.
    selectTrials(input, system);
    if (!exactGPU) return;
    const auto enable = [&](std::initializer_list<const char*> keys)
    {
      for (auto key : keys) set(input, key, true);
    };
    set(input, "MBXGPUInductionMolecularPCG", pcg);
    if (pcg || cap.cm590)
    {
      enable({"MBXGPUInductionStreamOverlap", "MBXGPUInductionGraph"});
      if (pcg) set(input, "MBXGPUInductionPollInterval", 2);
      if (framework && flag(input, "MBXGPUInductionGraph")) enable({"MBXGPUInductionGraphReuse"});
    }
    if (cap.water && pcg)
    {
      enable({"MBXGPUInductionBatchedChecks"});
      enable({"MBXGPUInductionGeometryGuess", "MBXGPUWaterDampingTable", "MBXGPUPrelayoutInfluence"});
      if (cache) enable({"MBXGPUWaterPairTensorReuse"});
    }
    if (!local) return;
    enable({"MBXLocalMonomerEnergy", "MBXGPUAcceptedDimerCache", "MBXGPULocalRealSpaceDispersion"});
    if (flag(input, "MBXGPUAcceptedDimerCache"))
    {
      enable({"MBXGPUDimerList"});
      enable({"MBXDimerLinearSearch"});
      if (flag(input, "MBXGPUDimerList") && !flag(input, "MBXGPUIncrementalDimerSum") &&
          !flag(input, "MBXGPUCompactDimerList"))
        enable({"MBXGPUFusedDimerRows"});
    }
    if (cap.carbonDioxide())
    {
      enable({"MBXLocalCO2Clusters"});
      if (cap.co2 && flag(input, "MBXLocalCO2Clusters")) enable({"MBXGPUCO2Trimers"});
      return;
    }
    if (flag(input, "MBXGPUAcceptedDimerCache")) enable({"MBXDimerModelCutoff"});
    enable({"MBXLocalWaterClusters"});
    if (flag(input, "MBXLocalWaterClusters")) enable({"MBXWaterTrimerCache"});
    if (flag(input, "MBXWaterTrimerCache")) enable({"MBXGPUWaterTrimers"});
    if (flag(input, "MBXGPUWaterTrimers"))
    {
      enable({"MBXWaterTrimerIncidentList", "MBXGPUWaterTrimerParallelPIP"});
      if (flag(input, "MBXGPUFusedDimerRows") && flag(input, "MBXGPULocalRealSpaceDispersion") &&
          flag(input, "MBXGPUReciprocalDispersion"))
        enable({"MBXGPUPackedTermResults"});
    }
  }
};
}  // namespace
