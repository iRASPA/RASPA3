// Included in mbx_input.cpp after the module imports. Resolve once at startup,
// from the *declared* species, never from the instantaneous GCMC population.
struct MBXPlan
{
  bool enabled{}, strict{}, gpu{}, local{}, cache{}, full{}, esp{}, nativeClusters{}, generic{}, requireDevice{};
  bool tune{}, tunePressure{};
  std::size_t steps{128}, repeats{2};
  double minGain{0.02};
  std::string solver, route;
  std::vector<std::string> automatic;
  std::vector<std::string> notes;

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
    const bool wantAutoTunePressure = flag(input, "MBXAutoTunePressure", false);
    const bool tuneControls = input.contains("MBXAutoTuneSteps") || input.contains("MBXAutoTuneRepeats") ||
                              input.contains("MBXAutoTuneMinGain") || wantAutoTunePressure;
    if (tuneControls && !input.contains("MBXAcceleration"))
      throw std::invalid_argument("MBXAutoTune controls require MBXAcceleration AutoTune");
    if (!(input.contains("MBXAcceleration") || input.contains("MBXDevice") ||
          input.contains("MBXElectrostatics") || input.contains("MBXPolarizationSolver") ||
          input.contains("MBXLocalUpdates") || input.contains("MBXCache"))) return;
    if (!mc)
      throw std::invalid_argument(
          "MBX acceleration settings require UseMBX and MonteCarlo or single-box MonteCarloTransitionMatrix");
    const auto choice = [&](const char* name, std::initializer_list<std::string_view> choices)
    {
      if (!input.contains(name)) return std::string(*choices.begin());
      if (input.at(name).is_string())
      {
        const auto s = input.at(name).template get<std::string>();
        for (auto c : choices) if (caseInSensStringCompare(s, std::string(c))) return std::string(c);
      }
      throw std::invalid_argument(std::string("Invalid setting for ") + name);
    };
    const auto policy = choice("MBXAcceleration", {"Auto", "AutoTune", "Strict", "Custom"});
    tune = policy == "AutoTune";
    if (!tune && tuneControls)
      throw std::invalid_argument("MBXAutoTune controls require MBXAcceleration AutoTune");
    if (tune)
    {
      tunePressure = wantAutoTunePressure;
      auto integer = [&](const char* key, std::size_t fallback, std::size_t low, std::size_t high)
      {
        if (!input.contains(key)) return fallback;
        const auto& x = input.at(key);
        if (!x.is_number_integer() || x < low || x > high)
          throw std::invalid_argument(std::format("{} must be an integer in [{}, {}]", key, low, high));
        return x.template get<std::size_t>();
      };
      steps = integer("MBXAutoTuneSteps", steps, 16, 4096);
      repeats = integer("MBXAutoTuneRepeats", repeats, 2, 4);
      if (repeats == 3) throw std::invalid_argument("MBXAutoTuneRepeats must be 2 or 4");
      if (input.contains("MBXAutoTuneMinGain"))
      {
        const auto& gain = input.at("MBXAutoTuneMinGain");
        if (!gain.is_number() || !(gain >= 0.0 && gain < 1.0))
          throw std::invalid_argument("MBXAutoTuneMinGain must be a fraction in [0, 1)");
        minGain = gain.template get<double>();
      }
    }
    if (policy == "Custom")
    {
      for (auto k : {"MBXDevice","MBXElectrostatics","MBXPolarizationSolver","MBXLocalUpdates","MBXCache"})
        if (input.contains(k)) throw std::invalid_argument("Custom requires the original individual MBX options");
      return;
    }
    enabled = true;
    strict = policy == "Strict";
    solver = choice("MBXPolarizationSolver", {"Auto", "Native", "MolecularPCG"});
    const auto device = choice("MBXDevice", {"Auto", "CPU", "CUDA"});
    const auto electrostatics = choice("MBXElectrostatics", {"PME", "ESP"});
    const bool requestedESP = flag(input, "MBXGPUCO2ESP") || flag(input, "MBXGPUWaterESP");
    esp = electrostatics == "ESP" || requestedESP;
    if (requestedESP && input.contains("MBXElectrostatics") && electrostatics == "PME")
      throw std::invalid_argument("Conflicting MBX electrostatics options");
    if ((device == "CPU" && flag(input, "MBXUseGPUPME")) ||
        (device == "CUDA" && !flag(input, "MBXUseGPUPME", true)))
      throw std::invalid_argument("MBXDevice conflicts with MBXUseGPUPME");
    const bool explicitGPU = device == "CUDA" || flag(input, "MBXUseGPUPME") || esp;
    requireDevice = explicitGPU || strict;
    gpu = device != "CPU" && flag(input, "MBXUseGPUPME", true);
    if (gpu)
    {
      // (a build with the portable device backend picks among Metal, CUDA and OpenCL; an explicit CUDA is held to)
      if (device == "CUDA") MBXEngine::requestCUDADevice();
      try { MBXEngine::requireGPUPME(); }
      catch (const std::exception& e)
      {
        if (explicitGPU || strict) throw;
        gpu = false;
        notes.emplace_back(std::string("MBXDevice Auto fell back to CPU Native MBX: ") + e.what());
      }
    }
    const bool flexible = flag(input, "MBXFlexibleWater");
    full = gpu && environment("MBX_GPU_ELECTROSTATICS") &&
           (!framework || environment("MBX_GPU_FRAMEWORK_FIELD")) &&
           (!flexible || flag(input, "MBXGPUFlexibleWaterElectrostatics", true));
    if (flexible && !full)
    {
      if (explicitGPU || (strict && gpu)) throw std::invalid_argument("Flexible GPU water requires MBX_GPU_ELECTROSTATICS=1");
      if (gpu)
        notes.emplace_back("MBXDevice Auto kept flexible water on CPU Native MBX: the full CUDA water electrostatics "
                           "needs MBX_GPU_ELECTROSTATICS=1");
      gpu = false;
    }
    if (esp && !full)
      throw std::invalid_argument("Requested electrostatics requires the full CUDA path and corresponding environment");
    cache = choice("MBXCache", {"Auto", "Off"}) != "Off";
    local = flag(input, "MBXLocalUpdates", cache);
    set(input, "MBXUseGPUPME", gpu);
    if (flexible) set(input, "MBXGPUFlexibleWaterElectrostatics", full);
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
                   Move::Types::FractionalReinsertionCBMC,
                   Move::Types::GibbsSwapCBMC, Move::Types::PairSwapCBMC, Move::Types::GroupSwapCBMC, Move::Types::Widom})
      if (c.mc_moves_probabilities.getProbability(m) > 0) return true;
    return false;
  }

  static void checkProposalParameters(const System& system, const Component& c, bool requireHostCharges)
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
    if (requireHostCharges && ff.useCharge && !ff.declaredCharge.empty())
      for (const auto& site : system.spanOfFrameworkAtoms())
        if (!ff.declaredCharge.at(site.type))
          throw std::invalid_argument("CBMC requires a charge on " + ff.pseudoAtoms.at(site.type).name +
                                      " in force_field.json, including explicit zero (framework, trial " + c.name + ")");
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

  // Only an explicit request keeps direct pair sums. An inherited request (PrintEnergyTerms) keeps the previous
  // behavior: the GPU paths stay on and the component CSV is skipped with a warning at production entry.
  static bool wantsHostGuestLog(const System& system)
  {
    const bool hasAngular =
        std::ranges::any_of(system.forceField.orientationRows, [](const auto& row) { return row.angular; });
    if (!hasAngular) return false;
    const auto option = system.mbx.acceleration.requested.find("PrintHostGuestTerms");
    return option != system.mbx.acceleration.requested.end() && option->second;
  }

  void selectFramework(auto& input, const System& system, bool doMD)
  {
    if (!enabled) return;
    // Local host MC evaluates one atom per trial: keep its CPU evaluator. HMC requires the CUDA evaluator.
    if (!doMD) return;
    const bool uffGPU = gpu && System::uffCudaAvailable();
    if (uffGPU) set(input, "MBXGPUFrameworkInternal", true);
    set(input, "MBXHMCReuseUFFEnergy", true);
    set(input, "MBXHMCRollback", true);
    if (cache)
    {
      set(input, "MBXHMCDeferEwald", true);
      set(input, "MBXHMCDeferBareHost", true);
    }
    if (uffGPU)
    {
      set(input, "MBXGPUJointIntegration", true);
      if (!wantsHostGuestLog(system))
        set(input, "MBXGPUHMCHostGuest", true);
      else
        notes.emplace_back(
            "MBXGPUHMCHostGuest kept false in Auto: PrintHostGuestTerms requires CPU radial endpoint pairs");
    }
  }

  void selectTrials(auto& input, const System& system)
  {
    if (!gpu || system.hasExternalField || (system.framework && !system.framework->rigid)) return;
    const bool keepDirectPairs = wantsHostGuestLog(system);
    // Enable the backend for the system if any trial can use it. The scoring path
    // rechecks each actual component and box, also after an NPT volume change.
    bool trialGPU = false;
    for (const auto& c : system.components)
    {
      if (!CBMC::rigidTrialGPUCompatible(system.forceField, c, system.simulationBox)) continue;
      if (std::ranges::any_of(c.atoms, [&](const auto& site)
          { return site.type < system.interpolationGrids.size() && system.interpolationGrids[site.type].has_value(); }))
        continue;
      if (system.framework && !keepDirectPairs) set(input,"MBXGPUFrameworkPairDifference",true);
      if (!usesCBMC(c)) continue;
      if (!keepDirectPairs) trialGPU = true;
      if (CBMC::rigidCO2Composition(system.forceField, c)) set(input,"MBXParallelCO2CBMC",true);
    }
    if (keepDirectPairs)
    {
      notes.emplace_back(
          "MBXGPUFrameworkPairDifference and MBXGPUCBMCTrialEnergies kept false in Auto: "
          "PrintHostGuestTerms requires direct CPU framework pair decomposition");
      return;
    }
    if (!trialGPU) return;
    set(input,"MBXGPUCBMCTrialEnergies",true);
    if (flag(input,"MBXGPUCBMCTrialEnergies"))
    {
      set(input,"MBXGPUCBMCBufferedTransfers",true);
      set(input,"MBXGPUCBMCReusePacking",true);
    }
  }

  // 'blockLength' is the one of the option or of RASPA_MBX_CBMC_BLOCK. The system holds the option only: read from
  // there, a run with blocks set by the environment was given the choices for runs without blocks.
  void resolve(auto& input, System& system, bool tmmc, CIFReader::UseChargesFrom charges, bool binaryRestart,
               std::size_t blockLength)
  {
    // TMMC collects transition probabilities even for rejected trials. Check
    // the proposal force field also when individual options bypass Auto.
    if (enabled || tmmc)
      for (const auto& component : system.components)
        if (usesCBMC(component))
          checkProposalParameters(system, component, tmmc && charges == CIFReader::UseChargesFrom::PseudoAtoms);
    if (!enabled) return;
    const bool single = system.components.size() == 1;
    const bool framework = system.framework.has_value();
    const bool flexible = flag(input, "MBXFlexibleWater");
    const auto model = single ? raspa_mbx::modelTraits(system.components.front().name) : raspa_mbx::ModelTraits{};
    // An empty adsorption box can acquire this species on the first insertion.
    const auto n = std::max(std::size_t{1}, system.numberOfIntegerMolecules());
    const bool wantBulkCO2 = flag(input, "MBXGPUBulkCO2Electrostatics");
    if (wantBulkCO2 &&
        (framework || system.hasExternalField || !single || !model.carbonDioxide() || !system.components.front().rigid))
      throw std::invalid_argument(
          "MBXGPUBulkCO2Electrostatics requires single-component rigid CO2 or co2cm590 in a bulk box");
    if (wantBulkCO2 && (flag(input, "MBXMolecularPCG") || !gpu))
      throw std::invalid_argument(
          "MBXGPUBulkCO2Electrostatics requires CUDA execution and conflicts with generic MBXMolecularPCG");
    const auto cap = raspa_mbx::electrostaticsCapabilities(model, n, framework, wantBulkCO2);
    const bool compatible = single && (!framework || (system.framework->rigid && flag(input,"MBXCacheFrameworkField"))) &&
                            (system.components.front().rigid || flexible) && flag(input, "MBXMutualInduction", true);
    // The automatic bulk preset uses fixed-population caches. Only the
    // framework preset selects the insertion/deletion cache policy.
    const bool frameworkWater = framework && model.water;
    const bool variableBulkWater = cap.water && !framework && (tmmc || system.components.front().swappable);
    // The water kernel also accepts the same site fields from the CPU cache.
    const bool solverGPU = full || (frameworkWater && gpu && environment("MBX_GPU_ELECTROSTATICS"));
    const bool exactGPU = !flag(input, "MBXMolecularPCG") && solverGPU && compatible && !variableBulkWater &&
                          (cap.water || cap.carbonDioxide()) &&
                          MBXEngine::supportsClusterDefault(system.mbx.settings, system.mbxHost(), framework,
                                                            cap.cm590, frameworkWater, cap.bulkCO2);
    const bool polarization = flag(input, "MBXPolarization", true);
    if (!polarization && !exactGPU)
      throw std::invalid_argument(
          "MBXPolarization=false requires dedicated framework CO2 CUDA PME with MBXCacheFrameworkField, "
          "MBX_GPU_ELECTROSTATICS=1 and MBX_GPU_FRAMEWORK_FIELD=1.");
    if (wantBulkCO2 && !exactGPU)
      throw std::invalid_argument(
          "MBXGPUBulkCO2Electrostatics requires MBX_GPU_ELECTROSTATICS=1, mutual induction and compatible built-in CO2 PME settings");
    if (flexible && gpu && !exactGPU)
    {
      if (requireDevice) throw std::invalid_argument("This flexible water configuration has no full CUDA implementation");
      input["MBXUseGPUPME"] = system.mbx.useGPUPME = false;
      input["MBXGPUFlexibleWaterElectrostatics"] = system.mbx.gpuFlexibleWaterElectrostatics = false;
      gpu = false;
    }
    generic = !exactGPU;
    if (gpu && local && MBXEngine::supportsReciprocalDispersion())
      set(input,"MBXGPUReciprocalDispersion",true);
    if (strict && gpu && !exactGPU) throw std::invalid_argument("No dedicated CUDA electrostatics for this system");
    // A full CUDA kernel is optional. Generic molecular PCG preconditions
    // the actual MBX operator, including virtual sites and exclusions.
    const bool nativePCG = solver == "MolecularPCG" && !exactGPU;
    if ((nativePCG && !flag(input, "MBXMolecularPCG", true)) ||
        (solver == "Native" && flag(input, "MBXMolecularPCG")))
      throw std::invalid_argument("Conflicting molecular polarization solver switches");
    if (nativePCG) set(input, "MBXMolecularPCG", true);
    const bool wantPCG =
        polarization && exactGPU && (solver == "MolecularPCG" || (solver == "Auto" && cap.defaultPCG()));
    const bool pcg = flag(input, "MBXGPUInductionMolecularPCG", wantPCG);
    if ((solver != "Auto" && pcg != wantPCG) || (pcg && !(exactGPU && cap.molecularPCG)))
      throw std::invalid_argument("Requested molecular PCG is unavailable or conflicts with the explicit solver");
    // (water ESP with an external field too: its pressure estimator refuses the field, see System::validateMBX)
    if (esp && (!exactGPU || !cap.supportsESP(pcg) || (cap.water && system.hasExternalField)))
      throw std::invalid_argument("Requested ESP is unsupported for the model, ensemble or solver");
    if (input.contains("MBXElectrostatics") || esp)
    {
      const char* key = cap.water ? "MBXGPUWaterESP" : "MBXGPUCO2ESP";
      if (flag(input,key,esp) != esp) throw std::invalid_argument("Conflicting ESP switch");
      set(input,key,esp);
    }
    nativeClusters = local && single && !model.known() && system.components.front().rigid &&
                     flag(input, "MBXMixtureClusterCache", true);
    route = !gpu ? "Native MBX" : !exactGPU ? "Native MBX + eligible reciprocal PME" :
            frameworkWater ? "Water in framework CUDA" : cap.water ? "Water CUDA" :
            cap.bulkCO2 ? "Bulk CO2 CUDA" : "Framework guest CUDA";
    if (exactGPU) route += esp ? " ESP" : " PME";
    if (!polarization) route += " (permanent electrostatics only)";
    if (flag(input, "MBXMolecularPCG")) route += " + molecular PCG";
    if (!local)
    {
      for (auto k : {"MBXLocalWaterClusters", "MBXLocalCO2Clusters", "MBXWaterTrimerCache"})
        set(input,k,false);
    }
    // Classical trial scoring does not depend on the MBX induction solver.
    selectTrials(input, system);
    if (!exactGPU) return;
    const auto enable = [&](std::initializer_list<const char*> keys)
    {
      for (auto key : keys) set(input, key, true);
    };
    set(input,"MBXGPUInductionMolecularPCG",pcg);
    const bool rigidBulkWater = cap.water && !framework && !flexible && !variableBulkWater && pcg;
    // Continuations inherit the pressure estimator and PCG schedule from the archive.
    // In particular, never inject the earlier two-iteration poll into a saved device loop.
    const bool restorePCGSchedule = binaryRestart && pcg;
    if (!frameworkWater && (pcg || cap.cm590))
    {
      enable({"MBXGPUInductionStreamOverlap", "MBXGPUInductionGraph"});
      if (rigidBulkWater && !binaryRestart && !strict && !esp && !system.hasExternalField &&
          blockLength == 0 && !flag(input,"MBXBlockGuestEwald") &&
          !flag(input,"MBXGPUFP32DefectCorrection") && !flag(input,"MBXGPUHylleraasEnergy"))
      {
        if (cache && flag(input,"MBXReuseStateEnergy") && allowWarmStart(system)) enable({"MBXGPUInductionWarmStart"});
        if (system.mc_moves_probabilities.getProbability(Move::Types::AnisotropicVolumeChange) == 0.0)
          enable({"MBXGPURigidWaterPressureVirial"});
        if (flag(input,"MBXGPUInductionGraph") && flag(input,"MBXGPUInductionConditionalGraph",true) &&
            flag(input,"MBXGPUInductionDeviceConvergence",true) && !flag(input,"MBXGPUInductionBatchedChecks") &&
            (!input.contains("MBXGPUInductionPollInterval") || input.at("MBXGPUInductionPollInterval") == 0) &&
            !environment("MBX_PROFILE_INDUCTION_STREAMS") && MBXEngine::supportsConditionalWaterGraph())
        {
          enable({"MBXGPUInductionConditionalGraph", "MBXGPUInductionDeviceConvergence"});
          set(input,"MBXGPUInductionPollInterval",0);
          set(input,"MBXGPUInductionBatchedChecks",false);
        }
      }
      if (rigidBulkWater && !binaryRestart && !strict && esp && !system.hasExternalField &&
          blockLength == 0 && !flag(input,"MBXBlockGuestEwald") &&
          !flag(input,"MBXGPUFP32DefectCorrection") && !flag(input,"MBXGPUHylleraasEnergy"))
      {
        if (cache && flag(input,"MBXReuseStateEnergy") && allowWarmStart(system)) enable({"MBXGPUInductionWarmStart"});
        const bool positivePoll =
            input.contains("MBXGPUInductionPollInterval") &&
            (!input.at("MBXGPUInductionPollInterval").is_number_integer() ||
             input.at("MBXGPUInductionPollInterval").is_boolean() ||
             input.at("MBXGPUInductionPollInterval").template get<int>() != 0);
        if (!positivePoll && !flag(input,"MBXGPUInductionBatchedChecks") &&
            flag(input,"MBXGPUInductionDeviceConvergence",true))
        {
          enable({"MBXGPUInductionDeviceConvergence"});
          set(input,"MBXGPUInductionPollInterval",0);
        }
      }
      if (pcg && !flexible && !flag(input,"MBXGPUInductionBatchedChecks") && !restorePCGSchedule &&
          !flag(input,"MBXGPUInductionDeviceConvergence") && !flag(input,"MBXGPUInductionConditionalGraph"))
        set(input,"MBXGPUInductionPollInterval",2);
      if ((framework || cap.bulkCO2) && flag(input,"MBXGPUInductionGraph")) enable({"MBXGPUInductionGraphReuse"});
    }
    if (cap.carbonDioxide())
    {
      // The permanent charge kernel uses the same three-site Thole damping table.
      enable({"MBXGPUCO2DampingTable"});
      if (!polarization) enable({"MBXGPUCO2SplineReuse"});
      if (pcg) enable({"MBXGPUCO2PCGFusion"});
    }
    if (cap.water && !frameworkWater && pcg)
    {
      const bool polling = input.contains("MBXGPUInductionPollInterval") && input.at("MBXGPUInductionPollInterval") != 0;
      enable({"MBXGPUInductionGeometryGuess","MBXGPUWaterDampingTable","MBXGPUPrelayoutInfluence"});
      if (cache) enable({"MBXGPUWaterPairTensorReuse"});
      if (flexible)
      {
        if (esp) enable({"MBXGPUFlexibleWaterPressureVirial"});
        // As for rigid water: only a fresh run with a known tight dipole tolerance opts in. Strict selects
        // the dedicated device route, not a tolerance-dependent initial iterate. A continuation inherits the
        // archived choice instead of a new automatic request (see MBXRestart). The FP32 and Hylleraas solvers
        // keep their own start as well. (No test for a field or blocks: flexible water is refused with either.)
        if (cache && !binaryRestart && !strict && !flag(input,"MBXGPUFP32DefectCorrection") &&
            !flag(input,"MBXGPUHylleraasEnergy") && flag(input,"MBXReuseStateEnergy") && allowWarmStart(system))
          enable({"MBXGPUInductionWarmStart"});
        if (!restorePCGSchedule && !polling && !flag(input,"MBXGPUInductionBatchedChecks"))
          enable({"MBXGPUInductionDeviceConvergence"});
      }
      if (!restorePCGSchedule && !polling && !flag(input,"MBXGPUInductionDeviceConvergence") &&
          !flag(input,"MBXGPUInductionConditionalGraph"))
        enable({"MBXGPUInductionBatchedChecks"});
      // Fixed-population rigid water uses the same GPU field and PCG kernels.
      if (!variableBulkWater && !flag(input, "MBXBlockGuestEwald"))
      {
        if (flag(input,"MBXGPUInductionStreamOverlap")) enable({"MBXGPUWaterPMEFirst"});
        enable({"MBXGPUWaterPolarizableSitesOnly","MBXGPUWaterPCGFusion","MBXGPUOptimizedPMEInterpolation"});
        if (cache && flag(input,"MBXGPUWaterPairTensorReuse")) enable({"MBXGPUWaterPermanentPairReuse"});
        if (cache && flag(input,"MBXGPUWaterPermanentPairReuse")) enable({"MBXGPUWaterIncrementalField"});
      }
    }
    if (!local) return;
    if (frameworkWater)
    {
      if (flag(input,"MBXMixtureClusterCache") || flag(input,"MBXGPUGeneratedPIPs")) return;
      enable({"MBXGPUAcceptedDimerCache"});
    }
    else
      enable({"MBXLocalMonomerEnergy","MBXGPUAcceptedDimerCache","MBXGPULocalRealSpaceDispersion"});
    if (flag(input,"MBXGPUAcceptedDimerCache"))
    {
      enable({"MBXGPUDimerList"});
      if (!flexible) enable({"MBXDimerLinearSearch"});
      if (flag(input,"MBXGPUDimerList") && !flag(input,"MBXGPUIncrementalDimerSum") &&
          !flag(input,"MBXGPUCompactDimerList")) enable({"MBXGPUFusedDimerRows"});
    }
    if (cap.carbonDioxide())
    {
      enable({"MBXLocalCO2Clusters"});
      if (cap.co2 && flag(input,"MBXLocalCO2Clusters")) enable({"MBXGPUCO2Trimers"});
      // co2cm590 has no 3B polynomial. Standard CO2 returns 3B through the device trimer ledger.
      if (flag(input,"MBXGPUFusedDimerRows") && flag(input,"MBXGPULocalRealSpaceDispersion") &&
          flag(input,"MBXGPUReciprocalDispersion") && flag(input,"MBXLocalMonomerEnergy") &&
          (cap.cm590 || flag(input,"MBXGPUCO2Trimers")))
        enable({"MBXGPUPackedTermResults"});
      return;
    }
    if (!flexible && flag(input,"MBXGPUAcceptedDimerCache")) enable({"MBXDimerModelCutoff"});
    // (not with an external field, as for the options above: the input refuses the rebuilds with one, and set here
    // without the test a run with a field that asked for nothing of the kind stopped at its configuration. Strict
    // mode, blocks and the FP32 and Hylleraas solvers do have them: this is where the dispersion is summed, and
    // changes neither the induction solver nor its first iterate.)
    if (rigidBulkWater && !binaryRestart && esp && !system.hasExternalField &&
        flag(input,"MBXGPULocalRealSpaceDispersion") && !input.contains("MBXGPURigidWaterDispersionRebuilds"))
    {
      if (MBXEngine::supportsWaterDispersionBase(system.mbx.settings, system.mbxHost()))
        set(input, "MBXGPURigidWaterDispersionRebuilds", true);
      else
        notes.emplace_back(
            "MBXGPURigidWaterDispersionRebuilds kept false in Auto: full-state GPU dispersion base is unavailable "
            "for this companion or cell");
    }
    if (flexible) enable({"MBXAcceptedDimerCache", "MBXLocalRealSpaceDispersion"});
    enable({"MBXLocalWaterClusters"});
    if (flag(input,"MBXLocalWaterClusters")) enable({"MBXWaterTrimerCache"});
    if (flag(input,"MBXWaterTrimerCache")) enable({"MBXGPUWaterTrimers"});
    if (flag(input,"MBXGPUWaterTrimers"))
    {
      enable({"MBXWaterTrimerIncidentList","MBXGPUWaterTrimerParallelPIP"});
      if (flag(input,"MBXGPUFusedDimerRows") && flag(input,"MBXGPULocalRealSpaceDispersion") &&
          flag(input,"MBXGPUReciprocalDispersion")) enable({"MBXGPUPackedTermResults"});
    }
    if (!frameworkWater && pcg && flag(input,"MBXGPUFusedDimerRows"))
    {
      enable({"MBXGPUWaterDimerWarps"});
      if (flag(input,"MBXGPUPackedTermResults") && flag(input,"MBXGPUWaterTrimers")) enable({"MBXGPUWaterConcurrentPIP"});
    }
  }

  // At loose residual thresholds the accepted-state guess can affect the
  // converged energy. Only opt in automatically for a known tight solve.
  static bool allowWarmStart(const System& system)
  {
    constexpr double maxResidualSquared = 1.0e-22;
    const auto settings = nlohmann::json::parse(system.mbx.settings, nullptr, false);
    if (!settings.is_object() || !settings.contains("MBX") || !settings.at("MBX").is_object()) return false;
    const auto& mbx = settings.at("MBX");
    const auto tolerance = mbx.find("dipole_tolerance");
    if (tolerance == mbx.end() || !tolerance->is_number()) return false;
    const double limit = tolerance->get<double>();
    return isFiniteValue(limit) && limit > 0.0 && limit <= maxResidualSquared;
  }
};
