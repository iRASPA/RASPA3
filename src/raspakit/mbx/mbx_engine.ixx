module;

export module mbx_engine;

import std;

/**
 * \brief The MBX many-body potentials (https://github.com/paesanilab/MBX) behind plain data.
 *
 * An engine is a value: a system holds one as a member ('System::mbx') and a copy of the system has an engine of
 * its own. It keeps what makes the next evaluation cheaper and nothing the system does not also know:
 *  - the MBX systems of the last configurations ('slots'). Building one is a large part of the cost of a small
 *    evaluation, so a system is kept and only receives new positions as long as its monomers, the settings and
 *    the way the host enters stay the same; the configurations of N-1, N and N+1 molecules that a grand-canonical
 *    run alternates between each keep their own.
 *  - the energies of the last configurations ('memo'): the old state of the next move is the new state of the
 *    move just accepted.
 *  - the electrostatic potential and field of the fixed host on a mesh ('hostField'), sampled at the sites of
 *    the molecules instead of carrying every host charge through the evaluation.
 *
 * All of it follows from the arguments of an evaluation, so the result never depends on what an engine holds.
 * The MBX systems and the optional device allocation for the host field have implementation-only types. A copied
 * engine has its own host data and starts without these resources.
 *
 * Energies are in kcal/mol, lengths in Angstrom and charges in units of e, as in MBX. Without BUILD_MBX every
 * evaluation throws.
 */
export struct MBXEngine
{
  enum Term : std::size_t
  {
    OneBody = 0,
    TwoBody = 1,
    ThreeBody = 2,
    FourBody = 3,
    Dispersion = 4,
    PermanentElectrostatics = 5,
    InducedElectrostatics = 6,
    NumberOfTerms = 7
  };
  using Terms = std::array<double, NumberOfTerms>;

  /// The MBX energy sampled by RASPA. Flexible water includes intramolecular one-body deformation.
  [[nodiscard]] static double retainedEnergy(const Terms& terms, bool includeOneBody = false) noexcept
  {
    const double intermolecular = terms[TwoBody] + terms[ThreeBody] + terms[FourBody] + terms[Dispersion] +
                                  terms[PermanentElectrostatics] + terms[InducedElectrostatics];
    return includeOneBody ? intermolecular + terms[OneBody] : intermolecular;
  }

  /// Molecules of one kind that follow each other in the coordinates.
  struct Run
  {
    std::string monomer;                 ///< The MBX monomer id ("co2", "h2o", ...).
    std::vector<std::string> siteNames;  ///< The names of the atoms of one molecule, in MBX order.
    std::size_t numberOfMolecules{};
    bool operator==(const Run&) const = default;
  };

  /// The molecules: run after run, molecule after molecule, three coordinates per atom.
  struct Configuration
  {
    std::vector<Run> runs;
    std::vector<double> xyz;
    bool operator==(const Configuration&) const = default;
  };

  /// What surrounds the molecules: the periodic cell (the three lattice vectors one after the other) and the
  /// point charges of the fixed framework.
  struct Host
  {
    std::array<double, 9> cell{};
    std::vector<double> xyz;
    std::vector<double> charges;
    bool operator==(const Host&) const = default;
  };

  static void validateDimerSearch(const auto& options, bool gpuPME)
  {
    if ((options.dimerModelCutoff || options.dimerLinearSearch) &&
        !(options.acceptedDimerCache || options.gpuAcceptedDimerCache))
      throw std::invalid_argument("MBXDimerModelCutoff and MBXDimerLinearSearch require an accepted-dimer cache");
    if ((options.gpuDimerList || options.gpuIncrementalDimerSum || options.dimerSkipHostPairRecords ||
         options.gpuCompactDimerList) &&
        !(gpuPME && options.gpuAcceptedDimerCache))
      throw std::invalid_argument("GPU dimer operations require MBXUseGPUPME and MBXGPUAcceptedDimerCache");
    if (options.gpuCompactDimerList && !options.gpuDimerList)
      throw std::invalid_argument("MBXGPUCompactDimerList requires MBXGPUDimerList");
  }

  // Optional diagnostic in kcal/mol. Splits use one common set of induced dipoles.
  struct FieldSplit
  {
    double permanentHostGuest{}, inducedByHostField{}, solverCorrection{};
    bool valid{};
  };

  struct Options
  {
    /// Leave the mutual induction out: the dipoles follow the field of the permanent charges alone (the direct
    /// polarization, -1/2 sum a E^2, which 'InducedElectrostatics' then is) and no dipole equations are solved.
    /// The reference energy of a trial block, and the sampled energy without 'MBXMutualInduction'.
    bool withoutInduction{false};
    bool hostField{false};         ///< Take the host from its potential and field on a mesh, when it can be.
    bool reuseSiteFields{false};   ///< Keep the sampled host field of the sites of the last evaluation.
    bool reuseEnergies{false};     ///< Return a remembered energy for a configuration evaluated before.
    /// Evaluate the particle-mesh Ewald of the electrostatics of the molecules on the GPU. This needs an MBX with
    /// the CUDA extension of mbx/gpu-pme (BUILD_MBX_GPU_PME); an evaluation with gradients stays on the CPU.
    bool gpuPME{false};
    bool flexibleWater{};
    bool gpuFlexibleWaterElectrostatics{};  ///< Require a full CUDA scalar solve using current MBX water sites and
                                            ///< charges.
    std::optional<bool> localWaterClusters;
    bool gpuWaterTwoBody{};
    bool gpuWaterTwoBodyRebuilds{};
    bool waterTrimerCache{};
    bool localCO2Clusters{};
    bool genericLocalClusters{};
    bool genericElectrostatics{};
    bool generatedPIPs{};
    bool mixedMolecularPCG{};
    bool gpuMixedDipoleField{};
    bool acceptedDimerCache{};
    bool gpuAcceptedDimerCache{};
    bool localRealDispersion{};
    bool gpuLocalRealDispersion{};
    bool gpuRigidWaterDispersionRebuilds{};
    bool profileRealDispersion{};
    bool verifyLocalRealDispersion{};
    bool gpuReciprocalDispersion{};
    bool gpuCO2Trimers{};
    bool dimerModelCutoff{};
    bool dimerLinearSearch{};
    bool gpuDimerList{};
    bool gpuIncrementalDimerSum{};
    bool dimerSkipHostPairRecords{};
    bool gpuCompactDimerList{};
    bool gpuInductionMolecularPCG{};
    bool gpuFP32DefectCorrection{};
    bool gpuHylleraasEnergy{};
    std::size_t espValidationEvery{};
    double espWarningThreshold{1.0e-4};  ///< Validation warning threshold in kcal/mol of the simulation box.
    bool gpuInductionStreamOverlap{};
    bool gpuInductionGeometryGuess{};
    bool gpuInductionGraph{};
    int gpuInductionPollInterval{};
    bool gpuWaterTrimers{};
    bool allowNativeWaterClusters{};  ///< Pressure probes may use native polynomials for a nonstandard MBX model.
    bool gpuCO2ESP{};
    bool gpuCO2PairTensorReuse{};
    bool gpuCO2PermanentPairReuse{};
    bool gpuCO2PCGFusion{};
    bool gpuCO2DampingTable{};
    bool gpuBulkCO2Electrostatics{};
    bool gpuWaterDampingTable{};
    bool gpuPrelayoutInfluence{};
    bool gpuInductionGraphReuse{};
    bool waterTrimerIncidentList{};
    bool gpuWaterTrimerParallelPIP{};
    bool gpuPackedTermResults{};
    bool gpuFusedDimerRows{};
    bool localMonomerEnergy{};
    bool gpuWaterPairTensorReuse{};
    bool gpuWaterPermanentPairReuse{};
    bool gpuInductionWarmStart{};
    bool gpuInductionDeviceConvergence{};
    bool gpuInductionBlockCache{};
    bool gpuWaterElectrostaticNeighborList{};
    bool gpuOptimizedPMEInterpolation{};
    bool gpuWaterPMEFirst{};
    bool gpuWaterPolarizableSitesOnly{};
    bool gpuWaterConcurrentPIP{};
    bool gpuWaterPCGFusion{};
    bool gpuWaterDimerWarps{};
    bool gpuResidentWaterState{};
    bool gpuWaterEvaluationGraph{};
    bool gpuWaterTrialRollback{};
    bool gpuWaterIncrementalField{};
    bool gpuWaterESP{};
    bool gpuInductionConditionalGraph{};
    bool gpuWaterPermanentFieldOverlap{};
    bool gpuInductionNeighborPreconditioner{};
    bool gpuWaterCuFFTDx{};
    bool gpuWaterMixedGuess{};
    bool gpuWaterESPGuess{};
    bool gpuRealSpaceCellList{};
    bool gpuOverlapNonElectrostatics{};
    bool overlapPolicySpecified{};
    bool gpuInductionBatchedChecks{};
    std::optional<bool> gpuCO2SplineReuse;
    // Ephemeral key for warm starts. Neither pointers nor dipoles are part of a restart.
    const double* acceptedWaterXYZ{};
    /// Accepted-state warm start: content keys of the parent MC state and of this configuration (0: none), the
    /// parent molecule count and the removed (parent index) and added (index here) molecule, -1 for none.
    std::uint64_t warmParent{}, warmToken{};
    int warmParentMolecules{-1}, warmRemoved{-1}, warmAdded{-1};
    // Only pressure probes constrain ESP mesh selection to the unstrained cell.
    const double* espMeshCell{};
    /// Permanent guest and host energy of the block reference, in kcal/mol. Its MBX electrostatics is skipped.
    std::optional<double> guestEwaldPermanent{};
    FieldSplit* fieldSplit{};  ///< Caller-owned output for this scalar evaluation only.
    /// The caller has not evaluated the energy of the bare host and passes a zero for it: an evaluation that takes
    /// the host as explicit charges, and so would subtract that energy, is refused with an exception.
    bool bareHostEnergyDeferred{false};
    using LocalEnergyModes = std::array<bool, 77>;
    LocalEnergyModes localEnergyModes(bool localWater) const
    {
      return std::array{localWater,
                        gpuWaterTwoBody,
                        gpuWaterTwoBodyRebuilds,
                        waterTrimerCache,
                        localCO2Clusters,
                        genericLocalClusters,
                        genericElectrostatics,
                        generatedPIPs,
                        mixedMolecularPCG,
                        gpuMixedDipoleField,
                        acceptedDimerCache,
                        gpuAcceptedDimerCache,
                        localRealDispersion,
                        gpuLocalRealDispersion,
                        gpuRigidWaterDispersionRebuilds,
                        profileRealDispersion,
                        verifyLocalRealDispersion,
                        gpuReciprocalDispersion,
                        gpuCO2Trimers,
                        dimerModelCutoff,
                        dimerLinearSearch,
                        gpuDimerList,
                        gpuIncrementalDimerSum,
                        dimerSkipHostPairRecords,
                        gpuCompactDimerList,
                        gpuInductionStreamOverlap,
                        gpuInductionGeometryGuess,
                        gpuInductionGraph,
                        gpuInductionPollInterval == 1,
                        gpuInductionPollInterval == 2,
                        gpuWaterTrimers,
                        gpuCO2ESP,
                        gpuCO2PairTensorReuse,
                        gpuCO2PermanentPairReuse,
                        gpuWaterDampingTable,
                        gpuPrelayoutInfluence,
                        gpuInductionGraphReuse,
                        waterTrimerIncidentList,
                        gpuWaterTrimerParallelPIP,
                        gpuPackedTermResults,
                        gpuFusedDimerRows,
                        localMonomerEnergy,
                        gpuWaterPairTensorReuse,
                        gpuWaterPermanentPairReuse,
                        gpuInductionWarmStart,
                        gpuInductionDeviceConvergence,
                        gpuInductionBlockCache,
                        gpuWaterElectrostaticNeighborList,
                        gpuOptimizedPMEInterpolation,
                        gpuWaterPMEFirst,
                        gpuWaterPolarizableSitesOnly,
                        gpuWaterConcurrentPIP,
                        gpuWaterPCGFusion,
                        gpuWaterDimerWarps,
                        gpuResidentWaterState,
                        gpuWaterEvaluationGraph,
                        gpuWaterTrialRollback,
                        gpuWaterIncrementalField,
                        gpuWaterESP,
                        gpuInductionConditionalGraph,
                        gpuWaterPermanentFieldOverlap,
                        gpuInductionNeighborPreconditioner,
                        gpuWaterCuFFTDx,
                        gpuWaterMixedGuess,
                        gpuWaterESPGuess,
                        gpuRealSpaceCellList,
                        gpuOverlapNonElectrostatics,
                        overlapPolicySpecified,
                        gpuInductionBatchedChecks,
                        gpuFlexibleWaterElectrostatics,
                        flexibleWater,
                        allowNativeWaterClusters,
                        gpuFP32DefectCorrection,
                        gpuHylleraasEnergy,
                        gpuCO2PCGFusion,
                        gpuCO2DampingTable,
                        gpuBulkCO2Electrostatics};
    }
  };

  /// Counters of what the engine did; they add up over the systems of a run.
  struct Statistics
  {
    std::size_t exactCalls{};      ///< Evaluations with induction that reached MBX.
    std::size_t surrogateCalls{};  ///< Evaluations without mutual induction that reached MBX.
    std::size_t exactHits{};       ///< Evaluations with induction answered from 'memo'.
    std::size_t surrogateHits{};
    std::size_t waterClusterUpdates{}, waterClusterRebuilds{};  ///< Scalar 2B/3B terms updated locally or rebased.
    std::size_t waterGPURebuilds{}, waterGPURebuildDimers{};
    std::size_t waterTrimerUpdates{}, waterTrimerRebuilds{}, waterTrimerOldTerms{}, waterTrimerNewTerms{};
    std::size_t co2ClusterUpdates{}, co2ClusterRebuilds{};
    std::array<std::size_t, 2> genericReused{}, genericEvaluated{}, genericFallbacks{}, genericGenerated{};
    std::size_t mixedPCGCalls{}, mixedPCGFallbacks{}, mixedPCGIterations{}, mixedGPUCalls{}, mixedGPUFallbacks{};
    std::size_t generatedGradientCalls{};
    std::size_t pairUpdates{}, pairRebuilds{}, pairOldPairsReused{}, pairNewPairsEvaluated{}, pairGpuUpdates{},
        pairGpuRebuilds{}, pairFallbacks{}, pairRetainedFront{}, pairRestoredSlots{};
    std::size_t packedTermCalls{};  ///< Calls that reached the packed CUDA path.
    std::size_t packedEvaluations{}, packedSingleTransfer{}, packedSingleAllFour{}, packedEmpty{},
        packedMultipleTransfers{};
    std::size_t evalGraphBuilds{}, evalGraphLaunches{}, evalGraphReplays{}, evalGraphPartial{}, evalGraphRejected{};
    std::size_t realDispFull{}, realDispGPUBases{}, realDispNativeBaseFallbacks{}, realDispUpdates{},
        realDispGPUDeltas{}, realDispGPUFallbacks{}, realDispGPUNative{}, realDispHits{}, realDispUnsupported{};
    std::size_t recipDispIncremental{}, recipDispRebases{}, recipDispWhole{}, recipDispGPUDeltas{}, recipDispGPUBases{},
        recipDispGPUWhole{}, recipDispGPUFallbacks{}, recipDispGPUSelf{};
    std::size_t pcgCalls{}, pcgIterations{}, pcgResidualReplacements{};
    std::size_t warmStartHits{}, warmStartCold{}, warmStartPredicted{};
    std::size_t pcgGraphCaptures{}, pcgGraphReplays{}, pcgGraphFallbacks{}, pcgHostPolls{};
    std::size_t condGraphCaptures{}, condGraphLaunches{}, condGraphActiveSteps{}, condGraphReadbacks{};
    std::size_t pcgDeviceChecks{}, residentPartialUploads{}, residentSiteCopies{}, permanentFieldOverlaps{};
    std::size_t fieldBuilds{};      ///< Host meshes made.
    std::size_t fieldCalls{};       ///< Evaluations that took the host from its mesh.
    std::size_t siteEvaluations{};  ///< Sites the host field was sampled at.
    std::size_t siteHits{};         ///< Sites that had their host field from the evaluation before.
    std::size_t guestEwaldCalls{}, guestEwaldSkipped{}, guestEwaldRebuilds{}, guestEwaldCommits{}, guestEwaldTrials{};
    std::size_t gradientCalls{};    ///< Evaluations with gradients.
    std::size_t rebuilds{};         ///< MBX systems built.
    std::size_t reuses{};           ///< Evaluations in an MBX system that was there already.
    std::size_t gpuPMECalls{};      ///< Particle-mesh Ewald evaluations of the CUDA extension.
    std::size_t gpuFrameworkCalls{};      ///< Scalar evaluations that sampled the rigid host on the CUDA device.
    std::size_t gpuFrameworkFallbacks{};  ///< Requested GPU host fields supplied by CPU sampling instead.
    /// Seconds in the two-, three- and four-body terms, the dispersion and the electrostatics.
    std::array<double, 5> seconds{};
    std::array<double, 5> perfExactTermSeconds{}, perfSurrogateTermSeconds{}, perfGradientTermSeconds{};
    double perfExactWallSeconds{}, perfHitWallSeconds{}, perfSurrogateWallSeconds{}, perfGradientWallSeconds{};
    std::size_t perfSCFSolves{}, perfSCFIterations{}, perfPinWindows{}, perfPinnedQueries{};
    std::size_t perfEmptyExact{}, perfEmptySurrogate{}, perfEmptyGradient{};
    bool perfSCFCounterAvailable{};

    std::size_t experimentalPCGSolves{}, fp32InnerSteps{}, fp32Corrections{}, fp32Fallbacks{};
    double experimentalMaxResidual2{}, maxAbsHylleraasCorrection{};
    double lastTrialResidual2{}, lastTrialEnergyCorrection{};

    // Scalar ESP minus CPU PME values, in kcal/mol of the complete simulation box.
    struct Difference
    {
      std::size_t samples{}, aboveThreshold{};
      double sum{}, squares{}, maximum{}, last{};

      void observe(double value, double threshold) noexcept
      {
        ++samples;
        last = value;
        sum += value;
        squares += value * value;
        maximum = std::max(maximum, std::abs(value));
        if (std::abs(value) > threshold) ++aboveThreshold;
      }
      double mean() const noexcept { return samples ? sum / double(samples) : 0.0; }
      double rms() const noexcept { return samples ? std::sqrt(squares / double(samples)) : 0.0; }
      Difference& operator+=(const Difference& other) noexcept
      {
        samples += other.samples;
        aboveThreshold += other.aboveThreshold;
        sum += other.sum;
        squares += other.squares;
        maximum = std::max(maximum, other.maximum);
        if (other.samples) last = other.last;
        return *this;
      }
    };
    std::size_t espEligible{}, espReferenceFailures{};
    double espReferenceSeconds{};
    Difference espEnergy{}, espPermanent{}, espInduced{}, espDeltaU{};

    Statistics& operator+=(const Statistics& other) noexcept;
    [[nodiscard]] Statistics since(const Statistics& baseline) const noexcept;
  };

  /// Whether this build can evaluate MBX.
  [[nodiscard]] static bool available() noexcept;
  /// Isolated MB-pol deformation energy in kcal/mol. Input contains O,H,H in angstroms.
  [[nodiscard]] static double waterDeformation(const std::array<double, 9>& xyz);
  bool performanceTracking{};

  /// Whether the linked MBX can omit dipole-dipole forces for direct polarization gradients.
  [[nodiscard]] static bool gradientsWithoutMutualInduction() noexcept;

  /// Throws unless this build has the CUDA extension of MBX and a device to run it on.
  static void requireGPUPME();
  /// An explicit MBXDevice CUDA: the portable device backend then uses CUDA only (no effect on other builds).
  static void requestCUDADevice() noexcept;

  /// Check the full CUDA electrostatics route, built-in force field, and periodic cell for the MC cache defaults.
  static bool supportsClusterDefault(const std::string& settings, const Host& host, bool framework,
                                     bool nativeCG = false, bool frameworkWater = false, bool bulkCO2 = false);
  static bool supportsReciprocalDispersion() noexcept;
  static bool supportsGPUDispersionBase() noexcept;
  static bool supportsWaterDispersionBase(const std::string& settings, const Host& host) noexcept;
  static bool supportsConditionalWaterGraph() noexcept;

  /// The energy terms of 'configuration' in 'host'. 'bareHostEnergy' is the electrostatic energy of the host
  /// charges among themselves ('bareHostEnergy' below), which every evaluation with those charges contains.
  Terms energy(const std::string& settings, const Host& host, double bareHostEnergy, const Configuration& configuration,
               const Options& options, double* hostGuestPermanent = nullptr);

  // Construct a private native CPU evaluator. It never consults the live MC engine or its CUDA trial caches.
  static Terms referencePME(const std::string& settings, const Host& host, double bareHostEnergy,
                            const Configuration& configuration, bool flexibleWater)
  {
    MBXEngine reference;
    Options options{};
    options.hostField = !host.charges.empty();
    options.localWaterClusters = false;
    options.flexibleWater = flexibleWater;
    return reference.energy(settings, host, bareHostEnergy, configuration, options);
  }

  /// Prepare the reference for one rigid CO2 or water template. Returns the reason when it cannot be used.
  std::string prepareGuestEwald(const std::string& settings, const Host& host, const Configuration& molecule,
                                bool gpuPME);
  /// Permanent guest and framework terms of the new state, using the retained state and one molecule change.
  double guestEwaldTrial(const Configuration& current, const Configuration& next, std::optional<std::size_t> removed,
                         std::span<const double> added);
  /// Guest and framework terms rebuilt from all sites, independently of incremental updates (kcal/mol).
  std::array<double, 2> guestEwaldEndpoint(const Configuration& configuration);

  /// Precomputed 1-monomer direct-polarization probe evaluator over a periodic 3D host-(phi, E) table.
  /// Replaces millions of per-(voxel, orientation) 3D PME FFTs during EnergyBiasGrid construction with O(1)
  /// trilinear field lookups while self-verifying exact agreement with MBXEngine::energy on a probe pose.
  struct DirectPolarizationProbe
  {
    struct OrientationModel
    {
      double selfEnergyKcal{};                   ///< Exact 1-monomer MBX retained energy in empty box [kcal/mol].
      std::vector<std::array<double, 3>> sites;  ///< Electrostatic site offsets from anchor (incl. virtual sites) [A].
      std::vector<std::array<double, 3>> mu0;    ///< Empty-box direct dipoles alpha_s * E_self,s [e*A].
    };

    bool valid{false};
    bool hasHostCharges{false};
    std::array<double, 9> unitInverseCell{};  ///< Column-major inverse of unitCellBox.cell: s = inv * pos.
    std::array<std::size_t, 3> fieldDims{1, 1, 1};
    std::vector<std::array<double, 4>> fieldMesh{};  ///< Periodic 3D table of (phi, Ex, Ey, Ez) over unitCellBox.
    std::vector<double> siteCharges{};               ///< Electrostatic site charges q_s [e].
    std::vector<double> sitePolarizabilities{};      ///< Electrostatic site polarizabilities alpha_s [A^3].
    std::vector<OrientationModel> orientations{};    ///< Precomputed per-orientation self terms & site offsets.

    [[nodiscard]] double evaluate(std::size_t orientationIndex, double cx, double cy, double cz) const noexcept
    {
      const OrientationModel& model = orientations[orientationIndex];
      double energyKcal = model.selfEnergyKcal;
      if (!hasHostCharges) return energyKcal;

      constexpr double coulombKcal = 332.06371374127542;
      const std::size_t gx = fieldDims[0], gy = fieldDims[1], gz = fieldDims[2];
      const double dgx = static_cast<double>(gx);
      const double dgy = static_cast<double>(gy);
      const double dgz = static_cast<double>(gz);

      for (std::size_t s = 0; s < siteCharges.size(); ++s)
      {
        const double px = cx + model.sites[s][0];
        const double py = cy + model.sites[s][1];
        const double pz = cz + model.sites[s][2];

        double fx = unitInverseCell[0] * px + unitInverseCell[3] * py + unitInverseCell[6] * pz;
        double fy = unitInverseCell[1] * px + unitInverseCell[4] * py + unitInverseCell[7] * pz;
        double fz = unitInverseCell[2] * px + unitInverseCell[5] * py + unitInverseCell[8] * pz;
        fx -= std::floor(fx);
        fy -= std::floor(fy);
        fz -= std::floor(fz);

        const double ux = fx * dgx;
        const double uy = fy * dgy;
        const double uz = fz * dgz;

        const std::size_t i0 = std::min(static_cast<std::size_t>(ux), gx - 1uz);
        const std::size_t j0 = std::min(static_cast<std::size_t>(uy), gy - 1uz);
        const std::size_t k0 = std::min(static_cast<std::size_t>(uz), gz - 1uz);
        const std::size_t i1 = (i0 + 1uz == gx) ? 0uz : (i0 + 1uz);
        const std::size_t j1 = (j0 + 1uz == gy) ? 0uz : (j0 + 1uz);
        const std::size_t k1 = (k0 + 1uz == gz) ? 0uz : (k0 + 1uz);

        const double tx = ux - static_cast<double>(i0);
        const double ty = uy - static_cast<double>(j0);
        const double tz = uz - static_cast<double>(k0);
        const double ox = 1.0 - tx, oy = 1.0 - ty, oz = 1.0 - tz;

        const auto& c000 = fieldMesh[(i0 * gy + j0) * gz + k0];
        const auto& c001 = fieldMesh[(i0 * gy + j0) * gz + k1];
        const auto& c010 = fieldMesh[(i0 * gy + j1) * gz + k0];
        const auto& c011 = fieldMesh[(i0 * gy + j1) * gz + k1];
        const auto& c100 = fieldMesh[(i1 * gy + j0) * gz + k0];
        const auto& c101 = fieldMesh[(i1 * gy + j0) * gz + k1];
        const auto& c110 = fieldMesh[(i1 * gy + j1) * gz + k0];
        const auto& c111 = fieldMesh[(i1 * gy + j1) * gz + k1];

        const double w000 = ox * oy * oz, w001 = ox * oy * tz;
        const double w010 = ox * ty * oz, w011 = ox * ty * tz;
        const double w100 = tx * oy * oz, w101 = tx * oy * tz;
        const double w110 = tx * ty * oz, w111 = tx * ty * tz;

        std::array<double, 4> f{};
        for (std::size_t c = 0; c < 4; ++c)
        {
          f[c] = w000 * c000[c] + w001 * c001[c] + w010 * c010[c] + w011 * c011[c] + w100 * c100[c] + w101 * c101[c] +
                 w110 * c110[c] + w111 * c111[c];
        }

        const double ex = f[1], ey = f[2], ez = f[3];
        const auto& mu = model.mu0[s];
        const double e2 = ex * ex + ey * ey + ez * ez;
        energyKcal += coulombKcal * (siteCharges[s] * f[0] - (mu[0] * ex + mu[1] * ey + mu[2] * ez) -
                                     0.5 * sitePolarizabilities[s] * e2);
      }
      return energyKcal;
    }
  };

  [[nodiscard]] static DirectPolarizationProbe buildDirectPolarizationProbe(
      const std::string& settings, const Host& host, const std::array<double, 9>& unitCell,
      const std::array<double, 9>& unitInverseCell, const std::string& monomer,
      const std::vector<std::string>& siteNames, std::span<const double> orientedPhysicalOffsets,
      std::size_t numberOfOrientations, bool includeOneBody);

  /// The same with the derivatives: 'gradients' (three per atom, in the order of the coordinates) and 'virial'
  /// (as MBX defines it; 'bblock::System::GetVirial') are added to. The host always enters as explicit charges
  /// here, and what its charges contribute among themselves is taken out of the virial as well.
  /// 'withoutMutualInduction' gives the energy and derivatives of the model of 'Options::withoutInduction': the
  /// derivatives of the direct polarization, -1/2 sum_i a_i E_i^2, are the forces of the field of the permanent
  /// charges on the dipoles a E, without the forces of the dipoles on each other. Without 'withVirial' the
  /// virial is left as it is (a trajectory has no use for it, and it costs more of this model).
  Terms energyAndGradients(const std::string& settings, const Host& host, double bareHostEnergy,
                           const Configuration& configuration, std::span<double> gradients,
                           std::array<double, 9>& virial, bool withoutMutualInduction = false, bool withVirial = true,
                           bool includeOneBody = false);

  /// Native MBX total (including 1B) and its Cartesian derivatives in kcal/mol and kcal/(mol Angstrom).
  /// For minimization of the molecular system without an external host or an MC surrogate.
  /// An optional virial is overwritten in native MBX order and units (kcal/mol, positive for compression).
  /// gpuPeriodicWater replaces only the periodic water 3B polynomial with its CUDA energy and derivatives.
  double fullEnergyAndGradients(const std::string& settings, const Host& host, const Configuration& configuration,
                                std::span<double> gradients, bool isolatedCluster,
                                std::atomic_size_t* gpuWaterTrimerCalls = nullptr,
                                std::array<double, 9>* virial = nullptr, bool gpuPeriodicWater = false,
                                unsigned waterTerms = 0, std::array<double, 8>* waterStats = nullptr);

  /// The permanent electrostatic energy of the host charges without any molecule.
  [[nodiscard]] double bareHostEnergy(const std::string& settings, const Host& host);

  struct PressureStencil
  {
    std::array<std::array<double, 2>, 2> densities{};  ///< [positive/negative strain][electrostatics/dispersion]
    std::string_view fallback{};
  };
  /// Fixed PME meshes for the two strained cells. Without 'electrostaticMesh' (water ESP) only the dispersion mesh
  /// is held fixed.
  [[nodiscard]] static PressureStencil pressureStencil(const std::string& settings, const Host& center,
                                                       const std::array<Host, 2>& endpoints,
                                                       bool electrostaticMesh = true);
  /// The largest of the real-space, two-, three- and four-body cut-offs of 'settings', in Angstrom: the periodic
  /// cell has to hold a sphere of twice this radius.
  [[nodiscard]] double largestCutOff(const std::string& settings);
  /// The largest orthorhombic cell length the fixed water ESP mesh resolves for the real-space cut-off of 'settings'.
  [[nodiscard]] static double waterESPMaximumCellLength(const std::string& settings);

  /// Whether the linked native library provides the symmetric real-space dipole virial.
  [[nodiscard]] static bool symmetricDipoleVirial();

  /// Resolve automatic electrostatics and dispersion PME grids once at the starting periodic cell.
  /// Entries are electrostatics and dispersion, with zeros for disabled terms and explicit user meshes.
  [[nodiscard]] static std::array<std::array<int, 3>, 2> minimizationMeshes(const std::string& settings,
                                                                            const Host& initialHost);

  /// Forget everything but the statistics.
  void clear();

  /// Forget the energies that depend on the evaluations before them in their last bits: the remembered energies,
  /// and the configuration that the reciprocal dispersion takes its energies from. Called where a restart file
  /// is written and where one is read: the run that continues from the file then repeats the run that wrote it.
  void forgetEnergies();

  // The settings and the host the remembered state below belongs to; anything else starts it over.
  std::string settings{};
  Host host{};
  std::size_t environment{0};  ///< Counts the changes of 'settings' and 'host'.
  bool gpuPME{false};          ///< Whether the remembered energies are those of the CUDA extension.

  /// What the settings say about the electrostatics, read once per settings.
  struct Facts
  {
    bool known{false};
    bool permanentOnly{false};    ///< Nonpolarizable built-in CO2 in a rigid framework.
    bool builtInDatabase{false};  ///< No monomer, non-bonded or connectivity file of the user.
    bool automaticMesh{false};    ///< The mesh of the electrostatics follows from the density.
    double alpha{};
    double meshDensity{};
    std::size_t splineOrder{};
    double cutOff{};
  };
  Facts facts{};

  /// The reciprocal-space potential of the host charges on the mesh MBX itself would use.
  struct HostField
  {
    bool built{false};
    std::array<std::array<double, 3>, 3> lattice{};
    std::array<std::array<double, 3>, 3> dual{};
    std::array<int, 3> dimensions{};
    std::vector<double> mesh;
    double alpha{};
    int splineOrder{};
    double cutOffSquared{};
  };
  HostField hostField{};

  // One device copy of this host mesh and its charges. A copy of the engine starts without a device allocation.
  struct AcceptedPairCache;
  std::unique_ptr<AcceptedPairCache> acceptedPairs;
  struct CO2Clusters;
  std::unique_ptr<CO2Clusters> co2Clusters;  ///< Shared between slots with different guest counts.
  struct DeviceField;
  std::unique_ptr<DeviceField> deviceField{};

  /// The potential and field of the host at a site, keyed on the bits of its position.
  struct SiteField
  {
    std::array<std::uint64_t, 3> key;
    std::array<double, 4> values;
  };
  std::vector<SiteField> siteFields{};

  struct Memo
  {
    Configuration configuration;
    Terms terms;
    bool hostField{false};       ///< 'Options::hostField' of the evaluation.
    double hostGuestPermanent{};  ///< Host contribution to the full permanent electrostatics.
    double bareHostEnergy{0.0};  ///< The host energy that was taken out of it.
    bool gpuFramework{false};    ///< Whether CUDA framework sampling was requested for this evaluation.
    bool molecularPCG{false};    ///< Finite solver tolerance makes the SCF energy depend on the Krylov method.
    Options::LocalEnergyModes localModes{};
    std::optional<FieldSplit> fieldSplit{};
  };
  /// The last configurations of each energy model (full, direct polarization, incremental Ewald), the latest first.
  std::array<std::vector<Memo>, 3> memo{};

  /// The energy and the virial of the host charges alone, for the evaluations with gradients.
  std::optional<std::array<double, 10>> bareHost{};

  Statistics statistics{};

  /// The settings 'largestCutOff' was last asked for, and its answer.
  std::optional<std::pair<std::string, double>> cutOff{};

  /// A kept MBX system; defined by the implementation.
  struct Slot;
  std::list<Slot> slots;
  struct GuestReference;
  std::unique_ptr<GuestReference> guestReference;  ///< Derived from this engine's environment and rigid template.

  MBXEngine();
  ~MBXEngine();
  /// Copies what is remembered as plain data; the MBX systems are made again when the copy first needs them.
  MBXEngine(const MBXEngine& other);
  MBXEngine(MBXEngine&& other) noexcept;
  MBXEngine& operator=(const MBXEngine& other);
  MBXEngine& operator=(MBXEngine&& other) noexcept;
};
