# MBX polarization blocks for bulk fluids and adsorption
\page mbx_cbmc_block MBX polarization blocks for bulk fluids and adsorption

Nested Monte Carlo groups a fixed number of attempted molecular moves into one proposal. Use one box containing one or more rigid MBX species, with or without a fixed framework. Supported molecular moves are translation, rotation, CBMC reinsertion, and CBMC insertion/deletion. A fixed-composition bulk box also supports isotropic NPT volume moves. Fractional molecules, Widom insertion, TMMC, and multi-box moves are outside the block algorithm.

See the \ref mbx_options "MBX option reference" for PME parameters, runtime settings and build options.

## Input options

Set the keys in the MBX-enabled `Systems` entry of `simulation.json`. On a fresh run, `MBXReuseStateEnergy` is on by default. The other cache and block options are off by default, except where the table gives a different default.

| System option | Effect |
| --- | --- |
| `MBXCBMCBlockLength` | Positive integer `m` gives the number of attempted moves per production block. Zero uses the full potential per move. Environment fallback: `RASPA_MBX_CBMC_BLOCK`. |
| `MBXCacheFrameworkField` | Cache the fixed-charge framework's reciprocal-space electrostatic potential on a particle-mesh Ewald (PME) grid. Environment fallback: `RASPA_MBX_HOST_CACHE=1`. |
| `MBXReuseFrameworkSiteFields` | With the framework cache, also reuse its potential and electric field at unchanged guest sites, including MBX virtual sites. |
| `MBXReuseStateEnergy` | Reuse the energy of a configuration that MBX evaluated before, in bulk or in a framework. Default: on. Set `false` to get one MBX evaluation for each energy request. The key of a configuration contains the molecular species, the atom types in intramolecular order and the exact coordinates. The engine also checks the cell, the MBX settings and the framework. Full and reference energies have separate entries. Environment variable: `RASPA_MBX_OLD_CACHE=0` sets the reuse to off when no other value applies. [Reuse rules](#reusing-the-energy-of-a-known-configuration) |
| `MBXDelayedAcceptance` | Test a move with the classical force field first and with MBX only when it passes. Default: on. Inner block moves and TMMC swaps are tested once. Volume moves use a direct MBX test by default; enable both `MBXVolumeDelayedAcceptance` and `MBXDelayedAcceptance` for two-stage isotropic volume trials. See \ref mbx_upstream_sync "delayed acceptance". |
| `MBXMutualInduction` | With `false`, sample the energy without mutual induction (direct polarization only, no dipole iterations): a cheaper model for screening, not the MBX potential. Blocks are not available then. Default: on. See \ref commands "commands". |
| `MBXBlockGuestEwald` | Use incremental Ewald sums for permanent electrostatics inside molecular blocks. Supports rigid CO₂ in a single-component bulk box or a rigid framework with cached fields, and single-component bulk rigid MB-pol water. Default: off. |
| `MBXBlockDuringEquilibration` | Apply the same fixed-length blocks during equilibration. Requires positive `MBXCBMCBlockLength`. |
| `MBXBlockWasteRecycling` | Record optional waste-recycling estimates of mean loading and energy in production. |
| `TrackMBXInductionFraction` | Record the signed induction fraction. Defaults to on for positive block length and off for per-move sampling. |

An explicit JSON value overrides the corresponding environment variable or checkpoint setting, including `false` and `0`. On binary restart, an omitted option restores its saved value when available. A pending guest Ewald block finishes with its original reference. Subsequent blocks use the input value of `MBXBlockGuestEwald`, which defaults to false. Older upstream system archives through version 5 have no saved acceleration settings. Restore environment-only settings in the continuation process.

### Using the polarization block during equilibration

The default initialization and equilibration moves evaluate the full potential. With blocks enabled in equilibration, the driver completes a pending block before tuning displacements or switching to production, adding at most `m−1` attempts at each boundary. Production starts with fresh block statistics.

### Reusing the host field at unchanged guest sites

For built-in MBX monomers, the framework PME grid and real-space framework contribution give the periodic potential and field at each guest site. With site reuse enabled, exact Cartesian-coordinate matches retain those values across insertion, deletion or reordering. Moved sites are reevaluated. MBX receives the arrays in its input site order, including the virtual M site of MB-pol water. Bulk systems have no framework field to cache. On restart the site cache is rebuilt. When framework caching is unavailable, MBX uses explicit framework charges. Guest–guest electrostatics and mutual induction in the full potential still depend on all guest positions. [Framework-cache requirements](mbx-maintenance.md)

### Reusing the energy of a known configuration

`MBXReuseStateEnergy` is on by default. A trial move needs the MBX energy of the current configuration and of the trial configuration. The current configuration is the result of an earlier move, and MBX evaluated it in that move. With the reuse on, RASPA takes this energy from a memo. MBX then evaluates only the trial configuration.

RASPA selects the value of the option in this sequence:

1. The value of `MBXReuseStateEnergy` in `simulation.json`.
2. The value that a binary restart contains. A binary restart contains a value only if `simulation.json` gave one.
3. The environment variable `RASPA_MBX_OLD_CACHE`. The value `0` sets the reuse to off. Without the variable, or with the value `1`, the reuse stays on.
4. The default, which is on.

A binary restart does not contain the effect of the environment variable. Set the variable again for the continued run.

RASPA looks for the configuration before it touches an MBX system. The key of a configuration contains, for each component, the monomer name, the pseudo-atom types in intramolecular order and the number of molecules, and the exact bits of the coordinates in the order of the system. A trial molecule takes the place of the molecule it replaces and an inserted molecule comes behind the last one of its component, so an accepted trial and the system after it have the same key. With a coordinate that is not a finite number, MBX evaluates the configuration.

Each system remembers three configurations for the full potential and three for the reference potential; a copy of a system takes them along. RASPA forgets them when one of these items changes: the text of the MBX settings, the cell, the positions or the charges of the framework atoms, or the GPU PME setting.

The reuse applies only to the built-in MBX parameter sets. If the MBX settings name a monomer, nonbonded or connectivity parameter file, each energy request is one MBX evaluation.

With `RASPA_MBX_CACHE_STATS=1`, `exact_hits` and `surrogate_hits` give the number of reused energies. `exact_calls` and `surrogate_calls` give the number of MBX evaluations of a configuration that is not empty. The initial-conditions record of the JSON output contains `MBXReuseStateEnergy` only when the option has a value from `simulation.json`.

The stored energy can come from an MBX system that was built for an earlier configuration and received the new coordinates. An energy with reuse and an energy without reuse can then differ by a round-off error.

A recalculation of a known configuration at the start of a stage also returns the stored energy. The energy recalculation for the drift at the end of a run and the raw MBX terms in the JSON output do not use stored energies. MBX calculates these values again. To get an independent MBX evaluation for each energy request, set `"MBXReuseStateEnergy": false` or `RASPA_MBX_OLD_CACHE=0`.

## Acceptance rule

For the default block reference, write the full potential as $U=U_0+E_{\mathrm{mut}}$. The induced energy of MBX has two parts, $E_{\mathrm{ind}}=E_{\mathrm{dir}}+E_{\mathrm{mut}}$: the direct polarization $E_{\mathrm{dir}}=-\tfrac12\sum_i\alpha_i E_i^2$ of the dipoles in the field of the permanent charges, which needs no iterations, and the mutual induction $E_{\mathrm{mut}}$ of the dipoles on each other, which is the iterative and expensive part. The reference potential $U_0$ includes the direct polarization and the same permanent electrostatics, dispersion, short-range guest many-body and framework–guest interactions. Inner CBMC moves retain the activity, volume, particle-number and forward/reverse Rosenbluth factors. Inner moves are tested once, on $U_0$: the block itself is the delayed acceptance, and `MBXDelayedAcceptance` does not apply to them. When `UseDualCutOff` is enabled in `force_field.json`, growth and retracing use `DualCutOff` (in Å), with one correction to the full cutoff in the Rosenbluth weight.

Each of the `m` attempts counts, including rejections, unsuccessful growth and moves for which no molecule is available. A CBMC growth or retracing procedure counts as one attempt regardless of the number of trial orientations. With state-independent move probabilities and fixed $m$, both the reference molecular kernel $K_0$ and its power $K_0^m$ are reversible at the current volume. In grand-canonical sampling the reference and full distributions use the same species activities and molecular counting factors. From starting configuration $x$ and proposed configuration $y$, the full-target Metropolis test is therefore

$$
\alpha(x,y)=\min\!\left(1,\exp\{-\beta[E_{\mathrm{mut}}(y)-E_{\mathrm{mut}}(x)]\}\right).
$$

The driver takes the mutual induction as the induced energy of the full MBX decomposition minus the direct polarization of the reference, and checks the proposed reference energy plus mutual induction against the full MBX energy. In the systems tested the mutual induction is the smaller part of the induction (about a tenth for CO₂ in Mg-MOF-74), so most blocks are accepted. `MBXMutualInduction: false` samples $U_0$ itself; blocks are not available then. Acceptance retains $y$ and its full energy. Rejection restores $x$, including its molecule count, energies and electrostatic state. The proof assumes fixed `m`, including when a block changes the molecule count. [Gelb, nested Monte Carlo](https://doi.org/10.1063/1.1563597)

### Incremental Ewald reference

With `MBXBlockGuestEwald` enabled, a single-molecule trial updates the real-space pairs involving that molecule and its contribution to each reciprocal structure factor. For rigid MB-pol water, the charge sites include the virtual M site. Other MBX energy terms, including the short-range many-body and dispersion terms, still enter the inner moves.

Let $U_{\mathrm{ref}}$ denote this reference, which omits induced polarization, and $D=U_{\mathrm{MBX}}-U_{\mathrm{ref}}$. The block acceptance probability is $\min(1,\exp[-\beta(D(y)-D(x))])$. This accounts for the complete induction energy and the difference between the PME and direct Ewald permanent energies. The endpoint calculation uses the current coordinates of every molecule.

Other rigid guests and mixtures with supported MBX potentials use the ordinary polarization block when this option is requested. For example, MBX 1.4.0 provides methane and methane/water potentials. These can use the state-energy cache, fixed-framework field cache and block estimator under their usual prerequisites. The incremental Ewald reference and full GPU electrostatics kernels have separate species restrictions. See the [MBX 1.4.0 model list](https://github.com/paesanilab/MBX/blob/0e01b75b47611d7d51f27a34b112bdc5e2090a50/README.md#associated-publications-and-how-to-cite) for monomers and fitted interactions.

### Fixed-composition bulk NPT

Set the usual `VolumeMoveProbability`. Each completed transition is either a fixed-volume molecular block or one isotropic volume trial evaluated with the full MBX potential, pressure work and the rigid-molecule volume Jacobian. The volume overlap screen is symmetric in its two endpoints. The scheduler preserves the configured mean fraction of elementary volume attempts. If that fraction is $p$, the probability of selecting a volume trial at a block boundary is $mp/[1+(m-1)p]$. A volume move requires a bulk box without an external field and is incompatible with particle exchange in block mode. [Rigid water NPT input](../examples/raspa3_mbx/5_water_npt/README.md)

## Sampling and diagnostics

For one component, equilibration uses `max(20,N)` attempts per cycle. Production fixes this interval using the rounded mean loading in the second half of equilibration (or the initial production population if equilibration has no samples), with a minimum of 20 attempts. `RASPA_MBX_STEPS_PER_CYCLE` overrides the production interval independently of `m`. Blocks can cross cycle boundaries. Coordinate outputs retain the last completed block's configuration. A binary checkpoint also saves a partial block, its trial state and random generator state. Continuation finishes it at the original length before applying a changed block length and keeps the saved production-cycle limit.

Thermodynamic averages sample retained states after completed molecular blocks and exact volume attempts, including rejections. Observables use their own sampling interval on this sequence. The ordinary move table counts inner attempts and acceptances. `PrintEnergyTerms` records accepted blocks as `cbmc_induction_block` or `cbmc_guest_ewald_block`, according to the reference. A progress report may repeat a retained state while a new block is in progress.

| Diagnostic | Interpretation |
| --- | --- |
| `RASPA_MBX_CACHE_STATS=1` | `site_evaluations` counts new site-field evaluations and `site_hits` counts reused values. A complete configuration-energy hit skips all site evaluations. |
| `RASPA_MBX_TRACE_BLOCKS=1` | Writes `MBX_BLOCK` at each production endpoint and `MBX_BLOCK_CLOCK` per cycle. Equilibration has separate `MBX_EQUIL_BLOCK` and `MBX_EQUIL_BLOCK_CLOCK` records. |
| `output.MBXBlockClock` | Final production counts. At fixed length, cumulative attempts equal `m × completed blocks + fullVolumeAttempts + pending attempts`. |

The `MBX_BLOCK` columns after the marker are:

```text
block_index,inner_attempts,N_start,N_candidate,N_retained,inner_accepted_insertions,
inner_accepted_deletions,Eind_start,Eind_candidate,log_outer_ratio,uniform,
outer_accepted,position_hash_start,position_hash_candidate,position_hash_retained,U_retained,
correction_start,correction_candidate
```

The last two columns give the mutual-induction correction for ordinary blocks or $D$ for incremental Ewald blocks. Indices start at zero. Energies in the trace use RASPA internal units (10 J/mol per unit). The retained position hash and molecule count match the candidate on acceptance and the initial state on rejection. `MBX_BLOCK_CLOCK` reports the cycle index, attempted moves this cycle and cumulatively, completed blocks this cycle and cumulatively, and attempts in the partial block.

### Waste-recycled block estimates

For each completed production block, the optional estimator accumulates $(1-\alpha)A(x)+\alpha A(y)$ for the total molecule count, the count of each component and the full potential energy. The chain still samples its retained configurations. Efficiency depends on the observable's variance and autocorrelation. [Frenkel](https://doi.org/10.1073/pnas.0407950101) · [Delmas and Jourdain](https://doi.org/10.1239/jap/1261670681)

`output.MBXBlockWasteRecycling` reports the number of sampled blocks, mean molecules per box, the mean for each species in `perComponent`, and mean energy (internal units and K). Standalone NPT volume trials are counted in the ordinary averages. Waste recycling uses molecular block endpoints. At fixed composition each component count is constant. With no observations the means are null. A checkpoint preserves the option, means and count. An explicit option change on restart takes effect at the next completed block. Tracing also emits `MBX_BLOCK_WR,block_index,N_start,N_candidate,U_start,U_candidate,alpha` in internal energy units. Mixtures add `MBX_BLOCK_WR_COMPONENT,block_index,component_id,N_start,N_candidate,alpha`.

## Induction fraction in production

At production cycles 0, `PrintEvery`, `2 × PrintEvery`, etc., sample $E_{\mathrm{ind}}$ and total interaction energy $U_{\mathrm{int}}$ from the same retained configuration. This includes repeated states after rejection and the last retained state during a partial block. Per-move runs obtain a full MBX decomposition on the same reporting interval when enabled.

The percentage is $100\sum E_{\mathrm{ind}}/\sum U_{\mathrm{int}}$, using signed energies. The text reports both energies as $U/k_{\mathrm B}$ in K per box. The final `output.MBXInductionFraction` record contains `sumInduction [K]`, `sumInteractionEnergy [K]`, `percent`, `samples`, `sampleEveryCycles` and the first and last sampled cycles. Empty-box observations count; a zero denominator gives JSON `null`. Binary checkpoints retain the sums, and checkpoints predating the estimator start with zero observations. Estimate uncertainty from paired energies in contiguous production blocks. [Regression tests](../tests/mbx-tests/README.md)

## MBX Monte Carlo execution options

Set these booleans per system in `Systems[]`. The input takes precedence over a legacy environment setting. The simulation reports the settings in `MBXMCExecution` and reapplies the current input on binary restart.

| Key | Operation | Default |
|---|---|---|
| `MBXLocalWaterClusters` | For a single moved water in supported orthorhombic bulk MB-pol, update the affected two- and three-body terms. Mutual induction still uses the full system. | On for single-component rigid bulk water in ordinary MBX MC |
| `MBXParallelCO2CBMC` | Evaluate independent rigid CO₂ trial energies on CPU threads, preserving the forward and reverse Rosenbluth construction. | On for single-component rigid CO₂ in a rigid framework in ordinary MBX MC |
| `MBXGPUCBMCTrialEnergies` | Evaluate supported CO₂ CBMC trial-pair energies on the GPU. The host handles unsupported trial sets. | Off |
| `MBXGPUCO2SplineReuse` | Retain CO₂ PME spline storage across occupancy changes and recompute coefficients at the current positions. | Off |

The two GPU options require `MBXUseGPUPME`. The legacy switches for the first, second and fourth rows are `MBX_LOCAL_WATER_CLUSTERS`, `RASPA_MBX_CBMC_TRIAL_BATCH` and `MBX_GPU_CO2_SPLINE_REUSE`, respectively.

## Local energy updates in Monte Carlo

These settings apply to rigid, single-component bulk water or CO₂ in a rigid framework. Build the external CUDA companion with `src/raspakit/mbx/gpu-pme/install.sh` and enable `MBXUseGPUPME` for CUDA options. The GPU dimer and real-space dispersion switches each include the corresponding cache. Force and virial requests use native MBX.

| New `Systems[]` key | Default on a fresh run | System and effect |
|---|---|---|
| `MBXGPUCBMCResidentGuests` | `false` | Framework CO₂. Keep accepted guest coordinates on the device for GPU CBMC trial energies. |
| `MBXGPUInductionBatchedChecks` | `false` | Water or framework CO₂. Batch CUDA convergence checks for mutual induction. |
| `MBXGPUWaterPairTensorReuse` | `false` | Bulk water. Reuse unchanged real-space polarization tensors on CUDA. |
| `MBXGPUWaterTwoBody` | `false` | Bulk water. Evaluate dimers incident on the moved molecule on CUDA. Requires local water clusters. |
| `MBXGPUWaterTwoBodyRebuilds` | `false` | Bulk water. Rebuild the full dimer cache on CUDA. Requires local water clusters. |
| `MBXWaterTrimerCache` | Conditional¹ | Bulk water. Reuse unchanged MB-pol trimers. |
| `MBXLocalCO2Clusters` | Conditional² | Framework CO₂. Update MB-nrg dimers and trimers affected by a trial move. |
| `MBXAcceptedDimerCache` | `false` | Either system. Reuse dimer energies and evaluate changed dimers on the CPU. |
| `MBXGPUAcceptedDimerCache` | `false` | Either system. Reuse dimer energies and evaluate changed dimers on CUDA. |
| `MBXGPUCO2Trimers` | `false` | Framework CO₂. Evaluate batches of native MB-nrg trimers on CUDA. |
| `MBXLocalRealSpaceDispersion` | `false` | Either system. Update the real-space dispersion contribution of moved sites on the CPU. |
| `MBXGPULocalRealSpaceDispersion` | `false` | Either system. Evaluate the local real-space dispersion update on CUDA. |
| `MBXGPUReciprocalDispersion` | `false` | Either system. Evaluate reciprocal dispersion and its Ewald self contribution on CUDA. |
| `MBXVerifyLocalRealSpaceDispersion` | `false` | Local dispersion. Compare each eligible update against native MBX. |
| `MBXProfileRealSpaceDispersion` | `false` | MBX energy-only dispersion. Time the real-space and reciprocal/self contributions. |

¹ Enabled for the supported single-system rigid-water protocol with translation and rotation, local water clusters and `m=0`.  
² Enabled for the supported single-system rigid-framework CO₂ protocol with translation, rotation, CBMC exchange and CBMC reinsertion, cached framework fields and `m=0` or `20`.

Both conditional defaults require the full external CUDA electrostatics path, mutual induction, delayed acceptance, no external field, guest block Ewald off, and compatible native model, cell and PME settings. They default to `false` otherwise. Binary continuations retain the saved cluster switches when omitted.

## Dimer neighbor search and CBMC profiling

| `Systems[]` key | Fresh-run default | Supported system and effect |
|---|---|---|
| `MBXDimerModelCutoff` | `false` | Bulk water. Limit the dimer search to the smaller of the configured two-body cutoff and the 6.5 Å MB-pol outer switch. CO₂ keeps its configured cutoff. |
| `MBXDimerLinearSearch` | `false` | Both systems. Scan molecular centers on the CPU for dimers involving a moved molecule. |
| `MBXGPUDimerList` | `false` | Both systems. Find eligible dimers and evaluate their energies on CUDA. |
| `MBXDimerSkipHostPairRecords` | `false` | Both systems. Omit the CPU copy of pair records when the GPU dimer cache holds the energies. |
| `MBXGPUCompactDimerList` | `false` | Both systems. Compact the CUDA neighbor list before evaluating dimer energies. Requires `MBXGPUDimerList`. |
| `MBXGPUIncrementalDimerSum` | `false` | Both systems. Update the GPU dimer energy by subtracting deleted pairs and adding new ones, with periodic full reductions. |
| `MBXProfileCBMC` | `false` | CBMC moves. Time trial generation and forward/retrace weights, with separate device timings for rigid CO₂ trials. |

The two systems are single-component rigid bulk water and CO₂ in a rigid framework. CPU dimer-search options require an accepted-dimer cache. CUDA dimer options require `MBXGPUAcceptedDimerCache`. GPU neighbor search and incremental summation already omit the host copy of pair records. Binary restarts retain the saved switches unless the input overrides them.

## GPU mutual induction

| `Systems[]` key | Fresh-run default | Supported systems and effect |
|---|---|---|
| `MBXGPUInductionStreamOverlap` | `false` | Rigid bulk MB-pol water or CO₂ in a rigid framework. Evaluate the real-space dipole field concurrently with reciprocal-space PME during each CG or PCG matrix–vector product. |
| `MBXGPUInductionGeometryGuess` | `false` | Rigid or flexible bulk MB-pol water with `MBXGPUInductionMolecularPCG`. Initialize the induced dipoles from the permanent field and molecular preconditioner at the current coordinates. |

Both options apply to single-component Monte Carlo simulations and require mutual induction, `MBXUseGPUPME`, and the full CUDA electrostatics companion with `MBX_GPU_ELECTROSTATICS=1`. Framework CO₂ requires a cached framework field. The existing `MBXGPUInductionMolecularPCG` selects molecular preconditioning. The existing `MBXGPUInductionBatchedChecks` controls how often the host reads convergence, independently of the two new options.

Stream overlap preserves the PME grid and accumulation order. The geometry guess uses no dipoles from a previous configuration. PCG checks the residual against the full polarization operator. At finite tolerance, the starting guess can change the converged energy and the Metropolis acceptance probability. Binary restarts retain the saved settings. To change the initial guess, restart from coordinates.
