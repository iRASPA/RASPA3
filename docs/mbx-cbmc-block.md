# MBX CBMC blocks for rigid-framework adsorption

The `MonteCarlo` driver supports nested Monte Carlo for single-component grand-canonical Monte Carlo (GCMC). In the reference calculation, rigid CO₂ molecules adsorb in a rigid Mg-MOF-74 framework. Translation, rotation, configurational-bias Monte Carlo (CBMC) reinsertion and CBMC exchange have relative move probabilities of 1, 1, 1 and 4. Each exchange attempt selects insertion or deletion with equal probability.

Set these keys inside the relevant `Systems` entry of `simulation.json`:

```json
{
  "MBXCacheFrameworkField": true,
  "MBXReuseStateEnergy": true,
  "MBXCBMCBlockLength": 20
}
```

These options belong to the system entry that defines the framework, temperature and pressure. An explicit JSON value takes precedence over the corresponding environment variable. Set a cache option to `false` to disable that cache, or set the block length to `0` to evaluate the full potential for individual moves. On a fresh run, omitted options use the environment settings and otherwise default to off. On binary restart, an explicit JSON value, including `false` or `0`, overrides the value in the checkpoint. An omitted key restores its saved value if present. System archives through version 5 from upstream RASPA3 have no stored acceleration options and use the process settings. Restore any environment-only settings when resuming a simulation.

| Environment variable | Effect |
| --- | --- |
| `RASPA_MBX_HOST_CACHE=1` | Reuse the fixed framework’s reciprocal-space electrostatic potential on the particle-mesh Ewald (PME) grid. Evaluate the periodic framework potential and electric field at the current guest-site coordinates. |
| `RASPA_MBX_OLD_CACHE=1` | Reuse MBX energies for previously evaluated configurations. The reference potential and the full potential have separate cache entries. |
| `RASPA_MBX_CBMC_BLOCK=m` | Attempt `m` moves under the reference potential at fixed volume, then apply one Metropolis acceptance test to the proposed configuration. Use a positive integer. Zero or an unset variable selects per-move evaluation of the full potential. |
| `RASPA_MBX_STEPS_PER_CYCLE=S` | Set the number of attempted moves per production cycle. The number of moves per cycle `S` and the number per block `m` are independent. Leave this unset to use the RASPA cycle length described below. |
| `RASPA_MBX_TRACE_BLOCKS=1` | Emit one `MBX_BLOCK` CSV line to standard output at each production block endpoint. Leave unset to suppress it. |

For dual-cutoff CBMC, set `"UseDualCutOff": true` and choose the inner cutoff in `force_field.json`, for example `"DualCutOff": 6.0` (Å). Trial generation and retracing use the inner cutoff. The logarithm of the Rosenbluth weight includes the correction to the full cutoff. The Metropolis test at the end of the block accounts separately for induction.

A 20-attempt example using the manuscript's force field and move probabilities:

```sh
RASPA_MBX_HOST_CACHE=1 RASPA_MBX_OLD_CACHE=1 \
RASPA_MBX_CBMC_BLOCK=20 RASPA_MBX_TRACE_BLOCKS=1 raspa3
```

A block consists of a fixed number `m` of **attempted Monte Carlo moves**. Each selection of translation, rotation, CBMC reinsertion or CBMC exchange counts as one attempt, including a rejection, unsuccessful CBMC growth or a selection for which no molecule is available. The trial positions and orientations generated or retraced within a CBMC move are part of that single attempt. The block acceptance test adds no further move attempt.

For one component, equilibration normally runs `max(20,N)` attempted moves per cycle, where `N` is the number of adsorbed molecules. Production uses a fixed number per cycle, `max(20, rounded mean equilibration N)`, based on the second half of equilibration or the initial production population if no equilibration samples are available. This makes the production sampling interval independent of fluctuations in `N`. Cycle boundaries determine when progress, coordinates and checkpoints are written.

For example, with `MBXCBMCBlockLength=7` and 20 attempts per cycle, blocks finish after attempts 7 and 14. At the end of the first cycle, six attempts of the third block are complete. Attempt 21 completes that block. A coordinate file written after attempt 20 contains the configuration retained at attempt 14. A binary checkpoint also stores the partially completed block, its proposed configuration and the random-number generator state. When binary restart output is enabled, the final production cycle also saves any partially completed block. On binary restart, the driver completes that block at its original length before applying a new length, including zero. It retains the production-cycle limit stored in the checkpoint. By default, equilibration and initialization evaluate the full energy for individual moves.

### Using the polarization block during equilibration

Set `"MBXBlockDuringEquilibration": true` and a positive `MBXCBMCBlockLength` in the same `Systems` entry to apply the block acceptance test during both equilibration and production. For example, a length of 5 groups five attempted moves under the reference potential into one Metropolis proposal. Reuse of the framework PME grid, site fields and configuration energies is controlled independently. Fresh runs default to evaluating the full potential for each equilibration move. On binary restart the saved setting applies unless the input overrides it.

A block can span equilibration cycles. Before adjusting the maximum trial displacement or rotation, or at the end of equilibration, the driver completes the current block at its original length. This can add up to `m−1` attempts at each such boundary. Cycle reports and coordinate restart files use the last configuration retained by the block acceptance test. A binary checkpoint also saves the partially completed proposal. The average population used to set the production cycle length is calculated from retained configurations in the second half of equilibration.

Production averages and waste-recycling estimates start after equilibration. The first completed production block provides the first sample for block averages. Set `RASPA_MBX_TRACE_BLOCKS=1` to inspect the equilibration blocks and cycle counts separately. Attempted moves per second measure computational throughput. The time required for adsorption uptake to equilibrate also depends on how efficiently the moves sample particle number.

### Reusing the host field at unchanged guest sites

For the three-site CO₂ model, set `"MBXReuseFrameworkSiteFields": true` and `"MBXCacheFrameworkField": true` to reuse the framework potential and electric field at unchanged guest sites. The site option defaults to `false` and works with either per-move or blockwise induction, independently of configuration-energy caching. If only the framework PME grid is cached, the potential and field are evaluated at every guest site. When the framework-field cache is disabled or unavailable, MBX uses the explicit framework charges.

For each guest site, the code compares its Cartesian coordinates with the previous set of guest-site coordinates. At each new position it evaluates the framework electrostatic potential and the three components of the electric field. It then assembles the arrays in MBX input order. Insertion, deletion and molecule reordering can reuse values at unchanged coordinates because the framework charges, cell and electrostatic settings are fixed. For example, rotating CO₂ about its carbon atom preserves the field at carbon but generally moves the two oxygen sites. The comparison uses exact coordinate bits, so roundoff can trigger an additional evaluation. The cache contains only the fixed framework contribution. The full potential includes guest–guest electrostatics and self-consistent mutual induction for the current configuration. On binary restart the site values are recomputed as needed. An explicit JSON Boolean overrides the saved cache setting.

Set `RASPA_MBX_CACHE_STATS=1` to report `site_evaluations` (new evaluations of the framework potential and electric field at a guest site) and `site_hits` (previously computed site values reused). Reusing a complete configuration energy also avoids its site-field evaluations.

## Acceptance rule

Write the full potential energy as `U(x) = U₀(x) + E_ind(x)`, where `E_ind` is the induction energy. The reference potential `U₀` retains permanent electrostatics, dispersion, short-range guest many-body interactions and the same RASPA framework–guest interactions. Let `π₀` and `π` denote the grand-canonical distributions for `U₀` and `U` at the same temperature, volume and reservoir fugacity. The inner MC moves sample `π₀`. In particular, CBMC insertion and deletion use the usual forward and reverse Rosenbluth weights and the activity, volume and particle-number factors. A state-independent random mixture of moves that individually satisfy detailed balance with respect to `π₀` is reversible with respect to `π₀`. Repeating this same mixture a fixed `m` times gives a reversible proposal for the block. [Nested Monte Carlo sampling](https://doi.org/10.1063/1.1563597)

Given an initial configuration `x` and proposed configuration `y`, the outer Metropolis acceptance probability is `α(x,y) = min{1, exp[−β(E_ind(y) − E_ind(x))]}`, with `β = 1/(k_B T)`. The full potential at `y` includes mutual induction among all guest molecules in the framework field. The expression also applies when insertion or deletion changes `N`. The grand-canonical activity and indistinguishability factors cancel in the ratio `π/π₀`, leaving the induction correction. The corrected block transition satisfies detailed balance with respect to `π`. Choosing the number of attempts from the initial loading could change the reverse proposal probability. The driver uses the specified block length independently of the instantaneous loading. A change supplied on restart applies to subsequent blocks.

At the start of a block, the driver evaluates the reference energy of the initial configuration and uses its induction energy from the last full MBX evaluation. If needed, it obtains that energy from the full MBX energy decomposition. For the proposed configuration it evaluates the full MBX potential and reads the induction term. It checks that the running reference MBX energy plus this induction term reproduces the full MBX energy within the numerical tolerance. Acceptance retains the proposed configuration and full energy. Rejection restores the starting coordinates, molecule counts, van der Waals tail corrections, electric fields, Ewald sums and stored energies. The framework interpolation grid depends only on the fixed framework, cell and electrostatic settings. Reference and full MBX energies are cached separately for each matching configuration.

## Sampling and diagnostics

Thermodynamic averages from block sampling use the configuration retained after each block acceptance test. A rejected block contributes its starting configuration. Progress reports can repeat that configuration while a new block is in progress. The move counts, acceptance statistics and CPU times in the RASPA move table refer to attempts under the reference potential. For example, insertion can be accepted under the reference potential and the block subsequently rejected, leaving the adsorbed molecule count unchanged. With `PrintEnergyTerms` enabled, accepted blocks are recorded as `cbmc_induction_block`. Intermediate configurations generated under the reference potential are excluded from this file. Loading is sampled once per completed block. Observables with their own interval use the completed-block index. Pressure or energy diagnostics can request the full energy of a retained configuration. MBX cache statistics report energy evaluations and cache hits separately from the block acceptance statistics.

### Waste-recycled block estimates

Set `"MBXBlockWasteRecycling": true` with a positive `MBXCBMCBlockLength` in the single `Systems` entry to collect waste-recycling estimates of mean adsorbed molecule count and mean potential energy. The default is `false`. For a block starting at `x` and proposing `y`, the contribution to the mean of an observable `A` is `(1 − α) A(x) + α A(y)`, where `α` is the block acceptance probability. For example, a proposed change from 3 to 4 molecules with `α = 0.25` contributes 3.25 molecules to the mean even if the block is rejected. For potential energy, both values include induction and the classical interactions in the full potential.

The Metropolis acceptance test still determines the configuration retained by the chain and used for the standard averages. Waste recycling uses energies already evaluated for that test. Its effect on statistical uncertainty depends on the observable and its autocorrelation. [Waste recycling in Monte Carlo](https://doi.org/10.1073/pnas.0407950101)

In `output/output_*.json`, `output.MBXBlockWasteRecycling` gives the enabled flag, the number of completed blocks sampled while enabled, and means in molecules per simulation box and potential energy in both RASPA internal units and K. With zero observations the means are null. A binary checkpoint stores these means, the sample count and the switch. On a restart an explicit switch changes collection from the next completed block, and an omitted switch resumes the saved setting. When block tracing is enabled, each WR observation also emits `MBX_BLOCK_WR,block_index,N_start,N_candidate,U_start,U_candidate,alpha`, with both energies in RASPA internal units.

The `MBX_BLOCK` fields following the marker are:

```text
block_index,inner_attempts,N_start,N_candidate,N_retained,inner_accepted_insertions,
inner_accepted_deletions,Eind_start,Eind_candidate,log_outer_ratio,uniform,
outer_accepted,position_hash_start,position_hash_candidate,position_hash_retained,U_retained
```

The first field after `MBX_BLOCK` is the zero-based block index. With tracing enabled, each production cycle also emits `MBX_BLOCK_CLOCK` followed by the zero-based cycle index, moves attempted this cycle, cumulative attempts, blocks completed this cycle, cumulative completed blocks and attempts in the partially completed block. At fixed block length, `cumulative attempts = m × completed blocks + attempts in the partially completed block`. The `output.MBXBlockClock` object in the result JSON records these final counts.

All energies in this diagnostic, including `U_retained`, use RASPA internal energy units. Multiply by `Units::EnergyToKCalPerMol` for kcal/mol or by the energy-to-kelvin factor for `U/kB`. Position hashes cover guest coordinates in storage order. For a rejected block, the retained hash and `N` should match their starting values. For an accepted block, they should match those of the proposed configuration. Energies recomputed from restart coordinates provide an independent check. When comparing sampling efficiency, account for autocorrelation in adsorption uptake and in the joint fluctuations of potential energy and particle number.

The `MonteCarlo` driver supports these blocks for one fixed-volume simulation box containing a rigid framework and one rigid guest species. Supported moves are translation, rotation, CBMC reinsertion, and CBMC insertion or deletion. Volume changes, fractional molecules, Widom test-particle insertions, transition-matrix Monte Carlo (TMMC) and multi-box moves are outside the scope of this option.

Run the finite-state regression independently of MBX with:

```sh
python tests/mbx-tests/grand_block_balance.py
```

The test enumerates the auxiliary trials for insertion, deletion and reinsertion. For each pair of states, it compares the forward and reverse equilibrium probability fluxes under the reference distribution for the inner moves and under the full target distribution after the block correction. The MBX regression test uses the supplied Mg-MOF-74 input to compare three cache settings and a CBMC block calculation. The cache tests compare accepted moves and final coordinates. The block test checks the retained configuration after each block, the final energy drift and block lengths that differ from the number of attempts per cycle.

```sh
python tests/mbx-tests/verify_cbmc_acceleration.py /path/to/raspa3 /path/to/new/test-output
```

## Induction fraction in production

`TrackMBXInductionFraction` is a Boolean system option for single-box MBX Monte Carlo. Collection defaults to on when `MBXCBMCBlockLength` is positive and off for ordinary per-move runs. Set it to `true` in a per-move reference run to use the same estimator. A fixed-block run obtains induction from the retained endpoint. A per-move run requests the full energy terms at each reporting cycle and can reuse a matching state-energy cache entry.

The sampler observes the retained configuration after production cycles 0, `PrintEvery`, `2 × PrintEvery`, and so on. A rejected block contributes its starting state. A block still in progress contributes the last retained state. Each text report gives the instantaneous induction and total interaction energies in K per box (energy divided by the Boltzmann constant), the sample count and cumulative percentage. The percentage is `100 × sumInduction / sumInteractionEnergy`, using signed energies on those same frames. A zero denominator gives an undefined percentage; empty-box observations still count.

The final JSON record `output.MBXInductionFraction` contains `sumInduction [K]`, `sumInteractionEnergy [K]`, `percent`, `samples`, `sampleEveryCycles`, and the first and last sampled production cycles. A zero denominator is reported as JSON `null`. The paired observations in the text report can be grouped into contiguous blocks to estimate the uncertainty in the ratio. Binary checkpoints retain the collection setting and cumulative sums. Older checkpoints start with zero observations, so the first recorded cycle identifies the beginning of the available history.
