# MBX CBMC blocks for rigid-framework adsorption

This branch adds opt-in controls to the ordinary `MonteCarlo` driver. The reference input is the single-component rigid CO₂ / fixed Mg-MOF-74 adsorption case. The four move weights for the manuscript test are 1 for translation, 1 for rotation, 1 for CBMC reinsertion and 4 for CBMC swap. The native swap dispatch selects insertion or deletion with equal probability.

Set these keys inside the relevant `Systems` entry of `simulation.json`:

```json
{
  "MBXCacheFrameworkField": true,
  "MBXReuseStateEnergy": true,
  "MBXCBMCBlockLength": 20
}
```

The keys above are a fragment of the complete system entry and inherit its framework, temperature and pressure. Each explicitly specified value overrides the corresponding environment variable below. Setting `false` disables the selected cache and `0` disables block production even when the environment requests it. Omitted options fall back to the environment, then to the stock disabled defaults. At a binary restart, an explicitly supplied JSON value overrides the checkpoint, including false and zero. An omitted key restores its archived value if present. Upstream System archives through version 5 have no stored acceleration overrides and fall back to the process settings. Restore any environment-only settings on continuation.

| Environment variable | Effect |
| --- | --- |
| `RASPA_MBX_HOST_CACHE=1` | Reuse the reciprocal potential mesh of the fixed framework, then evaluate the periodic host potential and field at the guest's current sites. |
| `RASPA_MBX_OLD_CACHE=1` | Reuse previously evaluated matching MBX configurations. The surrogate and full potential have separate entries. |
| `RASPA_MBX_CBMC_BLOCK=m` | In production, perform exactly `m` native inner proposals at fixed volume and then one outer Metropolis decision. Use a positive integer; unset or zero selects the original per-move target. |
| `RASPA_MBX_STEPS_PER_CYCLE=S` | Override the production cycle budget with a fixed number of selections for matched comparisons. `S` and the block length `m` can be chosen independently. Leaving this unset retains the native RASPA cycle budget. |
| `RASPA_MBX_TRACE_BLOCKS=1` | Emit one `MBX_BLOCK` CSV line to standard output at each production block endpoint. Leave unset to suppress it. |

To select the inner radius for CBMC growth and retrace, set `"UseDualCutOff": true` and `"DualCutOff": 6.0` in `force_field.json` (example radius in Å). The log Rosenbluth weight includes the correction from the inner to the full cutoff once. The block endpoint separately restores the induction energy.

A 20-attempt example using the manuscript's force field and move probabilities:

```sh
RASPA_MBX_HOST_CACHE=1 RASPA_MBX_OLD_CACHE=1 \
RASPA_MBX_CBMC_BLOCK=20 RASPA_MBX_TRACE_BLOCKS=1 raspa3
```

The production block length counts global **elementary move selections**. Translation, rotation, CBMC reinsertion and CBMC swap each advance the clock once, including unsuccessful growth, rejected moves and selections with no eligible molecule. The individual trial poses inside a CBMC growth or retrace contribute to that one selection. The outer Metropolis decision consumes no additional selection.

For a one-component system, equilibration allocates `max(20,N)` selections per cycle. The upstream production driver then fixes the cycle budget at `max(20,rounded mean equilibration N)`, using the initial production population if there are no equilibration samples. This keeps the production sampling clock independent of fluctuations in the guest population. Cycle boundaries control progress, printing and checkpointing. For example, with `MBXCBMCBlockLength=7` and a 20-selection cycle, the first two decisions occur at selections 7 and 14. The cycle ends with six selections made in a pending block. Selection 21 completes that block. A run that stops after selection 20 exposes the retained configuration from selection 14 as its physical output. A binary checkpoint at that boundary stores the pending candidate and generator state. When binary restart output is enabled, the driver also saves any pending block at the last production cycle. A coordinate-only restart contains the retained physical configuration. On continuation from an intermediate binary checkpoint, the driver completes the pending block at its original length and applies any new length, including zero, to subsequent moves. The native driver retains the production-cycle limit from the checkpoint. By default, equilibration and initialization use their native per-move energy evaluations.

### Using the polarization block during equilibration

In the same `Systems` entry, set `"MBXBlockDuringEquilibration": true` and a positive `MBXCBMCBlockLength` to use corrected polarization blocks during both equilibration and production. For example, a length of 5 makes five surrogate proposals and one Metropolis correction. The site, host-mesh and whole-state energy caches can be enabled independently of this phase switch. A fresh run defaults to per-move equilibration. Binary continuation inherits the saved switch unless the new input supplies an explicit value.

Equilibration normally requests `max(20,N)` selections per cycle for one component. A block can span ordinary cycle boundaries. At a scheduled move-width adjustment or the end of equilibration, the driver finishes an open block at its original length before updating the proposals or entering production. This can add up to `m−1` selections at each such boundary. A cycle report or coordinate restart exposes the last corrected configuration. A binary checkpoint also saves any pending candidate and its progress. The second-half loading used to set the production cycle length comes from retained configurations.

Equilibration does not contribute to production property averages or waste-recycling samples. Production begins with a fresh block count and records its first sample after its first completed correction. Set `RASPA_MBX_TRACE_BLOCKS=1` to inspect the equilibration block endpoints and cycle counts separately. The number of attempted moves per second and the time needed to equilibrate uptake are different performance measures.

### Reusing the host field at unchanged guest sites

On the supported three-site CO₂ host-field path, add `"MBXReuseFrameworkSiteFields": true` alongside `"MBXCacheFrameworkField": true`. The site option defaults to `false` in a new run. It works with per-move and block polarization, including when whole-state energy reuse is off. Setting the site option to `false` selects direct evaluation of every guest site from the same host mesh. With the host-field path disabled or unavailable, MBX uses explicit framework charges.

For each field evaluation the adapter looks up each guest site's exact Cartesian coordinates in the previous set of probes. It computes the permanent host potential and three field components at new positions, then assembles the full arrays in the current MBX input order. Insertion, deletion and reordering can all reuse matching positions. The fixed host, cell and electrostatic settings determine these values, including after a trial is rejected. Guest–guest fields and the mutual polarization solve follow the selected energy mode. During a rotation about the central carbon, that carbon can reuse its previous field and oxygens at new positions receive fresh evaluations. The position comparison uses the exact coordinate bits, so roundoff can cause an extra field evaluation. Binary restarts save the option and rebuild the derived site values on demand. An explicit JSON boolean overrides the saved setting.

Set `RASPA_MBX_CACHE_STATS=1` to see `site_evaluations` (calls to the host-field sampler) and `site_hits` (values returned from the site cache). Evaluations satisfied by the whole-state energy cache skip the site loop.

## Acceptance rule

Write the target potential as `U(x) = U0(x) + E_ind(x)`. The surrogate retains permanent electrostatics, dispersion, guest many-body interactions and the same RASPA framework force field. Each inner step calls the original production move dispatcher with the surrogate target. CBMC thus retains its original growth, retrace and Rosenbluth weights, along with activity, volume and molecule-count factors. A state-independent random mixture of reversible kernels is reversible for the grand-canonical surrogate distribution. Running exactly `m` steps of that same mixture gives a reversible block proposal.

At candidate `y`, the full endpoint solve includes the mutual induction of all guest molecules. Given current state `x`, the outer log ratio is `-beta * (E_ind(y) - E_ind(x))`. This also holds when `N(y) != N(x)`: the same activity and indistinguishability weights appear in the target and the surrogate. Using a block length chosen from the *starting* loading can change the probability of the reverse path. The driver fixes the length before the first proposal in each block. A user-specified change on restart takes effect at the next block.

At the beginning of each block the current exact MBX energy is available from the last retained endpoint (or initial energy calculation). One surrogate current-state evaluation supplies its induction residual by subtraction. Each candidate receives a complete endpoint evaluation. The driver checks that the running surrogate MBX energy plus the endpoint induced term agrees with the complete MBX value to the configured numerical check. It stores the complete MBX energy on acceptance and restores the saved physical state on rejection. This includes molecule layout and counts, pseudoatom/tail bookkeeping, electric fields, Ewald arrays and running energies. Host interpolation tables depend only on the static host and cell. MBX memoization is keyed by configuration and energy mode.

## Sampling and diagnostics

During block sampling, thermodynamic averages accumulate completed, corrected endpoints, including the retained starting configuration after an outer rejection. Progress reports can repeat a retained state while the next proposal is in flight. The counts and CPU times in the native move table describe inner proposals. For example, an internally accepted insertion can belong to a rejected block and produce no lasting change of loading. When `PrintEnergyTerms` is enabled, accepted energy records in block production are labeled `cbmc_induction_block`. Inner states are excluded from that stream. Loading uses one sample per completed block. Observables with their own sampling interval use the completed-block index. A pressure or energy diagnostic may request the exact energy of an already corrected state. The number of outer decisions counts corrections, and MBX cache statistics count evaluations and hits.

### Waste-recycled block estimates

Set `"MBXBlockWasteRecycling": true` in the single `Systems` entry together with a positive `MBXCBMCBlockLength`. The default is `false`. At each completed production block the additional estimator assigns weights `1 − α` and `α` to the exact starting and candidate states, respectively. For a block proposing 3 → 4 molecules with outer acceptance probability 0.25, its loading observation is 3.25 molecules even when the proposal is rejected. The energy observation uses the same weights on both **full potential energies**, including induction and the retained classical contributions.

The native sampler still uses its outer Metropolis draw and reports the usual retained-state observables. The extra arithmetic uses the energies already computed for that draw. Autocorrelation and the observable determine whether the alternative mean improves statistical precision.

In `output/output_*.json`, `output.MBXBlockWasteRecycling` gives the enabled flag, the number of completed blocks sampled while enabled, and means in molecules per simulation box and potential energy in both RASPA internal units and K. With zero observations the means are null. A binary checkpoint stores these means, the sample count and the switch. On a restart an explicit switch changes collection from the next completed block, and an omitted switch resumes the saved setting. When block tracing is enabled, each WR observation also emits `MBX_BLOCK_WR,block_index,N_start,N_candidate,U_start,U_candidate,alpha`, with both energies in RASPA internal units.

The `MBX_BLOCK` fields following the marker are:

```text
block_index,inner_attempts,N_start,N_candidate,N_retained,inner_accepted_insertions,
inner_accepted_deletions,Eind_start,Eind_candidate,log_outer_ratio,uniform,
outer_accepted,position_hash_start,position_hash_candidate,position_hash_retained,U_retained
```

The first field after `MBX_BLOCK` is the zero-based block index. With tracing enabled, each production cycle also emits `MBX_BLOCK_CLOCK` followed by the zero-based cycle index, selections this cycle, cumulative selections, blocks completed this cycle, cumulative completed blocks and attempts in the in-flight block. For a single fixed length throughout production, `cumulative selections = m × completed blocks + pending attempts`. The `output.MBXBlockClock` object in the result JSON records this final accounting.

All energies in this diagnostic use native RASPA internal energy units, including `U_retained`. Multiply by `Units::EnergyToKCalPerMol` for kcal/mol or by the energy-to-kelvin factor for `U/kB`. Position hashes cover guest coordinates in storage order. Rejected records should reproduce the starting hash and `N`; accepted records should reproduce the candidate hash and `N`. Absolute restart energies provide a separate comparison. Use autocorrelation-aware errors for uptake and the joint energy/population moments when comparing sampling rates.

The ordinary MC driver checks the supported one-box fixed-framework, single rigid guest and move-family restrictions for block production. Variable volume, fractional molecules, Widom moves, TMMC and multi-box moves are outside this driver feature. Other executable drivers do not consume the block controls.

Run the finite-state regression independently of MBX with:

```sh
python tests/mbx-tests/grand_block_balance.py
```

It enumerates auxiliary trials for insertion, deletion and reinsertion and checks pair fluxes of both the surrogate move mix and the exactly corrected endpoint chains. The native regression runs the bundled Mg-MOF-74 input with the three cache choices and a CBMC block. It compares the exact variants' accepted moves and final coordinates, checks each block's retained state and final energy drift, and exercises independent cycle and block lengths.

```sh
python tests/mbx-tests/verify_cbmc_acceleration.py /path/to/raspa3 /path/to/new/test-output
```

## Induction fraction in production

`TrackMBXInductionFraction` is a Boolean system option for single-box MBX Monte Carlo. Collection defaults to on when `MBXCBMCBlockLength` is positive and off for ordinary per-move runs. Set it to `true` in a per-move reference run to use the same estimator. A fixed-block run obtains induction from the retained endpoint. A per-move run requests the full energy terms at each reporting cycle and can reuse a matching state-energy cache entry.

The sampler observes the retained configuration after production cycles 0, `PrintEvery`, `2 × PrintEvery`, and so on. A rejected block contributes its starting state. A block still in progress contributes the last retained state. Each text report gives the instantaneous induction and total interaction energies in K per box (energy divided by the Boltzmann constant), the sample count and cumulative percentage. The percentage is `100 × sumInduction / sumInteractionEnergy`, using signed energies on those same frames. A zero denominator gives an undefined percentage; empty-box observations still count.

The final JSON record `output.MBXInductionFraction` contains `sumInduction [K]`, `sumInteractionEnergy [K]`, `percent`, `samples`, `sampleEveryCycles`, and the first and last sampled production cycles. A zero denominator is reported as JSON `null`. The paired observations in the text report can be grouped into contiguous blocks to estimate the uncertainty in the ratio. Binary checkpoints retain the collection setting and cumulative sums. Older checkpoints start with zero observations, so the first recorded cycle identifies the beginning of the available history.
