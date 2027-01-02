# Parallel transition-matrix Monte Carlo
\page driver_parallel_tmmc Parallel transition-matrix Monte Carlo

`"SimulationType" : "ParallelTMMC"`

This driver computes the macrostate distribution \f$\Pi(N)\f$ of
[transition-matrix Monte Carlo](\ref driver_transition_matrix) with many
walkers, each confined to its own *window* of molecule numbers.
The theory of the collection matrix, the bias and the reweighting is that of
the serial method and is not repeated here; this page explains the windows
and what is done with the result.

## Why windows

A flat-histogram walk over a range of \f$\Delta N\f$ macrostates is a random
walk in \f$N\f$. The time to cross the range once grows as
\f$\Delta N^2\f$, and the estimate of \f$\Pi\f$ needs many crossings. Dividing
the range into \f$W\f$ windows of width \f$\Delta N/W\f$ reduces the crossing
time of each walker by \f$W^2\f$, and the walkers can run concurrently. Even
on one processor the total work to cross all windows is a factor \f$W\f$
smaller.

The second gain is in the start-up. Each walker only has to flatten its own
window, which is a much smaller free-energy range than the whole.

## Stitching without overlap fitting

In histogram methods the windows are joined by matching the histograms in
their overlap, which adds an error per junction. Here that is not needed. A
walker records the unbiased acceptance probability of every attempted
insertion and deletion, *also of those that are rejected because they would
leave the window*. Neighbouring windows share a range of molecule counts.
For each temperature, the driver adds the production collection matrices
row by row.

\f[
C(N \to M) = \sum_{w} C_w(N \to M) .
\f]

The distribution over the full range then follows from the one recursion

\f[
\ln\Pi(N+1) = \ln\Pi(N) + \ln P(N \to N+1) - \ln P(N+1 \to N) .
\f]

## Checking window overlap

Before pooling, the driver compares the two independent estimates of
\f$\ln\Pi(N+1)-\ln\Pi(N)\f$ for every transition shared by neighbouring
windows at the same temperature. Each window must have nonzero transition
probability in both directions. For fractional molecules, this must hold for
every link from \f$(N,0)\f$ to \f$(N+1,0)\f$.

The combined text output gives the number of comparable increments and the
largest absolute difference, including its molecule count and both estimates.
The output also counts the differences above 0.5 natural log units. This
threshold is a practical check without a statistical significance level. Two
correct windows often exceed it near full loading, where the molecules hardly
rearrange, and this has almost no effect on the isotherm. The table therefore
gives no warning. The report on the support of \f$\ln\Pi\f$ warns if these
differences can change the loading by more than the accepted amount, and
otherwise gives their effect.
Missing measurements trigger a separate warning. The JSON array
`output.tmmc.windowOverlap` lists both estimates for each shared increment,
with `null` for missing values. The check leaves the pooled estimate unchanged.

## Choosing windows and walkers

Here is a set of top-level options for one temperature and 16 threads.
Supply the usual `Systems` and `Components` arrays and choose a reweighting
pressure range that covers the isotherm of interest.

```json
{
  "SimulationType": "ParallelTMMC",
  "NumberOfThreads": 16,
  "TMMCNumberOfWalkers": 32,
  "TMMCAdaptiveWalkers": true,
  "NumberOfWindows": "auto",
  "TMMCMinimumWalkersPerWindow": 2,
  "NumberOfEquilibrationCycles": "auto",
  "NumberOfProductionCycles": "auto",
  "NumberOfBlocks": 5,
  "TMMCTargetRelativeLoadingError": 0.01,
  "TMMCMaximumProductionCycles": 1000000,
  "ParallelTemperingSwapEvery": 500
}
```

A numeric `NumberOfWindows` requests that many overlapping windows per
temperature. Each has `TMMCMinimumWalkersPerWindow` walkers (default 1)
with separate random streams, weights and collection matrices. Each walker
starts at its lower bound and attempts as many moves per cycle as the global
maximum molecule count. Set `NumberOfThreads` to cap the number of walkers
that advance concurrently. Numeric windows without an explicit thread count
retain one worker thread per walker.

ParallelTMMC derives each walker's seed from both `RandomSeed` and the
walker index using `std::seed_seq`. Consecutive run seeds no longer shift
the same list of walker seeds by one position. A production helper's seed
also includes the cycle when it starts in that slot. Changing the thread
count leaves primary seeds unchanged for a fixed walker layout.

The Henry coefficient and the filling scouts of an automatic BET run also
derive their random streams from `RandomSeed`. Runs with different seeds
therefore start from different estimates of the range, the pressures and
the bias. Earlier releases used fixed seeds for these.

The per-walker output records the seed actually used. Fresh runs with the
same input seed follow different trajectories from releases that added
the walker index to the seed. Binary restarts preserve the saved random
streams, including any overlap between older runs. Use fresh runs for
independent replicates.

With `"NumberOfWindows": "auto"`, `TMMCNumberOfWalkers` sets the total
walker budget across all temperatures. It must be divisible by the number of
temperatures times `TMMCMinimumWalkersPerWindow`. If omitted, the driver uses
`NumberOfThreads`, rounding down to whole groups. The macrostate span limits
the number of groups per temperature to the number of increments. With a
fixed equilibration length, the driver places more boundaries at high loading
and keeps those bounds.

To let the driver add logical walkers for wide loading ranges, set both
`NumberOfWindows` and `TMMCNumberOfWalkers` to `"auto"`. For example,
the following settings allow extra windows on a pool of 16 CPU threads.

```json
{
  "NumberOfWindows": "auto",
  "NumberOfThreads": 16,
  "TMMCNumberOfWalkers": "auto",
  "NumberOfLambdaBins": "auto",
  "TMMCOptimizeLambda": true
}
```

The driver sizes the pool after the filling scouts. It estimates the
dense window width as half the mean width plus two overlapping increments.
The target is 18 integer increments for CBMC. For CFCMC it is about
50 chain links with adaptive HybridTM and 60 otherwise, with at least
one new molecule increment per window. It adds
whole groups up to a total of 64 walkers across temperatures, subject to
the ceiling floor and overlap requirements. A larger initial thread-based
allocation is retained. The final widths depend on the measured mobility.
`initialization.automaticWalkerSizing` reports the calculation. An explicit
integer walker count disables this automatic expansion.

The first example queues 32 primary walkers on 16 threads for a sufficiently wide
range. The JSON `initialization.logicalWalkers` and `initialization.workerThreads`
give the actual counts. Each walker stores its own configuration and statistics.
Increasing the walker count can increase memory use and wall time at a fixed
thread count. Budget for the extra work when comparing runs.

### Dense initial configurations

If CBMC placement stalls, the driver tries short fixed-loading relaxation
runs after 64, 256, 1,024 and 4,096 failures for a molecule. Each run uses
configured translations, rotations for multi-site molecules and CBMC
reinsertions for 20 to 500 attempts, depending on population. The original
5,000-attempt placement limit still applies.
`initialization.packingRelaxation` lists the affected walkers.
Placement and relaxation do not contribute to equilibration statistics.

### Hybrid transition-matrix bias

ParallelTMMC defaults to HybridTM when windows and equilibration are
both automatic. A fixed window count, a fixed equilibration length or
`"TMMCSharedBias": false` selects Wang–Landau when the method is omitted.
To compare the two methods, set `"TMMCBiasMethod": "WangLandau"` and
keep the pressure grid and reservoir model unchanged.

```json
{
  "NumberOfWindows": "auto",
  "NumberOfEquilibrationCycles": "auto",
  "TMMCBiasMethod": "HybridTM",
  "TMMCEquilibrationWindowDrift": 1.0,
  "TMMCEquilibrationLinkDrift": 1.0,
  "TMMCEquilibrationBiasChange": 0.5,
  "TMMCSharedBias": true,
  "TMMCNumberOfWalkers": 16,
  "ParallelTemperingSwapEvery": 500
}
```

The C++ constructor uses the same defaults. Set both
`ParallelTMMCParameters::automaticWindows` and `automaticEquilibration`
to `true` and leave `hybridTM` and `sharedBias` unset to select HybridTM.
These two overrides are `std::optional<bool>`. Set `hybridTM = false`
to select Wang–Landau and optionally `sharedBias = true` to pool its
transition counts. The constructed driver's `hybridTM` and `sharedBias`
fields hold the resolved booleans.

HybridTM implies shared bias. Its stages apply to integer CBMC and to the
entire fractional chain. Initialization counts are discarded in both methods.

1. With an automatic single-temperature BET plan and filling scout, the
   driver inverts a fitted isotherm at half-integer occupancies. With
   adaptive ceiling scouts it reuses the Henry-knee and high-pressure
   observations and adds a probe at their geometric mean, limited to
   5,000 cycles. An unconverged probe receives 25% weight and the
   Henry–Langmuir prediction supplies the rest. The fit skips out-of-range
   and non-increasing loadings. These adjusted observations affect only the
   initial bias. The ceiling uses the original scout measurements.
   `initialization.seedProbes` and `seedModel` describe the fit.
   Each initial log bias increment is the log fugacity ratio
   to the reference, clipped to ±16 and distributed evenly over the λ links.
   `initialization.seedLogBiasIncrements` records this starting guess.
   Runs without those data can start from zero.
2. During exploration, each tracked swap attempt, including a rejection,
   lowers the bias of the occupied segment. Reliable links join states
   into a segment. All `L` states in that segment receive the same penalty,
   preserving the measured slopes. For a window of `S` states and `t`
   exploration attempts, the penalty per state is `64S / ((64S + t) L)`,
   clamped to `[0.1 / M, 2 / M]`. Here `M` is the number of MC steps per
   pooling interval, using the current cycle length. This keeps a small
   late push while limiting exploration to two log units per state per
   interval, even if every step visits the same isolated state. At either
   open edge, the segment penalty is reduced or skipped if it would lower
   the segment more than 16 log units below the adjacent state. This limit
   applies across pooling intervals. Exploration stops once all states are
   connected or refinement begins.
   Multi-trial CBMC counts toward the clock. In a mixed run a direct
   CBMC draw outside the decoupled bin leaves the clock unchanged.
3. At each pooling barrier the driver sets a reliable link's bias increment
   to the negative pooled log probability increment. Both denominators must
   reach 64. For each direction let `S` be the sum of acceptance probabilities,
   `Q` the sum of their squares and `M` the largest contribution. The
   directional support is the smaller of the Kish effective sample size
   `S²/Q` and `4S/M`. A reliable link needs support of at least 16 in
   both directions. Thus no observation may contribute more than a quarter
   of either sum. This measures weight concentration and makes no correction
   for time correlation. A support between two and 16 uses the damped update
   below with the weaker support as `m`. The increment itself always uses
   the original sums. The interval is
   bounded by `TMMCUpdateEvery`, rounded up to cycles at the initial ceiling.
   During exploration the driver can predict up to four unsampled levels
   at each edge of a gap. It uses the median of three reliable slopes from
   the nearest six levels, separately for each λ phase, including the hop
   that changes molecule count. It clips predictions to ±16 and limits
   each update to 0.5 log units per level across all phases. Reopened
   recovery links, refinement and fixed-bias tests skip this prediction.
4. A final window with reliable links keeps its bias and drops its
   exploration counts. Its new bias uses only overlapping walkers in
   refinement, in a frozen test or already qualified. The exploratory
   walkers can still use the full pool. Local fugacity refinement can
   start earlier under the coverage conditions described below.
5. The driver compares disjoint batches of refinement counts before
   freezing a bias. The minimum interval between checks is
   `RescaleWangLandauEvery`, capped at 5,000 cycles or one sixteenth of the
   equilibration budget for short runs. Each batch needs fresh positive
   transition weights in both directions and both denominators at least
   64 on every link. A slow link extends the batch. The largest single
   contribution can grow between batches as long as cumulative support
   remains sufficient. At the first pooling barrier that sees a change
   of contributors, the driver takes a new baseline. It compares adjacent
   batches using each direction's own trial count, so a late observation
   can complete a batch without discarding the previous one.
   If A and B disagree, the driver compares B with C, discarding A from
   the stability check. After two consecutive disagreements, it combines
   B and C and increases the minimum duration of the next batch by
   the duration of C, up to 40,000 cycles. At the cap it keeps sliding,
   comparing C with D after another disagreement. The driver records
   `lastCheck.extensionSkippedAtBatchCap` when the cap prevents growth
   or `lastCheck.extensionSkippedAtLimit` when a longer wait would leave
   no time for another comparison. Getting enough fresh samples can still
   take longer than 40,000 cycles.
   Bias updates use all refinement observations. To assess drift, the
   driver sums the changes in log probability increments along the chain
   starting from zero. The range of these partial sums must stay within
   `TMMCEquilibrationWindowDrift` (default 1.0). This range bounds every
   individual step, including each lambda hop. Omit
   `TMMCEquilibrationLinkDrift` to use the same limit, or set a smaller
   value for a stricter per-link check. If the range of the latest log
   bias correction exceeds `TMMCEquilibrationBiasChange` (default 0.5),
   the driver postpones the crossing test without increasing batch length.

   A second route to the crossing test checks the cumulative bias at the
   original qualification interval even if the disjoint batches grow.
   For each state, subtract the last saved bias from the current bias.
   The maximum difference minus the minimum difference cancels any constant
   shift. This range must stay at or below 0.25 for two consecutive intervals.
   Smaller configured window or bias limits also apply. Every interval needs
   fresh positive weights and at least 64 trials in each direction on every
   link, full cumulative support and an acceptable current bias correction.
   Once a disjoint batch is available, the driver also compares it with
   the current batch, even while the latter is growing. A change larger
   than twice `TMMCEquilibrationLinkDrift` on any one link breaks the
   sequence of stable intervals. This catches a noisy lambda hop even
   when earlier samples dominate the cumulative bias.
   Setting a stricter link limit than the window limit requires disjoint
   batch agreement. Changes in contributors, window bounds or reference
   weights and crossing failures restart the stability check.

   A rearrangement of the molecules that is slower than the longest batch
   keeps the batches apart, however long the refinement lasts. After 40,000
   cycles of refinement the driver therefore starts the test once every link
   has full cumulative support and the bias has settled: its range of change
   since the last snapshot is within the limit of the second route. Freezing
   such a bias changes little, whereas crossings count only under a frozen
   bias. `refinement.lastCheck.result` is then `settledBias`.

   If the walkers no longer reach some link, the snapshot is not renewed by
   new counts on every link. The driver then judges the bias once every 40,000
   cycles of refinement. It starts the test if the bias has settled since the
   snapshot, and otherwise takes a new snapshot
   (`refinement.cumulativeBias.snapshotRenewed`).
6. Every final window needs four end-to-end crossings by one walker
   under one frozen bias. The first integer test starts with 10,000
   cycles and retries start with 40,000. For fractional windows the
   first test gets 10,000 cycles per 32 chain links, rounded up and
   bounded between 20,000 and 40,000 cycles. Each molecule adds one link
   per lambda bin. Each of the first two failures adds 10,000 cycles to
   subsequent tests, or 20,000 for fractional windows entirely in the
   upper fifth of the loading range. Retry budgets start at most at
   60,000 cycles. After a crossing timeout has moved the bounds of a
   window, its first test gets at least 40,000 cycles, because crossings
   are known to be slow there.

   Just before the first dense fractional test times out without a crossing,
   the driver compares the frozen slopes with pooled refinement estimates at
   a synchronization barrier. Every link needs reliable bidirectional
   support. If both the largest link residual and the cumulative residual
   range meet the configured drift tolerances, the same test can continue
   to 80,000 cycles. Retries need a crossing to earn an extension.

   A crossing of a dense window can take longer than a whole test. The driver
   therefore counts the steps of all walkers of a test across every link. If
   each link was passed in both directions at least as often as the number of
   crossings that a test needs, the window is slow but not blocked. Under the
   same conditions for support and residuals, such a test of any window,
   including a retry, continues to 120,000 cycles and then in steps of
   120,000 cycles. Beyond 240,000 cycles it needs at least one crossing for
   every 240,000 cycles. These extensions have the reason `everyLinkPassed`.

   Each of the first three crossings earns another
   20,000 cycles, up to a total of 120,000 cycles. The test ends
   as soon as the walker passes. Extensions keep
   the bias, last endpoint, crossings and visit histogram intact and
   never extend the overall equilibration limit.

   A partial timeout, or one after steps in both directions on every link,
   keeps the refined transition counts and local references. The first new baseline reports `partialCrossingTimeout`
   in `refinement.lastCheck.result`. The next test requires fresh stability
   checks and starts with zero crossings. If a test ends without any
   crossings, some link was not passed in both directions and time remains for recovery, the driver reopens the link
   with the largest adjacent log visit difference (one added to each count).
   When the primary walker crosses that link or attempts it in both
   directions, the next shared update with a bidirectional estimate
   restores its measured slope even if another link still lacks support.
   The driver caps the exploration clock at
   `256S`. The same per-interval limit applies during recovery. Before
   clearing the exploration counts at handoff, the driver restores any
   link still open from the measured forward and reverse rates.
   Fresh refinement samples must still pass the usual stability checks.
   `biasRecoveries.reopenedLink` gives the zero-based local chain link.
   `biasRecoveries.restoredCycle` records early restoration during exploration.
   `windowTravel[].crossingTestExtensions` records each deadline change,
   including the number of crossings and the old and new cycle budgets.

   Such a blocked test and a change of the window bounds both restart
   the refinement of a window. On a link with a rare transition its counts can
   take hundreds of thousands of cycles to collect again. The driver therefore
   keeps them per link at a reduced weight: in each direction at most half of
   the support that a link needs. The next refinement of any window with that
   link continues at the same local reference and adds the retained counts to
   the bias and to the support. A window still needs new counts on every link,
   because the retained ones never suffice alone. The batches that measure
   drift contain new counts only. Retained counts at another reference than
   that of the live counts are not used. While at least four units of retained
   support confirm a reference, only a link with reliable new counts can change
   it. The driver drops retained counts once reliable new
   counts of a link contradict them by more than the link drift tolerance and
   twice their combined standard error, and after a change of the λ grid.
   `refinement.retainedLinks` gives the number of links of the window that use
   them. They are part of the restart file until the equilibration converges.

   The counts of helpers and overlapping windows can make the pooled bias
   ready before the primary walker has explored its window. The test therefore
   waits until that walker has visited both the lowest and the highest
   macrostate of its window since refinement started, and until the slopes
   from the counts of the window, with those of its helpers, agree with the
   pool. The limit on the cumulative difference across the window is twice
   the window drift tolerance. A larger difference means that the window is
   sampled in another packing than the neighbouring windows that supplied most
   of the counts. Refinement, helpers and exchanges continue during the wait,
   which lasts at most as long as the test that it delays. A window that
   cannot be crossed thus still fails and can be rebalanced. The driver skips
   the wait when less than two test budgets remain.
   `refinement.travelWait` reports the start and maximum length of the wait,
   the visits to both ends, and the difference in slope with its limit.

`windowTravel` reports the phase, exploration attempts and held samples.
The three limits are positive finite numbers in natural log units.
`initialization.refinementTolerances` reports their effective values.
The crossing requirement and production error checks remain independent.
To reproduce the earlier drift thresholds, set the link limit to 0.1 and
the window and bias limits to 0.5. The batch cap still applies.

After equilibration, inspect `output.tmmc.windowTravel[i].refinement` in
`output/output.parallel_tmmc.json`, including when the cycle limit is hit.

- `lastCheck.result` distinguishes a changed pool, a first batch, low
  cumulative support, insufficient fresh samples, drift of an increment
  or the window, a large bias correction and a stable comparison.
  For a sampling shortfall, `lastCheck` includes the first failing link,
  directional weights, trial totals and cumulative support.
- `cumulativeBias` records the snapshot drift, limit, fresh coverage,
  largest change between batches on any link (`maxBatchLinkChange`) and
  number of consecutive stable intervals. A `lastCheck.result` of
  `stationaryBias` means this route allowed a crossing test.
- `lastComparison` gives the largest absolute increment change and its
  link, the cumulative drift across the window and the bias correction.
  Link indices start at zero at the lower end of the window. For integer
  CBMC, link `j` connects `Nmin + j` to `Nmin + j + 1`. For a fractional
  chain the link index counts individual steps along the lambda grid.
- `nextBatchEarliestCycle` gives the earliest cycle the current minimum
  duration permits. The next comparison also needs a pooling barrier
  and sufficient fresh observations.

The Wang–Landau target has no role in HybridTM qualification.

### Recovering missing coverage in HybridTM

For links with effective support below 16, HybridTM bounds the provisional
slope target to ±16 log units and limits each update to one log unit.
A reopened crossing-test link receives the bounded target in one step
when it closes. On entering refinement the driver also clamps each weak
link's actual bias increment to ±16, even if its support is below two
and it received no update. Reliable links retain their measured slopes.

After subdivision, a walker can raise the bias of an undersampled
endpoint during exploration and before the first batch of global or
local refinement. This also applies when an overlapping walker leaves
the refinement pool. The driver waits
one initial crossing-test duration without new progress. It sums up to
64 trials in each direction and up to 16 whole units of bidirectional
support per link. Only a new maximum restarts the wait. Extra samples
on a fully supported link cannot postpone recovery.

One endpoint must have fewer than 64 trials and the other at least 64.
If the trial counts, each increased by one, differ by more than a
factor of four, the driver applies half the log ratio, capped at one
log unit per link. These corrections are separated by at least one
qualification interval. `exploration.lastCoverageCorrection` and
`refinement.lastCoverageCorrection` report the most recent correction
in each phase, including the link and trial counts.

During refinement a link with fewer than 64 cumulative trial units on
one side can bypass the window-wide wait at a stability check. Since the
preceding snapshot, that side must have received zero new trials and the
other side at least 1,000 new directional trial units. Against an adverse
bias slope this correction can reach four log units. The usual support
and stability requirements still apply.

The same correction applies to a link with trials on both sides whose
effective support is below two, once the refinement has waited for
longer than its longest batch of 40,000 cycles. Below two units the
counts no longer update the slope of the link, so a slope that keeps
the walkers on one side would stay for the rest of the run. The side
is taken from the trials since the preceding snapshot, not from the
cumulative ones. As soon as the walkers cross the link again, or its
support reaches two units, the correction stops.

Restart format 2 preserves the bias, stability counter, refinement
tolerances, directional counts and second moments, seed probes, local
reference adjustments, coverage history, batch comparisons and pinned
helpers. RASPA 3.1.0 checkpoints use format 1 and resume with fixed
windows and run lengths. Checkpoints from intermediate development
builds are unsupported.

### Local fugacity during HybridTM refinement

Use the following settings when one direction on a link is difficult
to estimate at the reference pressure. Local refinement defaults to
`false`. It supports integer CBMC (including multi-trial) and CFCMC or
CB/CFCMC chains with at least two lambda bins. A mixed run with direct
CBMC swaps refines only the fractional chain.

```json
{
  "NumberOfWindows": "auto",
  "NumberOfEquilibrationCycles": "auto",
  "TMMCBiasMethod": "HybridTM",
  "TMMCLocalFugacityRefinement": true
}
```

When a few rare proposals dominate the global estimate, a final window
can start local refinement after one qualification interval. Each row
of its own matrix must have at least 64 trials. Each pooled link needs
positive weights and denominators of at least 64 in both directions.
The driver discards exploration counts at handoff. Fresh local counts
must meet the full support and refinement stability criteria before the
fixed-bias crossing test.

The first final window to enter refinement sets one ratio per interior
link at that temperature. It uses the negative pooled log probability
increment for reliable links and the current bias increment for weaker
links. The weaker links use a provisional limit of ±16 log units.
The limit on reliable log ratios is ±60 before exponentiation. Walkers
joining later inherit the same ratio on shared links. For every link that
starts without reliable counts, `weakLinksAtRefinementStart` in the JSON
of the walker records its support, its estimate, its bias increment and the
logarithm of its first ratio.

An inaccurate provisional reference can keep the effective support
below 16 despite many trials. Before the first batch, the driver can
recenter a weak link once per refinement phase when all of the following hold.

- Every link in the window has positive weights and at least 64 trials
  in both directions.
- The weak link has at least 1,024 trials in each direction and its
  estimated log reference differs from the current value by more than 2.
- No overlapping window has locked the reference or already made this
  provisional correction on the link.

The affected windows reset their local counts and record
`refinement.weakLinkAdjustmentCycle`. They still need the full support,
batch comparison and crossing checks. The usual adjustment remains available.

On an integer chain a reference moves only on a measurement: the link needs
an effective support of at least 4, for this correction and for the
emergency repair below. This is the least support that moves a stalled
reference as well. A thousand trials on a link of a dense window hold one
accepted insertion or none, and the estimate of one event is many log units
off. For CBMC of argon in FAU the three links at the top of the range
started a refinement at 2.8, 2.7 and 1.0 log units, near their balance, and
were sent to 11, 16 and 16 within 1,400 cycles, each time by a single
event. It took 60,000 cycles and three more changes to get them back, and
every change in an integer window discards the local counts of all its
links.

A log-reference discrepancy exceeding eight can trigger an emergency
repair before all links are covered. The affected link needs both
directions sampled and either reliable support or at least 1,024 trial
units per direction. A saved comparison batch, a frozen test or a passed
test in any owner vetoes the change. Fractional chains reset the affected directions
and their trial baselines. Integer CBMC resets the local matrix because
the two directions share row totals. Global counts are preserved.
The diagnostic is `refinement.emergencyReferenceCycle`.

The support of a link can fall below 16 again after its first batches,
when a few large contributions arrive in the rare direction of a poor
reference. A saved batch or a window that has passed would then lock that
reference, and the refinement would wait for support until the end of the
run. The driver therefore moves the reference of such a stalled link in
spite of these locks when all of the following hold.

- The refinement has waited for 40,000 cycles since it started and since
  its last batch.
- The link has at least 1,024 trials in both directions. At the rate so
  far, another 40,000 cycles would not give it full support.
- The balanced log reference differs from the current value by more than
  2. It comes from the local or the global counts, whichever has the
  larger support, which must be at least 4.
- No window with this link is in a fixed-bias test. The driver waits
  until such a test ends.

All windows with the link adopt the new reference and collect local
counts again: an integer window on all its links, a fractional window on
this link only. An integer window keeps a reduced record of the counts on
its other links at every change of a reference, as after a test that
failed. A window that has passed keeps its bias and stays passed. The output
reports the old and new reference, and `refinement.stalledReferenceCycle`
gives the cycle.

Once every link in a window meets the cumulative support requirements,
the driver checks how far the provisional references are from balance.
Before saving the first batch, it can adjust references whose estimated
log ratio differs from the current log ratio by more than 1. This is a
one-time adjustment for a window with reliable measurements on every
link. All windows sharing an adjusted link adopt the same ratio and
start fresh local counts. They retain the learned bias and global counts.
On a fractional chain the driver also saves the current directional
trial counts. Only subsequent trials enter the new local averages.

This adjustment discards the local counts of the window. Balanced
references make the batches that follow faster by the factor that a
reference was off, which does not pay for counts that took longer to
collect than the longest of these batches. In a dense window they also do
not come back at the rate at which they came: for CBMC of argon in FAU the
last step of the range had its support after 236,000 cycles, a reference
moved by 1.03 log units, and the step collected 2 of the 16 units in the
327,000 cycles that were left. A window that needed more than 40,000 cycles
for its support therefore keeps its references, also against a neighbour,
and goes on to its tests. An emergency repair remains possible.
`refinement.referencesKeptCycle` records the last such decision.

`referenceChanges` in the JSON of the walker lists every change of a local
reference: the cycle, the lower loading of the link, the logarithm of the
old and the new ratio, the support of the link in the counts of the
refinement, and whether the change was an emergency repair or that of a
stalled link.

A window joining at the same barrier or still missing reliable
measurements can inherit a shared ratio and later adjust its own
interior links. A window that has already made its own adjustment,
saved a batch or frozen its bias prevents changes to its links, except
to a stalled one.

`refinement.inheritedReferenceCycle` records the most recent inherited
adjustment while the window was still collecting evidence.
`refinement.localReferenceAdjustmentCycle` records the window's own
adjustment. The per-walker `localRefinementRatios` array lists the
resulting ratios starting at the lower end of that window. For a
fractional window these follow the flattened chain in increasing
order of N and then lambda bin.

For each link the driver uses the rescaling described below under
“Comparing local and global fugacity estimates”. It tracks the largest
local contribution in each direction and converts measured slopes back
to the global reference before updating the bias or comparing batches.
Only refining, testing and passed windows contribute to this pool.

Subdivision continues to use global counts, and so do exploration and the
ceiling decisions of a fractional chain. A failed test that restarts
exploration clears local statistics.

With integer CBMC the exploring windows and their helpers count their trials
at a local fugacity as well. At \f$P_0\f$ the first molecules in narrow pores
are favourable by up to twenty log units. Their deletions are then accepted
less than once in a hundred thousand trials, and the few that carry the weight
are missed: the counts make the step too favourable, or do not measure it. The
local counts replace the global ones for a link with fewer than 16 expected
deletions, if their acceptances in the two directions are more equal. They only
steer the bias. A window still starts its refinement with fresh counts.
The ceiling decisions use the refined counts for such links in the same way.
The reference pressure for actual moves stays fixed, but bias updates can
change subsequent trajectories. Production always starts with fresh counts.
`TMMCLocalFugacity` independently selects the local production estimator.
Its local ratios are estimated again at the end of equilibration.

### Sharing the bias during equilibration

Set `TMMCSharedBias` to `true` to learn from every walker covering the
same transition at the same temperature. HybridTM enables sharing
automatically. Wang–Landau defaults to independent biases.
For example, use these settings in a single-temperature `ParallelTMMC` input.

```json
{
  "NumberOfWindows": "auto",
  "NumberOfEquilibrationCycles": "auto",
  "TMMCSharedBias": true,
  "TMMCNumberOfWalkers": 16,
  "NumberOfThreads": 16,
  "RescaleWangLandauEvery": 5000,
  "ParallelTemperingSwapEvery": 500
}
```

Both `"auto"` settings above are required. On a sufficiently wide range,
the 16 walkers start in four windows with four walkers each. They split
recursively into 16 overlapping windows with one walker each.
`TMMCMinimumWalkersPerWindow` still affects how the initial walker budget
is calculated. For a range of \f$L=N_{\max}-N_{\min}\f$ increments,
the driver allows up to \f$\max(1,L-2)\f$ final windows per temperature
to leave room for the overlap.

At each pooling barrier the driver sums the two directional transition
weights and their respective denominators before taking the log ratio.
Each contributing window must contain both ends of the link. Integer CBMC
uses complete source rows, including rejected growth attempts. Fractional
sampling uses twice the number of attempts in each direction along the
full \f$(N,\lambda)\f$ chain. Any additional direct CBMC swaps stay separate.
For short runs the rescaling interval is at most one sixteenth of the
equilibration budget, rounded down to at least one cycle.

For the Wang–Landau method and a log probability increment \f$d\f$, the target bias increment is
\f$-d\f$. The driver keeps the local Wang–Landau increment if either
denominator is below 64 or the smaller summed transition weight \f$m\f$
is below 2. Otherwise it moves a fraction \f$m/[2(m+16)]\f$ toward
the target. A common scale factor limits the change in any log bias ratio
within the window to 2 per update. Each walker retains its own counts.

HybridTM can split a parent as soon as every link is reliable. Even if
some links remain weak, a group of four or more becomes eligible by
10,000 cycles and a pair or triple by 20,000 cycles. The earlier of
these deadlines and the Wang–Landau schedule applies. Wang–Landau
parents with at least four walkers become eligible after one eighth of
the budget, and pairs and triples after one quarter.
Each child inherits the corresponding part of its parent's bias and the
current Wang–Landau step. Counts, flatness histograms and crossing tests
restart on the new bounds. With `TMMCAdaptiveWalkers` enabled, a child
receiving a fraction of the parent walkers targets that same fraction of
cumulative difficulty. The driver compares the larger cost per walker,
including overlap, across feasible splits. With adaptation disabled it
keeps the walker counts as equal as possible.

For HybridTM parents spanning at least 16 molecule increments, the
driver also computes a split without configuration constraints. If the
best feasible cost exceeds this estimate by more than 20%, or no split
is feasible at the current loadings, the driver prepares copies by growing
or removing molecules, restoring fractional coupling, relaxing the packing
and rebuilding energy and neighbor data. If a placement fails, it keeps
the original configurations and uses a feasible split or retries later.
`windowSplits[].preparedWalkers` counts the prepared configurations.

During adaptive HybridTM equilibration a window with at least two failed
crossing tests can redistribute its work across up to six contiguous
windows. Each outer donor must have passed its test. Its own earlier
failures do not matter, because the test that it passed measures its speed. An
unqualified interior window outside a test can shift to reach a more
distant donor if neither its width nor its estimated cost increases. A first timeout
with zero crossings is eligible if the predicted maximum crossing time
falls by at least 30%. The driver checks at the first bias update after a
timeout and again at crossing-test intervals, including during recovery.
The driver compares samples per crossing.
For a passing test it divides the sample count by the required number
of crossings. For a timeout it divides by the completed crossings plus
one, crediting the unfinished crossing even when none completed. This
conservative estimate limits how much work moves to the neighbour.
The driver takes the larger of two values: that of the last test, and that
of all failed tests on the same bounds together. A retry can be much shorter
than the first test, and without a crossing it only shows that a crossing
takes longer than the retry.
The square root of the ratio calibrates the relative traversal cost.
After repeated failures the required reduction is 20%. A timeout can
move each boundary at most twice and must leave three travel budgets
for requalification. After 70% of equilibration each cut must move at
least two molecules and the predicted time must fall by at least 40%.

A shorter crossing alone is no reason to move a boundary. The moved windows
lose most of their counts, and those that have passed must cross again. The
driver therefore estimates the number of cycles until every window of the group
has passed, with and without the move, and moves the boundaries only if that
number falls by at least half. The time per crossing is uncertain by a factor
of two or more after a test with few crossings, whereas a neighbour that has
passed is certain. The estimate adds the missing support of the slowest link of each
window, at the rate at which the present counts were collected, to the required
crossings. The walkers that no other window needs divide themselves over the
open windows of the group. All of them add counts, but more walkers than
required crossings do not shorten a test.
`output.tmmc.windowRebalances[].expectedCycles` gives both numbers.
`output.tmmc.declinedRebalances` lists the moves that the driver rejected.
It does not reconsider a rejected move until another test of that window has
failed, because the estimates fluctuate with every new count.
It never moves a boundary back to where it was before an earlier timeout.
The `reason` of a rejected move is `expectedCycles` or `earlierBounds`.

Ceiling growth can redistribute new states across as many windows as it
takes, regardless of previous cut moves. Beyond the last six windows, each
larger group has to halve the predicted crossing time once more, because it
resets windows that have passed. The driver prices new increments at
the mean cost of the last three. It checks the predicted traversal cost, and
for windows with new increments also the width, against assigning the
extension to the last window. A neighbour in the middle of its crossing test
keeps its bounds, unless no other division halves the predicted crossing time.
A walker that has to move up starts from the configuration of the group whose
loading is nearest to its new window.
If redistribution fails, a distinct fractional wall with a neighbour
can grow to 60 chain links or the balanced two-window width, whichever
is larger. The driver prepares configurations on copies before changing
any window.
Affected walkers retain measured bias differences, keep their refined
counts at the reduced weight described above and repeat qualification.
`output.tmmc.windowRebalances` records one entry per moved boundary,
including the reason, window count, cut, samples per crossing of the slow
window and predicted time ratio. This history persists across restarts.

When adapting the filling ceiling the driver retains two groups in the
high-density tail until the ceiling stabilizes or the pair deadline.
The deadline is three quarters of the equilibration budget, capped at
100,000 cycles for HybridTM. Early release needs at least five consecutive
supported checks. The earliest release is at one quarter of the budget
and the checks must span at least 5% of the budget. HybridTM caps these
waiting periods at 25,000 and 10,000 cycles respectively. Each check must recommend
the current ceiling, and the pool with the larger edge probability must
miss at most half of the loading that makes the range grow (see below).
A missing estimate, a proposed change, a larger missing loading, a tail
split or a change to the λ grid restarts the series.
`output.tmmc.stableCeiling` records an early decision.

The range is too small when extending it would change the mean loading
at the highest pressure by more than a hundredth of the loading
precision: `0.01` times `TMMCTargetRelativeLoadingError`, and at most
`1e-4`. The isotherm and the BET area use nothing but the mean loading,
so this change, and not the probability of the last loading by itself,
tells what a longer range is worth. The driver estimates it as the effect
of the next four loadings. Each of them is taken to be
less probable than the one before by the factor of the last step. This
factor is the middle one of as many steps as the loading has standard
deviations in molecules, and the flatter of the last two in a full pore,
where the standard deviation is small. On a multilayer the slope of the tail
is as small as the error of a single step, and two steps do not tell it. The
driver takes the standard deviation at the highest pressure for which the
range still holds the mean loading and five of them. For argon in FAU a last loading with a
probability of 0.4 % misses 0.004 % of the loading, because every further
atom is five to forty times less probable there. Every loading added at
that end restarts the tests of the last windows, and its insertions are
accepted a few times in a million attempts. A flat tail with the same
edge probability misses several times more, and grows.

Checks need fresh evidence at the wall. A rise of the edge probability
exceeding 20% to more than `1e-10` restarts the series. After the pairs
split the driver can still grow the range if three fresh pooled estimates
miss more than the limit. The same limit applies to the start and the
convergence of production, and to fixed ranges. Production cannot change
the range, so more samples only tell better what it misses: an estimate
that exceeds the limit by less than its own error does not keep production
going, and one that exceeds it by three errors at three checks in a row
ends production with a message. The output gives the limit as
`missingLoadingLimit`, each estimate as `missingLoading`, and the latest
one with its cycle and range as `output.tmmc.missingLoading`.
HybridTM requires effective support of at least 16 in both directions
on every link in the final three integer increments, in each pool used
for growth. After release the wall walkers must also have left exploration.
A change by more than a factor of two in pooled edge probability restarts
the growth streak. The JSON reports `tailSupport`, `wallReady`, `edgeJump`
and `missingLoading`.
It can also trim a negligible, declining tail under the stricter
conditions described below. `ceilingSafetyChecks` records these estimates.
Resizing reopens the affected windows for equilibration and crossing
tests. The same safety check applies
if pairs are released at the deadline. Growth checks continue every
5,000 cycles, including during the last crossing test. The final cycle
also checks the ceiling if it falls between regular checks. An unresolved
excess or an untested expanded window blocks production. At the hard
packing limit, only contraction remains possible during equilibration.

With the default method a final window can qualify in either of two ways.

- At the Wang–Landau target, two consecutive updates must have the same
  nonempty set of supported links in that window. Each log probability
  increment must change by at most 0.5.
- Above the target, two consecutive updates must cover every link. At the
  earlier update the smaller directional weight \f$m\f$ must already be
  at least 16 on every link and it must increase on each link at the next
  update. Each increment may change by at most 0.1. The change in the sum
  of increments between any two states in the window may be at most 0.5.
  These criteria determine when to test the bias. They do not measure
  production uncertainty.

The walker holds its bias fixed during the test and after passing it.
Its accumulated counts remain in the pool. A failed Wang–Landau test uses the same
recovery and retry schedule for both qualification routes. If any window has yet to
pass at the equilibration limit, the run stops before production.

Under `output.tmmc`, `sharedBiasUpdates` records supported and compared
links, maximum increment change, bias updates, tests started and the
subset started above the target (`pooledTestsStarted`). Each `windowTravel`
entry gives the final bounds, step and last test's `qualification`
(`pooled`, `Wang-Landau` or `none`). In production `wangLandau.targetMet`
reports the actual comparison with the target. A walker can have
`targetMet` false and `passedWithPooledBias` true.

With HybridTM and `TMMCAdaptiveWalkers`, a qualified walker can lend its
idle thread to a final window that is still exploring or refining.
If no final window at that temperature can use a new helper, unsplit
parent windows can receive one. Each helper samples a private copy
with an independent random stream. In a window that has yet to find counts
on all of its links, and after a failed crossing test, every
other new helper starts from an adjacent window when its current
\f$(N,\lambda)\f$ fits the target chain. At the upper wall only the
decoupled state fits. The driver alternates sides when both neighbours
qualify and otherwise uses the available neighbour or the target itself.
All helpers of a failed window start at the same barrier, at which a neighbour
is often elsewhere in its own window. The driver therefore keeps the last state
of each adjacent window that fitted the target chain, while the target explores
and from the start of its first crossing test until it passes, and uses it when
the current state does not fit. These states are part of the binary restart file.
A refinement whose batch has waited longer than 40,000 cycles for new counts
on some link has all of its walkers in one packing. Each of its helpers that
has run for 40,000 cycles then starts again, in the same way as after a failed
test: every other one from an adjacent window. This repeats as long as the
window waits. The helpers continue unchanged if no neighbour has a state that
fits.
The `source` field of each helper start event identifies the copied walker,
and `recordedState` tells whether the helper started from such an earlier state.
Each helper receives the target's current bias
at every barrier, including checkpoints between pooled bias updates.
Its transition weights, directional trials, maxima and second
moments merge into the target before each update. This keeps the list of
overlapping contributors unchanged. Assignments stay pinned until a test
starts, the window or grid changes, or the slot is needed again. Assignment
events appear in `output.tmmc.equilibrationHelpers`.

Helpers also take the frozen crossing test of their window. When a test starts
the window keeps its helpers, up to an equal share for every window that has
not passed. The other helpers move on. A slot that would otherwise be idle can
join a test that is already running, half of them from the packing of a
neighbour. The crossings of all test walkers count together. The window
passes with the required number of crossings if the primary walker made all of
them, or if at least two walkers crossed. A single helper cannot qualify a
window. If the primary walker did not cross itself, it continues from the
configuration of a helper that did. The sample count of the test includes the
samples of each helper from its first visit to an end of the window, so that
the number of test walkers does not change the measured time per crossing.
After a test without any crossing the helpers start again from new
configurations. After a partial test they continue the refinement.
`windowTravel[]` reports `testHelpers`, `helperCrossings` (included in
`crossings`) and `helpersThatCrossed`. The start event of a helper that joined
a running test has `crossingTest` set.

Production starts with one primary walker per final window, its tested
bias frozen and fresh statistics. `output.tmmc.productionWindows` lists
the bounds in walker order. Group transfers stay disabled. HybridTM can
use spare threads for independent production helpers during automatic
production with `TMMCAdaptiveWalkers`. Shared Wang–Landau runs keep only
the primary walkers. Configuration exchange and automatic production
checks still work.
Shared equilibration can correlate walkers. Check production overlap,
loading uncertainties and independent seeds before interpreting the result.
Checkpoints preserve the last shared increments and weights, window
qualification and the ceiling decision.

### Comparing local and global fugacity estimates

Add `"TMMCLocalFugacity": true` to use local reference weights for production.
The option defaults to `false` and works with either
Wang–Landau or HybridTM. Both local options support integer CBMC
(including multi-trial) or a CFCMC or CB/CFCMC chain. A fractional chain
can include direct CBMC swaps via `SwapProbability`. Conventional swaps,
multi-trial swaps on a fractional chain and joint matrices are unsupported.

At each temperature, the driver pools equilibration counts for each
adjacent pair of states. With local refinement enabled, it uses
the local counts and converts each increment back to the global
reference. Otherwise it uses the global counts. The log reference shift
\f$s_i\f$ is the negative of that increment. For an integer swap
\f$s_i=\ln(f_N/f_{\rm ref})\f$. If either denominator is below 64,
either transition weight is zero or directional counts are unavailable,
the driver averages the frozen bias differences across windows
containing both endpoints. A link without such a window keeps the
global reference. The driver clips log ratios to the range from −60
to 60. All overlapping walkers and helpers use the same frozen ratios,
including proposals across window walls.

Each production proposal contributes to two matrices. For an upward
step with unbiased Metropolis ratio \f$R\f$, the second matrix records
\f$\min(1,R\exp(s_i))\f$. For the reverse step it records
\f$\min(1,R_{\rm rev}\exp(-s_i))\f$. Failed proposals contribute a stay.
The driver subtracts \f$s_i\f$ from each local log probability increment
before reconstructing the distribution at the global reference.

In a mixed run the direct CBMC proposal connects (N, 0) to (N+1, 0).
At the start of production, the driver sums the frozen log shifts along
that entire fractional path and clips the sum to [−60, 60]. It does this
across all windows at the same temperature, so outward proposals at a
window wall use the same direct reference as their reverse proposals.
`output.tmmc.pathways` reports the applied `directLogFugacityRatio` for
each increment alongside both estimates at the global fugacity.
The driver checks for disagreement before reconstruction. The paired
global control applies the same pathway weights and fallback rule to
the original collection matrices.

On a fractional chain every adjacent pair has a separate shift,
including the crossing from the last bin to bin zero of the next N.
For interior lambda hops the shift represents a relative statistical
weight at fixed N. The physical reservoir fugacity stays constant.
Both estimators use the same directional proposal counts, including
hard rejections. An integer increment is the sum of the corrected
increments along the entire path. It requires support on every link.
No additional energy calculations or random draws are required.
The actual swap acceptance and frozen sampling bias stay unchanged.
With local production enabled, the corrected local counts determine
window overlap, block connectivity, loading errors, ceiling checks and
automatic stopping. Scheduling and run length can therefore change.
The same estimates determine the primary ln Pi, isotherms, coexistence
and BET results, including the fit window and jackknife uncertainties.
Missing local links remain unsupported even if the global matrix contains
a measurement. The raw per-walker statistics files retain global counts.

In `output/output.parallel_tmmc.json`, `initialization.localFugacity`
records the production option. `output.tmmc.productionEstimator` and the
`estimator` field of each production check identify the selected estimate
as `local` or `global`. When local production is enabled,
`output.tmmc.localFugacity` holds one entry per temperature. The
`connected` and `globalConnected` flags describe local and global
support respectively. The following quantities use the same production
blocks for both estimators.

- `lambdaIncrements` on fractional chains reports paired estimates and
  errors for every hop. `N` and the zero-based `lambdaBin` identify its
  lower endpoint. `logReferenceRatio` gives the frozen shift.
- `increments` contains both estimates of each integer log probability
  increment at the global reference. The reported `logFugacityRatio`
  sums the shifts along that path.
- `equilibrium` contains the loading in molecules per simulation cell at
  each `pressurePa`. Each estimate's ceiling probability is the part of the
  distribution at the last loading. `missingLoadingLimit` is the limit of
  the range check.
- `betArea` gives the equilibrium BET area in m²/g when the conventional
  analysis selects a fit window. Both estimates and their jackknife
  samples are read by the rule of that fit: at their own monolayer point, or
  in the same window if the fit has no such point. A plateau reading has no
  fitted window.

`global` and `local` give the two estimates. `difference` is local minus
global. The three corresponding `Error` fields report 95% jackknife
confidence half-widths. The driver recomputes the difference for each
omitted block to account for correlation. Missing values are `null`.
Each error requires at least three blocks and a valid estimate for
every omission. The difference error requires both estimates for every
omission. A smaller uncertainty on a link need not reduce the
uncertainty of the fitted BET area.

Checkpoints save the production estimator, frozen local ratios, partial
counts and production check history. RASPA 3.1.0 checkpoints resume
with the global reference.

### Reservoir and BET conventions

BET uses `P/P0` with the supplied `SaturationPressure`. Check that value
against the probe, temperature and bulk model. `TMMCEOSRoot` defaults to
`Stable`. Select `Vapor` to follow the vapor branch when several physical
Peng–Robinson roots exist. This affects the reference, occupancy scouts and
reweighting. `output.tmmc.saturationEOS` compares the fugacities at P0.
The BET line excludes P0. Gurvich volume uses the measured loading at P0
or interpolation between bracketing points when available. Otherwise the
largest sampled sub-saturation loading remains a proxy. The nitrogen
thickness curve is used only for recognized nitrogen probes near 77 K.
Unavailable t-plot estimates appear as null in JSON. `fitLeverage` gives
the largest diagonal entry of the linear fit's projection matrix and its
relative pressure. Values near one indicate a point with unusually strong
influence. This diagnostic leaves the ordinary least squares fit unchanged.

### Automatic filling ceiling

For a single temperature with `ComputeBET` and an automatic upper bound,
the driver scouts occupancy at the probe saturation pressure \f$P_0\f$.
When the pressure range is automatic or ends at or below \f$P_0\f$,
it checks the last four consecutive 1,000-cycle blocks with samples.
The last pair's mean must agree with the first pair's mean within 1%,
and the range of all four means must be within 3% of the first pair's
mean. A block without decoupled samples breaks the sequence. Fractional
scouts reduce the adaptation step only after a flat λ histogram. They
also require a visit to the coupled endpoint and both an increase and a
decrease in occupancy over the last four blocks, including at the cap.

The scout stops early when this check and the usual three successive
changes of at most 1% both pass. At the cycle limit the four-block check
with the mobility requirement can identify a plateau despite fluctuations between adjacent blocks.
For a stable tail, the ceiling is the larger of the following estimates,
rounded up and capped by Gurvich packing.

- The four-block mean plus five standard deviations, including variation
  between blocks.
- The highest observed count \f$N_{\rm peak}\f$ plus
  \f$\sqrt{N_{\rm peak}}+3\f$ molecules.

These margins are heuristics. A scout can miss a denser state. If the
tail remains unstable, a range that stays fixed gets the wider margin of an
unconverged scout, half as much again. A range that can grow (see below)
starts at the second of the two estimates above, from the highest count of
all scouts: loadings that no pressure reaches cost far more than an
extension. For CBMC of argon in LAU at 87 K a scout that had seen at most 96
molecules started a range of 152. Other runs needed 95 to 99, and no window
of this one had started a test after 710,000 cycles.
Check the production probability at the ceiling before using the isotherm.
An explicit maximum bypasses this scout.

### Adapting the ceiling during equilibration

`TMMCAdaptiveCeiling` defaults to `true`. For single-temperature BET
runs it applies when the pressure range, maximum, windows and equilibration
length are automatic, the minimum is zero, and at least two walkers
sample either integer CBMC swaps (`SwapProbability`) or an
\f$(N,\lambda)\f$ chain.
Set it to `false` to keep the original scout ceiling. A numeric maximum
bypasses this adaptation.

The saturation loading divided by the Henry coefficient in matching
units places a short intermediate scout, capped at \f$0.5 P_0\f$.
The scouts do not have to agree for the ceiling to shrink during
equilibration: that takes reliable counts of the tail, a scout from full
pores and two successive checks. The starting floor
keeps three spare states beyond the highest empty-start peak and at
least five standard deviations above the saturation mean, within the
initial range. If a stable scout at \f$0.8 P_0\f$ agrees with the
saturation mean within 2% or one molecule, whichever is larger, and the
intermediate loading does not exceed the high-pressure mean by more than 5%
or one molecule, the driver reduces the initial square-root margin. It
starts at the larger of the floor plus two states and the \f$0.8 P_0\f$
mean plus five standard deviations, capped at the original scout maximum.
The JSON fields `scoutMaximum` and `initialMaximum` record the two values. Fixed ranges retain the original margin.

The driver checks every 5,000 cycles until the pair deadline or until
shared bias releases a stable ceiling for pooled checks. Integer
CBMC can start at cycle 5,000. Runs with λ grid tuning wait until the
first regular check after the last scheduled grid update.
It pools even and odd walkers separately. Each link uses only windows
containing both endpoints.

- For integer CBMC, each pool divides the summed unbiased insertion
  weight at \f$N\f$ and deletion weight at \f$N+1\f$ by their respective
  collection row totals, including rejected growths. Both rows must have
  at least 64 trials and each direction must accumulate at least two
  expected acceptances. A single rare insertion cannot justify a cut.
- For CFCMC, each pool sums log transition ratios over the links from
  \f$(N,0)\f$ to \f$(N+1,0)\f$, normalized by directional attempts.
  Every link needs positive acceptance weight and at least 32 attempts
  in each direction. This also applies when direct CBMC swaps are enabled
  on the decoupled slice.

Reweighting each pool to saturation gives the reservoir fugacity where
the two integer states are equally likely,

\f[
 \ln(f^*(N)/f_0) = -\ln [\Pi(N+1;f_0)/\Pi(N;f_0)] .
\f]

The calculation conditions on a high-loading segment starting five
scout standard deviations or six molecules below the mean, whichever
extends farther down, stopping at zero. Insufficient support for any
link in this segment in either pool suspends the decision.

Both pools must support the same direction of change at two successive
checks. If each misses more of the loading than the limit above,
the window grows within the Gurvich cap. The measured tail tells by how
many molecules: as few as leave less than the limit beyond the new wall, in
all of the tail. The first extension adds at most
\f$\sqrt{N_{\max}}\f$ molecules, the spread of independent ones, and never
less than four are allowed. A tail that does not decline adds the most
allowed. After an extension that proved too short, the next one may be twice
as long as that one. A range that starts far too low then takes a few
extensions, each of which waits for a stable bias at the new wall. Beyond
four molecules the tail is taken to steepen like that of a Gaussian. Its
variance follows from the slope at the wall and from the mean loading of the
part below the wall. For
CFCMC of argon in MWF at 87 K the scout ended at 598 atoms, while WHAM has up
to 616 at saturation. In steps of at most four the range had reached 628 atoms
after 695,000 cycles. With a first step of at most four and twice as many each
time, CBMC had come from 599 to 611 atoms after 275,000 cycles, and asked for
627. In a full pore each further molecule can be ten
times less probable than the one before, and its insertions are accepted a
few times in a million attempts. A molecule that is added without need
lengthens equilibration there, and removing it again restarts the tests of
the last windows.
A contraction requires a declining tail in both pools. At a candidate
ceiling \f$C\f$, the edge probability \f$p_C\f$ after truncation and the
estimated omitted mass \f$p_C r/(1-r)\f$ must each be at most
\f$5\times10^{-5}\f$. The ratio \f$r\f$ is the largest adjacent
probability ratio in either pool from the step to the candidate up to the
present ceiling, and over at least the last three increments. A denser phase beyond the sampled range
can invalidate this geometric extrapolation.

The ceiling checks report the current `floor` and `contractionStop`.
The latter identifies what stopped the inward search at the proposed
ceiling. A small probability at the current wall can coexist with a
second peak (`nonDecliningTail`) or excessive probability at the next
lower wall (`edgeProbability`) or beyond it (`omittedMass`). The
search also respects the scout floor and requires three measured links.
After the split, `tailProposal` records the estimate before the support
and remaining-time checks.

The first counts can put the states just below the wall many orders of
magnitude too low, because dense packings relax slowly. The driver therefore
does not go below the scout floor on the strength of these counts. For CFCMC
of argon in FAU at 87 K the first steps gave 131 atoms a relative probability
below \f$10^{-6}\f$, and the settled bias 0.07. Full pores, as in CHA, are the
exception: their loading does not fluctuate to both sides of its mean, and the
scout floor lies above the last loading that fits. The range then closes at
that loading, as described below.

After the pairs split, two fresh pooled checks must each put the edge
probability below \f$10^{-8}\f$ before a contraction. Every increment
from the anchor to the current ceiling must have support. The same
declining-tail calculation uses a tighter limit of \f$10^{-6}\f$ on both
the proposed edge probability and the extrapolated omitted mass.

A range that starts too wide keeps loadings that no walker reaches for a
long time, and a single increment without support near its top would leave
the whole tail without an estimate. With HybridTM the measured part then
shortens the range: the increments from the anchor up to the first one
without support are taken as a range of their own. Its last loading must
have a probability below \f$10^{-8}\f$, because nothing is known about
the loadings above it, and the same calculation with the same limits gives
the new ceiling. The scout floor, the dense scout and the two successive
checks apply as for a fully measured range. The measured part never adds
loadings. `measuredCeilingChecks` records these estimates, with `measured`
the last loading of the measured part. A blocked link, described below,
keeps its own test for as long as new attempts at it arrive.

The last loadings of a range can also be too hard to sample. In pores that
are nearly full an insertion is accepted once in about a hundred thousand
attempts, and less often at each further loading: CBMC of argon in FAU
passed its tests in 400,000 cycles with a range of 132 atoms, and not within
a million cycles with 133, 134 or 136. The window at the top then waits for
loadings that do not change the isotherm. With HybridTM the increments below
such a top decide. The range ends at the lowest loading for which

- each of the last three increments below it has reliable statistics, that
  is 16 units of accumulated acceptance probability in each direction;
- an increment above it does not, or the refinement of its window still
  waits for it, or a window that holds loadings above it is no longer on
  its way to a test (see below);
- the loadings above it change the mean loading at the highest pressure by
  less than half of the limit for growth. This is tested for the loadings
  that were measured above it, and for four extrapolated loadings beyond it,
  as for growth.

The refinement tests a window only when each of its increments has reliable
support in the counts of the refinement. The counts of the whole run can
hide that an increment does not get there: a correction of the bias can
send the walkers through it once, after which hardly any transition
follows. Such an increment has no reliable statistics, whatever the counts
of the run say, and these counts then do not tell what lies above it
either. If all measured increments together do not give a shorter range,
the increments below the first one that is waited for decide alone, with
the extrapolation that would make a range grow from there. `awaited` in
`neededCeiling` is the loading below that increment.

A top with reliable increments is left alone, because its window can pass,
as long as that window is on its way to a test: while it is tested, and
while its refinement has not lasted longer than its longest batch of 40,000
cycles, after which a bias that has settled is tested anyway. A refinement
beyond that has a bias that does not settle, and a failed test tells the
same about the travel. The range then ends at the needed loading, and
`overdue` in `neededCeiling` marks the estimate. For CBMC of argon in FAU a
range of 134 atoms, of which 132 were needed, had reliable increments from
cycle 235,000 on, while its last window refined without a test until cycle
294,000 and failed the test that followed. The run passed at cycle 442,575,
where runs that were shortened before cycle 200,000 passed before 280,000.
A refinement that still waits for the increments below the new end as well
has only just begun, and does not count, unless an increment above that end
is stalled: the refinement has waited for longer than its longest batch and
would wait for this increment at least as long again at its rate so far.
This is the measure that also moves the reference of a stalled link.
`stalled` in `neededCeiling` marks such an estimate. In FAU the step from
131 to 132 atoms is three times as slow as the ones below it and the step to
133 ten times. The refinement waited for both, and a range of 133 atoms was
shortened only at cycle 955,000 of a million. The rule is also evaluated at
a check without new counts at the end of the range, which is what a top that
cannot be sampled looks like.

The extrapolation beyond an end takes the flatter of the two increments
below it, also where the loadings above that end were measured. Below a
kink in the distribution it overrules these counts: in FAU the loadings up
to 130 atoms cost a factor of two each and the ones above a factor of
twenty. When an increment of the top is stalled, the loadings above an end
therefore count as they were measured, as far down as the counts of the run
are reliable: such an end also passes when these loadings, together with
the four extrapolated ones beyond the last of them, change the mean loading
by less than half of the limit. `countedSteps` in `neededCeiling` is the
number of increments that were used in this way. In one run of FAU a burst
of insertions made the steps to 131 and 132 atoms look two and seven times
too probable. The extrapolation from 132 atoms then asked for 133, whose
last step was stalled, and the range was shortened at cycle 950,000 of a
million, where its counts gave 132 atoms from cycle 520,000 on.

The increments below the new end have to be reliable, and they only become
so while walkers visit them. A window at the top that cannot reach its last
loadings is never tested, and the correction that makes a walker cover its
window holds it and its helpers at the highest loading that they reached.
For CBMC of argon in FAU two ranges of 140 and 141 atoms, of which 132 were
needed, had a top window that stayed at 134 to 136 atoms: 60 million trials
there in 60,000 cycles, and not one at 133 atoms or below. The step from 131
to 132 atoms kept 4.5 and 14.1 expected insertions, where 16 make it
reliable, and the runs were still waiting for it at cycle 600,000. Such
increments are stalled in the same sense as above: the checks have asked
for the same end of the same range for longer than the longest batch of a
refinement, and at their rate over that time the increments would not be
reliable after as long again. Their counts still measure them, with at
least two expected transitions in each direction, and the range is
shortened on these counts, which is what brings the walkers back to them.
`stalledBelow` in `neededCeiling` marks such an estimate with the support of
the weakest of the three increments below the end, and `neededCeilingWait`
keeps that support at the checks of the last 40,000 cycles.

A range that was shortened in this way is final. The walkers at the new end
come from the loadings above it, in packings that take hundreds of
thousands of cycles to relax, and their first counts make that end look
far too probable: for CBMC of argon in FAU a range shortened from 133 to
132 atoms would have grown to 135 atoms 55,000 cycles later, where no
window passes. `final` in `neededCeiling` gives that range. Production
still measures what the range misses, and goes back to equilibration with a
longer one if that is too much (see [Automatic production](#automatic-production)).

This is the only contraction that goes below the scout floor. It stays at or
above the highest loading that a scout reached from the empty pores, and
above an earlier range with a stable, well-supported wall or one that
production found too low. The dense scout
and the two successive checks apply. A dense scout that has not run yet runs
at the second check, before the range changes: if it agrees with the first
scouts the range goes to the needed loading at once, and otherwise two new
checks follow. `neededCeiling` records the latest
estimate, and `neededCeilingChecks` those that proposed a new ceiling.
The driver leaves at least one crossing-test interval for re-equilibration.
The first counts of a new wall can put the dense states many orders of
magnitude too low. With HybridTM they do not overrule earlier checks with
a stable, well-supported wall until the bias at the present wall is
stable too: a maximum to which such a check gave a probability above
\f$10^{-5}\f$ is kept, and one that missed too much of the loading is not
returned to. If the counts reach up to the new wall, the range also keeps
the whole extension that such a check asked for.
For a reversible HybridTM extension the current edge must be below
\f$10^{-6}\f$, and both the retained edge and extrapolated omitted mass
must be at most \f$10^{-5}\f$. The previous wall remains the lower limit.

After subdivision, HybridTM requires a stable cumulative bias interval
or a qualified fixed bias at the wall before counting excess probability
toward growth. For integer CBMC each of the last three links also needs
at least 16 units of accumulated acceptance probability in each direction
(`minimumTailMass`). If no dense scout has run, the driver runs one before
growing. A converged mean plus five standard deviations below the wall
defers that proposal and requires three fresh confirmations. Growth stops
after 70% of equilibration while any window still has to pass its test.
Once all of them have passed, only the excess at the wall holds back
production, and the range can grow until 90% of equilibration. A later
unsafe wall still prevents production. Equilibration does not end before a
ceiling that the scouts gave or that was raised has been checked once, also
when every window has passed. For
integer CBMC the refined counts of the passed windows can give that first
check: insertions at a loading that hardly fits are rare at \f$P_0\f$. Contraction and the separate
blocked-link rollback below remain available. The safety checks record
`wallStable`, `timeForGrowth` and `reversible`.

Before the first contraction based on transition counts, a separate
unconstrained saturation scout relaxes a copy of a dense walker. Agreement
requires convergence within 2% or one molecule of the empty-start mean,
whichever is larger. The last four blocks must also show no drift, because
a dense packing can relax by less than 1% per block for many blocks.
A converged plateau within the tolerance raises the floor to five standard
deviations above its mean. A converged plateau outside the tolerance raises the floor to at least
three molecules or five standard deviations above its mean, whichever
is larger, but not above the current ceiling. Contraction to that floor
needs two new checks. A scout without a plateau keeps the current ceiling
as the floor. After subdivision, a higher plateau permits partial rollback
of a single HybridTM extension. The floor then also retains at least half
of that extension, and the stricter contraction limits apply.
The JSON field `denseCeilingScout.partialRollback` records this allowance.

The highest loading that matters is the one where \f$f^*(N)\f$ passes the
largest requested fugacity \f$f_0\f$. A soft distribution needs several more
states, until its tail is negligible. Full pores do not. In CHA
\f$f^*/f_0\f$ is 0.02 for the step from 323 to 324 atoms and more than
\f$10^8\f$ for the next one. That single overfilled state would still be
hard to sample, because its molecules hardly rearrange. HybridTM closes the
range at the lowest loading for which all of these hold.

- Every higher loading has less than \f$10^{-6}\f$ of the probability of the
  most probable loading at \f$P_0\f$.
- One of those steps alone lowers the probability by that factor, and every
  measured step beyond the last retained loading goes down.
- No scout visited a higher loading, unless the walkers have tried the step
  far more often than that scout can have (see below).
- The dense scout agrees with the saturation scout.
- No earlier check with a settled bias found a clear probability at this
  loading or a higher one. For integer CBMC the end of an earlier range does
  not count as one after 40,000 cycles in the extended range: that a higher
  loading was needed was an extrapolation, and the attempts at it now decide.
- A second check with new attempts confirms the ratio.

Integer CBMC cannot reach the next loading in CHA at all, so there are no
moves back from it and the step has no estimate. The attempts bound it. The
probability ratio of two successive loadings is the mean acceptance of the
insertion over that of the deletion, and a molecule too many is not harder to
remove than the last one that fits. The bound counts only if the same number
of attempts with the acceptance of the previous insertion would have given
ample counts. A step with ample insertions and fewer than two expected
deletions that would still be favourable with two is not bounded. It is one of
the favourable steps below full pores, and the estimates start above it.

A scout fills the pores from empty and can pass through a packing that full
pores do not reach again. In one CHA run of seven the saturation scout visited
325 atoms within its first 2,000 cycles and had a mean of 324.0 over its last
2,000, while the walkers then tried the insertion at 324 atoms 62 million
times without one acceptance. A loading that the saturation scout visited
therefore holds the range only for so long. The scout tried a step at most
once in each of its Monte Carlo steps. Once the walkers have tried the step
from the closing loading sixteen times as often, an acceptance of once in all
the steps of the scout would have given them sixteen expected acceptances, the
number that makes a link reliable everywhere else. Without those the visit of
the scout was not one of the equilibrium at that loading, and the range closes
below it. The dense scout then starts from the densest walker that there is,
at the closing loading. `closedCeiling.scoutPeak` records the loading that the
scout visited.

The first measured steps between overfilled loadings are much too small,
because the molecules still have to rearrange. The range can then close a few
loadings too high. The steps keep growing while the last windows are sampled,
so the checks continue, now without the need for a single steep step. The
range closes again at a lower loading if that removes a window that has not
passed its crossing test yet.

The last loading of a closed range can be the most probable one, so its
probability no longer counts as an excess at the wall. With integer CBMC,
insertions beyond it are still attempted and counted, and the range opens
again if they become possible during equilibration. `closedCeiling` and
`closedCeilingChecks` in the JSON output give the number of attempts and the
ratio. A denser packing that neither the scouts nor the walkers find stays
unseen, as in an ordinary grand-canonical simulation.

If a fractional link becomes impassable after a statistics reset, HybridTM
can remove up to two molecules from the latest extension, subject to the
same floor. A previous fully supported estimate at the extended ceiling
must have shown a negligible tail. The blocked link needs at least 10,000
forward attempts with zero acceptance weight and no reverse attempts.
Two checks 5,000 cycles apart must show fresh attempts and retained endpoint
mass, a supported declining tail, and both retained edge probability and
estimated omitted mass at most \f$10^{-6}\f$. `blockedCeilingChecks`
records these measurements. A rejected move alone cannot justify contraction.

The driver moves windows inward from the upper end, preserving two
shared increments and the walker count. To fit a lowered wall it removes
excess unlinked molecules from the equilibration configuration, reserving
one state for a coupled fractional molecule. A cross-link that prevents
placement vetoes the resize. If only the last window contracts, adaptive
HybridTM can move its lower boundary down in the same operation when
the unqualified neighbour is outside a crossing test and the estimated
maximum cost falls by at least 20%. Only changed windows restart their
statistics and crossing tests. HybridTM can reverse the most recent
extension down to the previous wall under the limits above.
Repeating the same extension locks in the higher floor to avoid oscillation.
Other methods keep the higher floor on the first extension. Production uses a
frozen range and fresh statistics. Check its boundary probability
and loading uncertainties independently.

The combined JSON records the estimator (`CBMC` or `lambda`) and scout
results in `initialization.ceilingScouts`. Under `output.tmmc` it records
the latest `inverseIsotherm`, `ceilingChecks`,
`denseCeilingScout`, `ceilingUpdates` and `productionCeiling` when
available. The first entry in `logFugacityRatio` is the increment
from `firstN` to the next integer loading. A provisional pressure
curve requires a connected chain down to zero. During Wang–Landau
adaptation the loading can still differ substantially from the saturation
scout, even when both pools agree on the ceiling. Use production data
to calculate BET areas. `productionCeiling` gives the final upper bound.
Initialization describes the starting range.

### Recursive subdivision

With sharing disabled and both windows and equilibration set to `"auto"`, several groups of
walkers start on each wider interval. For a sufficiently wide range, the
example above starts with four intervals of eight walkers each. An
interval can split several times, down to two walkers per child.
Splitting uses no additional threads.

At a Wang–Landau check, a failed test with zero crossings or two failed
tests can trigger a split. After a quarter of the equilibration budget,
a pending test can also trigger a split once the window has had time to
sample. A split requires at least four molecule-number increments and
enough walkers for the minimum in each child.

The driver estimates the difficulty of each increment from the least
mobile hop in its chain, using both directions of the pooled transition
matrix. Its cost is the inverse square root of twice the geometric mean
of the forward and reverse probabilities, bounded between 1 and 100.
A hop with fewer than 32 samples on either side is left out. An
increment without any measured hop gets the average cost of the measured
increments of its window, or unit cost if there are none: the walkers of
a wide window have often not reached it yet, which does not make it an
easy one. The preferred cut divides cumulative cost in proportion to the
group counts.
The driver sorts the configurations by molecule count and λ bin, moving
the cut as needed to keep every configuration inside its new window.
The children share two increments. If either child would need the full
parent range, the driver retries at a later check.

With `TMMCAdaptiveWalkers` enabled (the default), the driver compares
feasible whole-group allocations and minimizes the larger estimated
difficulty per group, including the overlap. For example, a split may
give two walkers to one child and six to the other. Walkers that pass
their fixed-bias test pause at a synchronization point. If a window at
the minimum fails its test, a neighbouring window can lend a passed
group while keeping at least one passed group. The transferred walkers
start from the receiving window's configurations and biases with their
own random streams and fresh tests. The driver records these transfers
in `output.tmmc.walkerTransfers`.

Each child keeps the relevant part of each walker's learned bias. Counts
and crossing tests restart after a split. `output.tmmc.windowSplits` records
the cycle, temperature, preferred cut, bounds and walker allocation for each split.
Production keeps the final bounds fixed.

`ParallelTemperingSwapEvery` enables configuration exchange in production.
The interval is in cycles and the default is off. Alternating pairs of
neighbouring windows at the same temperature attempt swaps using their
fixed biases. An accepted exchange resets the starting endpoint of the
crossing test. Exchange attempts contribute no transition counts.
With exchange enabled, HybridTM uses the smaller of the configured
interval and 50 cycles during automatic equilibration. For example, a
setting of 500 schedules alternating pairs every 50 cycles during
equilibration and every 500 during production. Each eligible pair gets
a turn every other sweep. The output reports `equilibrationExchangeEvery`
and `productionExchangeEvery`. Zero disables both. Walkers
taking a frozen crossing test never exchange. Passed walkers keep their
tested biases and remain active beside an overlapping window during
refinement or recovery from a failed test. They can exchange on either
side until the neighbour freezes its bias. A passed walker monitoring
the adaptive ceiling can also exchange with its lower neighbour during
initial exploration. Further visits leave the completed crossing count
unchanged.
During automatic production HybridTM keeps the immediate exchange
neighbours of struggling walkers active.

## CBMC and fractional moves

Use `SwapProbability` for direct CBMC. For CF/CBMC, use
`CFCMC_CBMC_SwapProbability` and set `NumberOfLambdaBins` at the top level.
`FractionalReinsertionProbability` can help the fractional molecule change
sites.

### Testing fractional probe mobility

For a short diagnostic run with one fractional adsorbate, set
`TMMCTraceFractionalMolecule` to `true`. Each primary production walker
writes `tmmc/fractional_w<ID>_from<step>.bin`. Each native-endian record
contains three unsigned 32-bit integers (N, zero-based λ bin, event) and
three 32-bit floats (first atom in reduced simulation-box coordinates).
The initial record, restarts and accepted window swaps mark a new segment
with event 0. Each subsequent move records its resulting state. Event 1
denotes another move, 2 and 3 denote rejected and accepted fractional
reinsertion, and 4 and 5 denote rejected and accepted identity exchange.
Use the preceding state to bin an attempt. Budget 24 MB per million moves
per walker plus markers. Tracing defaults to off.

For the orthorhombic MOR example with explicit replication counts, run
`python3 tools/tmmc/mor_fractional.py run1 run2 --out diagnostics` from the
repository root. The script uses NumPy. It writes counts by N, λ bin and
starting region in `states.csv`, residence times across λ bins in
`residence.csv` and projected occupancy maps in NumPy archives. Both CSV
files count observed stays in MC steps, including stays cut short by an
N change or a segment boundary. The region definitions depend on the
orientation and cell lengths of this MOR structure. Check sensitivity to
the pocket radius with `--radius` in angstroms.

Set `FractionalIdentityExchangeProbability` in the component to sample
identity exchanges, including on helper trajectories. For example, to split
a previous fractional reinsertion weight of 3 equally between the two moves,
use the following component settings.

```json
{
  "CFCMC_CBMC_SwapProbability": 4.0,
  "FractionalReinsertionProbability": 1.5,
  "FractionalIdentityExchangeProbability": 1.5
}
```

An exchange changes which molecule carries the coupling at fixed N and λ.
Both sites remain occupied. Check fixed-bias window crossings independently.
`output.tmmc.fractionalIdentityExchange` reports trials and acceptances per
primary production walker. Tracing can be switched on at restart.

The older top-level `TMMCFractionalIdentityExchangeFraction` still works
for existing inputs. It uses the original extra
random draw to split reinsertion attempts during equilibration and production.
Use only one exchange setting at a time.

### Directional transition probabilities

During production, CFCMC and CB/CFCMC choose the next or previous chain
state with equal probability. For each state, the driver counts proposals
in each direction, including rejected trials. A transition probability is
half the sum of physical acceptance probabilities in that direction
divided by the corresponding proposal count. This removes fluctuations
from the random choice of direction. It also applies to the endpoint hops
that change the molecule count.

The driver pools the sums and counts before taking ratios, including for
each jackknife sample. A link needs positive acceptance sums and proposal
counts in both directions. The walker statistics files append
`attempts[-1]` and `attempts[+1]` to the original columns.

`output.tmmc.transitionEstimator` reports `directional` for new fractional
production runs. Integer chains and production resumed from checkpoints
without direction counts use `rowTotal`. Direct CBMC always uses its own
row totals. The choice of estimator leaves the sampling moves and the
fixed production bias unchanged.

### Learning the λ grid

`TMMCOptimizeLambda` defaults to true. With polarization disabled,
the initial grid spaces bins uniformly in van der Waals coupling if
electrostatics are off or the tracked probe has zero site charges and
no permanent bond dipoles. A charged or dipolar framework can therefore
use this grid for argon. A probe with bond dipoles needs the Coulomb
part of the path even when every site has zero charge. Its moments
follow the physical λ value of each bin when the driver adjusts the grid.
Set `TMMCOptimizeLambda` to false to keep a uniform λ grid throughout the run.
ParallelTMMC occupancy scouts use ordinary grand-canonical λ sampling
with no transition-matrix weights. They retain uniform spacing in van
der Waals coupling for optimized neutral probes. With six bins the main
TMMC run starts those probes at couplings 0, 0.225, 0.45, 0.675, 0.90
and 1. When the preceding interval costs more than the final one, grid
refinement allows the penultimate coupling to fall to 0.75. Otherwise
it targets 0.90–0.95, subject to the per-update displacement limit.

For ParallelTMMC, `"NumberOfLambdaBins": "auto"` selects the grid before
the BET scouts. An integer-only run uses one bin. A rigid single-site
probe uses eight bins when `TMMCOptimizeLambda` is enabled and only
van der Waals interactions contribute to the coupling. The seven
intervals give dense windows finer resolution after early grid tuning
ends. Other rigid probes with at most three sites use ten bins.
Larger or flexible probes use 12–20 bins based
on site count, flexibility and electrostatic interactions. The same bin
count applies to every window. Numeric settings remain fixed.

For neutral argon, `NumberOfLambdaBins: 6` gives five coupling intervals
and one additional step to change the integer loading. Compare with ten
bins at the same seed and move probabilities. Check bidirectional support,
crossing failures and production errors together. Fewer steps can reduce
travel time, but wider intervals can reduce acceptance.

For three or more bins the driver can adjust the grid three times in early
equilibration. The first check occurs after `RescaleWangLandauEvery` cycles
or one eighth of the equilibration budget, whichever comes first. The next
checks occur at twice and four times that cycle count. Runs shorter than
eight equilibration cycles skip these checks. The cycle count is that of
the budget the equilibration started with (`output.tmmc.lambdaGridInterval`).
A larger limit given with a restart file does not repeat the checks.

Each temperature has its own grid shared by all its walkers. The driver
pools collection rows at the same molecule count and measures the geometric
mean of forward and reverse transition probabilities for each λ interval.
Measurements in the upper tenth of the loading range get nine times
the weight of other levels to resolve difficult dense coupling steps.
Hops that change the molecule count are excluded. Both rows need at least
32 proposals. A grid update needs measurements for at least half the
intervals and at least two intervals. Poorly traversed intervals get more
resolution. Each interior point can move by up to 35% of the adjacent
spacing in a single update. The endpoints stay at zero and one.

After an update, the driver interpolates the log bias, updates the
fractional molecules and restarts the counts and crossing tests. The
production grid stays fixed. `output.tmmc.lambdaUpdates` records each
update and its interval costs. `output.tmmc.lambdaGrids` gives the final
coordinates by temperature. The initial `initialization.lambdaGrid`
is empty for a uniform λ grid.

To use both paths, include both swap weights on the same component. For
example, the following component options also enable fractional regrowth.

```json
{
  "SwapProbability": 2.0,
  "CFCMC_CBMC_SwapProbability": 4.0,
  "FractionalReinsertionProbability": 3.0
}
```

A direct attempt is possible only at the decoupled bin. Selecting it at
another bin leaves the state unchanged. Its acceptance probabilities go
into a separate matrix. By default reconstruction uses the fractional
path where all its links are measured and falls back to the direct
estimate where a link is missing. The full data decide this for each
increment. A jackknife replicate keeps that choice: if the omitted block
holds the only support of a fractional path, the replicate has a gap
there instead of the direct estimate, and the error is not available
until more blocks support the path.

### Combining both pathways

Set `"TMMCCombinePathways": true` at the top level to combine the two
estimates of each integer increment. The driver pools equilibration
statistics across overlapping windows at each temperature and freezes
a separate direct weight for each N before production. It combines the
log increments at the global reference fugacity as

\f[
  g_N = (1-w_N) g_{N,\mathrm{fractional}} + w_N g_{N,\mathrm{direct}},
  \qquad w_N = \frac{v_{N,\mathrm{fractional}}}
                       {v_{N,\mathrm{direct}}+v_{N,\mathrm{fractional}}}.
\f]

The variance estimates here guide weighting only. For each direction,
let \f$p_j\f$ denote a clipped acceptance probability at the global
reference and \f$n\f$ the trial count. The direct path counts all
attempts from its source row, with zero contribution from the opposite
direction. Each lambda hop uses its own directional count. The variance
estimate for a log mean is
\f$(n/N_{\mathrm{eff}}-1)/(n-1)\f$, where
\f$N_{\mathrm{eff}}=(\sum_j p_j)^2/\sum_j p_j^2\f$.
Constant directional acceptances contribute zero variance. If both
estimates have zero variance, the fractional path takes precedence.
The driver sums these estimates over both directions of every link in
a path. Each direction needs at least 64 trials and a Kish effective
sample size of 16. If only one path meets these thresholds it gets all
the weight. If neither does, the default fractional preference applies.

During production, a sole supported path supplies the increment. A gap
in both paths remains unsupported. Automatic stopping still requires
fractional coverage and checks the raw estimates for disagreement
before combining them. The combined increments drive the isotherm,
BET fit and precision checks. Each jackknife replicate omits the same
block from both paths and uses the full estimate's weights, preserving
their correlation. If an omitted block removes a required contribution,
that replicate loses support.

Inspect `output.tmmc.pathways` for the separate estimates, direct counts
and disagreements. With combination enabled, each measured increment
also reports `frozenDirectWeight`, the applied `directWeight` and
`fractionalWeight`, and the resulting `combined` log increment.

## Convergence of the bias

Wang-Landau halves its step when a window's histogram is flat.
`"NumberOfEquilibrationCycles" : "auto"` ends equilibration once every
window qualifies and passes an end-to-end test, or at its limit of 2,000,000
cycles. `"TMMCMaximumEquilibrationCycles"` sets another limit. A few rules
follow the limit. After 70% of it a boundary between windows moves only
for a larger gain, the reference of an integer window is no longer
corrected on weak evidence, and a finalized range with a window that has
not been crossed no longer grows. A range grows only while 10% of the
limit remains. Before 70% of the limit a run does not depend on it.
HybridTM uses the pooled stability checks described above. Wang–Landau
checks `"TMMCWangLandauTarget"` (default `1e-4`). With sharing enabled,
a complete, stable pooled estimate can also qualify a Wang–Landau window. In the test the bias of the window
is held fixed, as in production, and the walker has to go from one end of the
window to the other four times. For a fractional chain, only visits at
the decoupled bin count at either endpoint. HybridTM uses the bounded
extensions and recovery procedure described above. The first Wang–Landau
test may take 10,000 cycles.

With Wang–Landau, a failed test restarts adaptation for as long as the
test took, and the next test may take twice as many cycles. If time
remains for a retry, the walker first adjusts its bias using visits
during the failed test. For a state visited \f$h\f$
times and a mean of \f$\bar h\f$ visits per state, it adds
\f$-\tfrac12\ln[(h+\bar h/3)/(\bar h+\bar h/3)]\f$ to the log bias,
limiting the change to \f$\pm\ln 2\f$. This reduces the weight of
overvisited states. The Wang–Landau step returns to at least four times the target (capped at one)
and the flatness histogram starts fresh. Each walker's JSON records
`biasRecoveries`. The crossing test itself and production always hold the
bias fixed. The output lists the result
for every window. A numeric cycle count sets a fixed equilibration length,
without the test.

By default every window freezes its bias at the start of production, including
windows that missed the target. With `TMMCSharedBias` enabled, production
requires every final window to pass its fixed-bias test. The output lists
the final steps and flags missed targets. An inaccurate bias can trap a
walker in part of its window. Extend equilibration if this happens.
Even when all windows reach the target,
check overlap, coverage and errors before interpreting the isotherm.
Agreement in BET area can hide an error near saturation.

When resuming an older production checkpoint that used an adaptive bias,
the driver freezes the saved weights and warns that the retained statistics
include adaptive sampling. Start a fresh run for entirely fixed-bias
production data.

## Automatic production

A numeric `NumberOfProductionCycles` runs for the requested length. With
`"NumberOfProductionCycles": "auto"`, the driver checks frozen-bias data in
batches (normally 10,000 cycles, at most 100 batches). Choose at least three
blocks. The default cap is 1,000,000 cycles. A walker that passes its local
checks can pause while others continue. Both sides of a disagreement
continue. A walker can take part again in a later batch.

Choose the precision targets independently. Each target must be a finite
fraction strictly between zero and one.

| Inputs supplied | Precision required |
| --- | --- |
| Neither | At most 1% relative loading error at every pressure |
| Only `TMMCTargetRelativeLoadingError` | The requested loading precision at every pressure |
| Only `TMMCTargetRelativeBETAreaError` | The requested precision and stability of the equilibrium BET area |
| Both | Both requirements must pass |

For example, to screen for 1% BET precision with a 5% loading limit, include
these keys in the simulation input.

```json
{
  "NumberOfProductionCycles": "auto",
  "ComputeBET": true,
  "TMMCTargetRelativeLoadingError": 0.05,
  "TMMCTargetRelativeBETAreaError": 0.01
}
```

Omit the loading target for BET-only screening. Loading errors are still
reported. The denominator is the mean loading, including below one molecule
per box. A precise BET area alone gives no guarantee of accurate loadings
outside the fit window. In argon on CHA at 87 K the area is known within
0.2%, and the loadings in its window of 311 to 575 Pa within 0.11%. Below
80 Pa, where the isotherm is steep, the errors reach 8%. The windows for
those loadings stop early, because the area does not need them. The report
lists the largest loading errors inside, below and above the BET window, and
the pressures with an error above 1%. The JSON output has them in
`loadingErrors` of each `bet` entry.

BET stopping requires a framework, a probe with BET properties and
`ComputeBET` enabled. It applies at the first temperature, where the probe's
saturation pressure is defined. For a temperature ladder, also supply a
loading target. It applies at every temperature.

Each BET check reads the area of the full equilibrium isotherm at its
monolayer point (see below) and finds that point again in every
leave-one-block-out isotherm. All of them must give positive areas. A plateau
reading cannot qualify. The relative jackknife confidence half-width must meet
the target at two consecutive checks using the same estimator. The absolute
area change divided by the previous area must also meet the target. The
monolayer point and the reported window may move between checks. `TMMCMaximumProductionCycles` must allow at least
two cycles per block.

The pooled fit reports `betStatus`. Only `Valid` qualifies for BET precision.
A candidate window ends before the BET ordinate $x/[n(1-x)]$ drops more
than 10% below its highest value since the start of that window. A valid
fit on either side of a filling step takes precedence. If none qualifies,
a drop in the rising region through the maximum of $n(1-x)$ gives
`CondensationLimited`. This flag identifies a feature of the isotherm
and does not establish a phase transition. Other outcomes are
`NoMonolayerPoint`, `Inconsistent`, `PlateauFallback` and `Unavailable`.
Fallback areas are diagnostic only and carry no BET precision estimate.

The area is not taken from the line through that window. It is read at the
**monolayer point**: the relative pressure $x_m$ at which $n(1-x)^2$ has its
maximum. A BET isotherm holds exactly its monolayer there,
$n(x_m)=n_m$ at $x_m=1/(\sqrt C+1)$, so the monolayer capacity is the loading
at that pressure and $C=(1/x_m-1)^2$. This is Rouquerol's third and fourth
criterion without their tolerance: the BET line that touches the isotherm at
$x_m$ reaches its monolayer at the pressure where the isotherm holds it. No
window, line or threshold enters the capacity. The windows keep one task. A
maximum counts only if a window that meets all four criteria contains it, and
of several such maxima the one with the largest $n(1-x)^2$ is taken, which is
the monolayer of the whole surface and not of its strongest sites. Between two
pressures of the grid the isotherm is read through the three points around the
maximum in the coordinates of BET, $x/[n(1-x)]$ against $x$, which is exact
for a BET isotherm at any spacing of the pressures.

If windows pass and none of them contains a maximum of $n(1-x)^2$, the status
is `NoMonolayerPoint`: the pores fill before the monolayer on their walls is
complete, and $n(1-x)^2$ turns only after the filling, where no line is a BET
line. The area of the selected window is then an estimate, as for the other
statuses that are not `Valid`. The window that is reported is the selected one
if it contains the monolayer point and otherwise the straightest valid window
that does. The area of its line is printed next to the area for comparison, and
the JSON field `monolayerPoint` contains `relativePressure`, the number of
`validWindows` that contain the point, the pressures `searchLow` and
`searchHigh` that these span, and `windowLineArea` (m²/g),
`windowLineCapacity` and `windowLineCConstant` of that line. Each production
check has them in `betMonolayerPoint`.


More than one window can be valid, and the area of a line depends on which
one is fitted. The choice is a convention: a small change of the isotherm can
move the fit to another valid window, which is why the area is read at the
monolayer point. The final report also gives the lowest, highest and mean
area of the lines over all valid windows. These are the windows
of at least five pressures and a pressure ratio of at least 1.8 that meet the
criteria of a `Valid` fit. They may extend past the maximum of $n(1-x)$ until
it has fallen by 1%, as the fitted window may. The mean weights a window by
the width of its end points in $\ln x$, so that a dense part of the pressure
grid does not dominate it. The JSON field `validWindows` contains `count`,
`lowestArea`, `highestArea`, `meanArea` and `meanAreaError` (m²/g). Each
production check has them in `betValidWindows`, without the error.

The mean and the range answer different questions.

- The error of the mean is its sampling error, a jackknife estimate that
  searches the valid windows again in each isotherm with one block left out.
  It decreases with longer sampling. Use the mean and its error to compare two
  runs or methods for the same material. The report omits the error if one of
  these isotherms has no valid window.
- The range tells how far the area depends on the choice of the window. It is
  a property of the isotherm and does not decrease with longer sampling, so it
  is not an error of the mean and takes no part in the BET target or in
  stopping the production. Quote it with an area that is compared with
  experiment or with another analysis.

The error of the area is its sampling error: the monolayer point is found
again in each isotherm with one block left out, so the error contains how far
the point moves. Two runs of the same material agree within it. The areas of
the lines need not be spread evenly over their range: with two groups of valid
windows their mean can lie between them, and the area at the monolayer point
need not lie at their mean.

For a valid sampled fit with positive slope, the final BET report checks
how well the line extrapolates above its upper endpoint. Starting at that
endpoint, the scan follows distinct pressures up to the Rouquerol peak
or $P/P_0=0.30$, whichever comes first. Repeated loadings at one pressure
are averaged. The scan stops before $g=n(1-x)$ falls more than 1% or
$y=x/g$ falls more than 2% below their respective running maxima.

The JSON fields `postWindowPoints` and `postWindowEnd` give the count
including the anchor and the last relative pressure. The driver sets
`partialSurfaceWarning` when all three conditions hold.

- `postWindowRouquerolOverhang`, the maximum $g$ divided by its anchor value, is at least 1.10.
- `postWindowBETExcess`, the maximum measured loading divided by the BET prediction at the same pressure, is at least 1.10. This ratio has a floor of one.
- `postWindowSlopeRatio`, the least-squares slope of $y$ against $x$ divided by the fitted slope, is at most 0.75. It is null unless the scan includes at least five distinct pressures and reaches 1.2 times the anchor pressure.

These thresholds screen for systematic excess uptake. Heterogeneous sites
and cooperative filling can both affect the extrapolation. A missing slope
leaves the warning off even on heterogeneous surfaces. The warning changes
neither `betStatus` nor the fit, its uncertainty or production stopping.

After three consecutive complete checks with the same non-valid status,
automatic production can end with the result that the isotherm has no BET area.
`terminationReason` is then `NoMonolayerPoint` when windows pass and none of
them contains a maximum of $n(1-x)^2$, as in the status, and `NoValidBETWindow`
when no window passes. `productionConverged` is `false` in both cases, because
there is no area whose precision could reach the target.
A check counts if the isotherm has no BET area and no isotherm at the edge
of its 95% confidence interval has one either (`noBETWindowWithinError`). Every
leave-one-out isotherm of the block jackknife gives two of these: its deviation
from the pooled isotherm, in both directions, scaled to that interval. Loadings
far below a window can therefore have a large error, as long as no window
depends on them, and a block need not be connected by itself.
Automatic equilibration must have succeeded if enabled. An explicit loading
target still applies at every requested pressure and temperature.
TMMC also requires the same estimator throughout the three checks, agreement
between sampling pathways and an adequate upper boundary. Crossing, overlap
and increment precision checks must still pass before this stop. Until the
third check all windows continue. After it only the windows that fail one of
these checks do, and idle threads run helpers for them.

To schedule extra samples, the driver differentiates the fixed-window
area with respect to each log probability increment. It combines the signed
contributions across the fit window before multiplying by the increment
error. The first precise fit still requires a confirmation batch. If the
driver cannot identify contributing increments, all walkers at that
temperature resume.

An area that has passed its test is judged again at every later check. If its
error rises above the target, the test is withdrawn and its windows are
waited for again. A judgement can change only with new samples, so the
windows of the area continue while other windows hold the run: every window
with an increment that still contributes more than its share of the target,
which is the target divided by the number of increments. Below that share for
every increment, the errors of all increments together cannot reach the
target. The run does not wait for these windows, and ends as soon as the
windows that are needed have passed.

A window that continues uses a thread that a helper could have had. The
driver compares the two on one scale. A window that needs sampling counts
with its score divided by the number of trajectories it has. A paused window
counts with its estimated part of the error of the area, divided by the
target. The largest values receive the threads, and a walker precedes a
helper of equal value because its samples count from the first one. The
windows of the area therefore keep a few threads while the error is close to
the target, and return them to the helpers as it falls.

At every pressure where the loading misses its precision target, the
driver estimates how much each increment contributes to the uncertainty.
Changing the increment from \f$N\f$ to \f$N+1\f$ shifts the log weights
of all states above \f$N\f$. The sensitivity of the mean loading is
therefore \f$\sum_{k>N}(k-\langle N\rangle)\Pi(k)\f$ at that pressure.
The driver multiplies this sensitivity by the increment's jackknife error.
It resumes all walkers covering the increment if the product exceeds the
absolute loading error target divided by the number of increments.
This keeps dilute states sampling even when a dense window also needs
more crossings. The estimate only guides scheduling. The convergence
test still uses the jackknife error of the full reweighted loading.

When fewer primary walkers need to run than there are worker threads,
`TMMCAdaptiveWalkers` can use spare slots for extra trajectories at the
same temperature. It prioritizes windows with larger estimated contributions
to the requested errors relative to their targets. Once precision is met,
HybridTM shares spare slots equally among windows still failing other checks.
Neighbours active only for exchange receive no helpers. Each helper starts
with the target's configuration, frozen bias and a separate random stream.
Its crossings count for the crossing requirement of its window, described
below. Its samples count only after it has passed the fixed-bias crossing
test itself: until then it can still be in the packing of the walker that it
was copied from. The driver discards every warm-up batch through the one in
which the helper passes. Starting a helper requires at least two batches
remaining.

Only subsequent complete batches enter the pooled TMMC estimates and visit
histogram. Each trajectory contributes consecutive samples to equal-duration
jackknife blocks. Per-walker files, property averages and individual
coverage checks still refer to the primary walkers. The JSON `output.tmmc`
records `helperAssignments`, `helperWarmupSteps` and retained `helperSteps`.
The files `tmmc/helper_statistics_w<ID>.parallel_tmmc.txt` give the
additional chain rows and visits grouped by the target's global walker ID.
Helpers use additional memory and CPU time within the same thread limit.

Set `TMMCAdaptiveWalkers` to `false` for a control with balanced splits,
no group transfers, no early equilibration pauses and no production helpers.
The thread limit, automatic production checks and primary pauses still apply.

All walkers at that temperature resume if the range misses too much of
the loading or if a failed check cannot be traced to specific increments.
This includes a BET fit that needs a confirmation batch but has no
dominant error contribution. It also includes a chain with a missing
increment, for which no BET area exists. If an increment is missing at two
successive checks, only the windows that contain it or fail another check
continue, and spare slots go to the windows with the missing increment.

The following checks must pass together.

- Each window is crossed four times in production, and its walker measures
  every increment in both directions. The crossings of the helpers count, as
  in the test during equilibration, if at least two walkers have crossed or
  the walker of the window has made all four itself. One walker can need
  longer than the whole run in a dense window.
- Shared increments across walkers agree to within 0.5 natural log units.
  A mixed run also checks both paths per walker and in the pooled data,
  with the counting-noise screen below.
- The pooled distribution is connected in the full sample and every
  leave-one-block-out estimate. The jackknife error of each increment is at
  most 0.5 natural log units.
- Exceptions to these two limits are increments that cannot change the
  requested results, see below.
- All enabled precision targets pass. At every requested pressure, the
  probability at the upper molecule count must be at most 0.0001.

Increments close to the ceiling are the slowest to sample in a dense
framework, and those above the loading at the highest pressure hardly
affect any result. An increment from \f$N\f$ to \f$N+1\f$ that is off by
\f$d\f$ multiplies \f$\Pi\f$ at every higher \f$N\f$ by \f$e^d\f$. For each
increment above a limit the driver takes its error or the difference
between walkers, whichever is larger, and computes the change of the
loading at every pressure in the least favourable direction. It accepts
such increments as long as their changes add up to at most 1% of the
loading at each pressure, or to the loading target if that is stricter,
and to at most the BET target for the BET area. The other increments keep
their windows running. In each production check, `uncertainIncrements`
lists these, `negligibleIncrements` the accepted ones, and
`negligibleLoadingChange` and `negligibleBETAreaChange` give the combined
relative changes. `walkersWithoutCrossings` lists the windows that still
need crossings. A window also keeps running while one of its own
increments is unmeasured. The counts of its walker and of its helpers
are taken together for that: the walker of the last window can stay
below the top of its window for a whole production, and the step that
only its helpers take is not waited for. The final report warns about
poorly converged increments only if they matter, and otherwise gives
their effect on the loading.

The warning names the molecule counts of these increments and the
pressures at which the loading depends on them: the stretches of the
isotherm where they can change the loading by more than the limit, each
in its least favourable direction. Increments that stay within the limit
by themselves were left over because the accepted ones had used it up.
For those the warning gives their largest change and its pressure
instead. With a BET area, the section on the loading errors then tells
for each stretch whether it lies below, in or above the BET window. In
argon on MRT at 87 K the increments out of 76 to 82 molecules matter
between 1.4 and 2.7 Pa, three decades below a BET window of 1723 to
5711 Pa. `isothermSupport[]` records `poorlyConvergedIncrements`,
`poorlyConvergedPressuresPa`, `poorlyConvergedLoadingChange` and
`poorlyConvergedLoadingLimit`, and `bet[].loadingErrors` lists each
stretch with its `position` (`belowWindow`, `insideWindow` or
`aboveWindow`) in `poorlyConvergedIncrements`.

Raw pathway differences remain in `pathways`. A mixed-path difference
can block production when both direct rows have at least 64 trials, both
direct acceptance sums reach 16, and the difference exceeds both 0.5 and
twice the square root of the sum of reciprocal directional acceptance
weights along both paths. This screen approximates counting noise.
The block jackknife tests the requested precision targets.

An isolated block can miss a rare transition even when every jackknife
estimate is connected. `allBlocksConnected` reports this diagnostic. Only
gaps in the full sample or a leave-one-out estimate prevent the precision
checks. `unsupportedIncrements` lists the lower molecule counts of those
gaps. The driver extends their owning windows, subject to the usual
exchange-neighbour and independent precision checks.

A gap at the top of the range can last. Production holds the range of
equilibration, and near full pores the walkers may not take a step for the
rest of the run. With CBMC of argon in FAU at 87 K one run in sixteen had
kept a range of 133 atoms. In 390,000 production cycles its walkers tried
the insertion at 131 atoms 938,000 times with summed acceptances of 0.9.
They were at 132 atoms once and never at 133, and the run had no BET area.
For integer chains the attempts bound such a step. The insertion is
accepted at most as often as would have given 16 more counts than were
found. The deletion from the next loading is the measured one if it has 16
counts, and otherwise at least as likely as the deletion from the loading
itself. Every further loading is taken to be less probable by the same
factor. If all loadings above the lowest gap then change the loading by
less than the range may miss (0.01 % of the loading by default) at every
pressure, and no scout from the empty pores reached a higher loading, the
results end at the loading below that gap. Two checks in a row have to
find the same end. For that run the limit of the step was 0.12 and that of
the loading 0.005 %, and the results end at 131 atoms.

The range, the windows and the counts stay as they are. The pooled
estimates, the BET area and the isotherm files leave out the loadings
above the end, and a window that holds the end is crossed between its
lowest loading and the end. `productionEnd` gives the loading, the
attempts at its step (`trials`), the summed acceptances of the insertions
(`up`) and the deletions (`down`), the limit of the step at the reference
fugacity (`logRatioLimit`) and that of the loading (`missingLoading`).
Each check gives the loading as `resultsEnd` and the limit as
`maxMissingLoading`, and `productionEndChecks` lists the checks that
proposed an end. The limit is judged again at every check, and one above
the allowed change keeps production running. If the walkers take the step
after all, with summed acceptances of 16 or more, the results cover the
whole range again (`lifted` in `productionEndChecks`). The crossings of the
window that held the end then start anew, and that loading is no end again.
A chain of fractional states has many links to the next loading, and the
attempts at one of them do not bound the step: its range is left as it is.

Three successive checks with connected full and jackknife estimates
stop production early if the missing loading exceeds its limit by more
than three jackknife errors at each check. An adaptive HybridTM range is
then extended by what the production counts ask for, with the same rule as
in equilibration, and the run goes back to equilibration at the cycle where
that ended. Only the windows that hold the old end, and those that share the
longer range with them, are explored and tested again. The others keep their
bias, the test that they passed and their counts. The next production starts
without samples. The range does not return to the end that was too low by an
extrapolation, only when the attempts at the next loading show that it does
not fit. `insufficientRanges` lists the ends that were too low (`maximum`),
with the new one (`extendedTo`), the cycles of both stages and the last check
of that production. For CFCMC of nitrogen in MFI at 77 K the counts of an
unrelaxed packing had shortened the range from 200 to 182 molecules, which
made the loading at \f$P_0\f$ 2.2% too low. Production found that after
130,000 cycles, and the range went to 196 molecules.

The run stops with a message, and `productionRangeInsufficient` and
convergence tell so, when the range cannot be extended: for a fixed range,
at its largest allowed maximum, or when less than a tenth of the limit of the
equilibration is left. Such a run needs a larger ceiling or limit and a new
equilibration.

Check `output.tmmc.productionConverged` before using an automatic result.
A run that reaches the cap with failed checks writes diagnostics and sets
this flag to false. `productionChecks` gives the last checks per temperature
and `productionTravel` gives cycles and crossings per walker, with the
crossings of its helpers as `helperCrossings` and the number of helpers that
crossed as `helpersThatCrossed`. In each check,
`maxRelativeLoadingErrorPressurePa` gives the pressure of the largest
relative loading error. `loadingErrorIncrements` lists the lower molecule
counts of the increments selected across all failing pressures.
For BET stopping, inspect `betValid`, `betWindow` (relative pressure),
`betArea` and `betAreaError` (m²/g), `betRelativeAreaError`,
`betRelativeChange`, `betConsecutivePasses` and `betConverged`.
`betErrorIncrements` lists the increments selected for more sampling.
`betContinuedIncrements` lists the increments that still contribute more than
their share after the area has passed, and `continuedWalkerIds` the walkers
that continue for them without being waited for. `walkerIds` and
`walkersToExtend` refer to the walkers that the run waits for.
`productionCheckHistory` retains the checks across binary restarts.
Restarts use the saved targets. RASPA 3.1.0 checkpoints resume with fixed
production lengths.

Increase the
upper bound if `isothermSupport.ceilingPressuresPa` lists pressures.
These are the pressures at which the loadings beyond the range would change
the loading by more than the limit, by the same test as in production: an
estimate that exceeds the limit by less than its own error is not listed.
`isothermSupport.maxMissingLoading` and `missingLoadingError` give the
largest estimate over the pressures and its error, as fractions of the
loading. For results that end below the range, `isothermSupport.resultsEnd`
gives their last loading and `maxMissingLoading` the limit from the attempts.
Longer sampling alone cannot correct a truncated range. For a disconnected
distribution the isotherm files give `nan` for loadings and errors and the
driver skips BET and coexistence calculations. If only uncertainty is
unavailable, the files retain the loadings and give `nan` for errors.

The following diagnostics appear under `output.tmmc`.

- `productionCheckHistory` contains the automatic checks for each
  temperature in cycle order. At the pressure of largest relative error,
  `dominantLoadingIncrement` gives the lower molecule count and the largest
  product of sensitivity and increment error, in molecules. This estimate
  ignores covariance between increments. It is null when no positive
  contribution is available.
- `missingLinks` lists gaps per temperature before any direct CBMC fallback.
  Each entry in `coverage` also lists the gaps for that walker. The pair
  `N` and `lambdaBin` identifies the lower end of the link. The flags
  `missingForward` and `missingReverse` identify the unsupported directions.
- Each entry in `windowTravel` includes `failedCrossingTests` with the cycle,
  window bounds, test duration and crossings for each failed fixed-bias
  test, and whether the walkers passed every link in both directions
  (`everyLinkPassed`), including failures before window subdivision or a grid update.

The checks do not detect a metastable basin missed by every walker.
Compare independent seeds and inspect the filling region before relying
on a BET fit. The relative error target applies to the equilibrium loading.

## Errors

The error bars of \f$\ln\Pi\f$, and of everything derived from it, come from
the blocks of the production stage. At each automatic check the driver
regroups consecutive snapshots of each walker's active cycles into the
requested number of blocks. For the *jackknife* estimate, \f$\ln\Pi\f$
is calculated again from the collection matrices with one block left out, for
each block in turn, and the spread of these results, corrected for the data they
share, is the error (the formula is given for the
[reweighted-histogram driver](\ref driver_reweighted_histogram)). A transition
that some of the blocks did not measure does not spoil the error this way. The
output still lists the increments of \f$\ln\Pi\f$ that were not measured in every
block because they are poorly sampled. The BET area is read again at the monolayer point of
each of these isotherms, so its error contains how far that point moves.

## Isotherms

Each temperature is solved from its own walkers. The distribution is exact at
the reference fugacity (from the reference pressure through the
Peng-Robinson equation of state) and is reweighted to any other,

\f[
\ln\Pi(N;\,f) = \ln\Pi(N;\,f_\text{ref}) + N\ln\frac{f}{f_\text{ref}} .
\f]

On a logarithmic grid of pressures three isotherms are written:

- the **equilibrium isotherm**, \f$\langle N\rangle = \sum_N N\,\Pi(N;f)\f$
  over the whole range;
- the **adsorption branch**, the average over the low-density peak only,
  which is the metastable state followed when the pressure is raised;
- the **desorption branch**, the average over the high-density peak only,
  followed when the pressure is lowered.

Where \f$\Pi(N;f)\f$ has one peak the three coincide. Where it has two, the
branches separate and trace the hysteresis loop around the equilibrium step.
The loop of a real experiment is narrower than the two branches drawn this
way to the ends of their existence, because a real system leaves a metastable
state by nucleation before it becomes unstable.

Because temperatures are solved separately, potentials that depend on the
temperature are allowed, unlike in the
[reweighted-histogram driver](\ref driver_reweighted_histogram).

## Vapour-liquid equilibrium

For a fluid in a box the fugacity at which the vapour and liquid peaks of
\f$\Pi(N)\f$ have equal area is found by bisection. The peak positions give
the saturated densities. The saturation pressure follows from the
normalization: the empty box has
\f$\Pi(0) = 1/\Xi\f$ and \f$\beta p V = \ln\Xi\f$, so

\f[
\beta\,p\,V = -\ln\Pi(0;\,f) .
\f]

This is exact when the macrostate range starts at zero, which is the reason
to set the minimum to zero for such a calculation. The flat-histogram walk
crosses the gap between vapour and liquid by construction, so no special
starting configuration is needed, in contrast to grand-canonical sampling at
one state point.

## Things to check

- **Coverage.** The combined output lists the macrostates visited by each
  walker. Every state of every window must have been visited for the stitched
  distribution to be reliable.
- **The upper bound.** The maximum number of molecules must comfortably
  exceed the liquid peak (or the saturation loading); otherwise the isotherms
  saturate artificially.
- **The number of windows.** More windows shorten the equilibration, but each
  window must still be crossed many times.

## Limits

- Use one system with one tracked adsorbate.
- For permanent bond dipoles, use Ewald electrostatics. Window exchange
  supports a bulk system or a rigid framework. Walkers at the same
  temperature share the physical λ grid and keep their own biases.
- Binary checkpoints preserve the windows, exchange counters, active walkers,
  helper trajectories, block data and travel tests. Use `WriteBinaryRestartEvery` to save them
  and `RestartFromBinaryFile` to resume. A HybridTM equilibration that reaches its cycle limit
  before every window has passed stops the run and always leaves a restart file. To continue it, set
  `RestartFromBinaryFile` to `true` and `TMMCMaximumEquilibrationCycles`, or `NumberOfEquilibrationCycles`
  itself, to a number above the old limit (2,000,000 for `"auto"`). The equilibration stays automatic.
  The new limit does not affect an equilibration that has already converged. It does count for a production
  that finds its range too low and goes back to equilibration. A run of an earlier version that ended with
  that message can go on from its restart file in the same way, with the limits of the input.

## References

- J.R. Errington, *Direct calculation of liquid-vapor phase equilibria from
  transition matrix Monte Carlo simulation*, J. Chem. Phys. **118**, 9915
  (2003).
- V.K. Shen and J.R. Errington, *Determination of fluid-phase behavior using
  transition-matrix Monte Carlo: Binary Lennard-Jones mixtures*,
  J. Chem. Phys. **122**, 064508 (2005).
- D.W. Siderius and V.K. Shen, *Use of the Grand Canonical Transition-Matrix
  Monte Carlo Method to Model Gas Adsorption in Porous Materials*,
  J. Phys. Chem. C **117**, 5861 (2013).
- N.B. Wilding, *Critical-point and coexistence-curve properties of the
  Lennard-Jones fluid: A finite-size scaling study*,
  Phys. Rev. E **52**, 602 (1995).
