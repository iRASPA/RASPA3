# Binary ParallelTMMC on Linux

Use this experimental mode to sample the **joint molecule counts of two exchangeable adsorbates**.
It partitions an inclusive count rectangle into overlapping windows. Independent processes run
the native joint `MonteCarloTransitionMatrix` driver. Within a window, the initial walkers share
adaptive counts and freeze the same bias for production. Different windows and optional
additional walkers learn independent biases.

## Run the tracer example

Start with a Linux build of `raspa3` and Python 3.10 or newer. The
[noninteracting example](../examples/parallel/joint_parallel_tmmc/simulation.json)
uses no external framework, MBX or CUDA. From the repository root with `raspa3` on PATH, run

```bash
binary=$(command -v raspa3)
case_dir=$(mktemp -d)
cp examples/parallel/joint_parallel_tmmc/*.json "$case_dir/"
(cd "$case_dir" && RASPA_DIR="$case_dir" "$binary")
python3 tests/joint_parallel_tmmc.py --binary "$binary"
```

The test runs fresh cases, checks accepted move records and compares the reweighted grid to
the product of two independent Poisson laws truncated to the specified count rectangle.
The example has 100 windows, 900 possible count pairs, 180 neighboring pairs and 81 interior
four-window intersections. Each production walker attempts 400 × 50 moves.

## Choose the grid and process budget

Specify the two axes in `Components` order. Give each adsorbate explicit integer
`MinMacrostate`, `MaxMacrostate` and an initial `CreateNumberOfMolecules` in range.
The coordinator clamps each initial count to the window bounds. Packing can still fail.
Use one system, a single temperature, a fresh directory, positive production cycles and
a fixed schedule. The following keys are a subset of the complete example.

```json
{
  "SimulationType": "ParallelTMMC",
  "JointTMMCWalkers": 1,
  "NumberOfWindows": [10, 10],
  "JointTMMCOverlap": [2, 2],
  "JointTMMCMaxWorkers": 6,
  "JointTMMCStepsPerCycle": 50,
  "JointTMMCTrackCrossings": true,
  "UseTMMCBias": true,
  "WriteBinaryRestartEvery": 0
}
```

| Field | Meaning |
| --- | --- |
| `JointTMMCWalkers` | Enables binary parallel mode. Set 1–64 walkers **per window**. Omit to retain the upstream scalar driver. |
| `NumberOfWindows` | Two positive counts. Omit or use `[1,1]` for a single pooled window. |
| `JointTMMCOverlap` | Shared integer count values on each axis. For a split axis of minimum core width *w*, choose 1 to *w* − 1. The default is max(1, floor(*w*/5)). Use 0 on an unsplit axis. |
| `JointTMMCMaxWorkers` | Cap on sampling processes. Defaults to the walker count. All walkers in a window must fit at once. Coordinator processes are additional. |
| `JointTMMCStepsPerCycle` | Positive fixed move budget per cycle. Required for axis feedback. Otherwise standard cycle lengths apply. |
| `JointTMMCTrackCrossings` | Opt in to per-walker directed counts and a sparse event log in production. |

Core widths differ by at most one value. The earlier cores get any remainder. For odd overlaps,
the higher-index window extends one more value toward its neighbor than the lower-index window does.
Denser initial windows start first. Window and walker indices determine the streams for a fixed
`RandomSeed`, independently of completion order.

Run from the directory with `simulation.json`. Keep inputs self-contained. The driver copies
top-level `.json`, `.cif`, `.dat`, `.def`, `.nrg`, `.pes`, `.grid` and `.cube` inputs (plus any
local relative `ForceField` or `MBXSettingsFile` paths) into private worker directories. Each worker
uses one thread. The dispatcher uses Linux process spawning, `/proc/self/exe` and local sockets.
For GPU applications, bind the job to the intended GPUs via `CUDA_VISIBLE_DEVICES`. Concurrent
windows and pooled walkers cycle across the visible device list. For distinct grids on different GPUs,
launch them in separate directories. Budget memory for all concurrent worker processes (coordinators
release their template `System` before spawning workers).

## Allocate additional walkers to undersampled windows

Add the following top-level object to the tracer input to turn on bounded, round-based allocation.
Keep `JointTMMCTrackCrossings` enabled, set a fixed `JointTMMCStepsPerCycle` and split at least
one axis. All six controls are required positive integers. Omitting this object keeps the fixed schedule.

```json
{
  "JointTMMCAdaptiveWalkers": {
    "MaxRounds": 2,
    "WalkersPerRound": 10,
    "CyclesPerWalker": 5,
    "MaxExtraWalkersPerWindow": 2,
    "MinSharedVisitsPerHalf": 2,
    "MinRoundTrips": 1
  }
}
```

The example settings illustrate a short diagnostic. The initial pass runs the usual
`JointTMMCWalkers` synchronized walkers per window. After each complete pass, the coordinator
ranks windows by two measures from production.

- Each shared interface needs at least one identical count pair on both sides. For each trajectory
  take the smaller of its first- and second-half visit counts at that pair. Sum these minima within
  each window. Take the smaller sum across the interface, then the best pair on that interface.
  The target for this score is `MinSharedVisitsPerHalf`. Repeated stays count as visits.
- Each nonconstant axis needs `MinRoundTrips` completed returns between its two endpoints.
  A walker must reach one endpoint, visit the opposite endpoint and return. Either end can be
  first. Two different walkers cannot complete a return together.

In the default allocation mode, every incident interface with no shared pair adds four priority points. Each interface and axis
also adds its fractional shortfall below target. Divide the sum by one plus the number of helpers
already assigned to the window and break ties in row-major order. Assign one new walker to each
of the highest-ranked eligible windows, up to `WalkersPerRound`. Reassess after that batch.
The process cap still applies. Allocation ends when targets are met, all remaining deficient
windows reach `MaxExtraWalkersPerWindow`, or `MaxRounds` batches have run.

By default each helper starts from fresh coordinates with the original window bounds, initial counts and
sampling reservoir. It repeats initialization and equilibration, then samples `CyclesPerWalker`
production cycles at its own frozen bias. Budget for this additional warmup. With the settings
above, at most 20 helpers run, adding at most 100 production cycles across the grid.

Inspect `rounds`, `helpers`, `stop_reason` and each window's `total_visits` in `grid.json`.
The original `visits` counts only the initial pass. Neighbor and corner diagnostics pool observed
states by window. WHAM keeps separate normalizers for the initial window ensembles followed by
the helpers in launch-list order. Each helper stores its own files in `helper-N`. If the observed
ensemble graph remains disconnected despite a connected pooled grid, the driver reports
`disconnected_ensembles` and withholds the distribution.

These targets measure coverage. Choosing more samples from the same observations used in a
final estimate can introduce selection bias. For quantitative estimates, validate with independent
fixed-budget runs and check time blocks, initial conditions and the unvisited count range.

## Transfer configurations across weak interfaces

Use `InterfaceSampling` inside `JointTMMCAdaptiveWalkers` to start helpers from recorded
coordinates. The example targets the second component (axis 1). All indices follow
`Components` order. The multipliers below are test values. Use 1 for either multiplier
to leave that setting unchanged.

```json
{
  "JointTMMCAdaptiveWalkers": {
    "MaxRounds": 2,
    "WalkersPerRound": 10,
    "CyclesPerWalker": 20,
    "MaxExtraWalkersPerWindow": 2,
    "MinSharedVisitsPerHalf": 2,
    "MinRoundTrips": 1,
    "InterfaceSampling": {
      "PriorityAxis": 1,
      "SwapMultiplier": 3.0,
      "FugacityMultiplier": 3.0
    }
  }
}
```

This option requires nonzero equilibration, a rigid host without mobile framework atoms or tethered
protons, a split priority axis (0 or 1), a positive `SwapProbability` or `SwapConventionalProbability` on that
component and explicit `JointTMMCFugacityScales`. The latter can be arrays of ones. Both
multipliers must be finite and at least one. Keep a separate hold period for equilibration at
the learned bias when using `JointTMMCAxisBias`.

**Recording.** Each worker keeps up to five guest configurations under `tmmc/`. For each
face, it saves the first production visit and replaces it with the first visit in the
second half if available. The fifth file records the terminal state. The
`handoff.json` manifest stores the production step and the two molecule counts.
Only completed workers from earlier rounds can supply a configuration.

**Choosing a direction.** For every weak interface the dispatcher considers both directions.
It favors the requested axis, gaps between connected components and donors that repeatedly
visited a count pair poorly sampled by the recipient. Repeated allocations lower priority.
A seed-based tie break replaces the default row ordering for these directed candidates.
Each round assigns at most one walker per recipient and targets each interface at most once.
Remaining slots may address round-trip deficits without a directional shift.

**Starting a helper.** A neighbor can donate only a recorded configuration inside both
windows. Otherwise the helper uses its own window's latest terminal frame. The input
sets both `CreateNumberOfMolecules` values to zero. The worker checks the loaded guest
coordinates before the first move. It starts a new random stream, repeats initialization
and equilibration and collects a new production histogram. No transition, visit or
round trip is credited for the handoff itself. The donor keeps its original trajectory.
Coordinates can induce correlations between trajectories, so use independent grid repeats
for uncertainty estimates. The tested framework is rigid. No framework coordinates,
learned biases or binary checkpoints are transferred.

**Sampling and reconstruction.** All helpers multiply the priority component's swap
weight, which controls both insertion and deletion proposals. On the targeted interface
axis, a helper multiplies the recipient's local fugacity to approach higher counts or
divides it to approach lower counts. Other partial fugacities remain unchanged. The
underlying reservoir in the parent input remains the reconstruction target. Each helper
enters WHAM with its actual log fugacity ratios and its own frozen bias. Use the recorded
`sampling_partial_Pa` to audit this correction.

For each helper, `grid.json` records the receiving window, source, target neighbor, axis,
initial counts, source step, file and log fugacity ratios. A source equal to the recipient
indicates a local continuation. A target neighbor equal to the recipient indicates no
directional shift. Compare the source file with `joint-start/coordinates.json` and
`joint-start/loaded.json` in the helper directory. Pooled interface coverage alone cannot
establish mixing or thermodynamic convergence.

## Exchange neighboring configurations before production

To add two blocks of pre-equilibration before the usual initialization and equilibration,
merge this top-level object into a binary grid input.

```json
{
  "JointTMMCReplicaExchange": {
    "Enabled": true,
    "Rounds": 2,
    "CyclesPerRound": 8,
    "FirstAxis": 1
  }
}
```

Choose a split `FirstAxis` (0 or 1 in component order), one primary walker per window, a rigid host
without mobile framework atoms or tethered protons, `JointTMMCTrackCrossings: true`, a positive fixed
step count per cycle and positive final equilibration. Both block counts must be positive integers. Omit the object to skip the
extra blocks. Set `Enabled` to `false` to run the same blocks and checks without swaps.

Each block advances all windows at their sampling fugacities with the TMMC bias disabled.
After a barrier, the coordinator visits both parities of the first axis and then both of
the other axis. The starting parity alternates by round. Each pass pairs disjoint neighbors.
Only the current endpoints can move. Both count vectors must fit both windows. For endpoints
x in i and y in j, the log acceptance ratio is
`(N(y) - N(x)) · (log f_i - log f_j)` at common temperature and Hamiltonian, with
component fugacities f. The acceptance probability is the smaller of 1 and the exponential
of this log ratio. An accepted pair exchanges both configurations. A configuration can move
again in a later pass. The final permutation supplies exactly one start to each next worker.

At one shared count along the split axis and equal fugacity on the other axis, eligible
pairs have unit acceptance. Check eligibility as well as acceptance. The usual initialization
and equilibration still run after the last block. Only subsequent production sampling enters
the grid statistics. Neither the preparatory blocks nor the swaps count as physical crossings,
production visits or samples for stitching. Adaptive helpers still use the separate interface
handoff mechanism.

Inspect `exchange.stages` in `joint-tmmc/grid.json` for per-axis checks, eligible and accepted
counts, ordered pair decisions, and the source permutation relative to each block.
Compare `exchange-<round>/window-<id>/tmmc/face-4.json` with the destination worker's
`joint-start/loaded.json` to verify the actual coordinates. Grid connectivity alone does
not establish equilibration.

## Bias and sampling reservoirs

In binary `ParallelTMMC` (`JointTMMCWalkers`), `JointTMMCCenterBias` defaults to `true`, shifting
the minimum bias to zero before capping each histogram update so repeated normalizations cannot
saturate `maxBias`. Set `"JointTMMCCenterBias": false` explicitly only to keep the stored bias in
the gauge of uncentered standalone `MonteCarloTransitionMatrix` updates: the cap is counted from
the lowest bias there too, so that the offset of the normalization no longer uses up the range.
CFCMC fractional swaps and volume moves are rejected because the 2D macrostate matrix tracks integer molecule counts at fixed box volume.
To replace the default feedback, add the example's `JointTMMCAxisBias` object.

```json
{
  "SampleTMMCEvery": 1,
  "NumberOfEquilibrationCycles": 80,
  "JointTMMCAxisBias": {
    "InitialGain": [0.7, 0.85],
    "FinalGain": [0.045, 0.05],
    "SlopeLimit": [2.25, 1.65],
    "HoldCycles": 20
  }
}
```

Each pair has one value per axis in [1e-8, 30]. Final gains cannot exceed initial gains.
Both adaptation and the subsequent hold must contain a positive integer number of
`SampleTMMCEvery` intervals. In this example, 60 adaptive updates precede 20 hold cycles.
Initialization counts are discarded before this feedback begins. Each interval pools walker
histograms before updating the two count marginals. The algorithm subtracts the marginal
occupancy fraction times a geometrically decaying gain, bounds adjacent log-bias differences
and shifts each minimum to zero. The sum of the two biases is capped at the matrix maximum.
Axis feedback always centers its own values. The production matrix and histogram start empty
after the hold. The adaptive estimator uses histogram feedback, distinct from the scalar
driver's HybridTM. Replica exchanges finish before axis feedback begins.

For an optional sampling ladder, set `JointTMMCFugacityScales` to two arrays of positive
multipliers, one entry per window along each axis. This requires positive parent pressure,
positive mole fractions summing to one and explicit unit fugacity coefficients. Each window
uses scaled partial pressures, so its total pressure can differ from the target. For count pair
*n* and window *i*, the WHAM weight is proportional to

```text
exp(bias_i(n) + sum_k n_k log(scale_i,k))
```

The unscaled parent defines the reconstruction target. The code subtracts a window-specific
constant from the log weight for numerical stability. Large contrasts require narrower windows.

## Read the output

- `joint-tmmc/grid.json` records bounds, seed, launch order, exit status, shared visits,
  four-way intersections, connected components and largest component. Only successful
  windows enter the component count. Two neighboring windows must visit the same **pair**
  in production to share an edge.
- `joint-tmmc/distribution.csv` contains probabilities normalized on observed support, as
  `probability_on_observed_support` and as its natural logarithm
  `log_probability_on_observed_support`. Use the logarithm for reweighting: over a subdivided
  grid the distribution spans more than a double holds, and the probability of a state far
  below the most probable one is written as 0. For the same reason `grid.json` has
  `log_normalizers` next to `normalizers`.
  The driver writes it only after every window succeeds, the observed graph connects
  and the WHAM iteration converges. Inspect `status` even after a zero exit code.
  `disconnected` and `wham_iteration_limit` withhold the distribution. A failed worker
  produces an incomplete grid and the grid run fails. Check the affected `walker.log`.
- A single window writes `joint-tmmc/summary.json` and `joint-tmmc/tmmc_statistics.txt`.
  Multiple walkers in a grid use this same layout under each `window-r-c` directory.
  The collection matrix, histogram and energy sums are pooled only within a window.
- With tracking enabled, each worker's `tmmc/crossings.csv` records directional departures
  and first- and second-half visits. `tmmc/travel.csv` records the one-based production step
  and source and destination state indices for accepted changes. Repeated stays have no
  event. The header of `crossings.csv` records full endpoint traversals on each axis.
  Divide each walker's traversal count by two and round down for returns. The buffer flushes at 4096
  events. The final CSV names are published at the end of production.

Full grid connectivity establishes overlap of observed counts only. Check repeat visits,
time blocks, endpoints, bidirectional moves and independent runs before interpreting a
physical loading. This mode supports fresh runs at one temperature with two exchangeable species.
It has no restart or automatic stopping criterion based on loading uncertainty.
