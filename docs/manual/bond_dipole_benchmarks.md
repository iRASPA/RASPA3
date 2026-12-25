# Bond dipole benchmarks and validation
\page bond_dipole_benchmarks Bond dipole benchmarks and validation

Start with the [runnable examples](../../examples/advanced/9_bond_dipoles/README.md)
to check a new build. For performance comparisons, run one benchmark at a
time and keep the build configuration, hardware and inputs identical.
The tables below record measurements from different stages of development.
Each comparison uses the reference described next to it.

The historical measurements use [direct polarization](potentials/polarization.md).
The benchmark varies the permanent sources of the electric field.
Including the reciprocal guest field still gives a single response at each
polarizable site. The MD benchmark uses `--direct-polarization` to switch
this response on or off and reports the setting as `direct_polarization`.
The `--guest-field` option selects the guest contribution to the field.

To check mutual polarization on the classical CPU engine, run

```sh
python3 tests/benchmark_bond_dipoles_md.py --device Direct --mutual-polarization \
  --mixed-group Flexible --stability --steps 100 --restart-tail 25
```

Here `Direct` names the CPU force engine. To run the same checks on a
resident GPU, replace `--device Direct` with `--device Metal`,
`--device OpenCL` or `--device CUDA`. The benchmark uses a test Thole
parameter of 0.39 and solver tolerances of 1e-10 on the CPU and 1e-7
on the GPU. It checks solver diagnostics and the restart trajectory
for NVE, NVT, NPT and NPTPR. For longer pressure-controlled runs, add
`--unit-cells 2 2 2 --molecules 32` to preserve the guest density while
leaving room for the cell to contract above twice the neighbour-list radius.
Use `--charges-only --molecules 32 --restart` in place of
`--mixed-group Flexible --stability` for a bulk box without permanent dipoles.

- [Monte Carlo](#monte-carlo)
- [Walker memory and scheduling](#walker-memory-and-scheduling)
- [GPU dynamics](#gpu-dynamics)
- [Bulk direct polarization](#bulk-direct-polarization-without-permanent-dipoles)
- [Resident framework measurements](#resident-framework-measurements)
- [Resident mixture energies](#resident-mixture-energies)

## Monte Carlo

To measure MC costs locally, run
`python3 tests/benchmark_bond_dipoles.py --molecules 128` from the
repository root after building `build/app/raspa3`. It reports median
wall times and checks the running energies against full recomputation.
Add `--ewald-guest` to compare direct polarization with real-space and full Ewald guest fields.
The latter reuses the permanent structure factors. A change to these sums
updates the field at every guest site. For large probe sets, RASPA batches
reciprocal rows into double-precision BLAS matrix products. Both paths
use the same reciprocal cutoff.
For [mutual polarization](potentials/polarization.md#monte-carlo), run
`python3 tests/benchmark_bond_dipoles.py --mutual-polarization --molecules 16 --cycles 20`.
The `mutual_polarization` array reports production counters for each
repeat. Compare `solves` with `screened` to measure the fraction of trials
that require a mutual solve. Add `--charges-only` to omit permanent dipoles.

To benchmark polarized CFCMC and CB/CFCMC swaps separately, run
`python3 tests/benchmark_bond_dipoles.py --fractional --ewald-guest --molecules 32 --cycles 120 --repeats 5`.
A lambda hop that changes only the van der Waals coupling leaves the
stored Ewald sums and induced fields untouched. Swap timings depend
on occupancy because the molecule count changes.

For adsorption, run
`python3 tests/benchmark_bond_dipoles_adsorption.py --cycles 1000 --repeats 5`.
This compares a rigid two-site guest carrying a 1 D bond dipole with
the same Lennard-Jones sites carrying opposite charges in MFI at 300 K
and 1 bar. The charge separation is 1.149 Å. Both models reproduce
the same net charge and dipole moment. Higher multipoles differ, so
the loading and acceptance rates can differ too. Each pair uses the
same seed and successive pairs alternate run order. The JSON lines
include production time, loading, swap counts and recomputed energy
drift. Pass `--baseline-exe PATH` to repeat the charge case with a
reference executable. Add `--baseline-bonds` if that executable
supports bond dipoles and you want to time both models on both builds.

To cover multiple guests, structures and pressures, run
`python3 tests/benchmark_bond_dipoles_adsorption.py --guest NH3 water --framework MFI FAU LTA --temperature 400 --pressure 50000 100000 500000 --cycles 1000 --repeats 3`.
Temperatures are in K and pressures in Pa. Each guest uses the
geometry and Lennard-Jones parameters of its point-charge example.
The converted dipoles are performance probes. Compare timings at
similar occupancy and check the reported swap counts before drawing
conclusions about cost per move.

To check the charge-only MC path against a reference build, run
`python3 tests/benchmark_bond_dipoles.py --charges-only --scaling 32 128 --cycles 80 --repeats 5 --baseline-exe "$BASELINE"`.
The two cases use CO₂ in a box with permanent charges alone and CO₂ in
charged MFI with direct polarization by the framework. Each case uses the same input on
both builds. The script alternates build order, checks recomputed energies
and reports the median of paired production-time ratios. On macOS and
Linux, `max_process_rss_bytes` includes startup, simulation and output.
For a memory sweep with dipoles, omit `--charges-only` and choose the
populations with `--scaling`.

To measure MC with full guest Ewald polarization at fixed population, run
`python3 tests/benchmark_bond_dipoles.py --reciprocal-only --scaling 32 128 256 --cycles 12 --repeats 3 --baseline-exe "$BASELINE"`.
Timings cover the entire production stage, including real-space work.
For a short large-system comparison, use
`--reciprocal-only --scaling 128 256 384 512 1024 --warmup-cycles 1 --cycles 2 --repeats 3`.
The ordinary MC benchmark splits the warmup between initialization and
equilibration, with any odd cycle going to equilibration. The default is
eight cycles. ParallelTMMC uses its own warmup schedule.

Set `RASPA_PROFILE_EWALD_FIELD=1` for a separate diagnostic run.
Each worker prints `EwaldField`, the stage, call count and elapsed seconds
to standard error at thread exit. The blocked calculation reports phase
preparation (`phases`), BLAS multiplication (`multiply`) and accumulation
of the three field components (`projection`). The neighbor energy loop
reports `neighbor_energy`. These timers cover the whole process including
warmup. They exclude coefficient packing and the small scalar gathers.
Unset the variable for production timing.

The CPU groups reciprocal rows by their extent along z to reduce zero
padding in matrix products. Permanent structure factors keep their original
wave order. Each worker caches two tiles of 1,024 probe sites and validates
coordinates, cell and wave limits before reusing phases. Larger systems
traverse the tiles in alternating directions and repack one panel for
each pair of tiles. The last two tiles can be reused on the next move.
The MC and MD drivers release the calling thread's electrostatic scratch
buffers when the outermost run ends. Other workers release theirs on exit.

When one molecule owns an entire coupling group, fixed-geometry λ moves
can reuse its unit reciprocal field if the grid, group spectrum and probe
coordinates still match. Widom insertion energies and coupling derivatives
can omit zero-coupling field targets. Their charges and bond moments still
contribute as sources. Accepted configurations retain the full fields.

ParallelTMMC and WHAM reuse the four phase tables and a trial structure
factor per worker. Each worker returns the scratch buffers after a
complete walker or helper task, before exchanges and checkpoints.
Accepted guest sums and electric fields stay with each system. Walkers
share identical fixed-framework coefficients after stage initialization.
A replica exchange recomputes them and retains the shared storage when
the coefficients still match. Mobile framework fields stay private.
At a checkpoint the drivers clear temporary phase tables and trial sums
left by replica exchanges or window changes. The accepted coefficients
retain their existing binary format. A run can resume with a different
number of workers. Ewald allocates new structure
factors for waves inside both cutoffs. The buffers can retain capacity
from a larger cell. The rigid host, energy, gradient and pressure paths
use the same reciprocal grid and ordering.

With full guest Ewald polarization and fewer workers than active
walkers, ParallelTMMC starts larger guest populations first. Each worker
takes one initial task before drawing further tasks from the queue.
For a single-temperature WHAM ladder with shared workers, successive
groups of pressures are assigned in alternating directions. Seeds,
restart records and histograms stay indexed by walker or replica.

### CBMC allocation and production measurements

The uniform rigid seed path stores a whole batch of orientations in a
contiguous array. Scoring and selection share views into this storage.
A retrace pins direction zero without drawing a rotation. Constrained
or chiral proposals and the specialized CO₂ generator retain their
existing geometry paths. The trial energy and log-weight buffers are
reused per thread. Intramolecular charge corrections evaluate the
reference coupling on the original coordinates.

The comparison used an Apple M4 Max and matched Release builds with
ThinLTO, before and after these changes. Each case started with 32 CO₂
molecules and used the full Ewald guest field. Allocation counts cover
calls to C++ allocation operators inside the production move dispatcher
over 100 cycles after ten warmup cycles. Production timing used separate
uninstrumented runs of 300 cycles and seven alternating pairs per case.

| Workload | Moves counted | Allocations before | Allocations after | Requested bytes saved | Cycles/s before | Cycles/s after | Median paired throughput ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| Translation, rotation and reinsertion | 3,200 | 45,784 | 18,120 | 73.7% | 179.56 | 180.11 | 1.0041 |
| With conventional and CBMC swaps | 2,000 | 24,770 | 10,083 | 69.2% | 693.79 | 694.66 | 1.0017 |
| CB/CFCMC | 2,000 | 22,891 | 9,943 | 59.6% | 693.66 | 694.33 | 1.0007 |
| CFCMC | 2,000 | 4,385 | 3,395 | 13.4% | 765.27 | 765.54 | 1.0002 |

Cycles per second use each build's median production time. The final
column takes the median of the seven individual speed ratios. Ratios
above one indicate higher throughput. Every paired range included
values on both sides of one. These runs show lower allocation traffic
with no clear change in production speed. The largest energy drift
was 1.55 × 10⁻⁹ K.
Fixed-seed controls reproduced both the accepted move counts and the
final recomputed energies. To repeat the timing comparison, select the
`ewald_direct_polarization` and `ewald_direct_polarization_swaps` rows of the first command
and both rows of the second.

```sh
python3 tests/benchmark_bond_dipoles.py --baseline-exe "$BASELINE" --ewald-guest --molecules 32 --warmup-cycles 10 --cycles 300 --repeats 7
python3 tests/benchmark_bond_dipoles.py --baseline-exe "$BASELINE" --ewald-guest --fractional --molecules 32 --warmup-cycles 10 --cycles 300 --repeats 7
```

## Walker memory and scheduling

Run `python3 tests/check_bond_dipoles_reproducibility.py` to check two
seeds for ParallelTMMC and WHAM. The test compares one worker, two workers
and one worker per walker. It resumes each 200-cycle run halfway through
production with a different worker count and verifies the reported count.
For each seed the move attempts and acceptances must match exactly.
Recomputed potential, Fourier and polarization energies must agree
within 10⁻⁷ K. Use `--seeds` to supply other integer seeds.

Add `--mobile` to use two replicas with flexible IRMOF-1, framework
and guest dipoles, the full Ewald guest field and hybrid MC. This short
test switches between one and two workers, resumes a 20-cycle run at
cycle ten and checks that host moves were accepted. It checks final
potential, Fourier and polarization drift against 10⁻⁶ K. These short runs
test state transfer and restart reproducibility. Use longer runs to
assess adsorption convergence.

To measure memory across simultaneous walkers, run
`python3 tests/benchmark_bond_dipoles.py --walkers 1 2 4 8 --molecules 64 --cycles 12 --repeats 3`.
Repeat with `--threads 2` to cap the number of workers sharing the same
workload. Each walker samples the same ParallelTMMC window from N to N+2.
The script checks the number of moves, seeds, window bounds and energy
drift for the run. It reports process peak RSS and production wall time
per attempted move across all walkers. These short runs measure resource
use and do not test isotherm convergence. Peak RSS includes all walker
state and cannot measure how much scratch remains after a run.

To measure worker scaling at fixed total work, run
`python3 tests/check_bond_dipoles_performance.py --worker-scaling --repeats 5 --baseline-exe "$BASELINE"`.
Eight walkers share one, two, four or eight workers. Each row gives
the aggregate moves per second and the median absolute deviation of
production times divided by their median (`relative_mad`).

For an automated comparison, save a reference executable with support
for guest polarization, fractional swap timers and parallel walkers.
Build both versions with the same compiler and flags. On an idle host run
`python3 tests/check_bond_dipoles_performance.py --baseline-exe "$BASELINE" --exe build/app/raspa3 > paired.jsonl`.
The script checks two fixed populations, CFCMC and CB/CFCMC, and two
and eight walkers on two workers. Add `--full` for 384 molecules and
an eight-worker run. Use `--walker-scaling` separately to compare
16, 32 and 64 walkers on two workers. This sweep holds the population
at 64 molecules initially and uses six production cycles per walker.
Each JSON line includes the raw paired times, candidate/reference
ratios and any failed limits. The default uses three
alternating pairs per case. Increase `--repeats` on a noisy machine.

The check fails for incomplete runs, inactive fractional stages or energy
drift above 10⁻⁶ K. It also fails when the median paired time ratio
exceeds 1.15 and the median production time increases by more than
10 ms. On Linux and macOS it checks for peak RSS growth above both
10% and 4 MiB. Adjust the relative limits with `--time-limit` and
`--rss-limit` (fractions). To register the default comparison with
CTest, configure a testing build with
`-DRASPA_BOND_DIPOLE_BASELINE="$BASELINE"` using an absolute path.
Run `ctest --test-dir build -R '^bond_dipoles_performance$' -V`.
Clear the cache entry to disable it.

For a small-system profile, use
`python3 tests/benchmark_bond_dipoles.py --scaling 12 --cycles 300 --repeats 5 --baseline-exe "$BASELINE"`.
At the same population, compare permanent dipoles alone with direct
polarization using either the real-space or the full Ewald guest field.
The `move_seconds` and `baseline_move_seconds`
entries report median production times for each move type. For rigid
translations, rotations and conventional swaps, the Ewald timer includes
any field computed alongside the permanent sum. Three-site trials with
charged sites and bond dipoles can reuse the same phases for both.
The Polarization timer measures the separate field and polarization work.
Pair-loop fields stay in the corresponding pair timers. Earlier builds
counted the separate polarization stage as overhead. Compare total
production time when the division of work between timers changes.

To compare fractional swap stages, run
`python3 tests/benchmark_bond_dipoles.py --fractional --ewald-guest --cycles 600 --repeats 5`.
The `fractional_stages` object gives median attempted and accepted counts
and seconds spent on polarization and Ewald work during insertion,
deletion and λ changes. Earlier builds included polarization in the
λ Ewald timer. Compare total production times across that change.
When the fractional molecule is the only member of its derivative
group, a change in Coulomb scaling can reuse the stored group sum.
Shared groups use the ordinary Fourier difference.

Run `python3 tests/validate_bond_dipoles_sampling.py --mixture-cycles 1000 --cycles 10000`
to test CO₂ and methane adsorption in rigid and flexible IRMOF-1, then
compare polarized CO₂ in a box using ParallelTMMC and WHAM at 320 K.
The flexible host must accept hybrid MC trajectories. The comparison
requires connected sampling and tests 11 fugacities from 0.6 to 1.8 MPa.
The loading tolerance is the larger of 0.05 molecules per cell and
three times the quadrature sum of the two reported errors. This is a
regression check using example force fields with added dipoles and
polarizabilities. The parameters have no experimental calibration.

To compare the 25/75 CO₂/methane mixture at several pressures, run
`python3 tests/validate_bond_dipoles_sampling.py --cases rigid flexible --mixture-pressures 3e5 1e6 2e6 --mixture-repeats 3 --baseline-exe "$BASELINE"`.
Pressures are in Pa. Each pressure uses the same sequence of seeds
for both builds, alternating the execution order. Each JSON record
includes both component loadings, accepted swaps, energy drift and
the median paired ratio of current to baseline production time.

## GPU dynamics

For GPU dynamics run
`python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL`
or specify `--device CUDA` on an NVIDIA machine. The benchmark requires
resident steps, compares energies and gradients with direct Ewald at
the start of each MD stage and reports median milliseconds per force
evaluation for a box and a rigid MFI framework. Use
`--steps 10000 --max-drift 0.001` to check sampled relative energy
drift in NVE. The `--initialization` option controls the number of MC
cycles before dynamics (default 4).

For a control without bond dipoles, run
`python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --charges-only --scaling 32 128 --steps 400 --initialization 0 --repeats 5 --baseline-exe "$BASELINE"`.
This checks bulk CO₂ with polarization disabled. The benchmark rejects
a run that enables either the dipole kernels or mixture sampling.
Add `--max-charge-delta 0.0001` to compare each sampled cell and
energy with the baseline for short trajectories. Each difference
is scaled by the absolute baseline value, with a minimum divisor of one.

Use `--flexible-irmof --stability --check-replay --initialization 0`
to exercise both neighbour list expiry paths over 10,000 steps per
ensemble. The benchmark sets the Verlet and pruning skins to 0.4 and
0.1 Å and requires successful list reuse as well as both kinds of replay.

For matched resident mixture timings, combine `--flexible-irmof`
with `--sample-every 4 --steps 400 --species 2 --initialization 0`.
This sets ten blocks of ten energy samples. For other intervals the
production length must span at least three whole blocks. Pass
`--baseline-exe PATH` to measure both builds at that same interval.

For a mobile framework add `--mixed-group Flexible` or
`--mixed-group Rigid`. Select `--npt` or `--nptpr` for pressure control.
Add `--fixed` to hold the first site at fixed fractional coordinates
and `--molecules 0` to omit the guests. For example, run
`python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --mixed-group Flexible --nptpr --fixed --molecules 0`.

Use `--unit-cells 2 2 2 --molecules 32` to benchmark eight chains
with four guests per unit cell. Each replica has its own groups.
Use this larger cell for long NPT-PR runs. Under shear a single
cell can become narrower than twice the 9 Å Coulomb cutoff,
which stops the simulation.
Add `--baseline-exe PATH` to alternate two builds and compare their
timing, sampled drift and errors relative to direct Ewald.

To exercise the fixed bond correction, use `--fixed-bond` with
`--mixed-group Flexible`. This fixes the first two sites of each
chain. Use `--six-axes` instead of `--fixed-bond` to add two fixed
sites and six distinct fixed bond directions per cell. The benchmark
checks which cache was used under pressure control. It reports sampled
FFT, influence, spreading and interpolation times. With the full Ewald guest field
it also reports a separate sample of the field and reaction mesh.
These samples include device synchronization and are independent of
the production time per force evaluation.

To check a binary restart in a single ensemble, add
`--restart` to a Direct or resident run. The default ensemble is NVE. Select
`--nvt`, `--npt` or `--nptpr` for the other ensembles.

For a 10,000-step check in each ensemble, run
`python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --mixed-group Flexible --fixed-bond --unit-cells 2 2 2 --molecules 32 --stability`.
The script checks the sampled relative drift against 0.001 by
default. It also restarts from a binary checkpoint and compares
the last 200 steps with the uninterrupted run at each print cycle.
It checks the cell matrix and the potential, kinetic and conserved
energies. Each difference is divided by the larger of one and the
absolute reference value. The maximum allowed discrepancy is 0.0001.
For resident runs the script also checks that the production mesh
dimensions survive the restart.

Use `--steps 20000 --restart-tail 5000 --max-drift 0.001` to compare
a longer continuation. The tail must include a printed sample and
cover less than half the trajectory so a second checkpoint cannot
overwrite the first. The script reports the maximum sampled drift
for each trajectory separately from the restart discrepancy.

For the 20,000-step regression suite, run
`python3 tests/validate_bond_dipoles_stability.py --device Direct Metal OpenCL`.
Choose locally available backends, including `CUDA` on NVIDIA systems.
Direct compares 5,000-step continuations in a box and in rigid MFI,
with and without polarization. Each GPU compares 200-step continuations
in flexible IRMOF-1 in all four ensembles and repeats NVE with scaled
1–4 interactions. A missing case or failed numerical check stops the run.

To exercise the three guest field settings, select `--direct-polarization on`
and one of `--guest-field ewald`, `--guest-field real` or
`--guest-field none`. Set `--framework-cutoff` and `--molecule-cutoff`
in Å. Both default to 9. To run the device test suite, all three
stability sweeps, CO₂–methane restarts under shear, a mixed host
and timings with 2, 16 and 64 guest labels, build `raspa3` and
`unit_tests_raspakit` and run

```sh
python3 tests/validate_bond_dipoles_gpu.py --device CUDA > cuda.jsonl
```

Substitute `Metal` or `OpenCL` for those backends. Use `--build PATH`
for a separate build directory and `--baseline-exe PATH` for paired
timings. The script fails if the selected device tests are skipped.
Use `--dry-run` to print the commands.

The first two benchmark rows use the same bulk system of 64 CO₂ molecules
with no permanent bond dipoles. The first run uses charges alone. The second
adds direct polarization from the real and reciprocal guest fields. Both runs
check the energy and gradients against direct Ewald and replay the end of
the trajectory from a checkpoint. The polarized run also checks that the
component contributions sum to the polarization energy before and after
restart. To run just these controls on one device, use

```sh
python3 tests/benchmark_bond_dipoles_md.py --device CUDA --charges-only \
  --direct-polarization both --molecules 64 --initialization 0 --steps 800 \
  --restart --max-drift 0.001 --repeats 5
```

With `--charges-only`, polarization defaults to off. Use `--direct-polarization on`
for the polarized case alone. Add `--guest-field real` to restrict the
inducing field to real space. Compare `median_ms` per force evaluation
and `production_ms` per production step separately.

For a charged framework, run
`python3 tests/benchmark_bond_dipoles_md.py --device Direct Metal OpenCL --irmof`.
This uses one IRMOF-1 unit cell and adds 32 illustrative 0.3 D Zn–O
dipoles to the example force field. Select just the devices available
locally. The Direct CPU case reports milliseconds per production step
spent updating gradients, sampling energy and pressure, and running
the full step. GPU timings cover resident force evaluations. Compare
each timing with the same device and settings in the baseline build.

Use `--flexible-irmof` to run the mobile IRMOF-1 force field and
topology from non-basic example 11 with the same Zn–O moments.
The optional `--scaled-14` stress test changes the 1–4 van der Waals
and Coulomb factors to 0.5 and 0.75 to test energy continuity when pairs
cross the cutoff. It places the 32 moments on harmonically bonded C1–C2
pairs. The force field has no Zn–O bond potential. Under the modified
scaling those sites can separate by more than 10 Å, leaving their midpoint
dipole exposed to polarizable guests in the pore. A close approach to
that point dipole can cause a polarization catastrophe.

The JSON field `framework_dipole_bonds` identifies the pairs. Older
`--scaled-14` results used Zn–O pairs. Keep the example's original
scaling for physical simulations.
The benchmark checks the number of mobile moments, resident atoms
and explicit GPU terms, and verifies that the resident guest FFT
is enabled. Add `--methane 16` to include 16 methane molecules
alongside the CO₂ population set by `--molecules`. The benchmark
verifies that both species use resident sampling. It reports the time spent sampling the
energy decomposition (`sampling_ms`) and the total production time
(`production_ms`), both per step. Use `--direct-polarization off` or
`--direct-polarization on` to time just one setting. When comparing builds,
`sampling_speedup` and `production_speedup` report the ratios of
baseline to current timings for these two measurements.

The MD benchmark accepts `--profile-gpu` for a separate diagnostic
run. Equivalently, set `RASPA_GPU_PROFILE=1` when launching
`raspa3`. The device samples the first neighbour-list build and
every eighth build thereafter. Samples introduce extra launches
and synchronization. Leave profiling disabled to measure throughput.
`diagnostic_replay_ms` measures wall time in the replay section per
force evaluation. `force_wait_ms` measures host waits for step results.
Device times can overlap host waits, so adding them double-counts work.

With resident component sampling, the first sample and every 32nd
call thereafter also time spreading and forward FFTs
(`component_fft_ms`) and spectral products including their reduction
(`component_products_ms`). These are device timings per sampled call.
For 16 or more transformed components, the reciprocal calculation
uses fewer partial sums per column, with at most 64 frequencies
accumulated by each lane. The reciprocal grid and cutoff are unchanged.

The `device_*_ms` fields measure individual stages on the device.
`device_mutual_polarization_ms` includes the PCG iterations and the
reaction mesh. `pcg_mean_iterations` and `max_pcg_iterations` count
iterations to convergence for production steps.
`device_direct_polarization_ms` covers the direct polarization stage.
When the reaction mesh is active, `sampled_direct_polarization_ms`
reports the same time rounded to three decimal places.
OpenCL sums kernel event durations, Metal uses command-buffer GPU
times and CUDA uses elapsed time between stream events. Compare
samples within a backend. The component submission, wait and host
collection times are milliseconds per sampling call.
`component_readback_bytes` covers real-space and bonded partial sums.
For polymer mixtures it also counts one float per correction to
a retyped, scaled pair on each sample. A single populated component
reuses the total correction already computed for the MD step.
The `dipole_*_ms` entries break down the two device totals for
polarization and dipole forces. They cover field interpolation, the
real-space field, induced spreading, both FFT directions, influence,
reaction interpolation, pair forces and endpoint gathering. The
separate host-field and host-force entries refer to GPU kernels
for a rigid framework. An unused stage reports zero.

On steps with combined force reduction, `force_partial_bytes` and
`force_readback_bytes` report the energy and strain partials before
and after reduction. Kinetic and displacement transfers are separate.
The MD benchmark accepts `--mesh-spacing` in Å (default 0.55) and
reports the actual FFT dimensions in `mesh_x`, `mesh_y` and `mesh_z`.

Both scripts accept `--scaling 64 128 256 512` for periodic boxes at
fixed number density and `--baseline-exe PATH` to alternate two builds.
By default the scaling runs omit swaps and frameworks. To vary
loading at a fixed framework size, combine the MD script's
`--scaling` with `--irmof`, `--flexible-irmof`, `--mfi` or
`--mixed-group`. For example,
`--irmof --unit-cells 2 1 1 --scaling 16 32 64` tests three CO₂
populations in two IRMOF-1 unit cells. The script reports the
number of neighbour-list rebuilds and their time per MD step.
With multiple repeats, compare the median with the minimum and
maximum time to check how much the timings vary.
MC reports production time per cycle. Use the same cycle or step count
for both executables.

## Bulk direct polarization without permanent dipoles

The 64-molecule bulk control above used a 0.55 Å mesh spacing and order 6
interpolation. Each entry is the median of five 800-step NVE runs, in
milliseconds. The polarized runs included the full guest Ewald field.
The Mac timings were repeated with the build and CPU tests idle.

| Backend and GPU | Force, charges | Force, polarized | Step, charges | Step, polarized |
|---|---:|---:|---:|---:|
| Metal, Apple M4 Max | 0.361 | 0.506 | 0.373 | 0.521 |
| OpenCL, Apple M4 Max | 0.379 | 0.619 | 0.399 | 0.639 |
| CUDA, NVIDIA RTX 5070 | 0.118 | 0.192 | 0.122 | 0.196 |

These timings measure the cost of enabling polarization for this small
system. Both columns for each metric use the same executable.

Across the original 21 cases per backend, relative
errors against direct Ewald stayed below 4.57 × 10⁻⁵ for energy and
6.61 × 10⁻⁵ for RMS gradients. Restart discrepancies stayed below
4.22 × 10⁻⁶. The stability cases used 2,000 steps per ensemble.

## Resident framework measurements

The [parallel example](examples_parallel.md#Example_parallel_12) gives
the commands for the first two frameworks.

The IRMOF-1 supercell has 64 fixed Zn–O dipoles and the MFI supercell
has 24 fixed dipoles. Each CO₂ adds two dipoles. The table gives median
milliseconds per resident force evaluation over three runs on an Apple
M4 Max. Each entry gives the time without polarization followed by the time
with the full Ewald guest field. The 100-step IRMOF-1 timings varied
substantially between runs, so the table uses 500 steps for IRMOF-1
and 100 steps for MFI. Compare loadings within each framework.

| Framework | CO₂ molecules | Metal (ms) | OpenCL (ms) |
|:----------|--------------:|-----------:|------------:|
| IRMOF-1 | 16 | 1.157 / 1.352 | 1.611 / 2.034 |
| IRMOF-1 | 32 | 1.242 / 1.379 | 1.737 / 2.072 |
| IRMOF-1 | 64 | 1.287 / 1.694 | 1.799 / 2.458 |
| MFI | 16 | 1.688 / 2.281 | 2.299 / 3.321 |
| MFI | 32 | 1.745 / 2.407 | 2.457 / 3.587 |
| MFI | 64 | 1.877 / 2.491 | 2.575 / 3.709 |

To measure the cost of the fixed-site correction under a barostat, use
eight chains with two fixed sites and one flexible site per chain. Set
`BASELINE` to the path of a second executable to alternate the builds.

```sh
python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --mixed-group Flexible --fixed-bond --unit-cells 2 2 2 --molecules 32 --nptpr --steps 300 --baseline-exe "$BASELINE"
python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --mixed-group Flexible --fixed-bond --unit-cells 2 2 2 --molecules 32 --stability
```

With a single fixed bond direction, caching the fixed spectra and
filtering the polarization lists reduced the time per force evaluation.
The previous build recomputed the fixed mesh contribution each step.
Both columns report medians of three runs.

| Device | Direct polarization | Separate solve (ms) | Cached (ms) | Speedup |
|:-------|:----------------|--------------:|-------------:|--------:|
| Metal  | Off | 1.225 | 1.041 | 1.18× |
| Metal  | On  | 1.549 | 1.353 | 1.15× |
| OpenCL | Off | 1.729 | 1.444 | 1.20× |
| OpenCL | On  | 2.181 | 1.856 | 1.17× |

For an empty host, replace `--fixed-bond --molecules 32 --nptpr` in the
timing command with `--fixed --molecules 0 --npt`. With polarization enabled,
skipping the reaction solve when there are no probes reduced the time
from 1.002 to 0.766 ms on Metal and from 1.532 to 1.221 ms on OpenCL.
With polarization disabled, the empty host took about 1% longer on both devices.

The stability check runs 10,000 steps (1 ps) per ensemble. It resumes
from step 9,800 and compares the cell and instantaneous potential,
kinetic and conserved energies every 25 steps. Differences are divided
by the larger of one and the magnitude of the reference value. The table
shows the largest errors across both devices and both polarization settings.

| Ensemble | Sampled relative drift | Scaled restart difference |
|:---------|-----------------------:|--------------------------:|
| NVE | 3.44e-06 | 2.68e-07 |
| NVT | 3.13e-06 | 2.64e-07 |
| NPT | 3.39e-06 | 5.45e-06 |
| NPT-PR | 3.82e-06 | 6.39e-06 |

### Six fixed bond directions and GPU neighbour lists

Use `--six-axes` to replace the single fixed bond with the six edges
of a tetrahedron. The eight replicated cells then contain 48 fixed
dipoles. Isotropic NPT uses the combined spectrum and five pressure
projections. NPT-PR uses the six individual directions so that shear
can change each bond length independently.

```sh
python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --mixed-group Flexible --six-axes --unit-cells 2 2 2 --molecules 32 --npt --steps 1000 --baseline-exe "$BASELINE"
python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --mixed-group Flexible --six-axes --unit-cells 2 2 2 --molecules 32 --nptpr --steps 1000 --baseline-exe "$BASELINE"
```

The following comparisons use the Apple M4 Max and alternate the two
builds for three runs each. Arrows show the median for the build with
a four-axis limit and CPU-built dipole lists followed by the median
for the expanded cache, GPU-built lists and revised mesh kernels.

| Ensemble | Device | Polarization off (ms/evaluation) | Polarization on (ms/evaluation) |
|:---------|:-------|-----------------------------------:|-------------------------------:|
| NPT | Metal | 1.043 → 0.947 | 1.138 → 1.021 |
| NPT | OpenCL | 1.671 → 1.410 | 2.023 → 1.726 |
| NPT-PR | Metal | 0.962 → 0.982 | 1.166 → 1.038 |
| NPT-PR | OpenCL | 1.670 → 1.402 | 2.056 → 1.787 |

All four cases with polarization ran faster in this comparison. For
unpolarized NPT-PR on Metal, the median increased by 2% and the ranges
of the three measurements overlapped.

For a restart check, replace `--steps 1000 --baseline-exe "$BASELINE"`
with `--steps 2500 --repeats 1 --restart --max-drift 0.001`. Across all
eight runs the largest sampled drift was 3.97 × 10⁻⁶ and the largest
scaled restart difference was 3.64 × 10⁻⁶.

To measure neighbour-list rebuilds in a larger periodic box, run

```sh
python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --scaling 512 --initialization 0 --steps 1400 --baseline-exe "$BASELINE"
```

Rebuild time includes the atom layout, transfers and list construction. It is averaged
over all MD steps, including steps that reuse the lists.

| Device | Direct polarization | Rebuilds (µs/step) | Force evaluation (ms) |
|:-------|:----------|-------------------:|----------------------:|
| Metal | Off | 5.14 → 2.07 | 0.878 → 0.882 |
| Metal | On | 8.43 → 2.50 | 1.427 → 1.393 |
| OpenCL | Off | 6.71 → 3.93 | 1.586 → 1.591 |
| OpenCL | On | 9.93 → 2.86 | 1.714 → 1.697 |

To isolate the mesh changes, set `BASELINE` to a build with the GPU
neighbour lists and the earlier FFT and influence kernels. Repeat the
periodic box command with `--scaling 128 --initialization 4 --steps 1500`.
With polarization on, the median time per force evaluation changed from
0.945 to 0.938 ms on Metal and from 1.738 to 1.696 ms on OpenCL.
Without polarization the median changed by less than 1% on both devices.
The timing ranges overlapped in all four cases. The sampled mesh stages
include separate synchronization costs and should not be added together
to estimate a production step.

### Fully flexible IRMOF-1

Use the flexible framework from non-basic example 11 and the CO₂
model from non-basic example 1. The benchmark keeps the framework's
bond, bend, torsion and improper potentials. It adds a 0.3 D moment
between each Zn and the central oxygen of its Zn₄O cluster. Eight
cells contain 3,392 mobile framework atoms and 256 framework dipoles.
With 64 and 128 CO₂ molecules the GPU handles 384 and 512 dipoles,
respectively.

```sh
python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --flexible-irmof --unit-cells 2 2 2 --scaling 64 128 --initialization 0 --steps 200 --repeats 1 --max-drift 0.001
```

The two nonbonded lists contain the same 5,743,456 framework pairs.
RASPA checks them against the Ewald exclusions once during setup.
The GPU then handles those pairs on its ordinary neighbour list,
leaving 15,360 bonded terms in the explicit kernel. The former
implementation sent 11,502,272 terms to that kernel at every step.
The benchmark verifies the count for the current executable. Add
`--baseline-exe "$BASELINE"` to compare with the earlier build.

For the energy breakdown RASPA saves the spectrum of the permanent
charges and dipoles during the force evaluation. On sampling steps it
transforms just the guest sources on the same grid. The squared guest
amplitude gives the guest contribution. The product with the remaining
framework amplitude gives the cross term. Self and exclusion corrections
are constant for the rigid CO₂ molecules. Direct polarization is recorded separately.

With five blocks and 200 production steps, RASPA samples every four
steps. The table shows milliseconds per production step on an Apple
M4 Max in a single NVE run per setting. Sampling is averaged over all
steps and included in the production time. The timings exclude setup
and the direct Ewald checks at the start of each stage.

| CO₂ molecules | Direct polarization | Metal sampling | Metal production | OpenCL sampling | OpenCL production |
|--------------:|:----------|---------------:|-----------------:|----------------:|------------------:|
| 64 | Off | 0.071 | 0.965 | 0.099 | 1.792 |
| 64 | On | 0.067 | 1.313 | 0.074 | 1.771 |
| 128 | Off | 0.069 | 1.018 | 0.100 | 1.871 |
| 128 | On | 0.067 | 1.328 | 0.073 | 1.831 |

Across these eight checks the largest relative energy difference from
direct Ewald was 1.48 × 10⁻⁶ and the largest relative RMS gradient
difference was 3.58 × 10⁻⁵. Sampled relative drift stayed below
1.45 × 10⁻⁶.

For a comparison with the previous CPU sampling method, set
`BASELINE` to an executable that already uses the neighbour list for
framework pairs. With 64 CO₂ molecules and polarization off, that build
spent 778.4 of 780.6 ms per step on sampling with Metal and 777.2
of 780.1 ms with OpenCL. In three additional runs of the updated
build, median sampling and production times were 0.066 and 0.931 ms
per step on Metal, and 0.100 and 1.832 ms on OpenCL. The difference
depends on how frequently the calculation is sampled.

```sh
python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --flexible-irmof --unit-cells 2 2 2 --molecules 64 --direct-polarization off --initialization 0 --steps 200 --repeats 1 --baseline-exe "$BASELINE"
```

### Resident mixture energies

For a binary mixture in mobile IRMOF-1, add methane to the CO₂
population. This example combines 16 CO₂ molecules carrying bond dipoles
with 16 single-site methane molecules in one unit cell.

```sh
python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --flexible-irmof --molecules 16 --methane 16 --steps 200 --repeats 3 --initialization 0
```

The status line reports two occupied components. There is one permanent
transform. With the full Ewald guest field there are also two induced
transforms, one for each polarizable guest component.
Methane has no permanent electrostatic sources in this example. For
two charged species the product of their spectra gives their reciprocal
interaction. Each symmetric matrix entry holds half the pair energy.
Each framework–guest entry holds the full interaction with that species.
The `directPolarizationByTarget` table reports each guest's response to the
framework and to each guest component. The benchmark checks the sum
of each row and of all target totals in every production block,
including after a restart with `--restart`. Empty components keep
their original indices and cost no FFT.

The same decomposition works for rigid and flexible mixtures in bulk
and in rigid frameworks with bond dipoles. A rigid host supplies its
interaction energies from the individual guest sites. In bulk and in
a rigid host, RASPA uses the total guest mesh energy and the cross
terms to recover one species without an extra transform. A mobile
host shares the permanent spectrum with the guests, so RASPA subtracts
the guest pair contributions to isolate the interaction with the
framework.

The following comparison used the initial implementation with one
transform per occupied species. Times are median milliseconds per
production step for three runs on an Apple M4 Max. Sampling occurred every four steps and its
cost is averaged over all steps. The baseline used the same resident
force kernels and downloaded the state for direct CPU decomposition.
Use `--baseline-exe "$BASELINE"` to alternate between the two builds.

| Device | Direct polarization | CPU sampling | Resident sampling | Baseline production | Resident production |
|:-------|:----------|-------------:|------------------:|--------------------:|--------------------:|
| Metal  | Off | 6.542 | 0.194 | 7.698 | 1.147 |
| Metal  | On  | 7.919 | 0.174 | 9.478 | 1.104 |
| OpenCL | Off | 6.579 | 0.312 | 8.182 | 1.707 |
| OpenCL | On  | 7.936 | 0.288 | 10.138 | 1.759 |

The largest relative differences in the stage checks against direct
Ewald were 1.34 × 10⁻⁶ for total energy and 1.77 × 10⁻⁵ for RMS
gradients. Sampled relative drift stayed below 1.55 × 10⁻⁶.

#### Scaling with the number of components

Use `--species` to partition a fixed number of CO₂ molecules among
distinct labels with identical force fields. This isolates the cost of
resolving additional component pairs. All labels have permanent charges
and moments. This comparison measures the first batched version against
the original resident sampler. The next sections describe the current
guest FFT batches and compare earlier implementations.

```sh
python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --flexible-irmof --molecules 32 --species 2 4 8 16 --direct-polarization off --steps 200 --initialization 0 --max-drift 0.001 --repeats 3 --baseline-exe "$BASELINE"
```

Median sampling time in milliseconds per production step on an Apple
M4 Max, including one sample every four steps, was as follows.

| Components | Metal previous | Metal batched | OpenCL previous | OpenCL batched |
|-----------:|---------------:|--------------:|----------------:|---------------:|
| 2  | 0.221 | 0.140 | 0.328 | 0.326 |
| 4  | 0.482 | 0.227 | 0.800 | 0.462 |
| 8  | 1.177 | 0.397 | 1.637 | 0.678 |
| 16 | 2.991 | 0.698 | 4.277 | 1.294 |

At 16 components the full production step took 1.47 ms on Metal
and 2.44 ms on OpenCL, down from 3.75 and 5.52 ms respectively.
The GPU bins the neighbours of each guest site by component, reads
the bonded and exclusion energies from the force calculation, and
waits once for the real and reciprocal results. For wide component
matrices, smaller work-groups keep all columns in shared memory
during a single traversal of each neighbour row. The reciprocal products
still scale with the number of distinct pairs.

For two components on OpenCL, sampling took about the same time in
the 200-step runs, while the median full step rose from 1.44 to 1.84 ms.
In a second comparison with nine repeats of 400 steps and one sample
every eight steps, sampling took 0.132 ms per step, down from 0.242 ms.
The median full step fell from 1.72 to 1.40 ms. The two comparisons use
different sampling intervals, so the results do not establish a consistent
speedup for this case.

#### Batched guest FFTs and tiled reciprocal products

The permanent force calculation caches one real Ewald weight per point
of the half spectrum. Changes to the cell or Ewald parameters refresh
the weights. Each sample spreads the occupied guest ranges in groups
of up to eight grids. One launch per axis transforms each group. The
integer spread grids are cleared by the forward transform and reused.
Their additional storage is capped at 12 MiB, so large cells can use
smaller batches. The number of transforms is independent of batch width.

The total permanent spectrum can supply one missing guest spectrum
when the mesh contains only guests. In a mobile framework with permanent
sources, subtracting the other guests leaves both the framework and the
missing guest. Their cross energy cannot be separated from that sum
alone. Computing a separate framework FFT would cost the transform
saved. The engine therefore omits a guest transform in a mobile system
only when every framework charge and bond moment is zero. A zero net
charge alone leaves nonzero Fourier modes.

A single guest transform uses the working spectrum. For two or more,
the guest spectra share one contiguous buffer with the real potential
after interpolation. A single kernel evaluates the triangular matrix.
Each full 4 × 4 tile loads eight complex values per wavevector to form
16 cross products. Each four-species diagonal block shares four loads
across four self terms, six mutual products and four interactions
with the remaining sources. Shorter rows cover incomplete blocks. For exactly two
guest transforms, a single reduction shares both spectra and the total
across five sums. These are the two self terms, the two interactions
with the remaining sources and the guest cross term.

For up to three transforms the host sums the partials. Each thread can
accumulate up to 32 frequencies before reduction to limit readback.
The engine queues the real-space and reciprocal calculations before
either download. For larger mixtures one more kernel reduces the
partials before readback. With 64 charged species
in a mobile framework and eight grids per batch, this requires eight spreads,
24 FFT launches, one product launch and one reduction for 2,016 distinct
cross terms. From 16 transforms onwards, each thread sums up to 64 points
before reduction to reduce intermediate storage.

The polarization pass reuses the permanent influence weights when available.
On Nyquist planes it retains the explicit average over sign choices for
the strain response in a sheared cell.

The integrator keeps the high and low parts of the atomic coordinates.
The wrapped atom and bond midpoint arrays already hold the high parts.
Only the residuals need separate storage for strict cutoff checks. This
saves 16 bytes of coordinate storage per atom and per bond on the device. Near the Coulomb
cutoff, polarization, forces and energy sampling compare the reconstructed
squared distance with the squared cutoff. Guest bonds use unwrapped
molecular displacements and framework bonds use the minimum image.
Eight threads share each neighbour row in the dipole force, polarization
and sampling kernels. One thread combines the field at each probe before
applying the polarizability.

With valid neighbour lists the resident integrator can queue both
halves of a step before waiting in NVE, NVT, NPT and NPTPR. The final
kick writes pending velocities. RASPA checks the maximum displacements
before accepting those velocities or using the energies. If an inner
or outer list has expired, it refreshes the list and repeats the force
calculation and final kick at the same positions. The barostat advances
the cell once. Contraction and shear reduce the available skin before
RASPA checks individual displacements against the deformed references.
A cutoff reset, exhausted outer skin or polymer overlay keeps the
displacement check ahead of the force pass.
Metal reads completed reductions from shared memory. The other
backends use their existing ordered transfers.

#### Earlier fixed-cell measurements with the strict cutoff

On an Apple M4 Max, nine alternating pairs of 400-step runs used
32 CO₂ molecules in one mobile IRMOF-1 unit cell. Each pair used the
same initial state, with polarization off and energy sampling every four
steps. The baseline was the earlier resident sampler before the
double-float cutoff change. Times are medians in milliseconds per
production step. Speedups are medians of the within-pair ratios.
The eight-grid build completed all 27 runs faster than its paired
baselines.

```sh
python3 tests/benchmark_bond_dipoles_md.py --device Metal --flexible-irmof --molecules 32 --species 2 3 16 --direct-polarization off --steps 400 --sample-every 4 --initialization 0 --max-drift 0.001 --repeats 9 --baseline-exe "$BASELINE"
```

| Components | Baseline step | Eight-grid step | Step speedup | Sampling speedup |
|-----------:|--------------:|-------------:|-------------:|-----------------:|
| 2 | 0.890 | 0.560 | 1.58× | 1.73× |
| 3 | 0.983 | 0.577 | 1.71× | 2.00× |
| 16 | 1.436 | 0.816 | 1.76× | 2.03× |

#### Polarized mixtures and restarts

The larger cell contained 64 CO₂ molecules in a 2 × 2 × 2 mobile
IRMOF-1 supercell. The baseline used eight grids per batch and computed
one row of products at a time. Both builds used the strict cutoff.
The table reports one matched pair of 200-step runs per case on an
Apple M4 Max. Times are milliseconds per production step, including
the cost of sampling every fourth step.

```sh
python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --flexible-irmof --molecules 64 --unit-cells 2 2 2 --species 32 64 --direct-polarization on --steps 200 --sample-every 4 --initialization 0 --max-drift 0.001 --repeats 1 --baseline-exe "$TILED"
```

| Device | Components | Baseline step | Current step | Baseline sampling | Current sampling | Sampling speedup |
|:-------|-----------:|--------------:|-------------:|------------------:|-----------------:|-----------------:|
| Metal | 32 | 3.063 | 2.381 | 2.069 | 1.475 | 1.40× |
| Metal | 64 | 7.416 | 4.429 | 6.379 | 3.531 | 1.81× |
| OpenCL | 32 | 3.735 | 2.754 | 2.329 | 1.595 | 1.46× |
| OpenCL | 64 | 7.924 | 5.014 | 6.578 | 3.834 | 1.72× |

For the 96³ mesh, extra integer grids and product partials together
fell from 24.57 to 10.26 MiB for 32 species and from 27.23 to
10.65 MiB for 64. These are buffer sizes. They exclude the unchanged
complex spectra and other storage. The largest relative errors against
direct Ewald were 1.45 × 10⁻⁶ for potential energy and 3.57 × 10⁻⁵
for RMS gradients.

For 32 molecules with two CO₂ labels and polarization enabled, we
alternated the two builds over three pairs of 400-step runs per ensemble.
The table gives median times in milliseconds per production step.

| Ensemble | Metal baseline | Metal current | OpenCL baseline | OpenCL current |
|:---------|---------------:|--------------:|----------------:|---------------:|
| NPT      | 0.934 | 0.671 | 1.913 | 1.393 |
| NPTPR    | 0.976 | 0.701 | 1.980 | 1.461 |

In NPTPR, the sampled polarization pass including the reaction mesh fell
from 0.661 to 0.390 ms on Metal and from 0.799 to 0.512 ms on OpenCL.
The full step also benefits from the change in synchronisation under
pressure control. Sampling alone took about the same time on Metal
and was about 3% slower on OpenCL by the median paired ratio.
Use `--npt` in place of `--nptpr` for isotropic pressure control.

```sh
python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --flexible-irmof --molecules 32 --species 2 --direct-polarization on --nptpr --steps 400 --initialization 0 --max-drift 0.001 --repeats 3 --baseline-exe "$TILED"
```

The nine-component test uses a final batch of one grid and exercises
both list expiry paths. Each 10,000-step run triggered 194–218 rebuild
replays and 787–858 pruning replays. Across NVE, NVT, NPT and NPTPR on
both devices the largest sampled relative drift was 3.44 × 10⁻⁶ and the
largest scaled difference on restart was 2.60 × 10⁻⁷.

```sh
python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --flexible-irmof --molecules 32 --species 9 --steps 10000 --repeats 1 --initialization 0 --max-drift 0.001 --direct-polarization on --stability --check-replay
```

#### Charge-only control

For a single species of bulk CO₂ with polarization disabled, the resident
step uses the ordinary position and molecular displacement arrays.
There are no site residuals, dipole neighbour lists or guest FFT
buffers. The bonded and mesh parameter buffers use 160 and 96 bytes
respectively. The tensor kinetic sums are allocated only for a flexible
barostat. Direct Ewald allocates its four complex derivative sums per
wavevector only when a coupling group contributes. This saves 64 bytes
per reserved wavevector per structure factor for an ungrouped simulation.

The control compared three alternating pairs of 400-step runs at each
size with a clean build of `03f8b630`. Times are median milliseconds per
production step. Both builds used the same compiler and release flags.
The largest scaled difference in the printed cell and energies across
the matched trajectories was 4.30 × 10⁻⁶. The analogous 100-step
direct Ewald runs agreed at the printed precision for both populations.

```sh
python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --charges-only --scaling 32 128 --steps 400 --initialization 0 --max-drift 0.001 --repeats 3 --baseline-exe "$CLEAN" --max-charge-delta 0.0001
```

| Device | Molecules | Clean step | Current step | Paired speedup |
|:-------|----------:|-----------:|-------------:|---------------:|
| Metal | 32 | 0.603 | 0.495 | 1.22× |
| Metal | 128 | 0.677 | 0.381 | 1.80× |
| OpenCL | 32 | 0.836 | 0.675 | 1.24× |
| OpenCL | 128 | 0.884 | 0.768 | 1.16× |

#### Peak memory during dynamics

The MD benchmark records the maximum over repeats. For example, to vary
the number of guests while keeping two labels in one flexible IRMOF-1 cell,
run

```sh
python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --flexible-irmof --scaling 8 32 64 --species 2 --steps 200 --initialization 0 --direct-polarization on --repeats 1 --max-drift 0.001
```

* `max_process_rss_bytes` is the peak resident set of the individual
  simulation process on Linux and macOS, including setup and validation.
  The benchmark measures the original run separately from any restart.
* `max_device_buffer_bytes` tracks the largest sum of live buffer requests
  in the spatial engine, including shared buffers. It excludes padding,
  staging copies and driver allocations.
* On Metal, `max_sampled_device_allocated_bytes` is the highest value of
  `currentAllocatedSize` observed after a buffer allocation, including
  staging buffers. Allocations between samples can escape this measurement.

On unified-memory devices these figures overlap. Adding them would count
some pages twice.

The table gives one measurement per case on an Apple M4 Max in MiB.
The first three rows use the command above. The last row uses 64 guests
in a 2 × 2 × 2 supercell with 120 steps and sampling every fourth step.
The earlier build copied the framework and its explicit pair lists during
input and device setup. Both builds used the same device buffers.

| Cells | Guests | Metal RSS before | Metal RSS after | OpenCL RSS before | OpenCL RSS after | Live buffers, either backend | Metal allocation peak |
|:------|-------:|-----------------:|----------------:|------------------:|-----------------:|-----------------------------:|----------------------:|
| 1 × 1 × 1 | 8 | 136.2 | 79.7 | 143.5 | 85.3 | 4.17 | 6.11 |
| 1 × 1 × 1 | 32 | 136.7 | 79.5 | 144.0 | 86.2 | 4.55 | 6.50 |
| 1 × 1 × 1 | 64 | 137.8 | 80.6 | 147.1 | 89.5 | 5.13 | 7.03 |
| 2 × 2 × 2 | 64 | 6035.7 | 2364.3 | 5953.0 | 2363.4 | 33.13 | 35.66 |

#### Flexible framework storage and startup

Generated frameworks with 128 or more atoms store connectivity as sorted
neighbor rows. Flexible hosts of that size keep the exclusions and
special 1–4 terms. CPU energy, force, strain, Hessian and phonon routines
share a Verlet list per worker. Periodic bins supply candidate pairs
within the largest active cutoff plus a 0.8 Å skin. The list is rebuilt
when any atom moves at least 0.4 Å from its reference position, or when
the cell, atom count or largest cutoff changes. If the list would exceed
512 times the atom count, the worker finishes the pass directly from the
bins and discards the list.

Each evaluation uses current coordinates, image shifts and exclusions.
Resident dynamics keeps its own device neighbor lists. Both paths use
the same topology for Ewald exclusions and 1–4 pairs. Only the nearest
image receives the bonded exclusions or 1–4 scaling. Scaled Coulomb
pairs are evaluated separately because they can contribute beyond the
real-space cutoff.

Small frameworks and explicit pair lists retain their previous
representation. The reader also accepts earlier dense checkpoints.
A checkpoint containing sparse connectivity requires the updated reader.
Storage for the topology scales with the number of atoms and exceptions.
Each rigid group still requires the internal exclusions for its Ewald
correction, so a single large rigid group can be expensive.

On macOS and Linux, `--profile-setup` measures wall time from process
launch to creation of the output directory. This includes input parsing,
framework construction and the initial layout checks. The driver starts
the resident engine later. The benchmark records the size of one complete
binary checkpoint and the peak resident set size of the simulation process.
Use `--restart` to check continuation and `--scaled-14` to test independent
1–4 factors of 0.5 for van der Waals and 0.75 for Coulomb.

```sh
for n in 1 2 3
do
  python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --flexible-irmof \
    --unit-cells "$n" "$n" "$n" --molecules 32 --species 2 --direct-polarization on \
    --steps 40 --initialization 0 --repeats 3 --max-drift 0.001 --profile-setup
done
```

These Apple M4 Max runs use 32 CO₂ molecules split between two labels.
For the first two sizes, `--baseline-exe` alternated the previous build
with the sparse build. Each row gives the highest process RSS and the
median startup time and checkpoint size over three runs. The baseline
already avoided copying the explicit lists during device setup.

| Cells | Host atoms | Backend | Peak RSS (MiB), old → new | Startup (ms), old → new | Checkpoint (MiB), old → new |
|:------|-----------:|:--------|--------------------------:|------------------------:|----------------------------:|
| 1 × 1 × 1 | 424 | Metal | 80.5 → 49.0 | 62 → 49 | 21.55 → 1.70 |
| 1 × 1 × 1 | 424 | OpenCL | 88.2 → 56.0 | 51 → 42 | 21.55 → 1.70 |
| 2 × 2 × 2 | 3,392 | Metal | 2,366.4 → 96.5 | 808 → 86 | 1,300.17 → 13.25 |
| 2 × 2 × 2 | 3,392 | OpenCL | 2,359.3 → 94.6 | 799 → 60 | 1,300.17 → 13.25 |
| 3 × 3 × 3 | 11,448 | Metal | — → 230.2 | — → 103 | — → 51.58 |
| 3 × 3 × 3 | 11,448 | OpenCL | — → 205.5 | — → 106 | — → 51.58 |

The 3 × 3 × 3 measurements cover the sparse build only. Across all six
sparse cases, the largest relative energy difference from direct Ewald
was below 1.5 × 10⁻⁶ and the largest relative RMS gradient difference was
below 6.9 × 10⁻⁵. In a separate 2 × 2 × 2 restart check the maximum
relative discrepancy in sampled cell and energy values was below
3.3 × 10⁻⁷ on both backends.

#### Resident polarization and component sampling

On a step that can reuse its neighbour lists, a single completion
event covers the drift, displacement test, force evaluation and final
kick. The host checks the displacement before accepting the pending
velocities. An expired list triggers a new force evaluation and kick
at the same positions. On rebuilds the dipole scan appends the storage
requirement to the atom row counts. If the list does not fit, the GPU
skips the fill until the host has grown the buffer.

For resident dipole systems with at least 4 KiB of energy and strain
partials, a single kernel combines rows from the pair, mesh, bonded
and dipole kernels in chunks of up to 64. One read returns both parts
of each compensated sum. The host finishes in double precision.

The resident calculation uses direct polarization, with each induced
moment given by the site polarizability times its local electric field.
Only guest atoms need probe and induced-moment buffers. Mobile framework
charges still receive the permanent and reaction field forces.

For a mobile host, one dispatch interpolates the permanent charge
gradients on framework atoms and the fields and curvatures on guest
probes. Between the inverse and forward FFTs the working spectrum is
free. If it can hold three pairs of spline weights and derivatives per
guest atom per spline order, the induced spread reuses them. Otherwise
the device recomputes them. Bulk and cached-host systems keep the
dedicated guest pass.

When sampling component energies, the device groups rows that use the
same work-group size. For 16 components the two real-space kernels
require two launches in total instead of 32. Each row keeps its own
reduction order. This batching leaves the reciprocal-space FFTs unchanged.

All bonded terms share one sampling launch, with each work group
assigned to a single component. When this saves at least 4 KiB per
sample, the device combines up to 128 partial sums per channel and
returns the high and low parts of the sum for final accumulation on
the host. For 64 singly occupied CO₂ labels with two bond dipoles per
molecule, real-space readback falls from 73,280 to 36,352 bytes per
sample. The two-label case with 32 molecules reads 1,872 bytes and
skips the extra kernel.

#### Resident force reduction and FFT batching

These Apple M4 Max measurements use mobile IRMOF-1 with polarization and
CO₂ molecules split across labels with identical parameters. The
baseline already batches real-space component sampling. It reads the
four force buffers separately, submits the first half-step before
evaluating forces and batches up to four guest FFTs. Both builds sample
every fourth step. Each entry gives the median ratio of baseline time
to current time across alternating pairs of runs. A ratio above one
means higher throughput. The production column includes sampling.

```sh
benchmark_resident_mixture() {
  python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --flexible-irmof \
    --initialization 0 --direct-polarization on --max-drift 0.001 --sample-every 4 \
    --baseline-exe "$BASELINE" "$@"
}
benchmark_resident_mixture --molecules 32 --species 2 --steps 1600 --repeats 5
benchmark_resident_mixture --molecules 64 --species 16 64 --steps 800 --repeats 5
benchmark_resident_mixture --unit-cells 2 1 1 --scaling 32 96 --species 2 16 --steps 200 --repeats 3
benchmark_resident_mixture --unit-cells 2 2 2 --molecules 192 --species 8 --steps 200 --repeats 3
benchmark_resident_mixture --unit-cells 2 1 1 --mesh-spacing 0.45 --molecules 96 --species 16 --steps 200 --repeats 3
```

| Mesh | Molecules | Labels | Metal sampling | Metal production | OpenCL sampling | OpenCL production |
|:-----|----------:|-------:|---------------:|-----------------:|----------------:|------------------:|
| 48³ | 32 | 2 | 1.004× | 0.972× | 1.028× | 1.150× |
| 48³ | 64 | 16 | 1.111× | 0.988× | 1.189× | 1.192× |
| 48³ | 64 | 64 | 1.141× | 1.021× | 1.163× | 1.117× |
| 96 × 48 × 48 | 32 | 2 | 0.941× | 0.908× | 1.062× | 1.285× |
| 96 × 48 × 48 | 32 | 16 | 1.118× | 0.983× | 1.143× | 1.161× |
| 96 × 48 × 48 | 96 | 2 | 0.977× | 0.958× | 1.029× | 1.184× |
| 96 × 48 × 48 | 96 | 16 | 1.150× | 1.021× | 1.115× | 1.053× |
| 96³ | 192 | 8 | 1.132× | 1.024× | 1.151× | 1.087× |
| 120 × 60 × 60 | 96 | 16 | 1.082× | 1.000× | 1.081× | 1.062× |

On the 96³ mesh the force reduction returned 3,848 bytes from 113,520
bytes of partials. The 12 MiB limit still permits only four grids per
batch at this size. On a 48³ mesh, 64 labels now take eight batches.
Wider batches trade scratch space for fewer launches.

A separate diagnostic run on the 96³ mesh placed about half of the
sampled polarization time in the two reaction FFTs on each backend.
Use `--profile-gpu` without `--baseline-exe` to inspect these stages.
Profiling serializes the passes and changes the timings.

#### Earlier measurements of component reductions

The following comparisons use the Apple M4 Max and the commands below
with profiling disabled. Here the baseline already batches real-space
pairs and stores only guest probes. It interpolates mobile framework
charges and guest probes separately, launches bonded sampling per
component and accumulates all partial sums on the host. The values
are median ratios of baseline to current production time within each
pair of runs. Values above one mean higher throughput.

| CO₂ labels | Molecules | Steps | Pairs | Metal | OpenCL |
|-----------:|----------:|------:|------:|------:|-------:|
| 2 | 32 | 2,400 | 5 | 0.992× | 1.072× |
| 16 | 32 | 400 | 5 | 1.015× | 0.946× |
| 64 | 64 | 200 | 3 | 0.998× | 0.991× |

Repeating the 16-label OpenCL test with 2,400 steps per run gave
0.991×. The smaller transfer at 64 labels had little effect on
production time on this unified-memory device.

#### Earlier measurements of real-space batching

These measurements use one flexible IRMOF-1 cell on an Apple M4 Max.
CO₂ guests have identical parameters and distinct component labels.
Both builds use polarization and sample every fourth step. The baseline
uses one pair of real-space launches per component and stores polarization
buffers for the entire system. The first two cases use five pairs of
runs and the 64-component case uses three. Build order alternates.
Times are median milliseconds per production step including sampling.
Speedups are medians of the ratios within each pair of runs.

```sh
benchmark_irmof_components() {
  python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --flexible-irmof \
    --initialization 0 --direct-polarization on --max-drift 0.001 --sample-every 4 \
    --molecules "$1" --species "$2" --steps "$3" --repeats "$4" --baseline-exe "$BASELINE"
}
benchmark_irmof_components 32 2 2400 5
benchmark_irmof_components 32 16 400 5
benchmark_irmof_components 64 64 200 3
```

| Backend | Components | Baseline step | Current step | Sampling speedup | Production speedup |
|:--------|-----------:|--------------:|-------------:|-----------------:|-------------------:|
| Metal | 2 | 0.731 | 0.715 | 1.29× | 1.03× |
| OpenCL | 2 | 0.971 | 0.979 | 1.28× | 1.01× |
| Metal | 16 | 0.943 | 0.860 | 2.73× | 1.11× |
| OpenCL | 16 | 1.295 | 1.043 | 3.28× | 1.24× |
| Metal | 64 | 2.060 | 1.047 | 3.86× | 1.98× |
| OpenCL | 64 | 2.687 | 1.367 | 4.12× | 1.96× |

For two components, the 2,400-step runs show little overall change.
In particular, the OpenCL median step time increased slightly while
three of five individual pairs ran faster. Earlier 400-step trials
showed a slowdown on both backends. The larger gains at 16 and 64
components come from sampling. Median time per force evaluation
increased by 0.3% to 20% across these runs. Across the six cases the maximum
relative energy and RMS gradient differences from direct Ewald were
below 1.4 × 10⁻⁶ and 1.9 × 10⁻⁵, respectively.

#### RASPA2 reference energies

Run `python3 tests/raspa2_bond_dipoles.py ../raspa2` to rebuild the
reference with the sibling checkout. The `BondDipoles.Raspa2Reference`
test checks 24 values at an absolute tolerance of 10⁻⁷ in internal units.
It separates charge–charge, charge–dipole and dipole–dipole energies
in both real and reciprocal space by reversing and zeroing the moments.
The four configurations include a periodic image, a partly truncated
pair and a pair outside all real-space cutoffs. The generator sets
each electrostatic cutoff to 10 Å explicitly.

#### Earlier tiled sampler measurements

Use `--sample-every` to hold the energy sampling interval fixed. The
benchmark adjusts the number of blocks and keeps ten samples in each.
Each pair of runs uses the same seed and input, alternating which build
runs first. The JSON output includes individual production and sampling
times, ratios of medians, median paired speedups and the number of pairs
in which the new build was faster.

The following comparisons ran on an Apple M4 Max. The baseline for the
tiled sampler is the preceding batched implementation. All guests were
CO₂ with identical parameters and different labels. Timing excludes
initialization and the direct Ewald checks at the start of each stage.

```sh
python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --flexible-irmof --molecules 32 --species 1 2 3 16 --direct-polarization off --steps 200 --sample-every 4 --initialization 0 --max-drift 0.001 --repeats 3 --baseline-exe "$BASELINE"
python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --flexible-irmof --molecules 64 --unit-cells 2 2 2 --species 32 64 --direct-polarization on --steps 200 --sample-every 4 --initialization 0 --max-drift 0.001 --repeats 1 --baseline-exe "$BASELINE"
```

All times below are milliseconds per production step, with sampling every
four steps. The first four sizes use one unit cell and report medians of
three runs with polarization off. The last two sizes use eight unit cells
and report a single pair of runs with polarization on.

| Components | Device | Sampling before | Sampling tiled | Step before | Step tiled |
|-----------:|:-------|----------------:|---------------:|------------:|-----------:|
| 1 | Metal | 0.054 | 0.050 | 0.889 | 0.844 |
| 1 | OpenCL | 0.076 | 0.069 | 1.621 | 1.636 |
| 2 | Metal | 0.140 | 0.157 | 0.897 | 0.984 |
| 2 | OpenCL | 0.226 | 0.230 | 1.379 | 1.419 |
| 3 | Metal | 0.192 | 0.225 | 0.938 | 1.101 |
| 3 | OpenCL | 0.311 | 0.288 | 1.454 | 1.402 |
| 16 | Metal | 0.688 | 1.136 | 1.439 | 2.200 |
| 16 | OpenCL | 1.281 | 1.095 | 2.385 | 2.229 |
| 32 | Metal | 2.629 | 2.564 | 3.886 | 3.863 |
| 32 | OpenCL | 4.229 | 3.658 | 5.924 | 5.405 |
| 64 | Metal | 7.273 | 6.274 | 8.561 | 7.605 |
| 64 | OpenCL | 10.928 | 8.415 | 12.654 | 10.209 |

For the polarized supercells the largest relative differences from direct
Ewald were 1.45e-06 for potential energy and 3.57e-05 for RMS gradients.
Maximum sampled relative drift was 1.44e-06.

#### Small Metal systems

For one unit cell with polarization off, the 200-step Metal timings varied,
particularly for 16 components. The longer check used 400 steps, the same
four-step sampling interval and nine alternating pairs per size. Each
ratio is the median of the paired speedups. A ratio below one means the
tiled build took longer.

```sh
python3 tests/benchmark_bond_dipoles_md.py --device Metal --flexible-irmof --molecules 32 --species 2 3 16 --direct-polarization off --steps 400 --sample-every 4 --initialization 0 --max-drift 0.001 --repeats 9 --baseline-exe "$BASELINE"
```

| Baseline | Components | Sampling speedup | Step speedup | Faster steps |
|:---------|-----------:|-----------------:|-------------:|-------------:|
| Batched | 2 | 0.91× | 0.92× | 0/9 |
| Batched | 3 | 0.89× | 0.92× | 0/9 |
| Batched | 16 | 0.90× | 0.92× | 1/9 |
| Batched with cutoff fix | 2 | 1.00× | 1.00× | 5/9 |
| Batched with cutoff fix | 3 | 1.01× | 1.00× | 4/9 |
| Batched with cutoff fix | 16 | 1.03× | 1.02× | 8/9 |

Against the preceding batched implementation the full step took about
8–9% longer. The intermediate build already included the more precise
cutoff test, the shared topology sums and matrix reuse. It still used
the old product kernels. Relative to that build, the tiled version took
about the same time at two and three components and was about 2% faster
at 16. This places most of the additional cost before the tiling change.
The measurements do not separate the costs of the individual changes
in the intermediate build.

#### Two-component OpenCL timings

Each comparison below uses nine pairs of 400-step trajectories, with
32 CO₂ molecules in one mobile IRMOF-1 unit cell and polarization off.
The first two rows repeat the earlier comparison of the original and
batched samplers. The other rows compare the batched and tiled samplers.
Speedups are the medians of the nine within-pair time ratios.
The last column counts pairs with a faster full production step.

```sh
python3 tests/benchmark_bond_dipoles_md.py --device OpenCL --flexible-irmof --molecules 32 --species 2 --direct-polarization off --steps 400 --sample-every 4 --initialization 0 --max-drift 0.001 --repeats 9 --baseline-exe "$BASELINE"
```

| Comparison | Steps per sample | Sampling speedup | Step speedup | Faster steps |
|:-----------|-----------------:|-----------------:|-------------:|-------------:|
| Original to batched | 4 | 1.47× | 1.09× | 9/9 |
| Original to batched | 8 | 1.47× | 1.04× | 9/9 |
| Batched to tiled | 4 | 1.32× | 1.24× | 8/9 |
| Batched to tiled | 8 | 1.01× | 0.99× | 3/9 |

The earlier two-component slowdown did not recur in the matched
original-to-batched runs. Sampling was faster in all 18 pairs. For the
tiled build, timing also varied outside sampling. Subtracting sampling
time from production time in each run, the median remaining cost changed
from 1.470 to 1.171 ms per step at interval four and from 1.471 to
1.486 ms at interval eight. These measurements do not isolate a device
or driver cause. Use the paired timings at the intended sampling
interval when estimating the overall effect.

#### Mixture stability and binary restarts

```sh
python3 tests/benchmark_bond_dipoles_md.py --device Metal OpenCL --flexible-irmof --molecules 16 --methane 16 --initialization 0 --steps 10000 --stability
```

This runs NVE, NVT, NPT and NPTPR with polarization off and on. Each
case checks the conserved quantity, then resumes from a checkpoint
200 steps before the end. The check compares the sampled cell and
potential, kinetic and conserved energies against the uninterrupted
trajectory and verifies that the mesh dimensions stayed the same.

The table shows the largest relative errors measured with the batched
sampler over the four combinations of device and polarization setting in
each ensemble. The restart column
uses the largest difference across all replayed samples, scaled by the
magnitude of the uninterrupted value with a minimum denominator of one.

| Ensemble | Maximum sampled drift | Maximum restart difference |
|:---------|----------------------:|---------------------------:|
| NVE | 2.260e-06 | 0.000e+00 |
| NVT | 3.427e-06 | 4.727e-07 |
| NPT | 3.475e-06 | 2.590e-07 |
| NPTPR | 3.455e-06 | 4.106e-07 |
