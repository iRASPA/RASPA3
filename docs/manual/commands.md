# Simulation input options
\page commands Commands

`RASPA` is driven by a single JSON input file, `simulation.json`. This file
selects the type of simulation, sets the global run length, and describes one
or more *systems* and the *components* (molecules) that live in them. This page
documents the available keywords. Keyword names are matched case-insensitively.

## Table of Contents

<!-- TOC -->
* [Input sections](#input-sections)
* [RASPA stages](#raspa-stages)
* [General options](#general-options)
  * [Simulation types](#simulation-types)
  * [Simulation duration](#simulation-duration)
  * [Restart and crash-recovery](#restart-and-crash-recovery)
  * [Printing options](#printing-options)
  * [Parameter tuning](#parameter-tuning)
  * [Threading and reproducibility](#threading-and-reproducibility)
  * [Systems & Components](#systems-components)
* [System options](#system-options)
  * [Operating conditions and thermostat/barostat-parameters](#operating-conditions-and-thermostatbarostat-parameters)
  * [Box/Framework options](#boxframework-options)
  * [Force field definition](#force-field-definition)
  * [System `MC`-moves](#system-mc-moves)
  * [Cross-links between molecules](#cross-links)
  * [Polymerization (free-radical chain growth)](#polymerization)
  * [Molecular dynamics parameters](#molecular-dynamics-parameters)
  * [Options to measure properties](#options-to-measure-properties)
    * [Output pdb-movies](#output-pdb-movies)
    * [Histogram of the energy](#histogram-of-the-energy)
    * [Histogram of the number of molecules](#histogram-of-the-number-of-molecules)
    * [Radial Distribution Function (RDF) force-based](#radial-distribution-function-rdf-force-based)
    * [Radial Distribution Function (RDF) conventional](#radial-distribution-function-rdf-conventional)
    * [Mean-Squared Displacement (MSD) order-N](#mean-squared-displacement-msd-order-n)
    * [Radical waiting times (polymerization)](#radical-waiting-times)
    * [Density grids](#density-grids)
* [Force field options](#force-field-options)
  * [Configurational-bias and recoil-growth options](#cbmc-options)
* [Component options](#component-options)
  * [Component properties](#component-properties)
  * [Component analyses](#component-analyses)
    * [Histograms of the intra-molecular geometry](#histograms-of-the-intra-molecular-geometry)
    * [Molecule shape: the gyration-tensor family](#molecule-shape)
    * [Molecule backbone: chain statistics](#molecule-backbone)
    * [End-to-end vector autocorrelation function and relaxation time](#end-to-end-autocorrelation-function)
  * [Component `MC`-moves](#component-mc-moves)
<!-- TOC -->

----------------------------------------------------------------------------------

## Input sections <a name="input-sections"></a>

A minimal input file has three parts: a set of top-level (general) options, a
`"Systems"` list, and a `"Components"` list. The example below runs a molecular
dynamics simulation of CO<sub>2</sub> in the framework Cu-BTC.

```json
{
  "SimulationType" : "MolecularDynamics",
  "NumberOfProductionCycles" : 100000,
  "NumberOfInitializationCycles" : 1000,
  "NumberOfEquilibrationCycles" : 10000,
  "PrintEvery" : 1000,

  "Systems" : [
    {
      "Type" : "Framework",
      "Name" : "Cu-BTC",
      "NumberOfUnitCells" : [1, 1, 1],
      "ChargeMethod" : "Ewald",
      "ExternalTemperature" : 323.0,
      "ExternalPressure" : 1.0e4,
      "OutputPDBMovie" : false,
      "SampleMovieEvery" : 10
    }
  ],

  "Components" : [
    {
      "Name" : "CO2",
      "FugacityCoefficient" : 1.0,
      "TranslationProbability" : 0.5,
      "RotationProbability" : 0.5,
      "ReinsertionProbability" : 0.5,
      "SwapProbability" : 0.0,
      "WidomProbability" : 0.0,
      "CreateNumberOfMolecules" : 20
    }
  ]
}
```

Unknown keywords are rejected: if a general, system, component, or reaction key
is not recognized, `RASPA` stops with an error naming the offending key. This
helps catch typos early.

----------------------------------------------------------------------------------

## RASPA stages <a name="raspa-stages"></a>

A Monte Carlo simulation in `RASPA` is executed as a sequence of four
consecutive stages. Each stage runs a number of cycles (set through the
corresponding `NumberOf...Cycles` command) and writes its own status report to
the output file. The stages always run in the order below, and a stage is simply
skipped when its number of cycles is `0`.

1.  **Pre-initialization**
    (`"NumberOfPreInitializationCycles"`)\
    An optional relaxation stage that runs *before* the regular initialization.
    It uses a restricted set of moves only: translation, rotation, reinsertion,
    and partial-reinsertion. Because none of these moves changes the number of
    molecules, this stage keeps the composition of the system fixed while
    relaxing the initial configuration. It is mainly used to remove close
    contacts and overlaps that can appear right after molecules are created or
    read from a restart file, so that the subsequent stages start from a
    reasonable configuration. Statistics gathered here are not used for the
    final averages.

2.  **Initialization**
    (`"NumberOfInitializationCycles"`)\
    The first stage in which the full set of configured Monte Carlo moves is
    used, including moves that insert and delete molecules (e.g. swap moves in
    the grand-canonical ensemble). This stage brings the system towards its
    equilibrium state, for example towards the equilibrium loading in an
    adsorption simulation. Statistics gathered here are not used for the final
    averages.

3.  **Equilibration**
    (`"NumberOfEquilibrationCycles"`)\
    Continues to equilibrate the system with the full set of moves. For
    Continuous Fractional Component Monte Carlo (`CFCMC`) this stage is also used
    to measure the λ biasing factors using Wang-Landau estimation, so that the
    fractional molecule samples all λ values uniformly during production.
    Statistics gathered here are not used for the final averages.

4.  **Production**
    (`"NumberOfProductionCycles"`)\
    The main stage during which the thermodynamic properties of interest
    (loadings, energies, pressures, enthalpies of adsorption, radial distribution
    functions, etc.) are sampled and averaged. Block averages are computed over
    this stage to provide error estimates. Any biasing factors determined during
    equilibration are kept fixed.

In all cases a Monte Carlo *cycle* consists of $N$ steps, where $N$ is the
number of molecules (with a minimum of 20). During each cycle, on average, one
Monte Carlo move is attempted per molecule. The CPU time spent in each stage is
reported separately at the end of the simulation.

----------------------------------------------------------------------------------

## General options <a name="general-options"></a>

### Simulation types <a name="simulation-types"></a>

-   `"SimulationType" : "MonteCarlo"`\
    Runs the Monte Carlo engine. The ensemble is not stated explicitly but is
    deduced from the Monte Carlo moves that are switched on. A hybrid MC/MD
    scheme can be obtained by enabling the hybrid `MD`-move.

-   `"SimulationType" : "EnergyEvaluation"`\
    Loads the systems (including any per-system `"RestartFileName"` coordinate
    snapshots), computes the potential energy exactly once, writes
    `output/energy_evaluation.json`, prints the decomposition, and exits without
    attempting a Monte Carlo move. This is the supported way to compare a fixed
    configuration between force fields or between classical and MBX energy
    models. Binary driver checkpoints are intentionally not accepted in this
    mode.

-   `"SimulationType" : "MolecularDynamics"`\
    Runs the Molecular Dynamics engine. The ensemble must be specified
    explicitly through the `"Ensemble"` key. Polarization requires full
    Ewald electrostatics. Permanent bond dipoles are optional.

-   `"SimulationType" : "MolecularDynamicsSpatialDecomposition"`\
    (aliases `"SpatialDecompositionMolecularDynamics"`, `"MolecularDynamicsSD"`)\
    Molecular dynamics of molecules in a box with a multithreaded
    spatial-decomposition force engine, for large systems (tens of thousands
    of atoms and more). The pre-initialization and initialization stages are
    the ordinary serial Monte Carlo cycles of `"MolecularDynamics"`; the
    equilibration and production stages integrate the equations of motion
    with forces from a domain-decomposed engine that replaces the
    all-pairs and direct k-space code:

    -   the box is divided into `"NumberOfThreads"` sub-domains (a
        \f$p_x \times p_y \times p_z\f$ grid of staggered slabs with the
        smallest surface, or the grid given by `"DomainGrid"`) whose cut
        planes are placed on the atom positions at every neighbour-list
        rebuild so that all threads own the same number of atoms; each
        thread works on a compact private copy of its atoms and of the
        *ghost images* it interacts with (atoms of other sub-domains, or
        periodic images, with the periodic shift resolved when the Verlet
        list is built, so the pair kernel needs no minimum-image
        operation). Every pair of the system is evaluated once with
        Newton's third law; the forces on the ghost images are collected
        by the owning threads after the pair phase. The neighbour search
        uses cells of a third of the cutoff plus skin and tests the
        candidates per cell pair on wrapped positions with the box
        translation of the cell pair applied once, and the lists are
        rebuilt only when an atom has moved more than half the skin;
    -   for a force field of plain 12-6 Lennard-Jones pairs (truncated or
        shifted) with Ewald or no electrostatics and fully coupled atoms, a
        specialised pair kernel is used with the Ewald real-space term
        \f$\mathrm{erfc}(\alpha r)/r\f$ tabulated as a cubic Hermite spline
        in \f$r^2\f$ (no square root or division per pair; relative error
        below \f$10^{-9}\f$, force consistent with the interpolated energy);
        other pair potentials, charge methods or scaled (fractional) atoms
        use the generic kernels of the rest of the code (the status output
        names the kernel);
    -   the Ewald reciprocal sum is replaced by a particle-mesh (SPME/PPPM)
        solver: B-spline charge assignment of order
        `"PPPMInterpolationOrder"` on a mesh of spacing `"PPPMMeshSpacing"`,
        FFTs by FFTW, with the same \f$\alpha\f$ as the Ewald summation of
        the force field, so the real-space, self and exclusion terms are
        unchanged and the result converges to the exact Ewald energy and
        forces as the mesh is refined;
    -   bonded terms, the Ewald self and intra-molecular exclusion
        corrections and the molecular pressure tensor (pair, reciprocal,
        exclusion and tail contributions, corrected to the molecular
        center-of-mass virial) are computed by the same threads, so the
        NPT and NPT-PR barostats work without the \f$O(N^2)\f$ pressure
        evaluation.

    Permanent bond dipoles in fully coupled molecules use the same Ewald
    mesh and FFTs as the charges. RASPA differentiates the B-splines to
    assign each moment at its bond midpoint and to compute the forces
    and torques on its endpoints. Dipole forces use second derivatives
    of the splines, so check convergence with mesh refinement. A useful
    starting point is `"PPPMInterpolationOrder": 6` and
    `"PPPMMeshSpacing": 0.45`. The stage-start comparison reports how
    closely the mesh reproduces direct Ewald for the current system.

    The threads form a persistent team (one worker per sub-domain, the
    calling thread included) synchronized by barriers; `"NumberOfThreads" :
    1` is a valid serial cell-list/particle-mesh run through the same code
    path. Every sub-domain must be at least one cell wide along every
    axis, so the number of threads must fit the box: with
    \f$c_i = \lfloor 4 L_i^{\perp} / (r_c + \text{skin}) \rfloor\f$
    cells along axis \f$i\f$ at the finest subdivision, at most
    \f$c_x c_y c_z\f$ sub-domains are possible and each sub-domain axis
    needs \f$p_i \le c_i\f$; the input is rejected with a message when
    they do not. The minimum-image neighbour lists require
    \f$r_c + \text{skin} \le L^{\perp}_{\min} / 2\f$: since the automatic
    Coulomb cutoff (`"CutOffCoulomb" : "auto"`) is exactly half the box,
    set an explicit `"CutOffCoulomb"` (and `"CutOffVDW"`) in the force
    field.

    By default, systems with up to 4096 sites compare engine energies
    and forces with direct summation at the start of equilibration and
    production. The output shows the differences under
    `Spatial-decomposition force engine check`. The reference calculation
    scales quadratically at fixed density. Set the top-level option
    `"ValidateForceEngine": true` to run it for any system size or
    `"ValidateForceEngine": false` to skip it. The same setting controls
    the direct energy report during setup. Runs without file output
    skip both diagnostics. Production sampling and integration are
    independent of this setting. The output includes cell and domain
    layouts, mesh size and timings for each phase.

    The running pair totals include full-strength same-molecule pairs
    (1–5 and beyond). Component averages separate them from intermolecular
    pairs. In bulk systems the host uses the
    current step's reciprocal energy for a single component. For mixtures
    it uses a cutoff cell list and assigns component charges and bond
    dipoles to the same PPPM grid as the dynamics. These averages follow the mesh
    approximation, so use the direct check to assess mesh accuracy.
    Polymer link corrections, including partially formed bonds, appear in
    `crossLinkEnergy`. Resident systems with charges switched off can
    sample pairs and bonded terms directly on the device without an FFT.

    In a box, rigid, semi-flexible and flexible molecules support the
    `"NVE"`, `"NVT"`, `"NPT"` and `"NPTPR"` ensembles with bonded potentials
    and Lennard-Jones plus Coulomb interactions. Charge methods include
    Ewald, damped shifted-force, Wolf, modified shifted-force and zero-dipole.
    Permanent bond dipoles and direct polarization each require full Ewald.
    Charges alone can induce moments. Set `"OmitInterPolarization": false` to
    include real-space fields from other molecules in the box. Set
    `"UseEwaldGuestPolarization": true` to include their reciprocal field
    as well. This adds one mesh solve per step for the reaction forces
    when polarizable guests are present. On the GPU, the field neighbour
    lists use only charged sources and polarizable probes.

    A rigid framework with bond dipoles or polarization supports GPU dynamics
    in `"NVE"` and `"NVT"`. Select a GPU with `"PairDevice"` and use fully
    coupled guests, device-supported bonded terms and either plain
    Lennard-Jones (truncated or shifted) or no van der Waals interaction
    between host and guest sites. The host can polarize guests even when
    the guests themselves have no permanent dipoles. The GPU uses
    minimum-image pairs, so choose cutoffs within half the shortest
    perpendicular box width.

    For a mobile framework with bond dipoles or polarization, use `"Resident": true`
    with a GPU. You can mix `Fixed`, `Rigid` and `Flexible` groups in
    `"NVE"`, Nosé–Hoover `"NVT"`, isotropic `"NPT"` and flexible-cell
    `"NPTPR"`. At least one framework site must be mobile. To run without
    guests, use `"Components": []` and set both MC pre-initialization and
    initialization cycles to zero. For pressure control set
    `"BarostatCoupling": "Molecular"` and specify fixed Coulomb and van
    der Waals cutoffs. You can set `CutOffFrameworkVDW` for pairs
    involving the framework and `CutOffMoleculeVDW` for guest pairs.
    If the cutoffs differ, use distinct pseudo-atom types for the
    framework and guests. The largest cutoff plus the Verlet skin must
    fit within the minimum image. Scaled 1–4 van der Waals pairs use their
    own component's cutoff. With full Ewald, a scaled framework 1–4
    charge pair is excluded from the reciprocal sum at every distance.
    Its explicit minimum-image interaction therefore remains
    \(s C q_i q_j / r\) on both sides of the real-space cutoff. This
    rule also applies on the CPU, including frameworks without dipoles.
    Guest intramolecular terms retain their own cutoff convention.
    Both potential and force switching support the
    default switching distance derived from each cutoff.

    With `ComputePolarization` enabled, the full framework field induces
    guest moments. Choose which guest sources contribute to that field.

    | Guest sources | `OmitInterPolarization` | `UseEwaldGuestPolarization` |
    |---|---|---|
    | None | true | false |
    | Real space | false | false |
    | Real and reciprocal space | false | true |

    The last option reuses the permanent mesh solve. The first two
    options require one additional framework-only solve per step with
    polarizable guests. Only the framework receives the corresponding
    reciprocal reaction forces. The permanent energy and its component
    decomposition always include all sources.

    When the framework lists every non-excluded pair once in ascending
    atom-index order, with unit scaling and ordinary pair parameters for
    both van der Waals and Coulomb interactions, the GPU evaluates these
    pairs on its cutoff neighbour list. The framework retains its Ewald
    exclusions. Other pair lists, including scaled 1–4 interactions,
    use explicit GPU terms.

    Under pressure control, fixed sites follow the cell at constant
    fractional coordinates. To remove the fixed sites' mutual Ewald
    energy and stress, the GPU caches their Fourier spectra and
    adjusts the correction for the current cell. Fixed sites still
    contribute to the field at mobile sites. The cache supports any
    number of directions in isotropic NPT and up to 32 distinct axes
    under shear, within a 128 MiB spectrum budget per system. Beyond
    those limits the GPU uses a separate mesh solve.

    External fields, cross-link bonds,
    CFCMC/fractional molecules, `"OmitInterInteractions"`,
    `"UseDualCutOff"`, the stress-fluctuation elastic constants and the
    particle-exchange ensembles (`"MuVT"`, `"MuPT"`, `"MuPTPR"`) are rejected
    at input time with a message that points to `"SimulationType" :
    "MolecularDynamics"`. With the bonded terms and Ewald mesh on the
    GPU, rigid and flexible mixtures can sample component energies there
    even when the host integrates the trajectory. This also applies
    after a reaction updates the topology and recomputes the forces.
    Mobile frameworks require resident integration.
    For *k* occupied guest species with permanent charges or bond
    dipoles, a mobile framework with permanent sources needs *k*
    forward transforms. In bulk, in a rigid host or when every
    framework charge and dipole is zero, RASPA recovers the strongest
    guest source from the total and needs at most *k* − 1 transforms
    for *k* > 0. Up to eight guest grids share
    a forward FFT launch per axis. The first spectrum reuses existing
    workspace. Each additional transform needs one more half spectrum.
    Extra fixed-point spread grids use at most 12 MiB in total.
    The status report gives the number of FFT batches and combined
    bytes for extra grids and intermediate product sums.
    A species with neither charges nor permanent dipoles still contributes
    its van der Waals terms and can be polarized by other species.
    When permanent guest sources contribute to the full Ewald field,
    sampling direct polarization shares adds one forward transform per
    occupied polarizable target component. A single guest species in
    bulk uses its scalar polarization energy directly.

    For direct polarization, `properties.averageEnergies.directPolarizationByTarget`
    reports each guest component's `total`, the contribution from the
    `framework` when present, and the shares `fromComponent` in kelvin.
    Targets with zero mean polarization energy are omitted. For a target component
    $A$ and permanent source $B$, the share is
    $-\frac12\sum_{i\in A}\boldsymbol{\mu}_i^{\mathrm{ind}}\cdot\mathbf{E}_{B,i}$.
    The induced moment uses the full enabled field. Each row includes its
    own component as a source. Opposite directions can differ and individual
    shares can be positive. The target totals sum to `polarizationEnergy`,
    which enters the system energy once. The permanent pair totals retain
    their original meaning.

    Resident samples use the current neighbour lists and one wait for all
    component reductions. Coordinates stay on the device. Bonded terms,
    scaled 1–4 pairs and full-strength pairs within a molecule are
    reported separately from intermolecular terms. Flexible molecules
    use the current exclusion energies. Empty species keep zero entries
    and an empty mobile framework uses the running totals. A mobile
    host leaves all 256 guest component IDs available. Each atom stores
    its guest ID in one byte. For bulk systems with a device polymer
    overlay, sampling restores the unmodified pairs in the component
    matrix and reports the net link corrections in `crossLinkEnergy`,
    including partially formed bonds. The GPU sums these corrections
    directly over the changed terms. The independently reduced component
    sum can differ slightly from the running energy due to floating-point
    rounding and the real-space Ewald approximation.
    Changes to scaled 1–4 van der Waals
    pairs from retyping an atom stay in that component’s intramolecular
    energy, even while a bond is forming. Mobile frameworks still require
    a system without polymer links. The interval
    for these samples is the smaller of `"PrintEvery"` and one tenth
    of a block, rounded down to at least one cycle. The engine provides
    total energies, conserved-energy drift and pressure every step. Binary restarts use the engine settings
    from the new input file. Spatial decomposition stores the cell at
    the start of each MD stage to select the mesh. This keeps the same
    grid when the barostat changes the cell and the mesh settings stay
    the same. Older checkpoints use the current cell for mesh selection.

-   `"SimulationType" : "MonteCarloTransitionMatrix"`\
    Runs Monte Carlo with transition-matrix (TMMC) biasing enabled for every
    system. See the macro-state keywords in the system options. Production
    keeps the bias learned before production fixed and starts with fresh
    collection statistics. The driver continues to update ln Π throughout
    production.

    The macrostate is the molecule count of the first adsorbate. With a CFCMC
    swap on several lambda bins the chain is (N, λ) and runs from
    (minimum, 0) to (maximum, 0): both bounds are integer states. A pair swap
    is a step of the matrix whichever member of the pair is that adsorbate
    (the member with the lower index performs the move, so with a cation
    listed first the probability goes on the cation). The serial Gibbs CFCMC
    swaps (`"GibbsSwapCFCMCProbability"`, `"GibbsSwapCBCFCMCProbability"`) and
    the conventional Gibbs CFCMC moves of that adsorbate are refused; use
    `"GibbsSwapCBMCProbability"`.

    `tmmc/tmmc_statistics.txt` lists the collection matrix, the bias and
    ln Π per state. Its last column, `segment`, numbers the runs of states
    joined by links with accepted transitions in both directions. Across a
    link without them ln Π is carried flat, to keep the bias continuous; that
    step is not an estimate, so differences of ln Π mean something only inside
    one segment. The reweighted loading in the output uses the longest
    segment and says so when that is not the whole visited range.

-   `"SimulationType" : "ParallelTempering"`\
    Runs a multithreaded parallel-tempering (replica-exchange) Monte Carlo
    simulation. Exactly one system is declared in the input, with a temperature
    ladder given by the system key `"ExternalTemperatures"` (a sorted list of
    at least two temperatures); the system is replicated internally into one
    replica per temperature, and every replica runs in its own thread with its
    own random-number stream.

    Every `"ParallelTemperingSwapEvery"` cycles (default `10`, `0` disables)
    the threads synchronize on a barrier and configuration swaps between
    replicas at neighboring temperatures are attempted with acceptance rule
    min(1, exp[(β_B − β_A)(U_B − U_A)]) (extended with the Yan & de Pablo
    fugacity factor Π_i [(β_A f_A,i)/(β_B f_B,i)]^(N_B,i − N_A,i) when the
    molecule counts differ, and with the PV work term when the boxes travel
    with the configurations). The replicas keep their temperatures;
    only the configurations migrate through the ladder. The pairing offset
    alternates between sweeps, so a configuration can traverse the whole
    ladder. This is the only synchronization point between the threads besides
    the start and end of each stage.

    Every replica writes its own output file
    `output/output_{T_k}_{P}.parallel_tempering.r{k}.txt` (and `.json`) with
    the standard status reports and final averages; the combined file
    `output/output.parallel_tempering.txt` (and `.json`) holds the swap
    statistics, including a per-pair acceptance table (low acceptance for a
    particular pair marks a bottleneck in the ladder; use a denser ladder
    there) and the replica round-trip statistics: the number of round trips
    (a configuration returning to the coldest replica after having visited the
    hottest one), the mean round-trip time, the round trips of every
    individual configuration, and the up-moving fraction \f$f(T)\f$ per
    temperature (Katzgraber et al. 2006; linear from 1 to 0 for an optimal
    ladder, a plateau marks a bottleneck). The round-trip count, not the swap
    acceptance, is the measure of how well the configurations actually mix
    through the ladder. The optional property files (RDFs, density grids, energy and
    molecule-count histograms, molecule properties, movies, and the
    number-of-molecules/volume evolution files) are written per replica, keyed
    by the replica index (`.s{k}`). Restart files (JSON and binary) are not
    supported by this driver.

    The driver spawns one worker thread per temperature (plain C++ threads);
    leave `"NumberOfThreads"` at its default of `1` so the
    per-energy-evaluation thread pool stays serial and the machine is not
    oversubscribed. Note that the swap move requires rigid, whole-molecule
    replicas: systems with fractional (CFCMC) molecules, flexible components,
    or reactions reject all swap attempts.

-   `"SimulationType" : "ParallelTemperingMolecularDynamics"`\
    (aliases `"ReplicaExchangeMolecularDynamics"`, `"ParallelTemperingMD"`)\
    Runs a multithreaded replica-exchange molecular-dynamics (REMD) simulation
    (Sugita & Okamoto, Chem. Phys. Lett. 314, 141-151, 1999). Exactly one
    system is declared in the input, with a temperature ladder given by the
    system key `"ExternalTemperatures"` (a sorted list of at least two
    temperatures) and an `"Ensemble"` of `"NVT"` (the swap
    exchanges configurations and momenta only; the cell and the number of
    molecules of every replica are fixed, so the barostat and
    particle-exchange ensembles are rejected, and `"NVE"` is rejected
    because the acceptance rule of the swap is that of replicas held at
    their temperatures by a thermostat). The system is replicated
    internally into one replica per temperature, and every replica is
    integrated in its own thread with its own random-number stream and its
    own Nosé–Hoover chain at its own temperature.

    With full Ewald electrostatics, replicas can contain permanent bond
    dipoles on guest molecules and on a fixed framework. Direct polarization works
    with or without permanent dipoles. Set `"ComputePolarization": true`
    to enable it and `"UseEwaldGuestPolarization": true` to include the
    reciprocal guest field. All replicas use the same molecular topology
    and bond moments. After an accepted exchange RASPA rebuilds the fields,
    structure factors and forces before continuing the integration.

    As in `"MolecularDynamics"`, the pre-initialization and initialization
    stages are Monte Carlo cycles that relax the initial configuration; the
    equilibration and production stages integrate the equations of motion,
    one time step per cycle (Maxwell–Boltzmann velocities at the replica
    temperature are drawn at the start of the equilibration stage). Every
    `"ParallelTemperingSwapEvery"` cycles (default `10`, `0` disables; for
    MD a cycle is one time step, so a larger value such as `100`–`1000` is
    usually appropriate) the threads synchronize on a barrier and
    configuration swaps between replicas at neighboring temperatures are
    attempted with acceptance rule min(1, exp[(β_B − β_A)(U_B − U_A)]) on the
    potential energies. After an accepted swap the momenta that travelled
    with the configuration are rescaled by sqrt(T_new/T_old), so the kinetic
    parts of the Boltzmann factors cancel and the kinetic temperature of each
    replica is unchanged by the exchange; the thermostat chain is a property
    of the heat bath and stays with the replica; the conserved-energy
    reference used for the drift bookkeeping is reset (the extended-system
    energy jumps at a swap by construction). The pairing offset alternates
    between sweeps, so a configuration can traverse the whole ladder.

    Every replica writes its own output file
    `output/output_{T_k}_{P}.parallel_tempering_md.r{k}.txt` (and `.json`)
    with the MD status reports (kinetic temperatures, conserved-energy drift)
    and final averages; the combined file
    `output/output.parallel_tempering_md.txt` (and `.json`) holds the swap
    statistics, including a per-pair acceptance table (low acceptance for a
    particular pair marks a bottleneck in the ladder; use a denser ladder
    there), the replica round-trip statistics (round trips, mean round-trip
    time, up-moving fraction \f$f(T)\f$ per temperature; see
    `ParallelTempering`), and the potential- and conserved-energy drift of
    every replica.
    The optional property files (RDFs, density grids, MSD, VACF, energy and
    molecule-count histograms, molecule properties, and the
    number-of-molecules/volume evolution files) are written per replica,
    keyed by the replica index (`.s{k}`). Binary restart files are written
    at the barrier synchronization points (`"WriteBinaryRestartEvery"`, on a
    shutdown signal) and resumed with `"RestartFromBinaryFile"`.

    The driver spawns one worker thread per temperature (plain C++ threads);
    leave `"NumberOfThreads"` at its default of `1` so the
    per-energy-evaluation thread pool stays serial and the machine is not
    oversubscribed. The swap has the same compatibility requirements as the
    Monte Carlo variant (same Hamiltonian and topology in all replicas; no
    reactions or pair/group/Gibbs fractional molecules).

-   `"SimulationType" : "HyperParallelTempering"`\
    Runs a multithreaded hyper-parallel-tempering (replica-exchange) Monte
    Carlo simulation over a two-dimensional grid of state points (Yan & de
    Pablo, JCP 111(21), 9509-9516, 1999). Exactly one system is declared in the
    input, with a temperature ladder `"ExternalTemperatures"` and a pressure
    ladder `"ExternalPressures"` (both sorted lists); the system is replicated
    internally into one replica per (temperature, pressure) grid point, and
    every replica runs in its own thread with its own random-number stream.
    The pressures are converted to per-component fugacities internally: the
    fugacity coefficients are recomputed with the Peng-Robinson equation of
    state at every grid point (an explicitly given `"FugacityCoefficient"` is
    ignored, since a single value cannot be valid at all state points).

    Every `"ParallelTemperingSwapEvery"` cycles (default `10`, `0` disables)
    the threads synchronize on a barrier and configuration swaps between
    replicas at neighboring grid points are attempted with the Yan & de Pablo
    acceptance rule

    min(1, exp[(β_B − β_A)(U_B − U_A)] × Π_i [(β_A f_A,i)/(β_B f_B,i)]^(N_B,i − N_A,i))

    with per-component fugacities f_X,i (the second factor accounts for the
    different numbers of adsorbed molecules in the two configurations). The
    sweeps alternate between the temperature direction (neighboring
    temperatures at the same pressure) and the pressure direction (neighboring
    pressures at the same temperature), each with an alternating pairing
    offset, so a configuration can traverse the whole grid. The replicas keep
    their (temperature, pressure) state points; only the configurations
    migrate. This is the only synchronization point between the threads
    besides the start and end of each stage.

    Every replica writes its own output file
    `output/output_{T}_{P}.hyper_parallel_tempering.r{k}.txt` (and `.json`)
    with the standard status reports and final averages (one adsorption
    isotherm/isobar point per replica); the combined file
    `output/output.hyper_parallel_tempering.txt` (and `.json`) holds the swap
    statistics, with separate per-pair acceptance tables for the temperature
    and the pressure direction (low acceptance for a particular pair marks a
    bottleneck in the grid; use a denser ladder there). The optional property
    files (RDFs, density grids, energy and molecule-count histograms, molecule
    properties, movies, and the number-of-molecules/volume evolution files)
    are written per replica, keyed by the replica index (`.s{k}`). Restart
    files (JSON and binary) are not supported by this driver.

    The assembled adsorption isotherms are additionally written to one
    gnuplot-friendly file per temperature,
    `output/isotherm_{T}.hyper_parallel_tempering.txt`, with one block per
    component and rows ordered by increasing pressure (columns: fugacity [Pa],
    absolute loading with its confidence-interval error in molecules/cell,
    molecules/unit-cell, mol/kg-framework and mg/g-framework, and the pressure
    [Pa]). The files are overwritten every `"PrintEvery"` cycles at a swap
    synchronization point during production, and once more at the end of the
    run, so the convergence of the isotherms can be monitored while the
    simulation is running.

    The driver spawns one worker thread per grid point (plain C++ threads) — with N_T temperatures and N_P pressures that is N_T × N_P
    threads, so size the grid to the machine. Leave `"NumberOfThreads"` at its
    default of `1` so the per-energy-evaluation thread pool stays serial. The
    swap move requires rigid, whole-molecule replicas: systems with fractional
    (CFCMC) molecules, flexible components, or reactions reject all swap
    attempts.

-   `"SimulationType" : "ReweightedHistogram"`\
    Runs the same multithreaded replica-exchange simulation over a
    (temperature, pressure) grid as `"HyperParallelTempering"` (one system with
    the ladders `"ExternalTemperatures"` and `"ExternalPressures"`,
    Yan & de Pablo configuration swaps, per-replica and
    combined output files, directly-measured isotherm files) and additionally
    combines the results of all threads with multiple-histogram reweighting
    (WHAM; Ferrenberg & Swendsen, PRL 63, 1195, 1989; Kumar et al., J. Comput.
    Chem. 13, 1011, 1992) into a continuous isotherm surface.

    Each replica keeps its own random stream. `"NumberOfThreads"` caps the
    number of replica workers. Omitting it allows one worker per replica.

    A cycle is a fixed number of Monte Carlo moves equal to
    `"MacroStateMaximumNumberOfMolecules"` (the same filling ceiling TMMC uses),
    not the current occupancy, so empty and filled replicas do the same amount of
    work per cycle. With `"ComputeBET"` the key may be `"auto"` or omitted: an
    unbiased GCMC scout at nitrogen P0 places N_max just above the plateau
    loading.

    Every `"SampleReweightingEvery"` production cycles (default `5`) each
    replica records a raw (N, U) sample: the molecule count of the adsorbate
    and the potential energy. At the end of the run the pooled samples are
    binned over (N, U) and the WHAM self-consistent equations for the
    grand-canonical density of states Ω(N, U) are solved in log space,

    ln Ω(N,U) = ln M(N,U) − ln Σ_i n_i exp[g_i − β_i U + N ln(β_i f_i)],
    g_i = −ln Σ_{N,U} Ω(N,U) exp[−β_i U + N ln(β_i f_i)]

    (M is the total count of a bin, n_i the sample count of grid point i, f_i
    its fugacity). The density of states is then reweighted to arbitrary
    (temperature, fugacity) points, giving smooth isotherms in between (and
    somewhat beyond) the simulated grid points from a single run. The error
    bars use leave-one-block-out jackknife solves. At a single sampled and
    requested temperature the solver sums over energy at fixed N and keeps
    the conditional mean energy for the heat of adsorption.

    Outputs, in addition to the hyper-parallel-tempering ones (which use the
    tag `reweighted_histogram` in the filenames): one reweighted isotherm per
    requested temperature, `wham/reweighted_isotherm_{T}.reweighted_histogram.txt`,
    evaluated on a fine log-spaced pressure grid (fugacity coefficients from
    the Peng-Robinson equation of state at every point; columns as in the
    directly-measured isotherm files, plus the effective sample size that
    diagnoses the overlap — small values flag extrapolation beyond the sampled
    (N, U) region); the per-state free energies g_i together with a
    self-consistency table (reweighted vs. directly-measured loading at every
    simulated grid point) in
    `wham/reweighted_free_energies.reweighted_histogram.txt`; and the WHAM
    convergence report in the combined output file. The analysis controls are
    the optional top-level keys `"ReweightingTemperatures"` (default: the
    temperature ladder), `"ReweightingPressureRange"` (default: the span of
    the pressure ladder) and `"ReweightingNumberOfPressures"` (default `100`).

    For bulk boxes (no framework) the analysis additionally computes the
    vapor-liquid equilibrium at every requested subcritical temperature with
    the equal-weight criterion (Wilding): the fugacity is bisected until the
    vapor and liquid peaks of the bimodal reweighted molecule-number
    distribution P(N) carry equal probability weight. The coexistence table
    `output/vle_coexistence.reweighted_histogram.txt` holds, per temperature,
    the coexistence fugacity, the saturation pressure (from β p V = ln Ξ,
    normalized exactly by the empty-box state when it was sampled, otherwise
    approximately by an ideal-gas reference at the dilute end of the pressure
    range; where the sampled molecule counts reach neither the vapor nor the
    loading at that dilute end, no saturation pressure is given and the column
    reads `nan`), and the saturated vapor and liquid densities in kg/m³, all with
    jackknife error bars. An error bar needs three leave-one-out solutions
    that find the coexistence (and, for the pressure, with the normalization
    of the full estimate); with fewer it reads `nan` (`null` in the JSON
    output) rather than zero. The distribution at coexistence is written to
    `output/vle_distribution_{T}.reweighted_histogram.txt` (for inspection and
    finite-size scaling). Temperatures where no bimodal distribution is found
    in the scanned pressure range (supercritical, or the sampling does not
    connect the phases) are flagged. Practical setup: place the top of the
    temperature ladder close to the critical point (there the vapor and
    liquid histograms overlap and configurations can cross between the
    phases), span the coexistence pressures with the pressure ladder, and
    start from a liquid-density configuration (`"CreateNumberOfMolecules"`) so
    both phases are visited — the liquid does not nucleate spontaneously from
    the vapor in grand-canonical sampling.

    The reweighting reuses each sampled energy U(x) at all temperatures, so
    temperature-dependent potentials (Feynman-Hibbs) are rejected, and exactly
    one adsorbate component is required (the histograms are collected over its
    molecule count); cations of a fixed number may be declared next to it.
    Transition-matrix biasing, reactions and identity changes are rejected.
    The isosteric heat of a flexible molecule lacks the mean intramolecular
    energy of its ideal-gas molecule, which the output flags. Reliable reweighting requires the (N, U) histograms of neighboring
    grid points to overlap — the same requirement as a healthy swap acceptance,
    so the per-pair acceptance tables double as an overlap diagnostic.

-   `"SimulationType" : "ParallelTMMC"`\
    Runs a multithreaded transition-matrix Monte Carlo simulation with
    windowed macrostate walkers (Errington, JCP 118, 9915, 2003; Shen &
    Errington, JCP 122, 064508, 2005). Exactly one system with exactly one
    component is declared. The macrostate range
    `"MacroStateMinimumNumberOfMolecules"` to
    `"MacroStateMaximumNumberOfMolecules"` is split into `"NumberOfWindows"`
    overlapping windows. Each temperature and window pair receives at
    least `"TMMCMinimumWalkersPerWindow"` replicas. Supply
    `"ExternalTemperatures"` for a ladder or `"ExternalTemperature"` for
    one temperature. Every active walker attempts as many Monte Carlo moves
    per cycle as the global `"MacroStateMaximumNumberOfMolecules"`.
    Each walker runs grand-canonical Monte Carlo with its own random-number
    stream. It learns a Wang-Landau bias during initialization and
    equilibration, then keeps that bias fixed throughout production.
    Each walker starts inside its window. CBMC grows molecules up to the
    lower window boundary (`"CreateNumberOfMolecules"` must not exceed the
    macrostate minimum). Walkers sample independently.

    The collection matrix records the unbiased acceptance probabilities of
    all attempted insertions and deletions — also those rejected at the
    window bounds — so the collection matrices of the windows of one
    temperature simply add, and the macrostate probability distribution over
    the full range follows from detailed balance,
    ln Π(N+1) = ln Π(N) + ln P(N→N+1) − ln P(N+1→N). The collection matrix
    is the only estimator of ln Π: increments it does not support, or that
    scatter between the blocks, are listed as warnings in the combined output
    file. The distribution is
    exact at the reference fugacity (from `"ExternalPressure"` through the
    Peng-Robinson equation of state at every temperature) and reweights
    exactly to any other fugacity, ln Π(N; f) = ln Π(N; f_ref) + N ln(f/f_ref).
    Every temperature is solved from its own walkers only, so
    temperature-dependent potentials (Feynman-Hibbs) are allowed. The error
    bars are jackknife estimates: ln Π is derived again from the production
    collection matrices with one block left out. Production starts with fresh
    statistics. Before pooling, the driver compares each shared increment
    between neighbouring windows at the same temperature. The combined
    output flags missing estimates and counts differences above 0.5 natural
    log units, and warns about them if they can change the loading. See
    `output.tmmc.windowOverlap` in the combined JSON file for
    the individual estimates.

    Outputs: per temperature, the macrostate distribution
    `output/lnpi_{T}.parallel_tmmc.txt` (ln Π(N) with jackknife errors, the
    visit histogram, and the error and block count of every
    increment; the error of ln Π reads `nan` where fewer than three
    replicates cover the same macrostates) and the reweighted isotherms on a log-spaced
    pressure grid spanning `"ReweightingPressureRange"` (default: four
    decades around the reference pressure) with
    `"ReweightingNumberOfPressures"` points (fugacity coefficients from the
    Peng-Robinson equation of state at every point; note the isotherms
    saturate artificially when ⟨N⟩ approaches the upper macrostate bound):
    the equilibrium isotherm
    `output/reweighted_isotherm_{T}.parallel_tmmc.txt` (averaged over both
    basins of Π(N)) and the adsorption and desorption branches
    `output/adsorption_isotherm_{T}.parallel_tmmc.txt` and
    `output/desorption_isotherm_{T}.parallel_tmmc.txt` — where Π(N; f) is
    bimodal (a first-order transition: capillary condensation in a pore,
    vapor-liquid in a box) the adsorption branch is the conditional average
    over the low-density basin (the metastable states followed on the way
    up), the desorption branch the conditional average over the high-density
    basin, and together they trace the hysteresis loop around the
    equilibrium step; where Π(N; f) is unimodal all three coincide (the last
    column flags the bimodal points).
    Every walker writes its own output file
    `output/output_{T}_w{w}.parallel_tmmc.r{k}.txt` (and `.json`; the direct
    averages there are biased flat-histogram averages, diagnostics only) and
    its transition-matrix statistics to
    `tmmc/tmmc_statistics_{T}_w{w}.parallel_tmmc.txt`. The combined file
    `output/output.parallel_tmmc.txt` (and `.json`) holds the macrostate
    coverage per walker (every state of a window must be visited for the
    stitched ln Π to be reliable) and the analysis report. Restart files
    (JSON and binary) are not supported by this driver.

    For bulk boxes (no framework) the analysis additionally computes the
    vapor-liquid equilibrium at every simulated subcritical temperature with
    the equal-weight criterion (Wilding): the fugacity is bisected until the
    vapor and liquid peaks of the bimodal Π(N) carry equal probability
    weight. The coexistence table `output/vle_coexistence.parallel_tmmc.txt`
    holds, per temperature, the coexistence fugacity, the saturation pressure
    (from β p V = ln Ξ, normalized exactly by the empty-box state — set the
    macrostate minimum to `0` for this; with a higher minimum it is `nan`
    unless the range reaches down to the vapor and to the loading at the
    dilute end of the pressure range), and the saturated vapor and liquid
    densities in kg/m³, all with jackknife error bars (`nan`, and `null` in
    the JSON output, with fewer than three leave-one-out solutions that find
    the coexistence); the distribution at
    coexistence is written to `output/vle_distribution_{T}.parallel_tmmc.txt`.
    Practical setup: the macrostate maximum must comfortably exceed the
    liquid peak (ρ_liq V), and the scanned pressure range must bracket the
    saturation pressures of all the temperatures. In contrast to
    grand-canonical sampling at a single state point, the flat-histogram walk
    crosses the vapor-liquid gap by construction — no starting configuration
    tricks are needed.

    Set `"NumberOfThreads"` to limit the number of walkers advancing at once.
    With numeric windows, omitting it keeps one worker thread per walker.
    With automatic windows, `"TMMCNumberOfWalkers"` can exceed the thread count.
    More windows shorten the equilibration (each walker only needs to flatten
    its own window) but every window must still be crossed many times for a
    reliable stitched distribution.

-   `"SimulationType" : "Minimization"`\
    Performs an energy minimization of the initial configuration.

    With `"UseMBX": true`, a molecular box can be minimized on the full
    MBX potential, including the one-body distortion energy. Supply the starting
    coordinates, set the MC preparation cycles to zero, and specify the
    `MBXSettingsFile`. Flexible molecules can relax internally. The Baker
    minimizer uses native CPU energy gradients by default and obtains its Hessian by
    central differences. This mode supports full mutual induction in a box
    without a framework or applied field. The final coordinates, energy
    (kcal/mol) and Cartesian gradients (kcal/mol/Å) are recorded in
    `output/minimization.s0.json` for the first system.

    Set `MBXMinimizationBoundary` in the system entry to `"Periodic"` (default)
    for the RASPA cell or `"Cluster"` for an isolated group of molecules. For a
    cluster, supply Cartesian coordinates for the whole assembly and leave the
    box in the native MBX settings empty. The coordinates can extend outside
    the nominal RASPA cell. For three isolated waters using the built-in MB-pol
    model, `"MBXMinimizationGPUWaterTrimer": true` evaluates the three-body
    energy and Cartesian gradient on CUDA. The other terms use native MBX.
    Set this option on each invocation, including a binary continuation.
    The output reports the backend and the number of trimers evaluated on CUDA.

    The default system options are `"CellType": "Fixed"` and
    `"MinimizationAlgorithm": "Baker"`. For a large box, select `"LBFGS"`
    to use analytic atomic gradients and eight displacement–gradient pairs
    without building a dense Hessian. A periodic variable cell requires L-BFGS.
    Set `ExternalPressure` in Pa. For example, these entries in `Systems[0]`
    relax the volume and molecular coordinates at 1 bar.

    ```json
    {
      "UseMBX": true,
      "MBXSettingsFile": "mbx.json",
      "MBXMinimizationBoundary": "Periodic",
      "MinimizationAlgorithm": "LBFGS",
      "CellType": "Isotropic",
      "ExternalPressure": 100000,
      "MBXMinimizationGPUWater": true
    }
    ```

    The objective is the internal energy at fixed cell and the enthalpy
    `U + P V` for a variable cell. This is a geometry optimization.
    `Isotropic` preserves the cell shape, `Anisotropic` allows independent
    axial strains and `Regular` includes the three shear strains. Rigid
    molecules follow strain through their centers of mass. Flexible atoms
    follow the lattice and can also move independently. All trial cells
    must satisfy the minimum-image cutoff. The optimizer fixes the initial
    electrostatic and dispersion FFT dimensions during the search. An
    automatically chosen odd dimension is raised to the next even size
    with prime factors at most seven. For a fixed-cell reference use the
    same explicit grids as `mbx.fixedPMEGrids` in the output.

    For periodic pure MB-pol water, select the CUDA derivative routines independently.
    `MBXMinimizationGPUWater` selects the three-body polynomial.
    `MBXMinimizationGPUWaterDimer`, `MBXMinimizationGPUWaterDispersion`
    and `MBXMinimizationGPUWaterElectrostatics` select the two-body polynomial,
    dispersion and permanent plus induced electrostatics, respectively.
    `MBXMinimizationMolecularPCG` preconditions the electrostatic solve.
    All five options default to false. Set them again on binary continuation.
    The CPU evaluates the monomer deformation, maps the virtual-site gradient
    to real atoms and applies the geometry-dependent charge derivatives.

    Use the built-in MBX 1.4.0 water parameters, sixth-order splines and
    even grids. For fixed cells give the selected terms explicit
    `grid_fftdim_elec` and/or `grid_fftdim_disp` arrays in mbx.json.
    The CUDA dipole solve uses `dipole_method = cg` and requires enough device
    memory for the pair buffer in an orthorhombic box with lengths greater than twice
    the real-space cutoff. If these conditions cease to hold, native MBX
    evaluates the complete electrostatic term. The minimization JSON
    records `gpuElectrostaticCalls`, `nativeElectrostaticFallbacks`,
    `gpuDimerCalls`, `gpuDispersionCalls` and the last squared residual.
    Check numeric agreement at the desired dipole tolerance before timing.

    In flexible bulk water Monte Carlo the permitted moves are translation,
    rotation, single-atom displacement, partial CBMC regrowth of one hydrogen
    and volume change. Keep a positive `BeadDisplacementProbability`.
    Full-molecule CBMC reinsertion remains disabled. The delayed-acceptance
    correction includes the MB-pol deformation energy. Leave
    `ReinsertionProbability` at zero. CUDA minimization options are independent
    of the Monte Carlo options.

    Stock MBX 1.4 uses different shear conventions for real and reciprocal
    dipole interactions. With that library RASPA differentiates the energy
    by central differences for shear and for axial strains in a rotated basis.
    The [optional MBX patch](../../src/raspakit/mbx/patches/mbx-1.4-symmetric-virial.patch)
    symmetrizes the real-space tensor. Apply it to a separate MBX 1.4
    source checkout and rebuild the library. On ELF systems RASPA detects
    its exported marker and uses the analytic virial. Check
    `mbx.shearDerivativeMethod` in the output for the selected method.

    On binary continuation, supply the solver and device options again.
    The cell, coordinates and fixed grids come from the checkpoint. L-BFGS
    rebuilds its history. `mbx.cellGradientStartIteration` identifies the
    geometry for the initial cell gradient of the current segment. After
    a step limit, increase `MaximumNumberOfMinimizationSteps` to continue.
    Inspect `converged` before using a structure as a minimum.

    `"ComputeElasticConstants" : boolean` optionally computes the static,
    relaxed elastic tensor after convergence. The calculation uses the full
    six-component symmetric strain basis even when the minimization used a
    fixed or restricted cell. It reports the Born, internal-relaxation, and
    hydrostatic-pressure terms, the stiffness and compliance matrices, Born
    stability eigenvalues, and Voigt/Reuss/Hill moduli. Physical-unit output is
    in GPa (compliance in GPa^-1); shear entries use engineering-strain Voigt
    order `xx, yy, zz, yz, xz, xy`.

    For a mixed framework, static cell strain keeps `Fixed` sites at their
    fractional coordinates. These sites have no internal relaxation
    coordinates. A `Rigid` group follows the cell through its center of
    mass and can translate and rotate during relaxation. `Flexible` sites
    relax individually. This convention applies to minimization and static
    elastic constants. In dynamics, `Fixed` sites remain at their laboratory
    positions and require a fixed cell.

    `"ComputeNormalModes" : boolean` optionally performs a Gamma-point
    normal-mode analysis after convergence. The generalized Hessian is
    mass-weighted (atomic masses for Cartesian degrees of freedom; molecular
    mass and the space-frame inertia tensor for rigid-molecule center-of-mass
    and orientation degrees of freedom) and diagonalized. Frequencies are
    reported per mode as omega^2, THz, cm^-1, and meV (reduced units in the
    reduced unit system); imaginary modes appear as negative frequencies.
    Orientation directions with vanishing moment of inertia (single-bead or
    linear rigid molecules) are excluded from the mass metric and show up as
    zero modes.

    `"NormalModeMovies" : boolean` optionally writes an animated PDB movie of
    every normal mode into a `normal_modes` directory (implying the normal-mode
    analysis). Each file `mode_XXXX.s{system}.pdb` animates the atoms
    oscillating along the mode's displacement pattern. `"NormalModeMoviePeriods"
    : integer` sets the number of full oscillation periods shown per movie
    (default `1`), `"NormalModeMoviePointsPerPeriod" : integer` sets the number
    of frames sampled within one period (default `16`), and
    `"NormalModeMovieAmplitude" : number` sets the maximum atomic displacement in
    Angstrom used to scale each mode (default `0.5`).

    `"ComputePhononDispersion" : boolean` optionally computes the phonon band
    structure after convergence. The image-resolved force constants are Fourier
    transformed to the k-dependent dynamical matrix `D(k)` (including the
    reciprocal-space Ewald term for charges and bond dipoles), mass-weighted, and
    diagonalized along a high-symmetry path. Rigid molecules are handled in
    generalized center-of-mass/orientation coordinates, so at the Gamma point the
    result matches `ComputeNormalModes`. `"PhononDispersionPath" : array` defines
    the path as a list of nodes in fractional reciprocal-lattice coordinates,
    each node being either a bare `[kx, ky, kz]` array or an object
    `{"Label": "X", "kPoint": [kx, ky, kz]}`; consecutive nodes form the segments.
    When omitted, a default connected `G-X-G-Y-G-Z` star along the reciprocal axes
    is used. `"PhononDispersionPointsPerSegment" : integer` sets the number of
    sampled k-points per segment (default `20`). Results are written to
    `output/minimization.s{system}.json` and to a gnuplot-friendly band file
    `output/phonon_dispersion.s{system}.txt` (frequencies in cm^-1, negative for
    imaginary/unstable modes).

    Set `"ComputePhononDensityOfStates": true` to sample a uniform grid in
    reciprocal space. `"PhononDOSMesh": [8, 8, 8]` uses eight points along
    each reciprocal axis. The density of states is written to
    `output/phonon_dos.s{system}.txt` and the minimization JSON file.

    `"ElasticEigenvalueTolerance" : real` controls the relative spectral
    threshold used to remove translational and rotational zero modes from the
    internal Hessian (default `1.0e-8`). A significant negative internal mode
    is treated as an unstable minimized structure.

-   `"SimulationType" : "ThermodynamicIntegration"`\
    Runs a Monte Carlo simulation at a fixed value of the CFCMC coupling
    parameter λ. Every component with a `"LambdaBinIndex"` gets fractional
    molecule(s) pinned at λ = binIndex / (`NumberOfLambdaBins` − 1); no
    λ-changing moves and no Wang-Landau biasing are involved. The pinned λ
    coordinate follows the component definition: with `"GroupComponents"` the
    group-swap λ is pinned (fractional molecules for the central component and
    all satellites), with `"PairComponent"` the ion-pair λ (fractional
    molecules for both components of the pair), otherwise the grand-canonical
    λ (a single fractional molecule). During production the ensemble average
    ⟨∂U/∂λ⟩ is accumulated at that λ and reported (with a block-error
    estimate) at the end of the run. Running one simulation per λ-bin and
    integrating ⟨∂U/∂λ⟩ from λ=0 to λ=1 yields the excess chemical potential
    via thermodynamic integration.

    Moves that change the λ of a fractional molecule (every CFCMC and
    CB/CFCMC move) are refused, for the components of the bath too: such a λ
    would be walked without a bias, and be in the average at every coupling.
    Moves that insert or delete whole molecules are allowed. The same holds
    for `"ParallelThermodynamicIntegration"`.

-   `"SimulationType" : "ParallelThermodynamicIntegration"`\
    Computes the full ⟨∂U/∂λ⟩(λ) curve and the excess chemical potential in a
    single multithreaded run. Exactly one system is declared in the input; it
    is replicated internally into one replica per λ-bin (replica *k* starts
    pinned at λ-bin *k*), and every replica runs in its own thread with its own
    random-number stream. Exactly one component is marked as the
    thermodynamic-integration component with `"ThermodynamicIntegration" :
    true` (a `"LambdaBinIndex"` marking also works; its value is ignored). The
    pinned λ coordinate is inferred from the component definition exactly as
    for `"ThermodynamicIntegration"` (group-swap, ion-pair, or grand-canonical
    λ).

    Every `"LambdaExchangeEvery"` cycles (default `10`, `0` disables) the
    threads synchronize on a barrier and Hamiltonian parallel-tempering
    exchanges of the λ values between replicas at neighboring λ-bins are
    attempted, with acceptance rule
    min(1, exp[−β(ΔU_A + ΔU_B)]) where ΔU_A = U_A(λ_B) − U_A(λ_A) and
    ΔU_B = U_B(λ_A) − U_B(λ_B). This is the only synchronization point between
    the threads besides the start and end of each stage. Because the exchanges
    permute the λ values over the replicas, every λ-bin is occupied by exactly
    one replica at all times and the whole curve is sampled every cycle.
    The ensemble averages (energies, pressure, loadings, radial distribution
    functions, histograms) belong to a λ, not to a replica: they move with the
    λ at an accepted exchange, so the averages a replica reports at the end,
    and the sampled property files with the index of a λ-bin, are those of
    that λ-bin. A production cycle has a fixed number of Monte Carlo steps,
    set at the start of production from the mean number of molecules of the
    replicas.

    At the end the per-bin ⟨∂U/∂λ⟩ book-keeping of all replicas is stitched
    together and integrated from λ=0 to λ=1 with three quadrature rules, each
    with a confidence interval from its block-wise integrals: a natural cubic
    spline (the recommended value), composite Simpson (1/3 rule with a 3/8
    tail for odd interval counts), and the trapezoidal rule as a baseline.
    Because the data live on fixed equidistant λ-bins, Gaussian quadrature is
    not applicable (it would require samples at the non-equidistant Gauss
    nodes); the Newton–Cotes rules and the spline are the applicable choices.
    A quadrature spread far below the sampling error confirms the λ-grid
    resolves the curvature of the curve; a large spread signals that more
    λ-bins are needed. The combined
    output file `output/output_{T}_{P}.parallel_ti.txt` (and `.json`) holds
    the stitched results and the λ-exchange statistics. In addition every
    replica writes its own output file
    `output/output_{T}_{P}.parallel_ti.r{k}.txt` (and `.json`) with the
    standard status reports every `"PrintEvery"` cycles (including the λ-bin
    the replica currently occupies), and at the end its energy-drift check,
    Monte-Carlo move statistics, averages, and its own per-bin ⟨∂U/∂λ⟩
    book-keeping (the bins it visited through accepted λ-exchanges).
    During production the current stitched curve and its running spline
    integral are additionally written to the gnuplot-friendly snapshot file
    `output/dudlambda_{T}_{P}.parallel_ti.txt` (columns: λ, ⟨∂U/∂λ⟩ [K],
    error [K]; overwritten every `"PrintEvery"` cycles at a λ-exchange
    synchronization point, and once more at the end of the run), so the
    convergence of the curve can be monitored while the simulation is
    running. Binary restart files are not supported by this driver.

    The driver spawns `NumberOfLambdaBins` worker threads (plain C++ threads);
    leave `"NumberOfThreads"` at its default of `1` so the
    per-energy-evaluation thread pool stays serial and the machine is not
    oversubscribed.

-   `"SimulationType" : "DynamicallyCorrectedTSTFreeEnergy"`\
    The free-energy half of dynamically corrected transition state theory
    (dcTST; Ruiz-Montero, Frenkel and Brey; Dubbeldam et al.): the profile
    \f$\beta F(q)\f$ of a tagged component along the barrier normal and the
    probability density \f$P(q^*)\f$ at the dividing plane, from which the
    transition-state rate follows as
    \f$k^{TST} = \tfrac12\langle|\dot q|\rangle\,P(q^*)\f$ with the thermal
    speed \f$\langle|\dot q|\rangle\f$ of the reaction bead along the normal
    (\f$\sqrt{2k_BT/\pi m}\f$ of the molecular mass for a single bead or the
    centre of mass; for an off-centre bead of a rigid molecule the rotational
    contribution is averaged over the sampled orientations). An error
    \f$\delta\f$ in \f$\beta F(q^*)\f$ is a relative error
    \f$\delta\f$ in the diffusion coefficient, so the barrier top is sampled
    by umbrella windows on one tagged molecule and combined with the unbiased
    histogram of all molecules (the *pilot*) by binned multistate reweighting
    (WHAM, equivalent to MBAR for a bias that depends on \f$q\f$ only). The
    transmission coefficients and the dynamically corrected rates
    \f$k_{A\to B}=\kappa\,k^{TST}\f$,
    \f$D_S=\kappa_S k^{TST}\lambda^2\f$, \f$D_C=\kappa_C k^{TST}\lambda^2\f$
    are computed by the companion driver `"DynamicallyCorrectedTST"`, which
    reads this run's JSON through `"FreeEnergyInput"`.

    Both dcTST drivers support direct polarization from charges and optional
    permanent bond dipoles in a box or a rigid framework. Use the same
    electrostatic settings for both stages. With `"ComputePolarization": true`,
    set `"OmitInterPolarization": false` for real-space guest fields or
    `"UseEwaldGuestPolarization": true` for real and reciprocal guest fields.
    The tagged translations and CBMC reinsertions include the change in
    polarization energy of all affected molecules in the acceptance probability.

    The reaction coordinate is the position of the reaction bead of a molecule
    (the component's `"StartingBead"`; for chains the second bead is usually
    the best choice) projected on the barrier normal; the barrier is a plane
    through `"BarrierPosition"` (fractional coordinates of the simulation box)
    with Cartesian normal `"BarrierNormal"`. After
    `"NumberOfInitializationCycles"` of unconstrained Monte Carlo the run has
    two stages: (1) `"NumberOfPilotCycles"` of unconstrained Monte Carlo, during
    which the histogram of \f$q\f$ of every molecule of the tagged component
    (converged in the cage interior; the unbiased reference state of the
    reweighting) and the joint cage-occupancy distribution \f$P(n_A,n_B)\f$
    are accumulated; the window stage also records
    \f$P(n_A,n_B|q^*)\f$ while the tagged bead is within 0.25 Å of the
    dividing plane (unbiased in the occupancies because the umbrella acts
    only on \f$q\f$), so that
    \f$k^{TST}(n_A\to n_B)/k^{TST} = P(n_A,n_B|q^*)/P(n_A,n_B)\f$;
    (2) `"NumberOfWindowEquilibrationCycles"` plus
    `"NumberOfWindowCycles"` of biased Monte Carlo per window, the windows
    distributed over the replicas (threads; with more replicas than window
    centres the centres are repeated so that every replica samples, and the
    repeats enter the reweighting as separate states). The bias of window \f$k\f$ is
    \f$w_k(q)=\tfrac12\kappa(q-q_k)^2+w_0(q)\f$, tabulated piecewise-constant
    per fine bin so that the reweighting is exact; \f$w_0\f$ is an optional
    flattening bias from the pilot (`"FlatteningBias"`, default true). Window
    centres are placed automatically over one period (`"WindowSpacing"` Å,
    default `0.5`, or `"NumberOfWindows"`), or given explicitly
    (`"WindowCenters"`, `"WindowRange"`). `"WindowStiffness"` is
    \f$\beta\kappa\f$ in Å⁻² (default \f$4/\mathrm{spacing}^2\f$, so the
    biased standard deviation is half the spacing); a window only holds the
    barrier top when \f$\beta\kappa\f$ exceeds \f$|\beta F''(q^*)|\f$ (about
    12 Å⁻² for the LTA window), so the spacing should not be much larger
    than 0.5 Å for a sharp barrier — the summary's window table (`<x>`
    far from the centre) and the overlap tell. `"MirrorSymmetry"` folds
    \f$q\to -q\f$ (a cage symmetric about the window) so that only the
    non-negative side is windowed. The reweighting lives on a fine grid
    (`"FineBinWidth"`, default `0.01` Å; with `"CageOccupancies"` it is
    adjusted so that the dividing surface is a bin edge); \f$P(q^*)\f$ is
    normalized over the cage period, and the output warns when part of that
    period holds no samples (windows on the barrier only and no pilot: the
    wells are then missing from the normalization and \f$P(q^*)\f$ is far
    too high). \f$P(q^*)\f$ is the value of a
    parabola fitted to \f$\ln P\f$ over `"BarrierFitRange"` Å about the plane
    (default `0.3` Å), not a bin average. The tagged molecule is moved by a
    biased translation (`"MaximumTranslationTagged"`) and a biased CBMC
    reinsertion within the window support
    (`"ReinsertionTaggedProbability"`, at least 0 and below 1: the
    translation is what brings a tagged molecule into the support). In the unconditioned (periodic)
    mode that support is the circle-arc of radius four standard deviations
    about the window centre, so a window that straddles \(\pm\lambda/2\)
    wraps; occupancy and mirror windows are clipped to the grid. A fixed fraction
    `"TaggedMoveFraction"` (default `0.5`) of the window-stage steps selects
    the tagged molecule, the rest a random molecule, so that the window
    histogram does not starve at high loading.

    Geometry keys (`"TaggedComponent"`, `"BarrierPosition"`,
    `"BarrierNormal"`, `"LatticeDistance"`, `"CageCenter"`,
    `"CageOccupancies"`, `"NumberOfReplicas"`) are shared with the
    transmission driver so that the `"dcTST"` block can be copied between
    the two inputs. Exactly one system is declared; it is replicated into
    `"NumberOfReplicas"` independent replicas (default `"NumberOfThreads"`).
    The framework must be rigid and the tagged component rigid or fully
    flexible; use blocking pockets for cages that are inaccessible
    dynamically but reachable by Monte Carlo insertion. Output:
    `output/output_{T}_{P}.dctst_free_energy.txt` (`.json`) with
    \f$P(q^*)\f$ and \f$k^{TST}\f$ (the JSON is the `"FreeEnergyInput"` of
    the transmission driver), per-replica logs, and the gnuplot-friendly
    profiles `dctst/free_energy_profile_{T}_{P}.txt` (reporting bins) and
    `dctst/free_energy_profile_fine_{T}_{P}.txt`. The occupancy
    distribution is written to `dctst/cage_occupancy_distribution_{T}_{P}.txt`.
    The summary lists per window the mean and width of the sampled
    coordinate, the mean bias \f$\langle w_k\rangle\f$, the histogram
    overlap with the next window and the reweighting free energy
    \f$g_k\f$, the full overlap matrix of all states (pilot included), the
    rms deviation between the pilot histogram and the reweighted profile
    where the pilot is well sampled (a consistency check of the windows and
    the bias table), the bin estimate of \f$P(q^*)\f$ next to the fitted one,
    the curvature \f$\beta F''(q^*)\f$ (negative at a barrier) and the block
    error from half the blocks. `"WriteWindowHistograms"` (default true)
    writes `dctst/window_histograms_{T}_{P}.txt` with the fine histograms and
    bias tables of all states, from which the reweighting can be redone
    independently (`examples/non_basic/17_dctst_free_energy_methane_in_lta/scripts/check_wham.py`).
    Binary restart files are not supported.

-   `"SimulationType" : "DynamicallyCorrectedTST"`\
    The transmission half of dcTST: the self and collective transmission
    coefficients \f$\kappa_S\f$ and \f$\kappa_C\f$ from short trajectories
    started on the dividing surface. Combined with the probability density
    \f$P(q^*)\f$ from the free-energy driver (its JSON through
    `"FreeEnergyInput"`, or `"BarrierProbability"` and
    `"BarrierProbabilityError"` given directly, in Å⁻¹) the hopping rate
    to one neighboring cage and the diffusion coefficients follow as
    \f$k_{A\to B} = \kappa_S \, k^{TST}\f$ with
    \f$k^{TST} = \tfrac{1}{2}\langle|\dot q|\rangle \, P(q^*)\f$
    (now with the *measured* mean speed of the reaction bead at the plane)
    and \f$D_S = \kappa_S k^{TST} \lambda^2\f$,
    \f$D_C = \kappa_C k^{TST} \lambda^2\f$ (a lattice of equivalent cages
    with one window per lattice direction; \f$\lambda\f$ is the cage-to-cage
    distance). \f$\kappa_C\f$ is accumulated from the net cage displacement
    of *all* molecules during the same trajectories, resolved per shell of
    cages around the two cages of the hop and per component. Without
    `"FreeEnergyInput"` or `"BarrierProbability"` only the transmission
    coefficients are reported.

    Polarized transmission trajectories require full Ewald electrostatics.
    The integrator includes polarization forces in both directions of each
    trajectory pair. Set `"TrajectoryThermostat": "None"` to check energy
    conservation. External fields and mobile frameworks are unsupported.

    The reaction coordinate and the barrier geometry are the same as for
    the free-energy driver (copy the `"dcTST"` geometry keys). Cages are
    indexed by \f$\lfloor q/\lambda \rfloor\f$ of the unwrapped reaction
    coordinate. The whole run samples the constrained ensemble: molecule 0
    of the tagged component has its reaction bead held on the barrier plane
    (in-plane translation and in-plane CBMC reinsertion moves with
    `"MaximumTranslationInPlane"` and `"ReinsertionInPlaneProbability"`)
    while all other molecules are sampled with their ordinary
    single-molecule moves: translation, rotation, (multi-trial and partial)
    reinsertion, pivot, crankshaft, reptation, concerted rotation, bead
    displacement and bead flip. Any other move (swaps of every kind, Widom,
    identity changes, volume and connectivity-altering moves) is refused by
    both dcTST drivers, as is reptation together with `"CageOccupancies"`. The
    starting configuration is built in the order used by RASPA2: the
    molecules created with the system are discarded (except
    extra-framework cations and components without any move, which stay
    where they are), the tagged molecule is
    grown first with its bead on the plane into the empty framework (a
    window centre is tried first, so this always succeeds), and the
    remaining `"CreateNumberOfMolecules"` − 1 molecules of the tagged
    component and the molecules of the other components are then CBMC-grown
    around it; placing the tagged molecule into an already filled system
    would fail at loadings where every window holds a molecule. The run has
    `"NumberOfInitializationCycles"` of constrained Monte Carlo (move
    statistics are reset afterwards), then
    `"NumberOfConstrainedEquilibrationCycles"` and
    `"NumberOfTransmissionCycles"` of constrained Monte Carlo during which
    the trajectories are launched. Every
    `"LaunchTrajectoryEvery"` production cycles, `"TrajectoriesPerConfiguration"`
    pairs of trajectories of `"TrajectoryTime"` ps (the system
    `"TimeStep"`) are started from the current configuration with
    Maxwell–Boltzmann velocities, forward and time-reversed, and the
    transmission functions \f$\kappa_S(t)\f$ and \f$\kappa_C(t)\f$ are
    accumulated every `"SampleTrajectoryEvery"` steps; collective
    contributions are resolved up to `"MaximumCollectiveShell"` cages from
    the hop. The plateau values are averaged over `"PlateauWindow" : [begin,
    end]` (ps; default the second half of the trajectory; it must lie within
    the trajectory). The collective values are those of the tagged
    component; the cross terms with other components are the per-component
    columns of the transmission file. All keys live in
    a `"dcTST"` object of the system block; `"TaggedComponent"` (a component
    name) and `"LatticeDistance"` (Å) are required. `"CageCenter" : [fx, fy,
    fz]` gives the centre of a cage in fractional coordinates of the
    framework *unit cell* (for LTA with the sodalite cage at the origin
    `[0.5, 0.5, 0.5]`); it anchors the cage lattice of the occupancy-resolved
    and event-terminated modes and must lie half a lattice distance from the
    barrier plane. Without it the lattice is anchored at `"BarrierPosition"`
    shifted by \f$\lambda/2\f$, which is only a cage centre when that
    *supercell* fraction happens to coincide with one (for LTA: an odd number
    of unit cells in the plane); the summary prints the unit-cell fractional
    centre actually used, which should be checked.

    `"BarrierNormal"` must be the normal of a lattice plane (h k l) of the
    simulation box (a normal within about 0.8° of one, e.g. the x axis of a
    nearly orthogonal triclinic cell, is snapped onto it), and the box must
    repeat a whole number of `"LatticeDistance"`s along it. The cage lattice
    has one cage per unit cell unless `"CagesPerUnitCell" : [n1, n2, n3]`
    divides the unit cell into sub-cells (e.g. `[2, 2, 2]` for the eight
    α-cages of the conventional LTA cell; a centred cell such as hexagonal
    CHA needs its primitive cell instead). The cages partition space along
    the barrier only when the normal is perpendicular to the cage planes of
    one axis (in a non-orthogonal cell the reciprocal-lattice direction, not
    the lattice vector; the barrier plane must have a single non-zero Miller
    index), `"LatticeDistance"` equals their spacing and the
    barrier lies midway between cage centres. The occupancy-resolved
    (`"CageOccupancies"`) and event-terminated modes require this and are
    refused otherwise; in the other modes the occupancy classes are then
    left out. The hybrid estimator (`"HandoverTimes"`) needs at least four
    cages along the normal.

    In a rigid framework at low loading a molecule that crosses the window
    keeps its excess energy: nothing thermalizes it in the next cage, so it
    runs on to a second window or bounces back through the first one and
    \f$\kappa(t)\f$ has no plateau (Kramers' energy-diffusion limit; the
    original RASPA2 implementation hid this by terminating the trajectory at
    the next cage). A stochastic bath standing in for the lattice vibrations
    is therefore applied to all molecules during the trajectories:
    `"TrajectoryThermostat" : "Andersen"` (default; every molecule gets a
    fresh Maxwell–Boltzmann velocity with probability `"BathRate"`·Δt per
    step, the dynamics between collisions is exactly Hamiltonian),
    `"Langevin"` (Ornstein–Uhlenbeck friction and noise with friction
    `"BathRate"` on the translational and body-frame angular velocities), or
    `"None"` (plain NVE; the right choice at loadings where the other
    molecules themselves thermalize a molecule within the cage, as in the
    methane-in-LTA example at six molecules per cage, and the diagnostic mode
    at low loading). `"BathRate"` is in ps⁻¹ (default `1.0`);
    it should lie between the time scale of the recrossing dynamics in the
    window (~0.1–0.3 ps, so the barrier dynamics is unperturbed) and the cage
    residence time \f$1/k\f$, a range of several decades over which
    \f$\kappa\f$ is insensitive to it — verify this with two or three values.
    Two diagnostics quantify the problem for any run: the *long-jump
    fraction* (trajectories in which the tagged molecule left the pair of
    cages A/B, i.e. reached a second window; it should be ≈0 for a
    well-defined plateau) and the *committed* estimator of \f$\kappa_S\f$,
    in which the side-of-the-plane value is frozen once \f$|q|\f$ reaches
    `"CommitDistance"` (Å; default and maximum \f$\lambda/2\f$, the cage
    centre) — the
    RASPA2 convention — together with its *committed fraction*. The
    net-cage-count, two-state and committed values of \f$\kappa_S\f$ agree
    when the molecules are thermalized in the cage. When `"FreeEnergyInput"`
    supplies a profile the run also reports the *committor-smoothed*
    \f$\kappa_S\f$ (Ruiz-Montero, Frenkel and Brey): the step of the net
    cage count at every window is replaced by the committor
    \f$p_B(q)\f$ of that profile, which removes the variance of the A/B
    decision. It is the recommended recrossing factor for the rates and
    for \f$D_S\f$ (`kappaSelfSmooth`, `kSelfSmooth`, `DSelfSmooth`).

    Exactly one system is declared; it is replicated into `"NumberOfReplicas"`
    independent replicas (default `"NumberOfThreads"`), each with its own
    thread and random-number stream, and the results are averaged over
    replicas and blocks with 2σ errors. Use blocking pockets for cages that
    are inaccessible dynamically but reachable by Monte Carlo insertion (the
    sodalite cages of LTA, for instance); the in-plane moves respect them.
    The framework must be rigid and the tagged component rigid or fully
    flexible. Output: `output/output_{T}_{P}.dctst.txt` (`.json`) with the
    combined results, `output/output_{T}_{P}.dctst.r{k}.txt` per replica, and
    the gnuplot-friendly `dctst/transmission_function_{T}_{P}.txt`
    (\f$\kappa_S(t)\f$, its two-state Bennett–Chandler, committed and
    committor-smoothed variants, and \f$\kappa_C(t)\f$ per shell and per
    component). The energy
    drift of the trajectories (NVE only) and \f$\langle|\dot q|\rangle\f$
    (compare with \f$\sqrt{2k_BT/\pi m}\f$) are reported as checks. Binary
    restart files are not supported by this driver; instead the run is made
    recoverable and poolable in three ways. (i) A termination signal
    (SIGTERM, SIGINT or SIGUSR1 — e.g. the scheduler's warning ahead of the
    wall-time kill, `#SBATCH --signal=B:USR1@900` forwarded to the process)
    stops every replica at the next cycle boundary, abandoning a trajectory
    pair in progress, after which the normal analysis and output are written
    over the completed pairs (the summary and the JSON, `"stoppedEarly"` and
    `"transmissionCyclesCompleted"`, say so). (ii) `"WritePairRecords"`
    (default true) writes one line per completed trajectory pair, flushed,
    to `dctst/pairs_{T}_{P}.r{k}.txt` per replica: the weight
    \f$|\dot q|\f$, the final net cage counts and \f$Q_{\mathrm{local}}\f$
    of both members, their status (event-ended, capped, never committed),
    termination and commitment times, terminating channel, the crossings
    before and after commitment, the energy drift, and the plateau averages
    of the self (net count, two-state, committed) and collective
    displacements. Every estimator of the summary is a ratio of sums over
    these lines (the formulas are in the file header), so the files of
    several replicas and independent runs can be concatenated and the
    estimators pooled exactly, re-blocked or bootstrapped, and a run that
    was killed keeps all its completed pairs. (iii) `"SnapshotInterval"`
    (seconds, default 600; 0 disables) makes every replica write its full
    accumulators (the block sums of \f$\kappa_S(t)\f$, \f$\kappa_C(t)\f$ per
    shell and component, and the event counters) as
    `dctst/accumulator_{T}_{P}.r{k}.json`, replaced atomically, from which
    the transmission functions of a killed run can be rebuilt
    (\f$\kappa_S(t) = \sum_b \mathrm{self}[b][t] / \sum_b \mathrm{speed}[b]\f$,
    pooled over replicas and runs).

    *Occupancy-resolved mode* — `"CageOccupancies" : [n_A, n_B]` (molecules
    of the tagged component; cations and other components are not counted
    and not moved to set the occupancies). In a cage
    system the correlations that distinguish \f$D_C\f$ from \f$D_S\f$ act on
    the time scale of the hops themselves (a hop leaves a vacancy that is
    refilled much later), not within a picosecond trajectory, so the
    collective transmission function above only captures the fast, concerted
    part. The occupancy-resolved mode measures instead how the hopping rate
    depends on the local environment: the two cages that share the window
    of the tagged molecule are held at fixed occupancies, \f$n_A\f$
    molecules in the cage it hops from (itself included) and \f$n_B\f$ in
    the cage it hops to (all components counted). Cages are the unit cells
    of the framework lattice, centred half a lattice distance behind the
    barrier plane (so for LTA the \f$\alpha\f$-cages, with the plane through
    the 8-rings). In the transmission stage every move of another molecule
    that would change either occupancy is rejected (a hard-wall constraint,
    which preserves detailed balance), the in-plane moves of the tagged
    molecule may carry it to any window of the plane whose two cages have
    the requested occupancies, and the starting configuration is prepared by
    moving molecules into or out of A and B. The result is the conditioned
    transmission coefficient \f$\kappa(n_A,n_B)\f$. The matching
    free-energy run (the same `"CageOccupancies"` in
    `"DynamicallyCorrectedTSTFreeEnergy"`) accumulates the profile of the
    tagged component over cage A only for the requested occupancies (file
    `dctst/conditioned_free_energy_profile_{T}_{P}.txt`, \f$q\f$ from the
    centre of A at 0, the window towards B at \f$\lambda/2\f$), which
    gives \f$P(q^*|n_A,n_B)\f$ and hence
    \f$k(n_A\!\to\!n_B)=\kappa(n_A,n_B)\,k^{TST}(n_A,n_B)\f$ when that
    JSON is read as `"FreeEnergyInput"`. The free-energy driver also records
    the joint distribution \f$P(n_A,n_B)\f$ of the occupancies seen by a
    molecule and its neighbour across the window, and
    \f$P(n_A,n_B|q^*)\f$ at the dividing plane
    (`dctst/cage_occupancy_distribution_{T}_{P}.txt`, and \f$\langle
    n_A\rangle\f$, \f$\langle n_B\rangle\f$ in the summary). An unconditioned
    transmission run classifies every trajectory member by the launch
    occupancies \f$(n_{\mathrm{from}}, n_{\mathrm{to}})\f$ and reports
    \f$\kappa(n,n')\f$ per class; combined with
    \f$k^{TST}(n\to n') = k^{TST}\,P(n,n'|q^*)/P(n,n')\f$ this is the
    post-stratified rate table \f$k(n\to n')\f$ of one run (JSON
    `results.occupancyClasses` and `results.occupancyRates`; the
    consistency check is
    \f$\sum P(n,n')\,k(n\to n') = \kappa\,k^{TST}\f$). Conditioned runs
    (`"CageOccupancies"` listed in `"OccupancyRateInputs"`) remain optional
    overrides. The full set \f$\{k(n_A\!\to\!n_B)\}\f$ is the input of a
    lattice (master-equation or kinetic Monte Carlo) model that yields
    \f$D_S\f$ and \f$D_C\f$ including the vacancy-mediated correlations.
    The D values printed in this mode are
    those of a hypothetical lattice in which every window had the requested
    occupancies. Requires a framework with at least two unit cells along
    the barrier normal; \f$n_A \ge 1\f$. `"MirrorSymmetry"` is not available
    with `"CageOccupancies"`.

    *Event-terminated trajectories* — `"TrajectoryTermination" : "Event"`
    (default `"FixedTime"`, the behaviour described above) with
    `"TerminationEvents" : n` (default `1`). Instead of integrating every
    trajectory for the full `"TrajectoryTime"`, each trajectory is stopped
    at the \f$n\f$-th *local axial event* after the tagged molecule has
    committed to a cage (\f$|q| \ge\f$ `"CommitDistance"`); `"TrajectoryTime"`
    then only caps the trajectory, and capped trajectories are kept with
    their final values. The events are the hops along the barrier normal in
    the column of cages \f$A', A, B, B'\f$ around the tagged window (\f$A\f$
    the cage of departure, \f$B\f$ the cage of arrival, \f$A'\f$ behind
    \f$A\f$, \f$B'\f$ beyond \f$B\f$): any molecule, the tagged one included,
    crossing one of the windows \f$W(A'|A)\f$, \f$W(A|B)\f$ or \f$W(B|B')\f$.
    A hop is registered when the reaction bead is more than half a cell plus
    the commit distance away from the centre of the cage the molecule was
    last assigned to (the same hysteresis as the commitment of the tagged
    molecule, so a bead oscillating in a window does not generate events);
    lateral hops and hops elsewhere in the lattice are not events. The
    tagged molecule's own later hops (a back-hop \f$B\to A\f$ or a forward
    hop \f$B\to B'\f$) are events too. After termination the stored
    transmission functions hold their final values, so the plateau estimates
    remain defined. Two additional estimators are formed from the values at
    termination: \f$\kappa_S^{\mathrm{event}}\f$ (the net cage count of the
    tagged molecule; the committed estimator is kept alongside) and
    \f$\kappa_C^{\mathrm{event}}\f$, in which the tagged displacement is
    augmented by \f$Q_{\mathrm{local}}\f$, the signed number of axial
    crossings of the other molecules in the column from \f$t=0\f$ (±1 per
    crossing, positive along the normal). Terminating at the first event
    makes this a first-order truncation of the collective correlations: the
    *back-correlation factor* \f$f=\kappa_S^{\mathrm{event}}/
    \kappa_S^{\mathrm{committed}}\f$ measures the recrossings of the tagged
    molecule that occur after commitment but before any other local hop, and
    the *collective excess* \f$\epsilon=\kappa_C^{\mathrm{event}}/
    \kappa_S^{\mathrm{committed}}-1\f$ the net correlated flux of the other
    molecules in the column up to that event; raising `"TerminationEvents"`
    to 2 or 3 includes the next-order terms and should leave \f$f\f$ and
    \f$\epsilon\f$ unchanged when converged. A run with
    `"TerminationEvents" : n` yields every lower order from the same
    trajectories: a trajectory passes through its events \f$1..n-1\f$ on the
    way to the \f$n\f$-th, and its state at the \f$k\f$-th event does not
    depend on where the integration stops, so the estimators at order
    \f$k\f$ are exactly those of a run with `"TerminationEvents" : k` and the
    same cap (a trajectory capped after its \f$k\f$-th event still counts as
    event-ended at order \f$k\f$, so \f$p_{\mathrm{cap}}\f$ is smaller at the
    lower orders). The summary prints a table over \f$k\f$ of
    \f$\kappa_S^{\mathrm{event}}\f$, \f$\kappa_C^{\mathrm{event}}\f$,
    \f$f\f$, \f$\epsilon\f$, their conditioned variants,
    \f$p_{\mathrm{cap}}\f$ and the mean time of the \f$k\f$-th event, the
    JSON output holds the full set of every order under
    `results.eventTerminated.byEvent` (the top-level keys are the
    \f$n\f$-th), and the per-pair records carry ten extra columns per lower
    order. The convergence check in \f$n\f$ therefore needs a single run at
    the highest order of interest. The summary reports
    \f$D_S=\kappa_S^{\mathrm{event}}k^{TST}\lambda^2\f$ and
    \f$D_C=\kappa_C^{\mathrm{event}}k^{TST}\lambda^2\f$ (with the imported
    \f$P(q^*)\f$, conditioned when `"CageOccupancies"` is set), the
    fractions of trajectories ended by an event, capped
    after commitment and never committed, two estimates that remove the
    bias of the capped trajectories (which carry no event and therefore
    contribute exactly \f$\kappa_S^{\mathrm{committed}}\f$): the
    *cap-corrected* \f$f_{\mathrm{corr}}=1+(f-1)/(1-p_{\mathrm{cap}})\f$ and
    \f$\epsilon_{\mathrm{corr}}=\epsilon/(1-p_{\mathrm{cap}})\f$ with
    \f$p_{\mathrm{cap}}\f$ the capped plus never-committed fraction, and the
    *conditioned* \f$\kappa^{\mathrm{event}}_{\mathrm{cond}}\f$, \f$f_{\mathrm{cond}}\f$,
    \f$\epsilon_{\mathrm{cond}}\f$ evaluated over the event-ended trajectories
    only (the three agree when \f$p_{\mathrm{cap}}\f$ is a few percent, i.e.
    for `"TrajectoryTime"` \f$\gtrsim 5\f$ mean termination times), the mean
    a decomposition \f$\epsilon=(f-1)+\epsilon_{\mathrm{before}}+
    \epsilon_{\mathrm{after}}\f$ of the collective excess into the tagged
    back-correlation and the crossings of the other molecules before and
    after the commitment of the tagged molecule, resolved per channel
    (number of crossings, mean time, and signed \f$|\dot q|\f$-weighted
    contribution to \f$\epsilon\f$, which identifies the correlation
    mechanism: hole refill from \f$A'\f$, forward expulsion into \f$B'\f$,
    or flux through the tagged window), the mean
    and maximum termination
    time, the mean integrated time per trajectory, and a channel table of
    the terminating and of all post-commitment events (tagged back-hop,
    tagged forward hop, other \f$A\to B\f$, \f$B\to A\f$, \f$A\to A'\f$,
    \f$A'\to A\f$, \f$B\to B'\f$, \f$B'\to B\f$) for the forward and the
    time-reversed trajectory separately. The channels are expressed in the
    frame of the tagged hop: for the time-reversed member of a pair, which
    starts into cage \f$A\f$, the roles of \f$A\f$ and \f$B\f$ (and of
    \f$A'\f$ and \f$B'\f$) and the sign of the normal are mirrored, so
    "forward" always means the direction of the tagged molecule's own hop.
    The shell-resolved \f$\kappa_C(t)\f$ above are still accumulated as a
    diagnostic. Event mode works with and without `"CageOccupancies"` and
    requires the barrier normal to be along a lattice vector of a framework
    with at least three unit cells along it and `"LatticeDistance"` equal to
    the unit-cell length in that direction (with exactly three cells the
    cages \f$A'\f$ and \f$B'\f$ coincide, and the three windows are all the
    windows of the column).

    *Hybrid estimator of the collective excess* — `"HandoverTimes" :
    [τ₁, τ₂, …]` (ps after the commitment of the tagged molecule; event mode
    only; default `[1.0, 2.0, 3.0, 5.0, 8.0]`, `[]` disables it). Optional
    `"OccupancyRateInputs" : [paths]` override the post-stratified rates of
    this run. The first-event estimator above
    samples the race between the hop channels of the column: every
    trajectory ends with \f$s = \pm1\f$, so \f$\epsilon\f$ has a variance of
    one per trajectory and needs \f$\sim 1/\epsilon^2\f$ trajectories of a
    mean length of the local exchange time (Ruiz-Montero, Frenkel and Brey,
    Mol. Phys. 90, 925 (1997), for the same problem with \f$\kappa\f$). The
    hybrid estimator does not sample the race. At a handover time
    \f$\tau\f$ after commitment it records (i) the *concerted* part
    \f$\epsilon_{\mathrm{conc}}(\tau)\f$: the cage coordinate of the tagged
    molecule and the axial displacement of every other molecule of the
    column measured with the committor of the free-energy profile,
    \f$C(q) = \lfloor q/\lambda\rfloor + \tfrac12\f$ with every step replaced
    by \f$p_B(q) = \int_{-\lambda/2}^{q} e^{\beta F}/\int_{-\lambda/2}^{\lambda/2}
    e^{\beta F}\f$ (the committor of the diffusive limit, flat inside the
    cages and switching across the window; built from `results.profile` of
    `"FreeEnergyInput"`, the conditioned profile when `"CageOccupancies"`
    is set), accumulated while the molecule is in the column and clamped to
    it, relative to \f$\kappa_S^{\mathrm{committed}}\f$ minus one like
    \f$\epsilon\f$ — a member whose first event already occurred before
    \f$\tau\f$ enters with its first-event values, so that
    \f$\epsilon_{\mathrm{conc}}(\tau\to\infty)\f$ is the first-event
    \f$\epsilon\f$; and (ii) the occupancies \f$(n_{A'}, n_A, n_B, n_{B'})\f$
    of the column at \f$\tau\f$ (all molecules, the tagged one in \f$B\f$;
    frame of the tagged hop) together with the occupancies of the four
    lateral neighbours of \f$A\f$ and of \f$B\f$, as a \f$|\dot q|\f$-weighted
    histogram over the members that had no event yet. From the histogram the
    *Markov* part
    \f$\epsilon_{\mathrm{Markov}}(\tau) = \sum_n P(n)\,\sum_c s_c k_c(n)/\sum_c
    k_c(n)\f$ is the expected sign of the first event with the channel rates
    \f$n_X\,k(n_X\to n_Y)\f$ of the six axial channels (\f$s=\pm1\f$) and, in
    the variant `lateral` (the first-order closure of the hierarchical
    scheme), the refill of \f$A\f$ from each of its four lateral neighbours
    and the escape from \f$B\f$ to each of its four laterals with
    \f$s = 0\f$ (the `axial` variant omits them; the truth lies between the
    two), evaluated at the *actual* neighbourhood of that member. The rates
    \f$k(n\to n') = \kappa_S(n,n')\,k^{TST}(n,n')\f$ come from the occupancy
    classes of this run combined with
    \f$P(n,n'|q^*)/P(n,n')\f$ of `"FreeEnergyInput"` (post-stratification;
    \f$\kappa_S^{\mathrm{smooth}}\f$ of the class when the committor is
    available); `"OccupancyRateInputs"` overrides individual pairs with
    conditioned runs (`dcTST.cageOccupancies` and `kSelfSmooth` / `kSelf`).
    Pairs that were not measured are taken from the weighted least-squares
    fit \f$\log k = c + a\,n - b\,n'\f$. Without rates only
    \f$\epsilon_{\mathrm{conc}}(\tau)\f$ and the histograms are reported
    (JSON `results.eventTerminated.hybrid`, also in the accumulator
    snapshots). The sum \f$\epsilon_{\mathrm{hyb}}(\tau) =
    \epsilon_{\mathrm{conc}}(\tau) + \epsilon_{\mathrm{Markov}}(\tau)\f$ must
    not depend on \f$\tau\f$ once the hopping beyond \f$\tau\f$ is Markovian
    (a drift with \f$\tau\f$ marks the non-Markovian part of the correlation,
    and the table of the members that reached each \f$\tau\f$, had an event
    before it or were truncated by the cap tells how far the test can be
    trusted); the first-event \f$\epsilon\f$ from the same trajectories is
    its \f$\tau\to\infty\f$ limit and validates it with a much larger error
    bar. The variance of the concerted part is set by the molecules that
    actually cross a window before \f$\tau\f$, i.e. it is of order
    \f$\epsilon\f$ instead of one per trajectory. The trajectories are
    integrated to at least commitment plus the last handover time (the
    first-event quantities are frozen at the terminating event); the cost
    per trajectory is therefore the recrossing time plus \f$\tau\f$, not the
    local exchange time, which is what makes the estimator affordable at low
    loading.

-   `"SimulationType" : "Polymerization"`\
    Stochastic, template-based reactive molecular dynamics (polymerization)
    of monomers in a box, built on `"MolecularDynamicsSpatialDecomposition"`
    (all of its settings apply). The Monte Carlo (pre-)initialization and the
    MD equilibration run on the unreacted monomers; during the production
    stage the reactive groups declared with `"ReactiveGroups"` in the
    molecule files are scanned every `"ScanEvery"` MD steps for the
    user-defined reaction rules of the `"Reactions"` list: a rule is a
    transition of one group (unimolecular, e.g. *initiation*: monomer →
    radical) or of a pair of groups whose capture atoms are within a radius
    (bimolecular, e.g. *propagation*: radical tail bonds to a monomer head,
    the monomer becomes the new radical; *termination by combination*: two
    radical tails bond), accepted with its probability. An accepted reaction
    retypes the atoms of the groups as the rule prescribes (e.g. `CH2_sp2 →
    CH2_bb`, `CH_sp2 → CH_bb`), looks up the new bond, the bends and torsions
    through it, and the 1-2/1-3 exclusions and 1-4 scalings of the new
    neighbours in the *type-based tables* of the product (the same
    `"Bonds"`/`"Bends"`/`"Torsions"` tables as a molecule file of the
    polymer), and ramps the new terms in linearly over `"RelaxationSteps"`
    MD steps. The molecules of the
    system never change: the polymer is the graph of bonds between them,
    written to `output/polymer_topology.s<i>.json` at the end, with every
    reaction logged in `output/polymerization_bonds.s<i>.txt`; with
    `"WriteEventFrames"` the configuration at every reaction is written as a
    LAMMPS data file with the polymer bonds in its topology. The reactions
    stop at `"TargetConversion"`; the MD continues to the end of the
    production stage (the cured network). The polymer bonded energies are
    reported in the `cross-link` slot of the energy report. With a device
    pair kernel (`"PairDevice"`) the polymer overlay runs on the device
    alongside the bonded kernels, so the resident (fully on-device)
    integrator (`"Resident"`, the default) is available: the scans fetch the
    device state every `"ScanEvery"` steps, and an accepted reaction
    re-evaluates the forces on the host and uploads the state again. When the
    bonded terms stay on the host (intramolecular potentials the device
    kernels do not cover) the overlay is evaluated on the host after each
    step. See [Polymerization](#polymerization) for the keys. This is a separate
    mechanism from the equilibrium cross-link moves (`"ReactiveSites"`,
    `"CrossLinkBonds"`), which can not be combined with it.

### Simulation duration <a name="simulation-duration"></a>

-   `"NumberOfProductionCycles" : integer` or `"auto"`\
    `"ReweightedHistogram"` and `"ParallelTMMC"` accept `"auto"` for
    precision-based stopping. Choose loading, BET area, or both with the
    corresponding `WHAM` or `TMMC` targets below.

    The number of cycles in the production run. For Monte Carlo a cycle consists
    of $N$ steps, where $N$ is the number of molecules with a minimum of 20. On
    average, one Monte Carlo move is therefore attempted per molecule per cycle
    (whether accepted or rejected). Before production $N$ is the current number
    of molecules. During production the number of steps per cycle is fixed: $N$
    is the average number of molecules over the second half of the
    equilibration (the number at the start of production without an
    equilibration), and is printed at the start of the production stage. The
    properties are sampled once per cycle, and a cycle whose length follows the
    current number of molecules would sample the states of high loading less
    often per step than the states of low loading, biasing the averages of an
    open ensemble. For Molecular Dynamics the number of cycles is simply the
    number of integration steps.

-   `"NumberOfBlocks" : integer`\
    Number of contiguous production blocks used for confidence-interval
    estimates. At least three blocks are required; default: `5`.

-   `"NumberOfInitializationCycles" : integer`\
    The number of Monte Carlo cycles used to bring the system towards
    equilibrium. This applies to both Monte Carlo and Molecular Dynamics runs and
    is useful to relax the initial atomic positions before production.

-   `"NumberOfEquilibrationCycles" : integer` or `"auto"`\
    For Molecular Dynamics, the number of steps used to equilibrate the system
    velocities before production starts. For Monte Carlo, equilibration
    can estimate biasing factors for fractional molecules.

    With `"auto"` the equilibration ends when the bias has converged, checked
    every `"RescaleWangLandauEvery"` cycles, and at the latest after 1,000,000
    cycles (2,000,000 for `"ParallelTMMC"`, where
    `"TMMCMaximumEquilibrationCycles"` sets the limit). At the limit the driver
    warns and continues to production by
    default. With `"TMMCSharedBias"` enabled, it stops if any test is outstanding.
    For `"MonteCarlo"` and for `"ReweightedHistogram"` with
    `"WHAMLambdaBiasMethod" : "WangLandau"`, the Wang-Landau factor
    of a λ bias is then halved only when its λ histogram
    is flat, and has to reach `1e-5` for every λ bias. (With a number of cycles
    it is halved every `"RescaleWangLandauEvery"` cycles, flat or not.) For
    `"ParallelTMMC"`, HybridTM qualifies windows through stable pooled
    estimates. Wang–Landau checks `"TMMCWangLandauTarget"` and can also
    qualify through pooled estimates when sharing is enabled.
    Its walker then has to go from end to end of the window four times
    with the bias held fixed. Automatic WHAM equilibration also requires
    stable loading in every replica, including for integer CBMC alone.
    Two consecutive comparisons of adjacent batches must pass. Each batch
    lasts the larger of 64 and `"RescaleWangLandauEvery"` cycles.
    Plain `"MonteCarlo"` still requires a lambda bias for `"auto"`.

-   `"NumberOfPreInitializationCycles" : integer`\
    The number of cycles for the optional pre-initialization stage described in
    [RASPA stages](#raspa-stages), which relaxes the configuration using only
    moves that keep the number of molecules fixed. Default: `0` (stage skipped).

### Restart and crash-recovery <a name="restart-and-crash-recovery"></a>

-   `"RestartFromBinaryFile" : boolean`\
    When `true`, `RASPA` resumes from a binary restart file that contains the
    complete state of the program, continuing from the point at which that file
    was written. The file can be large (up to several hundred megabytes) and is
    written every `"WriteBinaryRestartEvery"` cycles during a run. Default:
    `false`.

-   `"BinaryRestartFileName" : string`\
    The name of the binary restart file used by `"RestartFromBinaryFile"`.
    Default: `restart_data.bin`.

-   `"WriteBinaryRestartEvery" : integer`\
    How often (in cycles) the binary crash-recovery file is written. Default:
    `5000`.

-   `"WriteRestartEvery" : integer`\
    How often regular Monte Carlo and thermodynamic-integration runs overwrite
    their lightweight coordinate restart JSON files. The count uses completed
    cycles within each simulation stage. Default: `5000`.
    `0` disables periodic writes; the drivers' existing initial and final
    snapshot writes are still performed.

-   `"RestartFileName" : string` *(per system)*\
    Reads the atomic positions of each component from a JSON restart file for
    that system. For a `"Box"` system, a stored `"SimulationBox"` also overrides
    the input box. A `"Framework"` cell remains defined by its CIF and unit-cell
    replication; `"EnergyEvaluation"` rejects a framework restart containing a
    `"SimulationBox"`, because the lightweight JSON does not contain the
    corresponding framework coordinates. Relative paths are resolved from the
    directory containing `simulation.json`, and `.json` may be omitted. Any molecules requested with
    `"CreateNumberOfMolecules"` are created *in addition* to, and after, the
    positions read from this file. This is convenient for loading a fixed set of
    positions (for example cations) and then creating adsorbates on top of them.\
    The file may also hold `"Velocities"`: per component name a velocity for every
    position, in the same order, in Å/ps. Molecular dynamics then starts the
    molecules read from the file with those velocities instead of drawing them
    at the temperature of the run (molecules created next to them are still
    drawn). A rigid molecule takes the translation and rotation with the
    momentum and angular momentum of its atomic velocities; a molecule with
    `FIXED` bonds loses the part of the velocities along its constraints; the
    drift of the centre of mass is removed as for drawn velocities.
    When `"EnergyEvaluation"` uses a `"RestartFileName"`, every
    `"CreateNumberOfMolecules"` value must be `0`, because generated molecules
    would change the snapshot being compared. The restart must contain exactly
    one coordinate-array key for every configured component (an empty array is
    required for zero molecules), and CFCMC/fixed-lambda fractional state is
    rejected because that state is not represented in coordinate JSON.

### Printing options <a name="printing-options"></a>

-   `"PrintEvery" : integer`\
    Prints the loadings (when a framework is present) and energies every `int`
    cycles. For Molecular Dynamics, quantities such as energy conservation and
    the stress are also reported. Every status report starts with a progress
    line (wall time since the previous report, cycles per second, and the
    estimated time to the end of the current stage). Default: `5000`.

-   `"PrintMoveStatistics" : boolean`\
    Whether the periodic Monte Carlo status reports include a compact table of
    the move statistics: one line per move and component with the number of
    attempts and the acceptance since the previous report and cumulative, the
    current maximum change of the adaptive moves, and the share of the CPU
    time (the remainder, property sampling and energy/pressure computation, is
    listed as the last line). Widom insertions have no acceptance and show `-`.
    A move with at least 1000 attempts and no acceptance is flagged
    (`<-- never accepted`); a CBMC-type move whose trial growth fails for a
    large fraction of the attempts shows the constructed fraction. The
    acceptance since the previous report reveals a change of regime (a
    collapsing chain, a filling pore) that the cumulative acceptance averages
    out; the CPU share exposes moves that cost much and contribute nothing.
    Default: `true`.

### Parameter tuning <a name="parameter-tuning"></a>

-   `"RescaleWangLandauEvery" : integer`\
    How often (in cycles) the λ biasing factor is rescaled during the
    equilibration phase, for example in Continuous Fractional Component Monte
    Carlo; the first rescaling is after this many cycles. Default: `5000`.

-   `"OptimizeMCMovesEvery" : integer`\
    How often (in cycles) the maximum change of each Monte Carlo move is adjusted
    towards an optimal acceptance ratio (target: 0.5). The translation move tunes
    its maximum displacement, the rotation move its maximum angle, the hybrid MC
    move its time step, and so on. The adjustment is made in the stages before
    production only: during production the maximum changes are held fixed, since
    an adaptive move breaks detailed balance. Default: `5000`.

-   `"ParallelTemperingSwapEvery" : integer`\
    For `"SimulationType" : "ParallelTempering"`,
    `"ParallelTemperingMolecularDynamics"`, `"HyperParallelTempering"`
    and `"ReweightedHistogram"`: how often (in cycles) a sweep of
    configuration swaps between replicas at neighboring state points is
    attempted (`0` disables the swaps). For the molecular-dynamics variant a
    cycle is one time step. Default: `10`.

-   `"SampleReweightingEvery" : integer`\
    For `"SimulationType" : "ReweightedHistogram"`: every this many production
    cycles each replica records a raw (N, U) sample for the reweighting
    analysis (controls the memory use and the sample correlation). Not used
    with CFCMC: there every Monte Carlo step with the fractional molecules at
    λ = 0 is sampled.
    Default: `5`.

-   `"ReweightingTemperatures" : [T_0, T_1, ...]`\
    For `"SimulationType" : "ReweightedHistogram"`: the temperatures (in
    Kelvin) the reweighted isotherms are evaluated and written at; they may
    lie in between the simulated temperatures. Default: the temperature
    ladder `"ExternalTemperatures"`.

-   `"ReweightingPressureRange" : [P_min, P_max]`\
    For `"SimulationType" : "ReweightedHistogram"` and `"ParallelTMMC"`: the
    pressure range (in Pascal) of the reweighted isotherms. Default: the span
    of the pressure ladder `"ExternalPressures"` (WHAM) or four decades around
    the reference pressure (TMMC). Written as the string `"auto"` — only with
    `"ComputeBET" : true` — the range is placed from a Widom Henry coefficient
    of the empty framework to nitrogen P0 (101325 Pa), the same rule
    the simulation BET path uses. With `"ComputeBET"` the key
    may also be omitted, which is the same as `"auto"`.

-   `"ReweightingNumberOfPressures" : integer`\
    For `"SimulationType" : "ReweightedHistogram"` and `"ParallelTMMC"`: the
    number of log-spaced pressures the reweighted isotherms are evaluated at.
    Default: `100`. When `"ComputeBET"` places the range automatically and this
    key is omitted, WHAM uses 400 points and TMMC uses 12 points per decade
    (at least 100).

-   `"WHAMNumberOfPressures" : "auto"` or an integer of at least two\
    Sets the number of simulated pressures per temperature for automatic
    WHAM BET ladders. `"auto"` uses the filling ceiling and log pressure
    span to choose 16–64 pressures. An explicit count overrides this range.
    Omitting the key preserves the original 8–32 pressure selection.
    `"NumberOfThreads"` limits concurrent workers. The output grid is
    controlled separately by `"ReweightingNumberOfPressures"`.

-   `"WHAMAdaptivePressureLadder" : boolean`\
    Defaults to `true`. WHAM uses loading overlap and swap rates to adjust
    automatic single-temperature BET ladders. With automatic equilibration,
    CFCMC waits for the first full equilibration interval.
    Other runs use the second half of initialization for the first adjustment.
    Weak overlap can trigger further adjustments during automatic equilibration.
    Each adjustment requires at least 32 swap attempts per pair.
    With `"ComputeBET"`, the ladder is placed once more during automatic
    equilibration, for the precision of the BET area, as soon as the λ biases
    are ready, neighboring pressures overlap and the top replica has filled. A ladder
    of equal overlap has few pressures where the loading hardly changes, which
    is where the monolayer point of a microporous material lies. Half of the
    pressures keep equal overlap. Each of the others goes to where it adds most to
    the precision of the loading at the monolayer point, calculated from the
    loadings of the equilibration with the asymptotic covariance of WHAM.
    Equilibration then continues until the loadings are stationary. The
    placement is checked at the end and repeated only if it proves to be wrong.
    The ladder stays as it is when the isotherm has no monolayer point below
    the highest pressure, or when the overlap needs all pressures.
    WHAM makes at most eight adjustments, recorded in
    `initialization.ladderRefinements`. The one for the BET area has an entry
    `betPlacement` with the monolayer pressure, the number of pressures kept for the overlap, and
    the factor by which the variance of the area per cycle is predicted to
    decrease. Endpoints, explicit grids and production
    pressures stay fixed. Disabling adjustment keeps the overlap checks active.

-   `"WHAMLambdaBiasMethod" : "TransitionMatrix"` or `"WangLandau"`\
    The default `"TransitionMatrix"` learns a separate λ bias at each WHAM
    state point from nearest-neighbor CFCMC or CB/CFCMC swaps. Training starts
    in initialization. Automatic equilibration requires a connected set of
    measured transitions and two consecutive stable bias comparisons.
    `"WangLandau"` uses the visit histogram during equilibration.
    Both methods freeze the bias before production. This setting applies to
    the WHAM replicas only. It leaves the BET occupancy scouts unchanged.

-   `"WHAMOptimizeLambda" : boolean`\
    Defaults to `true`. BET uses equally spaced van der Waals coupling for a
    fractional probe with no active electrostatics or polarization, including
    in the occupancy scouts. A probe with permanent bond dipoles keeps
    the full electrostatic interval even when all site charges are zero.
    The number of lambda bins stays as requested.

-   `"WHAMEOSRoot" : "Stable"` or `"Vapor"`\
    Selects the Peng–Robinson root for the scouts, replicas and reweighting.
    The default is `"Stable"`. An explicit `"FugacityCoefficient"` takes
    precedence. For a pure probe a value of `1.0` makes fugacity equal to pressure.

-   `"WHAMTargetRelativeLoadingError" : number` and
    `"WHAMTargetRelativeBETAreaError" : number`\
    Precision targets for automatic `ReweightedHistogram` production.
    Each is a fraction strictly between zero and one. Omitting both selects
    1% loading precision. Supplying only the BET target disables loading-based
    stopping. Supplying both requires both. Every enabled target must pass
    twice in succession. The error of the BET area is taken from all checks
    so far, not from the last one alone. The area must also change by at most
    its target fraction between checks. BET stopping requires `ComputeBET`,
    a framework and reweighting at the first sampled temperature.
    Multiple temperatures require a loading target.

-   `"WHAMMaximumProductionCycles" : integer`\
    Caps automatic WHAM production at `100000` cycles by default. Checks are
    spaced approximately `2000` cycles per block apart. Shorter runs are
    checked halfway through production and at the cap. The cap must allow
    at least two cycles per block. For sparse sampling, allow enough cycles
    for each replica to contribute to every block at both checks.
    The combined JSON records
    `output.productionChecks` and `output.productionConverged`.

-   `"WHAMTolerance" : floating-point-number`\
    For `"SimulationType" : "ReweightedHistogram"`: stop the WHAM free-energy
    iteration when the largest absolute residual in the fixed-point equation
    for \(g_i\) falls below this value (and likewise for the
    solves with one block left out, used for error bars). Default: `1e-6`.

-   `"WHAMIterations" : integer`\
    For `"SimulationType" : "ReweightedHistogram"`: maximum number of WHAM
    free-energy iterations for the pooled solve and for each production-block
    solve. Default: `1000000`.

-   `"BETScoutMaximumCycles" : integer`\
    Cap on the unbiased GCMC occupancy scouts used when `"ComputeBET"` places
    the auto filling ceiling (`"MacroStateMaximumNumberOfMolecules": "auto"`)
    and when WHAM scouts Langmuir-coverage probes for the pressure ladder.
    Scouts can stop early once the loading plateaus. The
    [ParallelTMMC driver](\ref driver_parallel_tmmc) also checks for drift
    across the last four 1000-cycle blocks when placing a ceiling for one
    temperature up to P0. Default: `15000`.

-   `"ComputeBET" : boolean`\
    For `"SimulationType" : "ReweightedHistogram"` and `"ParallelTMMC"`: after
    the reweighted isotherm is written, extract a BET surface area
    (Rouquerol consistency) using the adsorbate component's
    `"SaturationPressure"`, `"CrossSection"`, and `"LiquidVolume"`, and write
    it to the combined output. The same isotherm is also fit to the
    finite-layer (n-layer / BDDT) BET equation (\(n_m\), \(C\), integer \(n\)),
    reported next to the classical line in the text and JSON (`finiteLayer`).

    The classical fit searches contiguous intervals with at least five distinct
    positive relative pressures and a high-to-low pressure ratio of at least
    1.8. The search first considers intervals through the maximum of
    \(n(1-x)\) in the BET region. Within each interval, \(n(1-x)\) may
    drop by at most 1% from its running maximum to allow for sampling noise.
    The fit requires a positive intercept, a nonnegative slope and a
    monolayer capacity no larger than the saturation loading.

    A qualifying window needs \(R^2 \ge 0.99\) and all four Rouquerol
    criteria. The isotherm must reach the fitted monolayer within the interval, and
    \(1/(1+\sqrt C)\) must agree with that pressure to within 20%.
    If no window qualifies by the peak, the search extends one pressure
    at a time until a window qualifies, stopping before the first drop
    of more than 1% below the peak. No interval extends beyond \(x=P/P_0=0.30\).
    The highest \(R^2\) sets the scale: windows with at most twice its misfit
    \(1-R^2\) count as equally straight, because sampling noise decides
    between nearly exact lines. Among those the most precise line wins, with
    the smallest squared relative standard error of the slope,
    \((1-R^2)/(R^2(n-2))\) for \(n\) points. Ties favor a wider pressure
    ratio and then more distinct pressures.

    The windows decide whether the isotherm has a BET area. The area itself
    is read at the monolayer point, the relative pressure \(x_m\) at which
    \(n(1-x)^2\) has its maximum: a BET isotherm holds exactly its
    monolayer there, so \(n_m=n(x_m)\) and \(C=(1/x_m-1)^2\), without a
    line or a tolerance. The maximum has to lie inside a qualifying window,
    and of several such maxima the one with the largest \(n(1-x)^2\) is
    taken. The reported window is the selected one if it contains \(x_m\)
    and otherwise the straightest qualifying window that does; the area of
    its line is printed for comparison. If windows qualify and none
    contains a maximum of \(n(1-x)^2\), `betStatus` is `NoMonolayerPoint`
    and the area of the selected window is an estimate.

    If no window qualifies, the fallback maximizes \(R^2-g^2-e^2\).
    Here \(g\) is the distance from \(n_m\) to the interval's loading
    range divided by \(n_m\) (zero inside the range). The pressure error
    \(e=|1/(1+\sqrt C)-x_m|/x_m\) uses the first crossing of \(n_m\)
    on the full isotherm, interpolated in log pressure. Only if no
    candidate has an observable crossing does the fallback omit this
    error term. Sparse data can yield a fit over the whole
    rising region. Check `monolayerPressureConsistent` in the JSON before
    interpreting an area. A value of `false` flags a fallback estimate.

    `"ComputeBTE"` is accepted as an alias. With this
    flag, `"ExternalPressures"` (WHAM) and `"ReweightingPressureRange"` may be
    `"auto"` or omitted: a Widom Henry coefficient of the empty framework
    places the bottom of the span at min(1 Pa, 10⁻³ n_Gurvich / K_H) and the
    top at P0. `"WHAMNumberOfPressures"` can size this ladder independently
    of the worker limit. WHAM then scouts occupancy
    at Langmuir θ = 0.1, 0.5, 0.9, fits Langmuir vs Langmuir–Freundlich vs Toth,
    and places rungs at equal Fisher overlap on a log-spaced skeleton (a point
    at least every two equal-log steps, at most two extras per interval). For WHAM,
    the isotherm is also rebuilt from the density of states with one production block
    left out, for each block in turn, and the monolayer point is found again in each
    (for an estimate without such a point, slope/intercept are refitted inside the
    full-data Rouquerol window); the jackknife error of those areas is reported as the
    confidence-interval error on the BET
    area (and on \(n_m\) and \(C\)) when at least three solutions succeed. The
    finite-layer fit is jackknifed the same way with frozen \(n\) and window.
    TMMC does the
    same from the collection matrices with one block left out (rebuilt `ln Π(N)`). TMMC still samples at
    `"ExternalPressure"` (typically P0); only the reweighting grid is placed
    automatically. `"MacroStateMaximumNumberOfMolecules"` may also be `"auto"`
    or omitted: an unbiased GCMC scout at P0 places the filling ceiling used
    as TMMC N_max and as the WHAM cycle length (length capped by
    `"BETScoutMaximumCycles"`). Default: `false`.

-   `"NumberOfWindows" : integer or "auto"`\
    The number of overlapping macrostate windows per temperature for
    `"ParallelTMMC"`. The default is `1`. With `"auto"`, the driver derives
    a window budget from the walker count and the macrostate range.

-   `"TMMCMinimumWalkersPerWindow" : integer`\
    The minimum number of independent walkers in each window. Default is `1`.

-   `"TMMCTargetRelativeLoadingError" : number` and
    `"TMMCTargetRelativeBETAreaError" : number`\
    Precision targets for automatic `ParallelTMMC` production. Supply
    fractions strictly between zero and one. Omitting both selects a 1%
    loading target. Supplying only the BET target disables loading-based
    stopping. Supplying both requires both. BET stopping requires
    `ComputeBET`, a framework and two successive precise, stable fits
    at the first temperature. Multiple temperatures require a loading
    target. See [Parallel TMMC](\ref driver_parallel_tmmc).

-   `"TMMCMaximumEquilibrationCycles" : integer`\
    The number of cycles after which an automatic `ParallelTMMC` equilibration
    ends at the latest. Default: `2000000`. It requires
    `"NumberOfEquilibrationCycles" : "auto"`. With a restart file, a larger
    limit continues an equilibration that ended at its limit.

-   `"TMMCNumberOfWalkers" : integer`\
    Total primary walker budget for automatic windows. Supply a positive
    multiple of the temperature count times `"TMMCMinimumWalkersPerWindow"`.
    The default uses `"NumberOfThreads"` rounded down to whole replica groups.

-   `"TMMCAdaptiveWalkers" : boolean`\
    Enables unequal splits and transfers between automatic windows during
    automatic equilibration, pauses walkers that have passed their tests,
    and uses spare threads for extra sampling during automatic production.
    The default is `true`. See [Parallel TMMC](\ref driver_parallel_tmmc).

-   `"TMMCBiasMethod"` accepts `"HybridTM"` or `"WangLandau"`.
    ParallelTMMC defaults to HybridTM when both `"NumberOfWindows"` and
    `"NumberOfEquilibrationCycles"` are `"auto"` and sharing is enabled
    or omitted. Fixed windows, fixed equilibration lengths and an explicit
    `"TMMCSharedBias" : false` default to Wang–Landau.
    HybridTM pools transition probabilities for well sampled links and
    uses a decreasing exploration step across gaps. Explicit HybridTM
    requires automatic windows and equilibration and enables shared bias.
    Combining it with explicitly disabled sharing is an input error.

-   The following optional top-level settings control HybridTM equilibration.
    Each accepts a positive finite number in natural log units.
    They leave the crossing requirement and production checks unchanged.

    | Setting | Default | Maximum allowed change |
    | --- | --- | --- |
    | `TMMCEquilibrationWindowDrift` | 1.0 | Range of cumulative log probability differences between disjoint batches |
    | `TMMCEquilibrationLinkDrift` | Window drift limit | Absolute change on one molecule or lambda step |
    | `TMMCEquilibrationBiasChange` | 0.5 | Range of the latest log bias correction |

-   `"TMMCLocalFugacityRefinement" : boolean`\
    Enable local references while refining final HybridTM windows, and for
    integer CBMC also while they explore.
    The default is `false`. Choose integer CBMC (including multi-trial)
    or a CFCMC or CB/CFCMC chain with at least two lambda bins.
    A fractional chain can also include direct single-trial CBMC swaps.
    Refinement uses only the chain in this mixed mode.
    Each chain link gets its own reference. This can change the bias,
    crossing tests and trajectory.
    The production estimator has a separate switch.

-   `"TMMCLocalFugacity" : boolean`\
    Use local reference weights for automatic production checks, reweighted
    isotherms and BET fits in `ParallelTMMC`. The default is `false` and uses
    the global reference. When enabled, the driver also reports a paired
    global estimate from the same proposals. The supported swap types are
    the same as for local refinement. In mixed runs, production also
    rescales each direct CBMC transition using the sum of the corresponding
    fractional log reference shifts, limited to the range from −60 to 60.
    See [Parallel TMMC](\ref driver_parallel_tmmc) for the comparison output.

-   `"TMMCCombinePathways" : boolean`\
    Enable a weighted estimate of each integer log probability increment in
    mixed `ParallelTMMC` runs. The default is `false`. Requires
    `SwapProbability` and a CFCMC swap with multiple lambda bins. Weights
    are fixed at the end of equilibration. This works independently of
    `TMMCLocalFugacity`. See [Parallel TMMC](\ref driver_parallel_tmmc).

-   `"TMMCEOSRoot"` accepts `"Stable"` (default) or `"Vapor"` in ParallelTMMC.
    Vapor selects the largest physical Peng–Robinson root when several
    exist. It can describe a metastable vapor. A supplied single-temperature
    fugacity coefficient still takes precedence.

-   `"TMMCSharedBias" : boolean`\
    Pool transition counts at each temperature to guide equilibration.
    Requires `"ParallelTMMC"` with `"NumberOfWindows"` and
    `"NumberOfEquilibrationCycles"` set to `"auto"`. HybridTM enables sharing
    automatically. Wang–Landau defaults to `false` for this option.
    Each final window must pass its fixed-bias test and has one primary
    walker in production. `"TMMCMinimumWalkersPerWindow"` only affects the
    initial budget. HybridTM can also use production helpers.
    See [Parallel TMMC](\ref driver_parallel_tmmc).

-   `"TMMCAdaptiveCeiling" : boolean`\
    Refine the automatic ceiling using integer CBMC swaps or λ transitions
    during single-temperature BET equilibration. Defaults to `true`.
    Requires automatic windows, pressure range and equilibration,
    a converged saturation scout and at least two walkers.
    See [Parallel TMMC](\ref driver_parallel_tmmc).

-   `"TMMCTraceFractionalMolecule" : boolean`\
    Write the fractional probe position, loading, λ bin and move outcome
    after each primary ParallelTMMC production step. Default is `false`.
    Allow 24 bytes per step plus segment and window-exchange markers.

-   `"TMMCFractionalIdentityExchangeFraction" : floating-point-number`\
    Legacy ParallelTMMC option that replaces a fraction of reinsertion
    attempts during equilibration and production. Requires positive
    `FractionalReinsertionProbability`. The range is 0 to 1 and the default
    is 0. For new input use the component weight
    `FractionalIdentityExchangeProbability`. Only one of the two exchange
    settings can be positive.
    See [Parallel TMMC](\ref driver_parallel_tmmc).

-   `"TMMCUpdateEvery" : integer`\
    In `"ParallelTMMC"` this sets the number of Monte Carlo steps between
    updates of the per-window ln Π statistics (default `100000`). The
    production bias stays fixed. Per-walker statistics files are written
    at `PrintEvery` cycle boundaries and at final analysis. HybridTM also
    uses the update interval as an
    upper limit on the pooling interval, rounded up to whole cycles at
    the initial ceiling. In `"MonteCarloTransitionMatrix"` the
    default is `1000000` steps. For a single macrostate chain this interval
    controls bias refinement before production and ln Π updates during
    production. The final estimate includes the last partial interval.

-   `"TMMCWangLandauTarget" : floating-point-number`\
    The target Wang-Landau step (ln f) for `"ParallelTMMC"`, from `1e-6` to
    `1`, with default `1e-4`. Wang–Landau checks this target in every
    window during automatic equilibration. HybridTM ignores it.
    All windows freeze their bias at the start of production.
    The driver reports the actual step separately from a successful
    pooled qualification. Check coverage and overlap and extend
    equilibration if necessary.

### Threading and reproducibility <a name="threading-and-reproducibility"></a>

-   `"NumberOfThreads" : integer`\
    The number of worker threads. A value greater than 1 selects the thread-pool
    backend; otherwise the simulation runs serially. Default: `1`.

-   `"ThreadingType" : string`\
    Selects the threading backend explicitly. Either `"Serial"` or
    `"ThreadPool"`.

    For `"SimulationType" : "MolecularDynamicsSpatialDecomposition"`,
    `"NumberOfThreads"` is the number of sub-domains of the force engine
    (one persistent thread each); the thread pool is not used. The following
    keys tune that engine:

-   `"VerletSkin" : number`\
    For `"MolecularDynamicsSpatialDecomposition"`: the Verlet skin in
    &Aring; added to the largest cutoff when the neighbour lists are built.
    Lists are rebuilt when an atom has moved more than half the skin. A
    larger skin means fewer rebuilds but more pairs per force evaluation;
    values of 1–3 &Aring; are typical for a 1 fs time step. Default: `2.0`.

-   `"PPPMMeshSpacing" : number`\
    For `"MolecularDynamicsSpatialDecomposition"` with `"ChargeMethod" :
    "Ewald"`: the target spacing in &Aring; of the particle-mesh grid; the
    number of mesh points per cell vector is the smallest FFT-friendly
    integer (factors 2, 3, 5, 7) of at least the cell length divided by the
    spacing and at least twice the interpolation order. With the default
    order the relative error of the reciprocal energy and forces is about
    \f$10^{-4}\f$ at 1 &Aring; and \f$10^{-6}\f$ at 0.5 &Aring; (for
    \f$\alpha \approx 0.3\f$ &Aring;\f$^{-1}\f$). Default: `1.0`.

-   `"PPPMInterpolationOrder" : integer`\
    For `"MolecularDynamicsSpatialDecomposition"`: the order of the cardinal
    B-spline used to assign charges to the mesh and to interpolate the
    potential back (3–7; higher is more accurate per mesh point and costs
    order\f$^3\f$ mesh operations per atom). Permanent bond dipoles,
    reciprocal guest polarization and polarization by a fixed or mobile
    framework require order 4 or higher for continuous forces across
    mesh planes. Default: `5`.

-   `"DomainGrid" : [integer, integer, integer]`\
    For `"MolecularDynamicsSpatialDecomposition"`: the sub-domain grid
    \f$p_x \times p_y \times p_z\f$ used by the threads; the product must
    equal `"NumberOfThreads"` and each \f$p_i\f$ must not exceed the number
    of neighbour-search cells along that axis (three per cutoff plus skin).
    The cut positions along each axis are balanced on the atom count at
    every list rebuild. Default: chosen automatically (the factorization
    with the smallest sub-domain surface).

-   `"PairDevice" : string`\
    For `"MolecularDynamicsSpatialDecomposition"`: where the short-range
    pair kernel (and, with it, the particle-mesh Ewald sum, the bonded terms
    and the resident integrator) runs. `"CPU"` uses the worker threads;
    `"OpenCL"`, `"Metal"` (macOS) and `"CUDA"` (Linux and Windows with an
    NVIDIA GPU) run on the GPU in single precision, overlapped with the
    host work of the worker threads; `"GPU"` selects the native backend of
    the platform (Metal on macOS, elsewhere CUDA when it is available and
    OpenCL otherwise). The CUDA backend needs no CUDA installation at build
    time: at run time it loads the NVIDIA driver (`libcuda`) and the CUDA
    run-time compiler (`libnvrtc`, from the CUDA toolkit or the
    `nvidia-cuda-nvrtc-cu12` Python package; `RASPA_NVRTC_LIBRARY` may point
    at the library), and reports the missing piece when either is absent.
    Default: `"CPU"`.

    Permanent bond dipoles support GPU-resident integration when the mesh
    and bonded terms run on the device. RASPA constructs the moments from
    the bond endpoints on the GPU, evaluates short-range interactions and
    exclusions, and gathers forces onto the endpoints before the velocity
    update. Charges and dipoles share the same mesh and FFTs. When the
    host updates the atom layout, the GPU uses its reference positions
    and periodic images to build the midpoint, polarization and rigid
    framework neighbour lists. The rows stay on the GPU. A single count
    returns with the atom list build so RASPA can grow the buffer if
    needed. Between rebuilds the dipole positions, moments and gradients
    stay on the device. With direct polarization, the device also evaluates
    the field at polarizable sites, including neutral atoms, and keeps
    the induced moments resident. With `"UseEwaldGuestPolarization": true`,
    the device gathers the permanent field at charged and polarizable
    sites. Only polarizable sites need the field derivatives. Their
    real-space charge lists contain only nonzero sources. A second
    solve on the same mesh returns the reaction forces on permanent
    sources. RASPA retains the unweighted permanent spectrum in the
    forward FFT buffer and writes the potential to the other buffer.
    The reaction solve uses the permanent spectrum to compute the
    six independent cross terms in the pressure tensor. When no guest sites are polarizable,
    RASPA skips the reaction solve.

    With a rigid dipolar framework, RASPA builds the host potential and
    its six independent strain derivatives once on the CPU and uploads
    the mesh to the device. It uses 32 bytes per mesh point for these
    data. Each step interpolates the host field and its derivatives at
    guest sites. Guest charges and dipoles keep their shared FFTs.
    Short-range framework interactions use neighbor lists for framework
    atoms and dipole midpoints. The host adds no integration variables.

    In a mobile framework all framework and guest charges and moments
    share the same mesh. RASPA subtracts the fixed-only reciprocal energy
    and strain. With a constant cell it computes this correction once.
    With a barostat, fixed charges retain their fractional coordinates.
    If no dipole has two fixed endpoints, the GPU computes the squared
    Fourier amplitudes of these charges once. It then applies the current
    cell's influence function in the shared mesh solve.

    For bonds with two fixed endpoints, the fractional midpoint stays
    fixed. The fractional moment scales with the inverse change in bond
    length. Parallel and antiparallel bonds share this scale, even under
    shear. In flexible-cell NPT-PR, RASPA stores the fixed charge
    spectrum and one spectrum per axis for up to 32 distinct axes.
    Isotropic NPT uses this representation for up to five axes.
    With six or more axes, all bonds still stretch by the same factor
    in isotropic NPT. RASPA stores one combined dipole spectrum and
    five more weighted by products of bond direction cosines (xx, xy,
    xz, yy, yz). The zz contribution follows from the trace, so the
    full pressure tensor is available. Each spectrum takes eight bytes
    per complex mesh point. If these spectra exceed 128 MiB or a flexible
    cell exceeds 32 axes, RASPA uses a separate fixed-site solve.

    Each moving rigid group has its own center of mass and orientation.
    A bond dipole may span groups.
    After gathering the forces on both endpoints, the GPU computes each
    group's torque and corrects its pressure contribution for rigid motion.
    Framework dipoles exclude their endpoint charges and other dipoles
    sharing an endpoint.

    Both NPT and NPTPR require fixed cutoffs and molecular coupling.
    Each flexible framework atom follows the cell individually. Rigid
    groups follow it through their centers of mass, preserving their
    internal geometry. In resident dynamics `Fixed` sites keep their
    fractional coordinates as the cell changes. They have zero velocity
    and contribute no kinetic energy. Periodic bonds retain their lattice
    image indices. The device reduces the full kinetic tensor for NPTPR
    and only its trace for isotropic NPT.
    When the bonded terms run on the host, RASPA also evaluates the
    short-range dipole forces and exclusions there. In this case full
    guest polarization also keeps the mesh on the host.

-   `"CBMCDevice" : string`\
    Where the multiple-try CBMC moves (`"SwapMultiTrialProbability"`,
    `"ReinsertionMultiTrialProbability"`, `"GibbsSwapMultiTrialProbability"`)
    grow their `"NumberOfTrialMolecules"` trial molecules. `"CPU"` grows every
    trial with the ordinary CBMC grower in double precision. `"OpenCL"`,
    `"Metal"`, `"CUDA"` and `"GPU"` (the platform's native backend, as for
    `"PairDevice"`) evaluate the trial molecules of a move in one batch on the
    device in single precision; the device is a proposal engine only: the one
    selected trial (and the existing molecule on the deletion/retrace side)
    is re-evaluated on the host in double precision, which is what the
    running energies receive, and the acceptance rule carries the ratio of
    the double- and single-precision Boltzmann factors, so the sampled
    distribution is exactly that of the double-precision force field. The
    host adds the Ewald, tail, bond-dipole and polarization corrections
    to each complete candidate before selecting among candidates. The
    device grower handles rigid components of at most 32 atoms with unit
    scaling, with Lennard-Jones (or no) pair interactions and Ewald (or no)
    electrostatics, no external field and no cross-link tethers; a component
    outside this scope is grown on the host within the same move. An
    unavailable device is reported at input time. Default: `"CPU"`.

-   `"RandomSeed" : integer`\
    Seeds the random-number generator for reproducible runs. When omitted a
    non-deterministic seed is used.

-   `"Units" : string`\
    Set to `"Reduced"` to run in reduced (dimensionless) Lennard-Jones units
    instead of the default physical units.

### Systems & Components <a name="systems-components"></a>

-   `"Systems" : list`\
    A list of system definitions, each a dictionary of the key-value pairs
    described in [System options](#system-options). A single process can own
    multiple systems; Gibbs-ensemble and parallel-tempering moves act on a pair
    of systems.

-   `"Components" : list`\
    A list of component (molecule) definitions, each a dictionary of the
    key-value pairs described in [Component options](#component-options).

----------------------------------------------------------------------------------

## System options <a name="system-options"></a>

### Operating conditions and thermostat/barostat-parameters <a name="operating-conditions-and-thermostatbarostat-parameters"></a>

-   `"ExternalTemperature" : floating-point-number`\
    The external temperature of the system in Kelvin. The inverse temperature
    β is derived from it and enters all Boltzmann statistics. This key is
    required for every system. Default: `300`.

-   `"ExternalTemperatures" : [T_0, T_1, ...]`\
    The temperature ladder for `"SimulationType" : "ParallelTempering"` and
    `"ParallelTemperingMolecularDynamics"` (a sorted list of at least two
    temperatures in Kelvin),
    `"HyperParallelTempering"`, `"ReweightedHistogram"` or `"ParallelTMMC"`
    (at least one). The single declared system is replicated into one replica
    per temperature (per (temperature, pressure) grid point for the
    grid-based types, per (temperature, window) pair for `"ParallelTMMC"`).
    Replaces `"ExternalTemperature"` for those simulation types.

-   `"ExternalPressure" : floating-point-number`\
    The external pressure of the system in Pascal.

-   `"ExternalPressures" : [P_0, P_1, ...]`\
    The pressure ladder for `"SimulationType" : "HyperParallelTempering"` or
    `"ReweightedHistogram"`: a sorted list of pressures in Pascal, converted
    to per-component fugacities internally with the Peng-Robinson equation of
    state at each grid point. Together with `"ExternalTemperatures"` it spans
    the (temperature, pressure) replica grid. Replaces `"ExternalPressure"`
    for those simulation types. Written as the string `"auto"` — only with
    `"SimulationType" : "ReweightedHistogram"` and `"ComputeBET" : true` — a
    log-spaced ladder is placed from the nitrogen Henry limit to P0 after the
    system is built. See `"WHAMNumberOfPressures"` for sizing. Occupancy
    is then scouted at Langmuir θ = 0.1, 0.5, 0.9; Langmuir vs Langmuir–Freundlich
    vs Toth is selected, and the same count is re-placed at equal Fisher overlap
    on a log-spaced skeleton (gap at most twice equal-log spacing, at most two
    extra rungs per interval), keeping the Henry and P0 endpoints.
    With `"ComputeBET"` the key may also be omitted, which is the same as `"auto"`.

-   `"ExternalPressureX" / "ExternalPressureY" / "ExternalPressureZ" : floating-point-number`\
    Override individual diagonal components of the pressure tensor, for
    anisotropic (directional) pressure control. Each defaults to
    `"ExternalPressure"` when not given. The anisotropic volume move imposes
    the tensor as a constant-stress enthalpy: the hydrostatic part (the mean
    of the three components) multiplies the volume, and the deviatoric part is
    a constant tension on each pair of box faces relative to the initial box
    (see the anisotropic volume change in the moves manual).

-   `"MacroStateMinimumNumberOfMolecules" / "MacroStateMaximumNumberOfMolecules" : integer or "auto"`\
    For `"SimulationType" : "MonteCarloTransitionMatrix"` and
    `"ParallelTMMC"`: the macrostate range (the total molecule count) the
    transition-matrix walk is confined to. `"ReweightedHistogram"` uses the
    maximum as the number of Monte Carlo moves per cycle. For `"ParallelTMMC"`
    the range is split into `"NumberOfWindows"` windows, and a minimum of `0`
    enables the exact normalization of the saturation pressure by the
    empty-box state. With `"ComputeBET"`, `"MacroStateMaximumNumberOfMolecules"`
    may be `"auto"` or omitted: occupancy is scouted at nitrogen P0 and N_max
    is placed just above the plateau (capped by Gurvich packing; scout length
    by `"BETScoutMaximumCycles"`). Defaults: `0` and `100`.

-   `"MacroStateUseBias" : boolean`\
    For `"SimulationType" : "MonteCarloTransitionMatrix"`: whether the
    flattening transition-matrix bias is applied to the insertion/deletion
    acceptance (the collection-matrix statistics are unbiased either way).
    Default: `true`.

-   `"MacroStateUseWangLandau" : boolean`\
    For `"SimulationType" : "MonteCarloTransitionMatrix"`: a Wang-Landau bias
    on the macrostate drives the walk through the macrostate range during
    initialization and equilibration. The production walk retains the
    final Wang-Landau weights. The default is `false` for the serial
    driver. `"ParallelTMMC"` selects the bias through `"TMMCBiasMethod"`.

-   `"MacroStateRezeroAfterInitialization" : boolean`\
    For `"SimulationType" : "MonteCarloTransitionMatrix"`: the collection
    matrix, ln Π and the bias are set to zero at the start of equilibration.
    The collection matrix and the visit histogram are always restarted at
    the start of production (the bias is kept), so that ln Π is built from
    production configurations only. Default: `false`.

-   `"Thermostat" : string`\
    How molecular dynamics holds the temperature in the thermostatted
    ensembles (`"NVT"`, `"NPT"`, `"NPTPR"` and their particle-exchange
    variants). `"NoseHoover"` (the default) attaches a Nosé-Hoover chain,
    which is deterministic and conserves the momentum of the system.
    `"Langevin"` applies friction and random kicks to every thermostatted
    velocity (centres of mass and angular velocities of rigid molecules and
    rigid groups, flexible atoms, the mobile atoms of a framework): an exact
    Ornstein-Uhlenbeck step over half a time step before and after each
    step of the dynamics. It thermalizes every degree of freedom on its own,
    which helps for stiff or weakly coupled modes, at the price of
    dynamics that are no longer those of the isolated system: diffusion
    coefficients and time correlation functions depend on the friction. The
    momentum of the system is not conserved, so the centre-of-mass drift is
    not removed and its three degrees of freedom count in the temperature.
    The conserved energy reported is the energy of the system less the heat
    taken from the bath. With a barostat the cell keeps its Nosé-Hoover
    chain. The integrator that keeps the whole step on a GPU is not used
    with a Langevin thermostat; the forces still are.

-   `"LangevinFriction" : floating-point-number`\
    The friction coefficient of the Langevin thermostat in 1/ps, the
    inverse of the time over which a velocity is forgotten (the `damp`
    time of the LAMMPS `fix langevin`). Default: `1.0`.

-   `"ThermostatChainLength" : integer`\
    The length of the Nosé-Hoover chain used to thermostat the system. Default:
    `5`.

-   `"NumberOfRespaSteps" : integer`\
    The number of RESPA substeps used by the thermostat and barostat chains.
    Default: `5`.

-   `"NumberOfYoshidaSuzukiSteps" : integer`\
    The number of Yoshida/Suzuki multiple-timestep integration steps. Default:
    `5`.

-   `"TimeScaleParameterThermostat" : floating-point-number`\
    The time scale on which the thermostat evolves. Default: `0.15`.

-   `"BarostatChainLength" : integer`\
    The length of the Nosé-Hoover chain coupled to the isotropic or cell
    barostat. Default: `5`.

-   `"TimeScaleParameterBarostat" : floating-point-number`\
    The pressure-coupling time scale $\tau_b$ in picoseconds. Default: `1.0`.
    The barostat mass follows Martyna, Tobias and Klein,
    $W = (N_f + 3)\,k_B T\,\tau_b^2$ for the strain $\epsilon = \ln(V)/3$
    (the cell-matrix mass of `NPTPR` is $W/3$), and the barostat chain masses
    are $k_B T\,\tau_b^2$. The integrator is the measure-preserving scheme of
    Tuckerman et al., J. Phys. A 39, 5629 (2006); the reported conserved
    quantity includes \f$W\dot\epsilon^2/2 + PV\f$ and the two chain energies.

### Box/Framework options <a name="boxframework-options"></a>

-   `"Type" : string`\
    Sets the system type:

    -   `"Box"`
        A simulation cell whose lengths and angles are specified directly.

    -   `"Framework"`
        A framework read from a `CIF`-file; the cell lengths and angles follow
        from that file.

-   `"BoxLengths" : [floating-point-number, floating-point-number, floating-point-number]`\
    The cell edge lengths of a `"Box"` system, in Ångström. Default:
    `[25, 25, 25]`.

-   `"BoxAngles" : [floating-point-number, floating-point-number, floating-point-number]`\
    The cell angles of a `"Box"` system, in degrees. Default: `[90, 90, 90]`.

-   `"Name" : string`\
    For `"Type" : "Framework"`, the name of the framework; it is used in output
    filenames and, when `"FileName"` is not given, the framework is loaded from
    the file `string.cif` (looked up in the working directory or `RASPA_DIR`).
    The name may not contain directory separators; use `"FileName"` to load
    from a path.

-   `"FileName" : string`\
    For `"Type" : "Framework"`, loads the framework from this `CIF`-file path
    (the `.cif` extension may be omitted). The framework name is derived from
    the file stem, unless `"Name"` overrides it. Every atom of the file is
    assigned the first pseudo-atom of the force field that has the name of:
    its `_atom_site_label`, its `_atom_site_type_symbol`, the symbol without
    its charge and digits (`Al3+` as `Al`, in any case of its letters), and
    the label without its digits (`Si1` as `Si`).

-   `"FrameworkDefinition" : string`\
    Loads a JSON framework definition. For example, set
    `"FrameworkDefinition": "host.json"` in the system and put the following
    in `host.json` to define permanent dipoles on a rigid framework.

    ```json
    {
      "Type": "Rigid",
      "BondDipoles": [[0, 1, 1.25], [0, 2, -0.4]]
    }
    ```

    Each entry gives two zero-based indices in the **symmetry-expanded unit
    cell** and a signed magnitude in Debye. List each desired bond in that
    cell once. RASPA wraps the vector from the first atom to the second in
    the unit cell, places the dipole at its midpoint and repeats it in every
    replica. For positive magnitudes the moment follows the wrapped vector.
    A negative value reverses it. Bonds may cross cell faces.

    Framework dipoles interact with both guest charges and guest dipoles.
    RASPA caches the Fourier contributions of fixed–fixed bonds with the
    fixed charges and excludes the constant energy of the fixed host.
    Framework moments stay fixed as the coupling of a fractional guest changes.

    A `"Type": "Flexible"` definition can also include `BondDipoles`,
    including in a framework with fixed, rigid and flexible groups. Use
    the original unit-cell indices before group reordering. A bond with
    a mobile endpoint follows its current minimum-image arm. Its endpoint
    charges and other bonds sharing an endpoint are excluded from direct
    interactions with it. Their periodic images remain in the Ewald sum.
    A mobile framework requires full intermolecular interactions. With
    `"ComputePolarization": true`, use `EnergyEvaluation`, `MonteCarlo`,
    `MonteCarloTransitionMatrix`, `ParallelTMMC`, `ReweightedHistogram`,
    `MolecularDynamics`, `MolecularDynamicsSpatialDecomposition` or
    `Minimization` with full Ewald. The current framework charges and dipoles polarize
    guest sites in both real and reciprocal space. The forces on mobile
    endpoints include the response to the induced guest moments.
    The Ewald requirements and restrictions for molecular bond dipoles below
    also apply to framework dipoles.

-   `"FrameworkType" : string`\
    `"Rigid"` or `"Flexible"`: overrides the `"Type"` of the framework
    definition. The potentials and the bond dipoles are set up for the type
    given here. `"Flexible"` requires a `"FrameworkDefinition"`, which holds
    the potentials the atoms move on, and `"Rigid"` cannot override a
    definition with `"Groups"`.

-   `"NumberOfUnitCells" : [integer, integer, integer] or "auto"`\
    The number of unit cells in the `x`, `y`, and `z` directions. The super-cell
    contains these unit cells, and periodic boundary conditions are applied at
    the super-cell level (*not* at the unit-cell level). Default: `[1, 1, 1]`.
    With `"auto"`, the smallest integer replication in each direction is chosen
    so the super-cell satisfies the minimum-image convention for the force-field
    cut-offs (`ceil(2 * cutOff / perpendicularWidth)` per axis, at least 1).

-   `"HeliumVoidFraction" : floating-point-number`\
    The void fraction obtained by probing the structure with helium at room
    temperature. This value comes from a separate simulation and is required to
    compute the *excess* adsorption.

-   `"UseChargesFrom" : string`\
    Selects where framework charges are taken from:

    -   `"PseudoAtoms"`
        Uses the charges from the force-field definition file.

    -   `"CIF_File"`
        Uses the charges listed in the `CIF`-file via the `_atom_site_charge`
        tag. This allows an individual charge per framework atom, even for atoms
        of the same type.

    -   `"ChargeEquilibration"`
        Computes the framework charges with the charge-equilibration scheme of
        Wilmer and Snurr. The charges are symmetrized over symmetry-equivalent
        atoms.

    -   `"PACMAN"` / `"PACMAN_DDEC6"` / `"PACMAN_Bader"` / `"PACMAN_CM5"` / `"PACMAN_REPEAT"`
        Computes the framework charges natively using the PACMAN crystal graph
        convolutional neural network models of Zhao and Chung (*J. Chem. Theory
        Comput.* 2024, 20, 5368–5380). `"PACMAN"` defaults to `"DDEC6"`, or uses
        the model selected by `"PACMANChargeType"` (or `"PACMANModel"`). The
        predicted charges are grouped by chemical similarity, projected to zero
        net unit-cell charge, and symmetrized over symmetry-equivalent atoms.

-   `"PACMANChargeType" : string` (alias `"PACMANModel"`)\
    Selects the PACMAN partial-charge model when `"UseChargesFrom"` is set to
    `"PACMAN"`: `"DDEC6"` (default), `"Bader"`, `"CM5"`, or `"REPEAT"`.

### Force field definition <a name="force-field-definition"></a>

-   `"ForceField" : string`\
    Reads the force field from `string/force_field.json` relative to the
    working directory; when it is not there, the installed force field
    is looked up under:

        ${RASPA_DIR}/share/raspa3/forcefields/string/force_field.json

    (for example `"example_molecule_forcefield"`). The run stops with the paths
    it tried when the file is found in neither place. Without `"ForceField"`,
    the `force_field.json` in the working directory is used.

### MBX extension options <a name="mbx-extension-options"></a>

See the [MBX extension manual](mbx_extension.md) for the build requirements,
supported models, and execution guides.

-   `"UseMBX" : boolean`\
    Selects the MBX guest-energy model for this system. The current MBX
    integration supports regular Monte Carlo, single-box transition-matrix Monte Carlo, fixed-cell molecular minimization and single-point energy calculations
    (`"EnergyEvaluation"`). Default: `false`.

-   `"MBXUseGPUPME" : boolean`\
    Enables CUDA for supported reciprocal-space guest electrostatics. The default is CPU.
    Set this per system on each run. A binary restart using molecular PCG retains its CUDA setting. Requires `UseMBX`, a CUDA-capable
    device and the [CUDA-enabled MBX build](../../src/raspakit/mbx/gpu-pme). Set
    `RASPA_MBX_CACHE_STATS=1` to report reciprocal-only GPU PME calls in `gpu_pme_calls`.
    Set `MBX_GPU_ELECTROSTATICS=1` to include GPU real space and induction for eligible
    water and CO₂ systems. With `MBXCacheFrameworkField` enabled (OpenCL, Metal, or CUDA with the installed companion),
    set `MBX_GPU_FRAMEWORK_FIELD=1` to evaluate the framework potential and field at CO₂ sites on the GPU
    (default: CPU). See the [supported paths and examples](../../src/raspakit/mbx/gpu-pme/).

-   `"MBXGPUInductionMolecularPCG" : boolean`\
    Selects molecular block-Jacobi preconditioned conjugate gradients for mutual induction.
    The default is `false` (ordinary conjugate gradients). Requires `MBXUseGPUPME`,
    `MBX_GPU_ELECTROSTATICS=1` and a CUDA companion with PCG support. The full electrostatics
    path supports bulk MB-pol water (rigid or flexible) or one rigid guest species
    (MB-pol water or CO₂) in a rigid framework with a cached field, using order-6 PME.
    Flexible water also requires `MBXGPUFlexibleWaterElectrostatics`. See the
    [flexible MC settings](../../examples/raspa3_mbx/10_flexible_water512/README.md#optional-acceleration).
    Each PCG solve checks the squared norm of the residual reconstructed from the final dipoles.
    The two solvers can yield different energies at finite tolerance. A binary restart retains
    its solver. Use a coordinate snapshot when changing solvers.

The [five optional water optimizations](../mbx-options.md) apply to scalar flexible-water MC energies with `MBXGPUFlexibleWaterElectrostatics`, `MBXGPUInductionMolecularPCG`, and mutual induction. Specify these execution options in `Systems[]` on each run, including binary restarts. Each defaults to `false`. The solver retains the full periodic residual check. Dipole and neighbor caches are rebuilt after a restart.

See the [GPU mutual induction inputs](../mbx-cbmc-block.md#gpu-mutual-induction) for the optional overlapping CUDA streams (`MBXGPUInductionStreamOverlap`) and the molecular initial guess for water (`MBXGPUInductionGeometryGuess`). Both default to `false`.

-   `"MBXSettingsFile" : string`\
    Path to the MBX JSON settings file. It is required when `"UseMBX"` is
    `true`; relative paths are resolved from the directory containing
    `simulation.json`.

-   `"MBXDelayedAcceptance" : boolean`\
    Tests a move first with the classical force field of `force_field.json`
    and evaluates MBX only for the moves that pass. The second test, on the
    difference between the MBX and the classical energy change, makes the
    sampled distribution that of the MBX potential. With `false` each eligible
    move is tested directly on the MBX potential. The default is `true`.

-   `"MBXVolumeDelayedAcceptance" : boolean`\
    Isotropic volume moves use the full MBX energy by default (`false`).
    Set this option and `MBXDelayedAcceptance` to `true` to screen volume moves
    with the classical force field before applying the MBX correction.
    See the [MBX option reference](../mbx-options.md).

-   `"MBXBlockGuestEwald" : boolean`\
    With a positive block length, use incremental Ewald sums for the permanent electrostatics of rigid CO₂ or bulk rigid MB-pol water. The full MBX energy corrects the proposal at the block boundary. Default: `false`. [Eligibility and restart behavior](../mbx-cbmc-block.md).

-   `"MBXPolarization" : boolean`\
    Default `true`. Set to `false` to remove direct and mutual polarization for rigid
    built-in `co2` in a rigid framework. This requires single-box Monte Carlo with
    dedicated CUDA PME and a zero induction block length. Leave `MBXMutualInduction`
    at its default. See the [input example and restrictions](../mbx-options.md#rigid-co₂-adsorption-with-polarization-disabled).

-   `"MBXMutualInduction" : boolean`\
    With `false` the induced dipoles of MBX follow the field of the permanent
    charges only (direct polarization, $-\tfrac12\sum_i \alpha_i E_i^2$, as the
    polarization of the classical force field) and do not polarize each other.
    The dipole equations, which MBX solves iteratively and which are its most
    expensive part, are then not solved. The sampled energy is no longer the
    MBX potential: use it to screen systems, and include the mutual induction
    for the ones of interest. The pressure and hybrid Monte Carlo use the
    gradients of this energy (the forces of the permanent field on the
    dipoles, without iterations). A gradient evaluation of MBX is dominated
    by other work than the dipole equations, so the mode saves most in Monte
    Carlo moves on energies and little in hybrid Monte Carlo. CMake checks
    installed MBX libraries (`MBX_ROOT`) for both direct polarization hooks.
    Without these hooks, scalar Monte Carlo still samples the energy, pressure
    is unavailable and hybrid Monte Carlo is refused.
    `MBXCBMCBlockLength` is not available in this mode.
    A binary restart continues with the model it was written with. The output
    reports the induced energy in its two parts, `directPolarization` and
    `mutualInduction`, in either mode. Default: `true`.

-   `"MBXEwaldAlphaElectrostatics" : floating-point-number`\
    The Ewald splitting parameter of the MBX electrostatics, in Å⁻¹. The value
    must be positive. It replaces `"alpha_ewald_elec"` in the `"MBX"` object of
    the MBX settings file. Requires `"UseMBX"`. Default: the value of the
    settings file.

-   `"MBXGridDensityElectrostatics" : floating-point-number`\
    The density of the particle-mesh Ewald (PME) mesh of the MBX
    electrostatics, in grid points per Å. The value must be positive. It
    replaces `"grid_density_elec"` in the `"MBX"` object of the MBX settings
    file. The input is refused when the settings file sets the mesh dimensions
    with a non-empty `"grid_fftdim_elec"`, because MBX then ignores the grid
    density. Requires `"UseMBX"`. Default: the value of the settings file.

-   `"MBXSplineOrderElectrostatics" : integer`\
    The B-spline order of the PME mesh of the MBX electrostatics. The minimum
    is `4`. It replaces `"spline_order_elec"` in the `"MBX"` object of the MBX
    settings file. Requires `"UseMBX"`. Default: the value of the settings
    file.

-   `"MBXEwaldAlphaDispersion" : floating-point-number`\
    The Ewald splitting parameter of the MBX dispersion, in Å⁻¹. The value
    must be positive. It replaces `"alpha_ewald_disp"` in the `"MBX"` object of
    the MBX settings file. Requires `"UseMBX"`. Default: the value of the
    settings file.

-   `"MBXGridDensityDispersion" : floating-point-number`\
    The density of the PME mesh of the MBX dispersion, in grid points per Å.
    The value must be positive. It replaces `"grid_density_disp"` in the
    `"MBX"` object of the MBX settings file. The input is refused when the
    settings file sets the mesh dimensions with a non-empty
    `"grid_fftdim_disp"`, because MBX then ignores the grid density. Requires
    `"UseMBX"`. Default: the value of the settings file.

-   `"MBXSplineOrderDispersion" : integer`\
    The B-spline order of the PME mesh of the MBX dispersion. The minimum is
    `3`. It replaces `"spline_order_disp"` in the `"MBX"` object of the MBX
    settings file. Requires `"UseMBX"`. Default: the value of the settings
    file.

    Set the six MBX PME keys per system. RASPA writes each given value into
    the MBX settings of that system, and the output reports the given values.
    A binary restart stores the MBX settings, and thus keeps the PME settings
    of the first run. A continued run can omit the six keys. If a continued
    run gives a key, its value must be equal to the stored value. If not, the
    run stops with an error. A different PME setting changes the energy
    function, and the running energies of a continued run would then contain
    two energy functions.

    A smaller alpha with a proportionally smaller grid density reduces the
    size of the PME mesh. Before production use, compare the energies with
    the energies that the reference settings give.

-   `"PrintEnergyTerms" : boolean`\
    Writes accepted-move energies to `output/energy_terms.s<system-id>.csv` and completed conventional Widom trials to `output/widom_energy_terms.s<system-id>.csv`. Default: `false`. Legacy alias: `WriteEnergyLog`; the two keys must agree.
    Logged moves include translation, rotation, insertion/deletion, CBMC reinsertion and volume changes in regular MC (supported classical moves also in serial TMMC). A fresh run replaces the files; binary continuation appends. Restarting from an earlier checkpoint can repeat rows written after it. Checkpoints preserve the setting; version-1 system archives default to disabled.

-   `"ComputeZeroLoadingHeatOfAdsorption" : boolean`\
    Accumulates the conventional-Widom estimator
    `Qst^0 = kB*T - <W*DeltaU>/<W>` and prints block statistics plus the mean
    and uncertainty in K and kJ/mol. It requires zero guest molecules, a
    positive component `WidomProbability`, a rigid framework and test
    component, and fixed volume. The calculation stops if the guest loading
    becomes nonzero. Default: `false`.

    [MBX cache and block options](../mbx-cbmc-block.md).

### System `MC`-moves <a name="system-mc-moves"></a>

-   `"VolumeMoveProbability" : floating-point-number`\
    The probability per cycle of attempting a volume change. Rigid molecules are
    scaled by their center of mass, while flexible molecules and the framework
    are scaled atom by atom.

-   `"AnisotropicVolumeMoveProbability" : floating-point-number`\
    The probability per cycle of attempting an anisotropic volume change, in
    which the box edges are scaled independently.

-   `"GibbsVolumeMoveProbability" : floating-point-number`\
    The probability per cycle of attempting a Gibbs volume-change move in a Gibbs
    ensemble simulation. The total volume of the two boxes (typically a gas and a
    liquid phase) is kept constant while the individual box volumes change; the
    change is drawn randomly in $\ln(V_\mathrm{I}/V_\mathrm{II})$.

-   `"HybridMCProbability" : floating-point-number`\
    The probability per cycle of attempting a hybrid MC move. This move
    propagates the Hamiltonian through a short Molecular Dynamics trajectory and
    accepts or rejects the new state based on the energy drift. Rigid and
    flexible adsorbates are supported in a rigid or flexible framework. Use
    `"HybridMCMoveNumberOfSteps"` to set the number of MD steps. The
    acceptance test uses the exact Hamiltonian at both endpoints. With
    full Ewald, both the direct integrator and the spatial-decomposition
    force engine include the forces from direct polarization when enabled.
    External fields enter the acceptance test through the endpoint energies.
    A trajectory that diverges because its time step is too large for the
    forces is rejected, and the adaptive time step becomes smaller.
    The centre-of-mass
    velocity is removed only when the total momentum is conserved along the
    trajectory (no rigid framework and no external field).

-   `"ParallelTemperingSwapProbability" : floating-point-number`\
    The probability per cycle of attempting a parallel-tempering swap between two
    systems. Ignored with `"SimulationType" : "ParallelTempering"`,
    `"ParallelTemperingMolecularDynamics"`, `"HyperParallelTempering"` and
    `"ReweightedHistogram"`, where the swaps are performed by the driver at
    the barrier synchronization points (see `"ParallelTemperingSwapEvery"`).

-   `"TranslationSmartMCAllProbability" : floating-point-number`\
    The probability per cycle of attempting a translation smart-MC move that
    displaces all molecules simultaneously along the forces acting on them.
    Alias: `"ForceBiasTranslationAllProbability"`.

-   `"RotationSmartMCAllProbability" : floating-point-number`\
    The probability per cycle of attempting a rotation smart-MC move that
    rotates all rigid multi-atomic molecules simultaneously along the torques
    acting on them (quaternion update).

-   `"CrossLinkSwapProbability" : floating-point-number`\
    The probability per cycle of attempting a cross-link swap move (see
    [Cross-links between molecules](#cross-links)). An existing cross-link is
    picked at random together with one of its two ends as the pivot; the other
    end is detached and reattached to a free reactive site of a compatible type
    on a different molecule within the `"CaptureRadius"` of the pivot. The
    number of cross-links is conserved, so the move samples the topology of a
    network at fixed connectivity. Accepted with the Metropolis rule on the
    energy difference of the two bonded terms (the candidate set is state
    independent once the link is removed, so no extra bias factor is needed).

-   `"CrossLinkFormationProbability" : floating-point-number`\
    The probability per cycle of attempting a cross-link formation or scission
    move (each chosen with 50% probability). Formation picks a free reactive
    site and a free partner site of a compatible type within the
    `"CaptureRadius"`, and adds the link; scission removes a randomly chosen
    link. The acceptance rules contain the ratio of the number of free sites,
    the number of links and the number of partner candidates of both ends, so
    that the two moves are each other's reverse and sample the Boltzmann
    distribution over topologies, including the constant `"FormationEnergy"`
    of a link. A link is never formed when it would exceed the valence of one
    of its sites.

-   `"CrossLinkExchangeProbability" : floating-point-number`\
    The probability per cycle of attempting a cross-link exchange move, in
    which two links trade partners: $(a,b) + (c,d) \rightarrow (a,c) + (b,d)$.
    A link and one of its ends $a$ (the pivot) are picked at random; the
    exchange partner $c$ is drawn uniformly among the *linked* reactive sites of
    a compatible type on other molecules within the `"CaptureRadius"` of $a$
    that are not linked to $a$, and the link $(c,d)$ that $c$ gives up uniformly
    among the links of $c$. Neither the number of links nor the number of
    links of any site changes, so the valences are automatically respected and
    the move rewires a network whose sites are all saturated (where the swap
    move finds no free partner): the metathesis / transesterification-type
    exchange of vitrimers. Accepted with the Metropolis rule on the energy
    difference of the four bonded terms times the proposal factor
    $n_\mathrm{links}(c)/n_\mathrm{links}(b)$ (equal to one for valence-1
    sites). Rejected when $b$ lies outside the capture radius of $a$ or when
    the new link $(b,d)$ is not admissible (same molecule, no bond type, or
    already present).

### Cross-links between molecules <a name="cross-links"></a>

Cross-links are bonds *between* molecules. They are the building blocks for
reversibly cross-linked networks, associating polymers, vitrimers and gels:
the molecules keep their own (immutable) intra-molecular force field, and the
system owns a table of inter-molecular bonds that the three topology moves
above (swap, formation/scission, exchange) create, remove and rewire. Each molecule that can take part declares its
reactive atoms with `"ReactiveSites"` in its molecule definition file (see
[Component properties](#component-properties)); the bond potentials between
site types are declared per system with `"CrossLinkBonds"`.

The energy of a cross-linked state is the ordinary inter-molecular energy of
all molecules, corrected for the bonded pairs, plus the bonded terms:

$$U = U_\mathrm{inter} - \sum_{\mathrm{excluded\ pairs}} u_\mathrm{pair}(r_{ij})
    + \sum_{\mathrm{links}} \left[ u_\mathrm{bond}(r_{ij}) + \epsilon_\mathrm{form}
    + \sum u_\mathrm{junction}(\theta) \right]
    + \sum_{\mathrm{sites\ with\ two\ links}} u_\mathrm{link\ bend}(\theta)$$

The excluded pairs are the pairs within two bonds of each other through a
link, as in a molecule: the two bonded atoms, and the 1-3 pairs across the
link (an intra-molecular neighbour of a site with the partner site, and the
two partners of a site that carries two links). Their van der Waals and
real-space Coulomb interaction is subtracted (the exclusion is booked in the
molecule-molecule VDW and Coulomb slots and, for Ewald summation, in the Ewald
exclusion slot, exactly as an intra-molecular exclusion would be), so that two
linked monomers have the same energy as one molecule with that bond, and a
site with two links the energy of a bonded atom with two bonds. A pair that
several links reach is excluded once. The bonded terms are reported in a
separate `cross-link` energy slot. The optional junction bends run over every
angle *neighbour–site–partner* formed by the link with the intra-molecular
neighbours of each site; the `"LinkBend"` of a reactive site runs over the
angle *partner–site–partner* of its two links. Cross-links contribute to the
gradients and the virial, so they can be used with molecular dynamics, hybrid
MC, volume moves and Gibbs volume moves.

Linked molecules may be moved by all displacement moves (translation,
rotation, bead displacement, bead flip, crankshaft, pivot, concerted rotation,
smart MC, hybrid MC); the cross-link energy difference is included in the
acceptance. Reinsertion and partial reinsertion regrow a linked molecule with
its linked site atoms kept in place (a fixed-endpoint regrowth: the parts of
the molecule between two fixed sites are closed with the bridge-closure steps
of the CBMC engine); the link's bond, junction bends and exclusion corrections
enter the Rosenbluth weights as tethers to the frozen partner molecule, so the
regrowth samples the junction geometry exactly. Both the CBMC and the
recoil-growth chain scheme support these tethers. A rigid-body molecule with
two linked sites in one rigid fragment can not be regrown and is rejected when
the input is read; the regrowth plans of a reactive component with a
reinsertion move are built when the input is read (for up to twelve reactive
sites per molecule), so an impossible plan is reported before the simulation
starts. Moves that remove a molecule as a whole (deletion, tethered proton
hop) are skipped for molecules that currently carry a link; a molecule can
only leave the system after its links have been broken. Reactive components
can not use CFCMC-type moves,
identity changes, pair or group swaps, reptation, double bridging, the Gibbs
swap moves or reactions, and can not be combined with the induced-dipole
polarization model (`"ComputePolarization"`): the electric field does not
exclude the pairs a link excludes. Cross-links are written to and read from the restart
and crash-recovery files, and are swapped along with the configurations in
parallel tempering.

-   `"CrossLinkBonds" : list of objects`\
    The bond types that can be formed between reactive sites. Each object has

    -   `"Sites" : [string, string]`, the two reactive-site type names the bond
        connects (they may be equal, e.g. `["X", "X"]`);
    -   `"Bond" : ["POTENTIAL", [parameters...]]`, the bond potential and its
        parameters in the same form and units as the `"Bonds"` of a molecule
        definition file, e.g. `["HARMONIC", [100000.0, 1.54]]` (force constant
        in K/Å², equilibrium distance in Å). `"FIXED"` and `"NONE"` are not
        allowed;
    -   `"JunctionBend" : ["POTENTIAL", [parameters...]]` (optional), a bend
        potential applied to every angle formed by an intra-molecular neighbour
        of a site, the site, and its partner across the link, in the same form
        and units as the `"Bends"` of a molecule definition file, e.g.
        `["HARMONIC", [62500.0, 114.0]]` (K/rad², degrees);
    -   `"CaptureRadius" : floating-point-number` (default `2.0` Å), the
        maximum site–site distance at which the topology moves propose a new
        link. It only affects the proposal distribution (and therefore the
        efficiency), not the sampled distribution, but the bond potential should
        be able to bring pairs from the capture radius to the equilibrium
        distance within reasonable energies;
    -   `"FormationEnergy" : floating-point-number` (default `0.0`, in K), a
        constant energy added per link. A negative value favours bonded states
        and controls the degree of cross-linking (association constant) at
        equilibrium.

    Example:

        "CrossLinkBonds" : [
          {
            "Sites" : ["X", "X"],
            "Bond" : ["HARMONIC", [100.0, 3.8]],
            "JunctionBend" : ["HARMONIC", [100.0, 120.0]],
            "CaptureRadius" : 6.5,
            "FormationEnergy" : -2500.0
          }
        ]

-   `"InitialCrossLinks" : list of [[c, m, a], [c, m, a]]`\
    Links present at the start of the simulation, each given as two
    `[component, molecule, atom]` triples. The molecule indices refer to the
    molecules present at the start (those read from `"RestartFileName"`
    followed by those created with `"CreateNumberOfMolecules"`), the atoms must be
    reactive sites of a type for which a bond type exists, the two sites must
    belong to different molecules, and the valence of every site is respected.
    Without this key the simulation starts without cross-links and the
    formation/scission move builds them up.

### Polymerization (reaction rules) <a name="polymerization"></a>

With `"SimulationType" : "Polymerization"` the system block takes a
`"Polymerization"` object that defines the chemistry as a list of reaction
rules and gives the bonded tables of the product. The reactive groups of the
monomers are declared per component with `"ReactiveGroups"` (see
[Component properties](#component-properties)): a group has a *type* (e.g.
`acrylate`, `epoxide`, `amine`), a set of named *role atoms* (for a vinyl
group the `head`, the `CH2=` that a radical attacks, the `tail`, the `=CH–`
that carries the radical after addition, and the `side` group on the tail)
and an initial *state* (`monomer`). The reactions are transitions between
the states of one group (unimolecular) or of a pair of groups (bimolecular),
written with reactant labels so that the atoms of the rule can be named as
`Label.role`. The free-radical chain growth of an acrylate is

```json
"Reactions" : [
  {
    "Name" : "initiation",
    "Reactants" : [{"Label" : "M", "Type" : "acrylate", "State" : "monomer"}],
    "Products"  : [{"Label" : "M", "State" : "radical", "Retype" : {"head" : "CH2_bb", "tail" : "CH_bb"}}],
    "Probability" : 0.0,
    "InitialEvents" : 135
  },
  {
    "Name" : "propagation",
    "Reactants" : [{"Label" : "R", "Type" : "acrylate", "State" : "radical"},
                   {"Label" : "M", "Type" : "acrylate", "State" : "monomer"}],
    "Capture"   : {"Atoms" : ["R.tail", "M.head"], "Radius" : 4.0},
    "FormBonds" : [["R.tail", "M.head"]],
    "Products"  : [{"Label" : "R", "State" : "dead"},
                   {"Label" : "M", "State" : "radical", "Retype" : {"head" : "CH2_bb", "tail" : "CH_bb"}}],
    "Stereo"    : {"Centre" : "R.tail", "Substituents" : ["R.head", "M.head", "R.side"], "Next" : "M"},
    "Probability" : 0.5
  },
  {
    "Name" : "termination",
    "Reactants" : [{"Label" : "A", "Type" : "acrylate", "State" : "radical"},
                   {"Label" : "B", "Type" : "acrylate", "State" : "radical"}],
    "Capture"   : {"Atoms" : ["A.tail", "B.tail"], "Radius" : 4.0},
    "FormBonds" : [["A.tail", "B.tail"]],
    "Products"  : [{"Label" : "A", "State" : "dead"}, {"Label" : "B", "State" : "dead"}],
    "Probability" : 0.5
  }
],
"Conversion" : [{"Type" : "acrylate", "States" : ["radical", "dead"]}]
```

and a step-growth chemistry (an epoxide ring opened by a primary amine that
becomes a secondary amine and reacts once more) is written in the same way
with an `epoxide` and an `amine` group type and the states `primary →
secondary → tertiary` of the amine. Every `"ScanEvery"` MD steps the groups
are scanned: for every bimolecular rule the pairs of groups in its reactant
states whose capture atoms are within `"Radius"` are the candidates, pooled
over the rules and tried in order of increasing distance (one reaction per
group per scan), each accepted with the probability of its rule; afterwards
every group in the reactant state of a unimolecular rule reacts with that
rule's probability. A probability can be given directly (per candidate and
per scan) or as a rate constant \f$k\f$ in ps⁻¹, in which case the
probability per scan is \f$1-\exp(-k\,\Delta t_\mathrm{scan})\f$ with
\f$\Delta t_\mathrm{scan} = \f$ `"ScanEvery"` × `"TimeStep"`.

A state of a group type is *active* when a bimolecular rule has it as a
reactant and no group starts in it: the groups in active states are the
living chain ends (the radicals of a chain growth, the partly reacted amines
of a step growth); their number is reported and their waiting times are
collected (see below).

*Orientation weight.* The distance criterion alone accepts a pair whatever
the relative orientation of the two groups, and the ramp then pulls the new
bond into the geometry of its templates. With `"OrientationTemperature"`
(\f$T^*\f$, in K) in a rule the acceptance probability of a candidate is
multiplied by \f$\exp(-\Delta U_\mathrm{ang}/k_B T^*)\f$, where
\f$\Delta U_\mathrm{ang}\f$ is the *angular strain* the new bond(s) would
carry in the current geometry: the sum of the bends \f$X\!-\!A\!-\!B\f$,
\f$A\!-\!B\!-\!Y\f$ and the torsions \f$W\!-\!X\!-\!A\!-\!B\f$,
\f$X\!-\!A\!-\!B\!-\!Y\f$, \f$A\!-\!B\!-\!Y\!-\!Z\f$ of the product tables
(with the product types of the reacting atoms), each counted relative to the
minimum of its template so that a pair in the ideal product geometry has
zero strain. The bond stretch and the non-bonded terms are not included —
the distance is already the capture criterion. \f$T^*\f$ is a selectivity,
not the physical temperature: a sum of nine bend and torsion terms in a
random approach is typically several thousand K (for HDDA the accepted
reactions have a mean strain of about 7000 K at \f$T^* = 2000\f$ K, with the
best candidates near 4500 K), so useful values of \f$T^*\f$ are a few
thousand K; \f$T^* = 2000\f$ K reduces the propagation rate by an order of
magnitude compared to the distance criterion alone in the same trajectory,
while a large \f$T^*\f$ recovers it. Without the key the weight is one. The
candidates rejected by the weight and the mean strain of the accepted
reactions are reported in the status, and the bond log carries the strain
of every reaction.

A reaction changes the types (and with them the charges and the Lennard-Jones
parameters) of the atoms named in `"Retype"` of the products, adds the
bonds of `"FormBonds"` and removes the bonds of `"BreakBonds"` (a bond of the
monomer topology within one reactant: the ring bond of an epoxide that opens
on the attack of an amine). The bonded terms through a new bond (the bond, the
bends \f$X\!-\!A\!-\!B\f$ and \f$A\!-\!B\!-\!Y\f$, and the torsions
\f$W\!-\!X\!-\!A\!-\!B\f$, \f$X\!-\!A\!-\!B\!-\!Y\f$,
\f$A\!-\!B\!-\!Y\!-\!Z\f$) are looked up by the *current* types of the atoms
in the `"Bonds"`, `"Bends"` and `"Torsions"` tables of the
`"Polymerization"` block (or of `"TemplateFile"`); the terms of the monomer
that contain a retyped atom are replaced by the table entry for the new
types (so the backbone of the polymer gets e.g. the `CH2_bb–CH_bb–C_CO` bend
instead of the `CH2_sp2–CH_sp2–C_CO` one). A missing entry is an error naming
the type tuple to add. The non-bonded interaction of the atom pairs that are
now 1-2 or 1-3 across the new bond is removed, 1-4 pairs are scaled with the
component's `"Intra14VanDerWaalsScalingValue"` /
`"Intra14ChargeChargeScalingValue"` (including the Ewald exclusion
corrections, as for the intra-molecular pairs). All new or changed terms are
switched on with a linear ramp \f$\lambda(t)\f$ from 0 to 1 over
`"RelaxationSteps"` MD steps so that the capture at up to the capture radius
does not inject a large force. The ramp makes the Hamiltonian time dependent,
so the conserved energy changes by the work of the ramp (the model's heat of
reaction, typically \f$10^4\f$–\f$10^5\f$ K per bond, which the thermostat
removes). The MD status report keeps the two apart: the change of the
conserved energy over the steps in which a ramp is active, plus the jump of
the potential at the reaction itself (the non-bonded parameters of the
retyped atoms switch without a ramp), is summed as `Polymer ramp work` (in
total, per reaction event, and split into the part at the reactions and the
part over the ramps) and added to the drift reference, so that `Drift` and
`Average drift` stay the integration error of the integrator across the
reactions (the integration error of the ramp steps themselves, a few hundred
K per ramp at most, is attributed to the ramp work). The same totals are
written as `"rampWork"` and `"rampWorkAtReactions"` (in K) to the topology
file. A broken bond is switched off
with the same ramp: the bond and the bends and torsions of the monomer that
run through it go to zero (they need no table entry), the connectivity the
polymer topology follows loses the bond, and the pairs around it that the
monomer excludes as 1-2 or 1-3 pairs but that are farther apart in the new
topology receive the 1-4 scaled (three bonds) or full non-bonded interaction.
Only bonds, bends and torsions can be switched off; a bond that takes part in
a Urey-Bradley, inversion, out-of-plane, improper, cross or CMAP term can not
be broken. No atoms are removed: a condensation that releases a small
molecule is modelled by retyping (the leaving atoms become spectators). A
later reaction at an atom of an earlier bond (the second addition to an
amine) leaves the terms of the earlier bond alone: only what it changes is
ramped, from the state the earlier reactions established (a bend that is
retyped twice goes from the monomer parameters to the first product's with
the first ramp and on to the second product's with the second).

*Tacticity.* A `"Stereo"` entry of a rule declares that the reaction creates
a stereocentre: the `"Centre"` atom and its three `"Substituents"` (the
implicit hydrogen of a united-atom bead is the fourth). Its configuration is
the sign of the normalised chiral volume
\f$\hat V = (\mathbf{b}_1 \times \mathbf{b}_2)\cdot\mathbf{b}_3 /
(|\mathbf{b}_1||\mathbf{b}_2||\mathbf{b}_3|)\f$ of the bond vectors from the
centre to the substituents in the listed order; for a backbone centre the
order (previous unit, next unit, side group) follows the chain direction, so
two consecutive centres of a chain form a *meso* dyad when their signs are
equal and a *racemo* dyad when they differ. An all-meso chain is isotactic,
an all-racemo chain syndiotactic. `"Next"` names the reactant whose own
centre is the next one along the chain (the monomer that becomes the new
radical): it inherits from this centre the configuration it has to take, and
the dyad statistics pair the two. With `"Tacticity"` set, the configuration
of a new centre is chosen relative to the centre before it in the chain (the
first centre of a chain is free); the configuration a candidate pair would
produce follows from the face from which the monomer approaches, and
candidates with the wrong face are skipped (`"StereoSelective" : true`) or
accepted and driven into the required configuration (`false`). Every created
centre is then held by the restraint
\f$U = \tfrac{1}{2} k (\hat V - \chi \hat V_0)^2\f$ (\f$\chi = \pm 1\f$),
ramped in with the bond, because nothing else in a united-atom model prevents
a CH bead from inverting through the planar configuration (the barrier of the
three bends alone is a few \f$k_B T\f$). The alternative is a model with
the hydrogen of the centre as an explicit site, as in the HDDA examples: a
centre with four substituents keeps its configuration without a restraint. \f$\hat V_0\f$ is 0.61 for three
substituents at 114° and 0.77 for a tetrahedral centre. Without
`"Tacticity"` no configuration is selected or restrained; the dyad statistics
of the chains are reported in either case.

The keys of the `"Polymerization"` block (defaults in parentheses):

-   `"ScanEvery" : integer` (`10`) — MD steps between reaction scans.
-   `"StartCycle" : integer` (`0`) — production cycle at which the
    reactions start (the groups are activated and the initial events applied).
-   `"TargetConversion" : floating-point-number` (`1.0`) — the conversion at
    which the reactions stop.
-   `"RelaxationSteps" : integer` (`1000`) — length of the force ramp.
-   `"MaximumReactionsPerScan" : integer` (unlimited) — cap per scan.
-   `"Reactions" : list` — the reaction rules (required). Every rule is an
    object with:
    -   `"Name" : string` — used in the logs and the status.
    -   `"Reactants" : [{"Label" : "A", "Type" : t, "State" : s}, ...]` —
        one (unimolecular) or two (bimolecular) reactants: the group type
        and the state a group must be in. The labels default to `A` and `B`.
    -   `"Products" : [{"Label" : "A", "State" : s, "Retype" : {role : pseudo-atom, ...}}, ...]` —
        per reactant (matched by label; a reactant without an entry is
        unchanged) the new state (default: unchanged) and the role atoms
        whose pseudo-atom type changes.
    -   `"Capture" : {"Atoms" : ["A.x", "B.y"], "Radius" : r}` — the two
        atoms whose distance is the capture criterion of a bimolecular rule
        (required for a bimolecular rule; `r` defaults to `4.0` Å): one of
        each reactant, in either order.
    -   `"FormBonds" : [["A.x", "B.y"], ...]` — the bonds formed, each
        between the two reactants and listed once. Two groups whose atoms
        are bonded already, in the molecule or by an earlier reaction, are
        no candidates for the rule.
    -   `"BreakBonds" : [["A.x", "A.y"], ...]` — the bonds broken, each a
        bond of the molecule topology between two role atoms of one
        reactant (and not one the same rule forms); a bond can be broken
        once.
    -   `"Stereo" : {"Centre" : "A.x", "Substituents" : ["A.p", "B.n", "A.z"], "Next" : "B"}`
        (or a list of such objects) — the stereocentres the reaction creates
        (see *Tacticity*); needs `"FormBonds"`.
    -   `"Probability" : p` (`1.0`) or `"RateConstant" : k` (ps⁻¹) — the
        acceptance per candidate and scan.
    -   `"OrientationTemperature" : T` — switches on the orientation weight
        \f$\exp(-\Delta U_\mathrm{ang}/k_B T)\f$ (bimolecular rules).
    -   `"AllowIntramolecular" : bool` (`true`) — with `false` two groups of
        one molecule can not react with each other through this rule (no
        primary cycles).
    -   `"InitialEvents" : n` (`0`) — a unimolecular rule is applied to `n`
        random eligible groups when the reactions are activated at
        `"StartCycle"` (the initial radicals).
    Two reactants with the same type and state (termination) form an
    unordered pair; the labels are assigned at random when the capture roles
    coincide, and both assignments are tried otherwise.
-   `"Conversion" : {"Type" : t, "States" : [s, ...]}` (or a list of such
    objects) — the conversion is the fraction of the groups of the listed
    types that are in the listed states. Default: the fraction of all groups
    that are no longer in their initial state.
-   `"Tacticity" : {"Type" : "Isotactic", "MesoProbability" : p, "StereoSelective" : bool, "ForceConstant" : k, "ReferenceVolume" : v}`\
    (or just `"Tacticity" : "Isotactic"`) — the configuration of the
    backbone stereocentres: `"Isotactic"` (all dyads meso),
    `"Syndiotactic"` (all dyads racemo), `"Atactic"` (Bernoullian, a dyad
    is meso with probability `p`, default `0.5`) or `"None"` (default: no
    selection, no restraints). Requires a rule with a `"Stereo"` entry.
    `"StereoSelective"` (default `true`) skips the candidates whose approach
    face gives the wrong configuration; with `false` every candidate is
    accepted and the restraint drives the new centre to the required
    configuration. `k` is the force constant of the restraint on the
    normalised chiral volume in K (default `40000`, an inversion barrier of
    about 7000 K) and `v` the magnitude \f$\hat V_0\f$ held (default `0.6`).
-   `"Bonds"`, `"Bends"`, `"Torsions" : list` — the type-based tables of the
    product in the molecule-file format, e.g.
    `[["CH2_bb", "CH_bb"], "HARMONIC", [301931.64, 1.54]]`; `"TemplateFile" :
    "pHDDA-10.json"` reads the tables of a molecule file of the polymer
    (looked up in the working directory, then `$RASPA_DIR`) and the inline
    tables are added to it. Every bond a rule can form needs its terms (for
    the termination above the `CH_bb–CH_bb` bond and the bends and torsions
    around it).
-   `"WriteBondLog" : bool` (`true`) — `output/polymerization_bonds.s<i>.txt`:
    one line per reaction with step, cycle, the rule name, the two groups as
    `component molecule group` (`- - -` for a unimolecular rule), the capture
    distance, the conversion, the number of active groups and of bonds, the
    configuration of every created stereocentre with its dyad (`+m`, `-r`,
    `+.` for the first centre of a chain; `-` without stereocentres), the
    angular strain of the new bond(s) in K (`-` without
    `"OrientationTemperature"`), the waiting time of the reacting active
    group(s) in ps, and the *radical* of each reacting group. Every living
    chain end (every group in an active state) carries a radical id, numbered
    in the order of birth: an initiation creates one (`41*`), a propagation
    hands it from the radical group to the monomer it adds (`17/17`), a
    termination ends both (`17x/23x`); `-` for a group without a radical. The
    id is the handle that connects the reactions of one chain end across the
    log.
-   `"WriteTopology" : bool` (`true`) — `output/polymer_topology.s<i>.json`:
    the groups of the components, the reaction scheme, the state and
    configuration of every group, the stereocentres, the list of bonds
    (component, molecule, atom of both partners, rule and step) and the list
    of broken bonds at the end of the run (and after every event frame, see
    below), and `"rampWork"` / `"rampWorkAtReactions"`, the work of the force
    ramps over the production stage in K (total, and the jumps at the
    reactions). The radicals are in it as `"groupRadical"` (per group, aligned
    with `"groupStates"`: the id of the radical on it or `null`),
    `"groupLastRadical"` (the last radical that passed through the group: the
    chain a dead group belongs to) and the table `"radicals"`: per id its
    `bornStep`, `bornRule` and `bornGroup` (`[component, molecule, group]`),
    whether it is `alive`, its `diedStep` and `diedRule` (`null` while
    living), its `lastGroup` (the group it sits on, or died on), its
    `propagations` (the number of groups it was handed on to: the kinetic
    chain length) and `events` (the reactions it took part in).
-   `"WriteEventFrames" : bool` (`false`) — writes the configuration at the
    moment of every reaction. Every reaction scan that accepted at least one
    reaction (the activation with its initial events included) is an *event
    frame*: the system after the reaction is written as a LAMMPS data file
    `polymerization_events/s<i>/step_<step>.data` with its companion input
    script `step_<step>.in` (and `.table`/`.pairs` files when needed), in the
    format of `"WriteLammpsData"`. The polymer bonds formed so far, with the
    bends and torsions through them, are merged into the `Bonds`, `Angles`
    and `Dihedrals` sections, the monomer terms whose parameters changed with
    the retyping carry the product parameters, the monomer bonds, angles and
    dihedrals through a broken bond are left out, and the reacted atoms have
    their product types; the 1-2/1-3 exclusions and the 1-4 scaling across
    the polymer bonds follow from `special_bonds`. The data file is a
    snapshot of the topology, not of the ramps: bonds younger than
    `"RelaxationSteps"` are written at full strength, and the stereocentre
    restraints are dropped (both noted in the input script). The first line
    of the data file names the step, the time and the reactions of the frame.
    Alongside, one JSON object per frame is appended to
    `output/polymerization_events.s<i>.jsonl`: `step`, `time` (ps, from the
    start of the reactive stage), `cycle`, `frame`, `dataFile` (`null` for a
    frame thinned out by `"EventFrameEvery"`), the `box` vectors, the
    `events` (the rule, both groups with their states, the capture atoms with
    their global index `id`, the 1-based `lammpsId` of the data file,
    component, molecule, local atom index and current type, the distance, the
    configurations and dyads, the strain, the waiting times, the radicals
    (`radical`: per reactant the id it carried into the reaction or that was
    born on it, `radicalAfter`: the id on each reactant afterwards,
    `radicalBorn` / `radicalDied`; each group also names its current
    `radical`) and the new bonds and broken bonds), the `retyped` atoms with
    their types before and after, the `newBonds` with the bends and torsions
    they created (global atom indices), the `brokenBonds` and the running
    `totals` (group counts per type and state, active groups, radicals created
    and living, bonds, broken bonds, conversion). The union of the records up to a frame is the cross-link
    state of that frame; `output/polymer_topology.s<i>.json` is rewritten
    after every frame as a self-contained snapshot. The logs are appended to
    on a restart.
-   `"EventFrameEvery" : int` (`1`) — write the data file of every n-th event
    frame only (a frame of 10⁵ atoms is a few MB); the JSON records are
    always complete.

*Radical trapping.* A radical is on a monomer only until its next
propagation (it then moves to the added unit) or its termination; trapping is
the situation in which that next event stops happening because the chain end
is immobilised in a monomer-poor environment. It is measured, not imposed,
with the system property `"ComputeRadicalWaitingTimes"` (see
[Radical waiting times](#radical-waiting-times)): the waiting time of every
active group between its successive reactions (per rule that ends it), and
the ages of the groups still active. The bond log carries the waiting time of
the reacting group(s) in its last column.

The status report of every `"PrintEvery"` cycles adds the number of groups
per type and state, the active groups, the conversion and the number of
events per rule (with the candidates rejected by the orientation weight and
the mean strain of the accepted reactions when the weight is on), the number
of stereocentres with the meso/racemo dyad counts, the meso fraction and the
triad fractions (mm, mr, rr) from the current geometry (with the number of
restrained centres that are momentarily inverted), and the
network statistics of the *molecule graph* (nodes: the monomer molecules,
edges: the polymer bonds): molecules in the network, clusters, largest
cluster and its fraction of all molecules with sites (the gel fraction),
primary cycles (bonds within one molecule), the cycle rank
\f$E - V + C\f$ of the graph, and the percolation analysis. For the latter
every bond carries the lattice vector of the periodic image through which it
is made (from the minimum-image bond vector between the unwrapped molecules);
a cycle whose lattice vectors sum to a non-zero vector is a *winding loop*,
a chain that connects the cluster to its own periodic image, so the cluster
spans the box in that direction. The report gives the number of spanning
clusters, the molecules in them, and the number of directions (0–3) and axes
in which the largest spanning cluster percolates; the first appearance of a
spanning cluster is the (finite-size) gel point. The *independent loops per
box* is the cycle rank corrected for the periodicity: for a spanning cluster
the loop count of the infinite network per box is \f$E - V\f$ (the
\f$+1\f$ of a finite connected graph does not apply), so it is the cycle
rank minus one per spanning cluster; it is the number of elastically
relevant cycles of the phantom-network model. Binary restarts are supported.
Examples: `examples/polymers/8_polymerization_hdda_in_box` (HDDA with the
pHDDA product tables),
`examples/polymers/9_polymerization_hdda_in_box_realistic` (the same monomers
at 300 K with an initiation rate constant and orientation-weighted
acceptance) and
`examples/polymers/10_polymerization_isotactic_methyl_acrylate_in_box`
(isotactic chains of methyl acrylate).

### Molecular dynamics parameters <a name="molecular-dynamics-parameters"></a>

-   `"TimeStep" : floating-point-number`\
    The integration time step in picoseconds for `MD`. Default: `0.0005`.

-   `"HybridMCMoveNumberOfSteps" : integer`\
    The number of Molecular Dynamics steps used per hybrid MC move; at least
    1. Default: `10`. The initial time step of the move is `"TimeStep"`.

-   `"Ensemble" : string`\
    Sets the Molecular Dynamics ensemble:

    -   `"NVE"`\
        The micro-canonical ensemble: the number of particles $N$, the volume
        $V$, and the energy $E$ are constant.

    -   `"NVT"`\
        The canonical ensemble: the number of particles $N$, the volume $V$, and
        the average temperature $\left\langle T\right\rangle$ are constant, while
        the instantaneous temperature fluctuates. A Nosé-Hoover thermostat is
        attached.

    -   `"NPT"`\
        Isothermal-isobaric molecular dynamics with isotropic log-volume
        coupling. The cell shape is fixed and all three lengths scale together.
        The barostat couples to the centres of mass of rigid molecules and
        rigid groups and to every atom of a flexible molecule individually, and
        is driven by the virial and kinetic energy of exactly those points (for
        a flexible fluid: the atomic virial, bonded forces included, with
        $N_{\text{atoms}} k_B T$). The pressure reported in the output remains
        the molecular (centre-of-mass) pressure that the Monte Carlo volume
        move uses; the two are different estimators of the same average.

    -   `"NPTPR"`\
        Martyna-Parrinello-Rahman isothermal-isobaric dynamics with a flexible
        cell. `"CellType"` selects the constrained cell space:
        `"Regular"` (6 degrees of freedom), `"Monoclinic"` (4),
        `"Isotropic"` (1), `"Anisotropic"` (3),
        `"RegularUpperTriangle"`/`"REGULAR_UPPER_TRIANGLE"` (6), or
        `"MonoclinicUpperTriangle"`/`"MONOCLINIC_UPPER_TRIANGLE"` (4).
        `"MonoclinicAngleType"` selects `"Alpha"`, `"Beta"` (default), or
        `"Gamma"` for the single shear degree of freedom. Upper-triangular modes
        preserve forbidden lower-triangle entries exactly.

    -   `"MuVT"`\
        Grand-canonical molecular dynamics at fixed volume. RASPA attempts one
        configurational-bias insertion or deletion every three MD steps and
        otherwise uses the NVT integrator.

    -   `"MuPT"`\
        Osmotic molecular dynamics with grand-canonical particle exchange and
        the isotropic NPT pressure controller.

    -   `"MuPTPR"`\
        Osmotic molecular dynamics with grand-canonical particle exchange and
        the flexible-cell NPTPR pressure controller.

    NPT, NPTPR, MuPT, and MuPTPR require `"ExternalPressure"` and use hydrostatic pressure
    coupling. Their reported conserved quantity is the extended enthalpy:
    physical energy plus thermostat energy, pressure-volume work, cell/barostat
    kinetic energy, and barostat-chain energy. Complete Nosé-Hoover
    thermobarostat trajectories are tested for time reversibility and bounded
    extended-enthalpy drift; canonical symplecticity applies only to isolated
    Hamiltonian submaps.

    MuVT, MuPT, and MuPTPR also require `"ExternalPressure"` as the reservoir
    pressure and `"SwapProbability"` greater than zero for at least one
    component. The component fugacity is computed from reservoir pressure,
    mole fraction, and `"FugacityCoefficient"`. Accepted insertions receive
    Maxwell-Boltzmann velocities, and thermostat/barostat masses are refreshed
    for the new number of degrees of freedom. Because particle exchange is a
    stochastic Monte Carlo step, conserved-energy drift is meaningful only
    between accepted exchanges.

-   `"ComputeElasticConstantsFromFluctuations" : boolean`\
    Enables an isothermal elastic-tensor calculation during fixed-cell NVT
    molecular dynamics. Each observation accumulates the instantaneous affine
    Born tensor and configurational stress covariance. The molecular kinetic
    contribution is added consistently with the active translational
    constraints. Output contains the separate Born, kinetic, covariance, and
    hydrostatic prestress terms, the Helmholtz and tangent stiffness matrices,
    block confidence intervals, stability eigenvalues, and derived moduli.
    Voigt order is `xx, yy, zz, yz, xz, xy`, with engineering shear strains.
    External fields and polarization are not currently supported.

-   `"ElasticConstantsSampleEvery" : integer`\
    Number of MD steps between elastic observations (default: `100`). Born
    Hessians are substantially more expensive than ordinary force evaluations.
    Choose the interval at least as long as the short-time stress correlation,
    use production blocks much longer than the integrated stress
    autocorrelation time, and check convergence against trajectory length,
    block length, sampling interval, and system size. The NVT reference cell
    should first be equilibrated at the desired temperature and mean pressure.

### Options to measure properties <a name="options-to-measure-properties"></a>

#### Output pdb-movies <a name="output-pdb-movies"></a>

`"OutputPDBMovie" : boolean`

Whether to write simulation snapshots as PDB movies. Output is written to the
directory `movies`.

-   `"SampleMovieEvery" : integer`\
    Write a snapshot every `int` cycles. Default: `1`.

-   `"RestrictMoviePositionsToBox" : boolean`\
    Whether to wrap the written positions back into the simulation box. Default:
    `true`.

#### Histogram of the energy <a name="histogram-of-the-energy"></a>

`"ComputeEnergyHistogram" : boolean`

Whether to accumulate a histogram of the energy for the system. During
adsorption, for example, it tracks the total energy together with the Van der
Waals, Coulombic, and polarization contributions. Output is written to the
directory `energy_histogram`.

-   `"SampleEnergyHistogramEvery" : integer`\
    Sample the energy histogram every `int` cycles. Default: `1`.

-   `"WriteEnergyHistogramEvery" : integer`\
    Write the energy histogram every `int` cycles. Default: `5000`.

-   `"NumberOfBinsEnergyHistogram" : integer`\
    The number of bins in the histogram. Default: `128`.

-   `"LowerLimitEnergyHistogram" : floating-point-number`\
    The lower bound of the histogram. Default: `-5000`.

-   `"UpperLimitEnergyHistogram" : floating-point-number`\
    The upper bound of the histogram. Default: `1000`.

#### Histogram of the number of molecules <a name="histogram-of-the-number-of-molecules"></a>

`"ComputeNumberOfMoleculesHistogram" : boolean`

Whether to accumulate histograms of the number of molecules for the system. In
open ensembles the number of molecules fluctuates. Output is written to the
directory `number_of_molecules_histogram`.

-   `"SampleNumberOfMoleculesHistogramEvery" : integer`\
    Sample the histogram every `int` cycles. Default: `1`.

-   `"WriteNumberOfMoleculesHistogramEvery" : integer`\
    Write the histogram every `int` cycles. Default: `5000`.

-   `"LowerLimitNumberOfMoleculesHistogram" : integer`\
    The lower bound of the histograms. Default: `0`.

-   `"UpperLimitNumberOfMoleculesHistogram" : integer`\
    The upper bound of the histograms, exclusive: the bins are the molecule counts
    from the lower limit up to this value minus one. Default: `200`.

#### Radial Distribution Function (RDF) force-based <a name="radial-distribution-function-rdf-force-based"></a>

`"ComputeRDF" : boolean`

Whether to compute the force-based (Borgis) radial distribution function using
site gradients. Output is written to the directory `rdf`.

In molecular dynamics the integrator forces are reused. In Monte Carlo a full
site-gradient evaluation is performed when sampling (framework + intermolecular +
Ewald + intramolecular), so flexible molecules are handled correctly. This is
independent of the molecular-pressure gradient path, which omits intramolecular
forces for the atomic-to-molecular virial correction.

The function is the average of the force sum over the average number of pairs,
\f$g_{AB}(r) = \langle \beta V \sum \ldots / 8\pi \rangle / \langle P_{AB} \rangle\f$:
a sample without a pair of the two types adds to neither, and where the number
of molecules or the volume fluctuates a sample counts by its pairs. Under a
biased walk (CFCMC) every sample carries the weight of its configuration. The
force-based estimator includes direct polarization forces with full Ewald.
Monte Carlo recomputes the forces at sampling time. Molecular dynamics
reuses the current gradients. Use `"ComputeConventionalRDF"` with
external fields or polarization without full Ewald. Fixed bond lengths or
angles outside a rigid group also require the conventional estimator because
the force-based estimator lacks the individual constraint forces.
In Monte Carlo a molecule or a framework that no move displaces counts as
fixed: a pair then takes the force on its other partner, and a pair of two
fixed sites is left out (use the conventional estimator for these). Only
hybrid Monte Carlo displaces a flexible framework, and a rotation alone does
not displace a molecule.
A restart file with a force-based RDF written by an
older version cannot be continued.

-   `"SampleRDFEvery" : integer`\
    Sample the RDF every `int` cycles. Default: `10`.

-   `"WriteRDFEvery" : integer`\
    Write the RDF every `int` cycles. Default: `5000`.

-   `"NumberOfBinsRDF" : integer`\
    The number of bins in the RDF. Default: `128`.

-   `"UpperLimitRDF" : floating-point-number`\
    The upper distance limit of the RDF, in Ångström. Default: `15.0`.

#### Radial Distribution Function (RDF) conventional <a name="radial-distribution-function-rdf-conventional"></a>

`"ComputeConventionalRDF" : boolean`

Whether to compute the conventional (histogram-based) radial distribution
function. Output is written to the directory `conventional_rdf`. Under a
biased walk (CFCMC) every sample carries the weight of its configuration; a
configuration without integer molecules is no sample.

-   `"SampleConventionalRDFEvery" : integer`\
    Sample the RDF every `int` cycles. Default: `10`.

-   `"WriteConventionalRDFEvery" : integer`\
    Write the RDF every `int` cycles. Default: `5000`.

-   `"NumberOfBinsConventionalRDF" : integer`\
    The number of bins in the RDF. Default: `128`.

-   `"RangeConventionalRDF" : floating-point-number`\
    The upper distance limit of the RDF, in Ångström. Default: `15.0`.

#### Mean-Squared Displacement (MSD) order-N <a name="mean-squared-displacement-msd-order-n"></a>

`"ComputeMSD" : boolean`

Whether to compute the mean-squared displacement (MSD) using the order-N
algorithm, from which self-diffusion coefficients can be obtained. Output is
written to the directory `msd`. Besides the self-MSD per component, the
collective (Onsager) MSDs are written per component pair, normalized by the
total number of molecules \(N\) so that
\(\text{MSD}_{ij} = \langle \Delta \mathbf{R}_i \cdot \Delta \mathbf{R}_j \rangle / N\)
is symmetric in the components. Computing the MSD requires a fixed number of
molecules; do not combine it with insertion/deletion moves.

-   `"SampleMSDEvery" : integer`\
    Sample the MSD every `int` cycles. Default: `10`.

-   `"WriteMSDEvery" : integer`\
    Write the MSD every `int` cycles. Default: `5000`.

-   `"NumberOfBlockElementsMSD" : integer`\
    The number of elements per block in the order-N scheme. Default: `25`.

#### Radical waiting times (polymerization) <a name="radical-waiting-times"></a>

`"ComputeRadicalWaitingTimes" : boolean`

Whether to collect, in a `"Polymerization"` run, the waiting-time distribution
of the active groups (the living chain ends: the groups in an *active* state
of the reaction scheme, see [Polymerization](#polymerization)): for every
active group the time
\(\Delta t = t_\text{next reaction} - t_\text{last reaction}\) (the time since
it became active for the first reaction) is recorded at the moment it reacts,
in a log-spaced histogram from \(10^{-3}\) to \(10^{6}\) ps, separately per
reaction rule that closes the interval (a propagation: the adding radical; a
termination: both radicals). The samples are added by the polymerization
driver at the reaction, not on a sampling interval. When the property is
written, the *open* intervals, the ages of the still-active groups since
their last reaction, are added as a second histogram (once the reactions have
stopped at `"TargetConversion"` the ages are measured up to that step).
Output is written to the directory `radical_waiting_times`: per bin the lower
and upper edge, the counts of the closed intervals (one column per rule, then
the total) and of the open intervals, the probability densities per decade of
time and the cumulative distributions; the header gives the mean, geometric
mean and maximum of both (in the geometric mean a time below \(10^{-3}\) ps
counts as \(10^{-3}\) ps). The status report of the polymerization adds the
counts, mean, median and maximum of the closed intervals and the mean, median
and oldest age of the active groups with the number of groups older than ten
times the mean waiting time.

A single-exponential waiting-time distribution is a well-defined propagation
rate; a stretched tail, a second slow component, or a pile-up of old living
radicals that no longer react is the trapping signature (its onset in
conversion is read from the successive files). The property does not change
the chemistry: the reaction scan treats every radical as reactive, so a
buried radical that later meets a monomer still reacts, as in a post-cure.
Requires `"SimulationType" : "Polymerization"`.

-   `"WriteRadicalWaitingTimesEvery" : integer`\
    Write the histograms every `int` cycles (MD steps). Default: `5000`.

-   `"BinsPerDecadeRadicalWaitingTimes" : integer`\
    The number of histogram bins per decade of time. Default: `10`.

#### Chains per chain length (polymerization) <a name="polymer-chains"></a>

`"ComputePolymerChains" : boolean`

Whether to measure, in a `"Polymerization"` run, the size and shape of the
chains per chain length (the number of molecules of a chain), its topology
(linear, branched, cyclic), whether it is living, and the conversion at the
sample. A chain is measured only when its topology has been constant for the
force ramp (`"RelaxationSteps"`) plus `"LagStepsPolymerChains"` steps. Chains
spanning the periodic boundaries are skipped. Output is written to the
directory `polymer_chains`:

- `polymer_chains.s<i>.txt`: the averages per length and topology;
- `polymer_chains_resolved.s<i>.txt`: the averages per length, topology,
  state and conversion bin;
- `polymer_chains.s<i>.json`: the raw sums, which
  `raspalib.polymer_chains.combine` adds over independent runs, taking the
  errors from the scatter between them.

The status report gives the number of chain samples and lengths and the
number of skipped chains. Requires `"SimulationType" : "Polymerization"`.
See [Chains per chain length](properties.md#property-polymer-chains).

-   `"SamplingPolymerChains" : string`\
    `"Periodic"`: every chain every `"SamplePolymerChainsEvery"` MD steps.
    `"BeforeReaction"`: a chain just before a reaction changes it, and every
    chain once more at the end of the run. Default: `"Periodic"`.

-   `"SamplePolymerChainsEvery" : integer`\
    The sampling interval in MD steps (`"Periodic"`). Default: `1000`.

-   `"WritePolymerChainsEvery" : integer`\
    Write the output every `int` cycles (MD steps). Default: `5000`.

-   `"LagStepsPolymerChains" : integer`\
    The MD steps after the force ramp before a changed chain is measured
    again. Default: `0`.

-   `"ConversionBinsPolymerChains" : integer`\
    The number of equal conversion bins over [0, 1]. Default: `10`.

-   `"MinimumLengthPolymerChains" : integer`\
    Shorter chains (in molecules) are not sampled. Default: `2`.

-   `"MassWeightedPolymerChains" : boolean`\
    Use mass weights instead of uniform bead weights for the gyration
    tensor. Default: `false`.

#### Velocity Auto-Correlation Function (VACF) <a name="velocity-auto-correlation-function-vacf"></a>

`"ComputeVACF" : boolean`

Whether to compute the velocity auto-correlation function (VACF) using
multiple staggered buffers, from which self-diffusion coefficients can be
obtained via the Green-Kubo relation. Output is written to the directory
`vacf`. Besides the self-VACF per component, the collective (Onsager) VACFs
are written per component pair, normalized by the total number of molecules
\(N\) so that
\(\text{VACF}_{ij} = \langle \mathbf{V}_i(t) \cdot \mathbf{V}_j(0) \rangle / N\)
is symmetric in the components. Computing the VACF requires a fixed number of
molecules; do not combine it with insertion/deletion moves.

-   `"SampleVACFEvery" : integer`\
    Sample the VACF every `int` cycles. Default: `10`.

-   `"WriteVACFEvery" : integer`\
    Write the VACF every `int` cycles. Default: `5000`.

-   `"NumberOfBuffersVACF" : integer`\
    The number of staggered buffers (time origins in use at any moment).
    Default: `20`.

-   `"BufferLengthVACF" : integer`\
    The length of each buffer, i.e. the number of correlation times.
    Default: `1000`.

#### Density grids <a name="density-grids"></a>

`"ComputeDensityGrid" : boolean`

Whether to compute three-dimensional density grids. Output is written to the
directory `density_grids`. Under a biased walk (CFCMC) every sample carries the
weight of its configuration, so the number density integrates to the
reweighted loading.

-   `"SampleDensityGridEvery" : integer`\
    Sample the density grids every `int` cycles. Default: `10`.

-   `"WriteDensityGridEvery" : integer`\
    Write the density grids every `int` cycles. Default: `5000`.

-   `"DensityGridSize" : [integer, integer, integer]`\
    The number of voxels along each axis. Default: `[128, 128, 128]`.

-   `"DensityGridNormalization" : string`\
    How the grid values are normalized: `"Max"` (default, scaled to the maximum)
    or `"NumberDensity"`.

-   `"DensityGridBinning" : string`\
    The strategy used to accumulate the density grids:

    -   `"Standard"`\
        Conventional histogram binning: each particle contributes fully to the
        voxel it resides in. Default: `"Standard"`.

    -   `"Equitable"`\
        Each particle contributes fractionally to neighboring voxels based on its
        position. This produces smoother grids and reduces discretization
        artifacts, especially for fine grids.

-   `"DensityGridPseudoAtomsList" : [string, string, ...]`\
    Restricts the density grid to a subset of pseudo-atoms of a component. When
    given, a separate grid is produced for each listed pseudo-atom type instead
    of a single combined grid. When omitted, all pseudo-atoms of the component
    are accumulated into one grid. This is useful for resolving atom-specific
    adsorption within a molecule, for example separating the carbon and oxygen
    sites of CO<sub>2</sub>.

----------------------------------------------------------------------------------

## Force field options <a name="force-field-options"></a>

The following keywords control the force field. `"MixingRule"`,
`"TruncationMethod"`, `"TailCorrections"`, their per-pair overrides
(`"TailCorrectionPairs"`, `"NoTailCorrectionPairs"`, `"ShiftedPotentialPairs"`,
`"TruncatedPotentialPairs"`), the cutoffs (`"CutOff"`,
`"CutOffVDW"`, `"CutOffFrameworkVDW"`, `"CutOffMoleculeVDW"`, `"CutOffCoulomb"`),
`"PseudoAtoms"`, `"SelfInteractions"`, and `"BinaryInteractions"` are read from
the force field file (`force_field.json`); the cutoffs cannot be overridden per
system. `"ChargeMethod"` is set per system.

-   `"MixingRule" : string`
    -   `"Lorentz-Berthelot"`
        The geometric mean for the strength parameter and the arithmetic mean for
        the size parameter. For Lennard-Jones:
        \begin{equation}
        \varepsilon_{ij}=\sqrt{\varepsilon_i \varepsilon_j}
        \end{equation}
        \begin{equation}
        \sigma_{ij}=\frac{\sigma_i+\sigma_j}{2}
        \end{equation}

    -   `"Jorgensen"`
        The geometric mean for both parameters. For Lennard-Jones:
        \begin{equation}
        \varepsilon_{ij}=\sqrt{\varepsilon_i \varepsilon_j}
        \end{equation}
        \begin{equation}
        \sigma_{ij}=\sqrt{\sigma_i \sigma_j}
        \end{equation}

    -   `"SixthPower"` (or `"Waldman-Hagler"`)
        The sixth-power mean of the size parameter, with the strength parameter
        scaled to keep the dispersion coefficient:
        \begin{equation}
        \sigma_{ij}=\left(\frac{\sigma_i^6+\sigma_j^6}{2}\right)^{1/6}
        \end{equation}
        \begin{equation}
        \varepsilon_{ij}=2\sqrt{\varepsilon_i \varepsilon_j}\,\frac{\sigma_i^3\sigma_j^3}{\sigma_i^6+\sigma_j^6}
        \end{equation}

    The rule applies when both pseudo-atoms use the same potential with a
    strength and a size parameter: Lennard-Jones and its shifted, shifted-force
    and switched forms, Weeks-Chandler-Andersen, MM3, CFF epsilon-sigma and
    Feynman-Hibbs. For Feynman-Hibbs the reduced mass of the cross pair is
    $2\mu_{ii}\mu_{jj}/(\mu_{ii}+\mu_{jj})$. Any other pair, such as two
    different potentials or Buckingham, Morse or Mie, has no interaction unless
    `"BinaryInteractions"` gives one.

-   `"TruncationMethod" : string`
    -   `"truncated"`
        Truncates the potential at the cutoff.
    -   `"shifted"`
        Truncates the potential at the cutoff and shifts it so that the potential
        energy is zero at the cutoff radius.
    -   `"switched"`
        Multiplies the Lennard-Jones potential by the quintic switching function
        of OpenMM and GROMACS between `"SwitchingDistance"` $r_s$ and the cutoff
        $r_c$: $S(x) = 1 - 10x^3 + 15x^4 - 6x^5$ with $x = (r - r_s)/(r_c - r_s)$.
        Energy and force go smoothly to zero at the cutoff.
    -   `"force-switched"`
        The CHARMM force switch (`vfswitch`): the force is switched smoothly to
        zero between $r_s$ and $r_c$, and the potential is the integral of the
        switched force (shifted so that it is zero at the cutoff). Both
        switched forms apply to the Lennard-Jones interactions (including the
        1-4 table); the tail corrections, when enabled, use the switched forms.

-   `"SwitchingDistance" : floating-point-number`\
    Where the switching of `"switched"` and `"force-switched"` starts, in Å.
    Default: 2 Å below the Van der Waals cutoff. With an automatic cutoff
    (`"auto"`, half the box) a given distance has to be below the cutoff that
    follows from the box; a volume change to a box too small for it is
    rejected.

-   `"TailCorrections" : boolean`\
    Whether to apply analytic tail corrections for the truncated Van der Waals
    potential.

-   `"TailCorrectionPairs" : [[string, string], ...]`\
    `"NoTailCorrectionPairs" : [[string, string], ...]`\
    Pairs of pseudo-atoms for which the tail corrections are switched on or
    off, overriding `"TailCorrections"` for those pairs only. A pair listed in
    both is switched off.

-   `"ShiftedPotentialPairs" : [[string, string], ...]`\
    `"TruncatedPotentialPairs" : [[string, string], ...]`\
    Pairs of pseudo-atoms whose Van der Waals potential is shifted to zero at
    the cutoff, or truncated without a shift, overriding `"TruncationMethod"`
    `"truncated"` or `"shifted"` for those pairs only. A pair listed in both is
    truncated. With `"switched"` or `"force-switched"` the Lennard-Jones pairs
    are not shifted, since the switched forms are already zero at the cutoff.

    The force-field section of the output lists the shift and the tail-correction
    setting of every pair. For example, a truncated force field without tail
    corrections except for the water oxygens:

        "TruncationMethod" : "truncated",
        "TailCorrections" : false,
        "TailCorrectionPairs" : [["Ow", "Ow"]]

-   `"CutOffVDW" : floating-point-number`\
    The cutoff of the Van der Waals potential (both framework-molecule and
    molecule-molecule interactions). Interactions beyond this distance are
    omitted from the energy and force evaluation.

-   `"CutOffCoulomb" : floating-point-number`\
    The cutoff of the charge-charge potential, which is truncated at the cutoff.
    Tail corrections are not applied; the long-range part is instead recovered
    with the Ewald summation (`"ChargeMethod" : "Ewald"`). Together with the
    Ewald precision, this cutoff also determines the number of wave vectors and
    the Ewald parameter α. For large unit cells a Coulomb cutoff of about half
    the shortest box length avoids an excessive number of wave vectors. For
    non-Ewald calculations the cutoff should be as large as possible (greater
    than about 30 Å).

-   `"EwaldPrecision" : floating-point-number or string`\
    The relative precision of the Ewald summation, from which the Ewald
    parameter α and the wave vectors of the reciprocal sum are derived: a number,
    or `"High"` (`1e-8`), `"Medium"` (`1e-6`) or `"Low"` (`1e-4`). Default:
    `1e-6`. For precision $\epsilon$ and Coulomb cutoff $r_c$, the charge
    estimates are

    $$t = \sqrt{|\ln(\epsilon\, r_c)|},\qquad
      \alpha = \frac{\sqrt{|\ln(\epsilon\, r_c\, t)|}}{r_c},\qquad
      t_1 = \sqrt{-\ln\left(\epsilon\, r_c\, (2 t \alpha)^2\right)},\qquad
      k_\mathrm{max} = 2 \alpha\, t_1 .$$

    For permanent bond dipoles or polarization with `UseEwaldGuestPolarization`,
    automatic Ewald selection increases $x=\alpha r_c$ and $y=t_1$ from
    the charge estimates as needed to satisfy both dipole force criteria

    $$\mathrm{erfc}(x)+\frac{2x e^{-x^2}}{\sqrt{\pi}}
      \left[1+\frac{2}{3}x^2(1+x^2)\right]\le\epsilon,\qquad
      (1+y^2)e^{-y^2}\le\epsilon.$$

    The first criterion controls the third radial derivative at the cutoff
    relative to $6/r_c^4$. The second controls the fraction of the continuum
    reciprocal force envelope $k^3 e^{-k^2/(4\alpha^2)}$ beyond the updated
    $k_\mathrm{max}=2\alpha y$. These estimates guide truncation. Actual
    force errors depend on the configuration. Explicit `EwaldParameters`
    take precedence. Charge-only direct polarization with a real-space-only
    guest field retains its original splitting parameter because the field
    itself depends on that choice.

    The reciprocal sum runs over every wave vector inside the sphere
    $|\mathbf{k}| < k_\mathrm{max}$, for any shape of the cell. A wave vector
    $\mathbf{k} = 2\pi (h_1 \mathbf{b}_1 + h_2 \mathbf{b}_2 + h_3 \mathbf{b}_3)$ has
    $h_i = \mathbf{k}\cdot\mathbf{a}_i / 2\pi$, so the indices that are visited
    run up to $|h_i| \le \lfloor |\mathbf{a}_i|\, \alpha\, t_1 / \pi \rfloor$ with
    $|\mathbf{a}_i|$ the length of lattice vector $i$ (not the perpendicular
    width of the cell, which is smaller in a monoclinic, triclinic or hexagonal
    cell and would leave out wave vectors inside the sphere). These index ranges
    are the "Ewald k-vectors" printed in the output; the truncation error of the
    reciprocal sum is then the same fraction of the energy in a cubic, an
    elongated and a skewed cell. The parameters are derived again whenever the
    box or an automatic Coulomb cutoff changes (volume moves).

-   `"EwaldParameters" : [floating-point-number, integer, integer, integer]`\
    Sets the Ewald parameter α and the largest wave-vector index along each
    reciprocal axis explicitly, instead of deriving them from
    `"EwaldPrecision"`. The reciprocal sum then runs over all index triplets in
    that range, without the cut at $k_\mathrm{max}$, and the values are kept when
    the box changes.

-   `"CutOff" : floating-point-number`\
    A convenience key that sets both `"CutOffVDW"` cutoffs (framework-molecule
    and molecule-molecule) at once.

-   `"OmitEwaldFourier" : boolean`\
    Skips the Fourier (reciprocal-space) part of the Ewald summation. Intended
    for testing only.

-   `"ComputePolarization" : boolean`\
    Enable [classical polarization](potentials/polarization.md). In the
    default direct model, each guest site responds once to the enabled
    permanent charges and bond dipoles. The energy is
    $-\tfrac12\sum_i\alpha_i|\mathbf E_i^{\mathrm{perm}}|^2$.

    Direct polarization requires the electric field at the guest sites.
    RASPA therefore skips the framework energy interpolation grids
    requested with `"UseInterpolationGrids"`. Set the `polarizability` of
    each responding pseudo-atom in the force field. Neutral sites can
    also respond to the field. Permanent
    bond dipoles are optional. Molecular dynamics with polarization
    requires full Ewald electrostatics.

-   `"PolarizationModel" : string`\
    Choose `"Direct"` (default) or `"Mutual"`. Mutual polarization requires
    `ComputePolarization`, full Ewald, intermolecular interactions and the
    full guest field. It sets `OmitInterPolarization` to `false` and
    `UseEwaldGuestPolarization` to `true` when omitted. Use `EnergyEvaluation`
    for single configurations or `MonteCarlo` for
    [delayed acceptance](potentials/polarization.md#monte-carlo).
    For fixed-composition dynamics use CPU
    `MolecularDynamics` or resident `MolecularDynamicsSpatialDecomposition`
    with Metal, OpenCL or CUDA and zero MC initialization cycles.
    See [mutual polarization](potentials/polarization.md#mutual-polarization).

-   `"PolarizationDamping" : string`\
    Mutual only. The default `"Thole"` screens induced–induced interactions.
    `"TholeFull"` also screens the permanent charge and bond-dipole fields
    driving the induced moments. Both require a positive dimensionless
    `TholeDamping` in `force_field.json`. `"None"` disables both corrections. See
    [parameter compatibility](potentials/polarization.md#mutual-polarization)
    before choosing a damping parameter.

-   `"PolarizationSolver" : string`\
    Mutual only. `"PCG"` selects preconditioned conjugate gradients and
    is the only supported solver.

-   `"PolarizationTolerance" : real`\
    Mutual only. Relative preconditioned residual tolerance in (0, 1),
    default `1e-8`. Start with `1e-6` for single-precision resident GPU
    solves. The reported recursive residual can underestimate the true
    residual at tighter tolerances.

-   `"PolarizationMaximumIterations" : integer`\
    Mutual only. Positive limit on PCG iterations per solve, default
    `100`. The simulation stops if convergence fails.

-   `"OmitInterPolarization" : boolean`\
    For direct polarization the default is `true`, which uses only
    the framework field, including its reciprocal contribution for Ewald.
    Set this option to `false` to include the real-space field from other
    guest molecules.

-   `"UseEwaldGuestPolarization" : boolean`\
    For direct polarization the default is `false`. Set to `true` to
    include both real and reciprocal fields from permanent guest charges
    and bond dipoles. The field excludes sources on the same molecule
    in the home cell and retains their periodic images. In the direct
    model, induced moments do not act as sources. This option enables guest polarization by
    default and conflicts with an explicit `"OmitInterPolarization": true`.
    It requires full Ewald electrostatics and intermolecular interactions.
    Spatially decomposed dynamics supports this option for fully coupled
    guests in a box and for GPU dynamics with a framework. Mobile frameworks
    can mix fixed sites, rigid groups and flexible sites in both fixed
    and variable cells with resident integration.

    For a periodic box of polarizable molecules with atomic charges,
    these system options include the full guest field.

    ```json
    {
      "ChargeMethod": "Ewald",
      "ComputePolarization": true,
      "UseEwaldGuestPolarization": true
    }
    ```

-   `"ChargeMethod" : string`\
    Sets the method used for the electrostatics:

    -   `"None"`
        Skips the entire charge calculation. Use only when none of the species
        carry a charge.

    -   `"Ewald"`
        Uses the Ewald summation for the charge calculation.

-   `"PseudoAtoms" : list` <br>
    A list of pseudo-atoms, each with
    - `"name" : string`
    - `"framework" : boolean`
    - `"print_to_output" : boolean`
    - `"element" : string`
    - `"print_as" : string`
    - `"mass" : floating-point-number`
    - `"charge" : floating-point-number`
    - `"source" : string`

-   `"SelfInteractions" : list` <br>
    A list of self-interactions, each with
    - `"name" : string`
    - `"type" : string`
    - `"parameters" : [floating-point-number]`
    - `"parameters14" : [floating-point-number]` (optional)
    - `"source" : string`

-   `"BinaryInteractions" : []` <br>
    A list of binary interactions, each with
    - `"names" : [string, string]`
    - `"type" : string`
    - `"parameters" : [floating-point-number]`
    - `"parameters14" : [floating-point-number]` (optional)
    - `"source" : string`

    `"parameters14"` gives separate Lennard-Jones parameters for the
    intramolecular 1-4 pairs, as in the CHARMM force fields. When any
    interaction defines them, a second table is built (mixed with the same
    mixing rule from the self 1-4 parameters, falling back to the regular
    parameters of a pseudo-atom without them) and used for the scaled 1-4 pairs
    of every component, multiplied by `"Intra14VanDerWaalsScalingValue"`. A
    binary interaction without `"parameters14"` is also the 1-4 pair of its two
    pseudo-atoms, unless that pair was mixed from explicit 1-4 parameters of
    one of them, which are then kept, also when the binary interaction is of
    another type or `"none"`. A pair with a pseudo-atom without a self
    interaction is not mixed: its binary interaction is always the 1-4 pair.
    `"type" : "none"` with both `"parameters" : []` and `"parameters14" : []`
    switches off the pair and its 1-4 pair.

-   `"CMAPs" : list` <br>
    Correction maps for pairs of consecutive dihedral angles (the CMAP terms of
    CHARMM and ff19SB), each with
    - `"Name" : string`
    - `"Resolution" : integer`, the number of grid points per angle $n$
    - `"Energies" : [floating-point-number]`, $n \times n$ values in K, in the
      AMBER/CHARMM order: the first angle $\phi$ is the slow index, the second
      $\psi$ the fast one, both starting at $-180^\circ$ with a spacing of
      $360^\circ/n$

    The map is interpolated with a periodic bicubic spline (as in OpenMM and
    CHARMM): the first derivatives at the nodes come from periodic cubic
    splines along each angle, the cross derivative from a spline through
    $\partial E/\partial\phi$ along $\psi$. The maps are referenced by name
    from the `"CMAPTorsions"` of the component files; a component may also
    define its own maps under `"CMAPs"`.

### Configurational-bias and recoil-growth options <a name="cbmc-options"></a>

The following keywords, read from the force field file (`force_field.json`),
control how molecules are grown in the CBMC-based moves (insertion, deletion,
reinsertion, partial reinsertion, reptation, identity change, Gibbs and CFCMC
swaps, Widom insertion). A molecule is grown along a deterministic *growth
plan* over its fragment graph: the first bead is placed with the
multiple-first-bead scheme, flexible beads are attached one branch point at a
time with an exact bond/bend sampler and a Rosenbluth-selected torsion spin,
rigid bodies (`"RigidBodies"` in the molecule file) are hinged as one unit,
and rings are closed as one cluster with an internal Monte-Carlo. All options
affect sampling efficiency only; every value yields the same Boltzmann
distribution.

The torsion-spin selection of a flexible attach step is *guided*: the trial
spins are weighted not only by the bonded and short-range intramolecular terms
that are known at that step, but also by a tabulated *lookahead* factor
`g(φ)`, the Boltzmann average over the ideal-chain conformations of the beads
of the next two bonds of the interactions that couple those future beads to
the already placed ones (the 1-5 van der Waals and Coulomb pairs across the
junction). This steers the spin away from torsion states that the bare torsion
potential favours but that a bead placed two steps later cannot accommodate
(e.g. the cis state of an alkyl-ester C-C-O-C(=O) dihedral, whose carbonyl
oxygen would then clash with the chain). The guide is divided out of the
Rosenbluth weight of the selected spin, so the sampled distribution is exact
for any `g`; only the variance of the growth weights (and hence the acceptance
of the CBMC moves and the quality of `"CreateNumberOfMolecules"` growths)
improves. The tables are built once per distinct junction environment and
temperature at start-up (typically a few seconds for a molecule with tens of
beads) and require no input. The guide is local: it does not know about
interactions between distant parts of the same molecule, so the acceptance of
regrowing a molecule that is collapsed on itself (a long chain in vacuum) is
not improved by it.

-   `"NumberOfFirstBeadPositions" : integer`\
    Number of trial positions of the first bead, drawn uniformly in the box
    (default: 10).

-   `"NumberOfTrialDirections" : integer`\
    Number of trial directions `k` per growth step of the configurational-bias
    scheme; the Rosenbluth weight of a step is the sum of their Boltzmann
    factors divided by `k` (default: 10).

-   `"NumberOfTorsionTrialDirections" : integer`\
    Number of trial spins about the junction bond among which the torsion
    orientation of a step is Rosenbluth-selected, per trial direction
    (default: 100). Every trial direction of a step costs this many bonded
    energy evaluations; 10 to 20 is usually sufficient for a single torsion.

-   `"NumberOfTrialMovesPerOpenBead" : integer`\
    Number of internal Metropolis moves per placed bead used to relax the
    orientation of a hinged rigid body and the conformation of a ring cluster
    (default: 150). These moves carry no Rosenbluth weight.

-   `"CBMCRingCrankshaftProbability" : floating-point-number`\
    Probability, per internal move of a ring cluster, of attempting a large-angle
    crankshaft rotation of one ring atom about its two neighbours (the move that
    hops between ring conformers, e.g. chair and twist-boat) instead of a local
    displacement (default: 0.2).

-   `"CBMCRingTiltProbability" : floating-point-number`\
    Probability, per internal move of a ring cluster with a junction, of tilting
    the whole ring about its anchor instead of moving a single unit
    (default: 0.25).

-   `"UseDualCutOff" : boolean`\
    Grow and retrace with a short inner cut-off (`"DualCutOff"`) for all
    framework-molecule, molecule-molecule, and Coulomb interactions, and correct
    the Rosenbluth weights and energies of the grown and retraced configurations
    to the full cut-offs afterwards (Vlugt et al.). The acceptance rule is exact;
    the gain is that every trial direction is evaluated with the cheap short
    cut-off and only the selected configuration with the full one
    (default: `false`).

-   `"DualCutOff" : floating-point-number`\
    The inner cut-off of the dual cut-off scheme, in Å. Must be smaller than
    every full cut-off (default: 6.0).

-   `"UseRecoilGrowth" : boolean`\
    Grow and retrace the chain beyond the first bead with recoil growth
    (Consta, Vlugt, Wichers Hoeth, Smit, and Frenkel, *Mol. Phys.* **97**, 1243
    (1999)) instead of configurational bias (default: `false`). At every step
    `k` trial directions are generated; a direction is *open* with probability
    `min(1, exp(-β(u - u_ref)))`, with `u_ref` a fixed per-step reference energy:
    the maximum intramolecular strain of that step over 50 equilibrated
    ideal-gas conformations of the molecule, grown once at setup with a fixed
    seed (so a molecule with intrinsic non-bonded strain is not penalised, and
    the reference is a constant of the run). A direction is *available* when a
    *feeler* of `l - 1` further steps can be grown from it. The growth backtracks
    (recoils) over at most `l` steps when it dead-ends. Recoil growth is more
    efficient than configurational bias for long chains in dense or strongly
    confining environments, where a configurational-bias grow commits to a
    direction that has no future. It applies to every CBMC-based move. The
    component statistics report, per component, how many recoil grows
    completed, dead-ended (recoiled all the way back; more directions or a
    longer recoil helps), or were discarded (dead-ended past a committed
    direction; a longer recoil helps), and the mean fraction `m_i/k` of
    available directions per step (close to 1: an open environment, close to
    `1/k`: the weight is dominated by single available directions). Two
    caveats:
    - The recoil-growth weight is a valid factor of a Metropolis acceptance
      ratio but it is not the Rosenbluth weight whose average is the Widom
      estimator of the excess chemical potential; Widom insertion therefore
      always uses configurational bias, whatever this option is.
    - The retrace divides by the openness probability of the existing
      configuration; in crowded, repulsive environments this gives the weight a
      larger variance than configurational bias.

-   `"RecoilGrowthNumberOfTrialDirections" : integer`\
    The number of trial directions `k` per step of recoil growth (default: 5).

-   `"RecoilGrowthMaximumRecoilLength" : integer`\
    The recoil length `l` (default: 2). The feelers are exhaustive searches, so
    the cost per step scales as `k^l`; `l = 2` is usually sufficient and a
    warning is printed for `l ≥ 3`.

----------------------------------------------------------------------------------

## Component options <a name="component-options"></a>

### Component properties <a name="component-properties"></a>

-   `"Name" : string`\
    The name of the component; it is used in output filenames and must be
    unique among the components. When `"FileName"` is not given, it is also the
    base name of the definition file `Name.json` (looked up in the working
    directory or `RASPA_DIR`). The name may not contain directory separators;
    use `"FileName"` to load from a path.

-   `"FileName" : string`\
    Loads the component definition from this file path (the `.json` extension
    may be omitted). The component name is derived from the file stem, unless
    `"Name"` overrides it — useful when two components share one definition
    file.

-   `"MoleculeDefinition" : string`\
    The directory of molecule definitions to look in when the definition file
    is not in the working directory: first `string/Name.json` relative to the
    working directory, then the installed definitions in
    `${RASPA_DIR}/share/raspa3/molecules/string/Name.json` (for example
    `"example_definitions"`). The run stops with the paths it tried when the
    file is found in none of them.

    Rigid and flexible molecule definitions may include permanent bond dipoles.
    For example, the following molecule has two uncharged sites and one dipole of
    1.85 Debye pointing from atom 0 to atom 1.

    ```json
    {
      "PseudoAtoms": [
        ["C", [0.0, 0.0, 0.0], 0.0],
        ["C", [1.5, 0.0, 0.0], 0.0]
      ],
      "BondDipoles": [[0, 1, 1.85]]
    }
    ```

    Each entry gives two zero-based atom indices and a signed magnitude in
    Debye. The dipole sits at the midpoint and points along the bond from
    the first atom to the second for a positive value. A negative value
    reverses it. JSON and Python both require a finite moment whose square
    is representable in internal units. As the bond stretches or rotates,
    the midpoint and direction follow the endpoints and the magnitude stays
    fixed. The endpoints must be distinct and the bond length must be
    nonzero after molecule growth.
    The atom types must exist in the force field. Dipoles can coexist with
    atomic charges. All direct intramolecular charge–dipole and dipole–dipole
    pairs are excluded. Their periodic images remain in the Ewald sum.

    The [bond dipole examples](../../examples/advanced/9_bond_dipoles/README.md)
    include adsorption, NVE dynamics, guest polarization and phonon dispersion.

    In Python, `Component.bond_dipoles` and `Framework.bond_dipoles` return
    the definitions as `(A, B, Debye)` tuples. Use molecule indices for guests
    and symmetry-expanded unit-cell indices for frameworks. For example,
    given a component `guest` and a framework `host`, prepare copies before
    constructing a system.

    ```python
    guest = guest.with_bond_dipoles([(0, 1, 1.25), (1, 2, -0.4)])
    host = host.with_bond_dipoles([(0, 1, 0.25)])
    ```

    Passing `[]` removes the definitions from the copy. Existing systems
    keep their original definitions and cached Ewald sums. Check
    `system.has_bond_dipoles` and inspect `system.guest_bond_dipole_sites`
    or `system.framework_bond_dipole_sites` for current snapshots. Each
    tuple contains the two indices within the guest or framework atom
    array, midpoint in Å, unscaled moment vector in Debye and Coulomb
    scaling factor. Multiply the vector by the factor for the coupled
    moment. The framework snapshot includes fixed and mobile sites across
    the supercell. Set `force_field.use_ewald_guest_polarization` before
    constructing a system to include the reciprocal guest field in direct polarization.

    Use full Ewald electrostatics. Both guests and frameworks can carry
    dipoles. Energy evaluation, molecular dynamics and Monte Carlo include
    dipole interactions in the real-space and Fourier Coulomb totals.
    Both `MonteCarloTransitionMatrix` and `ParallelTMMC` support bond
    dipoles. For WHAM, use `"SimulationType": "ReweightedHistogram"`.
    ParallelTMMC and WHAM support conventional, CBMC, CFCMC and CB/CFCMC
    swaps for one adsorbate in a box or a rigid, flexible or mixed framework,
    including polarization. The guest, the framework or both may carry dipoles.
    For mobile frameworks, use a single system template with permanent
    bond dipoles or Ewald polarization and set
    `HybridMCProbability` above zero to sample the host. Accepted replica
    exchanges move the mobile atoms and rigid groups with their guests.
    Fixed atoms stay in place. Replica exchange requires matching dipole
    definitions and physical λ grids. For dynamics, the endpoint forces include both translation
    of the midpoint and rotation of the bond.

    With `"SimulationType": "Minimization"`, the analytical Hessian includes
    bond dipoles for flexible atoms, rigid translations and rotations, and
    cell strain. A rigid framework's dipole directions follow its strained
    bonds while their magnitudes stay fixed. In a mixed framework, a
    dipole can span two groups or cross a periodic face. The derivatives
    include the motion of both endpoints and the cell translation of the
    periodic image. Charges and dipoles share one reciprocal Ewald sum. Use `"ComputeNormalModes": true` for modes at Γ
    or `"ComputeElasticConstants": true` for the elastic tensor.
    `"ComputePhononDispersion": true` and `"ComputePhononDensityOfStates": true`
    include bond dipoles at finite wavevectors. Dipoles on a fixed framework
    affect guest vibrations without adding framework modes. For a mobile
    bond crossing a cell face, the two endpoints carry distinct Bloch phases.

    To offload the dense reciprocal matrix products in the Hessian and
    phonon calculations, set the environment variable
    `RASPA_RECIPROCAL_DEVICE` to `Metal`, `OpenCL` or `CUDA`. The default
    is `CPU`. The selected backend must be available. The device accumulates
    batches of 256 reciprocal vectors using two floats per real component.
    The CPU computes the phase derivatives, real-space terms and on-site
    corrections. This setting is independent of the MD `PairDevice`.

    Supported Monte Carlo moves include translations, rotations, conventional
    and CBMC swaps, whole and partial reinsertion, bead displacements and
    flips, pivots, crankshaft, concerted rotation, reptation, double bridging,
    intramolecular double rebridging, hybrid Monte Carlo, Widom sampling
    and volume changes. CBMC includes the dipole energy
    after growth in the same acceptance or sampling correction as the Fourier
    energy.

    In CFCMC, each fractional molecule’s bond moments follow the same Coulomb
    scaling as its charges, even if all its atomic charges are zero. The
    moment is zero through λ = 0.5, half its specified value at λ = 0.75
    and fully coupled at λ = 1. Dipolar interactions use no additional
    soft-core shift. RASPA includes the dipole contributions to $dU/d\lambda$
    for each coupling group, including the Ewald self and exclusion terms.

    CFCMC and CB/CFCMC support single, pair and group swaps, Widom sampling,
    Gibbs and reaction moves. Fractional reinsertion and identity exchange
    are also supported. For example, set `"CFCMC_CBMC_SwapProbability": 1.0`
    and `"ThermodynamicIntegration": true` on a component to sample its
    grand-canonical λ derivative. Fixed-λ and parallel thermodynamic
    integration also support dipoles, including exchanges between replicas.

    With `"ComputePolarization": true`, permanent charges and bond dipoles
    contribute to the same field. In a box without a framework, set
    `"OmitInterPolarization": false` to include guest sources. Direct
    polarization supports energy evaluation, molecular dynamics, molecular
    pressure, minimization, static elastic constants and phonons for a box
    or a rigid, flexible or mixed framework. Spatially decomposed dynamics
    supports fully coupled guests in a periodic box and, on GPUs, with a
    framework. Mobile framework sites require resident integration.
    The guest field can be omitted, limited to real space or evaluated
    with full Ewald.

    Polarized Monte Carlo supports boxes and rigid, flexible or mixed
    frameworks. Guest and framework bond dipoles are optional. Hybrid MC
    propagates mobile host atoms and rigid groups with the direct integrator.
    Guest moves reuse the current host structure factor until the framework
    changes. Polarized Monte Carlo supports
    translations, rotations, conventional and CBMC swaps, whole and partial
    CBMC reinsertion, reptation, Widom sampling and volume changes. It also
    supports bead displacements and flips, crankshaft, pivot, CBMC pivot,
    concerted rotation, double bridging, intramolecular double rebridging
    and hybrid Monte Carlo. Identity moves include
    semi-grand changes, canonical pair switches and Gibbs identity changes.
    Multiple-try CBMC supports insertion, deletion, reinsertion and Gibbs
    transfers. Polarization enters every complete trial weight, including
    reverse trials. Only the accepted candidate updates the stored field.
    Fractional moves include single, pair and group CFCMC and CB/CFCMC
    swaps, fractional Widom sampling, fractional CBMC reinsertion and
    fractional identity exchange. Both serial and parallel thermodynamic
    integration are supported. The polarization field includes all
    framework sources in real and reciprocal space. Guest sources contribute in
    real space when intermolecular polarization is enabled. Set
    `"UseEwaldGuestPolarization": true` to also use their reciprocal field.
    Gibbs transfers and reactions support CBMC, CFCMC and CB/CFCMC,
    including both serial and conventional fractional moves. Each box
    combines the field changes of all molecules in a trial before
    evaluating the polarization energy. Only accepted moves update
    the stored fields.

    Ordinary temperature exchanges and solute tempering (REST2) support
    permanent bond dipoles and polarization. In `ParallelTempering`,
    use `SoluteTemperingComponent` and `SoluteTemperingTemperatures`
    to select the solute and its effective temperatures. Each replica scales
    solute charges and permanent bond moments by $\sqrt{T/T_\mathrm{eff}}$.
    Polarizabilities stay fixed. The exchange energy includes the change
    in the electric field at every polarizable guest site, including solvent sites.
    REST2 requires a bulk system or a fixed framework.

    Single-molecule and collective SmartMC moves support bond dipoles
    and polarization. Both dcTST drivers support bond dipoles on molecules
    and rigid frameworks. MBX remains incompatible with bond dipoles.

    See the [benchmark and validation guide](bond_dipole_benchmarks.md)
    for charge-only controls, memory measurements, restart checks and GPU timings.

-   `"Type" : string`\
    The component type: `"Adsorbate"` (default) or `"Cation"`.

-   `"MolFraction" : floating-point-number`\
    The mole fraction of this component in the mixture. Values may be given
    relative to the other components, as the fractions are normalized afterwards.
    Per-component partial pressures follow from the total pressure and the mole
    fractions.

-   `"ChemicalPotential" : floating-point-number or list (one per system)`\
    The imposed chemical potential $\mu_i$ of the component, in internal
    energy units with the thermal wavelength absorbed. It sets the fugacity
    $f_i = kT\exp(\mu_i/kT)$. The reservoir is the ideal-gas mixture of
    these fugacities: the pressure becomes $\sum_i f_i$, the mole fractions
    $f_i/\sum_j f_j$ and the fugacity coefficients 1, so
    `"MolFraction"` and `"FugacityCoefficient"` are overridden. Once one
    component of a system has a chemical potential, every swappable component
    needs one, and the system must not set `"ExternalPressure"` or
    `"ExternalPressures"`. It cannot be combined with
    `"HyperParallelTempering"`, `"ReweightedHistogram"` or `"ParallelTMMC"`.

-   `"FugacityCoefficient" : floating-point-number`\
    The fugacity coefficient of the component. When set to 0 (or omitted), the
    fugacity coefficient is computed automatically from the Peng-Robinson
    equation of state; this requires the critical pressure, critical temperature,
    and acentric factor to be present in the molecule file.

-   `"IdealGasRosenbluthWeight" : floating-point-number`\
    The ideal-gas Rosenbluth weight, i.e. the `CBMC` growth factor of a single
    chain in an empty box. It depends only on temperature and therefore needs to
    be computed once. Supplying it in advance is convenient for adsorption,
    because the applied pressure then needs no correction afterwards (the
    Rosenbluth weight shifts the chemical-potential reference, and the chemical
    potential follows directly from the fugacity). For equimolar mixtures this is
    essential.

    The key is optional. A rigid molecule and a single atom have one
    conformation, so that their weight is known and is always used: 1, or with
    charges under a finite cut-off (such as `Wolf`) the Boltzmann factor of the
    energy that the charge method gives the isolated molecule. Another value in
    the input is not used, and a warning says so.

    For a flexible molecule that is inserted, deleted, probed (`Widom`) or
    converted with configurational bias and has no weight given, the weight is
    computed at the start of the run, at the temperature of the system and
    with the growth settings and force field of the run: at least 20,000
    grows of the isolated molecule, doubled up to 1,280,000 until the standard
    error of the mean weight is below 0.5%. The grows are divided over the
    threads of `NumberOfThreads`; the result does not depend on their number.
    The component section of the output gives the computed weight, the number
    of grows and the error, and warns when the tolerance was not reached. A
    binary restart keeps the weight. A value given for a flexible molecule is
    used as it is (also `1.0`, to run it without the correction).

    A list gives one value per system, `[w1, w2, ...]`. With the drivers that
    replicate the one declared system over a ladder of temperatures
    (`ParallelTempering`, `HyperParallelTempering`, `ReweightedHistogram`,
    `ParallelTMMC`) the list has one value per temperature of
    `ExternalTemperatures`, in its order. For a flexible molecule on such a
    ladder a single number is refused (it is the weight of one temperature);
    when the key is left out the weights are computed at the start of the run,
    from grows of the isolated molecule at each temperature. The same grows
    give the ratio of the intramolecular configuration integrals of the
    temperatures, which the exchange of configurations with different numbers
    of molecules between two temperatures, and the reweighting between them,
    need next to the weights. A list given for a flexible molecule sets the
    activity the replicas of `ReweightedHistogram` sample. The reweighted
    isotherms, heats and coexistence points of a ladder of temperatures refer
    to the true fugacity, also at the temperature of a replica.

-   `"IdealGasRosenbluthWeightTolerance" : floating-point-number`\
    The relative standard error to which an ideal-gas Rosenbluth weight that
    is not given is computed. Default: `0.005` (0.5%). The error is a
    systematic shift of the chemical potential of the component for the whole
    run. Halving the tolerance takes four times the grows; the number of
    grows stops at 1,280,000, where the output warns when the tolerance was
    not reached. Without effect for a component whose weight is given or
    needs none.

-   `"ConstraintTolerance" : floating-point-number`\
    Molecular dynamics holds the `FIXED` terms of a flexible or semi-flexible
    molecule as distance constraints with SHAKE (positions) and RATTLE
    (velocities), as Monte Carlo holds them through its moves. (The two are
    not the same ensemble to the last digit: constrained dynamics samples
    rigid bonds, the moves the limit of infinitely stiff ones, which differ
    by the metric factor of the constraints, the Fixman term; it is not
    corrected for.)
    This is the relative error to which a constrained length is restored
    every step, and to which the velocity along it is removed. Default:
    `1e-8`. The constraints are: `FIXED` bonds, `FIXED` Urey-Bradley
    distances, and `FIXED` or `RIGID` bends between two `FIXED` bonds (held
    as the 1-3 distance). Each independent constraint takes one degree of
    freedom off the molecule, which the thermostat and the reported
    temperature follow. Other fixed terms cannot be held and the dynamics
    refuse the component with a message that lists them: a fixed bend with
    an arm that is not a `FIXED` bond, a `FIXED` torsion, and a fixed term
    between a rigid group and an atom outside it; use stiff potentials for
    those, or make the atoms one rigid group. With a barostat, constrained
    molecules need the (default) molecular coupling, `"BarostatCoupling" :
    "Molecular"`. The domain-decomposed dynamics apply the constraints on
    the processor: the integrator that keeps the whole step on a GPU is
    not used for a system with constrained molecules, the forces still are.

-   `"ConstraintMaximumIterations" : integer`\
    The number of SHAKE (and of RATTLE) iterations after which a molecule
    that has not reached `"ConstraintTolerance"` stops the run with an
    error. Default: `500`. A molecule that does not converge usually points
    at a time step that is too large.

-   `"IdealGasEnergy" : floating-point-number`\
    The mean intramolecular energy of a single molecule in the ideal gas at the
    temperature of the system [K], from a run of one molecule in an empty box.
    The enthalpy of adsorption (and the isosteric heat of the reweighting
    drivers) is measured from this reference: it is subtracted from the
    reported value. A rigid molecule or a single atom has none and needs no
    key; for a flexible molecule without the key the outputs carry a note that
    the ideal-gas energy still has to be subtracted. A list gives one value per
    system.

-   `"CrossSection" : floating-point-number`\
    Probe cross-section σ for BET surface-area conversion [Å²]. Required when
    `"ComputeBET"` is true (nitrogen is usually 16.2 Å²).

-   `"LiquidVolume" : floating-point-number`\
    Liquid molecular volume v_L for Gurvich packing and the t-plot [Å³ per
    molecule]. Required when `"ComputeBET"` is true (nitrogen is usually
    57.7 Å³).

-   `"SaturationPressure" : floating-point-number`\
    Saturation pressure P0 used for relative pressure x = P/P0 in the BET fit
    [Pa]. Required when `"ComputeBET"` is true (nitrogen at 77 K is usually
    101325 Pa).

-   `"CreateNumberOfMolecules" : integer`\
    The number of molecules to create for this component at start-up. These
    molecules are created *in addition* to anything read from a restart file, so
    when restarting this value is usually set back to zero. Setting it
    unreasonably high can cause an infinite loop: the routine only accepts
    molecules whose growth causes no overlap (energy below the overlap
    criterion). A flexible molecule is not taken from a single growth: the first
    valid growth starts a short chain of further growths, each replacing the
    current one with the reinsertion acceptance min(1, W_new/W_old), which
    removes the conformations a single growth over-represents (a torsion chosen
    before its 1-5 partners exist, such as a twisted or E ester at the end of a
    diacrylate that molecular dynamics could not undo). In a dense fluid the
    weights are dominated by the fit into the surroundings, so there the
    initialization cycles (partial reinsertion with fixed endpoints) remain
    necessary to finish the job. The starting configurations are far from
    optimal, so substantial equilibration is needed to relax the energy; the
    `CBMC` growth can, however, reach very high densities.

-   `"StartingBead" : integer`\
    The index of the bead from which `CBMC` growth starts. Must be smaller than
    the number of atoms in the molecule.

-   `"BlockingPockets" : [[3 x floating-point-number, floating-point-number]] or string`\
    Blocks certain pockets of the simulation volume so molecules cannot grow
    into them. A typical example is the sodalite cages in FAU- and LTA-type
    zeolites, which are inaccessible to methane and larger molecules.

    Written as a list, each pocket is four numbers: the fractional positions
    $s_x$, $s_y$, $s_z$ and a radius in Ångström. For example, the blocking
    pockets of ITQ-29 for small molecules are:

        "BlockingPockets" : [
                   [0.0,       0.0,        0.0,       4.0],
                   [0.5,       0.0,        0.0,       0.5],
                   [0.0,       0.5,        0.0,       0.5],
                   [0.0,       0.0,        0.5,       0.5]
                 ]

    Written as the string `"auto"`, the pockets are computed from the framework
    read from the CIF-file, before the first molecule is placed:

        "BlockingPockets" : "auto"

    The void is split into what a helium probe can reach and what it cannot,
    and each unreachable cavity is covered by a sphere at its centre that blocks
    the whole cavity, up to the atoms around it, without reaching a channel. The
    spheres are a property of the framework and of the probe, so every component
    asking for them gets the same ones, and the framework is measured once.
    Silicalite comes back with none, being all channel; KFI comes back with
    eight, its two *lta* cages and its six *pau* cages. This needs the force
    field to give the framework atoms a van der Waals size of their own: a force
    field that leaves them without self-interactions and instead names every
    framework-guest pair outright describes a framework of points, and the run
    stops and says so rather than reporting that nothing is blocked.

    Written as any other string, it is the name of a `.block` file to read the
    pockets from, in the format the structural analysis writes: the number of
    spheres on the first line, then one line of $s_x$, $s_y$, $s_z$ and a radius
    per sphere, with no comments. The `.block` extension is added when absent
    and the file is looked for in the working directory and then in `RASPA_DIR`:

        "BlockingPockets" : "ITQ-29"

    All three forms may be given in the molecule definition file as well, and
    what the two files say is added together.

    A fractional molecule is not blocked at λ = 0 and is blocked with the full
    radius at every λ above it. The page on
    [blocking pockets](\ref blocking_pockets_page) explains why, how `"auto"`
    chooses the spheres, and the term they add to thermodynamic integration.

-   `"LambdaBiasFileName" : string, [string, string, ...] or object`\
    Points to a JSON file of preset λ values, allowing optimized CFCMC
    simulations to run without re-estimating the biasing weights with
    Wang-Landau. These are the files that a run writes in `bias_factors`. A
    relative name is taken from the directory of the input file, and a list has
    one file per system. The file is the bias of the λ that the moves of the
    component follow. For a pair or a group swap it is given with the component
    that has the move. A component with more than one λ names them in an object,
    for example `{"CFCMC_Gibbs" : "gibbs.json", "CFCMC" : "swap.json"}`; the
    names are `"CFCMC"`, `"CFCMC_Gibbs"`, `"CFCMC_PairSwap"`,
    `"CFCMC_CBMC_PairSwap"`, `"CFCMC_GroupSwap"` and `"CFCMC_CBMC_GroupSwap"`.

-   `"ThermodynamicIntegration" : boolean or string`\
    Enables thermodynamic integration of dU/dλ for the fractional molecule. As a
    boolean, `true` integrates the default (grand-canonical) λ. As a string it
    selects which λ coordinate to follow: `"CFCMC"` (default), `"CFCMC_PairSwap"`,
    or `"CFCMC_CBMC_PairSwap"`. With
    `"SimulationType" : "ParallelThermodynamicIntegration"`, `true` marks the
    component whose λ is pinned per replica (the λ coordinate is inferred from
    the component definition as for `"LambdaBinIndex"`).

-   `"LambdaBinIndex" : integer`\
    Used with `"SimulationType" : "ThermodynamicIntegration"`. Creates
    fractional molecule(s) pinned at the fixed lambda-bin
    λ = binIndex / (`NumberOfLambdaBins` − 1). The value must be smaller than
    `NumberOfLambdaBins`, and cannot be combined with λ-changing CFCMC moves.
    When the component defines `"GroupComponents"` the group-swap λ is pinned
    and the whole group (central component plus satellites) becomes fractional;
    when it defines `"PairComponent"` the ion-pair λ is pinned and both
    components of the pair become fractional (set `"LambdaBinIndex"` on the
    lowest-index component of the pair); otherwise the grand-canonical λ is
    pinned with a single fractional molecule. During production ⟨∂U/∂λ⟩ is
    sampled at this λ only; the average and its block-error estimate are
    written to the text and JSON output
    (`"properties" > "thermodynamicIntegration"`), giving one point of the
    ⟨∂U/∂λ⟩(λ) curve.

-   `"PseudoAtoms" : list` (molecule definition file)\
    The atoms of the molecule. Each entry is `[name, [x, y, z]]` or
    `[name, [x, y, z], charge]`: the name of a pseudo-atom of the force field,
    its position in the reference geometry [Å], and optionally its partial
    charge [e]. Without the third element the atom takes the `"charge"` of the
    pseudo-atom from `force_field.json`; with it, the given charge is used for
    this atom only. This allows atoms that share one pseudo-atom type (mass and
    van der Waals parameters) to carry different partial charges, as in protein
    and nucleic-acid force fields:

        "PseudoAtoms" : [
          ["CT", [ 0.000,  0.000, 0.000], -0.1825],
          ["HC", [ 1.090,  0.000, 0.000],  0.0603],
          ["CT", [-0.513,  1.449, 0.000],  0.0337]
        ]

-   `"ReactiveSites" : list` (molecule definition file)\
    Declares which atoms of the molecule can form cross-links with atoms of
    other molecules (see [Cross-links between molecules](#cross-links)). Each
    entry is `[atom, "type"]` or `[atom, "type", valence]`, or equivalently an
    object `{"Atom" : atom, "Type" : "type", "Valence" : valence}`. The atom
    index refers to the `"pseudoAtoms"` list of the molecule, the type is a
    free name matched against the `"Sites"` of the system's
    `"CrossLinkBonds"`, and the valence (default `1`) is the maximum number of
    simultaneous cross-links the site can carry. A site with a valence above
    one forms the bend *partner–site–partner* between its two links, given as
    `"LinkBend" : ["POTENTIAL", [parameters...]]` in the object form (same
    form and units as the `"Bends"` of the molecule, e.g.
    `["HARMONIC", [62500.0, 114.0]]`; `["HARMONIC", [0.0, 120.0]]` for no
    bend); it is required for such a site when the system defines
    `"CrossLinkBonds"`. An atom may be listed once.
    Example for a telechelic chain whose two end beads can each form one bond:

        "ReactiveSites" : [
          [0, "X"],
          [3, "X"]
        ]

    A component with reactive sites can not have a fractional molecule and
    can not use identity-change, pair-swap, group-swap, reptation, double
    bridging or Gibbs swap moves.

-   `"ReactiveGroups" : list` (molecule definition file)\
    Declares the reactive groups of a monomer for
    `"SimulationType" : "Polymerization"` (see
    [Polymerization](#polymerization)); independent of `"ReactiveSites"`.
    Each entry is an object `{"Type" : "name", "State" : "state", "Atoms" :
    {"role" : index, ...}}`: the type names the kind of group the reaction
    rules refer to (`acrylate`, `epoxide`, `amine`, ...), the state is the
    one the group starts in (default `monomer`), and the atoms (indices into
    `"pseudoAtoms"`) are named by their role so that a rule can address them
    as `Label.role` — for a vinyl group the `head` (the `CH2=` a radical adds
    to), the `tail` (the `=CH–` that carries the radical afterwards) and the
    `side` group on the tail that defines the configuration of the tail as a
    backbone stereocentre (a methacrylate: the ester carbon or the methyl,
    whichever the `"Stereo"` entry of the rule should use). All groups of one
    type must declare the same roles; an atom may belong to one group only.
    What happens to the atoms (the product types, the bonds formed) is given
    by the `"Reactions"` of the `"Polymerization"` block, not here. Example
    for a diacrylate:

        "ReactiveGroups" : [
          {"Type" : "acrylate", "State" : "monomer", "Atoms" : {"head" : 0,  "tail" : 1,  "side" : 2}},
          {"Type" : "acrylate", "State" : "monomer", "Atoms" : {"head" : 13, "tail" : 12, "side" : 11}}
        ]

-   `"Intra14VanDerWaalsScalingValue" : floating-point-number` (molecule definition file)\
    `"Intra14ChargeChargeScalingValue" : floating-point-number` (molecule definition file)\
    The factors applied to the intra-molecular Van der Waals and Coulomb
    interaction of 1-4 pairs (atoms separated by three bonds); the default `0`
    excludes them (TraPPE-style), AMBER/CHARMM-style force fields use e.g.
    `0.5` and `0.8333`. The intra-molecular non-bonded model of a flexible
    molecule follows the usual protein/DNA force-field convention: 1-2 pairs,
    1-3 pairs, and pairs inside the same rigid body are *excluded*; 1-4 pairs are
    scaled by these factors; every other pair of the molecule interacts at full
    strength with the force field's Van der Waals parameters and the partial
    charges of its pseudo-atoms (Van der Waals truncated at the molecule cut-off,
    Coulomb with the same Ewald, Wolf or truncated method as the inter-molecular
    interactions). The excluded pairs are the ones for which the Ewald/Wolf
    exclusion corrections are made. Rigid molecules have no intra-molecular
    non-bonded interactions. When the force field defines `"parameters14"`, the
    1-4 pairs use that separate Lennard-Jones table (CHARMM-style) instead of
    the regular one, still multiplied by `"Intra14VanDerWaalsScalingValue"`.

-   `"CMAPTorsions" : list` (molecule definition file)\
    `"CMAPs" : list` (molecule definition file)\
    The CMAP corrections of CHARMM and ff19SB: a two-dimensional energy map
    over two consecutive dihedral angles, $\phi$ over the atoms A-B-C-D and
    $\psi$ over B-C-D-E. Each entry of `"CMAPTorsions"` is
    `[[A, B, C, D, E], "MapName"]` (or an index into the available maps); the
    dihedral angles follow the IUPAC sign convention (trans $= 180^\circ$). The
    maps come from `"CMAPs"` of `force_field.json` or from a `"CMAPs"` list in
    the molecule file itself (same format: `"Name"`, `"Resolution"`,
    `"Energies"` in K); a map of the molecule file shadows a force-field map
    of the same name. The CMAP energy is listed separately in the output
    (`"CMAP"`) and is part of the intra-molecular energy in Monte Carlo (CBMC
    growth includes the terms whose five atoms are placed), molecular dynamics
    (energies, forces and the pressure tensor) and the analytic Hessian used by
    the minimisation and normal-mode analyses. Example for the backbone of a
    residue (N, Cα, C of the residue and the C and N of its neighbours):

        "CMAPTorsions" : [
          [[4, 6, 8, 14, 16], "CMAP_2"]
        ]

-   `"LnPartitionFunction" : number or string`\
    The natural logarithm of the (reduced) partition function used for reactions.
    Give a number to set it directly, or a species name (or `"auto"`, which uses
    the component name) to look it up in the embedded thermochemical database.
    The lookup is evaluated at each system's `"ExternalTemperature"` and uses the
    database selected by `"ThermochemicalDatabase"`.

### Component analyses <a name="component-analyses"></a>

The intra-molecular analyses below are switched on per component in its entry of
the `"Components"` list. Each has its own sampling and writing schedule and is
accumulated in every system that contains the component. The accumulated data of
these analyses is included in the binary restart files, so a continued run picks
up where it left off.

#### Histograms of the intra-molecular geometry <a name="histograms-of-the-intra-molecular-geometry"></a>

`"ComputeMoleculeProperties" : boolean`

Whether to accumulate probability histograms of the intra-molecular geometry
(bond lengths, bend angles, and torsion/dihedral angles) of this
component. This mirrors the "molecule properties" analysis from RASPA2. Output
is written to the directory `molecule_properties`.

-   `"SampleMoleculePropertiesEvery" : integer`\
    Sample the histograms every `int` cycles. Default: `10`.

-   `"WriteMoleculePropertiesEvery" : integer`\
    Write the histograms every `int` cycles. Default: `5000`.

-   `"NumberOfBinsMoleculeProperties" : integer`\
    The number of bins of the bond, bend and torsion histograms (fixed ranges).
    Default: `128`.

-   `"BondRangeMoleculeProperties" : floating-point-number`\
    The upper bound of the bond-length histogram, in Ångström. The bend range is
    fixed to `[0, 180]` degrees and the torsion range to `[-180, 180]` degrees.
    Default: `4.0`.

-   `"EndToEndRangeMoleculeProperties" : floating-point-number`\
    The upper bound of the end-to-end distance histogram, in Ångström (sampled
    when the component has end-to-end atoms, see `EndToEndAtoms`). By default
    1.05 times the contour length between the two ends, so every reachable
    conformation fits.

-   `"BinWidthEndToEndMoleculeProperties" : floating-point-number`\
    The bin width of the end-to-end distance histogram, in Ångström. Because the
    range grows with the chain length, this histogram is sized by its bin width
    rather than a bin count: the number of bins is the range divided by the width,
    rounded up (the last bin closes at or just beyond the range). Default: `0.25`.

#### Molecule shape: the gyration-tensor family <a name="molecule-shape"></a>

`"ComputeMoleculeShape" : boolean`

Whether to sample the gyration tensor
\f$S_{\alpha\beta} = \sum_i w_i (r_{i\alpha}-r_{\mathrm{cm},\alpha})(r_{i\beta}-r_{\mathrm{cm},\beta})\f$
of every molecule of this component (which needs at least two atoms), and the shape
descriptors that follow from its eigenvalues \f$\lambda_1 \ge \lambda_2 \ge \lambda_3\f$:

-   the radius of gyration \f$R_g^2 = \lambda_1+\lambda_2+\lambda_3\f$,
-   the asphericity \f$b = \lambda_1 - \tfrac{1}{2}(\lambda_2+\lambda_3)\f$ and the
    acylindricity \f$c = \lambda_2-\lambda_3\f$,
-   the relative shape anisotropy \f$\kappa^2 = (b^2 + \tfrac{3}{4}c^2)/R_g^4\f$
    (0 for a sphere, 1 for a rod),
-   the prolateness \f$S = 27\prod_i(\lambda_i-\bar\lambda)/R_g^6\f$ with
    \f$\bar\lambda = R_g^2/3\f$ (\f$-1/4\f$ for an oblate disk, 0 for a sphere, 2 for a
    prolate rod),
-   the hydrodynamic radius in the Kirkwood approximation
    \f$R_h^{-1} = \langle N^{-2}\sum_{i\ne j} 1/r_{ij}\rangle\f$ and the ratio
    \f$\sqrt{\langle R_g^2\rangle}/R_h\f$ (1.5 for a Gaussian chain, 0.78 for a hard sphere).

Both the per-molecule averages (\f$\langle\kappa^2\rangle\f$, \f$\langle S\rangle\f$) and the
ensemble-ratio forms of Theodorou and Suter (\f$\langle\lambda_1\rangle:\langle\lambda_2\rangle:\langle\lambda_3\rangle\f$,
\f$\langle b\rangle/\langle R_g^2\rangle\f$, \f$\kappa^2 = 1 - 3\langle\lambda_1\lambda_2+\lambda_2\lambda_3+\lambda_3\lambda_1\rangle/\langle R_g^4\rangle\f$)
are reported. The total (ensemble-averaged, lab-frame) tensor
\f$\langle S_{\alpha\beta}\rangle\f$ is written as well, with its eigenvalues, their
fractions of the trace (1/3 each when isotropic), the lab-frame anisotropy
\f$(\lambda_1-\lambda_3)/\mathrm{tr}\f$ and the principal axes; in a framework these show
along which box direction the chains are aligned. When the component has end-to-end
atoms (see `EndToEndAtoms`) the end-to-end distance is sampled as well so the ratio
\f$\langle R^2\rangle/\langle R_g^2\rangle\f$ (6 for an ideal chain) appears in the same summary.
All averages carry 95% confidence intervals from block averaging. Output is written
to the directory `molecule_shape`: a summary `molecule_shape_<component>.s<system>.txt`
and probability-density histograms of \f$R_g\f$, \f$\kappa^2\f$ and \f$S\f$.

For components that declare `RepeatUnits` the descriptors are also sampled per
monomer, from the gyration tensor of the atoms of each repeat unit (same weighting
convention, renormalized within the unit). The table
`monomer_shape_<component>.s<system>.txt` lists, per unit index along the chain and
pooled over all units, \f$\langle R_g\rangle\f$, \f$\langle R_g^2\rangle\f$, the eigenvalues,
\f$\langle b\rangle/\langle R_g^2\rangle\f$, \f$\langle c\rangle/\langle R_g^2\rangle\f$,
\f$\langle\kappa^2\rangle\f$ and \f$\langle S\rangle\f$ with their errors; it shows, for
instance, whether end monomers are more extended than interior ones.

-   `"SampleMoleculeShapeEvery" : integer`\
    Sample the shape descriptors every `int` cycles. Default: `10`.

-   `"WriteMoleculeShapeEvery" : integer`\
    Write the output every `int` cycles. Default: `5000`.

-   `"NumberOfBinsMoleculeShape" : integer`\
    The number of bins of the \f$\kappa^2\f$ and \f$S\f$ histograms (fixed ranges).
    Default: `128`.

-   `"MassWeightedMoleculeShape" : boolean`\
    Weight the atoms by their pseudo-atom masses (\f$w_i = m_i/M\f$) instead of
    uniformly (\f$w_i = 1/N\f$, the polymer-physics convention). Default: `false`.

-   `"RadiusOfGyrationRangeMoleculeShape" : floating-point-number`\
    The upper bound of the radius-of-gyration histogram, in Ångström. By default
    0.6 times the contour length of the bond-graph diameter of the component, which
    bounds every reachable conformation; values beyond the range are dropped from
    the histogram but not from the averages.

-   `"BinWidthRadiusOfGyrationMoleculeShape" : floating-point-number`\
    The bin width of the radius-of-gyration histogram, in Ångström. The range
    grows with the chain length, so this histogram is sized by its bin width: the
    number of bins is the range divided by the width, rounded up. Default: `0.1`.

#### Molecule backbone: chain statistics <a name="molecule-backbone"></a>

`"ComputeMoleculeBackbone" : boolean`

Whether to sample chain statistics along the backbone of this component: the shortest topological path between the end-to-end atoms (see
`EndToEndAtoms`; inferred from `RepeatUnits` or the bond-graph diameter otherwise).
The backbone needs at least three beads. With \f$N_b\f$
backbone beads and bond vectors \f$\mathbf b_i = \mathbf r_{i+1}-\mathbf r_i\f$:

-   mean squared internal distances \f$\langle r^2(k)\rangle\f$ for \f$k = 1\ldots N_b-1\f$
    bonds apart, written with \f$\langle r^2(k)\rangle/(k\langle l\rangle^2)\f$, which is flat
    for an ideal chain;
-   the bond-vector correlation \f$C(k) = \langle\hat{\mathbf b}_i\cdot\hat{\mathbf b}_{i+k}\rangle\f$;
-   the single-chain form factor \f$P(q) = \langle N^{-2}\sum_{ij}\sin(qr_{ij})/(qr_{ij})\rangle\f$
    over all atoms, on a logarithmic \f$q\f$ grid, next to the Debye function of a Gaussian
    chain with the same \f$\langle R_g^2\rangle\f$. It is accumulated as a histogram of the
    intramolecular pair distances (bin width 0.005 Å) and transformed when the output is
    written, so its cost is independent of the number of wave vectors.

The summary `molecule_backbone_<component>.s<system>.txt` reports the contour length
\f$R_{\max}\f$, \f$\langle l\rangle\f$, \f$\langle R^2\rangle\f$, \f$\langle R_g^2\rangle\f$,
the characteristic ratio \f$C_N = \langle R^2\rangle/((N_b-1)\langle l\rangle^2)\f$, the Kuhn
length \f$b_K = \langle R^2\rangle/R_{\max}\f$ and number of Kuhn segments, the persistence
length both from the projection \f$\langle\sum_j\hat{\mathbf b}_{\mathrm{end}}\cdot\mathbf b_j\rangle\f$
and from a fit of \f$\ln C(k) = -k\langle l\rangle/l_p\f$ over the initial decay, and the
Flory exponent from the log-log slope of \f$\langle r^2(k)\rangle\f$ over
\f$N_b/8 \le k \le N_b/2\f$ (zero when the chain is too short to fit). All carry 95%
confidence intervals from block averaging. Output is written to the directory
`molecule_backbone`.

-   `"SampleMoleculeBackboneEvery" : integer`\
    Sample every `int` cycles. The internal distances and the pair-distance histogram
    of the form factor are \f$O(N^2)\f$ per molecule. Default: `10`.

-   `"WriteMoleculeBackboneEvery" : integer`\
    Write the output every `int` cycles. Default: `5000`.

-   `"NumberOfWaveVectorsMoleculeBackbone" : integer`\
    The number of logarithmically spaced wave vectors of the form factor. Default: `64`.

-   `"LowerLimitWaveVectorMoleculeBackbone" : floating-point-number`\
    The smallest wave vector, in 1/Ångström. Default: `0.01`.

-   `"UpperLimitWaveVectorMoleculeBackbone" : floating-point-number`\
    The largest wave vector, in 1/Ångström. Default: `5.0`.

#### End-to-end vector autocorrelation function and relaxation time <a name="end-to-end-autocorrelation-function"></a>

`"ComputeEndToEndACF" : boolean`

Whether to compute the autocorrelation function of the end-to-end vector
\(\mathbf{R}\) of the molecules of this
component, \(C(t) = \langle \mathbf{R}(0) \cdot \mathbf{R}(t) \rangle\). The
component needs end-to-end atoms (`"EndToEndAtoms"` in the molecule definition,
or the two ends of a linear chain). The function is accumulated with the order-N
blocking scheme of the MSD, so a single run covers lags from one sampling
interval up to \(\text{sample interval} \times n^{\text{blocks}}\) with a
logarithmic density of points. Output is written to the directory
`end_to_end_acf`, one file per component with the lag, \(C(t)\), the normalized
function \(C(t)/\langle R^2 \rangle\), the two conformational functions
described below, and the number of samples per lag. The
header of the file reports \(\langle R^2 \rangle\) and three estimates of the
end-to-end relaxation time \(\tau_R\), the spacing of statistically independent
samples of the end-to-end distance: the integral of \(C(t)/C(0)\) up to its
first zero crossing (flagged as a lower bound when the function has not yet
crossed zero), the time at which \(C(t)/C(0)\) falls to \(1/e\), and the decay
time of a single exponential fitted to \(0.05 < C(t)/C(0) \le 0.5\) (the range
dominated by the slowest Rouse mode). A production run of length \(T\) yields
roughly \(T / (2 \tau_R)\) independent samples of \(R\) per chain.

The vector function also decays when a chain of *unchanged* shape merely
tumbles as a rigid body, so by itself it cannot tell whether a folded
conformation (e.g. a hairpin) actually opens. The same file therefore also
contains two rotation-invariant, conformational autocorrelation functions,
accumulated on the same lags: the normalized fluctuation autocorrelation of the
squared end-to-end distance,
\(C_{R^2}(t) = \langle \delta R^2(0)\,\delta R^2(t) \rangle / \langle (\delta R^2)^2 \rangle\)
with \(\delta R^2 = R^2 - \langle R^2 \rangle\), and the same function for the
squared radius of gyration \(R_g^2\) (uniform weights over all atoms of the
molecule). Both are one at zero lag and stay at one as long as the conformation
does not change; they only decay when the chain changes shape. The header
reports \(\langle R^2 \rangle\), \(\langle R_g^2 \rangle\), their standard
deviations, and the same three relaxation-time estimates for each of them.
Comparing them with \(\tau_R\) of the vector function separates the two
mechanisms: a vector \(\tau_R\) much shorter than the conformational times means
the chain tumbles but its fold persists (the samples of \(R\) are *not*
independent on the time scale of \(\tau_R\)); comparable times mean the
conformation itself relaxes. For a Gaussian chain in the Rouse model
\(C_{R^2}(t)\) decays roughly as \(e^{-2t/\tau_R}\), i.e. twice as fast as the
vector function. The channel is reported as `n/a` when the scalar does not
fluctuate (a frozen conformation).

In molecular dynamics the lag is in picoseconds; in Monte Carlo (no time step)
the lag is in cycles and measures how fast the Monte Carlo moves decorrelate the
chain conformations. Computing the function requires a fixed number of
molecules; do not combine it with insertion/deletion moves.

-   `"SampleEndToEndACFEvery" : integer`\
    Sample the end-to-end vectors every `int` cycles. Default: `10`.

-   `"WriteEndToEndACFEvery" : integer`\
    Write the autocorrelation function every `int` cycles. Default: `5000`.

-   `"NumberOfBlockElementsEndToEndACF" : integer`\
    The number of elements \(n\) per block in the order-N scheme. Default: `25`.

### Component `MC`-moves <a name="component-mc-moves"></a>

-   `"TranslationProbability" : floating-point-number`\
    The relative probability of a translation move. A random displacement is
    drawn along the allowed directions; the internal configuration of the
    molecule is unchanged. The maximum displacement is tuned during the run
    towards a 50% acceptance ratio.

-   `"RandomTranslationProbability" : floating-point-number`\
    The relative probability of a random translation move, in which the
    displacement can reach any position in the box. It is therefore similar to
    reinsertion, except that reinsertion also changes the internal conformation
    and uses biasing.

-   `"TranslationSmartMCProbability" : floating-point-number`\
    The relative probability of a translation smart-MC (force-biased) move of a
    single molecule. Alias: `"ForceBiasTranslationProbability"`.

-   `"RotationProbability" : floating-point-number`\
    The relative probability of a rotation move about the starting bead. A random
    vector on the unit sphere is generated and the molecule is rotated by a
    random angle around it.

-   `"RotationSmartMCProbability" : floating-point-number`\
    The relative probability of a rotation smart-MC (torque-biased) move of a
    single molecule. The trial orientation is updated with a quaternion.

-   `"TranslationRotationSmartMCProbability" : floating-point-number`\
    The relative probability of a combined translation-rotation smart-MC move of
    a single molecule: the displacement is biased along the force and the
    rotation along the torque in a single trial move, using one shared gradient
    evaluation. The two step sizes (Angstrom and radians) are optimized
    independently.

-   `"ReinsertionProbability" : floating-point-number`\
    The relative probability of a full `CBMC` reinsertion move. Several first
    beads are trial-placed and one is chosen from its Boltzmann weight; the rest
    of the molecule is then grown with biasing. This move is very useful, and
    often necessary, to change the internal configuration of flexible molecules.

-   `"FractionalIdentityExchangeProbability" : floating-point-number`\
    The relative weight of exchanging the configurations of a fractional and
    an integer molecule of this component in the same box at fixed $N$ and
    $\lambda$. The default is 0. Use a nonnegative weight alongside a move
    that supplies a fractional molecule, such as `CFCMC_CBMC_SwapProbability`.
    The weight is independent of `FractionalReinsertionProbability`.

-   `"FractionalReinsertionProbability" : floating-point-number`\
    The relative probability of a `CBMC` reinsertion of a fractional molecule
    (chosen at random among those of the component) at its current $\lambda$;
    the molecule counts and $\lambda$ do not change. The other single-molecule
    moves pick any molecule of the component, so at high loading they hardly
    ever move the fractional one: it stays where it was created at
    $\lambda=0$, usually on top of other atoms, while $\lambda$ is changed.
    Use it with the `CFCMC` swaps; it does nothing for a component without a
    fractional molecule. For `"ParallelTMMC"` with a `CFCMC` swap it is needed
    for a correct $\ln\Pi$ at high loading; give it about 30% of the moves.

-   `"ReinsertionMultiTrialProbability" : floating-point-number`\
    The relative probability of a multiple-try `CBMC` reinsertion move. Instead
    of one trial molecule, `"NumberOfTrialMolecules"` complete molecules are
    grown independently with `CBMC`; one is selected with probability
    proportional to its weight, including Ewald Fourier, bond-dipole and
    polarization changes. The acceptance uses the mean weight of the
    set against the mean weight of the old molecule and $M-1$ reference grows,
    $\mathrm{acc} = \min(1, \bar W_\mathrm{new}/\bar W_\mathrm{old})$. The
    acceptance per attempt approaches one for large $M$; with $M=1$ the move is
    the plain `CBMC` reinsertion. Polarization requires full Ewald.

-   `"NumberOfTrialMolecules" : integer`\
    The number of complete trial molecules $M$ (default 10) grown by the
    multiple-try moves `"ReinsertionMultiTrialProbability"`,
    `"SwapMultiTrialProbability"` and `"GibbsSwapMultiTrialProbability"`. The
    computational cost grows linearly with $M$. The host reuses one trial
    structure factor and one set of trial fields per box, independent of
    $M$. With full Ewald guest polarization, every complete candidate
    requires a reciprocal field update.

-   `"PartialReinsertionProbability" : floating-point-number`\
    The relative probability of a partial `CBMC` reinsertion move, which regrows
    only part of the molecule. The parts are declared in the molecule file as
    `"Partial-reinsertion" : [[fixed atoms], [fixed atoms], ...]`, a list of
    sets of atom indices; each move picks one set at random, keeps those atoms
    where they are, and regrows all other atoms with `CBMC`.
    For `MBXFlexibleWater`, an empty list selects either hydrogen with equal
    probability. An explicit fixed set must contain the oxygen and one
    hydrogen, either `[0,1]` or `[0,2]`. The component option
    `NumberOfTrialMolecules` controls the number of forward and reverse trials.
    See [flexible water](../../examples/raspa3_mbx/10_flexible_water512/README.md#partial-cbmc-regrowth).

    A fixed set may be disconnected in the bond graph. Fixed atoms on both sides
    of the regrown part make the move a fixed-endpoint (bridging) regrowth: the
    interior segment is grown from one fixed side and its last bead is closed
    onto the other, e.g. `[0, 1, 4, 5]` for a six-bead chain regrows beads 2
    and 3 between them, `[0, 5]` regrows the whole interior. The closure is
    exact (the closing bead is drawn from its two bond-length distributions in
    bipolar coordinates, `FIXED` bonds are satisfied exactly, and the beads
    before it are steered towards closable geometries by a bias that cancels
    from the acceptance rule), so the acceptance rule is the usual
    `W_new / W_old`. Limits: the regrown part between fixed atoms must be
    flexible single-atom beads (a rigid body or ring bonded to fixed atoms on
    more than one side is rejected when the molecule is read), a bead may not be
    bonded to more than two fixed atoms, and declared chiral centres may not
    include the closing bead. Long or stiff bridged segments close with low
    acceptance; keep bridged segments short.

-   `"PivotProbability" : floating-point-number`\
    The relative probability of a pivot move for flexible molecules. A bond
    that is not part of a ring or interior to a rigid fragment is chosen at
    random and the smaller of the two chain parts hanging off it is rotated
    rigidly about the bond axis by a random angle. All bond lengths and bend
    angles are preserved; only the torsions through the pivot bond and the
    non-bonded energies change. A fraction `"PivotRandomizationFraction"`
    (default 0.2) of the attempts draws the angle uniformly from
    $[-\pi, \pi]$; the remainder uses an adaptive window tuned towards a 50%
    acceptance ratio.
    Polarization requires full Ewald for this move.

-   `"PivotCBMCProbability" : floating-point-number`\
    The relative probability of a configurational-bias pivot move for
    flexible molecules. The geometry is that of the pivot move (a random valid
    bond, rigid rotation of the smaller part about the bond axis), but instead
    of one random angle, `"PivotCBMCNumberOfTrialAngles"` (default 10) trial
    angles are drawn and one is selected with probability proportional to its
    Boltzmann factor (Rosenbluth selection, as in CBMC). The weight of a trial
    contains the framework, intermolecular, external-field, cross-link and
    full intramolecular energies; the Ewald Fourier part is evaluated for the
    selected trial only and enters the acceptance rule as a correction,
    $\mathrm{acc} = \min(1, (W_\mathrm{new}/W_\mathrm{old})
    \exp(-\beta \Delta U_\mathrm{Fourier}))$, where $W_\mathrm{old}$ sums
    the Boltzmann factors of the old configuration and $k-1$ trial angles
    drawn about the new one. In dense phases, where almost every random pivot
    angle sweeps the rotated part through neighbouring molecules, the biased
    selection finds the angles that fit and raises the acceptance of large
    rotations (and with it the decorrelation of the end-to-end vector) by up
    to an order of magnitude at $k$ times the cost of a plain pivot. A
    fraction `"PivotCBMCRandomizationFraction"` (default 0.5) of the attempts
    draws the trial angles uniformly from $[-\pi, \pi]$; the remainder draws
    them from an adaptive window tuned towards a 50% acceptance ratio. With
    one trial angle the move is identical to the plain pivot.
    Polarization requires full Ewald for this move.

-   `"CrankshaftProbability" : floating-point-number`\
    The relative probability of a crankshaft move for flexible molecules. A
    small connected segment (at most `"CrankshaftMaxSegmentSize"` atoms,
    default 4) attached to exactly two anchor atoms is rotated rigidly about
    the axis through the anchors. All bond lengths are preserved; the bend
    angles and torsions at the two junctions change. The move relaxes the
    chain interior locally without moving the chain ends and can also rotate
    segments of flexible rings. A fraction `"CrankshaftRandomizationFraction"`
    (default 0.2) of the attempts draws the angle uniformly from
    $[-\pi, \pi]$.
    Polarization requires full Ewald for this move.

-   `"ConcertedRotationProbability" : floating-point-number`\
    The relative probability of a concerted-rotation (ConRot) move (Dodd,
    Boone and Theodorou, Mol. Phys. 78, 961 (1993)) for flexible chain
    molecules. Alias: `"ConRotProbability"`. A window of eight consecutive
    backbone atoms $a_0 \ldots a_7$ is chosen at random; atom $a_2$ is
    rotated about the $a_0 a_1$ bond by a random driver angle and the
    trimer $a_3, a_4, a_5$ is rebridged onto the fixed atoms $a_6, a_7$
    such that all bond lengths and bend angles of the window are conserved
    exactly (the trimer positions are the discrete solutions of a loop-closure
    problem, found by a one-dimensional scan). Only the seven torsions of the
    window, the bends and torsions to side groups at $a_1$ and $a_6$, and
    the non-bonded energies change, and everything outside the window stays in
    place. The move is therefore strictly local, which makes it the move of
    choice for long chains and for dense melts, where the pivot move fails.
    The acceptance rule contains, besides the Metropolis factor, the ratio of
    the numbers of closure solutions and the ratio of the closure Jacobians of
    the old and new window; it is exact for `FIXED` and for harmonic bonds
    and bends. Side groups hanging off $a_2 \ldots a_5$ are carried rigidly
    with their backbone atom. A window is only valid if no ring passes through
    it, rigid fragments do not straddle its moving groups, and there is no
    `FIXED` or `RIGID` bend at $a_1$ or $a_6$ that would be violated. The
    first and last two backbone atoms of a linear chain are never moved, so
    the move must be combined with a move that samples the chain ends (pivot,
    reptation or (partial) reinsertion). A fraction
    `"ConcertedRotationRandomizationFraction"` (default 0.2) of the attempts
    draws the driver angle uniformly from $[-\pi, \pi]$; the remainder uses
    an adaptive window.
    Polarization requires full Ewald for this move.

-   `"BeadDisplacementProbability" : floating-point-number`\
    The relative probability of a single-bead displacement for flexible
    molecules. One bead is chosen at random and displaced along one random
    Cartesian direction by a random amount within an adaptive maximum
    displacement (one per direction, tuned towards a 50% acceptance ratio,
    initial value 0.3 Å); all other atoms stay in place. Every bond, bend and
    torsion the bead takes part in changes, so the move relaxes flexible bond
    lengths and bend angles locally, which none of the rotation moves (pivot,
    crankshaft, concerted rotation, bead flip) can do. Beads inside a rigid
    fragment of more than one atom and beads that take part in a `FIXED` bond
    or a `FIXED`/`RIGID` bend or torsion are never chosen; a molecule without a
    displaceable bead rejects the move.
    Polarization requires full Ewald for this move.

-   `"BeadFlipProbability" : floating-point-number`\
    The relative probability of a bead flip for flexible molecules: a
    bond-length-preserving rotation of a single bead. An interior bead with
    two neighbours is rotated about the axis through its neighbours (kink
    jump), which keeps both bonds and the bend centred on the bead and changes
    the bends and torsions at the neighbours. A terminal bead is rotated about
    a random axis through its neighbour (end rotation), so its bond direction
    moves over the sphere and the bend and torsions at the neighbour change.
    Beads with three or more neighbours, beads inside a rigid fragment, and
    beads whose rotation would violate a `FIXED`/`RIGID` bend or torsion are
    never chosen; `FIXED` bonds are allowed. The move is the smallest local
    move that respects fixed bond lengths, moves the chain ends (which the
    pivot cannot) and is cheap; the interior flip coincides with a crankshaft
    of a one-atom segment. A fraction `"BeadFlipRandomizationFraction"`
    (default 0.2) of the attempts randomizes the rotation completely (angle
    uniform on $[-\pi, \pi]$, or a uniformly random direction on the sphere
    for a terminal bead); the remainder uses an adaptive angle window.
    Polarization requires full Ewald for this move.

-   `"DoubleBridgingProbability" : floating-point-number`\
    The relative probability of a double-bridging (DB) move (Karayiannis,
    Mavrantzas and Theodorou, Phys. Rev. Lett. 88, 105503 (2002); J. Chem.
    Phys. 117, 5465 (2002)) for acyclic chain molecules of the same
    component: a connectivity-altering move that exchanges the tails of two
    chains. A backbone site $s$ is chosen at random; on both chains the trimer
    of backbone units $s+1, s+2, s+3$ is excised and the head of each chain
    (units up to $s$) is bridged onto the tail of the other (units from $s+4$)
    with a new trimer that keeps all bond lengths and bend angles (the same
    loop-closure problem as the concerted rotation). Using the same site on
    both chains keeps every chain length unchanged, so the move samples the
    same monodisperse ensemble as the other moves; the large-scale
    conformations of two chains change at once while every atom outside the
    two trimers stays in place, which decorrelates the end-to-end vectors
    orders of magnitude faster than local moves. The partner chain is chosen
    uniformly among the chains whose anchor atoms are within bridging reach
    (the sum of the four backbone bond lengths); the acceptance rule contains
    the Metropolis factor, the solution-count and closure-Jacobian ratios of
    both bridges, and the ratio of the partner-selection probabilities. Side
    groups travel with their backbone atom (those of the re-bridged trimers
    rigidly with its local frame). The backbone is the path between the
    `"EndToEndAtoms"` (by default the graph diameter); a site is valid when no
    rigid fragment straddles the moving groups and no `FIXED`/`RIGID` bend at
    the anchors would be violated. Requires at least two whole (non-fractional)
    molecules of the component and a backbone of at least seven units.
    With bond dipoles, RASPA evaluates both chains together so that each
    dipole interacts with the correct partner after the tail exchange.
    Polarization requires full Ewald for this move.

-   `"IntramolecularDoubleRebridgingProbability" : floating-point-number`\
    The relative probability of an intramolecular double rebridging (IDR)
    move (Karayiannis et al., J. Chem. Phys. 117, 5465 (2002)), the
    single-chain analogue of double bridging. Alias:
    `"DoubleRebridgingProbability"`. Two sites $a < b$ ($b \ge a + 5$) are
    chosen on the same chain; the trimers at both sites are excised and the
    segment of units $a+4 \ldots b$ between them is reversed by bridging the
    chain head onto its far end and its near end onto the chain tail, again
    with bond lengths and bend angles preserved. Chain length and
    connectivity are unchanged; the whole segment changes conformation while
    every atom outside the two trimers stays in place. The segment must be
    congruent under reversal (unit $k$ and unit $a+4+b-k$ have the same
    pseudo-atom types, charges and side-group structure; a homopolymer
    backbone qualifies). The side groups of the reversed segment are, per
    pair of sites, either re-projected through the local frame of their
    backbone atom (which keeps their handedness with respect to the chain
    direction) or copied in place (which inverts it); the choice is made
    when the molecule is read so that the declared `"ChiralCenters"` pattern
    is mapped onto itself (for an isotactic chain: re-projection when $a+b$
    is even, in-place copy when it is odd; without declared centres the side
    groups are re-projected). Pairs for which neither map preserves the
    declared pattern are excluded. The acceptance rule contains the Metropolis
    factor, the closure factors of both bridges and the ratio of the chart
    volume elements of the reversed segment (unity for uniform fixed bonds
    and bends). Requires a backbone of at least twelve units. Bond dipoles
    retain the endpoint order given in the molecule definition, so reversing
    a segment can change its dipole field even when all charge positions
    stay the same. Polarization requires full Ewald for this move.

    All moves that change the internal geometry without CBMC (bead
    displacement, bead flip, crankshaft, concerted rotation, double bridging
    and double rebridging) treat the declared `"ChiralCenters"` as a hard
    constraint: a trial configuration that inverts the sign of a declared
    centre is rejected, as in CBMC growth. A centre is a tetrahedral atom
    with three of its bonded neighbours (the molecule reader rejects any
    other quadruple); the pivot moves rotate one side of a bond rigidly,
    which moves such a centre as a whole or not at all, so they preserve
    every declared centre without a check.

-   `"ReptationProbability" : floating-point-number`\
    The relative probability of a reptation (slithering-snake) move for chain
    molecules that declare their repeat units in the molecule file as
    `"RepeatUnits" : [[atoms of unit 1], [atoms of unit 2], ...]`, an ordered
    partition of the atoms into monomer blocks that is checked at read time to
    be shift-periodic (identical types, charges, connectivity, potential terms
    and rigid fragments under the one-unit shift). The move removes the repeat
    unit at one chain end (chosen with 50% probability) and grows a new unit
    at the opposite end with `CBMC`, translating the chain by one monomer along
    its own contour; the acceptance rule is the usual ratio of the grow and
    retrace Rosenbluth weights.

-   `"SwapConventionalProbability" : floating-point-number`\
    The relative probability of a conventional (non-CBMC) insertion or deletion
    move, each chosen with 50% probability. The swap move imposes chemical
    equilibrium between the system and an imaginary particle reservoir.

-   `"SwapProbability" : floating-point-number`\
    The relative probability of a `CBMC` insertion or deletion move (insertion or
    deletion chosen with 50% probability each). Like the conventional swap it
    imposes chemical equilibrium with a reservoir, but it grows the molecule from
    multiple first beads using biasing.

-   `"SwapMultiTrialProbability" : floating-point-number`\
    The relative probability of a multiple-try `CBMC` insertion or deletion move
    (50% each). An insertion grows `"NumberOfTrialMolecules"` complete
    molecules and selects one with probability proportional to its weight; a
    deletion retraces the selected molecule and grows $M-1$ reference molecules
    into the system without it. Each weight includes the Ewald Fourier,
    tail, bond-dipole and polarization changes. The acceptance rules
    use the mean weights,
    $\mathrm{acc}_\mathrm{ins} = \min(1, \beta f V/(N+1) \cdot
    \bar W_\mathrm{new}/W^\mathrm{IG})$ and
    $\mathrm{acc}_\mathrm{del} = \min(1, N/(\beta f V) \cdot
    W^\mathrm{IG}/\bar W_\mathrm{old})$. With $M=1$ the move is the plain
    `CBMC` swap. TMMC-aware. Polarization requires full Ewald.

-   `"CFCMC_SwapProbability" : floating-point-number`\
    The relative probability of an insertion or deletion move via the `CFCMC`
    scheme.

-   `"CFCMC_CBMC_SwapProbability" : floating-point-number`\
    The relative probability of an insertion or deletion move via the combined
    `CB/CFCMC` scheme.

-   `"GibbsSwapCBMCProbability" : floating-point-number`\
    The relative probability of a Gibbs swap move, which transfers a randomly
    selected molecule from one box to the other (50% from box `I` to `II`, 50%
    the other way).

-   `"GibbsSwapMultiTrialProbability" : floating-point-number`\
    The relative probability of a multiple-try `CBMC` Gibbs swap move. In the
    receiving box `"NumberOfTrialMolecules"` complete molecules are grown and
    one is selected with probability proportional to its weight; in the
    donating box the transferred molecule is retraced and $M-1$ reference
    molecules are grown into the box without it. Each box includes its own
    Ewald Fourier, tail, bond-dipole and polarization changes in the weights.
    The acceptance is the ratio of the mean weights times
    $N_B V_A / ((N_A+1) V_B)$. Polarization requires full Ewald in both boxes.

-   `"GibbsSwapCFCMCProbability" : floating-point-number`\
    The relative probability of a Gibbs swap move using the `CFCMC` scheme.
    Not available for the TMMC component under
    `"MonteCarloTransitionMatrix"`: which box holds the shared fractional
    molecule is a biased coordinate the transition matrix does not see.

-   `"WidomProbability" : floating-point-number`\
    The relative probability of a Widom particle-insertion move, which measures
    the chemical potential and relates directly to the Henry coefficient and the
    heat of adsorption.

### Joint particle-number windows for transition-matrix Monte Carlo

Use `MonteCarloTransitionMatrix`. System-wide `MacroStateMinimumNumberOfMolecules` and `MacroStateMaximumNumberOfMolecules` set the bounds for each adsorbate (default 0–100). `MinMacrostate` and `MaxMacrostate` are also accepted. A component setting overrides the corresponding bound. Use one spelling per bound. A single cation supports the legacy scalar system bounds.

Joint windows support single-component integer exchanges through `SwapConventionalProbability`, `SwapProbability`, and `SwapMultiTrialProbability`. The joint matrix tracks particle counts only. It excludes fractional molecules, including those introduced by `CFCMC_SwapProbability`, `CFCMC_CBMC_SwapProbability`, or `LambdaBinIndex`.

System bounds track all adsorbates in component order. Component bounds alone track the named adsorbates; exchanges of untracked species contribute to the diagonal. Start each tracked population within its bounds, counting both loaded and newly created molecules. A binary restart restores bounds, populations and random-number state. For fixed populations, set both bounds to the same value. [Binary-mixture example](../../examples/advanced/2d_nvt_w_calf20/README.md)

`tmmc/tmmc_statistics.txt` reports component IDs, particle numbers and collection-matrix elements (`stay, axis0-, axis0+, axis1-, axis1+, ...`). Each trial contributes to the initial macrostate, including the unbiased acceptance probability of a move rejected at a window boundary. Use these elements to reconstruct macrostate probabilities. The histogram and mean energy use the retained configuration; `lnpi` is the histogram-based estimate. Production starts new statistics. Additional systems use `.s1`, `.s2`, … suffixes. Single-component runs retain the one-dimensional file format.

`SampleTMMCEvery` sets the bias refinement interval during equilibration.
`WriteTMMCEvery` sets the statistics output interval. Both default to
1000 cycles. `UseTMMCBias` controls biasing and `MacroStateUseBias`
overrides it per system. Allow at least one full refinement interval
during equilibration to train a bias.

Production keeps the bias fixed. Each statistics write, including the final
one, reports normalized `lnpi` from all production visits weighted by
`exp(-bias)`. With biasing disabled, the weights are one. Unvisited states
have zero estimated probability, represented by `-1e300` in `lnpi`.
