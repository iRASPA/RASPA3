"""Validate and time direct Ewald and resident bond-dipole dynamics on the requested hardware.

Run from the repository root with --device Direct, Metal, OpenCL or CUDA.
Direct times production gradient updates on CPU. GPU timings are per force evaluation.
Use --irmof or --flexible-irmof for 32 Zn-O dipoles per rigid or mobile
IRMOF-1 unit cell, respectively. The --scaled-14 stress case uses 32 bonded
C1-C2 pairs instead. With --flexible-irmof, add --methane N
for a resident CO2/CH4 mixture. Use --species 2 4 8 16 with --flexible-irmof
to split a fixed CO2 population into separately sampled labels. Use --mfi for rigid MFI.
Combine --scaling with either host to vary the guest population. For a bulk control
without permanent dipoles, add --charges-only. Direct polarization is off for this
control unless explicitly requested with --direct-polarization on or both. Each invocation
checks that the real backend executed, then times permanent and polarized CO2
in a periodic box and in a rigid MFI host with framework dipoles. To test the
mixed chain instead use --mixed-group Rigid or --mixed-group Flexible with
--molecules 4 (or 0 for an empty host). Use --npt or --nptpr to vary the cell.
Add --fixed to keep the first site at constant fractional coordinates.
Use --unit-cells 2 2 2 for eight chains, with independent groups in each replica.
--fixed-bond holds both endpoints of the first bond fixed. --six-axes
uses the six edges of a tetrahedron of fixed sites. --restart checks
a binary checkpoint against the uninterrupted trajectory. --profile-setup
measures launch to creation of the output directory and checkpoint size
on macOS or Linux. --stability runs
all four ensembles and checks drift and restarts for each. Add --check-replay
to exercise both neighbor list expiry paths. Use --max-charge-delta with
--charges-only and --baseline-exe to compare short trajectories.
"""
import argparse
import json
import math
import os
import sys
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples/basic/12_mc_henry_coefficient_of_co2_n2_methane_in_mfi"
CHAIN = ROOT / "examples/basic/22_md_mixed_framework_fixed_flexible"
IRMOF = ROOT / "examples/non_basic/1_mc_adsorption_binary_mixture_co2_ch4_in_irmof_1"
FLEXIBLE_IRMOF = ROOT / "examples/non_basic/11_flexible_irmof_1_variable_cell_minimization"
# Nearest central oxygen of each Zn4O cluster, in the expanded CIF atom order.
OXYGEN = (34, 33, 35, 32, 37, 39, 38, 36, 32, 35, 33, 34, 32, 34, 35, 33,
          32, 33, 34, 35, 36, 39, 37, 38, 36, 38, 39, 37, 36, 37, 38, 39)


def execute(exe, directory, memory=None, profile_setup=False):
    started = time.perf_counter()
    # wait4 reports one process, unlike the cumulative RUSAGE_CHILDREN.
    # A file keeps a verbose run from blocking on a full pipe while we wait.
    with tempfile.TemporaryFile() as log, subprocess.Popen(
            [exe.resolve()], cwd=directory, stdout=log, stderr=subprocess.STDOUT) as p:
        if memory is not None and hasattr(os, "wait4") and sys.platform in ("darwin", "linux"):
            if profile_setup:
                # The driver opens output after input parsing and framework construction.
                while not (directory / "output").exists():
                    pid, status, usage = os.wait4(p.pid, os.WNOHANG)
                    if pid:
                        break
                    time.sleep(0.001)
                else:
                    memory["time_to_output_s"] = time.perf_counter() - started
                    _, status, usage = os.wait4(p.pid, 0)
            else:
                _, status, usage = os.wait4(p.pid, 0)
            p.returncode = os.waitstatus_to_exitcode(status)
            memory["max_process_rss_bytes"] = usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
        if p.wait():
            log.seek(max(0, log.tell() - 1600))
            raise RuntimeError(f"{exe} failed ({p.returncode})\n{log.read().decode(errors='replace')}")
    if profile_setup and "time_to_output_s" not in memory:
        raise RuntimeError("The simulation exited before output creation could be timed")
    return next((directory / "output").glob("output*.txt")).read_text()


def samples(report):
    """Instantaneous cell, potential, kinetic and conserved energy at each production print."""
    records = {}
    chunks = re.split(r"^Current cycle: (\d+) out of \d+", report, flags=re.MULTILINE)
    for cycle, chunk in zip(chunks[1::2], chunks[2::2], strict=True):
        matrix = chunk.split("Box:", 1)[1].splitlines()[:3]
        values = [float(x) for line in matrix for x in line.split()[:3]]
        for name in ("Potential", "Kinetic", "Conserved"):
            values.append(float(re.search(rf"^{name} energy:\s+(\S+)", chunk, re.MULTILINE)[1]))
        if len(values) != 12 or not all(map(math.isfinite, values)) or int(cycle) in records:
            raise RuntimeError(f"Invalid production sample at {cycle}")
        records[int(cycle)] = values
    return records


def check_drift(report, cycles, limit, label):
    """Require one drift reading per production print, also checking equilibration if present."""
    chunks = re.split(r"^Current cycle: (\d+) out of \d+", report, flags=re.MULTILINE)
    if list(map(int, chunks[1::2])) != list(cycles) or not cycles:
        raise RuntimeError(f"{label} missing or out-of-order production samples")
    pattern = r"^Drift:\s+(\S+) Average drift:"
    readings = [("equilibration", abs(float(x))) for x in re.findall(pattern, chunks[0], re.MULTILINE)]
    for cycle, chunk in zip(cycles, chunks[2::2], strict=True):
        values = re.findall(pattern, chunk, re.MULTILINE)
        if len(values) != 1:
            raise RuntimeError(f"{label} expected one drift reading at cycle {cycle}")
        readings.append((cycle, abs(float(values[0]))))
    peak = max(x for _, x in readings)
    for cycle, x in readings:
        if not math.isfinite(x) or x > limit:
            raise RuntimeError(f"{label} drift {x:g} at {cycle} (limit {limit:g}, peak {peak:g})")
    return peak


def check_direct_polarization(directory, components, host):
    output, = (directory / "output").glob("output*.json")
    energy = json.loads(output.read_text())["properties"]["averageEnergies"]
    totals = energy["polarizationEnergy"]["block"]
    if not totals or not all(math.isfinite(total) and total < 0 for total in totals):
        raise RuntimeError(f"Expected negative direct polarization energies in {directory}, got {totals}")
    rows = energy["directPolarizationByTarget"]
    names = {component["Name"] for component in components}
    if set(rows) != names:
        raise RuntimeError(f"Missing direct polarization targets in {directory}")
    for target, row in rows.items():
        if set(row["fromComponent"]) != names:
            raise RuntimeError(f"Missing sources for {target}")
        sources = list(row["fromComponent"].values())
        if host:
            sources.append(row["framework"])
        for total, *parts in zip(row["total"]["block"], *(item["block"] for item in sources), strict=True):
            if not math.isclose(sum(parts), total, rel_tol=1.e-6, abs_tol=1.e-7):
                raise RuntimeError(f"Direct polarization sources for {target} sum to {sum(parts)}, expected {total}")
    for total, *parts in zip(totals, *(row["total"]["block"] for row in rows.values()), strict=True):
        if not math.isclose(sum(parts), total, rel_tol=1.e-5, abs_tol=1.e-7):
            raise RuntimeError(f"Direct polarization targets sum to {sum(parts)}, expected {total}")


def verify_restart(exe, directory, cfg, original):
    # The checkpoint is written after completing the indicated number of steps.
    # By default replay a short tail to limit chaotic divergence.
    checkpoint = cfg["WriteBinaryRestartEvery"]
    steps = cfg["NumberOfProductionCycles"]
    resumed = directory / "resumed"
    resumed.mkdir()
    for path in directory.iterdir():
        if path.suffix in (".cif", ".json"):
            shutil.copyfile(path, resumed / path.name)
    shutil.copyfile(directory / "restart_data.bin", resumed / "source.bin")
    deck = dict(cfg, RestartFromBinaryFile=True, BinaryRestartFileName="source.bin")
    (resumed / "simulation.json").write_text(json.dumps(deck))
    report = execute(exe, resumed)
    counts = re.findall(r"resident MD steps:\s+(\d+)", report)
    resident = cfg.get("Resident", False)
    if resident and ("rebuilt after the binary restart" not in report or not counts or int(counts[-1]) != steps - checkpoint):
        raise RuntimeError(f"Missing resumed resident run of {steps - checkpoint} steps: {counts}")
    expected, actual = samples(original), samples(report)
    cycles = list(range(0, steps, cfg["PrintEvery"]))
    if list(expected) != cycles or list(actual) != [c for c in cycles if c >= checkpoint] or not actual:
        raise RuntimeError(f"Unexpected restart sample sequence: {list(actual)}")
    mesh = r"particle-mesh Ewald on the device: mesh (\d+ x \d+ x \d+)"
    before, after = re.findall(mesh, original), re.findall(mesh, report)
    if resident and (not before or not after or before[-1] != after[-1]):
        raise RuntimeError(f"Restart changed the production mesh from {before} to {after}")
    error, cycle, index, x, y = max(
        (abs(x - y) / max(1., abs(y)), c, i, x, y) for c in actual
        for i, (x, y) in enumerate(zip(actual[c], expected[c], strict=True)))
    if error > 1.e-4:
        raise RuntimeError(f"Restart discrepancy {error} at cycle {cycle}, entry {index}: {x} vs {y}")
    return error, report


def run(args, exe, device, host, direct_polarization, molecules, trajectory=None):
    example = IRMOF if args.irmof else EXAMPLE
    ff = json.loads((example / "force_field.json").read_text())
    if args.mixed_group or args.flexible_irmof:
        source = CHAIN if args.mixed_group else FLEXIBLE_IRMOF
        host_ff = json.loads((source / "force_field.json").read_text())
        if args.mixed_group:
            for atom, charge in zip(host_ff["PseudoAtoms"], (0.25, -0.10, -0.15), strict=True):
                atom["charge"] = charge
            if args.six_axes:
                for name in ("C4", "C5"):
                    host_ff["PseudoAtoms"].append(dict(host_ff["PseudoAtoms"][0], name=name, charge=0.0))
                    host_ff["SelfInteractions"].append(dict(host_ff["SelfInteractions"][0], name=name))
        for key in ("PseudoAtoms", "SelfInteractions"):
            host_ff[key].extend(site for site in ff[key] if site["name"].endswith("_co2"))
        ff = host_ff
    ff.pop("CutOffVDW", None)
    ff.update(CutOffCoulomb=9., CutOffFrameworkVDW=args.framework_cutoff,
              CutOffMoleculeVDW=args.molecule_cutoff, EwaldPrecision=1.e-9)
    for atom in ff["PseudoAtoms"]:
        if not atom.get("framework"):
            atom["polarizability"] = 0.5
    mol = json.loads((example / "CO2.json").read_text())
    if not args.charges_only:
        mol["BondDipoles"] = [[0, 1, 0.35], [1, 2, -0.15]]
    system = dict(ExternalTemperature=320., ChargeMethod="Ewald", TimeStep=0.0001, Ensemble=args.ensemble,
                  ComputePolarization=direct_polarization or args.mutual_polarization)
    if args.mutual_polarization:
        ff["TholeDamping"] = 0.39
        system.update(PolarizationModel="Mutual", PolarizationTolerance=1.e-10 if device == "Direct" else 1.e-6)
    elif not args.charges_only or direct_polarization:
        system.update(OmitInterPolarization=args.guest_field == "none",
                      UseEwaldGuestPolarization=direct_polarization and args.guest_field == "ewald")
    if args.mixed_group:
        system.update(Type="Framework", Name="chain", NumberOfUnitCells=args.unit_cells,
                      FrameworkType="Flexible", FrameworkDefinition="host.json")
    elif args.irmof:
        system.update(Type="Framework", Name="IRMOF-1", NumberOfUnitCells=args.unit_cells,
                      FrameworkDefinition="host.json", HeliumVoidFraction=0.8)
        if args.flexible_irmof:
            system.update(FrameworkType="Flexible", HeliumVoidFraction=0.81)
    elif host:
        system.update(Type="Framework", Name="MFI_SI", NumberOfUnitCells=args.unit_cells,
                      FrameworkDefinition="host.json", HeliumVoidFraction=0.3)
    else:
        system.update(Type="Box", BoxLengths=[max(28., 7. * molecules ** (1/3))] * 3)
    if args.ensemble in ("NPT", "NPTPR"):
        system.update(ExternalPressure=1.e5, BarostatCoupling="Molecular")
        if args.ensemble == "NPTPR":
            system["CellType"] = "Regular"
    cfg = dict(SimulationType="MolecularDynamicsSpatialDecomposition", PairDevice=device,
               Resident=True, PPPMMeshSpacing=args.mesh_spacing, PPPMInterpolationOrder=6, NumberOfThreads=2,
               NumberOfInitializationCycles=args.initialization, NumberOfEquilibrationCycles=10,
               NumberOfProductionCycles=args.steps, PrintEvery=max(1, args.steps // 10),
               Systems=[system], RandomSeed=712, Components=[dict(Name="CO2", TranslationProbability=0.5,
               RotationProbability=0.5, CreateNumberOfMolecules=molecules)])
    if args.check_replay:
        cfg.update(VerletSkin=0.4, PruneSkin=0.1)
    if args.sample_every:
        # The driver samples ten times per block, capped at PrintEvery. Vary
        # only the block count so both builds print and download equally often.
        cfg["NumberOfBlocks"] = args.steps // (10 * args.sample_every)
    if not molecules:
        cfg["Components"] = []
        cfg["NumberOfInitializationCycles"] = 0
    if args.species:
        # Keep atoms, moments and interactions fixed as the energy matrix grows.
        per_label, extra = divmod(molecules, args.labels)
        cfg["Components"] = [dict(cfg["Components"][0], Name=f"CO2_{i}",
                                  CreateNumberOfMolecules=per_label + int(i < extra)) for i in range(args.labels)]
    if args.methane:
        cfg["Components"].append(dict(Name="methane", TranslationProbability=1.0,
                                      CreateNumberOfMolecules=args.methane))
    if args.restart or args.profile_setup:
        cfg["WriteBinaryRestartEvery"] = args.steps - args.restart_tail
        cfg["PrintEvery"] = min(25, max(1, args.steps // 20))
    restart_error = None
    if device == "Direct":
        cfg["SimulationType"] = "MolecularDynamics"
        for key in ("PairDevice", "Resident", "PPPMMeshSpacing", "PPPMInterpolationOrder"):
            del cfg[key]
    else:
        # The error metrics below require a direct reference even above the default size limit.
        cfg["ValidateForceEngine"] = True
    with tempfile.TemporaryDirectory() as work:
        d = Path(work)
        if args.mixed_group:
            cfg["VerletSkin"] = 0.8
            shutil.copy(CHAIN / "chain.cif", d)
            definition = json.loads((CHAIN / "framework.json").read_text())
            if args.ensemble in ("NPT", "NPTPR") and not args.fixed:
                definition["Groups"][0]["Type"] = "Flexible"
            definition["Groups"][1]["Type"] = args.mixed_group
            if args.fixed_bond:
                definition["Groups"][0]["Atoms"] = [0, 1]
                definition["Groups"][1]["Atoms"] = [2]
            definition["BondDipoles"] = [[0, 1, 0.2], [1, 2, -0.1]]
            if args.six_axes:
                # The six edges of a tetrahedron have distinct directions under shear.
                with (d / "chain.cif").open("a") as out:
                    out.write("\nC4 C 0.37 0.71 0.50\nC5 C 0.39 0.55 0.72\n")
                definition["Groups"][0]["Atoms"].extend([3, 4])
                definition["BondDipoles"].extend([[0, 3, 0.1], [1, 3, -0.12], [0, 4, -0.1],
                                                   [1, 4, 0.12], [3, 4, 0.15]])
            # Group indices span the supercell. BondDipoles uses unit-cell indices and
            # RASPA replicates the moments after sorting the atoms by group type.
            atoms_per_cell = sum(len(group["Atoms"]) for group in definition["Groups"])
            definition["Groups"] = [
                dict(group, Atoms=[index + replica * atoms_per_cell for index in group["Atoms"]])
                for replica in range(math.prod(args.unit_cells)) for group in definition["Groups"]
            ]
            (d / "host.json").write_text(json.dumps(definition))
        elif args.irmof:
            source = FLEXIBLE_IRMOF if args.flexible_irmof else IRMOF
            shutil.copy(source / "IRMOF-1.cif", d)
            if args.methane:
                shutil.copy(IRMOF / "methane.json", d)
            definition = json.loads((source / "framework.json").read_text()) if args.flexible_irmof else dict(Type="Rigid")
            if args.scaled_14:
                definition.update(Intra14VanDerWaalsScalingValue=0.5, Intra14ChargeChargeScalingValue=0.75)
                # Scaling can separate the nonbonded Zn and O by >10 Å, putting
                # a point dipole in the pore with no repulsive core. The first
                # 32 C1-C2 pairs in expanded CIF order have harmonic bonds.
                definition["BondDipoles"] = [[136 + i, 184 + i, 0.3] for i in range(len(OXYGEN))]
            else:
                definition["BondDipoles"] = [[zn, oxygen, 0.3] for zn, oxygen in enumerate(OXYGEN)]
            (d / "host.json").write_text(json.dumps(definition))
        elif host:
            shutil.copy(EXAMPLE / "MFI_SI.cif", d)
            (d / "host.json").write_text(json.dumps(dict(Type="Rigid", BondDipoles=[
                [0, 96, 0.6], [8, 96, -0.25], [8, 104, -0.5]])))
        for name, value in (("force_field", ff), ("CO2", mol), ("simulation", cfg)):
            (d / (name + ".json")).write_text(json.dumps(value))
        if args.species:
            for label in cfg["Components"]:
                shutil.copyfile(d / "CO2.json", d / (label["Name"] + ".json"))
        memory = {}
        report = execute(exe, d, memory, args.profile_setup)
        if args.profile_setup or args.restart:
            memory["checkpoint_bytes"] = (d / "restart_data.bin").stat().st_size
        if trajectory is not None:
            trajectory.update(samples(report))
            if list(trajectory) != list(range(0, args.steps, cfg["PrintEvery"])):
                raise RuntimeError("Missing charge-only trajectory samples")
        if args.fixed_bond and args.ensemble in ("NPT", "NPTPR") and exe == args.exe:
            label = "1 axis"
            if args.six_axes:
                label = "isotropic tensor" if args.ensemble == "NPT" else "6 axes"
            meshes = re.findall(r"particle-mesh Ewald on the device: mesh (\d+) x (\d+) x (\d+)", report)
            if not meshes:
                raise RuntimeError("Missing device mesh")
            nx, ny, nz = map(int, meshes[-1])
            cache_bytes = nx * ny * (nz // 2 + 1) * 8 * (7 if args.six_axes else 2)
            expected = (f"cached fixed bond spectra: {label}," if cache_bytes <= 128 * 1024**2
                        else "fixed bond correction: live mesh solve")
            if expected not in report:
                raise RuntimeError(f"Expected {expected}")
        if args.restart:
            restart_error, resumed = verify_restart(exe, d, cfg, report)
        if args.mutual_polarization:
            for directory in ([d, d / "resumed"] if args.restart else [d]):
                output, = (directory / "output").glob("output*.json")
                data = json.loads(output.read_text())
                if device != "Direct" and "resident mutual polarization PCG" not in (report if directory == d else resumed):
                    raise RuntimeError(f"No resident mutual polarization solver in {directory}")
                stats = data["mutualPolarization"]
                if not 0 <= stats["lastRelativeResidual"] <= system["PolarizationTolerance"]:
                    raise RuntimeError(f"Unconverged mutual polarization in {directory}")
                if molecules:
                    totals = data["properties"]["averageEnergies"]["polarizationEnergy"]["block"]
                    if not stats["maximumIterations"] or not totals or not all(math.isfinite(x) and x < 0 for x in totals):
                        raise RuntimeError(f"Missing mutual polarization in {directory}")
                if directory == d:
                    memory["pcg_mean_iterations"] = stats["averageIterations"]
                    memory["max_pcg_iterations"] = stats["maximumIterations"]
        if ((args.flexible_irmof or args.charges_only) and device != "Direct"
                and direct_polarization and molecules and exe == args.exe):
            check_direct_polarization(d, cfg["Components"], host)
            if args.restart:
                check_direct_polarization(d / "resumed", cfg["Components"], host)
    if host:
        per_cell = len(OXYGEN) if args.irmof else 3
        if args.mixed_group:
            per_cell = 6 if args.six_axes else int(args.fixed_bond)
        expected = per_cell * math.prod(args.unit_cells)
        kind = "mobile" if args.flexible_irmof else "fixed"
        if expected and not re.search(rf"{kind} bond dipoles:\s+{expected}\b", report):
            raise RuntimeError(f"Expected {expected} {kind} framework dipoles")
        if args.flexible_irmof and device != "Direct":
            total = expected + 2 * molecules
            if not re.search(rf"\b{total} bond dipoles on the device", report):
                raise RuntimeError(f"Expected {total} resident bond dipoles")
            atoms = 424 * math.prod(args.unit_cells) + 3 * molecules + args.methane
            bonded = re.search(r"bonded terms on the device: \d+ molecules, (\d+) bonded", report)
            if f"device list: {atoms} atoms in" not in report or not bonded:
                raise RuntimeError(f"Expected {atoms} resident atoms with framework bonded terms")
            if exe == args.exe and "energy decomposition: resident guest FFT" not in report:
                raise RuntimeError("Missing resident framework energy sampling")
            if exe == args.exe:
                count = len(cfg["Components"])
                # Methane has neither charge nor a permanent dipole.
                transforms = count - int(bool(args.methane))
                if direct_polarization and args.guest_field == "ewald":
                    # Every guest type in this benchmark is polarizable.
                    transforms += count
                spectra = max(0, transforms - 1)
                if f"({count} occupied components), {transforms} transforms, {spectra} extra spectra" not in report:
                    raise RuntimeError("Unexpected component or FFT count in resident sampling")
            # IRMOF-1 has 384 bonds, 576 bends, 768 torsions and 192 impropers per cell.
            # Unscaled nonbonded pairs must stay on the ordinary GPU neighbour list.
            # Each scaled pair adds a Lennard-Jones and a Coulomb term.
            cells = math.prod(args.unit_cells)
            special = 1320 * cells if args.scaled_14 else 0
            if args.scaled_14 and exe == args.exe and f", {special} special pairs)" not in report:
                raise RuntimeError(f"Expected {special} scaled framework pairs")
            if exe == args.exe and int(bonded[1]) != 1920 * cells + 2 * special:
                raise RuntimeError(f"Unexpected number of explicit GPU terms: {bonded[1]}")
    if args.charges_only and device != "Direct":
        # Direct polarization uses the same device kernels with zero permanent moments.
        for log in (report, resumed) if args.restart else (report,):
            counts = re.findall(r"(\d+) bond dipoles on the device", log)
            polarized = direct_polarization or args.mutual_polarization
            if polarized and not counts:
                raise RuntimeError("Missing device polarization kernels in the bulk charge control")
            if any(map(int, counts)) or (not polarized and (counts or "resident guest FFT" in log)):
                raise RuntimeError("Unexpected permanent dipoles or sampling in the bulk charge control")
    cycles = range(0, args.steps, cfg["PrintEvery"])
    label = f"{device} host={host} direct_polarization={direct_polarization} {args.ensemble}"
    if restart_error is not None:
        label += f" (restart discrepancy {restart_error:g})"
    drift = check_drift(report, cycles, args.max_drift, label + " uninterrupted")
    if restart_error is not None:
        tail = [c for c in cycles if c >= cfg["WriteBinaryRestartEvery"]]
        memory["max_resumed_drift"] = check_drift(resumed, tail, args.max_drift, label + " resumed")
    _, marker, production = report.partition("Production run CPU timings of the MD simulation")
    if not marker or f"Current cycle: 0 out of {args.steps}" not in report:
        raise RuntimeError("Missing production trajectory")

    def ms_per_step(label):
        timing = re.search(rf"{label}:\s+(\S+) \[s\]", production)
        if not timing or not 0 < float(timing[1]) < math.inf:
            raise RuntimeError(f"Missing or invalid production timing for {label}")
        return 1000 * float(timing[1]) / args.steps

    if device == "Direct":
        if restart_error is not None:
            memory["max_restart_error"] = restart_error
        return dict(**memory, median_ms=ms_per_step("Update Gradients"), max_sampled_drift=drift,
                    sampling_ms=ms_per_step("Energy/pressure sampling"), production_ms=ms_per_step("Total Simulation Time"))
    steps = re.findall(r"resident MD steps:\s+(\d+)", report)
    if not steps or int(steps[-1]) < args.steps:
        raise RuntimeError(f"{device} did not complete the resident trajectory")
    times = re.findall(r"per force evaluation:\s+(\S+) \[ms\]", report)
    energies = re.findall(r"potential energy\s+engine\s+(\S+) exact\s+(\S+)", report)
    gradients = re.findall(r"gradients\s+rms difference (\S+), maximum difference \S+, rms gradient (\S+)", report)
    if not times or not energies or len(gradients) != len(energies):
        raise RuntimeError("Missing engine timing or direct Ewald validation")
    dt = float(times[-1])
    errors = []
    for (actual, ref), (delta, rms) in zip(energies, gradients):
        errors.append((abs(float(actual) - float(ref)) / max(1., abs(float(ref))),
                       float(delta) / max(1., float(rms))))
    if not 0 < dt < math.inf or any(not 0 <= x < 1.e-3 for row in errors for x in row):
        raise RuntimeError(f"{label} ms={dt} relative errors={errors}")
    rebuilds = re.findall(r"neighbour-list rebuilds:\s+(\d+)", report)
    rebuild_time = re.findall(r"^\s*rebuilds:\s+(\S+) \[s\]", report, re.MULTILINE)
    if not rebuilds or not rebuild_time:
        raise RuntimeError("Missing neighbor list timing")
    peaks = re.findall(r"peak device buffers:\s+(\d+) bytes", report)
    if peaks:
        memory["max_device_buffer_bytes"] = max(map(int, peaks))
    allocated = re.findall(r"sampled device allocation peak: (\d+) bytes", report)
    if allocated:
        memory["max_sampled_device_allocated_bytes"] = max(map(int, allocated))
    result = dict(**memory, median_ms=dt, max_relative_energy_error=max(e for e, _ in errors),
                  max_relative_gradient_error=max(g for _, g in errors), max_sampled_drift=drift,
                  rebuilds=int(rebuilds[-1]), rebuild_ms_per_step=1000 * float(rebuild_time[-1]) / int(steps[-1]))
    replay = re.findall(r"resident list reuse:\s+(\d+) accepted, (\d+) rebuild replays, (\d+) prune replays", report)
    if replay:
        result.update(zip(("accepted_reuse", "rebuild_replays", "prune_replays"), map(int, replay[-1]), strict=True))
    if args.check_replay and exe == args.exe and (not replay or min(map(int, replay[-1])) == 0):
        raise RuntimeError(f"Expected accepted reuse, rebuild and prune replays for {device} {args.ensemble}: {replay}")
    mesh = re.findall(r"particle-mesh Ewald on the device: mesh (\d+) x (\d+) x (\d+)", report)
    if mesh:
        result.update(zip(("mesh_x", "mesh_y", "mesh_z"), map(int, mesh[-1]), strict=True))
    scratch = re.findall(r"(\d+) FFT batches, (\d+) bytes for extra grids and product partials", report)
    if scratch:
        result["fft_batches"], result["grid_and_partial_bytes"] = map(int, scratch[-1])
    if args.flexible_irmof or args.charges_only:
        result["production_ms"] = ms_per_step("Total Simulation Time")
    if args.flexible_irmof:
        result.update(sampling_ms=ms_per_step("Energy/pressure sampling"), explicit_gpu_terms=int(bonded[1]))
    stages = re.findall(r"device mesh stages \(sampled, ms\): spreading (\S+), forward FFTs with the conversion "
                        r"(\S+), influence (\S+), backward FFTs (\S+), interpolation (\S+)", report)
    if stages:
        for name, value in zip(("spread", "forward_fft", "influence", "backward_fft", "interpolation"),
                               stages[-1], strict=True):
            result[f"sampled_{name}_ms"] = float(value)
    field = re.findall(r"direct polarization including reaction mesh \(sampled, ms\): (\S+)", report)
    if field:
        result["sampled_direct_polarization_ms"] = float(field[-1])
    polarization_stage = "mutual_polarization" if args.mutual_polarization else "direct_polarization"
    profiles = re.findall(r"device stages \(sampled, ms\): pairs (\S+), mesh (\S+), (?:direct|mutual) polarization (\S+), "
                          r"bonded (\S+), dipole forces (\S+)", report)
    if profiles:
        names = ("pairs", "mesh", polarization_stage, "bonded", "dipole_forces")
        for name, value in zip(names, profiles[-1], strict=True):
            result[f"device_{name}_ms"] = float(value)
    elif args.profile_gpu and exe == args.exe:
        raise RuntimeError("Missing GPU profile")
    detail = re.findall(r"dipole stages \(sampled, ms\): (.+)", report)
    if detail:
        for entry in detail[-1].split(", "):
            name, value = entry.rsplit(" ", 1)
            result[f"dipole_{name.replace(' ', '_')}_ms"] = float(value)
        for stage, names in ((polarization_stage, ("host_field", "probes", "field", "spread", "forward", "influence",
                                             "backward", "reaction")), ("dipole_forces", ("host_forces", "pairs", "gather"))):
            if abs(sum(result[f"dipole_{key}_ms"] for key in names) - result[f"device_{stage}_ms"]) > 0.00001:
                raise RuntimeError(f"Inconsistent GPU stage timings for {stage}")
    elif args.profile_gpu and exe == args.exe and "bond dipoles on the device" in report:
        raise RuntimeError("Missing dipole profile")
    readback = re.findall(r"force partials: (\d+) bytes to (\d+) bytes in one read", report)
    if readback:
        result["force_partial_bytes"], result["force_readback_bytes"] = map(int, readback[-1])
    for name, label in (("diagnostic_replay", "diagnostic replay wall time"), ("force_wait", "wait for the device")):
        values = re.findall(rf"{label}:\s+(\S+) \[s\]", report)
        evaluations = re.findall(r"force evaluations:\s+(\d+)", report)
        if values and evaluations and int(evaluations[-1]):
            result[f"{name}_ms"] = 1000 * float(values[-1]) / int(evaluations[-1])
    sampling = re.findall(r"component sampling \(ms/call\): submit (\S+), wait (\S+), collect (\S+), "
                          r"real-space readback (\d+) bytes", report)
    if sampling:
        for name, value in zip(("submit", "wait", "collect"), sampling[-1][:3], strict=True):
            result[f"component_{name}_ms"] = float(value)
        result["component_readback_bytes"] = int(sampling[-1][3])
    stages = re.findall(r"component reciprocal stages \(sampled, ms\): spread and FFTs (\S+), products (\S+)", report)
    if stages:
        result["component_fft_ms"], result["component_products_ms"] = map(float, stages[-1])
    if restart_error is not None:
        result["max_restart_error"] = restart_error
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", choices=["Direct", "Metal", "OpenCL", "CUDA"], nargs="+", required=True)
    parser.add_argument("--exe", type=Path, default=ROOT / "build/app/raspa3")
    parser.add_argument("--initialization", type=int, help="MC cycles before MD (4, or 0 for mutual polarization)")
    parser.add_argument("--mutual-polarization", action="store_true", help="self-consistent polarization with Thole damping")
    parser.add_argument("--steps", type=int, help="production steps (200, or 10000 with --stability)")
    parser.add_argument("--sample-every", type=int, metavar="N",
                        help="sample the resident energy matrix every N steps (requires whole blocks of ten samples)")
    parser.add_argument("--repeats", type=int, help="timing repeats (3, or 1 with --stability)")
    parser.add_argument("--framework-cutoff", type=float, default=9., help="framework VDW cutoff in Angstrom")
    parser.add_argument("--molecule-cutoff", type=float, default=9., help="guest VDW cutoff in Angstrom")
    parser.add_argument("--guest-field", choices=["ewald", "real", "none"], default="ewald",
                        help="guest sources of direct polarization, in addition to the full framework field")
    parser.add_argument("--direct-polarization", choices=["off", "on", "both"],
                        help="select direct polarization (default both, off for --charges-only)")
    parser.add_argument("--molecules", type=int, help="CO2 population (default 4 for mixed groups, 32 otherwise)")
    parser.add_argument("--methane", type=int, default=0, help="add this many CH4 molecules to mobile IRMOF-1")
    parser.add_argument("--species", type=int, nargs="+", metavar="K",
                        help="divide the mobile IRMOF-1 CO2 population into K labelled species")
    cases = parser.add_mutually_exclusive_group()
    cases.add_argument("--charges-only", action="store_true", help="bulk CO2 without permanent bond dipoles")
    cases.add_argument("--irmof", action="store_true")
    cases.add_argument("--flexible-irmof", action="store_true", help="use fully mobile IRMOF-1 with Zn-O dipoles")
    cases.add_argument("--mfi", action="store_true")
    cases.add_argument("--mixed-group", choices=["Rigid", "Flexible"],
                       help="benchmark a fixed site joined to this mobile group in a 20 Å cell")
    parser.add_argument("--unit-cells", type=int, nargs=3, metavar=("NX", "NY", "NZ"),
                        help="framework replicas (default 2 2 2 for MFI, 1 1 1 otherwise)")
    parser.add_argument("--scaling", type=int, nargs="+", metavar="N",
                        help="run these populations in a box, or in the selected framework")
    ensembles = parser.add_mutually_exclusive_group()
    ensembles.add_argument("--nvt", action="store_true", help="use a Nosé-Hoover thermostat")
    ensembles.add_argument("--stability", action="store_true", help="check all four ensembles and restarts")
    parser.add_argument("--check-replay", action="store_true",
                        help="use 0.4/0.1 Å skins and require both rebuild and pruning replays")
    parser.add_argument("--scaled-14", action="store_true",
                        help="stress IRMOF-1 with C1-C2 dipoles, 1-4 VDW ×0.5 and Coulomb ×0.75")
    parser.add_argument("--profile-setup", action="store_true",
                        help="measure time to output creation and size of one binary checkpoint")
    parser.add_argument("--restart", action="store_true", help="check binary restart continuation")
    parser.add_argument("--restart-tail", type=int, metavar="N",
                        help="restart and compare the final N steps (default up to 200)")
    parser.add_argument("--six-axes", action="store_true", help="add six fixed bond directions with --mixed-group Flexible")
    parser.add_argument("--fixed-bond", action="store_true", help="fix the first two sites with --mixed-group Flexible")
    ensembles.add_argument("--npt", action="store_true", help="use isotropic NPT with a mobile framework")
    ensembles.add_argument("--nptpr", action="store_true", help="use a flexible cell with a mobile framework")
    parser.add_argument("--fixed", action="store_true", help="keep the first site fixed under the barostat")
    parser.add_argument("--baseline-exe", type=Path, help="alternate against this executable")
    parser.add_argument("--max-charge-delta", type=float,
                        help="compare sampled cell and energies against a short --charges-only baseline trajectory")
    parser.add_argument("--max-drift", type=float, default=math.inf, help="upper bound on sampled relative conserved-energy drift")
    parser.add_argument("--profile-gpu", action="store_true",
                        help="enable synchronous device-stage diagnostics, which perturb throughput")
    parser.add_argument("--mesh-spacing", type=float, default=0.55,
                        help="requested PPPM grid spacing in angstroms (default 0.55)")
    args = parser.parse_args()
    if not all(0 < x < math.inf for x in (args.framework_cutoff, args.molecule_cutoff)):
        parser.error("VDW cutoffs must be finite and positive")
    if args.initialization is None:
        args.initialization = 0 if args.mutual_polarization else 4
    if args.mutual_polarization:
        if (args.initialization or args.guest_field != "ewald"
                or args.direct_polarization not in (None, "off")):
            parser.error("--mutual-polarization requires Direct or resident GPU devices, full Ewald and no MC or direct polarization")
        args.direct_polarization = "off"
    if args.direct_polarization is None:
        args.direct_polarization = "off" if args.charges_only else "both"
    if args.guest_field != "ewald" and args.direct_polarization == "off":
        parser.error("--guest-field requires direct polarization")
    if args.charges_only and args.guest_field == "none":
        parser.error("Bulk direct polarization requires guest sources")
    if not 0 < args.mesh_spacing < math.inf:
        parser.error("--mesh-spacing must be finite and positive")
    if args.profile_gpu:
        os.environ["RASPA_GPU_PROFILE"] = "1"
    args.irmof = args.irmof or args.flexible_irmof
    if args.scaled_14 and not args.flexible_irmof:
        parser.error("--scaled-14 requires --flexible-irmof")
    if args.methane < 0 or (args.methane and not args.flexible_irmof):
        parser.error("--methane requires --flexible-irmof and a nonnegative population")
    if args.steps is None:
        args.steps = 10000 if args.stability else 200
    if args.repeats is None:
        args.repeats = 1 if args.stability else 3
    if args.unit_cells and (not (args.mixed_group or args.irmof or args.mfi) or min(args.unit_cells) < 1):
        parser.error("--unit-cells requires a framework and three positive integers")
    args.unit_cells = args.unit_cells or ([1, 1, 1] if args.mixed_group or args.irmof else [2, 2, 2])
    args.fixed_bond = args.fixed_bond or args.six_axes
    if args.fixed_bond and args.mixed_group != "Flexible":
        parser.error("--fixed-bond and --six-axes require --mixed-group Flexible")
    if args.check_replay and "Direct" in args.device:
        parser.error("--check-replay requires resident devices")
    if args.restart_tail is not None:
        # A second periodic write would overwrite the checkpoint under test.
        if not min(25, max(1, args.steps // 20)) <= args.restart_tail < args.steps / 2:
            parser.error("--restart-tail must cover a sample and be less than half the trajectory")
        args.restart = True
    else:
        args.restart_tail = min(200, args.steps // 2 - 1)
    if args.stability:
        args.restart = True
        if args.max_drift == math.inf:
            args.max_drift = 1.e-3
    if args.sample_every is not None and (not args.flexible_irmof or args.restart or "Direct" in args.device
            or args.sample_every < 1 or args.steps % (10 * args.sample_every) or args.steps < 30 * args.sample_every):
        parser.error("--sample-every requires resident --flexible-irmof, no restarts and at least three whole blocks")
    if args.profile_setup and (args.sample_every or not hasattr(os, "wait4") or sys.platform not in ("darwin", "linux")):
        parser.error("--profile-setup requires macOS or Linux and no --sample-every")
    if (args.restart or args.profile_setup) and args.steps < 40:
        parser.error("Restart checks and setup profiling need at least 40 steps")
    if args.profile_setup and "Direct" in args.device:
        parser.error("Setup profiling needs a resident device")
    if (args.npt or args.nptpr or args.stability) and not (args.mixed_group or args.flexible_irmof):
        parser.error("Pressure control requires --mixed-group or --flexible-irmof")
    if args.fixed and not args.mixed_group:
        parser.error("--fixed requires --mixed-group")
    if args.fixed and (not (args.npt or args.nptpr or args.stability) or "Direct" in args.device):
        parser.error("--fixed requires a resident device and --npt or --nptpr")
    if args.fixed_bond:
        args.fixed = True
        if "Direct" in args.device and (args.npt or args.nptpr or args.stability):
            parser.error("Pressure control with fixed sites needs a resident device")
    if args.molecules is None:
        args.molecules = 4 if args.mixed_group else 32
    if args.max_charge_delta is not None and not (
            args.charges_only and args.baseline_exe and 0 <= args.max_charge_delta < math.inf):
        parser.error("--max-charge-delta needs --charges-only, --baseline-exe and a finite nonnegative limit")
    populations = args.scaling or [args.molecules]
    if args.species and (not args.flexible_irmof or args.methane or
                         min(args.species) < 1 or max(args.species) > min(256, min(populations))):
        parser.error("--species needs --flexible-irmof, no methane and at least one CO2 per species (maximum 256 species)")
    if min(populations) < (0 if args.mixed_group else 1):
        parser.error("Only a mixed framework can have zero molecules")
    if args.initialization < 0 or args.steps < 10 or args.repeats < 1 or not args.max_drift >= 0:
        parser.error("Use at least 10 steps, one repeat and nonnegative initialization and drift limits")
    selected = "NPTPR" if args.nptpr else "NPT" if args.npt else "NVT" if args.nvt else "NVE"
    for args.ensemble in (["NVE", "NVT", "NPT", "NPTPR"] if args.stability else [selected]):
        for molecules in populations:
            for args.labels in args.species or [1]:
                benchmark(args, molecules)


def benchmark(args, molecules):
    hosts = [True] if args.mixed_group or args.irmof or args.mfi else [False] if args.scaling or args.charges_only else [False, True]
    for host in hosts:
        settings = (False, True) if args.direct_polarization == "both" else (args.direct_polarization == "on",)
        for direct_polarization in settings:
            for device in args.device:
                rows, baseline = [], []
                builds = [(args.exe, rows)]
                if args.baseline_exe:
                    builds.insert(0, (args.baseline_exe, baseline))
                for _ in range(args.repeats):
                    reference, current = {}, {}
                    for exe, timings in builds:
                        trace = reference if timings is baseline else current
                        timings.append(run(args, exe, device, host, direct_polarization, molecules,
                                           trace if args.max_charge_delta is not None else None))
                    if args.max_charge_delta is not None:
                        delta = max(abs(x - y) / max(1., abs(y)) for c in current
                                    for x, y in zip(current[c], reference[c], strict=True))
                        if delta > args.max_charge_delta:
                            raise RuntimeError(f"Charge-only trajectory discrepancy {delta} on {device}")
                        rows[-1]["max_charge_delta"] = delta
                    builds.reverse()
                result = dict(device=device, framework=host, direct_polarization=direct_polarization, steps=args.steps,
                              molecules=molecules, repeats=args.repeats, initialization=args.initialization if molecules else 0,
                              ensemble=args.ensemble, framework_cutoff=args.framework_cutoff,
                              molecule_cutoff=args.molecule_cutoff,
                              guest_field=args.guest_field if direct_polarization or args.mutual_polarization else None)
                if args.mutual_polarization:
                    result["mutual_polarization"] = True
                if device != "Direct":
                    result["mesh_spacing"] = args.mesh_spacing
                if args.restart:
                    result["restart_tail"] = args.restart_tail
                if args.charges_only:
                    result["guest_dipoles"] = 0
                if host:
                    result["host"] = "IRMOF-1" if args.irmof else "chain" if args.mixed_group else "MFI"
                    result["unit_cells"] = args.unit_cells
                if args.flexible_irmof:
                    result["framework_dipole_bonds"] = "C1-C2" if args.scaled_14 else "Zn1-O1"
                    result["mobile_framework_dipoles"] = len(OXYGEN) * math.prod(args.unit_cells)
                    if args.scaled_14:
                        result["scaled_14_pairs"] = 1320 * math.prod(args.unit_cells)
                    result["guest_dipoles"] = 2 * molecules
                    result["species"] = args.labels + int(bool(args.methane))
                    result["sample_every"] = args.sample_every or max(1, args.steps // 50)
                    if args.restart:
                        result["sample_every"] = min(25, result["sample_every"])
                    if args.methane:
                        result["methane"] = args.methane
                if args.mixed_group:
                    result["mixed_group"] = args.mixed_group
                    result["fixed_bond"] = args.fixed_bond
                    result["six_axes"] = args.six_axes
                    result["fixed"] = args.fixed or args.ensemble in ("NVE", "NVT")
                for prefix, samples_ in [("", rows), ("baseline_", baseline)]:
                    if not samples_:
                        continue
                    for key in samples_[0]:
                        reduce = max if key.startswith("max_") else statistics.median
                        result[prefix + key] = reduce(row[key] for row in samples_)
                    if len(samples_) > 1:
                        times = [row["median_ms"] for row in samples_]
                        result[prefix + "min_ms"] = min(times)
                        result[prefix + "max_ms"] = max(times)
                        for metric in ("sampling_ms", "production_ms"):
                            if metric in samples_[0]:
                                result[prefix + metric + "_runs"] = [s[metric] for s in samples_]
                if baseline:
                    result["speedup"] = result["baseline_median_ms"] / result["median_ms"]
                    result["baseline_ms"] = result.pop("baseline_median_ms")
                    for metric in ("sampling", "production"):
                        if f"{metric}_ms" in result:
                            result[f"{metric}_speedup"] = result[f"baseline_{metric}_ms"] / result[f"{metric}_ms"]
                            paired = [prev[f"{metric}_ms"] / cur[f"{metric}_ms"]
                                      for prev, cur in zip(baseline, rows, strict=True)]
                            result[f"{metric}_paired_speedup"] = statistics.median(paired)
                            result[f"{metric}_wins"] = sum(ratio > 1 for ratio in paired)
                print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
