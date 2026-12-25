"""Reproducible MC timing and energy-drift checks for charge and bond-dipole paths.

Run python3 tests/benchmark_bond_dipoles.py [--exe build/app/raspa3].
Use --mutual-polarization to measure direct screens, mutual solves and acceptance.
Use --chain-length 16 for single-bead moves on neutral, alternating-charge chains.
Use --baseline-exe PATH to alternate builds on the same host and compare production medians.
Wall times include startup and output.
"""

import argparse
import json
import math
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from typing import NamedTuple


ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples/basic/12_mc_henry_coefficient_of_co2_n2_methane_in_mfi"


class Sample(NamedTuple):
    elapsed: float
    production: float
    drift: float
    peak_rss: int | None
    stages: dict | None = None
    move_times: dict | None = None
    mutual: dict | None = None


def walker_sample(directory, elapsed, peak_rss, walkers, threads, cycles, molecules):
    root = directory / "output"
    summary = json.loads((root / "output.parallel_tmmc.json").read_text())
    setup, output = summary["initialization"], summary["output"]
    if (setup["logicalWalkers"] != walkers or setup["workerThreads"] != threads or
            output["numberOfSteps"] != walkers * cycles * (molecules + 2)):
        raise RuntimeError("Unexpected walker layout or incomplete production")
    seeds, ids, drift = set(), set(), []
    records = list(root.glob("output_*_w*.parallel_tmmc.r*.json"))
    if len(records) != walkers:
        raise RuntimeError(f"Expected {walkers} walker records, got {len(records)}")
    for path in records:
        record = json.loads(path.read_text())
        seeds.add(record["seed"])
        ids.add(record["walkerId"])
        stats = record["output"]
        if record["window"] != [molecules, molecules + 2] or not stats["recomputedEnergies"]["polarization [K]"] < 0:
            raise RuntimeError(f"Unexpected window or inactive polarization in {path.name}")
        drift.extend(abs(stats["drift"][name + " [K]"])
                     for name in ("Total potential energy", "Ewald Fourier", "polarization"))
    if ids != set(range(walkers)) or len(seeds) != walkers or not all(v <= 1.e-6 for v in drift):
        raise RuntimeError(f"Missing or inconsistent walkers {ids}, energy drift in K {drift}")
    return Sample(elapsed, output["cpuTimings"]["production"], max(drift), peak_rss)


def run(exe, molecules, cycles, bonds, polarize, swaps, full_field, chain_length, walkers=None, threads=None,
        warmup_cycles=8, mutual=False):
    ff = json.loads((EXAMPLE / "force_field.json").read_text())
    ff.update(CutOffCoulomb=10.0, CutOffVDW=10.0, EwaldPrecision=1.e-9)
    for atom in ff["PseudoAtoms"]:
        atom["polarizability"] = 0.5
    molecule = json.loads((EXAMPLE / "CO2.json").read_text())
    if bonds:
        molecule["BondDipoles"] = [[0, 1, 1.25], [1, 2, -0.4]]
    length = max(28.0, 7.0 * molecules ** (1 / 3))
    component = dict(Name="CO2", MoleculeDefinition="example_definitions", FugacityCoefficient=1.0,
                     TranslationProbability=0.5, RotationProbability=0.5,
                     ReinsertionProbability=0.5, CreateNumberOfMolecules=molecules)
    if chain_length:
        a, b = "C_co2", "O_co2"
        for atom in ff["PseudoAtoms"]:
            if atom["name"] in (a, b):
                atom["charge"] = 0.05 if atom["name"] == a else -0.05
        for pair in ff["SelfInteractions"]:
            if pair["name"] in (a, b):
                pair["parameters"] = [40.0, 2.5]
        length = max(length, (60.0 * molecules * chain_length) ** (1 / 3))
        component = dict(Name="chain", BeadDisplacementProbability=1.0, CreateNumberOfMolecules=molecules)
        edges = [[i, i + 1] for i in range(chain_length - 1)]
        molecule.update(pseudoAtoms=[[(a, b)[i % 2], [1.54 * i, 0., 0.]] for i in range(chain_length)],
                        Connectivity=edges, Bonds=[[[a, b], "HARMONIC", [5000., 1.54]]],
                        Bends=[[[a, b, a], "HARMONIC", [300., 114.]], [[b, a, b], "HARMONIC", [300., 114.]]],
                        Torsions=[[[a, b, a, b], "TRAPPE", [0., 100., 0., 0.]]], VanDerWaals="auto")
        if bonds:
            molecule["BondDipoles"] = [[i, j, 0.2] for i, j in edges]
    if isinstance(swaps, str):
        component = dict(Name="CO2", MoleculeDefinition="example_definitions", FugacityCoefficient=1.0,
                         CreateNumberOfMolecules=molecules)
        component[swaps] = 1.0
    elif swaps:
        component.update(SwapProbability=0.5, SwapConventionalProbability=0.5)
    # Older charge-only builds accept direct polarization by the framework but have no guest
    # field switches. Use identical input and a nonzero field on both builds.
    host = polarize and not bonds
    box = dict(ExternalTemperature=320, ExternalPressure=5.e5, ChargeMethod="Ewald",
               ComputePolarization=polarize)
    if host:
        box.update(Type="Framework", Name="MFI_SI", NumberOfUnitCells=[2, 2, 2])
    else:
        box.update(Type="Box", BoxLengths=[length]*3)
    if bonds:
        box.update(OmitInterPolarization=False, UseEwaldGuestPolarization=full_field)
    if mutual:
        ff["TholeDamping"] = 0.39
        box.update(PolarizationModel="Mutual", PolarizationTolerance=1.e-10)
    cfg = dict(SimulationType="MonteCarlo", NumberOfProductionCycles=cycles,
               NumberOfInitializationCycles=warmup_cycles // 2,
               NumberOfEquilibrationCycles=warmup_cycles - warmup_cycles // 2,
               PrintEvery=cycles, Systems=[box], Components=[component], RandomSeed=712)
    if walkers:
        # Keep the same narrow window and move count as the worker budget changes.
        # This measures scratch and walker state, not isotherm convergence.
        box.update(ExternalTemperatures=[box.pop("ExternalTemperature")], ExternalPressure=5.e6,
                   MacroStateMinimumNumberOfMolecules=molecules, MacroStateMaximumNumberOfMolecules=molecules + 2)
        component.pop("ReinsertionProbability")
        component.update(SwapConventionalProbability=1.0, CreateNumberOfMolecules=0)
        cfg.update(SimulationType="ParallelTMMC", NumberOfWindows=1, TMMCMinimumWalkersPerWindow=walkers,
                   NumberOfThreads=threads, NumberOfBlocks=3, NumberOfInitializationCycles=0,
                   NumberOfEquilibrationCycles=5, ReweightingPressureRange=[2.e6, 1.e7],
                   ReweightingNumberOfPressures=5)
    with tempfile.TemporaryDirectory() as work:
        directory = Path(work)
        if host:
            shutil.copyfile(EXAMPLE / "MFI_SI.cif", directory / "MFI_SI.cif")
        for name, value in (("force_field", ff), (component["Name"], molecule), ("simulation", cfg)):
            (directory / (name + ".json")).write_text(json.dumps(value))
        start = time.perf_counter()
        peak_rss = None
        with subprocess.Popen([exe], cwd=directory, stdout=subprocess.DEVNULL) as process:
            if hasattr(os, "wait4") and sys.platform in ("darwin", "linux"):
                # Per-child high water mark, including setup and output.
                _, status, usage = os.wait4(process.pid, 0)
                process.returncode = os.waitstatus_to_exitcode(status)
                peak_rss = usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
            if process.wait():
                raise subprocess.CalledProcessError(process.returncode, exe)
        elapsed = time.perf_counter() - start
        if walkers:
            return walker_sample(directory, elapsed, peak_rss, walkers, threads, cycles, molecules)
        output = json.loads(next((directory / "output").glob("output*.json")).read_text())["output"]
        timings = output["cpuTimings"]
        if chain_length:
            stats = output["MCMoveStatistics"]["system"]["chain"]["Bead displacement"]
            if not sum(stats["accepted"]):
                raise RuntimeError("The chain benchmark accepted no bead moves")
        report = next((directory / "output").glob("output*.txt")).read_text()
    rows = [line.split("|") for line in report.splitlines() if "|" in line]
    drift = {}
    for key in ["Total potential energy/", "Ewald Fourier/"] + (["polarization/"] if polarize else []):
        row = next(r for r in rows if r[0].strip().startswith(key))
        actual, expected, difference = map(float, row[1:4])
        if not all(map(math.isfinite, (actual, expected, difference))) or abs(difference) > 1.e-6:
            raise RuntimeError(f"{key} energy drift {difference} K")
        if key == "polarization/" and not swaps and not expected < 0:
            raise RuntimeError("The polarization test has no field")
        drift[key] = abs(difference)
    stages = None
    if isinstance(swaps, str):
        move = "Swap (CFCMC)" if swaps == "CFCMC_SwapProbability" else "Swap (CB/CFCMC)"
        stats = output["MCMoveStatistics"]["system"]["CO2"][move]
        profile = timings["CO2"][move]
        # Older reference builds included lambda polarization in Lambda-Ewald.
        if "Lambda-Polarization" in profile:
            stages = {}
            for i, stage in enumerate(("Insertion", "Deletion", "Lambda")):
                seconds = profile[stage + "-Polarization"]
                if not math.isfinite(seconds) or seconds < 0:
                    raise RuntimeError(f"Invalid {move} {stage} polarization time")
                stages[stage] = dict(attempts=stats["total"][i], accepted=stats["accepted"][i],
                                     polarization_seconds=seconds, ewald_seconds=profile[stage + "-Ewald"])
    move_times = None
    if not isinstance(swaps, str):
        # Older builds charge the separate polarization stage to overhead.
        keys = ("Total", "Ewald", "Polarization", "Overhead")
        move_times = {name: {key: move[key] for key in keys if key in move}
                      for name, move in timings[component["Name"]].items() if "Ewald" in move and "Total" in move}
        if any(not math.isfinite(value) or (key != "Overhead" and value < 0)
               for stages in move_times.values() for key, value in stages.items()):
            raise RuntimeError("Invalid move timing")
    pcg = output["mutualPolarization"] if mutual else None
    if mutual:
        if not (0 <= pcg["accepted"] <= pcg["solves"] <= pcg["screened"]):
            raise RuntimeError(f"Inconsistent delayed acceptance statistics {pcg}")
        if not 0 <= pcg["maximumRelativeResidual"] <= box["PolarizationTolerance"]:
            raise RuntimeError(f"Unconverged mutual solve {pcg}")
    return Sample(elapsed, timings["production"], max(drift.values()), peak_rss, stages, move_times, pcg)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=ROOT / "build/app/raspa3")
    parser.add_argument("--baseline-exe", type=Path, help="reference executable for alternating comparisons")
    parser.add_argument("--molecules", type=int, default=32)
    parser.add_argument("--cycles", type=int, default=30)
    parser.add_argument("--warmup-cycles", type=int, default=8,
                        help="total initialization and equilibration cycles for ordinary MC (default 8)")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--mutual-polarization", action="store_true",
                        help="exercise delayed acceptance with full Ewald and Thole damping")
    parser.add_argument("--fractional", action="store_true", help="time polarized CFCMC and CB/CFCMC swaps only")
    parser.add_argument("--charges-only", action="store_true",
                        help="time charge-only CO2 in a box and with direct polarization by a charged MFI framework")
    parser.add_argument("--ewald-guest", action="store_true",
                        help="also time direct polarization with the full Ewald guest field")
    parser.add_argument("--chain-length", type=int, default=0, help="even chain length for single-bead moves")
    parser.add_argument("--scaling", type=int, nargs="+", metavar="N",
                        help="compare permanent, real and full-field MC at these populations (no swaps)")
    parser.add_argument("--walkers", type=int, nargs="+", metavar="N",
                        help="direct polarization with full Ewald in one ParallelTMMC window with N walkers")
    parser.add_argument("--threads", type=int, help="cap concurrent workers in the walker sweep")
    parser.add_argument("--reciprocal-only", action="store_true",
                        help="time only direct polarization with Ewald at fixed population")
    args = parser.parse_args()
    if args.mutual_polarization and (args.fractional or args.walkers):
        parser.error("Mutual polarization requires ordinary integer-molecule Monte Carlo")
    if args.warmup_cycles < 0 or (args.walkers and args.warmup_cycles != 8):
        parser.error("--warmup-cycles must be nonnegative and applies only to ordinary MC")
    if args.threads is not None and (not args.walkers or args.threads < 1):
        parser.error("--threads requires --walkers and a positive thread count")
    if args.walkers and (min(args.walkers) < 1 or args.cycles < 3 or args.reciprocal_only):
        parser.error("--walkers requires positive counts, at least three cycles and no --reciprocal-only")
    if (args.walkers or args.reciprocal_only) and (args.charges_only or args.chain_length or args.fractional):
        parser.error("Use rigid guests with bond dipoles for the reciprocal polarization sweeps")
    if min(args.cycles, args.repeats, args.molecules) < 1:
        parser.error("--cycles, --repeats and --molecules must be positive")
    if args.fractional and (args.chain_length or args.scaling):
        parser.error("--fractional requires a single population of rigid guests")
    if args.charges_only and (args.chain_length or args.fractional or args.ewald_guest):
        parser.error("--charges-only requires rigid guests and cannot be combined with --fractional or --ewald-guest")
    if args.chain_length and (args.chain_length < 4 or args.chain_length % 2):
        parser.error("--chain-length must be even and at least 4")
    for population in args.scaling or [args.molecules]:
        if population < 1:
            parser.error("Use positive populations")
        for walkers in args.walkers or [None]:
            benchmark(args, population, walkers)


def benchmark(args, population, walkers):
    threads = min(walkers, args.threads or walkers) if walkers else None
    cases = [
        ("charge", False, False, False, False),
        ("permanent", True, False, False, False),
        ("direct_polarization", True, True, False, False),
        ("direct_polarization_swaps", True, True, True, False),
    ]
    if args.ewald_guest or args.scaling:
        cases.extend([("ewald_direct_polarization", True, True, False, True),
                      ("ewald_direct_polarization_swaps", True, True, True, True)])
    if args.fractional:
        cases = [("cfcmc", True, True, "CFCMC_SwapProbability", args.ewald_guest),
                 ("cbcfcmc", True, True, "CFCMC_CBMC_SwapProbability", args.ewald_guest)]
    if args.charges_only:
        cases = [("charge", False, False, False, False), ("charge_host_direct_polarization", False, True, False, False)]
    if walkers or args.reciprocal_only:
        cases = [("walkers" if walkers else "ewald_direct_polarization", True, True, False, True)]
    if args.mutual_polarization:
        cases = [("mutual_polarization", not args.charges_only, True, False, True)]
        if not args.reciprocal_only:
            cases.append(("mutual_polarization_swaps", not args.charges_only, True, True, True))
    for name, bonds, polarize, swaps, full_field in cases:
        if args.scaling and not args.charges_only and (swaps or not bonds):
            continue
        if args.chain_length and swaps:
            continue
        runs, baseline = [], []
        builds = [(args.exe, runs)]
        if args.baseline_exe:
            builds.insert(0, (args.baseline_exe, baseline))
        for _ in range(args.repeats):
            for exe, samples in builds:
                samples.append(run(exe.resolve(), population, args.cycles, bonds, polarize, swaps,
                                   full_field, args.chain_length, walkers, threads, args.warmup_cycles, args.mutual_polarization))
            builds.reverse()
        production = statistics.median(row.production for row in runs)
        result = dict(case=name, initial_molecules=population, cycles=args.cycles, repeats=args.repeats,
                      ms_per_cycle=1000 * production / args.cycles,
                      chain_length=args.chain_length, median_seconds=statistics.median(row.elapsed for row in runs),
                      median_production_seconds=production, max_abs_drift_K=max(row.drift for row in runs))
        if not walkers:
            result["warmup_cycles"] = args.warmup_cycles
        if walkers:
            result.update(walkers=walkers, worker_threads=threads, window=[population, population + 2],
                          production_moves=walkers * args.cycles * (population + 2))
            result["us_per_move"] = 1.e6 * production / result["production_moves"]
        for prefix, samples in (("", runs), ("baseline_", baseline)):
            if samples and samples[0].move_times:
                result[prefix + "move_seconds"] = {
                    move: {key: statistics.median(row.move_times[move][key] for row in samples) for key in stages}
                    for move, stages in samples[0].move_times.items()}
        if runs[0].mutual:
            result["mutual_polarization"] = [row.mutual for row in runs]
        if runs[0].stages:
            result["fractional_stages"] = {
                stage: {key: statistics.median(row.stages[stage][key] for row in runs) for key in values}
                for stage, values in runs[0].stages.items()
            }
        if runs[0].peak_rss is not None:
            result["max_process_rss_bytes"] = max(row.peak_rss for row in runs)
        if baseline:
            reference = statistics.median(row.production for row in baseline)
            paired = [prev.production / cur.production for prev, cur in zip(baseline, runs, strict=True)]
            result.update(baseline_production_seconds=reference, production_speedup=reference / production,
                          production_paired_speedup=statistics.median(paired),
                          production_seconds_runs=[row.production for row in runs],
                          baseline_production_seconds_runs=[row.production for row in baseline],
                          baseline_max_abs_drift_K=max(row.drift for row in baseline))
            if baseline[0].peak_rss is not None:
                result["baseline_max_process_rss_bytes"] = max(row.peak_rss for row in baseline)
        print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
