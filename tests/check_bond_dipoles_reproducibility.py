"""Check polarized TMMC and WHAM trajectories across worker counts and binary restarts."""

import argparse
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile

from validate_bond_dipoles_sampling import ROOT, setup


def trajectory(exe, directory, config, walkers):
    (directory / "simulation.json").write_text(json.dumps(config))
    subprocess.run([exe], cwd=directory, check=True, stdout=subprocess.DEVNULL)
    summary, = (directory / "output").glob("output.*.json")
    workers = json.loads(summary.read_text())["initialization"]["workerThreads"]
    if workers != config["NumberOfThreads"]:
        raise RuntimeError(f"Requested {config['NumberOfThreads']} workers, observed {workers}")
    result = {}
    mobile = "HybridMCProbability" in config["Systems"][0]
    accepted_host_moves = 0
    for path in (directory / "output").glob("output_*.json"):
        record = json.loads(path.read_text())
        output = record["output"]
        moves = output["MCMoveStatistics"]["system"]["CO2"]
        counts = {name: (move["total"], move["accepted"]) for name, move in moves.items()
                  if "total" in move and "accepted" in move}
        energies = tuple(output["recomputedEnergies"][key + " [K]"]
                         for key in ("Total potential energy", "Ewald Fourier", "polarization"))
        if not sum(counts["Swap"][0]) or not all(map(math.isfinite, energies)) or record["seed"] in result:
            raise RuntimeError(f"Invalid walker output in {path}")
        if mobile:
            hybrid = output["MCMoveStatistics"]["system"]["system"]["Hybrid MC"]
            counts["Hybrid MC"] = hybrid["all"], hybrid["accepted"]
            accepted_host_moves += hybrid["accepted"]
            for name in ("Total potential energy", "Ewald Fourier", "polarization"):
                if not abs(output["drift"][name + " [K]"]) <= 1.e-6:
                    raise RuntimeError(f"{name} drift in {path}")
        result[record["seed"]] = counts, energies
    if mobile and not accepted_host_moves:
        raise RuntimeError("No mobile framework trajectory was accepted")
    if len(result) != walkers:
        raise RuntimeError(f"Expected {walkers} walkers, got {len(result)}")
    return result


def compare(reference, actual, label):
    if reference.keys() != actual.keys():
        raise RuntimeError(f"{label} changed the walker seeds")
    error = 0.0
    for seed, (counts, energies) in actual.items():
        expected_counts, expected_energies = reference[seed]
        if counts != expected_counts:
            raise RuntimeError(f"{label} changed move counts for walker {seed}")
        error = max(error, *(abs(x - y) for x, y in zip(energies, expected_energies, strict=True)))
    if error > 1.e-7:
        raise RuntimeError(f"{label} changed a recomputed energy by {error} K")
    return error


def mobile_config(directory, case, seed):
    # Use the same dipolar IRMOF model as the mixture check with a single adsorbate.
    setup(directory, "flexible", 20, seed)
    config = json.loads((directory / "simulation.json").read_text())
    config.update(NumberOfInitializationCycles=4, NumberOfEquilibrationCycles=20, NumberOfBlocks=4,
                  WriteBinaryRestartEvery=10, ParallelTemperingSwapEvery=1,
                  ReweightingPressureRange=[1.e4, 1.1e4], ReweightingNumberOfPressures=11)
    config["Components"].pop()
    config["Components"][0].pop("MolFraction")
    host = config["Systems"][0]
    host["ExternalTemperatures"] = [host.pop("ExternalTemperature")]
    host.update(HybridMCMoveNumberOfSteps=1, TimeStep=5.e-5)
    if case == "tmmc":
        config.update(SimulationType="ParallelTMMC", NumberOfWindows=2, TMMCMinimumWalkersPerWindow=1,
                      TMMCUpdateEvery=5)
        host.update(HybridMCProbability=0.1, ExternalPressure=1.e4, MacroStateMinimumNumberOfMolecules=0,
                    MacroStateMaximumNumberOfMolecules=4)
    else:
        config.update(SimulationType="ReweightedHistogram", SampleReweightingEvery=1,
                      ReweightingTemperatures=[320.])
        host.pop("ExternalPressure")
        host.update(HybridMCProbability=0.01, ExternalPressures=[1.e4, 1.1e4])
    return config


def check(exe, case, seed, mobile=False):
    walkers = 2 if mobile else 4 if case == "tmmc" else 3
    reference = None
    for workers in dict.fromkeys((1, 2, walkers)):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            start, resume = root / "start", root / "resume"
            start.mkdir()
            if mobile:
                config = mobile_config(start, case, seed)
            else:
                setup(start, case, 200, seed)
                config = json.loads((start / "simulation.json").read_text())
                config.update(NumberOfEquilibrationCycles=100, WriteBinaryRestartEvery=100)
            config["NumberOfThreads"] = workers
            shutil.copytree(start, resume)
            current = trajectory(exe, start, config, walkers)
            if reference is None:
                reference = current
            label = f"{case} seed {seed}, {workers} workers"
            error = compare(reference, current, label)
            # The last write is at completion. Resume the preceding production checkpoint.
            shutil.copyfile(start / "restart_data.bin.prev", resume / "restart_data.bin")
            resume_workers = 1 if workers == walkers else walkers
            config.update(RestartFromBinaryFile=True, NumberOfThreads=resume_workers)
            continued = trajectory(exe, resume, config, walkers)
            restart_error = compare(reference, continued, label + " after restart")
            print(json.dumps(dict(case=case, mobile=mobile, seed=seed, workers=workers, resume_workers=resume_workers, walkers=walkers,
                                  max_error_K=error, restart_max_error_K=restart_error)), flush=True)
    return set(reference)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=ROOT / "build/app/raspa3")
    parser.add_argument("--seeds", type=int, nargs="+", default=[712, 1907])
    parser.add_argument("--mobile", action="store_true", help="Exchange flexible IRMOF-1 hosts with their guests")
    args = parser.parse_args()
    if len(set(args.seeds)) != len(args.seeds):
        parser.error("Use distinct seeds")
    for case in ("tmmc", "wham"):
        previous = set()
        for seed in args.seeds:
            seeds = check(args.exe.resolve(), case, seed, args.mobile)
            if previous == seeds:
                raise RuntimeError(f"{case} repeated all walker seeds for a different input seed")
            previous = seeds


if __name__ == "__main__":
    main()
