#!/usr/bin/env python3
"""Exercise binary ParallelTMMC with noninteracting tracers in isolated Linux case directories."""
import argparse
from collections import Counter
from copy import deepcopy
import csv
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

EXAMPLE = Path(__file__).resolve().parents[1] / "examples/parallel/joint_parallel_tmmc"


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def run(binary, root, label, config, error=None):
    d = root / label
    d.mkdir()
    for name in ("testA.json", "testB.json", "force_field.json"):
        shutil.copyfile(EXAMPLE / name, d / name)
    (d / "simulation.json").write_text(json.dumps(config, indent=2) + "\n", encoding="utf-8")
    env = dict(os.environ, RASPA_DIR=str(d), OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    result = subprocess.run([binary], cwd=d, env=env, text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, timeout=180, check=False)
    if error:
        check(result.returncode != 0 and error in result.stdout, (label, result.stdout[-1200:]))
        check(not (d / "joint-tmmc").exists(), (label, "left dirty joint-tmmc directory"))
        check(not list(d.rglob("distribution.csv")), label)
    else:
        check(result.returncode == 0, (label, result.stdout[-1200:]))
    return d / "joint-tmmc"


def check_events(folder, steps):
    """Compare sparse changes with the post-move histogram, including multiple buffer flushes."""
    with (folder / "crossings.csv").open() as f:
        info = {key: int(value) for key, value in
                (entry.split("=") for entry in next(f).strip()[2:].split(","))}
        next(f)
        rows = list(csv.DictReader(f))
    check(info["steps"] == steps, folder)
    state = info["start"]
    first = 1
    visits = Counter()
    events = 0
    with (folder / "travel.csv").open() as f:
        for row in csv.DictReader(f):
            step = int(row["step"])
            check(first <= step <= steps and state == int(row["from_state"]), folder)
            visits[state] += step - first
            first = step
            new = int(row["to_state"])
            check(sum(abs(int(rows[state][k]) - int(rows[new][k])) for k in ("n0", "n1")) == 1, folder)
            state = new
            events += 1
    visits[state] += steps + 1 - first
    check(state == info["end"], folder)
    for i, row in enumerate(rows):
        check(visits[i] == int(row["first_half"]) + int(row["second_half"]), (folder, i))
    return events


def check_grid(grid, config):
    report = read(grid / "grid.json")
    shape = config["NumberOfWindows"]
    n, m = shape
    check(report["shape"] == shape and len(report["windows"]) == n * m, "wrong grid")
    check(report["connected_components"] == 1 and report["largest_component"] == n * m, "fragmented")
    check(report["status"] == "stitched_on_observed_support" and not report["equilibrium_established"], report["status"])
    check(len(report["neighbors"]) == 2 * n * m - n - m, "missing edges")
    check(all(e["shared_visited"] > 0 for e in report["neighbors"]), "unvisited edge")
    check(len(report["corners"]) == (n - 1) * (m - 1) and
          all(c["common_visited"] > 0 for c in report["corners"]), "missing corner")
    steps = config["NumberOfProductionCycles"] * config["JointTMMCStepsPerCycle"]
    seeds = set()
    max_events = 0
    for i, window in enumerate(report["windows"]):
        r, c = divmod(i, m)
        check(window["index"] == [r, c] and not window["exit"], i)
        for axis, pos in enumerate((r, c)):
            low, high = window["lower"][axis], window["upper"][axis]
            check(low <= window["initial"][axis] <= high, i)
            if pos:
                prev = report["windows"][i - (m if axis == 0 else 1)]
                check(prev["upper"][axis] - low + 1 == config["JointTMMCOverlap"][axis], i)
        w = grid / f"window-{r}-{c}"
        walkers = config["JointTMMCWalkers"]
        check(window["visits"] == walkers * steps, i)
        if walkers == 1:
            paths = [w]
        else:
            summary = read(w / "joint-tmmc/summary.json")
            check(summary["bias_updates"] == 60 and summary["equilibration_interval_visits"] ==
                  [walkers * config["JointTMMCStepsPerCycle"]] * 80, "incorrect pooled intervals")
            paths = [w / f"joint-tmmc/walker-{k}" for k in range(walkers)]
        for path in paths:
            inp = read(path / "simulation.json")
            seeds.add(inp["RandomSeed"])
            for axis, component in enumerate(inp["Components"]):
                check(component["MinMacrostate"] == window["lower"][axis] and
                      component["MaxMacrostate"] == window["upper"][axis], path)
            max_events = max(max_events, check_events(path / "tmmc", steps))
    check(len(seeds) == n * m * config["JointTMMCWalkers"], "repeated worker seed")
    return max_events


def ideal_error(grid, config):
    system = config["Systems"][0]
    total = system["ExternalPressure"] * math.prod(system["BoxLengths"]) * 1e-30 / (
        1.380649e-23 * system["ExternalTemperature"])
    marginal = []
    for component in config["Components"]:
        mu = total * component["MolFraction"]
        weights = [mu ** i / math.factorial(i) for i in range(component["MaxMacrostate"] + 1)]
        marginal.append([value / sum(weights) for value in weights])
    with (grid / "distribution.csv").open() as f:
        rows = list(csv.DictReader(f))
        prob = {(int(t["N0"]), int(t["N1"])): float(t["probability_on_observed_support"]) for t in rows}
    check(len(prob) == len(rows) == 900 and abs(sum(prob.values()) - 1) < 1e-10, "invalid support")
    tv = 0.5 * sum(abs(a * b - prob[i, j]) for i, a in enumerate(marginal[0])
                   for j, b in enumerate(marginal[1]))
    check(tv < 0.05, tv)
    return tv


def check_scheduling(binary, root, config):
    """Use uneven core widths. Logging and concurrency must preserve the local statistics."""
    cfg = deepcopy(config)
    cfg.update(NumberOfWindows=[2, 3], JointTMMCOverlap=[3, 2], JointTMMCMaxWorkers=3)
    del cfg["JointTMMCFugacityScales"]
    del cfg["WriteBinaryRestartEvery"]
    for component, high in zip(cfg["Components"], (26, 27)):
        component["MaxMacrostate"] = high
    parallel = run(binary, root, "uneven", cfg)
    cfg.update(JointTMMCMaxWorkers=1, JointTMMCTrackCrossings=False)
    serial = run(binary, root, "serial", cfg)
    info = read(parallel / "grid.json")
    check(info["shape"] == [2, 3] and len(info["windows"]) == 6, "rectangular grid")
    for i, window in enumerate(info["windows"]):
        r, c = divmod(i, 3)
        check(window["lower"] == [(0, 12)[r], (0, 9, 18)[c]], i)
        check(window["upper"] == [(14, 26)[r], (10, 19, 27)[c]], i)
        relative = Path(f"window-{r}-{c}/tmmc")
        check((parallel / relative / "travel.csv").exists() and
              not (serial / relative / "travel.csv").exists(), relative)
        matrix = relative / "tmmc_statistics.txt"
        check((parallel / matrix).read_bytes() == (serial / matrix).read_bytes(), matrix)
    print("2 x 3 uneven grid, identical local matrices with tracking on/off and three/one slots")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path)
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="joint-tmmc-") as work:
        root = Path(work)
        cfg = read(EXAMPLE / "simulation.json")
        for label, override, error in (
            ("scalar", {"NumberOfWindows": 4}, "two positive integer counts"),
            ("slots", {"JointTMMCWalkers": 3, "JointTMMCMaxWorkers": 2}, "one complete window"),
            ("overlap", {"JointTMMCOverlap": [3, 1]}, "core width"),
            ("restart", {"BinaryRestartFileName": "restart.bin"}, "BinaryRestartFileName"),
            ("nonzero", {"WriteBinaryRestartEvery": 4}, "cannot write binary restarts"),
            ("factor", {"JointTMMCFugacityScales": [[1], [1]]}, "ladder lengths"),
            ("hold", {"JointTMMCAxisBias": dict(cfg["JointTMMCAxisBias"], HoldCycles=80)}, "HoldCycles"),
            ("cfcmc", {"Components": [{**cfg["Components"][0], "CFCMC_SwapProbability": 0.5}, cfg["Components"][1]]},
             "incompatible joint macrostate move"),
            ("volume", {"Systems": [{**cfg["Systems"][0], "VolumeMoveProbability": 0.1}]},
             "incompatible joint macrostate move"),
            ("chempot", {"Components": [{**cfg["Components"][0], "ChemicalPotential": -1000.0}, cfg["Components"][1]]},
             "ChemicalPotential"),
            ("missing_phi",
             {"Components": [{k: v for k, v in cfg["Components"][0].items() if k != "FugacityCoefficient"},
                             cfg["Components"][1]]},
             "unit fugacity coefficients"),
        ):
            run(binary, root, label, {**cfg, **override}, error)
        print("Invalid inputs rejected")
        grid = run(binary, root, "full", cfg)
        count = check_grid(grid, cfg)
        check(count > 8192, "event buffer did not flush twice")
        print(f"10 x 10 grid, 180 edges, 81 corners, max events {count}, ideal TV {ideal_error(grid, cfg):.6f}")
        check_scheduling(binary, root, cfg)
        cfg.update(NumberOfWindows=[2, 2], JointTMMCOverlap=[8, 8], JointTMMCMaxWorkers=4,
                   JointTMMCWalkers=2, JointTMMCStepsPerCycle=51, NumberOfProductionCycles=151,
                   JointTMMCFugacityScales=[[0.8, 1.2], [0.85, 1.15]])
        check_grid(run(binary, root, "multi", cfg), cfg)
        print("2 x 2 grid, two synchronized walkers per window")
        cfg.update(NumberOfWindows=[1, 1], JointTMMCOverlap=[0, 0])
        del cfg["JointTMMCFugacityScales"]
        unit = run(binary, root, "unit", cfg)
        report = read(unit / "summary.json")
        check(report["visits"] == 2 * 151 * 51 and report["bias_updates"] == 60, "single window")
        print("Single window pooling")
        centered_cfg = deepcopy(cfg)
        del centered_cfg["JointTMMCAxisBias"]
        del centered_cfg["JointTMMCCenterBias"]
        centered = run(binary, root, "default_center", centered_cfg)
        centered_summary = read(centered / "summary.json")
        check(centered_summary["equilibration_interval_visits"] == [2 * 51] * 80,
              ("initialization visits leaked into equilibration", centered_summary["equilibration_interval_visits"][:3]))
        biases = [
            float(line.split()[8])
            for line in (centered / "tmmc_statistics.txt").read_text(encoding="utf-8").splitlines()
            if line and not line.startswith("#")
        ]
        check(abs(min(biases)) < 1e-12 and max(biases) < 30.0, ("uncentered bias drift", min(biases), max(biases)))
        print("Default centered histogram bias verified")
        cfg.update(NumberOfWindows=[2, 2], JointTMMCOverlap=[1, 1], JointTMMCWalkers=1,
                   NumberOfInitializationCycles=0, NumberOfEquilibrationCycles=2, NumberOfProductionCycles=1,
                   JointTMMCStepsPerCycle=1)
        cfg["JointTMMCAxisBias"]["HoldCycles"] = 1
        for component in cfg["Components"]:
            component["CreateNumberOfMolecules"] = 0
        sparse = run(binary, root, "sparse", cfg)
        report = read(sparse / "grid.json")
        check(report["status"] == "disconnected" and report["connected_components"] == 4 and
              report["largest_component"] == 1 and not (sparse / "distribution.csv").exists(), "false stitch")
        print("Disconnected support withheld")


if __name__ == "__main__":
    main()
