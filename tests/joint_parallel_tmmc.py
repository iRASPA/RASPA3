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
    legs = [0, 0]
    endpoints = [None, None]
    bounds = [{rows[0][key], rows[-1][key]} for key in ("n0", "n1")]

    def observe(index):
        for axis, key in enumerate(("n0", "n1")):
            x = rows[index][key]
            if x in bounds[axis]:
                if endpoints[axis] is not None and endpoints[axis] != x:
                    legs[axis] += 1
                endpoints[axis] = x

    observe(state)
    with (folder / "travel.csv").open() as f:
        for row in csv.DictReader(f):
            step = int(row["step"])
            check(first <= step <= steps and state == int(row["from_state"]), folder)
            visits[state] += step - first
            first = step
            new = int(row["to_state"])
            check(sum(abs(int(rows[state][k]) - int(rows[new][k])) for k in ("n0", "n1")) == 1, folder)
            state = new
            observe(state)
            events += 1
    check(legs == [info["traversals0"], info["traversals1"]], (folder, legs, info))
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


def check_adaptive(binary, root, cfg):
    """Compare dynamic allocation with a replay at a different process cap."""
    opts = dict(MaxRounds=2, WalkersPerRound=7, CyclesPerWalker=100, MaxExtraWalkersPerWindow=1,
                MinSharedVisitsPerHalf=1, MinRoundTrips=20000)
    config = dict(cfg, JointTMMCAdaptiveWalkers=opts)
    for label, override, error in (
        ("tracking", {"JointTMMCTrackCrossings": False}, "JointTMMCTrackCrossings"),
        ("batch", {"JointTMMCAdaptiveWalkers": dict(opts, WalkersPerRound=0)}, "WalkersPerRound"),
        ("typo", {"JointTMMCAdaptiveWalkers": dict(opts, X=1)}, "six controls"),
        ("budget", {"JointTMMCAdaptiveWalkers": dict(opts, CyclesPerWalker=2**63)}, "budget overflow"),
    ):
        run(binary, root, label, {**config, **override}, error)
    grid = run(binary, root, "adaptive", config)
    info = read(grid / "grid.json")
    check(info["stop_reason"] == "round_limit" and len(info["helpers"]) == 14, info["rounds"])
    check(info["ensemble_components"] == 1 and len(info["normalizers"]) == 114, "ensembles")
    check(len({h["window"] for h in info["helpers"]}) == 14, "per-window cap")
    check(info["rounds"][0]["shared_interfaces"] == [90, 90], info["rounds"])
    check(sum(w["total_visits"] for w in info["windows"]) == 2070000, "adaptive visit count")
    check(len({w["seed"] for w in info["windows"] + info["helpers"]}) == 114, "duplicate stream")
    for h in info["helpers"]:
        child = grid / h["path"]
        inp = read(child / "simulation.json")
        parent = info["windows"][h["window"]]
        check(not h["exit"] and h["visits"] == 5000 and inp["NumberOfProductionCycles"] == 100, h)
        check("JointTMMCAdaptiveWalkers" not in inp and "JointTMMCWalkers" not in inp, child)
        check([c["MinMacrostate"] for c in inp["Components"]] == parent["lower"], h)
        check([c["MaxMacrostate"] for c in inp["Components"]] == parent["upper"], h)
        check_events(child / "tmmc", h["visits"])
    with (grid / "distribution.csv").open() as f:
        check(sum(int(row["raw_visits"]) for row in csv.DictReader(f)) == 2070000, "WHAM visit count")
    print(f"Adaptive 10 x 10, 14 helpers, 114 normalizers, ideal TV {ideal_error(grid, config):.6f}")

    small = dict(config, NumberOfWindows=[2, 2], JointTMMCOverlap=[6, 6], JointTMMCWalkers=2,
                 JointTMMCMaxWorkers=4, JointTMMCFugacityScales=[[0.8, 1.2], [0.85, 1.15]],
                 JointTMMCAdaptiveWalkers=dict(opts, WalkersPerRound=3, MaxRounds=3))
    runs = [run(binary, root, f"adaptive-{cap}", dict(small, JointTMMCMaxWorkers=cap)) for cap in (2, 4)]
    reports = [read(p / "grid.json") for p in runs]
    for r in reports:
        check(r["stop_reason"] == "window_caps" and len(r["helpers"]) == 4, r["rounds"])
        check([len(s.get("selected_windows", [])) for s in r["rounds"]] == [3, 1, 0], "tail batch")
    check([h["window"] for h in reports[0]["helpers"]] ==
          [h["window"] for h in reports[1]["helpers"]], "schedule depends on process cap")
    check((runs[0] / "distribution.csv").read_bytes() ==
          (runs[1] / "distribution.csv").read_bytes(), "adaptive replay")
    narrow = dict(small, JointTMMCAdaptiveWalkers=dict(opts, MinRoundTrips=1), JointTMMCOverlap=[2, 2],
                  Components=[dict(c, MinMacrostate=10, MaxMacrostate=17) for c in cfg["Components"]])
    done = run(binary, root, "adaptive-done", narrow)
    final = read(done / "grid.json")
    check(final["stop_reason"] == "targets_met" and not final["helpers"], final["rounds"])
    print("Adaptive replay, synchronized primaries, tail batch, per-window cap and early stop")


def check_handoffs(binary, root, cfg):
    """Warm helpers must consume a real, bounded frame with a correctly shifted reservoir."""
    focus = dict(PriorityAxis=1, SwapMultiplier=2.5, FugacityMultiplier=3.0)
    budget = dict(MaxRounds=2, WalkersPerRound=6, CyclesPerWalker=180, MaxExtraWalkersPerWindow=1,
                  MinSharedVisitsPerHalf=1500, MinRoundTrips=1, InterfaceSampling=focus)
    warm = dict(cfg, JointTMMCAdaptiveWalkers=budget)
    for key, value in [("PriorityAxis", 2), ("FugacityMultiplier", 0.0), ("SwapMultiplier", -1)]:
        bad = dict(budget, InterfaceSampling={**focus, key: value})
        run(binary, root, "bad-" + key, dict(warm, JointTMMCAdaptiveWalkers=bad), "InterfaceSampling")
    grid = run(binary, root, "handoff", warm)
    report = read(grid / "grid.json")
    check(len(report["helpers"]) == 12 and len(report["normalizers"]) == 112, "missing warm ensembles")
    for h in report["helpers"]:
        path = grid / h["path"]
        child = read(path / "simulation.json")
        rec = h["handoff"]
        i, j = h["window"], rec["source"]
        check(abs(i - j) == 1 and i // 10 == j // 10 and rec["axis"] == 1 and
              rec["target_neighbor"] == j, "unexpected transfer")
        check(h["exit"] == 0 and h["visits"] == 9000, h)
        source = grid / rec["file"]
        initial = read(source)
        check(initial == read(path / "joint-start/coordinates.json") == read(path / "joint-start/loaded.json"),
              "restart coordinates")
        check(rec["initial"] == [len(initial[c["Name"]]) for c in cfg["Components"]], "tracer populations")
        check(all(c["CreateNumberOfMolecules"] == 0 for c in child["Components"]), "duplicate molecules")
        check(child["Components"][1]["SwapProbability"] == 2.5, "priority swap")
        for k in range(2):
            for w in (i, j):
                t = report["windows"][w]
                check(t["lower"][k] <= rec["initial"][k] <= t["upper"][k], "out-of-window handoff")
            scale = 1 if k == 0 else (3 if j > i else 1 / 3)
            expected = report["windows"][i]["sampling_partial_Pa"][k] * scale
            actual = child["Components"][k]["MolFraction"] * child["Systems"][0]["ExternalPressure"]
            check(math.isclose(actual, expected, rel_tol=1e-12) and
                  math.isclose(actual, report["target_partial_Pa"][k] * math.exp(rec["log_fugacity_ratios"][k]),
                               rel_tol=1e-12), "reservoir correction")
    print(f"10 x 10 warm handoff, 12 second-axis tracer transfers, ideal TV {ideal_error(grid, cfg):.6f}")

    # Exercise the nested worker path and the own-window fallback for a pure round-trip deficit.
    nested = dict(warm, NumberOfWindows=[2, 2], JointTMMCOverlap=[2, 2], JointTMMCMaxWorkers=4,
                  JointTMMCWalkers=2, Components=[dict(c, MinMacrostate=10, MaxMacrostate=17) for c in cfg["Components"]],
                  JointTMMCFugacityScales=[[0.8, 1.2], [0.9, 1.1]],
                  JointTMMCAdaptiveWalkers=dict(budget, MaxRounds=1, WalkersPerRound=3,
                                                MinSharedVisitsPerHalf=1, MinRoundTrips=20000))
    own = run(binary, root, "own-resume", nested)
    info = read(own / "grid.json")
    check(len(info["helpers"]) == 3, "continuation")
    for h in info["helpers"]:
        rec = h["handoff"]
        check(h["window"] == rec["source"] == rec["target_neighbor"] and
              "walker-1/tmmc/face-4.json" in rec["file"], "terminal frame")
        check(read(own / rec["file"]) == read(own / h["path"] / "joint-start/loaded.json"), "own-window start")
    print("Nested handoff and terminal fallback verified")

    # Conventional swap support and single-interface cap without spurious round-trip fallback.
    conv_components = []
    for c in cfg["Components"]:
        cc = {k: v for k, v in c.items() if k != "SwapProbability"}
        cc["SwapConventionalProbability"] = 1.0
        cc["MinMacrostate"] = 10
        cc["MaxMacrostate"] = 15
        conv_components.append(cc)
    single_gap = dict(warm, NumberOfWindows=[1, 2], JointTMMCOverlap=[0, 2], JointTMMCMaxWorkers=2,
                      JointTMMCWalkers=1, Components=conv_components,
                      JointTMMCFugacityScales=[[1.0], [0.9, 1.1]],
                      JointTMMCAdaptiveWalkers=dict(budget, MaxRounds=1, WalkersPerRound=2,
                                                    CyclesPerWalker=40, MinSharedVisitsPerHalf=20000,
                                                    MinRoundTrips=1))
    gap_grid = run(binary, root, "single-gap-conv", single_gap)
    gap_info = read(gap_grid / "grid.json")
    if all(w["round_trips"][1] >= 1 for w in gap_info["windows"]):
        check(len(gap_info["helpers"]) == 1, ("spurious fallback helper", gap_info["helpers"]))
    check(read(gap_grid / "helper-0/simulation.json")["Components"][1]["SwapConventionalProbability"] == 2.5,
          "conventional swap multiplier")
    print("Conventional-swap InterfaceSampling and single-interface allocation cap verified")


def check_exchange(binary, root, config):
    """Reconstruct both sides of every pre-equilibration swap from the recorded terminal frames."""
    options = dict(Rounds=2, CyclesPerRound=8, FirstAxis=1, Enabled=True)
    for name, key, val in (("length", "CyclesPerRound", 0), ("axis", "FirstAxis", 2),
                           ("toggle", "Enabled", 1), ("overflow", "Rounds", 2**63)):
        run(binary, root, "bad-exchange-" + name, dict(config, JointTMMCReplicaExchange={**options, key: val}),
            "JointTMMCReplicaExchange")

    def inspect(cfg, label):
        case = run(binary, root, label, cfg)
        g = read(case / "grid.json")
        mode = cfg["JointTMMCReplicaExchange"]
        n, m = g["shape"]
        check(not g["exchange"]["included_in_production"] and len(g["exchange"]["stages"]) == 2, label)
        seeds = set()
        incoming = None
        accepted = rejected = 0
        for r, stage in enumerate(g["exchange"]["stages"]):
            live = []
            source = list(range(n * m))
            for i, entry in enumerate(stage["windows"]):
                d = case / f"exchange-{r}/window-{i}"
                child = read(d / "simulation.json")
                check(not child["UseTMMCBias"] and "JointTMMCReplicaExchange" not in child, d)
                check(not entry["exit"] and entry["visits"] == 8 * cfg["JointTMMCStepsPerCycle"], d)
                seeds.add(entry["seed"])
                if incoming is not None:
                    check(read(d / "joint-start/loaded.json") == incoming[i], d)
                frame = read(d / "tmmc/face-4.json")
                meta = read(d / "tmmc/handoff.json")["face-4.json"]
                check(meta["step"] == entry["visits"] and meta["counts"] ==
                      [len(frame[c["Name"]]) for c in cfg["Components"]], d)
                live.append((frame, meta["counts"]))
            check(len(stage["pairs"]) == n * (m - 1) + m * (n - 1), "exchange schedule")
            touched = set()
            edges = set()
            for event in stage["pairs"]:
                i, j = event["windows"]
                axis = event["axis"]
                check(j == i + (m if axis == 0 else 1) and (i, j) not in edges, event)
                edges.add((i, j))
                for idx in (i, j):
                    check((event["pass"], idx) not in touched, event)
                    touched.add((event["pass"], idx))
                a, b = g["windows"][i], g["windows"][j]
                x, y = live[i][1], live[j][1]
                valid = all(w["lower"][k] <= p[k] <= w["upper"][k] for k in range(2)
                            for w, p in ((a, y), (b, x)))
                check(event["sources"] == [source[i], source[j]] and event["before"] == [x, y] and
                      event["eligible"] == valid, event)
                if not valid:
                    check(not event["accepted"], event)
                    continue
                delta = sum((y[k] - x[k]) * math.log(a["sampling_partial_Pa"][k] / b["sampling_partial_Pa"][k])
                            for k in range(2))
                check(abs(event["log_ratio"] - delta) < 1e-10, event)
                yes = mode["Enabled"] and event["uniform"] < math.exp(min(0, delta))
                check(event["accepted"] == yes, event)
                if yes:
                    live[i], live[j] = live[j], live[i]
                    source[i], source[j] = source[j], source[i]
                    accepted += 1
                elif mode["Enabled"]:
                    rejected += 1
            check(source == stage["source_windows"] and sorted(source) == list(range(n * m)), "permutation")
            incoming = [v[0] for v in live]
        for i, entry in enumerate(g["windows"]):
            d = case / f"window-{i // m}-{i % m}"
            check(read(d / "joint-start/loaded.json") == incoming[i], "final transfer")
            seeds.add(entry["seed"])
            check(entry["visits"] == cfg["NumberOfProductionCycles"] * cfg["JointTMMCStepsPerCycle"], entry)
        check(len(seeds) == n * m * 3, "block seed collision")
        return case, accepted, rejected

    grid, n_accept, n_reject = inspect(dict(config, JointTMMCReplicaExchange=options), "exchange")
    check(n_accept > 0 and n_reject > 0, (n_accept, n_reject))
    print(f"10 x 10 exchange, accepted {n_accept}, eligible rejected {n_reject}, TV {ideal_error(grid, config):.6f}")
    off = dict(config, NumberOfWindows=[2, 2], JointTMMCOverlap=[4, 4],
               JointTMMCReplicaExchange=dict(options, Enabled=False),
               JointTMMCFugacityScales=[[0.8, 1.2], [0.9, 1.1]])
    check(inspect(off, "exchange-off")[1:] == (0, 0), "control changed")
    print("Matched no-exchange preparation verified")

    # After all primaries restart from the final preparation block, helpers without
    # InterfaceSampling must create their own molecules, with no inherited restart path.
    budget = dict(MaxRounds=1, WalkersPerRound=2, CyclesPerWalker=20, MaxExtraWalkersPerWindow=1,
                  MinSharedVisitsPerHalf=1, MinRoundTrips=20000)
    for enabled in (False, True):
        cold = dict(off, JointTMMCReplicaExchange=dict(options, Enabled=enabled), JointTMMCAdaptiveWalkers=budget)
        case = run(binary, root, f"exchange-cold-{enabled}", cold)
        report = read(case / "grid.json")
        check(len(report["helpers"]) == 2 and not report["failed_helpers"], report["rounds"])
        for h in report["helpers"]:
            path = case / h["path"]
            child = read(path / "simulation.json")
            check("RestartFileName" not in child["Systems"][0] and not (path / "joint-start").exists(), h)
            counts = [c["CreateNumberOfMolecules"] for c in child["Components"]]
            check(counts == report["windows"][h["window"]]["initial"], h)
            check(h["visits"] == budget["CyclesPerWalker"] * cold["JointTMMCStepsPerCycle"], h)
    print("Cold helpers verified after preparation with exchange on and off")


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
            ("dup_names", {"Components": [cfg["Components"][0], dict(cfg["Components"][1], Name="testA")]},
             "duplicate component name"),
            ("reserved_name",
             {"Components": [cfg["Components"][0], dict(cfg["Components"][1], Name="Velocities", FileName="testB.json")]},
             "reserved restart keys"),
        ):
            run(binary, root, label, {**cfg, **override}, error)
        print("Invalid inputs rejected")
        grid = run(binary, root, "full", cfg)
        count = check_grid(grid, cfg)
        check(count > 8192, "event buffer did not flush twice")
        print(f"10 x 10 grid, 180 edges, 81 corners, max events {count}, ideal TV {ideal_error(grid, cfg):.6f}")
        check_scheduling(binary, root, cfg)
        check_adaptive(binary, root, cfg)
        check_handoffs(binary, root, cfg)
        check_exchange(binary, root, cfg)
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
        cfg["JointTMMCAdaptiveWalkers"] = dict(MaxRounds=2, WalkersPerRound=2, CyclesPerWalker=1,
                                              MaxExtraWalkersPerWindow=1, MinSharedVisitsPerHalf=1, MinRoundTrips=1)
        weak = run(binary, root, "adaptive-sparse", cfg)
        info = read(weak / "grid.json")
        check(len(info["helpers"]) == 4 and info["ensemble_components"] > 1 and
              info["status"] == "disconnected" and not (weak / "distribution.csv").exists(), "false adaptive stitch")


if __name__ == "__main__":
    main()
