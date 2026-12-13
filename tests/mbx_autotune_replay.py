#!/usr/bin/env python3
"""Replay the real RASPA3 MBX Auto and AutoTune paths on a prepared W512 or CO2 snapshot.

Example: python tests/mbx_autotune_replay.py /path/to/raspa3 /path/to/rigid-pme-2026120709
Run on a CUDA host with the companion libraries on the loader path. Each test gets a
fresh directory. The source simulation, restart and its original outputs are untouched.
The one production cycle checks reproducibility, not throughput or equilibration.
"""

import argparse
import copy
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile


# RASPA internal energy -> kcal/mol, matching src/foundationkit/units.cpp
KCAL = 1.6605402e-23 * 6.0221419947e23 / 4184.0
ATOL = 1.0e-8
COUNTERS = (
    "attempts", "constructed", "accepted", "stage1_proposals", "stage1_pre_draw_rejects",
    "stage1_draws", "stage1_passed", "stage2_tests", "stage2_accepted",
)
TUNE = {"MBXAutoTuneSteps": 64, "MBXAutoTuneRepeats": 2, "MBXAutoTuneMinGain": 0.01}


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def dump(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def environment(source):
    # Preserve the scheduler's GPU assignment and loader paths. Never source shell input.
    env = os.environ.copy()
    if (source / "env.json").is_file():
        for key, value in load(source / "env.json").items():
            if key.startswith(("MBX_", "RASPA_MBX_", "OMP_")) or key == "OPENBLAS_NUM_THREADS":
                env[key] = str(value)
    env.setdefault("MBX_GPU_ELECTROSTATICS", "1")
    env.setdefault("MBX_GPU_FRAMEWORK_FIELD", "1")
    return env


def inspect(case, locked, trace_flexible=False):
    output = case / "output"
    report, = output.glob("output_*.json")
    restart, = output.glob("restart_*.json")
    data = load(report)["output"]
    execution = data["MBXMCExecution"]
    stats = data["MBXPerformanceSummary"]
    require(stats["cycles"] == 1, "Probe cycles leaked into production counters")
    require(stats["evaluations"]["uncached_exact_scalar"] > 0, "No uncached MBX energy")
    require(stats["gpu_and_cache"]["gpu_pme_calls"] > 0, "Expected a CUDA evaluation")
    if locked:
        for k, expected in (locked.items() if isinstance(locked, dict) else ((locked, False),)):
            require(execution[k] == expected and type(execution[k]) is type(expected),
                    f"Explicit {k}={expected!r} was overwritten")
            require(execution["MBXMCInputOverrides"].get(k) == expected and
                    type(execution["MBXMCInputOverrides"].get(k)) is type(expected),
                    f"Override lost or wrong type for {k}")
    moves = {name: {k: m[k] for k in COUNTERS if k in m} for name, m in stats["moves"].items()}
    with (output / "energy_terms.s0.csv").open(newline="") as handle:
        accepted = list(csv.DictReader(handle))
    require(accepted and len(accepted) == sum(m["accepted"] for m in moves.values()),
            "Missing accepted moves or probe rows leaked into energy_terms")
    trials = []
    if trace_flexible:
        trials = [line.split()[1:] for line in (case / "run.log").read_text(errors="replace").splitlines()
                  if line.startswith("FLEX_TRIAL ")]
        require(trials and all(len(row) == 13 for row in trials), "Missing or malformed flexible trial trace")
    return {
        "trials": trials,
        "restart_sha256": hashlib.sha256(restart.read_bytes()).hexdigest(),
        "moves": moves,
        "steps": stats["selected_mc_steps_all_systems"],
        "accepted": accepted,
        "final_terms": data["mbxRawEnergyTerms [kcal/mol]"],
        "tune": execution.get("MBXAutoTune"),
    }


def compare(base, tuned):
    tune = tuned["tune"]
    require(isinstance(tune, dict) and tune.get("status") in ("selected", "baseline") and tune.get("selected"),
            f"Missing tuning decision: {tune}")
    require(len(tune.get("candidates", [])) >= 2, f"No candidate comparison: {tune}")
    chosen, = (item for item in tune["candidates"] if item["name"] == tune["selected"])
    require(chosen["eligible"] and len(chosen["ms_per_step"]) == TUNE["MBXAutoTuneRepeats"],
            f"Selected incomplete or invalid candidate: {chosen}")
    require(all(math.isfinite(x) and x > 0 for x in chosen["ms_per_step"]), "Invalid timings")
    for field in ("restart_sha256", "moves", "steps"):
        require(base[field] == tuned[field], f"Different production {field}")
    require(base["final_terms"].keys() == tuned["final_terms"].keys(), "MBX energy fields changed")
    errors = [abs(v - tuned["final_terms"][k]) for k, v in base["final_terms"].items()]
    require([(row[0], row[4:]) for row in base["trials"]] == [(row[0], row[4:]) for row in tuned["trials"]],
            "Trial coordinates changed or AutoTune pilots leaked into the production trace")
    # FLEX_TRIAL energies are already in kcal/mol, including proposals rejected at stage two.
    for a, b in zip(base["trials"], tuned["trials"]):
        errors.extend(abs(float(a[i]) - float(b[i])) for i in (1, 2, 3))
    require(len(base["accepted"]) == len(tuned["accepted"]), "Accepted row count changed")
    for a, b in zip(base["accepted"], tuned["accepted"]):
        require(all(a[k] == b[k] for k in ("type", "component", "N")), "Accepted move order changed")
        errors.extend(abs(float(a[k]) - float(b[k])) * KCAL for k in ("total", "E_diff"))
    require(all(math.isfinite(x) and x <= ATOL for x in errors), f"Energy mismatch, max {max(errors)}")
    return dict(restart_sha256=base["restart_sha256"], moves=base["moves"], steps=base["steps"],
                accepted=len(base["accepted"]), molecular_trials=len(base["trials"]),
                max_abs_energy_delta_kcal_mol=max(errors), tuning=tune)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path, help="CUDA-enabled raspa3 executable")
    parser.add_argument("input_dir", type=Path, help="Prepared simulation.json, snapshot and model files")
    parser.add_argument("--work-dir", type=Path, help="New output directory, default a unique sibling")
    parser.add_argument("--seed", type=int, default=2026120709)
    parser.add_argument("--timeout", type=float, default=600, help="Seconds per process")
    args = parser.parse_args()
    binary = args.executable.resolve(strict=True)
    source = args.input_dir.resolve(strict=True)
    sim = load(source / "simulation.json")
    require(sim["SimulationType"] == "MonteCarlo" and len(sim["Systems"]) == 1,
            "Expected a single-box ordinary MonteCarlo input")
    system = sim["Systems"][0]
    require(system.get("UseMBX") and not system.get("MBXCBMCBlockLength"), "Expected unblocked MBX")
    snapshot = Path(system["RestartFileName"])
    require(snapshot.name == str(snapshot) and (source / snapshot).is_file(),
            "Expected a local coordinate restart in the input folder")
    if args.work_dir:
        root = args.work_dir.resolve()
        require(root != source and source not in root.parents, "Work directory must be outside the input folder")
        root.mkdir(parents=True, exist_ok=False)
    else:
        root = Path(tempfile.mkdtemp(prefix="mbx-replay-", dir=source.parent))
    print(f"Replay directory: {root}", flush=True)
    env = environment(source)
    sim.pop("NumberOfCycles", None)
    sim.update(NumberOfPreInitializationCycles=0, NumberOfInitializationCycles=0,
               NumberOfEquilibrationCycles=0, NumberOfProductionCycles=1, NumberOfBlocks=5,
               WriteBinaryRestartEvery=0, RestartFromBinaryFile=False, WriteRestartEvery=1,
               PrintEvery=1, RandomSeed=args.seed)
    for key in TUNE:
        system.pop(key, None)
    system.update(MBXPerformanceSummary=True, PrintEnergyTerms=True, OutputPDBMovie=False)

    def run(name, mode, locked=None, invalid=None):
        case = root / name
        case.mkdir()
        for item in source.iterdir():
            if item.is_file() and item.name != "simulation.json" and (
                item.suffix.lower() in (".json", ".cif", ".def") or item.name == snapshot.name
            ):
                shutil.copyfile(item, case / item.name)
        config = copy.deepcopy(sim)
        options = config["Systems"][0]
        options["MBXAcceleration"] = mode
        if mode == "AutoTune":
            options.update(TUNE)
        else:
            options.pop("MBXAutoTunePressure", None)
        if locked:
            if isinstance(locked, dict):
                options.update(locked)
            else:
                options[locked] = False
        if invalid:
            options.update(invalid)
        dump(case / "simulation.json", config)
        log = case / "run.log"
        with log.open("wb") as stream:
            result = subprocess.run([str(binary)], cwd=case, env=dict(env, RASPA_DIR=str(case)),
                                    stdout=stream, stderr=subprocess.STDOUT, timeout=args.timeout)
        if invalid:
            message = log.read_text(encoding="utf-8", errors="replace")
            matched = next(iter(invalid)) in message
            if mode == "Auto" and "MBXAutoTunePressure" in invalid:
                matched = matched or "MBXAutoTune controls require MBXAcceleration AutoTune" in message
            require(result.returncode > 0 and matched,
                    f"Expected input rejection for {invalid}, inspect {log}")
            return None
        require(result.returncode == 0, f"{name} exited {result.returncode}, inspect {log}")
        trace_flexible = options.get("MBXFlexibleWater") and env.get("RASPA_MBX_TRACE_FLEX_TRIALS") == "1"
        result = inspect(case, locked, trace_flexible)
        if mode == "AutoTune" and "MBXAutoTunePressure" in options:
            probe = (result["tune"] or {}).get("pressure_probe", {})
            require(probe.get("auto_switch_requested") is options["MBXAutoTunePressure"],
                    "Lost MBXAutoTunePressure override")
        return result

    lock = "MBXGPUInductionGraphReuse" if system["Type"] == "Framework" else "MBXGPUWaterPCGFusion"
    cases = [("ordinary", None), ("explicit_false", lock)]
    if system["Type"] != "Framework":
        cases.append(("explicit_zero_poll",
                      {"MBXGPUInductionDeviceConvergence": False,
                       "MBXGPUInductionConditionalGraph": False,
                       "MBXGPUInductionPollInterval": 0}))
    report = {"seed": args.seed, "input_dir": str(source), "executable": str(binary)}
    for label, locked in cases:
        base = run(label + "-auto", "Auto", locked)
        tuned = run(label + "-tune", "AutoTune", locked)
        report[label] = compare(base, tuned)
        print(label, tuned["tune"]["selected"], len(tuned["accepted"]), "accepted", flush=True)
    invalid = [{"MBXAutoTuneSteps": 15}, {"MBXAutoTuneSteps": 4097},
               {"MBXAutoTuneRepeats": 3}, {"MBXAutoTuneMinGain": -0.01}, {"MBXAutoTuneMinGain": 1},
               {"MBXGPUInductionPollInterval": 3}, {"MBXGPUInductionPollInterval": True}]
    for i, item in enumerate(invalid):
        run(f"invalid-{i}", "AutoTune", invalid=item)
    run("invalid-pressure-auto", "Auto", invalid={"MBXAutoTunePressure": True})
    report.update(rejected_controls=invalid, rejected_auto_pressure=True, status="passed")
    dump(root / "replay_checks.json", report)
    print(f"Passed. See {root / 'replay_checks.json'}")


if __name__ == "__main__":
    main()
