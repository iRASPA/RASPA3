#!/usr/bin/env python3
"""Check two completed, identically seeded, fixed-N MB-pol water MC runs.

    python verify_water_resident.py REFERENCE TRIAL

Enable PrintEnergyTerms, MBXPerformanceSummary, RASPA_MBX_CACHE_STATS=1
and MBX_DIMER_ROUTE_COUNTS=1. Capture stderr in stdout.log. Where present,
also compare the optional RASPA profiling-hook decision stream. The input
and output directories of each run remain read-only.

Use --check-auto on rigid bulk water with MBXAcceleration=Auto, CUDA PME
and pressure sampling. For REFERENCE explicitly disable the four controls
in RIGID_AUTO. For TRIAL omit those keys. Omit MANUAL_ONLY in both runs.
Run both sides of the water warm-start threshold with matching MBX settings
per pair (e.g. dipole_tolerance 1e-9 and 1e-22).
"""
import argparse
import csv
import hashlib
import json
import math
import re
from pathlib import Path

KCAL = 1.6605402e-27 * 100**2 * 6.0221419947e23 / 4184.
COLUMNS = ("E_diff", "total", "E2b", "E3b", "E4b", "Edisp", "Eelec_perm", "Eelec_ind")

RIGID_AUTO = ("MBXGPUInductionWarmStart", "MBXGPURigidWaterPressureVirial",
              "MBXGPUInductionConditionalGraph", "MBXGPUInductionDeviceConvergence")
MANUAL_ONLY = ("MBXGPUResidentWaterState", "MBXGPUWaterEvaluationGraph", "MBXGPUWaterTrialRollback")


def require(test, msg):
    if not test:
        raise ValueError(msg)


def check_auto_flags(path, system, data, enabled):
    settings = json.loads((path / system["MBXSettingsFile"]).read_bytes())["MBX"]
    limit = settings.get("dipole_tolerance")
    tight = isinstance(limit, (int, float)) and 0 < limit <= 1e-22
    initial = data["initialization"]["initialConditions"]
    auto = initial["MBXAutomaticOptions"]
    execution = data["output"]["MBXMCExecution"]
    require(system.get("MBXAcceleration") == "Auto", "Expected Auto in both inputs")
    for key in RIGID_AUTO:
        require((key not in system) if enabled else (system.get(key) is False), "Unexpected input for " + key)
        expected = enabled and (key != "MBXGPUInductionWarmStart" or tight)
        require((key in auto) == expected, "Incorrect automatic selection of " + key)
        value = initial.get(key, False) if key == "MBXGPURigidWaterPressureVirial" else execution[key]
        require(value is expected, "Incorrect resolved value for " + key)
    for key in MANUAL_ONLY:
        require(key not in system and execution[key] is False, key + " must remain opt-in")
    if enabled:
        require(execution["MBXGPUInductionPollInterval"] == 0, "Unexpected host polling")
        require(execution["MBXGPUInductionBatchedChecks"] is False, "Unexpected batched polling")
    else:
        require(data["output"].get("lastPressureSampleBackend") != "gpu_isotropic", "Explicit pressure opt-out lost")


def get(path, auto=None):
    directory = path / "output"
    raw, = directory.glob("output_*.s0.json")
    restart, = directory.glob("restart*.json")
    cfg = json.loads((path / "simulation.json").read_bytes())
    s = cfg["Systems"][0]
    data = json.loads(raw.read_bytes())
    if auto is not None:
        check_auto_flags(path, s, data, auto)
    report = data["output"]
    perf = report["MBXPerformanceSummary"]
    with (directory / "energy_terms.s0.csv").open() as f:
        rows = list(csv.DictReader(f))
    stat = ("attempts", "accepted", "constructed", "stage1_passed", "stage2_tests", "stage2_accepted")
    moves = {name: [v[k] for k in stat] for name, v in perf["moves"].items()}
    require(rows and len(rows) >= sum(m[1] for m in moves.values()), "Incomplete accepted-event CSV")
    require(perf["scope"] == "production" and perf["cycles"] == cfg["NumberOfProductionCycles"], "Incomplete production")
    log = (path / "stdout.log").read_text(errors="replace")
    probes = [
        ("MBXGPUInductionWarmStart", "MBX_WATER_PCG5", "warm"),
        ("MBXGPUInductionConditionalGraph", "MBX_WATER_WHILE", "launches"),
        ("MBXGPUResidentWaterState", "MBX_WATER_RESIDENT", "partial_uploads"),
        ("MBXGPUResidentWaterState", "MBX_GPU_TRIMER_SLOTS", "patches"),
        ("MBXGPUWaterTrialRollback", "MBX_GPU_RETAINED_PAIRS", "restored"),
        ("MBXGPUWaterTrialRollback", "MBX_GPU_TRIMER_SLOTS", "reclaimed_terms"),
        ("MBXGPUWaterEvaluationGraph", "MBX_WATER_EVALUATION_GRAPH", "replays"),
    ]
    counts = {}
    for opt, label, key in probes:
        if opt == "MBXGPUInductionWarmStart" and auto is not None and not report["MBXMCExecution"][opt]:
            require(not re.search(r"^MBX_WATER_PCG5 .*?\bwarm=[1-9]", log, re.M), "Unexpected warm starts")
        if s.get(opt) or (auto and opt in RIGID_AUTO and report["MBXMCExecution"][opt]):
            n = sum(int(x) for x in re.findall(r"^"+label+r" .*?\b"+key+r"=(\d+)", log, re.M))
            counts[key] = n
            require(n > 0, opt + " inactive or insufficient trials to exercise " + key)
    if s.get("MBXGPURigidWaterPressureVirial") or auto:
        require(report.get("lastPressureSampleBackend") == "gpu_isotropic", "Pressure backend fell back")
    return cfg, rows, moves, hashlib.sha256(restart.read_bytes()).hexdigest(), counts


def check(ref, new, tol=None, check_auto=False):
    a, x, ma, ha, _ = get(ref, False if check_auto else None)
    b, y, mb, hb, paths = get(new, True if check_auto else None)
    for k in ("RandomSeed", "NumberOfEquilibrationCycles", "NumberOfProductionCycles", "Components"):
        require(a.get(k) == b.get(k), "Different " + k)
    for k in ("h2o.json", "force_field.json"):
        require((ref / k).read_bytes() == (new / k).read_bytes(), "Different " + k)
    for key, default in (("RestartFileName", "start.json"), ("MBXSettingsFile", "mbx.json")):
        left, right = (cfg["Systems"][0].get(key, default) for cfg in (a, b))
        require((ref / left).read_bytes() == (new / right).read_bytes(), "Different " + key)
    require(ma == mb, "Move counters differ")
    require(ha == hb, "Final restart differs")
    require(len(x) == len(y), "Different accepted-event counts")
    for i, (u, v) in enumerate(zip(x, y), start=1):
        require(all(u[k] == v[k] for k in ("type", "component", "N")), f"Accepted event {i} differs")
        require(all(math.isfinite(float(t[k])) for t in (u, v) for k in COLUMNS), "Non-finite energy")
    errors = {k: KCAL * max(abs(float(u[k])-float(v[k])) for u,v in zip(x,y)) for k in COLUMNS}
    if tol is not None:
        require(max(errors.values()) <= tol, "Energy tolerance exceeded: " + str(errors))
    trace = ref / "attempts.tsv"
    if trace.exists() or (new / "attempts.tsv").exists():
        require(trace.read_bytes() == (new / "attempts.tsv").read_bytes(), "Trial decisions differ")
        require(len(trace.read_bytes().splitlines()) == sum(m[0] for m in ma.values()), "Incomplete trace")
    return dict(seed=b["RandomSeed"], restart_sha256=hb, accepted=len(y), observed=paths,
                max_abs_kcal_mol=errors, decision_trace=trace.exists())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--tolerance", type=float, help="optional absolute kcal/mol gate on every recorded energy")
    parser.add_argument("--check-auto", action="store_true", help="verify explicit OFF versus rigid-water Auto")
    args = parser.parse_args()
    print(json.dumps(check(args.reference, args.candidate, args.tolerance, args.check_auto), indent=2))
