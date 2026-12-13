"""Compare two matched flexible-water PCG runs. Usage: reference case, trial case."""
import argparse
import csv
import json
import math
import re
from pathlib import Path

UNIT = 1.6605402e-27 * 100**2 * 6.0221419947e23 / 4184.0
SWITCHES = (
    "MBXGPUInductionWarmStart",
    "MBXGPUInductionDeviceConvergence",
    "MBXGPUInductionBlockCache",
    "MBXGPUWaterElectrostaticNeighborList",
    "MBXGPUOptimizedPMEInterpolation",
    "MBXGPUWaterPMEFirst",
    "MBXGPUWaterPolarizableSitesOnly",
    "MBXGPUWaterConcurrentPIP",
    "MBXGPUWaterPCGFusion",
    "MBXGPUWaterDimerWarps",
    "MBXGPUWaterIncrementalField",
    "MBXGPUWaterESP",
)


def read(path):
    return json.loads(path.read_bytes())


def load_run(root):
    data = root / "output"
    (output,) = data.glob("output_*.json")
    (restart,) = data.glob("restart*.json")
    deck = read(root / "simulation.json")
    report = read(output)["output"]
    stats = report["MBXPerformanceSummary"]
    if not stats["closure"]["valid"] or stats["cycles"] != deck["NumberOfProductionCycles"]:
        raise ValueError("Incomplete production run")
    if not stats["evaluations"]["uncached_exact_scalar"]:
        raise ValueError("No uncached evaluations")
    if stats["gpu_and_cache"]["gpu_pme_calls"] != stats["evaluations"]["uncached_exact_scalar"]:
        raise ValueError("Missing GPU PME evaluations")
    if deck["Systems"][0].get("MBXGPUWaterESP"):
        log = (root / "run.log").read_text(errors="replace")
        counters = re.findall(r"MBX_WATER_ESP full=(\d+) direct=(\d+) pressure=(\d+) mesh=(\S+)", log)
        if not counters or any(row[3] != "20x20x20" for row in counters):
            raise ValueError("Expected W512 ESP mesh in run.log. Set RASPA_MBX_CACHE_STATS=1")
        if sum(int(row[0]) for row in counters) < stats["evaluations"]["uncached_exact_scalar"]:
            raise ValueError("Missing full ESP energy evaluations")
    for flag in SWITCHES:
        value = deck["Systems"][0].pop(flag, False)
        if report["MBXMCExecution"].get(flag, False) != value:
            raise ValueError("Input/output mismatch for " + flag)
    state = read(restart)
    moves = {
        name: [row[k] for k in ("attempts", "constructed", "accepted", "stage1_passed", "stage2_tests", "stage2_accepted")]
        for name, row in stats["moves"].items()
    }
    with (data / "energy_terms.s0.csv").open(encoding="utf8") as stream:
        accepted = list(csv.DictReader(stream))
    if not accepted:
        raise ValueError("Need accepted energy logging")
    trials = []
    if (root / "run.log").exists():
        trials = [s.split()[1:] for s in (root / "run.log").read_text(errors="replace").splitlines()
                  if s.startswith("FLEX_TRIAL ")]
    return deck, state, moves, accepted, trials, report["mbxRawEnergyTerms [kcal/mol]"]


def max_error(x, y):
    if len(x) != len(y) or not x:
        raise ValueError("Unmatched energy samples")
    errors = [abs(float(v) - float(w)) for v, w in zip(x, y)]
    if not all(math.isfinite(v) for v in errors):
        raise ValueError("Nonfinite energy")
    return max(errors)


def compare(reference, trial, atol, require_trace=False, trial_atol=None):
    for filename in ("start.json", "mbx.json", "force_field.json", "h2o.json"):
        if read(reference / filename) != read(trial / filename):
            raise ValueError("Different inputs " + filename)
    deck, state, moves, events, trace, terms = load_run(reference)
    deck2, state2, moves2, events2, trace2, terms2 = load_run(trial)
    if deck != deck2 or moves != moves2:
        raise ValueError("Different MC inputs or acceptance counts")
    if any(state[k] != state2[k] for k in ("h2o", "SimulationBox")):
        raise ValueError("Final coordinates or cell differ")
    ids = lambda rows: [(r["type"], r["component"], r["N"]) for r in rows]
    if ids(events) != ids(events2):
        raise ValueError("Different sequences of accepted move types")
    errors = {name: max_error([a[name] for a in events], [a[name] for a in events2]) * UNIT
              for name in ("E_diff", "Eelec_perm", "Eelec_ind", "mbx_tot")}
    if terms.keys() != terms2.keys():
        raise ValueError("Different MBX term sets")
    errors["final"] = max_error(list(terms.values()), [terms2[k] for k in terms])
    if trial_atol is not None or require_trace or trace or trace2:
        if not trace or [(x[0], x[4:]) for x in trace] != [(x[0], x[4:]) for x in trace2]:
            raise ValueError("Missing or mismatched molecular trial trace")
        for i, key in enumerate(("delta", "permanent", "induction"), 1):
            errors["trial_" + key] = max_error([x[i] for x in trace], [x[i] for x in trace2])
    if trial_atol is not None and errors["trial_delta"] > trial_atol:
        raise ValueError(f"Trial energy differences above {trial_atol} kcal/mol: {errors['trial_delta']}")
    if max(errors.values()) > atol:
        raise ValueError(f"Energy differences above {atol} kcal/mol: {errors}")
    return {"max_absolute_errors_kcal_mol": errors, "accepted_log_rows": len(events), "molecular_trials": len(trace)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("trial", type=Path)
    parser.add_argument("--atol", type=float, default=1.0e-11, help="absolute tolerance in kcal/mol per box")
    parser.add_argument("--require-trace", action="store_true")
    parser.add_argument("--trial-atol", type=float, help="additional bound on matched molecular trial delta U (kcal/mol)")
    args = parser.parse_args()
    if not math.isfinite(args.atol) or args.atol < 0:
        parser.error("invalid energy tolerance")
    if args.trial_atol is not None and (not math.isfinite(args.trial_atol) or args.trial_atol < 0):
        parser.error("invalid trial tolerance")
    print(json.dumps(compare(args.reference, args.trial, args.atol, args.require_trace, args.trial_atol), indent=2))
