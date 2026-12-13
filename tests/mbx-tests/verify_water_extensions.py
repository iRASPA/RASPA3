"""Replay independent GPU extensions on a 63^3 PME mesh using the flexible W512 example.

Run on a CUDA 12.4+ device with the MathDx-enabled companion library:
    python -B tests/mbx-tests/verify_water_extensions.py /path/to/raspa3 NEW_RESULT_DIR
The CUDA device and library search path are inherited from the calling job.
"""
import argparse
from collections import Counter
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

import verify_water_pcg_replay as replay

FIXTURE = Path(__file__).resolve().parents[2] / "examples/raspa3_mbx/10_flexible_water512"
EXTENSIONS = {
    "MBXGPUInductionConditionalGraph": "conditional",
    "MBXGPUWaterPermanentFieldOverlap": "permanent_overlap",
    "MBXGPUInductionNeighborPreconditioner": "neighbor_pcg",
    "MBXGPUWaterCuFFTDx": "dx",
    "MBXGPUWaterESPGuess": "esp_guess",
    "MBXGPUWaterMixedGuess": "mixed_guess",
}
OVERLAP = "MBXGPUOverlapNonElectrostatics"
CELL_LIST = "MBXGPURealSpaceCellList"


def counters(log, prefix):
    totals = Counter()
    for line in log.splitlines():
        if line.startswith(prefix + " "):
            totals.update({key: int(value) for key, value in re.findall(r"(\w+)=(\d+)", line)})
    return totals


def run_case(args, name, flags, reject=None):
    case = args.results / name
    shutil.copytree(args.results / "input", case)
    deck = replay.read(case / "simulation.json")
    system = deck["Systems"][0]
    # Fix the cell so that the cuFFTDx specialization stays on the same PME mesh.
    system.update(VolumeMoveProbability=0.0, MBXVolumeDelayedAcceptance=False)
    system.update(flags)
    (case / "simulation.json").write_text(json.dumps(deck, indent=2) + "\n", encoding="utf8")
    env = {k: v for k, v in os.environ.items() if not k.startswith(("MBX_GPU_", "RASPA_MBX_"))}
    env.update(RASPA_DIR=str(case), MBX_GPU_ELECTROSTATICS="1", RASPA_MBX_STEPS_PER_CYCLE=str(args.steps),
               RASPA_MBX_CACHE_STATS="1", RASPA_MBX_TRACE_FLEX_TRIALS="1", RASPA_INFLUENCE_LAYOUT_REPORT="1",
               MBX_GPU_PME_REUSE_STATS="1")
    with (case / "run.log").open("wb") as stream:
        result = subprocess.run([str(args.executable)], cwd=case, env=env, stdout=stream, stderr=subprocess.STDOUT)
    log = (case / "run.log").read_text(errors="replace")
    if reject:
        if not result.returncode or not re.search(reject, log, re.I):
            raise ValueError(f"Expected rejection matching {reject!r}, exit {result.returncode}")
        return {"rejected": True, "returncode": result.returncode}
    result.check_returncode()
    (out,) = (case / "output").glob("output_*.json")
    report = replay.read(out)["output"]
    execution = report["MBXMCExecution"]
    for flag in (*EXTENSIONS, OVERLAP, CELL_LIST):
        if execution.get(flag) is not system.get(flag, flag == OVERLAP):
            raise ValueError(f"Missing or incorrect {flag} in MBXMCExecution")
    cells = counters(log, "MBX_GPU_WATER_CELL_STATS")
    if (cells["builds"] > 0) != system.get(CELL_LIST, False) or cells["fallbacks"]:
        raise ValueError(f"Unexpected water cell-list statistics: {dict(cells)}")
    paths = counters(log, "MBX_WATER_EXTENSIONS")
    for key, path in EXTENSIONS.items():
        if (paths[path] > 0) != system.get(key, False):
            raise ValueError(f"Unexpected activation of {key}: {dict(paths)}")
    mesh = re.findall(r"MBX_INFLUENCE_LAYOUT water enabled=\d+ mesh=(\S+)", log)
    # The ESP predictor creates its own auxiliary mesh. The final PME solve keeps the original grid.
    expected_meshes = {"63x63x63", "20x20x20"} if paths["esp_guess"] else {"63x63x63"}
    if set(mesh) != expected_meshes or mesh[0] != "63x63x63" or mesh[-1] != "63x63x63":
        raise ValueError(f"Expected {expected_meshes} and final 63^3 PME, saw {mesh}")
    loop = counters(log, "MBX_WATER_WHILE")
    if paths["conditional"] and not (loop["launches"] and loop["active_steps"]):
        raise ValueError("No actual conditional loop iterations")
    packed = counters(log, "MBX_PACKED_EVALUATIONS")
    if not packed["n"] or not packed["single"]:
        raise ValueError("No packed energy transfers")
    values = replay.compare(args.results / "pme", case, args.atol, require_trace=True)
    return dict(values, extension_counts=dict(paths), conditional_loop=dict(loop), packed=dict(packed),
                overlap=execution[OVERLAP], mesh=mesh[0], cells=dict(cells),
                exact_evals=report["MBXPerformanceSummary"]["evaluations"]["uncached_exact_scalar"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("results", type=Path, help="new directory for inputs, logs and summary.json")
    parser.add_argument("--fixture", type=Path, default=FIXTURE)
    parser.add_argument("--steps", type=int, default=128, help="MC attempts per production cycle")
    parser.add_argument("--atol", type=float, default=1e-9, help="absolute tolerance in kcal/mol per box")
    parser.add_argument("--skip-dx", action="store_true", help="build without MathDx")
    parser.add_argument("--skip-conditional", action="store_true", help="build without CUDA conditional graphs")
    args = parser.parse_args()
    if args.steps <= 0 or not math.isfinite(args.atol) or args.atol < 0:
        parser.error("invalid step count or absolute tolerance")
    args.executable = args.executable.resolve(strict=True)
    args.results = args.results.resolve()
    args.results.mkdir(parents=True)
    subprocess.run([sys.executable, "-B", str(args.fixture / "prepare_gpu_npt.py"), str(args.results / "input"),
                    "--preset", "pme", "--equilibration", "0", "--production", "1"], check=True)
    replay.SWITCHES = tuple(dict.fromkeys((*replay.SWITCHES, *EXTENSIONS, OVERLAP, CELL_LIST)))
    cases = [("pme", {OVERLAP: True}, None),
             ("off", {OVERLAP: True, **dict.fromkeys(EXTENSIONS, False)}, None),
             ("overlap_off", {OVERLAP: False}, None),
             ("cell_list", {OVERLAP: True, CELL_LIST: True}, None)]
    summary = {"steps": args.steps, "atol_kcal_mol": args.atol, "skipped": [], "cases": {}, "failures": {}}
    for flag, name in EXTENSIONS.items():
        if (name == "dx" and args.skip_dx) or (name == "conditional" and args.skip_conditional):
            summary["skipped"].append(name)
        else:
            cases.append((name, {OVERLAP: True, flag: True}, None))
    cases.extend([
        ("typo", {"MBXGPUWaterMixedGuessTypo": True}, r"unknown system input.*MBXGPUWaterMixedGuessTypo"),
        ("conflict", {"MBXGPUWaterESPGuess": True, "MBXGPUWaterMixedGuess": True},
         r"predictor|MBXGPUWater(?:Mixed|ESP)Guess|initial guess"),
    ])
    for name, flags, reject in cases:
        try:
            summary["cases"][name] = run_case(args, name, flags, reject)
            print(name, summary["cases"][name], flush=True)
        except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
            summary["failures"][name] = str(error)
            print(name, "FAILED", error, flush=True)
        (args.results / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf8")
    return int(bool(summary["failures"]))


if __name__ == "__main__":
    sys.exit(main())
