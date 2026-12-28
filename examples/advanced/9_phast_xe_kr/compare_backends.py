#!/usr/bin/env python3
"""Check PHAST CPU/CUDA parity and time identical, short GCMC runs."""

import argparse
import json
import math
import os
from pathlib import Path
import statistics
import subprocess
import sys
import time


def load_output(folder, pattern):
    (path,) = (folder / "output").glob(pattern)
    return json.loads(path.read_text(encoding="utf-8"))


def compare(cpu, gpu):
    a, b = (load_output(d, "output*.json") for d in (cpu, gpu))
    if a["output"]["MCMoveStatistics"] != b["output"]["MCMoveStatistics"]:
        raise ValueError("CPU and GPU move statistics diverged")
    if load_output(cpu, "restart*.json") != load_output(gpu, "restart*.json"):
        raise ValueError("CPU and GPU final positions diverged")
    if a["properties"]["averageLoadings"] != b["properties"]["averageLoadings"]:
        raise ValueError("CPU and GPU average loadings diverged")
    keys = ["Total potential energy [K]", "polarization [K]", "PHAST-MBD correction [K]"]
    differences = {}
    for key in keys:
        values = [d["output"]["recomputedEnergies"][key] for d in (a, b)]
        tolerance = 1e-8 if key == "polarization [K]" else 3e-6
        if not math.isclose(*values, rel_tol=0, abs_tol=tolerance):
            raise ValueError(f"{key} disagrees: {values}")
        differences[key] = abs(values[0] - values[1])
    drift = [d["output"]["drift"]["Total potential energy [K]"] for d in (a, b)]
    if not all(abs(x) <= 3e-6 for x in drift):
        raise ValueError(f"excessive drift: {drift}")
    pressures = [d["properties"]["averagePressure"]["averagePressureTensor"]["mean"] for d in (a, b)]
    for ra, rb in zip(*pressures, strict=True):
        for x, y in zip(ra, rb, strict=True):
            if not math.isclose(x, y, rel_tol=1e-9, abs_tol=1e-3):
                raise ValueError(f"pressure tensor disagrees: {x} and {y}")
    return {"absolute_differences": differences, "drift_K": drift}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--exe", default=os.environ.get("RASPA3_EXECUTABLE", "raspa3"))
    parser.add_argument("--model", choices=("phast", "phast-mbd"), default="phast-mbd")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--initialization", type=int, default=10)
    parser.add_argument("--production", type=int, default=60)
    parser.add_argument("--seed", type=int, default=24081)
    args = parser.parse_args()
    if args.repeats < 1 or args.initialization < 0 or args.production < 1:
        parser.error("invalid repetitions or cycles")
    args.directory.mkdir(parents=True, exist_ok=False)
    runner = Path(__file__).with_name("run.py")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    timings = {"cpu": [], "gpu": []}
    checks = []
    for i in range(args.repeats):
        folders = {k: args.directory / f"{k}-{i}" for k in timings}
        for backend in (("gpu", "cpu") if i % 2 else ("cpu", "gpu")):
            cmd = [sys.executable, str(runner), str(folders[backend]), "--exe", args.exe,
                   "--model", args.model, "--seed", str(args.seed),
                   "--initialization", str(args.initialization), "--production", str(args.production)]
            if backend == "gpu":
                cmd.append("--gpu")
            with folders[backend].with_suffix(".log").open("w", encoding="utf-8") as log:
                start = time.perf_counter()
                subprocess.run(cmd, env=env, check=True, stdout=log, stderr=subprocess.STDOUT)
                seconds = time.perf_counter() - start
            timings[backend].append(seconds)
            print(f"{i+1} {backend}: {seconds:.3f} s", flush=True)
        check = compare(folders["cpu"], folders["gpu"])
        checks.append(check)
        print(check, flush=True)
    median = {k: statistics.median(v) for k, v in timings.items()}
    report = {"settings": vars(args), "wall_seconds": timings, "median_seconds": median,
              "speedup": median["cpu"] / median["gpu"], "checks": checks}
    (args.directory / "comparison.json").write_text(json.dumps(report, default=str, indent=2) + "\n")
    print(f"Median wall time speedup {report['speedup']:.2f}x")


if __name__ == "__main__":
    main()
