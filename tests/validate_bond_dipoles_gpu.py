"""Run resident bond-dipole regression tests and benchmarks on a selected GPU backend.

Run from the RASPA3 checkout after building raspa3 and unit_tests_raspakit.
Write JSON lines to stdout and test progress to stderr. A missing backend,
skipped test, failed numerical check or incomplete trajectory fails the run.
"""
import argparse
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]


def commands(args):
    build = args.build.resolve()
    tests = build / "tests/raspakit-tests/unit_tests_raspakit"
    yield [str(tests), f"--gtest_filter=spatial_decomposition/SpatialDecompositionDevice.*/{args.device}"], 0
    bench = [sys.executable, "-B", str(ROOT / "tests/benchmark_bond_dipoles_md.py"),
             "--exe", str(build / "app/raspa3"), "--device", args.device, "--initialization", "0",
             "--max-drift", "0.001"]
    # The same bulk system must work with and without induced moments, with
    # no permanent dipoles to activate the field kernels on its behalf.
    yield bench + ["--charges-only", "--direct-polarization", "both", "--molecules", "64",
                   "--steps", "800", "--restart", "--repeats", "5"], 2
    mutual = bench + ["--mutual-polarization", "--steps", str(args.steps), "--restart", "--repeats", "1"]
    yield mutual + ["--charges-only", "--molecules", "64"], 1
    # The single cell can contract below twice the neighbour-list radius in NPTPR.
    yield mutual + ["--mixed-group", "Flexible", "--unit-cells", "2", "2", "2",
                    "--molecules", "32", "--stability"], 4
    bench += ["--direct-polarization", "on"]
    mobile = bench + ["--flexible-irmof"]
    for field, framework, guest in [("ewald", "9", "8.5"), ("real", "8.5", "7.5"), ("none", "7.5", "9")]:
        model = mobile + ["--scaled-14", "--guest-field", field, "--framework-cutoff", framework,
                          "--molecule-cutoff", guest, "--steps", str(args.steps)]
        yield model + ["--species", "3", "--molecules", "12", "--stability"], 4
        # Methane contributes to the energy matrix without a permanent-source FFT.
        yield model + ["--molecules", "16", "--methane", "16", "--nptpr", "--restart", "--repeats", "1"], 1
    # Leave room for shear above twice the 9 Å cutoff at the same guest density.
    yield bench + ["--mixed-group", "Flexible", "--six-axes", "--unit-cells", "2", "2", "2",
                   "--molecules", "32", "--nptpr", "--guest-field", "none",
                   "--steps", str(args.steps), "--restart", "--repeats", "1"], 1
    timing = mobile + ["--molecules", "64", "--species", "2", "16", "64",
                       "--sample-every", "4", "--steps", "800", "--repeats", "5"]
    if args.baseline_exe:
        timing.extend(["--baseline-exe", str(args.baseline_exe.resolve())])
    yield timing, 3


def check_tests(output):
    passed = re.search(r"^\[  PASSED  \] (\d+) tests?", output, re.MULTILINE)
    if not passed or not int(passed[1]) or "[  SKIPPED ]" in output:
        raise RuntimeError("The selected backend must run every device test")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", required=True, choices=["CUDA", "Metal", "OpenCL"])
    parser.add_argument("--build", type=Path, default=ROOT / "build")
    parser.add_argument("--steps", type=int, default=2000, help="steps per stability trajectory")
    parser.add_argument("--baseline-exe", type=Path, help="reference binary for paired production timings")
    parser.add_argument("--dry-run", action="store_true", help="print the commands without running them")
    args = parser.parse_args()
    if args.steps < 40:
        parser.error("Restart comparisons require at least 40 steps")
    env = dict(os.environ, GTEST_COLOR="no")
    env.pop("RASPA_GPU_PROFILE", None)
    for cmd, expected in commands(args):
        print(shlex.join(cmd), file=sys.stderr, flush=True)
        if args.dry_run:
            continue
        # Some unit tests write checkpoints in their current directory.
        with tempfile.TemporaryDirectory() as work:
            result = subprocess.run(cmd, cwd=work, env=env, text=True, stdout=subprocess.PIPE)
        if not expected or result.returncode:
            print(result.stdout, file=sys.stderr)
        result.check_returncode()
        if not expected:
            check_tests(result.stdout)
            continue
        rows = [json.loads(line) for line in result.stdout.splitlines()]
        if len(rows) != expected or any(r["device"] != args.device for r in rows):
            raise RuntimeError("Missing or unexpected benchmark output")
        if "--mutual-polarization" in cmd:
            if not all(r.get("mutual_polarization") and r["pcg_mean_iterations"] > 0 for r in rows):
                raise RuntimeError("Missing mutual polarization diagnostics")
        elif "--charges-only" in cmd:
            controls = [(r["guest_dipoles"], r["direct_polarization"]) for r in rows]
            if controls != [(0, False), (0, True)]:
                raise RuntimeError("Missing bulk charge control or polarized trajectory")
        if "--stability" in cmd and [r["ensemble"] for r in rows] != ["NVE", "NVT", "NPT", "NPTPR"]:
            raise RuntimeError("Incomplete stability sweep")
        for row in rows:
            if "--sample-every" not in cmd and not 0 <= row["max_restart_error"] <= 1.e-4:
                raise RuntimeError("Invalid restart result")
            print(json.dumps(row, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
