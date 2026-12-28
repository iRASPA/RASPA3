"""Compare two local RASPA3 builds on identical bond-dipole workloads.

Run on an idle host. Each JSON line contains the original paired measurements,
the median candidate/reference time ratio and any failed limits. Exit nonzero
for incomplete measurements, numerical errors or performance regressions.
"""
import argparse
import json
import math
from pathlib import Path
import statistics
import subprocess
import sys


def workloads(full, walker_scaling=False, worker_scaling=False):
    # name, molecules, cycles, walkers, threads, extra benchmark arguments
    if worker_scaling:
        for threads in (1, 2, 4, 8):
            yield "walkers", 64, 12, 8, threads, ["--walkers", "8", "--threads", str(threads)]
        return
    if walker_scaling:
        for walkers in (16, 32, 64):
            yield "walkers", 64, 6, walkers, 2, ["--walkers", str(walkers), "--threads", "2"]
        return
    for population, cycles in [(12, 150), (128, 20)]:
        yield "ewald_direct_polarization", population, cycles, None, None, ["--reciprocal-only"]
    yield "cfcmc", 32, 400, None, None, ["--fractional", "--ewald-guest"]
    for walkers in (2, 8):
        yield "walkers", 64, 12, walkers, 2, ["--walkers", str(walkers), "--threads", "2"]
    if full:
        yield "ewald_direct_polarization", 384, 5, None, None, ["--reciprocal-only"]
        yield "walkers", 64, 12, 8, 8, ["--walkers", "8"]


def check(row, repeats, time_limit, rss_limit):
    def positive(value):
        return math.isfinite(value) and value > 0

    times = row["production_seconds_runs"]
    reference = row["baseline_production_seconds_runs"]
    if len(times) != repeats or len(reference) != repeats or not all(map(positive, times + reference)):
        raise ValueError("Invalid production timings")
    for key in ("max_abs_drift_K", "baseline_max_abs_drift_K"):
        if not 0 <= row[key] <= 1.e-6:
            raise ValueError(f"Invalid {key}")
    if row["case"] in ("cfcmc", "cbcfcmc"):
        for stage in ("Insertion", "Deletion", "Lambda"):
            sample = row["fractional_stages"][stage]
            if not (0 < sample["accepted"] <= sample["attempts"] and math.isfinite(sample["attempts"])
                    and positive(sample["ewald_seconds"]) and positive(sample["polarization_seconds"])):
                raise ValueError(f"Inactive or invalid fractional stage {stage}")

    failures = []
    ratio = statistics.median(t / ref for t, ref in zip(times, reference, strict=True))
    row["time_ratio"] = ratio
    if ratio > 1 + time_limit and statistics.median(times) - statistics.median(reference) > 0.01:
        failures.append("production time")
    if sys.platform in ("darwin", "linux"):
        rss, base = row["max_process_rss_bytes"], row["baseline_max_process_rss_bytes"]
        if not positive(rss) or not positive(base):
            raise ValueError("Invalid peak RSS")
        row["rss_ratio"] = rss / base
        if rss - base > max(base * rss_limit, 4 * 1024**2):
            failures.append("peak RSS")
    row["regressions"] = failures
    return failures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=Path(__file__).resolve().parents[1] / "build/app/raspa3")
    parser.add_argument("--baseline-exe", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--time-limit", type=float, default=0.15, help="allowed relative increase in production time")
    parser.add_argument("--rss-limit", type=float, default=0.10, help="allowed relative increase in peak RSS")
    suite = parser.add_mutually_exclusive_group()
    suite.add_argument("--walker-scaling", action="store_true",
                       help="measure 16, 32 and 64 walkers with two workers only")
    suite.add_argument("--worker-scaling", action="store_true",
                       help="hold eight walkers fixed and sweep one, two, four and eight workers")
    suite.add_argument("--full", action="store_true", help="also check a second reciprocal tile and eight workers")
    args = parser.parse_args()
    if args.repeats < 3 or not all(math.isfinite(x) and x >= 0 for x in (args.time_limit, args.rss_limit)):
        parser.error("Use at least three repeats and finite nonnegative limits")

    bench = Path(__file__).with_name("benchmark_bond_dipoles.py")
    command = [sys.executable, "-B", str(bench), "--exe", str(args.exe), "--baseline-exe",
               str(args.baseline_exe), "--repeats", str(args.repeats)]
    failed = False
    for name, count, cycles, walkers, threads, options in workloads(args.full, args.walker_scaling, args.worker_scaling):
        result = subprocess.check_output(command + ["--molecules", str(count), "--cycles", str(cycles)] + options,
                                         text=True)
        rows = [json.loads(line) for line in result.splitlines()]
        expected = ["cfcmc", "cbcfcmc"] if name == "cfcmc" else [name]
        if [row["case"] for row in rows] != expected:
            raise ValueError(f"Expected exactly {expected}")
        for row in rows:
            if (row["initial_molecules"], row["cycles"], row.get("walkers"), row.get("worker_threads")) != (
                    count, cycles, walkers, threads):
                raise ValueError(f"Wrong workload for {name}")
            failures = check(row, args.repeats, args.time_limit, args.rss_limit)
            if name == "walkers":
                row["walkers_per_worker"] = walkers / threads
                for prefix in ("", "baseline_"):
                    timings = row[prefix + "production_seconds_runs"]
                    median = statistics.median(timings)
                    row[prefix + "moves_per_second"] = row["production_moves"] / median
                    row[prefix + "relative_mad"] = statistics.median(abs(t - median) for t in timings) / median
            print(json.dumps(row, allow_nan=False), flush=True)
            if failures:
                failed = True
                print(f"{row['case']} N={count} walkers={walkers} exceeded {', '.join(failures)}", file=sys.stderr)
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
