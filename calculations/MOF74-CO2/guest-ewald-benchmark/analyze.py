#!/usr/bin/env python3
"""Compare completed, matched block-GCMC workloads prepared by prepare.sh."""
import argparse
import hashlib
import json
import math
import re
from pathlib import Path
from statistics import fmean, stdev

from set_mode import MODES

MODEL_FILES = ("start.json", "Mg_MOF74_pacman.cif", "force_field.json", "mbx.json", "co2.json")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def key_values(line):
    return dict(item.split("=", 1) for item in line.split()[1:] if "=" in item)


def native_rows(lines, marker, fields):
    rows = []
    for line in lines:
        parts = line.split(",")
        if parts[0] == marker:
            require(len(parts) == fields + 1, f"unexpected {marker} trace format")
            rows.append(parts[1:])
    return rows


def block_errors(values):
    """Return SE estimates at successive batch sizes; the caller assesses convergence."""
    results = {}
    span = 1
    while len(values) >= 16:
        results[span] = stdev(values) / math.sqrt(len(values))
        values = [(x + y) / 2 for x, y in zip(values[::2], values[1::2])]
        span *= 2
    return results


def summarize(directory):
    gpu, ge, full = MODES[directory.name]
    job_info = (directory / "job_info.txt").read_text().splitlines()
    info = dict(line.split(" ", 1) for line in job_info if " " in line)
    launched = dict(line[4:].split("=", 1) for line in job_info if line.startswith("env ") and "=" in line[4:])
    require(info.get("exit_status") == "0" and "signals" not in info, "incomplete or interrupted process")
    require(info.get("mode") == directory.name, "launcher mode does not match its directory")
    env = dict(line.split("=", 1) for line in (directory / "mode.env").read_text().splitlines())
    steps = int(env["RASPA_MBX_STEPS_PER_CYCLE"])
    require(re.fullmatch(r"[a-fA-F0-9]{64}", info.get("executable_sha256", "")) and info.get("host")
            and int(info["threads"]) > 0, "missing executable/host/thread provenance")
    require(launched.get("MBX_GPU_ELECTROSTATICS") == str(full) and launched.get("MBX_GPU_FRAMEWORK_FIELD") == "0"
            and launched.get("RASPA_MBX_STEPS_PER_CYCLE") == str(steps), "recorded launcher settings differ")
    data = json.loads((directory / "simulation.json").read_text())
    cycles = data["NumberOfProductionCycles"]
    system = data["Systems"][0]
    require(system.pop("MBXUseGPUPME") is gpu and system.pop("MBXBlockGuestEwald") is ge,
            "input reference or device differs from the mode")
    require(int(env["MBX_GPU_ELECTROSTATICS"]) == full and env["BENCHMARK_MODE"] == directory.name,
            "full-GPU setting or reference mode was changed")
    block = system["MBXCBMCBlockLength"]
    require(block > 0 and steps > 0 and cycles > 0 and steps * cycles % block == 0,
            "the production window ends inside a block")
    stdout = (directory / "stdout.txt").read_text().splitlines()
    stderr = (directory / "stderr.txt").read_text().splitlines()
    clocks = native_rows(stdout, "MBX_BLOCK_CLOCK", 6)
    blocks = native_rows(stdout, "MBX_BLOCK", 18)
    ge_rows = native_rows(stdout, "MBX_GE_BLOCK", 14)
    attempts = cycles * steps
    require(len(clocks) == cycles and len(blocks) == attempts // block, "incomplete production trace")
    for index, row in enumerate(clocks):
        before, after = index * steps, (index + 1) * steps
        require(list(map(int, row)) == [index, steps, after, after // block - before // block,
                                        after // block, after % block], "inconsistent native move/block clock")
    require(all(int(row[0]) == index and int(row[1]) == block and int(row[11]) in (0, 1)
                for index, row in enumerate(blocks)), "inconsistent block history")
    require([int(row[0]) for row in ge_rows if int(row[1]) == 1] == (list(range(len(blocks))) if ge else []),
            "guest Ewald endpoint history does not match the requested reference")
    stats = [key_values(line) for line in stderr if line.startswith("MBX_CACHE_STATS ")]
    require(len(stats) == 1, "missing or ambiguous native MBX statistics")
    cache = {key: int(value) for key, value in stats[0].items()}
    require(not any("guest Ewald reference is not used" in line for line in stderr), "guest Ewald fallback")
    require(cache["exact_calls"] > 0 and cache["host_calls"] > 0, "target or rigid framework field was inactive")
    for key in ("guest_ewald_trials", "electrostatics_skipped"):
        require((cache[key] > 0) == ge, f"unexpected {key}")
    require(cache.get("gpu_framework_fallbacks", 0) == 0 and cache.get("gpu_framework_calls", 0) == 0,
            "unexpected GPU framework-field use or fallback")
    devices = [key_values(line) for line in stderr if line.startswith("MBX_GPU_ELEC_STATS ")]
    require(not any(int(s["fallback"]) for s in devices), "GPU electrostatics fallback")
    full_exact = sum(int(s["co2_exact"]) for s in devices)
    require((full_exact > 0) == bool(full), "full GPU CO2 electrostatics activity disagrees with the mode")
    if not full:
        require((cache["gpu_pme_calls"] > 0) == gpu, "reciprocal GPU PME activity disagrees with the mode")
    outputs = list((directory / "output").glob("output_*.s0.json"))
    require(len(outputs) == 1, "expected a single native output JSON")
    duration = json.loads(outputs[0].read_text())["output"]["cpuTimings"]["production"]
    require(math.isfinite(duration) and duration > 0, "invalid native production duration")
    wall = float(info["wall_seconds"])
    require(math.isfinite(wall) and wall > 0, "invalid process wall time")
    molecule_counts = [int(row[4]) for row in blocks]
    retained_energy = [float(row[15]) * 0.01 for row in blocks]  # RASPA physical unit = 10 J/mol.
    require(all(math.isfinite(value) for value in retained_energy), "nonfinite retained energy")
    model = {file: hashlib.sha256((directory / file).read_bytes()).hexdigest() for file in MODEL_FILES}
    common = {"input": data, "files": model, "steps_per_cycle": steps, "host": info["host"],
              "threads": int(info["threads"]), "executable_sha256": info["executable_sha256"],
              "shared_libraries": sorted(line.split(" (0x", 1)[0] for line in job_info if line.startswith("library ")),
              "common_environment": {k: v for k, v in launched.items()
                                     if k != "MBX_GPU_ELECTROSTATICS" and k != "CUDA_VISIBLE_DEVICES"}}
    result = dict(mode=directory.name, seed=data["RandomSeed"], attempted_moves=attempts, completed_blocks=len(blocks),
                  wall_s=wall, production_s=duration, ms_per_attempt=1000 * duration / attempts,
                  outer_acceptance=fmean(int(row[11]) for row in blocks), mean_N=fmean(molecule_counts),
                  mean_U_kJ_per_mol_box=fmean(retained_energy), se_N_by_batch_size=block_errors(molecule_counts),
                  guest_ewald_trials=cache["guest_ewald_trials"], gpu_pme_calls=cache["gpu_pme_calls"],
                  full_gpu_co2_exact_calls=full_exact)
    timings = {}
    for line in stderr:
        if line.startswith("MBX_TERM_TIMING "):
            parts = key_values(line)
            name = parts.pop("model")
            require(name not in timings, "duplicate MBX model timing")
            timings[name] = {k: (int(v) if k in ("calls", "hits") else float(v)) for k, v in parts.items()}
        elif line.startswith("MBX_GUEST_EWALD_TIMING "):
            result["guest_ewald_timing"] = {k: float(v) for k, v in key_values(line).items()}
    if launched.get("RASPA_MBX_TERM_TIMING") == "1":
        require(timings, "term profiling requested but no native model timings were emitted")
    if timings:
        result["mbx_term_timing"] = timings
    return common, result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", nargs="*", type=Path, default=[Path(__file__).resolve().parent / "runs"])
    args = parser.parse_args()
    failures = []
    for root in args.runs:
        phase_errors = []
        modes = sorted(p.parent for p in root.glob("*/mode.env") if not p.parent.name.startswith("."))
        require(modes, f"no prepared modes in {root}")
        results, conditions = [], {}
        for directory in modes:
            try:
                cohort, result = summarize(directory)
            except (OSError, ValueError, KeyError, IndexError, TypeError) as error:
                phase_errors.append(f"{directory}: {error}")
                continue
            conditions[directory.name] = cohort
            results.append(result)
        matched = bool(results) and all(c == next(iter(conditions.values())) for c in conditions.values())
        if results and not matched:
            phase_errors.append(f"{root}: settings, model files, host, threads, executable or recorded runtime conditions differ across modes")
        # Ratios are meaningful within this seed/workload only.
        if matched and len(results) == len(modes):
            reference = next((r for r in results if r["mode"] == "cpu"), None)
            if reference:
                for row in results:
                    row["speedup_vs_cpu"] = reference["production_s"] / row["production_s"]
        print(f"\n{root}")
        print("mode           attempts   blocks   production_s   ms/attempt   outer_acceptance   speedup_vs_cpu")
        for row in results:
            speed = f"{row['speedup_vs_cpu']:.3f}" if "speedup_vs_cpu" in row else "-"
            print(f"{row['mode']:13} {row['attempted_moves']:9} {row['completed_blocks']:8} "
                  f"{row['production_s']:14.4f} {row['ms_per_attempt']:12.3f} {row['outer_acceptance']:18.3f} {speed:>16}")
        failures.extend(phase_errors)
        (root / "summary.json").write_text(json.dumps({"matched": matched and len(results) == len(modes),
            "conditions": conditions, "results": results, "errors": phase_errors}, indent=2, allow_nan=False) + "\n")
    if failures:
        parser.exit(1, "\n".join(failures) + "\n")


if __name__ == "__main__":
    main()
