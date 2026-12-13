"""Compare bulk CPU and full CUDA MB-pol beyond the W512 dispatch boundary.

Run explicitly on a CUDA node. The short replay fixes the attempted moves per
cycle. Pass --steps 0 for normal full production cycles. The 513 test uses
a partially filled replicated cell as a dispatch check only.
"""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import time

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "raspa3_mbx"
KCAL = 1.6605402e-27 * 100**2 * 6.0221419947e23 / 4184.0


def read(path):
    return json.loads(path.read_bytes())


def write(path, obj):
    path.write_text(json.dumps(obj, indent=2) + "\n")


def prepare(case, count, flexible, gpu, cycles, seed):
    case.mkdir()
    src = EXAMPLES / ("10_flexible_water512" if flexible else "8_gpu_water512")
    for name in ("force_field.json", "h2o.json"):
        shutil.copyfile(src / name, case / name)
    settings = read(src / "mbx.json")
    settings["MBX"].update(realspace_cutoff=9., alpha_ewald_elec=.6, grid_density_elec=2.5,
                           spline_order_elec=6, alpha_ewald_disp=.6, grid_density_disp=2.5,
                           spline_order_disp=6, dipole_tolerance=1.e-24)
    write(case / "mbx.json", settings)
    deck = read(src / "simulation.json")
    deck.update(NumberOfProductionCycles=cycles, NumberOfEquilibrationCycles=0,
                PrintEvery=1, WriteRestartEvery=1, RandomSeed=seed)
    system, = deck["Systems"]
    for key in list(system):
        if key.startswith("MBX") and key not in ("MBXSettingsFile", "MBXFlexibleWater"):
            del system[key]
    system.update(MBXDelayedAcceptance=False, PrintEnergyTerms=True, MBXPerformanceSummary=True)
    if gpu:
        system.update(MBXAcceleration="Auto", MBXDevice="CUDA", MBXElectrostatics="PME")
    else:
        system.update(MBXUseGPUPME=False, MBXReuseStateEnergy=True)
    length, width, depth = system["BoxLengths"]
    nx, ny = (1, 1) if count <= 512 else (2, 1) if count <= 1024 else (2, 2)
    coords = read(src / "start.json")["h2o"]
    assert len(coords) == 3 * 512
    xyz = [[x + i*length, y + j*width, z] for i in range(nx) for j in range(ny) for x, y, z in coords]
    system["BoxLengths"] = [length*nx, width*ny, depth]
    write(case / "start.json", {"h2o": xyz[:3*count]})
    write(case / "simulation.json", deck)


def run(args, gpu):
    label = "gpu" if gpu else "cpu"
    case = args.directory / label
    prepare(case, args.waters, args.flexible, gpu, args.cycles, args.seed)
    env = {k: v for k, v in os.environ.items() if not k.startswith(("RASPA_MBX_", "MBX_GPU_"))}
    env.update(RASPA_DIR=str(case), RASPA_MBX_CACHE_STATS="1", MBX_GPU_ELECTROSTATICS=str(int(gpu)))
    if args.steps:
        env["RASPA_MBX_STEPS_PER_CYCLE"] = str(args.steps)
    started = time.monotonic()
    with (case / "run.log").open("wb") as f:
        status = subprocess.run([args.binary], cwd=case, env=env, stdout=f, stderr=subprocess.STDOUT)
    elapsed = time.monotonic() - started
    log = (case / "run.log").read_text(errors="replace")
    if status.returncode:
        raise RuntimeError(f"{label} failed\n{log[-1200:]}")
    out = case / "output"
    report, = out.glob("output_*.json")
    restart, = out.glob("restart*.json")
    data = read(report)["output"]
    stats = data["MBXPerformanceSummary"]
    with (out / "energy_terms.s0.csv").open() as f:
        events = list(csv.DictReader(f))
    assert len(read(restart)["h2o"]) == args.waters * 3
    moves = {name: [v[k] for k in ("attempts", "constructed", "accepted")] for name, v in stats["moves"].items()}
    counters = [dict(token.split("=", 1) for token in s.split()[1:]) for s in log.splitlines()
                if s.startswith("MBX_GPU_ELEC_STATS ")]
    record = dict(device=label, elapsed_s=elapsed, moves=moves, cycles=stats["cycles"], counters=counters,
                  accepted=len(events), rates=stats["rates"], path=stats["gpu_and_cache"],
                  exact=stats["evaluations"]["uncached_exact_scalar"],
                  sha256=hashlib.sha256(restart.read_bytes()).hexdigest(),
                  raw=data["mbxRawEnergyTerms [kcal/mol]"])
    write(case / "record.json", record)
    print(label, moves, record["exact"], counters, record["rates"], flush=True)
    assert stats["cycles"] == args.cycles and record["exact"] > 0
    assert sum(v[0] for v in moves.values()) == (args.steps or args.waters) * args.cycles
    assert sum(v[2] for v in moves.values()) == len(events)
    if gpu:
        assert counters and sum(int(c["water_exact"]) for c in counters) >= record["exact"]
        assert not any(int(c["fallback"]) + int(c["framework_water_exact"]) for c in counters)
    return record, events


def compare(reference, trial):
    cpu, old = reference
    gpu, new = trial
    assert cpu["moves"] == gpu["moves"] and cpu["sha256"] == gpu["sha256"]
    assert old and [(x["N"], x["type"], x["component"]) for x in old] == [
        (x["N"], x["type"], x["component"]) for x in new]
    differences = {}
    assert ("E1b" in old[0]) == ("E1b" in new[0])
    terms = ["E_diff", "E2b", "E3b", "Eelec_perm", "Eelec_ind", "Edisp", "total"]
    if "E1b" in old[0]:
        terms.append("E1b")
    for key in terms:
        errors = [abs(float(x[key])-float(y[key])) * KCAL for x, y in zip(old, new)]
        assert all(map(math.isfinite, errors))
        differences[key] = max(errors)
    print("maximum errors in kcal/mol of box", differences, flush=True)
    return dict(cpu=cpu, gpu=gpu, max_abs_kcal_mol=differences)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--waters", type=int, choices=(511, 512, 513, 1024, 2048), default=513)
    parser.add_argument("--cycles", type=int, default=2)
    parser.add_argument("--steps", type=int, default=8)
    parser.add_argument("--seed", type=int, default=2026120709)
    parser.add_argument("--flexible", action="store_true")
    parser.add_argument("--gpu-only", action="store_true")
    args = parser.parse_args()
    if args.steps < 0 or args.cycles < 1:
        parser.error("--steps must be nonnegative and --cycles must be positive")
    args.binary = args.binary.resolve(strict=True)
    args.directory = args.directory.resolve()
    args.directory.mkdir(parents=True)
    test = run(args, True)
    if not args.gpu_only:
        result = compare(run(args, False), test)
        write(args.directory / "comparison.json", result)
        assert max(result["max_abs_kcal_mol"].values()) < 1.e-7
