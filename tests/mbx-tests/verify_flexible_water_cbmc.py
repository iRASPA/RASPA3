"""Test flexible water H regrowth with unbiased trial scores and independent CPU MBX."""
import argparse
import csv
import ctypes
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from verify_flexible_water import EXAMPLE, KELVIN_TO_KCAL, geometry, native_mbx, read, water, write

UNIT = 1.6605402e-27 * (1e-10 / 1e-12)**2 * 6.0221419947e23 / 4184.0


def log_density(xyz, moved):
    r1, r2, angle = geometry(xyz)
    r = r1 if moved == 1 else r2
    dc = (math.cos(math.radians(angle)) - math.cos(math.radians(104.52))) / 0.085
    return -0.5 * (((r - 0.958) / 0.035)**2 + dc**2) - 2 * math.log(r)


def replay(binary, library, folder, k, delayed, deformation=False, bead=False):
    folder.mkdir()
    deck = read(EXAMPLE / "simulation.json")
    deck.update(NumberOfEquilibrationCycles=0, NumberOfProductionCycles=36, WriteRestartEvery=36)
    system = deck["Systems"][0]
    system.update(PrintEnergyTerms=True, MBXWriteProductionFrames=True, MBXDelayedAcceptance=delayed,
                  MBXReuseStateEnergy=True, MBXLocalMonomerEnergy=True)
    system.update(MBXWaterOneBodyDA=deformation, MBXWaterCBMCSharedNeighbors=deformation)
    # One isolated water in a periodic box. Zero classical charges, no other molecule
    # and zero harmonic force constants make every valid growth weight exactly one.
    deck["Components"][0].update(TranslationProbability=0, RotationProbability=0,
                                 BeadDisplacementProbability=1 if bead else 1e-8, PartialReinsertionProbability=0 if bead else 1,
                                 NumberOfTrialMolecules=k)
    for f in ("force_field.json", "h2o.json", "mbx.json"):
        shutil.copyfile(EXAMPLE / f, folder / f)
    xyz = water([8, 8, 8], 0.958, 104.52)
    write(folder / "start.json", {"h2o": xyz})
    write(folder / "simulation.json", deck)
    env = dict(os.environ, RASPA_DIR=str(folder), OMP_NUM_THREADS="1",
               RASPA_MBX_STEPS_PER_CYCLE="1", MBX_GPU_ELECTROSTATICS="0")
    cmd = subprocess.run([str(binary)], cwd=folder, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if cmd.returncode:
        raise RuntimeError(cmd.stdout[-1500:])
    frames = sorted((folder / "production_frames").glob("*.json"), key=lambda p: read(p)["production_cycle"])
    with (folder / "output/energy_terms.s0.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(frames) != 36 or not rows:
        raise AssertionError((len(frames), len(rows)))
    errors = []
    directions = set()
    old_one = native_mbx(library, xyz, system["BoxLengths"], folder / "mbx.json")[1] if deformation else 0.0
    for path in frames:
        new = read(path)["h2o"]
        changed = [i for i in range(3) if math.dist(xyz[i], new[i]) > 1e-10]
        if not changed:
            continue
        if len(changed) != 1 or (not bead and changed not in ([1], [2])):
            raise AssertionError(changed)
        i, = changed
        directions.add(i)
        row = rows[len(errors)]
        if row["type"] != ("bead displacement" if bead else "partial reinsertion CBMC"):
            raise AssertionError(row)
        de = float(row["E_diff"]) * UNIT
        density = 0.0 if bead else log_density(xyz, i) - log_density(new, i)
        target = -de / (system["ExternalTemperature"] * KELVIN_TO_KCAL)
        aux = 0.0
        if deformation:
            new_one = native_mbx(library, new, system["BoxLengths"], folder / "mbx.json")[1]
            if abs(new_one - float(row["E1b"]) * UNIT) > 2e-8:
                raise AssertionError("Wrong deformation energy")
            aux = -(new_one - old_one) / (system["ExternalTemperature"] * KELVIN_TO_KCAL)
            old_one = new_one
        log_p = min(0.0, density + aux) + min(0.0, target - aux) if delayed else min(0.0, density + target)
        if not math.isclose(math.exp(log_p), float(row["Pacc"]), abs_tol=2e-8):
            raise AssertionError((math.exp(log_p), row["Pacc"]))
        if library and not errors:
            start, end = [native_mbx(library, coords, system["BoxLengths"], folder / "mbx.json")[0]
                          for coords in (xyz, new)]
            print("native and recorded dU, kcal/mol", end-start, de, "difference", abs(end-start-de))
            if abs(end-start-de) > 2e-8:
                raise AssertionError("Energy change disagrees with independent MBX")
        errors.append(abs(float(row["Pacc"]) - math.exp(log_p)))
        xyz = new
    if len(errors) != len(rows) or (not bead and directions != {1, 2}):
        raise AssertionError((len(errors), len(rows), directions))
    print(folder.name, len(errors), "accepted, max probability error", max(errors))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--library", type=Path)
    args = parser.parse_args()
    os.environ["MBX_GPU_ELECTROSTATICS"] = "0"
    lib = ctypes.CDLL(str(args.library.resolve())) if args.library else None
    with tempfile.TemporaryDirectory(prefix="mbx-h-cbmc-") as tmp:
        for trials in (1, 4):
            for da in (False, True):
                replay(args.binary.resolve(), lib, Path(tmp)/f"k{trials}-da{int(da)}", trials, da)
        if lib:
            replay(args.binary.resolve(), lib, Path(tmp)/"cbmc-1b", 4, True, deformation=True)
            replay(args.binary.resolve(), lib, Path(tmp)/"bead-1b", 1, True, deformation=True, bead=True)
