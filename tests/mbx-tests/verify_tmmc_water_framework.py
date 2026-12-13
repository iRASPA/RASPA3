"""Single-box TMMC regression. Synthetic Mg/water pairs are for numerical tests only."""

import argparse
import csv
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from verify_bulk_mixture import CO2, prepare, read, write


def run(binary, root, mode, empty=False):
    case = root / (mode + ("-empty" if empty else ""))
    deck = prepare(case, ["h2o"], True, 0.0, True, 0, True)
    deck.update(SimulationType="MonteCarloTransitionMatrix", RandomSeed=2026120709,
                NumberOfProductionCycles=5, WriteRestartEvery=1)
    deck.pop("WriteBinaryRestartEvery", None)
    system, = deck["Systems"]
    for key in ("TrackMBXInductionFraction", "MBXCBMCBlockLength", "MBXBlockWasteRecycling", "VolumeMoveProbability"):
        system.pop(key, None)
    system.update(Name="Mg_MOF74_pacman", NumberOfUnitCells=[2, 2, 5], ExternalPressure=1000.0,
                  MacroStateMinimumNumberOfMolecules=0, MacroStateMaximumNumberOfMolecules=20,
                  MacroStateUseBias=False, PrintEnergyTerms=True, MBXDelayedAcceptance=True)
    deck["Components"][0].update(ReinsertionProbability=1., SwapProbability=2.)
    if mode == "cpu":
        system.update(MBXUseGPUPME=False)
    elif mode == "missing":
        system.update(MBXUseGPUPME=True, MBXGPUCBMCTrialEnergies=True)
    else:
        system.update(MBXAcceleration="Auto", MBXDevice="CUDA", MBXElectrostatics="PME")
    if mode == "pcg":
        system["MBXPolarizationSolver"] = "MolecularPCG"
    shutil.copyfile(CO2 / "Mg_MOF74_pacman.cif", case / "Mg_MOF74_pacman.cif")
    ff = read(case / "force_field.json")
    ff["BinaryInteractions"].append(dict(names=["Mg", "Ow"], type="lennard-jones", parameters=[100., 3.0]))
    if mode != "missing":
        ff["BinaryInteractions"].append(dict(names=["Mg", "Hw"], type="none", parameters=[]))
    write(case / "force_field.json", ff)
    mb = read(case / "mbx.json")
    mb["MBX"].update(dipole_tolerance=1.e-26, grid_density_elec=1.6, grid_density_disp=1.6)
    write(case / "mbx.json", mb)
    atoms = read(case / "h2o.json")["pseudoAtoms"]
    centers = [(12.9364, 22.4066, 10.), (12.9364, 22.4066, 13.3), (15.79, 22.4066, 11.65)]
    if empty:
        del system["RestartFileName"]
    else:
        xyz = [[c[k] + atom[k] - atoms[0][1][k] for k in range(3)] for c in centers for _, atom in atoms]
        write(case / "start.json", {"h2o": xyz})
    write(case / "simulation.json", deck)
    env = {k: v for k, v in os.environ.items() if not k.startswith(("RASPA_MBX_", "MBX_GPU_"))}
    env.update(RASPA_DIR=str(case), OMP_NUM_THREADS="1", RASPA_MBX_CACHE_STATS="1",
               MBX_GPU_ELECTROSTATICS="1", MBX_GPU_FRAMEWORK_FIELD="0" if mode == "host" else "1",
               RASPA_MBX_VERIFY_GPU_CBMC="1", MBX_VERIFY_GPU_WATER_TRIMERS="1",
               MBX_VERIFY_GPU_DIMER_UPDATES="1", MBX_VERIFY_GPU_DIMER_LIST="1")
    result = subprocess.run([binary], cwd=case, env=env, capture_output=True, text=True)
    log = result.stderr + result.stdout
    (case / "run.log").write_text(log)
    if mode == "missing":
        assert result.returncode and "Missing CBMC pair" in log, log[-1000:]
        return
    assert not result.returncode, (case, log[-1800:])
    report, = (case / "output").glob("output*.json")
    execution = read(report)["output"]["MBXMCExecution"]
    if mode != "cpu":
        stats = execution["TMMCRunTotals"]
        assert stats["gpu_pme_calls"] > 0 and stats["gpu_framework_fallbacks"] == 0, stats
        assert (stats["gpu_framework_calls"] > 0) == (mode != "host"), stats
        assert execution["MBXGPUWaterTrimers"] and execution["MBXGPUInductionMolecularPCG"] == (mode == "pcg")
        assert stats["pair_gpu_updates"] > 0 and stats["pair_fallbacks"] == 0, stats
        assert stats["water_trimer_updates"] > 0, stats
        for prefix, count in (("MBX_GPU_ELEC_STATS ", "framework_water_exact"),
                              ("RASPA_GPU_CBMC_TRIALS ", "verified")):
            line, = [x for x in log.splitlines() if x.startswith(prefix)]
            data = dict(x.split("=") for x in line.split()[1:])
            assert int(data[count]) > 0 and int(data.get("fallback", data.get("fallbacks"))) == 0, data
    with (case / "output/energy_terms.s0.csv").open() as stream:
        moves = list(csv.DictReader(stream))
    matrix = (case / "tmmc/tmmc_statistics.txt").read_text().splitlines()
    assert "# performed: 100 steps" in matrix
    bins = [line.split() for line in matrix if line and line[0].isdigit()]
    restart, = (case / "output").glob("restart*.json")
    return moves, bins, read(restart)["h2o"]


def compare(reference, test):
    ref, matrix, coordinates = reference
    other, bins, actual = test
    assert ref and len(ref) == len(other)
    assert len({r["N"] for r in ref}) > 1
    assert matrix and len(matrix) == len(bins)
    assert len(coordinates) == 3 * int(ref[-1]["N"])
    assert coordinates == actual
    assert {"insertion_cbmc", "deletion_cbmc"} <= {r["type"] for r in ref}
    delta = {}
    # RASPA internal energy (amu A^2 ps^-2) to kcal/mol.
    kcal = 1.6605402e-23 * 6.0221419947e23 / 4184.
    for old, new in zip(ref, other):
        for key in ("N", "type", "component"):
            assert old[key] == new[key], (key, old, new)
        for key in ("total", "E2b", "E3b", "Eelec_perm", "Eelec_ind", "E_diff", "Pacc"):
            # E fields are internal energy units. Pacc is dimensionless.
            diff = abs(float(old[key]) - float(new[key]))
            if key != "Pacc":
                diff *= kcal
            assert math.isfinite(diff)
            delta[key] = max(delta.get(key, 0.), diff)
            assert diff <= (1.e-8 if key == "Pacc" else 1.e-10), (key, old, new)
    delta["matrix"] = 0.0
    for left, right in zip(matrix, bins):
        assert left[0] == right[0] and left[8] == right[8]
        for a, b in zip(left[1:4], right[1:4]):
            delta["matrix"] = max(delta["matrix"], abs(float(a) - float(b)))
            assert math.isclose(float(a), float(b), rel_tol=0, abs_tol=1.e-8), (left, right)
    print(len(ref), "accepted moves. Max differences (kcal/mol for energy)", json.dumps(delta), flush=True)


def check(binary, root):
    run(binary, root, "missing", True)
    for empty in (False, True):
        cpu = run(binary, root, "cpu", empty)
        compare(cpu, run(binary, root, "auto", empty))
        if not empty:
            compare(cpu, run(binary, root, "host"))
            compare(cpu, run(binary, root, "pcg"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--keep", type=Path, help="New directory for the validation inputs and outputs")
    args = parser.parse_args()
    if args.keep:
        args.keep.mkdir()
        check(args.binary.resolve(), args.keep.resolve())
    else:
        with tempfile.TemporaryDirectory() as tmp:
            check(args.binary.resolve(), Path(tmp).resolve())
