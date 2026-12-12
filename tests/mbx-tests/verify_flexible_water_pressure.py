"""Compare native molecular virial to scalar GPU probes on deformed MB-pol water dimers."""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from verify_flexible_water import EXAMPLE, read, water, write


def run_case(binary, folder, cell, coords, gpu, *, mc=False, checkpoint=None, mbx_overrides=None):
    folder.mkdir()
    for name in ("h2o.json", "force_field.json", "mbx.json"):
        shutil.copyfile(EXAMPLE / name, folder / name)
    if mbx_overrides:
        settings = read(folder / "mbx.json")
        settings["MBX"].update(mbx_overrides)
        write(folder / "mbx.json", settings)
    deck = read(EXAMPLE / "simulation.json")
    deck["SimulationType"] = "MonteCarlo" if mc else "EnergyEvaluation"
    deck["Systems"][0].update(BoxLengths=cell, MBXGPUFlexibleWaterPressureVirial=gpu)
    # Ordinary energy calls use CPU; the pressure option alone selects CUDA.
    assert not deck["Systems"][0]["MBXUseGPUPME"]
    if mc:
        deck.update(NumberOfEquilibrationCycles=0, NumberOfProductionCycles=5, NumberOfBlocks=3,
                    WriteBinaryRestartEvery=3, PrintEvery=1, WriteRestartEvery=5)
        if checkpoint:
            shutil.copyfile(checkpoint, folder / "input.bin")
            deck.update(RestartFromBinaryFile=True, BinaryRestartFileName="input.bin")
            del deck["Systems"][0]["MBXGPUFlexibleWaterPressureVirial"]  # inherit the sampled observable
    write(folder / "simulation.json", deck)
    write(folder / "start.json", {"h2o": coords})
    env = dict(os.environ, RASPA_DIR=str(folder), OMP_NUM_THREADS="1", RASPA_MBX_TRACE_FLEX_VIRIAL="1",
               RASPA_MBX_STEPS_PER_CYCLE="1", MBX_GPU_ELECTROSTATICS=str(int(gpu)))
    with (folder / "run.log").open("w") as log:
        subprocess.run([str(binary)], env=env, cwd=folder, stdout=log, stderr=subprocess.STDOUT, check=True)
    if mc:
        (output,) = (folder / "output").glob("output_*.json")
        return read(output)
    return read(folder / "output/energy_evaluation.json")["systems"][0]


def check_restart(binary, root, box, coords, gpu):
    stem = "scalar" if gpu else "tensor"
    start = root / (stem + "-continuous")
    resumed = root / (stem + "-resumed")
    initial = run_case(binary, start, box, coords, gpu, mc=True)
    replay = run_case(binary, resumed, box, coords, gpu, mc=True, checkpoint=start / "restart_data.bin")
    initial_restart, = (start / "output").glob("restart*.json")
    resumed_restart, = (resumed / "output").glob("restart*.json")
    assert read(initial_restart) == read(resumed_restart), stem
    assert initial["output"]["MCMoveStatistics"] == replay["output"]["MCMoveStatistics"], stem
    expected = initial["properties"]["averagePressure"]
    actual = replay["properties"]["averagePressure"]
    # The sums restored from the checkpoint are exact. Re-evaluating the last two
    # finite differences can move the last few bits of the mean/CI (Pa).
    def same_pressure(a, b):
        if isinstance(a, dict):
            return a.keys() == b.keys() and all(same_pressure(a[k], b[k]) for k in a)
        if isinstance(a, list):
            return len(a) == len(b) and all(same_pressure(x, y) for x, y in zip(a, b))
        return math.isclose(a, b, rel_tol=0.0, abs_tol=1.e-4)

    assert same_pressure(expected, actual), (expected, actual)
    assert ("averagePressureTensor" in actual) == (not gpu), actual
    if gpu:
        assert math.isfinite(actual["isotropicPressure [Pa]"]["mean"]), actual
        assert "central dU/dlnV" in replay["output"]["pressureEstimator"]
    return actual


def exercise(binary, root):
    # At Lx = 25.6 angstrom, a 2.5/angstrom grid crosses the 63-to-64 boundary.
    # An off-centre, bent/stretched dimer also tests that only molecular centers are scaled.
    configs = [([24.92] * 3, 0.981, 111.0), ([25.6, 26.1, 25.2], 1.011, 100.0)]
    rows = []
    for i, (box, r, angle) in enumerate(configs):
        coords = water([6.8, 7.9, 6.2], r, angle) + water([9.7, 8.15, 6.4], 0.96, 104.5)
        cpu = run_case(binary, root / f"cpu-{i}", box, coords, False)
        gpu = run_case(binary, root / f"gpu-{i}", box, coords, True)
        ref = cpu["flexibleWaterExcessPressure [bar]"]
        full = gpu["flexibleWaterExcessPressure [bar]"]
        half = gpu["flexibleWaterExcessPressure halfStep [bar]"]
        assert not gpu["MBXGPUFlexibleWaterElectrostatics"]
        assert "central dU/dlnV" in gpu["pressureEstimator"]
        assert all(math.isfinite(p) for p in (ref, full, half))
        assert abs(full-ref) < 5.e-4 and abs(half-ref) < 5.e-4, (ref,full,half)
        assert abs(full-half) < 1.e-4, (full,half)
        rows.append(dict(cell_angstrom=box,native_bar=ref,gpu_bar=full,gpu_half_step_bar=half))
    restart = {backend: check_restart(binary, root, box, coords, backend == "gpu")
               for backend in ("gpu", "cpu")}
    write(root / "pressure-restart-verification.json", restart)
    write(root/"pressure-verification.json",rows)
    print(json.dumps(rows,indent=2))


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary",type=Path)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    if args.output:
        args.output.mkdir(parents=True,exist_ok=False)
        exercise(args.binary.resolve(),args.output.resolve())
    else:
        with tempfile.TemporaryDirectory() as tmp:
            exercise(args.binary.resolve(),Path(tmp))