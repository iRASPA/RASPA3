"""Compare an isolated, flexible MB-pol trimer against a native MBX L-BFGS-B minimum."""
import argparse
import itertools
import json
import math
import os
from pathlib import Path
import random
import shutil
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--gpu-trimer", action="store_true",
                        help="require GPU evaluation of the isolated water three-body energy and gradient")
    args = parser.parse_args()
    executable = args.executable.resolve()
    fixture = Path(__file__).with_name("water_trimer_minimization")
    reference = json.loads((fixture / "reference.json").read_text())
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        for path in fixture.glob("*.json"):
            if path.name != "reference.json":
                shutil.copy2(path, work)
        if args.gpu_trimer:
            card = work / "simulation.json"
            config = json.loads(card.read_text())
            config["Systems"][0]["MBXMinimizationGPUWaterTrimer"] = True
            card.write_text(json.dumps(config))
        subprocess.run([str(executable)], cwd=work, check=True, env={**os.environ, "OMP_NUM_THREADS": "1"})
        result = json.loads((work / "output/minimization.s0.json").read_text())
        if not args.gpu_trimer:
            # The 24 Å placeholder would violate the periodic cut-off for this isolated cluster.
            # Reading the archive must restore its boundary before checking minimum images.
            resumed = work / "resumed"
            resumed.mkdir()
            for path in work.glob("*.json"):
                shutil.copy2(path, resumed)
            shutil.copy2(work / "restart_data.bin", resumed / "input.bin")
            card = resumed / "simulation.json"
            config = json.loads(card.read_text())
            del config["Systems"][0]["MBXMinimizationBoundary"]
            config.update(RestartFromBinaryFile=True, BinaryRestartFileName="input.bin")
            card.write_text(json.dumps(config))
            subprocess.run([str(executable)], cwd=resumed, check=True, env={**os.environ, "OMP_NUM_THREADS": "1"})
            replay = json.loads((resumed / "output/minimization.s0.json").read_text())
            if replay["mbx"]["boundary"] != "Cluster" or replay["atomPositions"] != result["atomPositions"]:
                raise AssertionError("The binary continuation did not retain the isolated minimum")
            if not math.isclose(replay["mbx"]["energyKcalPerMol"], result["mbx"]["energyKcalPerMol"],
                                rel_tol=0, abs_tol=1e-9):
                raise AssertionError("The binary continuation changed the energy of the isolated minimum")
            # From these starts the last steps change the energy by less than MBX resolves, while the gradient is
            # still above the tolerance: the line search has to go by the gradient there.
            for seed in (1, 5, 7):
                shifted = work / f"shifted{seed}"
                shifted.mkdir()
                for path in work.glob("*.json"):
                    shutil.copy2(path, shifted)
                start = json.loads((fixture / "start.json").read_text())
                generator = random.Random(seed)
                start["h2o"] = [[x + generator.uniform(-0.04, 0.04) for x in site] for site in start["h2o"]]
                (shifted / "start.json").write_text(json.dumps(start))
                subprocess.run([str(executable)], cwd=shifted, check=True, env={**os.environ, "OMP_NUM_THREADS": "1"})
                other = json.loads((shifted / "output/minimization.s0.json").read_text())
                if not other["converged"] or not math.isclose(other["mbx"]["energyKcalPerMol"],
                                                              reference["final_energy"], rel_tol=0, abs_tol=1e-7):
                    raise AssertionError(f"Shifted start {seed} did not reach the isolated minimum")
                # (80 steps and more when the steps followed the free rotations of the cluster)
                if other["iterations"] > 40:
                    raise AssertionError(f"Shifted start {seed} took {other['iterations']} steps")
    mbx = result["mbx"]
    calls = mbx["gpuWaterTrimerEnergyGradientCalls"]
    if args.gpu_trimer:
        if mbx["threeBodyBackend"] != "CUDA" or calls <= 0:
            raise AssertionError("The requested GPU water trimer produced no energy/gradient evaluations")
    elif mbx["threeBodyBackend"] != "CPU" or calls != 0:
        raise AssertionError("The native minimizer unexpectedly evaluated the water trimer on CUDA")
    if not result["converged"] or result["negativeModes"] != 0 or mbx["boundary"] != "Cluster":
        raise AssertionError("Expected a stable minimum of the isolated trimer")
    if not math.isclose(mbx["initialEnergyKcalPerMol"], reference["initial_energy"], rel_tol=0, abs_tol=1e-8):
        raise AssertionError("Initial geometry or Hamiltonian differs")
    if not math.isclose(mbx["energyKcalPerMol"], reference["final_energy"], rel_tol=0, abs_tol=1e-7):
        raise AssertionError("Final energy differs from native MBX")
    xyz, expected = result["atomPositions"], reference["coordinates"]
    if len(xyz) != 9 or len(expected) != 9:
        raise AssertionError("Expected nine real atoms")
    for i, j in itertools.combinations(range(9), 2):
        if not math.isclose(math.dist(xyz[i], xyz[j]), math.dist(expected[i], expected[j]), rel_tol=0, abs_tol=3e-4):
            raise AssertionError(f"Endpoint distance differs for atoms {i} and {j}")
    gradients = mbx["gradientsKcalPerMolAngstrom"]
    if len(gradients)!=9 or not all(len(g)==3 and all(math.isfinite(v) and abs(v) < 5e-5 for v in g) for g in gradients):
        raise AssertionError("Final Cartesian gradient exceeds the native reference tolerance")


if __name__ == "__main__":
    main()
