"""Native inverse-proposal support checks with two rigid CO2 molecules in Mg-MOF-74."""
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


FIXTURE = Path(__file__).resolve().parents[2] / "examples/raspa3_mbx/6_gcmc_co2_mg_mof74"


def run_case(binary, directory, mode, gap, block, inner_cutoff, mbx=True):
    directory.mkdir()
    for name in ("force_field.json", "mbx.json", "co2.json", "Mg_MOF74_pacman.cif"):
        shutil.copyfile(FIXTURE / name, directory / name)
    ff_path = directory / "force_field.json"
    force_field = json.loads(ff_path.read_text())
    force_field.update(UseDualCutOff=True, DualCutOff=inner_cutoff)
    ff_path.write_text(json.dumps(force_field))

    # The two facing oxygens are the closest intermolecular pair. The classical O-O
    # threshold of the supplied force field is at 1.532286 A. The first beads are the carbons.
    positions = []
    for direction in (-1, 1):
        center = 17.0 + direction * (gap / 2 + 1.15)
        positions.extend([[0.0, 0.0, center + offset] for offset in (0.0, 1.15, -1.15)])
    (directory / "start.json").write_text(json.dumps({"co2": positions}))
    deck = json.loads((FIXTURE / "simulation.json").read_text())
    deck.update(NumberOfInitializationCycles=0, NumberOfEquilibrationCycles=0, NumberOfProductionCycles=1,
                RandomSeed=2, PrintEvery=1, WriteRestartEvery=1)
    # Suppress fresh insertions so that a continued unsupported pair proves self-transitions.
    deck["Systems"][0].update(RestartFileName="start.json", ExternalPressure=1e-30, UseMBX=mbx,
                              OutputPDBMovie=False, ComputeDensityGrid=False, PrintEnergyTerms=False)
    if mbx:
        deck["Systems"][0]["MBXCBMCBlockLength"] = block
    else:
        deck["Systems"][0].pop("MBXSettingsFile")
    deck["Components"][0].update(TranslationProbability=0.0, RotationProbability=0.0,
                                 ReinsertionProbability=float(mode == "reinsert"), SwapProbability=float(mode == "swap"))
    (directory / "simulation.json").write_text(json.dumps(deck))
    env = {key: value for key, value in os.environ.items() if not key.startswith("RASPA_MBX_")}
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", RASPA_MBX_STEPS_PER_CYCLE="20",
               RASPA_MBX_TRACE_BLOCKS="1")
    result = subprocess.run([binary], cwd=directory, env=env, capture_output=True, text=True)
    if not mbx:
        assert result.returncode and "existing configuration" in result.stderr, result.stderr
        return
    assert result.returncode == 0, result.stderr
    output, = (directory / "output").glob("output*.json")
    stats = json.loads(output.read_text(encoding="utf-8"))["output"]["MCMoveStatistics"]["system"]["co2"]
    restart, = (directory / "output").glob("restart*.json")
    final = json.loads(restart.read_text()).get("co2", [])
    if gap > 2.0:
        assert stats["Swap (CBMC)"]["accepted"][1] > 0, stats["Swap (CBMC)"]
        return
    if mode == "reinsert":
        move = stats["Reinsertion (CBMC)"]
        assert move["constructed"] > 0 and move["accepted"] == 0, move
    else:
        move = stats["Swap (CBMC)"]
        assert move["total"][1] > 0 and move["constructed"][1] == 0 and move["accepted"][1] == 0, move
    assert len(final) == len(positions) and all(math.dist(a, b) < 5e-6 for a, b in zip(positions, final)), final
    if block:
        records = [line.split(",") for line in result.stdout.splitlines() if line.startswith("MBX_BLOCK,")]
        assert len(records) == 20 // block and all(r[13] == r[14] == r[15] for r in records), records


def main():
    binary = Path(sys.argv[1]).resolve(strict=True)
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        # Classical retrace still diagnoses an incompatible old state. In the MBX target,
        # direct moves and block substeps both reject only the unsupported inverse proposal.
        run_case(binary, root / "classical", "swap", 1.50, 0, 6.0, mbx=False)
        run_case(binary, root / "deletion", "swap", 1.50, 0, 6.0)
        run_case(binary, root / "reinsertion", "reinsert", 1.50, 5, 6.0)
        # At 1 A the overlap is visible only during the full-cutoff correction.
        run_case(binary, root / "full-cutoff", "swap", 1.50, 5, 1.0)
        run_case(binary, root / "supported", "swap", 3.50, 5, 6.0)


if __name__ == "__main__":
    main()
