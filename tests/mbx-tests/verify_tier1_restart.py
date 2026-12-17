"""Exercise inherited and explicitly changed Tier 1 options on a binary continuation."""
import argparse
import os
from pathlib import Path
import shutil
import tempfile
from unittest.mock import patch

from verify_block_waste_recycling import read, write
from verify_bulk_mixture import prepare, run


def exercise(binary, root, species, changes, expected, checkpoint=None, error=None):
    case = root / ("start" if checkpoint is None else "resume-" + str(len(list(root.iterdir()))))
    deck = prepare(case, [species], species == "co2", 0.0, True, 0, species == "co2")
    deck.update(NumberOfProductionCycles=5, WriteBinaryRestartEvery=3, WriteRestartEvery=5)
    deck["Systems"][0].update(changes)
    if checkpoint:
        shutil.copyfile(checkpoint, case / "input.bin")
        deck.update(RestartFromBinaryFile=True, BinaryRestartFileName="input.bin")
    write(case / "simulation.json", deck)
    settings = read(case / "mbx.json")
    settings["MBX"].update(realspace_cutoff=9.0, spline_order_elec=6, alpha_ewald_elec=0.4, grid_density_elec=1.67)
    write(case / "mbx.json", settings)
    with patch.dict(os.environ, {"MBX_GPU_ELECTROSTATICS": "1"}):
        result = run(binary, case, expect_error=error is not None)
    if error:
        assert error in result, (case, result)
        return
    output, coords = result
    for key, value in expected.items():
        assert output["MBXMCExecution"][key] == value, (case, key, output["MBXMCExecution"])
    return coords, case / "restart_data.bin"


def check(binary, root):
    trial = "MBXGPUCBMCTrialEnergies"
    buffered = "MBXGPUCBMCBufferedTransfers"
    trimer = "MBXGPUWaterTrimers"
    ledger = "MBXWaterTrimerCache"
    graph = "MBXGPUInductionGraph"
    poll = "MBXGPUInductionPollInterval"
    for species, options in (("co2", {trial: True, buffered: True}),
                             ("h2o", {trimer: True, ledger: True, "MBXGPUInductionMolecularPCG": True,
                                      graph: True, poll: 2})):
        directory = root / species
        directory.mkdir()
        coords, checkpoint = exercise(binary, directory, species, {"MBXUseGPUPME": True, **options}, options)
        inherited, _ = exercise(binary, directory, species, {}, options, checkpoint)
        assert coords == inherited, species
        if species == "co2":
            exercise(binary, directory, species, {buffered: True}, options, checkpoint)
            exercise(binary, directory, species, {buffered: False}, {trial: True, buffered: False}, checkpoint)
            exercise(binary, directory, species, {trial: False}, {trial: False, buffered: False}, checkpoint)
            exercise(binary, directory, species, {trial: False, buffered: True}, {}, checkpoint,
                     "requires MBXGPUCBMCTrialEnergies")
        else:
            exercise(binary, directory, species, {trimer: True}, options, checkpoint)
            exercise(binary, directory, species, {trimer: False, graph: False, poll: 0},
                     {trimer: False, ledger: True, graph: False, poll: 0}, checkpoint)
            exercise(binary, directory, species, {ledger: False}, {}, checkpoint,
                     "GPU water trimers require MBXWaterTrimerCache on restart.")


    trial_options = {key: True for key in ("MBXGPUFrameworkPairDifference", "MBXGPUCBMCReusePacking",
                                            "MBXGPUCBMCTrialGeometry")}
    directory = root / "framework-trial-device"
    directory.mkdir()
    _, checkpoint = exercise(binary, directory, "co2", {"MBXUseGPUPME": True, **trial_options}, trial_options)
    exercise(binary, directory, "co2", {}, trial_options, checkpoint)
    exercise(binary, directory, "co2", {"MBXUseGPUPME": False}, dict.fromkeys(trial_options, False), checkpoint)
    cpu_directory = root / "cpu-checkpoint"
    cpu_directory.mkdir()
    _, cpu_checkpoint = exercise(binary, cpu_directory, "co2", {"MBXUseGPUPME": False}, {})
    exercise(binary, directory, "co2", {"MBXGPUFrameworkPairDifference": True}, {}, cpu_checkpoint,
             "requires MBXUseGPUPME")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        check(args.binary.resolve(strict=True), Path(directory))
