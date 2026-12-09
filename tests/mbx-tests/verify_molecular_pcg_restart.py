"""Verify full-GPU dipole solver provenance across pending and boundary MC checkpoints.

Pass an actual pre-PCG executable with --legacy to additionally exercise the v3 reader.
"""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from verify_block_waste_recycling import read, write
from verify_bulk_mixture import prepare


def run(binary, case, solver, gpu, block, checkpoint=None, expect=None, legacy=False, spline_order=6, induction_options=None, expected_modes=None):
    deck = prepare(case, ["h2o"], False, 0.0, False, block, False)
    # Three cycles of eight moves leave a pending block of length five. The final
    # (fifth) cycle ends on a block boundary, so the saved file is from cycle 3.
    deck.update(NumberOfProductionCycles=5, WriteRestartEvery=5, WriteBinaryRestartEvery=3)
    system = deck["Systems"][0]
    if solver is not None:
        system["MBXGPUInductionMolecularPCG"] = solver
    if gpu is not None:
        system["MBXUseGPUPME"] = gpu
    system.update(induction_options or {})
    if checkpoint:
        shutil.copyfile(checkpoint, case / "input.bin")
        deck.update(RestartFromBinaryFile=True, BinaryRestartFileName="input.bin")
    write(case / "simulation.json", deck)
    settings = read(case / "mbx.json")
    settings["MBX"].update(realspace_cutoff=9.0, alpha_ewald_elec=.4, grid_density_elec=1.67, spline_order_elec=spline_order)
    write(case / "mbx.json", settings)
    env = {**os.environ, "OMP_NUM_THREADS": "1", "MBX_GPU_ELECTROSTATICS": "1",
           "RASPA_MBX_STEPS_PER_CYCLE": "8", "RASPA_MBX_TRACE_BLOCKS": "1", "RASPA_MBX_CACHE_STATS": "1"}
    result = subprocess.run([str(binary)], env=env, cwd=case, text=True, capture_output=True, timeout=150)
    (case / "stderr.log").write_text(result.stderr)
    (case / "stdout.log").write_text(result.stdout)
    if expect:
        assert result.returncode and expect in result.stderr + result.stdout, (case, result.stderr)
        return
    assert result.returncode == 0, (case, result.stderr, result.stdout[-800:])
    output = read(next((case / "output").glob("output*.json")))["output"]
    coords = read(next((case / "output").glob("restart*.json")))["h2o"]
    if legacy:
        return coords, False
    for key, value in (expected_modes or {}).items():
        assert output["MBXMCExecution"][key] == value, (case, key)
    mode = output["MBXMCExecution"]["MBXGPUInductionMolecularPCG"]
    assert ("MBX_GPU_MOLECULAR_PCG calls=" in result.stderr) == mode, case
    return coords, mode


def check(binary, root, legacy, experimental):
    for pcg in [False, True]:
        tag = "pcg" if pcg else "cg"
        initial = root / tag
        coords, mode = run(binary, initial, pcg, True, 5)
        assert mode == pcg
        checkpoint = initial / "restart_data.bin"
        for label, solver, device in [("omitted", None, None if pcg else True), ("explicit", pcg, None if pcg else True)]:
            resumed, mode = run(binary, root / (tag + "-"+label), solver, device, 5, checkpoint)
            assert mode == pcg and coords == resumed, (tag, label)
        run(binary, root / (tag + "-change"), not pcg, True, 5, checkpoint, "differs from the binary restart")
        if pcg:
            run(binary, root / (tag + "-cpu"), None, False, 5, checkpoint, "requires MBXUseGPUPME")
    run(binary, root / "unsupported-mesh", True, True, 0,
        expect="could not solve the requested configuration on CUDA", spline_order=8)
    # Running energies and gathered averages also require a compatible solver between blocks.
    boundary = root / "boundary"
    run(binary, boundary, False, True, 0)
    run(binary, root / "boundary-change", True, True, 0, boundary / "restart_data.bin", "differs from the binary restart")
    if legacy is not None:
        initial = root / "legacy"
        coords, _ = run(legacy, initial, None, True, 5, legacy=True)
        checkpoint = initial / "restart_data.bin"
        resumed, mode = run(binary, root / "legacy-omitted", None, True, 5, checkpoint)
        assert not mode and coords == resumed
        run(binary, root / "legacy-change", True, True, 5, checkpoint, "differs from the binary restart")
    for index, checkpoint in enumerate(experimental):
        run(binary, root / f"experimental-v3-{index}", None, True, 5, checkpoint,
            "predates storage of the molecular PCG solver")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--legacy", type=Path)
    parser.add_argument("--work", type=Path)
    parser.add_argument("--experimental-v3", type=Path, nargs="*", default=[])
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
    legacy = args.legacy.resolve(strict=True) if args.legacy else None
    if args.work:
        args.work.mkdir(exist_ok=True, parents=True)
        check(binary, args.work, legacy, args.experimental_v3)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            check(binary, Path(tmp), legacy, args.experimental_v3)
