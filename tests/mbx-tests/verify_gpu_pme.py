"""Compare retained GCMC states and block acceptance energies on CPU and CUDA."""

import argparse
import math
from pathlib import Path
import subprocess
import tempfile

from verify_block_waste_recycling import cache_counts, run


FIXTURE = Path(__file__).resolve().parents[2] / "examples/raspa3_mbx/6_gcmc_co2_mg_mof74"


def trajectory(binary, work, gpu=None, checkpoint=None, steps=6):
    options = {"MBXCBMCBlockLength": 5, "MBXReuseFrameworkSiteFields": True}
    if gpu is not None:
        options["MBXUseGPUPME"] = gpu
    return run(binary, FIXTURE, work, enabled=True, cycles=5, production_steps=steps, checkpoint=checkpoint,
               system_options=options, simulation_options={"WriteBinaryRestartEvery": 3})


def check(binary, root, cpu_build):
    gpu_dir = root / "gpu"
    if cpu_build:
        try:
            trajectory(binary, gpu_dir, True)
        except subprocess.CalledProcessError:
            logs = "".join((gpu_dir / f).read_text() for f in ("native.log", "stderr.log"))
            assert "MBXUseGPUPME requires RASPA built with -DBUILD_MBX_GPU_PME=ON" in logs, logs
            return
        raise AssertionError("CPU build accepted a CUDA request")

    cpu_dir = root / "cpu"
    cpu, cpu_positions, cpu_trace, _ = trajectory(binary, cpu_dir, False)
    gpu, gpu_positions, gpu_trace, _ = trajectory(binary, gpu_dir, True)
    assert cache_counts(cpu_dir)["gpu_pme_calls"] == 0
    assert cache_counts(gpu_dir)["gpu_pme_calls"] > 0
    assert len(cpu_trace) == len(gpu_trace) == 6
    compare_trace(cpu_trace, gpu_trace)
    assert cpu_positions == gpu_positions
    assert cpu["MBXBlockClock"] == gpu["MBXBlockClock"]

    # After 18 attempts, three of the five proposals in the fourth block are pending. The block has to end on the
    # device that it started on: the same device continues it, and the other one is refused.
    for name, checkpoint, requested in (("pending-cuda", gpu_dir, True), ("pending-cpu", cpu_dir, None)):
        resume(binary, root / name, requested, checkpoint, 6, cpu, cpu_positions, cpu_trace[3:])
    for name, checkpoint, requested in (("refused-cuda", cpu_dir, True), ("refused-cpu", gpu_dir, None)):
        resumed_dir = root / name
        try:
            trajectory(binary, resumed_dir, requested, checkpoint / "restart_data.bin")
        except subprocess.CalledProcessError:
            logs = "".join((resumed_dir / f).read_text() for f in ("native.log", "stderr.log"))
            assert "holds a pending MBX block, and the input changes 'MBXUseGPUPME'" in logs, logs
        else:
            raise AssertionError(f"{name}: a pending block changed its device")

    # With five attempts per cycle the restart falls between two blocks, and the continuation selects its device.
    whole_cpu_dir, whole_gpu_dir = root / "whole-cpu", root / "whole-gpu"
    cpu, cpu_positions, cpu_trace, _ = trajectory(binary, whole_cpu_dir, False, steps=5)
    trajectory(binary, whole_gpu_dir, True, steps=5)
    assert len(cpu_trace) == 5
    for name, checkpoint, requested in (("to-cuda", whole_cpu_dir, True), ("to-cpu", whole_gpu_dir, None)):
        resume(binary, root / name, requested, checkpoint, 5, cpu, cpu_positions, cpu_trace[3:])


def resume(binary, work, requested, checkpoint, steps, cpu, cpu_positions, cpu_trace):
    result, positions, continuation, _ = trajectory(binary, work, requested, checkpoint / "restart_data.bin", steps)
    assert (cache_counts(work)["gpu_pme_calls"] > 0) == bool(requested)
    compare_trace(cpu_trace, continuation)
    assert cpu_positions == positions
    assert cpu["MBXBlockClock"] == result["MBXBlockClock"]


def compare_trace(cpu_trace, gpu_trace):
    assert len(cpu_trace) == len(gpu_trace)
    # Each row contains the endpoint induction energies, Metropolis log ratio,
    # draw, decision, configuration hashes and full retained potential.
    for a, b in zip(cpu_trace, gpu_trace):
        assert a[:7] == b[:7] and a[10:15] == b[10:15], (a, b)
        for i in (7, 8, 9, 15):
            assert math.isclose(float(a[i]), float(b[i]), abs_tol=1e-7, rel_tol=1e-11), (i, a[i], b[i])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raspa", type=Path)
    parser.add_argument("--cpu-build", action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        check(args.raspa.resolve(), Path(temp), args.cpu_build)
