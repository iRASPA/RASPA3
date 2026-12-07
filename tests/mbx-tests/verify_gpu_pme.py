"""Compare retained GCMC states and block acceptance energies on CPU and CUDA."""

import argparse
import math
from pathlib import Path
import subprocess
import tempfile

from verify_block_waste_recycling import cache_counts, run


FIXTURE = Path(__file__).resolve().parents[2] / "examples/raspa3_mbx/6_gcmc_co2_mg_mof74"


def trajectory(binary, work, gpu=None, checkpoint=None):
    options = {"MBXCBMCBlockLength": 5, "MBXReuseFrameworkSiteFields": True}
    if gpu is not None:
        options["MBXUseGPUPME"] = gpu
    return run(binary, FIXTURE, work, enabled=True, cycles=5, production_steps=6, checkpoint=checkpoint,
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

    # After 18 attempts, three of the five proposals in the fourth block are pending.
    # The continuation selects its device from input, even for this partial block.
    for name, checkpoint, requested in (("to-cuda", cpu_dir, True), ("to-cpu", gpu_dir, None)):
        resumed_dir = root / name
        result, positions, continuation, _ = trajectory(binary, resumed_dir, requested,
                                                        checkpoint / "restart_data.bin")
        assert (cache_counts(resumed_dir)["gpu_pme_calls"] > 0) == bool(requested)
        compare_trace(cpu_trace[3:], continuation)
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
