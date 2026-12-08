"""Exercise bulk rigid MB-pol and CO2 with native MBX, including a mid-block water restart."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from verify_guest_ewald_block import (
    block_values, cache_stats, check_blocks, compare_blocks, compare_json, fallback_messages,
    ge_values, parse_trace, read, write,
)

EXAMPLES = Path(__file__).resolve().parents[2] / "examples/raspa3_mbx"


def run(binary, root, name, species, enabled=True, checkpoint=None, npt=False, gcmc=False):
    path = root / name
    path.mkdir()
    water = EXAMPLES / "8_gpu_water512"
    model = water if species == "h2o" else EXAMPLES / "6_gcmc_co2_mg_mof74"
    for f in (species + ".json", "force_field.json", "mbx.json"):
        shutil.copyfile(model / f, path / f)
    # Use the same periodic box with 12 rigid molecules in each test.
    if species == "h2o":
        coordinates = read(water / "start.json")[species][:36]
    else:
        reference = [a[1] for a in read(model / "co2.json")["pseudoAtoms"]]
        coordinates = [[r[k] - reference[0][k] + shift[k] for k in range(3)]
                       for i in range(12)
                       for shift in [(2.0+5*(i%3), 3.0+5*(i//3%2), 4.0+6*(i//6))]
                       for r in reference]
    write(path / "start.json", {species: coordinates})
    deck = read(water / "simulation.json")
    deck.update(NumberOfProductionCycles=10, PrintEvery=10, WriteBinaryRestartEvery=6)
    system = deck["Systems"][0]
    system.update(MBXUseGPUPME=False, MBXBlockGuestEwald=enabled, MBXCBMCBlockLength=5)
    if gcmc:
        deck.update(NumberOfProductionCycles=60, WriteBinaryRestartEvery=0)
        system["ExternalPressure"] = 1e6
        deck["Components"][0].update(SwapProbability=4.0, FugacityCoefficient=1.0)
    if npt:
        deck.update(NumberOfProductionCycles=100, WriteBinaryRestartEvery=0)
        system["VolumeMoveProbability"] = 0.3
    deck["Components"][0]["Name"] = species
    if checkpoint:
        shutil.copyfile(checkpoint, path / "input.bin")
        deck.update(RestartFromBinaryFile=True, BinaryRestartFileName="input.bin")
    write(path / "simulation.json", deck)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", RASPA_MBX_STEPS_PER_CYCLE="4",
               RASPA_MBX_TRACE_BLOCKS="1", RASPA_MBX_CACHE_STATS="1")
    with (path / "stdout.log").open("w") as out, (path / "stderr.log").open("w") as err:
        code = subprocess.run([str(binary)], cwd=path, env=env, stdout=out, stderr=err, timeout=180).returncode
    stderr = (path / "stderr.log").read_text()
    assert code == 0 and not fallback_messages(stderr), (name, code, stderr[-3000:])
    blocks = parse_trace((path / "stdout.log").read_text())
    assert blocks
    assert all((record["ge"] is not None) == enabled for record in blocks), (name, stderr)
    summary = {}
    if enabled:
        beta = ge_values(blocks[0])["beta"]
        if npt:
            # A full volume transition can intervene between two molecular blocks.
            # Check the target/reference endpoint identity and acceptance of each block.
            for record in blocks:
                check_blocks([record], beta, name, block_length=5)
            output, = (path / "output").glob("output*.json")
            result = read(output)["output"]
            volumes = result["MCMoveStatistics"]["system"]["system"]["Volume change"]
            attempted = result["MBXBlockClock"]["fullVolumeAttempts"]
            assert volumes["total"] == attempted and 0 < volumes["accepted"] < attempted, volumes
            summary = {"blocks": len(blocks), "volume_attempts": attempted,
                       "accepted_volumes": volumes["accepted"], "rejected_volumes": attempted - volumes["accepted"],
                       "max_abs_endpoint_error_internal": max(abs(ge_values(r)["error"]) for r in blocks)}
        else:
            summary = check_blocks(blocks, beta, name, block_length=5)
    if gcmc:
        for key in ("insertions", "deletions"):
            count = sum(block_values(r)[key] for r in blocks)
            assert count > 0, key
            summary[key] = count
    stats = cache_stats(stderr)
    assert stats["host_builds"] == stats["host_calls"] == 0
    assert (stats["guest_ewald_trials"] > 0) == enabled
    if enabled:
        assert stats["electrostatics_skipped"] > 0
        assert all(ge_values(b)["hostGuestReference"] == ge_values(b)["hostGuestMBX"] == 0.0 for b in blocks)
    restart, = (path / "output").glob("restart*.json")
    return blocks, read(restart), summary


def check(binary, root):
    main, complete, water = run(binary, root, "water", "h2o")
    resumed, restarted, _ = run(binary, root, "water-resumed", "h2o", checkpoint=root / "water/restart_data.bin")
    compare_blocks(resumed, main[6 * 4 // 5:], "water mid-block restart")
    compare_json(restarted, complete)
    _, _, co2 = run(binary, root, "co2", "co2", gcmc=True)
    _, _, npt = run(binary, root, "water-npt", "h2o", npt=True)
    run(binary, root, "water-legacy", "h2o", enabled=False)
    return {"rigid_water": water, "rigid_co2": co2, "resumed_water_blocks": len(resumed), "water_npt": npt}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--workdir", type=Path)
    args = parser.parse_args()
    if args.workdir:
        args.workdir.mkdir(parents=True, exist_ok=True)
        print(json.dumps(check(args.binary.resolve(), args.workdir), indent=2))
    else:
        with tempfile.TemporaryDirectory() as workdir:
            print(json.dumps(check(args.binary.resolve(), Path(workdir)), indent=2))
