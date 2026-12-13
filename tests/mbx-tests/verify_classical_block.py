"""Classical-reference MBX blocks: independent endpoint, detailed balance and pending restart checks."""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from verify_block_waste_recycling import cache_counts, read, run, write

FIXTURE = Path(__file__).resolve().parents[2] / "examples/raspa3_mbx/6_gcmc_co2_mg_mof74"


def close(a, b, *, absolute=1e-7):
    assert math.isclose(a, b, rel_tol=2e-11, abs_tol=absolute), (a, b)


def ff_rows(case):
    return [row.split(",")[1:] for row in (case / "native.log").read_text().splitlines()
            if row.startswith("MBX_FF_BLOCK,")]


def independent_endpoint(binary, source, case, use_mbx):
    case.mkdir()
    for name in ("co2.json", "force_field.json", "mbx.json", "Mg_MOF74_pacman.cif"):
        shutil.copyfile(source / name, case / name)
    coordinates, = (source / "output").glob("restart*.json")
    shutil.copyfile(coordinates, case / "positions.json")
    deck = read(source / "simulation.json")
    deck["SimulationType"] = "EnergyEvaluation"
    deck["Components"][0]["CreateNumberOfMolecules"] = 0
    system = deck["Systems"][0]
    for key in tuple(system):
        if key.startswith("MBX") and (not use_mbx or key not in
                {"MBXCacheFrameworkField", "MBXUseGPUPME", "MBXSettingsFile"}):
            del system[key]
    system.update(UseMBX=use_mbx, RestartFileName="positions.json")
    write(case / "simulation.json", deck)
    with (case / "stdout.log").open("w") as out, (case / "stderr.log").open("w") as err:
        subprocess.run([binary], cwd=case, check=True, stdout=out, stderr=err,
                       env={**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"})
    return read(case / "output/energy_evaluation.json")["systems"][0]["energy"]["Total potential energy [K]"]


def check_bulk(binary, root):
    # Exercise volume transitions between complete molecular blocks and both input guards.
    path = root / "water"
    path.mkdir()
    source = FIXTURE.parent / "8_gpu_water512"
    for name in ("h2o.json", "force_field.json", "mbx.json"):
        shutil.copyfile(source / name, path / name)
    write(path / "start.json", {"h2o": read(source / "start.json")["h2o"][:36]})
    deck = read(source / "simulation.json")
    deck.update(NumberOfProductionCycles=30, NumberOfInitializationCycles=0,
                NumberOfEquilibrationCycles=0, WriteBinaryRestartEvery=0)
    opts = deck["Systems"][0]
    opts.update(MBXUseGPUPME=False, VolumeMoveProbability=0.3, MBXBlockClassicalReference=True,
                MBXBlockDuringEquilibration=False, MBXBlockWasteRecycling=False)
    env = {k: v for k, v in os.environ.items() if not k.startswith("RASPA_MBX_")}
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", RASPA_MBX_STEPS_PER_CYCLE="4",
               RASPA_MBX_TRACE_BLOCKS="1", RASPA_MBX_CACHE_STATS="1")
    for length, guest in [(0, False), (5, True), (5, False)]:
        opts.update(MBXBlockGuestEwald=guest, MBXCBMCBlockLength=length)
        write(path / "simulation.json", deck)
        p = subprocess.run([binary], cwd=path, env=env, capture_output=True, text=True, timeout=180)
        if guest or length == 0:
            message = (p.stdout + p.stderr).lower()
            assert p.returncode != 0 and "mbx" in message and "block" in message, message
            continue
        assert p.returncode == 0, (p.stdout, p.stderr)
        (path / "native.log").write_text(p.stdout)
    output, = (path / "output").glob("output*.json")
    state = read(output)["output"]
    clock = state["MBXBlockClock"]
    rows = ff_rows(path)
    assert clock["fullVolumeAttempts"] > 0 and len(rows) == clock["completedBlocks"] > 0
    assert clock["fullVolumeAttempts"] + len(rows) * 5 + clock["pendingAttempts"] == 120
    for row in rows:
        _, _, old, ref_old, new, ref_new, beta, log_r, u, accepted, drift = map(float, row)
        close(log_r, -beta * ((new - ref_new) - (old - ref_old)))
        assert bool(accepted) == (u < math.exp(min(0.0, log_r)))
        assert abs(drift) <= 1e-8 * max(1.0, abs(ref_new))
    assert abs(state["drift"]["Total potential energy [K]"]) < 1e-6
    return clock["fullVolumeAttempts"]


def check(binary, root, gpu):
    def simulation(name, m, *, enabled=True, checkpoint=None, cycles=25, empty=False):
        opts = dict(MBXBlockClassicalReference=enabled, MBXUseGPUPME=gpu,
                    MBXCBMCBlockLength=m, ExternalTemperature=298.0,
                    ExternalPressure=0.0 if empty else 1000.0)
        return run(binary, FIXTURE, root / name, enabled=True, cycles=cycles, checkpoint=checkpoint,
                   production_steps=4, initial_molecules=0 if empty else 3, system_options=opts,
                   simulation_options=dict(WriteBinaryRestartEvery=13, WriteRestartEvery=1))

    state, coords, blocks, wr = simulation("ff", 5)
    data = ff_rows(root / "ff")
    counts = cache_counts(root / "ff")
    # The final JSON decomposition requests one direct-only polarization energy after production.
    # No direct-only MBX calls should be made for the classical inner trials.
    ev = state["MBXPerformanceSummary"]["evaluations"]
    assert ev["uncached_exact_scalar"] > 0 and ev["uncached_surrogate_scalar"] == 0, ev
    assert counts["exact_calls"] > 0 and counts["surrogate_calls"] == 1, counts
    assert len(blocks) == len(data) == len(wr) == 20
    assert state["MBXBlockClock"]["pendingAttempts"] == 0
    switches = set()
    for block, row, observation in zip(blocks, data, wr):
        index, production, u0, v0, u1, v1, beta, log_r, uniform, accepted, ref_drift = map(float, row)
        assert int(index) == int(block[0]) and int(production) == 1 and int(block[1]) == 5
        close(log_r, -beta * ((u1 - v1) - (u0 - v0)))
        assert bool(accepted) == (uniform < math.exp(min(0.0, log_r)))
        assert int(block[4]) == int(block[3] if accepted else block[2])
        assert block[14] == (block[13] if accepted else block[12])
        close(float(block[15]), u1 if accepted else u0)
        close(float(observation[3]), u0)
        close(float(observation[4]), u1)
        assert abs(ref_drift) <= 1e-8 * max(1.0, abs(v1))
        if int(block[5]) or int(block[6]):
            switches.add((int(block[5]) > 0, int(block[6]) > 0))
    assert switches, "The fixture did not exercise a change of occupancy"
    assert abs(state["drift"]["Total potential energy [K]"]) < 1e-6

    # Read the retained configuration via the independent EnergyEvaluation driver using each model in turn.
    doc = read(next((root / "ff/output").glob("output*.json")))
    k = doc["initialization"]["units"]["Energy to Kelvin [-]"]
    last = list(map(float, data[-1]))
    accept = bool(last[9])
    for use_mbx, name, expected in [(True, "target", last[4] if accept else last[2]),
                                    (False, "classical", last[5] if accept else last[3])]:
        close(independent_endpoint(binary, root / "ff", root / name, use_mbx), expected * k, absolute=1e-6)

    # 13 cycles with 4 attempts each: 10 complete blocks and two inner attempts saved in block 10.
    checkpoint = root / "ff/restart_data.bin"
    resumed = simulation("resume", 5, checkpoint=checkpoint)
    assert resumed[1] == coords and resumed[2] == blocks[10:] and resumed[3] == wr[10:]
    assert ff_rows(root / "resume") == data[10:]
    assert resumed[0]["MBXBlockClock"] == state["MBXBlockClock"]
    switched = simulation("switch-reference", 5, enabled=False, checkpoint=checkpoint)
    assert ff_rows(root / "switch-reference") == data[10:11] and switched[2][0] == blocks[10]

    # At zero fugacity with an empty framework every move is a self-transition (including unavailable moves).
    empty = simulation("empty", 1, cycles=2, empty=True)
    assert len(empty[2]) == 8
    for block in empty[2]:
        assert int(block[2]) == int(block[3]) == int(block[4]) == 0
        assert float(block[9]) == 0.0 and int(block[11]) == 1 and block[12] == block[13] == block[14]
    volumes = check_bulk(binary, root)
    print(json.dumps(dict(bulk_volume_attempts=volumes, complete_blocks=len(blocks), continued_blocks=len(resumed[2]), zero_change=len(empty[2]),
                          pmemode="requested GPU" if gpu else "CPU")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--gpu", action="store_true")
    args = parser.parse_args()
    binary = str(args.binary.resolve(strict=True))
    if args.output:
        args.output.mkdir(parents=True)
        check(binary, args.output, args.gpu)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            check(binary, Path(tmp), args.gpu)
