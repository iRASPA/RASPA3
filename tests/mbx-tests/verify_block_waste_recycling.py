"""Compare block waste recycling with a matched native trajectory and its binary continuation."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write(path, data):
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def run(binary, fixture, path, *, enabled=None, checkpoint=None, system_options=None, cycles=28,
        simulation_options=None, production_steps=5, initial_molecules=3):
    path.mkdir()
    for name in ("co2.json", "force_field.json", "mbx.json", "Mg_MOF74_pacman.cif"):
        shutil.copyfile(fixture / name, path / name)
    ff = read(path / "force_field.json")
    ff.update(UseDualCutOff=True, DualCutOff=6.0)
    write(path / "force_field.json", ff)
    deck = read(fixture / "simulation.json")
    deck.update(RandomSeed=42, NumberOfInitializationCycles=0, NumberOfEquilibrationCycles=0,
                NumberOfProductionCycles=cycles, PrintEvery=cycles, WriteRestartEvery=cycles, WriteBinaryRestartEvery=18)
    deck.update(simulation_options or {})
    system = deck["Systems"][0]
    # The blocks propose with the direct polarization and are decided on the mutual induction alone, which at room
    # temperature accepts nearly every one. At 40 K the fixed seed has outer rejections to exercise.
    system.update(MBXCacheFrameworkField=True, MBXReuseStateEnergy=True, MBXCBMCBlockLength=7,
                  OutputPDBMovie=False, ComputeDensityGrid=False, PrintEnergyTerms=False,
                  ExternalTemperature=40.0)
    system.update(system_options or {})
    if enabled is not None:
        system["MBXBlockWasteRecycling"] = enabled
    deck["Components"][0]["CreateNumberOfMolecules"] = initial_molecules
    if checkpoint:
        shutil.copyfile(checkpoint, path / "input.bin")
        deck.update(RestartFromBinaryFile=True, BinaryRestartFileName="input.bin", RandomSeed=12345)
    write(path / "simulation.json", deck)
    env = {k: v for k, v in os.environ.items() if not k.startswith("RASPA_MBX_")}
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", RASPA_MBX_STEPS_PER_CYCLE=str(production_steps),
               RASPA_MBX_TRACE_BLOCKS="1", RASPA_MBX_CACHE_STATS="1")
    with (path / "native.log").open("w", encoding="utf-8") as out, (path / "stderr.log").open("w") as err:
        subprocess.run([binary], cwd=path, env=env, stdout=out, stderr=err, check=True)
    output, = (path / "output").glob("output*.json")
    coordinates, = (path / "output").glob("restart*.json")
    lines = (path / "native.log").read_text(encoding="utf-8").splitlines()
    trace = [line.split(",")[1:] for line in lines if line.startswith("MBX_BLOCK,")]
    wr = [line.split(",")[1:] for line in lines if line.startswith("MBX_BLOCK_WR,")]
    return read(output)["output"], coordinates.read_bytes(), trace, wr


def cache_counts(case):
    text = (case / "stderr.log").read_text(encoding="utf-8")
    record, = (line for line in text.splitlines() if line.startswith("MBX_CACHE_STATS "))
    return {key: int(value) for key, value in re.findall(r"(\w+)=(\d+)", record)}


def check(binary, root):
    fixture = Path(__file__).resolve().parents[2] / "examples/raspa3_mbx/6_gcmc_co2_mg_mof74"
    off = run(binary, fixture, root / "off")
    on = run(binary, fixture, root / "on", enabled=True)
    state, coordinates, trace, observations = on
    assert trace == off[2] and coordinates == off[1] and not off[3]
    calls = cache_counts(root / "off")
    assert calls == cache_counts(root / "on") and calls["exact_calls"] > 0 and calls["surrogate_calls"] > 0
    assert "MBXBlockWasteRecycling" not in off[0]
    assert state["MBXBlockClock"] == off[0]["MBXBlockClock"]
    assert state["MCMoveStatistics"] == off[0]["MCMoveStatistics"]
    assert len(trace) == len(observations) == 20
    loading, energy = [], []
    rejections = partial_exchanges = 0
    previous_energy = None
    for block, observation in zip(trace, observations):
        index, old_n, trial_n, old_energy, trial_energy, reported_alpha = map(float, observation)
        assert (index, old_n, trial_n) == tuple(float(block[i]) for i in (0, 2, 3))
        log_ratio = float(block[9])
        alpha = 1.0 if log_ratio >= 0.0 else math.exp(log_ratio)
        assert math.isclose(reported_alpha, alpha, rel_tol=2e-13)
        accepted = int(block[11])
        retained_energy = float(block[15])
        if previous_energy is not None:
            assert math.isclose(old_energy, previous_energy, rel_tol=0.0, abs_tol=1e-8)
        assert math.isclose(retained_energy, trial_energy if accepted else old_energy, rel_tol=0.0, abs_tol=1e-8)
        previous_energy = retained_energy
        loading.append((1 - alpha) * old_n + alpha * trial_n)
        energy.append((1 - alpha) * old_energy + alpha * trial_energy)
        rejections += 1 - accepted
        partial_exchanges += old_n != trial_n and 0 < alpha < 1
    assert rejections and partial_exchanges, (rejections, partial_exchanges)
    report = state["MBXBlockWasteRecycling"]
    assert report["enabled"] and report["completedBlockSamples"] == len(trace)
    n_mean, u_mean = math.fsum(loading) / len(trace), math.fsum(energy) / len(trace)
    assert math.isclose(report["meanLoading [molecules/simulation box]"], n_mean, rel_tol=0.0, abs_tol=1e-12)
    assert math.isclose(report["meanPotentialEnergy [internal energy units]"], u_mean, rel_tol=0.0, abs_tol=1e-8)
    log_file, = (root / "on/output").glob("output*.txt")
    conversion = float(re.search(r"Energy \(internal units\) to Kelvin:\s*([\d.Ee+-]+)",
                                 log_file.read_text(encoding="utf-8"))[1])
    assert math.isclose(report["meanPotentialEnergy [K]"], u_mean * conversion, rel_tol=0.0, abs_tol=1e-8)

    # The regular binary checkpoint was written with six selections of block 12 already performed.
    resumed = run(binary, fixture, root / "resumed", checkpoint=root / "on/restart_data.bin")
    assert resumed[2] == trace[12:] and resumed[3] == observations[12:]
    assert resumed[0]["MBXBlockWasteRecycling"] == report
    assert resumed[0]["MBXBlockClock"] == state["MBXBlockClock"] and resumed[1] == coordinates
    stopped = run(binary, fixture, root / "resumed-off", enabled=False, checkpoint=root / "on/restart_data.bin")
    frozen = stopped[0]["MBXBlockWasteRecycling"]
    assert not frozen["enabled"] and frozen["completedBlockSamples"] == 12 and not stopped[3]
    assert math.isclose(frozen["meanLoading [molecules/simulation box]"],
                        math.fsum(loading[:12]) / 12, rel_tol=0.0, abs_tol=1e-12)
    assert math.isclose(frozen["meanPotentialEnergy [internal energy units]"],
                        math.fsum(energy[:12]) / 12, rel_tol=0.0, abs_tol=1e-8)
    assert stopped[1] == coordinates and stopped[2] == trace[12:]
    result = dict(samples=len(trace), rejections=rejections, partial_weight_particle_exchanges=partial_exchanges,
                  matched_MBX_evaluations=calls,
                  mean_loading=n_mean, mean_energy_K=u_mean * conversion, identical_post_restart_blocks=len(resumed[2]))
    write(root / "result.json", result)
    print(json.dumps(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--output", type=Path, help="preserve inputs, logs and results in a new directory")
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
    if args.output:
        args.output.mkdir(parents=True)
        check(binary, args.output)
    else:
        with tempfile.TemporaryDirectory() as work:
            check(binary, Path(work))
