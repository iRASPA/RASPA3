#!/usr/bin/env python3
"""Set the benchmark mode in a copy of simulation.json and write mode.env.

Usage: set_mode.py <run directory> <mode> <production cycles> [<random seed>]
       set_mode.py --check <mode> <production cycles> [<random seed>]

--check only checks the arguments. Without a random seed, the seed of example 9 stays.
"""
import json
import os
import pathlib
import sys

# MBXUseGPUPME, MBXBlockGuestEwald, MBX_GPU_ELECTROSTATICS
MODES = {
    "cpu": (False, False, 0),
    "gpu-pme": (True, False, 0),
    "gpu-full": (True, False, 1),
    "ge-cpu": (False, True, 0),
    "ge-gpu-pme": (True, True, 0),
    "ge-gpu-full": (True, True, 1),
}


def integer(text, name, minimum, maximum):
    try:
        value = int(text)
    except ValueError:
        sys.exit(f"{name} must be an integer, not '{text}'")
    if not minimum <= value <= maximum:
        sys.exit(f"{name} must be in the range {minimum} to {maximum}, not {value}")
    return value


def main():
    arguments = sys.argv[1:]
    check = arguments[:1] == ["--check"]
    if check:
        arguments = arguments[1:]
    elif arguments:
        directory = pathlib.Path(arguments.pop(0))
    if len(arguments) not in (2, 3):
        sys.exit(__doc__)
    mode = arguments[0]
    if mode not in MODES:
        sys.exit(f"unknown mode {mode}; use one of {', '.join(MODES)}")
    cycles = integer(arguments[1], "the number of production cycles (CYCLES)", 1, 10**9)
    seed = integer(arguments[2], "the random seed (SEED)", 0, 2**64 - 1) if len(arguments) == 3 else None
    steps = integer(os.getenv("STEPS_PER_CYCLE", "495"), "STEPS_PER_CYCLE", 1, 10**9)
    if cycles * steps % 20:
        sys.exit("The production window must contain complete blocks (CYCLES * STEPS_PER_CYCLE divisible by 20).")
    if check:
        return
    gpu, guest_ewald, full = MODES[mode]

    path = directory / "simulation.json"
    simulation = json.loads(path.read_text())
    if len(simulation["Systems"]) != 1:
        sys.exit("expected one system")
    system = simulation["Systems"][0]
    if (system.get("MBXCBMCBlockLength") != 20 or system.get("RestartFileName") != "start.json"
            or any(simulation.get(key, 0) for key in (
                "NumberOfInitializationCycles", "NumberOfEquilibrationCycles", "NumberOfPreInitializationCycles"))):
        sys.exit("Expected a snapshot start, zero warm-up cycles and block length 20, as in example 9.")
    system["MBXUseGPUPME"] = gpu
    system["MBXBlockGuestEwald"] = guest_ewald
    simulation["NumberOfProductionCycles"] = cycles
    if seed is not None:
        simulation["RandomSeed"] = seed
    if not isinstance(simulation.get("RandomSeed"), int):
        sys.exit("Supply a common random seed via SEED.")
    path.write_text(json.dumps(simulation, indent=2) + "\n")

    (directory / "mode.env").write_text(
        f"BENCHMARK_MODE={mode}\n"
        f"BENCHMARK_USES_GPU={1 if gpu else 0}\n"
        f"MBX_GPU_ELECTROSTATICS={full}\n"
        f"RASPA_MBX_STEPS_PER_CYCLE={steps}\n"
    )


if __name__ == "__main__":
    main()
