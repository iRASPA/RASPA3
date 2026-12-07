"""Check the default reuse of MBX state energies and the MBX PME settings of simulation.json."""
import argparse
from collections import namedtuple
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from verify_block_waste_recycling import cache_counts, read, write


EXAMPLES = Path(__file__).resolve().parents[2] / "examples/raspa3_mbx"
WATER = EXAMPLES / "5_water_npt"
CO2 = EXAMPLES / "6_gcmc_co2_mg_mof74"
NAMES = ("co2", "h2o")
# One CO2 molecule and two water molecules in a cubic box of 28 Angstrom.
CENTERS = {"h2o": [(10., 10., 11.), (13.5, 10., 11.)], "co2": [(15., 14., 13.)]}
REUSE = "MBXReuseStateEnergy"
RAW = "mbxRawEnergyTerms [kcal/mol]"
# Each row gives the key of simulation.json, the key in the "MBX" object of the settings file, and the test value.
# Each test value is different from the value in the example settings file. MBX keeps its own default value
# when it cannot read a key. The MBX source gives 0.0, 2.5 and 6 as these default values, and each test value
# is also different from them. A value that does not arrive in MBX thus changes the energies.
PME = (
    ("MBXEwaldAlphaElectrostatics", "alpha_ewald_elec", 0.5),
    ("MBXGridDensityElectrostatics", "grid_density_elec", 2.0),
    ("MBXSplineOrderElectrostatics", "spline_order_elec", 8),
    ("MBXEwaldAlphaDispersion", "alpha_ewald_disp", 0.5),
    ("MBXGridDensityDispersion", "grid_density_disp", 2.0),
    ("MBXSplineOrderDispersion", "spline_order_disp", 4),
)
PME_INPUT = {input_key: value for input_key, _, value in PME}
PME_SETTINGS = {settings_key: value for _, settings_key, value in PME}

# Each case is one run of RASPA. The fields of a case are:
#   options     values that are added to the system of simulation.json
#   remove      keys that are removed from the system of simulation.json
#   settings    values that are added to the "MBX" object of the settings file
#   env         environment variables of the run
#   checkpoint  the case whose binary restart file this run continues
#   error       the run must stop, and its message must contain each of these texts
CASES = {
    # The reuse of state energies.
    "default": {},
    "reuse-off": {"options": {REUSE: False}},
    "env-off": {"env": {"RASPA_MBX_OLD_CACHE": "0"}},
    "explicit-on-env-off": {"options": {REUSE: True}, "env": {"RASPA_MBX_OLD_CACHE": "0"}},
    "reuse-off-resumed": {"checkpoint": "reuse-off"},
    # The PME settings. The first case gives the values in simulation.json. The second case gives the same
    # values in the settings file.
    "pme-input": {"options": PME_INPUT},
    "pme-direct": {"settings": PME_SETTINGS},
    # Input that RASPA must refuse.
    "error-negative-alpha": {"options": {"MBXEwaldAlphaElectrostatics": -0.5},
                             "error": ("MBXEwaldAlphaElectrostatics",)},
    "error-zero-density": {"options": {"MBXGridDensityDispersion": 0.0},
                           "error": ("MBXGridDensityDispersion",)},
    "error-order-electrostatics": {"options": {"MBXSplineOrderElectrostatics": 3},
                                   "error": ("MBXSplineOrderElectrostatics",)},
    "error-order-dispersion": {"options": {"MBXSplineOrderDispersion": 1},
                               "error": ("MBXSplineOrderDispersion",)},
    "error-fractional-order": {"options": {"MBXSplineOrderElectrostatics": 6.5},
                               "error": ("MBXSplineOrderElectrostatics",)},
    "error-text-value": {"options": {"MBXGridDensityElectrostatics": "dense"},
                         "error": ("MBXGridDensityElectrostatics",)},
    # The PME value is the only MBX key of this system. The message does not contain the name of the PME key.
    "error-without-mbx": {"options": {"UseMBX": False, "MBXEwaldAlphaDispersion": 0.5},
                          "remove": ("MBXSettingsFile",), "error": ("UseMBX",)},
    # MBX ignores the grid density when the settings file gives the dimensions of the mesh.
    "error-fixed-mesh-electrostatics": {"options": {"MBXGridDensityElectrostatics": 2.0},
                                        "settings": {"grid_fftdim_elec": [64, 64, 64]},
                                        "error": ("MBXGridDensityElectrostatics", "grid_fftdim_elec")},
    "error-fixed-mesh-dispersion": {"options": {"MBXGridDensityDispersion": 2.0},
                                    "settings": {"grid_fftdim_disp": [64, 64, 64]},
                                    "error": ("MBXGridDensityDispersion", "grid_fftdim_disp")},
    # Continuations of the binary restart file of "pme-input".
    "restart-same": {"options": PME_INPUT, "checkpoint": "pme-input"},
    "restart-omitted": {"checkpoint": "pme-input"},
    "restart-different-alpha": {"options": {"MBXEwaldAlphaElectrostatics": 0.55}, "checkpoint": "pme-input",
                                "error": ("MBXEwaldAlphaElectrostatics",)},
    "restart-different-order": {"options": {**PME_INPUT, "MBXSplineOrderDispersion": 6},
                                "checkpoint": "pme-input", "error": ("MBXSplineOrderDispersion",)},
}

Run = namedtuple("Run", "report status coordinates counts")
# Two runs with the same energy function and the same sequence of MBX evaluations give these values exactly.
EXACT = ("MCMoveStatistics", "runningEnergies", "recomputedEnergies", "drift", RAW)
# Each of these values comes from one MBX evaluation of the final state.
FINAL = ("recomputedEnergies", RAW)


def prepare(root, label):
    spec = CASES[label]
    case = root / label
    case.mkdir(parents=True)
    ff = read(CO2 / "force_field.json")
    water_ff = read(WATER / "force_field.json")
    for key in ("PseudoAtoms", "SelfInteractions"):
        ff[key].extend(water_ff[key])
    write(case / "force_field.json", ff)
    if "settings" in spec:
        settings = read(WATER / "mbx.json")
        settings["MBX"].update(spec["settings"])
        write(case / "mbx.json", settings)
    else:
        shutil.copyfile(WATER / "mbx.json", case / "mbx.json")
    # The system has no cache option and no block option. Each case adds only its own options.
    system = dict(Type="Box", BoxLengths=[28.0] * 3, ChargeMethod="Ewald", ExternalTemperature=298.0,
                  ExternalPressure=1e5, RestartFileName="start.json", UseMBX=True, MBXSettingsFile="mbx.json",
                  PrintEnergyTerms=False)
    system.update(spec.get("options", {}))
    for key in spec.get("remove", ()):
        del system[key]
    components = []
    coordinates = {}
    for name in NAMES:
        src = WATER if name == "h2o" else CO2
        shutil.copyfile(src / f"{name}.json", case / f"{name}.json")
        atoms = read(case / f"{name}.json")["pseudoAtoms"]
        origin = atoms[0][1]
        coordinates[name] = [[center[k] + xyz[k] - origin[k] for k in range(3)]
                             for center in CENTERS[name] for _, xyz in atoms]
        components.append(dict(Name=name, MoleculeDefinition=".", CreateNumberOfMolecules=0,
                               MolFraction=1.0 / len(NAMES), FugacityCoefficient=1.0,
                               TranslationProbability=1.0, RotationProbability=1.0,
                               ReinsertionProbability=0.0, SwapProbability=0.0))
    write(case / "start.json", coordinates)
    deck = dict(SimulationType="MonteCarlo", ForceField=".", RandomSeed=7312,
                NumberOfInitializationCycles=0, NumberOfEquilibrationCycles=0, NumberOfProductionCycles=6,
                PrintEvery=1, WriteRestartEvery=6, WriteBinaryRestartEvery=4,
                Systems=[system], Components=components)
    if "checkpoint" in spec:
        # The different seed shows that the random numbers of the continuation come from the restart file.
        deck.update(RestartFromBinaryFile=True, BinaryRestartFileName="input.bin", RandomSeed=92)
    write(case / "simulation.json", deck)


def build(root):
    """Write the input files of each case. This function starts no run."""
    fixture = read(WATER / "mbx.json")["MBX"]
    for input_key, settings_key, value in PME:
        assert fixture[settings_key] != value, f"{input_key} must change the value of the example settings file"
    for label, spec in CASES.items():
        source = spec.get("checkpoint")
        if source is not None:
            assert "error" not in CASES[source] and "checkpoint" not in CASES[source], label
        prepare(root, label)


def check_inputs(root):
    """Check the input files of each case without the RASPA executable."""
    example = (WATER / "mbx.json").read_bytes()
    for label, spec in CASES.items():
        case = root / label
        deck = read(case / "simulation.json")
        system, = deck["Systems"]
        options = spec.get("options", {})
        for key, value in options.items():
            assert system[key] == value and type(system[key]) is type(value), (label, key)
        for key in spec.get("remove", ()):
            assert key not in system, (label, key)
        # A case gives a cache option or a PME value only when the table of cases contains it.
        assert (REUSE in system) == (REUSE in options), label
        assert {key for key in PME_INPUT if key in system} == {key for key in PME_INPUT if key in options}, label
        extra = [key for key in system if key.startswith("MBX") and key not in options and key != "MBXSettingsFile"]
        assert not extra, (label, extra)
        assert deck.get("RestartFromBinaryFile", False) == ("checkpoint" in spec), label
        assert deck["WriteBinaryRestartEvery"] < deck["NumberOfProductionCycles"], label
        settings = read(case / "mbx.json")
        for key, value in spec.get("settings", {}).items():
            assert settings["MBX"][key] == value, (label, key)
        if "settings" not in spec:
            assert (case / "mbx.json").read_bytes() == example, label
        start = read(case / "start.json")
        for name in NAMES:
            sites = len(read(case / f"{name}.json")["pseudoAtoms"])
            assert len(start[name]) == sites * len(CENTERS[name]), (label, name)
            assert all(len(site) == 3 and all(math.isfinite(x) for x in site) for site in start[name]), (label, name)
    assert CASES["pme-direct"]["settings"] == PME_SETTINGS and "options" not in CASES["pme-direct"]
    assert CASES["pme-input"]["options"] == PME_INPUT and "settings" not in CASES["pme-input"]
    return len(CASES)


def execute(binary, root, label):
    spec = CASES[label]
    case = root / label
    if "checkpoint" in spec:
        # The binary restart file contains the state after production cycle four.
        shutil.copyfile(root / spec["checkpoint"] / "restart_data.bin", case / "input.bin")
    env = {k: v for k, v in os.environ.items() if not k.startswith("RASPA_MBX_")}
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               RASPA_MBX_STEPS_PER_CYCLE="8", RASPA_MBX_CACHE_STATS="1")
    env.update(spec.get("env", {}))
    result = subprocess.run([str(binary)], cwd=case, env=env, capture_output=True, text=True)
    (case / "native.log").write_text(result.stdout, encoding="utf-8")
    (case / "stderr.log").write_text(result.stderr, encoding="utf-8")
    if "error" in spec:
        text = result.stderr + result.stdout
        assert result.returncode != 0, f"{label}: the run must stop with an error"
        # An executable without these keys refuses them as unknown input. That is not the error of this case.
        assert "Unknown system input" not in text, (label, text[-2000:])
        for part in spec["error"]:
            assert part in text, (label, part, text[-2000:])
        return text
    assert result.returncode == 0, (label, result.stderr[-3000:])
    output, = (case / "output").glob("output*.json")
    restart, = (case / "output").glob("restart*.json")
    data = read(output)
    # A continuation writes no header. Its output can thus have no initial conditions.
    status = data.get("initialization", {}).get("initialConditions")
    return Run(data["output"], status, restart.read_bytes(), cache_counts(case))


def constructed_trials(report):
    """Return the number of translation and rotation trials that the run constructed."""
    statistics = report["MCMoveStatistics"]["system"]
    total = 0.0
    for name in NAMES:
        for move in statistics[name].values():
            if isinstance(move, dict) and "constructed" in move:
                value = move["constructed"]
                total += sum(value) if isinstance(value, list) else value
    return round(total)


def tested_trials(case):
    """Return the number of translation and rotation trials that got an MBX energy difference.

    The classical force field tests each trial first, and MBX evaluates only a trial that passes this test.
    The text output gives the number of these trials for each move.
    """
    output, = (case / "output").glob("output*.txt")
    return sum(int(count) for count in re.findall(r"^\w+ +tested: +(\d+) ", output.read_text(encoding="utf-8"),
                                                   re.MULTILINE))


def require_same(a, b, label):
    assert a.counts == b.counts, (label, a.counts, b.counts)
    assert a.coordinates == b.coordinates, label
    for key in EXACT:
        assert a.report[key] == b.report[key], (label, key)


def require_close(a, b, label, rel_tol, abs_tol):
    """Compare two JSON values. Each pair of numbers must agree in the given tolerances."""
    if isinstance(a, dict):
        assert isinstance(b, dict) and a.keys() == b.keys(), label
        for key in a:
            require_close(a[key], b[key], f"{label}/{key}", rel_tol, abs_tol)
    elif isinstance(a, list):
        assert isinstance(b, list) and len(a) == len(b), label
        for index, (x, y) in enumerate(zip(a, b)):
            require_close(x, y, f"{label}/{index}", rel_tol, abs_tol)
    elif isinstance(a, bool) or not isinstance(a, (int, float)):
        assert a == b, (label, a, b)
    else:
        assert math.isclose(a, b, rel_tol=rel_tol, abs_tol=abs_tol), (label, a, b)


def require_close_energies(a, b, label):
    """Compare the energies of two runs that use a different sequence of MBX evaluations for the same states.

    A reused energy comes from the evaluation of the trial state, and a run without reuse evaluates the state
    again. RASPA keeps the MBX systems between evaluations and gives them the new coordinates, so the two
    evaluations can use systems with a different history. The two energies can thus differ by a round-off error,
    and the code does not make them exactly equal. The tolerances apply in the unit of each reported value.
    """
    for key in FINAL:
        require_close(a.report[key], b.report[key], f"{label}: {key}", 1e-9, 1e-6)
    # The running energy is a sum of energy differences, and each difference can contain a round-off error.
    # The limit is the limit that verify_bulk_mixture.py uses for accumulated energies.
    require_close(a.report["runningEnergies"], b.report["runningEnergies"], f"{label}: runningEnergies", 1e-8, 1e-5)


def check(binary, root):
    build(root)

    # (a) Without the option and without the environment variable, RASPA reuses the energy of a known state.
    default = execute(binary, root, "default")
    trials = tested_trials(root / "default")
    assert 0 < trials <= constructed_trials(default.report), (trials, default.report["MCMoveStatistics"])
    assert default.status["useMBX"] is True and REUSE not in default.status, default.status
    # (the one evaluation without mutual induction is the direct polarization of the final report)
    assert default.counts["surrogate_calls"] == 1 and default.counts["surrogate_hits"] == 0, default.counts
    # Each trial move that MBX tests needs the energy of the old state and of the trial state. The old state is a
    # known state.
    assert default.counts["exact_hits"] >= trials, (default.counts, trials)
    # MBX computes the first state and each tested trial state. At the end of the run, the drift check and the raw
    # MBX terms calculate the final state again without the stored energy. The upper limit permits two more
    # evaluations.
    assert trials + 3 <= default.counts["exact_calls"] <= trials + 5, (default.counts, trials)

    off = execute(binary, root, "reuse-off")
    assert off.status[REUSE] is False, off.status
    assert off.counts["exact_hits"] == 0 and off.counts["surrogate_calls"] == 1, off.counts
    # Each reused energy of the default run is one MBX evaluation in the run without reuse.
    assert off.counts["exact_calls"] == default.counts["exact_calls"] + default.counts["exact_hits"], \
        (off.counts, default.counts)
    assert off.coordinates == default.coordinates
    assert off.report["MCMoveStatistics"] == default.report["MCMoveStatistics"]
    require_close_energies(default, off, "default and reuse-off")

    # (b) RASPA_MBX_OLD_CACHE=0 sets the reuse to off when simulation.json does not contain the option.
    env_off = execute(binary, root, "env-off")
    assert REUSE not in env_off.status, env_off.status
    assert env_off.counts["exact_hits"] == 0, env_off.counts
    require_same(env_off, off, "RASPA_MBX_OLD_CACHE=0 and MBXReuseStateEnergy=false")
    # The option of simulation.json has priority over the environment variable.
    explicit = execute(binary, root, "explicit-on-env-off")
    assert explicit.status[REUSE] is True, explicit.status
    require_same(explicit, default, "MBXReuseStateEnergy=true with RASPA_MBX_OLD_CACHE=0 and the default")
    # The value in a binary restart file has priority over the default. This continuation does not give the option.
    resumed = execute(binary, root, "reuse-off-resumed")
    assert resumed.counts["exact_hits"] == 0 and resumed.counts["exact_calls"] > 0, resumed.counts
    assert resumed.coordinates == off.coordinates
    require_close_energies(resumed, off, "reuse-off and its continuation")

    # (c) A PME value of simulation.json gives the same run as the same value in the settings file.
    pme_input = execute(binary, root, "pme-input")
    pme_direct = execute(binary, root, "pme-direct")
    for input_key, _, value in PME:
        assert pme_input.status[input_key] == value, (input_key, pme_input.status)
        assert input_key not in pme_direct.status and input_key not in default.status, input_key
    require_same(pme_input, pme_direct, "PME values in simulation.json and in the settings file")
    # The PME values change the energies. The equality above is thus a result of the values of simulation.json.
    assert pme_direct.report[RAW] != default.report[RAW], pme_direct.report[RAW]

    # (d) RASPA refuses wrong PME input and gives the name of the key.
    for label, spec in CASES.items():
        if "error" in spec and "checkpoint" not in spec:
            execute(binary, root, label)

    # (e) A continued run keeps the PME settings of the binary restart file.
    same = execute(binary, root, "restart-same")
    omitted = execute(binary, root, "restart-omitted")
    # The settings file of "restart-omitted" has other PME values than the restart file. The values of the
    # restart file apply, because the two continuations are equal.
    require_same(omitted, same, "continuation with and without the PME values")
    assert same.counts["exact_hits"] > 0, same.counts
    assert same.coordinates == pme_input.coordinates
    # A continuation starts with an empty memo. Its first energy is thus a new evaluation of the same state.
    require_close_energies(same, pme_input, "pme-input and its continuation")
    # RASPA refuses a PME value that is different from the value in the restart file.
    for label in ("restart-different-alpha", "restart-different-order"):
        execute(binary, root, label)

    result = dict(tested_trials=trials,
                  counts={label: run.counts for label, run in (("default", default), ("reuse-off", off),
                                                                ("pme-input", pme_input), ("restart-same", same))},
                  refused_cases=sum("error" in spec for spec in CASES.values()))
    write(root / "result.json", result)
    print(json.dumps(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, nargs="?", help="the raspa3 executable")
    parser.add_argument("--output", type=Path, help="preserve the cases in a new directory")
    parser.add_argument("--inputs-only", action="store_true",
                        help="write and check the input files of each case, and start no run")
    args = parser.parse_args()
    if args.inputs_only:
        def action(root):
            build(root)
            print(f"{check_inputs(root)} cases written and checked in {root}")
    else:
        if args.binary is None:
            parser.error("the raspa3 executable is necessary without --inputs-only")
        binary = args.binary.resolve(strict=True)

        def action(root):
            check(binary, root)
    if args.output:
        args.output.mkdir(parents=True)
        action(args.output.resolve())
    else:
        with tempfile.TemporaryDirectory() as work:
            action(Path(work))
