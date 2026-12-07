"""Check the production induction fraction against the retained endpoint energies."""
import math
from pathlib import Path
import re
import sys
import tempfile

from verify_block_waste_recycling import cache_counts, read, run


FIXTURE = Path(__file__).resolve().parents[2] / "examples/raspa3_mbx/6_gcmc_co2_mg_mof74"
KEY = "MBXInductionFraction"
SWITCH = "TrackMBXInductionFraction"


def assert_close(actual, expected):
    assert math.isclose(actual, expected, rel_tol=2e-11, abs_tol=2e-8), (actual, expected)


def check_block_run(binary, root):
    # The first report precedes block completion. The subsequent reports include
    # an outer rejection and repeated copies of the last retained state.
    controls = {"PrintEvery": 2}
    off = run(binary, FIXTURE, root / "off", enabled=True, simulation_options=controls,
              system_options={SWITCH: False})
    on = run(binary, FIXTURE, root / "on", enabled=True, simulation_options=controls)
    output, coordinates, blocks, wr = on
    assert KEY not in off[0]
    assert on[1:] == off[1:] and output["MCMoveStatistics"] == off[0]["MCMoveStatistics"]
    for counter in ("exact_calls", "surrogate_calls"):
        assert cache_counts(root / "on")[counter] == cache_counts(root / "off")[counter]

    clocks = [line.split(",")[1:] for line in (root / "on/native.log").read_text().splitlines()
              if line.startswith("MBX_BLOCK_CLOCK,")]
    # MBX_BLOCK logs exact induction for the old and proposed endpoint, the
    # actual accept/reject bit, and the retained total energy (all internal units).
    # MBX_BLOCK_WR also logs the exact total energy of the initial state.
    states = [(float(blocks[0][7]), float(wr[0][3]))]
    for b in blocks:
        states.append((float(b[8]) if int(b[11]) else float(b[7]), float(b[15])))
    reports = [(int(c[0]), int(c[4])) for c in clocks if int(c[0]) % controls["PrintEvery"] == 0]
    assert reports[0] == (0, 0)
    assert any(index and not int(blocks[index - 1][11]) and blocks[index - 1][7] != blocks[index - 1][8]
               for _, index in reports)
    pairs = [states[index] for _, index in reports]
    native, = (root / "on/output").glob("output*.json")
    to_kelvin = read(native)["initialization"]["units"]["Energy to Kelvin [-]"]
    induction = math.fsum(e for e, _ in pairs) * to_kelvin
    interaction = math.fsum(u for _, u in pairs) * to_kelvin
    fraction = output[KEY]
    assert (fraction["samples"], fraction["firstProductionCycle"], fraction["lastProductionCycle"]) == (
        len(reports), reports[0][0], reports[-1][0])
    assert_close(fraction["sumInduction [K]"], induction)
    assert_close(fraction["sumInteractionEnergy [K]"], interaction)
    assert_close(fraction["percent"], 100 * induction / interaction)

    logfile, = (root / "on/output").glob("output*.txt")
    text = logfile.read_text(encoding="utf-8")
    data = re.findall(r"^MBX induction \[K\]: (\S+)  interaction energy \[K\]: (\S+)  "
                      r"cumulative share \[%\]: (\S+)  samples: (\d+)$", text, re.MULTILINE)
    cycles = [int(c) for c in re.findall(r"^Current cycle: (\d+) out of \d+", text, re.MULTILINE)]
    assert cycles == [c for c, _ in reports] and len(data) == len(reports)
    running_induction = running_interaction = 0.0
    for index, (logged, (e, u)) in enumerate(zip(data, pairs), start=1):
        running_induction += e
        running_interaction += u
        assert int(logged[3]) == index
        assert_close(float(logged[0]), e * to_kelvin)
        assert_close(float(logged[1]), u * to_kelvin)
        if running_interaction:
            assert_close(float(logged[2]), 100 * running_induction / running_interaction)
        else:
            assert logged[2] == "undefined"

    # At cycle 18 six selections of a seven-move proposal are in progress.
    resume = run(binary, FIXTURE, root / "resume", enabled=True, simulation_options=controls,
                 checkpoint=root / "on/restart_data.bin")
    assert resume[0][KEY] == fraction and resume[1] == coordinates and resume[2] == blocks[12:]


def check_ordinary_run(binary, root):
    # One production sample lets us independently check both sums against a
    # fresh native energy recomputation and MBX's raw induction in kcal/mol.
    settings = {"MBXCBMCBlockLength": 0, SWITCH: True}
    output, _, _, _ = run(binary, FIXTURE, root / "ordinary", system_options=settings, cycles=1)
    fraction = output[KEY]
    assert (fraction["samples"], fraction["firstProductionCycle"], fraction["lastProductionCycle"]) == (1, 0, 0)
    raw = output["mbxRawEnergyTerms [kcal/mol]"]["inducedElectrostatics"]
    assert_close(fraction["sumInduction [K]"], raw * 4184.0 / 8.314464919)
    total = output["recomputedEnergies"]["Total potential energy [K]"]
    assert_close(fraction["sumInteractionEnergy [K]"], total)
    assert_close(fraction["percent"], 100 * fraction["sumInduction [K]"] / total)


def check_empty_run(binary, root):
    components = read(FIXTURE / "simulation.json")["Components"]
    components[0].update(TranslationProbability=1.0, RotationProbability=0.0,
                         SwapProbability=0.0, ReinsertionProbability=0.0)
    output, _, _, _ = run(binary, FIXTURE, root / "empty", cycles=3, initial_molecules=0,
                          simulation_options={"Components": components, "PrintEvery": 1})
    fraction = output[KEY]
    assert fraction["samples"] == 3 and fraction["sumInduction [K]"] == 0.0
    assert fraction["sumInteractionEnergy [K]"] == 0.0 and fraction["percent"] is None


if __name__ == "__main__":
    binary = Path(sys.argv[1]).resolve(strict=True)
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        check_block_run(binary, root)
        check_ordinary_run(binary, root)
        check_empty_run(binary, root)
