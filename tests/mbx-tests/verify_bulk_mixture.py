"""Native bulk and mixture checks with rigid MB-pol water and MB-nrg CO2."""
import argparse
import csv
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from verify_block_waste_recycling import cache_counts, read, write


EXAMPLES = Path(__file__).resolve().parents[2] / "examples/raspa3_mbx"
WATER = EXAMPLES / "5_water_npt"
CO2 = EXAMPLES / "6_gcmc_co2_mg_mof74"
HOST = """data_test
_symmetry_space_group_name_H-M 'P 1'
_symmetry_Int_Tables_number 1
_cell_length_a 28
_cell_length_b 28
_cell_length_c 28
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_charge
Mg1 Mg 0.25 0.25 0.25 0.8
O1 O 0.75 0.75 0.75 -0.8
"""


def prepare(case, names, host, volume, cached, block, exchange):
    case.mkdir()
    ff = read(CO2 / "force_field.json")
    water_ff = read(WATER / "force_field.json")
    for key in ("PseudoAtoms", "SelfInteractions"):
        # The CO2 example also contains water proposal sites in some revisions.
        water_types = {entry["name"] for entry in water_ff[key]}
        ff[key] = [entry for entry in ff[key] if entry["name"] not in water_types] + water_ff[key]
    write(case / "force_field.json", ff)
    shutil.copyfile(WATER / "mbx.json", case / "mbx.json")
    system = dict(Type="Box", BoxLengths=[28.0] * 3)
    if host:
        (case / "ChargedPair.cif").write_text(HOST, encoding="utf-8")
        system = dict(Type="Framework", Name="ChargedPair", NumberOfUnitCells=[1, 1, 1],
                      UseChargesFrom="CIF_File")
    system.update(ChargeMethod="Ewald", ExternalTemperature=298.0, ExternalPressure=1e5,
                  RestartFileName="start.json", VolumeMoveProbability=volume,
                  UseMBX=True, MBXSettingsFile="mbx.json", MBXCBMCBlockLength=block,
                  MBXCacheFrameworkField=cached, MBXReuseStateEnergy=cached,
                  MBXReuseFrameworkSiteFields=cached, MBXBlockWasteRecycling=bool(block),
                  TrackMBXInductionFraction=True, PrintEnergyTerms=False)
    # Put two water molecules and one CO2 well away from the charged framework.
    centers = {"h2o": [(10., 10., 11.), (13.5, 10., 11.)], "co2": [(15., 14., 13.)]}
    components = []
    coordinates = {}
    for name in names:
        src = WATER if name == "h2o" else CO2
        shutil.copyfile(src / f"{name}.json", case / f"{name}.json")
        atoms = read(case / f"{name}.json")["pseudoAtoms"]
        origin = atoms[0][1]
        coordinates[name] = [[center[k] + xyz[k] - origin[k] for k in range(3)]
                             for center in centers[name] for _, xyz in atoms]
        components.append(dict(Name=name, MoleculeDefinition=".", CreateNumberOfMolecules=0,
                               MolFraction=1.0 / len(names), FugacityCoefficient=1.0,
                               TranslationProbability=1.0, RotationProbability=1.0,
                               ReinsertionProbability=0.0, SwapProbability=2.0 if exchange else 0.0))
    write(case / "start.json", coordinates)
    deck = dict(SimulationType="MonteCarlo", ForceField=".", RandomSeed=7312,
                NumberOfInitializationCycles=0, NumberOfEquilibrationCycles=0, NumberOfProductionCycles=6,
                PrintEvery=1, WriteRestartEvery=6, Systems=[system], Components=components)
    if (exchange or volume) and cached:
        deck["WriteBinaryRestartEvery"] = 4
    write(case / "simulation.json", deck)
    return deck


def run(binary, case, expect_error=False):
    env = {k: v for k, v in os.environ.items() if not k.startswith("RASPA_MBX_")}
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               RASPA_MBX_STEPS_PER_CYCLE="8", RASPA_MBX_TRACE_BLOCKS="1", RASPA_MBX_CACHE_STATS="1")
    result = subprocess.run([binary], cwd=case, env=env, capture_output=True, text=True)
    (case / "native.log").write_text(result.stdout)
    (case / "stderr.log").write_text(result.stderr)
    if expect_error:
        assert result.returncode, case
        return result.stderr + result.stdout
    assert result.returncode == 0, (case, result.stderr[-3000:])
    report, = (case / "output").glob("output*.json")
    restart, = (case / "output").glob("restart*.json")
    return read(report)["output"], read(restart)


def close(a, b):
    assert math.isclose(a, b, rel_tol=1e-8, abs_tol=1e-5), (a, b)


def compare_pair(binary, root, label, names, *, host=False, volume=0., exchange=False):
    reports = []
    for cached in (False, True):
        case = root / f"{label}-{'cached' if cached else 'explicit'}"
        prepare(case, names, host, volume, cached, 3, exchange)
        report, coords = run(binary, case)
        data = cache_counts(case)
        assert data["surrogate_calls"] and data["exact_calls"], data
        if cached:
            assert data["exact_hits"] + data["surrogate_hits"] > 0, data
            if host:
                assert data["host_calls"] and data["site_hits"] and data["host_builds"], data
            else:
                assert data["host_calls"] == data["site_hits"] == data["host_builds"] == 0, data
        else:
            assert data["exact_hits"] == data["surrogate_hits"] == data["host_calls"] == 0, data
        close(report["drift"]["Total potential energy [K]"], 0.)
        assert report["MBXInductionFraction"]["samples"] == 6
        clock = report["MBXBlockClock"]
        assert clock["completedBlocks"] > 0
        assert clock["selectedMoves"] == 3 * clock["completedBlocks"] + clock["pendingAttempts"] + clock["fullVolumeAttempts"]
        wr = report["MBXBlockWasteRecycling"]
        assert wr["completedBlockSamples"] == clock["completedBlocks"]
        per = wr["perComponent"]
        assert [(c["componentId"], c["name"]) for c in per] == list(enumerate(names)), per
        loading = "meanLoading [molecules/simulation box]"
        close(sum(c[loading] for c in per), wr[loading])
        if len(names) > 1:
            sums = [0.0] * len(names)
            seen = set()
            changes = 0
            with (case / "native.log").open() as stream:
                for row in csv.reader(stream):
                    if not row or row[0] != "MBX_BLOCK_WR_COMPONENT":
                        continue
                    index, species, old, trial = map(int, row[1:5])
                    alpha = float(row[5])
                    assert 0.0 <= alpha <= 1.0 and (index, species) not in seen
                    seen.add((index, species))
                    changes += old != trial and alpha > 0.
                    sums[species] += (1.0 - alpha) * old + alpha * trial
            assert seen == {(n, i) for n in range(clock["completedBlocks"]) for i in range(len(names))}
            if exchange:
                assert changes > 0, "all component proposals had unchanged populations"
            for i, value in enumerate(sums):
                close(value / clock["completedBlocks"], per[i][loading])
        for c in per:
            if c["name"] == "h2o" and not exchange:
                close(c[loading], 2.)
            elif not exchange:
                close(c[loading], 1.)
        statistics = report["MCMoveStatistics"]["system"]
        for name in names:
            assert any(v.get("all", 0) for v in statistics[name].values() if isinstance(v, dict)), statistics[name]
        if volume:
            volume_stats = statistics["system"]["Volume change"]
            assert volume_stats["all"] == clock["fullVolumeAttempts"] and volume_stats["accepted"] > 0, volume_stats
        if exchange:
            assert all(statistics[n]["Swap (CBMC)"]["all"] > 0 for n in names)
            assert any(sum(statistics[n]["Swap (CBMC)"]["accepted"]) > 0 for n in names)
        reports.append((report, coords))

    (ref, ref_coords), (fast, fast_coords) = reports
    assert ref_coords == fast_coords and ref["MCMoveStatistics"] == fast["MCMoveStatistics"], label
    for key, value in ref["mbxRawEnergyTerms [kcal/mol]"].items():
        close(value, fast["mbxRawEnergyTerms [kcal/mol]"][key])
    close(ref["recomputedEnergies"]["Total potential energy [K]"],
          fast["recomputedEnergies"]["Total potential energy [K]"])
    close(ref["MBXBlockWasteRecycling"][loading], fast["MBXBlockWasteRecycling"][loading])
    close(ref["MBXBlockWasteRecycling"]["meanPotentialEnergy [internal energy units]"],
          fast["MBXBlockWasteRecycling"]["meanPotentialEnergy [internal energy units]"])


def check_restart(binary, root, label, names, *, volume=0., host=False, exchange=False):
    # Resume the checkpoint after cycle four. The last molecular block is partial
    # in both runs; the bulk box has also changed through accepted volume moves.
    base = root / f"{label}-cached"
    resume = root / f"{label}-resumed"
    deck = prepare(resume, names, host, volume, True, 3, exchange)
    shutil.copyfile(base / "restart_data.bin", resume / "input.bin")
    deck.update(RestartFromBinaryFile=True, BinaryRestartFileName="input.bin", RandomSeed=92)
    write(resume / "simulation.json", deck)
    continued, continued_coords = run(binary, resume)
    output, = (base / "output").glob("output*.json")
    snapshot, = (base / "output").glob("restart*.json")
    full = read(output)["output"]
    assert continued_coords == read(snapshot)
    assert continued["MBXBlockClock"] == full["MBXBlockClock"]
    assert continued["MBXBlockWasteRecycling"] == full["MBXBlockWasteRecycling"]
    traces = [(path / "native.log").read_text().splitlines() for path in (base, resume)]
    clocks = [row.split(",")[1:] for row in traces[0] if row.startswith("MBX_BLOCK_CLOCK,")]
    cycle, _, attempts, _, completed, pending = map(int, clocks[3])
    assert cycle == 3 and pending > 0
    if volume:
        assert 0 < attempts - 3 * completed - pending < full["MBXBlockClock"]["fullVolumeAttempts"]
    full_blocks, suffix = [[s for s in lines if s.startswith("MBX_BLOCK,")] for lines in traces]
    assert suffix and suffix == full_blocks[completed:]


def check(binary, root):
    compare_pair(binary, root, "water-nvt", ["h2o"])
    compare_pair(binary, root, "mixture-npt", ["co2", "h2o"], volume=0.7)
    compare_pair(binary, root, "mixture-adsorption", ["h2o", "co2"], host=True, exchange=True)
    check_restart(binary, root, "mixture-adsorption", ["h2o", "co2"], host=True, exchange=True)
    check_restart(binary, root, "mixture-npt", ["co2", "h2o"], volume=0.7)

    bad = root / "unsupported-widom"
    deck = prepare(bad, ["co2", "h2o"], False, 0., True, 3, False)
    deck["Components"][1]["WidomProbability"] = 1.
    write(bad / "simulation.json", deck)
    assert "block" in run(binary, bad, expect_error=True).lower()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--output", type=Path, help="preserve the cases in a new directory")
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
    if args.output:
        args.output.mkdir(parents=True)
        check(binary, args.output.resolve())
    else:
        with tempfile.TemporaryDirectory() as work:
            check(binary, Path(work))
