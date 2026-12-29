"""Exercise both CUDA CBMC components, CPU fallback and incomplete mixture input.

python3 tests/mbx-tests/check_mixed_cbmc.py /path/to/raspa3 /new/output
Use --prepare-only to generate the five decks without a CUDA device.
"""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import subprocess

from verify_block_waste_recycling import read, write
from verify_bulk_mixture import prepare


EXPECTED = {"off": set(), "auto": {"h2o", "co2"}, "partial": {"h2o"}}
ERRORS = {"missing-charge": "CBMC requires a charge on Cco2", "missing-pair": "Missing CBMC pair"}


def generate(root):
    root.mkdir(parents=True, exist_ok=False)
    for mode in (*EXPECTED, *ERRORS):
        case = root / mode
        deck = prepare(case, ["h2o", "co2"], host=False, volume=0., cached=True, block=0, exchange=False)
        deck.update(RandomSeed=2026120709, NumberOfProductionCycles=4, WriteRestartEvery=4)
        for component in deck["Components"]:
            component.update(TranslationProbability=0., RotationProbability=0., ReinsertionProbability=1.)
        system = deck["Systems"][0]
        system.update(MBXAcceleration="Auto", MBXDevice="CUDA", MBXPerformanceSummary=True,
                      PrintEnergyTerms=True, MBXDelayedAcceptance=False)
        if mode == "off":
            system.update(MBXGPUCBMCTrialEnergies=False, MBXParallelCO2CBMC=False)
        ff = read(case / "force_field.json")
        carbon = next(a for a in ff["PseudoAtoms"] if a["name"] == "Cco2")
        if mode == "partial":
            # The RASPA fallback element is carbon, but CUDA requires an explicit element.
            carbon.pop("element")
        if mode in ERRORS:
            # CO2 is only a background partner here. Its missing parameters still matter.
            deck["Components"][1].update(ReinsertionProbability=0., TranslationProbability=1.)
            if mode == "missing-charge":
                carbon.pop("charge")
            else:
                ff["SelfInteractions"] = [a for a in ff["SelfInteractions"] if a["name"] != "Cco2"]
        write(case / "force_field.json", ff)
        write(case / "simulation.json", deck)


def check(binary, root):
    reference = None
    for mode in (*EXPECTED, *ERRORS):
        case = root / mode
        env = {k: v for k, v in os.environ.items() if not k.startswith("RASPA_MBX_")}
        env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", RASPA_DIR=str(case),
                   MBX_GPU_ELECTROSTATICS="1", MBX_GPU_FRAMEWORK_FIELD="1",
                   RASPA_MBX_CACHE_STATS="1", RASPA_MBX_STEPS_PER_CYCLE="24",
                   RASPA_MBX_VERIFY_GPU_CBMC="1")
        log = case / "run.log"
        with log.open("wb") as stream:
            result = subprocess.run([str(binary)], cwd=case, env=env, stdout=stream, stderr=subprocess.STDOUT)
        trace = log.read_text(errors="replace")
        if mode in ERRORS:
            if not result.returncode or ERRORS[mode] not in trace:
                raise RuntimeError(f"{mode} expected {ERRORS[mode]!r}. See {log}")
            print("Rejected", mode)
            continue
        if result.returncode:
            raise RuntimeError(f"{mode} failed. See {log}")
        verified = re.findall(r"RASPA_GPU_CBMC_COMPONENT name=(\S+) verified=(\d+)", trace)
        seen = {name for name, count in verified if int(count)}
        if seen != EXPECTED[mode]:
            raise RuntimeError(f"{mode} verified components {seen}, expected {EXPECTED[mode]}. See {log}")
        output = case / "output"
        report = read(next(output.glob("output*.json")))["output"]
        if report["MBXMCExecution"]["MBXGPUCBMCTrialEnergies"] != bool(seen):
            raise RuntimeError(f"{mode} GPU trial flag does not match measured usage")
        terms = report["mbxRawEnergyTerms [kcal/mol]"]
        restart = read(next(output.glob("restart*.json")))
        with (output / "energy_terms.s0.csv").open(newline="") as records:
            events = [(r["type"], r["component"], r["N"]) for r in csv.DictReader(records)]
        if not events or not terms or not all(math.isfinite(x) for x in terms.values()):
            raise RuntimeError(f"{mode} missing accepted events or finite energy")
        if reference is None:
            reference = restart, events, terms
        if reference[:2] != (restart, events) or reference[2].keys() != terms.keys():
            raise RuntimeError(f"{mode} final state, accepted events or energy keys differ")
        error = max(abs(v - reference[2][k]) for k, v in terms.items())
        if error > 1e-10:
            raise RuntimeError(f"{mode} differs by {error} kcal/mol")
        print(mode, verified, len(events), "accepted events, max component error", error, "kcal/mol")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, nargs="?")
    parser.add_argument("output", type=Path)
    parser.add_argument("--prepare-only", action="store_true")
    args = parser.parse_args()
    if args.output is None or (not args.prepare_only and args.binary is None):
        parser.error("binary is required unless --prepare-only is set")
    generate(args.output.resolve())
    if not args.prepare_only:
        check(args.binary.resolve(), args.output.resolve())
