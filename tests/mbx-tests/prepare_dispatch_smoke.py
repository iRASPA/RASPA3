"""Prepare same-seed native and automatic CUDA dispatch fixtures without starting RASPA.

Run this script with DEST before running each case. Use DEST --check afterwards
to diagnose an absent CH4 potential, missing output or an unused cluster ledger.
"""
import argparse
import csv
from copy import deepcopy
from itertools import combinations
import math
from pathlib import Path
import shutil

from verify_block_waste_recycling import read, write
from verify_bulk_mixture import prepare


SEED = 2026120709
CYCLES = 4
AUTO = dict(MBXAcceleration="Auto", MBXDevice="CUDA", MBXLocalUpdates=True)


def methane(case, base, settings):
    """Six rigid methane molecules on the vertices of an octahedron in a 28 Å box."""
    case.mkdir()
    # MBX 1.4.0 bblock/sys_tools.cpp uses C,H,H,H,H. Freeze the first monomer
    # of examples/PEFs/040_ch4-ch4_mb-nrg_2bnb/python/input.xyz (angstrom).
    geometry = [(0.1713338779, 0.0402580564, 0.2343860323),
                (-0.0070796542, -0.8125863746, 0.8833225480),
                (0.5295486445, 0.8773662734, 0.8265597026),
                (0.9203628978, -0.2207373935, -0.5083610174),
                (-0.7529439533, 0.3158362319, -0.2656777218)]
    atoms = [["Cmet" if i == 0 else "Hmet", [x - y for x, y in zip(row, geometry[0])]]
             for i, row in enumerate(geometry)]
    write(case / "ch4.json", dict(Type="rigid", CriticalTemperature=190.564, CriticalPressure=4599200.0,
                                  AcentricFactor=0.01142, pseudoAtoms=atoms))
    # Fixed RASPA proposal sites. The energy and polarizability come from MBX.
    # The C-centred LJ parameters and critical constants follow the RASPA
    # parallel/1_parallel_tempering_methane_in_box example. Site charges use MBX.
    ff = dict(MixingRule="Lorentz-Berthelot", TruncationMethod="truncated", TailCorrections=False,
              PseudoAtoms=[], SelfInteractions=[])
    for name, element, mass, charge, lj in (
            ("Cmet", "C", 12.0107, -0.538573, [158.5, 3.72]),
            ("Hmet", "H", 1.008, 0.13464325, [0.0, 0.0])):
        ff["PseudoAtoms"].append(dict(name=name, framework=False, print_to_output=True, element=element,
                                      print_as=element, mass=mass, charge=charge))
        ff["SelfInteractions"].append(dict(name=name, type="lennard-jones", parameters=lj))
    write(case / "force_field.json", ff)
    centers = [[14.0 + (offset if axis == k else 0.0) for k in range(3)]
               for axis in range(3) for offset in (-2.9, 2.9)]
    cut = min(settings["MBX"][s] for s in ("twobody_cutoff", "threebody_cutoff"))
    if any(math.dist(a, b) >= cut for a, b in combinations(centers, 2)):
        raise ValueError("Initial methane centers must be inside both cluster cutoffs")
    write(case / "start.json", {"ch4": [[a + b for a, b in zip(center, xyz)]
                                        for center in centers for _, xyz in atoms]})
    write(case / "mbx.json", settings)
    deck = deepcopy(base)
    deck["Components"] = [dict(base["Components"][0], Name="ch4", MolFraction=1.0)]
    write(case / "simulation.json", deck)


def generate(dest):
    mixed, ch4 = (dest / name / str(SEED) for name in ("mixed", "methane"))
    for root in (mixed, ch4):
        root.mkdir(parents=True, exist_ok=True)
        for side in ("before", "after"):
            if (root / side).exists():
                raise FileExistsError(root / side)
    case = mixed / "before"
    deck = prepare(case, ["h2o", "co2"], host=False, volume=0.0, cached=False, block=0, exchange=False)
    deck.update(RandomSeed=SEED, NumberOfProductionCycles=CYCLES, WriteRestartEvery=CYCLES)
    system = deck["Systems"][0]
    # Do not mask automatic cache choices with the reference helper's overrides.
    for key in ("MBXReuseStateEnergy", "MBXCacheFrameworkField", "MBXReuseFrameworkSiteFields"):
        system.pop(key, None)
    system.update(PrintEnergyTerms=True, MBXPerformanceSummary=True, MBXDelayedAcceptance=False)
    write(case / "simulation.json", deck)
    settings = read(case / "mbx.json")
    settings["MBX"].update(realspace_cutoff=9.0, threebody_cutoff=6.5)
    write(case / "mbx.json", settings)
    methane(ch4 / "before", deck, settings)
    for root in (mixed, ch4):
        target = root / "after"
        shutil.copytree(root / "before", target)
        deck = read(target / "simulation.json")
        deck["Systems"][0].update(AUTO)
        write(target / "simulation.json", deck)


def check(dest):
    for label in ("methane", "mixed"):
        reference = None
        for side in ("before", "after"):
            case = dest / label / str(SEED) / side
            reports = list((case / "output").glob("output*.json"))
            restarts = list((case / "output").glob("restart*.json"))
            if len(reports) != 1 or len(restarts) != 1:
                hint = " Check installed MBX support for the five-atom ch4 monomer and ch4-ch4 PIP." if label == "methane" else ""
                raise RuntimeError(f"{case}: expected one report and one final restart. Inspect the run log.{hint}")
            output = read(reports[0])["output"]
            if label == "methane":
                pair = output["mbxRawEnergyTerms [kcal/mol]"]["twoBody (2B)"]
                if not math.isfinite(pair) or pair == 0:
                    raise RuntimeError(f"{case}: no finite nonzero CH4 2B energy. Check the installed ch4-ch4 PIP.")
            state = read(restarts[0])
            terms = output["mbxRawEnergyTerms [kcal/mol]"]
            with (case / "output" / "energy_terms.s0.csv").open(newline="") as records:
                events = [(row["type"], row["component"], row["N"]) for row in csv.DictReader(records)]
            if not events:
                raise RuntimeError(f"{case}: no accepted events to compare")
            if side == "before":
                reference = state, terms, events
            else:
                if reference[0] != state or reference[2] != events:
                    raise RuntimeError(f"{case}: final state or accepted event sequence changed")
                if terms.keys() != reference[1].keys() or not all(
                    math.isclose(reference[1][key], value, rel_tol=0.0, abs_tol=1e-10)
                    for key, value in terms.items()
                ):
                    raise RuntimeError(f"{case}: final MBX terms differ by more than 1e-10 kcal/mol")
                execution = output["MBXMCExecution"]
                if not execution["MBXUseGPUPME"] or execution["MBXLocalUpdatesNative"] != (label == "methane"):
                    raise RuntimeError(f"{case}: unexpected automatic dispatch")
                if label == "methane" and min(execution["MBXNativeClusterTotals"]["reused_2b_3b"]) <= 0:
                    raise RuntimeError(f"{case}: expected reused dimers and trimers. Check MBX 1.4.0 and exclusions.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--check", action="store_true", help="check completed runs without writing files")
    args = parser.parse_args()
    (check if args.check else generate)(args.dest)
