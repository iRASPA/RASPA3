"""Small neutral, fixed-N regression cases for MBX mixture acceleration.

python3 tests/mbx-tests/check_mixed_energy.py /path/to/raspa3 /new/output --pcg

Compare only like-for-like MC steps (the molecular target and seed are fixed).
The ions use MBX monomer IDs from examples/PEFs/012, 013 and 026 of MBX
0e01b75. Explicit zero ion Lennard-Jones values belong to this direct-target
regression fixture only. No DA, CBMC or prescribed salt solution thermodynamics.
"""
import argparse
import csv
import hashlib
import math
import os
from pathlib import Path
import subprocess

from verify_block_waste_recycling import read, write
from verify_bulk_mixture import prepare

# RASPA units from src/foundationkit/units.ixx and units.cpp. The accepted
# energies CSV is in internal units. mbxRawEnergyTerms is already in kcal/mol.
KCAL = 1.6605402e-27 * (1e-10 / 1e-12)**2 * 6.0221419947e23 / 4184.
ION = {"li+": ("Li", 6.941, 1.), "na+": ("Na", 22.989769, 1.), "cl-": ("Cl", 35.453, -1.)}
MODES = ("native", "cache", "cuda", "pips", "grad", "pcg")
ENERGY_FIELDS = ("E_diff", "mbx_tot", "E2b", "E3b", "E4b", "Edisp", "Eelec_perm", "Eelec_ind")


def fixture(case, model, mode, seed, dipole_tolerance):
    # 28 Å cubic cell. A 3.5 Å water pair straddles a cation (2.58 Å to
    # either oxygen). The distant counterion neutralizes the periodic box.
    # With only two waters, every water-containing trimer is heteromolecular.
    names = ["h2o", "co2"] if model == "co2" else ["h2o"]
    deck = prepare(case, names, host=False, volume=0., cached=False, block=0, exchange=False)
    xyz, ff = (read(case / name) for name in ("start.json", "force_field.json"))
    ff.update(TailCorrections=False, CutOffVDW=10., CutOffCoulomb=10.)
    if model == "co2":
        # Ensure a native water trimer as well as interspecies dimers.
        xyz["h2o"].extend([[x + 1.75, y - 2.9, z] for x, y, z in xyz["h2o"][:3]])
    else:
        for name, center in ((model + "+", [11.75, 11.9, 11.]), ("cl-", [22., 21., 22.])):
            element, mass, charge = ION[name]
            site = "ion" + element
            ff["PseudoAtoms"].append(dict(name=site, framework=False, element=element,
                                          print_to_output=True, print_as=element, mass=mass, charge=charge))
            ff["SelfInteractions"].append(dict(name=site, type="none", parameters=[]))
            write(case / (name + ".json"), dict(Type="rigid", pseudoAtoms=[[site, [0., 0., 0.]]]))
            xyz[name] = [center]
            deck["Components"].append(dict(deck["Components"][0], Name=name, RotationProbability=0.))
    for c in deck["Components"]:
        c["MolFraction"] = 1. / len(deck["Components"])
    write(case / "start.json", xyz)
    write(case / "force_field.json", ff)
    settings = read(case / "mbx.json")
    settings["MBX"].update(realspace_cutoff=9., threebody_cutoff=5., dipole_method="cg", dipole_tolerance=dipole_tolerance)
    write(case / "mbx.json", settings)
    deck.update(RandomSeed=seed, NumberOfProductionCycles=4, NumberOfBlocks=4, PrintEvery=1,
                WriteRestartEvery=4, WriteBinaryRestartEvery=0)
    system = deck["Systems"][0]
    device = mode not in ("native", "cache")
    system.update(MBXAcceleration="Auto", MBXDevice="CUDA" if device else "CPU",
                  MBXLocalUpdates=mode != "native", MBXMixtureClusterCache=mode != "native",
                  MBXGPUGeneratedPIPs=mode in ("pips", "grad", "pcg"),
                  MBXGPUGeneratedPIPGradients=mode in ("grad", "pcg"),
                  MBXMolecularPCG=mode == "pcg", MBXReuseStateEnergy=False,
                  MBXPerformanceSummary=True, MBXDelayedAcceptance=False, PrintEnergyTerms=True)
    write(case / "simulation.json", deck)


def execute(binary, case, steps):
    env = {k: v for k, v in os.environ.items() if not k.startswith(("RASPA_MBX_", "MBX_GPU_"))}
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", RASPA_DIR=str(case),
               RASPA_MBX_CACHE_STATS="1", RASPA_MBX_STEPS_PER_CYCLE=str(steps))
    if read(case / "simulation.json")["Systems"][0]["MBXDevice"] == "CUDA":
        env.update(MBX_GPU_ELECTROSTATICS="1", MBX_GPU_FRAMEWORK_FIELD="1")
    with (case / "run.log").open("wb") as log:
        subprocess.run([str(binary)], cwd=case, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)


def readback(case):
    directory = case / "output"
    data = read(next(directory.glob("output*.json")))
    status = data["output"]
    terms = status["mbxRawEnergyTerms [kcal/mol]"]
    pressure = data["properties"]["averagePressure"]["averagePressureTensor"]["mean"]
    values = [x for row in pressure for x in row]
    state = next(directory.glob("restart*.json"))
    with (directory / "energy_terms.s0.csv").open(newline="") as stream:
        moves = list(csv.DictReader(stream))
    if not moves or len(values) != 9 or not all(map(math.isfinite, values + list(terms.values()))):
        raise ValueError("Missing accepted moves, energy terms or 3x3 pressure tensor")
    history = [[float(m[k]) * KCAL for k in ENERGY_FIELDS] for m in moves]
    if not all(math.isfinite(v) for row in history for v in row):
        raise ValueError("Nonfinite accepted energy record")
    # Include rejected/failed attempts in the per-component totals. The CSV
    # independently checks the chronological sequence of accepted moves.
    counts = {owner: {move: {k: item[k] for k in ("all", "total", "constructed", "accepted")}
                      for move, item in stats.items() if isinstance(item, dict) and item.get("all")}
              for owner, stats in status["MCMoveStatistics"]["system"].items() if isinstance(stats, dict)}
    if not any(counts.values()):
        raise ValueError("No move counts in output")
    return dict(terms=terms, pressure=values, moves=counts,
                restart=read(state), sha256=hashlib.sha256(state.read_bytes()).hexdigest(),
                events=[(m["type"], m["component"], m["N"]) for m in moves], history=history,
                counters=status["MBXMCExecution"].get("MBXNativeClusterTotals", {}))


def compare(ref, run, args, model, mode):
    events = ref["events"] == run["events"]
    pressure = max(abs(x-y) for x, y in zip(ref["pressure"], run["pressure"]))
    components = {k: run["terms"][k] - v for k, v in ref["terms"].items()}
    # directPolarization and mutualInduction sum to inducedElectrostatics.
    total = math.fsum(v for k, v in components.items() if k not in ("directPolarization", "mutualInduction"))
    diffs = [[abs(a-b) for a, b in zip(x, y)] for x, y in zip(ref["history"], run["history"])] if events else []
    summary = dict(model=model, mode=mode, restart_sha256=run["sha256"],
                   restart_matches=ref["restart"] == run["restart"], accepted_events_match=events,
                   moves_and_acceptance_counts_match=ref["moves"] == run["moves"],
                   moves=run["moves"], accepted=len(run["events"]),
                   delta_terms_kcal_mol=components, delta_total_kcal_mol=total,
                   max_accepted_deltaU_error_kcal_mol=max((d[0] for d in diffs), default=None),
                   max_accepted_record_error_kcal_mol=max((max(d) for d in diffs), default=None),
                   max_pressure_tensor_error_Pa=pressure, counters=run["counters"])
    tolerance = args.pcg_atol if mode == "pcg" else args.atol
    failures = []
    if not summary["moves_and_acceptance_counts_match"]:
        failures.append("attempted, constructed or accepted counts")
    if not (summary["restart_matches"] and events):
        failures.append("restart coordinates or accepted event sequence")
    if max(abs(total), *(abs(v) for v in components.values()),
           summary["max_accepted_record_error_kcal_mol"] or 0.) > tolerance:
        failures.append("energy")
    if pressure > args.pressure_atol:
        failures.append("pressure tensor")
    counts = run["counters"]
    if mode != "native" and not any(counts.get("reused_2b_3b", [])):
        failures.append("no reused clusters")
    if mode in ("native", "cache", "cuda") and any(counts.get("generated_2b_3b", [])):
        failures.append("unexpected generated PIPs")
    if mode not in ("grad", "pcg") and counts.get("generated_gradient_calls"):
        failures.append("unexpected generated gradients")
    if mode != "pcg" and counts.get("mixed_pcg_calls"):
        failures.append("unexpected molecular PCG")
    if mode in ("pips", "grad", "pcg"):
        generated = counts.get("generated_2b_3b", [0, 0])
        if not generated[0] or (model != "co2" and not generated[1]):
            failures.append("expected CUDA polynomial kernels did not run")
    if mode in ("grad", "pcg") and not counts.get("generated_gradient_calls"):
        failures.append("no generated gradients")
    if mode == "pcg" and (not counts.get("mixed_pcg_calls") or not counts.get("mixed_pcg_gpu_matvecs")):
        failures.append("no molecular PCG solves or GPU matvecs")
    summary["failures"] = failures
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, nargs="?")
    parser.add_argument("output", type=Path)
    parser.add_argument("--seed", type=int, default=2026120709)
    parser.add_argument("--models", nargs="+", choices=("li", "na", "co2"), default=["li", "na", "co2"])
    parser.add_argument("--steps", type=int, default=12, help="attempts per cycle")
    parser.add_argument("--atol", type=float, default=1e-10, help="energy tolerance in kcal/mol")
    parser.add_argument("--dipole-tolerance", type=float, default=1e-26,
                        help="same squared residual target for native CG and molecular PCG")
    parser.add_argument("--pcg-atol", type=float, default=1e-10, help="PCG energy tolerance in kcal/mol")
    parser.add_argument("--pressure-atol", type=float, default=0.05, help="pressure tensor tolerance in Pa")
    parser.add_argument("--pcg", action="store_true", help="also test the CUDA molecular PCG solver")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--prepare-only", action="store_true")
    group.add_argument("--check-only", action="store_true")
    parser.add_argument("--cpu-only", action="store_true")
    args = parser.parse_args()
    if not (args.prepare_only or args.check_only) and args.binary is None:
        parser.error("binary is required unless --prepare-only or --check-only is set")
    if args.pcg and args.cpu_only:
        parser.error("--pcg requires the CUDA modes")
    modes = MODES[:2] if args.cpu_only else (MODES if args.pcg else MODES[:-1])
    root = args.output.resolve()
    if not args.check_only:
        root.mkdir(parents=True, exist_ok=False)
    rows = []
    for model in args.models:
        ref = None
        for mode in modes:
            case = root / model / mode
            if not args.check_only:
                case.parent.mkdir(exist_ok=True)
                fixture(case, model, mode, args.seed, args.dipole_tolerance)
            if args.prepare_only:
                continue
            try:
                if not args.check_only:
                    execute(args.binary.resolve(), case, args.steps)
                result = readback(case)
                if mode == "native":
                    ref = result
                if ref is None:
                    raise ValueError("native reference unavailable")
                row = compare(ref, result, args, model, mode)
            except (OSError, ValueError, StopIteration, KeyError, TypeError, subprocess.CalledProcessError) as exc:
                row = dict(model=model, mode=mode, failures=[repr(exc)], case=str(case))
            rows.append(row)
            write(root / "comparison.json", rows)
            print(model, mode, row["failures"] or "OK", row.get("max_accepted_deltaU_error_kcal_mol"),
                  row.get("max_pressure_tensor_error_Pa"), row.get("counters"), flush=True)
    if any(row["failures"] for row in rows):
        raise SystemExit("Mixture checks failed. Inspect comparison.json and individual run.log files.")


if __name__ == "__main__":
    main()
