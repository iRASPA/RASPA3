"""Check a single-component, restart-based CO2 framework Auto replay with the CO2 3B polynomial excluded.

Use identical local inputs for reference and candidate with RASPA_MBX_TRACE_GCMC=1,
PrintEnergyTerms, MBXPerformanceSummary and a final coordinate restart. Supply
absolute tolerances in kcal/mol appropriate to the induction convergence setting.
"""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

# RASPA internal energy units to kcal/mol, as in verify_co2_polarization_off.py.
UNIT = 1.6605402e-27 * 100**2 * 6.0221419947e23 / 4184.0


def check(ok, message):
    if not ok:
        raise ValueError(message)


def records(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def data(path, candidate):
    deck = json.loads((path / "simulation.json").read_bytes())
    system, = deck["Systems"]
    settings = json.loads((path / system["MBXSettingsFile"]).read_bytes())["MBX"]
    check(system["UseMBX"] and system["MBXAcceleration"] == "Auto", "Expected MBX Auto")
    check(system["MBXDelayedAcceptance"] and system["MBXDevice"] == "CUDA", "Expected DA on CUDA")
    check(["co2"] * 3 in settings["ignore_3b_poly"] and ["co2"] * 2 not in settings.get("ignore_2b_poly", []),
          "Expected an excluded CO2 trimer and an active dimer")
    report, = (path / "output").glob("output_*.json")
    restart, = (path / "output").glob("restart*.json")
    output = json.loads(report.read_bytes())["output"]
    summary = output["MBXPerformanceSummary"]
    check(summary["cycles"] == deck["NumberOfProductionCycles"] and summary["closure"]["valid"],
          "Incomplete production summary")
    raw = output["mbxRawEnergyTerms [kcal/mol]"]
    check(raw["threeBody (3B)"] == 0 and math.isfinite(raw["inducedElectrostatics"])
          and raw["inducedElectrostatics"] != 0, "Expected polarized CO2 without 3B")
    if candidate:
        counts = summary["gpu_and_cache"]
        for key in ("gpu_pme_calls", "gpu_framework_calls", "pair_gpu_updates", "monitored_scf_solves"):
            check(counts[key] > 0, f"No {key}")
        for key in ("gpu_framework_fallbacks", "pair_fallbacks", "co2_cluster_updates", "co2_cluster_rebuilds"):
            check(counts[key] == 0, f"Unexpected {key}")
    trace = records(path / "mbx_gcmc_trace.csv")
    accepted = records(path / "output" / "energy_terms.s0.csv")
    check(sum(t["phase"] == "production" for t in trace) == summary["selected_mc_steps_all_systems"],
          "Incomplete production trace")
    check(sum(t["accepted"] == "1" for t in trace) == len(accepted) > 0, "Incomplete accepted-energy log")
    check(all(float(t["E3b"]) == 0 for t in accepted), "Excluded trimer contributed to an accepted state")
    return deck, settings, trace, accepted, restart.read_bytes()


def compare(reference, candidate, delta_atol, energy_atol):
    check(all(0 <= x < math.inf for x in (delta_atol, energy_atol)), "Invalid tolerances")
    a, u, x, left, ra = data(reference, False)
    b, v, y, right, rb = data(candidate, True)
    check(a == b and u == v, "Simulation or MBX inputs differ")
    system, = a["Systems"]
    for name in ("co2.json", "force_field.json", system["Name"] + ".cif", system["RestartFileName"]):
        check((reference / name).read_bytes() == (candidate / name).read_bytes(), f"Input differs in {name}")
    check(len(x) == len(y) and len(left) == len(right) and ra == rb, "Trace size or final restart mismatch")
    maxima = {}

    def record(key, diff, limit):
        check(diff <= limit, f"{key} difference {diff} exceeds {limit}")
        maxima[key] = max(maxima.get(key, 0.0), diff)

    tested = 0
    for i, (old, new) in enumerate(zip(x, y), 1):
        for key in ("phase", "cycle", "step", "move", "N_before", "N_after", "rng_count", "stage2", "draw", "accepted"):
            check(old[key] == new[key], f"Trial {i} differs in {key}")
        record("U", abs(float(old["U_kcal_mol"]) - float(new["U_kcal_mol"])), energy_atol)
        if old["stage2"] == "1":
            tested += 1
            record("delta_U", abs(float(old["dU_kcal_mol"]) - float(new["dU_kcal_mol"])), delta_atol)
    check(tested > 0, "No second-stage trials")
    for i, (old, new) in enumerate(zip(left, right), 1):
        for key in ("type", "component", "N"):
            check(old[key] == new[key], f"Accepted record {i} differs in {key}")
        for key in ("total", "mbx_tot", "E2b", "E3b", "E4b", "Edisp", "Eelec_perm", "Eelec_ind"):
            record(key, abs(float(old[key]) - float(new[key])) * UNIT, energy_atol)
    return dict(seed=a["RandomSeed"], attempts=len(x), stage2=tested, accepted=len(left),
                max_abs_diff_kcal_mol=maxima, restart_sha256=hashlib.sha256(ra).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--delta-atol", required=True, type=float)
    parser.add_argument("--energy-atol", required=True, type=float)
    args = parser.parse_args()
    print(json.dumps(compare(args.reference, args.candidate, args.delta_atol, args.energy_atol)))
