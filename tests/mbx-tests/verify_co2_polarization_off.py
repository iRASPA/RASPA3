"""Compare native CPU zero polarizabilities and CUDA permanent-only CO2 adsorption.

Supply two run directories with RASPA_MBX_TRACE_GCMC=1 for the same input and seed.
The reference uses monomers_file with co2.pol=[0,0,0] and no GPU. Both runs must
write the production summary, energy_terms.s0.csv and the final coordinate restart.
"""
import argparse
import csv
import json
import math
from pathlib import Path

UNIT = 1.6605402e-27 * 100**2 * 6.0221419947e23 / 4184.0


def read(path):
    return json.loads(path.read_bytes())


def check(ok, message):
    if not ok:
        raise ValueError(message)


def records(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def data(path, gpu):
    deck = read(path / "simulation.json")
    system, = deck["Systems"]
    report, = (path / "output").glob("output_*.json")
    restart, = (path / "output").glob("restart*.json")
    output = read(report)["output"]
    summary = output["MBXPerformanceSummary"]
    counters = summary["gpu_and_cache"]
    check(summary["cycles"] == deck["NumberOfProductionCycles"] and summary["closure"]["valid"],
          "Incomplete production run")
    check(system["UseMBX"] and system["MBXDelayedAcceptance"], "Expected MBX with delayed acceptance")
    check(all(output["mbxRawEnergyTerms [kcal/mol]"][key] == 0.0 for key in
              ("inducedElectrostatics", "directPolarization", "mutualInduction")), "Nonzero induction")
    if gpu:
        check(system.get("MBXPolarization") is False and output["MBXPolarization"] is False,
              "Permanent-only model was not selected")
        check(not output["mbxMutualInduction"] and not output["MBXMCExecution"]["MBXGPUInductionMolecularPCG"],
              "Unexpected molecular polarization solver")
        check(counters["gpu_pme_calls"] > 0 and counters["gpu_framework_calls"] > 0 and
              counters["gpu_framework_fallbacks"] == 0 and counters["monitored_scf_iterations"] == 0,
              "Expected permanent-only CUDA electrostatics")
    else:
        check(counters["gpu_pme_calls"] == counters["gpu_framework_calls"] == 0,
              "Reference is not CPU-only")
        config = read(path / system["MBXSettingsFile"])["MBX"]
        source = Path(config["monomers_file"])
        # Archived runs can have an absolute path on the original cluster.
        if not source.is_absolute() or not source.exists():
            source = path / source.name
        check(read(source) == {"co2": {"pol": [0, 0, 0]}}, "Expected zero polarizabilities only")
    trace = records(path / "mbx_gcmc_trace.csv")
    check(sum(v["phase"] == "production" for v in trace) == summary["selected_mc_steps_all_systems"],
          "Incomplete per-step trace")
    accepted = records(path / "output" / "energy_terms.s0.csv")
    check(len(accepted) == sum(int(v["accepted"]) for v in trace), "Accepted move log length")
    check(all(float(a["Eelec_ind"]) == 0 for a in accepted), "Induction in accepted move log")
    return deck, trace, accepted, restart.read_bytes()


def compare(cpu, gpu, atol):
    a, x, u, ra = data(cpu, False)
    b, y, v, rb = data(gpu, True)
    for k in ("RandomSeed", "NumberOfEquilibrationCycles", "NumberOfProductionCycles", "Components"):
        check(a[k] == b[k], k)
    for k in ("ExternalPressure", "ExternalTemperature", "NumberOfUnitCells", "Name"):
        check(a["Systems"][0][k] == b["Systems"][0][k], k)
    check(len(x) == len(y) and len(u) == len(v) and ra == rb, "Trace size or final restart mismatch")
    worst, tested = 0.0, 0
    for i, (l, r) in enumerate(zip(x, y), 1):
        for k in ("phase", "cycle", "step", "move", "N_before", "N_after", "rng_count", "stage2", "draw", "accepted"):
            check(l[k] == r[k], f"Trial {i} differs in {k}")
        check(abs(float(l["U_kcal_mol"]) - float(r["U_kcal_mol"])) < atol, f"Energy at trial {i}")
        if l["stage2"] == "1":
            diff = abs(float(l["dU_kcal_mol"]) - float(r["dU_kcal_mol"]))
            check(diff < atol, f"Trial {i} energy change differs by {diff} kcal/mol")
            worst = max(diff, worst)
            tested += 1
    check(tested > 0, "No second-stage trials")
    for i, (l, r) in enumerate(zip(u, v), 1):
        for k in ("type", "component", "N"):
            check(l[k] == r[k], f"Accepted record {i} differs in {k}")
        for k in ("total", "mbx_tot", "E2b", "E3b", "E4b", "Edisp", "Eelec_perm", "E_diff"):
            check(abs(float(l[k]) - float(r[k])) * UNIT < atol, f"Accepted record {i} differs in {k}")
    return dict(attempts=len(x), tested=tested, accepted=len(u), max_abs_delta_u_error_kcal_mol=worst)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cpu", type=Path)
    parser.add_argument("gpu", type=Path)
    parser.add_argument("--atol", type=float, default=1e-8)
    args = parser.parse_args()
    check(math.isfinite(args.atol) and args.atol > 0, "Invalid absolute tolerance")
    print(json.dumps(compare(args.cpu, args.gpu, args.atol)))
