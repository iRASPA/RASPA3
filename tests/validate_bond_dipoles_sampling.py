"""Measure polarized CO2/CH4 adsorption and compare independent CO2 WHAM and TMMC isotherms.

The moments and polarizabilities augment the example force fields for regression
testing. These parameter sets have not been fitted to experimental adsorption.
"""

import argparse
import json
import math
from pathlib import Path
import shutil
import statistics
import subprocess
import tempfile

from benchmark_bond_dipoles_md import ROOT, IRMOF, FLEXIBLE_IRMOF, OXYGEN


def setup(directory, case, cycles, seed, pressure=1.e6):
    mixture = case in ("rigid", "flexible")
    ff = json.loads((FLEXIBLE_IRMOF / "force_field.json").read_text())
    guest = json.loads((IRMOF / "force_field.json").read_text())
    for key in ("PseudoAtoms", "SelfInteractions"):
        framework = [x for x in ff[key] if x["name"] != "CH4"] if mixture else []
        ff[key] = framework + [x for x in guest[key] if x["name"].endswith("_co2")
                               or (mixture and x["name"] == "CH4")]
    ff.update(CutOffCoulomb=9., CutOffVDW=9., EwaldPrecision=1.e-7)
    for atom in ff["PseudoAtoms"]:
        if not atom.get("framework"):
            atom["polarizability"] = 0.5
    mol = json.loads((IRMOF / "CO2.json").read_text())
    mol["BondDipoles"] = [[0, 1, 0.35], [1, 2, -0.15]]
    host = dict(ChargeMethod="Ewald", ComputePolarization=True, OmitInterPolarization=False,
                UseEwaldGuestPolarization=True)
    co2 = dict(Name="CO2", FugacityCoefficient=1., TranslationProbability=0.5, RotationProbability=0.5,
               SwapConventionalProbability=1., CreateNumberOfMolecules=0)
    cfg = dict(NumberOfThreads=2, NumberOfBlocks=5, NumberOfInitializationCycles=50,
               NumberOfEquilibrationCycles=max(50, cycles // 10), NumberOfProductionCycles=cycles,
               PrintEvery=cycles, RandomSeed=seed, Systems=[host], Components=[co2])
    if mixture:
        # Use the same cell, host charges, dipoles and guest force field in both models.
        shutil.copy(FLEXIBLE_IRMOF / "IRMOF-1.cif", directory)
        shutil.copy(IRMOF / "methane.json", directory)
        definition = (json.loads((FLEXIBLE_IRMOF / "framework.json").read_text())
                      if case == "flexible" else dict(Type="Rigid"))
        definition["BondDipoles"] = [[zn, oxygen, 0.3] for zn, oxygen in enumerate(OXYGEN)]
        (directory / "host.json").write_text(json.dumps(definition))
        host.update(Type="Framework", Name="IRMOF-1", NumberOfUnitCells=[1]*3, FrameworkDefinition="host.json",
                    HeliumVoidFraction=0.81, ExternalTemperature=320., ExternalPressure=pressure)
        if case == "flexible":
            host.update(FrameworkType="Flexible", HybridMCProbability=0.02, HybridMCMoveNumberOfSteps=2,
                        TimeStep=0.0001, Ensemble="NVE")
        cfg.update(SimulationType="MonteCarlo")
        co2.update(MolFraction=0.25)
        cfg["Components"].append(dict(co2, Name="methane", MolFraction=0.75, RotationProbability=0.0))
    else:
        host.update(Type="Box", BoxLengths=[28.]*3, ExternalTemperatures=[320.])
        cfg.update(ReweightingPressureRange=[6.e5, 1.8e6], ReweightingNumberOfPressures=11)
        if case == "tmmc":
            host.update(ExternalPressure=1.1e6, MacroStateMinimumNumberOfMolecules=0,
                        MacroStateMaximumNumberOfMolecules=36)
            cfg.update(SimulationType="ParallelTMMC", NumberOfWindows=2, TMMCMinimumWalkersPerWindow=2,
                       TMMCUpdateEvery=50, NumberOfEquilibrationCycles=max(1000, cycles // 5))
        else:
            host.update(ExternalPressures=[6.e5, 1.1e6, 1.8e6])
            cfg.update(SimulationType="ReweightedHistogram", ParallelTemperingSwapEvery=10,
                       SampleReweightingEvery=1, ReweightingTemperatures=[320.])
    for name, value in [("simulation", cfg), ("CO2", mol), ("force_field", ff)]:
        (directory / (name + ".json")).write_text(json.dumps(value))


def read_result(directory, case, cycles):
    output = directory / "output"
    records = [json.loads(p.read_text()) for p in sorted(output.glob("output_*.json"))]
    expected = {"wham": 3, "tmmc": 4}.get(case, 1)
    if len(records) != expected or len({o["seed"] for o in records}) != expected:
        raise RuntimeError(f"{case} expected {expected} independently seeded simulations")
    energies = [o["output"]["recomputedEnergies"]["polarization [K]"] for o in records]
    # An empty walker at the end of sampling can have zero direct polarization.
    if not all(math.isfinite(x) and x <= 0 for x in energies) or not any(x < 0 for x in energies):
        raise RuntimeError(f"{case} inactive or invalid polarization {energies}")
    drift = [abs(o["output"]["drift"][name + " [K]"]) for o in records
             for name in ("Total potential energy", "Ewald Fourier", "polarization")]
    if not all(x <= 1.e-6 for x in drift):
        raise RuntimeError(f"{case} energy drift in K {drift}")
    result = dict(case=case, cycles=cycles, simulations=expected, max_drift_K=max(drift))
    if case in ("rigid", "flexible"):
        record = records[0]
        moves = record["output"]["MCMoveStatistics"]["system"]
        result["seconds"] = record["output"]["cpuTimings"]["production"]
        if not math.isfinite(result["seconds"]) or result["seconds"] <= 0:
            raise RuntimeError(f"{case} invalid production time")
        for guest in ("CO2", "methane"):
            loading = record["properties"]["averageLoadings"][guest]["mean"]["[molecules/uc]"]
            accepted = moves[guest]["Swap"]["accepted"][:2]
            if not (math.isfinite(loading) and loading > 0 and min(accepted) > 0):
                raise RuntimeError(f"{case} insufficient sampling of {guest}")
            result[guest] = dict(molecules_per_uc=loading, accepted_swaps=accepted)
        if case == "flexible":
            result["accepted_hybrid_mc"] = moves["system"]["Hybrid MC"]["accepted"]
            if not result["accepted_hybrid_mc"] > 0:
                raise RuntimeError("No mobile framework trajectory was accepted")
        return result
    name = "parallel_tmmc" if case == "tmmc" else "reweighted_histogram"
    summary = json.loads((output / f"output.{name}.json").read_text())["output"]
    result.update(seconds=summary["cpuTimings"]["production"], moves=summary["numberOfSteps"])
    if case == "tmmc":
        matrix = summary["tmmc"]
        support = matrix["isothermSupport"][0]
        if (not support["connected"] or not support["errorsAvailable"] or support.get("ceilingPressuresPa")
                or any(matrix["missingLinks"]) or len(matrix["productionTravel"]) != expected
                or any(w["cycles"] < cycles or not w["crossings"] for w in matrix["productionTravel"])):
            raise RuntimeError(f"Incomplete TMMC support {support}, missing links {matrix['missingLinks']}")
        result.update(support=support, crossings=[w["crossings"] for w in matrix["productionTravel"]])
        prefix = "equilibrium"
    else:
        wham = summary["reweighting"]
        if (not wham["converged"] or wham["disconnectedPairs"] or wham["disconnectedBlocks"]
                or wham["unconvergedBlocks"] or wham["pooledSamples"] != cycles * expected
                or min(summary["replicaExchange"]["acceptedPerPressurePair"]) <= 0):
            raise RuntimeError(f"Incomplete WHAM support {wham}")
        result.update(residual=wham["residual"], exchanges=summary["replicaExchange"]["accepted"])
        prefix = "reweighted"
    path = directory / case / f"{prefix}_isotherm_320.{name}.txt"
    curve = [list(map(float, s.split()[:3])) for s in path.read_text().splitlines() if s.strip() and not s.startswith("#")]
    if len(curve) != 11 or not all(math.isfinite(x) and x >= 0 for row in curve for x in row):
        raise RuntimeError(f"Invalid reweighted loading or error {curve}")
    result["isotherm"] = curve
    return result


def run(exe, case, cycles, seed, pressure=1.e6):
    with tempfile.TemporaryDirectory() as work:
        directory = Path(work)
        setup(directory, case, cycles, seed, pressure)
        subprocess.run([exe.resolve()], cwd=directory, check=True, stdout=subprocess.DEVNULL)
        return dict(read_result(directory, case, cycles), seed=seed)


def mixture_benchmark(args, case, pressure):
    current, reference = [], []
    builds = [(args.exe, current)]
    if args.baseline_exe:
        builds.append((args.baseline_exe, reference))
    for i in range(args.mixture_repeats):
        for exe, samples in builds:
            samples.append(run(exe, case, args.mixture_cycles, args.seed + i, pressure))
        builds.reverse()
    result = dict(case=case, pressure_Pa=pressure, cycles=args.mixture_cycles, runs=current,
                  median_seconds=statistics.median(r["seconds"] for r in current))
    for guest in ("CO2", "methane"):
        result[guest] = statistics.mean(r[guest]["molecules_per_uc"] for r in current)
    if reference:
        result.update(baseline_runs=reference, time_ratio=statistics.median(
            a["seconds"] / b["seconds"] for a, b in zip(current, reference, strict=True)))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=ROOT / "build/app/raspa3")
    parser.add_argument("--cases", nargs="+", choices=["rigid", "flexible", "tmmc", "wham"],
                        default=["rigid", "flexible", "tmmc", "wham"])
    parser.add_argument("--cycles", type=int, default=10000)
    parser.add_argument("--mixture-cycles", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=712)
    parser.add_argument("--mixture-pressures", type=float, nargs="+", metavar="PA",
                        help="benchmark the 25/75 CO2/methane mixture at each total pressure")
    parser.add_argument("--mixture-repeats", type=int, default=1, help="independent seeds per mixture pressure")
    parser.add_argument("--baseline-exe", type=Path, help="alternate mixture timings with another dipole build")
    args = parser.parse_args()
    if args.mixture_repeats < 1 or any(not math.isfinite(p) or p <= 0 for p in args.mixture_pressures or []):
        parser.error("Use positive mixture repeat counts and finite positive pressures")
    sweep = args.mixture_pressures or args.baseline_exe or args.mixture_repeats > 1
    if sweep and not {"rigid", "flexible"}.intersection(args.cases):
        parser.error("A mixture benchmark needs a rigid or flexible case")
    if min(args.cycles, args.mixture_cycles) < 100:
        parser.error("Use at least 100 production cycles")
    curves = {}
    for case in args.cases:
        if case in ("rigid", "flexible") and sweep:
            for pressure in args.mixture_pressures or [1.e6]:
                print(json.dumps(mixture_benchmark(args, case, pressure), allow_nan=False), flush=True)
            continue
        cycles = args.cycles if case in ("tmmc", "wham") else args.mixture_cycles
        result = run(args.exe, case, cycles, args.seed + (case == "wham"))
        print(json.dumps(result, allow_nan=False), flush=True)
        if "isotherm" in result:
            curves[case] = result["isotherm"]
    if len(curves) == 2:
        differences = []
        for (p, a, da), (q, b, db) in zip(curves["tmmc"], curves["wham"], strict=True):
            if not math.isclose(p, q) or abs(a - b) > max(0.05, 3 * math.hypot(da, db)):
                raise RuntimeError(f"TMMC and WHAM disagree at {p}, {q} Pa with loadings {a} and {b}")
            differences.append(abs(a - b))
        print(json.dumps(dict(case="comparison", max_difference_molecules=max(differences))))


if __name__ == "__main__":
    main()
