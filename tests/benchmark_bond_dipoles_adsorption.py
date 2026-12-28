"""Compare bond dipoles with matched endpoint charges in zeolite adsorption runs.

The two rigid probes have the same net charge, dipole moment and LJ sites.
Finite charge separation gives different higher moments, so loading and
acceptance rates are reported alongside timings, without assuming equality.
Use --baseline-exe to also time the point charges on a charge-only build.
The NH3 and water variants are performance probes derived from example
force fields. Their bond representations have not been fitted to adsorption data.
"""

import argparse
import json
import math
from pathlib import Path
import shutil
import statistics
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples/basic/12_mc_henry_coefficient_of_co2_n2_methane_in_mfi"
# Units::ElectronicChargeUnit * Units::Angstrom / Units::Debye
DEBYE_PER_E_ANGSTROM = 1.60217733e-29 / 3.335640952e-30


FRAMEWORKS = {
    "MFI": (EXAMPLE / "MFI_SI.cif", [1, 1, 2]),
    "FAU": (ROOT / "examples/basic/15_md_butane_isobutane_in_fau/FAU_SI.cif", [1, 1, 1]),
    "LTA": (ROOT / "examples/non_basic/17_dctst_methane_in_lta/ITQ-29.cif", [2, 2, 2]),
}
GUESTS = {
    "NH3": ROOT / "examples/non_basic/10_mc_reaction_ammonia_synthesis",
    "water": ROOT / "examples/advanced/5_ti_fixed_lambda_nacl_in_water",
}


def model(guest, bond):
    ff = json.loads((EXAMPLE / "force_field.json").read_text())
    ff.update(CutOffCoulomb=9.0, CutOffVDW=9.0, EwaldPrecision=1.e-7)
    if guest == "probe":
        length = 1.149
        q = 1.0 / (length * DEBYE_PER_E_ANGSTROM)
        for atom in ff["PseudoAtoms"]:
            if atom["name"] in ("C_co2", "O_co2"):
                atom["charge"] = -q if atom["name"] == "C_co2" else q
        probe = dict(pseudoAtoms=[["C_co2", [0, 0, 0]], ["O_co2", [0, 0, length]]])
    else:
        directory = GUESTS[guest]
        probe = json.loads((directory / (guest + ".json")).read_text())
        extra = json.loads((directory / "force_field.json").read_text())
        names = {name for name, _ in probe["pseudoAtoms"]}
        for key in ("PseudoAtoms", "SelfInteractions"):
            ff[key].extend(atom for atom in extra[key] if atom["name"] in names)
    if bond:
        # All three models have one central atom followed by the outer sites.
        # Each outer charge q and its share -q at the center give mu = q * r.
        sites = probe["pseudoAtoms"]
        atoms = {a["name"]: a for a in ff["PseudoAtoms"]}
        if abs(sum(atoms[name]["charge"] for name, _ in sites)) > 1.e-12:
            raise ValueError("The dipole conversion requires a neutral guest")
        probe["BondDipoles"] = [
            [0, i, atoms[name]["charge"] * math.dist(sites[0][1], pos) * DEBYE_PER_E_ANGSTROM]
            for i, (name, pos) in enumerate(sites[1:], 1)
        ]
        for name, _ in sites:
            atoms[name]["charge"] = 0.0
    return ff, probe


def run(exe, bond, cycles, seed, guest, framework, temperature, pressure):
    ff, probe = model(guest, bond)
    cif, cells = FRAMEWORKS[framework]
    component = dict(Name="probe", TranslationProbability=0.5, RotationProbability=0.5,
                     SwapProbability=1.0, FugacityCoefficient=1.0, CreateNumberOfMolecules=0)
    host = dict(Type="Framework", Name=cif.stem, NumberOfUnitCells=cells,
                ExternalTemperature=temperature, ExternalPressure=pressure, ChargeMethod="Ewald")
    cfg = dict(SimulationType="MonteCarlo", RandomSeed=seed, NumberOfProductionCycles=cycles,
               NumberOfInitializationCycles=max(50, cycles // 5), PrintEvery=cycles,
               Systems=[host], Components=[component])
    with tempfile.TemporaryDirectory() as work:
        directory = Path(work)
        shutil.copyfile(cif, directory / cif.name)
        for name, value in (("force_field", ff), ("probe", probe), ("simulation", cfg)):
            (directory / (name + ".json")).write_text(json.dumps(value))
        subprocess.run([exe], cwd=directory, check=True, stdout=subprocess.DEVNULL)
        result = json.loads(next((directory / "output").glob("output*.json")).read_text())
    output = result["output"]
    swap = output["MCMoveStatistics"]["system"]["probe"]["Swap (CBMC)"]
    loading = result["properties"]["averageLoadings"]["probe"]["mean"]["[molecules/uc]"]
    drift = [abs(output["drift"][key + " [K]"]) for key in ("Total potential energy", "Ewald Fourier")]
    if not all(math.isfinite(x) and x <= 1.e-6 for x in drift):
        raise RuntimeError(f"Energy drift in K {drift}")
    if not all(swap["accepted"][:2]) or not loading > 0:
        raise RuntimeError("Need both insertions and deletions and a nonzero loading")
    timings = output["cpuTimings"]["probe"]
    return dict(seed=seed, move_timings=timings, seconds=output["cpuTimings"]["production"], drift_K=max(drift),
                molecules_per_uc=loading, swap_attempts=swap["all"], swap_accepted=sum(swap["accepted"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=ROOT / "build/app/raspa3")
    parser.add_argument("--baseline-exe", type=Path)
    parser.add_argument("--baseline-bonds", action="store_true",
                        help="also run the dipole model on a baseline that supports BondDipoles")
    parser.add_argument("--cycles", type=int, default=1000)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--guest", nargs="+", choices=["probe", *GUESTS], default=["probe"])
    parser.add_argument("--framework", nargs="+", choices=FRAMEWORKS, default=["MFI"])
    parser.add_argument("--temperature", type=float, default=300.0, help="temperature in K")
    parser.add_argument("--pressure", type=float, nargs="+", default=[1.e5], help="pressures in Pa")
    args = parser.parse_args()
    if args.baseline_bonds and not args.baseline_exe:
        parser.error("--baseline-bonds requires --baseline-exe")
    if args.repeats < 1 or args.cycles < 10:
        parser.error("Use positive repeats and at least ten cycles")
    if any(not math.isfinite(x) or x <= 0 for x in [args.temperature, *args.pressure]):
        parser.error("Use positive finite temperature and pressure")
    for guest in args.guest:
        for framework in args.framework:
            for pressure in args.pressure:
                benchmark(args, guest, framework, pressure)


def benchmark(args, guest, framework, pressure):
    builds = [("charges", args.exe, False), ("bond", args.exe, True)]
    if args.baseline_exe:
        if args.baseline_bonds:
            builds.append(("baseline_bond", args.baseline_exe, True))
        builds.append(("baseline_charges", args.baseline_exe, False))
    samples = {name: [] for name, _, _ in builds}
    for i in range(args.repeats):
        for name, exe, bond in builds:
            samples[name].append(run(exe.resolve(), bond, args.cycles, 712 + i, guest, framework,
                                     args.temperature, pressure))
        builds.reverse()
    for name, rows in samples.items():
        seconds = statistics.median(r["seconds"] for r in rows)
        print(json.dumps(dict(model=name, guest=guest, framework=framework, temperature_K=args.temperature,
                              pressure_Pa=pressure, cycles=args.cycles, ms_per_cycle=1000 * seconds / args.cycles,
                              mean_molecules_per_uc=statistics.mean(r["molecules_per_uc"] for r in rows),
                              max_abs_drift_K=max(r["drift_K"] for r in rows), runs=rows), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
