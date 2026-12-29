#!/usr/bin/env python3
"""Stage and run a single HKUST-1 PHAST example without overwriting an earlier run."""

import argparse
import json
import math
import os
from pathlib import Path
import shutil
import subprocess

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="new run directory")
    parser.add_argument("--exe", default=os.environ.get("RASPA3_EXECUTABLE", "raspa3"))
    parser.add_argument("--model", choices=("phast", "phast-mbd", "legacy-lj"), default="phast")
    parser.add_argument("--gpu", action="store_true", help="require CUDA PHAST linear algebra")
    parser.add_argument("--mbd-damping", type=float, help="exponential dispersion damping [1/Angstrom]")
    parser.add_argument("--polarization", choices=("mutual", "direct", "off"))
    parser.add_argument("--xe", type=float, default=0.2, help="Xe mole fraction, including 0 and 1")
    parser.add_argument("--temperature", type=float, default=298.15, help="K")
    parser.add_argument("--pressure", type=float, default=100000.0, help="Pa")
    parser.add_argument("--initialization", type=int, default=100)
    parser.add_argument("--production", type=int, default=500)
    parser.add_argument("--seed", type=int, default=24081)
    parser.add_argument("--prepare-only", action="store_true")
    args = parser.parse_args()
    if not 0 <= args.xe <= 1:
        parser.error("--xe must lie in [0, 1]")
    if not all(math.isfinite(x) and x > 0 for x in (args.temperature, args.pressure)):
        parser.error("temperature and pressure must be finite and positive")
    if args.initialization < 0 or args.production < 1 or not 0 <= args.seed < 2**64:
        parser.error("invalid initialization, production or seed")
    legacy = args.model == "legacy-lj"
    mbd = args.model == "phast-mbd"
    pol = args.polarization or ("direct" if legacy else "mutual")
    if mbd and pol == "direct":
        parser.error("PHAST-MBD supports mutual or off")
    if args.gpu and not (mbd or pol == "mutual"):
        parser.error("--gpu needs PHAST-MBD or mutual induction")
    if args.mbd_damping is not None and not (mbd and math.isfinite(args.mbd_damping) and args.mbd_damping > 0):
        parser.error("--mbd-damping needs --model phast-mbd and a finite positive value")
    if legacy and pol == "mutual":
        parser.error("the legacy LJ host has no polarizabilities, use direct or off")
    exe = shutil.which(args.exe)
    if not exe and not args.prepare_only:
        parser.error("set RASPA3_EXECUTABLE or pass --exe /path/to/raspa3")
    out = args.directory
    if out.exists():
        parser.error(f"run directory already exists: {out}")
    out.mkdir(parents=True)
    cfg = json.loads((HERE / "simulation.json").read_text())
    ff = HERE / cfg["ForceField"]
    if legacy:
        ff = ff.with_name("PHAST-LJ-XeKr")
    shutil.copyfile(ff / "force_field.json", out / "force_field.json")
    cfg["ForceField"] = "."
    cfg["NumberOfInitializationCycles"] = args.initialization
    cfg["NumberOfProductionCycles"] = args.production
    cfg["RandomSeed"] = args.seed
    system = cfg["Systems"][0]
    system["ExternalTemperature"] = args.temperature
    system["ExternalPressure"] = args.pressure
    system["PHASTMutualPolarization"] = pol == "mutual"
    if mbd:
        system["PHASTMBD"] = True
        system["PHASTMBDDamping"] = args.mbd_damping or 3.042
    if args.gpu:
        system["PHASTGPU"] = True
    system["ComputePolarization"] = pol == "direct"
    fractions = {"Xe": args.xe, "Kr": 1 - args.xe}
    cfg["Components"] = [c for c in cfg["Components"] if fractions[c["Name"]] > 0]
    for c in cfg["Components"]:
        c["MolFraction"] = fractions[c["Name"]]
    for item in [system, *cfg["Components"]]:
        src = HERE / item["FileName"]
        shutil.copyfile(src, out / src.name)
        item["FileName"] = src.name
    (out / "simulation.json").write_text(json.dumps(cfg, indent=2) + "\n")
    if args.prepare_only:
        return
    env = os.environ.copy()
    env.setdefault("OPENBLAS_NUM_THREADS", "1")
    env.setdefault("OMP_NUM_THREADS", "1")
    subprocess.run([str(Path(exe).resolve())], check=True, cwd=out, env=env)
    (result,) = (out / "output").glob("output*.json")
    data = json.loads(result.read_text(encoding="utf-8"))
    settings = data["initialization"]["forceField"]
    if settings.get("PHASTMutualPolarization", False) != (pol == "mutual"):
        raise RuntimeError("the executable did not confirm the requested induction model")
    if settings.get("PHASTMBD", False) != mbd or settings.get("PHASTGPU", False) != args.gpu:
        raise RuntimeError("the executable did not confirm the requested dispersion model or backend")
    if mbd:
        if settings.get("PHASTMBDDamping") != system["PHASTMBDDamping"]:
            raise RuntimeError("the executable did not confirm the requested MBD damping")
        print("Final PHAST-MBD correction [K]", data["output"]["recomputedEnergies"]["PHAST-MBD correction [K]"])
    rows = data["properties"]["averageLoadings"]
    loadings = {c["Name"]: rows[c["Name"]]["mean"]["[mol/kg-framework]"] for c in cfg["Components"]}
    print(f"Absolute loading [mol/kg] {loadings}")
    print("Energy drift [K]", data["output"]["drift"]["Total potential energy [K]"])
    if len(loadings) == 2 and loadings["Kr"] > 0:
        print("Xe/Kr selectivity (ratio of means)", loadings["Xe"] / loadings["Kr"] * fractions["Kr"] / args.xe)


if __name__ == "__main__":
    main()
