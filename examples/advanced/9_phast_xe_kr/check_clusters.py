#!/usr/bin/env python3
"""Evaluate isolated Xe/Kr dimers and equilateral trimers against MPMC."""

import argparse
import json
import math
import os
from pathlib import Path
import shutil
import subprocess

# MPMC bab2c062, r = 4.2 Angstrom, exponential damping 3.042 / Angstrom.
# Columns are total potential energy and the change from the unmodified pair model, in K.
REFERENCE = {
    "Kr2": (["Kr", "Kr"], -187.734841544696, -1.166516956197),
    "KrXe": (["Kr", "Xe"], -235.148935273719, -2.102146477706),
    "Xe2": (["Xe", "Xe"], -266.990370479905, -6.555451526979),
    "Kr2Xe": (["Kr", "Kr", "Xe"], -650.471725200396, 2.190176980128),
    "KrXe2": (["Kr", "Xe", "Xe"], -725.990494800045, 0.538001744905),
    "Xe3": (["Xe", "Xe", "Xe"], -784.038277176463, -2.733520317687),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="new directory for six EnergyEvaluation cases")
    parser.add_argument("--exe", default=os.environ.get("RASPA3_EXECUTABLE", "raspa3"))
    parser.add_argument("--gpu", action="store_true")
    args = parser.parse_args()
    exe = shutil.which(args.exe)
    if not exe:
        parser.error("set RASPA3_EXECUTABLE or pass --exe /path/to/raspa3")
    args.directory.mkdir(parents=True, exist_ok=False)
    here = Path(__file__).resolve().parent
    points = [[0, 0, 0], [4.2, 0, 0], [2.1, 2.1 * math.sqrt(3), 0]]
    for name, (species, total, correction) in REFERENCE.items():
        folder = args.directory / name
        folder.mkdir()
        cfg = json.loads((here / "simulation.json").read_text())
        shutil.copyfile(here / cfg["ForceField"] / "force_field.json", folder / "force_field.json")
        cfg["ForceField"] = "."
        for component in cfg["Components"]:
            src = here / component["FileName"]
            shutil.copyfile(src, folder / src.name)
            component["FileName"] = src.name
        cfg["SimulationType"] = "EnergyEvaluation"
        cfg["Systems"] = [dict(Type="Box", BoxLengths=[32.0]*3, ExternalTemperature=298.15,
                               ChargeMethod="None", PHASTMBD=True, PHASTMBDDamping=3.042,
                               PHASTGPU=args.gpu, RestartFileName="snapshot.json")]
        snapshot = {gas: [p for atom, p in zip(species, points) if atom == gas] for gas in ["Kr", "Xe"]}
        (folder / "snapshot.json").write_text(json.dumps(snapshot, indent=2) + "\n")
        (folder / "simulation.json").write_text(json.dumps(cfg, indent=2) + "\n")
        with (folder / "run.log").open("w", encoding="utf-8") as log:
            subprocess.run([str(Path(exe).resolve())], cwd=folder, stdout=log, stderr=subprocess.STDOUT, check=True)
        result = json.loads((folder / "output/energy_evaluation.json").read_text())
        energy = result["systems"][0]["energy"]
        errors = [energy["Total potential energy [K]"] - total,
                  energy["PHAST-MBD correction [K]"] - correction]
        print(f"{name:6s} total error {errors[0]:+.3e} K, correction error {errors[1]:+.3e} K")
        if not all(abs(e) < 1e-7 for e in errors):
            raise ValueError(f"{name} failed the MPMC comparison")


if __name__ == "__main__":
    main()
