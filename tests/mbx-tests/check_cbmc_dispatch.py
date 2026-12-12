"""Check automatic GPU CBMC selection using a co2cm590 Mg-MOF-74 input directory.

Run this on a CUDA node with RASPA built for GPU MBX. The source stays read-only.
"""
import argparse
import csv
import json
from pathlib import Path
import os
import re
import shutil
import subprocess

FLAGS = ("MBXGPUCBMCTrialEnergies", "MBXGPUCBMCBufferedTransfers", "MBXGPUCBMCReusePacking",
         "MBXGPUFrameworkPairDifference")


def check(exe, source, output):
    output.mkdir(parents=True, exist_ok=False)
    baseline = None
    errors = {"missing-pair": "Missing CBMC pair", "missing-charge": "CBMC requires a charge",
              "duplicate": "Duplicate selfInteraction", "missing-host": "Missing CBMC pair"}
    for mode in ("reference", "inline", "override", "missing-pair", "missing-charge", "duplicate", "missing-host"):
        dest = output / mode
        dest.mkdir()
        for file in source.iterdir():
            if file.suffix in (".json", ".cif"):
                shutil.copyfile(file, dest / file.name)
        env = os.environ.copy()
        if (dest / "env.json").exists():
            env.update(json.loads((dest / "env.json").read_text()))
        env.update(RASPA_DIR=str(dest.resolve()), RASPA_MBX_CACHE_STATS="1", MBX_GPU_ELECTROSTATICS="1",
                   MBX_GPU_FRAMEWORK_FIELD="1", RASPA_MBX_STEPS_PER_CYCLE="80")
        ff_path = dest / "force_field.json"
        ff = json.loads(ff_path.read_text())
        site = next(a for a in ff["PseudoAtoms"] if a["name"] == "Cco2")
        params = next(a for a in ff["SelfInteractions"] if a["name"] == site["name"])
        if mode in ("inline", "duplicate"):
            site["selfInteraction"] = {k: params[k] for k in ("type", "parameters")}
        if mode in ("inline", "missing-pair"):
            ff["SelfInteractions"].remove(params)
        if mode == "missing-host":
            ff["BinaryInteractions"] = [x for x in ff["BinaryInteractions"] if set(x["names"]) != {"Mg", "Cco2"}]
        if mode in ("override", "missing-charge"):
            q = site.pop("charge")
            if mode == "override":
                path = dest / "co2cm590.json"
                molecule = json.loads(path.read_text())
                molecule["pseudoAtoms"][0].append(q)
                path.write_text(json.dumps(molecule))
        if mode == "inline":
            env.update(RASPA_MBX_VERIFY_GPU_CBMC="1", RASPA29_FRAMEWORK_COMPARE="1")
        ff_path.write_text(json.dumps(ff))
        log = dest / "run.log"
        with log.open("wb") as file:
            result = subprocess.run([str(exe.resolve())], cwd=dest, env=env, stdout=file, stderr=subprocess.STDOUT)
        trace = log.read_text(errors="replace")
        if mode in errors:
            if result.returncode == 0 or errors[mode] not in trace:
                raise RuntimeError(f"{mode} failed to reject missing/conflicting parameters. {trace[-500:]}")
            print("Rejected", mode)
            continue
        if result.returncode:
            raise RuntimeError(f"{mode} failed. {trace[-500:]}")
        report = json.loads(next((dest / "output").glob("output*.json")).read_bytes())["output"]
        flags = report["MBXMCExecution"]
        if not all(flags[k] for k in FLAGS) or flags["MBXGPUInductionMolecularPCG"]:
            raise RuntimeError(f"{mode} selected incompatible execution flags")
        restart = json.loads(next((dest / "output").glob("restart*.json")).read_bytes())
        with (dest / "output" / "energy_terms.s0.csv").open(newline="") as file:
            events = [(row["type"], row["component"], row["N"]) for row in csv.DictReader(file)]
        if baseline is None:
            baseline = restart, events
        if baseline != (restart, events):
            raise RuntimeError(f"State or acceptance mismatch for {mode}")
        if mode == "inline":
            gpu = re.search(r"RASPA_GPU_CBMC_TRIALS batches=(\d+) trials=(\d+) fallbacks=(\d+) verified=(\d+)", trace)
            pairs = [list(map(float, line.split()[3:])) for line in trace.splitlines() if line.startswith("R29_FW trial ")]
            if not gpu or int(gpu[3]) or not int(gpu[4]) or not pairs:
                raise RuntimeError("GPU checks did not run or a batch fell back to CPU")
            error = max(max(abs(a-b), abs(c-d)) for a, b, c, d in pairs)
            if not error <= 1.e-9:
                raise RuntimeError(f"Framework site energy error {error} kcal/mol")
            print("GPU validation", gpu[0], "framework evaluations", len(pairs), "max error (kcal/mol)", error)
        print("Passed", mode, len(events), "accepted moves")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    check(args.executable, args.source, args.output)
