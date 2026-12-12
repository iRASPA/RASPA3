"""Small changing-cell regression. This sparse box tests invalidation, not liquid-water statistics."""
import argparse
from pathlib import Path

from check_mixed_energy import execute, fixture, read, readback, write, compare


def check(binary, root):
    root.mkdir(parents=True, exist_ok=False)
    ref = None
    results = []
    for mode in ["native", "pcg"]:
        path = root / mode
        fixture(path, "co2", mode, 2026120709, 1e-26)
        config = read(path / "simulation.json")
        coords = read(path / "start.json")
        del coords["co2"]
        config["Components"] = [c for c in config["Components"] if c["Name"] == "h2o"]
        config["Components"][0]["MolFraction"] = 1.
        # Select the generated path explicitly. The specialized pure-water
        # cluster cache otherwise has priority in the scalar evaluator.
        config["Systems"][0].update(VolumeMoveProbability=1., MBXLocalWaterClusters=False,
                                    MBXWaterTrimerCache=False)
        write(path / "start.json", coords)
        write(path / "simulation.json", config)
        execute(binary, path, 12)
        observed = readback(path)
        if mode == "native":
            ref = observed
        limits = argparse.Namespace(atol=1e-10, pcg_atol=1e-10, pressure_atol=0.05)
        row = compare(ref, observed, limits, "water", mode)
        if not any(m.get("accepted", 0) > 0 for m in row["moves"]["system"].values()):
            row["failures"].append("no accepted change of cell")
        results.append(row)
        print(mode, row["moves"]["system"], row["max_accepted_deltaU_error_kcal_mol"],
              row["max_pressure_tensor_error_Pa"], row["failures"])
        write(root / "comparison.json", results)
    if any(r["failures"] for r in results):
        raise SystemExit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    check(args.binary.resolve(), args.output.resolve())
