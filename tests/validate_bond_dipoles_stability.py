"""Long energy and binary restart checks. Run from a checkout with a release build."""

import argparse
import json
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]


def cases(device):
    if device == "Direct":
        yield ["--molecules", "8", "--direct-polarization", "both", "--restart-tail", "5000"], [
            (host, direct_polarization, "NVE", False) for host in (False, True) for direct_polarization in (False, True)
        ]
    else:
        mobile = ["--flexible-irmof", "--molecules", "12", "--species", "3", "--direct-polarization", "on",
                  "--check-replay", "--restart-tail", "200"]
        # The modified 1-4 factors can stretch this framework beyond the
        # Coulomb cutoff. Keep the moments on bonded linker atoms in this case.
        yield mobile + ["--scaled-14"], [(True, True, "NVE", True)]
        yield mobile + ["--stability"], [(True, True, ensemble, False)
                                          for ensemble in ("NVE", "NVT", "NPT", "NPTPR")]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=ROOT / "build/app/raspa3")
    parser.add_argument("--device", nargs="+", choices=("Direct", "Metal", "OpenCL", "CUDA"), default=["Direct"])
    args = parser.parse_args()
    for device in args.device:
        common = [sys.executable, "-B", str(ROOT / "tests/benchmark_bond_dipoles_md.py"),
                  "--exe", str(args.exe.resolve()), "--device", device, "--initialization", "0",
                  "--steps", "20000", "--max-drift", "0.001", "--repeats", "1"]
        for options, expected in cases(device):
            result = subprocess.run(common + options, check=True, text=True, stdout=subprocess.PIPE)
            rows = [json.loads(line) for line in result.stdout.splitlines()]
            actual = [(r["framework"], r["direct_polarization"], r["ensemble"], bool(r.get("scaled_14_pairs")))
                      for r in rows]
            if actual != expected:
                raise RuntimeError(f"Incomplete {device} stability sweep, got {actual}")
            for row in rows:
                if row.get("scaled_14_pairs") and row["framework_dipole_bonds"] != "C1-C2":
                    raise RuntimeError("The scaled IRMOF-1 test requires bonded linker dipoles")
                if (row["device"] != device or row["steps"] != 20000 or
                        row["restart_tail"] != (5000 if device == "Direct" else 200) or
                        not 0 <= row["max_sampled_drift"] <= 1.e-3 or
                        not 0 <= row["max_resumed_drift"] <= 1.e-3 or
                        not 0 <= row["max_restart_error"] <= 1.e-4):
                    raise RuntimeError(f"Invalid stability result {row}")
                print(json.dumps(row, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
