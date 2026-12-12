"""Exercise System archive v28 with a neutral LiCl/water PCG trajectory.

Run with the same CUDA-enabled executable for each branch.
python3 tests/mbx-tests/check_mixed_restart.py /path/to/raspa3 /new/output
"""
import argparse
import hashlib
import math
from pathlib import Path
import shutil
import struct
import subprocess

from check_mixed_energy import execute, fixture
from verify_block_waste_recycling import read, write


def check(binary, root, steps):
    root.mkdir(parents=True, exist_ok=False)
    checkpoint = root / "checkpoint" / "restart_data.bin"
    rows = {}
    for label in ("continuous", "checkpoint", "resume", "change-solver"):
        case = root / label
        fixture(case, "li", "pcg", 2026120709, 1e-26)
        deck = read(case / "simulation.json")
        # One checkpoint after cycle 3. Cycles 4 and 5 must be replayed.
        deck.update(NumberOfProductionCycles=5, NumberOfBlocks=5, WriteRestartEvery=5,
                    WriteBinaryRestartEvery=0 if label == "continuous" else 3)
        system = deck["Systems"][0]
        if label in ("resume", "change-solver"):
            shutil.copyfile(checkpoint, case / "input.bin")
            deck.update(RestartFromBinaryFile=True, BinaryRestartFileName="input.bin", RandomSeed=92)
            # Require inheritance from the archive, even when the input omits
            # backend switches and supplies a different initial seed.
            for key in ("MBXMolecularPCG", "MBXGPUMixedDipoleField", "MBXMixtureClusterCache",
                        "MBXGPUGeneratedPIPs", "MBXGPUGeneratedPIPGradients"):
                system.pop(key, None)
            if label == "change-solver":
                system["MBXMolecularPCG"] = False
        write(case / "simulation.json", deck)
        try:
            execute(binary, case, steps)
        except subprocess.CalledProcessError:
            log = (case / "run.log").read_text(errors="replace")
            if label != "change-solver" or "Changing the MBX molecular solver or polynomial backend" not in log:
                raise
            rows[label] = {"rejected_backend_change": True}
            print(label, "rejected as required")
            continue
        if label == "change-solver":
            raise RuntimeError("binary restart accepted a different molecular solver")
        if label == "checkpoint":
            # System::operator<< starts with its native uint64_t version and
            # double temperature. The surrounding file has its own header.
            payload = checkpoint.read_bytes()
            marker = struct.pack("=Qd", 28, system["ExternalTemperature"])
            if marker not in payload:
                raise RuntimeError("System v28 archive marker missing")
            rows["archive"] = {"system_version": 28, "sha256": hashlib.sha256(payload).hexdigest()}
        output = case / "output"
        state, = output.glob("restart*.json")
        report, = output.glob("output*.json")
        data = read(report)["output"]
        flags = data["MBXMCExecution"]
        for key in ("MBXMolecularPCG", "MBXGPUMixedDipoleField", "MBXGPUGeneratedPIPs",
                    "MBXGPUGeneratedPIPGradients", "MBXLocalUpdatesNative"):
            if not flags[key]:
                raise RuntimeError(f"{label} did not retain {key}")
        counts = flags["MBXNativeClusterTotals"]
        if not counts["mixed_pcg_calls"] or not counts["mixed_pcg_gpu_matvecs"]:
            raise RuntimeError(f"{label} did not execute molecular PCG on the GPU")
        terms = data["mbxRawEnergyTerms [kcal/mol]"]
        if not terms or not all(math.isfinite(value) for value in terms.values()):
            raise RuntimeError(f"{label} missing or nonfinite final energies")
        if label == "continuous":
            coordinates, reference = read(state), terms
        if read(state) != coordinates or terms.keys() != reference.keys():
            raise RuntimeError(f"{label} final coordinates or energy keys differ")
        error = max(abs(terms[k] - reference[k]) for k in reference)
        if error > 1.e-10:
            raise RuntimeError(f"{label} final MBX terms differ by {error} kcal/mol")
        rows[label] = dict(restart_sha256=hashlib.sha256(state.read_bytes()).hexdigest(),
                           coordinates_match=True, max_term_error_kcal_mol=error, counters=counts)
        print(label, rows[label], flush=True)
    write(root / "comparison.json", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--steps", type=int, default=3)
    args = parser.parse_args()
    check(args.binary.resolve(), args.output.resolve(), args.steps)
