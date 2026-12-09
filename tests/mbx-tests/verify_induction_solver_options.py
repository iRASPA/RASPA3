"""Compare CUDA induction options on matched trial configurations using a tightly converged solver."""
import argparse
import math
import os
from pathlib import Path
import tempfile
from unittest.mock import patch

from verify_block_waste_recycling import read, write
from verify_bulk_mixture import prepare, run
from verify_gpu_pme import compare_trace


def trajectory(binary, case, name, guess, overlap):
    host = name == "co2"
    deck = prepare(case, [name], host, 0.0, True, 3, False)
    deck.update(NumberOfProductionCycles=2, WriteRestartEvery=2)
    options = {
        "MBXUseGPUPME": True,
        "MBXGPUInductionMolecularPCG": True,
        "MBXGPUInductionGeometryGuess": guess,
        "MBXGPUInductionStreamOverlap": overlap,
    }
    deck["Systems"][0].update(options)
    write(case / "simulation.json", deck)
    settings = read(case / "mbx.json")
    settings["MBX"].update(realspace_cutoff=9.0, alpha_ewald_elec=0.4, grid_density_elec=1.67,
                           spline_order_elec=6, dipole_tolerance=1e-24)
    write(case / "mbx.json", settings)
    with patch.dict(os.environ, {"MBX_GPU_ELECTROSTATICS": "1", "MBX_PROFILE_INDUCTION_STREAMS": "0"}):
        report, coordinates = run(binary, case)
    assert all(report["MBXMCExecution"][key] == value for key, value in options.items() if key != "MBXUseGPUPME")
    lines = (case / "stderr.log").read_text().splitlines()
    counters = [dict(tok.split("=") for tok in line.split()[1:])
                for line in lines if line.startswith("MBX_INDUCTION_STREAMS ")]
    by_species = [r for r in counters if r["species"] == ("co2" if host else "water")]
    assert by_species
    assert (sum(int(r["overlap_matvecs"]) for r in by_species) > 0) == overlap
    assert (sum(int(r["serial_matvecs"]) for r in by_species) > 0) == (not overlap)
    assert ("MBX_GPU_INDUCTION_GEOMETRY_GUESS " in "\n".join(lines)) == guess
    trace = [line.split(",")[1:] for line in (case / "native.log").read_text().splitlines()
             if line.startswith("MBX_BLOCK,")]
    assert trace and any(abs(float(r[8]) - float(r[7])) > 1e-10 for r in trace)
    return coordinates, trace, report["mbxRawEnergyTerms [kcal/mol]"]


def main(binary, root):
    for name in ("h2o", "co2"):
        coords, trace, terms = trajectory(binary, root / f"{name}-pcg", name, False, False)
        modes = [(False, True)]
        if name == "h2o":
            modes += [(True, False), (True, True)]
        for guess, overlap in modes:
            trial, moves, energies = trajectory(binary, root / f"{name}-{guess}-{overlap}", name, guess, overlap)
            assert trial == coords
            compare_trace(trace, moves)  # same trial hashes, random draws, acceptance decisions, and endpoint energies
            for ref, new in zip(trace, moves):
                # Induction energy differences at the actual old/trial block endpoints, in RASPA internal energy units.
                expected = float(ref[8]) - float(ref[7])
                actual = float(new[8]) - float(new[7])
                assert math.isclose(actual, expected, rel_tol=1e-11, abs_tol=2e-7), (name, expected, actual)
            for key in terms:
                assert math.isclose(energies[key], terms[key], rel_tol=1e-11, abs_tol=1e-8), (name, key)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        main(args.binary.resolve(strict=True), Path(temp))
