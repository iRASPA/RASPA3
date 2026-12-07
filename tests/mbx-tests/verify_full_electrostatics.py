"""Check full GPU electrostatics, reciprocal-only GPU PME and CPU for the same MC proposals."""

import argparse
import math
import os
from pathlib import Path
import tempfile
from unittest.mock import patch

from verify_block_waste_recycling import cache_counts, read, write
from verify_bulk_mixture import prepare, run
from verify_gpu_pme import compare_trace


def trajectory(binary, case, names, host, gpu, full):
    deck = prepare(case, names, host, 0.0, True, 3, False)
    deck.update(NumberOfProductionCycles=2, PrintEvery=2, WriteRestartEvery=2)
    deck["Systems"][0]["MBXUseGPUPME"] = gpu
    write(case / "simulation.json", deck)
    settings = read(case / "mbx.json")
    settings["MBX"].update(realspace_cutoff=9.0, alpha_ewald_elec=0.4, grid_density_elec=1.67)
    write(case / "mbx.json", settings)
    with patch.dict(os.environ, {"MBX_GPU_ELECTROSTATICS": str(int(full))}):
        report, coordinates = run(binary, case)
    lines = (case / "stderr.log").read_text().splitlines()
    counts = [dict(token.split("=") for token in line.split()[1:])
              for line in lines if line.startswith("MBX_GPU_ELEC_STATS ")]
    native = cache_counts(case)
    if gpu and full:
        stats, = counts
        if len(names) == 2:
            assert int(stats["fallback"]) > 0 and native["gpu_pme_calls"] > 0, stats
            assert not any(int(stats[key]) for key in ("water_exact", "co2_exact", "water_reference", "co2_reference"))
        else:
            model = "co2" if host else "water"
            assert int(stats[model + "_exact"]) > 0 and int(stats[model + "_reference"]) > 0, stats
            assert int(stats["fallback"]) == 0, stats
    else:
        assert not counts, counts
        assert (native["gpu_pme_calls"] > 0) == gpu, native
    trace = [line.split(",")[1:] for line in (case / "native.log").read_text().splitlines()
             if line.startswith("MBX_BLOCK,")]
    assert trace
    return coordinates, trace, report["mbxRawEnergyTerms [kcal/mol]"]


def check(binary, root):
    for name, guests, host in (("water", ["h2o"], False), ("co2", ["co2"], True),
                               ("mixture", ["h2o", "co2"], False)):
        # The process-wide flag must leave a per-system CPU selection on the CPU.
        coords, trace, terms = trajectory(binary, root / (name + "-cpu"), guests, host, False, True)
        for mode, full in (("split", False), ("full", True)):
            other, other_trace, other_terms = trajectory(binary, root / (name + "-" + mode), guests, host, True, full)
            assert other == coords
            compare_trace(trace, other_trace)
            for key, value in terms.items():
                assert math.isclose(value, other_terms[key], rel_tol=1.e-11, abs_tol=1.e-8), (name, mode, key)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        check(args.binary.resolve(strict=True), Path(temp))
