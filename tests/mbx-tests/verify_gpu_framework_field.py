"""Check CPU and GPU fixed-framework fields with the same CO2 GCMC proposals."""
import argparse
import math
import os
from pathlib import Path
import shutil
import tempfile
from unittest.mock import patch

from verify_block_waste_recycling import cache_counts, read, run, write
from verify_bulk_mixture import prepare, run as run_small_case
from verify_gpu_pme import FIXTURE, compare_trace


def compare_terms(a, b):
    for term in ("permanentElectrostatics", "inducedElectrostatics"):
        assert math.isclose(a[term], b[term], rel_tol=1.e-11, abs_tol=1.e-8), (term, a, b)


def field_placement(binary, work, on, checkpoint=None, guest_gpu=True, fixture=FIXTURE, cycles=28):
    environment = {"MBX_GPU_FRAMEWORK_FIELD": str(int(on)), "MBX_GPU_ELECTROSTATICS": "1",
                   "MBX_DISPERSION_ENERGY_ONLY": "0"}
    with patch.dict(os.environ, environment):
        return run(binary, fixture, work, enabled=True, checkpoint=checkpoint, cycles=cycles,
                   system_options={"MBXUseGPUPME": guest_gpu, "MBXReuseFrameworkSiteFields": True})


def small_system(binary, work, requested, *, mutual=True, spline=6, guests=("co2",), guest_gpu=True):
    deck = prepare(work, list(guests), True, 0.0, True, 0, False)
    deck["NumberOfProductionCycles"] = 2
    deck["Systems"][0].update(MBXUseGPUPME=guest_gpu, MBXMutualInduction=mutual)
    write(work / "simulation.json", deck)
    settings = read(work / "mbx.json")
    settings["MBX"].update(realspace_cutoff=9.0, spline_order_elec=spline, alpha_ewald_elec=0.4, grid_density_elec=1.67)
    write(work / "mbx.json", settings)
    environment = {"MBX_GPU_FRAMEWORK_FIELD": str(int(requested)), "MBX_GPU_ELECTROSTATICS": "1",
                   "MBX_DISPERSION_ENERGY_ONLY": "0"}
    with patch.dict(os.environ, environment):
        report, coordinates = run_small_case(binary, work)
    return report["mbxRawEnergyTerms [kcal/mol]"], coordinates, cache_counts(work)


def check(binary, work):
    cpu_report, cpu_coords, cpu_trace, _ = field_placement(binary, work / "cpu-field", False)
    gpu_report, gpu_coords, gpu_trace, _ = field_placement(binary, work / "gpu-field", True)
    compare_trace(cpu_trace, gpu_trace)
    assert cpu_coords == gpu_coords and cpu_report["MBXBlockClock"] == gpu_report["MBXBlockClock"]
    assert any(row[2] != row[3] for row in gpu_trace), "the test must propose a loading change"
    assert any(int(row[11]) == 0 for row in gpu_trace), "the test must reject a block"
    compare_terms(cpu_report["mbxRawEnergyTerms [kcal/mol]"], gpu_report["mbxRawEnergyTerms [kcal/mol]"])
    cpu_counts = cache_counts(work / "cpu-field")
    gpu_counts = cache_counts(work / "gpu-field")
    assert cpu_counts["gpu_framework_calls"] == 0 and cpu_counts["site_evaluations"] > 0, cpu_counts
    assert gpu_counts["gpu_framework_calls"] > 0 and gpu_counts["gpu_framework_fallbacks"] == 0, gpu_counts
    # Native MBX and the GPU solver start CG from different dipoles. Converge both before comparing energies.
    fixture = work / "converged-fixture"
    shutil.copytree(FIXTURE, fixture)
    settings = read(fixture / "mbx.json")
    settings["MBX"]["dipole_tolerance"] = 1.0e-22
    write(fixture / "mbx.json", settings)
    native = field_placement(binary, work / "converged-native", False, guest_gpu=False, fixture=fixture, cycles=7)
    device = field_placement(binary, work / "converged-device", True, fixture=fixture, cycles=7)
    compare_trace(native[2], device[2])
    assert native[1] == device[1]
    compare_terms(native[0]["mbxRawEnergyTerms [kcal/mol]"], device[0]["mbxRawEnergyTerms [kcal/mol]"])
    # An accepted state's device cache need not survive a restart inside a block.
    _, resumed_coords, resumed_trace, _ = field_placement(
        binary, work / "resumed", True, work / "cpu-field/restart_data.bin")
    assert resumed_coords == cpu_coords and resumed_trace
    compare_trace(cpu_trace[-len(resumed_trace):], resumed_trace)
    # Keep upstream's direct-polarization Hamiltonian when mutual induction is disabled.
    native, xyz, _ = small_system(binary, work / "direct-native", False, mutual=False, guest_gpu=False)
    direct, actual_xyz, counts = small_system(binary, work / "direct-gpu", True, mutual=False)
    assert xyz == actual_xyz and counts["gpu_framework_calls"] > 0, counts
    compare_terms(native, direct)
    for label, options in (("spline", {"spline": 4}), ("mixture", {"guests": ("h2o", "co2")})):
        reference, xyz, _ = small_system(binary, work / (label + "-off"), False, **options)
        actual, actual_xyz, counts = small_system(binary, work / (label + "-on"), True, **options)
        assert xyz == actual_xyz and counts["gpu_framework_calls"] == 0 and counts["site_evaluations"] > 0, counts
        compare_terms(reference, actual)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        check(args.binary.resolve(strict=True), Path(directory))
