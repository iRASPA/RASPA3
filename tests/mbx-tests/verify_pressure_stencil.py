"""Exercise flexible-water pressure samples at PME and minimum-image boundaries."""
import argparse
import json
from pathlib import Path
import tempfile

from verify_flexible_water import water
from verify_flexible_water_pressure import run_case


def exercise(binary, root):
    coordinates = water([6.8, 7.9, 6.2], 0.981, 111.0) + water([9.7, 8.15, 6.4], 0.96, 104.5)
    cases = [
        ("empty-interval", [24.0, 25.599999999999998, 28.0], {}, "native_mesh_boundary", "native_mesh_boundary"),
        ("one-ulp-interval", [21.2, 21.199999999999996, 30.0], {}, "native_mesh_boundary", "native_mesh_boundary"),
        ("dispersion-boundary", [21.2, 21.199999999999996, 30.0], {"grid_density_elec": 1.9},
         "native_mesh_boundary", "native_mesh_boundary"),
        ("contracted-cutoff", [20.00004] * 3, {"realspace_cutoff": 10.0}, "native_cutoff_boundary", "gpu_isotropic"),
        ("inside-cutoff", [20.001] * 3, {"realspace_cutoff": 10.0}, "gpu_isotropic", "gpu_isotropic"),
        ("explicit-electrostatics", [24.92] * 3, {"grid_fftdim_elec": [60, 60, 64]},
         "native_explicit_mesh", "native_explicit_mesh"),
        ("explicit-dispersion", [24.92] * 3, {"grid_fftdim_disp": [60, 60, 64]},
         "native_explicit_mesh", "native_explicit_mesh"),
    ]
    rows = []
    for name, cell, overrides, route, half_route in cases:
        ref = run_case(binary, root / f"{name}-native", cell, coordinates, False, mbx_overrides=overrides)
        sample = run_case(binary, root / f"{name}-probe", cell, coordinates, True, mbx_overrides=overrides)
        p0 = ref["flexibleWaterExcessPressure [bar]"]
        p = sample["flexibleWaterExcessPressure [bar]"]
        half = sample["flexibleWaterExcessPressure halfStep [bar]"]
        assert sample["pressureSampleBackend"] == route, (name, sample)
        assert sample["pressureSampleBackend halfStep"] == half_route, (name, sample)
        assert abs(p - p0) < 5.e-4 and abs(half - p0) < 5.e-4, (name, p0, p, half)
        assert sample["mbxRawEnergyTerms [kcal/mol]"] == ref["mbxRawEnergyTerms [kcal/mol]"], name
        rows.append(dict(case=name, cell_angstrom=cell, native_bar=p0, sampled_bar=p, halfstep_bar=half,
                         backend=route, halfstep_backend=half_route))
    (root / "pressure-stencil.json").write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.output:
        args.output.mkdir(parents=True, exist_ok=False)
        exercise(args.binary.resolve(), args.output.resolve())
    else:
        with tempfile.TemporaryDirectory() as folder:
            exercise(args.binary.resolve(), Path(folder))
