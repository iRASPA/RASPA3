"""Check that isotropic pressure uses the configured water polynomials."""
import argparse
import json
from pathlib import Path
import tempfile

from verify_flexible_water_pressure import run_case, water


def check(binary, root):
    coords = (water([7.0, 7.0, 7.0], 0.98, 106.0)
              + water([9.8, 7.0, 7.0], 0.96, 104.5)
              + water([8.2, 9.7, 7.15], 0.96, 104.5))
    cases = (("full", None), ("no-trimer", {"ignore_3b_poly": [["h2o"] * 3]}),
             ("no-dimer", {"ignore_2b_poly": [["h2o"] * 2]}))
    pressures = {}
    for name, overrides in cases:
        ref, gpu = (run_case(binary, root / f"{name}-{int(device)}", [24.92] * 3,
                             coords, device, mbx_overrides=overrides) for device in (False, True))
        terms = ref["mbxRawEnergyTerms [kcal/mol]"]
        assert (terms["threeBody (3B)"] == 0.0) == (name == "no-trimer"), terms
        assert (terms["twoBody (2B)"] == 0.0) == (name == "no-dimer"), terms
        pressure = ref["flexibleWaterExcessPressure [bar]"]
        device_pressure = gpu["flexibleWaterExcessPressure [bar]"]
        assert abs(device_pressure - pressure) < 5e-4, (name, pressure, device_pressure)
        pressures[name] = [pressure, device_pressure]
    for name in ("no-trimer", "no-dimer"):
        assert abs(pressures["full"][0] - pressures[name][0]) > 5e-4, pressures
    print(json.dumps(pressures, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        check(args.binary.resolve(), Path(folder))
