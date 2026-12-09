"""Compare active CO2 site potentials and fields from the compiled check-co2-spline.cu fixture."""
import argparse
import math
import os
from pathlib import Path
import re
import subprocess


def run(binary, enabled, override=None):
    env = dict(os.environ, MBX_GPU_CO2_SPLINE_REUSE=str(int(enabled)), MBX_GPU_PME_REUSE_STATS="1")
    argv = [binary] if override is None else [binary, str(int(override))]
    result = subprocess.run(argv, env=env, capture_output=True, text=True, check=True)
    record, = [line for line in result.stderr.splitlines() if line.startswith("MBX_GPU_CO2_SPLINE_STATS ")]
    counts = {key: int(value) for key, value in re.findall(r"(\w+)=(\d+)", record)}
    rows = [line.split() for line in result.stdout.splitlines()]
    return counts, rows


def compare_fields(reference, rows):
    assert len(reference) == len(rows) == 93
    errors = []
    for a, b in zip(reference, rows):
        assert len(a) == len(b) == 6 and a[:2] == b[:2], (a, b)
        for x, y in zip(map(float, a[2:]), map(float, b[2:])):
            assert math.isfinite(x) and math.isfinite(y)
            assert math.isclose(x, y, abs_tol=1e-11, rel_tol=1e-12), (a, b)
            errors.append(abs(x - y))
    return max(errors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", type=Path)
    binary = parser.parse_args().fixture.resolve(strict=True)
    off, baseline = run(binary, False)
    on, accelerated = run(binary, True)
    off_override, forced_off = run(binary, True, False)
    on_override, forced_on = run(binary, False, True)
    assert off_override == off and on_override == on
    assert off["prepares"] == on["prepares"] == 10
    assert (off["allocations"], off["size_change_reuses"]) == (10, 0), off
    assert (on["allocations"], on["size_change_reuses"]) == (4, 6), on
    # Independent GPU charge spreads can differ in the last bits of the field.
    error = max(compare_fields(baseline, rows) for rows in (accelerated, forced_off, forced_on))
    print(f"{4 * len(baseline)} potential/field values per comparison, max abs difference {error:.3g}, "
          f"allocations {off['allocations']} -> {on['allocations']}, size-changing reuses {on['size_change_reuses']}")


if __name__ == "__main__":
    main()
