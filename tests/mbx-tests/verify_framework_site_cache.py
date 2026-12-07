"""Compare fixed-host site reuse with the same fully re-evaluated GCMC proposals."""
import argparse
from pathlib import Path
import tempfile

from verify_block_waste_recycling import cache_counts, run, write


def compare_counts(reference, cached):
    assert reference["site_hits"] == 0 and cached["site_hits"] > 0, (reference, cached)
    assert reference["site_evaluations"] == cached["site_evaluations"] + cached["site_hits"], (reference, cached)
    for key in ("exact_calls", "surrogate_calls", "exact_hits", "surrogate_hits", "host_calls", "host_builds"):
        assert reference[key] == cached[key], (key, reference, cached)


def check(binary, root):
    fixture = Path(__file__).resolve().parents[2] / "examples/raspa3_mbx/6_gcmc_co2_mg_mof74"
    option = "MBXReuseFrameworkSiteFields"
    # Fresh jobs omit the new key in the control. The fixed seed exercises a real outer rejection.
    off = run(binary, fixture, root / "default", enabled=True)
    on = run(binary, fixture, root / "enabled", enabled=True, system_options={option: True})
    output, coordinates, trace, wr = off
    assert on[1:] == (coordinates, trace, wr)
    assert on[0]["MCMoveStatistics"] == output["MCMoveStatistics"]
    assert on[0]["MBXBlockWasteRecycling"] == output["MBXBlockWasteRecycling"]
    assert len(trace) == 20 and any(int(block[11]) == 0 for block in trace)
    assert any(block[2] != block[3] for block in trace)
    counts = {name: cache_counts(root / name) for name in ("default", "enabled")}
    compare_counts(counts["default"], counts["enabled"])

    # Restore an in-flight block. Omitting the switch inherits it; explicit false turns it off.
    checkpoint = root / "enabled/restart_data.bin"
    for name, settings in [("inherit", {}), ("disable", {option: False})]:
        resumed = run(binary, fixture, root / name, checkpoint=checkpoint, system_options=settings)
        assert resumed[1:] == (coordinates, trace[12:], wr[12:]), name
        assert resumed[0]["MBXBlockWasteRecycling"] == output["MBXBlockWasteRecycling"], name
        counts[name] = cache_counts(root / name)
    compare_counts(counts["disable"], counts["inherit"])

    # Site reuse only applies when the framework field is evaluated through its periodic mesh.
    run(binary, fixture, root / "explicit-host", cycles=2,
        system_options={"MBXCacheFrameworkField": False, option: True})
    fallback = cache_counts(root / "explicit-host")
    assert fallback["exact_calls"] > 0
    assert fallback["host_calls"] == fallback["site_evaluations"] == fallback["site_hits"] == 0
    result = {"counts": counts, "explicitHost": fallback, "matchedBlocks": len(trace),
              "rejectedBlocks": sum(int(b[11]) == 0 for b in trace), "matchedRestartBlocks": len(trace[12:])}
    write(root / "result.json", result)
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--output", type=Path, help="keep inputs, logs and checks in a new directory")
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
    if args.output:
        args.output.mkdir(parents=True)
        check(binary, args.output)
    else:
        with tempfile.TemporaryDirectory() as work:
            check(binary, Path(work))
