"""Verify corrected equilibration blocks, phase boundaries, and restart with a pending proposal."""
import argparse
import math
from pathlib import Path
import tempfile

from verify_block_waste_recycling import cache_counts, read, run, write


def rows(directory, prefix):
    return [line.split(",")[1:] for line in (directory / "native.log").read_text().splitlines()
            if line.startswith(prefix + ",")]


def check_endpoints(blocks, beta):
    for i, b in enumerate(blocks):
        old_n, candidate_n, retained_n = map(int, b[2:5])
        # The block is decided on the mutual induction (the last two columns): the induced energy of the two
        # endpoints (columns 7 and 8) minus the direct polarization that the reference potential has.
        log_ratio, draw = map(float, b[9:11])
        old_induction, candidate_induction = map(float, b[16:18])
        accept = bool(int(b[11]))
        assert math.isclose(log_ratio, -beta * (candidate_induction - old_induction),
                            rel_tol=1e-12, abs_tol=1e-12), b
        assert accept == (math.log(draw) < min(0.0, log_ratio))
        assert retained_n == (candidate_n if accept else old_n)
        assert b[14] == (b[13] if accept else b[12])
        if i:
            assert b[12] == blocks[i-1][14]


def check(binary, root):
    fixture = Path(__file__).resolve().parents[2] / "examples/raspa3_mbx/6_gcmc_co2_mg_mof74"
    switch = "MBXBlockDuringEquilibration"
    controls = dict(NumberOfEquilibrationCycles=5, OptimizeMCMovesEvery=3, WriteBinaryRestartEvery=3,
                    WriteRestartEvery=1, PrintEvery=1)

    def simulation(name, option=None, checkpoint=None):
        settings = {"MBXReuseFrameworkSiteFields": True}
        if option is not None:
            settings[switch] = option
        return run(binary, fixture, root / name, enabled=True, checkpoint=checkpoint,
                   system_options=settings, simulation_options=controls, cycles=2, production_steps=7)

    control = simulation("default")
    enabled = simulation("enabled", True)
    output, coords, production, wr = enabled
    assert not rows(root/"default", "MBX_EQUIL_BLOCK")
    eq = rows(root/"enabled", "MBX_EQUIL_BLOCK")
    clocks = [list(map(int, r)) for r in rows(root/"enabled", "MBX_EQUIL_BLOCK_CLOCK")]
    assert [r[1] for r in clocks] == [21, 20, 20, 23, 21], clocks
    assert [r[2] for r in clocks] == [21, 41, 61, 84, 105]
    assert [r[5] for r in clocks] == [0, 6, 5, 0, 0]
    assert [r[6] for r in clocks] == [1, 0, 0, 3, 1]
    assert len(eq) == 15 and all(int(b[0]) == i and int(b[1]) == 7 for i,b in enumerate(eq))
    assert len(production) == len(wr) == 2 and [int(b[0]) for b in production] == [0, 1]
    assert output["MBXBlockWasteRecycling"]["completedBlockSamples"] == 2
    assert output["MBXBlockClock"]["completedBlocks"] == 2
    assert output["MBXBlockClock"]["selectedMoves"] == 14
    assert not rows(root/"enabled", "MBX_EQUIL_BLOCK_WR")
    document = read(next((root/"enabled/output").glob("output*.json")))
    beta = document["initialization"]["initialConditions"]["beta"]
    check_endpoints(eq, beta)
    check_endpoints(production, beta)
    assert eq[-1][14] == production[0][12]
    assert abs(output["drift"]["Total potential energy [K]"]) < 1e-6

    # Three cycles into equilibration there are five inner selections pending in block nine.
    checkpoint = root / "enabled/restart_data.bin"
    resumed = simulation("inherit", checkpoint=checkpoint)
    assert resumed[1:] == (coords, production, wr)
    assert rows(root/"inherit", "MBX_EQUIL_BLOCK") == eq[8:]
    assert rows(root/"inherit", "MBX_EQUIL_BLOCK_CLOCK") == rows(root/"enabled", "MBX_EQUIL_BLOCK_CLOCK")[3:]
    for key in ("MCMoveStatistics", "MBXBlockWasteRecycling", "MBXBlockClock"):
        assert resumed[0][key] == output[key]

    # A request to disable the switch honours the outstanding seven-selection proposal.
    switched = simulation("switch-off", False, checkpoint=checkpoint)
    close = rows(root/"switch-off", "MBX_EQUIL_BLOCK")
    assert close == eq[8:9], close
    assert switched[0]["MBXBlockWasteRecycling"]["completedBlockSamples"] == 2

    disabled = simulation("explicit-off", False, checkpoint=root/"default/restart_data.bin")
    assert disabled[1:] == control[1:] and not rows(root/"explicit-off", "MBX_EQUIL_BLOCK")
    newly_enabled = simulation("switch-on", True, checkpoint=root/"default/restart_data.bin")
    assert rows(root/"switch-on", "MBX_EQUIL_BLOCK")
    assert newly_enabled[0]["MBXBlockWasteRecycling"]["completedBlockSamples"] == 2
    evidence = {"equilibrationBlocks": len(eq), "productionBlocks": len(production),
                "equilibrationClock": clocks, "inheritedContinuationBlocks": len(eq[8:]),
                "disabledAfterPendingBlocks": len(close),
                "counts": {mode: cache_counts(root/mode) for mode in ("default", "enabled")}}
    write(root/"result.json", evidence)
    print(evidence)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
    if args.output:
        args.output.mkdir(parents=True)
        check(binary, args.output)
    else:
        with tempfile.TemporaryDirectory() as work:
            check(binary, Path(work))
