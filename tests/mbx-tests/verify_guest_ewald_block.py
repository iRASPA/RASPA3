"""Check the guest Ewald reference of MBX blocks in short GCMC runs of co2 in Mg-MOF-74.

The input is examples/raspa3_mbx/6_gcmc_co2_mg_mof74 with blocks of 7 inner moves and 5 moves in each cycle.
The runs are:
  guest-ewald         MBXBlockGuestEwald true, framework field cache on, 28 production cycles. The binary restart
                      of cycle 18 has 6 inner moves of block 12.
  resumed             continues from that restart with the same input. Blocks 12 to 19 agree with guest-ewald.
  resumed-option-off  continues without MBXBlockGuestEwald. Block 12 keeps the guest Ewald reference of its start.
                      The blocks after it use the legacy reference.
  resumed-ineligible  continues with the framework field cache off. The run stops with an error.
  legacy              no MBXBlockGuestEwald, 7 cycles.
  explicit-false      MBXBlockGuestEwald false, 7 cycles. The run is identical to legacy.
  fallback            MBXBlockGuestEwald true, framework field cache off, 3 cycles. The run writes the reason one
                      time and uses the legacy reference.
  fallback-legacy     no MBXBlockGuestEwald, framework field cache off, 3 cycles. The run is identical to fallback.

Units: gaps, beta, potential energies and the error column are in internal units (10 J/mol). The energy terms of
the MBX_GE_BLOCK lines are in kcal/mol.
"""
import argparse
from collections import Counter
import csv
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

FIXTURE = Path(__file__).resolve().parents[2] / "examples/raspa3_mbx/6_gcmc_co2_mg_mof74"
BLOCK_LENGTH = 7  # inner moves in one block
STEPS_PER_CYCLE = 5  # RASPA_MBX_STEPS_PER_CYCLE
CYCLES = 28  # production cycles of the long runs
RESTART_EVERY = 18  # cycles, WriteBinaryRestartEvery
RESTART_BLOCK = RESTART_EVERY * STEPS_PER_CYCLE // BLOCK_LENGTH  # the block that is pending in the restart
SHORT_CYCLES = 7  # legacy runs with the framework field cache: 5 blocks
FALLBACK_CYCLES = 3  # runs without the framework field cache: 2 blocks
RUN_TIMEOUT = 1800  # s, for one raspa3 run

# RASPA units (src/foundationkit/units.ixx and units.cpp).
ENERGY_UNIT = 1.6605402e-27 * 1e-10 * 1e-10 / (1e-12 * 1e-12)  # J, internal energy unit of one particle
AVOGADRO = 6.0221419947e23  # 1/mol
GAS_CONSTANT = 8.314464919  # J/(mol K)
TO_KCAL = ENERGY_UNIT * AVOGADRO / 4184.0  # kcal/mol for one internal energy unit

FALLBACK_PREFIX = "MBX block guest Ewald reference is not used: "
PENDING_ERROR = "The pending MBX block uses the guest Ewald reference, but the system is not eligible now"
HOST_CACHE_REASON = "the framework field cache is off"

STATS_KEYS = ("exact_calls", "surrogate_calls", "exact_hits", "surrogate_hits", "host_builds", "host_calls",
              "site_evaluations", "site_hits", "gpu_pme_calls", "guest_ewald_reference_calls",
              "electrostatics_skipped", "guest_ewald_rebuilds", "guest_ewald_commits", "guest_ewald_trials")
GUEST_EWALD_STATS = ("guest_ewald_reference_calls", "electrostatics_skipped", "guest_ewald_rebuilds",
                     "guest_ewald_commits", "guest_ewald_trials")

# Fields of MBX_BLOCK and MBX_EQUIL_BLOCK after the name. Inductions and the potential energy in internal units.
BLOCK_FIELDS = ("completed", "length", "oldN", "candidateN", "N", "insertions", "deletions", "oldInduction",
                "candidateInduction", "logRatio", "uniform", "accepted", "oldHash", "candidateHash", "finalHash",
                "potentialEnergy", "oldCorrection", "candidateCorrection")
BLOCK_INTEGERS = {"completed", "length", "oldN", "candidateN", "N", "insertions", "deletions", "accepted", "oldHash",
                  "candidateHash", "finalHash"}
# Fields of MBX_GE_BLOCK after the name. Gaps, beta and the error in internal units, the other terms in kcal/mol.
GE_FIELDS = ("completed", "production", "oldGap", "candidateGap", "beta", "logRatio", "uniform", "accepted",
             "induction", "hostGuestMBX", "hostGuestReference", "guestGuestPME", "guestGuestDirect", "error")
GE_INTEGERS = {"completed", "production", "accepted"}


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write(path, data):
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def parse_trace(text):
    """Return the block records of a stdout text in their order.

    Each record is a dict: "kind" (MBX_BLOCK or MBX_EQUIL_BLOCK), "fields" (the text values) and "ge" (the text
    values of the MBX_GE_BLOCK line, or None). An MBX_GE_BLOCK line must come directly after the block line with the
    same block index.
    """
    blocks = []
    previous = None
    for line in text.splitlines():
        name, _, rest = line.partition(",")
        if name in ("MBX_BLOCK", "MBX_EQUIL_BLOCK"):
            fields = rest.split(",")
            assert len(fields) == len(BLOCK_FIELDS), f"block line with {len(fields)} fields: {line}"
            previous = {"kind": name, "fields": fields, "ge": None}
            blocks.append(previous)
            continue
        if name == "MBX_GE_BLOCK":
            fields = rest.split(",")
            assert len(fields) == len(GE_FIELDS), f"MBX_GE_BLOCK line with {len(fields)} fields: {line}"
            assert previous is not None, f"MBX_GE_BLOCK line not directly after its block line: {line}"
            assert fields[0] == previous["fields"][0], f"MBX_GE_BLOCK of another block: {line}"
            previous["ge"] = fields
        previous = None
    return blocks


def values(fields, names, integers):
    return {name: int(text) if name in integers else float(text) for name, text in zip(names, fields)}


def block_values(record):
    return values(record["fields"], BLOCK_FIELDS, BLOCK_INTEGERS)


def ge_values(record):
    return values(record["ge"], GE_FIELDS, GE_INTEGERS)


def close(a, b, rel=1e-9, absolute=1e-9):
    return math.isclose(a, b, rel_tol=rel, abs_tol=absolute)


def check_blocks(blocks, beta, label, block_length=BLOCK_LENGTH):
    """Check the algebra of each block and the chains between consecutive blocks. Returns a summary."""
    summary = Counter()
    largest = {"pme_minus_direct_per_molecule [kcal/mol]": 0.0, "abs_error [internal]": 0.0,
               "host_mbx_minus_reference [kcal/mol]": 0.0}
    previous = None
    for record in blocks:
        b = block_values(record)
        where = f"{label}, block {b['completed']}"
        accepted = b["accepted"] == 1
        assert b["accepted"] in (0, 1), where
        assert b["length"] == block_length, where
        assert b["candidateN"] - b["oldN"] == b["insertions"] - b["deletions"], where
        assert b["N"] == (b["candidateN"] if accepted else b["oldN"]), where
        assert b["finalHash"] == (b["candidateHash"] if accepted else b["oldHash"]), where
        log_ratio, uniform = b["logRatio"], b["uniform"]
        assert math.isfinite(log_ratio) and 0.0 <= uniform < 1.0, where
        # The driver accepts when log(u) < min(0, logRatio). Values within 1e-12 are not checked (rounding of log).
        log_uniform = math.log(uniform) if uniform > 0.0 else -math.inf
        if abs(log_uniform - min(0.0, log_ratio)) > 1e-12:
            assert accepted == (log_uniform < min(0.0, log_ratio)), where
        else:
            summary["borderline_acceptance_tests"] += 1
        if previous is not None:
            p = block_values(previous)
            assert b["completed"] == p["completed"] + 1, where
            # All moves of a cycle are in blocks. Thus a block starts at the final state of the block before it.
            assert b["oldHash"] == p["finalHash"] and b["oldN"] == p["N"], where
            retained = p["candidateInduction"] if p["accepted"] else p["oldInduction"]
            assert close(b["oldInduction"], retained, absolute=1e-9 * max(1.0, abs(retained))), where

        if record["ge"] is None:
            summary["legacy_blocks"] += 1
            expected = -beta * (b["candidateCorrection"] - b["oldCorrection"])
            scale = max(1.0, beta * (abs(b["candidateCorrection"]) + abs(b["oldCorrection"])))
            assert abs(log_ratio - expected) <= 1e-12 * scale, (where, log_ratio, expected)
        else:
            summary["guest_ewald_blocks"] += 1
            g = ge_values(record)
            # The two lines give the same acceptance test.
            assert record["ge"][5:8] == record["fields"][9:12], where
            assert g["production"] == (1 if record["kind"] == "MBX_BLOCK" else 0), where
            assert close(g["beta"], beta, rel=1e-12, absolute=0.0), where
            old_gap, candidate_gap = g["oldGap"], g["candidateGap"]
            expected = -beta * (candidate_gap - old_gap)
            scale = max(1.0, beta * (abs(candidate_gap) + abs(old_gap)))
            assert abs(log_ratio - expected) <= 1e-12 * scale, (where, log_ratio, expected)
            # The induction of the candidate is the same MBX value in both lines.
            induction = b["candidateInduction"] * TO_KCAL
            assert close(g["induction"], induction, rel=1e-10, absolute=1e-10), (where, g["induction"], induction)
            # D(y) = induction + (host-guest MBX - host-guest reference) + (guest-guest PME - guest-guest direct).
            terms = (g["induction"], g["hostGuestMBX"], -g["hostGuestReference"], g["guestGuestPME"],
                     -g["guestGuestDirect"])
            gap = math.fsum(terms)
            tolerance = 1e-9 * max(1.0, sum(abs(t) for t in terms))
            assert abs(candidate_gap * TO_KCAL - gap) <= tolerance, (where, candidate_gap * TO_KCAL, gap)
            host = g["hostGuestMBX"] - g["hostGuestReference"]
            assert abs(host) <= 1e-8 * max(1.0, abs(g["hostGuestMBX"])), (where, host)
            # The direct sum with the default precision 1e-6 is lower by approximately 1.5e-3 kcal/mol for each
            # molecule (truncation of the wave vectors). The PME mesh error of MBX is smaller. A wrong charge,
            # damping or image changes the difference by much more.
            difference = g["guestGuestPME"] - g["guestGuestDirect"]
            assert abs(difference) <= 0.01 * b["candidateN"] + 0.02, (where, difference)
            assert abs(g["error"]) <= max(1e-3, 1e-7 * abs(b["potentialEnergy"])), (where, g["error"])
            if previous is not None and previous["ge"] is not None:
                p = ge_values(previous)
                retained = p["candidateGap"] if p["accepted"] else p["oldGap"]
                assert abs(old_gap - retained) <= 1e-9 * max(1.0, abs(retained)), (where, old_gap, retained)
                summary["checked_gap_links"] += 1
            if b["candidateN"]:
                largest["pme_minus_direct_per_molecule [kcal/mol]"] = max(
                    largest["pme_minus_direct_per_molecule [kcal/mol]"], abs(difference) / b["candidateN"])
            largest["abs_error [internal]"] = max(largest["abs_error [internal]"], abs(g["error"]))
            largest["host_mbx_minus_reference [kcal/mol]"] = max(
                largest["host_mbx_minus_reference [kcal/mol]"], abs(host))
        summary["accepted" if accepted else "rejected"] += 1
        previous = record
    return {**summary, **largest} if summary["guest_ewald_blocks"] else dict(summary)


def compare_blocks(actual, expected, label):
    """Integer fields must be equal. Real fields must agree to 1e-9 (relative or absolute). The error column of the
    guest Ewald lines is not compared: check_blocks bounds it."""
    assert len(actual) == len(expected), (label, len(actual), len(expected))
    for a, e in zip(actual, expected):
        where = f"{label}, block {e['fields'][0]}"
        assert a["kind"] == e["kind"] and (a["ge"] is None) == (e["ge"] is None), where
        for name, x, y in zip(BLOCK_FIELDS, a["fields"], e["fields"]):
            if name in BLOCK_INTEGERS:
                assert x == y, (where, name, x, y)
            else:
                assert close(float(x), float(y)), (where, name, x, y)
        if e["ge"] is not None:
            for name, x, y in zip(GE_FIELDS, a["ge"], e["ge"]):
                if name in GE_INTEGERS:
                    assert x == y, (where, name, x, y)
                elif name != "error":
                    assert close(float(x), float(y)), (where, name, x, y)


def compare_json(actual, expected, where="restart"):
    """Compare two JSON documents. Numbers must agree to 1e-9 (relative or absolute)."""
    if isinstance(expected, dict):
        assert isinstance(actual, dict) and actual.keys() == expected.keys(), where
        for key in expected:
            compare_json(actual[key], expected[key], f"{where}/{key}")
    elif isinstance(expected, list):
        assert isinstance(actual, list) and len(actual) == len(expected), where
        for i, (a, e) in enumerate(zip(actual, expected)):
            compare_json(a, e, f"{where}/{i}")
    elif isinstance(expected, (int, float)) and not isinstance(expected, bool):
        assert isinstance(actual, (int, float)) and not isinstance(actual, bool), where
        assert close(float(actual), float(expected)), (where, actual, expected)
    else:
        assert actual == expected, (where, actual, expected)


def cache_stats(stderr):
    """Return the counters of the MBX_CACHE_STATS line. Other accelerator diagnostics may also be present."""
    records = [line for line in stderr.splitlines() if line.startswith("MBX_CACHE_STATS ")]
    assert len(records) == 1, f"{len(records)} MBX_CACHE_STATS lines"
    pairs = re.findall(r"(\w+)=(\d+)", records[0])
    assert set(STATS_KEYS).issubset(dict(pairs)), records[0]
    return {key: int(value) for key, value in pairs}


def fallback_messages(stderr):
    return [line for line in stderr.splitlines() if line.startswith(FALLBACK_PREFIX)]


def energy_log_types(path):
    """Return the number of rows of each move type in the energy-terms log, or None when there is no log."""
    if not path.exists():
        return None
    with path.open(encoding="utf-8", newline="") as stream:
        return Counter(row["type"] for row in csv.DictReader(stream))


def run(binary, path, *, cycles, guest_ewald=None, host_cache=True, checkpoint=None, energy_terms=False):
    """Run raspa3 in a new directory. A failed run is returned, not raised: the caller checks the return code."""
    path.mkdir()
    for name in ("co2.json", "force_field.json", "mbx.json", "Mg_MOF74_pacman.cif"):
        shutil.copyfile(FIXTURE / name, path / name)
    force_field = read(path / "force_field.json")
    force_field.update(UseDualCutOff=True, DualCutOff=6.0)
    write(path / "force_field.json", force_field)
    deck = read(FIXTURE / "simulation.json")
    deck.update(RandomSeed=42, NumberOfInitializationCycles=0, NumberOfEquilibrationCycles=0,
                NumberOfProductionCycles=cycles, PrintEvery=cycles, WriteRestartEvery=cycles,
                WriteBinaryRestartEvery=RESTART_EVERY)
    system = deck["Systems"][0]
    system.update(MBXCacheFrameworkField=host_cache, MBXReuseStateEnergy=True, MBXCBMCBlockLength=BLOCK_LENGTH,
                  OutputPDBMovie=False, ComputeDensityGrid=False, PrintEnergyTerms=energy_terms)
    if guest_ewald is not None:
        system["MBXBlockGuestEwald"] = guest_ewald
    deck["Components"][0]["CreateNumberOfMolecules"] = 3
    if checkpoint:
        shutil.copyfile(checkpoint, path / "input.bin")
        deck.update(RestartFromBinaryFile=True, BinaryRestartFileName="input.bin", RandomSeed=12345)
    write(path / "simulation.json", deck)
    env = {k: v for k, v in os.environ.items() if not k.startswith("RASPA_MBX_")}
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", RASPA_MBX_STEPS_PER_CYCLE=str(STEPS_PER_CYCLE),
               RASPA_MBX_TRACE_BLOCKS="1", RASPA_MBX_CACHE_STATS="1")
    with (path / "stdout.log").open("w", encoding="utf-8") as out, \
            (path / "stderr.log").open("w", encoding="utf-8") as err:
        completed = subprocess.run([str(binary)], cwd=path, env=env, stdout=out, stderr=err, timeout=RUN_TIMEOUT,
                                   check=False)
    stdout = (path / "stdout.log").read_text(encoding="utf-8", errors="replace")
    stderr = (path / "stderr.log").read_text(encoding="utf-8", errors="replace")
    result = {"path": path, "returncode": completed.returncode, "stdout": stdout, "stderr": stderr,
              "blocks": parse_trace(stdout), "output": None, "status": None, "restart": None,
              "restart_bytes": None}
    if completed.returncode == 0:
        output, = (path / "output").glob("output*.json")
        restart, = (path / "output").glob("restart*.json")
        document = read(output)
        result["output"] = document["output"]
        # A continuation writes no header. Its output can thus have no initial conditions.
        result["status"] = document.get("initialization", {}).get("initialConditions")
        result["restart_bytes"] = restart.read_bytes()
        result["restart"] = json.loads(result["restart_bytes"])
        result["stats"] = cache_stats(stderr)
    return result


def require_success(result):
    assert result["returncode"] == 0, (str(result["path"]), result["returncode"], result["stderr"][-3000:])


def check(binary, root):
    deck = read(FIXTURE / "simulation.json")
    temperature = deck["Systems"][0]["ExternalTemperature"]  # K
    expected_beta = ENERGY_UNIT * AVOGADRO / (GAS_CONSTANT * temperature)  # 1/internal energy unit

    # Guest Ewald reference with the binary restart at cycle 18.
    main = run(binary, root / "guest-ewald", cycles=CYCLES, guest_ewald=True, energy_terms=True)
    require_success(main)
    status = main["status"]
    assert status is not None and status.get("MBXBlockGuestEwald") is True, status
    beta = status["beta"]
    assert math.isclose(beta, expected_beta, rel_tol=1e-12), (beta, expected_beta)
    assert not fallback_messages(main["stderr"])
    blocks = main["blocks"]
    assert len(blocks) == CYCLES * STEPS_PER_CYCLE // BLOCK_LENGTH
    assert all(record["ge"] is not None for record in blocks)
    summary = check_blocks(blocks, beta, "guest-ewald")
    stats = main["stats"]
    assert stats["exact_calls"] > 0 and stats["host_builds"] > 0, stats
    # The upstream engine counts incremental and ordinary reference evaluations as surrogate calls.
    assert 0 < stats["electrostatics_skipped"] <= stats["surrogate_calls"], stats
    for key in ("guest_ewald_reference_calls", "electrostatics_skipped", "guest_ewald_rebuilds",
                "guest_ewald_trials"):
        assert stats[key] > 0, (key, stats)
    assert main["output"]["MBXBlockClock"]["completedBlocks"] == len(blocks)
    rows = energy_log_types(main["path"] / "output/energy_terms.s0.csv") or Counter()
    accepted_production = sum(1 for r in blocks if r["kind"] == "MBX_BLOCK" and r["fields"][11] == "1")
    assert rows["cbmc_guest_ewald_block"] == accepted_production, (rows, accepted_production)
    assert rows["cbmc_induction_block"] == 0, rows

    # Continue the pending block 12 with the same input.
    checkpoint = main["path"] / "restart_data.bin"
    resumed = run(binary, root / "resumed", cycles=CYCLES, guest_ewald=True, checkpoint=checkpoint)
    require_success(resumed)
    compare_blocks(resumed["blocks"], blocks[RESTART_BLOCK:], "resumed")
    check_blocks(resumed["blocks"], beta, "resumed")
    assert resumed["output"]["MBXBlockClock"] == main["output"]["MBXBlockClock"]
    compare_json(resumed["restart"], main["restart"])
    resumed_stats = resumed["stats"]
    assert 0 < resumed_stats["electrostatics_skipped"] <= resumed_stats["surrogate_calls"], resumed_stats

    # Without the option the pending block keeps its reference. The next blocks use the legacy reference.
    option_off = run(binary, root / "resumed-option-off", cycles=CYCLES, checkpoint=checkpoint)
    require_success(option_off)
    tail = option_off["blocks"]
    assert len(tail) == len(blocks) - RESTART_BLOCK
    assert tail[0]["ge"] is not None and all(record["ge"] is None for record in tail[1:])
    compare_blocks(tail[:1], blocks[RESTART_BLOCK:RESTART_BLOCK + 1], "resumed-option-off")
    option_off_summary = check_blocks(tail, beta, "resumed-option-off")
    # The pending block 12 has one inner move left. That move can return before MBX (no molecule, overlap,
    # failed growth), so the guest Ewald call count depends on the trajectory. tail[0]["ge"], compare_blocks and
    # the error bound of check_blocks show that block 12 kept its reference.
    assert option_off["stats"]["surrogate_calls"] > 0, option_off["stats"]
    assert not fallback_messages(option_off["stderr"])

    # The pending block needs the guest Ewald reference. Without the framework field cache the run must stop.
    ineligible = run(binary, root / "resumed-ineligible", cycles=CYCLES, guest_ewald=True, host_cache=False,
                     checkpoint=checkpoint)
    text = ineligible["stderr"] + ineligible["stdout"]
    assert ineligible["returncode"] != 0, "resumed-ineligible: the run must stop with an error"
    # An executable without the key refuses it as unknown input. That is not the error of this case.
    assert "Unknown system input" not in text, text[-2000:]
    assert PENDING_ERROR in text and HOST_CACHE_REASON in text, text[-2000:]
    assert not ineligible["blocks"], "resumed-ineligible: no block may complete"

    # Legacy reference: the option omitted and the option false give the same run.
    legacy = run(binary, root / "legacy", cycles=SHORT_CYCLES)
    explicit = run(binary, root / "explicit-false", cycles=SHORT_CYCLES, guest_ewald=False)
    for result in (legacy, explicit):
        require_success(result)
        assert len(result["blocks"]) == SHORT_CYCLES * STEPS_PER_CYCLE // BLOCK_LENGTH
        assert all(record["ge"] is None for record in result["blocks"])
        assert all(result["stats"][key] == 0 for key in GUEST_EWALD_STATS), result["stats"]
        assert result["stats"]["surrogate_calls"] > 0, result["stats"]
        assert not fallback_messages(result["stderr"])
    legacy_summary = check_blocks(legacy["blocks"], beta, "legacy")
    assert "MBXBlockGuestEwald" not in legacy["status"], legacy["status"]
    assert explicit["status"].get("MBXBlockGuestEwald") is False, explicit["status"]
    assert explicit["blocks"] == legacy["blocks"] and explicit["restart_bytes"] == legacy["restart_bytes"]
    assert explicit["output"]["MCMoveStatistics"] == legacy["output"]["MCMoveStatistics"]
    assert explicit["stats"] == legacy["stats"]
    # The first block starts from the same configuration in both references.
    assert legacy["blocks"][0]["fields"][12] == blocks[0]["fields"][12]
    same_candidates = sum(a["fields"][13] == b["fields"][13] for a, b in zip(legacy["blocks"], blocks))

    # Fallback: the option is on, but the system is not eligible. The run is the legacy run.
    fallback = run(binary, root / "fallback", cycles=FALLBACK_CYCLES, guest_ewald=True, host_cache=False)
    fallback_legacy = run(binary, root / "fallback-legacy", cycles=FALLBACK_CYCLES, host_cache=False)
    for result in (fallback, fallback_legacy):
        require_success(result)
        assert len(result["blocks"]) == FALLBACK_CYCLES * STEPS_PER_CYCLE // BLOCK_LENGTH
        assert all(record["ge"] is None for record in result["blocks"])
        assert all(result["stats"][key] == 0 for key in GUEST_EWALD_STATS), result["stats"]
    messages = fallback_messages(fallback["stderr"])
    assert len(messages) == 1 and HOST_CACHE_REASON in messages[0], messages
    print(messages[0])
    assert not fallback_messages(fallback_legacy["stderr"])
    assert fallback["status"].get("MBXBlockGuestEwald") is True, fallback["status"]
    assert fallback["blocks"] == fallback_legacy["blocks"]
    assert fallback["restart_bytes"] == fallback_legacy["restart_bytes"]
    assert fallback["output"]["MCMoveStatistics"] == fallback_legacy["output"]["MCMoveStatistics"]
    assert fallback["stats"] == fallback_legacy["stats"]
    check_blocks(fallback["blocks"], beta, "fallback")

    result = {"guest_ewald": summary, "guest_ewald_cache_stats": stats, "energy_log_rows": dict(rows),
              "matched_restart_blocks": len(resumed["blocks"]), "option_off_after_restart": option_off_summary,
              "legacy": legacy_summary, "legacy_blocks_with_the_same_candidate": same_candidates,
              "fallback_message": messages[0]}
    write(root / "result.json", result)
    print(json.dumps(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--output", type=Path, help="keep inputs, logs and results in a new directory")
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
    if args.output:
        args.output.mkdir(parents=True)
        check(binary, args.output)
    else:
        with tempfile.TemporaryDirectory() as work:
            check(binary, Path(work))
