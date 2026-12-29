#!/usr/bin/env python3
"""Run native single- and two-component TMMC tests in new case directories."""
import argparse
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def ideal_gas(work):
    atom = {"name": "X", "framework": False, "print_to_output": True,
            "element": "Ar", "print_as": "Ar", "mass": 39.948, "charge": 0.0}
    interaction = {"name": "X", "type": "lennard-jones", "parameters": [0.0, 1.0]}
    ff = {"MixingRule": "Lorentz-Berthelot", "TruncationMethod": "truncated",
          "TailCorrections": False, "CutOffVDW": 6.0, "PseudoAtoms": [atom],
          "SelfInteractions": [interaction]}
    write_json(work / "force_field.json", ff)
    molecule = {"CriticalTemperature": 150.687, "CriticalPressure": 4863000.0,
                "AcentricFactor": 0.0, "Type": "rigid", "pseudoAtoms": [["X", [0., 0., 0.]]]}
    for name in ("A", "B"):
        write_json(work / (name + ".json"), molecule)


def mbx_gas(work, source):
    # Use the same reviewed molecule coordinates and pseudo atoms as the native MBX examples.
    examples = source / "examples/raspa3_mbx"
    sources = [examples / "5_water_npt", examples / "4_gcmc_co2_adsorption"]
    pseudo_atoms, interactions = [], []
    for name, case in zip(("h2o", "co2"), sources):
        molecule = read_json(case / (name + ".json"))
        write_json(work / (name + ".json"), molecule)
        needed = {atom[0] for atom in molecule["pseudoAtoms"]}
        ff = read_json(case / "force_field.json")
        pseudo_atoms.extend(atom for atom in ff["PseudoAtoms"] if atom["name"] in needed)
        interactions.extend(atom for atom in ff["SelfInteractions"] if atom["name"] in needed)
    write_json(work / "force_field.json", {"MixingRule": "Lorentz-Berthelot",
               "TruncationMethod": "truncated", "TailCorrections": False, "CutOffVDW": 9.0,
               "PseudoAtoms": pseudo_atoms, "SelfInteractions": interactions})
    write_json(work / "mbx.json", read_json(sources[0] / "mbx.json"))


def matrix(work, pattern="*statistics*.txt"):
    path, = (work / "tmmc").glob(pattern)
    labels, rows = [], []
    for line in path.read_text(encoding="utf-8").splitlines():
        column = re.match(r"^# column (\d+):\s*(.+)", line)
        if column:
            labels.append(column[2].strip())
        if re.match(r"^\s*\d+\s+", line):
            rows.append(list(map(float, line.split())))
    if not rows or any(len(row) != len(labels) for row in rows):
        raise AssertionError(f"Empty or malformed matrix: {path}")
    return labels, rows


def get_deck(work, source, modern, kind):
    use_mbx = kind.startswith("mbx")
    fixed = kind in ("fixed", "cbmc-fixed", "mbx-fixed", "coordinates")
    one_axis = kind in ("legacy", "cation")
    # z_i = V f_i / (k_B T). Set z_A=1/2, z_B=7/2 by choosing total z=4.
    temperature, length = 300.0, 24.0
    # RASPA takes the Boltzmann constant as the gas constant per particle.
    boltzmann = 8.314464919 / 6.0221419947e23
    pressure = 4 * boltzmann * temperature / (length * 1e-10) ** 3
    system = {"Type": "Box", "BoxLengths": [length] * 3, "ExternalTemperature": temperature,
              "ExternalPressure": pressure, "ChargeMethod": "Ewald" if use_mbx else "None",
              "MacroStateUseBias": False}
    if use_mbx:
        mbx_gas(work, source)
        names = ["h2o", "co2"]
        system.update(UseMBX=True, MBXSettingsFile="mbx.json", PrintEnergyTerms=True)
    else:
        ideal_gas(work)
        names = ["A", "B"]
    components = [{"Name": name, "MoleculeDefinition": ".", "SwapConventionalProbability": 1.,
                   "FugacityCoefficient": 1., "MolFraction": fraction,
                   "CreateNumberOfMolecules": number}
                  for name, fraction, number in zip(names, (0.125, 0.875), (1, 2))]
    if "cbmc" in kind:
        for component in components:
            component["SwapProbability"] = component.pop("SwapConventionalProbability")
    if one_axis:
        components = components[:1]
        components[0].update(MolFraction=1.)
        if kind == "cation":
            components[0]["Type"] = "Cation"
        system.update(MacroStateMinimumNumberOfMolecules=0, MacroStateMaximumNumberOfMolecules=3)
    elif fixed:
        for component in components:
            n = component["CreateNumberOfMolecules"]
            component.update(MinMacrostate=n, MaxMacrostate=n)
    else:
        # The first component supplies only its upper bound and inherits the lower bound.
        system.update(MacroStateMinimumNumberOfMolecules=1, MacroStateMaximumNumberOfMolecules=3)
        components[0].update(MaxMacrostate=2)
        components[1].update(MinMacrostate=2, MaxMacrostate=3)
    if kind == "coordinates":
        # Load one molecule of each species, then have RASPA create the second B.
        system["RestartFileName"] = "coordinates.json"
        write_json(work / "coordinates.json", {"A": [[2., 3., 4.]], "B": [[14., 15., 16.]]})
        components[0]["CreateNumberOfMolecules"] = 0
        components[1]["CreateNumberOfMolecules"] = 1
    deck = {"SimulationType": "MonteCarloTransitionMatrix", "ForceField": ".",
            "RandomSeed": 74169, "PrintEvery": 5,
            "NumberOfInitializationCycles": 1, "NumberOfEquilibrationCycles": 1,
            "WriteBinaryRestartEvery": 7 if use_mbx else 111,
            "NumberOfProductionCycles" if modern else "NumberOfCycles": 12 if use_mbx else 200,
            "Systems": [system], "Components": components}
    if kind == "adaptive":
        system["MacroStateUseBias"] = True
        deck["NumberOfEquilibrationCycles"] = 40
        deck["NumberOfProductionCycles" if modern else "NumberOfCycles"] = 203
        deck["SampleTMMCEvery"] = 4
        deck["WriteTMMCEvery"] = 10
    write_json(work / "simulation.json", deck)


def closure(work):
    path, = (work / "output").glob("output_*.s0.json")
    output = read_json(path)["output"]
    total, mbx = "Total potential energy [K]", "MBX energy [K]"
    running, recomputed = output["runningEnergies"], output["recomputedEnergies"]
    tol = 1e-4  # K, about 2e-7 kcal/mol, for three-site molecules and the Ewald solver.
    for key in (total, mbx):
        assert abs(recomputed[key]) > 1e-10, (key, recomputed[key])
        delta = running[key] - recomputed[key]
        assert abs(delta) < tol and abs(output["drift"][key] - delta) < tol, (key, delta)
    return {"running_total_K": running[total], "recomputed_total_K": recomputed[total],
            "mbx_K": recomputed[mbx], "drift_K": output["drift"][total]}


def verify(kind, work):
    if kind == "coordinates":
        kind = "fixed"
    elif kind == "cation":
        kind = "legacy"
    labels, rows = matrix(work)
    if kind == "legacy":
        assert [int(r[0]) for r in rows] == [0, 1, 2, 3], rows
        assert all(sum(r[1:4]) > 0 and all(math.isfinite(v) for v in r[:4]) for r in rows)
        return {"populations": [int(r[0]) for r in rows], "row_sums": [sum(r[1:4]) for r in rows]}
    required = ["N_0", "N_1", "CM", "CM_0^-", "CM_0^+", "CM_1^-", "CM_1^+",
                "histogram_overall", "average_potential_energy"]
    index = [labels.index(key) for key in required]
    grid = {}
    for row in rows:
        a, b, stay, am, ap, bm, bp, hist, energy = [row[i] for i in index]
        assert all(math.isfinite(v) for v in (a, b, stay, am, ap, bm, bp, hist, energy))
        assert all(v >= 0 for v in (stay, am, ap, bm, bp, hist))
        assert hist > 0 and sum((stay, am, ap, bm, bp)) > 0, row
        key = (int(a), int(b))
        assert key not in grid
        grid[key] = {"weights": [stay, am, ap, bm, bp], "histogram": hist, "energy": energy}
    if kind in ("fixed", "cbmc-fixed", "mbx-fixed"):
        assert set(grid) == {(1, 2)}, list(grid)
        node = grid[(1, 2)]
        assert min(node["weights"][1:]) > 0, node
        if kind in ("fixed", "cbmc-fixed"):
            # Fixed integer N=(1,2), equality of forward and backward proposal rates.
            # For axis i, P+ = min(1,z_i/(N_i+1)), P- = min(1,N_i/z_i).
            # Columns allow independent reconstruction of ALL four attempt counts, including
            # physically allowed probes rejected by the hard windows, plus the expected stay row.
            acceptance = [1., 0.25, 2. / 3.5, 1.]
            directions = node["weights"][1:]
            attempts = [v / p for v, p in zip(directions, acceptance)]
            assert max(abs(v - round(v)) for v in attempts) < 1e-4, attempts
            assert math.isclose(sum(attempts), sum(node["weights"]), rel_tol=1e-8), node
            assert abs(node["energy"]) < 1e-8, node
            assert min(attempts) / sum(attempts) > .15, attempts
            node["analytical_probabilities"] = acceptance
            node["reconstructed_attempts"] = list(map(round, attempts))
        else:
            assert abs(node["energy"]) > 1e-9, node
    else:
        assert set(grid) == set(itertools.product((1, 2), (2, 3))), list(grid)
        assert all(min(node["weights"][1:]) > 0 for node in grid.values())
    if kind in ("mixed", "adaptive"):
        total_hist = sum(row["histogram"] for row in grid.values())
        grand_weights = {(a, b): .5**a * 3.5**b / (math.factorial(a) * math.factorial(b))
                         for a, b in grid}
        normalization = sum(grand_weights.values())
        for (a, b), node in grid.items():
            expected = grand_weights[a, b] / normalization
            observed = node["histogram"] / total_hist
            # The deterministic stream is long enough to resolve the four truncated Poisson masses.
            if kind == "mixed":
                assert abs(expected - observed) < .055, ((a, b), observed, expected)
            rates = [min(1., a / .5), min(1., .5 / (a + 1)),
                     min(1., b / 3.5), min(1., 3.5 / (b + 1))]
            attempts = [weight / rate for weight, rate in zip(node["weights"][1:], rates)]
            assert max(abs(count - round(count)) for count in attempts) < 1e-4, ((a, b), attempts)
            assert math.isclose(sum(attempts), sum(node["weights"]), rel_tol=1e-8), node
            node["ideal_probability"] = expected
            node["sampled_probability"] = observed
    # The final estimate uses every production visit, including any partial output interval.
    # With a fixed bias the normalized probabilities are proportional to H(N) exp(-bias(N)).
    weights = [row[labels.index("histogram_overall")] * math.exp(-row[labels.index("bias")]) for row in rows]
    normalization = sum(weights)
    for row, weight in zip(rows, weights):
        probability = math.exp(row[labels.index("lnpi")])
        assert math.isclose(probability, weight / normalization, rel_tol=1e-10), row
        if kind == "adaptive":
            key = (int(row[labels.index("N_0")]), int(row[labels.index("N_1")]))
            assert abs(probability - grid[key]["ideal_probability"]) < .055, row
    result = {str(key): value for key, value in sorted(grid.items())}
    if kind == "adaptive":
        path, = (work / "tmmc").glob("*statistics*.txt")
        match = re.search(r"^# bias updated: (\d+) times$", path.read_text(encoding="utf-8"), re.M)
        assert match and int(match[1]) == 10  # 40 equilibration cycles, no updates during production
        biases = [row[labels.index("bias")] for row in rows]
        assert all(map(math.isfinite, biases)) and max(biases) > min(biases)
        result["adaptive"] = {"updates": int(match[1]), "bias_range": max(biases) - min(biases)}
    path, = (work / "output").glob("output_*.s0.json")
    output = read_json(path)["output"]
    if kind == "adaptive":
        assert output["tmmc"]["fixedInProduction"] is True
    move_stats = output["MCMoveStatistics"]["system"]
    names = ("h2o", "co2") if kind.startswith("mbx") else ("A", "B")
    attempts_by_axis = []
    for name in names:
        swap = move_stats[name]["Swap (CBMC)" if "cbmc" in kind else "Swap"]
        attempts = swap["total"][:2]
        accepted = swap["accepted"][:2]
        assert min(attempts) > 0, swap
        if kind.endswith("fixed"):
            assert accepted == [0, 0], swap
        else:
            assert min(accepted) > 0, swap
        result[name] = {"swap_attempts": attempts, "accepted": accepted}
        attempts_by_axis.append(attempts)
    if kind in ("fixed", "cbmc-fixed"):
        # Native swap counters order insertion first, deletion second.
        counts = [int(x) for each in attempts_by_axis for x in reversed(each)]
        assert counts == grid[1, 2]["reconstructed_attempts"], (counts, grid[1, 2])
    if kind.startswith("mbx"):
        result["energy_check"] = closure(work)
    return result


def native(binary, work, env):
    with (work / "console.log").open("w", encoding="utf-8") as stream:
        proc = subprocess.run([str(binary)], cwd=work, env=env, stdout=stream, stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError(f"{work.name}: native exit {proc.returncode}, see {work / 'console.log'}")


def restart_check(kind, binary, first, env):
    # Resume in a clean directory with a different input RNG seed and only the explicit checkpoint.
    # This catches a silent fallback to fresh sampling, and stale matrix files cannot mask a lost row.
    resumed = first.with_name(first.name + "-resumed")
    resumed.mkdir()
    for src in first.glob("*.json"):
        shutil.copyfile(src, resumed / src.name)
    checkpoint = first / "restart_data.bin"
    assert checkpoint.stat().st_size > 0
    shutil.copyfile(checkpoint, resumed / "source.bin")
    settings = read_json(resumed / "simulation.json")
    settings.update(RestartFromBinaryFile=True, BinaryRestartFileName="source.bin", RandomSeed=50235)
    # The archived A count is authoritative; the input-only count lies below its lower bound.
    settings["Components"][0]["CreateNumberOfMolecules"] = 0
    write_json(resumed / "simulation.json", settings)
    native(binary, resumed, env)
    reference = matrix(first)
    continuation = matrix(resumed)
    assert reference == continuation, f"Resumed matrix differs: {resumed}"
    verify(kind, resumed)
    return {"source_checkpoint_sha256": hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
            "identical_rows": len(reference[1]), "input_seed_changed": True}


def reject_extra_coordinate(binary, first, env):
    bad = first.with_name("coordinates-outside")
    bad.mkdir()
    for path in first.glob("*.json"):
        shutil.copyfile(path, bad / path.name)
    deck = read_json(bad / "simulation.json")
    deck["Components"][0]["CreateNumberOfMolecules"] = 1
    write_json(bad / "simulation.json", deck)
    run = subprocess.run([str(binary)], cwd=bad, env=env, text=True, encoding="utf-8", errors="replace",
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (bad / "console.log").write_text(run.stdout, encoding="utf-8")
    assert run.returncode != 0 and "component A initial population 2" in run.stdout, run.stdout


def parallel_coordinates(binary, source, modern, work, env):
    get_deck(work, source, modern, "legacy")
    deck = read_json(work / "simulation.json")
    # Train both windows before freezing their weights. A single cycle leaves the edge states undersampled.
    deck.update(SimulationType="ParallelTMMC", NumberOfWindows=2, ReweightingNumberOfPressures=5,
                NumberOfEquilibrationCycles=5000, NumberOfProductionCycles=300, WriteBinaryRestartEvery=64)
    system = deck["Systems"][0]
    system.pop("MacroStateUseBias", None)  # ParallelTMMC selects the Wang-Landau and collection-matrix biases.
    temperature = system.pop("ExternalTemperature")
    # The driver pads each six-state partition by four states at its interior edge.
    # Choose a span that gives distinct walker ranges and a fugacity centered near N=8.
    system.update(RestartFileName="coordinates.json", ExternalTemperatures=[temperature],
                  MacroStateMinimumNumberOfMolecules=2, MacroStateMaximumNumberOfMolecules=14,
                  ExternalPressure=2 * system["ExternalPressure"])
    deck["Components"][0]["CreateNumberOfMolecules"] = 0
    write_json(work / "coordinates.json", {"A": [[2., 3., 4.]]})
    write_json(work / "simulation.json", deck)
    native(binary, work, env)
    files = sorted((work / "tmmc").glob("tmmc_statistics_*_w*.parallel_tmmc.txt"))
    assert len(files) == 2, files
    windows, recorded = [], []
    for path, expected in zip(files, (range(2, 13), range(4, 15))):
        labels, rows = matrix(work, path.name)
        macrostate, histogram = labels.index("N"), labels.index("histogram")
        collection = [i for i, label in enumerate(labels) if label.startswith("CM[")]
        assert len(collection) == 3, labels
        assert [row[macrostate] for row in rows] == list(expected), rows
        assert all(row[histogram] > 0 for row in rows), rows
        # The collection counts departures, while the histogram counts arrivals. Only
        # the initial and final N can differ, each by one visit on a continuous walk.
        visits = sum(row[histogram] for row in rows)
        departures = [sum(row[i] for i in collection) for row in rows]
        residuals = [count - row[histogram] for count, row in zip(departures, rows)]
        endpoints = sorted(round(r) for r in residuals if abs(r) > 1e-8)
        assert all(abs(r - round(r)) < 1e-8 for r in residuals), residuals
        assert endpoints in ([], [-1, 1]), (path, residuals)
        assert math.isclose(sum(departures), visits, rel_tol=1e-12), (path, departures, visits)
        windows.append([expected.start, expected.stop - 1])
        recorded.append(int(visits))
    bad = work.with_name("parallel-coordinates-outside")
    resumed = work.with_name("parallel-coordinates-resumed")
    deck["Components"][0]["CreateNumberOfMolecules"] = 2  # One coordinate plus two created exceeds the first lower edge.
    for directory in (bad, resumed):
        directory.mkdir()
        for path in work.glob("*.json"):
            shutil.copyfile(path, directory / path.name)
        write_json(directory / "simulation.json", deck)
    proc = subprocess.run([str(binary)], cwd=bad, env=env, text=True, encoding="utf-8", errors="replace",
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (bad / "console.log").write_text(proc.stdout, encoding="utf-8")
    assert proc.returncode != 0 and "initial number of molecules (3" in proc.stdout, proc.stdout
    shutil.copyfile(work / "restart_data.bin", resumed / "source.bin")
    deck.update(RestartFromBinaryFile=True, BinaryRestartFileName="source.bin", RandomSeed=50235)
    write_json(resumed / "simulation.json", deck)
    native(binary, resumed, env)
    for path in files:
        assert path.read_bytes() == (resumed / "tmmc" / path.name).read_bytes()
    return {"walker_windows": windows, "recorded_moves_per_window": recorded,
            "excess_initial_population_rejected": True, "identical_restarted_matrices": len(files)}


def check_lambda_attempts(work, stats):
    """Every fractional swap contributes one proposal, even at a hard wall."""
    assert stats["transitionEstimator"] == "directional"
    files = sorted((work / "tmmc").glob("tmmc_statistics_*_w*.parallel_tmmc.txt"))
    assert len(files) == len(stats["coverage"]) > 0
    for path in files:
        labels, rows = matrix(work, path.name)
        assert labels[-2:] == ["attempts[-1]", "attempts[+1]"], labels
        for row in rows:
            down, up = row[-2:]
            assert down.is_integer() and up.is_integer()
            assert math.isclose(sum(row[2:5]), down + up, rel_tol=1e-10), row
            assert 0 <= row[2] <= down and 0 <= row[4] <= up, row


def parallel_ideal(binary, source, modern, work, env):
    """Check both paths against Pi(N+1)/Pi(N) = 4/(N+1) and resume mid-production."""
    get_deck(work, source, modern, "legacy")
    deck = read_json(work / "simulation.json")
    system = deck["Systems"][0]
    pressure = system["ExternalPressure"]
    system.pop("MacroStateUseBias", None)
    system.update(ExternalTemperatures=[system.pop("ExternalTemperature")],
                  MacroStateMaximumNumberOfMolecules=12)
    component = deck["Components"][0]
    component.pop("SwapConventionalProbability")
    component.update(CreateNumberOfMolecules=0, IdealGasRosenbluthWeight=1.0,
                     SwapProbability=2.0, CFCMC_CBMC_SwapProbability=4.0,
                     FractionalReinsertionProbability=1.0)
    deck.update(SimulationType="ParallelTMMC", NumberOfWindows="auto", NumberOfThreads=4,
                TMMCMinimumWalkersPerWindow=2, NumberOfLambdaBins=4, NumberOfBlocks=5,
                ReweightingPressureRange=[pressure / 4, pressure / 2], ReweightingNumberOfPressures=5,
                NumberOfEquilibrationCycles=12000, NumberOfProductionCycles="auto",
                TMMCMaximumProductionCycles=40000, TMMCTargetRelativeLoadingError=0.15,
                WriteBinaryRestartEvery=7500, ParallelTemperingSwapEvery=100, PrintEvery=10000)
    write_json(work / "simulation.json", deck)
    native(binary, work, env)
    output = read_json(work / "output/output.parallel_tmmc.json")
    grid = output["initialization"]["lambdaGrid"]
    assert len(grid) == 4 and grid[0] == 0 and 0 < grid[1] < grid[2] < 0.5 and grid[3] == 1, grid
    stats = output["output"]["tmmc"]
    assert stats["exchangeAccepted"] > 0 and stats["productionConverged"], stats["productionChecks"]
    check_lambda_attempts(work, stats)
    assert stats["productionCheckHistory"][0][-1] == stats["productionChecks"][0]
    assert stats["missingLinks"] == [[]]
    increments = stats["pathways"][0]["increments"]
    assert len(increments) == 12
    errors = {path: max(abs(row[path] - math.log(4 / (row["N"] + 1))) for row in increments)
              for path in ("fractional", "direct")}
    # In this gas the acceptance of each directed hop is constant. Imbalanced
    # up/down trial counts must introduce no scatter in the fractional path.
    assert errors["fractional"] < 1e-9 and errors["direct"] < 0.35, (increments, errors)
    assert stats["productionChecks"][0]["maxRelativeLoadingError"] < 1e-9

    # Changing the worker pool leaves the same four trajectories and exchanges.
    pooled = work.with_name("parallel-ideal-pooled")
    pooled.mkdir()
    for path in work.glob("*.json"):
        shutil.copyfile(path, pooled / path.name)
    write_json(pooled / "simulation.json", dict(deck, NumberOfThreads=2, TMMCNumberOfWalkers=4))
    native(binary, pooled, env)
    pooled_output = read_json(pooled / "output/output.parallel_tmmc.json")
    assert pooled_output["initialization"]["workerThreads"] == 2
    assert pooled_output["initialization"]["logicalWalkers"] == 4
    assert stats == pooled_output["output"]["tmmc"]
    for path in (work / "tmmc").glob("*.txt"):
        assert path.read_bytes() == (pooled / "tmmc" / path.name).read_bytes()

    # Plain CFCMC selects the direction in a separate move implementation.
    plain = work.with_name("parallel-ideal-cfcmc")
    plain.mkdir()
    for path in work.glob("*.json"):
        shutil.copyfile(path, plain / path.name)
    plain_component = component.copy()
    plain_component["CFCMC_SwapProbability"] = plain_component.pop("CFCMC_CBMC_SwapProbability")
    plain_component.pop("SwapProbability")
    write_json(plain / "simulation.json", dict(deck, Components=[plain_component]))
    native(binary, plain, env)
    plain_stats = read_json(plain / "output/output.parallel_tmmc.json")["output"]["tmmc"]
    check_lambda_attempts(plain, plain_stats)
    assert plain_stats["productionConverged"] and not plain_stats["missingLinks"][0]
    assert plain_stats["productionChecks"][0]["maxRelativeLoadingError"] < 1e-9

    resumed = work.with_name("parallel-ideal-resumed")
    resumed.mkdir()
    for path in work.glob("*.json"):
        shutil.copyfile(path, resumed / path.name)
    shutil.copyfile(work / "restart_data.bin.prev", resumed / "source.bin")
    deck.update(RestartFromBinaryFile=True, BinaryRestartFileName="source.bin", RandomSeed=50235)
    write_json(resumed / "simulation.json", deck)
    native(binary, resumed, env)
    assert stats == read_json(resumed / "output/output.parallel_tmmc.json")["output"]["tmmc"]
    for path in (work / "tmmc").glob("*.txt"):
        assert path.read_bytes() == (resumed / "tmmc" / path.name).read_bytes()
    return {"max_increment_errors": errors, "cycles": stats["productionChecks"][0]["cycles"],
            "identical_restart": True}


def check_production_pair(control, paired, baseline, stats):
    """Fixed-cycle runs must sample the same trajectory and report their own estimator."""
    assert baseline["productionEstimator"] == "global"
    assert stats["productionEstimator"] == "local"
    report, = stats["localFugacity"]
    assert report["globalConnected"] and report["connected"]
    files = list((control / "tmmc").glob("tmmc_statistics_*_w*.parallel_tmmc.txt"))
    assert len(files) == len(stats["coverage"]) > 0
    for path in files:
        assert path.read_bytes() == (paired / "tmmc" / path.name).read_bytes(), path
    for key in ("coverage", "productionTravel", "exchangeAccepted"):
        assert stats.get(key) == baseline.get(key), key
    for directory, estimator in ((control, "global"), (paired, "local")):
        path, = (directory / "tmmc").glob("equilibrium_isotherm_*.parallel_tmmc.txt")
        rows = [line.split() for line in path.read_text().splitlines() if line.strip() and not line.startswith("#")]
        assert len(rows) == len(report["equilibrium"]) > 0
        for row, point in zip(rows, report["equilibrium"]):
            assert math.isclose(float(row[1]), point[estimator], rel_tol=1e-6), point
            assert math.isclose(float(row[2]), point[estimator + "Error"], rel_tol=1e-6, abs_tol=1e-12), point
    return report


def parallel_local_fugacity(binary, source, modern, work, env):
    """Compare two estimators of the same ideal gas without changing the walk."""
    get_deck(work, source, modern, "legacy")
    deck = read_json(work / "simulation.json")
    system = deck["Systems"][0]
    pressure = system["ExternalPressure"]
    system.pop("MacroStateUseBias", None)
    system.update(ExternalTemperatures=[system.pop("ExternalTemperature")],
                  MacroStateMaximumNumberOfMolecules=15)
    component = deck["Components"][0]
    component.pop("SwapConventionalProbability")
    component.update(CreateNumberOfMolecules=0, IdealGasRosenbluthWeight=1.0, SwapProbability=2.0)
    deck.update(SimulationType="ParallelTMMC", NumberOfWindows=4, NumberOfThreads=4,
                NumberOfBlocks=5, ReweightingPressureRange=[pressure / 4, pressure / 2],
                ReweightingNumberOfPressures=5, NumberOfEquilibrationCycles=12000,
                NumberOfProductionCycles=20000, WriteBinaryRestartEvery=0, ParallelTemperingSwapEvery=100)
    write_json(work / "simulation.json", deck)
    native(binary, work, env)
    paired = work.with_name(work.name + "-paired")
    paired.mkdir()
    for path in work.glob("*.json"):
        shutil.copyfile(path, paired / path.name)
    write_json(paired / "simulation.json", dict(deck, TMMCLocalFugacity=True))
    native(binary, paired, env)
    baseline = read_json(work / "output/output.parallel_tmmc.json")
    comparison = read_json(paired / "output/output.parallel_tmmc.json")
    assert baseline["initialization"]["localFugacity"] is False
    assert comparison["initialization"]["localFugacity"] is True
    stats = comparison["output"]["tmmc"]
    report = check_production_pair(work, paired, baseline["output"]["tmmc"], stats)
    assert report["connected"] and len(report["increments"]) == 15
    assert report["increments"][0]["logFugacityRatio"] < -1
    assert report["increments"][-1]["logFugacityRatio"] > 1
    for row in report["increments"]:
        assert abs(row["local"] - math.log(4 / (row["N"] + 1))) < 0.1, row
        # The ideal-gas ratio is constant at fixed N. Clipping and undoing
        # the reference shift must cancel exactly, even across window walls.
        assert abs(row["difference"]) < 1e-9 and row["differenceError"] < 1e-9, row
    assert len(report["equilibrium"]) == 5
    for row in report["equilibrium"]:
        assert abs(row["local"] - 4 * row["pressurePa"] / pressure) < 0.1, row
        assert abs(row["difference"]) < 1e-9 and row["differenceError"] < 1e-9, row
    # Local refinement is independent of the paired production report.
    # Run overlapping windows and verify the handoff to global-only production.
    refined = work.with_name(work.name + "-refined")
    refined.mkdir()
    for path in work.glob("*.json"):
        shutil.copyfile(path, refined / path.name)
    write_json(refined / "simulation.json", dict(deck, NumberOfWindows="auto", TMMCNumberOfWalkers=4,
               TMMCLocalFugacityRefinement=True, NumberOfEquilibrationCycles="auto",
               RescaleWangLandauEvery=1000, PrintEvery=10000))
    native(binary, refined, env)
    output = read_json(refined / "output/output.parallel_tmmc.json")
    stats = output["output"]["tmmc"]
    assert output["initialization"]["biasMethod"] == "HybridTM"
    assert output["initialization"]["localFugacityRefinement"] is True
    assert output["initialization"]["refinementTolerances"] == {
        "linkDrift": 1.0, "windowDrift": 1.0, "biasChange": 0.5}
    assert "localFugacity" not in stats and stats["missingLinks"] == [[]]
    assert len(stats["windowTravel"]) == 4 and all(w["passed"] for w in stats["windowTravel"])
    references = {}
    for path in (refined / "output").glob("*_w*.json"):
        walker = read_json(path)
        lo, hi = walker["window"]
        ratios = walker["localRefinementRatios"]
        assert len(ratios) == hi - lo
        for n, ratio in enumerate(ratios, lo):
            assert references.setdefault(n, ratio) == ratio
    assert len(references) == 15
    return {"unchanged_trajectory": True, "links": len(report["increments"]),
            "refinement_links": len(references)}


def parallel_lambda_references(binary, source, modern, work, env):
    """Check all lambda links against the ideal gas, then compare identical interacting walks."""
    get_deck(work, source, modern, "legacy")
    deck = read_json(work / "simulation.json")
    system, = deck["Systems"]
    pressure = system["ExternalPressure"]
    system.pop("MacroStateUseBias", None)
    system.update(ExternalTemperatures=[system.pop("ExternalTemperature")],
                  MacroStateMaximumNumberOfMolecules=12)
    component, = deck["Components"]
    component.pop("SwapConventionalProbability")
    component.update(CreateNumberOfMolecules=0, IdealGasRosenbluthWeight=1.0, FractionalReinsertionProbability=1.0)
    deck.update(SimulationType="ParallelTMMC", NumberOfWindows="auto", NumberOfThreads=4,
                TMMCMinimumWalkersPerWindow=1, NumberOfLambdaBins=4, NumberOfBlocks=5,
                ReweightingPressureRange=[pressure / 4, pressure / 2], ReweightingNumberOfPressures=5,
                NumberOfEquilibrationCycles="auto", NumberOfProductionCycles=15000,
                TMMCBiasMethod="HybridTM", TMMCLocalFugacityRefinement=True, TMMCLocalFugacity=True,
                RescaleWangLandauEvery=1000, WriteBinaryRestartEvery=5000, ParallelTemperingSwapEvery=100)

    def run(label, options, interacting=False):
        dest = work.with_name(work.name + "-" + label)
        dest.mkdir()
        for path in work.glob("*.json"):
            shutil.copyfile(path, dest / path.name)
        if interacting:
            ff = read_json(dest / "force_field.json")
            ff["SelfInteractions"][0]["parameters"] = [158.5, 3.73]
            write_json(dest / "force_field.json", ff)
        write_json(dest / "simulation.json", options)
        native(binary, dest, env)
        stats = read_json(dest / "output/output.parallel_tmmc.json")["output"]["tmmc"]
        check_lambda_attempts(dest, stats)
        return dest, stats

    for move in ("CFCMC_SwapProbability", "CFCMC_CBMC_SwapProbability"):
        component[move] = 4.0
        options = dict(deck, TMMCEquilibrationLinkDrift=0.23, TMMCEquilibrationWindowDrift=0.8,
                       TMMCEquilibrationBiasChange=0.37)
        dest, stats = run(move, options)
        init = read_json(dest / "output/output.parallel_tmmc.json")["initialization"]
        assert init["refinementTolerances"] == {"linkDrift": 0.23, "windowDrift": 0.8, "biasChange": 0.37}
        assert len(stats["windowTravel"]) == 4 and all(w["passed"] for w in stats["windowTravel"])
        report, = stats["localFugacity"]
        hops = report["lambdaIncrements"]
        assert report["connected"] and len(hops) == 48 and len(report["increments"]) == 12
        for i, hop in enumerate(hops):
            n, k = divmod(i, 4)
            assert (hop["N"], hop["lambdaBin"]) == (n, k)
            expected = math.log(4 / (n + 1)) if k == 3 else 0.0
            assert abs(hop["local"] - expected) < 1e-9 and hop["differenceError"] < 1e-9, hop
        for n, row in enumerate(report["increments"]):
            assert abs(row["local"] - math.log(4 / (n + 1))) < 1e-9, row
            shift = sum(h["logReferenceRatio"] for h in hops[4*n:4*n+4])
            assert abs(row["logFugacityRatio"] - shift) < 1e-12
        component.pop(move)

    # Both estimates refer to the same global fugacity, including across
    # windows. A direct jump uses the sum of all intervening hop shifts.
    component.update(CFCMC_CBMC_SwapProbability=4.0, SwapProbability=2.0)
    _, stats = run("mixed", deck)
    paths, = stats["pathways"]
    report, = stats["localFugacity"]
    assert not paths["significantDisagreements"]
    assert len(paths["increments"]) == 12
    for n, link in enumerate(paths["increments"]):
        expected = math.log(4 / (n + 1))
        assert abs(link["fractional"] - expected) < 1e-9, link
        assert abs(link["direct"] - expected) < 0.12, link
        shift = report["increments"][n]["logFugacityRatio"]
        assert abs(link["directLogFugacityRatio"] - max(-60, min(60, shift))) < 1e-12
    _, combined = run("mixed-combined", dict(deck, TMMCCombinePathways=True))
    estimates, = combined["pathways"]
    assert estimates["combinePathways"] and not estimates["significantDisagreements"]
    assert estimates["directRows"] == paths["directRows"]
    # All directional lambda acceptances are constant for an ideal gas.
    assert all(link["directWeight"] == 0 for link in estimates["increments"])
    for n, link in enumerate(estimates["increments"]):
        weight = link["directWeight"]
        assert 0 <= weight <= 1 and weight == link["frozenDirectWeight"]
        assert link["fractionalWeight"] == 1 - weight
        assert abs(link["combined"] - math.log(4 / (n + 1))) < 1e-9, link
        assert abs(link["combined"] - combined["localFugacity"][0]["increments"][n]["local"]) < 1e-10
    component.pop("SwapProbability")

    # Nonzero shifts on interior hops exercise raw ratios above one. The
    # production comparison must consume no random draws and change no weights.
    component.update(CFCMC_CBMC_SwapProbability=4.0, TranslationProbability=1.0,
                     FractionalIdentityExchangeProbability=1.5)
    for key in ("TMMCBiasMethod", "RescaleWangLandauEvery", "TMMCLocalFugacityRefinement"):
        deck.pop(key)
    deck.update(NumberOfWindows=3, NumberOfEquilibrationCycles=16000)
    control, baseline = run("control", dict(deck, TMMCLocalFugacity=False), True)
    paired, stats = run("paired", deck, True)
    report = check_production_pair(control, paired, baseline, stats)
    assert any(abs(row["difference"]) > 1e-8 for row in report["equilibrium"])
    assert any(abs(h["logReferenceRatio"]) > 0.01 for h in report["lambdaIncrements"] if h["lambdaBin"] < 3)
    component.update(SwapProbability=2.0)
    control, baseline = run("mixed-control", dict(deck, TMMCLocalFugacity=False), True)
    paired, stats = run("mixed-paired", deck, True)
    check_production_pair(control, paired, baseline, stats)
    deck["TMMCCombinePathways"] = True
    combined_control, combined_baseline = run("combined-control", dict(deck, TMMCLocalFugacity=False), True)
    combined_paired, combined = run("combined-paired", deck, True)
    comparison = check_production_pair(combined_control, combined_paired, combined_baseline, combined)
    paths_local, = combined["pathways"]
    paths_global, = combined_baseline["pathways"]
    assert paths_local["directRows"] == stats["pathways"][0]["directRows"]
    assert any(0 < link["directWeight"] < 1 for link in paths_local["increments"])
    for n, link in enumerate(paths_local["increments"]):
        weight = link["frozenDirectWeight"]
        assert paths_global["increments"][n]["frozenDirectWeight"] == weight
        for key in ("direct", "fractional"):
            assert link[key] == stats["pathways"][0]["increments"][n][key]
        expected = weight * link["direct"] + (1 - weight) * link["fractional"]
        assert abs(comparison["increments"][n]["local"] - expected) < 1e-10
    return {"ideal_links_per_kernel": len(hops), "mixed_links": len(paths["increments"]),
            "unchanged_trajectory": True}


def parallel_grid(binary, source, modern, work, env):
    """Use an interacting fluid to exercise rescaling of occupied fractional bins."""
    get_deck(work, source, modern, "legacy")
    ff = read_json(work / "force_field.json")
    ff["SelfInteractions"][0]["parameters"] = [158.5, 3.73]
    write_json(work / "force_field.json", ff)
    deck = read_json(work / "simulation.json")
    system = deck["Systems"][0]
    system.pop("MacroStateUseBias", None)
    system.pop("ExternalTemperature")
    system.update(ExternalTemperatures=[145.0], BoxLengths=[25.0] * 3, ExternalPressure=1e6,
                  MacroStateMaximumNumberOfMolecules=25)
    component = deck["Components"][0]
    component.pop("SwapConventionalProbability")
    component.update(CreateNumberOfMolecules=0, IdealGasRosenbluthWeight=1.0,
                     TranslationProbability=0.5, ReinsertionProbability=0.5, SwapProbability=3.0,
                     CFCMC_CBMC_SwapProbability=4.0, FractionalReinsertionProbability=2.0)
    deck.update(SimulationType="ParallelTMMC", NumberOfWindows="auto", NumberOfThreads=4,
                TMMCMinimumWalkersPerWindow=2, NumberOfLambdaBins=6, NumberOfBlocks=5,
                ReweightingPressureRange=[50000, 250000], NumberOfInitializationCycles=50,
                NumberOfEquilibrationCycles=1200, NumberOfProductionCycles=200, RandomSeed=77,
                PrintEvery=1000, WriteBinaryRestartEvery=0)
    for enabled in (True, False):
        dest = work if enabled else work.with_name("parallel-grid-uniform")
        if not enabled:
            dest.mkdir()
            for path in work.glob("*.json"):
                shutil.copyfile(path, dest / path.name)
        write_json(dest / "simulation.json", dict(deck, TMMCOptimizeLambda=enabled))
        native(binary, dest, env)
        output = read_json(dest / "output/output.parallel_tmmc.json")
        stats = output["output"]["tmmc"]
        check_lambda_attempts(dest, stats)
        grid = stats["lambdaGrids"][0]["grid"]
        assert grid[0] == 0 and grid[-1] == 1 and all(a < b for a, b in zip(grid, grid[1:])), grid
        if enabled:
            updates = stats["lambdaUpdates"]
            assert all(u["cycle"] in (150, 300, 600) for u in updates)
            assert grid == updates[-1]["grid"] and grid != output["initialization"]["lambdaGrid"]
        else:
            assert not stats.get("lambdaUpdates") and all(math.isclose(x, i / 5) for i, x in enumerate(grid))
        report = (dest / "output/output.parallel_tmmc.txt").read_text(encoding="utf-8")
        drifts = re.findall(r"drift\s+([-+.0-9eE]+)\s+\[K\]", report)
        assert len(drifts) == 4 and max(abs(float(value)) for value in drifts) < 1e-7, drifts
    exchange = check_fractional_exchange(binary, deck, work, env)
    return {"cycles": [u["cycle"] for u in updates], "final_grid": updates[-1]["grid"], "uniform_control": True,
            "identity_exchange": exchange}


def check_fractional_exchange(binary, deck, work, env):
    """Tracing preserves the random stream and the exchange kernel survives a production restart."""
    def run(name, options):
        dest = work.with_name(name)
        dest.mkdir()
        for path in work.glob("*.json"):
            shutil.copyfile(path, dest / path.name)
        if options.get("RestartFromBinaryFile"):
            shutil.copyfile(full / "restart_data.bin.prev", dest / "source.bin")
        write_json(dest / "simulation.json", dict(options, TMMCTraceFractionalMolecule=True))
        native(binary, dest, env)
        report = (dest / "output/output.parallel_tmmc.txt").read_text(encoding="utf-8")
        drifts = re.findall(r"drift\s+([-+.0-9eE]+)\s+\[K\]", report)
        assert len(drifts) == 4 and max(abs(float(value)) for value in drifts) < 1e-7, drifts
        return dest, read_json(dest / "output/output.parallel_tmmc.json")["output"]["tmmc"]

    _, control = run("parallel-trace", deck)
    assert control == read_json(work / "output/output.parallel_tmmc.json")["output"]["tmmc"]
    _, legacy = run("parallel-split", dict(deck, TMMCFractionalIdentityExchangeFraction=0.5))
    assert sum(c["accepted"] for c in legacy["fractionalIdentityExchange"]) > 0
    component = dict(deck["Components"][0])
    component["FractionalIdentityExchangeProbability"] = component.pop("FractionalReinsertionProbability")
    options = dict(deck, Components=[component], WriteBinaryRestartEvery=150)
    full, stats = run("parallel-exchange", options)
    resumed, continued = run("parallel-exchange-resumed", dict(deck, RestartFromBinaryFile=True,
                                                              BinaryRestartFileName="source.bin"))
    assert stats == continued
    counts = stats["fractionalIdentityExchange"]
    assert len(counts) == 4
    for walker, count in enumerate(counts):
        def trace(directory, start):
            data = (directory / "tmmc" / f"fractional_w{walker}_from{start}.bin").read_bytes()
            return list(struct.iter_unpack("=IIIfff", data))

        rows = trace(full, 0)
        assert len(rows) == 1 + 200 * 25 and rows[0][2] == 0
        events = [row[2] for row in rows]
        assert count["trials"] == events.count(4) + events.count(5)
        assert count["accepted"] == events.count(5) > 0
        assert 2 not in events and 3 not in events
        for old, new in zip(rows, rows[1:]):
            if new[2] in (2, 3, 4, 5):
                assert old[:2] == new[:2]
            if new[2] in (2, 4):
                assert old[3:] == new[3:]
        start = 150 * 25
        tail = trace(resumed, start)
        assert tail[0] == (*rows[start][:2], 0, *rows[start][3:])
        assert tail[1:] == rows[start + 1:]
    return counts


def parallel_helpers(binary, source, modern, work, env):
    """Retain the dilute window and checkpoint extra trajectories mid-batch."""
    get_deck(work, source, modern, "legacy")
    ff = read_json(work / "force_field.json")
    ff["SelfInteractions"][0]["parameters"] = [158.5, 3.73]
    write_json(work / "force_field.json", ff)
    deck = read_json(work / "simulation.json")
    system = deck["Systems"][0]
    system.pop("MacroStateUseBias", None)
    system.pop("ExternalTemperature")
    system.update(ExternalTemperatures=[300.0], BoxLengths=[25.0] * 3, ExternalPressure=1e6,
                  MacroStateMaximumNumberOfMolecules=14)
    component = deck["Components"][0]
    component.pop("SwapConventionalProbability")
    component.update(CreateNumberOfMolecules=0, IdealGasRosenbluthWeight=1.0,
                     TranslationProbability=0.5, ReinsertionProbability=0.5, SwapProbability=3.0)
    deck.update(SimulationType="ParallelTMMC", NumberOfWindows="auto", NumberOfThreads=4,
                TMMCMinimumWalkersPerWindow=2, NumberOfBlocks=5, TMMCAdaptiveWalkers=True,
                ReweightingPressureRange=[5000, 20000], ReweightingNumberOfPressures=10,
                NumberOfInitializationCycles=50, NumberOfEquilibrationCycles=12000,
                NumberOfProductionCycles="auto", TMMCMaximumProductionCycles=50000,
                TMMCTargetRelativeLoadingError=0.005, ParallelTemperingSwapEvery=100,
                WriteBinaryRestartEvery=7500, PrintEvery=10000, RandomSeed=77)
    integer = check_helper_restart(binary, dict(deck, TMMCLocalFugacity=True), work, env)
    mixed = work.with_name("parallel-helpers-mixed")
    mixed.mkdir()
    for path in work.glob("*.json"):
        shutil.copyfile(path, mixed / path.name)
    component.update(CFCMC_CBMC_SwapProbability=4.0, FractionalReinsertionProbability=2.0)
    deck.update(NumberOfLambdaBins=6, TMMCTargetRelativeLoadingError=0.00015)
    mixed_result = check_helper_restart(binary, deck, mixed, env)
    local_mixed = work.with_name("parallel-helpers-mixed-local")
    local_mixed.mkdir()
    for path in work.glob("*.json"):
        shutil.copyfile(path, local_mixed / path.name)
    local_result = check_helper_restart(binary, dict(deck, TMMCLocalFugacity=True, TMMCCombinePathways=True),
                                        local_mixed, env)
    fractional = work.with_name("parallel-helpers-fractional")
    fractional.mkdir()
    for path in work.glob("*.json"):
        shutil.copyfile(path, fractional / path.name)
    component.pop("SwapProbability")
    deck["TMMCLocalFugacity"] = True
    return {"integer": integer, "mixed": mixed_result, "mixed_local": local_result,
            "fractional": check_helper_restart(binary, deck, fractional, env)}


def check_helper_restart(binary, deck, work, env):
    write_json(work / "simulation.json", deck)
    native(binary, work, env)
    output = read_json(work / "output/output.parallel_tmmc.json")
    stats = output["output"]["tmmc"]
    if deck.get("TMMCLocalFugacity"):
        check, = stats["productionChecks"]
        assert check["estimator"] == stats["productionEstimator"] == "local"
        report, = stats["localFugacity"]
        worst = max(row["localError"] / row["local"] for row in report["equilibrium"])
        assert math.isclose(check["maxRelativeLoadingError"], worst, rel_tol=1e-8, abs_tol=1e-12)
    assert stats["helperSteps"] > 0 and stats["helperWarmupSteps"] > 0
    assert any(event["event"] == "ready" for event in stats["helperAssignments"])
    primary_cycles = sum(w["cycles"] for w in stats["productionTravel"])
    assert output["output"]["numberOfSteps"] == primary_cycles * 14 + stats["helperSteps"]
    visits = 0
    for path in (work / "tmmc").glob("helper_statistics_w*.parallel_tmmc.txt"):
        labels, rows = matrix(work, path.name)
        visits += sum(row[labels.index("histogram")] for row in rows)
        if stats["transitionEstimator"] == "directional":
            for row in rows:
                assert math.isclose(sum(row[2:5]), sum(row[-2:]), rel_tol=1e-10), row
    assert visits == stats["helperSteps"]

    resumed = work.with_name(work.name + "-resumed")
    resumed.mkdir()
    for path in work.glob("*.json"):
        shutil.copyfile(path, resumed / path.name)
    shutil.copyfile(work / "restart_data.bin.prev", resumed / "source.bin")
    write_json(resumed / "simulation.json", dict(deck, RestartFromBinaryFile=True,
                                                 BinaryRestartFileName="source.bin", RandomSeed=50235))
    native(binary, resumed, env)
    assert stats == read_json(resumed / "output/output.parallel_tmmc.json")["output"]["tmmc"]
    for path in (work / "tmmc").glob("*.txt"):
        assert path.read_bytes() == (resumed / "tmmc" / path.name).read_bytes()
    return {"helper_steps": stats["helperSteps"], "warmup_steps": stats["helperWarmupSteps"],
            "identical_restart": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    cases = ("legacy", "fixed", "cbmc-fixed", "mixed", "adaptive", "coordinates", "cation",
             "parallel-coordinates", "parallel-ideal", "parallel-grid", "parallel-helpers", "parallel-local-fugacity",
             "parallel-lambda-references")
    parser.add_argument("--cases", nargs="+", choices=cases + ("mbx-fixed", "mbx-mixed", "mbx-cbmc-mixed"),
                        default=cases)
    args = parser.parse_args()
    binary, source = args.binary.resolve(), args.source.resolve()
    modern = '"NumberOfProductionCycles"' in (source / "src/raspakit/input_reader.cpp").read_text(encoding="utf-8")
    args.output.mkdir(parents=True, exist_ok=True)
    results = {"binary": str(binary), "sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
               "commit": subprocess.check_output(["git", "-C", str(source), "rev-parse", "HEAD"], text=True).strip(),
               "cases": {}}
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
    for kind in args.cases:
        work = args.output / kind
        work.mkdir()
        if kind == "parallel-lambda-references":
            results["cases"][kind] = parallel_lambda_references(binary, source, modern, work, env)
        elif kind == "parallel-local-fugacity":
            results["cases"][kind] = parallel_local_fugacity(binary, source, modern, work, env)
        elif kind == "parallel-helpers":
            results["cases"][kind] = parallel_helpers(binary, source, modern, work, env)
        elif kind == "parallel-grid":
            results["cases"][kind] = parallel_grid(binary, source, modern, work, env)
        elif kind == "parallel-ideal":
            results["cases"][kind] = parallel_ideal(binary, source, modern, work, env)
        elif kind == "parallel-coordinates":
            results["cases"][kind] = parallel_coordinates(binary, source, modern, work, env)
        else:
            get_deck(work, source, modern, kind)
            native(binary, work, env)
            results["cases"][kind] = verify(kind, work)
            if kind == "coordinates":
                reject_extra_coordinate(binary, work, env)
                results["cases"][kind]["out_of_range_rejected"] = True
            if kind in ("mixed", "adaptive", "mbx-mixed"):
                results["cases"][kind]["restart"] = restart_check(kind, binary, work, env)
        write_json(args.output / "results.json", results)
        print(kind, json.dumps(results["cases"][kind]), flush=True)


if __name__ == "__main__":
    main()
