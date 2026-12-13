"""Check flexible-water snapshot energies and an NVT bead-displacement chain."""
import argparse
import ctypes as ct
import csv
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

EXAMPLE = Path(__file__).resolve().parents[2] / "examples/raspa3_mbx/10_flexible_water512"
KELVIN_TO_KCAL = 8.314464919 / 4184.0  # Units::MolarGasConstant / joules per kcal
TERMS = (
    "oneBody (1B)",
    "twoBody (2B)",
    "threeBody (3B)",
    "fourBody (4B)",
    "dispersion",
    "permanentElectrostatics",
    "inducedElectrostatics",
)


def read(file):
    return json.loads(file.read_text(encoding="utf-8"))


def write(file, value):
    file.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def close(actual, expected):
    if not math.isclose(actual, expected, rel_tol=2e-10, abs_tol=2e-8):
        raise AssertionError(f"{actual:.12g} != {expected:.12g} kcal/mol")


def native_mbx(lib, coordinates, lengths, settings, separate_electrostatics=False):
    """Independent native CPU MBX C API, with no calls through RASPA."""
    real = ct.c_double
    integer = ct.c_int
    dp, ip, sp = ct.POINTER(real), ct.POINTER(integer), ct.POINTER(ct.c_char_p)
    natoms = len(coordinates)
    n = natoms // 3
    xyz = (real * (3 * natoms))(*(x for site in coordinates for x in site))
    box = (real * 9)(lengths[0], 0, 0, 0, lengths[1], 0, 0, 0, lengths[2])
    sizes = (integer * n)(*([3] * n))
    elements = (ct.c_char_p * natoms)(*([b"O", b"H", b"H"] * n))
    monomers = (ct.c_char_p * n)(*([b"h2o"] * n))
    lib.initialize_system_py_.argtypes = [dp, ip, sp, sp, ip, ct.c_char_p]
    lib.get_energy_pbc_.argtypes = [dp, ip, dp, dp]
    lib.get_energy_decomp_pbc_.argtypes = [dp, ip, dp] + [dp] * 7
    lib.finalize_system_.argtypes = []
    for func in (
        lib.initialize_system_py_,
        lib.get_energy_pbc_,
        lib.get_energy_decomp_pbc_,
        lib.finalize_system_,
    ):
        func.restype = None
    lib.initialize_system_py_(
        xyz, sizes, elements, monomers, ct.byref(integer(n)), os.fsencode(settings)
    )
    try:
        total = real()
        lib.get_energy_pbc_(xyz, ct.byref(integer(natoms)), box, ct.byref(total))
        parts = [real() for _ in range(7)]
        lib.get_energy_decomp_pbc_(xyz, ct.byref(integer(natoms)), box, *(ct.byref(v) for v in parts))
        close(sum(v.value for v in parts), total.value)
        if separate_electrostatics:
            split = lib.get_electrostatic_energy_decomp_pbc_
            split.argtypes = [dp, ip, dp, dp, dp]
            split.restype = None
            permanent, induced = real(), real()
            split(xyz, ct.byref(integer(natoms)), box, ct.byref(permanent), ct.byref(induced))
            close(permanent.value + induced.value, parts[-1].value)
            return total.value, parts[0].value, permanent.value, induced.value
        return total.value, parts[0].value
    finally:
        lib.finalize_system_()


def run(binary, case, coordinates, simulation_type, gpu=False, pcg=False, settings=EXAMPLE / "mbx.json"):
    case.mkdir()
    shutil.copyfile(settings, case / "mbx.json")
    for file in ("h2o.json", "force_field.json"):
        shutil.copyfile(EXAMPLE / file, case / file)
    deck = read(EXAMPLE / "simulation.json")
    deck["SimulationType"] = simulation_type
    deck["Systems"][0]["MBXGPUInductionMolecularPCG"] = pcg
    if gpu:
        deck["Systems"][0].update(MBXGPUFlexibleWaterElectrostatics=True, MBXUseGPUPME=True, MBXLocalWaterClusters=True)
    deck.update(NumberOfEquilibrationCycles=0, NumberOfProductionCycles=40, WriteRestartEvery=40)
    deck["Components"][0].update(TranslationProbability=0.0, RotationProbability=0.0)
    if simulation_type == "MonteCarlo":
        deck["WriteBinaryRestartEvery"] = 25
        deck["Systems"][0].update(PrintEnergyTerms=True, MBXWriteProductionFrames=True)
    write(case / "start.json", {"h2o": coordinates})
    write(case / "simulation.json", deck)
    env = dict(os.environ, RASPA_DIR=str(case), OMP_NUM_THREADS="1")
    env["MBX_GPU_ELECTROSTATICS"] = "1" if gpu else "0"
    if pcg:
        env["RASPA_MBX_CACHE_STATS"] = "1"
    if simulation_type == "MonteCarlo":
        env["RASPA_MBX_STEPS_PER_CYCLE"] = "1"
    with (case / "run.log").open("w") as log:
        process = subprocess.run([str(binary)], cwd=case, env=env, stdout=log, stderr=subprocess.STDOUT)
    if process.returncode:
        raise RuntimeError((case / "run.log").read_text(errors="replace")[-4000:])
    if pcg:
        output = (case / "run.log").read_text(errors="replace")
        records = re.findall(r"MBX_GPU_MOLECULAR_PCG calls=(\d+) iterations=(\d+) max_true_residual2=(\S+)", output)
        if not records:
            raise AssertionError("No CUDA molecular PCG solver counters")
        tolerance = read(settings)["MBX"]["dipole_tolerance"]
        for calls, iterations, residual in records:
            assert int(calls) > 0 and int(iterations) > 0, records
            assert 0.0 <= float(residual) < tolerance, (residual, tolerance)
    if simulation_type == "EnergyEvaluation":
        return read(case / "output/energy_evaluation.json")["systems"][0]
    (path,) = (case / "output").glob("output_*.json")
    return read(path)["output"]


def check_restart_options(binary, root, gpu, pcg):
    chain = root / "chain"
    env = dict(os.environ, OMP_NUM_THREADS="1", RASPA_MBX_STEPS_PER_CYCLE="1",
               MBX_GPU_ELECTROSTATICS=str(int(gpu)), RASPA_MBX_CACHE_STATS="1")

    def replay(name, options, error=None, resume=True):
        case = root / name
        case.mkdir()
        for file in ("start.json", "mbx.json", "h2o.json", "force_field.json"):
            shutil.copyfile(chain / file, case / file)
        deck = read(chain / "simulation.json")
        if resume:
            shutil.copyfile(chain / "restart_data.bin", case / "input.bin")
            deck.update(RestartFromBinaryFile=True, BinaryRestartFileName="input.bin")
        options_in = deck["Systems"][0]
        for key in ("MBXGPUFlexibleWaterElectrostatics", "MBXUseGPUPME", "MBXGPUInductionMolecularPCG"):
            options_in.pop(key, None)
        options_in.update(options)
        write(case / "simulation.json", deck)
        result = subprocess.run([str(binary)], cwd=case, env=dict(env, RASPA_DIR=str(case)), stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True)
        if error:
            assert result.returncode and error in result.stdout, result.stdout[-1800:]
            return
        assert result.returncode == 0, result.stdout[-1800:]
        expected = next((chain / "output").glob("restart*.json"))
        actual = next((case / "output").glob("restart*.json"))
        assert read(actual) == read(expected), name
        def moves(folder):
            return read(next((folder / "output").glob("output_*.json")))["output"]["MCMoveStatistics"]
        assert moves(chain) == moves(case), name
        if pcg:
            assert re.search(r"MBX_GPU_MOLECULAR_PCG calls=[1-9]\d* iterations=[1-9]\d*", result.stdout), name

    # Repeat only the PME switch. The electrostatics and molecular solver are inherited.
    replay("restart-device", {"mbxusegpupme": gpu, "mbxgpuwaterdampingtable": False,
                              "MBXGPUINDUCTIONPOLLINTERVAL": 0})
    replay("restart-wrong-device", {"MBXUseGPUPME": not gpu}, "MBXUseGPUPME differs")
    replay("restart-trimer-cache", {"mbxgpuwatertrimers": True}, "require MBXWaterTrimerCache on restart.")
    for index, (key, value) in enumerate((("MBXGPUWaterDampingTable", True), ("mbxgpuwaterdampingtable", True),
                                          ("mbxgpuinductionpollinterval", 2))):
        # Solver controls now work for molecular PCG. They still need the CUDA device.
        replay(f"no-device-{index}", {key: value, "MBXGPUFlexibleWaterElectrostatics": True,
                                       "MBXUseGPUPME": False}, "requires MBXFlexibleWater and GPU PME", resume=False)
    if gpu:
        replay("fresh-missing-mode", {"MBXUseGPUPME": True}, "Use MBXGPUFlexibleWaterElectrostatics", resume=False)
        replay("no-tensor", {"MBXGPUFlexibleWaterElectrostatics": True, "MBXUseGPUPME": True,
                             "MBXGPUWaterPermanentPairReuse": True}, "requires water GPU electrostatics", resume=False)
        replay("no-pcg", {"MBXGPUFlexibleWaterElectrostatics": True, "MBXUseGPUPME": True,
                           "MBXGPUInductionGraph": True}, "require bulk MC", resume=False)
    replay("no-da", {"MBXWaterOneBodyDA": True, "MBXDelayedAcceptance": False},
           "requires delayed acceptance", resume=False)


def water(center, length, angle):
    angle = math.radians(angle)
    x, y, z = center
    return [[x, y, z], [x + length, y, z], [x + 0.958 * math.cos(angle), y + 0.958 * math.sin(angle), z]]


def geometry(coords):
    o, h1, h2 = coords
    r1, r2 = math.dist(o, h1), math.dist(o, h2)
    cos_theta = sum((h1[i] - o[i]) * (h2[i] - o[i]) for i in range(3)) / (r1 * r2)
    return r1, r2, math.degrees(math.acos(max(-1.0, min(1.0, cos_theta))))


def check_accepted_step(chain, start, lib, lengths, settings):
    """One attempted displacement per frame links a single MC decision to its MBX delta."""
    log = chain / "output/energy_terms.s0.csv"
    with log.open(newline="") as stream:
        accepted_rows = [row for row in csv.DictReader(stream) if row["type"] == "bead displacement"]
    frames = sorted((chain / "production_frames").glob("*.json"))
    assert len(frames) == 40, len(frames)
    # RASPA energy units are amu Å² ps⁻² per particle (the CSV stores internal units).
    unit = 1.6605402e-27 * (1e-10 / 1e-12) ** 2 * 6.0221419947e23 / 4184.0
    previous = start
    accepted = 0
    first = {}
    for path in frames:
        frame = read(path)
        current = frame["h2o"]
        moved = [i for i, (a, b) in enumerate(zip(previous, current)) if math.dist(a, b) > 1e-12]
        if moved:
            assert len(moved) == 1, moved
            row = accepted_rows[accepted]
            accepted += 1
            if not first:
                idx = 3 * (moved[0] // 3)
                first = dict(
                    cycle=frame["production_cycle"],
                    zeroBasedAtom=moved[0],
                    geometryBefore=geometry(previous[idx : idx + 3]),
                    geometryAfter=geometry(current[idx : idx + 3]),
                    loggedDelta_kcal_per_mol_box=float(row["E_diff"]) * unit,
                )
                if lib:
                    initial, _ = native_mbx(lib, previous, lengths, settings)
                    final, _ = native_mbx(lib, current, lengths, settings)
                    delta = final - initial
                    close(first["loggedDelta_kcal_per_mol_box"], delta)
                    first.update(
                        nativeDelta_kcal_per_mol_box=delta,
                        residual_kcal_per_mol_box=first["loggedDelta_kcal_per_mol_box"] - delta,
                    )
        previous = current
    assert first and accepted == len(accepted_rows)
    return first


def exercise(binary, library, root, gpu=False, pcg=False):
    # RASPA subprocesses select the tested device; this process is the independent CPU reference.
    os.environ["MBX_GPU_ELECTROSTATICS"] = "0"
    lib = ct.CDLL(str(library)) if library else None
    settings = EXAMPLE / "mbx.json"
    if pcg:
        # Compare solver accuracy after convergence using the same Hamiltonian and the same squared-residual gate.
        config = read(settings)
        config["MBX"]["dipole_tolerance"] = 1e-26
        settings = root / "tight-mbx.json"
        write(settings, config)
    lengths = read(EXAMPLE / "simulation.json")["Systems"][0]["BoxLengths"]
    neighbor = water([9.4, 8.0, 8.0], 0.958, 104.52)
    cases = [
        ("reference", 0.958, 104.52),
        ("stretch", 1.015, 104.52),
        ("bend", 0.958, 112.0),
        ("returned", 0.958, 104.52),
    ]
    energies = {}
    for label, length, angle in cases:
        coords = water([6.5, 8.0, 8.0], length, angle) + neighbor
        report = run(binary, root / label, coords, "EnergyEvaluation", gpu, pcg, settings)
        terms = report["mbxRawEnergyTerms [kcal/mol]"]
        total = report["energy"]["Total potential energy [K]"] * KELVIN_TO_KCAL
        close(total, sum(terms[key] for key in TERMS))
        energies[label] = {"total": total, "oneBody": terms[TERMS[0]]}
        if lib:
            reference = native_mbx(lib, coords, lengths, settings, separate_electrostatics=gpu)
            full, one = reference[:2]
            if gpu:
                permanent, induced = reference[2:]
                close(terms[TERMS[-2]], permanent)
                close(terms[TERMS[-1]], induced)
                if pcg:
                    # Absolute box energies, kcal/mol; compare to a separate native CPU MBX invocation.
                    for observed, expected in ((total, full), (terms[TERMS[-2]], permanent), (terms[TERMS[-1]], induced)):
                        assert abs(observed - expected) <= 1e-8, (label, observed, expected)
                energies[label]["permanentResidual"] = terms[TERMS[-2]] - permanent
                energies[label]["inducedResidual"] = terms[TERMS[-1]] - induced
            close(total, full)
            close(terms[TERMS[0]], one)
            energies[label].update(
                nativeTotal=full,
                nativeOneBody=one,
                totalResidual=total - full,
                oneBodyResidual=terms[TERMS[0]] - one,
            )
    for label in ("stretch", "bend"):
        assert abs(energies[label]["oneBody"] - energies["reference"]["oneBody"]) > 0.1, label
        fwd = energies[label]["total"] - energies["reference"]["total"]
        rev = energies["returned"]["total"] - energies[label]["total"]
        close(fwd, -rev)
        energies[label].update(deltaForward=fwd, deltaReverse=rev)
    start = water([6.5, 8.0, 8.0], 0.958, 104.52) + neighbor
    report = run(binary, root / "chain", start, "MonteCarlo", gpu, pcg, settings)
    stats = report["MCMoveStatistics"]["system"]["h2o"]["Bead displacement"]
    accepted = sum(stats["accepted"]) if isinstance(stats["accepted"], list) else stats["accepted"]
    assert 0 < accepted < stats["all"], stats
    (path,) = (root / "chain/output").glob("restart*.json")
    final = read(path)["h2o"]
    geometries = [geometry(final[i : i + 3]) for i in range(0, len(final), 3)]
    assert any(max(abs(a - 0.958), abs(b - 0.958)) > 1e-4 for a, b, _ in geometries), geometries
    assert any(abs(angle - 104.52) > 0.01 for _, _, angle in geometries), geometries
    total = report["runningEnergies"]["Total potential energy [K]"] * KELVIN_TO_KCAL
    close(total, report["recomputedEnergies"]["Total potential energy [K]"] * KELVIN_TO_KCAL)
    restart = run(binary, root / "reread", final, "EnergyEvaluation", gpu, pcg, settings)
    close(total, restart["energy"]["Total potential energy [K]"] * KELVIN_TO_KCAL)
    if lib:
        full, one = native_mbx(lib, final, lengths, settings)
        close(total, full)
        close(report["mbxRawEnergyTerms [kcal/mol]"][TERMS[0]], one)
    result = {
        "snapshotEnergies_kcal_per_mol_box": energies,
        "nativeCPUReference": bool(lib),
        "attempted": stats["all"],
        "accepted": accepted,
        "OH1_OH2_angstrom_angle_degrees": geometries,
        "finalEnergy_kcal_per_mol_box": total,
    }
    if lib:
        result["finalNativeEnergy_kcal_per_mol_box"] = full
        result["finalResidual_kcal_per_mol_box"] = total - full
    result["firstAcceptedBeadMove"] = check_accepted_step(root / "chain", start, lib, lengths, settings)
    if pcg:
        # A fresh CPU chain with the same RNG stream must retain the same coordinates after every trial.
        run(binary, root / "cpu-chain", start, "MonteCarlo", settings=settings)
        expected = sorted((root / "cpu-chain/production_frames").glob("*.json"))
        actual = sorted((root / "chain/production_frames").glob("*.json"))
        assert len(actual) == len(expected) == 40
        for first, second in zip(actual, expected):
            assert read(first)["h2o"] == read(second)["h2o"], first.name
        # Catch silent fallback when molecular PCG is requested without flexible GPU electrostatics.
        try:
            run(binary, root / "missing-device", start, "EnergyEvaluation", pcg=True, settings=settings)
        except RuntimeError as exc:
            assert "MBXGPUInductionMolecularPCG" in str(exc), str(exc)
        else:
            raise AssertionError("The flexible molecular-PCG request silently fell back to CPU")
        result["cpuAndPCGTrialDecisionsMatch"] = True
    check_restart_options(binary, root, gpu, pcg)
    result["restartDeviceAndOptionChecksPassed"] = True
    write(root / "verification.json", result)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--library", type=Path, help="also compare to a native MBX shared library")
    parser.add_argument("--gpu", action="store_true", help="exercise flexible scalar CUDA electrostatics")
    parser.add_argument("--molecular-pcg", action="store_true", help="verify flexible CUDA PCG against tight native CPU MBX")
    parser.add_argument("--output", type=Path, help="new directory for replay inputs and results")
    args = parser.parse_args()
    if args.molecular_pcg and not (args.gpu and args.library):
        parser.error("--molecular-pcg requires --gpu and --library")
    binary = args.binary.resolve()
    library = args.library.resolve() if args.library else None
    if args.output:
        root = args.output.resolve()
        root.mkdir(parents=True, exist_ok=False)
        exercise(binary, library, root, args.gpu, args.molecular_pcg)
    else:
        with tempfile.TemporaryDirectory() as temp:
            exercise(binary, library, Path(temp), args.gpu, args.molecular_pcg)
