#!/usr/bin/env python3
"""Compare two short joint-HMC runs. Usage: verify_joint_hmc.py BASE CANDIDATE."""

import csv
import json
import math
import sys
from itertools import zip_longest
from pathlib import Path


SWITCHES = (
    "MBXGPUJointIntegration", "MBXHMCReuseUFFEnergy", "MBXHMCRollback",
    "MBXHMCDeferEwald", "MBXHMCDeferBareHost", "MBXGPUHMCHostGuest", "MBXHMCReuseEngineSlots",
)
KCAL_PER_K = 8.314464919 / 4184.0
KCAL_PER_UNIT = 1.6605402e-27 * 1e4 * 6.0221419947e23 / 4184.0


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read_json(path):
    return json.loads(path.read_bytes())


def one(directory, pattern):
    path, = directory.glob(pattern)
    return path


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def matched(a, b, label):
    for i, (x, y) in enumerate(zip_longest(a, b), start=1):
        check(x is not None and y is not None, f"{label} count differs at row {i}")
        yield i, x, y


def settings(root):
    data = read_json(root / "simulation.json")
    s, = data["Systems"]
    for key in SWITCHES:
        s.pop(key, None)
    return data


def xyz(path):
    with path.open(encoding="utf8") as stream:
        for n in stream:
            yield next(stream), [next(stream).split() for _ in range(int(n))]


def compare(a, b):
    cfg = settings(a)
    check(cfg == settings(b), "Input differs outside the HMC execution switches")
    system, = cfg["Systems"]
    component, = cfg["Components"]
    for name in (system["MBXFrameworkTopology"], system["MBXSettingsFile"], "force_field.json",
                 system["Name"] + ".cif", component["Name"] + ".json", system.get("RestartFileName")):
        if name:
            check((a / name).read_bytes() == (b / name).read_bytes(), f"Different input {name}")

    peak_energy = 0.0
    peak_coordinate = 0.0

    def energy(delta):
        nonlocal peak_energy
        check(math.isfinite(delta) and abs(delta) <= 1e-6, f"Energy difference {delta} kcal/mol")
        peak_energy = max(peak_energy, abs(delta))

    def position(x, y):
        nonlocal peak_coordinate
        check(len(x) == len(y) == 3, "Expected Cartesian coordinates")
        diff = [abs(float(v) - float(w)) for v, w in zip(x, y)]
        check(all(d <= 1e-7 for d in diff), f"Coordinate differences {diff} angstrom")
        peak_coordinate = max(peak_coordinate, *diff)

    left, right = (read_json(one(root / "output", "output_*.json"))["output"] for root in (a, b))
    for data in (left, right):
        check(data["MBXPolarization"] and data["mbxMutualInduction"], "Expected mutual polarization")
        check(abs(data["drift"]["Total potential energy [K]"]) < 1e-4, "Excessive energy drift")
        check(data["MBXPerformanceSummary"]["cycles"] == cfg["NumberOfProductionCycles"], "Incomplete production")
    energy((left["recomputedEnergies"]["Total potential energy [K]"]
            - right["recomputedEnergies"]["Total potential energy [K]"]) * KCAL_PER_K)
    for key, value in left["mbxRawEnergyTerms [kcal/mol]"].items():
        energy(value - right["mbxRawEnergyTerms [kcal/mol]"][key])
    for key, val in left["MBXPerformanceSummary"]["moves"].items():
        other = right["MBXPerformanceSummary"]["moves"][key]
        for col in ("attempts", "accepted", "stage1_passed", "stage2_tests", "stage2_accepted"):
            check(val.get(col) == other.get(col), f"Move count mismatch {key} {col}")

    attempts = 0
    accepted = 0
    for i, x, y in matched(table(a / "uff-hmc.csv"), table(b / "uff-hmc.csv"), "HMC"):
        attempts += 1
        accepted += int(x["keep"])
        for key in ("phase", "cycle", "attempt", "N", "MD_steps", "dt_fs", "keep", "overlap"):
            check(x[key] == y[key], f"HMC row {i} differs in {key}")
        for key in ("dUFF_kcal", "dK_kcal", "dH_kcal", "Uff_kcal_mol", "HG_kcal_mol", "MBX_kcal_mol"):
            if key == "dH_kcal" and x["overlap"] == "1":
                continue
            energy(float(x[key]) - float(y[key]))
        for row in (x, y):
            energy(float(row["replay_error"]))
        if x["overlap"] == "0":
            energy((float(x["dH_kcal"]) - float(x["dK_kcal"])) - (float(y["dH_kcal"]) - float(y["dK_kcal"])))
    expected = (cfg["NumberOfEquilibrationCycles"] * system.get("MBXFrameworkEquilibrationAttempts", 1)
                + cfg["NumberOfProductionCycles"] * system.get("MBXFrameworkAttempts", 1))
    check(attempts == expected and 0 < accepted < attempts, "Replay needs complete accepted and rejected HMC proposals")

    log = "output/energy_terms.s0.csv"
    events = 0
    for i, x, y in matched(table(a / log), table(b / log), "guest event"):
        events += 1
        for key in ("type", "component", "N"):
            check(x[key] == y[key], f"Guest event {i} differs in {key}")
        for key in ("total", "E_diff", "mbx_tot", "E2b", "E3b", "Edisp", "Eelec_perm", "Eelec_ind", "hg_VDW"):
            energy((float(x[key]) - float(y[key])) * KCAL_PER_UNIT)
    check(events, "No recorded guest events")

    def guest(path_x, path_y):
        x, y = read_json(path_x), read_json(path_y)
        for key in ("SimulationBox", "production_cycle"):
            check(x.get(key) == y.get(key), f"Guest frame mismatch in {key}")
        name = component["Name"]
        for _, u, v in matched(x[name], y[name], "guest atom"):
            position(u, v)

    guest(one(a / "output", "restart*.json"), one(b / "output", "restart*.json"))
    frames = [sorted((root / "production_frames").glob("s0-c*.json")) for root in (a, b)]
    check(frames[0], "No production frames")
    for _, x, y in matched(*frames, "guest frame"):
        check(x.name == y.name, "Guest frame names differ")
        guest(x, y)
    hosts = 0
    for _, x, y in matched(xyz(a / "uff-host.xyz"), xyz(b / "uff-host.xyz"), "host frame"):
        hosts += 1
        check(x[0] == y[0], "Host frame labels differ")
        for _, u, v in matched(x[1], y[1], "host atom"):
            check(u[0] == v[0], "Host atom types differ")
            position(u[1:], v[1:])
    check(hosts, "No host frames")
    print(f"PASS HMC {accepted}/{attempts} accepted, {events} guest events, "
          f"max energy discrepancy {peak_energy:.4g} kcal/mol, max coordinate error {peak_coordinate:.4g} angstrom")


if __name__ == "__main__":
    compare(*map(Path, sys.argv[1:]))
