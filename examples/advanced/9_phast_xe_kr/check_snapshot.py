#!/usr/bin/env python3
"""Independently check the last HKUST-1 configuration from run.py (NumPy and Gemmi).

Use the full dense matrix without the C++ host factorization or trial cache.
This check is specific to the unshifted PHAST example and its cubic conventional cell.
"""

import argparse
import json
import math
from pathlib import Path

import gemmi
import numpy as np


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def check(folder):
    cfg = read(folder / "simulation.json")
    settings = cfg["Systems"][0]
    ff = read(folder / "force_field.json")
    mbd = settings.get("PHASTMBD", False)
    mutual = settings.get("PHASTMutualPolarization", False)
    if (not (mutual or mbd) or settings.get("ComputePolarization", False) or settings["NumberOfUnitCells"] != [1, 1, 1]
            or ff["TruncationMethod"] != "truncated" or ff["TailCorrections"]
            or any(row["type"] != "PHAST" for row in ff["SelfInteractions"])):
        raise ValueError("expected PHAST mutual induction or PHAST-MBD")
    (result,) = (folder / "output").glob("output*.json")
    (restart,) = (folder / "output").glob("restart*.json")
    out = read(result)
    coords = read(restart)
    structure = gemmi.read_small_structure(str(folder / settings["FileName"]))
    cell = structure.cell
    if (cell.a, cell.b, cell.c, cell.alpha, cell.beta, cell.gamma) != (26.343, 26.343, 26.343, 90, 90, 90):
        raise ValueError("expected the cubic HKUST-1 cell")
    framework = structure.get_all_unit_cell_sites()
    nh = len(framework)
    if nh != 624:
        raise ValueError(f"unexpected number of host atoms: {nh}")
    atoms = {row["name"]: row for row in ff["PseudoAtoms"]}
    params = {row["name"]: row["parameters"] for row in ff["SelfInteractions"]}
    names = [a.label for a in framework]
    xyz = [list(cell.orthogonalize(a.fract)) for a in framework]
    for gas in cfg["Components"]:
        name = gas["Name"]
        xyz.extend(coords[name])
        names.extend([name] * len(coords[name]))
    n = len(names)
    if not n > nh:
        raise ValueError("empty final snapshot")
    xyz = np.array(xyz)
    alpha = np.array([atoms[a]["polarizability"] for a in names])
    q = np.array([atoms[a]["charge"] for a in names])
    np.testing.assert_allclose(q.sum(), 0, atol=1e-10)
    dr = xyz[:, None, :] - xyz[None, :, :]
    dr -= cell.a * np.rint(dr / cell.a)
    r = np.linalg.norm(dr, axis=2)
    np.fill_diagonal(r, np.inf)

    # Evaluate raw exponential and damped dispersion parameters in K.
    removed = 0.0
    energies = {"framework-molecule VDW [K]": 0.0, "molecule-molecule VDW [K]": 0.0}
    for i in range(nh, n):
        for j in range(i):
            d = r[i, j]
            if d >= ff["CutOffVDW"]:
                continue
            a, b = params[names[i]], params[names[j]]
            beta = 2 * a[0] * b[0] / (a[0] + b[0])
            x = beta * d
            u = 596.725194095 / beta * math.exp(beta * (a[1] + b[1]) / 2 - x)
            for k, scale in enumerate([0.021958709, 0.0061490647, 0.0017219135], start=2):
                power = 2 * k + 2
                f = 1 - math.exp(-x) * math.fsum(x**m / math.factorial(m) for m in range(power + 1))
                dispersion = f * math.sqrt(a[k]*b[k]) * scale / 3.166811429e-6 / d**power
                u -= dispersion
                if power == 6:
                    removed += dispersion
            key = "framework-molecule VDW [K]" if j < nh else "molecule-molecule VDW [K]"
            energies[key] += u

    def wolf(d):
        return math.erfc(.13*d) / d**2 + .26 / math.sqrt(math.pi) * math.exp(-(.13*d)**2) / d

    cutoff = ff["CutOffCoulomb"]
    e = np.zeros((n, 3))
    for i in range(nh, n):
        for j in range(nh):
            d = r[i, j]
            if d < cutoff:
                e[i] += q[j] * (wolf(d) - wolf(cutoff)) * dr[i, j] / d
    np.fill_diagonal(r, 1)

    def tensor(damping):
        x = damping * r
        f2 = 1 - np.exp(-x) * (1 + x + x**2 / 2)
        f3 = f2 - np.exp(-x) * x**3 / 6
        blocks = (f2/r**3)[:, :, None, None] * np.eye(3)
        blocks -= (3*f3/r**5)[:, :, None, None] * np.einsum("ija,ijb->ijab", dr, dr)
        # The average over equal nearest images cancels the off-diagonal terms
        # containing an axis exactly at the half-box boundary.
        ties = np.abs(np.abs(dr) - cell.a/2) < cell.a * 1e-12
        for i in range(3):
            for j in range(i):
                mask = ties[:, :, i] | ties[:, :, j]
                blocks[:, :, i, j][mask] = 0
                blocks[:, :, j, i][mask] = 0
        blocks[np.arange(n), np.arange(n)] = np.eye(3) / alpha[:, None, None]
        return blocks.transpose(0, 2, 1, 3).reshape(3*n, 3*n)

    energies["polarization [K]"] = 0.0
    if mutual:
        matrix = tensor(2.1304)
        dipoles = np.linalg.solve(matrix, e.ravel())
        np.testing.assert_allclose(matrix @ dipoles, e.ravel(), atol=1e-12)
        conversion = out["initialization"]["units"]["Coulomb potential [K]"]
        energies["polarization [K]"] = -0.5 * conversion * np.dot(e.ravel(), dipoles)
    if mbd:
        c6 = np.array([params[name][2] for name in names])
        omega = 4 * c6 * 0.021958709 / (3 * alpha**2)
        scale = np.repeat(omega * np.sqrt(alpha), 3)
        c = tensor(settings["PHASTMBDDamping"]) * np.outer(scale, scale)
        eig = np.linalg.eigvalsh(c)
        empty = np.linalg.eigvalsh(c[:3 * nh, :3 * nh])
        if min(eig[0], empty[0]) <= 0:
            raise ValueError("unstable coupled oscillators")
        delta = math.fsum([*np.sqrt(eig), *-np.sqrt(empty), *(-3 * omega[nh:])])
        collective = delta * (3.81911146e-12 * 4.13412763705e16)  # MPMC vdw.c
        energies["PHAST-MBD correction [K]"] = collective + removed
        print(f"CDM {collective:.9f} K, removed C6 attraction {-removed:.9f} K")
    print(f"{nh} host + {n-nh} guest atoms, {3*n} dipole components")
    for key, reference in energies.items():
        actual = out["output"]["recomputedEnergies"][key]
        print(f"{key}: RASPA {actual:.10f}, reference {reference:.10f}, difference {actual-reference:.3g}")
        atol = 3e-6 if key.startswith("PHAST-MBD") else 1e-7
        np.testing.assert_allclose(actual, reference, rtol=1e-10, atol=atol)
    drift = out["output"]["drift"]["Total potential energy [K]"]
    np.testing.assert_allclose(drift, 0, atol=3e-6 if mbd else 1e-6)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    check(parser.parse_args().directory)
