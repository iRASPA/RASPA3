"""Central differences of native MBX energy gradients for real Cartesian coordinates."""
import argparse
import ctypes as ct
import json
import os
from pathlib import Path

import numpy as np


_DOUBLE = ct.POINTER(ct.c_double)


def write_nrg(path, monomers):
    """Write (monomer id, real atom names, coordinates in angstrom) in the given order."""
    with Path(path).open("x", encoding="utf-8") as f:
        f.write("SYSTEM NRG\n")
        for monomer, atom_names, coords in monomers:
            coords = np.asarray(coords, dtype=float)
            if coords.shape != (len(atom_names), 3) or not np.isfinite(coords).all():
                raise ValueError("Expected one finite XYZ coordinate per atom")
            f.write(f"MOLECULE\nMONOMER {monomer}\n")
            for atom, (x, y, z) in zip(atom_names, coords):
                f.write(f"{atom} {x:.17g} {y:.17g} {z:.17g}\n")
            f.write("ENDMON\nENDMOL\n")
        f.write("ENDSYS\n")


class NativeGradient:
    """A private, fixed-cell MBX system using input-order real atoms. Use as a context manager."""
    def __init__(self, bridge, nrg, mbx_json, box=None):
        self.lib = ct.CDLL(str(Path(bridge).resolve()))
        self.lib.mbx_cartesian_error.restype = ct.c_char_p
        self.lib.mbx_cartesian_open.argtypes = [ct.c_char_p, ct.c_char_p, _DOUBLE, ct.POINTER(ct.c_size_t)]
        self.lib.mbx_cartesian_open.restype = ct.c_void_p
        self.lib.mbx_cartesian_get_positions.argtypes = [ct.c_void_p, _DOUBLE]
        self.lib.mbx_cartesian_get_positions.restype = ct.c_int
        self.lib.mbx_cartesian_energy_gradient.argtypes = [ct.c_void_p, _DOUBLE, _DOUBLE, _DOUBLE]
        self.lib.mbx_cartesian_energy_gradient.restype = ct.c_int
        self.lib.mbx_cartesian_close.argtypes = [ct.c_void_p]
        self.lib.mbx_cartesian_close.restype = None
        cell = None
        if box is not None:
            cell = np.ascontiguousarray(box, dtype=np.float64).reshape(3, 3)
            if not np.isfinite(cell).all() or np.linalg.det(cell) <= 0:
                raise ValueError("The specified cell must be finite and right-handed")
        nat = ct.c_size_t()
        self.handle = self.lib.mbx_cartesian_open(os.fsencode(nrg), os.fsencode(mbx_json),
                        None if cell is None else cell.ctypes.data_as(_DOUBLE), ct.byref(nat))
        if not self.handle:
            raise RuntimeError(self.lib.mbx_cartesian_error().decode())
        self.positions = np.empty((nat.value, 3), dtype=np.float64)
        if self.lib.mbx_cartesian_get_positions(self.handle, self.positions.ctypes.data_as(_DOUBLE)):
            self.close()
            raise RuntimeError(self.lib.mbx_cartesian_error().decode())

    def __enter__(self):
        return self

    def close(self):
        if self.handle:
            self.lib.mbx_cartesian_close(self.handle)
            self.handle = None

    def __exit__(self, exc_type, exc, tb):
        self.close()

    def energy_gradient(self, xyz):
        if self.handle is None:
            raise RuntimeError("The MBX system is closed")
        q = np.ascontiguousarray(xyz, dtype=np.float64)
        if q.shape != self.positions.shape or not np.isfinite(q).all():
            raise ValueError("Unexpected coordinate shape or non-finite position")
        g = np.empty_like(q)
        e = ct.c_double()
        if self.lib.mbx_cartesian_energy_gradient(self.handle, q.ctypes.data_as(_DOUBLE),
                                                ct.byref(e), g.ctypes.data_as(_DOUBLE)):
            raise RuntimeError(self.lib.mbx_cartesian_error().decode())
        return e.value, g


def cartesian_hessian(model, xyz, active_atoms, step_angstrom=0.0002):
    """Return H_ij = d g_i / d q_j (kcal mol^-1 A^-2). Unlisted real atoms stay fixed."""
    if not np.isfinite(step_angstrom) or step_angstrom <= 0:
        raise ValueError("The finite-difference step must be finite and positive")
    x = np.array(xyz, dtype=np.float64, order="C", copy=True)
    if x.ndim != 2 or x.shape[1] != 3 or not np.isfinite(x).all():
        raise ValueError("Expected a finite array of shape (atoms, 3)")
    active = np.asarray(active_atoms)
    if (active.ndim != 1 or not len(active) or active.dtype.kind not in "iu" or
            np.any(active < 0) or np.any(active >= len(x)) or len(np.unique(active)) != len(active)):
        raise ValueError("Specify distinct zero-based real atom indices in range")
    active = active.astype(np.intp, copy=False)
    dofs = (3 * active[:, None] + np.arange(3)).reshape(-1)
    h = np.empty((len(dofs), len(dofs)), dtype=float)
    try:
        for column, d in enumerate(dofs):
            origin = x.flat[d]
            try:
                x.flat[d] = origin + step_angstrom
                _, plus = model.energy_gradient(x)
                x.flat[d] = origin - step_angstrom
                _, minus = model.energy_gradient(x)
            finally:
                x.flat[d] = origin
            h[:, column] = (plus.ravel()[dofs] - minus.ravel()[dofs]) / (2*step_angstrom)
    finally:
        energy, gradient = model.energy_gradient(x)
    if not np.isfinite(h).all():
        raise ValueError("Non-finite finite-difference Hessian")
    return dict(hessian=h, energy=energy, gradient=gradient, active_atoms=active,
                step_angstrom=step_angstrom, max_asymmetry=float(np.max(np.abs(h-h.T))))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bridge", required=True, type=Path)
    p.add_argument("--nrg", required=True, type=Path)
    p.add_argument("--mbx-json", required=True, type=Path)
    p.add_argument("--box", nargs=9, type=float, metavar="A")
    p.add_argument("--active", required=True, help="comma-separated zero-based real atom indices, or all")
    p.add_argument("--step", type=float, default=0.0002, help="Cartesian displacement in angstrom")
    p.add_argument("--output", required=True, type=Path, help="new NPZ output file")
    args = p.parse_args()
    if args.output.exists():
        p.error("Output already exists")
    with NativeGradient(args.bridge, args.nrg, args.mbx_json, args.box) as model:
        active = np.arange(len(model.positions)) if args.active == "all" else [int(i) for i in args.active.split(",")]
        result = cartesian_hessian(model, model.positions, active, args.step)
    with args.output.open("xb") as f:
        np.savez(f, **result, units=np.array("kcal/mol, angstrom"), xyz_angstrom=model.positions)
    print(json.dumps({"active_atoms":len(active), "gradient_calls":6*len(active)+1,
                      "max_abs_H_minus_HT_kcal_per_mol_A2":result["max_asymmetry"]}))


if __name__ == "__main__":
    main()
