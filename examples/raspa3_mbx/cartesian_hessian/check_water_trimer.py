"""Regression test on the ordinary all-water trimer distributed with MBX."""
import argparse
import json
from pathlib import Path

import numpy as np

from cartesian_hessian import NativeGradient, cartesian_hessian


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bridge", required=True)
    p.add_argument("--fixture", type=Path, required=True)
    args = p.parse_args()
    d = args.fixture
    coords = []
    names = []
    for line in (d / "input.nrg").read_text(encoding="utf-8").splitlines():
        fields = line.split()
        if fields and fields[0] in {"O", "H"}:
            coords.append([float(x) for x in fields[1:]])
            names.append(fields[0])
    if names != ["O", "H", "H"] * 3:
        raise ValueError("Expected MBX's pure-water trimer normal_modes fixture")
    with NativeGradient(args.bridge, d/"input.nrg", d/"mbx.json") as native:
        x = native.positions.copy()
        np.testing.assert_allclose(x, coords, rtol=0, atol=1e-12)
        atoms = np.arange(len(x))
        result = cartesian_hessian(native, x, atoms, 1e-5)
        h = result["hessian"]
        hhalf = cartesian_hessian(native, x, atoms, 5e-6)["hessian"]
        subset = [6, 0]
        ix = (np.array(subset)[:,None]*3 + np.arange(3)).ravel()
        hsub = cartesian_hessian(native, x, subset, 1e-5)["hessian"]
        dxyz = np.cos(np.arange(x.size)+1.).reshape(x.shape)
        dxyz /= np.linalg.norm(dxyz)
        step = 5e-4
        e, grad = native.energy_gradient(x)
        ep, _ = native.energy_gradient(x + step*dxyz)
        em, _ = native.energy_gradient(x - step*dxyz)
        dgrad = (ep - em)/(2*step)
        curv_e = (ep + em - 2*e)/(step**2)
        curv_h = dxyz.ravel() @ h @ dxyz.ravel()
    ref = np.loadtxt(d/"expected_outputs"/"hessian.dat")
    mass = np.repeat([15.994914619 if a=="O" else 1.007825032 for a in names], 3)
    h_ref_units = 418.4*(h+h.T)/2/np.sqrt(np.outer(mass,mass))
    report = dict(natoms=len(names), dimensions=list(h.shape),
          energy_kcal_mol=float(e), max_abs_reference_massweighted_ps_inverse_squared=float(np.max(np.abs(h_ref_units-ref))),
          relative_frobenius_reference=float(np.linalg.norm(h_ref_units-ref)/np.linalg.norm(ref)),
          energy_fd_curvature_kcal_mol_A2=float(curv_e), hessian_curvature_kcal_mol_A2=float(curv_h),
          max_abs_asymmetry_kcal_mol_A2=result["max_asymmetry"],
          max_abs_step_halving_difference_kcal_mol_A2=float(np.max(np.abs(h-hhalf))),
          max_abs_subset_difference_kcal_mol_A2=float(np.max(np.abs(hsub-h[np.ix_(ix,ix)]))),
          abs_directional_gradient_error_kcal_mol_A=float(abs(dgrad-np.sum(dxyz*grad))))
    passed = (abs(e+15.6917)<1e-4 and report["relative_frobenius_reference"]<5e-5 and
              abs(curv_e-curv_h)<2e-3 and result["max_asymmetry"]<1e-4 and
              report["max_abs_step_halving_difference_kcal_mol_A2"]<1e-4 and
              report["max_abs_subset_difference_kcal_mol_A2"]<1e-6 and
              report["abs_directional_gradient_error_kcal_mol_A"]<1e-4)
    print(json.dumps(dict(passed=bool(passed),**report), indent=2))
    if not passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
