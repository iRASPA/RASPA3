"""Verify periodic MB-pol L-BFGS cell derivatives against energies of displaced boxes."""
import argparse
import itertools
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile


FIXTURE = Path(__file__).resolve().with_name("water_trimer_minimization")
LENGTHS = (27.4, 26.3, 25.6)
BASE_CELL = [[length if i == j else 0.0 for j in range(3)] for i, length in enumerate(LENGTHS)]
# Regular-cell order. Shears are symmetric engineering strains, B_ij = B_ji = 1/2.
BASIS = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
STRAIN_STEP = 2.0e-5
PRESSURE_PA = 2.5e6
PA_A3_TO_KCAL_MOL = 1e-30 * 6.02214076e23 / 4184.0
MASSES = (15.9949, 1.008, 1.008)


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def close(actual, expected, tol, label, rtol=0.0):
    if not math.isclose(actual, expected, abs_tol=tol, rel_tol=rtol):
        raise AssertionError(f"{label}: {actual:.12g} vs {expected:.12g} (abs. {abs(actual-expected):.3g})")


def water_geometry(rigid):
    coords = load(FIXTURE / "start.json")["h2o"]
    ref = [r for _, r in load(FIXTURE / "h2o.json")["pseudoAtoms"]]
    positions = []
    for m in range(3):
        atoms = coords[3*m:3*m+3]
        if rigid:
            # Use congruent copies of the reference monomer in three distinct orientations.
            # Mapping by proper cyclic rotations avoids a second rigid fit changing a bond.
            oxygen = atoms[0]
            atoms = [[oxygen[k] + r[(k+m) % 3] - ref[0][(k+m) % 3] for k in range(3)] for r in ref]
        # The first molecule is across a periodic face from both others; wrap by molecule.
        offset = -9.7 + (LENGTHS[0] if m == 0 else 0.0)
        positions.extend([[x+offset, y, z] for x, y, z in atoms])
    oxygen_distance = math.dist(positions[0], positions[3])
    periodic_neighbor = [positions[3][0]+LENGTHS[0], *positions[3][1:]]
    if oxygen_distance < 20 or math.dist(positions[0], periodic_neighbor) > 4.5:
        raise AssertionError("Fixture lost its periodic trimer contact")
    return positions


def strained(v, basis, h):
    # exp(h B) matches the logarithmic cell coordinates; each input vector is Cartesian.
    i, j = basis
    result = list(v)
    if i == j:
        result[i] = math.exp(h) * v[i]
    else:
        c, s = math.cosh(h/2), math.sinh(h/2)
        result[i], result[j] = c*v[i]+s*v[j], s*v[i]+c*v[j]
    return result


def displaced_geometry(xyz, basis, h, rigid):
    cell = [strained(col, basis, h) for col in BASE_CELL]
    if not rigid:
        return cell, [strained(p, basis, h) for p in xyz]
    result = []
    for start in range(0, len(xyz), 3):
        mol = xyz[start:start+3]
        com = [sum(w*p[k] for w, p in zip(MASSES, mol))/sum(MASSES) for k in range(3)]
        new_com = strained(com, basis, h)
        result.extend([[p[k]+new_com[k]-com[k] for k in range(3)] for p in mol])
    return cell, result


def volume(cell):
    a, b, c = cell
    return sum(a[k]*(b[(k+1)%3]*c[(k+2)%3]-b[(k+2)%3]*c[(k+1)%3]) for k in range(3))


def evaluate(executable, folder, cell, xyz, rigid, *, fixed=False, gpu=False, steps=1, cluster=False,
             omit_trimer=False, checkpoint_run=False, resume_from=None, terms=False):
    folder.mkdir()
    sim = load(FIXTURE / "simulation.json")
    sim["MaximumNumberOfMinimizationSteps"] = steps
    # A single-point job converges before the first step so atom gradients correspond to the input.
    tolerance = 1.0e12 if steps == 1 else 1e-10
    sim.update(RMSGradientTolerance=tolerance, MaxGradientTolerance=tolerance)
    if checkpoint_run:
        sim["WriteBinaryRestartEvery"] = 2
    if resume_from is not None:
        (folder/"input.bin").write_bytes(resume_from.read_bytes())
        sim.update(RestartFromBinaryFile=True, BinaryRestartFileName="input.bin")
    sys = sim["Systems"][0]
    sys.update(BoxLengths=LENGTHS, ExternalPressure=PRESSURE_PA,
               MBXMinimizationBoundary="Cluster" if cluster else "Periodic",
               CellType="Fixed" if fixed else "Regular", MinimizationAlgorithm="LBFGS")
    if gpu:
        sys["MBXMinimizationGPUWater"] = True
    if terms:
        sys.update(MBXMinimizationGPUWaterDimer=True, MBXMinimizationGPUWaterDispersion=True,
                   MBXMinimizationGPUWaterElectrostatics=True, MBXMinimizationMolecularPCG=True)
    component = load(FIXTURE / "h2o.json")
    if rigid:
        component["Type"] = "rigid"
        for key in ("Connectivity", "Bonds", "Bends"):
            del component[key]
    ff = load(FIXTURE / "force_field.json")
    ff.update(CutOffVDW=9.0, CutOffCoulomb=9.0)
    mbx = load(FIXTURE / "mbx.json")
    mbx["MBX"].update(realspace_cutoff=9.0, twobody_cutoff=6.5, threebody_cutoff=4.5,
                      alpha_ewald_elec=0.6, alpha_ewald_disp=0.6, grid_fftdim_elec=[64]*3,
                      grid_fftdim_disp=[64]*3, dipole_tolerance=1e-16)
    if resume_from is not None:
        # The checkpoint must supply the original explicit mesh; this input omits it.
        del mbx["MBX"]["grid_fftdim_elec"], mbx["MBX"]["grid_fftdim_disp"]
    if omit_trimer:
        mbx["MBX"]["ignore_3b_poly"] = [["h2o"] * 3]
    cards = {"simulation.json": sim, "force_field.json": ff, "h2o.json": component,
             "mbx.json": mbx, "start.json": {"SimulationBox": {"cell": cell}, "h2o": xyz}}
    for name, data in cards.items():
        (folder/name).write_text(json.dumps(data), encoding="utf-8")
    proc = subprocess.run([str(executable)], cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env={**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"})
    if cluster:
        if proc.returncode == 0 or not re.search(r"variable.cell.{0,100}periodic|cluster.{0,100}fixed.cell",
                                                  proc.stdout, re.I):
            raise AssertionError(f"Expected Cluster + Regular rejection, got {proc.returncode}: {proc.stdout[-1500:]}")
        return
    reached_limit = steps > 1 and "Minimization did not converge for all systems" in proc.stdout
    if checkpoint_run and not (proc.returncode and reached_limit):
        raise AssertionError(f"{folder.name}: expected a nonconverged step-limit exit, got {proc.returncode}")
    if proc.returncode and not reached_limit:
        raise RuntimeError(f"{folder.name} exited {proc.returncode}: {proc.stdout[-2200:]}")
    out = load(folder/"output/minimization.s0.json")
    if out["algorithm"] != "L-BFGS" or out["mbx"]["boundary"] != "Periodic":
        raise AssertionError(f"{folder.name}: incorrect minimizer or boundary")
    if reached_limit and (out["converged"] or out["iterations"] != steps - 1):
        raise AssertionError("Unexpected L-BFGS termination")
    if steps == 1 and (out["iterations"] != 0 or not out["converged"]):
        raise AssertionError(f"{folder.name}: requested a single point, but coordinates may have moved")
    return out


def verify(executable, root, rigid, gpu, terms=False):
    name = "rigid" if rigid else "flexible"
    xyz = water_geometry(rigid)
    base = evaluate(executable, root/(name+"-reference"), BASE_CELL, xyz, rigid)["mbx"]
    if base["objective"] != "U + PV" or len(base["initialCellGradientKcalPerMol"]) != 6:
        raise AssertionError(f"{name}: six periodic enthalpy derivatives required")
    v0 = volume(BASE_CELL)
    close(base["volumeAngstrom3"], v0, 1e-8, name+" V")
    close(base["externalPressurePa"], PRESSURE_PA, 1e-7, name+" P")
    pv = PRESSURE_PA*v0*PA_A3_TO_KCAL_MOL
    # SI Avogadro constant and the legacy RASPA constant differ by 2.1e-7 relative.
    close(base["pressureVolumeKcalPerMol"], pv, 1e-10, name+" PV", rtol=3e-7)
    close(base["initialEnthalpyKcalPerMol"]-base["energyKcalPerMol"], pv, 1e-10, name+" H-U", rtol=3e-7)
    if not rigid:
        without_3b = evaluate(executable, root/"omit-periodic-trimer", BASE_CELL, xyz, rigid,
                              fixed=True, omit_trimer=True)["mbx"]
        if abs(base["energyKcalPerMol"]-without_3b["energyKcalPerMol"]) <= 1e-6:
            raise AssertionError("No measurable native three-body energy across the periodic face")
    errors = []
    for k, basis in enumerate(BASIS):
        enthalpies = []
        for sign, suffix in ((-1, "minus"), (1, "plus")):
            cell, distorted = displaced_geometry(xyz, basis, sign*STRAIN_STEP, rigid)
            sp = evaluate(executable, root/f"{name}-{k}-{suffix}", cell, distorted, rigid, fixed=True)["mbx"]
            enthalpies.append(sp["energyKcalPerMol"] + PRESSURE_PA*volume(cell)*PA_A3_TO_KCAL_MOL)
        fd = (enthalpies[1]-enthalpies[0])/(2*STRAIN_STEP)
        analytic = base["initialCellGradientKcalPerMol"][k]
        close(analytic, fd, 6e-4, f"{name} dH/d(strain {basis})", rtol=2e-5)
        errors.append(abs(analytic-fd))
    if gpu:
        device = evaluate(executable, root/(name+"-cuda"), BASE_CELL, xyz, rigid, gpu=True, terms=terms)["mbx"]
        if terms:
            if not all(device[k] > 0 for k in ("gpuDimerCalls", "gpuDispersionCalls", "gpuElectrostaticCalls",
                                                 "lastIterations")) or device["nativeElectrostaticFallbacks"]:
                raise AssertionError("Missing CUDA derivatives on the orthorhombic cell")
            if not 0 <= device["lastResidual"] < 1e-16:
                raise AssertionError("Unconverged induced dipoles")
            tilted = [row[:] for row in BASE_CELL]
            tilted[1][0] = 0.1
            tilted_ref = evaluate(executable, root/(name+"-tilted-ref"), tilted, xyz, rigid)["mbx"]
            tilted_gpu = evaluate(executable, root/(name+"-tilted-gpu"), tilted, xyz, rigid,
                                  gpu=True, terms=True)["mbx"]
            if tilted_gpu["gpuElectrostaticCalls"] or not tilted_gpu["nativeElectrostaticFallbacks"]:
                raise AssertionError("A tilted box must use native electrostatic derivatives")
            close(tilted_gpu["energyKcalPerMol"], tilted_ref["energyKcalPerMol"], 2e-7, name+" tilted CPU/GPU U")
            for a, b in zip(tilted_gpu["initialCellGradientKcalPerMol"], tilted_ref["initialCellGradientKcalPerMol"]):
                close(a, b, 2e-4, name+" tilted CPU/GPU strain")
        if (not device["gpuWaterRequested"] or device["threeBodyBackend"] != "CUDA"
                or device["gpuWaterTrimerEnergyGradientCalls"] < 1):
            raise AssertionError("CUDA did not evaluate the periodic trimer energy and gradient")
        close(device["energyKcalPerMol"], base["energyKcalPerMol"], 2e-7, name+" CPU/GPU U")
        for key, count, tolerance in (("gradientsKcalPerMolAngstrom", 27, 2e-5),
                                      ("initialCellGradientKcalPerMol", 6, 2e-4)):
            cpu, cuda = base[key], device[key]
            if key == "gradientsKcalPerMolAngstrom":
                cpu, cuda = list(itertools.chain(*cpu)), list(itertools.chain(*cuda))
            if len(cpu) != count or len(cuda) != count:
                raise AssertionError(f"Incomplete {key} array")
            for j, (a, b) in enumerate(zip(cpu, cuda)):
                close(b, a, tolerance, f"{name} CPU/GPU {key}[{j}]")
    relax = root/(name+"-relax")
    end = evaluate(executable, relax, BASE_CELL, xyz, rigid, steps=5, checkpoint_run=not rigid)
    end_h = end["mbx"]["enthalpyKcalPerMol"]
    start_h = base["initialEnthalpyKcalPerMol"]
    if not (end["iterations"] > 0 and end_h < start_h - 1e-6
            and abs(end["mbx"]["volumeAngstrom3"] - v0) > 1e-7):
        raise AssertionError(f"{name}: expected downhill minimization with an actual cell update")
    if not rigid:
        # The capped run must checkpoint its active system at iteration 4.
        resume = evaluate(executable, root/"flexible-resumed", BASE_CELL, xyz, rigid, steps=9,
                          checkpoint_run=True, resume_from=relax/"restart_data.bin")
        m = resume["mbx"]
        if (end["iterations"] != 4 or resume["iterations"] != 8 or m["cellGradientStartIteration"] != 4
                or not m["enthalpyKcalPerMol"] < end_h - 1e-6):
            raise AssertionError("Expected downhill continuation from iteration 4 through 8")
        expected_meshes = {"electrostatics": [64]*3, "dispersion": [64]*3}
        if not (end["mbx"]["fixedPMEGrids"] == m["fixedPMEGrids"] == expected_meshes):
            raise AssertionError("Explicit PME grids changed across the binary checkpoint")
    print(f"{name}: maximum cell-gradient error {max(errors):.4g} kcal/mol, "
          f"five-step enthalpy change {end_h-start_h:.6g} kcal/mol", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True, help="RASPA3 executable or launcher")
    parser.add_argument("--gpu", action="store_true", help="also compare CUDA against native CPU")
    parser.add_argument("--gpu-terms", action="store_true", help="check CUDA 2B, 3B, dispersion and electrostatics")
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="mbx-cell-") as directory:
        root = Path(directory)
        evaluate(binary, root/"cluster-with-cell", BASE_CELL, water_geometry(False), False, cluster=True)
        for rigid in (False, True):
            verify(binary, root, rigid, args.gpu or args.gpu_terms, args.gpu_terms)


if __name__ == "__main__":
    main()
