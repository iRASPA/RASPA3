"""Prepare an editable flexible MB-pol W512 NPT GPU input with an SPC/E proposal potential."""
import argparse
import json
import math
from pathlib import Path
import shutil


SWITCHES = {
    "electrostatics": ("MBXGPUFlexibleWaterElectrostatics", "MBXUseGPUPME"),
    "molecular-pcg": ("MBXGPUInductionMolecularPCG",),
    "dimer-cache": ("MBXAcceptedDimerCache", "MBXGPUAcceptedDimerCache", "MBXGPUDimerList", "MBXGPUFusedDimerRows"),
    "trimers": ("MBXWaterTrimerCache", "MBXGPUWaterTrimers", "MBXWaterTrimerIncidentList", "MBXGPUWaterTrimerParallelPIP"),
    "real-dispersion": ("MBXLocalRealSpaceDispersion", "MBXGPULocalRealSpaceDispersion"),
    "reciprocal-dispersion": ("MBXGPUReciprocalDispersion",),
    "packed-results": ("MBXGPUPackedTermResults",),
    "pressure-virial": ("MBXGPUFlexibleWaterPressureVirial",),
    "delayed-acceptance": ("MBXDelayedAcceptance",),
    "checkpoint-cache": ("MBXKeepCacheOnCheckpointWrite",),
    "buffered-log": ("MBXBufferedEnergyLog",),
}


def prepare(source, destination, equilibration=1, production=5, disabled=(), dipole_tolerance=None,
            volume_da=False, preset=None, automatic=False):
    if dipole_tolerance is not None and (not math.isfinite(dipole_tolerance) or dipole_tolerance <= 0.0):
        raise ValueError("dipole tolerance must be positive and finite")
    deck = json.loads((source / "simulation.json").read_text(encoding="utf-8"))
    ff = json.loads((source / "force_field.json").read_text(encoding="utf-8"))
    deck.update(NumberOfEquilibrationCycles=equilibration, NumberOfProductionCycles=production,
                WriteRestartEvery=500, WriteBinaryRestartEvery=1000, PrintEvery=10,
                NumberOfBlocks=max(3, min(production, 5)), OptimizeMCMovesEvery=50)
    system = deck["Systems"][0]
    system.update(UseMBX=True, MBXFlexibleWater=True, MBXGPUFlexibleWaterElectrostatics=True,
                  MBXUseGPUPME=True, MBXGPUInductionMolecularPCG=True,
                  MBXLocalWaterClusters=True, MBXLocalMonomerEnergy=False,
                  MBXReuseStateEnergy=True, MBXAcceptedDimerCache=True, MBXGPUAcceptedDimerCache=True,
                  MBXGPUDimerList=True, MBXGPUFusedDimerRows=True,
                  MBXWaterTrimerCache=True, MBXGPUWaterTrimers=True, MBXWaterTrimerIncidentList=True,
                  MBXGPUWaterTrimerParallelPIP=True, MBXLocalRealSpaceDispersion=True,
                  MBXGPULocalRealSpaceDispersion=True, MBXGPUReciprocalDispersion=True,
                  MBXGPUPackedTermResults=True, MBXGPUFlexibleWaterPressureVirial=True,
                  MBXDelayedAcceptance=True, MBXVolumeDelayedAcceptance=volume_da, MBXCBMCBlockLength=0, ChargeMethod="Ewald",
                  PrintEnergyTerms=True, MBXBufferedEnergyLog=True, MBXKeepCacheOnCheckpointWrite=True,
                  VolumeMoveProbability=0.002, ExternalPressure=100000.0, ExternalTemperature=298.0,
                  MBXPerformanceSummary=True)
    if preset is not None:
        if preset not in ("pme", "esp"):
            raise ValueError("Expected pme or esp")
        if set(disabled) - {"checkpoint-cache", "buffered-log"}:
            raise ValueError("The matched water presets require the full GPU and delayed-acceptance paths")
        system.update(
            MBXLocalMonomerEnergy=True, MBXMutualInduction=True, MBXWaterOneBodyDA=True,
            MBXWaterCBMCSharedNeighbors=True, MBXVolumeDelayedAcceptance=True,
            MBXGPUInductionGeometryGuess=True, MBXGPUWaterPairTensorReuse=True,
            MBXGPUWaterPermanentPairReuse=True, MBXGPUInductionGraph=True,
            MBXGPUInductionBatchedChecks=True, MBXGPUInductionStreamOverlap=True,
            MBXGPUWaterDampingTable=True, MBXGPUPrelayoutInfluence=True,
            MBXGPUInductionWarmStart=True, MBXGPUInductionDeviceConvergence=True,
            MBXGPUInductionPollInterval=0, MBXGPUWaterPMEFirst=True,
            MBXGPUWaterPolarizableSitesOnly=True, MBXGPUWaterConcurrentPIP=True,
            MBXGPUWaterPCGFusion=True, MBXGPUWaterDimerWarps=True,
            MBXGPUWaterIncrementalField=True, MBXGPUWaterESP=(preset == "esp"),
        )
        deck["Components"][0].update(PartialReinsertionProbability=0.25, NumberOfTrialMolecules=4)
    for feature in disabled:
        for key in SWITCHES[feature]:
            system[key] = False
    if not system["MBXDelayedAcceptance"]:
        system["MBXVolumeDelayedAcceptance"] = False
    if "electrostatics" in disabled:
        system["MBXGPUInductionMolecularPCG"] = False
    if set(disabled).intersection(("dimer-cache", "trimers", "real-dispersion", "reciprocal-dispersion")):
        system["MBXGPUPackedTermResults"] = False
    deck["Components"][0].update(TranslationProbability=1.0, RotationProbability=1.0,
                                  BeadDisplacementProbability=1.0, ReinsertionProbability=0.0)
    ff.update(CutOffVDW=10.0, CutOffCoulomb=10.0, TailCorrections=False)
    for atom in ff["PseudoAtoms"]:
        atom["charge"] = {"Ow": -0.8476, "Hw": 0.4238}[atom["name"]]
    for interaction in ff["SelfInteractions"]:
        if interaction["name"] == "Ow":
            interaction["parameters"] = [78.2, 3.166]
    mbx = json.loads((source / "mbx.json").read_text(encoding="utf-8"))
    if dipole_tolerance is not None:
        mbx["MBX"]["dipole_tolerance"] = dipole_tolerance
    elif system["MBXGPUInductionMolecularPCG"]:
        mbx["MBX"]["dipole_tolerance"] = 1e-22
    if automatic:
        if preset is None:
            raise ValueError("--auto requires --preset pme or esp")
        # Keep the force field and proposal settings independent of the device.
        for key in list(system):
            if key.startswith("MBXGPU") or key in {
                "MBXUseGPUPME", "MBXAcceptedDimerCache", "MBXLocalMonomerEnergy",
                "MBXLocalRealSpaceDispersion", "MBXLocalWaterClusters",
                "MBXWaterTrimerIncidentList", "MBXWaterTrimerCache", "MBXReuseStateEnergy",
            }:
                del system[key]
        system.update(MBXAcceleration="Auto", MBXDevice="CUDA", MBXElectrostatics=preset.upper())
        if preset == "pme":
            system["MBXGPUFlexibleWaterPressureVirial"] = True
    inputs = [source / name for name in ("h2o.json", "start.json")]
    for item in inputs:
        if not item.is_file():
            raise FileNotFoundError(item)
    destination.mkdir(parents=True, exist_ok=False)
    for item in inputs:
        shutil.copy2(item, destination / item.name)
    for name, contents in (("simulation.json", deck), ("force_field.json", ff), ("mbx.json", mbx)):
        (destination / name).write_text(json.dumps(contents, indent=2) + "\n", encoding="utf-8", newline="\n")
    gpu_elec = 'export MBX_GPU_ELECTROSTATICS=${MBX_GPU_ELECTROSTATICS:-1}\n' if "electrostatics" not in disabled else ""
    launcher = (
        "#!/bin/sh\n"
        "set -eu\n\n"
        'script_directory=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)\n'
        'if [ -n "${RASPA3_EXECUTABLE:-}" ]; then\n'
        '  case $RASPA3_EXECUTABLE in\n'
        '    /*) raspa3_executable=$RASPA3_EXECUTABLE ;;\n'
        '    */*) raspa3_executable=$(CDPATH= cd -- "$(dirname -- "$RASPA3_EXECUTABLE")" && pwd)/$(basename -- "$RASPA3_EXECUTABLE") ;;\n'
        '    *) raspa3_executable=$(command -v "$RASPA3_EXECUTABLE") || {\n'
        '         echo "Cannot find RASPA3_EXECUTABLE on PATH: $RASPA3_EXECUTABLE" >&2\n'
        '         exit 127\n'
        '       } ;;\n'
        '  esac\n'
        'elif command -v raspa3 >/dev/null 2>&1; then\n'
        '  raspa3_executable=$(command -v raspa3)\n'
        'else\n'
        '  echo "Load an MBX-enabled RASPA3 installation or set RASPA3_EXECUTABLE=/absolute/path/to/raspa3." >&2\n'
        '  exit 127\n'
        'fi\n'
        'if [ ! -f "$raspa3_executable" ] || [ ! -x "$raspa3_executable" ]; then\n'
        '  echo "RASPA3 executable is not a regular executable file: $raspa3_executable" >&2\n'
        '  exit 126\n'
        'fi\n'
        'export RASPA_DIR=$script_directory\n'
        'export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}\n'
        + gpu_elec
        + 'cd "$script_directory"\n'
        'exec "$raspa3_executable" "$@"\n'
    )
    run_sh = destination / "run.sh"
    run_sh.write_text(launcher, encoding="utf-8", newline="\n")
    run_sh.chmod(0o755)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="new run directory")
    parser.add_argument("--equilibration", type=int, default=1)
    parser.add_argument("--production", type=int, default=5)
    parser.add_argument("--disable", choices=SWITCHES, nargs="+", default=[], help="turn off the named features")
    parser.add_argument("--dipole-tolerance", type=float, help="squared residual tolerance for the induced dipoles")
    parser.add_argument("--volume-da", action="store_true", help="also apply delayed acceptance to volume changes")
    parser.add_argument("--preset", choices=("pme", "esp"),
                        help="matched W512 NPT presets with volume DA and partial reinsertion")
    parser.add_argument("--auto", action="store_true", help="let RASPA select the GPU kernels for the chosen preset")
    args = parser.parse_args()
    if args.auto and not args.preset:
        parser.error("--auto requires --preset pme or esp")
    if args.equilibration < 0 or args.production < 1:
        parser.error("equilibration must be nonnegative and production must be positive")
    prepare(Path(__file__).resolve().parent, args.destination, args.equilibration, args.production, args.disable, args.dipole_tolerance, args.volume_da, args.preset, args.auto)