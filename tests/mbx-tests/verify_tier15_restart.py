"""Check Tier 1.5 per-system switches on a binary checkpoint continuation."""
import argparse
from pathlib import Path
import tempfile

from verify_tier1_restart import exercise


def compare(binary, root, species, parents, switches):
    case = root / species
    case.mkdir()
    settings = dict.fromkeys(switches, True)
    coords, checkpoint = exercise(binary, case, species, {**parents, **settings}, settings)
    inherited, _ = exercise(binary, case, species, {}, settings, checkpoint)
    assert inherited == coords, species
    disabled = dict.fromkeys(switches, False)
    exercise(binary, case, species, disabled, disabled, checkpoint)


def check(binary, root):
    pme = {"MBXUseGPUPME": True, "MBXGPUInductionMolecularPCG": True,
           "MBXGPUInductionGraph": True, "MBXGPUInductionPollInterval": 2}
    compare(binary, root, "h2o", {**pme, "MBXWaterTrimerCache": True, "MBXGPUWaterTrimers": True},
            ("MBXWaterTrimerIncidentList", "MBXGPUWaterTrimerParallelPIP", "MBXLocalMonomerEnergy",
             "MBXGPUFusedDimerRows", "MBXGPUPackedTermResults"))
    compare(binary, root, "co2", {**pme, "MBXGPUCBMCTrialEnergies": True},
            ("MBXGPUInductionGraphReuse", "MBXGPUFrameworkPairDifference", "MBXGPUCBMCReusePacking",
             "MBXGPUCBMCTrialGeometry", "MBXGPUFusedDimerRows", "MBXLocalMonomerEnergy"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        check(args.binary.resolve(strict=True), Path(directory))