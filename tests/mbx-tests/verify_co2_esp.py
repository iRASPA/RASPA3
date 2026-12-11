"""Test the rigid-framework ESP option and its binary-checkpoint model guard."""
import argparse
import os
from pathlib import Path
import tempfile
from unittest.mock import patch

from verify_block_waste_recycling import read, write
from verify_bulk_mixture import prepare, run
from verify_tier1_restart import exercise


OPTION = "MBXGPUCO2ESP"


def endpoint(binary, case, common, esp, offset):
    deck = prepare(case, ["co2"], True, 0.0, True, 0, False)
    deck.update(NumberOfProductionCycles=1, WriteRestartEvery=1)
    deck["Systems"][0].update(common)
    deck["Systems"][0][OPTION] = esp
    write(case / "simulation.json", deck)
    settings = read(case / "mbx.json")
    settings["MBX"].update(realspace_cutoff=9.0, alpha_ewald_elec=0.6, grid_density_elec=2.5,
                           spline_order_elec=6)
    write(case / "mbx.json", settings)
    start = read(case / "start.json")
    start["co2"].extend([[x + offset, y + 1.0, z] for x, y, z in start["co2"]])
    write(case / "start.json", start)
    report, coords = run(binary, case)
    terms = report["mbxRawEnergyTerms [kcal/mol]"]
    total = sum(terms[k] for k in ("twoBody (2B)", "threeBody (3B)", "fourBody (4B)", "dispersion",
                                   "permanentElectrostatics", "inducedElectrostatics"))
    return coords, total


def check_matched_delta(binary, root, common):
    energies = {False: [], True: []}
    for i, displacement in enumerate((4.0, 5.5)):
        pme, u_pme = endpoint(binary, root / f"pme-{i}", common, False, displacement)
        esp, u_esp = endpoint(binary, root / f"esp-{i}", common, True, displacement)
        assert pme == esp, "PME and ESP endpoints must use identical coordinates"
        energies[False].append(u_pme)
        energies[True].append(u_esp)
    pme_delta, esp_delta = (u2 - u1 for u1, u2 in energies.values())
    assert abs(pme_delta) > 1.e-4, "The fixture must have a measurable energy difference"
    assert abs(esp_delta - pme_delta) < 1.e-3, (pme_delta, esp_delta)  # kcal/mol


def check(binary, root):
    common = {"MBXUseGPUPME": True, "MBXCacheFrameworkField": True,
              "MBXGPUInductionMolecularPCG": True, "MBXMutualInduction": True}
    for name in ("default", "off", "on", "unsupported"):
        (root / name).mkdir()

    with patch.dict(os.environ, {"MBX_GPU_FRAMEWORK_FIELD": "1", "MBX_GPU_ELECTROSTATICS": "1"}):
        check_matched_delta(binary, root, common)
        default, _ = exercise(binary, root / "default", "co2", common, {OPTION: False})
        explicit, pme_checkpoint = exercise(binary, root / "off", "co2", {**common, OPTION: False}, {OPTION: False})
        assert default == explicit, "Explicitly disabling ESP changed the standard PME trajectory"

        esp, esp_checkpoint = exercise(binary, root / "on", "co2", {**common, OPTION: True}, {OPTION: True})
        resumed, _ = exercise(binary, root / "on", "co2", {}, {OPTION: True}, esp_checkpoint)
        assert resumed == esp, "The continued ESP trajectory differs at the same production endpoint"
        exercise(binary, root / "on", "co2", {OPTION: False}, {}, esp_checkpoint, "requires a coordinate restart")
        exercise(binary, root / "off", "co2", {OPTION: True}, {}, pme_checkpoint, "requires a coordinate restart")

        exercise(binary, root / "unsupported", "h2o", {**common, OPTION: True}, {}, error=OPTION)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        check(args.binary.resolve(strict=True), Path(tmp))
