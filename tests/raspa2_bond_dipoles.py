"""Regenerate the real and reciprocal energy terms in BondDipoles.Raspa2Reference with the sibling RASPA2 checkout.

Run python3 tests/raspa2_bond_dipoles.py [path/to/raspa2]. The ordinary C++ regression
uses recorded values so building RASPA3 does not require RASPA2 or a C compiler.
"""

from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile


INPUT = """SimulationType MonteCarlo
NumberOfCycles 1
NumberOfInitializationCycles 0
PrintEvery 1
Forcefield ExampleZeolitesForceField
CutOff 10.0
ChargeMethod Ewald
Box 0
CutOffChargeCharge 10.0
CutOffChargeBondDipole 10.0
CutOffBondDipoleBondDipole 10.0
BoxLengths 26 28 30
ExternalTemperature 300
ExternalPressure 10000
EwaldParameters 0.30 9 9 9
NoReciprocalCutOff yes
Component 0 MoleculeName CO2
            MoleculeDefinition ExampleDefinitions
            TranslationProbability 1.0
            CreateNumberOfMolecules 2
"""

# Let RASPA2 prepare its normal Ewald buffers and exclusions, then replace the random
# starting positions with the same two CO2 molecules as in tests/raspakit-tests/ewald.cpp.
DRIVER = r"""#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <string.h>
#include <math.h>
#include "simulation.h"
#include "molecule.h"
#include "framework.h"
#include "input.h"
#include "ewald.h"
#include "inter_energy.h"
#include "run.h"
int main(void)
{
  INPUT_CRYSTAL = strdup("");
  RASPA_DIRECTORY = strdup(".");
  ReadInputFile("simulation.input");
  CurrentSystem = 0;
  if(CutOffChargeChargeSquared[0]!=100.0 || CutOffChargeBondDipoleSquared!=100.0 ||
     CutOffBondDipoleBondDipoleSquared!=100.0) return 1;
  VECTOR first[3] = {{2,3,3.851},{2,3,5},{2,3,6.149}};
  VECTOR second[][3] = {
    {{4.951,5,6.7},{6.1,5,6.7},{7.249,5,6.7}},
    {{24.2106,4.0808,6.7},{24.9,5,6.7},{25.5894,5.9192,6.7}},
    {{11.5106,3,4.0808},{12.2,3,5},{12.8894,3,5.9192}},
    {{13.9,3,3.851},{13.9,3,5},{13.9,3,6.149}}
  };
  for(int i=0;i<3;i++) Adsorbates[0][0].Atoms[i].Position = first[i];
  for(int test=0; test<sizeof(second)/sizeof(second[0]); ++test)
  {
    printf("case %d\n",test);
    for(int i=0;i<3;i++) Adsorbates[0][1].Atoms[i].Position = second[test][i];
    CalculateTotalInterChargeChargeCoulombEnergy();
    CalculateTotalInterChargeBondDipoleCoulombEnergy();
    CalculateTotalInterBondDipoleBondDipoleCoulombEnergy();
    EwaldFourierEnergy();
    printf("C %.16g D %.16g alpha %.16g cutoff %.16g\n",COULOMBIC_CONVERSION_FACTOR,DEBYE_CONVERSION_FACTOR,Alpha[0],ReciprocalCutOffSquared[0]);
    printf("real %.16g %.16g %.16g\n", UAdsorbateAdsorbateChargeChargeReal[0], UAdsorbateAdsorbateChargeBondDipoleReal[0], UAdsorbateAdsorbateBondDipoleBondDipoleReal[0]);
    printf("fourier %.16g %.16g %.16g\n", UAdsorbateAdsorbateChargeChargeFourier[0], UAdsorbateAdsorbateChargeBondDipoleFourier[0], UAdsorbateAdsorbateBondDipoleBondDipoleFourier[0]);
  }
}
"""


def main():
    root = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parents[2] / "raspa2"
    src = root / "src"
    with tempfile.TemporaryDirectory() as work:
        directory = Path(work)
        for file in (root / "forcefield/ExampleZeolitesForceField").glob("*.def"):
            shutil.copy(file, directory)
        lines = (root / "molecules/ExampleDefinitions/CO2.def").read_text().splitlines()
        counts = next(i for i, line in enumerate(lines) if "BondDipoles" in line) + 1
        values = lines[counts].split()
        values[2] = "2"
        lines[counts] = " ".join(values)
        index = lines.index("# Number of config moves")
        lines[index:index] = ["# Bond dipoles", "0 1 1.25", "1 2 -0.4"]
        (directory / "CO2.def").write_text("\n".join(lines) + "\n")
        (directory / "simulation.input").write_text(INPUT)
        (directory / "driver.c").write_text(DRIVER)
        sources = sorted(p for p in src.glob("*.c") if p.name != "main.c")
        subprocess.run(
            [os.environ.get("CC", "cc"), "-std=gnu99", "-fcommon", "-w", "-I", src,
             "driver.c", *sources, "-lm", "-o", "reference"],
            cwd=directory, check=True,
        )
        print("Columns in internal energy units: charge-charge, charge-dipole, dipole-dipole", flush=True)
        subprocess.run([directory / "reference"], cwd=directory, check=True)


if __name__ == "__main__":
    main()
