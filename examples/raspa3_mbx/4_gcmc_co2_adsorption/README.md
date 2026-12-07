# CO₂ adsorption in MFI by GCMC

An initially empty MFI framework at 298 K and 100 kPa is sampled by translation, rotation and conventional insertion/deletion. The short run uses 2 initialization, 2 equilibration and 5 production cycles. The production report gives loading and move acceptance statistics, and `PrintEnergyTerms` writes accepted-move energies to `output/energy_terms.s0.csv`.

## Run

Run `./run.sh` here with MBX-enabled `raspa3` on `PATH`, or set `RASPA3_EXECUTABLE` to its absolute path.
