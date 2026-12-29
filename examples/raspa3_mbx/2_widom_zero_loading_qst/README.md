# Widom insertion at zero loading

Widom test-particle insertions sample an empty MFI framework at 298 K. The guest count stays at zero. `ComputeZeroLoadingHeatOfAdsorption` reports the isosteric heat of adsorption at zero loading, and `PrintEnergyTerms` writes trial energies to `output/widom_energy_terms.s0.csv`. The default of 5 initialization and 10 production cycles demonstrates the outputs. A physical estimate needs sufficient insertion trials to resolve the Boltzmann-weighted averages.

## Run

Run `./run.sh` here with MBX-enabled `raspa3` on `PATH`, or set `RASPA3_EXECUTABLE` to its absolute path. To test pretabulated energy-biased Widom sampling (`UseEnergyBias: true`), copy `cp simulation_energy_bias.json simulation.json` in a fresh copy of this directory before running `./run.sh`.
