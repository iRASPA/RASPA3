# Energy logging and coordinate restarts

One rigid CO₂ molecule translates and rotates in MFI at 298 K for 2 initialization and 5 production cycles. `PrintEnergyTerms` writes the energy decomposition for accepted moves to `output/energy_terms.s0.csv`. `WriteRestartEvery: 5` sets the coordinate-restart interval to five cycles.

## Run

Run `./run.sh` here with MBX-enabled `raspa3` on `PATH`, or set `RASPA3_EXECUTABLE` to its absolute path. [Restart formats](../../../docs/manual/restart.md)
