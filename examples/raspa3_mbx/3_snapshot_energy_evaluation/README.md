# Single-point energy for CO₂ in MFI

`SimulationType: EnergyEvaluation` reads `co2_snapshot.json` and evaluates the energy at its specified coordinates. The program prints the decomposition and writes `output/energy_evaluation.json`. The supplied rigid `co2` monomer uses MBX site order C,O,O. [Snapshot input and units](../../../docs/manual/restart.md#evaluating-the-energy-of-a-coordinate-snapshot)

## Run

Run `./run.sh` here with MBX-enabled `raspa3` on `PATH`, or set `RASPA3_EXECUTABLE` to its absolute path.
