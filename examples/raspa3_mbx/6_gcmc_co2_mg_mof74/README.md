# CO₂ adsorption in Mg-MOF-74 by GCMC

Run `./run.sh` with MBX-enabled `raspa3` on `PATH`, or set `RASPA3_EXECUTABLE` to its absolute path. Both inputs start from an empty 2 × 2 × 5 supercell at 298 K and 1 kPa, with fugacity coefficient 1.

## Included inputs

- `Mg_MOF74_pacman.cif` supplies the fixed framework and PACMAN/DDEC6 charges. `force_field.json` uses **fitted Lennard–Jones** framework–CO₂ parameters and their tail correction.
- `co2.json` defines the rigid C,O,O monomer. `mbx.json` enables CO₂ three-body terms. MBX computes guest many-body interactions and electrostatics, including the response of guest induced dipoles to other guests and framework charges.
- Translation, rotation, CBMC reinsertion and CBMC insertion/deletion have relative weights 1:1:1:4. `SwapProbability` selects insertion/deletion.

## Longer calculation

The short default has 2 initialization, 2 equilibration and 5 production cycles. In a fresh copy, select `cp simulation.production.json simulation.json` and run `./run.sh` for the manuscript's fitted-Lennard–Jones input (10,000 initialization and 20,000 production cycles), or `cp simulation_energy_bias.json simulation.json` to enable pretabulated energy-biased insertions (`UseEnergyBias: true`). Establish equilibrium and statistical uncertainty independently. [Integration manuscript](../../../README.md#citing)

## Output

The short input writes loading and move statistics, text/JSON reports, coordinate snapshots and `output/energy_terms.s0.csv` for accepted moves. It also enables a guest density grid and a molecular trajectory.
