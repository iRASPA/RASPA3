# Rigid MB-pol water in the NPT ensemble

Run `./run.sh` with MBX-enabled `raspa3` on `PATH`, or set `RASPA3_EXECUTABLE` to its absolute path. Both inputs use 298 K, 1 bar, a 24 Å initial cubic cell, and translation, rotation, CBMC reinsertion and isotropic volume moves.

## Included inputs

| Input | Water molecules | Initialization / equilibration / production cycles |
| --- | ---: | ---: |
| `simulation.json` | 16 | 2 / 2 / 5 |
| `simulation.production.json` | 512 | 10,000 / 0 / 10,000 |

The short example starts from dilute water and tests move execution. The rigid `h2o` monomer uses the original MB-pol model in O,H,H order. MBX evaluates the intermolecular energy including induction, with two- and three-body cutoffs of 9 and 5 Å. The fixed classical trial parameters are ε(O)/kB = 135 K, σ(O) = 3.176 Å, q(O) = −0.672 e and q(H) = +0.336 e.

## Longer calculation

In a fresh copy, select the 512-water input with `cp simulation.production.json simulation.json`, then run `./run.sh`. To enable polarization blocks, set `"MBXCBMCBlockLength": 5` and optionally `"MBXBlockWasteRecycling": true` inside `Systems[0]`. The reuse of state energies (`MBXReuseStateEnergy`) is on by default. Isotropic volume trials use the full energy. Check equilibration and the volume distribution before interpreting density or structure. The fixed 12 Å cutoff sets a minimum cubic side of 24 Å. The imposed pressure enters the volume-move acceptance rule. The reported mechanical-pressure diagnostic is the molecular virial of the sampled energy, with the gradients and virial of MBX.

## Output

The short input writes text/JSON reports, coordinate restarts and accepted-move energies (`output/energy_terms.s0.csv`). It also enables radial distribution functions and a molecular trajectory.
