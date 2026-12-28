# Bond dipoles

Each directory contains a complete input for the CPU executable. From the
repository root, run one case with

```sh
(cd examples/advanced/9_bond_dipoles/mc && ../../../../build/app/raspa3)
```

Replace `mc` with another directory below, or run `raspa3` from inside
the desired directory if the executable is on your path. Look in that
directory's `output/` for the results.

| Directory | Calculation | What to check |
| --- | --- | --- |
| [mc](mc/simulation.json) | Grand canonical NH₃ adsorption in MFI at 400 K and 1 bar | Accepted insertions and deletions, average loading and final energy drift |
| [md](md/simulation.json) | Eight rigid water molecules in NVE for 2,000 steps of 0.1 fs | Conserved energy and relative drift at each production print |
| [polarization](polarization/simulation.json) | Water Monte Carlo with direct polarization of oxygen by the full guest Ewald field | Nonzero polarization energy and agreement with the final energy recomputation |
| [phonons](phonons/simulation.json) | Minimize a three-site chain with one fixed site, then compute dispersion | Convergence in `minimization.s0.json` and 31 wavevectors with six branches in `phonon_dispersion.s0.txt` along Γ–X–M–Γ |

## Build a model

1. In a molecule or framework definition, add one `[A, B, Debye]` entry
   per bond. For example, the [water model](polarization/water.json)
   assigns two O–H dipoles with oxygen at index 0.

   ```json
   {
     "BondDipoles": [[0, 1, 2.0355990414582252], [0, 2, 2.0355990414582252]]
   }
   ```

2. Count from zero in the molecule's atom list. For a framework, use
   indices in the symmetry-expanded unit cell before group reordering.
   RASPA replicates each bond and wraps it across cell faces. A guest
   molecule uses its unwrapped coordinates. Choose distinct endpoints
   separated by a nonzero distance.
3. Use a positive moment for A → B or a negative one for B → A. The
   moment follows the bond midpoint and direction while its magnitude
   stays fixed. Reversing both the indices and the sign gives the same
   moment. Atomic charges contribute separately, so check the total
   molecular dipole before retaining charges on a converted model.
4. Set `"ChargeMethod": "Ewald"` in the system. Permanent moments work
   without polarization. For direct polarization, supply polarizabilities
   in the force field and use the settings in
   [polarization/simulation.json](polarization/simulation.json).
   `UseEwaldGuestPolarization` includes the reciprocal guest field.

## Choose a calculation

| Calculation | Constraints and checks |
| --- | --- |
| MC, CBMC, CFCMC, Gibbs and reaction moves | Fractional dipoles follow the molecule's Coulomb scaling. Check the final recomputed energy and accepted moves. |
| ParallelTMMC and WHAM | Use a single adsorbate in a box or a rigid, flexible or mixed framework. For a mobile host, use one dipolar template and enable hybrid MC. Exchanging replicas need matching dipole definitions and coupling grids. |
| MD | Start with a short NVE drift check. Mobile dipolar frameworks in spatially decomposed GPU dynamics require resident integration. |
| Minimization and phonons | Fixed sites contribute to interactions. Only mobile degrees of freedom produce vibrational branches. |

Use the classical force field. MBX and truncated electrostatics are
unsupported. See the [input reference](../../../docs/manual/commands.md),
[restart guide](../../../docs/manual/restart.md) and
[validation commands](../../../docs/manual/bond_dipole_benchmarks.md).

## Example parameters

The guest models start from the [ammonia](../../non_basic/10_mc_reaction_ammonia_synthesis)
and [water](../5_ti_fixed_lambda_nacl_in_water) examples. Each hydrogen's
charge and the corresponding opposite charge on the central atom become
a bond moment of magnitude `q × distance`, converted to Debye. The guest
site charges are then zeroed. This preserves the molecular charge and
dipole moment but changes higher multipoles. The short runs illustrate
the input and numerical checks. The converted models and the illustrative
oxygen polarizability have not been fitted to experimental data.
