# CO₂ adsorption in IRMOF-1 with a generic host–guest potential

This short GCMC example samples rigid CO₂ in a fixed IRMOF-1 (MOF-5) cell at 298 K and 100 kPa, with fugacity coefficient 1. The ideal structure has no open metal sites. In a fresh copy of this directory, run `./run.sh` with an MBX-enabled RASPA3 executable on `PATH` or set `RASPA3_EXECUTABLE`. To run the second force-field model, use a separate fresh copy and execute `cp force_field.dreiding.json force_field.json` before `./run.sh`. For live flexible-framework MBX sampling with `HybridMC` (`framework.json`) and periodic energy-bias grid rebuilds, run `cp simulation_flexible_energy_bias.json simulation.json` before `./run.sh`.

| Input | Framework LJ self parameters | CO₂ LJ sites used for mixing |
| --- | --- | --- |
| `force_field.json` | UFF for Zn, O, C and H | TraPPE C and O |
| `force_field.dreiding.json` | DREIDING for O, C and H, UFF for Zn | Same TraPPE C and O |

Both inputs use Lorentz–Berthelot cross parameters, a 12 Å shifted LJ cutoff and no tail correction. RASPA takes `[ε/kB (K), σ (Å)]`. For tabulated well depths in kcal/mol and minimum-energy distances in Å, use `ε/kB = 4184 D₀/R` and `σ = r_min / 2^(1/6)`, with `R` in J mol⁻¹ K⁻¹. The Zn parameters and framework charges are held fixed for the comparison. [UFF](https://doi.org/10.1021/ja00051a040) · [DREIDING, Table II](https://doi.org/10.1021/j100389a010) · [TraPPE CO₂, Table I](https://doi.org/10.1002/aic.690470719)

The CIF and framework charges come from the [bundled IRMOF-1 example](../../non_basic/1_mc_adsorption_binary_mixture_co2_ch4_in_irmof_1/). `UseChargesFrom: PseudoAtoms` selects those charges because the CIF site-charge column contains zeros. MBX uses the rigid C,O,O monomer to evaluate guest–guest interactions and the guest electrostatic response to the fixed host. The physical RASPA LJ contribution is the framework–CO₂ interaction. Explicit `BinaryInteractions` override mixing, so remove any inherited Morse overrides for pairs that should use LJ. [Energy definition](../../../docs/mbx-upstream-sync.md#mbx-energy-definition)

## Assessing transferability

Compare the CO₂ Henry coefficient, zero-loading isosteric heat and isotherm against independent data at the same temperature. At 298 K the experimental and generic-force-field consensus isotherms agreed within uncertainty for IRMOF-1, while the simulated consensus overpredicted uptake in MIL-47. These are literature results with classical models. This short example checks execution. [McCready et al., Fig. 3](https://doi.org/10.1016/j.micromeso.2025.113788)

For water or a mixture, specify the framework cross parameters for each adsorbate and check the MBX interactions available for the guest combination. In a UiO-66 molecular dynamics study, MB-pol water was combined with framework LJ interactions and selected DFT-fitted Buckingham pairs at hydrogen-bonding sites. Low-loading binding geometries and the relative humidity of pore filling are useful water benchmarks. [Zhang, Paesani and Lessio](https://doi.org/10.1039/D3TC01313H)
