# PHAST Xe/Kr adsorption in rigid HKUST-1

This example runs pure Xe, pure Kr or a binary mixture with the native CPU Monte Carlo engine. It runs in both RASPA3 and RASPA3–MBX builds. Leave `UseMBX` off. The classical pair and induced-dipole calculation is independent of the MBX monomer library.

## Run

Build the current branch using the [Linux or macOS build instructions](../../../README.md#building). From the repository root, run the following with Python 3.10 or newer. Each command creates a new, self-contained directory. Choose a fresh directory for a repeat.

```bash
export RASPA3_EXECUTABLE="$PWD/build-mbx-app/app/raspa3"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
example=examples/advanced/9_phast_xe_kr
python "$example/run.py" runs/mix --xe 0.2
python "$example/run.py" runs/xe  --xe 1
python "$example/run.py" runs/kr  --xe 0
```

The default [simulation.json](simulation.json) also runs directly from this example directory without Python. The inputs use one conventional 26.343 Å cell, 298.15 K, 100000 Pa, ideal reservoir fugacities, seed 24081, 100 initialization cycles and 500 production cycles. These short runs check the implementation. Estimate equilibration and sampling uncertainty separately before interpreting an isotherm or selectivity.

```bash
python "$example/run.py" runs/pairs --polarization off
python "$example/run.py" runs/direct --polarization direct
python "$example/run.py" runs/legacy --model legacy-lj
python "$example/run.py" runs/other --temperature 273 --pressure 50000 --xe 0.2 \
    --initialization 10000 --production 50000 --seed 42 --prepare-only
```

`--prepare-only` writes the input files without launching the simulation. For a nonideal reservoir set each component's `FugacityCoefficient` in the staged file. Pressure is in Pa. The script reports the component means of **absolute** loading in mol/kg and, for nonzero Kr uptake in a mixture, the ratio of means
$S=(\langle N_{Xe}\rangle/\langle N_{Kr}\rangle)(y_{Kr}/y_{Xe})$.
The raw block data are in `output/output*.json`. The input supplies no independently measured helium void fraction. Use absolute uptake for this comparison.

## Models and units

| Run option | Repulsion and dispersion | Induction |
|---|---|---|
| `--model phast` (default) | [PHAHST Xe/Kr and Cu-BTC](../../../data/forcefields/PHAST-XeKr/force_field.json) | Mutual induction by default |
| `--polarization off` | Same pair table | Disabled |
| `--polarization direct` | Same pair table | RASPA `ComputePolarization` from the permanent framework field with Ewald electrostatics |
| `--model legacy-lj` | [Older PHAST Xe/Kr LJ](../../../data/forcefields/PHAST-LJ-XeKr/force_field.json), UFF/DREIDING framework LJ, Lorentz–Berthelot mixing | Direct by default, optional off |

The legacy model uses the [MPMC PHAST entries](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/docssrc/models.rst#L289-L323), which the authors describe as unpublished. Its framework LJ parameters follow the [existing Cu-BTC example](../../basic/11_mc_adsorption_of_co2_in_cu_btc/force_field.json) and the framework charges are held fixed at the PHAHST values. This is a comparison assembled for this example. The legacy and modern runs change more than one energy term. The direct and mutual models also differ in their field summation.

The input type `PHAST` (aliases `PHAHST` and `PHAST-2.0`) selects the damped pair form. Input order is `[beta, rho, C6, C8, C10]` with beta in Å⁻¹, rho in Å and each dispersion coefficient in Hartree bohrⁿ. Pseudo-atom polarizabilities are volumes in Å³. A Xe entry looks like this.

```json
{"name": "Xe", "type": "PHAST", "parameters": [3.24691, 4.47518, 288.4, 11390, 551047]}
```

The radial form is

$$
U_{ij}/k_B = A e^{-\beta r} - \sum_{n=6,8,10} f_n(\beta r) C_n/r^n,
\qquad A=(596.725194095/\beta)e^{\beta\rho}.
$$

Here $f_n(x)=1-e^{-x}\sum_{k=0}^n x^k/k!$. The engine converts dispersion coefficients to K Åⁿ with the [MPMC conversion factors](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/src/energy/pairs.c#L142-L156). It takes the harmonic mean of beta, the arithmetic mean of rho and the geometric mean of each explicit dispersion coefficient. These rules apply only between two PHAST sites. `BinaryInteractions` can override a pair. Supply explicit cross interactions between PHAST and a different potential type. The example uses a 12 Å truncation without shifts, tail corrections, C10 extrapolation, quantum corrections or many-body dispersion (PHAST-MBD).

## Mutual induction

Set `PHASTMutualPolarization` to true under `Systems[]`. The option is mutually exclusive with `ComputePolarization`. The implementation is for a single rigid framework with positive site polarizabilities and neutral, monatomic, polarizable guests. It supports `EnergyEvaluation` and conventional `MonteCarlo` with `TranslationProbability` and `SwapConventionalProbability`. The latter enables insertion and deletion. `SwapProbability` requests CBMC and is rejected. Force-based RDF, flexible hosts, MD and GPU/MBX acceleration are outside this implementation.

The permanent field comes from the frozen charges at the guest sites, evaluated with a shifted Wolf field (0.13 Å⁻¹, `CutOffCoulomb` = 12 Å). Framework charges do not induce dipoles on their own framework. Every polarizable site responds to the other induced dipoles via the minimum-image exponential Thole tensor (2.1304 Å⁻¹). At an orthorhombic half-box tie the tensor and its strain derivative are averaged over equally distant images. See the [MPMC field](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/src/polarization/thole_field.c#L71-L120) and [dipole matrix](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/src/polarization/thole_matrix.c#L53-L177).

For $A\mu=E$, factor the rigid host block $A_{HH}=LL^T$ once and cache the guest columns $W=L^{-1} A_{HG}$. Each trial solves $(A_{GG}-W^T W)\mu_G=E_G$ and contributes $-\mu_G^T E_G/2$ in consistent electrostatic units. This is an exact reduction of the specified linear model. Non-positive-definite trial states are rejected. A non-positive-definite host or accepted state raises an error. Dense host storage scales quadratically and the initial factorization cubically in the host atom count. Use one BLAS thread for the small guest solves. The native pressure calculation includes the strain derivative at stationary dipoles.

## Data and validation

- Xe and Kr come from the [MPMC noble gas table](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/docssrc/models.rst#L324-L357). The PHAST pair parameters reproduce the PHAHST curves in [Hogan and Space](https://doi.org/10.1021/acs.jctc.0c00837). The expected well depths in K are 201.56 (Kr–Kr), 233.12 (Xe–Kr) and 280.58 (Xe–Xe).
- The [Cu-BTC CIF](../../basic/11_mc_adsorption_of_co2_in_cu_btc/Cu-BTC.cif) supplies coordinates only. `UseChargesFrom` is `PseudoAtoms`. The six host types, charges and polarizabilities come from the 624 framework sites of the [MPMC HKUST-1 input](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/tutorials_and_examples/tutorials/03_phahst_h2_hkust-1/HKUST-1.pqr) with CU mapped to Cu1. Only the host and [polarization convention](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/tutorials_and_examples/tutorials/03_phahst_h2_hkust-1/mpmc.inp) are taken from that H₂ tutorial. Other structures need their own site assignments and parameters.
- Critical constants and acentric factors follow CoolProp's [Xe](https://github.com/CoolProp/CoolProp/blob/e965eb08983991dc7c35515c43b9b594508bffec/dev/fluids/Xenon.json) and [Kr](https://github.com/CoolProp/CoolProp/blob/e965eb08983991dc7c35515c43b9b594508bffec/dev/fluids/Krypton.json) definitions.
- [Ritter et al.](https://doi.org/10.1021/acs.jctc.4c00226) studied Xe/Kr adsorption in HKUST-1. These inputs have their own cutoff, polarization, fugacity and sampling choices. Agreement with the published isotherms or breakthrough measurements remains to be tested.

The [native tests](../../../tests/raspakit-tests/phast.cpp) cover pair curves, derivatives, near overlaps, binary restart and small-system induction including trial differences. For an independent check of a generated mutual run, install NumPy and Gemmi in a verification environment and run the following.

```bash
python examples/advanced/9_phast_xe_kr/check_snapshot.py runs/mix
```

The checker reads the final coordinates, expands the CIF, and solves the full dipole matrix including all 624 host atoms. It checks the two van der Waals energy components and polarization against the program's final recomputation, then checks the total energy drift. It requires a nonempty final snapshot.
