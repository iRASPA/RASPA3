# PHAST Xe/Kr adsorption in rigid HKUST-1

This example runs pure Xe, pure Kr or a binary mixture with the native Monte Carlo engine on CPU or with [CUDA acceleration](#phast-mbd-and-cuda). It runs in both RASPA3 and RASPA3–MBX builds. Leave `UseMBX` off. The PHAST implementation is independent of the MBX monomer library.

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
| `--model phast-mbd` | Same repulsion and C8/C10, coupled dipoles replace the damped C6 sum | Mutual by default, optional off |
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

Here $f_n(x)=1-e^{-x}\sum_{k=0}^n x^k/k!$. The engine converts dispersion coefficients to K Åⁿ with the [MPMC conversion factors](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/src/energy/pairs.c#L142-L156). It takes the harmonic mean of beta, the arithmetic mean of rho and the geometric mean of each explicit dispersion coefficient. These rules apply only between two PHAST sites. `BinaryInteractions` can override a pair. Supply explicit cross interactions between PHAST and a different potential type. The default input uses a 12 Å truncation without shifts, tail corrections, C10 extrapolation, quantum corrections or many-body dispersion (PHAST-MBD).

## PHAST-MBD and CUDA

Use the Linux build environment described at the repository root. For GPU execution add a CUDA toolkit with cuBLAS and cuSOLVER. The default CPU build has no CUDA toolkit dependency for this feature. To use a nonstandard toolkit directory, add `-DCUDAToolkit_ROOT=/path/to/cuda` at configuration time.

```bash
cmake --preset raspa-mbx -DBUILD_PHAST_CUDA=ON
cmake --build build-mbx-app --target raspa3 --parallel 8
export RASPA3_EXECUTABLE="$PWD/build-mbx-app/app/raspa3"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
example=examples/advanced/9_phast_xe_kr
python "$example/run.py" runs/mbd-cpu --model phast-mbd
python "$example/run.py" runs/mbd-gpu --model phast-mbd --gpu
python "$example/run.py" runs/mbd-off --model phast-mbd --polarization off --gpu
python "$example/run.py" runs/induction-gpu --gpu
python "$example/check_snapshot.py" runs/mbd-gpu
python "$example/compare_backends.py" runs/compare --repeats 3
```

The example runner defaults to the original pair model with mutual induction on CPU. Each option below belongs in a system object in `simulation.json`. Use the same PHAST pair table for both models.

| Input | Default | Effect |
|---|---|---|
| `PHASTMBD` | false | Replace the damped pair C6 term with collective dispersion from all framework and guest oscillators. |
| `PHASTMBDDamping` | 3.042 Å⁻¹ | Exponential tensor damping for dispersion. Requires MBD. Set with `--mbd-damping`. |
| `PHASTGPU` | false | Require CUDA for the active PHAST linear algebra. Startup fails on a CPU-only build or an inaccessible GPU. |
| `PHASTMutualPolarization` | true in this example | Include the separate static induction energy with its original 2.1304 Å⁻¹ damping. |

Set `CUDA_VISIBLE_DEVICES` before launching the executable to select a device. The PHAST backend works independently of the MBX GPU PME extension. With CUDA enabled, cuSOLVER diagonalizes the coupled oscillator matrix. cuBLAS constructs the inverse square root for strain and applies the cached host transforms to moved atoms for both dispersion and induction. The CPU runs the MC decisions, pair sums, tensor assembly and small guest Cholesky solves. Device and host storage grow quadratically with system size. The cached screening blocks require additional storage proportional to the number of guest pairs times the quadrature order.

### Definition and reference state

The [PHAST-MBD paper](https://doi.org/10.1021/acs.jctc.5c00448) and [Mostrom dissertation, Eqs. 1.12–1.15 and Table 3.2](https://repository.lib.ncsu.edu/server/api/core/bitstreams/3ade2f17-e616-47cc-9ede-61f43b66e5e8/content) motivate the coupled dipole method (CDM). Following the [MPMC dispersion expansion](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/src/energy/disp_expansion.c#L126-L179), retain repulsion and the damped C8 and C10 pair terms. The reported **PHAST-MBD correction** is the difference between CDM and the damped pair C6 energy already in the ordinary van der Waals sums. It can be positive or negative. It includes a change to the dimer potential.

$$
\Delta U_\mathrm{MBD} =
\frac{\hbar}{2}\left[\operatorname{Tr}\sqrt{C_{H+G}}
-\operatorname{Tr}\sqrt{C_H} -3\sum_{g\in G}\omega_g\right]
+\sum_{\substack{i<j\\\text{at least one guest}\\r_{ij}<r_c}}
 f_6(\beta_{ij}r_{ij}) C_{6,ij}/r_{ij}^6 .
$$

Here $H$ is the complete rigid host and $G$ contains monatomic guests. The diagonal block is $\omega_i^2 I_3$. The off-diagonal block is $\omega_i\omega_j\sqrt{\alpha_i\alpha_j}\, A_{ij}$, using the [exponential MPMC tensor](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/src/polarization/thole_matrix.c#L110-L173) with the half-cell convention below. All minimum-image pairs enter CDM. The subtraction uses the same cutoff as the original pair calculation. The model uses the [MPMC zero-point prescription](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/src/energy/vdw.c#L576-L630). With $\alpha$ in Å³ and $C_6$ in Hartree bohr⁶, the single-pole London relation gives $\omega_i = 4(0.021958709) C_{6,ii}/(3\alpha_i^2)$ in atomic units. Frequencies use the self coefficients. Cross overrides of C6 cancel in the replacement. The MPMC oscillator energy conversion is $3.81911146\times10^{-12}\times4.13412763705\times10^{16}$ K per atomic frequency including the half factor. Its historical constants differ slightly from the pair conversion.

**Transferability.** The 3.042 value is the reported average over Ne, Ar, Kr and Xe. The individual Kr and Xe fits are 2.554 and 2.342 Å⁻¹. These are gas parameters. Using one damping value throughout the MOF and deriving host frequencies from the same London relation are modeling choices for this example. No HKUST-1 mixture fit or validation against adsorption data is implied. The paper tests noble gas fluids. This implementation omits additional ATM terms, dispersion tails and reciprocal-space oscillator coupling.

### Numerical checks

For a rigid host, diagonalize the empty host once. For a trial, evaluate the change in the trace of the square root using a 48-node Gauss–Legendre integral of the log determinant ratio on the imaginary frequency axis. The map is $u=0.7(1+x)/(1-x)$ in atomic units. Eliminate the host with a Schur complement at each frequency and reuse unchanged guest projections. Test positivity at zero frequency. Use direct diagonalization for soft modes, host-free systems and full energy checks. The analytic strain uses $d\operatorname{Tr}\sqrt C=\frac12\operatorname{Tr}(C^{-1/2}dC)$, including the empty-host derivative and removed pair term. An unstable trial is rejected. An unstable reference or committed state raises an error.

Only fixed-cell conventional MC and single-configuration energy evaluation with neutral monatomic guests are supported. Specify positive PHAST C6 values and polarizabilities, unshifted truncation, no tails and either mutual or disabled induction. A host-free `Box` uses disabled induction. Simultaneous direct induction, flexible frameworks, MD, CBMC and fractional moves are unsupported.

The [comparison script](compare_backends.py) alternates CPU and GPU order using one CUDA-enabled executable, one BLAS thread and identical seeds. It checks final coordinates, move statistics, mean loadings, pressure tensors, recomputed energies and drift, then writes `comparison.json` with end-to-end times including startup. The defaults use 10 initialization and 60 production cycles for timing. Repeated seeds test reproducibility and timing only. The [snapshot checker](check_snapshot.py) uses the full NumPy spectrum of the loaded and empty cells. See [validation notes](VALIDATION.md) for the tested configuration and tolerances.

## Mutual induction

Set `PHASTMutualPolarization` to true under `Systems[]`. The option is mutually exclusive with `ComputePolarization`. The implementation is for a single rigid framework with positive site polarizabilities and neutral, monatomic, polarizable guests. It supports `EnergyEvaluation` and conventional `MonteCarlo` with `TranslationProbability` and `SwapConventionalProbability`. The latter enables insertion and deletion. `SwapProbability` requests CBMC and is rejected. Force-based RDF, flexible hosts and MD are outside this implementation.

The permanent field comes from the frozen charges at the guest sites, evaluated with a shifted Wolf field (0.13 Å⁻¹, `CutOffCoulomb` = 12 Å). Framework charges do not induce dipoles on their own framework. Every polarizable site responds to the other induced dipoles via the minimum-image exponential Thole tensor (2.1304 Å⁻¹). At an orthorhombic half-box tie the tensor and its strain derivative are averaged over equally distant images. See the [MPMC field](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/src/polarization/thole_field.c#L71-L120) and [dipole matrix](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/src/polarization/thole_matrix.c#L53-L177).

For $A\mu=E$, factor the rigid host block $A_{HH}=LL^T$ once and cache the guest columns $W=L^{-1} A_{HG}$. Each trial solves $(A_{GG}-W^T W)\mu_G=E_G$ and contributes $-\mu_G^T E_G/2$ in consistent electrostatic units. This is an exact reduction of the specified linear model. Non-positive-definite trial states are rejected. A non-positive-definite host or accepted state raises an error. Dense host storage scales quadratically and the initial factorization cubically in the host atom count. Use one BLAS thread for the small guest solves. The native pressure calculation includes the strain derivative at stationary dipoles.

## Data and validation

- Xe and Kr come from the [MPMC noble gas table](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/docssrc/models.rst#L324-L357). The PHAST pair parameters reproduce the PHAHST curves in [Hogan and Space](https://doi.org/10.1021/acs.jctc.0c00837). The expected well depths in K are 201.56 (Kr–Kr), 233.12 (Xe–Kr) and 280.58 (Xe–Xe).
- The [Cu-BTC CIF](../../basic/11_mc_adsorption_of_co2_in_cu_btc/Cu-BTC.cif) supplies coordinates only. `UseChargesFrom` is `PseudoAtoms`. The six host types, charges and polarizabilities come from the 624 framework sites of the [MPMC HKUST-1 input](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/tutorials_and_examples/tutorials/03_phahst_h2_hkust-1/HKUST-1.pqr) with CU mapped to Cu1. Only the host and [polarization convention](https://github.com/space-group-research/mpmc/blob/bab2c062cc3f32fd0640a7238252bf980d7d0257/tutorials_and_examples/tutorials/03_phahst_h2_hkust-1/mpmc.inp) are taken from that H₂ tutorial. Other structures need their own site assignments and parameters.
- Critical constants and acentric factors follow CoolProp's [Xe](https://github.com/CoolProp/CoolProp/blob/e965eb08983991dc7c35515c43b9b594508bffec/dev/fluids/Xenon.json) and [Kr](https://github.com/CoolProp/CoolProp/blob/e965eb08983991dc7c35515c43b9b594508bffec/dev/fluids/Krypton.json) definitions.
- [Ritter et al.](https://doi.org/10.1021/acs.jctc.4c00226) studied Xe/Kr adsorption in HKUST-1. These inputs have their own cutoff, polarization, fugacity and sampling choices. Agreement with the published isotherms or breakthrough measurements remains to be tested.

The [native tests](../../../tests/raspakit-tests/phast.cpp) cover pair curves, derivatives, near overlaps, binary restart and small-system induction, dispersion, strain and trial differences. For an independent check of a generated mutual or MBD run, install NumPy and Gemmi in a verification environment and run the following.

```bash
python examples/advanced/9_phast_xe_kr/check_snapshot.py runs/mix
```

The checker reads the final coordinates, expands the CIF, and solves the full dipole matrices including all 624 host atoms. It checks the two van der Waals energy components and polarization against the program's final recomputation, then checks the total energy drift. It requires a nonempty final snapshot.
