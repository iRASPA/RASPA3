# Classical polarization
\page potential_polarization Classical polarization

In the classical force field, permanent charges and optional permanent
bond dipoles create an electric field at each polarizable guest site.
The site's electron cloud responds to that field, producing an induced
dipole. Choose one response model with `PolarizationModel`. The default
**direct polarization** uses the permanent field alone. **Mutual
polarization** also includes the field of the induced guest dipoles.
Framework atoms remain permanent sources in both models.

## Direct polarization

A guest site \f$i\f$ with isotropic polarizability \f$\alpha_i\f$ responds
to the sum of the enabled permanent fields,

\f[
\mathbf E_i^{\mathrm{perm}} =
\mathbf E_{i,\mathrm{framework}} + \mathbf E_{i,\mathrm{guests}},
\qquad
\boldsymbol\mu_i^{\mathrm{ind}} = \alpha_i \mathbf E_i^{\mathrm{perm}} .
\f]

The field determines the induced dipole. The polarization energy includes
the work required to create that dipole,

\f[
U_\mathrm{pol}
= -\frac{1}{2}\sum_i \boldsymbol\mu_i^{\mathrm{ind}}\cdot\mathbf E_i^{\mathrm{perm}}
= -\frac{1}{2}\sum_i \alpha_i \left|\mathbf E_i^{\mathrm{perm}}\right|^2 .
\f]

A neutral site can have a nonzero polarizability. A system with atomic
charges and no permanent bond dipoles can therefore have a nonzero
polarization energy.

## Choosing the direct polarization field sources

Set `"ComputePolarization": true` in the relevant entry of `Systems` in
`simulation.json`. Set `polarizability` for the responding pseudo-atoms in
the force field. With Ewald electrostatics the framework contributes its
real and reciprocal fields. Two system options control the guest field.

| Guest field | `OmitInterPolarization` | `UseEwaldGuestPolarization` |
|---|---|---|
| None (default) | `true` | `false` |
| Real space | `false` | `false` |
| Real and reciprocal space | `false` | `true` |

In a bulk box the default leaves no source field. For a bulk liquid with
the full Ewald guest field, use these system settings.

```json
{
  "ChargeMethod": "Ewald",
  "ComputePolarization": true,
  "UseEwaldGuestPolarization": true
}
```

Enabling `UseEwaldGuestPolarization` sets `OmitInterPolarization` to
`false` when omitted. The full guest field excludes sources on the
target molecule in the home cell and retains their periodic images.
**Full Ewald** describes how the permanent field is calculated. The
polarization response is still direct.

## Direct polarization energy and sampling

Squaring the sum of fields produces cross terms between sources.
When a Monte Carlo move changes a source, its acceptance energy must
include the change in polarization at every affected guest site.
See [Monte Carlo moves](\ref mc_moves) for the individual move rules.

The energy averages report the total in `polarizationEnergy`.
The JSON table `properties.averageEnergies.directPolarizationByTarget`
breaks that total down by target component and permanent source. The
share from source \f$B\f$ for target \f$A\f$ is

\f[
U_{A\leftarrow B} =
-\frac{1}{2}\sum_{i\in A}\boldsymbol\mu_i^{\mathrm{ind}}\cdot\mathbf E_{B,i}.
\f]

The moment in each share comes from the full enabled field. A source
can oppose that field and give a positive share. Summing the shares
recovers the target energy. The system energy includes their total once.

## Mutual polarization

The [Mg-MOF-74 example](../../../examples/advanced/10_mc_polarization_co2_in_mg_mof74/README.md)
compares mutual polarization, direct polarization, and a non-polarizable
model for grand-canonical CO₂ adsorption at 313 K. It compares excess
uptake with experiment and checks the Mg–O interaction against a DFT
energy curve.

These system settings select the self-consistent model for CPU
`MonteCarlo`, `MolecularDynamics`, `EnergyEvaluation` and resident GPU
`MolecularDynamicsSpatialDecomposition`.

```json
{
  "ComputePolarization": true,
  "ChargeMethod": "Ewald",
  "PolarizationModel": "Mutual",
  "PolarizationDamping": "Thole",
  "PolarizationSolver": "PCG",
  "PolarizationTolerance": 1e-8,
  "PolarizationMaximumIterations": 100
}
```

Set `polarizability` in cubic angstroms on each responding guest pseudo-atom
and supply a positive, dimensionless `TholeDamping` at the top level of
`force_field.json`. Use a value fitted with your force field. The model
automatically enables the full guest Ewald field. It omits primary-cell
interactions within a molecule for both the permanent field and the
induced response, while retaining periodic images. A neutral guest site
can respond. Sites with zero polarizability do not enter the solve.

The periodic Ewald sum uses conducting (tin-foil) boundary conditions.
It omits the \f$k=0\f$ surface dipole term. Take this convention into
account for dielectric observables. A slab or a vacuum boundary requires
a separate treatment.

The primary exclusion covers **every pair on the same guest molecule**,
including distant monomers brought together by folding. It does not depend
on the number of intervening bonds. Keep each unwrapped guest far enough
from its own periodic images that none of its polarizable sites sees a
charge, bond centre or polarizable site of an image within the Coulomb
cutoff. The real-space kernels skip same-molecule pairs. In this geometry
they would omit the short-range image contribution, making the result
depend on the Ewald splitting parameter. Mutual polarization stops when
it detects such a contact. Increase the cell size for extended chains.
In an orthorhombic box a sufficient condition along each axis is that the
molecular span plus the cutoff is smaller than the box length.

Let \f$T\f$ map induced moments to their electric field and let
\f$A=\alpha^{-1}-T\f$. The solver uses preconditioned conjugate gradients
with the direct response as preconditioner to solve
\f$A\mu=E_\mathrm{perm}\f$. The initial moments are zero. The Ewald sum
includes the dipole self correction and the intramolecular exclusions.
Choose the damping model with `PolarizationDamping` in the system input.

- `"Thole"` (default) screens induced–induced interactions only.
- `"TholeFull"` also screens the permanent field from guest and framework
  charges and permanent bond dipoles. Permanent–permanent interactions
  retain the force field's original electrostatics.
- `"None"` disables screening. Use it only for a model that remains stable
  at the relevant separations.

For both Thole options, \f$t=a r^3/\sqrt{v_i v_j}\f$, where \f$a\f$ is
`TholeDamping` and \f$v_i,v_j\f$ are the site polarizability volumes in
the same units as \f$r^3\f$. A permanent bond dipole uses the arithmetic
mean of its endpoint volumes. When one volume is zero, use the other
volume in the denominator. Two zero volumes give no screening. Fractional
coupling scales the source strength and leaves these volumes unchanged.

The free-space charge field carries the factor \f$1-e^{-t}\f$. The
isotropic and longitudinal terms of the free-space dipole tensor carry
\f$1-e^{-t}\f$ and \f$1-(1+t)e^{-t}\f$, respectively. The short-range
correction applies inside the Coulomb cutoff. Choose a cutoff at which
it is negligible. The reciprocal sum and primary exclusions are unchanged.

**Parameter compatibility.** Validate the source volumes and exclusions
before transferring Tinker or AMOEBA parameters. The value 0.39 used in
the tests is a numerical example. With induced-only damping, a permanent
point charge without a repulsive core can still cause polarization collapse
through the attractive \f$r^{-4}\f$ charge–induced-dipole energy.

Automatic `EwaldPrecision` accounts for the higher derivatives in dipole
forces (see [Ewald settings](../commands.md)). Check convergence by
tightening `EwaldPrecision` and varying the real-space cutoff until energies,
forces and pressure are stable. PPPM uses the selected splitting parameter
and has independent `PPPMMeshSpacing` and `PPPMInterpolationOrder` settings.
Check mesh convergence separately and monitor energy drift in NVE runs.
A smaller `PolarizationTolerance` alone cannot correct Ewald truncation errors.

At convergence the reported `polarizationEnergy` is
\f$-\frac12\mu^T E_\mathrm{perm}\f$. Forces and molecular pressure
differentiate the stationary functional
\f$\frac12\mu^T A\mu-\mu^T E_\mathrm{perm}\f$ at fixed Cartesian
moments. This includes the derivative of the damped induced-pair tensor
and the reaction forces on permanent sources. The direct and mutual
energies are alternatives. The per-source direct breakdown above applies
only to direct polarization.

The stopping test is \f$\sqrt{r^T\alpha r/(E_\mathrm{perm}^T\alpha E_\mathrm{perm})}\f$
for residual \f$r=E_\mathrm{perm}-A\mu\f$. A zero field gives zero moments
immediately. A nonfinite residual, nonpositive search curvature or
exhausted iteration budget stops the run. Check close contacts, damping
and force-field parameters before increasing the iteration limit.
The `mutualPolarization` JSON object reports the iteration count and
residual for energy evaluation. MD samples the last solve of each
production step and reports the mean and maximum iteration counts and
final residual for the current run segment.

For MD, use fixed composition and set `NumberOfPreInitializationCycles`
and `NumberOfInitializationCycles` to zero. Set `NumberOfEquilibrationCycles`
for MD equilibration. Mutual polarization currently excludes fractional
molecules, minimization, Hessians and phonons.

### Monte Carlo

With `SimulationType` set to `MonteCarlo`, local moves automatically use
delayed acceptance. The first test uses direct polarization. RASPA updates
the permanent field at stationary sites from the changed real-space sources
and Ewald structure factors, then evaluates the fields at the proposed sites.
Only proposals passing this test need a mutual solve. The second test uses
the trial solution and the accepted state's stored mutual energy.

Let \f$R_d\f$ be the ordinary acceptance ratio for the direct model,
including proposal probabilities, reservoir factors and Rosenbluth weights
where applicable. With \f$\Delta U_m\f$ and \f$\Delta U_d\f$ the changes in
mutual and direct polarization energy, the acceptance probability is
\f[
  \min(1,R_d)\,\min\!\left(1,\exp[-\beta(\Delta U_m-\Delta U_d)]\right).
\f]
Each test uses an independent draw. The correction contains only the
polarization difference, so proposal weights enter once. RASPA commits
coordinates, fields, structure factors and the mutual energy together
after both tests pass. Each trial solve starts from zero moments.

Supported local moves include translations, rotations, conventional and
CBMC swaps, full and partial CBMC reinsertion, bead moves, pivots,
crankshafts, concerted rotation, reptation and double bridging or rebridging.
Widom insertions use the full mutual energy for the insertion weight.
Isotropic and anisotropic volume moves recompute the full trial energy.
SmartMC, Gibbs transfers, fractional moves, reactions, replica exchange
and transition-matrix sampling are unsupported.

For the current production segment, `output.mutualPolarization` reports
`screened` local trials, `solves` that reached the second test and
`accepted` moves. The difference `screened - solves` counts avoided solves.
These counters exclude early overlap rejections, Widom sampling and volume
changes. `averageIterations`, `maximumIterations` and
`maximumRelativeResidual` describe the second-stage solves.

### Resident GPU dynamics

Add these options at the top level of `simulation.json`. Set `PairDevice`
to `Metal`, `OpenCL` or `CUDA`. The polarization settings above go inside
each entry of `Systems`.

```json
{
  "SimulationType": "MolecularDynamicsSpatialDecomposition",
  "PairDevice": "Metal",
  "Resident": true,
  "PPPMInterpolationOrder": 6,
  "NumberOfInitializationCycles": 0
}
```

The spatial engine requires resident integration, device bonded terms,
a device mesh and interpolation order 4 or higher. Each iteration applies
the induced-dipole tensor using the same real-space neighbour rows and
mesh as the permanent electrostatics. Positions, permanent fields,
induced moments and PCG vectors stay on the GPU. The host checks a
32-byte convergence record after each batch. The solver freezes the
solution at the first converged iteration. The last mesh pass evaluates
reaction forces and the induced contribution to the virial.

GPU PCG uses single precision and reports the recursive residual.
Start with `"PolarizationTolerance": 1e-6` in the system settings.
The general default of `1e-8` is retained. The device status warns for
values below `1e-6`. A tighter target may stall the solve or give a
small recursive residual even when the residual recomputed from the
moments is larger. The reported value does not bound the force error.
`PolarizationTolerance` controls the iterative solve. Mesh spacing,
interpolation order and floating-point precision also affect the force
error. Check energy, gradients and pressure against CPU Ewald on a
representative small box before a production run.

## Limits

- Molecular dynamics and the force-based radial distribution function
  require full Ewald electrostatics for direct polarization forces.
  Spatially decomposed dynamics requires at least fourth-order mesh
  interpolation for reciprocal guest polarization or a polarizing framework.
- Stress-fluctuation elastic constants and bonds between molecules
  (cross-links or polymerization) do not support direct polarization.
- Use parameters fitted for explicit polarization. Dispersion parameters
  fitted to absorb polarization effects can double-count those effects.

## References

- J. Applequist, J.R. Carl and K.-K. Fung, *Atom dipole interaction model for
  molecular polarizability*, J. Am. Chem. Soc. **94**, 2952 (1972).
- B.T. Thole, *Molecular polarizabilities calculated with a modified dipole
  interaction*, Chem. Phys. **59**, 341 (1981).
- T.M. Becker, D. Dubbeldam, L.-C. Lin and T.J.H. Vlugt, *Investigating
  polarization effects of CO2 adsorption in MgMOF-74*,
  J. Comput. Sci. **15**, 86 (2016).
- T.M. Becker, J. Heinen, D. Dubbeldam, L.-C. Lin and T.J.H. Vlugt,
  *Polarizable Force Fields for CO2 and CH4 Adsorption in M-MOF-74*,
  J. Phys. Chem. C **121**, 4659 (2017).
