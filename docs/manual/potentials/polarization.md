# Direct polarization
\page potential_polarization Direct polarization

In the classical force field, permanent charges and optional permanent
bond dipoles create an electric field at each polarizable guest site.
The site's electron cloud responds to that field, producing an induced
dipole. This **direct polarization** requires no self-consistent iteration.
The induced dipoles do not contribute to the field that polarizes other
sites.

## The model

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

## Choosing the field sources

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

## Energy and sampling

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
