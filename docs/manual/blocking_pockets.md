# Blocking pockets
\page blocking_pockets_page Blocking Pockets

## Why pockets are blocked

Many frameworks have cavities that a molecule cannot reach. The sodalite cages
of LTA- and FAU-type zeolites are the standard example: methane fits inside
one, but not through its windows. In an experiment such a cage stays empty. In
a Monte Carlo simulation it does not, because a molecule is inserted at a
random position and does not travel there. The loading, the Henry coefficient
and the heat of adsorption then contain molecules that cannot be there.

A *blocking pocket* is a sphere in the framework that keeps molecules out. A
move that would put **the centre of any atom** of the molecule inside the
sphere is rejected. Every component has its own list of spheres, so a cavity
can be closed to one molecule and open to a smaller one.

The spheres are repeated in every unit cell. They act on all Monte Carlo
moves, on hybrid Monte Carlo, on Widom insertion, and on the
[NLDFT driver](\ref driver_nldft). Molecular dynamics does not use them: there
a molecule has to travel, and the framework itself keeps it out.

## Input

`"BlockingPockets"` is set per component, in the `"Components"` section of
`simulation.json` or in the molecule definition file. The spheres of both are
added together. It has three forms:

| Value | Meaning |
|-------|---------|
| `"auto"` | the spheres are computed from the framework |
| a list of `[s_x, s_y, s_z, radius]` | fractional positions in the unit cell and a radius in Ångström |
| any other string | the name of a `.block` file with the same four numbers per line |

A simulation tests the *centres* of the atoms. The radius to give is therefore
that of the cavity up to the surface of the framework atoms: with a smaller one
a small atom of a molecule, or a fractional molecule, fits around the sphere.

The output file lists the spheres that are used, under
`number of blocking-pockets`. See the
[list of input keys](\ref commands) for the details of the file format.

## Automatic pockets: "auto"

```json
"BlockingPockets" : "auto"
```

The framework is measured once, before the first molecule is placed:

1. The framework atoms get the size \f$\sigma\f$ of their own
   self-interaction in the force field. A site without a van der Waals
   interaction (a site that only carries a charge) is left out: the helium
   does not feel it. An atom that does interact but whose potential has no
   size (a Buckingham or Morse pair, for example) is refused with an error;
   list the pockets for such a framework. The probe is helium, with
   \f$\sigma = 2.64\f$ Å, or the size of the pseudo-atom `probe-He` if the
   force field defines one with a self-interaction.
2. The space where the centre of the probe fits is divided into *channels*,
   which run through the crystal, and *pockets*, which are closed on all
   sides.
3. Every pocket gets a sphere at its centre that blocks the *whole cavity*, up
   to the atoms around it. Its radius is the distance from the centre to the
   farthest position of the helium, plus the radius of the helium. It is made
   smaller if it would otherwise reach a channel, so a sphere never takes away
   space that belongs to a channel.

Three consequences are worth knowing.

- **The probe is helium, not the adsorbate.** `"auto"` finds the cavities
  that are closed to everything. A cavity that helium can enter and the
  adsorbate cannot is not blocked. Check this for large molecules, and add
  those spheres to a list or a `.block` file.
- **A site that is too small for helium is not a pocket.** The centre of the
  double six-ring in CHA is a borderline case. Helium needs 1.32 Å of room.
  In the idealized structure of the zeolite atlas there is 1.29 Å and no
  sphere is made; in the structure of silica chabazite (`CHA_SI`) there is
  1.35 Å and one is. For whole molecules none is needed because the energy
  keeps them out. A *fractional* molecule is smaller and can be there; see
  [below](#blocking-small-sites).
- **The framework atoms need a size.** Some force fields define only the
  framework-adsorbate pairs. The run then stops with a message; give the
  framework atoms a self-interaction or list the spheres.

## Fractional molecules {#blocking-fractional}

In the CFCMC moves and in thermodynamic integration a molecule is coupled
gradually, with \f$\lambda\f$ from 0 to 1. The rule for the pockets is:

| Coupling | Blocking |
|----------|----------|
| \f$\lambda = 0\f$ | none: the molecule may be anywhere in the box |
| \f$\lambda > 0\f$ | every sphere, with its full radius |

**No blocking at \f$\lambda = 0\f$.** The excess chemical potential is
measured from an ideal-gas molecule in the *whole* volume. The decoupled
molecule is that ideal-gas molecule. If it were kept out of the pockets as
well, the reference would be an ideal gas in a smaller volume, and the result
would be wrong by a constant. With \f$f\f$ the fraction of the volume outside
the pockets,

\f[
\mu^\text{ex} = \mu^\text{ex}_\text{pockets closed at }\lambda=0 - k_BT\ln f .
\f]

**The full radius above it.** The radius could also grow with
\f$\lambda\f$, which leaves \f$\lambda = 0\f$ free as well. It has two
disadvantages. A half-coupled molecule can settle in a pocket that is still
small and is then hard to move out, and the free energy of the growing sphere
is spread over the whole path.

A molecule that is inside a pocket at \f$\lambda = 0\f$ cannot be coupled
there. It has to move out first, which is easy because it feels nothing.

## The chemical potential from the λ histogram

The \f$\lambda\f$ histogram of the CFCMC moves needs no correction,

\f[
\mu^\text{ex} = -k_BT\ln\frac{P(\lambda = 1)}{P(\lambda = 0)} .
\f]

\f$P(0)\f$ counts the decoupled molecule in the whole volume and \f$P(1)\f$
the whole molecule outside the pockets. These are the two states the chemical
potential compares. What happens in between has no effect on the ratio, only
on how easily the walk gets from one end to the other. The same holds for the
loadings and isotherms.

## Thermodynamic integration: the missing term {#blocking-integration}

The integral

\f[
\int_0^1\left\langle\frac{\partial U}{\partial\lambda}\right\rangle_\lambda d\lambda
\f]

does not contain the free energy of the pockets. A blocking sphere is a hard
wall: it is absent at \f$\lambda = 0\f$ and complete at the smallest
\f$\lambda\f$ above it. The free energy *jumps* there. The integral adds up
slopes, and a jump has no slope that a simulation can sample: inside the
sphere there are no samples, and outside it the sphere contributes nothing to
\f$\partial U/\partial\lambda\f$.

The size of the jump is known. Closing the pockets to a molecule that has no
other interactions costs

\f[
\Delta F_\text{pockets} = -k_BT\ln f ,
\qquad
f = \frac{\text{samples at }\lambda = 0\text{ outside the pockets}}{\text{all samples at }\lambda = 0} ,
\f]

so that

\f[
\boxed{\;
\mu^\text{ex} = -k_BT\ln f
+ \int_0^1\left\langle\frac{\partial U}{\partial\lambda}\right\rangle_\lambda d\lambda
\;}
\f]

The first point of the integrand, at \f$\lambda = 0\f$, is averaged over the
samples outside the pockets only. The integral starts just above the jump,
where a molecule cannot be inside one.

### A molecule without interactions: the exact result {#blocking-exact}

For a molecule of one atom, \f$f\f$ is the fraction of the volume outside the
spheres,

\f[
f = 1 - \frac{V_\text{pocket}}{V} ,
\f]

with \f$V\f$ the volume of the unit cell and \f$V_\text{pocket}\f$ the volume
the spheres in it cover together, \f$\frac{4}{3}\pi\sum_i r_i^3\f$ if they do
not overlap. Take away all interactions of this molecule and the pockets are
the only thing left. Its chemical potential is then known exactly,

\f[
\boxed{\;
\mu^\text{ex} = -k_BT\ln\left(1 - \frac{V_\text{pocket}}{V}\right)
\;}
\f]

This case shows the problem in its purest form. \f$\partial U/\partial\lambda\f$
is zero at every \f$\lambda\f$, so the integral is zero, while the chemical
potential is not: the *whole* answer is in the missing term. The
\f$\lambda\f$ histogram gives the exact result directly, because the molecule
is outside the pockets in a fraction \f$1 - V_\text{pocket}/V\f$ of the volume at
\f$\lambda = 1\f$ and everywhere at \f$\lambda = 0\f$. The unit tests of
`RASPA3` compare both routes with this formula.

With interactions the integral is no longer zero, but for a molecule of one
atom the missing term is still this expression, at every temperature and
loading: the decoupled molecule feels nothing and is spread evenly over the
volume.

### Molecules with several atoms {#blocking-molecules}

The correction \f$-k_BT\ln f\f$ is exact for every molecule. Only the formula
\f$f = 1 - V_\text{pocket}/V\f$ is limited to one atom. A molecule is refused
when *any* of its atoms is inside a sphere, so \f$f\f$ is the fraction of
positions, orientations and, for a flexible molecule, conformations in which
*no* atom is inside one,

\f[
f = \left\langle \prod_{\text{atoms } a}\ \prod_{\text{spheres } i}
\Theta\left(\left|\mathbf{r}_a - \mathbf{c}_i\right| - r_i\right)
\right\rangle_{\lambda = 0} ,
\f]

with \f$\Theta\f$ equal to one outside the sphere and zero inside. `RASPA3`
measures this average: at \f$\lambda = 0\f$ the molecule moves and rotates
freely, and every sample is tested with all its atoms. No formula for the
shape of the molecule is needed.

A larger molecule is refused more often. For two atoms at a distance \f$L\f$
and one sphere of radius \f$r\f$ the result is still known: the refused
positions fill two spheres shifted by \f$L\f$,

\f[
1 - f = \frac{1}{V}\left[\frac{8}{3}\pi r^3
- \frac{\pi}{12}\left(4r + L\right)\left(2r - L\right)^2\right]
\qquad (L \le 2r) .
\f]

A sphere of 4 Å in ITQ-29 (cell length 11.87 Å) gives 0.17 \f$k_BT\f$ for one
atom and 0.23 \f$k_BT\f$ for two atoms at 1.54 Å.

The molecule needs translation *and* rotation moves (and conformational moves
if it is flexible), otherwise \f$f\f$ is an average over the orientations it
happened to start with.

### Where the correction is included

| Calculation | Correction |
|-------------|------------|
| CFCMC moves with `"ThermodynamicIntegration"` | in the reported chemical potential and fugacity, and in their errors |
| [Parallel thermodynamic integration](\ref driver_parallel_thermodynamic_integration) | in all three integrals and their errors |
| [Thermodynamic integration](\ref driver_thermodynamic_integration) at one \f$\lambda\f$ | reported by the run at \f$\lambda = 0\f$; **add it to your own integral** |
| \f$\lambda\f$ histogram, CBMC and Widom insertion | not needed |

The output gives \f$f\f$ and the free energy of the pockets separately when a
decoupled molecule was found inside one. For a pair or a group of molecules on
one \f$\lambda\f$, \f$f\f$ is the fraction in which all of them are outside
their pockets. In a parallel reaction the reactants are decoupled at
\f$\lambda = 1\f$, and their term enters with the opposite sign.

### Example

One sphere with a radius of 10 Å in the unit cell of FAU (cell length
24.26 Å) covers \f$V_\text{pocket}/V = 0.29\f$ of the volume. The correction
for a molecule of one atom is \f$-\ln(1 - 0.29) = 0.35\f$ \f$k_BT\f$, or
0.87 kJ/mol at 300 K. Without it the fugacity computed from the integral is
29 % too low, at every loading.

### The same problem with other hard limits

Any condition that is suddenly there for a coupled molecule causes the same
error: a hard core that does not shrink with \f$\lambda\f$, or an energy grid
that refuses positions inside the framework. The remedy is the same. Leave
\f$\lambda = 0\f$ free, and count there which fraction would be accepted.
`RASPA3` needs this for the pockets only: fractional molecules do not use the
energy grids, and their overlap test uses the scaled energy, which is zero at
\f$\lambda = 0\f$.

## Small sites that trap a fractional molecule {#blocking-small-sites}

A fractional molecule is effectively smaller than a whole one. It can fit into
sites where the whole molecule never comes. Argon in CHA at 87 K does this: at
\f$\lambda\f$ of about one half its energy in the double six-ring is less than
1 \f$k_BT\f$, while a whole argon atom costs about 38 \f$k_BT\f$ there. The
fractional atom settles in the ring, cannot grow there, and the walk in
\f$\lambda\f$ becomes slow.

The results stay correct, but they converge slowly. If a walk in
\f$\lambda\f$ keeps getting stuck at intermediate values, look at where the
fractional molecule is. A sphere on such a site removes the trap:

```json
"BlockingPockets" : [
  [0.0,          0.0,          0.0,          2.0],
  [0.6666666667, 0.3333333333, 0.3333333333, 2.0],
  [0.3333333333, 0.6666666667, 0.6666666667, 2.0]
]
```

This does not change the chemical potential as long as a whole molecule is
never inside the sphere, because \f$\lambda = 0\f$ is free and the correction
above accounts for the volume. Check that condition before using it: a sphere
over a real adsorption site removes that site.

## Things to check

- **The spheres in the output.** `number of blocking-pockets: 0` with
  `"auto"` means that helium reaches everything it fits in.
- **The two routes.** With `"ThermodynamicIntegration"` on, a CFCMC run
  reports the chemical potential from the histogram and from the integral.
  With pockets they agree only if the correction is included.
- **\f$f\f$ close to zero.** The error of \f$\ln f\f$ grows when few samples
  are outside the pockets. This happens only when the spheres cover almost
  the whole cell.
