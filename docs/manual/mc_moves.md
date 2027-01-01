# Monte Carlo moves
\page mc_moves Monte Carlo moves

This page describes all Monte Carlo moves implemented in `RASPA3` (see
`src/raspakit/mc_moves/move_types.ixx`). For every move it lists what the move
does, the detailed algorithmic steps, the acceptance rule, the type of system
and ensemble for which the move is useful, and a reference to the original
paper. The input keyword that activates the move is given in each section; see
the [Commands](\ref commands) page for the full input documentation.

## Table of Contents

<!-- TOC -->
* [Move selection](#move-selection)
* [TMMC compatibility](#tmmc-compatibility)
* [Notation](#notation)
* [Illustrations](#illustrations)
* [Single-molecule moves](#single-molecule-moves)
  * [Translation](#translation)
  * [Random translation](#random-translation)
  * [Rotation](#rotation)
  * [Random rotation](#random-rotation)
  * [Translation smart MC](#translation-smart-mc)
  * [Rotation smart MC](#rotation-smart-mc)
  * [Translation-rotation smart MC](#translation-rotation-smart-mc)
* [Configurational-bias moves](#configurational-bias-moves)
  * [Reinsertion (CBMC)](#reinsertion-cbmc)
  * [Fractional reinsertion (CBMC)](#fractional-reinsertion-cbmc)
  * [Fractional identity exchange](#fractional-identity-exchange)
  * [Reinsertion multi-trial (CBMC)](#reinsertion-multi-trial-cbmc)
  * [Partial reinsertion (CBMC)](#partial-reinsertion-cbmc)
  * [Identity change (CBMC)](#identity-change-cbmc)
* [Insertion and deletion moves](#insertion-and-deletion-moves)
  * [Swap (conventional)](#swap-conventional)
  * [Swap (CBMC)](#swap-cbmc)
  * [Swap multi-trial (CBMC)](#swap-multi-trial-cbmc)
  * [Swap (CFCMC)](#swap-cfcmc)
  * [Swap (CB/CFCMC)](#swap-cbcfcmc)
  * [Pair swap (conventional)](#pair-swap-conventional)
  * [Pair swap (CBMC)](#pair-swap-cbmc)
  * [Pair swap (CFCMC)](#pair-swap-cfcmc)
  * [Pair swap (CB/CFCMC)](#pair-swap-cbcfcmc)
  * [Group swap (conventional)](#group-swap-conventional)
  * [Group swap (CBMC)](#group-swap-cbmc)
  * [Group swap (CFCMC)](#group-swap-cfcmc)
  * [Group swap (CB/CFCMC)](#group-swap-cbcfcmc)
* [System moves](#system-moves)
  * [Volume change](#volume-change)
  * [Anisotropic volume change](#anisotropic-volume-change)
  * [Hybrid MC](#hybrid-mc)
  * [Translation smart MC of all molecules](#translation-smart-mc-all)
  * [Rotation smart MC of all molecules](#rotation-smart-mc-all)
* [Gibbs ensemble moves](#gibbs-ensemble-moves)
  * [Gibbs volume change](#gibbs-volume-change)
  * [Gibbs swap (CBMC)](#gibbs-swap-cbmc)
  * [Gibbs swap multi-trial (CBMC)](#gibbs-swap-multi-trial-cbmc)
  * [Gibbs swap (CFCMC, serial)](#gibbs-swap-cfcmc)
  * [Gibbs swap (CB/CFCMC, serial)](#gibbs-swap-cbcfcmc)
  * [Gibbs conventional CFCMC (parallel)](#gibbs-conventional-cfcmc)
  * [Gibbs conventional CB/CFCMC (parallel)](#gibbs-conventional-cbcfcmc)
  * [Gibbs identity change (CBMC)](#gibbs-identity-change-cbmc)
* [Chemical-potential measurement moves](#chemical-potential-measurement-moves)
  * [Widom insertion](#widom-insertion)
  * [Widom CFCMC](#widom-cfcmc)
  * [Widom CB/CFCMC](#widom-cbcfcmc)
* [Parallel tempering](#parallel-tempering)
* [Reaction ensemble moves](#reaction-ensemble-moves)
  * [Reaction (CBMC)](#reaction-cbmc)
  * [Reaction conventional CFCMC (parallel)](#reaction-conventional-cfcmc)
  * [Reaction conventional CB/CFCMC (parallel)](#reaction-conventional-cbcfcmc)
  * [Reaction CFCMC (serial)](#reaction-cfcmc)
  * [Reaction CB/CFCMC (serial)](#reaction-cbcfcmc)
<!-- TOC -->

----------------------------------------------------------------------------------

## Move selection <a name="move-selection"></a>

A Monte Carlo cycle has
\f$\max(N_\mathrm{slots},20)N_\mathrm{components}\f$ steps, where
\f$N_\mathrm{slots}\f$ is the sum of `numberOfMolecules()` over all boxes and
therefore includes reserved fractional molecule slots. At every step `RASPA3`
chooses one neighboring index pair \f$(i,i+1)\f$ with
\f$i\in[0,N_\mathrm{systems}-2]\f$, randomizes its order with probability
one half, uses the first as the selected system and the second as the partner,
then:

- selects a component uniformly from the selected system,
- sample a move type from the (normalized) move-probability table of that
  component; the probabilities are set in the input file with the keywords
  listed below,
- if the move acts on a single molecule: select a random molecule of that
  component in the chosen box,
- perform the move and accept or reject the trial configuration according to
  the acceptance rule of the move.

Component moves use that component; system moves ignore it; cross-system moves
use the ordered adjacent pair; reaction moves use the selected system and then
filter the reaction list as stated below. A guard failure is a rejected/no-op
attempt: no coordinates, counts, Ewald sums, fields, histogram bin, or running
energy are committed. Trial arrays and temporary scaling changes may be made
while evaluating a proposal, but are restored on rejection. Accepted moves
commit coordinates/counts first only where required by the algorithm, accept or
rebuild the Ewald state, update polarization fields, and finally update the
running-energy bookkeeping.

For clarity, every section retains the explicit “select a box” and “select a
component” steps. Those steps describe the values supplied by this common
dispatcher; the individual move implementation does **not** draw a second box
or component unless the section explicitly says that it randomizes the order
of the supplied boxes.

## TMMC compatibility <a name="tmmc-compatibility"></a>

The current transition-matrix Monte Carlo (TMMC) implementation uses the
integer molecule count \f$N\f$ of a single adsorbate component as a
one-dimensional macrostate. Moves are compatible when they leave this
macrostate unchanged (\f$N\to N\f$) or connect nearest neighbors
(\f$N\to N\pm1\f$). The initial molecule count must lie within the configured
TMMC macrostate bounds.

Input validation rejects nonzero probabilities for `IdentityChangeCBMC`,
`GibbsIdentityChangeCBMC`, all five reaction move types (`ReactionCBMC`,
`ReactionConventionalCFCMC`, `ReactionConventionalCBCFCMC`, `ReactionCFCMC`,
and `ReactionCBCFCMC`), and `ParallelTempering`. These moves can change a
component population or replace a replica configuration in a way that is not
represented by the current one-dimensional nearest-neighbor collection
matrix.

For every attempted move that can change \f$N\f$ (insertions and deletions,
including those rejected by an overlap or at the macrostate bounds), the
collection matrix receives the unbiased physical transition probability
\f$P_\mathrm{phys}\f$. Sampling factors from the lambda bias
\f$\eta(\lambda)\f$ and from the TMMC macrostate bias \f$B_{n,o}\f$ affect
trajectory acceptance but are excluded from the probability accumulated in the
collection matrix. Moves that leave \f$N\f$ unchanged (translation, rotation,
reinsertion, volume, Widom, ...) are not recorded: \f$\ln\Pi\f$ follows from
the \f$N\to N\pm1\f$ entries normalized by their row totals, and a stay on the
diagonal would scale every row by the same move-mix factor, which cancels in
the detailed-balance ratio. The collection matrix is therefore independent of
the translation and rotation probabilities.

## Notation <a name="notation"></a>

- \f$\beta = 1/(k_B T)\f$: inverse temperature,
- \f$\Delta U_\mathrm{full}=U(\mathbf{n})-U(\mathbf{o})\f$: complete implemented
  potential-energy change. Unless a section defines a correction separately,
  this includes external-field, framework-molecule, intermolecular real-space,
  reciprocal Ewald (including net-charge/exclusion terms), long-range tail,
  and polarization changes that are enabled for that force field,
- \f$N\f$: number of (integer) molecules of the selected component in the box,
- \f$V\f$: volume of the box,
- \f$f = \gamma\, x\, p\f$: fugacity of the component (fugacity coefficient
  \f$\gamma\f$, mole fraction \f$x\f$, pressure \f$p\f$),
- \f$W\f$: Rosenbluth weight of a CBMC-grown chain, \f$W^\text{IG}\f$ the ideal-gas
  Rosenbluth weight of an isolated molecule,
- \f$\lambda \in [0,1]\f$: coupling parameter of the fractional molecule in CFCMC
  moves; \f$\eta(\lambda)\f$ the corresponding bias factor (obtained by Wang-Landau
  weighting during equilibration),
- a CFCMC “random lambda change” is discrete: for current bin \f$j\f$, bin
  spacing \f$\delta=1/(M-1)\f$, tuned scale \f$s\f$, and \f$u\sim U[0,1)\f$, the
  implementation proposes
  \f$j'=j+\mathrm{int}[2sM(u-1/2)]\f$ and
  \f$\lambda'=j'\delta\f$. Each move states whether an out-of-range bin wraps
  into a boundary operation or rejects,
- \f$\Delta U_\mathrm{corr}\f$: contributions evaluated outside a CBMC
  Rosenbluth weight. A section specifies its contents; it must not be read as a
  second copy of the real-space growth energy,
- \f$B_{n,o}\f$: the TMMC macrostate bias returned for \f$N_o\to N_n\f$.
  Grand-canonical whole-molecule branches accept with
  \f$B_{n,o}P_\mathrm{phys}\f$, reject outside the configured macrostate range,
  and update the transition matrix with the *unbiased* \f$P_\mathrm{phys}\f$,
- all acceptance rules are of the Metropolis form
  \f$\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min(1, \text{expression})\f$.

Trial construction/energy overlap failures and blocked-pocket placements reject
immediately. “Integer molecule” always excludes reserved fractional slots.
Translation, random translation, rotation, random rotation, translation smart MC,
rotation smart MC, translation-rotation smart MC, reinsertion, and partial
reinsertion first guard
that the selected component has at least one molecule and then sample uniformly
from **all** its molecule slots, including fractional slots. Deletion,
identity-change, pair-deletion, transfer-donor, and reaction selections that
explicitly say “integer” use only whole molecules.
CBMC group growth is in ascending component index and stoichiometric occurrence,
adding every grown molecule to the next background. Group retracing uses the
matching nested reverse background: member \f$k\f$ sees earlier members but not
later members. Ewald, tail, and polarization terms that are outside growth are
explicit multiplicative corrections.

When the dual cut-off scheme is enabled, **every** CBMC growth and retrace uses
the (shorter) dual cut-off, and each grown or retraced configuration is then
corrected to the full cut-offs: the external (external-field, framework, and
inter-molecular) energy difference between the full and the growth cut-offs,
\f$\Delta U_\mathrm{dual}=U_\mathrm{full}-U_\mathrm{growth}\f$, is added to the
configuration's energy and its Rosenbluth weight is multiplied by
\f$e^{-\beta\,\Delta U_\mathrm{dual}}\f$ (using the same background as the
growth/retrace). A configuration that overlaps at the full cut-offs rejects the
move. All acceptance rules below are therefore written in terms of these
full-cut-off-equivalent Rosenbluth weights and energies; no separate dual-cutoff
factor appears.

----------------------------------------------------------------------------------

## Illustrations <a name="illustrations"></a>

Every move has a schematic, two-dimensional illustration. They share the same
conventions: grey molecules are the other molecules of the box, which the move
leaves alone; a faded molecule with a dashed outline is the old configuration
and a fully coloured one the new configuration; thin dashed outlines are trial
positions or trial molecules that were generated but not chosen; a hatched
molecule is a fractional molecule, coupled to the rest of the system with
\f$\lambda\f$, whose axis is drawn under the box. Red arrows are forces and
torques. The figures are drawn by `docs/make_mc_move_figures.py`.

## Single-molecule moves <a name="single-molecule-moves"></a>

### Translation <a name="translation"></a>

Keyword: `"TranslationProbability"` (component move)

<!-- figure of the move: translation -->
\image html mc_move_translation.png "A molecule is displaced over a small random distance along one axis; its orientation is kept." width=313px
\image latex mc_move_translation.png "A molecule is displaced over a small random distance along one axis; its orientation is kept." width=5.3cm

The faded molecule with the dashed outline is the selected molecule at its old position, the fully coloured one the
trial position; the arrow is the displacement \f$\Delta r\f$ along the chosen axis. The bar under the molecule is
the range \f$[-\Delta_\text{max},+\Delta_\text{max}]\f$ from which the displacement is drawn. The orientation of
the molecule is the same before and after, and the grey molecules do not move.
<!-- end of the figure of the move -->

Displaces a single rigid-body molecule over a small random distance along one
of the Cartesian axes, leaving its orientation and internal conformation
unchanged. The maximum displacement is adjusted per component and per axis
during the run to obtain approximately 50% acceptance.

Steps:

- select a random box,
- select a random component,
- select a random molecule of that component in the chosen box,
- select a random Cartesian direction (x, y, or z),
- draw a random displacement \f$\Delta r\f$ uniformly from
  \f$[-\Delta_\text{max}, +\Delta_\text{max}]\f$ along the selected direction and translate the
  whole molecule,
- compute the energy difference \f$\Delta U\f$ (framework-molecule,
  molecule-molecule, Ewald Fourier, external field),
- accept or reject with the Metropolis rule.

Acceptance rule:

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1, e^{-\beta \Delta U}\right)
\f]

Useful for: virtually every simulation; it is the basic move for thermal
equilibration of adsorbates in frameworks and of molecules in liquid or gas
boxes. Inexpensive because only an energy difference of a single molecule is
required.

Reference: N. Metropolis, A.W. Rosenbluth, M.N. Rosenbluth, A.H. Teller, and
E. Teller, *Equation of State Calculations by Fast Computing Machines*,
J. Chem. Phys. **21**, 1087-1092 (1953).
<https://doi.org/10.1063/1.1699114>

### Random translation <a name="random-translation"></a>

Keyword: `"RandomTranslationProbability"` (component move)

<!-- figure of the move: random-translation -->
\image html mc_move_random-translation.png "A molecule is put anywhere along one axis of the box; its orientation is kept." width=313px
\image latex mc_move_random-translation.png "A molecule is put anywhere along one axis of the box; its orientation is kept." width=5.3cm

The dotted line is the chosen axis through the old position (faded). The new position (full colour) is drawn
uniformly along the whole box length on that line, so the arrow can span any distance; the orientation is kept.
<!-- end of the figure of the move -->

Translates a single molecule to an arbitrary position along one axis of the
box: the displacement is drawn over the full box length instead of a small
tuned maximum displacement. In contrast to reinsertion, the orientation and
internal conformation are kept, and no biasing is used.

Steps:

- select a random box,
- select a random component,
- select a random molecule of that component in the chosen box,
- select a random Cartesian axis of the cell,
- draw a fractional coordinate \f$s \in [0,1)\f$ along that axis and translate the
  molecule by the corresponding cell vector fraction,
- compute \f$\Delta U\f$ and apply the Metropolis rule.

Acceptance rule:

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1, e^{-\beta \Delta U}\right)
\f]

Useful for: systems where molecules are trapped in local free-energy minima
(e.g. strongly adsorbing sites or channels in nanoporous materials) and normal
translations diffuse too slowly through phase space. Acceptance is usually low,
so it complements (not replaces) the regular translation move.

Reference: D. Dubbeldam, A. Torres-Knoop, and K.S. Walton, *On the Inner
Workings of Monte Carlo Codes*, Mol. Simul. **39**, 1253-1292 (2013).
<https://doi.org/10.1080/08927022.2013.819102>

### Rotation <a name="rotation"></a>

Keyword: `"RotationProbability"` (component move)

<!-- figure of the move: rotation -->
\image html mc_move_rotation.png "A molecule is rotated over a small random angle around an axis through its rotation centre." width=313px
\image latex mc_move_rotation.png "A molecule is rotated over a small random angle around an axis through its rotation centre." width=5.3cm

The cross marks the rotation centre. The faded molecule is the old orientation and the fully coloured one the new
orientation; the curved arrow is the rotation angle, drawn from
\f$[-\Delta\theta_\text{max},+\Delta\theta_\text{max}]\f$. The position of the rotation centre does not change.
<!-- end of the figure of the move -->

Rotates a single molecule over a small random angle around one of the Cartesian
axes through its rotation center (the starting bead). The maximum angle is
adjusted during the run towards 50% acceptance.

Steps:

- select a random box,
- select a random component,
- select a random molecule of that component in the chosen box,
- select a random rotation axis (x, y, or z),
- draw a random angle \f$\Delta\theta\f$ uniformly from
  \f$[-\theta_\text{max}, +\theta_\text{max}]\f$ and rotate the molecule rigidly around
  the axis,
- compute \f$\Delta U\f$ and apply the Metropolis rule.

Acceptance rule:

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1, e^{-\beta \Delta U}\right)
\f]

Useful for: all systems containing non-spherical (multi-atom) molecules;
essential for equilibrating orientational degrees of freedom of rigid
molecules such as CO<sub>2</sub>, N<sub>2</sub>, water, or benzene.

Reference: J.A. Barker and R.O. Watts, *Structure of water; A Monte Carlo
calculation*, Chem. Phys. Lett. **3**, 144-145 (1969).
<https://doi.org/10.1016/0009-2614(69)80119-3>

### Random rotation <a name="random-rotation"></a>

Keyword: `"RandomRotationProbability"` (component move)

<!-- figure of the move: random-rotation -->
\image html mc_move_random-rotation.png "A molecule is given a new orientation drawn uniformly from all orientations." width=313px
\image latex mc_move_random-rotation.png "A molecule is given a new orientation drawn uniformly from all orientations." width=5.3cm

The dotted circle stands for all orientations of the molecule around its rotation centre (the cross). The new
orientation (full colour) is drawn uniformly from them, without reference to the old one (faded), so the arrow can
cover any angle.
<!-- end of the figure of the move -->

Left-multiplies a selected molecule by an independent Haar-uniform quaternion,
i.e. a genuinely uniform proposal on \f$SO(3)\f$, not a uniform axis plus a
uniform angle.

Steps:

- select a random box,
- select a random component,
- select a random molecule of that component in the chosen box,
- generate a random new orientation (uniform random rotation),
- rotate the molecule around its rotation center to that orientation,
- compute \f$\Delta U\f$ and apply the Metropolis rule.

Acceptance rule:

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1, e^{-\beta \Delta U}\right)
\f]

Useful for: molecules whose reorientation is severely hindered (e.g. dipolar
molecules in strong electrostatic fields, molecules in tight adsorption sites)
where sequential small rotations mix slowly.

Reference: D. Dubbeldam, A. Torres-Knoop, and K.S. Walton, *On the Inner
Workings of Monte Carlo Codes*, Mol. Simul. **39**, 1253-1292 (2013).
<https://doi.org/10.1080/08927022.2013.819102>

### Translation smart MC <a name="translation-smart-mc"></a>

Keyword: `"TranslationSmartMCProbability"` (component move; alias
`"ForceBiasTranslationProbability"`)

<!-- figure of the move: translation-smart-mc -->
\image html mc_move_translation-smart-mc.png "The displacement is drawn around a drift along the force F on the molecule (shaded: where the proposals fall)." width=313px
\image latex mc_move_translation-smart-mc.png "The displacement is drawn around a drift along the force F on the molecule (shaded: where the proposals fall)." width=5.3cm

The red arrow is the force \f$\mathbf{F}\f$ on the molecule at its old position (faded). The shaded disc shows
where the proposals fall: a Gaussian around a point shifted along the force. The new position (full colour) is one
draw from that distribution, so it lies in the direction of the force but not exactly on the arrow.
<!-- end of the figure of the move -->

A "smart Monte Carlo" displacement: the trial translation of a single molecule
is biased in the direction of the force acting on it, so that trial moves
preferentially go downhill in energy. The asymmetry of the proposal is removed
exactly by a Metropolis-Hastings correction, so the sampled distribution
remains the correct Boltzmann distribution.

Steps:

- select a random box,
- select a random component,
- select a random molecule of that component in the chosen box,
- compute the total (center-of-mass) force \f$\mathbf{F}_\mathbf{o}\f$ on the molecule in the
  current configuration,
- draw a Gaussian random vector \f$\boldsymbol{\xi}\f$ and displace the molecule rigidly over
  \f[
  \Delta\mathbf{r} = b\,\mathbf{F}_\mathbf{o} + \sigma\,\boldsymbol{\xi},
  \qquad b = \frac{1}{2}\beta\sigma^2 ,
  \f]
  where \f$\sigma\f$ is the tuned maximum-displacement parameter of the move,
- compute the energy difference \f$\Delta U\f$ and the force \f$\mathbf{F}_\mathbf{n}\f$ in the trial
  configuration,
- accept or reject including the Hastings correction for the asymmetric
  proposal.

The forward and reverse drifts use the framework, intermolecular and
reciprocal Ewald forces at their respective configurations. They include
permanent bond dipoles and polarization when enabled. The electric field
at a neighboring guest can change even when its position stays fixed.
With `UseEwaldGuestPolarization`, the reaction force includes the reciprocal
contribution of these induced moments. Only an accepted trial updates the
stored fields and structure factors.

Acceptance rule:

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1,
   e^{-\beta \Delta U}\,
   \exp\left[\frac{\left|\Delta\mathbf{r} - b\mathbf{F}_\mathbf{o}\right|^2
                 - \left|\Delta\mathbf{r} + b\mathbf{F}_\mathbf{n}\right|^2}{2\sigma^2}\right]
   \right)
\f]

Useful for: dense systems (liquids, high loadings) where unbiased random
displacements have low acceptance; the force bias allows larger effective step
sizes at the cost of force evaluations.

References: C. Pangali, M. Rao, and B.J. Berne, *On a novel Monte Carlo scheme
for simulating water and aqueous solutions*, Chem. Phys. Lett. **55**, 413-417
(1978). <https://doi.org/10.1016/0009-2614(78)84003-2>;
P.J. Rossky, J.D. Doll, and H.L. Friedman, *Brownian dynamics as smart Monte
Carlo simulation*, J. Chem. Phys. **69**, 4628-4633 (1978).
<https://doi.org/10.1063/1.436415>

### Rotation smart MC <a name="rotation-smart-mc"></a>

Keyword: `"RotationSmartMCProbability"` (component move)

<!-- figure of the move: rotation-smart-mc -->
\image html mc_move_rotation-smart-mc.png "The rotation is drawn around a drift along the torque on the molecule." width=313px
\image latex mc_move_rotation-smart-mc.png "The rotation is drawn around a drift along the torque on the molecule." width=5.3cm

The curved red arrow is the torque \f$\boldsymbol{\tau}\f$ on the molecule. The new orientation (full colour) is
drawn around a rotation along the torque, starting from the old orientation (faded); the centre of the molecule
stays where it is.
<!-- end of the figure of the move -->

The rotational analogue of [translation smart MC](#translation-smart-mc): the
trial orientation change of a single molecule is biased along the torque acting
on it. The rotation is applied as a quaternion about the center of mass (rigid
molecules) or the starting bead (flexible molecules), updating
`Molecule::orientation` through the same quaternion machinery as the ordinary
rotation move.

Steps:

- select a random box,
- select a random component,
- select a random molecule of that component in the chosen box (reject immediately
  if the molecule is monoatomic),
- compute the lab-frame torque \f$\boldsymbol{\tau}_\mathbf{o}\f$ on the molecule,
- draw a Gaussian random vector \f$\boldsymbol{\xi}\f$ and form the angular
  displacement
  \f[
  \Delta\boldsymbol{\phi} = b\,\boldsymbol{\tau}_\mathbf{o} + \sigma\,\boldsymbol{\xi},
  \qquad b = \frac{1}{2}\beta\sigma^2 ,
  \f]
  where \f$\sigma\f$ is the tuned angular step size (radians),
- convert \f$\Delta\boldsymbol{\phi}\f$ to a unit quaternion and left-multiply it
  onto the molecule's orientation quaternion,
- compute the energy difference \f$\Delta U\f$ and the torque
  \f$\boldsymbol{\tau}_\mathbf{n}\f$ in the trial configuration,
- accept or reject including the Hastings correction for the asymmetric proposal.

The torque includes the orientation dependence of permanent bond dipoles
and the polarization response at each end of the move.

Acceptance rule:

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1,
   e^{-\beta \Delta U}\,
   \exp\left[\frac{\left|\Delta\boldsymbol{\phi} - b\boldsymbol{\tau}_\mathbf{o}\right|^2
                 - \left|\Delta\boldsymbol{\phi} + b\boldsymbol{\tau}_\mathbf{n}\right|^2}{2\sigma^2}\right]
   \right)
\f]

Useful for: dense molecular liquids and high loadings of anisotropic adsorbates,
where unbiased random rotations have low acceptance.

References: same as [translation smart MC](#translation-smart-mc); see also
R. Hens et al., Brick-CFCMC supporting information (smart rotations).

### Translation-rotation smart MC <a name="translation-rotation-smart-mc"></a>

Keyword: `"TranslationRotationSmartMCProbability"` (component move)

<!-- figure of the move: translation-rotation-smart-mc -->
\image html mc_move_translation-rotation-smart-mc.png "Displacement along the force and rotation along the torque in one trial." width=313px
\image latex mc_move_translation-rotation-smart-mc.png "Displacement along the force and rotation along the torque in one trial." width=5.3cm

Both biases act in one trial: the molecule is displaced into the shaded region around a drift along the force
\f$\mathbf{F}\f$ (straight red arrow) and rotated around a drift along the torque \f$\boldsymbol{\tau}\f$ (curved
red arrow). The faded molecule is the old configuration, the fully coloured one the new configuration.
<!-- end of the figure of the move -->

A combined move that performs [translation smart MC](#translation-smart-mc) and
[rotation smart MC](#rotation-smart-mc) in a single trial: the center-of-mass
displacement is biased along the force and the orientation change along the
torque acting on the selected molecule. This is equivalent to one Euler step of
overdamped rigid-body Brownian dynamics wrapped in an exact Metropolis-Hastings
acceptance rule. Both the force and the torque are obtained from a single
per-atom gradient evaluation per endpoint, so the combined move is cheaper than
performing the two separate smart MC moves.

Steps:

- select a random box,
- select a random component,
- select a random molecule of that component in the chosen box (reject immediately
  if the molecule is monoatomic),
- compute the per-atom gradients once; contract them into the net force
  \f$F_\mathbf{o}\f$ and the torque \f$\boldsymbol{\tau}_\mathbf{o}\f$ about the
  pivot (center of mass for rigid molecules, starting bead for flexible ones),
- draw two independent Gaussian random vectors and form
  \f[
  \Delta \mathbf{r} = b_t\,F_\mathbf{o} + \sigma_t\,\boldsymbol{\xi}_t,
  \qquad
  \Delta\boldsymbol{\phi} = b_r\,\boldsymbol{\tau}_\mathbf{o} + \sigma_r\,\boldsymbol{\xi}_r,
  \qquad b_t = \tfrac{1}{2}\beta\sigma_t^2, \quad b_r = \tfrac{1}{2}\beta\sigma_r^2 ,
  \f]
  where \f$\sigma_t\f$ (Angstrom) and \f$\sigma_r\f$ (radians) are two
  independently tuned step sizes,
- translate the molecule by \f$\Delta \mathbf{r}\f$ and then rotate it by the
  quaternion formed from \f$\Delta\boldsymbol{\phi}\f$ about the moved pivot
  (the pivot is a material point of the molecule, so the two operations commute
  and the reverse proposal \f$(-\Delta \mathbf{r}, -\Delta\boldsymbol{\phi})\f$
  maps the trial state exactly back onto the old state),
- compute the energy difference \f$\Delta U\f$ and the force
  \f$F_\mathbf{n}\f$ and torque \f$\boldsymbol{\tau}_\mathbf{n}\f$ in the trial
  configuration,
- accept or reject including the Hastings correction for the asymmetric proposal.

Because the translational and rotational noises are independent, the proposal
ratio factorizes and the log-bias is simply the sum of the translational and
rotational terms. With polarization enabled, both the forward and reverse
drifts include the force and torque from direct polarization. The change
in polarization energy enters \f$\Delta U\f$.

Acceptance rule:

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1,
   e^{-\beta \Delta U}\,
   \exp\left[\frac{\left|\Delta\mathbf{r} - b_t F_\mathbf{o}\right|^2
                 - \left|\Delta\mathbf{r} + b_t F_\mathbf{n}\right|^2}{2\sigma_t^2}
           + \frac{\left|\Delta\boldsymbol{\phi} - b_r\boldsymbol{\tau}_\mathbf{o}\right|^2
                 - \left|\Delta\boldsymbol{\phi} + b_r\boldsymbol{\tau}_\mathbf{n}\right|^2}{2\sigma_r^2}\right]
   \right)
\f]

Useful for: dense molecular liquids and high loadings of anisotropic adsorbates;
combines the translational and rotational relaxation of the two separate smart
moves at roughly the cost of one.

References: C. Pangali, M. Rao, and B.J. Berne, *On a novel Monte Carlo scheme
for simulating water and aqueous solutions*, Chem. Phys. Lett. **55**, 413-417
(1978). <https://doi.org/10.1016/0009-2614(78)84003-2>;
P.J. Rossky, J.D. Doll, and H.L. Friedman, *Brownian dynamics as smart Monte
Carlo simulation*, J. Chem. Phys. **69**, 4628-4633 (1978).
<https://doi.org/10.1063/1.436415>

----------------------------------------------------------------------------------

## Configurational-bias moves <a name="configurational-bias-moves"></a>

### Reinsertion (CBMC) <a name="reinsertion-cbmc"></a>

Keyword: `"ReinsertionProbability"` (component move)

<!-- figure of the move: reinsertion-cbmc -->
\image html mc_move_reinsertion-cbmc.png "The molecule is retraced where it is and grown bead by bead at a random position; at every bead one of several trial positions (dashed) is chosen." width=313px
\image latex mc_move_reinsertion-cbmc.png "The molecule is retraced where it is and grown bead by bead at a random position; at every bead one of several trial positions (dashed) is chosen." width=5.3cm

On the left the old configuration (faded) is retraced: next to every bead the thin dashed circles are the other
trial positions that are generated to weigh it, which gives the Rosenbluth weight \f$W(\mathbf{o})\f$. On the right
the molecule is grown at a random position: at every bead several trial positions are generated and one is chosen
(full colour), which gives \f$W(\mathbf{n})\f$. The arrow connects the old and the new configuration.
<!-- end of the figure of the move -->

Removes a molecule from its current position and regrows it at a random
position in the box using Configurational-Bias Monte Carlo (CBMC). Multiple
trial positions are generated for the first bead and for every subsequent
segment; one is selected according to its Boltzmann weight. The old
configuration is "retraced" to compute its Rosenbluth weight, which enters the
acceptance rule and removes the bias exactly.

Steps:

- select a random box,
- select a random component,
- select a random molecule of that component in the chosen box,
- grow a new configuration of the molecule at a random position: place \f$k\f$
  trial positions for the first bead, select one with probability proportional
  to its Boltzmann factor, then grow the remaining segments segment-by-segment,
  each time generating \f$k\f$ trial orientations and selecting one according to
  its Boltzmann factor; accumulate the new Rosenbluth weight \f$W(\mathbf{n})\f$,
- retrace the old configuration with the same procedure (using the actual old
  positions as one of the trial sets) to obtain the old Rosenbluth weight
  \f$W(\mathbf{o})\f$,
- compute reciprocal-Ewald and enabled polarization changes,
- accept or reject based on the ratio of Rosenbluth weights.

Acceptance rule:

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1,
\frac{W(\mathbf{n})}{W(\mathbf{o})}
e^{-\beta(\Delta U_\mathrm{Ewald}+\Delta U_\mathrm{pol})}\right)
\f]

There is no separate tail factor on this move. The old molecule is
excluded from the new-growth background; the new molecule is excluded while
retracing the old. Coordinates, Ewald sums, and polarization fields commit
only after acceptance.

Useful for: flexible molecules (alkanes, alcohols, etc.), where it is often the
only efficient way to change the internal conformation; also useful for rigid
molecules to jump between adsorption sites without diffusion. Highly
recommended for chain molecules in confinement.

References: J.I. Siepmann and D. Frenkel, *Configurational bias Monte Carlo: a
new sampling scheme for flexible chains*, Mol. Phys. **75**, 59-70 (1992).
<https://doi.org/10.1080/00268979200100061>;
D. Frenkel, G.C.A.M. Mooij, and B. Smit, *Novel scheme to study structural and
thermal properties of continuously deformable molecules*, J. Phys.: Condens.
Matter **4**, 3053-3076 (1992). <https://doi.org/10.1088/0953-8984/4/12/006>

### Fractional reinsertion (CBMC) <a name="fractional-reinsertion-cbmc"></a>

Keyword: `"FractionalReinsertionProbability"` (component move)

The [reinsertion](#reinsertion-cbmc) of a fractional molecule of the CFCMC
moves, at its current \f$\lambda\f$. One of the fractional molecules of the
component is chosen at random; the molecule counts and \f$\lambda\f$ do not
change, so the reverse move chooses it with the same probability and the
acceptance rule is that of the reinsertion, with the interactions of the
molecule scaled by \f$\lambda\f$. Without a fractional molecule (also a Gibbs
box that does not hold it at the moment) nothing is done.

Useful for: CFCMC swaps at high loading. The other single-molecule moves choose
among all molecules of the component and reach the fractional one only once in
\f$N+1\f$ times. A fractional molecule is created at \f$\lambda=0\f$, where it may
overlap with other atoms, and has to find a free site while \f$\lambda\f$ grows.

### Fractional identity exchange <a name="fractional-identity-exchange"></a>

Set the component weight `"FractionalIdentityExchangeProbability"` to
enable this move in a CFCMC simulation. The default weight is zero.
It can be used on its own or together with fractional reinsertion.

The move chooses a fractional molecule and an integer molecule uniformly
within the same component and box. It exchanges their complete configurations,
including orientations and internal conformations. The coupling stays with
the fractional slot. The reverse proposal selects the same slots with the
same probability. Both \f$N\f$ and \f$\lambda\f$ stay fixed, so the bias cancels
and the acceptance probability is \f$\min(1,\exp[-\beta\Delta U])\f$.

This can relocate the fractional coupling to an occupied site in a dense
fluid. The two sites remain occupied. At full coupling only the label
changes. At weak coupling the fractional molecule may overlap other atoms,
so making it whole can be unlikely. Fractional reinsertion can still help
in this regime.

An exchange needs an active fractional molecule and an integer partner.
An inactive serial Gibbs box is skipped and a linked partner is rejected.
For polarizable force fields the move reuses the stored framework field.
With intermolecular polarization enabled, the move combines the field
changes from both molecules at each affected site before evaluating the
polarization energy. Only accepted trials update the stored fields.

### Reinsertion multi-trial (CBMC) <a name="reinsertion-multi-trial-cbmc"></a>

Keyword: `"ReinsertionMultiTrialProbability"` (component move);
`"NumberOfTrialMolecules"` sets \f$M\f$ (default 10)

<!-- figure of the move: reinsertion-multi-trial-cbmc -->
\image html mc_move_reinsertion-multi-trial-cbmc.png "M whole molecules are grown at random positions (dashed) and one of them is chosen as the new configuration." width=313px
\image latex mc_move_reinsertion-multi-trial-cbmc.png "M whole molecules are grown at random positions (dashed) and one of them is chosen as the new configuration." width=5.3cm

Each thin dashed molecule is a complete trial molecule grown with CBMC at a random position; there are \f$M\f$ of
them in total. One is chosen with a probability proportional to its weight and becomes the new configuration (full
colour), which replaces the old one (faded). The acceptance uses the mean weight of the whole set.
<!-- end of the figure of the move -->

Multiple-try variant of the CBMC reinsertion. Instead of one trial molecule,
\f$M\f$ complete molecules are grown independently with CBMC at random
positions; one of them is selected with probability proportional to its
weight, and the acceptance uses the *mean* weight of the whole set. Because the
move already picks a good candidate out of \f$M\f$, the acceptance rate rises
towards one for large \f$M\f$. The \f$M\f$ grows are independent of each other,
which is what makes the move suitable for a parallel (GPU) grower: the CPU
implementation is the reference, the device grower produces the same
proposals. The reciprocal-Ewald change is folded into every trial weight
*before* the selection, so no separate correction factor appears in the
acceptance rule.

Steps:

- select a random box, component and molecule \f$\mathbf{o}\f$,
- grow \f$M\f$ trial molecules \f$\mathbf{n}_1 \ldots \mathbf{n}_M\f$ with CBMC
  (with the old molecule excluded from the background) and form the weights
  \f$\tilde W(\mathbf{n}_i) = W(\mathbf{n}_i)\,
  e^{-\beta \Delta U_\mathrm{Ewald}(\mathbf{n}_i)}\f$,
- select \f$\mathbf{n} = \mathbf{n}_i\f$ with probability
  \f$\tilde W(\mathbf{n}_i)/\sum_j \tilde W(\mathbf{n}_j)\f$,
- retrace the old molecule to obtain \f$W(\mathbf{o})\f$ and grow \f$M-1\f$
  reference molecules \f$\mathbf{o}'_j\f$ in the same background,
- accept or reject on the ratio of mean weights.

Acceptance rule:

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1,
\frac{\bar W(\mathbf{n})}{\bar W(\mathbf{o})}\right),
\qquad
\bar W(\mathbf{n}) = \frac{1}{M}\sum_{i=1}^{M} \tilde W(\mathbf{n}_i),
\qquad
\bar W(\mathbf{o}) = \frac{1}{M}\left(W(\mathbf{o}) +
  \sum_{j=1}^{M-1} \tilde W(\mathbf{o}'_j)\right)
\f]

All reciprocal-Ewald energies in both sets are differences relative to the
current configuration (so the old molecule itself carries no Ewald factor).
With \f$M=1\f$ the move is identical to the CBMC reinsertion. The move uses
the multiple-first-bead scheme of Esselink et al. for the first bead.
Polarization requires full Ewald electrostatics.

Useful for: the same systems as the CBMC reinsertion, when a very high
acceptance per attempt is wanted (e.g. many grows run in parallel on an
accelerator) or when the single-trial move acceptance is very low.

References: K. Esselink, L.D.J.C. Loyens, and B. Smit, *Parallel Monte Carlo
simulations*, Phys. Rev. E **51**, 1560-1568 (1995).
<https://doi.org/10.1103/PhysRevE.51.1560>;
D. Frenkel, G.C.A.M. Mooij, and B. Smit, J. Phys.: Condens. Matter **4**,
3053-3076 (1992). <https://doi.org/10.1088/0953-8984/4/12/006>

### Partial reinsertion (CBMC) <a name="partial-reinsertion-cbmc"></a>

Keyword: `"PartialReinsertionProbability"` (component move)

<!-- figure of the move: partial-reinsertion-cbmc -->
\image html mc_move_partial-reinsertion-cbmc.png "A part of the molecule stays fixed (dark) and the rest is regrown with trial positions." width=313px
\image latex mc_move_partial-reinsertion-cbmc.png "A part of the molecule stays fixed (dark) and the rest is regrown with trial positions." width=5.3cm

The dark beads are the atoms that stay fixed. The faded beads are the old positions of the remaining atoms; the
fully coloured beads are regrown from the last fixed atom, each chosen from several trial positions (thin dashed
circles). Only the regrown part contributes to the Rosenbluth weights.
<!-- end of the figure of the move -->

Regrows only a part of the molecule with CBMC while a chosen subset of atoms
remains fixed in place. The lists of fixed atoms per configuration are defined
in the component file (`partialReinsertionFixedAtoms`).

Steps:

- select a random box,
- select a random component,
- select a random molecule of that component in the chosen box,
- select at random one of the defined "fixed atom" configurations of the
  component,
- regrow all non-fixed atoms with CBMC starting from the fixed atoms,
  accumulating the new Rosenbluth weight \f$W(\mathbf{n})\f$,
- retrace the old positions of the regrown atoms to obtain \f$W(\mathbf{o})\f$,
- apply the same reciprocal-Ewald and polarization corrections as full
  reinsertion and accept or reject.

Acceptance rule:

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1,
\frac{W(\mathbf{n})}{W(\mathbf{o})}
e^{-\beta(\Delta U_\mathrm{Ewald}+\Delta U_\mathrm{pol})}\right)
\f]

The definitions and commit timing of these correction terms are identical to
full reinsertion. Reject if the selected molecule or fixed-atom configuration
does not exist, or if growth/retrace fails.

Useful for: large or strongly adsorbed flexible molecules where a full
reinsertion has a very low acceptance; e.g. regrowing side chains or tail
segments while keeping an anchoring group in place.

Reference: T.J.H. Vlugt, R. Krishna, and B. Smit, *Molecular Simulations of
Adsorption Isotherms for Linear and Branched Alkanes and Their Mixtures in
Silicalite*, J. Phys. Chem. B **103**, 1102-1118 (1999).
<https://doi.org/10.1021/jp982736c>

### Identity change (CBMC) <a name="identity-change-cbmc"></a>

Keyword: `"IdentityChangeProbability"` (component move), together with
`"IdentityChangesList"`

<!-- figure of the move: identity-change-cbmc -->
\image html mc_move_identity-change-cbmc.png "A molecule of component A is removed and a molecule of component B is grown in its place." width=686px
\image latex mc_move_identity-change-cbmc.png "A molecule of component A is removed and a molecule of component B is grown in its place." width=11.6cm

The dashed circle marks the selected molecule. In the left panel it is a molecule of component A (blue). In the
right panel that molecule is removed (faded) and a molecule of component B (orange) is grown from its position,
with trial positions shown as thin dashed circles. All other molecules, of both components, are unchanged.
<!-- end of the figure of the move -->

Transforms a molecule of one component into a molecule of another component at
(approximately) the same position, using CBMC to grow the new identity. This
is the natural move of the semi-grand ensemble and greatly accelerates
equilibration of mixture compositions.

Steps:

- select a random box,
- select a random component,
- select at random a partner component from the identity-change list,
- validate that the partner exists, differs from the selected component, and
  has the same component type; choose either listed direction with probability
  1/2, reject if the resulting old component has no integer molecule, and then
  select one of its integer molecules uniformly,
- grow a molecule of the new component with CBMC, placing its first bead at the
  position of the first bead of the old molecule; accumulate \f$W(\mathbf{n})\f$,
- retrace the old molecule to obtain \f$W(\mathbf{o})\f$,
- delete the old molecule and insert the new one upon acceptance.

Acceptance rule (change of a molecule of component \f$A\f$ into component \f$B\f$):

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1,
\frac{W_B(\mathbf{n})/W_B^\mathrm{IG}}
     {W_A(\mathbf{o})/W_A^\mathrm{IG}}\,
   \frac{f_B\, N_A}{f_A\, (N_B + 1)}\,
   e^{-\beta(\Delta U_\mathrm{Ewald}+\Delta U_\mathrm{tail}+
                    \Delta U_\mathrm{pol})} \right)
\f]

The old molecule is excluded while the new one is grown at the old starting
bead. The old molecule is retraced in the original background. The tail factor
is folded into the new Rosenbluth numerator in the code; the displayed form is
algebraically identical. Nothing is deleted or inserted until acceptance.

Useful for: adsorption of mixtures (e.g. binary/multicomponent isotherms in
zeolites and MOFs), where direct swaps of the minority component are rare; the
identity change equilibrates the composition far more efficiently.

References: D.A. Kofke and E.D. Glandt, *Monte Carlo simulation of
multicomponent equilibria in a semigrand canonical ensemble*, Mol. Phys.
**64**, 1105-1131 (1988). <https://doi.org/10.1080/00268978800100743>;
M.G. Martin and J.I. Siepmann, *Predicting multicomponent phase equilibria and
free energies of transfer for alkanes by molecular simulation*, J. Am. Chem.
Soc. **119**, 8921-8924 (1997). <https://doi.org/10.1021/ja964218q>

----------------------------------------------------------------------------------

## Insertion and deletion moves <a name="insertion-and-deletion-moves"></a>

These moves impose chemical equilibrium between the box and an imaginary
reservoir at the imposed fugacity \f$f\f$; they are the defining moves of grand
canonical (\f$\mu VT\f$) Monte Carlo.

### Swap (conventional) <a name="swap-conventional"></a>

Keyword: `"SwapConventionalProbability"` (component move)

<!-- figure of the move: swap-conventional -->
\image html mc_move_swap-conventional.png "A molecule is inserted from, or deleted to, a reservoir at a random position and orientation." width=530px
\image latex mc_move_swap-conventional.png "A molecule is inserted from, or deleted to, a reservoir at a random position and orientation." width=9.0cm

The dashed panel on the left is the reservoir at the imposed chemical potential and temperature; the double arrow
is the exchange of a molecule with the box. For an insertion the molecule is placed at a uniformly random position
with a random orientation, as drawn; for a deletion a randomly chosen molecule of the component is removed.
<!-- end of the figure of the move -->

Inserts or deletes a molecule at a random position without any biasing.

Steps:

- select a random box,
- select a random component,
- with 50% probability attempt an insertion, otherwise a deletion,
- insertion: place the molecule at a uniformly random position with a random
  orientation, compute \f$\Delta U\f$,
- deletion: select a random (integer) molecule of the component in the chosen
  box and compute the energy of removing it,
- accept or reject.

Acceptance rules:

\f[
\text{acc}_\text{ins} = \min\left(1, B_{N+1,N}\frac{\beta f V}{N+1}\,
 e^{-\beta \Delta U_\mathrm{full}} \right),
\qquad
\text{acc}_\text{del} = \min\left(1, B_{N-1,N}\frac{N}{\beta f V}\,
 e^{-\beta \Delta U_\mathrm{full}} \right)
\f]

Useful for: grand-canonical adsorption of small rigid molecules (CH<sub>4</sub>,
CO<sub>2</sub>, N<sub>2</sub>, noble gases) at low to moderate densities. For chain
molecules or dense systems use the CBMC or CFCMC variants instead.

Reference: D.J. Adams, *Grand canonical ensemble Monte Carlo for a
Lennard-Jones fluid*, Mol. Phys. **29**, 307-311 (1975).
<https://doi.org/10.1080/00268977500100221>

### Swap (CBMC) <a name="swap-cbmc"></a>

Keyword: `"SwapProbability"` (component move)

<!-- figure of the move: swap-cbmc -->
\image html mc_move_swap-cbmc.png "The inserted molecule is grown bead by bead from several trial positions (dashed); a deleted molecule is retraced the same way." width=530px
\image latex mc_move_swap-cbmc.png "The inserted molecule is grown bead by bead from several trial positions (dashed); a deleted molecule is retraced the same way." width=9.0cm

As in the conventional swap a molecule is exchanged with the reservoir (dashed panel), but an inserted molecule is
grown bead by bead: the thin dashed circles are the trial positions that were generated and not chosen at each
bead. For a deletion the selected molecule is retraced with the same number of trial positions.
<!-- end of the figure of the move -->

Grand-canonical insertion/deletion using configurational-bias growth: molecules
are grown atom-by-atom with multiple trial directions, which raises the
insertion acceptance by orders of magnitude for chain molecules and in
confined systems.

Steps:

- select a random box,
- select a random component,
- with 50% probability attempt an insertion, otherwise a deletion,
- insertion: grow a new molecule with CBMC at a random position (multiple trial
  first beads and trial segment orientations) and accumulate the Rosenbluth
  weight \f$W(\mathbf{n})\f$,
- deletion: select a random (integer) molecule of the component in the chosen
  box and retrace it with CBMC to obtain \f$W(\mathbf{o})\f$,
- add \f$\Delta U_\mathrm{corr}\f$ (reciprocal Ewald, tail, and enabled
  polarization terms outside growth),
- accept or reject.

Acceptance rules (with the ideal-gas Rosenbluth weight \f$W^\text{IG}\f$ of the
isolated molecule as normalization):

\f[
\text{acc}_\text{ins} = \min\left(1, B_{N+1,N}\frac{\beta f V}{N+1}\,
      \frac{W(\mathbf{n})}{W^\text{IG}}\, e^{-\beta \Delta U_\mathrm{corr}} \right),
\qquad
\text{acc}_\text{del} = \min\left(1, B_{N-1,N}\frac{N}{\beta f V}\,
      \frac{W^\text{IG}}{W(\mathbf{o})}\, e^{-\beta \Delta U_\mathrm{corr}} \right)
\f]

Here \f$\Delta U_\mathrm{corr}=\Delta U_\mathrm{Ewald}+
\Delta U_\mathrm{tail}+\Delta U_\mathrm{pol}\f$; real-space external,
framework, and molecule energies are in \f$W\f$. Growth/retrace or overlap
failure rejects before any insertion/deletion is committed.

Useful for: adsorption isotherms of flexible/chain molecules (alkanes,
alcohols) in nanoporous materials; the standard workhorse for GCMC of anything
larger than a few atoms.

References: B. Smit, *Grand canonical Monte Carlo simulations of chain
molecules: adsorption isotherms of alkanes in zeolites*, Mol. Phys. **85**,
153-172 (1995). <https://doi.org/10.1080/00268979500101011>;
T.J.H. Vlugt, R. Krishna, and B. Smit, J. Phys. Chem. B **103**, 1102-1118
(1999). <https://doi.org/10.1021/jp982736c>

### Swap multi-trial (CBMC) <a name="swap-multi-trial-cbmc"></a>

Keyword: `"SwapMultiTrialProbability"` (component move);
`"NumberOfTrialMolecules"` sets \f$M\f$ (default 10)

<!-- figure of the move: swap-multi-trial-cbmc -->
\image html mc_move_swap-multi-trial-cbmc.png "M whole trial molecules are grown (dashed) and one of them is inserted." width=530px
\image latex mc_move_swap-multi-trial-cbmc.png "M whole trial molecules are grown (dashed) and one of them is inserted." width=9.0cm

For an insertion \f$M\f$ complete trial molecules are grown at random positions; the thin dashed molecules are the
ones not chosen and the fully coloured molecule is the one that is inserted. For a deletion the picture is read in
reverse: the selected molecule is retraced and \f$M-1\f$ reference molecules are grown to complete the set.
<!-- end of the figure of the move -->

Multiple-try variant of the CBMC swap. For an insertion, \f$M\f$ complete
molecules are grown independently with CBMC and one is selected with
probability proportional to its weight; for a deletion, the selected molecule
is retraced and \f$M-1\f$ reference molecules are grown into the system
*without* that molecule. The acceptance uses the mean weight of each set, so
that the ratio of insertion to deletion acceptance obeys detailed balance for
the grand-canonical distribution. The reciprocal-Ewald and tail-correction
changes are folded into every weight before the selection; there is no
separate \f$e^{-\beta \Delta U_\mathrm{corr}}\f$ factor.

Steps:

- select a random box and component; with 50% probability attempt an
  insertion, otherwise a deletion,
- insertion: grow \f$M\f$ trial molecules, form
  \f$\tilde W(\mathbf{n}_i) = W(\mathbf{n}_i)\,
  e^{-\beta \Delta U_\mathrm{corr}(\mathbf{n}_i)}\f$ with
  \f$\Delta U_\mathrm{corr}\f$ the reciprocal-Ewald plus tail change of
  inserting \f$\mathbf{n}_i\f$ into the current system, select one with
  probability \f$\tilde W(\mathbf{n}_i)/\sum_j \tilde W(\mathbf{n}_j)\f$,
- deletion: select a random integer molecule \f$\mathbf{o}\f$, retrace it to
  obtain \f$W(\mathbf{o})\f$, grow \f$M-1\f$ reference molecules
  \f$\mathbf{o}'_j\f$ into the system without \f$\mathbf{o}\f$, and measure
  every \f$\Delta U_\mathrm{corr}\f$ (including that of \f$\mathbf{o}\f$ itself)
  relative to that \f$N-1\f$ state,
- accept or reject.

Acceptance rules:

\f[
\text{acc}_\text{ins} = \min\left(1, B_{N+1,N}\frac{\beta f V}{N+1}\,
      \frac{\bar W(\mathbf{n})}{W^\text{IG}} \right),
\qquad
\text{acc}_\text{del} = \min\left(1, B_{N-1,N}\frac{N}{\beta f V}\,
      \frac{W^\text{IG}}{\bar W(\mathbf{o})} \right)
\f]

with

\f[
\bar W(\mathbf{n}) = \frac{1}{M}\sum_{i=1}^{M} \tilde W(\mathbf{n}_i),
\qquad
\bar W(\mathbf{o}) = \frac{1}{M}\left(\tilde W(\mathbf{o}) +
  \sum_{j=1}^{M-1} \tilde W(\mathbf{o}'_j)\right)
\f]

Trials that overlap carry zero weight but still count in the \f$1/M\f$
normalization. With \f$M=1\f$ the move is identical to the CBMC swap. The
move is TMMC-aware (the macrostate transition matrix is updated with the
unbiased acceptance probability). Polarization requires full Ewald electrostatics.

Useful for: GCMC of molecules whose single-trial insertion acceptance is very
low (dense phases, bulky or branched molecules in tight pores), and as the
host side of a parallel grower: the \f$M\f$ independent grows map onto an
accelerator, and the acceptance per attempted move approaches one for large
\f$M\f$.

**Device grower.** With the top-level setting `"CBMCDevice"` (`"OpenCL"`,
`"Metal"`, `"CUDA"` or `"GPU"`) the trial molecules of rigid components are
grown on the device: \f$M\f$ groups of \f$k\f$ complete rigid molecules
(\f$k\f$ = `"NumberOfTrialDirections"`) at uniform random positions and
orientations are evaluated in one batch in single precision, one trial per
group is Rosenbluth-selected and the group weight is
\f$W_i = \frac{1}{k}\sum_j e^{-\beta U_{ij}}\f$; the Fourier and tail terms
are added on the host as above and one group is selected with probability
\f$\propto \tilde W_i\f$. The retrace side evaluates the existing molecule
with the same kernel, completes its group with \f$k-1\f$ fresh trials and
adds \f$M-1\f$ reference groups. The device is a proposal engine only: the
selected trial and the existing molecule are re-evaluated on the host in
double precision, and the acceptance rule is multiplied by
\f$\exp(-\beta[(U_\text{d}-U_\text{f})(\mathbf{n}) -
(U_\text{d}-U_\text{f})(\mathbf{o})])\f$, the ratio of the double
(\f$U_\text{d}\f$) and single (\f$U_\text{f}\f$) precision Boltzmann factors
at the end points, as in the dual cut-off scheme. The proposal is reversible
for the single-precision potential and the correction is the Metropolis
factor between the two potentials, so the chain samples the double-precision
distribution exactly; the running energies only ever receive host energies.
Components the device scheme does not cover (flexible molecules, more than 32
atoms, fractional molecules, external fields, cross-link tethers, pair
potentials other than Lennard-Jones, non-Ewald electrostatics) are grown on
the host within the same move.

References: K. Esselink, L.D.J.C. Loyens, and B. Smit, *Parallel Monte Carlo
simulations*, Phys. Rev. E **51**, 1560-1568 (1995).
<https://doi.org/10.1103/PhysRevE.51.1560>;
D. Frenkel and B. Smit, *Understanding Molecular Simulation*, 2nd ed.,
Academic Press (2002), Sect. 13.6 (parallel CBMC).

### Swap (CFCMC) <a name="swap-cfcmc"></a>

Keyword: `"CFCMC_SwapProbability"` (component move)

<!-- figure of the move: swap-cfcmc -->
\image html mc_move_swap-cfcmc.png "A fractional molecule (hatched) is coupled to the system with lambda; a trial changes lambda, and an insertion or deletion happens when lambda leaves the interval." width=530px
\image latex mc_move_swap-cfcmc.png "A fractional molecule (hatched) is coupled to the system with lambda; a trial changes lambda, and an insertion or deletion happens when lambda leaves the interval." width=9.0cm

The hatched molecule in the box is the fractional molecule, and the axis under the box is its coupling parameter
\f$\lambda\f$ with the present value as a dot. A trial changes \f$\lambda\f$ by a random amount (the two arrows).
As long as the new value stays between 0 and 1 only the coupling of the fractional molecule changes. Past the
right end the fractional molecule becomes a whole molecule and a new fractional molecule is inserted (an
insertion); past the left end the fractional molecule is removed and a whole molecule becomes fractional (a
deletion). The reservoir panel on the left indicates that the number of whole molecules changes this way.
<!-- end of the figure of the move -->

Continuous Fractional Component Monte Carlo insertion/deletion. Each component
carries one *fractional* molecule whose interactions with the surroundings are
scaled by a coupling parameter \f$\lambda \in [0,1]\f$ (\f$\lambda=0\f$: ideal gas /
non-interacting, \f$\lambda=1\f$: fully interacting). Instead of inserting a whole
molecule at once, the move gradually changes \f$\lambda\f$; a biasing potential
\f$\eta(\lambda)\f$ (measured with Wang-Landau updating during equilibration)
flattens the \f$\lambda\f$ histogram so that insertions and deletions become
possible even in dense systems.

Steps:

- select a random box,
- select a random component,
- draw a random change \f$\Delta\lambda\f$ of the coupling parameter of the fractional
  molecule (the maximum change is tuned to 50% acceptance); three cases arise:
- if \f$\lambda + \Delta\lambda\f$ stays within \f$[0,1]\f$ — **\f$\lambda\f$-change**: only the scaling of
  the fractional molecule changes; compute \f$\Delta U\f$ and accept with the biased
  Metropolis rule,
- if \f$\lambda + \Delta\lambda > 1\f$ — **insertion**: the fractional molecule becomes a fully
  coupled integer molecule (\f$\lambda \rightarrow 1\f$), and a new fractional molecule is
  inserted at a random position with the remainder \f$\lambda_\mathbf{n} = \lambda + \Delta\lambda - 1\f$,
- if \f$\lambda + \Delta\lambda < 0\f$ — **deletion**: the current fractional molecule is removed
  (\f$\lambda \rightarrow 0\f$), and a randomly chosen integer molecule of the same component
  becomes the new fractional molecule with \f$\lambda_\mathbf{n} = \lambda + \Delta\lambda + 1\f$,
- accept or reject with the appropriate rule below.

Acceptance rules (\f$\Delta\eta = \eta(\lambda_\mathbf{n}) - \eta(\lambda_\mathbf{o})\f$):

\f[
\text{acc}_{\lambda} = \min\left(1, e^{-\beta \Delta U_\mathrm{full} + \Delta\eta}\right),
\qquad
\text{acc}_\text{ins} = \min\left(1, B_{N+1,N}\frac{\beta f V}{N+1}\,
   e^{-\beta \Delta U_\mathrm{full} + \Delta\eta}\right),
\qquad
\text{acc}_\text{del} = \min\left(1, B_{N-1,N}\frac{N}{\beta f V}\,
   e^{-\beta \Delta U_\mathrm{full} + \Delta\eta}\right)
\f]

Useful for: open-ensemble simulations of dense phases where direct insertions
essentially never succeed: high-loading adsorption, liquids, ionic liquids. As
a by-product the chemical potential is obtained directly from the \f$\lambda\f$
histogram.

Reference: W. Shi and E.J. Maginn, *Continuous Fractional Component Monte
Carlo: An Adaptive Biasing Method for Open System Atomistic Simulations*,
J. Chem. Theory Comput. **3**, 1451-1463 (2007).
<https://doi.org/10.1021/ct7000039>

### Swap (CB/CFCMC) <a name="swap-cbcfcmc"></a>

Keyword: `"CFCMC_CBMC_SwapProbability"` (component move)

<!-- figure of the move: swap-cbcfcmc -->
\image html mc_move_swap-cbcfcmc.png "As the CFCMC swap, with the fractional molecule grown and retraced with trial positions (dashed)." width=530px
\image latex mc_move_swap-cbcfcmc.png "As the CFCMC swap, with the fractional molecule grown and retraced with trial positions (dashed)." width=9.0cm

The picture is that of the CFCMC swap: a hatched fractional molecule and its \f$\lambda\f$ axis. The difference is
at the two ends of the axis, where a fractional molecule is created or removed: this is done with CBMC, and the
thin dashed circles are the trial positions of that growth or retrace.
<!-- end of the figure of the move -->

Hybrid of CBMC and CFCMC: the insertion/deletion of the fractional molecule is
performed with configurational-bias growth (multiple trial positions and
orientations), while the coupling strength is still changed gradually through
\f$\lambda\f$. This combines the orientational/conformational pre-sampling of CBMC
with the smooth coupling of CFCMC.

Steps:

- select a random box,
- select a random component,
- draw a random change \f$\Delta\lambda\f$ of the coupling parameter of the fractional
  molecule; three cases arise:
- if \f$\lambda + \Delta\lambda\f$ stays within \f$[0,1]\f$ — **\f$\lambda\f$-change**: rescale the
  interactions of the fractional molecule and compute \f$\Delta U\f$,
- if \f$\lambda + \Delta\lambda > 1\f$ — **insertion**: the fractional molecule becomes a fully
  coupled integer molecule (\f$\lambda \rightarrow 1\f$), and a new fractional molecule with
  \f$\lambda_\mathbf{n} = \lambda + \Delta\lambda - 1\f$ is grown with CBMC (multiple trial positions and
  orientations), accumulating the Rosenbluth weight \f$W(\mathbf{n})\f$,
- if \f$\lambda + \Delta\lambda < 0\f$ — **deletion**: the fractional molecule is retraced with
  CBMC (Rosenbluth weight \f$W(\mathbf{o})\f$) and removed, and a randomly selected
  integer molecule becomes the new fractional molecule with
  \f$\lambda_\mathbf{n} = \lambda + \Delta\lambda + 1\f$,
- accept or reject.

Acceptance rules (\f$\Delta\eta = \eta(\lambda_\mathbf{n}) - \eta(\lambda_\mathbf{o})\f$):

\f[
\text{acc}_{\lambda} = \min\left(1, e^{-\beta \Delta U_\mathrm{full} + \Delta\eta}\right)
\f]

\f[
\text{acc}_\text{ins} = \min\left(1, B_{N+1,N}\frac{\beta f V}{N+1}\,
   \frac{W(\mathbf{n})}{W^\text{IG}}\,
   e^{-\beta \Delta U + \Delta\eta}\right),
\qquad
\text{acc}_\text{del} = \min\left(1, B_{N-1,N}\frac{N}{\beta f V}\,
   \frac{W^\text{IG}}{W(\mathbf{o})}\,
   e^{-\beta \Delta U + \Delta\eta}\right)
\f]

For this CB/CFCMC move the correction exponent includes polarization
explicitly when enabled. Insertion includes the grown fractional molecule's
self polarization and, unless intermolecular polarization is omitted, the
field/energy change on all existing molecules. Deletion includes the removed
fractional's stored-field self term and the neighbor-field change; lambda
changes include the corresponding neighbor polarization change. These field
updates are committed only on acceptance.

Useful for: open-ensemble simulations of *flexible* molecules in dense phases
(long alkanes at high loading, chain molecules in liquids), where both the
conformational bias and the gradual coupling are needed.

Reference: A. Torres-Knoop, S.P. Balaji, T.J.H. Vlugt, and D. Dubbeldam, *A
Comparison of Advanced Monte Carlo Methods for Open Systems: CFCMC vs CBMC*,
J. Chem. Theory Comput. **10**, 942-952 (2014).
<https://doi.org/10.1021/ct4009766>

### Pair swap (conventional) <a name="pair-swap-conventional"></a>

Keyword: `"PairSwapConventionalProbability"` (component move), together with
the pair-partner component and `"MaximumPairDistance"` \f$R_\text{max}\f$

<!-- figure of the move: pair-swap-conventional -->
\image html mc_move_pair-swap-conventional.png "A pair of molecules is inserted or deleted together; the second is placed within R_max of the first." width=530px
\image latex mc_move_pair-swap-conventional.png "A pair of molecules is inserted or deleted together; the second is placed within R_max of the first." width=9.0cm

The two ions stand for the selected component (blue) and its partner component (orange), which are inserted or
deleted together. The first molecule is placed at a random position; the dashed circle is the sphere of radius
\f$R_\text{max}\f$ around it, and the second molecule is placed uniformly inside this sphere. A deletion removes
a pair whose distance is within \f$R_\text{max}\f$.
<!-- end of the figure of the move -->

Inserts or deletes a *pair* of molecules (the selected component \f$A\f$ together
with its defined partner component \f$B\f$) in a single move. The first molecule
is placed at a random position; the second molecule is placed with its first
bead uniformly inside a sphere of radius \f$R_\text{max}\f$ around the first bead of
molecule \f$A\f$ (the distance is drawn as \f$r = R_\text{max}\sqrt[3]{u}\f$, uniform in
the sphere volume). Keeping the pair together at insertion is essential for
oppositely charged species.

\f$R_\text{max}\f$ may not exceed half the smallest perpendicular width of the
box: a wider sphere overlaps its own periodic images, and the insertion would
then propose partners the deletion counts once. The input is refused
otherwise, and the volume moves reject a trial box narrower than
\f$2R_\text{max}\f$ (see [volume change](#volume-change)), so the box of a run
with pair moves keeps that width. A partner component belongs to one pair:
two salts that share an ion (NaCl and KCl) each take a component of their own
for it, the same molecule defined twice.

The component of the pair with the lower index performs the move: the
probability, `"PairComponent"` and `"MaximumPairDistance"` belong there. This
holds for all four pair-swap moves. Named on both components it is still one
pair; named on the second one alone it would do nothing, and the input is
refused. The two components are one species of the bulk fluid, the salt: both
carry its mole fraction, which counts once in the sum of the mole fractions.

Steps:

- select a random box,
- select a random component \f$A\f$ (the pair partner \f$B\f$ is defined in the
  input),
- reject unless the partner is valid, \f$A\f$ is the lower-index member of the
  pair, and \f$R_\text{max}>0\f$,
- with 50% probability attempt a pair insertion, otherwise a pair deletion,
- insertion: grow molecule \f$A\f$ at a random position; draw a distance
  \f$r = R_\text{max}\sqrt[3]{u}\f$ and a random direction on the unit sphere, and grow
  molecule \f$B\f$ with its first bead at that position,
- deletion: select an integer \f$A\f$ uniformly; form the list of all integer
  \f$B\f$ molecules whose starting bead is within \f$R_\text{max}\f$, reject if the
  list is empty, and choose \f$B\f$ uniformly from that list; first retrace
  molecule \f$B\f$ with \f$A\f$ present, then exclude \f$B\f$ and retrace
  molecule \f$A\f$ without \f$B\f$ in its background,
- compute the energy differences and accept or reject.

Order of growth and retracing: the two molecules are grown one after the other
in a *fixed* order — always molecule \f$A\f$ first (against the existing system),
then molecule \f$B\f$ in the presence of the trial configuration of \f$A\f$. The
retrace at deletion uses the reverse order and matching *nested*
environments: first molecule \f$B\f$ is retraced with molecule \f$A\f$ present
in the background, then \f$B\f$ is excluded and molecule \f$A\f$ is retraced
without \f$B\f$. Each molecule thus sees exactly the same environment in the
forward growth and reverse retrace, as required by detailed balance.

Acceptance rules:

\f[
\text{acc}_\text{ins} = \min\left(1,
   B_{N_A+1,N_A}\frac{\beta f_A V}{N_A+1}\,\frac{\beta f_B V_s}{k_\mathbf{n}}\,
   \frac{W_A(\mathbf{n})}{W_A^\text{IG}}\,\frac{W_B(\mathbf{n})}{W_B^\text{IG}}\,
   e^{-\beta \Delta U_\mathrm{corr}}\right)
\f]

\f[
\text{acc}_\text{del} = \min\left(1,
   B_{N_A-1,N_A}\frac{N_A}{\beta f_A V}\,\frac{k_\mathbf{o}}{\beta f_B V_s}\,
   \frac{W_A^\text{IG}}{W_A(\mathbf{o})}\,\frac{W_B^\text{IG}}{W_B(\mathbf{o})}\,
   e^{-\beta \Delta U_\mathrm{corr}}\right)
\f]

One factor \f$\beta f V\f$ appears per molecule: the box volume \f$V\f$ for
molecule \f$A\f$ (placed anywhere in the box) and the sphere volume
\f$V_s = \tfrac{4}{3}\pi R_\text{max}^3\f$ for molecule \f$B\f$ (confined to
the pair sphere) — the same structure as in the group swap moves.
\f$k_\mathbf{o}\f$ is the number of integer \f$B\f$ molecules
within \f$R_\text{max}\f$ of the selected old \f$A\f$ before deletion.
\f$k_\mathbf{n}\f$ is the corresponding count in the proposed state after
insertion, including the inserted \f$B\f$ and any pre-existing integer \f$B\f$
neighbors of the inserted \f$A\f$. Both counts use starting-bead distances
after applying the simulation box's minimum-image convention. Deletion chooses
uniformly among the \f$k_\mathbf{o}\f$ eligible partners. Conventional insertion
is uniform in the sphere volume, so its radial Jacobian correction is one. The
implementation nevertheless uses sequential configured
growth/retrace and the displayed Rosenbluth ratios; its
\f$\Delta U_\mathrm{corr}\f$ is the Ewald/tail/polarization correction outside
those weights.

Useful for: systems where single-molecule swaps would break a constraint that
must hold at all times, most notably charge neutrality when inserting ionic
species (salt ion pairs, charged adsorbates with counter-ions).

Reference: G. Orkoulas and A.Z. Panagiotopoulos, *Free energy and phase
equilibria for the restricted primitive model of ionic fluids from Monte Carlo
simulations*, J. Chem. Phys. **101**, 1452-1459 (1994).
<https://doi.org/10.1063/1.467770>

### Pair swap (CBMC) <a name="pair-swap-cbmc"></a>

Keyword: `"PairSwapProbability"` (component move)

<!-- figure of the move: pair-swap-cbmc -->
\image html mc_move_pair-swap-cbmc.png "The pair is inserted or deleted together, each molecule from several trial positions (dashed)." width=530px
\image latex mc_move_pair-swap-cbmc.png "The pair is inserted or deleted together, each molecule from several trial positions (dashed)." width=9.0cm

The pair is placed as in the conventional pair swap, inside the sphere of radius \f$R_\text{max}\f$ (dashed
circle), but both molecules are grown with CBMC: the thin dashed circles in the colour of each molecule are its
trial positions that were not chosen.
<!-- end of the figure of the move -->

The configurational-bias variant of the pair swap: both molecules of the pair
are grown with CBMC (multiple trial positions and orientations). The pair
distance is drawn uniformly in \f$r \in [0, R_\text{max}]\f$, which introduces an
explicit distance-bias factor \f$b(r) = 3r^2/R_\text{max}^2\f$ in the acceptance rule
(the reverse of the \f$r^2\f$ volume element of the spherical shell).

Steps:

- select a random box,
- select a random component \f$A\f$ (the pair partner \f$B\f$ is defined in the
  input),
- reject unless the partner is valid, \f$A\f$ is the lower-index member of the
  pair, and \f$R_\text{max}>0\f$,
- with 50% probability attempt a pair insertion, otherwise a pair deletion,
- insertion: grow molecule \f$A\f$ with CBMC at a random position; draw
  \f$r = R_\text{max}\, u\f$ and a random direction, and grow molecule \f$B\f$ with CBMC
  with its first bead fixed at that position,
- deletion: select an integer \f$A\f$ uniformly; choose uniformly among all
  \f$k\f$ integer \f$B\f$ molecules whose starting bead lies within
  \f$R_\text{max}\f$ — reject if \f$k=0\f$;
  first retrace molecule \f$B\f$, keeping its first bead fixed at its old
  position and including molecule \f$A\f$ in the CBMC background; then exclude
  molecule \f$B\f$ and retrace molecule \f$A\f$ without \f$B\f$ in its background,
- accept or reject.

The retrace order is the reverse of the growth order:
\f[
  \text{growth: } A \longrightarrow B\text{ with }A,
  \qquad
  \text{retrace: } B\text{ with }A \longrightarrow A\text{ without }B.
\f]
These nested backgrounds ensure that each Rosenbluth weight is evaluated in
the same environment in the forward and reverse moves, as required by
detailed balance. The interaction between \f$A\f$ and \f$B\f$ enters exactly once,
through the growth or retrace weight of molecule \f$B\f$.

Acceptance rules:

\f[
\text{acc}_\text{ins} = \min\left(1,
   B_{N_A+1,N_A}\frac{\beta f_A V}{N_A+1}\,\frac{\beta f_B V_s}{k_\mathbf{n}}\;
   \frac{3 r^2}{R_\text{max}^2}\;
   \frac{W_A(\mathbf{n})}{W_A^\text{IG}}\,\frac{W_B(\mathbf{n})}{W_B^\text{IG}}\,
   e^{-\beta \Delta U_\mathrm{corr}}\right)
\f]

\f[
\text{acc}_\text{del} = \min\left(1,
   B_{N_A-1,N_A}\frac{N_A}{\beta f_A V}\,\frac{k_\mathbf{o}}{\beta f_B V_s}\;
   \frac{R_\text{max}^2}{3 r^2}\;
   \frac{W_A^\text{IG}}{W_A(\mathbf{o})}\,\frac{W_B^\text{IG}}{W_B(\mathbf{o})}\,
   e^{-\beta \Delta U_\mathrm{corr}}\right)
\f]

The definitions of \f$V_s\f$, \f$k_\mathbf{o}\f$, \f$k_\mathbf{n}\f$,
minimum-image distance, and uniform reverse partner choice are identical to
the conventional pair move; the extra factor \f$3r^2/R_\text{max}^2\f$ is the
radial-proposal bias of the uniform-in-\f$r\f$ placement. Both direct pair variants retrace \f$B\f$ first with \f$A\f$ present,
then retrace \f$A\f$ with the pair excluded.

Useful for: pair insertions of *flexible* charged species (e.g. molecular ions
with several beads) where the conventional pair placement has too low an
acceptance.

Reference: G. Orkoulas and A.Z. Panagiotopoulos, J. Chem. Phys. **101**,
1452-1459 (1994). <https://doi.org/10.1063/1.467770>

### Pair swap (CFCMC) <a name="pair-swap-cfcmc"></a>

Keyword: `"CFCMC_PairSwapProbability"` (component move)

<!-- figure of the move: pair-swap-cfcmc -->
\image html mc_move_pair-swap-cfcmc.png "A fractional pair (hatched) shares one lambda, so that both molecules appear and disappear together." width=530px
\image latex mc_move_pair-swap-cfcmc.png "A fractional pair (hatched) shares one lambda, so that both molecules appear and disappear together." width=9.0cm

Both molecules of the pair are fractional (hatched) and share the single coupling parameter \f$\lambda\f$ of the
axis under the box, so they are coupled and decoupled together. Past the right end of the axis the fractional pair
becomes whole and a new fractional pair is inserted, the second molecule within \f$R_\text{max}\f$ of the first
(dashed circle); past the left end the fractional pair is removed and a whole pair becomes fractional.
<!-- end of the figure of the move -->

The CFCMC variant of the pair swap: the pair of fractional molecules (one of
component \f$A\f$, one of component \f$B\f$) is coupled through a *single, common*
coupling parameter \f$\lambda\f$, so both molecules appear and disappear together and
the system stays charge neutral at every value of \f$\lambda\f$.
The insertion endpoint uses the same distance-biased placement as the direct
pair moves: the new fractional molecule of \f$B\f$ is placed uniformly inside
the sphere of radius \f$R_\text{max}\f$ around the new fractional molecule of
\f$A\f$ (volume \f$V_s = \tfrac{4}{3}\pi R_\text{max}^3\f$). Its reverse is the
removal of the fractional pair at the deletion endpoint, which is therefore
rejected when the fractional pair has drifted further apart than
\f$R_\text{max}\f$. The selection of the integer pair that becomes the new
fractional pair at deletion is uniform and unconstrained; its reverse, turning
the fractional pair integer at insertion, is proposable for any separation, so
the insertion crossing is never blocked by the positions of the freely
diffusing fractional molecules (each accepted insertion re-pairs the fractional
molecules inside the sphere).

Steps:

- select a random box,
- select a random component \f$A\f$ (the pair partner \f$B\f$ is defined in the
  input),
- reject unless the partner exists and has a strictly higher component index
  than \f$A\f$,
- draw a random change \f$\Delta\lambda\f$ of the common coupling parameter; three cases
  arise:
- if \f$\lambda + \Delta\lambda\f$ stays within \f$[0,1]\f$ — **\f$\lambda\f$-change**: rescale both
  fractional molecules simultaneously,
- if \f$\lambda + \Delta\lambda > 1\f$ — **pair insertion**: both fractional molecules
  become integer molecules (at any separation) and a new fractional pair is
  inserted with \f$\lambda_\mathbf{n} = \lambda + \Delta\lambda - 1\f$: molecule
  \f$A\f$ at a random position, molecule \f$B\f$ uniformly inside the sphere
  around it (\f$r = R_\text{max}\sqrt[3]{u}\f$, uniform in the sphere volume),
- if \f$\lambda + \Delta\lambda < 0\f$ — **pair deletion**: reject when the fractional
  pair is separated by more than \f$R_\text{max}\f$ (the reverse insertion could
  not regenerate it); otherwise the fractional pair is removed, and a uniformly
  selected integer molecule of \f$A\f$ and a uniformly selected integer molecule
  of \f$B\f$ become the new fractional pair with
  \f$\lambda_\mathbf{n} = \lambda + \Delta\lambda + 1\f$,
- accept or reject.

Acceptance rules (\f$\Delta\eta = \eta(\lambda_\mathbf{n}) - \eta(\lambda_\mathbf{o})\f$):

\f[
\text{acc}_{\lambda} = \min\left(1, e^{-\beta \Delta U + \Delta\eta}\right)
\f]

\f[
\text{acc}_\text{ins} = \min\left(1,
   B_{N_A+1,N_A}\frac{\beta f_A V}{N_A+1}\,\frac{\beta f_B V_s}{N_B+1}\,
   e^{-\beta \Delta U + \Delta\eta}\right),
\qquad
\text{acc}_\text{del} = \min\left(1,
   B_{N_A-1,N_A}\frac{N_A}{\beta f_A V}\,\frac{N_B}{\beta f_B V_s}\,
   e^{-\beta \Delta U + \Delta\eta}\right)
\f]

For all three branches, \f$\Delta U\f$ includes the enabled polarization
change as well as the real-space, reciprocal-Ewald, and tail contributions.

Useful for: open-ensemble simulations of ionic species in dense phases (salts
in liquids, ionic adsorbates at high loading) where both charge neutrality and
gradual coupling are required.

References: W. Shi and E.J. Maginn, J. Chem. Theory Comput. **3**, 1451-1463
(2007). <https://doi.org/10.1021/ct7000039>; G. Orkoulas and A.Z.
Panagiotopoulos, J. Chem. Phys. **101**, 1452-1459 (1994).
<https://doi.org/10.1063/1.467770>

### Pair swap (CB/CFCMC) <a name="pair-swap-cbcfcmc"></a>

Keyword: `"CFCMC_CBMC_PairSwapProbability"` (component move)

<!-- figure of the move: pair-swap-cbcfcmc -->
\image html mc_move_pair-swap-cbcfcmc.png "As the CFCMC pair swap, with the fractional pair grown and retraced with trial positions (dashed)." width=530px
\image latex mc_move_pair-swap-cbcfcmc.png "As the CFCMC pair swap, with the fractional pair grown and retraced with trial positions (dashed)." width=9.0cm

The picture is that of the CFCMC pair swap, with a hatched fractional pair that shares one \f$\lambda\f$. Where a
fractional pair is created or removed, at the ends of the axis, the molecules are grown or retraced with CBMC; the
thin dashed circles are the trial positions.
<!-- end of the figure of the move -->

The CFCMC pair swap with configurational-bias growth: in the pair-insertion
and pair-deletion branches the fractional molecules are grown/retraced with
CBMC, adding the Rosenbluth-weight ratios of both molecules to the acceptance
rules. The insertion endpoint uses the same distance-biased placement as the
direct CBMC pair move: the new fractional molecule of \f$B\f$ is grown with its
first bead at a distance \f$r = R_\text{max}\, u\f$ (uniform in \f$r\f$, giving
the radial bias \f$3r^2/R_\text{max}^2\f$) from the first bead of the new
fractional molecule of \f$A\f$. Its reverse is the removal of the fractional
pair at the deletion endpoint, which is therefore rejected when the fractional
pair has drifted further apart than \f$R_\text{max}\f$. The selection of the
integer pair that becomes the new fractional pair at deletion is uniform and
unconstrained; its reverse, turning the fractional pair integer at insertion,
is proposable for any separation, so the insertion crossing is never blocked by
the positions of the freely diffusing fractional molecules.

Steps:

- select a random box,
- select a random component \f$A\f$ (the pair partner \f$B\f$ is defined in the
  input),
- reject unless the partner exists and has a strictly higher component index
  than \f$A\f$,
- draw a random change \f$\Delta\lambda\f$ of the common coupling parameter of the
  fractional pair; three cases arise:
- if \f$\lambda + \Delta\lambda\f$ stays within \f$[0,1]\f$ — **\f$\lambda\f$-change**: rescale both
  fractional molecules simultaneously and compute \f$\Delta U\f$,
- if \f$\lambda + \Delta\lambda > 1\f$ — **pair insertion**: both fractional molecules
  become fully coupled integer molecules (\f$\lambda \rightarrow 1\f$, at any
  separation); grow the new fractional molecule \f$A\f$ first, then grow
  fractional molecule \f$B\f$ with its first bead fixed at
  \f$r = R_\text{max}\, u\f$ from \f$A\f$ and with \f$A\f$ present in its CBMC
  background (Rosenbluth weights \f$W_A(\mathbf{n})\f$ and
  \f$W_B(\mathbf{n})\f$), with
  \f$\lambda_\mathbf{n} = \lambda + \Delta\lambda - 1\f$,
- if \f$\lambda + \Delta\lambda < 0\f$ — **pair deletion**: reject when the fractional
  pair is separated by \f$r > R_\text{max}\f$ (the reverse insertion could not
  regenerate it); otherwise first retrace fractional molecule \f$B\f$ with its
  first bead fixed and \f$A\f$ present in its CBMC background, then exclude
  \f$B\f$ and retrace fractional molecule \f$A\f$ without \f$B\f$ in its
  background (Rosenbluth weights \f$W_B(\mathbf{o})\f$ and
  \f$W_A(\mathbf{o})\f$); remove the old fractional pair, and make a uniformly
  selected integer molecule of \f$A\f$ and a uniformly selected integer molecule
  of \f$B\f$ the new fractional pair with
  \f$\lambda_\mathbf{n} = \lambda + \Delta\lambda + 1\f$,
- accept or reject.

The retrace order is therefore the reverse of the growth order:
\f[
  \text{growth: } A \longrightarrow B\text{ with }A,
  \qquad
  \text{retrace: } B\text{ with }A \longrightarrow A\text{ without }B.
\f]
These nested backgrounds ensure that each Rosenbluth weight is computed in
the same environment in the forward and reverse moves, as required by
detailed balance. The intra-pair interaction enters exactly once, through the
growth or retrace weight of molecule \f$B\f$.

Acceptance rules (\f$\Delta\eta = \eta(\lambda_\mathbf{n}) - \eta(\lambda_\mathbf{o})\f$):

\f[
\text{acc}_{\lambda} = \min\left(1, e^{-\beta \Delta U + \Delta\eta}\right)
\f]

\f[
\text{acc}_\text{ins} = \min\left(1,
   B_{N_A+1,N_A}\frac{\beta f_A V}{N_A+1}\,
   \frac{\beta f_B V_s}{N_B+1}\frac{3r_\mathbf{n}^2}{R_\text{max}^2}\,
   \frac{W_A(\mathbf{n})}{W_A^\text{IG}}\,\frac{W_B(\mathbf{n})}{W_B^\text{IG}}\,
   e^{-\beta \Delta U + \Delta\eta}\right)
\f]

\f[
\text{acc}_\text{del} = \min\left(1,
   B_{N_A-1,N_A}\frac{N_A}{\beta f_A V}\,
   \frac{N_B}{\beta f_B V_s}\frac{R_\text{max}^2}{3r_\mathbf{o}^2}\,
   \frac{W_A^\text{IG}}{W_A(\mathbf{o})}\,\frac{W_B^\text{IG}}{W_B(\mathbf{o})}\,
   e^{-\beta \Delta U + \Delta\eta}\right)
\f]

Here \f$r_\mathbf{n}\f$ is the drawn first-bead distance of the newly grown
fractional pair and \f$r_\mathbf{o}\f$ the first-bead separation of the removed
fractional pair.

The pair CB/CFCMC correction includes enabled polarization: both grown/removed
fractional molecules' self terms, their mutual field contribution, and (when
intermolecular polarization is active) the field-energy change on every
remaining molecule. Lambda changes update the neighbor polarization
contribution of both fractionals; stored fields change only after acceptance.

Useful for: flexible ionic species in dense phases, combining charge-neutral
pair transfer, gradual coupling, and conformational biasing.

References: A. Torres-Knoop, S.P. Balaji, T.J.H. Vlugt, and D. Dubbeldam,
J. Chem. Theory Comput. **10**, 942-952 (2014).
<https://doi.org/10.1021/ct4009766>; W. Shi and E.J. Maginn, J. Chem. Theory
Comput. **3**, 1451-1463 (2007). <https://doi.org/10.1021/ct7000039>

### Group swap (conventional) <a name="group-swap-conventional"></a>

Keyword: `"GroupSwapConventionalProbability"` (component move), together with
the group definition `"GroupComponents"` (a list of component ids, repetitions
allowed) and `"MaximumGroupDistance"` \f$R_\text{max}\f$

<!-- figure of the move: group-swap-conventional -->
\image html mc_move_group-swap-conventional.png "A group of molecules is inserted or deleted together; the satellites are placed within R_max of the central molecule." width=530px
\image latex mc_move_group-swap-conventional.png "A group of molecules is inserted or deleted together; the satellites are placed within R_max of the central molecule." width=9.0cm

The central molecule (blue) and its satellites (orange) form the group that is inserted or deleted as a whole; a
divalent ion with two counter-ions is drawn as an example. The central molecule is placed at a random position and
every satellite uniformly inside the sphere of radius \f$R_\text{max}\f$ around it (dashed circle).
<!-- end of the figure of the move -->

As for the pair swap, \f$R_\text{max}\f$ may not exceed half the smallest
perpendicular width of the box, and the volume moves reject a trial box
narrower than \f$2R_\text{max}\f$.

The generalization of the pair swap to a *group* of molecules: one molecule of
the selected (central) component \f$0\f$ plus the satellite molecules listed in
`"GroupComponents"` are inserted or deleted in a single move. The central
molecule is placed at a random position in the box; every satellite is grown
one after the other with its starting bead uniformly inside the sphere of
volume \f$V_s = \tfrac{4}{3}\pi R_\text{max}^3\f$ around the central starting
bead (the distance is drawn as \f$r = R_\text{max}\sqrt[3]{u}\f$). Intended for
inserting a group of charged ions that is overall neutral, e.g. Ca\f$^{2+}\f$
with `"GroupComponents"` set to two Cl\f$^-\f$ entries for CaCl\f$_2\f$.

Steps:

- select a random box and a random component (the group is defined on the
  central component in the input),
- reject unless `"GroupComponents"` is non-empty and \f$R_\text{max}>0\f$,
- with 50% probability attempt a group insertion, otherwise a group deletion,
- insertion: grow the central molecule at a random position; for every
  satellite slot, in the listed order, draw \f$r = R_\text{max}\sqrt[3]{u}\f$ and a
  random direction and grow the satellite with its starting bead at that
  position, in a background that already contains the previously grown group
  members,
- deletion: select an integer central molecule uniformly; for every satellite
  slot, in the listed order, choose a partner uniformly among the \f$k_t\f$
  integer molecules of the slot's component whose starting bead lies within
  \f$R_\text{max}\f$ of the central starting bead (excluding the central
  molecule itself and the satellites selected in earlier slots) — reject if
  any slot has no candidate; retrace all group members against the same nested
  backgrounds as the insertion,
- compute the energy differences and accept or reject.

Order of growth and retracing: the group members are grown one after the
other in a *fixed* order — the central molecule first (against the existing
system), then each satellite in the listed order, each in the presence of the
previously grown group members. The retrace at deletion uses exactly the same
nested environments, so every intra-group interaction enters exactly once and
each molecule sees the same environment in the forward and reverse moves, as
required by detailed balance.

Acceptance rules (product over the satellite slots \f$t = 0, 1, \ldots\f$;
\f$c(t)\f$ is the component of slot \f$t\f$):

\f[
\text{acc}_\text{ins} = \min\left(1,
   B_{N_0+1,N_0}\,\frac{\beta f_0 V}{N_0(\mathbf{n})}\,
   \frac{W_0(\mathbf{n})}{W_0^\text{IG}}\,
   \prod_t \frac{\beta f_{c(t)} V_s}{k_t(\mathbf{n})}\,
   \frac{W_{c(t)}(\mathbf{n})}{W_{c(t)}^\text{IG}}\;
   e^{-\beta \Delta U_\mathrm{corr}}\right)
\f]

\f[
\text{acc}_\text{del} = \min\left(1,
   B_{N_0-1,N_0}\,\frac{N_0}{\beta f_0 V}\,
   \frac{W_0^\text{IG}}{W_0(\mathbf{o})}\,
   \prod_t \frac{k_t(\mathbf{o})}{\beta f_{c(t)} V_s}\,
   \frac{W_{c(t)}^\text{IG}}{W_{c(t)}(\mathbf{o})}\;
   e^{-\beta \Delta U_\mathrm{corr}}\right)
\f]

Here \f$N_0(\mathbf{n})\f$ is the number of integer molecules of the central
component in the inserted state (including any satellites of the same
component), and \f$k_t\f$ is the number of eligible deletion candidates of
slot \f$t\f$ — the in-range integer molecules of the slot's component,
excluding the central molecule and the satellites already selected in earlier
slots. All distances use starting beads and the minimum-image convention. The
generation multiplicity of identical satellites cancels exactly against the
reverse-selection multiplicity, so no factorials appear. One box-volume
factor \f$V\f$ enters for the central molecule and one sphere-volume factor
\f$V_s\f$ per satellite, because the satellites are confined to the group
sphere; this makes the acceptance ratio dimensionless for any group size.
\f$\Delta U_\mathrm{corr}\f$ collects the Ewald, tail-correction, and
polarization energies outside the growth/retrace weights, all evaluated
sequentially against the same accumulated backgrounds.

Useful for: open-ensemble simulations of salts that dissociate into more than
two ions (CaCl\f$_2\f$, Na\f$_2\f$SO\f$_4\f$, ...), or any constraint that
requires a fixed stoichiometric group of molecules to be inserted or deleted
together to preserve overall charge neutrality.

Reference: G. Orkoulas and A.Z. Panagiotopoulos, J. Chem. Phys. **101**,
1452-1459 (1994). <https://doi.org/10.1063/1.467770>

### Group swap (CBMC) <a name="group-swap-cbmc"></a>

Keyword: `"GroupSwapProbability"` (component move)

<!-- figure of the move: group-swap-cbmc -->
\image html mc_move_group-swap-cbmc.png "The group is inserted or deleted together, each member from several trial positions (dashed)." width=530px
\image latex mc_move_group-swap-cbmc.png "The group is inserted or deleted together, each member from several trial positions (dashed)." width=9.0cm

The group is placed as in the conventional group swap, with the satellites inside the sphere of radius
\f$R_\text{max}\f$ (dashed circle), and every member is grown with CBMC: the thin dashed circles are the trial
positions of each member that were not chosen.
<!-- end of the figure of the move -->

The configurational-bias variant of the group swap: all group members are
grown with CBMC (multiple trial positions and orientations) and the satellite
distances are drawn uniformly in \f$r \in [0, R_\text{max}]\f$, which introduces an
explicit distance-bias factor \f$b(r_t) = 3r_t^2/R_\text{max}^2\f$ per satellite
in the acceptance rule (the reverse of the \f$r^2\f$ volume element of the
spherical shell).

The steps, growth/retrace order, and bookkeeping are identical to the
conventional group swap; only the radial proposal and the CBMC growth differ.

Acceptance rules:

\f[
\text{acc}_\text{ins} = \min\left(1,
   B_{N_0+1,N_0}\,\frac{\beta f_0 V}{N_0(\mathbf{n})}\,
   \frac{W_0(\mathbf{n})}{W_0^\text{IG}}\,
   \prod_t \frac{\beta f_{c(t)} V_s}{k_t(\mathbf{n})}\,
   \frac{3 r_t^2}{R_\text{max}^2}\,
   \frac{W_{c(t)}(\mathbf{n})}{W_{c(t)}^\text{IG}}\;
   e^{-\beta \Delta U_\mathrm{corr}}\right)
\f]

\f[
\text{acc}_\text{del} = \min\left(1,
   B_{N_0-1,N_0}\,\frac{N_0}{\beta f_0 V}\,
   \frac{W_0^\text{IG}}{W_0(\mathbf{o})}\,
   \prod_t \frac{k_t(\mathbf{o})}{\beta f_{c(t)} V_s}\,
   \frac{R_\text{max}^2}{3 r_t^2}\,
   \frac{W_{c(t)}^\text{IG}}{W_{c(t)}(\mathbf{o})}\;
   e^{-\beta \Delta U_\mathrm{corr}}\right)
\f]

The definitions of \f$N_0(\mathbf{n})\f$, \f$k_t\f$, minimum-image distances,
and the sequential candidate selection are identical to the conventional
group move.

Useful for: group insertions of *flexible* charged species (molecular ions
with several beads) where the conventional group placement has too low an
acceptance.

Reference: G. Orkoulas and A.Z. Panagiotopoulos, J. Chem. Phys. **101**,
1452-1459 (1994). <https://doi.org/10.1063/1.467770>

### Group swap (CFCMC) <a name="group-swap-cfcmc"></a>

Keyword: `"CFCMC_GroupSwapProbability"` (component move), together with the
group definition `"GroupComponents"` and `"MaximumGroupDistance"`
\f$R_\text{max}\f$

<!-- figure of the move: group-swap-cfcmc -->
\image html mc_move_group-swap-cfcmc.png "A fractional group (hatched) shares one lambda, so that the whole group appears and disappears together." width=530px
\image latex mc_move_group-swap-cfcmc.png "A fractional group (hatched) shares one lambda, so that the whole group appears and disappears together." width=9.0cm

All members of the group are fractional (hatched) and share the single coupling parameter \f$\lambda\f$ of the
axis under the box. Past the right end of the axis the fractional group becomes whole and a new fractional group
is inserted, the satellites within \f$R_\text{max}\f$ of the central molecule (dashed circle); past the left end
the fractional group is removed and a whole group becomes fractional.
<!-- end of the figure of the move -->

The CFCMC variant of the group swap: the whole group — one fractional
molecule of the central component plus one fractional molecule per entry of
`"GroupComponents"` (\f$K\f$ molecules in total; a component may occur more
than once, e.g. two Cl\f$^-\f$ for CaCl\f$_2\f$) — is coupled through a
*single, common* coupling parameter \f$\lambda\f$, so all members appear and
disappear together and the system stays charge neutral at every value of
\f$\lambda\f$. The insertion endpoint uses the same distance-biased placement
as the direct group moves: each new fractional satellite is placed uniformly
inside the sphere of volume \f$V_s = \tfrac{4}{3}\pi R_\text{max}^3\f$ around
the new fractional central molecule. Its reverse is the removal of the
fractional group at the deletion endpoint, which is therefore rejected when any
fractional satellite has drifted further than \f$R_\text{max}\f$ from the
fractional central molecule. The selection of the integer molecules that become
the new fractional group at deletion is uniform and unconstrained (sequentially
without replacement per component); its reverse, turning the fractional group
integer at insertion, is proposable for any group geometry, so the insertion
crossing is never blocked by the positions of the freely diffusing fractional
molecules (each accepted insertion re-groups the fractional molecules inside
the sphere).

Every group member holds its own fractional-molecule slot, allocated
separately from the slots of the GC-CFCMC swap, the pair CFCMC swaps, and the
CB/CFCMC group swap, so the move can be freely combined with those moves on
the same components. All slots of a group are driven by the group-swap lambda
histogram of the central component (Wang-Landau biased during equilibration,
optionally sampled with `"ThermodynamicIntegration": "CFCMC_GroupSwap"`).

Steps:

- select a random box and a random component (the group is defined on the
  central component in the input),
- reject unless `"GroupComponents"` is non-empty and \f$R_\text{max}>0\f$,
- draw a random change \f$\Delta\lambda\f$ of the common coupling parameter; three
  cases arise:
- if \f$\lambda + \Delta\lambda\f$ stays within \f$[0,1]\f$ — **\f$\lambda\f$-change**:
  rescale all \f$K\f$ fractional molecules simultaneously,
- if \f$\lambda + \Delta\lambda > 1\f$ — **group insertion**: all \f$K\f$
  fractional molecules become integer molecules (at any geometry) and a new
  fractional group is inserted with
  \f$\lambda_\mathbf{n} = \lambda + \Delta\lambda - 1\f$: the central molecule
  at a random position, each satellite uniformly inside the sphere around it
  (\f$r = R_\text{max}\sqrt[3]{u}\f$, uniform in the sphere volume),
- if \f$\lambda + \Delta\lambda < 0\f$ — **group deletion**: reject when any
  fractional satellite is further than \f$R_\text{max}\f$ from the fractional
  central molecule (the reverse insertion could not regenerate it); otherwise
  the fractional group is removed, a uniformly selected integer molecule of
  the central component and, per satellite slot, a uniformly selected integer
  molecule of the slot's component (drawn without replacement, the central
  molecule excluded; reject when none remains) become the new fractional group
  with \f$\lambda_\mathbf{n} = \lambda + \Delta\lambda + 1\f$,
- accept or reject.

Acceptance rules (product over the satellite slots \f$j\f$; \f$c(j)\f$ is the
component of slot \f$j\f$, \f$N_{c(j)}\f$ the number of integer molecules of
that component in the state with the larger molecule count — the (integerized
or selected) central molecule excluded when \f$c(j)\f$ equals the central
component — and \f$t_j\f$ counts earlier slots of the same component;
\f$N_0(\mathbf{n})\f$ counts all integer molecules of the central component in
the inserted state, including integerized group members of the same component;
\f$\Delta\eta = \eta(\lambda_\mathbf{n}) - \eta(\lambda_\mathbf{o})\f$):

\f[
\text{acc}_{\lambda} = \min\left(1, e^{-\beta \Delta U + \Delta\eta}\right)
\f]

\f[
\text{acc}_\text{ins} = \min\left(1,
   B_{N_0+1,N_0}\frac{\beta f_0 V}{N_0(\mathbf{n})}
   \prod_j \frac{\beta f_{c(j)} V_s}{N_{c(j)}-t_j}\;
   e^{-\beta \Delta U + \Delta\eta}\right),
\qquad
\text{acc}_\text{del} = \min\left(1,
   B_{N_0-1,N_0}\frac{N_0}{\beta f_0 V}
   \prod_j \frac{N_{c(j)}-t_j}{\beta f_{c(j)} V_s}\;
   e^{-\beta \Delta U + \Delta\eta}\right)
\f]

For one satellite these rules reduce exactly to the pair CFCMC rules; the
sequential counts \f$N_{c(j)}-t_j\f$ keep detailed balance when a component
occurs more than once in the group. For all three branches, \f$\Delta U\f$
includes the enabled polarization change as well as the real-space,
reciprocal-Ewald, and tail contributions, evaluated sequentially against the
same accumulated backgrounds in the forward and reverse moves.

Useful for: open-ensemble simulations of salts that dissociate into more than
two ions (CaCl\f$_2\f$, Na\f$_2\f$SO\f$_4\f$, ...) in dense phases, where both
charge neutrality and gradual coupling are required.

References: W. Shi and E.J. Maginn, J. Chem. Theory Comput. **3**, 1451-1463
(2007). <https://doi.org/10.1021/ct7000039>; G. Orkoulas and A.Z.
Panagiotopoulos, J. Chem. Phys. **101**, 1452-1459 (1994).
<https://doi.org/10.1063/1.467770>

### Group swap (CB/CFCMC) <a name="group-swap-cbcfcmc"></a>

Keyword: `"CFCMC_CBMC_GroupSwapProbability"` (component move), together with
the group definition `"GroupComponents"` and `"MaximumGroupDistance"`
\f$R_\text{max}\f$

<!-- figure of the move: group-swap-cbcfcmc -->
\image html mc_move_group-swap-cbcfcmc.png "As the CFCMC group swap, with the fractional group grown and retraced with trial positions (dashed)." width=530px
\image latex mc_move_group-swap-cbcfcmc.png "As the CFCMC group swap, with the fractional group grown and retraced with trial positions (dashed)." width=9.0cm

The picture is that of the CFCMC group swap, with a hatched fractional group that shares one \f$\lambda\f$. Where
a fractional group is created or removed, at the ends of the axis, its members are grown or retraced with CBMC;
the thin dashed circles are the trial positions.
<!-- end of the figure of the move -->

The CFCMC group swap with configurational-bias growth: in the group-insertion
and group-deletion branches the fractional molecules are grown/retraced with
CBMC, adding the Rosenbluth-weight ratio of every group member to the
acceptance rules. Like the direct CBMC group move, each new fractional
satellite is grown with its first bead at a distance
\f$r = R_\text{max}\, u\f$ (uniform in \f$r\f$, giving the radial bias
\f$3r^2/R_\text{max}^2\f$) from the first bead of the new fractional central
molecule. Its fractional-molecule slots are again separate (driven by their
own lambda histogram, `"ThermodynamicIntegration": "CFCMC_CBMC_GroupSwap"`),
so the move can be combined with the conventional CFCMC group swap and the
direct group moves on the same components.

The three branches, the deletion-endpoint distance check, and the uniform
reverse selections are those of the CFCMC group swap. The group members are
grown one after the other in a
fixed order — the central molecule first (free first bead), then each
satellite in the listed order (fixed first bead), each in a background that
already contains the previously grown group members; the retrace at deletion
uses exactly the same nested environments in reverse order, so every
intra-group interaction enters exactly once, as required by detailed balance.

Acceptance rules (notation as for the CFCMC group swap; \f$r_j\f$ is the
first-bead distance of slot \f$j\f$'s satellite from the central molecule in
the newly grown fractional group at insertion, or in the removed fractional
group at deletion):

\f[
\text{acc}_{\lambda} = \min\left(1, e^{-\beta \Delta U + \Delta\eta}\right)
\f]

\f[
\text{acc}_\text{ins} = \min\left(1,
   B_{N_0+1,N_0}\frac{\beta f_0 V}{N_0(\mathbf{n})}
   \frac{W_0(\mathbf{n})}{W_0^\text{IG}}
   \prod_j \frac{\beta f_{c(j)} V_s}{N_{c(j)}-t_j}\frac{3r_j^2}{R_\text{max}^2}\,
   \frac{W_{c(j)}(\mathbf{n})}{W_{c(j)}^\text{IG}}\;
   e^{-\beta \Delta U + \Delta\eta}\right)
\f]

\f[
\text{acc}_\text{del} = \min\left(1,
   B_{N_0-1,N_0}\frac{N_0}{\beta f_0 V}
   \frac{W_0^\text{IG}}{W_0(\mathbf{o})}
   \prod_j \frac{N_{c(j)}-t_j}{\beta f_{c(j)} V_s}\frac{R_\text{max}^2}{3r_j^2}\,
   \frac{W_{c(j)}^\text{IG}}{W_{c(j)}(\mathbf{o})}\;
   e^{-\beta \Delta U + \Delta\eta}\right)
\f]

Here \f$\Delta U\f$ collects the contributions evaluated outside the
growth/retrace weights (dual-cutoff correction, reciprocal Ewald, tail, and
enabled polarization), all evaluated sequentially against the same
accumulated backgrounds.

Useful for: flexible ionic species that dissociate into more than two ions,
combining charge-neutral group transfer, gradual coupling, and conformational
biasing.

References: A. Torres-Knoop, S.P. Balaji, T.J.H. Vlugt, and D. Dubbeldam,
J. Chem. Theory Comput. **10**, 942-952 (2014).
<https://doi.org/10.1021/ct4009766>; W. Shi and E.J. Maginn, J. Chem. Theory
Comput. **3**, 1451-1463 (2007). <https://doi.org/10.1021/ct7000039>

----------------------------------------------------------------------------------

## System moves <a name="system-moves"></a>

### Volume change <a name="volume-change"></a>

Keyword: `"VolumeMoveProbability"` (system move)

<!-- figure of the move: volume-change -->
\image html mc_move_volume-change.png "The box is scaled in all directions (dashed: the old box) and the molecules move with their centres of mass." width=313px
\image latex mc_move_volume-change.png "The box is scaled in all directions (dashed: the old box) and the molecules move with their centres of mass." width=5.3cm

The dashed square is the old box and the solid square the new one; the arrows show that it changes by the same
factor in all directions. Every molecule moves with its centre of mass from the faded to the fully coloured
position and keeps its orientation and internal geometry, so only the distances between molecules change.
<!-- end of the figure of the move -->

Isotropic change of the box volume at constant external pressure — the basic
move of the \f$NpT\f$ ensemble. The volume change is sampled in \f$\ln V\f$. All
adsorbate molecules, rigid or flexible, are translated rigidly by scaling
their center-of-mass position; every intramolecular displacement is preserved.
Framework coordinates are fixed and are not scaled by this move.

Steps:

- select a random box,
- draw a new volume from
  \f$\ln V_\mathbf{n} = \ln V_\mathbf{o} + \Delta_\text{max}\,(2u - 1)\f$ with \f$u\f$ uniform in \f$[0,1)\f$,
- scale the box vectors isotropically by \f$(V_\mathbf{n}/V_\mathbf{o})^{1/3}\f$ and
  rigidly translate each adsorbate so its center of mass follows that scaling,
- recompute the total energy of the scaled configuration,
- accept or reject.

Acceptance rule (for sampling in \f$\ln V\f$):

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1,
  \left(\frac{V_\mathbf{n}}{V_\mathbf{o}}\right)^{N+1}
  e^{-\beta\left[\Delta U + p\,(V_\mathbf{n} - V_\mathbf{o})\right]}\right)
\f]

For this section \f$N\f$ is the number of adsorbate centres of mass the move
scales: every record in the molecule list, including reserved fractional
slots. The integer loading is a different count (the observable); omitting the
scaled fractional COMs from the Jacobian while still translating them breaks
detailed balance.

A trial box is rejected before its energy is computed when half its smallest
perpendicular width is below a fixed cut-off (`"CutOffVDW"`,
`"CutOffCoulomb"`; an automatic cut-off follows the box), or below the
`"MaximumPairDistance"` or `"MaximumGroupDistance"` of a component with a pair
or group swap move: those moves need their partner sphere inside the minimum
image and are not performed in a smaller box. The volume is therefore sampled
above that width only. The same holds for the anisotropic and the Gibbs volume
change.

A volume move is refused together with moves that insert or remove charged
molecules (the swap moves, the Gibbs transfers) when the charge method is one of
the finite-cutoff methods (Wolf, the shifted-force methods, zero dipole) and
`"CutOffCoulomb"` is automatic. Those methods give a molecule a self energy
that depends on the cut-off; the insertions take it off as part of the
ideal-gas reference, while the volume move would weigh its change with the box.
Give `"CutOffCoulomb"` a value.

The volume moves are refused at input for a system with a framework (it is
not scaled) and for a system with an external field on a grid
(`"UseExternalFieldGrid"`, or a field read from a grid file): the grid is laid
out on the starting box and is not rebuilt for a new one. An analytic external
field is allowed; the reported pressure then carries no virial of the field.

Useful for: \f$NpT\f$ simulations of bulk fluids (densities, equations of state)
and for equilibrating mobile-fluid densities around a fixed framework. Expensive:
requires a full energy recalculation.

References: I.R. McDonald, *NpT-ensemble Monte Carlo calculations for binary
liquid mixtures*, Mol. Phys. **23**, 41-58 (1972).
<https://doi.org/10.1080/00268977200100031>;
R. Eppenga and D. Frenkel, *Monte Carlo study of the isotropic and nematic
phases of infinitely thin hard platelets*, Mol. Phys. **52**, 1303-1334 (1984).
<https://doi.org/10.1080/00268978400101951>

### Anisotropic volume change <a name="anisotropic-volume-change"></a>

Keyword: `"AnisotropicVolumeMoveProbability"` (system move)

<!-- figure of the move: anisotropic-volume-change -->
\image html mc_move_anisotropic-volume-change.png "The box lengths change independently (dashed: the old box) at fixed angles." width=313px
\image latex mc_move_anisotropic-volume-change.png "The box lengths change independently (dashed: the old box) at fixed angles." width=5.3cm

The dashed rectangle is the old box and the solid one the new box: here one box length grows while another
shrinks, each by its own factor, at fixed box angles. The molecules keep the fractional position of their centre
of mass (faded to full colour) and are not deformed.
<!-- end of the figure of the move -->

Changes the three box lengths independently at fixed box angles (the box
shape can change while a diagonal pressure tensor is imposed). Molecules are
translated rigidly with their center-of-mass fractional position kept fixed,
so intramolecular energies are unchanged.
Framework coordinates remain fixed. The trial-box and input restrictions of
the [volume change](#volume-change) apply.

The move samples the constant-stress enthalpy of Parrinello and Rahman,

\f[
H(L_a, L_b, L_c) = U + \bar{p}\,V
  + V_0 \sum_{\alpha} \left(p_{\alpha\alpha} - \bar{p}\right)
    \left(\frac{L_\alpha}{L_\alpha^0} - 1\right),
\qquad \bar{p} = \tfrac{1}{3}\left(p_{xx} + p_{yy} + p_{zz}\right),
\f]

with \f$\bar{p}\f$ the hydrostatic part of the imposed tensor and the
deviatoric part acting as a constant tension on each pair of box faces,
measured against the reference cell \f$h_0\f$ (lengths \f$L_\alpha^0\f$,
volume \f$V_0\f$): the box the system was constructed with (for a restart,
the box at the restart point). For a hydrostatic tensor
(`"ExternalPressureX/Y/Z"` not set) the deviatoric term vanishes identically
and \f$H = U + pV\f$ is the ordinary \f$NpT\f$ enthalpy, independent of the
reference cell.

Steps:

- select a random box,
- draw three independent scale factors \f$s_\alpha = e^{\Delta_{\text{max},\alpha}(2u_\alpha-1)}\f$
  for \f$\alpha = a,b,c\f$,
- scale the box vectors and the molecular center-of-mass positions accordingly,
- recompute the total energy,
- accept or reject using the volume ratio
  \f$V_\mathbf{n}/V_\mathbf{o} = s_a s_b s_c\f$ and the pressure work
  \f$\Delta W = \bar{p}\,(V_\mathbf{n} - V_\mathbf{o})
  + V_0 \sum_\alpha (p_{\alpha\alpha} - \bar{p})\,(L_\alpha^\mathbf{n} - L_\alpha^\mathbf{o})/L_\alpha^0\f$.

Acceptance rule (for sampling in \f$\ln L_\alpha\f$):

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1,
  \left(\frac{V_\mathbf{n}}{V_\mathbf{o}}\right)^{N+1}
  e^{-\beta\left[\Delta U + \Delta W\right]}\right)
\f]

Here too \f$N\f$ is the number of scaled centres of mass, including reserved
fractional slots.

\f$\Delta W\f$ is an exact difference of the pressure terms of \f$H\f$, so
the forward and the reverse work cancel and detailed balance holds. The
first-order form \f$V_\mathbf{o} \sum_\alpha p_{\alpha\alpha}\,(s_\alpha - 1)\f$
is *not* a state function (the pressures \f$p_{\alpha\alpha}\f$ on faces of
area \f$V/L_\alpha\f$ are non-conservative unless they are equal) and must
not be used.

Useful for: fluid boxes whose aspect ratio must relax and anisotropic
confinement where box shape matters. This move does not deform a framework.

References: S. Yashonath and C.N.R. Rao, *A Monte Carlo study of crystal
structure transformations*, Mol. Phys. **54**, 245-251 (1985).
<https://doi.org/10.1080/00268978500100201>;
M. Parrinello and A. Rahman, *Polymorphic transitions in single crystals: A
new molecular dynamics method*, J. Appl. Phys. **52**, 7182-7190 (1981).
<https://doi.org/10.1063/1.328693>

### Hybrid MC <a name="hybrid-mc"></a>

Keyword: `"HybridMCProbability"` (system move), with
`"HybridMCMoveNumberOfSteps"` for the trajectory length

<!-- figure of the move: hybrid-mc -->
\image html mc_move_hybrid-mc.png "All molecules follow a short molecular-dynamics trajectory, which is accepted or rejected as one move." width=313px
\image latex mc_move_hybrid-mc.png "All molecules follow a short molecular-dynamics trajectory, which is accepted or rejected as one move." width=5.3cm

Every molecule moves at the same time: the red arrows are the short molecular-dynamics trajectories that take the
old configuration (faded) to the new one (full colour), with translation and rotation together. The whole
trajectory is accepted or rejected as a single move on the change of the total energy.
<!-- end of the figure of the move -->

Performs a short molecular-dynamics trajectory as a single collective Monte
Carlo move: all molecules (and, when present, flexible-framework atoms) move
simultaneously, giving efficient collective relaxation while the Metropolis
step removes integration errors. Rigid and flexible adsorbates are both
supported, in a rigid framework, a flexible framework, or with no framework.

Steps:

- select a random box,
- reject immediately when there is nothing movable: `moleculeData.size() <= 1`
  and no flexible-framework atoms (the molecule count includes reserved
  fractional molecule records),
- draw fresh velocities for all movable degrees of freedom from the
  Maxwell-Boltzmann distribution at the system temperature,
- remove center-of-mass velocity drift only when the total momentum is
  conserved along the trajectory (bulk fluids and flexible frameworks, and
  only when there is no external field). A rigid framework pins the lab
  frame, and an external field exerts a net force, so in both cases the
  adsorbate COM momentum is left intact,
- integrate Newton's equations of motion (velocity Verlet, NVE) for the chosen
  number of MD steps. The trajectory includes pair, Ewald and bonded forces
  and, with full Ewald, the forces from direct polarization when enabled.
  External fields enter only the endpoint energies,
- accept or reject on the exact Hamiltonian
  \f$H = U + K\f$, with \f$U\f$ the full energy of the configuration
  (external field, polarization and tail corrections included).

Acceptance rule (any reversible, volume-preserving proposal is valid with the
exact Hamiltonian):

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) =
\min\left(1, e^{-\beta[(U_{\mathbf{n}}+K_{\mathbf{n}})-(U_{\mathbf{o}}+K_{\mathbf{o}})]}\right)
\f]

Useful for: dense fluids where single-molecule moves relax the structure
slowly, and for collective molecular motion.

References: S. Duane, A.D. Kennedy, B.J. Pendleton, and D. Roweth, *Hybrid
Monte Carlo*, Phys. Lett. B **195**, 216-222 (1987).
<https://doi.org/10.1016/0370-2693(87)91197-X>;
B. Mehlig, D.W. Heermann, and B.M. Forrest, *Hybrid Monte Carlo method for
condensed-matter systems*, Phys. Rev. B **45**, 679-685 (1992).
<https://doi.org/10.1103/PhysRevB.45.679>

### Translation smart MC of all molecules <a name="translation-smart-mc-all"></a>

Keyword: `"TranslationSmartMCAllProbability"` (system move; alias
`"ForceBiasTranslationAllProbability"`)

<!-- figure of the move: translation-smart-mc-all -->
\image html mc_move_translation-smart-mc-all.png "All molecules are displaced at once, each around a drift along the force on it." width=313px
\image latex mc_move_translation-smart-mc-all.png "All molecules are displaced at once, each around a drift along the force on it." width=5.3cm

The red arrows are the forces on the molecules in the old configuration (faded). All molecules are displaced in
the same trial, each around a drift along its own force, to the fully coloured positions; one acceptance test is
applied to the whole set.
<!-- end of the figure of the move -->

The collective variant of the [translation smart MC](#translation-smart-mc):
*all* molecules in the box are displaced simultaneously, each biased along the
force acting on it, with a global Metropolis-Hastings correction. It behaves
like a single Brownian-dynamics step wrapped in an exact acceptance rule.

Steps:

- select a random box,
- compute the center-of-mass forces on all molecules,
- displace every molecule by \f$\Delta\mathbf{r}_i = b\,\mathbf{F}_{i,\mathbf{o}} + \sigma\,\boldsymbol{\xi}_i\f$
  with \f$b = \frac{1}{2}\beta\sigma^2\f$ and independent Gaussian vectors \f$\boldsymbol{\xi}_i\f$,
- recompute the energy and the forces in the trial configuration,
- accept or reject all displacements together with the Hastings-corrected
  Metropolis rule (the product over molecules of the single-molecule bias
  factors).

With full Ewald electrostatics, collective translation and rotation drifts
include forces and torques from permanent bond dipoles and direct
polarization when enabled. With other electrostatic methods, polarization
contributes to the acceptance energy only. Rejection restores the original
electric fields and Ewald structure factors.

Acceptance rule:

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1,
  e^{-\beta \Delta U}\,
  \exp\left[\sum_i \frac{\left|\Delta\mathbf{r}_i - b\mathbf{F}_{i,\mathbf{o}}\right|^2
     - \left|\Delta\mathbf{r}_i + b\mathbf{F}_{i,\mathbf{n}}\right|^2}{2\sigma^2}\right]\right)
\f]

Useful for: dense liquids and high loadings, as a cheaper alternative to
hybrid MC for collective translational relaxation.

Reference: P.J. Rossky, J.D. Doll, and H.L. Friedman, *Brownian dynamics as
smart Monte Carlo simulation*, J. Chem. Phys. **69**, 4628-4633 (1978).
<https://doi.org/10.1063/1.436415>

### Rotation smart MC of all molecules <a name="rotation-smart-mc-all"></a>

Keyword: `"RotationSmartMCAllProbability"` (system move)

<!-- figure of the move: rotation-smart-mc-all -->
\image html mc_move_rotation-smart-mc-all.png "All molecules are rotated at once, each around a drift along the torque on it." width=313px
\image latex mc_move_rotation-smart-mc-all.png "All molecules are rotated at once, each around a drift along the torque on it." width=5.3cm

The curved red arrows are the torques on the molecules. All molecules are rotated in the same trial about their
own centres, each around a drift along its torque, from the faded to the fully coloured orientation; one
acceptance test is applied to the whole set.
<!-- end of the figure of the move -->

The collective variant of [rotation smart MC](#rotation-smart-mc): every rigid
multi-atomic molecule is rotated simultaneously about its own center of mass,
each biased along the torque acting on it, with orientations updated through
quaternions. Monoatomic molecules are left unchanged. A single global
Metropolis-Hastings correction restores detailed balance.

Steps:

- select a random box,
- compute the lab-frame torques on all rigid multi-atomic molecules,
- rotate every such molecule by the quaternion corresponding to
  \f$\Delta\boldsymbol{\phi}_i = b\,\boldsymbol{\tau}_{i,\mathbf{o}} + \sigma\,\boldsymbol{\xi}_i\f$,
- recompute the energy and the torques in the trial configuration,
- accept or reject all rotations together with the Hastings-corrected Metropolis
  rule.

Acceptance rule:

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1,
  e^{-\beta \Delta U}\,
  \exp\left[\sum_i \frac{\left|\Delta\boldsymbol{\phi}_i - b\boldsymbol{\tau}_{i,\mathbf{o}}\right|^2
     - \left|\Delta\boldsymbol{\phi}_i + b\boldsymbol{\tau}_{i,\mathbf{n}}\right|^2}{2\sigma^2}\right]\right)
\f]

Useful for: dense molecular liquids, as a cheaper alternative to hybrid MC for
collective orientational relaxation.

----------------------------------------------------------------------------------

## Gibbs ensemble moves <a name="gibbs-ensemble-moves"></a>

The Gibbs ensemble simulates two coupled boxes (typically a liquid and a vapor
phase) that exchange volume and molecules so that both phases are in mutual
thermodynamic equilibrium without an explicit interface.

### Gibbs volume change <a name="gibbs-volume-change"></a>

Keyword: `"GibbsVolumeMoveProbability"` (system move)

<!-- figure of the move: gibbs-volume-change -->
\image html mc_move_gibbs-volume-change.png "Volume is exchanged between the two boxes at constant total volume (dashed: the old boxes)." width=686px
\image latex mc_move_gibbs-volume-change.png "Volume is exchanged between the two boxes at constant total volume (dashed: the old boxes)." width=11.6cm

The two panels are the two boxes of the Gibbs ensemble. Box A grows from its old size (dashed) to the new one
(solid) by \f$\Delta V\f$ while box B shrinks by the same amount, so the total volume is constant. In both boxes
the molecules move with their centres of mass, from the faded to the fully coloured positions.
<!-- end of the figure of the move -->

Exchanges volume between the two boxes at constant total volume
\f$V = V_A + V_B\f$; the change is sampled in \f$\ln(V_A/V_B)\f$.

Steps:

- use the dispatcher-supplied selected box as \f$A\f$ and its adjacent partner
  as \f$B\f$; the supplied component is ignored,
- draw \f$\ln(V_{A,\mathbf{n}}/V_{B,\mathbf{n}}) = \ln(V_{A,\mathbf{o}}/V_{B,\mathbf{o}}) + \Delta_\text{max}(2u-1)\f$,
- compute the two new volumes with \f$V_{A,\mathbf{n}} + V_{B,\mathbf{n}} = V\f$,
- scale both boxes isotropically and scale the molecule positions by their
  centers of mass, preserving every molecule's internal geometry and leaving
  framework coordinates fixed,
- recompute the total energies of both boxes,
- accept or reject both scalings together.

Acceptance rule:

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1,
  \left(\frac{V_{A,\mathbf{n}}}{V_{A,\mathbf{o}}}\right)^{N_A+1}
  \left(\frac{V_{B,\mathbf{n}}}{V_{B,\mathbf{o}}}\right)^{N_B+1}
  e^{-\beta\left[\Delta U_A + \Delta U_B\right]}\right)
\f]

Here \f$N_A\f$ and \f$N_B\f$ are the numbers of scaled centres of mass in each
box, including reserved fractional slots. A trial in which either box becomes
narrower than twice a fixed cut-off or twice a maximum pair or group distance
is rejected, and the move is refused at input with a framework or with an
external field on a grid (see [volume change](#volume-change)).
The ordered adjacent system pair is supplied by the dispatcher; the proposal
itself is symmetric under exchanging its two members.

Useful for: vapor-liquid equilibrium (VLE) calculations of pure components and
mixtures; mandatory in any Gibbs ensemble simulation (together with a Gibbs
swap move).

Reference: A.Z. Panagiotopoulos, *Direct determination of phase coexistence
properties of fluids by Monte Carlo simulation in a new ensemble*, Mol. Phys.
**61**, 813-826 (1987). <https://doi.org/10.1080/00268978700101491>

### Gibbs swap (CBMC) <a name="gibbs-swap-cbmc"></a>

Keyword: `"GibbsSwapCBMCProbability"` (component move)

<!-- figure of the move: gibbs-swap-cbmc -->
\image html mc_move_gibbs-swap-cbmc.png "A molecule is retraced in one box and grown in the other, each bead from several trial positions (dashed)." width=686px
\image latex mc_move_gibbs-swap-cbmc.png "A molecule is retraced in one box and grown in the other, each bead from several trial positions (dashed)." width=11.6cm

The left panel is the donating box (drawn dense) and the right panel the receiving box (drawn dilute). The
transferred molecule is retraced in the donating box (faded, with its trial positions) and grown bead by bead at a
random position in the receiving box (full colour); the thin dashed circles are the trial positions that were not
chosen. The direction of the transfer is chosen at random.
<!-- end of the figure of the move -->

Transfers one molecule from one box to the other using CBMC growth in the
receiving box and CBMC retracing in the donating box. This move equalizes the
chemical potential of the component between the two phases.

Steps:

- choose the transfer direction (box \f$A \rightarrow B\f$ or \f$B \rightarrow A\f$, 50% each),
- reject unless the component exists in both boxes and the donor has an
  integer molecule; select one donor integer uniformly,
- grow a trial molecule with CBMC at a random position in the receiving box and
  accumulate \f$W(\mathbf{n})\f$,
- retrace the molecule in the donating box to obtain \f$W(\mathbf{o})\f$,
- accept or reject the simultaneous insertion and deletion.

Acceptance rule (transfer from box \f$B\f$ to box \f$A\f$):

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1,
  \frac{W(\mathbf{n})\, N_B\, V_A}{W(\mathbf{o})\, (N_A+1)\, V_B}\,
  e^{-\beta_A\Delta U_{\mathrm{corr},A}
     -\beta_B\Delta U_{\mathrm{corr},B}}\right)
\f]

\f$\Delta U_{\mathrm{corr},A}\f$ is the receiving-box reciprocal-Ewald plus
tail insertion change and \f$\Delta U_{\mathrm{corr},B}\f$ is the signed
donor-box reciprocal-Ewald plus tail deletion change. Real-space growth and
retrace energies remain in the two Rosenbluth weights.

Useful for: VLE and liquid-liquid equilibria of molecular fluids and mixtures;
the CBMC growth keeps acceptance workable for chain molecules.

References: A.Z. Panagiotopoulos, N. Quirke, M. Stapleton, and D.J. Tildesley,
*Phase equilibria by simulation in the Gibbs ensemble: alternative derivation,
generalization and application to mixture and membrane equilibria*, Mol. Phys.
**63**, 527-545 (1988). <https://doi.org/10.1080/00268978800100361>;
G.C.A.M. Mooij, D. Frenkel, and B. Smit, *Direct simulation of phase
equilibria of chain molecules*, J. Phys.: Condens. Matter **4**, L255-L259
(1992). <https://doi.org/10.1088/0953-8984/4/16/001>

### Gibbs swap multi-trial (CBMC) <a name="gibbs-swap-multi-trial-cbmc"></a>

Keyword: `"GibbsSwapMultiTrialProbability"` (component move);
`"NumberOfTrialMolecules"` sets \f$M\f$ (default 10)

<!-- figure of the move: gibbs-swap-multi-trial-cbmc -->
\image html mc_move_gibbs-swap-multi-trial-cbmc.png "M trial molecules are grown in the receiving box and one is chosen; the donating box is weighed with the transferred molecule and M-1 reference molecules." width=686px
\image latex mc_move_gibbs-swap-multi-trial-cbmc.png "M trial molecules are grown in the receiving box and one is chosen; the donating box is weighed with the transferred molecule and M-1 reference molecules." width=11.6cm

In the receiving box (right) \f$M\f$ complete trial molecules are grown; the thin dashed ones are not chosen and
the fully coloured one is the transferred molecule. In the donating box (left) the transferred molecule (faded) is
retraced and \f$M-1\f$ reference molecules (thin dashed) are grown to complete its set.
<!-- end of the figure of the move -->

Multiple-try variant of the Gibbs CBMC swap. In the receiving box \f$M\f$
trial molecules are grown and one is selected with probability proportional to
its weight; in the donating box the transferred molecule is retraced and
\f$M-1\f$ reference molecules are grown into the box without it. Each box
folds its own reciprocal-Ewald and tail change into the weights before the
selection.

Steps:

- choose the transfer direction (box \f$A \rightarrow B\f$ or
  \f$B \rightarrow A\f$, 50% each); reject unless the donor has an integer
  molecule of the component,
- receiving box \f$A\f$: grow \f$M\f$ trial molecules, form
  \f$\tilde W_A(\mathbf{n}_i) = W_A(\mathbf{n}_i)\,
  e^{-\beta_A \Delta U_{\mathrm{corr},A}(\mathbf{n}_i)}\f$, select one,
- donating box \f$B\f$: retrace the molecule \f$\mathbf{o}\f$ and grow
  \f$M-1\f$ references \f$\mathbf{o}'_j\f$ into box \f$B\f$ without
  \f$\mathbf{o}\f$; all \f$\Delta U_{\mathrm{corr},B}\f$ are measured relative
  to that state,
- accept or reject the simultaneous insertion and deletion.

Acceptance rule (transfer from box \f$B\f$ to box \f$A\f$):

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1,
  \frac{\bar W_A(\mathbf{n})\, N_B\, V_A}{\bar W_B(\mathbf{o})\, (N_A+1)\, V_B}\right),
\qquad
\bar W_A(\mathbf{n}) = \frac{1}{M}\sum_i \tilde W_A(\mathbf{n}_i),
\qquad
\bar W_B(\mathbf{o}) = \frac{1}{M}\left(\tilde W_B(\mathbf{o}) +
  \sum_{j=1}^{M-1}\tilde W_B(\mathbf{o}'_j)\right)
\f]

With \f$M=1\f$ the move is identical to the Gibbs swap (CBMC). The move is
TMMC-aware. Polarization requires full Ewald electrostatics in both boxes.

Useful for: Gibbs-ensemble phase equilibria of molecules whose transfer
acceptance is very low (dense liquids, long or branched chains).

References: K. Esselink, L.D.J.C. Loyens, and B. Smit, Phys. Rev. E **51**,
1560-1568 (1995). <https://doi.org/10.1103/PhysRevE.51.1560>;
G.C.A.M. Mooij, D. Frenkel, and B. Smit, J. Phys.: Condens. Matter **4**,
L255-L259 (1992). <https://doi.org/10.1088/0953-8984/4/16/001>

### Gibbs swap (CFCMC, serial) <a name="gibbs-swap-cfcmc"></a>

Keyword: `"GibbsSwapCFCMCProbability"` (component move)

<!-- figure of the move: gibbs-swap-cfcmc -->
\image html mc_move_gibbs-swap-cfcmc.png "One fractional molecule (hatched) lives in one of the two boxes; a trial changes lambda or moves the fractional molecule to the other box at the same lambda." width=686px
\image latex mc_move_gibbs-swap-cfcmc.png "One fractional molecule (hatched) lives in one of the two boxes; a trial changes lambda or moves the fractional molecule to the other box at the same lambda." width=11.6cm

There is one fractional molecule (hatched), here in box A; the dashed outline in box B is the place it takes when
it changes box. The axis under the two boxes is its coupling parameter \f$\lambda\f$: one sub-move changes
\f$\lambda\f$ inside the box, between the two ends of the axis. The other sub-moves take the fractional molecule to
the other box at the same \f$\lambda\f$, either by placing it there at a random position or by turning it whole
here while a whole molecule of the other box becomes fractional, which is what transfers a molecule.
<!-- end of the figure of the move -->

Serial CFCMC version of the Gibbs swap: each box has a reserved fractional
slot per component, but for each component exactly one box holds its
fractional molecule (`containsTheFractionalMolecule(component)`). Only that
slot is active and coupled at \f$\lambda\f$; the partner box's slot is parked
inactive and contributes neither interactions nor \f$dU/d\lambda\f$.

In a mixture every component with this move has its own fractional molecule,
its own \f$\lambda\f$ and its own flag: a move of one component leaves the
fractional molecules of the other components where they are, so the two boxes
can hold the fractional molecules of different components. The position of a
parked slot is never used (the fractional molecule that becomes active in a
box is drawn anew there or is an integer molecule of that box), and the
volume moves count a parked slot with no volume factor, per component. A
parked slot is kept at the periodic image inside its box.

Steps (box \f$A\f$ is the box currently holding the fractional molecule; each
box keeps its own bias function \f$\eta_A(\lambda)\f$, \f$\eta_B(\lambda)\f$):

- use the dispatcher-supplied adjacent pair and component, identify the box
  flagged for that component as \f$A\f$ and the other box as \f$B\f$, and
  reject an inconsistent flag state,
- select one of three sub-moves at random: with 25% probability a **swap**
  sub-move, with 25% probability a **transfer** sub-move, and with 50%
  probability a **\f$\lambda\f$-change** sub-move,
- **swap/interchange** sub-move: reject if \f$B\f$ has no integer molecule;
  promote the active fractional configuration in \f$A\f$ to an integer,
  choose an integer in \f$B\f$ uniformly and copy it into \f$B\f$'s reserved
  slot at the same \f$\lambda\f$, delete its old integer slot, and park the
  previous inactive-slot configuration in \f$A\f$,
- **transfer/shuffle** sub-move: exchange the active and inactive reserved-slot
  configurations, then regenerate the now-active slot in \f$B\f$ from an
  equilibrated molecule at a uniform random box position while preserving the
  same \f$\lambda\f$,
- **\f$\lambda\f$-change** sub-move: draw a new \f$\lambda\f$ bin and rescale the fractional
  molecule inside box \f$A\f$,
- accept or reject with the corresponding rule below. Only on acceptance are
  the flags of the component and its two lambda-bin owners swapped; the inactive slot
  remains interaction-free.

Acceptance rules (integer-molecule counts \f$N_A\f$, \f$N_B\f$; box volumes \f$V_A\f$,
\f$V_B\f$):

\f[
\text{acc}_\text{swap} = \min\left(1,
  \frac{N_B}{N_A+1}\,
  e^{-\beta\left[\Delta U_A + \Delta U_B\right]
     + \eta_B(\lambda) - \eta_A(\lambda)}\right)
\f]

\f[
\text{acc}_\text{transfer} = \min\left(1,
  \frac{V_B}{V_A}\,
  e^{-\beta\left[\Delta U_A + \Delta U_B\right]
     + \eta_B(\lambda) - \eta_A(\lambda)}\right)
\f]

\f[
\text{acc}_{\lambda} = \min\left(1,
  e^{-\beta \Delta U + \eta_A(\lambda_\mathbf{n}) - \eta_A(\lambda_\mathbf{o})}\right)
\f]

Useful for: VLE of dense and strongly interacting fluids where direct Gibbs
swaps fail (e.g. water, ionic liquids, high-density liquids near the triple
point). Also yields the chemical potential of both phases directly.

Reference: A. Poursaeidesfahani, A. Torres-Knoop, D. Dubbeldam, and T.J.H.
Vlugt, *Direct Free Energy Calculation in the Continuous Fractional Component
Gibbs Ensemble*, J. Chem. Theory Comput. **12**, 1481-1490 (2016).
<https://doi.org/10.1021/acs.jctc.5b01230>

### Gibbs swap (CB/CFCMC, serial) <a name="gibbs-swap-cbcfcmc"></a>

Keyword: `"GibbsSwapCBCFCMCProbability"` (component move)

<!-- figure of the move: gibbs-swap-cbcfcmc -->
\image html mc_move_gibbs-swap-cbcfcmc.png "As the serial CFCMC Gibbs swap, with the fractional molecule grown and retraced with trial positions (dashed)." width=686px
\image latex mc_move_gibbs-swap-cbcfcmc.png "As the serial CFCMC Gibbs swap, with the fractional molecule grown and retraced with trial positions (dashed)." width=11.6cm

The picture is that of the serial CFCMC Gibbs swap: one hatched fractional molecule, one \f$\lambda\f$ axis for
both boxes, and the dashed outline where it appears in the other box. Where a fractional configuration is created
or removed CBMC is used; the thin dashed circles are its trial positions.
<!-- end of the figure of the move -->

The serial CFCMC Gibbs swap combined with CBMC. It uses the same one-active,
one-inactive reserved-slot and flag invariant as the conventional variant, but
uses CBMC when configurations are created or removed.

Steps (box \f$A\f$ is the box currently holding the fractional molecule; each
box keeps its own bias function \f$\eta_A(\lambda)\f$, \f$\eta_B(\lambda)\f$):

- use the dispatcher-supplied pair and component, require \f$A\f$ to be the
  box flagged for that component and \f$B\f$ to be inactive for it,
- select one of three sub-moves at random: with 25% probability a **swap**
  sub-move, with 25% probability a **transfer** sub-move, and with 50%
  probability a **\f$\lambda\f$-change** sub-move,
- **swap/interchange** sub-move: reject if \f$B\f$ has no integer; grow the new
  integer in \f$A\f$ with CBMC (\f$W(\mathbf n)\f$), retrace a uniformly chosen
  integer in \f$B\f$ (\f$W(\mathbf o)\f$), make that configuration the active
  fractional in \f$B\f$, and park \f$B\f$'s old inactive-slot configuration in
  \f$A\f$,
- **transfer/shuffle** sub-move: exchange the reserved-slot configurations and
  regrow the now-active fractional in \f$B\f$ with CBMC at a random position;
  \f$A\f$'s slot is explicitly reset to inactive scaling,
- **\f$\lambda\f$-change** sub-move: draw a new \f$\lambda\f$ bin and rescale the fractional
  molecule inside box \f$A\f$,
- accept or reject with the corresponding rule below. Acceptance swaps the
  active flags and lambda bins and synchronizes the inactive/active scaling and
  lambda bins of the other CFCMC components; rejection restores all slot
  snapshots and flags.

Acceptance rules (integer-molecule counts \f$N_A\f$, \f$N_B\f$; box volumes \f$V_A\f$,
\f$V_B\f$):

\f[
\text{acc}_\text{swap} = \min\left(1,
  \frac{N_B}{N_A+1}\,
  \frac{W(\mathbf{n})}{W(\mathbf{o})}\,
  e^{-\beta\left[\Delta U_A + \Delta U_B\right]
     + \eta_B(\lambda) - \eta_A(\lambda)}\right)
\f]

\f[
\text{acc}_\text{transfer} = \min\left(1,
  \frac{V_B}{V_A}\,
  \frac{W(\mathbf{n})}{W(\mathbf{o})}\,
  e^{-\beta\left[\Delta U_A + \Delta U_B\right]
     + \eta_B(\lambda) - \eta_A(\lambda)}\right)
\f]

\f[
\text{acc}_{\lambda} = \min\left(1,
  e^{-\beta \Delta U + \eta_A(\lambda_\mathbf{n}) - \eta_A(\lambda_\mathbf{o})}\right)
\f]

Useful for: Gibbs-ensemble phase equilibria of flexible chain molecules in
dense phases.

Reference: A. Torres-Knoop, S.P. Balaji, T.J.H. Vlugt, and D. Dubbeldam,
J. Chem. Theory Comput. **10**, 942-952 (2014).
<https://doi.org/10.1021/ct4009766>

### Gibbs conventional CFCMC (parallel) <a name="gibbs-conventional-cfcmc"></a>

Keyword: `"GibbsConventionalCFCMCProbability"` (component move)

<!-- figure of the move: gibbs-conventional-cfcmc -->
\image html mc_move_gibbs-conventional-cfcmc.png "Each box holds a fractional molecule (hatched); one random change moves the two coupling parameters in opposite directions." width=686px
\image latex mc_move_gibbs-conventional-cfcmc.png "Each box holds a fractional molecule (hatched); one random change moves the two coupling parameters in opposite directions." width=11.6cm

Each box has its own fractional molecule (hatched) and its own axis. One random number \f$\nu\f$ changes both
coupling parameters in opposite directions, as the two arrows show: \f$\lambda_A\f$ goes up by \f$\nu\f$ while
\f$\lambda_B\f$ goes down by \f$\nu\f$. When a coupling parameter passes the right end of its axis the fractional
molecule of that box becomes whole and a new one is inserted; when it passes the left end the fractional molecule
is removed and a whole molecule becomes fractional. Together this moves a molecule from one box to the other.
<!-- end of the figure of the move -->

The move needs exactly two systems (also for `"GibbsConventionalCBCFCMCProbability"`):
the two fractional molecules share one coupling parameter, \f$\lambda_A + \lambda_B = 1\f$,
which pairs two boxes only. Use `"GibbsSwapCBMCProbability"` or
`"GibbsSwapCFCMCProbability"` among three or more boxes.

Parallel CFCMC version of the Gibbs ensemble in the spirit of Shi and Maginn:
*each box* carries its own fractional molecule of the component, with coupling
parameters \f$\lambda_A\f$ and \f$\lambda_B\f$ and bias functions \f$\eta_A\f$, \f$\eta_B\f$. A single
random change \f$\nu\f$ moves the two coupling parameters in opposite directions,
\f$\lambda_A \rightarrow \lambda_A + \nu\f$ and \f$\lambda_B \rightarrow \lambda_B - \nu\f$, so that increasing the coupling
in one box decreases it in the other. When a \f$\lambda\f$ crosses a boundary the
move becomes a molecule transfer between the boxes.

Steps:

- use the dispatcher-supplied adjacent pair and component, then choose its
  \f$(A,B)\f$ order with probability 1/2; this makes the sign convention for
  \f$\nu\f$ symmetric,
- draw a random coupled change \f$\nu\f$ and compute
  \f$\lambda_{A,\mathbf{n}} = \lambda_A + \nu\f$, \f$\lambda_{B,\mathbf{n}} = \lambda_B - \nu\f$,
- classify **each box independently**: an in-range target is a lambda change,
  a target above one is insertion with wrapped target \f$\lambda-1\f$, and a
  target below zero is deletion with wrapped target \f$\lambda+1\f$. Thus mixed
  lambda/insertion or lambda/deletion cases are valid when the old lambdas
  differ; this is not a single branch classification based only on box \f$A\f$,
- first change each old fractional molecule to its target scaling. For a
  per-box insertion, make it integer and propose a new fractional molecule at
  a uniform box position; for deletion, make it inactive and select an integer
  replacement uniformly (reject if none); for a lambda case, only rescale it,
- accept or reject.

For a boundary operation, reciprocal-space bookkeeping is deliberately
chained within each box: the old fractional's target-scaling Ewald update is
first made the baseline structure factor, and the proposed insertion/deletion
Ewald update starts from that baseline. This retains the reciprocal cross term
between the two substeps. The original stored and trial Ewald states and any
temporary fractional scaling are restored on every rejection.

Define \f$\Delta U_{\mathrm{scale},X}\f$ as the energy change of the old
fractional in box \f$X\f$ taking its target scaling, and define the conventional
boundary factor
\f[
g_X=\begin{cases}
1,&\lambda\text{ change},\\
\dfrac{V_X}{N_X+1}e^{-\beta_X\Delta U_{\mathrm{new},X}},
   &\text{insertion},\\
\dfrac{N_X}{V_X}e^{-\beta_X\Delta U_{\mathrm{removed},X}},
   &\text{deletion}.
\end{cases}
\f]
\f$N_X\f$ is the integer count before the boundary operation and every
\f$\Delta U\f$ here is the signed new-minus-old change produced by that
operation. The exact acceptance rule, valid for all nine pairs of independently
classified branches, is

\f[
\text{acc}=\min\left(1,g_Ag_B
e^{-\beta_A\Delta U_{\mathrm{scale},A}
   -\beta_B\Delta U_{\mathrm{scale},B}
   +\Delta\eta_A+\Delta\eta_B}\right).
\f]

Useful for: Gibbs-ensemble VLE of dense systems while keeping the two boxes
decoupled in their \f$\lambda\f$ administration (a fractional molecule in each phase);
an alternative to the serial scheme, at the cost of slightly more bookkeeping.

Reference: W. Shi and E.J. Maginn, *Improvement in molecule exchange
efficiency in Gibbs ensemble Monte Carlo: Development and implementation of
the continuous fractional component move*, J. Comput. Chem. **29**, 2520-2530
(2008). <https://doi.org/10.1002/jcc.20977>

### Gibbs conventional CB/CFCMC (parallel) <a name="gibbs-conventional-cbcfcmc"></a>

Keyword: `"GibbsConventionalCBCFCMCProbability"` (component move)

<!-- figure of the move: gibbs-conventional-cbcfcmc -->
\image html mc_move_gibbs-conventional-cbcfcmc.png "As the parallel CFCMC Gibbs move, with the fractional molecules grown and retraced with trial positions (dashed)." width=686px
\image latex mc_move_gibbs-conventional-cbcfcmc.png "As the parallel CFCMC Gibbs move, with the fractional molecules grown and retraced with trial positions (dashed)." width=11.6cm

The picture is that of the parallel CFCMC Gibbs move, with a hatched fractional molecule and an axis in each box
and one change \f$\nu\f$ that moves the two coupling parameters in opposite directions. The fractional molecules
that are created and removed when an end is passed are grown and retraced with CBMC; the thin dashed circles are
the trial positions.
<!-- end of the figure of the move -->

The parallel CFCMC Gibbs move with CBMC growth/retracing of the fractional
molecules during the transfer sub-moves: the new fractional molecule of the
receiving box is grown with configurational bias (Rosenbluth weight
\f$W(\mathbf{n})\f$) and the removed fractional molecule of the donating box is
retraced (Rosenbluth weight \f$W(\mathbf{o})\f$).

Steps:

- use the dispatcher-supplied adjacent pair and component and choose its
  \f$(A,B)\f$ order with probability 1/2,
- draw a random coupled change \f$\nu\f$ and compute
  \f$\lambda_{A,\mathbf{n}} = \lambda_A + \nu\f$, \f$\lambda_{B,\mathbf{n}} = \lambda_B - \nu\f$,
- classify box \f$A\f$ and box \f$B\f$ independently as lambda change,
  insertion, or deletion exactly as in the conventional section. Mixed
  classifications are allowed,
- first apply the target scaling of each old fractional. In every insertion
  box grow the replacement fractional with CBMC at a uniform box position; in
  every deletion box select one integer uniformly and retrace it with CBMC;
  reject if selection or CBMC construction fails,
- accept or reject.

The same per-box chained Ewald baseline is used before CBMC growth/retrace, so
the first scaling operation and boundary operation are one reciprocal-space
proposal. Rejection restores the original Ewald state and fractional atoms.

Using the same \f$\Delta U_{\mathrm{scale},X}\f$, the CBMC boundary factor used
by the implementation is
\f[
g_X^\mathrm{CB}=\begin{cases}
1,&\lambda\text{ change},\\
\dfrac{V_X}{N_X+1}\dfrac{W_X(\mathbf n)}{W_X^\mathrm{IG}}
 e^{-\beta_X\Delta U_{\mathrm{corr},X}},&\text{insertion},\\
\dfrac{N_X}{V_XW_X(\mathbf o)}
 e^{-\beta_X\Delta U_{\mathrm{corr},X}},&\text{deletion}.
\end{cases}
\f]
The last line is intentionally the low-level implemented factor: the retrace
weight stored on this path is used directly. The correction is Ewald plus tail
outside CBMC. The rule for every mixed branch is

\f[
\text{acc}=\min\left(1,g_A^\mathrm{CB}g_B^\mathrm{CB}
e^{-\beta_A\Delta U_{\mathrm{scale},A}
   -\beta_B\Delta U_{\mathrm{scale},B}
   +\Delta\eta_A+\Delta\eta_B}\right).
\f]

Useful for: parallel-scheme Gibbs VLE of flexible molecules.

References: W. Shi and E.J. Maginn, J. Comput. Chem. **29**, 2520-2530 (2008).
<https://doi.org/10.1002/jcc.20977>; A. Torres-Knoop et al., J. Chem. Theory
Comput. **10**, 942-952 (2014). <https://doi.org/10.1021/ct4009766>

### Gibbs identity change (CBMC) <a name="gibbs-identity-change-cbmc"></a>

Keyword: `"GibbsIdentityChangeProbability"` (component move), together with
the component key `"GibbsIdentityChanges"`

<!-- figure of the move: gibbs-identity-change-cbmc -->
\image html mc_move_gibbs-identity-change-cbmc.png "A molecule of A becomes B in one box while a molecule of B becomes A in the other." width=686px
\image latex mc_move_gibbs-identity-change-cbmc.png "A molecule of A becomes B in one box while a molecule of B becomes A in the other." width=11.6cm

The dashed circles mark the selected molecule of each box. In box I a molecule of component A (blue, faded) is
replaced by a molecule of component B (orange) grown at its position; in box II a molecule of B (faded) is
replaced by a molecule of A. The two changes are made together, so the number of molecules of each component in
the two boxes together is the same before and after.
<!-- end of the figure of the move -->

Simultaneously changes the identity of a molecule in one box and performs the
inverse change in the other box: a molecule of component \f$A\f$ in box I becomes
component \f$B\f$ while a molecule of component \f$B\f$ in box II becomes component
\f$A\f$. Both regrowths use CBMC. The total number of molecules of each component
is conserved, which makes the move ideal for closed multicomponent Gibbs
simulations.

Steps:

- use the dispatcher-supplied adjacent systems and component \f$A\f$; reject if
  \f$A\f$'s `"GibbsIdentityChanges"` list is empty,
- choose \f$B\f$ uniformly from that list; reject an out-of-range or self
  partner, or a partner whose component type differs from \f$A\f$,
- with probability 1/2 designate either supplied system as box I and the other
  as box II,
- require at least one integer \f$A\f$ in box I and one integer \f$B\f$ in box
  II, then select each uniformly,
- regrow (CBMC) a molecule of component \f$B\f$ at the position of the first bead
  of the selected \f$A\f$ in box I while excluding that old molecule from the
  growth background; analogously regrow \f$A\f$ over the selected \f$B\f$ in
  box II,
- retrace both old molecules for their Rosenbluth weights,
- accept or reject the double transformation as a single move. Neither old
  molecule is deleted nor either new identity inserted until acceptance.

Order of growth and retracing: the two growths (and the two retraces) take
place in *different* boxes and therefore do not interact; the order is
irrelevant here.

Acceptance rule:

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1,
   \frac{W_\text{I}(\mathbf{n})\,W_\text{II}(\mathbf{n})}{W_\text{I}(\mathbf{o})\,W_\text{II}(\mathbf{o})}\,
   \frac{N_{A,\text{I}}\; N_{B,\text{II}}}{(N_{B,\text{I}}+1)(N_{A,\text{II}}+1)}\,
   e^{-\beta\Delta U_\mathrm{corr}}\right)
\f]

Here \f$\Delta U_\mathrm{corr}\f$ is the sum over both boxes of reciprocal
Ewald, enabled polarization, and tail changes; each tail factor is folded into
the corresponding new Rosenbluth weight by the implementation. Both old
molecules are integer selections, and missing counts reject before growth.

Useful for: multicomponent VLE where compositions of the phases equilibrate
slowly; particularly effective for molecules of similar size (e.g. isomer
mixtures).

Reference: M.G. Martin and J.I. Siepmann, *Predicting multicomponent phase
equilibria and free energies of transfer for alkanes by molecular simulation*,
J. Am. Chem. Soc. **119**, 8921-8924 (1997).
<https://doi.org/10.1021/ja964218q>

----------------------------------------------------------------------------------

## Chemical-potential measurement moves <a name="chemical-potential-measurement-moves"></a>

### Widom insertion <a name="widom-insertion"></a>

Keyword: `"WidomProbability"` (component move)

<!-- figure of the move: widom-insertion -->
\image html mc_move_widom-insertion.png "A ghost molecule is grown, its Rosenbluth weight is recorded, and it is removed again; the configuration does not change." width=313px
\image latex mc_move_widom-insertion.png "A ghost molecule is grown, its Rosenbluth weight is recorded, and it is removed again; the configuration does not change." width=5.3cm

The faded molecule is the ghost molecule: it is grown at a random position, with the trial positions drawn as thin
dashed circles, only to obtain its Rosenbluth weight \f$W\f$. It is then removed again, so the grey molecules, and
with them the configuration of the system, are never changed by this move.
<!-- end of the figure of the move -->

A *measurement* move: a ghost molecule is grown at a random position with CBMC,
its Rosenbluth weight is recorded, and the molecule is always removed again.
The configuration of the system never changes. The excess chemical potential
follows from the average Rosenbluth weight; in adsorption studies this gives
direct access to the Henry coefficient and the heat of adsorption at infinite
dilution.

For a zero-guest-loading system with a rigid test molecule, setting the
per-system keyword `"ComputeZeroLoadingHeatOfAdsorption": true` also
accumulates

\f[
Q_{st}^{0}=k_B T-\frac{\left\langle X\,\Delta U\right\rangle}
                         {\left\langle X\right\rangle}.
\f]

The output includes block estimates and the average with uncertainty in K and
kJ/mol. `Delta U` is the full hypothetical insertion energy, including the
active classical or MBX energy convention. This estimator currently requires a
rigid host and test molecule at fixed volume; it rejects nonzero guest loading,
flexible systems, and volume moves rather than reporting an invalid zero-loading
result.

Steps:

- select a random box,
- select a random component,
- grow a ghost molecule at a random position with CBMC. Reject a failed growth
  or blocked pocket and otherwise record
  \f[
  X=\frac{W}{W^\mathrm{IG}}
  e^{-\beta(\Delta U_\mathrm{Ewald}+\Delta U_\mathrm{tail}
                    +\Delta U_\mathrm{pol})},
  \f]
- remove the ghost molecule (the system is unchanged),
- accumulate the average.

There is no acceptance rule; the measured quantity is

\f[
\mu_\text{ex} = -k_B T \ln \left\langle X \right\rangle .
\f]

Real-space external, framework, and intermolecular energies are already in
\f$W\f$; the explicitly displayed reciprocal-Ewald, framework and
intermolecular tail, and enabled polarization correction is what the
implementation calls its Widom correction factor. The ideal term is computed
separately from the sampled \f$N/V\f$.

Useful for: chemical potentials of dilute species, Henry coefficients in
frameworks, consistency checks of open-ensemble simulations. Becomes
inefficient at high densities (use the CFCMC variants there).

Reference: B. Widom, *Some Topics in the Theory of Fluids*, J. Chem. Phys.
**39**, 2808-2812 (1963). <https://doi.org/10.1063/1.1734110>

### Widom CFCMC <a name="widom-cfcmc"></a>

Keyword: `"CFCMC_WidomProbability"` (component move)

<!-- figure of the move: widom-cfcmc -->
\image html mc_move_widom-cfcmc.png "The fractional molecule (hatched) only changes lambda; a trial beyond either end is rejected." width=313px
\image latex mc_move_widom-cfcmc.png "The fractional molecule (hatched) only changes lambda; a trial beyond either end is rejected." width=5.3cm

The hatched molecule is the fractional molecule and the axis under the box its coupling parameter \f$\lambda\f$.
The ends of the axis are drawn as walls: a trial that would take \f$\lambda\f$ past either end is rejected, so no
molecule is inserted or deleted and the number of whole molecules stays fixed. The chemical potential follows from
how often the two ends of the axis are visited.
<!-- end of the figure of the move -->

Measures the chemical potential with the CFCMC machinery while keeping the
number of integer molecules fixed: the reserved fractional molecule performs
only in-range \f$\lambda\f$-bin changes. A proposal that crosses either endpoint
is rejected because insertion and deletion are disabled. The chemical
potential follows from the ratio of the probabilities of
the \f$\lambda \rightarrow 1\f$ and \f$\lambda \rightarrow 0\f$ ends of the sampled \f$\lambda\f$ histogram,

\f[
\mu_\text{ex}^{\,\mathrm{biased}}
= -k_B T \ln \frac{H(1)}{H(0)},\qquad
\mu_\text{ex}
=\mu_\text{ex}^{\,\mathrm{biased}}+
\frac{\eta(1)-\eta(0)}{\beta}.
\f]

Steps:

- select a random box,
- select a random component,
- draw a random change \f$\Delta\lambda\f$ of the coupling parameter of the fractional
  molecule,
- if \f$\lambda + \Delta\lambda\f$ stays within \f$[0,1]\f$ — **\f$\lambda\f$-change**: rescale the
  fractional molecule,
- if the selected bin crosses a boundary, reject without wrapping or moving
  the molecule,
- accept or reject and record the \f$\lambda\f$ histogram.

Acceptance rules (\f$\Delta\eta = \eta(\lambda_\mathbf{n}) - \eta(\lambda_\mathbf{o})\f$):

\f[
\text{acc}_{\lambda} = \min\left(1,
 e^{-\beta\Delta U_\mathrm{full}+\Delta\eta}\right).
\f]

Useful for: chemical potentials in dense phases (liquids, high loadings) where
plain Widom insertion fails.

Reference: W. Shi and E.J. Maginn, J. Chem. Theory Comput. **3**, 1451-1463
(2007). <https://doi.org/10.1021/ct7000039>

### Widom CB/CFCMC <a name="widom-cbcfcmc"></a>

Keyword: `"CFCMC_CBMC_WidomProbability"` (component move)

<!-- figure of the move: widom-cbcfcmc -->
\image html mc_move_widom-cbcfcmc.png "As the CFCMC Widom move, with the fractional molecule grown with trial positions (dashed)." width=313px
\image latex mc_move_widom-cbcfcmc.png "As the CFCMC Widom move, with the fractional molecule grown with trial positions (dashed)." width=5.3cm

The picture is that of the CFCMC Widom move: a hatched fractional molecule whose \f$\lambda\f$ stays between the
two walls of the axis. The thin dashed circles are the trial positions of the configurational-bias growth of the
fractional molecule.
<!-- end of the figure of the move -->

The CFCMC Widom measurement with configurational-bias growth of the fractional
molecule, for flexible molecules in dense phases. The chemical potential
follows from the ratio of the probabilities of the two ends of the sampled
\f$\lambda\f$ histogram,

\f[
\mu_\text{ex}^{\,\mathrm{biased}}
= -k_B T \ln \frac{H(1)}{H(0)},\qquad
\mu_\text{ex}
=\mu_\text{ex}^{\,\mathrm{biased}}+
\frac{\eta(1)-\eta(0)}{\beta}.
\f]

Steps:

- select a random box,
- select a random component,
- draw a random change \f$\Delta\lambda\f$ of the coupling parameter of the fractional
  molecule,
- if \f$\lambda + \Delta\lambda\f$ stays within \f$[0,1]\f$ — **\f$\lambda\f$-change**: rescale the
  fractional molecule and compute \f$\Delta U\f$,
- if the selected bin crosses a boundary, reject; no CBMC retrace/regrowth is
  attempted on the Widom-only path,
- accept or reject and record the \f$\lambda\f$ histogram.

Acceptance rules (\f$\Delta\eta = \eta(\lambda_\mathbf{n}) - \eta(\lambda_\mathbf{o})\f$):

\f[
\text{acc}_{\lambda} = \min\left(1,
 e^{-\beta\Delta U_\mathrm{full}+\Delta\eta}\right).
\f]

Reference: A. Torres-Knoop, S.P. Balaji, T.J.H. Vlugt, and D. Dubbeldam,
J. Chem. Theory Comput. **10**, 942-952 (2014).
<https://doi.org/10.1021/ct4009766>

----------------------------------------------------------------------------------

## Parallel tempering <a name="parallel-tempering"></a>

Keyword: `"ParallelTemperingSwapProbability"` (system move)

<!-- figure of the move: parallel-tempering -->
\image html mc_move_parallel-tempering.png "Two replicas at neighbouring state points exchange their configurations." width=686px
\image latex mc_move_parallel-tempering.png "Two replicas at neighbouring state points exchange their configurations." width=11.6cm

The two panels are two replicas of the same system at neighbouring state points, here a colder, ordered one
(blue) and a hotter, disordered one (red). The double arrow is the exchange: after an accepted move the
configuration of each replica continues at the state point of the other.
<!-- end of the figure of the move -->

Attempts to exchange compatible **mobile configuration state** between two
adjacent systems at different state points. Replicas
trapped in low-temperature/high-density local minima are released by passing
through the more mobile replicas, dramatically improving ergodicity.

Steps:

- use the ordered adjacent pair supplied by the MC driver,
- ignore the dispatcher-supplied component,
- reject before drawing the acceptance variate unless the Hamiltonians and
  mobile topologies are compatible. The implementation deliberately supports
  only rigid, whole-molecule, reaction-free replicas: force fields,
  component/atom definitions, fractional-slot layouts, and framework topology
  must match; flexible components, any fractional slots, any reaction
  definitions, either external field, or incompatible framework boxes reject,
- evaluate the exchange acceptance factor (below),
- upon acceptance, swap adsorbate atoms/dynamics, molecules, integer counts,
  adsorbate charge, and mobile constraints/degrees of freedom. For
  framework-free boxes the simulation boxes also swap; framework boxes and
  framework atom prefixes remain fixed. Rebuild Ewald, energies, loading,
  charges, and indexing from the accepted mobile configuration.

Temperature, pressure, fugacity, move settings, force field/Hamiltonian, and
all other thermodynamic **state-point parameters stay attached to their system
index**; frameworks also stay attached to their replicas. The compatible mobile
configurations, not state points or frameworks, move between replicas.

Acceptance rule (equal Hamiltonians, different temperatures):

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1,
  e^{(\beta_B - \beta_A)\,(U_B - U_A)}\right)
\f]

For systems at different pressures the factor
\f$(p_B/p_A)^{\,N_B - N_A}\f$ multiplies the ratio (hyper-parallel tempering for
open systems), where \f$N_A\f$ and \f$N_B\f$ are total **integer** molecule
counts; reserved fractional slots are excluded. Different or otherwise
incompatible Hamiltonians are rejected because this move has no complete
cross-Hamiltonian evaluator.

Useful for: systems with rugged free-energy landscapes: low-temperature
adsorption, strongly binding sites, phase transitions, and whenever a series of
state points (an isotherm or isobar) is computed anyway — the replicas then
improve each other's sampling at no extra cost.

References: G. Yan and J.J. de Pablo, *Hyper-parallel tempering Monte Carlo:
Application to the Lennard-Jones fluid and the restricted primitive model*,
J. Chem. Phys. **111**, 9509-9516 (1999). <https://doi.org/10.1063/1.480282>;
K. Hukushima and K. Nemoto, *Exchange Monte Carlo Method and Application to
Spin Glass Simulations*, J. Phys. Soc. Jpn. **65**, 1604-1608 (1996).
<https://doi.org/10.1143/JPSJ.65.1604>

----------------------------------------------------------------------------------

## Reaction ensemble moves <a name="reaction-ensemble-moves"></a>

Reaction-ensemble Monte Carlo (RxMC) samples chemical reaction equilibria
without simulating the reaction dynamics: a reaction step deletes the reactant
molecules and inserts the product molecules according to the stoichiometry,
with the ideal-gas partition functions of the species entering the acceptance
rule. Reactions are defined in the input via `"Reactions"` with stoichiometric
coefficients \f$\nu_i\f$ (negative for reactants, positive for products).
Every reaction is assigned to exactly one move through its `"Move"` value.
Each dispatcher samples uniformly only from reactions whose assignment equals
that move; an empty filtered list rejects. If more than one reaction move
probability is enabled, `"Move"` is mandatory. An explicit assignment must name
one of the five reaction moves and its matching probability must be enabled.
Serial assignments require a serial probability; parallel assignments require
a conventional/parallel probability. Thus a reaction is never accidentally
sampled by two algorithms.

The two non-CBMC implementations,
`ReactionConventionalCFCMC` and `ReactionCFCMC`, insert molecules with
`equilibratedIdealGasMoleculeRandomInBox` (rigid reference geometry, or an
ideal-gas Boltzmann conformation for flexible components — the same helper used
by `Swap` / `SwapCFCMC`). `ReactionCBMC`,
`ReactionConventionalCBCFCMC`, and `ReactionCBCFCMC` use CBMC growth/retrace.

### Reaction (CBMC) <a name="reaction-cbmc"></a>

Keyword: `"ReactionCBMCProbability"` (system move)

<!-- figure of the move: reaction-cbmc -->
\image html mc_move_reaction-cbmc.png "The reactants (A and B) are retraced and removed and the products (C) are grown, or the reverse." width=686px
\image latex mc_move_reaction-cbmc.png "The reactants (A and B) are retraced and removed and the products (C) are grown, or the reverse." width=11.6cm

The example is the reaction A + B ⇌ C. The left panel shows the reactant molecules A (blue) and B (orange) that
are selected. In the right panel they are removed (faded) and the product molecule C (green) is grown with CBMC;
the thin dashed circles are its trial positions. The backward reaction reads the picture from right to left.
<!-- end of the figure of the move -->

Performs one reaction step in the forward or backward direction using CBMC to
insert the products and retrace the reactants, including flexible components.

Steps:

- select a random box,
- select uniformly among reactions assigned to `ReactionCBMC` and choose
  forward/backward with probability 1/2,
- reject unless every consumed component has enough integer molecules; select
  the required distinct integer molecules uniformly,
- first grow the molecules on the produced side at random positions with CBMC,
  excluding all selected consumed molecules and all reaction-fractional slots
  from the growth background,
- then retrace the selected molecules on the consumed side with CBMC, using
  the nested backgrounds described below,
- accept or reject the combined deletion/insertion.

Order of growth and retracing: the inserted molecules are grown one
after the other in a *fixed* order — ascending component index, and within a
component in the order of the stoichiometric count — where each newly grown
molecule is added to the background, so molecule \f$k\f$ is grown in the presence
of the trial configurations of molecules \f$1 \ldots k-1\f$ (and with the
consumed molecules excluded).

For detailed balance the retrace of the removed (reactant) group must
reproduce the environments of the reverse move's growth: retraced molecule
\f$k\f$ must see exactly the group members \f$1 \ldots k-1\f$ and not the members
\f$k+1 \ldots m\f$. Operationally this corresponds to retracing in the *opposite*
order of growth, removing each molecule from the system after its weight has
been computed (equivalently: same order, with nested partial environments).
The implementation uses these nested environments: molecule \f$k\f$ of the removed
group is retraced with the members \f$k+1 \ldots m\f$ excluded from the background
while the members \f$1 \ldots k-1\f$ remain present, so each intra-group
interaction enters the Rosenbluth weights and the energy bookkeeping exactly
once, mirroring the sequential growth of the reverse move. The CB/CFCMC
reaction variants use the same nesting; the explicitly named conventional
variants do not use Rosenbluth sampling.

Acceptance rule (forward direction, ideal-gas partition functions per unit
volume \f$q_i\f$):

\f[
\text{acc}(\mathbf{o} \rightarrow \mathbf{n}) = \min\left(1,
   \prod_i \left(q_i V\right)^{\nu_i}\,
   \prod_i \frac{N_i!}{(N_i + \nu_i)!}\;
   \frac{\prod_\text{products} W(\mathbf{n})/W^\text{IG}}{\prod_\text{reactants} W(\mathbf{o})/W^\text{IG}}\;
   e^{-\beta(\Delta U_\mathrm{Ewald}+\Delta U_\mathrm{tail}+\Delta U_\mathrm{pol})}\right)
\f]

The correction outside the nested CBMC weights includes the reciprocal
Ewald and tail differences for the entire group. With polarization enabled,
the move also evaluates the change in polarization energy for the combined
replacement and commits the updated fields on acceptance. This requires
full Ewald electrostatics.

Useful for: chemical equilibria (e.g. ammonia synthesis, esterification,
propene metathesis) in bulk phases and inside nanoporous catalysts, including
the shift of reaction equilibria by confinement.

References: W.R. Smith and B. Triska, *The reaction ensemble method for the
computer simulation of chemical and phase equilibria*, J. Chem. Phys. **100**,
3019-3027 (1994). <https://doi.org/10.1063/1.466443>;
J.K. Johnson, A.Z. Panagiotopoulos, and K.E. Gubbins, *Reactive canonical Monte
Carlo: a new simulation technique for reacting or associating fluids*, Mol.
Phys. **81**, 717-733 (1994). <https://doi.org/10.1080/00268979400100481>

### Reaction conventional CFCMC (parallel) <a name="reaction-conventional-cfcmc"></a>

Keyword: `"ReactionConventionalCFCMCProbability"` (system move)

<!-- figure of the move: reaction-conventional-cfcmc -->
\image html mc_move_reaction-conventional-cfcmc.png "Fractional molecules (hatched) of both sides are present: the products are scaled with lambda and the reactants with 1 - lambda." width=313px
\image latex mc_move_reaction-conventional-cfcmc.png "Fractional molecules (hatched) of both sides are present: the products are scaled with lambda and the reactants with 1 - lambda." width=5.3cm

The box holds fractional molecules (hatched) of both sides of the reaction A + B ⇌ C at the same time: the
reactants A and B, coupled with \f$1-\lambda\f$, and the product C, coupled with \f$\lambda\f$. Moving the dot
along the axis under the box couples one side while it decouples the other. Past the right end the products become
whole molecules and whole reactant molecules become the new fractional ones (a forward reaction); past the left
end the reverse happens.
<!-- end of the figure of the move -->

Parallel Rx/CFC version of the reaction step: the system permanently carries
fractional molecules of *both* the reactants and the products of the reaction,
coupled through a single parameter \f$\lambda\f$: the products are scaled with
\f$\lambda\f$ and the reactants with \f$1 - \lambda\f$, so the reaction proceeds gradually as
\f$\lambda\f$ moves from 0 to 1. A Wang-Landau bias \f$\eta(\lambda)\f$ flattens the reaction
path. When \f$\lambda\f$ crosses a boundary, an actual chemical reaction is performed
with the wrapped \f$\lambda\f$.

Steps:

- select a random box,
- select uniformly among reactions assigned to
  `ReactionConventionalCFCMC` and having initialized parallel fractional-slot
  vectors; reject if none,
- draw \f$\lambda_\mathbf{n} = \lambda_\mathbf{o} + \Delta\lambda\f$,
- if \f$\lambda_\mathbf{n}\f$ stays within \f$[0,1]\f$ — **\f$\lambda\f$-change**: rescale all fractional
  molecules of the reaction (reactants to \f$1-\lambda_\mathbf{n}\f$, products to \f$\lambda_\mathbf{n}\f$)
  and compute \f$\Delta U\f$,
- if \f$\lambda_\mathbf{n} > 1\f$ — **forward reaction** at the wrapped
  \f$\lambda' = \lambda_\mathbf{n} - 1\f$: the (nearly fully coupled) product fractional molecules
  become whole molecules in place; independently and uniformly selected whole reactant molecules
  become the new reactant fractional molecules at \f$\lambda'\f$; the nearly decoupled
  reactant fractional molecules are deleted; new nearly decoupled product
  fractional molecules are placed with conventional uniform position and
  orientation proposals,
- if \f$\lambda_\mathbf{n} < 0\f$ — **backward reaction**: the mirror image,
- accept or reject.

This path has `useCBMC=false`: it does not compute Rosenbluth growth/retrace
weights. The complete group energy difference is evaluated explicitly. Old
scalings are restored on any construction or Metropolis rejection; molecule
promotion, demotion, deletion, insertion, lambda-bin update, and Ewald
acceptance occur only after acceptance.

Acceptance rules (\f$q_i\f$ the ideal-gas partition function of component \f$i\f$,
\f$\nu_i\f$ signed stoichiometric coefficients of the attempted direction, \f$N_i\f$
whole-molecule counts, \f$\Delta\eta = \eta(\lambda_\mathbf{n}) - \eta(\lambda_\mathbf{o})\f$):

\f[
\text{acc}_{\lambda} = \min\left(1,
 e^{-\beta\Delta U_\mathrm{full}+\Delta\eta}\right)
\f]

\f[
\text{acc}_\text{rxn} = \min\left(1,
   \prod_i \left(q_i V\right)^{\nu_i}
   \prod_i \frac{N_i!}{(N_i + \nu_i)!}\;
   e^{-\beta \Delta U_\mathrm{full} + \Delta\eta}\right)
\f]

Useful for: reaction equilibria in dense phases (liquid-phase reactions,
reactions at high loading in nanoporous materials) where direct
deletion/insertion of whole molecules fails.

References: T.W. Rosch and E.J. Maginn, *Reaction Ensemble Monte Carlo
Simulation of Complex Molecular Systems*, J. Chem. Theory Comput. **7**,
269-279 (2011). <https://doi.org/10.1021/ct100615j>;
A. Poursaeidesfahani, R. Hens, A. Rahbari, M. Ramdin, D. Dubbeldam, and
T.J.H. Vlugt, *Efficient Application of Continuous Fractional Component Monte
Carlo in the Reaction Ensemble*, J. Chem. Theory Comput. **13**, 4452-4466
(2017). <https://doi.org/10.1021/acs.jctc.7b00092>

### Reaction conventional CB/CFCMC (parallel) <a name="reaction-conventional-cbcfcmc"></a>

Keyword: `"ReactionConventionalCBCFCMCProbability"` (system move)

<!-- figure of the move: reaction-conventional-cbcfcmc -->
\image html mc_move_reaction-conventional-cbcfcmc.png "As the parallel reaction move, with the fractional molecules grown and retraced with trial positions (dashed)." width=313px
\image latex mc_move_reaction-conventional-cbcfcmc.png "As the parallel reaction move, with the fractional molecules grown and retraced with trial positions (dashed)." width=5.3cm

The picture is that of the parallel reaction move, with fractional molecules of both sides and one \f$\lambda\f$
axis. The nearly decoupled fractional molecules that are created and removed when an end of the axis is passed are
grown and retraced with CBMC; the thin dashed circles are the trial positions.
<!-- end of the figure of the move -->

The parallel Rx/CFC reaction move with configurational-bias growth of the
fractional molecules: in the boundary-crossing (reaction) branches the new
nearly decoupled fractional molecules are grown with CBMC using multiple trial
positions and orientations, and the deleted fractional molecules are retraced
with CBMC. Flexible participating components are supported.

Steps:

- select a random box,
- select uniformly among reactions assigned to this move and having initialized
  parallel fractional-slot vectors; reject if none,
- draw \f$\lambda_\mathbf{n} = \lambda_\mathbf{o} + \Delta\lambda\f$,
- if \f$\lambda_\mathbf{n}\f$ stays within \f$[0,1]\f$ — **\f$\lambda\f$-change**: rescale all fractional
  molecules of the reaction (reactants to \f$1-\lambda_\mathbf{n}\f$, products to \f$\lambda_\mathbf{n}\f$)
  and compute \f$\Delta U\f$,
- if \f$\lambda_\mathbf{n} > 1\f$ — **forward reaction** at the wrapped
  \f$\lambda' = \lambda_\mathbf{n} - 1\f$: the (nearly fully coupled) product fractional molecules
  become whole molecules in place; randomly selected whole reactant molecules
  become the new reactant fractional molecules at \f$\lambda'\f$; the nearly decoupled
  reactant fractional molecules are retraced with CBMC (Rosenbluth weight
  \f$W(\mathbf{o})\f$) and deleted; new nearly decoupled product fractional molecules
  are grown with CBMC (Rosenbluth weight \f$W(\mathbf{n})\f$),
- if \f$\lambda_\mathbf{n} < 0\f$ — **backward reaction**: the mirror image,
- accept or reject.

Order of growth and retracing (reaction branches): identical to the
conventional parallel move, but with CBMC weights. The new fractional
molecules are grown with CBMC one after the other in a fixed order (ascending
component index, within a component in the order of the stoichiometric
count), each grown molecule being added to the background of the next. The
deleted fractional molecules are retraced with CBMC using the matching
*nested* environments: molecule \f$k\f$ of the group sees the members
\f$1 \ldots k-1\f$ but not \f$k+1 \ldots m\f$ (equivalent to retracing in the
opposite order of growth with progressive removal), so each retrace weight
reproduces the corresponding growth weight of the reverse move, as required
by detailed balance.

Acceptance rules:

\f[
\text{acc}_{\lambda} = \min\left(1,
 e^{-\beta\Delta U_\mathrm{full}+\Delta\eta}\right)
\f]

\f[
\text{acc}_\text{rxn} = \min\left(1,
   \frac{W(\mathbf{n})/W^\text{IG}(\mathbf{n})}{W(\mathbf{o})/W^\text{IG}(\mathbf{o})}\,
   \prod_i \left(q_i V\right)^{\nu_i}
   \prod_i \frac{N_i!}{(N_i + \nu_i)!}\;
   e^{-\beta \Delta U + \Delta\eta}\right)
\f]

with \f$W(\mathbf{n})\f$ and \f$W(\mathbf{o})\f$ the CBMC Rosenbluth weights of the grown and
retraced fractional molecules.

Useful for: reaction equilibria of flexible molecules in dense phases.

References: T.W. Rosch and E.J. Maginn, J. Chem. Theory Comput. **7**, 269-279
(2011). <https://doi.org/10.1021/ct100615j>; A. Torres-Knoop et al., J. Chem.
Theory Comput. **10**, 942-952 (2014). <https://doi.org/10.1021/ct4009766>

### Reaction CFCMC (serial) <a name="reaction-cfcmc"></a>

Keyword: `"ReactionCFCMCProbability"` (system move)

<!-- figure of the move: reaction-cfcmc -->
\image html mc_move_reaction-cfcmc.png "Only one side of the reaction is fractional (hatched) at a time; trials change lambda or switch the fractional side." width=686px
\image latex mc_move_reaction-cfcmc.png "Only one side of the reaction is fractional (hatched) at a time; trials change lambda or switch the fractional side." width=11.6cm

Only one side of the reaction A + B ⇌ C is fractional at a time: the left panel is the state with fractional
reactants (hatched A and B), the right panel the state with a fractional product (hatched C). The axis under the
panels is the coupling parameter \f$\lambda\f$ of the fractional side; a trial that takes it past an end is
rejected. The double arrow stands for the two sub-moves that switch sides at the same \f$\lambda\f$: the
fractional molecules of one side are replaced by fractional molecules of the other side, or they become whole
while whole molecules of the other side become fractional.
<!-- end of the figure of the move -->

Serial Rx/CFC version of the reaction move: only *one side* of the reaction is
fractional at a time (indicator \f$\delta\f$: reactant side or product side), coupled
through a single \f$\lambda \in [0,1]\f$ with separate bias functions
\f$\eta_\text{reac}(\lambda)\f$ and \f$\eta_\text{prod}(\lambda)\f$ for the two sides. Three
sub-moves change \f$\lambda\f$, flip the fractional side at fixed \f$\lambda\f$, or perform
the reaction on whole molecules.

Steps:

- select a random box,
- select uniformly among reactions assigned to `ReactionCFCMC`; reject if
  there is none or if the active fractional side has no slots,
- select a sub-move: with 50% probability a **\f$\lambda\f$-change**; otherwise, below
  the \f$\lambda\f$ switch point a **fractional reaction**, above it a
  **whole-molecule reaction**,
- **\f$\lambda\f$-change**: draw \f$\lambda_\mathbf{n} = \lambda_\mathbf{o} + \Delta\lambda\f$ (rejected if outside
  \f$[0,1]\f$) and rescale the fractional molecules of the active side,
- **fractional reaction**: delete the fractional molecules of the active side
  and place the other side with `equilibratedIdealGasMoleculeRandomInBox`
  (ideal-gas conformation for flexible components) at the *same* \f$\lambda\f$; \f$\delta\f$ flips and whole-molecule counts
  do not change,
- **whole-molecule reaction**: the fractional molecules of the active side
  become whole molecules in place, and independently and uniformly selected
  distinct whole molecules of
  the other side become the new fractional molecules at the same \f$\lambda\f$;
  \f$\delta\f$ flips, all positions and \f$\lambda\f$ stay the same,
- accept or reject.

This is also a non-CBMC path. Fractional replacement uses explicit full group
energies and therefore has no Rosenbluth ratio. A whole-reaction branch first
guards all required integer counts and chooses distinct integer molecules
uniformly. All transformations and the side-indicator flip commit only on
acceptance.

Acceptance rules (\f$\nu_i^\text{lost}\f$/\f$\nu_i^\text{gained}\f$ the stoichiometric
coefficients of the disappearing/appearing fractional side, \f$\bar\nu_i\f$ the
signed change in the whole-molecule count of component \f$i\f$, and
\f$\Delta\eta\f$ the difference of the side bias functions evaluated at the current
\f$\lambda\f$):

\f[
\text{acc}_{\lambda} = \min\left(1,
   e^{-\beta\Delta U_\mathrm{full}
      +\eta_\delta(\lambda_\mathbf{n})-\eta_\delta(\lambda_\mathbf{o})}\right)
\f]

\f[
\text{acc}_\text{frac} = \min\left(1,
   \prod_i \left(q_i V\right)^{\nu_i^\text{gained} - \nu_i^\text{lost}}\,
   e^{-\beta \Delta U_\mathrm{full} + \Delta\eta}\right)
\f]

\f[
\text{acc}_\text{whole} = \min\left(1,
   \prod_i \frac{N_i!}{(N_i + \bar\nu_i)!}\;
   e^{-\beta\Delta U_\mathrm{full}+\Delta\eta}\right)
\f]

Note that the fractional reaction carries the \f$(q_i V)^{\nu_i}\f$ factors but no
factorials (whole-molecule counts unchanged), while the whole-molecule
reaction carries the factorials but no \f$(q_i V)^{\nu_i}\f$ factors (the total
number of molecules per component, whole plus fractional, is unchanged).

Useful for: the same problems as the parallel scheme; the serial scheme keeps
only one fractional set at a time, which simplifies the simulation and
improves efficiency for many systems.

References: T.W. Rosch and E.J. Maginn, J. Chem. Theory Comput. **7**, 269-279
(2011). <https://doi.org/10.1021/ct100615j>;
A. Poursaeidesfahani, R. Hens, A. Rahbari, M. Ramdin, D. Dubbeldam, and
T.J.H. Vlugt, J. Chem. Theory Comput. **13**, 4452-4466 (2017).
<https://doi.org/10.1021/acs.jctc.7b00092>

### Reaction CB/CFCMC (serial) <a name="reaction-cbcfcmc"></a>

Keyword: `"ReactionCBCFCMCProbability"` (system move)

<!-- figure of the move: reaction-cbcfcmc -->
\image html mc_move_reaction-cbcfcmc.png "As the serial reaction move, with the fractional molecules grown and retraced with trial positions (dashed)." width=686px
\image latex mc_move_reaction-cbcfcmc.png "As the serial reaction move, with the fractional molecules grown and retraced with trial positions (dashed)." width=11.6cm

The picture is that of the serial reaction move, with one side of the reaction fractional at a time and one
\f$\lambda\f$ axis. The fractional molecules that are inserted when the fractional side switches are grown with
CBMC, and the ones that are removed are retraced; the thin dashed circles are the trial positions.
<!-- end of the figure of the move -->

The serial Rx/CFC reaction move with configurational-bias growth: in the
fractional-reaction sub-move the new fractional molecules are grown with CBMC
(multiple trial positions and orientations) and the removed ones are retraced
with CBMC. Flexible participating components are supported.

Steps:

- select a random box,
- select uniformly among reactions assigned to `ReactionCBCFCMC`; reject if
  there is none or if the active fractional side has no slots,
- select a sub-move: with 50% probability a **\f$\lambda\f$-change**; otherwise, below
  the \f$\lambda\f$ switch point a **fractional reaction**, above it a
  **whole-molecule reaction**,
- **\f$\lambda\f$-change**: draw \f$\lambda_\mathbf{n} = \lambda_\mathbf{o} + \Delta\lambda\f$ (rejected if outside
  \f$[0,1]\f$) and rescale the fractional molecules of the active side,
- **fractional reaction**: retrace the fractional molecules of the active side
  with CBMC (Rosenbluth weight \f$W(\mathbf{o})\f$) and delete them; grow fractional
  molecules of the other side with CBMC at the *same* \f$\lambda\f$ (Rosenbluth
  weight \f$W(\mathbf{n})\f$); \f$\delta\f$ flips, the whole-molecule counts do not change,
- **whole-molecule reaction**: the fractional molecules of the active side
  become whole molecules in place, and independently and uniformly selected
  distinct whole molecules of
  the other side become the new fractional molecules at the same \f$\lambda\f$;
  \f$\delta\f$ flips, all positions and \f$\lambda\f$ stay the same,
- accept or reject.

Order of growth and retracing (fractional reaction): as in the serial CFCMC
move, but with CBMC weights. The new fractional molecules are grown with CBMC
in a fixed order (ascending component index, within a component in the order
of the stoichiometric count), each grown molecule being added to the
background of the next; the removed fractional molecules are excluded from
the growth background. The removed fractional molecules are retraced with
CBMC using the matching *nested* environments — retraced molecule \f$k\f$ sees
the group members \f$1 \ldots k-1\f$ but not \f$k+1 \ldots m\f$, equivalent to
retracing in the opposite order of growth with progressive removal — so each
retrace weight reproduces the corresponding growth weight of the reverse
move, as required by detailed balance.

Acceptance rules (notation as in [Reaction CFCMC (serial)](#reaction-cfcmc)):

\f[
\text{acc}_{\lambda} = \min\left(1,
   e^{-\beta \Delta U + \eta_\delta(\lambda_\mathbf{n}) - \eta_\delta(\lambda_\mathbf{o})}\right)
\f]

\f[
\text{acc}_\text{frac} = \min\left(1,
   \frac{W(\mathbf{n})/W^\text{IG}(\mathbf{n})}{W(\mathbf{o})/W^\text{IG}(\mathbf{o})}\,
   \prod_i \left(q_i V\right)^{\nu_i^\text{gained} - \nu_i^\text{lost}}\,
   e^{-\beta \Delta U + \Delta\eta}\right)
\f]

\f[
\text{acc}_\text{whole} = \min\left(1,
   \prod_i \frac{N_i!}{(N_i + \bar\nu_i)!}\;
   e^{-\beta \Delta U + \Delta\eta}\right)
\f]

with \f$W(\mathbf{n})\f$ and \f$W(\mathbf{o})\f$ the CBMC Rosenbluth weights.

Useful for: reaction equilibria of flexible molecules in dense phases with the
serial (single fractional set) bookkeeping.

References: T.W. Rosch and E.J. Maginn, J. Chem. Theory Comput. **7**, 269-279
(2011). <https://doi.org/10.1021/ct100615j>; A. Torres-Knoop et al., J. Chem.
Theory Comput. **10**, 942-952 (2014). <https://doi.org/10.1021/ct4009766>

----------------------------------------------------------------------------------

For the derivations of these acceptance rules and implementation details, see:

> D. Dubbeldam, A. Torres-Knoop, and K.S. Walton, *On the Inner Workings of
> Monte Carlo Codes*, Mol. Simul. **39**, 1253-1292 (2013).
> <http://dx.doi.org/10.1080/08927022.2013.819102>
