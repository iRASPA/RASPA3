# Histogram reweighting (WHAM)
\page driver_reweighted_histogram Histogram reweighting (WHAM)

`"SimulationType" : "ReweightedHistogram"`

This driver runs the replica-exchange simulation of
[hyper-parallel tempering](\ref driver_hyper_parallel_tempering) over a grid
of temperatures and pressures, and then combines the samples of all replicas
with the *weighted histogram analysis method* (WHAM). The result is not a set
of isotherm points but a continuous surface: the loading, and other averages,
at any temperature and pressure inside (and somewhat beyond) the simulated
grid. For a fluid in a box the same analysis gives the vapour-liquid
coexistence curve.

## The idea: one simulation, many state points

A grand-canonical simulation at inverse temperature \f$\beta\f$ and fugacity
\f$f\f$ visits a configuration with \f$N\f$ molecules and energy \f$U\f$ with
probability

\f[
P(N, U;\,\beta, f) = \frac{\Omega(N, U)\; e^{-\beta U}\,(\beta f)^{N}}{\Xi(\beta, f)} ,
\f]

where \f$\Omega(N,U)\f$ is the *density of states*: the number of
configurations with that \f$N\f$ and \f$U\f$ (the factors \f$V^N/N!\f$ are
absorbed in it). The density of states does not depend on the temperature or
the fugacity. It is a property of the system alone; the state point only
enters through the known factor \f$e^{-\beta U}(\beta f)^N\f$.

So a histogram \f$H(N,U)\f$ measured at one state point gives an estimate of
\f$\Omega\f$, up to a constant,

\f[
\Omega(N, U) \propto H(N, U)\; e^{+\beta U}\,(\beta f)^{-N} ,
\f]

and with \f$\Omega\f$ the distribution at *another* state point
\f$(\beta', f')\f$ follows by putting the new factor back,

\f[
P(N, U;\,\beta', f') \propto H(N, U)\; e^{-(\beta' - \beta) U}\,
\left(\frac{\beta' f'}{\beta f}\right)^{N} .
\f]

This is single-histogram reweighting (Ferrenberg and Swendsen, 1988). It
works only close to the simulated state point. Far from it the new
distribution has its weight where the histogram has few or no counts: the
estimate is then dominated by the noise in the tail of the histogram.

## Combining several simulations

Simulations at several state points cover different regions of \f$(N,U)\f$.
Each gives its own estimate of \f$\Omega\f$, good where its histogram is well
filled. The question is how to combine them, when each estimate has an
unknown normalization \f$\Xi_i\f$.

Let run \f$i\f$ (at \f$\beta_i, f_i\f$) have \f$n_i\f$ samples and histogram
\f$H_i(N,U)\f$. Write \f$g_i = -\ln \Xi_i\f$ for its dimensionless free
energy. The expected count in a bin is

\f[
\langle H_i(N,U)\rangle = n_i\;\Omega(N,U)\; e^{\,g_i - \beta_i U + N\ln(\beta_i f_i)} .
\f]

The counts are (nearly) Poisson distributed, so the relative error of the
estimate of \f$\Omega\f$ from run \f$i\f$ is \f$1/\sqrt{\langle H_i\rangle}\f$.
The combination of the estimates with the smallest variance weights each run
in proportion to its expected count. Carrying that out gives the WHAM
equations,

\f[
\Omega(N,U) = \frac{\displaystyle\sum_i H_i(N,U)}
{\displaystyle\sum_i n_i\; e^{\,g_i - \beta_i U + N\ln(\beta_i f_i)}} ,
\f]

\f[
e^{-g_i} = \sum_{N,U} \Omega(N,U)\; e^{-\beta_i U + N\ln(\beta_i f_i)} .
\f]

The first equation has a transparent reading: the numerator is the total
number of samples that fell in the bin, from all runs together, and the
denominator is the number that *should* have fallen there, per unit of
\f$\Omega\f$, given where the runs were. The second equation is just the
normalization of each run. The two depend on each other and are solved
together.

The same equations follow from maximizing the likelihood of the observed
histograms, which shows that WHAM is the statistically optimal estimate
given binned data. In the limit of infinitely narrow bins it becomes the
multistate Bennett acceptance ratio (MBAR).

## Solving the equations

The solver estimates the initial \f$g_i\f$ by integrating the sampled
mean loading and energy along the replica grid. Each new temperature row
starts from the preceding sampled temperature at the same pressure. The
integration then follows the pressure ladder. At each iteration the solver
computes \f$\Omega\f$ from the first equation and tests how closely the
current \f$g_i\f$ satisfy the second. It evaluates the sums in log space,

\f[
\ln\Omega(N,U) = \ln M(N,U) - \ln\sum_i n_i\; e^{\,g_i - \beta_i U + N\ln(\beta_i f_i)} ,
\f]

with \f$M = \sum_i H_i\f$, because the terms span hundreds of orders of
magnitude; the sums are log-sum-exp operations. Only differences of the
\f$g_i\f$ are determined, since \f$\Omega\f$ has an arbitrary overall
constant. The driver fixes the first sampled free energy to zero. A damped
Newton step uses the curvature of the WHAM likelihood on the remaining
sampled states. If the curvature matrix is ill-conditioned, the step fails to
decrease the objective, or there are more than 128 free variables, the solver
uses the fixed-point update. Both paths test the same fixed-point residual.

When every sampled and requested temperature is the same, the Boltzmann
factor cancels at each energy. The solver combines all samples at a given
\f$N\f$, retaining the weighted energy sum at each count for the heat of
adsorption. The density-of-states file retains its energy bins. A different
requested temperature activates the full \f$(N,U)\f$ calculation.

## Automatic BET ladders

WHAM starts an automatic pressure ladder from the Henry and saturation
scouts, which derive their random streams from `RandomSeed`. Set
`"WHAMNumberOfPressures": "auto"` to budget approximately one pressure
interval per two units of estimated thermodynamic length.
At constant temperature, integrating \f$\sqrt{\mathrm{Var}(N)}\f$ over
log fugacity gives a length bounded by
\f$\sqrt{\Delta\langle N\rangle\,\Delta\ln f}\f$. The sizing heuristic
uses the box filling ceiling and log pressure span as proxies. It rounds
\f$1+\sqrt{N_{\max}\ln(P_0/P_{\min})}/2\f$ up to a multiple of eight
and clips the count to 16–64. A ceiling of 625 over 7.2 decades gives 56
pressures per temperature. The overlap checks still determine whether
the ladder connects. An integer selects an exact count. Omission retains
the original thread-based sizing. The resolved count and worker limit
are recorded in `initialization.numberOfPressures` and `initialization.workerThreads`.

With `"WHAMAdaptivePressureLadder"` enabled, WHAM uses swaps and
integer loadings to place the interior replicas. For CFCMC with automatic
equilibration, the first opportunity to move the ladder comes after a full
equilibration interval. Intermediate replicas can
still be filling during initialization even when the top pressure appears
equilibrated. CBMC and runs with a fixed equilibration length use the
second half of initialization for their first placement.

Each adjacent pair contributes a distance
\f$\sqrt{-\ln[(a+0.5)/(m+1)]}\f$ for \f$a\f$ accepted swaps in \f$m\f$
attempts. For measured loading overlap below 2%, WHAM uses
the larger of this distance and the loading separation
\f$|\mu_i-\mu_{i+1}|/\sqrt{\sigma_i^2+\sigma_{i+1}^2+1}\f$.
This distinguishes gaps of different sizes even when no swaps succeed.
WHAM places interior points at equal cumulative distances in log
pressure, moves three quarters of the way there, and limits each gap
to twice the uniform log spacing. It preserves both endpoints.

Placement requires one temperature, at least three automatic pressures,
at least 32 attempts per pair and a nonzero equilibration stage. With
a swap sweep every ten cycles, 1280 initialization cycles give each pair
32 attempts in the second half. WHAM defers placement while the top
replica is still filling. During automatic equilibration it can retry
on weak overlap, with at most eight placements including any initial adjustment.
It waits at least two check intervals between placements and reserves
three intervals after the last move. Each change restarts the loading
comparisons. Moved CFCMC replicas retain their learned lambda bias and
discard transition counts and stability checks from the old pressure.
With Wang–Landau they clear their histogram and resume adaptation with a
step of at least eight times the convergence threshold.

### Placement for the BET area

A ladder of equal overlap spends its pressures where the loading changes.
The BET area depends on the loading at the monolayer point, the maximum of
\f$n(1-x)^2\f$ with \f$x=P/P_0\f$. In a microporous material the
micropores are full there and the loading hardly changes, so that such a
ladder has only a few pressures near this point. With `"ComputeBET"`, WHAM therefore places
the ladder once more during automatic equilibration, as soon as the \f$\lambda\f$ biases are
ready, neighboring pressures overlap and the replica at the highest pressure has filled. It does not
wait for stationary loadings, because those of the old ladder can take longer than everything after
the placement.

The loadings measured since the last drift give \f$\ln\Pi(N)\f$. For every
pair of neighboring loadings, the counts of all replicas together determine
the ratio of their probabilities by conditional maximum likelihood.
Per independent sample of every replica \f$i\f$, WHAM measures
\f$\ln\Pi\f$ with the information
\f[
\mathbf{I}=\sum_i\left[\mathrm{diag}(\mathbf{p}_i)-\mathbf{p}_i\mathbf{p}_i^T\right],
\f]
where \f$\mathbf{p}_i\f$ is the loading distribution of replica \f$i\f$.
The loading \f$n_m\f$ at the monolayer point has the variance
\f$\mathbf{c}^T\mathbf{I}^{-1}\mathbf{c}\f$, with
\f$\mathbf{c}=\partial n_m/\partial\ln\Pi\f$. This gradient includes the
shift of the monolayer point itself, which dominates when the maximum is flat.
The point is the one that the BET analysis accepts: the largest maximum inside a
valid BET window. If the pores fill above the BET region, as in COF-5, \f$n(1-x)^2\f$
can have a higher maximum after that step, which does not determine the area.
If the isotherm has no valid window, WHAM uses the largest maximum of all.

Half of the pressures keep equal overlap from the lowest to the highest
pressure. The others are added one at a time, each where the variance of
\f$z=\mathbf{I}^{-1}\mathbf{c}\f$ over the loading distribution is largest,
which is where another replica lowers the variance of \f$n_m\f$ most.
Either half has at most about twice the variance it would have with all
pressures, whatever the material. WHAM uses more pressures for the overlap
if neighbors would otherwise share less than 2%. It leaves the ladder
unchanged if there is no monolayer point below the highest pressure or if
the prediction shows no gain. The moved replicas then have to
pass the equilibration checks.

Replicas that were still filling can put an early placement in the wrong place.
WHAM therefore repeats the calculation with the loadings of the converged
ladder. It places the ladder again only if the predicted gain is larger than
the gain that was predicted for the first placement.
If two neighbors of a placed ladder lose their overlap later on, because a
slow replica went on to another loading, one pressure moves from where the
ladder is densest to the middle of the gap. The others stay.

The entry `betPlacement` in `initialization.ladderRefinements` gives the
monolayer pressure, the number of pressures kept for the overlap, and the
predicted factor by which the variance decreases. The prediction counts
independent samples and leaves out the differences in correlation time.

### Records

Explicit grids and all production pressures stay fixed.
`initialization.ladderRefinements` records each adjustment.
`wham/isotherm_ladder.reweighted_histogram.txt` describes the initial fit.
`wham/production_ladder.reweighted_histogram.txt` gives the final pressure
and fugacity of each replica. Replica filenames retain the initial pressures
so that a restart appends to the same files.

WHAM restart format 2 saves the bias method, transition matrices and
stability checks together with the ladder statistics. RASPA 3.1.0
checkpoints use format 1 and resume with Wang–Landau.

## Learning the fractional bias

By default, each WHAM replica trains its own one-dimensional transition
matrix during initialization and equilibration. For a grand-canonical
CFCMC or CB/CFCMC swap it proposes a step of one bin in either direction
with equal probability. Insertion connects the last bin to the first and
deletion reverses this link. Each direction accumulates the physical
Metropolis probability before biasing, including rejected proposals.
An impossible proposal contributes zero and counts as a trial.

For neighboring bins \f$i,j\f$, the desired bias difference is
\f$B_j-B_i=\ln(\bar P_{ji}/\bar P_{ij})\f$. Every 16 attempts per bin,
WHAM fits these differences around the ring by weighted least squares.
For each direction, support equals the sum of probabilities divided by
the largest probability observed, or zero when all attempts fail.
The smaller of the two directional supports gives the weight of the link.
Links below two units of support are left free to absorb the closure
error, and so are links with more than twice as many attempts from one
of their two bins as from the other. With the right bias these numbers
are equal: when they are not, the first few attempts gave a wrong mean,
and the bias that followed keeps the replica away from the bin that
could correct it. Across the free links a bounded correction favors less
visited bins.
Each update changes the relative bias between any two bins by at most
two log units. Equilibration starts with the learned bias and fresh counts.

Automatic equilibration requires a connected chain of links with at least
32 trials and 16 units of support in each direction, and about equally
visited ends (within the same factor of two). One edge may be missing.
Two consecutive bias comparisons must each show a change of at most 0.25
log units, measured as the range of the change across bins.
Short loading intervals accumulate until there are at least four new
proposals from each bin and enough attempts for a matrix update.
`output.equilibration.lambdaMatrices` reports the final checks.
Production freezes the bias and uses the ordinary swap proposal range.
`"WHAMLambdaBiasMethod" : "WangLandau"` selects histogram adaptation
during equilibration instead.

## Automatic run lengths

Automatic equilibration compares successive loading batches across all
replicas. Eight subblock means per batch estimate the uncertainty of the
difference. For slow phase changes, WHAM estimates positive lag-one
correlation \f$\rho\f$ between subblock means and multiplies each batch
mean variance by \f$1+2\sum_{k=1}^{7}(1-k/8)\rho^k\f$. A constant batch
retains zero variance. The latest variances appear in
`output.equilibration.lastLoadingMeanVariances`.
The tolerance is the largest of three standard errors, 1% of the
current mean and 0.25 molecule. Two comparisons must pass in succession.
If the streak is zero at a multiple of eight batch lengths, WHAM doubles
the batch length up to eight times the original interval, provided three
new batches fit before the cycle limit. Each pressure adjustment discards
partial batches and restores the original interval. Checkpoints preserve
the current duration in `output.equilibration.loadingBatchCycles` when
extended. Overlap and lambda checks continue at the original cadence.
Once two loading comparisons have passed, equilibration can finish at
any such check. A gap, continued filling or a pressure adjustment resets
the loading streak before WHAM decides whether to stop.
The top pressure must show occupancy in at least one of the two batches.
Fractional moves also require convergence of their lambda bias.

For a single temperature with multiple pressures, both checks must also
show overlap across every adjacent pair. WHAM compares normalized
integer-loading histograms over the latest interval. For CFCMC it samples
fully decoupled configurations. A missing histogram or less than 0.5%
common probability mass (the sum of the binwise minima) resets the streak.
Swap rates and loading separation guide placement. Neither zero accepted
swaps nor large separation alone resets the streak or triggers a retry.
The histogram checks also apply when swaps are disabled. WHAM checks for
continued upward drift at the top and, on automatic ladders, requires at
least 80% of a converged saturation scout's mean occupancy.
`output.equilibration.lastOverlap` gives the latest replica and pair statistics.
If overlap remains inadequate after the last adjustment, equilibration
continues until the checks pass or the cycle limit is reached. At the limit
WHAM warns and enters production with equilibration marked unconverged.

Automatic production schedules at least two checks. For short runs they
fall at the midpoint (rounded up) and the last cycle. Each check writes
a summary and any disconnected replica pairs. The JSON field
`disconnectedPairs` in each check and the final analysis reports replica
indices, temperatures, pressures, integer loading ranges and their separation. Entries
with `block` describe isolated blocks, entries with `omittedBlock` describe
jackknife solves, and unlabelled entries describe the full sample.
A zero gap can occur when the ranges intersect but have no sampled count
in common. A disconnected individual block alone does not prevent stopping.
WHAM reuses all samples at each check, grouping them into
contiguous blocks of similar duration. Every replica must contribute to every
block, and the pooled and leave-one-out WHAM solves must converge with
connected overlap. Failed automatic equilibration also prevents an early stop.

Use these top-level settings to stop on 1% BET precision alone.

```json
{
  "NumberOfProductionCycles": "auto",
  "ComputeBET": true,
  "WHAMTargetRelativeBETAreaError": 0.01
}
```

Add `"WHAMTargetRelativeLoadingError": 0.05` to require 5% loading
precision as well. If neither target is supplied, the driver checks only
loading at 1%, even when `ComputeBET` requests a final BET analysis.
Both targets must be finite fractions strictly between zero and one.

- Loading precision uses the jackknife error divided by the mean at
  every requested temperature and pressure, including mean loadings below
  one molecule per box. BET-only runs still report the largest loading error.
- BET precision uses the relative jackknife error of the area. Each check
  reads the area of the pooled isotherm at its monolayer point (see below)
  and finds that point again in all leave-one-block-out isotherms. All of
  them must give positive areas.
  The error that is compared with the target comes from all checks so far: every check estimates the
  variance of the area times the length of the production, and the mean of these, weighted with the length
  at each check, gives the error at the present length. A single check has five blocks, and its error is
  often low by chance.
  A plateau reading cannot satisfy this target. The framework and probe
  properties are required. The first sampled temperature defines the
  saturation pressure and must be included in the reweighting grid.
  Include a loading target when using multiple temperatures.

All enabled targets must pass at two consecutive checks. With BET stopping,
the absolute change in area divided by the previous area must also meet the
BET target. A precise fit after a larger shift starts a new pair of checks.
The monolayer point and the reported window may move between checks. `output.productionChecks` records
`maxRelativeLoadingError`, `betArea` and `betAreaError` (m²/g),
`betRelativeAreaError` (of this check alone), `betPooledRelativeAreaError` (of all checks, the one that is
compared with the target), `betErrorEstimates` (the number of checks in it), `betRelativeChange`, `betWindow`
and the pass counts when available. If any requested temperature fails the sampling checks,
`complete` is false and the entry omits loading and BET estimates.
If automatic equilibration failed, a complete check can still report
estimates, but each enabled target reports convergence as false.
The pooled fit reports `betStatus`. Only `Valid` qualifies for BET precision.
A candidate window ends before the BET ordinate $x/[n(1-x)]$ drops more
than 10% below its highest value since the start of that window. A valid
fit on either side of a filling step takes precedence. If none qualifies,
a drop in the rising region through the maximum of $n(1-x)$ gives
`CondensationLimited`. This flag identifies a feature of the isotherm
and does not establish a phase transition. Other outcomes are
`NoMonolayerPoint`, `Inconsistent`, `PlateauFallback` and `Unavailable`.
Fallback areas are diagnostic only and carry no BET precision estimate.

The area is not taken from the line through that window. It is read at the
**monolayer point**: the relative pressure $x_m$ at which $n(1-x)^2$ has its
maximum. A BET isotherm holds exactly its monolayer there,
$n(x_m)=n_m$ at $x_m=1/(\sqrt C+1)$, so the monolayer capacity is the loading
at that pressure and $C=(1/x_m-1)^2$. This is Rouquerol's third and fourth
criterion without their tolerance: the BET line that touches the isotherm at
$x_m$ reaches its monolayer at the pressure where the isotherm holds it. No
window, line or threshold enters the capacity. The windows keep one task. A
maximum counts only if a window that meets all four criteria contains it, and
of several such maxima the one with the largest $n(1-x)^2$ is taken, which is
the monolayer of the whole surface and not of its strongest sites. Between two
pressures of the grid the isotherm is read through the three points around the
maximum in the coordinates of BET, $x/[n(1-x)]$ against $x$, which is exact
for a BET isotherm at any spacing of the pressures.

If windows pass and none of them contains a maximum of $n(1-x)^2$, the status
is `NoMonolayerPoint`: the pores fill before the monolayer on their walls is
complete, and $n(1-x)^2$ turns only after the filling, where no line is a BET
line. The area of the selected window is then an estimate, as for the other
statuses that are not `Valid`. The window that is reported is the selected one
if it contains the monolayer point and otherwise the straightest valid window
that does. The area of its line is printed next to the area for comparison, and
the JSON field `monolayerPoint` contains `relativePressure`, the number of
`validWindows` that contain the point, the pressures `searchLow` and
`searchHigh` that these span, and `windowLineArea` (m²/g),
`windowLineCapacity` and `windowLineCConstant` of that line. Each production
check has them in `betMonolayerPoint`.


More than one window can be valid, and the area of a line depends on which
one is fitted. The choice is a convention: a small change of the isotherm can
move the fit to another valid window, which is why the area is read at the
monolayer point. The final report also gives the lowest, highest and mean
area of the lines over all valid windows. These are the windows
of at least five pressures and a pressure ratio of at least 1.8 that meet the
criteria of a `Valid` fit. They may extend past the maximum of $n(1-x)$ until
it has fallen by 1%, as the fitted window may. The mean weights a window by
the width of its end points in $\ln x$, so that a dense part of the pressure
grid does not dominate it. The JSON field `validWindows` contains `count`,
`lowestArea`, `highestArea`, `meanArea` and `meanAreaError` (m²/g). Each
production check has them in `betValidWindows`, without the error.

The mean and the range answer different questions.

- The error of the mean is its sampling error, a jackknife estimate that
  searches the valid windows again in each isotherm with one block left out.
  It decreases with longer sampling. Use the mean and its error to compare two
  runs or methods for the same material. The report omits the error if one of
  these isotherms has no valid window.
- The range tells how far the area depends on the choice of the window. It is
  a property of the isotherm and does not decrease with longer sampling, so it
  is not an error of the mean and takes no part in the BET target or in
  stopping the production. Quote it with an area that is compared with
  experiment or with another analysis.

The error of the area is its sampling error: the monolayer point is found
again in each isotherm with one block left out, so the error contains how far
the point moves. Two runs of the same material agree within it. The areas of
the lines need not be spread evenly over their range: with two groups of valid
windows their mean can lie between them, and the area at the monolayer point
need not lie at their mean.

For a valid sampled fit with positive slope, the final BET report checks
how well the line extrapolates above its upper endpoint. Starting at that
endpoint, the scan follows distinct pressures up to the Rouquerol peak
or $P/P_0=0.30$, whichever comes first. Repeated loadings at one pressure
are averaged. The scan stops before $g=n(1-x)$ falls more than 1% or
$y=x/g$ falls more than 2% below their respective running maxima.

The JSON fields `postWindowPoints` and `postWindowEnd` give the count
including the anchor and the last relative pressure. The driver sets
`partialSurfaceWarning` when all three conditions hold.

- `postWindowRouquerolOverhang`, the maximum $g$ divided by its anchor value, is at least 1.10.
- `postWindowBETExcess`, the maximum measured loading divided by the BET prediction at the same pressure, is at least 1.10. This ratio has a floor of one.
- `postWindowSlopeRatio`, the least-squares slope of $y$ against $x$ divided by the fitted slope, is at most 0.75. It is null unless the scan includes at least five distinct pressures and reaches 1.2 times the anchor pressure.

These thresholds screen for systematic excess uptake. Heterogeneous sites
and cooperative filling can both affect the extrapolation. A missing slope
leaves the warning off even on heterogeneous surfaces. The warning changes
neither `betStatus` nor the fit, its uncertainty or production stopping.

After three consecutive complete checks with the same non-valid status,
automatic production can end with the result that the isotherm has no BET area.
`terminationReason` is then `NoMonolayerPoint` when windows pass and none of
them contains a maximum of $n(1-x)^2$, as in the status, and `NoValidBETWindow`
when no window passes. `productionConverged` is `false` in both cases, because
there is no area whose precision could reach the target.
A check counts if the isotherm has no BET area and no isotherm at the edge
of its 95% confidence interval has one either (`noBETWindowWithinError`). Every
leave-one-out isotherm of the block jackknife gives two of these: its deviation
from the pooled isotherm, in both directions, scaled to that interval. Loadings
far below a window can therefore have a large error, as long as no window
depends on them, and a block need not be connected by itself.
Automatic equilibration must have succeeded if enabled. An explicit loading
target still applies at every requested pressure and temperature.
WHAM requires two consecutive loading passes when a loading target is enabled.
Check `output.productionConverged` before using the result.
Independent runs help detect trapping even when the reported precision is high.

Restart format 2 preserves the sample weights, precision targets and
production checks. RASPA 3.1.0 checkpoints use format 1 and resume with
fixed run lengths and unit weight for each saved sample. Checkpoints from
intermediate development builds are unsupported.

## What is sampled

During production every replica records, every `"SampleReweightingEvery"`
cycles, one pair \f$(N, U)\f$: the number of molecules of the adsorbate and
the potential energy. At the end the samples of all replicas are pooled and
binned. With CFCMC the configuration is one of \f$N\f$ molecules only while
every fractional molecule is at \f$\lambda = 0\f$. There every Monte Carlo step
is examined, whether its move was accepted or not, and
`"SampleReweightingEvery"` is not used. The steps of one cycle are strongly
correlated, so each counts for one step of a cycle: the number of samples in
the output is in units of cycles. The replica-exchange swaps of the simulation do not disturb this:
each replica samples its own distribution at all times, which is all WHAM
assumes.

A cycle of this driver is a fixed number of Monte Carlo moves, equal to the
maximum number of molecules, not the current number. Empty and full replicas
then do the same work per cycle and contribute samples at the same rate.

## Reweighting to other state points

With \f$\Omega\f$ known, any average that depends on \f$N\f$ and \f$U\f$ is
available at any temperature and fugacity,

\f[
\langle A\rangle_{\beta, f} =
\frac{\sum_{N,U} A(N,U)\;\Omega(N,U)\; e^{-\beta U}(\beta f)^N}
{\sum_{N,U} \Omega(N,U)\; e^{-\beta U}(\beta f)^N} .
\f]

Taking \f$A = N\f$ on a fine grid of pressures gives a smooth isotherm at
each requested temperature (each pressure is converted to a fugacity with the
Peng-Robinson equation of state). The fluctuations give the isosteric heat by
the same formula as in a single simulation, now as a continuous function of
loading.

For a flexible adsorbate on a temperature ladder, the reweighted results refer
to the true fugacity at every temperature, whatever `"IdealGasRosenbluthWeight"`
the replicas were run with. A replica that was given a weight other than that of
the growth sampled another activity than that of its pressure. The analysis
accounts for this, so its directly measured loading then differs from the
reweighted isotherm at the same temperature and pressure. The self-consistency
check compares each replica with the state it sampled.

**How far can one reweight?** The answer is in the samples. The reweighted
average is a weighted sum over the pooled samples, and when a few samples
carry most of the weight the result is unreliable. The *effective sample
size*,

\f[
n_\text{eff} = \frac{\left(\sum_s w_s\right)^2}{\sum_s w_s^2} ,
\f]

with \f$w_s\f$ the weight of sample \f$s\f$ at the target state point, is
reported with every reweighted point. It is of the order of the number of
samples inside the simulated grid and collapses outside the sampled region of
\f$(N,U)\f$. A second check is the *self-consistency table*: the loading
reweighted to each simulated grid point next to the loading measured directly
there. They must agree within the errors.

## Errors

The errors of the loadings, the BET area and the coexistence are *jackknife* estimates. The production
run is divided into \f$n\f$ blocks, and the WHAM equations are solved again
\f$n\f$ times, each time with one block left out. With \f$\theta\f$ the result from
all samples and \f$\theta_{(i)}\f$ the one without block \f$i\f$, the standard error is

\f[
\sigma = \sqrt{\frac{n-1}{n} \sum_{i=1}^{n} \left(\theta_{(i)} - \theta\right)^2} ,
\f]

multiplied by the Student-t factor of \f$n-1\f$ degrees of freedom. The factor
\f$n-1\f$ corrects for the data the solutions share: for a plain average the
result is identical to the usual block error. The advantage is that every
solve uses most of the samples, so neighbouring state points that overlap in
the run, but not within each block, do not spoil the error.

The output notes in how many blocks the state points do not overlap within the
block: the run is then short. The BET area is read again at the monolayer point of
each of these isotherms, so its error contains how far that point moves; the
range of the areas of the lines over all valid windows is given next to it. No
estimate from one run sees fluctuations slower than a block; compare independent
runs when in doubt.

Solving the equations again captures both the statistical noise of the
histograms and its propagation through the \f$g_i\f$, which a formula based on
the counts alone would not.

## Vapour-liquid equilibrium

For a fluid in a box (no framework) the distribution of the number of
molecules,

\f[
P(N;\,\beta, f) \propto (\beta f)^N \sum_U \Omega(N,U)\, e^{-\beta U} ,
\f]

is bimodal below the critical temperature near the saturation pressure: one
peak at the vapour density, one at the liquid density. At coexistence the two
phases have the same pressure, and since \f$\beta p V = \ln\Xi\f$, each phase
contributes the same amount to the partition function: the two peaks have
*equal weight* (equal area, not equal height). The driver finds the
coexistence fugacity by bisection on the difference of the two areas. The
positions of the peaks give the saturated densities, and the saturation
pressure follows from \f$\beta p V = \ln\Xi\f$ with \f$\Xi\f$ normalized by
the empty box, \f$P(N{=}0) = 1/\Xi\f$.

Two practical points follow from the theory:

- The histograms must connect the two phases. That happens near the critical
  point, where the vapour and liquid peaks merge. The top of the temperature
  ladder should therefore be close to the critical temperature; the lower
  temperatures are then reached by reweighting along the ladder.
- Grand-canonical sampling does not nucleate the liquid from the vapour
  within a simulation. The run should start from a liquid-like configuration,
  so that both phases are visited.

## Requirements and limits

- **Overlap.** The histograms of neighbouring grid points must overlap in
  \f$N\f$ for isothermal reweighting and in \f$(N,U)\f$ across temperatures. This is the same condition as a healthy swap acceptance, so the
  per-pair acceptance table of the replica exchange doubles as an overlap
  diagnostic.
- **One adsorbate.** The histograms are collected over the number of
  molecules of one component. Cations of a fixed number may be present.
- **Permanent bond dipoles.** Use Ewald electrostatics for dipoles on
  the adsorbate or a rigid framework. The sampled energy includes the
  dipole interactions and, when enabled, polarization. Fractional runs
  contribute at λ = 0. The BET scouts and replicas keep the Coulomb
  interval for a dipolar probe even when its site charges are zero.
- **Temperature-independent potentials.** The method reuses each sampled
  energy at all temperatures, so potentials that depend on the temperature
  (Feynman-Hibbs) are refused.
- **Bin width.** Wide bins in \f$U\f$ bias the reweighting in temperature,
  because the energy is treated as constant within a bin; narrow bins have
  few counts but this does not hurt WHAM, which sums the counts.
- Transition-matrix biasing, reactions and identity changes are refused.

## Comparison with transition-matrix Monte Carlo

[Transition-matrix Monte Carlo](\ref driver_parallel_tmmc) also yields the
distribution \f$P(N)\f$ and reweights it in fugacity. It obtains the
distribution from acceptance probabilities instead of visit counts and
forces the simulation to visit all \f$N\f$, which makes it the stronger
method across a first-order transition at one temperature. WHAM keeps the
energy as a second variable and therefore reweights in *temperature* as well,
from one run.

## References

- A.M. Ferrenberg and R.H. Swendsen, *New Monte Carlo technique for studying
  phase transitions*, Phys. Rev. Lett. **61**, 2635 (1988).
- A.M. Ferrenberg and R.H. Swendsen, *Optimized Monte Carlo data analysis*,
  Phys. Rev. Lett. **63**, 1195 (1989).
- S. Kumar, J.M. Rosenberg, D. Bouzida, R.H. Swendsen and P.A. Kollman, *The
  weighted histogram analysis method for free-energy calculations on
  biomolecules. I. The method*, J. Comput. Chem. **13**, 1011 (1992).
- M.R. Shirts and J.D. Chodera, *Statistically optimal analysis of samples
  from multiple equilibrium states*, J. Chem. Phys. **129**, 124105 (2008).
- N.B. Wilding, *Critical-point and coexistence-curve properties of the
  Lennard-Jones fluid: A finite-size scaling study*,
  Phys. Rev. E **52**, 602 (1995).
- A.Z. Panagiotopoulos, *Monte Carlo methods for phase equilibria of fluids*,
  J. Phys.: Condens. Matter **12**, R25 (2000).
- Q. Yan and J.J. de Pablo, *Hyper-parallel tempering Monte Carlo: Application
  to the Lennard-Jones fluid and the restricted primitive model*,
  J. Chem. Phys. **111**, 9509 (1999).
