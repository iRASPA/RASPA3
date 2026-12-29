# RASPA3-MBX release synchronization
\page mbx_upstream_sync RASPA3-MBX release synchronization

The `mbx-integration` branch includes RASPA3 v3.1.0 and upstream revision `e33c4ae7`. For the integration features, see the [release notes](release-notes-mbx-integration.md). The [original synchronization report](https://github.com/Chung-Research-Group/RASPA3-MBX/blob/fcf3d7a96044f471212f8b3191952b7d92ce362a/docs/mbx-upstream-sync.md) records the August 2026 merge, its conflict decisions and the historical test results.

## MBX energy definition

For rigid guests, the Monte Carlo potential is

```text
U = U_external_field + U_framework_guest_vdw + U_framework_tail
  + E_2B + E_3B + E_4B + E_dispersion
  + (E_permanent - E_bare_framework_permanent) + E_induction .
```

RASPA evaluates the external potential and the short-range framework–guest pair and tail terms. MBX evaluates the many-body terms and electrostatics. The bare-framework reference removes the constant contribution of the fixed framework charges. The raw one-body term is reported separately. MBX energies in kcal/mol are converted to RASPA internal units before summation. See [site order, units and energy calls](mbx-maintenance.md).

Two input features do not change this definition. The reuse of state energies is on by default. It returns the stored result of an earlier MBX evaluation of the same configuration. [Reuse rules](mbx-cbmc-block.md#reusing-the-energy-of-a-known-configuration) The numerical PME settings of the MBX terms are in the MBX settings file. Six keys of `simulation.json` can replace them for one system. [PME keys](mbx-maintenance.md#mbx-pme-settings-in-simulationjson)

## Delayed acceptance

The force field of `force_field.json` stays complete and serves as the proposal. A move is first tested with its usual classical acceptance rule, including the Rosenbluth and activity factors. MBX is evaluated only for a move that passes, and a second test accepts it with probability

```text
min(1, exp(-beta [dU - dU_classical]))
```

where `dU` is the change of the potential above and `dU_classical` the change of the classical energy. The two tests together satisfy detailed balance for `U`. The output lists, per move, how many trials reached the second test and how many passed it. `"MBXDelayedAcceptance": false` tests every move once, on `U`; the moves inside a [polarization block](mbx-cbmc-block.md) and the insertions and deletions that transition-matrix Monte Carlo records are always tested once, so that the recorded acceptance probabilities are those of `U`. Isotropic volume moves use a single MBX test by default. With both `MBXDelayedAcceptance` and `MBXVolumeDelayedAcceptance` enabled, the classical NPT test includes the pressure–volume work and volume Jacobian, and the second test applies the energy correction above. A move tested once is still screened for classical overlap between molecules.

The MBX systems are kept between evaluations: a move updates the coordinates of a kept system instead of building a new one, and the energy of the current configuration is remembered (`MBXReuseStateEnergy`).

<a id="supported-mbx-execution-surface"></a>

## Supported MBX moves and ensembles

| Calculation | Supported conditions |
| --- | --- |
| Rigid-molecule Monte Carlo | One system. Translation, rotation, CBMC reinsertion, conventional or CBMC insertion/deletion, hybrid MC, and Widom test-particle insertion. |
| Constant-pressure Monte Carlo | Isotropic volume changes for a framework-free box without an external field. |
| Transition-matrix Monte Carlo | One fixed-volume system, fixed host, one- or multi-component particle-number windows. [Window definitions](manual/commands.md#joint-particle-number-windows-for-transition-matrix-monte-carlo) |
| Single-point energies | `EnergyEvaluation` reads a rigid-guest coordinate snapshot and evaluates the energy. [Snapshot inputs](manual/restart.md#evaluating-the-energy-of-a-coordinate-snapshot) |
| Nested Monte Carlo | Rigid pure fluids and mixtures in one bulk box or fixed framework. Fixed-composition bulk NPT uses separate full-energy volume trials. The [block acceptance rule](mbx-cbmc-block.md#acceptance-rule) restores the full induction energy. |

The reported pressure tensor is the molecular virial of the sampled energy: the retained classical terms plus the gradients and virial of MBX. NPT volume moves use the imposed reservoir pressure and the recomputed full energy. Hybrid MC integrates the rigid molecules with the same gradients and accepts the trajectory on the full energy. Separate opt-in modes cover flexible bulk MB-pol water (`MBXFlexibleWater`), live flexible frameworks via `HybridMC` (`docs/energy-bias-insertion.md`), and fixed-cell UFF host sampling (`docs/mbx-joint-hmc.md`), while general flexible-guest sampling, molecular dynamics, CFCMC, Gibbs and reaction moves fall outside the rigid-molecule interface.

For Mg-MOF-74 Morse comparisons, check the tail correction in both force fields. The legacy fork omitted the Morse tail even when requested. Use the direct CPU pair calculation for Morse interactions. [Historical Morse audit](https://github.com/Chung-Research-Group/RASPA3-MBX/blob/fcf3d7a96044f471212f8b3191952b7d92ce362a/docs/mbx-upstream-sync.md#scientific-compatibility-warning)

## Restart compatibility

Use the [restart guide](manual/restart.md) for supported coordinate and binary restarts. A binary restart contains the text of the MBX settings of the first run. That text includes the PME values that `simulation.json` gave. The system archive has no new field for the six PME keys and for the default of the state-energy reuse. Checkpoints written by the RASPA3.0.21-MBX fork or by earlier development versions are not read: start those runs again.

### Archive version numbers shared with upstream

The fork stores fields that upstream does not have in archives whose version numbers upstream also increments. Check these at every upstream merge (`git diff upstream/main -- '*.cpp' | grep -n versionNumber`):

| Archive | Upstream | Fork | How the fork tells them apart |
| :--- | :--- | :--- | :--- |
| `ForceField` | 1, 2 (guest-field flag) | plain 1; tag `0x4D42…` \| layout 1 (guest-field flag, orientation rows, switch radius) or layout 2 (+ PHAST settings); older fork files plain 2..6 | Tagged versions cannot collide. A plain 2 is read in the upstream layout unless its bytes show the fork layout; for the external-field types `None`/`GridFile` the enclosing `System` version (≥ 5 = fork) decides. Upstream moving `ForceField` to 3 or more collides with the old fork files 3..6. |
| `System` | 4 | 5 (energy-bias settings) | Not yet: upstream moving to 5 collides. Move the fork fields under a tag then, and revisit the `ForceField` plain-2 hint. |
| `RunningEnergy` | 2 | 3 (`frameworkInternal`), 4 (`phastMBD`) | Written as 1 or 2 unless `frameworkInternal` or `phastMBD` is non-zero; upstream moving to 3 collides with files that carry those terms. |
| `EnergyStatus` | 2 | 3 (`phastMBD`) | Written as 2 unless `phastMBD` is non-zero; upstream moving to 3 collides with PHAST-MBD checkpoints. |

Energy-bias maps are not stored in the binary restart. They are rebuilt from the restored host when the run continues, so on a flexible or UFF host a restart in production continues with a map of the host at the restart, not the map fixed at the start of production. Each map gives an exact kernel; the change is one state-dependent switch per restart.

## Verification performed

The [October validation record](validation-current.md) identifies the tested commit, suite sizes and known exclusions. For the configuration and test commands for a new revision, see the [MBX validation workflow](../.github/workflows/mbx-validation.yml) and [regression suite](../tests/mbx-tests/README.md).

## Keeping each repository's root README

The lab and official repositories maintain their own `README.md`. The release workflow takes that file from the current lab `main` and checks it again before promotion. READMEs in subdirectories merge normally.

For a manual merge, fetch the target and source first. From a checkout of the lab repository, create a local integration branch with the **destination first**. For example, to prepare a PR against official `main` (`upstream`), using the intended changes on `lab-feature`:

```sh
git fetch upstream main
python3 .github/scripts/sync_release.py merge-branch upstream/main lab-feature pr/lab-feature
git diff --exit-code upstream/main...pr/lab-feature -- README.md
```

Review the remaining diff and push the new branch to the fork for the PR. For an incoming merge, use `origin/main` as the target and the official tag or commit as the source. The helper creates a local branch and leaves the current checkout in place. If other paths conflict, resolve them on a branch based on the destination, restore the root README from that destination before committing, and repeat the diff check. Use this procedure for cross-repository merges; GitHub's **Sync fork** button bypasses it.

<a id="published-release-synchronization-19-november-2026"></a>

## Published-release synchronization

The fork's [synchronization workflow](../.github/workflows/sync-upstream-release.yml) runs from downstream `main` at 04:23 UTC daily. If enabled, it processes the oldest pending [official stable release](https://github.com/iRASPA/RASPA3/releases) by its tagged commit. A manual dispatch defaults to a dry run.

1. The workflow merges the tag into `sync-to-upstream/<tag>`. Resolve conflicts there and rerun the workflow.
2. CI tests the candidate SHA with MBX enabled and disabled, including native tests, the applicable bundled examples and TMMC regressions.
3. After validation, the workflow checks the branch tips again and fast-forwards downstream `main` and, when present, `mbx` in an atomic push. The independent `2d-tmmc` branch and official upstream PRs follow separate review processes.

For permission requirements, see the [workflow configuration](../.github/workflows/sync-upstream-release.yml) and [archived operational instructions](https://github.com/Chung-Research-Group/RASPA3-MBX/blob/fcf3d7a96044f471212f8b3191952b7d92ce362a/docs/mbx-upstream-sync.md#published-release-synchronization-19-november-2026).
