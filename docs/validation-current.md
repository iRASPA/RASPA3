# Validation record for the 26 October 2026 revision
\page mbx_validation_record Validation record for the 26 October 2026 revision

The R153 tests used the patch subsequently committed as `281772cbd61c805f1a1b713b5dd290187bd0cff9` on base `df7a90656e8e2a8ad276ca8310b161ec61f506af`. The [source binding](validation/r155/SOURCE_BINDING.json) identifies the six files. These counts apply to that revision.

| Test | Result and scope |
| --- | --- |
| R153, MBX enabled | Complete RASPAKit suite: 522/522 executed tests passed, with six additional disabled utilities. Focused MBX suite: 31/31 passed. |
| R153, MBX disabled | 59/59 affected general tests passed. |
| R155 independent repetition | 59/59 affected tests passed with MBX enabled and 59/59 with MBX disabled. The base revision reproduced six failures in 56 affected tests. The 31/31 focused MBX tests also passed on the unchanged MBX source at the base revision. |

Five fixes addressed test setup, finite-difference references or file cleanup. The production change corrected the treatment of duplicate or concentric spherical caps in `structurekit`. MBX energies, MC acceptance, adsorption estimators and force-field parameters matched the base revision byte for byte. R155 repeated the affected tests using identified binaries. The four example runs and snapshot comparisons in that review came from the earlier base revision.

[Full R153 results](validation/r155/r153_FINAL_VERIFICATION.json) · [Independent R155 results](validation/r155/r155_independent_affected_receipts.json) · [Fixes](validation/r155/r153_REPORT.md) · [Reproduction commands](validation/r155/r153_REPRODUCE.md) · [Original verification record](https://github.com/Chung-Research-Group/RASPA3-MBX/blob/fcf3d7a96044f471212f8b3191952b7d92ce362a/docs/validation-current.md)

For validation of later changes, see the [branch test suite](../tests/mbx-tests/README.md) and [CI workflow](../.github/workflows/mbx-validation.yml).
