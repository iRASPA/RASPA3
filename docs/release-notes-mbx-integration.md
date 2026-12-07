# RASPA3 MBX integration

The Molecular Thermodynamics and Advanced Processes Lab (MTAP Lab, Chung Research Group) at Pusan National University contributed the RASPA3 Monte Carlo adapter for MBX and the block polarization corrections in this branch. The adapter was built and tested with the Paesani Lab's [MBX v1.4.0](https://github.com/paesanilab/MBX/releases/tag/v1.4.0), commit [`0e01b75b`](https://github.com/paesanilab/MBX/commit/0e01b75b47611d7d51f27a34b112bdc5e2090a50).

The integration includes [RASPA3 v3.1.0](https://github.com/iRASPA/RASPA3/releases/tag/v3.1.0) and also provides the classical binary-mixture NVT+W workflow.

## Features

- Build the rigid-molecule Monte Carlo adapter with `-DBUILD_MBX=ON`. Select the model for a system with `UseMBX` and `MBXSettingsFile`. The Mg-MOF-74 example combines classical host–guest Morse and van der Waals terms with MBX guest interactions. [Build instructions](../INSTALLATION.md) · [CO₂ adsorption input](../examples/raspa3_mbx/6_gcmc_co2_mg_mof74/README.md)
- Reuse the fixed framework's reciprocal-space potential mesh for eligible CO₂ systems with `MBXCacheFrameworkField`. Add `MBXReuseFrameworkSiteFields` to reuse the permanent host potential and field at guest sites with identical coordinates. Sites that move receive newly evaluated fields. `MBXReuseStateEnergy` also permits reuse of matching whole-configuration energies, with separate entries for the full and reference potentials. [Cache options](mbx-cbmc-block.md)
- Group a fixed number of attempted translations, rotations, CBMC reinsertions and CBMC swaps with `MBXCBMCBlockLength`. The ordinary Monte Carlo driver generates a candidate using the energy without induction, then uses the change in full-system induction energy to accept or reject the entire block. This supports one box, one rigid guest component and a fixed framework. `MBXBlockDuringEquilibration` enables the same correction during equilibration. [Sampling and restart behavior](mbx-cbmc-block.md)
- Enable `MBXBlockWasteRecycling` to report endpoint-weighted mean loading and potential energy. Each completed production block contributes the proposed and starting values weighted by the outer acceptance and rejection probabilities. [Estimator and output fields](mbx-cbmc-block.md)
- Track the signed contribution of induced electrostatics with `TrackMBXInductionFraction`. The production estimate is 100 times the sum of the retained induction energies divided by the sum of total interaction energies over the same observations. Rejected proposals retain their starting configuration for the observation.
- Collect virtual insertion and deletion statistics at fixed populations for a binary mixture with the classical two-dimensional NVT+W workflow. Adjacent composition windows provide relative macrostate probabilities. [CALF-20 window and reconstruction](../examples/advanced/2d_nvt_w_calf20/README.md)

## Bug fixes

- Reject a rigid MBX CBMC deletion or whole-molecule reinsertion when the classical guest–guest overlap criterion gives the old pose zero reverse proposal probability. The attempt leaves the configuration and particle count unchanged and the Monte Carlo run continues. [Reverse-proposal regression](../tests/mbx-tests/verify_cbmc_retrace_support.py)
