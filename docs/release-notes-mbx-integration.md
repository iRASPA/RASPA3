# RASPA3 MBX integration

The Molecular Thermodynamics and Advanced Processes Lab (MTAP Lab, Chung Research Group) at Pusan National University contributed the RASPA3 Monte Carlo interface to MBX and the nested Monte Carlo implementation for sampling with guest induction. The interface was built and tested with the Paesani Lab's [MBX v1.4.0](https://github.com/paesanilab/MBX/releases/tag/v1.4.0), commit [`0e01b75b`](https://github.com/paesanilab/MBX/commit/0e01b75b47611d7d51f27a34b112bdc5e2090a50).

The integration includes [RASPA3 v3.1.0](https://github.com/iRASPA/RASPA3/releases/tag/v3.1.0) and also provides the two-dimensional NVT + W method for binary mixtures.

## Features

- Build the rigid-molecule Monte Carlo interface with `-DBUILD_MBX=ON`. Select MBX for a system with `UseMBX` and `MBXSettingsFile`. RASPA supports Morse and Lennard–Jones pair potentials for framework–guest interactions. The bundled Mg-MOF-74 example uses fitted Lennard–Jones parameters together with MBX guest interactions and electrostatics. [Build instructions](../INSTALLATION.md) · [CO₂ adsorption input](../examples/raspa3_mbx/6_gcmc_co2_mg_mof74/README.md)
- For supported CO₂ systems, `MBXCacheFrameworkField` reuses the fixed framework’s reciprocal-space electrostatic potential on a particle-mesh Ewald (PME) grid. `MBXReuseFrameworkSiteFields` also reuses the framework electrostatic potential and electric field at guest sites with unchanged coordinates. The framework contribution is reevaluated at sites that move. `MBXReuseStateEnergy` reuses the energy of a matching configuration, with separate cache entries for the reference and full potentials. [Cache options](mbx-cbmc-block.md)
- For single-component grand-canonical Monte Carlo in one rigid framework at fixed volume, `MBXCBMCBlockLength` sets the number of attempted moves per block. Translation, rotation, configurational-bias Monte Carlo (CBMC) reinsertion and CBMC insertion or deletion use a reference potential that omits induction. A Metropolis test on the change in induction energy for all guest molecules accepts or rejects the whole block. `MBXBlockDuringEquilibration` applies the same sampling method during equilibration. [Sampling and restart behavior](mbx-cbmc-block.md)
- Enable `MBXBlockWasteRecycling` to obtain waste-recycling estimates of mean adsorbed molecule count and mean potential energy. For each completed production block, the proposed configuration contributes with the block acceptance probability and the starting configuration with the rejection probability. [Estimator and output fields](mbx-cbmc-block.md)
- Use `TrackMBXInductionFraction` to estimate the signed contribution of induction to the total interaction energy. The percentage is 100 times the sum of induction energies divided by the sum of interaction energies sampled at the same production reporting intervals. After a rejected block, the configuration used for sampling is its starting configuration.
- For a binary mixture, the two-dimensional NVT + W method of Chen and Lin collects virtual insertion and deletion statistics at fixed molecule counts `(N₁,N₂)`. Combining the transition probabilities between neighboring particle-number macrostates gives their relative equilibrium probabilities. [Chen and Lin (2023)](https://doi.org/10.1021/acs.langmuir.3c02466) · [CALF-20 window and reconstruction](../examples/advanced/2d_nvt_w_calf20/README.md)

## Bug fixes

- A rigid-molecule MBX CBMC deletion or whole-molecule reinsertion is rejected when the classical guest–guest overlap criterion assigns zero probability to regenerating the original position and orientation in the reverse move. The simulation continues with the original coordinates and molecule count. [Reverse-proposal regression](../tests/mbx-tests/verify_cbmc_retrace_support.py)

For the MTAP Lab manuscript describing the RASPA3–MBX integration and the associated software references, see [Citation and credit](../README.md#citation-and-credit).
