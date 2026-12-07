# RASPA3–MBX integration

The Molecular Thermodynamics and Advanced Processes Lab (MTAP Lab, Chung Research Group), Pusan National University, contributed the RASPA3 Monte Carlo interface to MBX and nested sampling for polarizable adsorbates. This branch includes [RASPA3 v3.1.0](https://github.com/iRASPA/RASPA3/releases/tag/v3.1.0) and was tested with the Paesani Lab’s [MBX v1.4.0](https://github.com/paesanilab/MBX/releases/tag/v1.4.0) at [`0e01b75b`](https://github.com/paesanilab/MBX/commit/0e01b75b47611d7d51f27a34b112bdc5e2090a50).

## Features

- **Rigid-molecule Monte Carlo.** Build with `BUILD_MBX=ON` and select MBX per system. The supplied Mg-MOF-74/CO₂ example uses fitted Lennard–Jones framework–guest parameters. A separate Mg–CO₂ Morse parameter set is also available. [Build](../INSTALLATION.md#optional-mbx-support) · [Examples](../examples/raspa3_mbx/README.md) · [Morse parameters](../calculations/MOF74-CO2/morse/force_field.json)
- **Electrostatic caching and nested GCMC.** Reuse the fixed framework PME grid, fields at unchanged CO₂ sites, and energies of matching configurations. For one rigid guest species in a fixed framework, sample a fixed number of trial moves under the reference potential and apply a Metropolis test to the change in full-system induction. The method also supports equilibration blocks, optional waste-recycling estimates and a signed induction fraction. [Input options and estimators](mbx-cbmc-block.md)
- **Binary-mixture 2D NVT + W.** Collect virtual insertion and deletion probabilities at fixed particle numbers and reconstruct relative macrostate probabilities from adjacent states. [CALF-20 example](../examples/advanced/2d_nvt_w_calf20/README.md) · [Chen and Lin](https://doi.org/10.1021/acs.langmuir.3c02466)

## Bug fixes

Rigid MBX CBMC deletion and whole-molecule reinsertion now reject the move when the guest–guest overlap criterion gives the original configuration zero reverse proposal probability. [Regression test](../tests/mbx-tests/verify_cbmc_retrace_support.py)

See [Citation and credit](../README.md#citation-and-credit) for the integration manuscript and software references.
