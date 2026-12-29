# MBX model and parameter catalog
\page mbx_models MBX model and parameter catalog

The [model index](../src/raspakit/mbx/gpu-pme/generated/catalog.json) records the scalar and gradient selectors from [MBX 1.4.0 at 0e01b75](https://github.com/paesanilab/MBX/tree/0e01b75b47611d7d51f27a34b112bdc5e2090a50). It includes MB-nrg, MB-pol and related built-in models. Fitted coefficients remain in the original distributions. Keep their [licenses](https://github.com/paesanilab/MBX/blob/0e01b75b47611d7d51f27a34b112bdc5e2090a50/LICENSE) and cite the [model papers](https://github.com/paesanilab/MBX/blob/0e01b75b47611d7d51f27a34b112bdc5e2090a50/README.md#associated-publications-and-how-to-cite).

| Family | MBX identifiers |
|---|---|
| Water | `h2o`, `mbpbe` |
| Cations | `li+`, `na+`, `k+`, `rb+`, `cs+` |
| Anions | `f-`, `cl-`, `br-`, `i-` |
| Carbon dioxide | `co2`, `co2_archive`, `co2cm5100`, `co2cm595`, `co2cm590`, `co2cm5875`, `co2cm585`, `co2cm580` |
| Other molecules and atoms | `ch4`, `h2`, `n2o5`, `nh3`, `nh3pbe0d3bj`, `ar`, `he` |
| Optional build | `nma` requires `--enable-potential-nma`. This fit differs from the published solvated NMA model. |

| Term | Built-in combinations | Additional NMA | Generated CUDA polynomials |
|---|---:|---:|---:|
| 1B | 15 | 1 | 0 |
| 2B | 44 | 1 | 44 |
| 3B | 14 | 0 | 14 |
| 4B | 1 | 0 | 0 |

The 76 combinations share 63 parameter sets. The six CM5 variants reuse the standard CO₂ 1B and CO₂–water 2B terms. Only standard `co2` has a fitted pure CO₂ trimer here. The archive variant has its own water dimer. Water 4B is disabled by default. Check individual tuples before selecting a mixture. A monomer ID alone does not imply a complete cross potential, available CBMC force-field parameters or a dedicated GPU solver.

## Look up models and examples

Run from the RASPA source root with Python 3.9 or newer. The first two queries work without MBX.

```bash
G=src/raspakit/mbx/gpu-pme/generated
python3 -B "$G/catalog.py" --model co2cm590
python3 -B "$G/catalog.py" --example 012 --periodic
```

[Upstream settings](../src/raspakit/mbx/gpu-pme/generated/pef-settings.json) preserve the MBX section of 30 [example cases](https://github.com/paesanilab/MBX/tree/0e01b75b47611d7d51f27a34b112bdc5e2090a50/examples/PEFs) with isolated and periodic variants. The command prints the MBX section as JSON. Check the box, cutoffs, interaction exclusions and TTM settings before using one. For instance, 007 omits the Li⁺–water–water polynomial and 012 retains it. Case 035 omits the CO₂ trimer. The periodic version of 042 selects a TTM methane–water pair. These examples do not change RASPA defaults. See \ref mbx_options "MC and CUDA options".

## Extract numerical parameters locally

Use a clean checkout before preparing the CUDA companion. Choose a new destination outside version control.

```bash
git clone https://github.com/paesanilab/MBX.git "$HOME/MBX-reference"
git -C "$HOME/MBX-reference" checkout --detach 0e01b75b47611d7d51f27a34b112bdc5e2090a50
python3 -B src/raspakit/mbx/gpu-pme/generated/catalog.py "$HOME/MBX-reference" --export "$HOME/mbx-parameters-1.4.0"
python3 -B tests/mbx-tests/check_parameter_catalog.py "$HOME/MBX-reference"
```

The extractor verifies source fingerprints before exporting. The local archive includes fit arrays and nonlinear parameters in `fits.json`, monomer sites and exclusions in `sites.json`, and native short-range dispersion tables in `dispersion.json`. It also preserves the upstream formulas, license, example inputs and checksums. Water charges depend on geometry. The exported tables document MBX and do not override its runtime. The regression checks source consistency, CUDA tuple coverage and export integrity. They do not establish the physical accuracy of every model.

## Other releases

[Supplemental sources](../src/raspakit/mbx/gpu-pme/generated/additional-sources.json) pin the separate [MB-DFT branch](https://github.com/paesanilab/MBX/tree/ad02cd3c6db7d75a2f257ef674dca1ad540311b3), [MB-pol(2023)](https://github.com/PhilipZhu/MBX/tree/959fd14ca54595a1cfd8bfec8c9dc07caac6d2f7), [PIFS](https://github.com/PhilipZhu/MBX/tree/0323c435a1f78dfc125226b2aaad789178777042), its [CMake distribution](https://github.com/paesanilab/Data_Repository/tree/43f941392532668f8a7dbe3c4629bfb16f161f05/MB-pol_PIFS), and [protonated glycine 1B and glycine–water 2B sources](https://github.com/paesanilab/Data_Repository/tree/43f941392532668f8a7dbe3c4629bfb16f161f05/protonated_glycine). Download them separately with the following command. It verifies each file without installing code or changing the current MBX build.

```bash
python3 -B src/raspakit/mbx/gpu-pme/generated/supplements.py "$HOME/mbx-alternate-releases"
```

These releases require separate integration and validation. Upstream lists DM21 water, some other DFT water models, published solvated NMA, linear alkanes and polyalanine as available by request. The catalog excludes those fits and the five dummy or test identifiers.
