# H₂O–CO₂ adsorption in CALF-20 with 2D NVT + W

This classical example samples four H₂O and four CO₂ molecules in a 3 × 3 × 3 CALF-20 supercell at 295 K. The reservoir pressure used for trial insertion/deletion is 97 kPa. Use the `raspa-2d-tmmc` build preset with `env-linux-2d-tmmc.yml`. Run the built `raspa3` in this directory, or copy an installed example to a writable directory and run `./run`. [Build instructions](../../../README.md#building)

The short input uses 2 initialization, 2 equilibration and 20 production cycles. Both bounds are 4 for each component, fixing $(N_{\rm H_2O},N_{\rm CO_2})=(4,4)$. Translation, rotation and reinsertion sample configurations at this composition. `SwapProbability` collects unbiased acceptance probabilities for virtual CBMC insertion and deletion, including attempts to leave the window.

The single production row in `tmmc/tmmc_statistics.txt` lists the macrostate index, component counts and five collection-matrix elements in order: diagonal, H₂O deletion, H₂O insertion, CO₂ deletion, CO₂ insertion. The five elements sum to the number of production attempts up to rounding. The remaining columns give the bias, histogram estimate of log macrostate probability, visit count and mean potential energy in RASPA internal units. [TMMC input and output](../../../docs/manual/commands.md#joint-particle-number-windows-for-transition-matrix-monte-carlo)

## Direct Widom insertions and composition windows

To also measure fugacity by Widom test-particle insertion, retain `SwapProbability` and add `"WidomProbability": 1.0` to each component. Its JSON move statistics give the trial count under `Widom` and the measured Rosenbluth weight and fugacity under `widom`. At fixed particle count and volume, $f_i=(N_i+1)k_{\rm B}T/(V\langle W_i\rangle)$.

Run one window per neighboring particle-number pair to reconstruct the joint macrostate probability distribution with [mpd.ipynb](../../../mpd.ipynb). Insertion/deletion connects counts one molecule apart. Distinct lower and upper bounds instead sample a range of compositions within a single run. [Chen and Lin, 2D NVT + W](https://doi.org/10.1021/acs.langmuir.3c02466)

The CIF, force field and component definitions come from [the original CALF-20 inputs](https://github.com/Chung-Research-Group/RASPA3-MBX/tree/0140ee08d18f90e42eb12a409b3aeb6410c68147/tmmc/nvt_w/base).
