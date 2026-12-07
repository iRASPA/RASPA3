# H₂O–CO₂ adsorption in CALF-20 with 2D NVT + W

The `raspa-2d-tmmc` CMake preset and `env-linux-2d-tmmc.yml` build the classical application used by this example.

After installing the app and examples, copy this directory to a writable location and run `./run` there. In a source checkout, run the built `raspa3` directly from the example directory. [Installation guide](https://github.com/Chung-Research-Group/RASPA3-MBX/blob/mbx/INSTALLATION.md)

The conventional force field describes four H₂O and four CO₂ molecules in a 3 × 3 × 3 CALF-20 supercell at 295 K and a reservoir pressure of 97,000 Pa. The input runs 2 initialization cycles, 2 equilibration cycles and 20 production cycles as a short functionality test.

Setting both particle-number bounds to 4 fixes the macrostate at (N_H₂O, N_CO₂) = (4, 4). Translation, rotation and reinsertion sample configurations at this composition. The transition-matrix Monte Carlo (TMMC) collection matrix accumulates the unbiased acceptance probabilities for attempted insertions and deletions of each species, even when a move would leave the window.

Read `tmmc/tmmc_statistics.txt`. The single production row lists the macrostate index and the two species’ molecule counts. The next five entries are collection-matrix elements for remaining in the same macrostate, deleting or inserting H₂O, and deleting or inserting CO₂, in that order. Their sum equals the number of production move attempts up to rounding. The remaining columns give the bias, the histogram estimate of the log macrostate probability, the number of visits and the mean potential energy in RASPA internal units.

The CIF, force field and component definitions come from `tmmc/nvt_w/base` in Chung-Research-Group/RASPA3-MBX at commit `0140ee08d18f90e42eb12a409b3aeb6410c68147`. The simulation input selects its (4, 4) window and shortens the run for this example.

## Direct Widom insertions and composition windows

The supplied input uses `SwapProbability` to record the acceptance probabilities of virtual CBMC insertions and deletions. To estimate fugacity by Widom test-particle insertion as well, add `"WidomProbability": 1.0` to each component and retain `SwapProbability`. Each component's JSON move statistics then report the trial count under `Widom` and the measured Rosenbluth weight and fugacity under `widom`. For fixed volume and particle number, the measured fugacity satisfies `f_i = (N_i + 1) k_B T / (V <W_i>)`. Both types of virtual trial leave the fixed populations unchanged.

To reconstruct the joint macrostate probability distribution with `mpd.ipynb`, run one fixed-composition calculation for each pair of particle numbers on a contiguous grid. An insertion or deletion connects `N_i` to `N_i ± 1`. Windows four molecules apart therefore require results for the intervening macrostates. A run with distinct lower and upper bounds samples a range of compositions in a single window.
