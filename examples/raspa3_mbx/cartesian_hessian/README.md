# Cartesian Hessian on the MBX potential

This independent postprocessor samples analytical MBX energy gradients in a private system. Coordinates and cell vectors use ångströms. The energy includes the terms configured in the supplied MBX JSON. The Cartesian Hessian has units of kcal mol⁻¹ Å⁻². The routine uses real atoms in the input NRG order.

Build the bridge with the same compiler, C++ runtime and configured MBX headers (`mbx_version.h`) as the installed MBX library, and ensure `numpy` is installed in your Python 3 environment (`pip install numpy` or `conda install numpy`).

**Linux (`.so`):**

```sh
c++ -std=c++17 -O2 -fopenmp -include algorithm -fPIC -shared \
    -I"$MBX_SOURCE/src" -I"$MBX_SOURCE" mbx_gradient_bridge.cpp \
    -L"$MBX_LIB" -lmbx -Wl,-rpath,"$MBX_LIB" \
    -o libmbx_cartesian_gradient.so
python3 check_water_trimer.py --bridge ./libmbx_cartesian_gradient.so \
    --fixture "$MBX_SOURCE/examples/normal_modes"
python3 cartesian_hessian.py --bridge ./libmbx_cartesian_gradient.so \
    --nrg "$MBX_SOURCE/examples/normal_modes/input.nrg" \
    --mbx-json "$MBX_SOURCE/examples/normal_modes/mbx.json" \
    --active all --step 0.00001 --output water_trimer.npz
```

**macOS Conda (`.dylib`):**

```zsh
"$CONDA_PREFIX/bin/clang++" -std=c++17 -stdlib=libc++ -O2 -fopenmp -include algorithm -fPIC -shared \
    -I"$CONDA_PREFIX/include" -I"$MBX_SOURCE/src" -I"$MBX_SOURCE" mbx_gradient_bridge.cpp \
    -L"$CONDA_PREFIX/lib" -L"$MBX_LIB" -lmbx -Wl,-rpath,"$MBX_LIB" -Wl,-rpath,"$CONDA_PREFIX/lib" \
    -o libmbx_cartesian_gradient.dylib
python3 check_water_trimer.py --bridge ./libmbx_cartesian_gradient.dylib \
    --fixture "$MBX_SOURCE/examples/normal_modes"
```

`--active` accepts distinct zero-based real-atom indices in the desired order, for example `0,1,2`. All interactions with the remaining atoms are retained at fixed positions. For a periodic calculation, retain the periodic electrostatics settings in the MBX configuration. An optional `--box` supplies nine row-major cell-vector components. A singular, left-handed or non-finite override is rejected.

The NPZ contains the raw Cartesian `hessian`, starting `xyz_angstrom`, `energy`, `gradient`, `active_atoms`, `step_angstrom`, `max_asymmetry` and `units`. Rows are gradient components and columns are displacement coordinates. Each active atom costs six gradient evaluations, followed by one at the restored starting coordinates. In periodic systems the cell remains fixed during displacement.

Compare the raw asymmetry, repeat at half the displacement and check a directional second difference of energy. Flexible Cartesian displacements include water intramolecular distortions. Rigid-coordinate curvatures or normal-mode frequencies require an appropriate constraint treatment or mass weighting. A fixed-environment submatrix gives a local curvature, and a general snapshot may have a nonzero gradient or negative curvature.
