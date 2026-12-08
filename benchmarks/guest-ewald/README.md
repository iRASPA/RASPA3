# Incremental Ewald accuracy benchmark

This single-threaded C++20 program checks the guest–guest permanent electrostatic energy in the [RASPA3 Ewald implementation](../../src/raspakit/mbx/guest_ewald.h). It generates 495 rigid CO₂ molecules in a periodic box with the dimensions of a 2 × 2 × 5 Mg-MOF-74 supercell. The calculation includes only the guest molecules. The initial positions and orientations are random, with a minimum intermolecular site separation of 2.8 Å.

From the repository root, build and run a short check with a C++20 compiler:

```sh
c++ -std=c++20 -O2 benchmarks/guest-ewald/accuracy.cpp -o guest-ewald-accuracy
./guest-ewald-accuracy --samples 3 --chain 20 --seed 2024 --alpha 0.4
```

The full defaults are 100 trials per move type, 100,000 committed moves, seed 2024, and two screening parameters (0.4 and 0.6 Å⁻¹). Repeat `--alpha` to supply several values. The real-space cutoff is 9 Å. The program runs independently of MBX, CUDA, and a RASPA build.

The first table compares each incremental energy change with a full recomputation over the same reciprocal vectors (precision 10⁻⁶). It covers translation, rotation, reinsertion, insertion, deletion, cutoff crossings, and the empty cell. The chain checks cumulative numerical drift by committing every trial and comparing against a full recomputation. A final table shows reciprocal-sum truncation errors against a tighter direct sum (10⁻¹³). All energies are in kcal/mol of simulation boxes.

The program reports numerical differences and single-thread kernel timings. For pass/fail regression tests, see the [standalone energy tests](../../tests/mbx-tests/guest_ewald_standalone.cpp) and the [MBX reference tests](../../tests/mbx-tests/guest_ewald_mbx.cpp). The synthetic chain does not perform Metropolis sampling.
