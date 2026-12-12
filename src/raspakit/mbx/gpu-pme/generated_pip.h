#pragma once

#include <stddef.h>

// One imaged cluster per row and one xyz slab per monomer, in the corresponding
// MBX real atom order. Pass c = nullptr and nc = 0 for dimers. Evaluate either
// all gradients or none. Optional virials are symmetric 3x3 tensors per row.
// Results overwrite their arrays on success only. Energies are in kcal/mol,
// gradients in kcal/mol/angstrom. 0 = success, 1 = unavailable fit, >=2 = error.
extern "C" int raspa_generated_pip_batch(
    const char* a, const char* b, const char* c, size_t na, size_t nb, size_t nc, size_t count,
    const double* xa, const double* xb, const double* xc, double* energies, double* ga, double* gb, double* gc,
    double* virials) noexcept;

extern "C" unsigned long long raspa_generated_pip_gradient_calls() noexcept;
