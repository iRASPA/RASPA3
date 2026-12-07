#pragma once

#include <cstddef>

// Creation returns nullptr if the immutable operator does not fit in device memory.
// The CPU reciprocal potential has helPME's [z][y][x] layout. Lattice and dual
// store the three direct and reciprocal (without 2*pi) vectors as consecutive rows.
struct mbx_gpu_framework_field;
extern "C" mbx_gpu_framework_field* mbx_gpu_framework_field_create(
    const int* dims, const double* lattice9, const double* dual9, const double* grid,
    std::size_t nhost, const double* host_xyz, const double* host_q,
    double alpha, int order, double cutoff2);
extern "C" void mbx_gpu_framework_field_destroy(mbx_gpu_framework_field*) noexcept;
extern "C" void mbx_gpu_framework_field_set_site_reuse(mbx_gpu_framework_field*, bool) noexcept;
// Activation is scoped by the caller and local to its thread. The handle is not shared.
extern "C" mbx_gpu_framework_field* mbx_gpu_framework_field_set_active(mbx_gpu_framework_field*) noexcept;
extern "C" mbx_gpu_framework_field* mbx_gpu_framework_field_active() noexcept;
