#pragma once

#include <cstddef>

// As the other functions of the companion (guest_pme_cuda.h): MBX imports them weakly, so that a program
// without the companion needs none of them at link or load time.
#ifdef MBX_GPU_PME_IMPORT
#define MBX_GPU_FRAMEWORK_IMPORT MBX_GPU_PME_IMPORT
#else
#define MBX_GPU_FRAMEWORK_IMPORT
#endif

// Creation returns nullptr if the immutable operator does not fit in device memory.
// The CPU reciprocal potential has helPME's [z][y][x] layout. Lattice and dual
// store the three direct and reciprocal (without 2*pi) vectors as consecutive rows.
struct mbx_gpu_framework_field;
extern "C" MBX_GPU_FRAMEWORK_IMPORT mbx_gpu_framework_field* mbx_gpu_framework_field_create(
    const int* dims, const double* lattice9, const double* dual9, const double* grid,
    std::size_t nhost, const double* host_xyz, const double* host_q,
    double alpha, int order, double cutoff2);
extern "C" MBX_GPU_FRAMEWORK_IMPORT void mbx_gpu_framework_field_destroy(mbx_gpu_framework_field*) noexcept;
extern "C" MBX_GPU_FRAMEWORK_IMPORT void mbx_gpu_framework_field_set_site_reuse(mbx_gpu_framework_field*, bool) noexcept;
// Activation is scoped by the caller and local to its thread. The handle is not shared.
extern "C" MBX_GPU_FRAMEWORK_IMPORT mbx_gpu_framework_field* mbx_gpu_framework_field_set_active(mbx_gpu_framework_field*) noexcept;
extern "C" MBX_GPU_FRAMEWORK_IMPORT mbx_gpu_framework_field* mbx_gpu_framework_field_active() noexcept;

// Coordinates and results reside on the device. Results are owned by the handle
// and are consumed before the next sample on the same thread.
extern "C" MBX_GPU_FRAMEWORK_IMPORT void mbx_gpu_framework_field_sample(
    mbx_gpu_framework_field* f, int nsites, const double* device_xyz, const double* cell, const int* dims,
    int order, double alpha, double cutoff, const double** device_phi, const double** device_field);
#define MBX_HAS_RASPA_GPU_WATER_FRAMEWORK 1
