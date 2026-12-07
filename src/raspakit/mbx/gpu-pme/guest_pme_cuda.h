#ifndef MBX_GUEST_PME_CUDA_H
#define MBX_GUEST_PME_CUDA_H

// Optional MBX companion library. This header does not require the CUDA SDK.
extern "C" void mbx_gpu_pme_require_device();
extern "C" int mbx_gpu_pme_set_enabled(int enabled) noexcept;
extern "C" int mbx_gpu_pme_is_enabled() noexcept;
extern "C" unsigned long long mbx_gpu_pme_call_count() noexcept;
// Provided by the matching MBX dependency, not by the CUDA companion.
extern "C" int mbx_gpu_pme_hook_version();
#define MBX_HAS_RASPA_MC_ELECTROSTATICS 1
#ifdef MBX_HAS_RASPA_GPU_FRAMEWORK_FIELD
#include "framework_field_cuda.h"
// A false result requires the caller to install physical host fields before ordinary evaluation.
extern "C" bool raspa_mbx_try_cuda_framework_electrostatics(void* system, mbx_gpu_framework_field* field);
#endif
extern "C" double raspa_mbx_mc_electrostatics(void* system);

namespace mbx_gpu {

struct Mesh {
    int a, b, c, order;
};

struct Sites {
    int count, degree, components;
    const int* starts;       // [site][axis], first grid point for the periodic spline
    const double* splines;   // [site][axis][derivative][spline index]
    const int* quanta;       // [component][axis], derivative order on each axis
};

// All pointers refer to host memory. Parameters and outputs are in the helPME
// fractional derivative basis. The function overwrites fractional_potential.
// influence_yxz has the native helPME Fourier layout [b][a/2+1][c].
void potential(const Mesh& mesh, const double* influence_yxz,
               const Sites& sources, const double* fractional_parameters,
               const Sites& probes, double* fractional_potential);
}

#endif