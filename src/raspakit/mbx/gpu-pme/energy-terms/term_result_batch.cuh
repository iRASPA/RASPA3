#pragma once
#include <cuda_runtime.h>
namespace raspa_term_returns {
enum Kind { Pair, Trimer, Real, Reciprocal };
cudaError_t read(Kind kind, double* host, const double* device, int words,
                 int* countHost=nullptr, const int* countDevice=nullptr);
}
