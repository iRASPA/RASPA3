#include <algorithm>
#include <cstddef>
#include <omp.h>

// Leave randomness and reductions on the caller. Each worker writes an independent trial slot.
extern "C" int raspa_cbmc_trial_workers(std::size_t count, void* data, void (*evaluate)(void*, std::size_t))
{
  int workers = 1;
  const int limit = static_cast<int>(std::min(count, static_cast<std::size_t>(omp_get_max_threads())));
  if (limit <= 1 || omp_in_parallel())
  {
    for (std::size_t i = 0; i < count; ++i) evaluate(data, i);
    return workers;
  }
#pragma omp parallel num_threads(limit)
  {
#pragma omp single nowait
    workers = omp_get_num_threads();
#pragma omp for schedule(static)
    for (std::size_t i = 0; i < count; ++i) evaluate(data, i);
  }
  return workers;
}
