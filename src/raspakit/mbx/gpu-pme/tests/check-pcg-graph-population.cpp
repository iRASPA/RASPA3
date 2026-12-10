// LD_PRELOAD on a CO2 trajectory to compare exact and padded PCG graph shapes.
// Truncate immutable site arrays to valid molecule prefixes on each call.
#include <dlfcn.h>

#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>

extern "C" void mbx_full_co2(int n, const double* xyz, const double* charge, const double* pol, const double* factor,
                             const double* box, const double* inverse, const double* hostPhi, const double* hostField,
                             const int* grid, const double* influence, int order, double cutoff, double alpha,
                             double damping, double gamma, double coulomb, double tolerance, int limit, int exact,
                             double* permanent, double* host, double* induction, int* iterations, double* residual)
{
  static const auto evaluate = reinterpret_cast<decltype(&mbx_full_co2)>(dlsym(RTLD_NEXT, "mbx_full_co2"));
  using Setter = int (*)(int) noexcept;
  static const auto reuse = reinterpret_cast<Setter>(dlsym(RTLD_NEXT, "mbx_gpu_pme_set_pcg_graph_reuse"));
  static const auto graph = reinterpret_cast<Setter>(dlsym(RTLD_NEXT, "mbx_gpu_pme_set_pcg_graph"));
  static thread_local bool done = false;
  if (!evaluate || !reuse || !graph) throw std::runtime_error("Required CO2 graph API unavailable");
  if (exact && n >= 65 && !done)
  {
    // Include partially filled reductions, both sides of a 32-molecule allocation boundary
    // and a return to an old population after a larger workspace was allocated.
    constexpr std::array counts{31, 32, 33, 32, 31, 63, 64, 65, 33, 64, 31};
    const int previousGraph = graph(1);
    const int previousReuse = reuse(0);
    std::vector<std::array<double, 3>> reference;
    for (int padded : {0, 1})
    {
      reuse(padded);
      for (std::size_t i = 0; i < counts.size(); ++i)
      {
        std::array<double, 3> energy{};
        int steps{};
        double norm{};
        evaluate(counts[i], xyz, charge, pol, factor, box, inverse, hostPhi, hostField, grid, influence, order, cutoff,
                 alpha, damping, gamma, coulomb, tolerance, limit, 1, &energy[0], &energy[1], &energy[2], &steps,
                 &norm);
        if (!std::isfinite(norm) || norm < 0.0 || norm >= tolerance)
          throw std::runtime_error("Population-sweep PCG residual failed");
        if (padded)
        {
          for (int j = 0; j < 3; ++j)
            if (!std::isfinite(energy[j]) || std::abs(energy[j] - reference[i][j]) > 1e-11)
              throw std::runtime_error("Population-sweep energy mismatch");
        }
        else
          reference.push_back(energy);
      }
    }
    reuse(previousReuse);
    graph(previousGraph);
    done = true;
    std::fprintf(stderr, "MBX_PCG_POPULATION_SWEEP cases=%zu max_tolerance_kcal_mol=1e-11 PASS\n", counts.size());
  }
  evaluate(n, xyz, charge, pol, factor, box, inverse, hostPhi, hostField, grid, influence, order, cutoff, alpha,
           damping, gamma, coulomb, tolerance, limit, exact, permanent, host, induction, iterations, residual);
}