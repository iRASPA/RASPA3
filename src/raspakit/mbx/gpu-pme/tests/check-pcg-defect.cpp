// Compile with c++ -O2 -std=c++17 check-pcg-defect.cpp -L$PREFIX/lib -lmbx_guest_pme_cuda -o check-pcg-defect
// Run with LD_LIBRARY_PATH=$PREFIX/lib:$LD_LIBRARY_PATH ./check-pcg-defect
// Synthetic, weakly polarizable periodic systems exercise the real companion APIs.
// This checks consistency of the solvers at fixed geometry; it is not a force-field fit.
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>

#include "../molecular_pcg.h"
#include "../water_solve_request.h"

extern "C" int mbx_gpu_pme_set_pcg_graph(int) noexcept;
extern "C" int mbx_gpu_pme_set_pcg_graph_reuse(int) noexcept;
extern "C" int mbx_gpu_pme_set_pcg_poll_interval(int) noexcept;
extern "C" int mbx_gpu_pme_set_induction_stream_overlap(int) noexcept;
extern "C" void mbx_full_water(int, const double*, const double*, const double*, const double*, const double*,
                               const int*, const double*, int, double, double, double, double, double, double, int, int,
                               double*, double*, int*, double*);
extern "C" void mbx_full_co2(int, const double*, const double*, const double*, const double*, const double*,
                             const double*, const double*, const double*, const int*, const double*, int, double,
                             double, double, double, double, double, int, int, double*, double*, double*, int*,
                             double*);

namespace
{
struct Model
{
  std::vector<double> xyz, q, pol, factor, hostPhi, hostField, atoms;
  bool water;
  explicit Model(bool isWater) : water(isWater)
  {
    for (int m = 0; m < 33; ++m)
    {
      const double x = 2.0 + 4.1 * (m % 5), y = 2.0 + 4.1 * ((m / 5) % 5), z = 2.0 + 4.1 * (m / 25);
      auto site = [&](double dx, double dy, double charge, double alpha)
      {
        xyz.insert(xyz.end(), {x + dx, y + dy, z});
        q.push_back(charge);
        pol.push_back(alpha);
        factor.push_back(0.9);
        hostPhi.push_back(0.001 * (x + dx));
        hostField.insert(hostField.end(), {-0.001, 0., 0.});
      };
      if (water)
      {
        site(0., 0., 0., 0.4);
        site(0.957, 0., 0.5, 0.2);
        site(-0.24, 0.926, 0.5, 0.2);
        atoms.insert(atoms.end(), xyz.end() - 9, xyz.end());
        site(0.09, 0.12, -1., 0.);
      }
      else
      {
        site(0., 0., 0.8, 0.35);
        site(-1.15, 0., -0.4, 0.25);
        site(1.15, 0., -0.4, 0.25);
      }
    }
  }
};

struct Result
{
  double permanent{}, external{}, induction{}, residual2{};
  int steps{};
  MBXPcgTrialDiagnostics diagnostics{};
};

Result evaluate(const Model& m, int molecules, double tol, int flags, bool esp, int fallbackBudget = 0)
{
  const int maxiter = fallbackBudget ? fallbackBudget - 1 : 100;
  constexpr double box[]{24., 0., 0., 0., 24., 0., 0., 0., 24.};
  constexpr double inv[]{1. / 24., 0., 0., 0., 1. / 24., 0., 0., 0., 1. / 24.};
  constexpr int mesh[]{24, 24, 24};
  // A nonzero self-adjoint test convolution, with a removed charge zero mode.
  std::vector<double> influence(13 * 24 * 24, 1.e-4);
  influence[0] = 0.;
  Result r;
  mbx_gpu_pme_set_trial_pcg(flags);
  if (m.water)
  {
    WaterSolveRequest request{};
    request.next = m.atoms.data();
    request.count = 9 * molecules;
    request.deviceChecks = true;
    mbx_exchange_water_request(&request);
    mbx_exchange_water_acceleration(WaterPCGFusion | WaterPolarizableSitesOnly | (esp ? unsigned(WaterESP) : 0u));
    mbx_full_water(molecules, m.xyz.data(), m.q.data(), m.pol.data(), m.factor.data(), box, mesh, influence.data(), 6,
                   9., 0.23, 0.4, std::tgamma(0.75), 332.06371, tol, maxiter, 1, &r.permanent, &r.induction, &r.steps,
                   &r.residual2);
    mbx_exchange_water_request(nullptr);
    mbx_exchange_water_acceleration(0);
  }
  else
  {
    mbx_full_co2(molecules, m.xyz.data(), m.q.data(), m.pol.data(), m.factor.data(), box, inv, m.hostPhi.data(),
                 m.hostField.data(), mesh, influence.data(), 6, 9., 0.23, 0.4, std::tgamma(0.75), 332.06371, tol,
                 maxiter, 1, &r.permanent, &r.external, &r.induction, &r.steps, &r.residual2);
  }
  mbx_gpu_pme_get_trial_pcg(&r.diagnostics);
  auto d = r.diagnostics;
  if (!std::isfinite(r.induction) || !std::isfinite(r.permanent) || !std::isfinite(r.external) ||
      !(r.residual2 >= 0. && r.residual2 < tol) || d.completed != bool(flags) ||
      (flags && d.residual2 != r.residual2) || !std::isfinite(d.energyCorrection) ||
      (!(flags & 2) && d.energyCorrection != 0.) || (d.fallbacks != (fallbackBudget ? 1 : 0)) ||
      ((flags & 1) && (d.corrections < 1 || d.innerSteps < 1 || (!d.fallbacks && d.innerSteps != r.steps))) ||
      (!(flags & 1) && (d.innerSteps || d.corrections)))
    throw std::runtime_error("Invalid trial diagnostics or failed true residual");
  return r;
}

void check(const Model& model, int count, bool esp)
{
  const auto ref = evaluate(model, count, 1.e-26, 0, esp);
  for (double tolerance : {1.e-9, 1.e-22})
  {
    Result results[4];
    for (int flags : {0, 1, 2, 3})
    {
      const auto r = results[flags] = evaluate(model, count, tolerance, flags, esp);
      const double error = r.induction - ref.induction;
      std::printf("PCG_DEFECT %s n=%d esp=%d mask=%d tol=%.2g r2=%.6g steps=%d refreshes=%d dE=%.9g corr=%.9g\n",
                  model.water ? "water" : "co2", count, esp, flags, tolerance, r.residual2, r.steps,
                  r.diagnostics.corrections, error, r.diagnostics.energyCorrection);
      if (std::abs(r.permanent - ref.permanent) > 1.e-9 || std::abs(r.external - ref.external) > 1.e-9 ||
          (tolerance < 1.e-20 && std::abs(error) > 1.e-7))
        throw std::runtime_error("Mismatch against tight FP64 molecular PCG");
      if (flags & 2)
      {
        // With r=b-Ax, F(x)-F(x*) is nonnegative. Allow FP64 roundoff in the reference.
        if (error < -1.e-9 || error > 1.e-9 + 1.e3 * tolerance ||
            std::abs(r.induction - results[flags - 2].induction - r.diagnostics.energyCorrection) > 1.e-9)
          throw std::runtime_error("Inconsistent variational energy correction");
      }
    }
    // If the inner solve needs more iterations, give it exactly the FP64 budget.
    // Exhaustion must restore x0, run the original solver and retain its true residual.
    if (results[0].steps > 0 && results[1].steps > results[0].steps)
    {
      const auto retry = evaluate(model, count, tolerance, 1, esp, results[0].steps);
      if (retry.steps != results[0].steps || std::abs(retry.induction - results[0].induction) > 1.e-9)
        throw std::runtime_error("FP64 fallback changed iteration count or energy");
      std::printf("PCG_FALLBACK n=%d esp=%d tol=%.2g r2=%.6g fp64_steps=%d\n", count, esp, tolerance, retry.residual2,
                  retry.steps);
    }
  }
}
}  // namespace

int main()
{
  if (!mbx_gpu_pme_set_trial_pcg || !mbx_gpu_pme_get_trial_pcg || !mbx_gpu_pme_set_molecular_pcg ||
      !exchangeWaterRequest || !exchangeWaterAcceleration)
    throw std::runtime_error("A CUDA companion with molecular PCG and trial diagnostics is required");
  Model water(true), co2(false);
  mbx_gpu_pme_set_molecular_pcg(1);
  for (int graph : {0, 1})
  {
    mbx_gpu_pme_set_pcg_graph(graph);
    mbx_gpu_pme_set_pcg_graph_reuse(graph);
    mbx_gpu_pme_set_induction_stream_overlap(graph);
    mbx_gpu_pme_set_pcg_poll_interval(graph ? 2 : 1);
    check(water, 17, false);
    check(water, 17, true);
    for (int n : {31, 32, 33, 31}) check(co2, n, false);
  }
  std::puts("PASS PCG defect correction and variational energy");
}
