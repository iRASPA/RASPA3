// LD_PRELOAD probe of a production input. Compare ordinary CG and molecular PCG
// on the first full electrostatics call for each system, at two tolerances.
#include <dlfcn.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <utility>

namespace
{
struct Energy
{
  double perm{}, host{}, ind{}, res{};
  int iter{};
};
template <class Fn>
Fn next(const char* name)
{
  auto ptr = reinterpret_cast<Fn>(dlsym(RTLD_NEXT, name));
  if (!ptr) throw std::runtime_error(name);
  return ptr;
}
// FP64 mesh reductions can differ in their last bits for the same coordinates.
bool sameElectrostaticEnergy(double value, double reference)
{
  constexpr double absoluteTolerance = 1e-10;  // kcal/mol per simulation cell
  return std::isfinite(value) && std::isfinite(reference) && std::abs(value - reference) <= absoluteTolerance;
}

template <class Evaluate>
void compare(const char* species, Evaluate evaluate)
{
  auto pcg = next<int (*)(int)>("mbx_gpu_pme_set_molecular_pcg");
  auto calls = next<unsigned long long (*)()>("mbx_gpu_pme_molecular_pcg_calls");
  const int wasPCG = pcg(0);
  Energy reference;
  evaluate(1e-26, reference);
  if (!std::isfinite(reference.res) || reference.res < 0 || !(reference.res < 1e-26))
    throw std::runtime_error("CG reference failed the squared residual criterion");
  for (double tol : {1e-26, 1e-9})
  {
    for (int enabled : {0, 1})
    {
      pcg(enabled);
      Energy cur;
      const auto before = calls();
      evaluate(tol, cur);
      const double d = cur.ind - reference.ind;
      std::printf(
          "PCG_CHECK %s tolerance=%.3g pcg=%d steps=%d residual2=%.17g dEind_tight=%.17g Eperm=%.17g Eind=%.17g\n",
          species, tol, enabled, cur.iter, cur.res, d, cur.perm, cur.ind);
      if (calls() - before != static_cast<unsigned>(enabled) || !std::isfinite(cur.res) || !std::isfinite(d) ||
          cur.res < 0 || !(cur.res < tol) || !sameElectrostaticEnergy(cur.perm, reference.perm) ||
          !sameElectrostaticEnergy(cur.host, reference.host) || (tol == 1e-26 && std::abs(d) > 1e-8))
        throw std::runtime_error("molecular PCG execution, energy or residual mismatch");
    }
  }
  pcg(wasPCG);
}
}  // namespace
extern "C" void mbx_full_water(int n, const double* xyz, const double* q, const double* pol, const double* fac,
                               const double* box, const int* grid, const double* infl, int order, double cutoff,
                               double alpha, double damping, double gamma, double coulomb, double tol, int limit,
                               int exact, double* perm, double* ind, int* it, double* res)
{
  auto fn = next<decltype(&mbx_full_water)>("mbx_full_water");
  static thread_local bool seen = false;
  if (exact && !seen)
  {
    seen = true;
    compare("water",
            [&](double t, Energy& r)
            {
              fn(n, xyz, q, pol, fac, box, grid, infl, order, cutoff, alpha, damping, gamma, coulomb, t, limit, 1,
                 &r.perm, &r.ind, &r.iter, &r.res);
            });
  }
  fn(n, xyz, q, pol, fac, box, grid, infl, order, cutoff, alpha, damping, gamma, coulomb, tol, limit, exact, perm, ind,
     it, res);
}
extern "C" void mbx_full_co2(int n, const double* xyz, const double* q, const double* pol, const double* fac,
                             const double* box, const double* inv, const double* hp, const double* hf, const int* grid,
                             const double* infl, int order, double cutoff, double alpha, double damping, double gamma,
                             double coulomb, double tol, int limit, int exact, double* perm, double* host, double* ind,
                             int* it, double* res)
{
  auto fn = next<decltype(&mbx_full_co2)>("mbx_full_co2");
  static thread_local bool seen = false;
  if (exact && !seen)
  {
    seen = true;
    compare("co2",
            [&](double t, Energy& r)
            {
              fn(n, xyz, q, pol, fac, box, inv, hp, hf, grid, infl, order, cutoff, alpha, damping, gamma, coulomb, t,
                 limit, 1, &r.perm, &r.host, &r.ind, &r.iter, &r.res);
            });
  }
  fn(n, xyz, q, pol, fac, box, inv, hp, hf, grid, infl, order, cutoff, alpha, damping, gamma, coulomb, tol, limit,
     exact, perm, host, ind, it, res);
}
