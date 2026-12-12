#pragma once

#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

// The companion operates on real atoms already imaged by MBX. Never infer a
// polynomial from composition alone. The companion must identify a fitted
// species tuple, reorder its slabs and scatter derivatives back to this order.
#if defined(__ELF__)
extern "C" int raspa_generated_pip_batch(const char*, const char*, const char*, std::size_t, std::size_t, std::size_t,
                                         std::size_t, const double*, const double*, const double*, double*, double*,
                                         double*, double*, double*) noexcept __attribute__((weak));
#endif
namespace raspa_pip
{
inline bool available() noexcept
{
#if defined(__ELF__)
  return raspa_generated_pip_batch != nullptr;
#else
  return false;
#endif
}

using Slab = std::vector<double>;
inline bool batch(const std::string& a, const std::string& b, const std::string& c, std::size_t n, const Slab& x,
                  const Slab& y, const Slab& z, Slab& e, double* gx = nullptr, double* gy = nullptr, double* gz = nullptr,
                  double* v = nullptr)
{
#if defined(__ELF__)
  if (!available() || !n || e.size() != n || x.empty() || y.empty() || c.empty() != z.empty() ||
      x.size() % (3*n) || y.size() % (3*n) || z.size() % (3*n)) return false;
  if (raspa_generated_pip_batch(a.c_str(), b.c_str(), c.empty() ? nullptr : c.c_str(), x.size()/(3*n),
        y.size()/(3*n), z.size()/(3*n), n, x.data(), y.data(), c.empty() ? nullptr : z.data(), e.data(),
        gx, gy, gz, v) != 0) return false;
  for (double value : e) if (!std::isfinite(value)) return false;
  return true;
#else
  return false;
#endif
}

// Work in temporary slabs. Failures leave MBX's gradient and virial pools
// untouched, so its ordinary per-family evaluator can handle this entire batch.
inline bool gradients(const std::string& a, const std::string& b, const std::string& c, std::size_t n, const Slab& x,
                      const Slab& y, const Slab& z, Slab& gx, Slab& gy, Slab* gz, Slab& virial, double& pool)
{
  if (!available() || c.empty() != (gz == nullptr) || !n) return false;
  Slab e(n), dx(x.size()), dy(y.size()), dz(z.size()), v(9*n);
  if (!batch(a,b,c,n,x,y,z,e,dx.data(),dy.data(),gz ? dz.data() : nullptr,v.data())) return false;
  for (const Slab* slab : {&dx, &dy, &dz, &v})
    for (double value : *slab) if (!std::isfinite(value)) return false;
  gx.swap(dx);
  gy.swap(dy);
  if (gz) gz->swap(dz);
  virial.assign(9, 0.);
  for (std::size_t i=0; i<n; ++i)
  {
    pool += e[i];
    for (std::size_t j=0; j<9; ++j) virial[j] += v[9*i+j];
  }
  return true;
}
}
