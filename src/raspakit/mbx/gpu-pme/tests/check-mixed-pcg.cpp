// Standalone C++17. No MBX library, CUDA or FFTW needed.
#define RASPA_MIXED_PCG_DEFINE_API
#include <array>
#include <cassert>
#include <iostream>
#include <string>

#include "../full-electrostatics/mixed_pcg.hpp"
#ifdef __ELF__
#include "../mixed_pcg_api.h"
#endif

// Different populations, different site counts, one additional external
// site type, and two distinct partners of a single site. A stale offset,
// an extra cross species factor of two or a missing reverse row fails here.
struct Table
{
  size_t good_mon2_size{};
  std::vector<size_t> good_mon2;
  std::vector<double> rijx, rijy, rijz, ts2x, s1r3;
};
void checkTensors()
{
  using namespace raspa_mixed_real;
  std::vector<std::pair<int, size_t>> groups{{0, 1}, {1, 2}, {2, 3}};
  std::vector<size_t> sites{1, 3, 3, 4, 4, 4};
  const size_t n = 19, types = 1 + 3 + 4 + 1;
  std::vector<Table> stored(n * types);
  std::vector<Table*> tables;
  for (auto& t : stored) tables.push_back(&t);
  // Group 1, second molecule, third site to group 2, fourth site.
  auto& t = stored[6 * types + 3 + 3];
  t = {2, {0, 2}, {1., -0.5}, {2., 1.5}, {3., 2.}, {0.02, -0.03}, {0.3, 0.4}};
  // Foreground ion to first site of second 3-site molecule.
  stored[1] = {1, {1}, {0.2}, {1.2}, {-0.9}, {0.6}, {0.12}};
  Matrix mat;
  assert(mat.pack(groups, sites, tables, n * 3, true));
  assert(mat.rows.size() == n && mat.pairs.size() == 6);
  std::vector<double> u(n * 3), expected(n * 3), result(n * 3);
  for (size_t i = 0; i < u.size(); ++i) u[i] = std::cos(0.42 * i);
  const auto update = [&](int i, int si, int j, int sj, std::array<double, 3> r, double f, double iso)
  {
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b)
      {
        const double value = f * r[a] * r[b] - (a == b ? iso : 0.);
        expected[i + a * si] += value * u[j + b * sj];
        expected[j + b * sj] += value * u[i + a * si];
      }
  };
  update(16, 2, 48, 3, {1., 2., 3.}, 0.02, 0.3);
  update(16, 2, 50, 3, {-0.5, 1.5, 2.}, -0.03, 0.4);
  update(0, 1, 4, 2, {0.2, 1.2, -0.9}, 0.6, 0.12);
  int first = 0;
  for (const Row& r : mat.rows)
  {
    for (int d = 0; d < 3; ++d) result[r.base + r.stride * d] = component(mat.pairs.data(), u.data(), first, r.end, d);
    first = r.end;
  }
  double maxError = 0.;
  for (size_t i = 0; i < u.size(); ++i) maxError = std::max(maxError, std::abs(result[i] - expected[i]));
  std::cout << "mixed real-space tensor error " << maxError << std::endl;
  assert(maxError < 1.e-15);
  t.good_mon2[1] = 3;
  assert(!mat.pack(groups, sites, tables, n * 3, true));
  t.good_mon2[1] = 2;
  t.ts2x.clear();
  assert(!mat.pack(groups, sites, tables, n * 3, true));
}
int main()
{
  checkTensors();
  using namespace raspa_mixed_pcg;
  using Groups = std::vector<std::pair<std::string, size_t>>;
  const Groups groups{{"ion", 1}, {"three-site", 2}, {"four-site", 3}};
  const std::vector<size_t> sites{1, 3, 3, 4, 4, 4};
  const size_t n = 3 * (1 + 6 + 12);
  Vector dense(n * n), x(n), rhs(n), reference(n);
  std::vector<size_t> coverage(n);
  Preconditioner M;
  const auto assemble = [&](size_t, size_t, size_t, Block& block)
  {
    for (size_t i = 0; i < block.dim; ++i)
    {
      const auto a = block.base + i * block.stride;
      assert(a < n);
      ++coverage[a];
      dense[a * n + a] = 1.;
      if (i >= 3)
      {
        const auto b = a - 3 * block.stride;
        dense[a * n + b] = dense[b * n + a] = block.lower[i * block.dim + i - 3] = -0.12;
      }
    }
    return true;
  };
  assert(M.build(groups, sites, n, assemble));
  for (auto c : coverage) assert(c == 1);
  // Off-block terms stand in for the full inter-species/PME operator.
  dense[3] = dense[3 * n] = 0.05;
  dense[4 * n + 24] = dense[24 * n + 4] = -0.02;
  const auto multiply = [&](const Vector& a, Vector& out)
  {
    for (size_t i = 0; i < n; ++i) out[i] = std::inner_product(a.begin(), a.end(), dense.begin() + n * i, 0.);
  };
  for (size_t i = 0; i < n; ++i) reference[i] = std::sin(0.01 * double(i));
  multiply(reference, rhs);
  size_t steps;
  assert(solve(M, rhs, rhs, 1.e-26, 100, multiply, x, steps));
  assert(steps > 1 && steps < 10);
  double maxError = 0.;
  for (size_t i = 0; i < n; ++i) maxError = std::max(maxError, std::abs(x[i] - reference[i]));
  std::cout << "mixed PCG steps " << steps << ", max error " << maxError << std::endl;
  assert(maxError < 1.e-12);
  const Vector state = x;
  assert(!solve(M, rhs, rhs, 1.e-26, 0, multiply, x, steps));
  assert(x == state);
  // A false recursive residual cannot bypass the recomputed residual.
  assert(!solve(M, Vector(n), Vector(n), 1.e-26, 90, multiply, x, steps));
  assert(x == state);
  const auto negative = [](const Vector& a, Vector& out)
  {
    for (size_t i = 0; i < a.size(); ++i) out[i] = -a[i];
  };
  assert(!solve(M, rhs, rhs, 1.e-26, 90, negative, x, steps));
  assert(x == state);
  assert(!M.build(groups, {1, 3, 4, 4, 4, 4}, n, assemble));
  assert(!M.build(groups, sites, n - 3, assemble));
  assert(!M.build(groups, sites, n,
                  [](size_t, size_t, size_t, Block& b)
                  {
                    b.lower[0] = -1.;
                    return true;
                  }));
  assert(!statistics().enabled);
#ifdef __ELF__
  assert(raspa_mbx::mixedPCGAvailable());
  {
    raspa_mbx::MixedPCGScope enable(true);
    assert(statistics().enabled);
    {
      raspa_mbx::MixedPCGScope disable(false);
      assert(!statistics().enabled);
    }
    assert(statistics().enabled);
  }
  assert(!statistics().enabled);
#endif
}
