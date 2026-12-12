// Compare the GPU path with unmodified MBX polynomial entry points. Compile as
// c++ -std=c++17 -I$MBX/src test_pip.cpp -L$prefix/lib -lmbx -lmbx_guest_pme_cuda
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../generated_pip.h"
#include "potential/2b/energy2b.h"
#include "potential/3b/energy3b.h"

using Vec = std::vector<double>;
struct Monomer
{
  std::string name;
  Vec xyz;
};

bool compare(Monomer a, Monomer b, Monomer c = {})
{
  std::array<Monomer, 3> m{a, b, c};
  const int n = c.name.empty() ? 2 : 3;
  std::stable_sort(m.begin(), m.begin() + n, [](const auto& x, const auto& y) { return x.name < y.name; });
  const auto& A = m[0].name;
  const auto& B = m[1].name;
  const auto& C = m[2].name;
  double eref = 0.0;
  std::array<int, 3> idx{0, 1, 2};
  double eMax = 0.0, gradEMax = 0.0, gMax = 0.0, vMax = 0.0;
  constexpr size_t count = 3;
  do
  {
    const auto& [na, x] = m[idx[0]];
    const auto& [nb, y] = m[idx[1]];
    const auto& [nc, z] = m[idx[2]];
    Vec gx(x.size()), gy(y.size()), gz(z.size()), v(9);
    const double ref = n == 2 ? e2b::get_2b_energy(na, nb, 1, x, y) : e3b::get_3b_energy(na, nb, nc, 1, x, y, z);
    const double gradRef = n == 2 ? e2b::get_2b_energy(na, nb, 1, x, y, gx, gy, &v)
                                  : e3b::get_3b_energy(na, nb, nc, 1, x, y, z, gx, gy, gz, &v);
    if (!std::isfinite(ref) || !std::isfinite(gradRef)) return false;
    eref = ref;
    std::array<Vec, 3> reference{gx, gy, gz};
    std::array<Vec, 3> xx, gg;
    Vec energy(count), virial(9 * count), scalar(count);
    for (int j = 0; j < n; ++j)
    {
      const auto& atoms = m[idx[j]].xyz;
      for (size_t i = 0; i < count; ++i)
      {
        for (size_t k = 0; k < atoms.size(); ++k)
          xx[j].push_back(atoms[k] + ((i == 1 && j == 0 && k % 3 == 0) ? 100.0 : 0.0));
      }
      gg[j].resize(xx[j].size());
    }
    auto call = [&](bool deriv)
    {
      return raspa_generated_pip_batch(
          m[idx[0]].name.c_str(), m[idx[1]].name.c_str(), n == 3 ? m[idx[2]].name.c_str() : nullptr,
          xx[0].size() / (count * 3), xx[1].size() / (count * 3), xx[2].size() / (count * 3), count, xx[0].data(),
          xx[1].data(), xx[2].data(), deriv ? energy.data() : scalar.data(), deriv ? gg[0].data() : nullptr,
          deriv ? gg[1].data() : nullptr, deriv && n == 3 ? gg[2].data() : nullptr, deriv ? virial.data() : nullptr);
    };
    for (bool derivatives : {false, true})
      if (auto rc = call(derivatives))
        throw std::runtime_error(A + "/" + B + "/" + C + " status " + std::to_string(rc));
    for (size_t i = 0; i < count; ++i)
    {
      eMax = std::max(eMax, std::abs(scalar[i] - (i == 1 ? 0. : ref)));
      gradEMax = std::max(gradEMax, std::abs(energy[i] - (i == 1 ? 0. : gradRef)));
      for (int j = 0; j < n; ++j)
      {
        const Vec& g = reference[j];
        for (size_t k = 0; k < g.size(); ++k)
          gMax = std::max(gMax, std::abs(gg[j][i * g.size() + k] - (i == 1 ? 0. : g[k])));
      }
      for (size_t k = 0; k < 9; ++k) vMax = std::max(vMax, std::abs(virial[9 * i + k] - (i == 1 ? 0. : v[k])));
    }
  } while (std::next_permutation(idx.begin(), idx.begin() + n));
  std::cout << A << ',' << B << ',' << C << ',' << eref << ',' << eMax << ',' << gradEMax << ',' << gMax << ',' << vMax
            << std::endl;
  return eMax <= 1e-10 && gradEMax <= 1e-10 && gMax <= 1e-8 && vMax <= 1e-8;
}

int main()
{
  Monomer w{"h2o", {0., 0., 0., 0.9572, 0., 0., -0.24, 0.9266, 0.}};
  Monomer w2{"h2o", {2.82, 0.1, 0.02, 3.77, 0.21, 0.05, 2.50, -0.80, 0.06}};
  bool ok = true;
  std::cout << "a,b,c,E_ref,max_dE,max_dE_grad,max_dG,max_dV\n";
  ok &= compare(w, w2);
  ok &= compare(w, w2, {"h2o", {1.6, -2.3, 0., 2.5572, -2.3, 0., 1.36, -1.3734, 0.}});
  for (auto ion : {"li+", "na+", "k+", "rb+", "cs+"})
  {
    Monomer i{ion, {1.56, -2.11, 0.36}};
    ok &= compare(w, i);
    ok &= compare(w, w2, i);
  }
  for (auto name : {"co2_archive", "co2", "co2cm5100", "co2cm595", "co2cm590", "co2cm5875", "co2cm585", "co2cm580"})
  {
    Monomer t{name, {3.61, 0.11, 0.2, 3.61, 1.26, 0.2, 3.61, -1.04, 0.2}};
    Monomer t2{name, {0., 0., 0., 0., 0., 1.15, 0., 0., -1.15}};
    ok &= compare(w, t);
    ok &= compare(t, t2);
    if (t.name == "co2") ok &= compare(t, t2, {name, {1.8, 3.2, 0., 2.95, 3.2, 0., 0.65, 3.2, 0.}});
  }
  for (auto ion : {"f-", "cl-", "br-", "i-"})
  {
    Monomer i{ion, {1.44, -3.04, 0.5}};
    ok &= compare(w, i);
    ok &= compare(w, w2, i);
  }
  Monomer methane{"ch4", {1.33, 3.81, 0., 1.96, 4.44, 0.63, 0.70, 3.18, 0.63, 0.70, 4.44, -0.63, 1.96, 3.18, -0.63}};
  ok &= compare(w, methane);
  ok &= compare(w, w2, methane);
  ok &= compare(w, {"h2", {3.7, 0.22, 0.12, 3.7, 0.96, 0.12}});
  ok &= compare(w, {"ar", {3.72, 0.19, 0.12}});
  ok &= compare({"na+", {0., 0., 0.}}, {"cl-", {3.5, 0.2, 0.}});
  auto shifted = [](Monomer s, double d)
  {
    for (size_t i = 0; i < s.xyz.size(); i += 3) s.xyz[i] += d;
    return s;
  };
  ok &= compare(methane, shifted(methane, 4.5));
  ok &= compare(methane, {"co2", {0., 0., 0., 0., 0., 1.15, 0., 0., -1.15}});
  ok &= compare(w, {"he", {3.46, 0.22, 0.11}});
  for (auto j : {"na+", "cl-", "ar", "he"}) ok &= compare({j, {0., 0., 0.}}, {j, {3.78, 0.36, 0.01}});
  ok &= compare({"cs+", {0., 0., 0.}}, {"ar", {4.5, 0., 0.}});
  Monomer h{"h2", {3.5, 0., 0., 3.5, 0.74, 0.}};
  ok &= compare({"cs+", {0., 0., 0.}}, h);
  ok &= compare(h, shifted(h, 3.65));
  for (auto j : {"nh3", "nh3pbe0d3bj"})
  {
    Monomer m{j, {0., 0., 0., 0.94, 0., 0.38, -0.47, 0.81, 0.38, -0.47, -0.81, 0.38}};
    ok &= compare(m, shifted(m, 3.84));
  }
  w.name = w2.name = "mbpbe";
  ok &= compare(w, w2);
  ok &= compare(w, w2, {"mbpbe", {1.6, -2.3, 0., 2.5572, -2.3, 0., 1.36, -1.3734, 0.}});
  w.name = w2.name = "h2o";
  Monomer n{"n2o5", {1.41, 4.0,  0.,   0.11, 4.54, 0.,   2.71, 4.54, 0.,   -0.97, 3.94,
                     0.,   0.13, 5.77, 0.,   3.29, 5.12, 0.9,  3.29, 5.12, -0.9}};
  ok &= compare(n, w);
  ok &= compare(n, w, w2);
  for (double r : {4.5, 5.5, 6.5 - 1e-7, 6.5, 6.5 + 1e-7})
  {
    ok &= compare(w, shifted(w2, r - w2.xyz[0]));
    ok &= compare(w, {"na+", {-r, 0., 0.}});
  }
  for (double r : {3.25, 4.5 - 1e-7, 4.5, 4.5 + 1e-7}) ok &= compare(w, w2, {"li+", {-r, 0., 0.}});
  double sentinel = -999.;
  ok &= raspa_generated_pip_batch("h2o", "unsupported", nullptr, 3, 1, 0, 1, w.xyz.data(), w.xyz.data(), nullptr,
                                  &sentinel, nullptr, nullptr, nullptr, nullptr) == 1 &&
        sentinel == -999.;
  ok &= raspa_generated_pip_gradient_calls() > 0;
  return ok ? 0 : 1;
}
