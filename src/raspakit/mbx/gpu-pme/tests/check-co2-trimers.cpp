// Independent scalar test of the generated energy expression and the native MBX trimer.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>

#include "potential/3b/mbnrg_3b_A1B2_A1B2_A1B2_deg4_v1.h"
#define __device__
#define __constant__
#define __noinline__ __attribute__((noinline))
#include "co2_trimer_model.cuh"

int main()
{
  using Native = mbnrg_A1B2_A1B2_A1B2_deg4::mbnrg_A1B2_A1B2_A1B2_deg4_v1;
  Native native("co2", "co2", "co2");
  std::mt19937_64 gen(2026121002);
  std::uniform_real_distribution<double> theta(-3.14159, 3.14159), dist(2.3, 5.0), stretch(-.03, .03);
  double worst = 0;
  for (int i = 0; i < 192; ++i)
  {
    double xyz[27]{};
    const double r = i < 9 ? 2.5 + (i - 4) * 1e-10 : i < 18 ? 4.5 + (i - 13) * 1e-10 : dist(gen);
    const double s = dist(gen), phi = theta(gen);
    // Some open triangles have only two links inside the switch.
    xyz[9] = r;
    xyz[18] = s * std::cos(phi);
    xyz[19] = s * std::sin(phi);
    for (int j = 0; j < 3; ++j)
    {
      double* c = xyz + j * 9;
      const double a = theta(gen), b = theta(gen);
      const double dir[3] = {std::cos(a) * std::cos(b), std::sin(a) * std::cos(b), std::sin(b)};
      for (int h = 1; h <= 2; ++h)
      {
        const double length = (h == 1 ? 1 : -1) * (1.16 + stretch(gen));
        for (int k = 0; k < 3; ++k) c[3 * h + k] = c[k] + length * dir[k];
      }
    }
    const double test = co2_trimer_poly::energy(xyz);
    const double ref = native.eval(xyz, xyz + 9, xyz + 18, 1);
    const double err = std::abs(ref - test);
    if (!std::isfinite(err) || err > 1e-8) return 1;
    worst = std::max(worst, err);
  }
  std::cout << std::setprecision(16) << "CO2 trimers=192 same_native_coordinates=1 max_abs_kcal_mol=" << worst << "\n";
}
