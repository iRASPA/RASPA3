#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <exception>
#include <iostream>
#include <vector>

extern "C" void mbx_gpu_pme_require_device();
extern "C" int raspa_gpu_co2_trial_geometry(int, const double*, const double*, const double*, double*);
extern "C" int raspa_gpu_co2_trial_geometry_inline(int, const double*, const double*, const double*, double*);

int main()
{
  try
  {
    mbx_gpu_pme_require_device();
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << '\n';
    return 77;
  }

  for (auto calculate : {raspa_gpu_co2_trial_geometry, raspa_gpu_co2_trial_geometry_inline})
  {
    if (calculate(0, nullptr, nullptr, nullptr, nullptr) != 0 || calculate(-1, nullptr, nullptr, nullptr, nullptr) == 0)
      return 1;
  }
  const std::array<double, 3> anchor{-2.34, 0.123, 14.25};
  const std::array<double, 6> offsets{0.82, 0.51, 0.64, -0.82, -0.51, -0.64};
  for (const int n : {1, 4, 5, 8, 9, 16, 17, 32, 33, 63})
  {
    std::vector<double> rotation(9 * n), buffered(6 * n), inlined(6 * n);
    for (int i = 0; i < n; ++i)
    {
      const double a = 0.19 + 0.13 * i, b = -0.37 - 0.041 * i;
      const double sa = std::sin(a), ca = std::cos(a), sb = std::sin(b), cb = std::cos(b);
      const std::array<double, 9> matrix{ca * cb, -sa, ca * sb, sa * cb, ca, sa * sb, -sb, 0.0, cb};
      for (int j = 0; j < 9; ++j) rotation[9 * i + j] = matrix[j];
    }
    if (raspa_gpu_co2_trial_geometry(n, rotation.data(), anchor.data(), offsets.data(), buffered.data()) ||
        raspa_gpu_co2_trial_geometry_inline(n, rotation.data(), anchor.data(), offsets.data(), inlined.data()))
      return 1;
    for (int k = 0; k < 6 * n; ++k)
    {
      const int axis = k % 3;
      const double* row = &rotation[9 * (k / 6) + 3 * axis];
      const double* d = &offsets[3 * ((k % 6) / 3)];
      const double expected = anchor[axis] + std::fma(row[2], d[2], std::fma(row[0], d[0], row[1] * d[1]));
      if (std::bit_cast<std::uint64_t>(inlined[k]) != std::bit_cast<std::uint64_t>(expected) ||
          std::bit_cast<std::uint64_t>(buffered[k]) != std::bit_cast<std::uint64_t>(expected))
      {
        std::cerr << "CO2 geometry mismatch at batch size " << n << ", coordinate " << k << '\n';
        return 1;
      }
    }
  }
}
