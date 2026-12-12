// Standalone regression for an installed MBX with the optional mixed-trimer hook.
// Link libmbx and the matching CUDA companion. All positions and the cell are in angstrom.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "bblock/system.h"

extern "C" void raspa_mbx_li_water_trimer_counts(unsigned long long*, unsigned long long*);

struct Result
{
  double energy;
  unsigned long long batches, triples;
};

Result measure(bool gpu, bool omit_li, bool gradients, bool wrap, bool swap_order, double shift)
{
  bblock::System system;
  const auto water = [&](double x, double y, double z)
  { system.AddMonomer({x, y, z, x + 0.9572, y, z, x - 0.23999, y + 0.92663, z}, {"O", "H", "H"}, "h2o"); };
  const auto ion = [&] { system.AddMonomer({0., 0., 0.}, {"Li"}, "li+"); };
  if (!swap_order) ion();
  water(wrap ? 18.1 : -1.9, 0.0, 0.0);
  water(0.3 + shift, 1.93, 0.0);
  water(1.57, -0.98, 0.45);
  if (swap_order) ion();
  const std::string ignore = omit_li ? R"(,"ignore_3b_poly":[["h2o","li+","h2o"]])" : "";
  system.SetUpFromJson(std::string(R"({"MBX":{"box":[20,0,0,0,20,0,0,0,20],"gpu_li_water_trimers":)") +
                       (gpu ? "true" : "false") + ignore + "}}");
  unsigned long long batches_before, triples_before, batches_after, triples_after;
  raspa_mbx_li_water_trimer_counts(&batches_before, &triples_before);
  const double energy = system.ThreeBodyEnergy(gradients);
  raspa_mbx_li_water_trimer_counts(&batches_after, &triples_after);
  return {energy, batches_after - batches_before, triples_after - triples_before};
}

int main()
{
  double worst = 0.0, max_delta_error = 0.0;
  for (bool wrap : {false, true})
    for (bool swap_order : {false, true})
    {
      double ref0 = 0.0, trial0 = 0.0;
      for (double shift : {0.0, 0.07})
      {
        const auto ref = measure(false, false, false, wrap, swap_order, shift);
        const auto trial = measure(true, false, false, wrap, swap_order, shift);
        const auto native_grad = measure(true, false, true, wrap, swap_order, shift);
        const auto ignored = measure(true, true, false, wrap, swap_order, shift);
        const auto ignored_ref = measure(false, true, false, wrap, swap_order, shift);
        if (ref.batches || native_grad.batches || ignored.batches || trial.batches != 1 || trial.triples != 3)
          throw std::runtime_error("unexpected CUDA coverage, expected three Li-water-water triplets");
        if (std::abs(ignored.energy) < 1e-12 || std::abs(ref.energy - ignored.energy) < 1e-8)
          throw std::runtime_error("fixture failed to exercise both pure-water and mixed terms");
        for (double residual :
             {trial.energy - ref.energy, native_grad.energy - ref.energy, ignored.energy - ignored_ref.energy})
        {
          if (!std::isfinite(residual)) return 1;
          worst = std::max(worst, std::abs(residual));
        }
        if (shift == 0.0)
        {
          ref0 = ref.energy;
          trial0 = trial.energy;
        }
        else
        {
          max_delta_error = std::max(max_delta_error, std::abs((trial.energy - trial0) - (ref.energy - ref0)));
        }
      }
    }
  std::cout << std::setprecision(16) << "max_abs_3B_kcal_mol=" << worst
            << " max_abs_delta3B_kcal_mol=" << max_delta_error << "\n";
  return worst < 1e-10 && max_delta_error < 1e-10 ? 0 : 1;
}
