// Check the adsorption solver across the former fixed-size bulk limit.
// A nonuniform external field is supplied at all O, H, H and M sites.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

#include "bblock/system.h"
#include "potential/electrostatics/guest_pme_cuda.h"

int main()
{
  for (int count : {512, 513, 511})
  {
    bblock::System water;
    for (int i = 0; i < count; ++i)
    {
      const double x = 1.0 + 3.5 * (i % 9);
      const double y = 1.0 + 3.5 * ((i / 9) % 9);
      const double z = 1.0 + 3.5 * (i / 81);
      water.AddMonomer({x, y, z, x + .9572, y, z, x - .23999, y + .9273, z}, {"O", "H", "H"}, "h2o", 1, 3 * i + 1);
    }
    water.SetUpFromJson(std::string(
        R"({"MBX":{"realspace_cutoff":9.0,"dipole_method":"cg","dipole_tolerance":1e-24,"alpha_ewald_elec":0.5,"grid_density_elec":1.8,"spline_order_elec":6}})"));
    water.SetPBC({34, 0, 0, -5, 34, 0, 2, 1, 32});
    std::vector<double> phi(count * 4), field(count * 12);
    for (std::size_t i = 0; i < phi.size(); ++i)
    {
      phi[i] = .001 * std::sin(.125 * i);
      field[3 * i + 1] = .003 * std::cos(.375 * i);
    }
    water.SetExternalElectrostaticPotentialAndFieldInSites(phi, field);
    const auto terms = [&]()
    {
      return std::vector<double>{water.GetPermanentElectrostaticEnergy(),
                                 water.GetPermanentElectrostaticEnergyExternalFieldContribution(),
                                 water.GetInducedElectrostaticEnergy()};
    };
    mbx_gpu_pme_set_enabled(0);
    water.Electrostatics(false);
    const auto cpu = terms();
    mbx_gpu_pme_set_enabled(1);
    raspa_mbx_mc_electrostatics(&water);
    const auto gpu = terms();
    std::cout << "N=" << count << " errors [kcal/mol]";
    for (std::size_t i = 0; i < cpu.size(); ++i)
    {
      double difference = std::abs(cpu[i] - gpu[i]);
      std::cout << " " << difference;
      if (!std::isfinite(difference) || difference > 1.e-8)
        throw std::runtime_error("Water in an external field disagrees with CPU MBX");
    }
    std::cout << std::endl;
  }
}
