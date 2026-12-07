// Scalar-only CUDA calls must leave the ordinary MBX entry point available for dipoles and forces.
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "bblock/system.h"
#include "potential/electrostatics/guest_pme_cuda.h"

static void compare(const std::vector<double>& cpu, const std::vector<double>& gpu)
{
  if (cpu.size() != gpu.size()) throw std::runtime_error("MBX output dimensions changed");
  for (std::size_t i = 0; i < cpu.size(); ++i)
    if (!std::isfinite(gpu[i]) || std::abs(cpu[i] - gpu[i]) > 1.e-8)
      throw std::runtime_error("Full GPU energy call changed a subsequent public MBX result");
}

int main()
{
  bblock::System system;
  for (int i = 0; i < 3; ++i)
  {
    const double x = 5.0 + 3.0 * i;
    system.AddMonomer({x, 6, 7, x + .9572, 6, 7, x - .23999, 6.9273, 7}, {"O", "H", "H"}, "h2o", 1, 3 * i + 1);
  }
  std::string settings =
      R"({"MBX":{"realspace_cutoff":8.0,"dipole_method":"cg","dipole_tolerance":1e-10,"alpha_ewald_elec":0.4,"grid_density_elec":1.67,"spline_order_elec":6}})";
  system.SetUpFromJson(settings);
  system.SetPBC({25, 0, 0, 0, 25, 0, 0, 0, 25});

  mbx_gpu_pme_set_enabled(0);
  system.Electrostatics(true);
  const auto gradients = system.GetGrads(), virial = system.GetVirial();
  const std::vector<double> energies = {system.GetPermanentElectrostaticEnergy(),
                                        system.GetInducedElectrostaticEnergy()};
  std::vector<double> permanent, dipoles;
  system.GetDipoles(permanent, dipoles);
  if (std::none_of(dipoles.begin(), dipoles.end(), [](double x) { return std::abs(x) > 1.e-8; }))
    throw std::runtime_error("The reference water configuration has no observable polarization");

  mbx_gpu_pme_set_enabled(1);
  raspa_mbx_mc_electrostatics(&system);
  compare(energies, {system.GetPermanentElectrostaticEnergy(), system.GetInducedElectrostaticEnergy()});
  system.Electrostatics(false);
  std::vector<double> actualDipoles;
  system.GetDipoles(permanent, actualDipoles);
  compare(dipoles, actualDipoles);
  system.Electrostatics(true);
  compare(gradients, system.GetGrads());
  compare(virial, system.GetVirial());

  auto xyz = system.GetRealXyz();
  std::copy_n(xyz.begin(), 9, xyz.begin() + 9);
  system.SetRealXyz(xyz);
  try
  {
    raspa_mbx_mc_electrostatics(&system);
  }
  catch (const std::runtime_error&)
  {
    return 0;
  }
  throw std::runtime_error("Full GPU electrostatics accepted coincident molecules");
}
