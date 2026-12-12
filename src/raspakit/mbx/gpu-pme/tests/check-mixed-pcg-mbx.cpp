// Link with prepared libmbx. For --gpu, link libmbx_guest_pme_cuda with --no-as-needed.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../mixed_pcg_api.h"
#include "bblock/system.h"

extern "C" int mbx_gpu_pme_set_enabled(int) noexcept __attribute__((weak));
extern "C" unsigned long long mbx_gpu_pme_call_count() noexcept __attribute__((weak));

// --external also tests explicit charge sites and injected site potentials.
// The two are distinct boundary conditions. Compare each to its own native CG result.
enum class Host
{
  none,
  charges,
  sites
};
struct Energy
{
  double permanent, induction, external;
};

Energy evaluate(bool enable, bool gpu, double shift, bool reverse, bool withIon, Host host)
{
  bblock::System system;
  const auto water = [&](double x, double y, double z)
  { system.AddMonomer({x, y, z, x + 0.9572, y, z, x - 0.23999, y + 0.92663, z}, {"O", "H", "H"}, "h2o"); };
  const auto guest = [&]()
  {
    if (withIon)
      system.AddMonomer({3.3, 5.1, 5.0}, {"Li"}, "li+");
    else
      system.AddMonomer({3.0, 4.0, 6.0, 3.0, 4.0, 4.85, 3.0, 4.0, 7.15}, {"C", "O", "O"}, "co2cm590");
  };
  if (!reverse) guest();
  water(6.0 + shift, 5.2, 5.0);
  water(6.2, 8.2, 4.9);
  water(6.5, 6.0, 8.0);
  if (reverse) guest();
  system.SetUpFromJson(std::string(R"({"MBX":{"box":[20,0,0,0,20,0,0,0,20],"realspace_cutoff":9.0,)"
                                   R"("dipole_tolerance":1e-26,"dipole_method":"cg","alpha_ewald_elec":0.6,)"
                                   R"("grid_density_elec":2.5,"spline_order_elec":6}})"));
  if (host == Host::charges)
  {
    system.SetExternalChargesAndPositions({0.23, -0.23}, {6.5, 11., 3.7, 8., 11.8, 4.1});
  }
  else if (host == Host::sites)
  {
    const auto n = system.GetNumSites();
    std::vector<double> potential(n), field(3 * n);
    for (size_t i = 0; i < n; ++i)
    {
      potential[i] = 0.01 * std::cos(0.27 * i);
      for (size_t k = 0; k < 3; ++k) field[3 * i + k] = 0.002 * std::sin(0.37 * i + k);
    }
    system.SetExternalElectrostaticPotentialAndFieldInSites(potential, field);
  }
  if (gpu && (!mbx_gpu_pme_set_enabled || !mbx_gpu_pme_call_count)) throw std::runtime_error("Missing CUDA companion");
  if (mbx_gpu_pme_set_enabled) mbx_gpu_pme_set_enabled(gpu);
  const auto calls = raspa_mbx_mixed_pcg_calls(), fallbacks = raspa_mbx_mixed_pcg_fallbacks();
  const auto real = raspa_mbx_mixed_pcg_gpu_calls(), failed = raspa_mbx_mixed_pcg_gpu_fallbacks();
  const auto reciprocal = gpu ? mbx_gpu_pme_call_count() : 0;
  {
    raspa_mbx::MixedPCGScope scope(enable, gpu);
    system.Electrostatics(false);
  }
  if (raspa_mbx_mixed_pcg_calls() != calls + enable || raspa_mbx_mixed_pcg_fallbacks() != fallbacks)
    throw std::runtime_error("Requested solver did not execute");
  if (gpu && (raspa_mbx_mixed_pcg_gpu_calls() == real || raspa_mbx_mixed_pcg_gpu_fallbacks() != failed ||
              mbx_gpu_pme_call_count() == reciprocal))
    throw std::runtime_error("Expected both intermolecular GPU matvec and reciprocal PME");
  return {system.GetPermanentElectrostaticEnergy(), system.GetInducedElectrostaticEnergy(),
          system.GetPermanentElectrostaticEnergyExternalFieldContribution()};
}

int main(int argc, char** argv)
{
  if (!raspa_mbx::mixedPCGAvailable()) throw std::runtime_error("Requires prepared mixed PCG hooks");
  bool gpu = false, external = false;
  for (int i = 1; i < argc; ++i)
  {
    if (std::string(argv[i]) == "--gpu")
      gpu = true;
    else if (std::string(argv[i]) == "--external")
      external = true;
    else
      throw std::runtime_error("Expected --gpu and/or --external");
  }
  std::vector<Host> modes{Host::none};
  if (external) modes.insert(modes.end(), {Host::charges, Host::sites});
  double maxPermanent = 0., maxInduction = 0., maxDifference = 0.;
  for (const Host host : modes)
    for (bool ion : {false, true})
      for (bool reverse : {false, true})
      {
        double initial = 0.;
        for (double shift : {0., 0.09})
        {
          const auto a = evaluate(false, false, shift, reverse, ion, host);
          const auto b = evaluate(true, gpu, shift, reverse, ion, host);
          const double de = b.external - a.external;
          const double dp = b.permanent - a.permanent, di = b.induction - a.induction;
          if (!std::isfinite(de) || (host == Host::sites && std::abs(a.external) < 1.e-12))
            throw std::runtime_error("Invalid external-field fixture");
          if (!std::isfinite(dp) || !std::isfinite(di)) throw std::runtime_error("Non-finite result");
          maxPermanent = std::max({maxPermanent, std::abs(dp), std::abs(de), std::abs(dp + de)});
          maxInduction = std::max(maxInduction, std::abs(di));
          if (!shift)
            initial = dp + di + de;
          else
            maxDifference = std::max(maxDifference, std::abs(dp + di + de - initial));
        }
      }
  std::cout << std::setprecision(17) << "pcg " << raspa_mbx_mixed_pcg_calls() << " iterations "
            << raspa_mbx_mixed_pcg_iterations() << " gpu_real " << raspa_mbx_mixed_pcg_gpu_calls() << " max_permanent "
            << maxPermanent << " max_induction " << maxInduction << " max_delta_error " << maxDifference
            << " kcal/mol\n";
  return std::max({maxPermanent, maxInduction, maxDifference}) > 1.e-10;
}
