// Run twice in separate processes: with MBX_DISPERSION_ENERGY_ONLY=0 and without it (the energy-only default).
#include "bblock/system.h"

#include <algorithm>
#include <cmath>
#include <future>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
void compare_energy(double actual, double expected) {
    if (!std::isfinite(actual) || !std::isfinite(expected) || std::abs(actual - expected) > 1.0e-9)
        throw std::runtime_error("dispersion energy mismatch");
}

void compare_derivatives(const std::vector<double>& actual, const std::vector<double>& expected) {
    if (actual.size() != expected.size() || actual.empty()) throw std::runtime_error("invalid derivative shape");
    bool nonzero = false;
    for (size_t i = 0; i < actual.size(); ++i) {
        if (!std::isfinite(actual[i]) || !std::isfinite(expected[i]) || std::abs(actual[i] - expected[i]) > 1.0e-9)
            throw std::runtime_error("dispersion derivative mismatch");
        nonzero = nonzero || std::abs(expected[i]) > 1.0e-10;
    }
    if (!nonzero) throw std::runtime_error("expected a nonzero derivative");
}

void check_configuration(const std::string& species, int trial) {
    const bool water = species == "h2o";
    bblock::System system;
    auto parameters = nlohmann::json::object();
    auto& mbx = parameters["MBX"];
    mbx["realspace_cutoff"] = 9.0;
    mbx["alpha_ewald_disp"] = trial < 4 ? 0.6 : 0.4;
    mbx["grid_density_disp"] = trial == 5 ? 1.67 : 2.5;
    mbx["spline_order_disp"] = trial == 7 ? 5 : 6;
    if (trial == 6) mbx["grid_fftdim_disp"] = {48, 50, 44};

    const int count = trial % 2 ? 12 : 13;
    for (int i = 0; i < count; ++i) {
        double x = 2.0 + 3.5 * (i % 3) + (i == 0 ? 0.035 * trial : 0.0);
        double y = 2.0 + 3.6 * ((i / 3) % 3);
        double z = 2.0 + 3.4 * (i / 9);
        std::vector<double> xyz{x, y, z};
        if (water)
            xyz.insert(xyz.end(), {x + 0.9572, y, z, x - 0.23999, y + 0.9273, z});
        else
            xyz.insert(xyz.end(), {x - 1.16, y, z, x + 1.16, y, z});
        system.AddMonomer(xyz, {"0", "1", "1"}, species, 1, 3 * i + 1);
    }
    system.SetUpFromJson(parameters);
    const double length = water ? 24.7 : 26.1;
    std::vector<double> cell{length, 0, 0, water ? 0 : -2.7, length, 0, 0, 0, length};
    if (trial == 7) cell[0] += 0.7;
    system.SetPBC(cell);

    const double native = system.Dispersion(true);
    const auto gradient = system.GetGrads();
    const auto virial = system.GetVirial();
    compare_energy(raspa_mbx_mc_dispersion(&system), native);
    compare_energy(raspa_mbx_mc_dispersion(&system), native);
    compare_energy(system.Dispersion(true), native);
    compare_derivatives(system.GetGrads(), gradient);
    compare_derivatives(system.GetVirial(), virial);
}
}  // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--concurrent") {
        if (!helpme::raspaDispersionEnergyOnly()) throw std::runtime_error("unset MBX_DISPERSION_ENERGY_ONLY");
        auto second = std::async(std::launch::async, [] {
            for (int trial = 0; trial < 8; ++trial) check_configuration("co2", trial);
        });
        for (int trial = 0; trial < 8; ++trial) check_configuration("h2o", trial);
        second.get();
        std::cout << "Two interleaved MBX callers passed energy, gradient and virial checks\n";
        return 0;
    }
    for (const std::string species : {"h2o", "co2"})
        for (int trial = 0; trial < 8; ++trial) check_configuration(species, trial);
    std::cout << "16 periodic water/CO2 configurations passed energy, gradient and virial checks\n";
}
