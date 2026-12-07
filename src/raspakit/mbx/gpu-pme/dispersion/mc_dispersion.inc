// Optional RASPA energy-only entry point for MBX reciprocal dispersion.
#include "bblock/system.h"
#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <vector>

namespace {
namespace mc_dispersion {
thread_local bool energy_requested = false;

struct EnergyScope {
    const bool previous = energy_requested;
    EnergyScope() { energy_requested = true; }
    ~EnergyScope() { energy_requested = previous; }
};

bool statistics_enabled() {
    static const bool enabled = [] {
        const char* setting = std::getenv("MBX_DISPERSION_STATS");
        return setting && std::strcmp(setting, "1") == 0;
    }();
    return enabled;
}

struct Counters {
    unsigned long long energy_only = 0, legacy = 0, builds = 0, hits = 0;
    ~Counters() {
        if (statistics_enabled())
            std::fprintf(stderr, "MBX_DISPERSION_STATS energy_only=%llu legacy=%llu plan_builds=%llu plan_hits=%llu\n",
                         energy_only, legacy, builds, hits);
    }
};
thread_local Counters counts;

struct Geometry {
    std::array<double, 6> cell;
    std::array<int, 3> requested_grid;
    std::vector<int> explicit_grid;
    double alpha;
    int order;
    size_t threads;

    bool operator==(const Geometry& other) const {
        return cell == other.cell && requested_grid == other.requested_grid && explicit_grid == other.explicit_grid &&
               alpha == other.alpha && order == other.order && threads == other.threads;
    }
};

struct SolverCache {
    using Solver = helpme::PMEInstance<double>;
    std::unique_ptr<Solver> plan;
    Geometry geometry{};

    Solver& acquire(Geometry current) {
        if (plan && current == geometry) {
            if (statistics_enabled()) ++counts.hits;
            return *plan;
        }
        std::unique_ptr<Solver> fresh(new Solver);
        if (!current.explicit_grid.empty()) fresh->SetFFTDimension(current.explicit_grid);
        const auto& grid = current.requested_grid;
        fresh->setup(6, current.alpha, current.order, grid[0], grid[1], grid[2], -1, 0);
        const auto& cell = current.cell;
        fresh->setLatticeVectors(cell[0], cell[1], cell[2], cell[3], cell[4], cell[5], Solver::LatticeType::XAligned);
        geometry = std::move(current);
        plan = std::move(fresh);
        if (statistics_enabled()) ++counts.builds;
        return *plan;
    }
};
thread_local SolverCache cache;
}  // namespace mc_dispersion
}  // namespace

extern "C" double raspa_mbx_mc_dispersion(void* raw_system) {
    auto& system = *static_cast<bblock::System*>(raw_system);
    if (!helpme::raspaDispersionEnergyOnly()) return system.Dispersion(false);
    mc_dispersion::EnergyScope scope;
    return system.Dispersion(false);
}
