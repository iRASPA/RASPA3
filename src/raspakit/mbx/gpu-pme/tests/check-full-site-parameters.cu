#include "../full-electrostatics/device_workspace.cuh"
#include <array>
#include <cstdlib>
#include <stdexcept>

int main() {
    using namespace full_electrostatics;
    SiteParameters cache;
    Buffer<double> q, pol, factor;
    std::array<double, 4> charges{0.0, .6, .6, -1.2}, polar{.8, .3, .3, 0}, damping{.8, .3, .3, .1};
    auto update = [&](std::size_t n) {
        cache.update(q, pol, factor, charges.data(), polar.data(), damping.data(), n);
        auto verify = [n](const Buffer<double>& d, const auto& expected) {
            std::array<double, 4> actual{};
            checkCuda(cudaMemcpy(actual.data(), d.p, n * sizeof(double), cudaMemcpyDeviceToHost), "read site parameters");
            if (std::memcmp(actual.data(), expected.data(), n * sizeof(double)) != 0)
                throw std::runtime_error("stale device site parameters");
        };
        verify(q, charges); verify(pol, polar); verify(factor, damping);
    };
    auto counts = [&](unsigned hits, unsigned uploads) {
        if (cache.hits != hits || cache.uploads != uploads) throw std::runtime_error("unexpected transfer count");
    };
    unsetenv("MBX_GPU_FULL_SETUP_REUSE");
    update(4); counts(0, 3);
    update(4); counts(3, 3);
    charges[2] = .65; update(4); counts(5, 4);
    polar[1] = .32; update(4); counts(7, 5);
    damping[0] = .82; update(4); counts(9, 6);
    update(3); counts(9, 9);
    update(4); counts(9, 12);
    setenv("MBX_GPU_FULL_SETUP_REUSE", "0", 1);
    update(4); counts(9, 15);
    setenv("MBX_GPU_FULL_SETUP_REUSE", "1", 1);
    update(4); counts(9, 18);
    update(4); counts(12, 18);
    for (const char* invalid : {"", "true", "2"}) {
        setenv("MBX_GPU_FULL_SETUP_REUSE", invalid, 1);
        try {
            update(4);
            throw std::runtime_error("accepted invalid reuse setting");
        } catch (const std::invalid_argument&) {}
        counts(12, 18);
    }
    unsetenv("MBX_GPU_FULL_SETUP_REUSE");
    update(4); counts(15, 18);
}
