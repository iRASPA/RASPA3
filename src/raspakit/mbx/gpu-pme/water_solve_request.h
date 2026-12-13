#pragma once
#include <cstddef>
// Separate extension hook keeps the original borrowed request ABI unchanged.
enum WaterAcceleration : unsigned {
    WaterConditionalGraph = 1u, WaterPermanentOverlap = 2u, WaterNeighborPCG = 4u,
    WaterPMEFirst = 1u << 3,
    WaterPolarizableSitesOnly = 1u << 4,
    WaterConcurrentPIP = 1u << 5,
    WaterPCGFusion = 1u << 6,
    WaterDimerWarps = 1u << 7,
    WaterIncrementalField = 1u << 8,
    WaterCuFFTDx = 1u << 9,
    WaterMixedGuess = 1u << 10,
    WaterESPGuess = 1u << 11,
    // Bit 12 belonged to the experimental ESP operator with an unspecified mesh.
    WaterESP = 1u << 13,
    WaterResidentSites = 1u << 14
};
// Borrowed for the synchronous scalar call. Coordinates are in RASPA atom order.
struct WaterSolveRequest {
    bool warm, deviceChecks, cacheBlocks, neighbors, fastInterpolation;
    const double* next;
    const double* accepted;
    std::size_t count;
    const void* owner;
    const double* espMeshCell{};  // Read only with the WaterESP capability. Row-major 3x3 cell in angstroms.
};
#if defined(__ELF__) && !defined(MBX_GPU_PME_COMPANION) && !defined(RASPA_MBX_DEVICE_ELECTROSTATICS)
extern "C" __attribute__((weak)) const WaterSolveRequest* mbx_exchange_water_request(const WaterSolveRequest*) noexcept;
static constexpr auto exchangeWaterRequest = &mbx_exchange_water_request;
extern "C" __attribute__((weak)) unsigned mbx_exchange_water_acceleration(unsigned) noexcept;
static constexpr auto exchangeWaterAcceleration = &mbx_exchange_water_acceleration;
extern "C" __attribute__((weak)) unsigned mbx_water_path_capabilities() noexcept;
static constexpr auto waterPathCapabilities = &mbx_water_path_capabilities;
extern "C" __attribute__((weak)) unsigned long long mbx_water_esp_evaluations() noexcept;
static constexpr auto waterESPEvaluations = &mbx_water_esp_evaluations;
#elif !defined(MBX_GPU_PME_COMPANION)
static constexpr auto waterESPEvaluations = static_cast<unsigned long long (*)() noexcept>(nullptr);
static constexpr auto waterPathCapabilities = static_cast<unsigned (*)() noexcept>(nullptr);
static constexpr auto exchangeWaterAcceleration = static_cast<unsigned (*)(unsigned) noexcept>(nullptr);
static constexpr auto exchangeWaterRequest =
    static_cast<const WaterSolveRequest* (*)(const WaterSolveRequest*) noexcept>(nullptr);
#endif
