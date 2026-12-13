// Optional scalar-energy path of the external CUDA water solver.
#pragma once

#ifdef MBX_GPU_PME_COMPANION
namespace mbx_gpu {
inline thread_local bool reuseWaterPairTensors = false;
inline thread_local bool reuseWaterPermanent = false;
}
#elif defined(__ELF__) && (defined(__GNUC__) || defined(__clang__))
extern "C" int mbx_gpu_set_water_pair_reuse(int) noexcept __attribute__((weak));
inline constexpr auto setWaterPairReuse = &mbx_gpu_set_water_pair_reuse;
extern "C" int mbx_gpu_set_water_permanent_reuse(int) noexcept __attribute__((weak));
inline constexpr auto setWaterPermanentReuse = &mbx_gpu_set_water_permanent_reuse;
#else
inline constexpr auto setWaterPairReuse = static_cast<int (*)(int) noexcept>(nullptr);
inline constexpr auto setWaterPermanentReuse = static_cast<int (*)(int) noexcept>(nullptr);
#endif
