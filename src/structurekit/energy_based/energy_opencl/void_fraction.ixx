module;

#define CL_TARGET_OPENCL_VERSION 120
#ifdef __APPLE__
#include <OpenCL/cl.h>
#elif _WIN32
#include <CL/cl.h>
#else
#include <CL/opencl.h>
#endif

export module energy_opencl_void_fraction;

import std;

import int3;
import uint3;
import double2;
import double3;
import double3x3;
import pair_interactions;
import crystal;
import blocking_spheres;

export struct EnergyOpenCLVoidFraction
{
  EnergyOpenCLVoidFraction();
  ~EnergyOpenCLVoidFraction();
  EnergyOpenCLVoidFraction(const EnergyOpenCLVoidFraction&) = delete;
  EnergyOpenCLVoidFraction& operator=(const EnergyOpenCLVoidFraction&) = delete;
  EnergyOpenCLVoidFraction(EnergyOpenCLVoidFraction&& other) noexcept { *this = std::move(other); }
  EnergyOpenCLVoidFraction& operator=(EnergyOpenCLVoidFraction&& other) noexcept
  {
    std::swap(energyGridProgram, other.energyGridProgram);
    std::swap(energyGridKernel, other.energyGridKernel);
    std::swap(energyGridWorkGroupSize, other.energyGridWorkGroupSize);
    std::swap(energyVoidFractionProgram, other.energyVoidFractionProgram);
    std::swap(energyVoidFractionKernel, other.energyVoidFractionKernel);
    std::swap(energyVoidFractionWorkGroupSize, other.energyVoidFractionWorkGroupSize);
    std::swap(voidFraction, other.voidFraction);
    return *this;
  }

  cl_program energyGridProgram{};
  cl_kernel energyGridKernel{};
  static const char* energyGridKernelSource;
  size_t energyGridWorkGroupSize{0};

  cl_program energyVoidFractionProgram{};
  cl_kernel energyVoidFractionKernel{};
  static const char* energyVoidFractionKernelSource;
  size_t energyVoidFractionWorkGroupSize{0};

  // The void fraction the probe named sees, at the temperature given. Both matter: a Boltzmann average is
  // meaningless without saying how hot, and a probe is what the average is over.
  // Blocked voxels contribute zero to the average.
  void run(const PairInteractions& interactions, const Crystal& framework, std::string probePseudoAtom, uint3 grid_size,
           double temperature = 298.0, std::span<const BlockingSphere> blockingSpheres = {},
           double blockedEnergyPerAngstrom = 0.0, double ceiling = 0.0);

  // The average of exp(-U/kT) over the grid, as last computed; also written to the output file.
  double voidFraction{0.0};
};
