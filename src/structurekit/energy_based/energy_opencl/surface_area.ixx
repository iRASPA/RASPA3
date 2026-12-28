module;

#define CL_TARGET_OPENCL_VERSION 120
#ifdef __APPLE__
#include <OpenCL/cl.h>
#elif _WIN32
#include <CL/cl.h>
#else
#include <CL/opencl.h>
#endif

export module energy_opencl_surface_area;

import std;

import int3;
import uint3;
import double2;
import double3;
import double4;
import float4;
import double3x3;
import pair_interactions;
import crystal;
import blocking_spheres;

import energy_shared_isosurface;

export struct EnergyOpenCLSurfaceArea
{
  EnergyOpenCLSurfaceArea();
  ~EnergyOpenCLSurfaceArea();
  EnergyOpenCLSurfaceArea(const EnergyOpenCLSurfaceArea&) = delete;
  EnergyOpenCLSurfaceArea& operator=(const EnergyOpenCLSurfaceArea&) = delete;
  EnergyOpenCLSurfaceArea(EnergyOpenCLSurfaceArea&& other) noexcept { *this = std::move(other); }
  EnergyOpenCLSurfaceArea& operator=(EnergyOpenCLSurfaceArea&& other) noexcept
  {
    std::swap(energyGridProgram, other.energyGridProgram);
    std::swap(energyGridKernel, other.energyGridKernel);
    std::swap(energyGridWorkGroupSize, other.energyGridWorkGroupSize);
    std::swap(area, other.area);
    return *this;
  }

  cl_program energyGridProgram{};
  cl_kernel energyGridKernel{};
  static const char *energyGridKernelSource;
  size_t energyGridWorkGroupSize{0};

  // Extracts the surface where an arbitrary field crosses 'isoValue'. Which field is handed in decides what
  // the area means: the energy field of a single probe atom gives the surface that atom sees, a molecular
  // free-energy field gives the surface a whole molecule sees once its orientations are averaged over.
  // The triangles themselves, three corners to a triangle, in fractional coordinates. Handing these back is
  // what lets a surface be divided among the atoms rather than only measured.
  //
  // When `gradients` is given it is filled with the field's gradient at each of those same corners, held per
  // grid step and pointing towards larger values of the field, which on an energy field is into the wall. That
  // is the same sense the processor extractor uses, so the two are interchangeable and a consumer of either can
  // be written once; `FieldSense` on the far side is what turns a gradient into an outward normal.
  //
  // The mesh itself is Lewiner's (see `trianglesOfLewinerIsosurface`); positions are interpolated in float, so
  // they will not be bit-identical to the CPU extractor, but the cubes, tilings and interior vertices agree.
  std::vector<double3> trianglesOfIsosurface(std::span<const float> field, uint3 gridSize, double isoValue,
                                             std::vector<double3> *gradients = nullptr);

  IsosurfaceArea areaOfIsosurface(const Crystal &framework, std::span<const float> field, uint3 grid_size,
                                  double isoValue);

  // The surface one probe atom sees. Blocking spheres are written onto the energy field before the surface is
  // drawn through it, as the backend writes them onto every field it returns: a pocket the probe cannot reach
  // is then walled off, and its inside is no part of the area. A point inside a sphere is given
  // `blockedEnergyPerAngstrom` for every Ångström it is inside and no more than `ceiling`; nought for either
  // is the usual figure, the ramp of `blockedEnergyPerAngstromInKelvin` and the ceiling every energy field
  // is held at. A cell with no atoms in it has no surface, and is reported as having none.
  void run(const PairInteractions &interactions, const Crystal &framework, double isoValue,
           std::string probePseudoAtom, uint3 grid_size, std::span<const BlockingSphere> blockingSpheres = {},
           double blockedEnergyPerAngstrom = 0.0, double ceiling = 0.0);

  // The area of the surface, in Å² per unit cell, as last computed; also written to the output file.
  double area{0.0};
};
