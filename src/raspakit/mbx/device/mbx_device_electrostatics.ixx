module;

export module mbx_device_electrostatics;

import std;

/**
 * \file mbx_device_electrostatics.ixx
 * \brief The electrostatics of MBX on the device contexts of the spatial decomposition: OpenCL, Metal and CUDA.
 *
 * The same entry points as the CUDA extension of mbx/gpu-pme (the particle-mesh Ewald of the molecules, and the
 * full electrostatics with the induced dipoles of water and of CO2 in a rigid framework), written once against
 * `DeviceContext` with the kernels of kernel_source.cpp. A build with BUILD_MBX_GPU_PME and the MBX sources of
 * this tree links them: MBX calls them through the hooks that mbx/gpu-pme/prepare.py puts into its sources.
 *
 * The device computes in double precision where it can (OpenCL with cl_khr_fp64, CUDA) and in single precision
 * where it can not (Metal, OpenCL on Apple GPUs). In single precision the host keeps the conjugate-gradient
 * solve of the dipoles and the energy sums in double precision: the device supplies the fields.
 */
export namespace MBXDevice
{
enum class Backend : std::uint8_t
{
  Automatic = 0,  ///< RASPA_MBX_GPU_DEVICE (opencl, metal or cuda), else Metal, CUDA, OpenCL in that order.
  OpenCL = 1,
  Metal = 2,
  CUDA = 3
};

/// Whether this build has the backend and the machine a device for it.
bool available(Backend backend);
/// The backend of the evaluations of this thread from here on; what the thread holds on a device is released.
void select(Backend backend);
/// The name of the device of this thread (it is taken into use by the call).
std::string deviceName();
/// Whether the device of this thread computes in double precision.
bool doublePrecision();
/// The unnormalized transform of a complex mesh of `dimensions` (the first index runs fastest), on the device.
void transform(std::array<int, 3> dimensions, std::span<std::complex<double>> mesh, bool inverse);
/// What the particle-mesh Ewald does to a real mesh, on the device: its transform, times the influence function
/// (the half spectrum of helPME: [b][a/2+1][c]), transformed back. Unnormalized.
void convolve(std::array<int, 3> dimensions, std::span<double> mesh, std::span<const double> influence);
}  // namespace MBXDevice

/// The device kernels (kernel_source.cpp).
extern const char* const mbxDeviceKernelSource;
