module;

export module spatial_decomposition_device_mesh;

import std;

import double3;
import double3x3;
import int3;
import simulationbox;
import bond_dipole_definition;
import spatial_decomposition_pppm;
import spatial_decomposition_device_context;

/// Times the actual production passes on diagnostic steps. Replaying a
/// reaction stage would add forces twice or consume a cleared spread grid.
export struct DeviceDipoleProfile
{
  using Time = std::chrono::duration<double>;
  Time hostField{}, probes{}, field{}, spread{}, forward{}, influence{}, backward{}, reaction{};
  Time hostForces{}, pairs{}, gather{};
  bool enabled{};

  template<class Work>
  void run(DeviceContext& context, Time& time, Work&& work)
  {
    if (enabled) time = context.profile(work);
    else work();
  }
};

/**
 * \brief The particle-mesh Ewald sum (PPPM) on the device, over the slots of the pair kernel.
 *
 * The device transcription of PPPM in single precision: charge spreading with cardinal B-splines into a
 * fixed-point mesh (integer atomics: not every device has floating-point atomics, and the integer sum is order
 * independent), a real-to-complex 3D FFT of the mesh (own Stockham radix 2/3/4/5 kernels over tiles of lines in
 * local memory; the real z lines are packed into half-length complex transforms, so only the half spectrum
 * kz = 0..Kz/2 is computed; the mesh sizes are 2^a 3^b 5^c by construction and Kz is made even), the influence
 * function computed on the fly per wave vector (so a cell change costs nothing), the inverse FFT and the
 * interpolation of the gradients, which are added to the device force of the slots. The reciprocal energy, its
 * strain derivative and the single-ion sums of the net-charge correction are reduced per work-group on the device
 * and summed in double on the host.
 *
 * The kernels are the shared mesh_kernel_source.cpp, compiled by the DeviceContext of DeviceStep, which owns this
 * object and provides the position / force buffers; the chain is enqueued after the pair kernel of the step (the
 * interpolation adds to the pair forces).
 */
export class DeviceMesh
{
 public:
  DeviceMesh() = default;
  ~DeviceMesh() = default;
  DeviceMesh(const DeviceMesh&) = delete;
  DeviceMesh& operator=(const DeviceMesh&) = delete;
  DeviceMesh(DeviceMesh&&) noexcept = default;
  DeviceMesh& operator=(DeviceMesh&&) noexcept = default;

  /// Builds the kernels for the given B-spline order (3 to 7).
  void initialize(DeviceContext& context, std::size_t order);
  bool initialized() const { return static_cast<bool>(spreadKernel); }

  /// Fixes the mesh, alpha and the Coulomb conversion factor: allocates the mesh buffers, plans the FFTs
  /// (twiddle tables) and computes the B-spline moduli. An odd z size is raised to the next even FFT-friendly size
  /// (see meshSize()). Throws when an axis exceeds the local memory of the device.
  void setup(int3 mesh, double alpha, double conversionFactor);

  /// Mesh-space moments and positions are separate from atom slots, so the pair lists stay unchanged.
  void setDipoles(std::span<const PPPM::Dipole> sites);
  PPPM::Dipole dipoleGradient(std::size_t i) const;
  /// Device-built sites go directly into the spread kernel. Their gradients stay on the device.
  void setDeviceDipoles(std::size_t count, bool ewaldGuestPolarization = false, bool frameworkOnly = false,
                        std::uint32_t guestBonds = 0, bool mutual = false);
  struct GuestRange
  {
    std::uint32_t firstAtom{}, atoms{}, firstBond{}, bonds{};
    double sourceWeight{};
    bool polarizable{};
  };
  // Reciprocal row i contains half cross energies for earlier guests and the
  // diagonal. The shared mesh also supplies the mobile host cross energy.
  struct GuestEnergy
  {
    std::vector<double> reciprocal{};
    std::vector<double> directPolarization{};
    double directPolarizationTotal{};
    std::vector<std::array<double, 2>> pairs{};
    std::array<double, 6> intra{};
    double cross{}, exclusion{};
  };
  void prepareGuestSampling(std::span<const GuestRange> ranges, bool frameworkInSpectrum);
  void enqueueGuestSampling(DeviceBuffer position, DeviceBuffer slots, DeviceBuffer probes, bool profileStages);
  std::chrono::duration<double> guestFFTTime{}, guestProductTime{};
  void collectGuestSampling(std::span<GuestEnergy> energy, double total) const;
  std::size_t sampleBatches() const { return guestBatches.size(); }
  /// Additional fixed-point grids and intermediate product sums, excluding retained spectra.
  std::size_t sampleScratchBytes() const;
  std::size_t sampleTransforms() const { return guestTransforms; }
  std::size_t sampleSpectra() const { return guestTransforms > 1 ? guestTransforms - 1 : 0; }
  /// Remove the reciprocal energy and strain of the affinely anchored sites during cell changes.
  void setFixedSites(std::size_t first, std::size_t count, const SimulationBox& box,
                     std::span<const BondDipoleSite> bonds, bool isotropic);
  /// Store gradient and curvature at guest atoms for the direct polarization and charge forces.
  void interpolateProbes(DeviceBuffer sites, DeviceBuffer gradients, DeviceBuffer position, DeviceBuffer force,
                         DeviceBuffer slots, std::uint32_t guests, std::uint32_t atoms);
  void enqueueMutualField(DeviceBuffer sites, DeviceBuffer gradients, std::uint32_t count);
  void enqueueReaction(DeviceBuffer position, DeviceBuffer force, DeviceBuffer probes, std::uint32_t count,
                       std::uint32_t atoms, DeviceDipoleProfile* profile = nullptr, DeviceBuffer slots = {},
                       DeviceBuffer mutualGradients = {});
  DeviceBuffer dipoleSites() const { return dipoleBuffer.get(); }
  DeviceBuffer dipoleForces() const { return dipoleGradientBuffer.get(); }

  /// Number of slots (positions) to spread and interpolate.
  void setSlots(std::size_t slots);
  /// Follows a change of the Ewald alpha.
  void setAlpha(double alphaValue);
  /// Cell-dependent parameters (inverse cell, volume); written to the device at the next enqueue when changed.
  void updateBox(const SimulationBox& box);

  /// Enqueues the step: spreading, forward FFT, influence function, inverse FFT and (with `interpolate`) the
  /// interpolation of the gradients into `force`. Non-blocking.
  void enqueue(DeviceBuffer position, DeviceBuffer force, bool interpolate, DeviceBuffer slots = {});
  /// Enqueues the read-back of the per-group partial sums (complete with a mark / finish of the context).
  void enqueueRead();
  /// Times the stages of one step synchronously (the fastest of a few runs each; the mesh and `force` are left
  /// modified) and keeps the result for the status report.
  void profile(DeviceBuffer position, DeviceBuffer force);
  /// After the read completed: the reciprocal energy, its strain derivative, the single-ion sum and tensor.
  DevicePartialRows partialRows() const;
  void collect(double& energy, double3x3& strain, double& singleIonSum, double3x3& singleIonStrain,
               std::span<const float> compact = {}) const;

  int3 meshSize() const { return mesh; }
  std::size_t interpolationOrder() const { return order; }
  std::string status() const;

 private:
  static constexpr std::size_t maxAxes = 32;
  /// Mirrors the MeshParameters struct of the kernel source.
  struct Parameters
  {
    float inverseCell[9]{};
    float scale{0.0f};
    float inverseScale{0.0f};
    float prefactor{0.0f};
    float alphaFactor{0.0f};
    float inverseFourAlphaSquared{0.0f};
    std::uint32_t meshX{0}, meshY{0}, meshZ{0};
    std::uint32_t numberOfSlots{0};
    std::uint32_t axisCount{}, isotropicTensor{}, padding[4]{};
    float axes[maxAxes][4]{};  ///< Unit vector in the current cell and reference/current length ratio.
  };
  static_assert(sizeof(Parameters) == 96 + 16 * maxAxes);

  /// The 1D transforms along one axis: the line geometry and the Stockham stage plan. For the real z axis N is the
  /// half length Kz / 2 and the local buffers hold `localLength` = N + 1 values per line (the half spectrum).
  struct AxisPlan
  {
    std::uint32_t N{0}, localLength{0}, radixCode{0}, stages{0};
    std::uint32_t axisStride{0}, lineStride{0}, innerCount{0}, outerStride{0}, tile{1}, tileShift{0};
    std::uint32_t tilesPerOuter{1};  // the tile (lines per work-group) is 2^tileShift
    std::size_t groups{0}, groupSize{64};
    DeviceBufferOwner twiddle{};
  };

  DeviceContext* context{nullptr};
  DeviceKernel spreadKernel{}, realForwardKernel{}, realBackwardKernel{}, fftKernel{}, influenceKernel{},
      interpolateKernel{}, spreadDipolesKernel{}, interpolateDipolesKernel{}, fixedPowerKernel{};
  using DipoleData = std::array<float, 8>;
  std::vector<DipoleData> dipoles{}, dipoleGradients{};
  DeviceBufferOwner dipoleBuffer{}, dipoleGradientBuffer{}, permanentSpectrum{}, frameworkSpectrum{};
  std::uint32_t firstFrameworkBond{};
  DeviceKernel probeKernel{}, inducedSpreadKernel{}, mutualSpreadKernel{};
  bool useEwaldGuestPolarization{}, keepSpectrum{};
  bool cacheSpline(std::uint32_t count, std::uint32_t atoms) const
  {
    const auto capacity = std::min<std::size_t>(spectrumPoints(), std::numeric_limits<std::uint32_t>::max());
    return atoms > count && count <= capacity / (3 * order);
  }
  void retainPermanentSpectrum();
  struct GuestBatch
  {
    std::uint32_t firstSlice{}, slices{}, transforms{}, offset{}, probeSlices{};
  };
  std::vector<GuestBatch> guestBatches{};
  std::size_t productTiles{}, productGroups{};
  DeviceKernel guestSpreadKernel{}, guestProbeKernel{}, productKernel{}, finishProductsKernel{};
  std::vector<std::size_t> guestSources{};
  std::vector<std::size_t> inducedTargets{};
  std::size_t permanentTransforms{}, guestTransforms{};
  DeviceBufferOwner guestWeights{}, guestSlices{}, guestTiles{}, productBuffer{}, reducedProducts{};
  bool weightsReady{}, cacheMutualWeights{};
  std::size_t productStride{};
  std::vector<float> guestProducts{};
  std::uint32_t fixedFirst{}, fixedCount{}, fixedBonds{};
  // For a small number of axes, cache the charge spectrum followed by one spectrum per axis.
  // With charges alone, only the real power per mode is needed.
  DeviceBufferOwner fixedPower{}, fixedAxisIndices{};
  std::array<double3, maxAxes> fractionalAxes{};
  std::array<double, maxAxes> referenceLengths{};
  bool fixedPowerReady{};
  std::size_t dipoleCapacity{0}, dipoleCount{0};
  /// Fixed-point charge mesh, the half spectrum (complex), the real potential mesh.
  DeviceBufferOwner meshBuffer{}, dataBuffer{}, potentialBuffer{}, parameterBuffer{}, partialBuffer{};
  DeviceBufferOwner moduliX{}, moduliY{}, moduliZ{};
  /// exp(-2 pi i k / Kz), k = 0..Kz/2: the twiddles of the real-to-complex unpacking.
  DeviceBufferOwner halfTwiddle{};
  AxisPlan planX{}, planY{}, planZ{};
  std::size_t localMemory{32768};
  std::size_t maxGroupSize{256};

  int3 mesh{0, 0, 0};
  std::size_t order{5};
  double alpha{0.0};
  double conversionFactor{1.0};
  Parameters parameters{};
  bool parametersChanged{true};
  std::size_t influenceGroups{0};
  std::uint32_t lines{0};  ///< z lines of the real transforms (Kx Ky)
  std::vector<float> hostPartials{};
  /// Sampled stage times (seconds): spreading, forward FFTs (with the conversion), influence, backward FFTs,
  /// interpolation.
  std::array<double, 5> stageTimes{};
  bool profiled{false};

  void writeParameters(bool blocking);
  void spreadCharges(DeviceBuffer position, DeviceBuffer slots, std::uint32_t first, std::uint32_t count);
  void enqueueSpread(DeviceBuffer position, DeviceBuffer slots = {}, bool fixed = false);
  void spreadMoments(DeviceBuffer sites, std::uint32_t end, std::uint32_t first = 0, std::uint32_t axis = 0);
  void enqueueForwardTransforms(DeviceBuffer output, std::uint32_t batch = 1, std::uint32_t offset = 0);
  enum class InfluencePass { Permanent, Fixed, FrameworkField, Reaction, MutualField, MutualReaction };
  void enqueueSolve(InfluencePass pass, DeviceDipoleProfile& profile);
  void enqueueInfluence(InfluencePass pass);
  void enqueueBackwardTransforms();
  void interpolateDipoles(DeviceBuffer sites, DeviceBuffer gradients, std::uint32_t count, std::uint32_t mode);
  void enqueueInterpolate(DeviceBuffer position, DeviceBuffer force, bool addDipoles = false);

  void planAxis(AxisPlan& plan, std::uint32_t N, std::uint32_t localLength, std::uint32_t axisStride,
                std::uint32_t lineStride, std::uint32_t innerCount, std::uint32_t outerStride,
                std::uint32_t outerCount);
  void enqueueTransform(const AxisPlan& plan, float sign, DeviceBuffer data, std::uint32_t batch = 1,
                        std::uint32_t offset = 0);
  void enqueueRealTransform(bool forward, DeviceBuffer data, std::uint32_t batch = 1, std::uint32_t offset = 0);
  std::size_t meshPoints() const
  {
    return static_cast<std::size_t>(mesh.x) * static_cast<std::size_t>(mesh.y) * static_cast<std::size_t>(mesh.z);
  }
  /// Points of the half spectrum, Kx Ky (Kz / 2 + 1).
  std::size_t spectrumPoints() const
  {
    return static_cast<std::size_t>(mesh.x) * static_cast<std::size_t>(mesh.y) *
           (static_cast<std::size_t>(mesh.z) / 2 + 1);
  }
};
