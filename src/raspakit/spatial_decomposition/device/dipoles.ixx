module;

export module spatial_decomposition_device_dipoles;

import std;
import double3x3;
import simulationbox;
import system;
import spatial_decomposition_cell_list;
import spatial_decomposition_device_context;
import spatial_decomposition_device_bonded;
import spatial_decomposition_device_mesh;

/// Molecular dipoles use the atom lists' rebuild criterion, but have their own midpoint neighbours.
/// A row per site (dipoles followed by atoms) gives each work-item a private gradient. A second
/// gather by atom distributes the two endpoint gradients without floating-point atomics.
export class DeviceDipoles
{
 public:
  // Consecutive lanes share one neighbour row in force, direct polarization and sampling kernels.
  static constexpr std::size_t rowLanes = 8;
  static constexpr std::size_t pairItems(std::size_t atoms, std::size_t bonds) { return rowLanes * (atoms + bonds); }
  void setTopology(DeviceContext& context, const System& system, DeviceMesh& mesh,
                   std::optional<std::size_t> fixedSites);
  // An unoccupied dipolar species leaves no bonds. The other guests may
  // still polarize each other through their real-space charge field.
  bool enabled() const { return !bonds.empty() || ((polarize || hostCount) && atomCount); }
  bool usesReactionMesh() const { return reciprocalSources != 0; }
  std::size_t size() const { return bonds.size(); }
  void build(const CellList& cells, const SimulationBox& box, DeviceBuffer positions, DeviceBuffer slots,
             DeviceBuffer cell, DeviceBuffer counts, std::uint32_t totalIndex);
  void finishBuild(std::uint32_t needed);
  void enqueueSites(DeviceBuffer position, DeviceBuffer relative, DeviceBuffer slots, DeviceMesh& mesh,
                    DeviceBonded& bonded);
  void enqueueField(DeviceBuffer position, DeviceBuffer relative, DeviceBuffer slots, DeviceBuffer force,
                    DeviceMesh& mesh, DeviceBonded& bonded);
  void enqueueForces(DeviceBuffer position, DeviceBuffer relative, DeviceBuffer slots, DeviceBuffer force,
                     DeviceMesh& mesh, DeviceBonded& bonded);
  bool usesMutualPolarization() const { return mutual; }
  bool tightMutualTolerance() const { return mutual && tolerance < 1.e-6f; }
  std::pair<std::size_t, double> lastMutualSolve() const { return {previousIterations, residual}; }
  DeviceDipoleProfile profile{};
  void samplePairs(DeviceBuffer position, DeviceBuffer slots, DeviceBuffer relative, DeviceBonded& bonded,
                   DeviceBuffer species, std::uint32_t start, DeviceBuffer output, std::size_t groups,
                   std::size_t lanes, std::size_t localBytes);
  DeviceBuffer probeBuffer() const { return probes.get(); }
  void sampleDirectPolarization(DeviceBuffer position, DeviceBuffer slots, DeviceBuffer relative, DeviceBonded& bonded,
                                DeviceBuffer species, std::uint32_t start, DeviceBuffer output, std::size_t groups,
                                std::size_t lanes, std::uint32_t columns);
  void enqueueRead();
  DevicePartialRows partialRows() const { return {partialBuffer.get(), 0, sums.size() / partials, partials}; }
  void collect(double& charge, double& exclusion, double& polarization, double3x3& strain,
               double& hostVDW, double& hostCharge, double& hostFourier, double& intraCoulomb,
               std::span<const float> compact = {}) const;

 private:
  struct Bond
  {
    std::uint32_t a, b;
    float magnitude;
    std::uint32_t framework{0};
  };
  static_assert(sizeof(Bond) == 16);
  static constexpr std::size_t group = 64, partials = 16;
  static_assert(group % rowLanes == 0);
  DeviceContext* context{nullptr};
  DeviceKernel directPolarizationSampleKernel{}, sampleKernel{}, sitesKernel{}, pairsKernel{}, gatherKernel{},
      fieldKernel{};
  void setFramework(const System& system, DeviceMesh& mesh);
  void enqueueFramework(DeviceBuffer position, DeviceBuffer slots, DeviceBuffer relative, DeviceMesh& mesh, DeviceBonded& bonded,
                        bool fieldOnly);
  DeviceKernel frameworkKernel{};
  // Static exclusions and topology survive slot changes. Only the image parity of
  // molecular bonds accompanies the atom layout on a rebuild.
  DeviceKernel clearKernel{}, binKernel{}, scanKernel{}, scatterKernel{}, sortKernel{}, rowsKernel{};
  DeviceBufferOwner parity{}, flags{}, buildSites{}, bins{}, ranks{}, order{}, exclusionOffsets{}, exclusions{};
  std::vector<std::uint32_t> imageParity;
  DeviceBuffer buildCell{};
  std::uint32_t hostCount{}, gridX{}, gridY{}, gridZ{}, binCapacity{}, neighborCapacity{};
  float radiusSquared{};
  void enqueueRows(std::uint32_t fill);
  void scan(DeviceBuffer buffer, std::uint32_t count, DeviceBuffer totals, std::uint32_t index);
  std::uint32_t hostAtoms{}, types{};
  float hostVDWCutoffSquared{};
  DeviceBufferOwner hostGrid{}, hostSites{}, hostLJ{}, atomTypes{}, hostResults{};
  std::vector<Bond> bonds{};
  std::uint32_t atomCount{0}, bondCount{0};
  std::uint32_t guestAtoms{0}, mobileStart{0};
  std::uint32_t polarize{}, reciprocalSources{};
  DeviceBufferOwner alphaBuffer{}, induced{}, probes{}, probeGradients{};
  // The permanent field stays in induced until PCG has converged. The extra mesh
  // sites keep the permanent probe Hessians intact for the variational forces.
  bool mutual{};
  float thole{-1.0f}, permanentThole{}, tolerance{}, residual{};
  std::size_t iterationLimit{}, previousIterations{};
  DeviceBufferOwner pcgSites{}, pcgMesh{}, pcgWork{}, pcgState{}, pcgPartials{};
  std::uint32_t reductionGroups{};
  DeviceKernel reduceKernel{}, prepareKernel{}, applyKernel{}, finishKernel{};
  void solveMutual(DeviceBuffer position, DeviceBuffer relative, DeviceBuffer slots, DeviceMesh& mesh,
                   DeviceBonded& bonded);
  std::vector<float> sums{};
  DeviceBufferOwner definitions{}, endpointOffsets{}, endpoints{}, offsets{}, neighbors{}, sites{}, gradients{},
      partialBuffer{};
};
