module;

export module spatial_decomposition_device_bonded;

import std;
import spatial_decomposition_pair_kernel;

import double3;
import double3x3;
import spatial_decomposition_device_context;
import spatial_decomposition_device_bonded_topology;

/// The per-molecule results of a step (bonded chain), summed over all molecules.
export struct DeviceBondedResults
{
  /// The self energy is evaluated in double on the host (it depends on the charges and alpha only); the device
  /// evaluates the exclusion of the excluded pairs in a reduced form (the pair term minus its small-r limit) and
  /// the host adds the constant that completes it.
  double self{0.0}, exclusion{0.0}, bond{0.0}, bend{0.0}, torsion{0.0}, improperTorsion{0.0};
  double intraVDW{0.0}, intraCoulomb{0.0};
  /// The strain derivative of the exclusion pairs plus the image-shift part of the scaled pairs evaluated at the
  /// minimum image, (dr - (r_A - r_B)) (x) g_A (both are added to the strain as they are).
  double3x3 exclusionStrain{};
  double3x3 correction{};
};

/**
 * \brief The per-molecule terms on the device: Ewald self and exclusion corrections, bonds, bends, torsions and
 * improper torsions, intramolecular Lennard-Jones and Coulomb pairs, and the atomic-to-molecular virial
 * correction.
 *
 * Three kernels (the shared bonded_kernel_source.cpp compiled by the DeviceContext): one work-item per term
 * instance evaluates the term once and writes the gradient on each of its atoms to a per-instance slot; one
 * work-item per molecule computes its mass-weighted center; one work-item per slot (atom) evaluates the
 * exclusion pairs and the virial correction, gathers the gradients of its terms and adds the sum to the device
 * force of the slot. The term and atom kernels leave per-group partial sums of the energies, the exclusion strain
 * derivative and the virial correction, which the host sums in double. The topology (BondedTopology, built by
 * DeviceStep, including the molecule of every atom) is uploaded once; a slot finds its atom through the slot
 * table of the pair lists, so the molecule size is not limited. The positions of the terms are the float
 * positions relative to the first atom of the molecule, indexed by the atom's index in the system, packed by the
 * host.
 */
export class DeviceBonded
{
 public:
  DeviceBonded() = default;
  ~DeviceBonded() = default;
  DeviceBonded(const DeviceBonded&) = delete;
  DeviceBonded& operator=(const DeviceBonded&) = delete;
  DeviceBonded(DeviceBonded&&) noexcept = default;
  DeviceBonded& operator=(DeviceBonded&&) noexcept = default;

  void initialize(DeviceContext& context);
  bool initialized() const { return static_cast<bool>(atomKernel); }

  /// Uploads the terms of the components (per atom), the molecule table and the masses (blocking).
  void setTopology(const BondedTopology& topology);
  /// The Ewald parameters (`useCharge`: self and exclusion corrections and the intramolecular Coulomb pairs on)
  /// and the cutoffs of the scaled intramolecular pairs.
  void setParameters(double alpha, double conversionFactor, bool useCharge, bool fourier, double cutOffVDW,
                     double cutOffCharge);
  /// The Lennard-Jones switching of the force field, applied to the 1-4 pairs beyond the switching distance as the
  /// pair kernel applies it to the full pairs.
  void setSwitching(const LennardJonesSwitching& switching);
  /// Follows a change of the Ewald alpha.
  void setAlpha(double alpha);
  /// The box (the float cell and inverse cell, columns ax ay az bx by bz cx cy cz, as the pair kernel's) of the
  /// minimum image of the scaled pairs; uploaded with the next enqueue when it changed.
  void setCutoffCell(const double3x3& cell);
  void setBox(const float (&cell)[9], const float (&inverseCell)[9], std::uint32_t orthorhombic);

  /// The number of slots of a list build (the atom kernel runs over the slots).
  void setLayout(std::size_t slots);
  /// Flush changes before the first consumer of the box and Ewald parameters.
  DeviceBuffer parametersForStep();

  /// Enqueues the kernels (after the pair kernel and the mesh interpolation wrote `force`); `relative` holds the
  /// relative position and charge of every atom in the system order, `slotAtom` the system atom of every slot
  /// (noAtom for a dummy slot).
  void enqueue(DeviceBuffer relative, DeviceBuffer slotAtom, DeviceBuffer force);
  /// Enqueues the read-back of the partial sums (complete with a mark / finish of the context).
  void enqueueRead();
  static constexpr std::size_t groupSize = 64;  // BONDED_GROUP and TERM_GROUP
  void sampleTerms(DeviceBuffer descriptors, std::uint32_t start, DeviceBuffer output, std::size_t groups);
  /// Correct the rigid framework virial after gathering all dipole endpoint forces.
  void enqueueRotorVirial(DeviceBuffer relative, DeviceBuffer slots, DeviceBuffer force);

  /// After the read completed: the sums over all molecules.
  DevicePartialRows termRows() const;
  DevicePartialRows atomRows() const;
  DeviceBondedResults collect(bool includeDipoles, std::span<const float> terms = {},
                              std::span<const float> atoms = {}) const;

  /// The per-atom molecule table and the per-molecule centers of the last enqueue (for the polymer overlay's
  /// virial correction).
  DeviceBuffer moleculeOfAtom() const { return moleculeOfAtomBuffer.get(); }
  DeviceBuffer moleculeCenter() const { return moleculeCenterBuffer.get(); }

  std::string status() const;

 private:
  /// Mirrors the BondedParameters struct of the kernel source.
  struct Parameters
  {
    float alpha{0.0f};
    float twoAlphaOverSqrtPi{0.0f};
    float selfPrefactor{0.0f};
    float coulombFactor{0.0f};
    std::uint32_t useCharge{0};
    std::uint32_t numberOfSlots{0};
    std::uint32_t numberOfInstances{0};
    std::uint32_t atomPartialOffset{0};
    float cutOffVDWSquared{0.0f};
    float cutOffChargeSquared{0.0f};
    std::uint32_t fourier{0};
    std::uint32_t switchMode{0};
    float switchDistanceSquared{0.0f};
    float switchDistance{0.0f};
    float switchInverseWidth{0.0f};
    float switchInverseCutOff3{0.0f};
    float switchA12{1.0f};
    float switchA6{1.0f};
    float cell[9]{};         ///< the box of the minimum image of the scaled pairs (ax ay az bx by bz cx cy cz)
    float inverseCell[9]{};
    std::uint32_t orthorhombic{0};
    float chargeCutoffLow{}, cutoffBand{};
    std::uint32_t atoms{};
    float cellLow[9]{};
  };
  static_assert(sizeof(Parameters) == 196);
  std::size_t parameterBytes{sizeof(Parameters) - 9 * sizeof(float)};

  DeviceContext* context{nullptr};
  DeviceKernel sampleKernel{}, termKernel{}, centerKernel{}, atomKernel{}, rotorKernel{};
  std::uint32_t rotorCount{};
  std::size_t rotorGroups{};
  DeviceBufferOwner rotorBuffer{};
  DeviceBufferOwner moleculeOfAtomBuffer{}, moleculeInfoBuffer{}, moleculeCenterBuffer{}, instanceMoleculeBuffer{},
      massBuffer{};
  DeviceBufferOwner frameworkImagesBuffer{};
  DeviceBufferOwner termsBuffer{}, gradientOffsetBuffer{}, atomGradientStartBuffer{}, atomGradientsBuffer{};
  DeviceBufferOwner exclusionStartBuffer{}, exclusionPartnersBuffer{};
  DeviceBufferOwner termGradientBuffer{}, parameterBuffer{}, partialBuffer{};
  std::size_t partialCapacity{0};

  Parameters parameters{};
  bool parametersChanged{true};
  BondedTopology::Sources sources{};
  double alphaValue{0.0}, conversionFactor{0.0};
  std::size_t numberOfMolecules{0}, numberOfTerms{0}, termGroups{0}, centerGroups{0};

  std::vector<float> hostPartials{};
  std::size_t atomGroups{0};
};
