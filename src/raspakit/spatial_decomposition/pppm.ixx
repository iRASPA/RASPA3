module;

export module spatial_decomposition_pppm;

import std;

import int3;
import double3;
import double3x3;
import simulationbox;
import atom;
import bond_dipole_definition;
import spatial_decomposition_worker_team;

/**
 * \brief Smooth particle-mesh Ewald (SPME) evaluation of the reciprocal-space Coulomb sum.
 *
 * Replaces the direct k-space loop of the Ewald sum (O(N k_max^3)) by charge assignment with cardinal B-splines
 * of order p onto a K_x x K_y x K_z mesh, one real-to-complex FFT, a multiplication with the influence function
 *   G(m) = C (2 pi / V) exp(-k^2 / 4 alpha^2) / k^2 * |b_x(m_x) b_y(m_y) b_z(m_z)|^2,   k = 2 pi (m . inverseCell),
 * one complex-to-real FFT back, and interpolation of the resulting potential mesh with the analytic derivatives
 * of the same B-splines (Essmann et al., J. Chem. Phys. 103, 8577 (1995)). The reciprocal energy is
 *   E = sum_m G(m) |F(Q)(m)|^2,
 * evaluated in the half spectrum of the real transform, and the gradient on atom i is
 *   dE/dr_i = 2 q_i sum_nodes phi(node) d(M_x M_y M_z)/dr_i.
 * The same Ewald alpha as the force field's real-space part is used, so the self and intramolecular exclusion
 * terms of the direct Ewald code apply unchanged (Interactions::addChargeSelfEnergy and
 * addIntraMolecularChargeExclusionGradient), as does the net-charge correction, for which
 * singleIonFourierSum() provides the mesh analogue of the direct sum's single-ion term.
 *
 * The mesh is shared work: every thread spreads the atoms it owns into a private buffer that covers only the
 * sub-box of the mesh its atoms touch (spread: the B-spline support of the owned atoms, which are spatially
 * compact because the sub-domains are spatial; the sub-box is found per step and per axis as the smallest
 * periodic arc of mesh planes holding the atoms' anchor points, extended by the order - 1 planes of the spline
 * support), the buffers are summed into the FFT input in parallel x-slabs (reduceMeshes: every mesh plane is
 * zeroed and receives the buffers that cover it, so the memory traffic is a small multiple of one mesh instead of
 * one full mesh per thread), thread 0 performs the transforms (solve, using FFTW's own threads), and every thread
 * interpolates the gradients of its own atoms (interpolate). With one thread the atoms are spread directly into
 * the FFT input. Triclinic cells are handled in fractional coordinates. The mesh dimensions are fixed at
 * initialization; the influence function is recomputed when the cell changes (NPT).
 */
export class PPPM
{
 public:
  PPPM() = default;
  ~PPPM() = default;
  PPPM(const PPPM&) = delete;
  PPPM& operator=(const PPPM&) = delete;
  PPPM(PPPM&&) noexcept = default;
  PPPM& operator=(PPPM&&) noexcept = default;

  /// Chooses the mesh (smallest 2^a 3^b 5^c sizes at or below `meshSpacing` along each cell vector), plans the
  /// FFTs and computes the B-spline moduli and the influence function for `box`.
  void initialize(const SimulationBox& box, double alpha, double meshSpacing, std::size_t order,
                  std::size_t numberOfThreads, double coulombConversionFactor);

  /// Use an existing mesh size when sampling a device trajectory on the host.
  void initializeMesh(const SimulationBox& box, double alphaValue, int3 size, std::size_t orderValue,
                      std::size_t numberOfThreads, double conversion, bool measurePlans = true);

  /// Permanent reciprocal energy matrix, with one half of each cross term in each triangle.
  /// Optionally accumulate each source component's electric field at all guest atoms in component order.
  std::vector<double> componentEnergies(std::span<const std::span<const Atom>> components,
                                        std::span<const std::vector<BondDipoleSite>> sites,
                                        std::span<std::vector<double3>> fields = {}, WorkerTeam* team = nullptr);

  /// Rigid source potential and its six symmetric strain derivatives per node (xx xy xz yy yz zz).
  /// Precomputed once for a fixed cell, including the rotation of the framework moments.
  static std::vector<std::array<float, 8>> frameworkPotential(const SimulationBox& box, double alpha, int3 size,
      std::size_t order, double conversion, std::span<const Atom> atoms, std::span<const BondDipoleSite> sites);

  // Fixed-only part to remove from a joint framework and guest mesh.
  static std::pair<double, double3x3> fixedContribution(const SimulationBox& box, double alpha, int3 size,
      std::size_t order, double conversion, std::span<const Atom> atoms, std::span<const BondDipoleSite> sites);

  bool initialized() const { return fft.forwardPlan != nullptr; }
  int3 meshSize() const { return mesh; }
  /// G at a point of the half spectrum (mz <= K_z / 2).
  double influenceAt(std::size_t mx, std::size_t my, std::size_t mz) const
  {
    return influence[(mx * static_cast<std::size_t>(mesh.y) + my) * (static_cast<std::size_t>(mesh.z) / 2 + 1) + mz];
  }
  std::size_t interpolationOrder() const { return order; }
  std::size_t numberOfThreads() const { return threadBuffers.size(); }

  /// Recomputes the influence function serially when the cell or alpha differ from what it was built for.
  /// Thread 0 only.
  void updateBox(const SimulationBox& box, double alphaValue);

  /// Whether the influence function was built for a different cell or alpha (NPT: after every cell update).
  bool influenceFunctionOutdated(const SimulationBox& box, double alphaValue) const;

  /// Parallel recomputation of the influence function, in three steps separated by team barriers: thread 0
  /// calls `beginInfluenceFunction` (sets cell, alpha and the per-thread partial sums), every thread computes
  /// its x-slab of the half spectrum with `computeInfluenceSlab`, and thread 0 reduces the single-ion sum and
  /// strain tensor of the slabs with `finishInfluenceFunction`.
  void beginInfluenceFunction(const SimulationBox& box, double alphaValue, std::size_t numberOfThreads);
  void computeInfluenceSlab(std::size_t thread, std::size_t numberOfThreads);
  void finishInfluenceFunction();

  /// Spreads the charges of the given atoms (sorted-order indices into the SoA arrays) into the private buffer
  /// of `thread`, sized to the mesh sub-box the atoms touch; with a single thread directly into the FFT input
  /// (which is cleared first). Must be followed by reduceMeshes on every thread when there is more than one.
  void spread(std::size_t thread, std::span<const std::uint32_t> atoms, const double* x, const double* y,
              const double* z, const double* charge, const double* scalingCoulomb, bool serial = false);

  /// Position and moment in mesh coordinates, or their two energy derivatives.
  struct Dipole
  {
    double3 position, moment;
  };
  /// Add the directional derivative of the assignment weights to the assembled charge mesh.
  void spreadDipoles(std::span<const Dipole> dipoles);
  /// Interpolate the Hessian times the moment and the gradient of the solved potential.
  Dipole interpolateDipole(const Dipole& dipole) const;

  /// Assembles the FFT input for the x-slab of this thread out of `numberOfThreads`: the planes are zeroed and
  /// the buffers of all threads whose sub-box covers them are added (after all threads finished spreading).
  void reduceMeshes(std::size_t thread, std::size_t numberOfThreads);

  /// Forward transform of the FFT input, influence-function multiplication and inverse transform into the potential
  /// mesh. Returns the reciprocal energy (energy units of the force field). With `withVirial` the strain
  /// derivative of the reciprocal energy is accumulated as well (see reciprocalStrainDerivative). Serial
  /// convenience for the three steps below.
  double solve(bool withVirial);

  /// The solve in three steps separated by team barriers: thread 0 transforms the charge mesh
  /// (forwardTransform), every thread multiplies its x-slab of the half spectrum with the influence function and
  /// accumulates its share of the energy and strain derivative (applyInfluence), and thread 0 reduces the shares
  /// and transforms back into the potential mesh (backwardTransform, returning the reciprocal energy).
  void forwardTransform(bool savePermanent = false);
  /// Solve the induced sources alone and add their cross strain with the saved permanent spectrum.
  void solveInduced(std::span<const Dipole> induced, bool withVirial);
  void applyInfluence(std::size_t thread, std::size_t numberOfThreads, bool withVirial, bool response = false);
  double backwardTransform(std::size_t numberOfThreads);

  /// Strain derivative sum_m G(m) |F(Q)(m)|^2 [I - 2 (1/k^2 + 1/(4 alpha^2)) k k^T] of the last solve(true).
  const double3x3& reciprocalStrainTensor() const { return reciprocalStrain; }

  /// The same tensor for a unit point charge without the B-spline moduli, sum_m bare(m) [I - 2 (...) k k^T];
  /// multiplied by the squared net charge it is the strain response of the net-charge correction.
  const double3x3& singleIonStrainTensor() const { return ionStrain; }

  /// Adds the reciprocal gradient dE/dr of the given atoms to fx/fy/fz (sorted-order indexing).
  void interpolate(std::span<const std::uint32_t> atoms, const double* x, const double* y, const double* z,
                   const double* charge, const double* scalingCoulomb, double* fx, double* fy, double* fz) const;

  /// C sum_{m != 0} (2 pi / V) exp(-k^2 / 4 alpha^2) / k^2 over the mesh wave vectors (all m, without the B-spline
  /// moduli): the single-ion term of the net-charge correction.
  double singleIonFourierSum() const { return singleIonSum; }

  std::string status() const;

  /// Smallest integer >= n whose only prime factors are 2, 3 and 5 (FFT-friendly).
  static std::size_t nextFFTFriendly(std::size_t n);

  /// The mesh for a box: along each cell vector the smallest FFT-friendly size at or below `meshSpacing`, and at
  /// least twice the B-spline order.
  static int3 chooseMesh(const SimulationBox& box, double meshSpacing, std::size_t order);

  /// |b(m)|^-2 of the B-spline charge assignment of the given order on K mesh points, m = 0..K-1, with the
  /// modulus at the Nyquist zero of the odd orders interpolated from its neighbours.
  static std::vector<double> bsplineModuli(std::size_t order, std::int32_t K);

  /// Cardinal B-spline weights M_p(w + j), j = 0..p-1, and their derivatives for the fractional offset w in [0, 1).
  static void bsplineWeights(std::size_t order, double w, std::span<double> weights, std::span<double> derivatives);

 private:
  void spreadCharges(std::span<const Atom> atoms, WorkerTeam* team = nullptr);
  std::vector<Dipole> spreadSites(std::span<const BondDipoleSite> sites);
  std::vector<std::array<double, 6>> influenceDerivative;
  int3 mesh{0, 0, 0};
  std::size_t order{5};
  double alpha{0.0};
  double conversionFactor{1.0};
  double3x3 inverseCellAtBuild{};
  double3x3 inverseCell{};
  double volume{0.0};

  /// The FFTW-owned resources: the meshes, the half spectrum and the plans. Released by the destructor, handed
  /// over by the move operations, so PPPM is a movable value.
  struct FftwState
  {
    double* chargeMesh{nullptr};  ///< fftw_malloc'ed real mesh: the assembled charge mesh, input of the forward FFT.
    double* potential{nullptr};   ///< Real output of the inverse transform.
    void* spectrum{nullptr};      ///< fftw_complex half spectrum.
    void* forwardPlan{nullptr};
    void* backwardPlan{nullptr};

    FftwState() = default;
    ~FftwState() { release(); }
    FftwState(const FftwState&) = delete;
    FftwState& operator=(const FftwState&) = delete;
    FftwState(FftwState&& other) noexcept
        : chargeMesh(std::exchange(other.chargeMesh, nullptr)),
          potential(std::exchange(other.potential, nullptr)),
          spectrum(std::exchange(other.spectrum, nullptr)),
          forwardPlan(std::exchange(other.forwardPlan, nullptr)),
          backwardPlan(std::exchange(other.backwardPlan, nullptr))
    {
    }
    FftwState& operator=(FftwState&& other) noexcept
    {
      if (this != &other)
      {
        release();
        chargeMesh = std::exchange(other.chargeMesh, nullptr);
        potential = std::exchange(other.potential, nullptr);
        spectrum = std::exchange(other.spectrum, nullptr);
        forwardPlan = std::exchange(other.forwardPlan, nullptr);
        backwardPlan = std::exchange(other.backwardPlan, nullptr);
      }
      return *this;
    }
    void release();
  };
  FftwState fft{};

  /// Private charge-assignment state of one thread: the buffer over the mesh sub-box its atoms touch.
  struct ThreadBuffer
  {
    /// First mesh index (0 <= start < K) and number of planes (0: no charged atoms) covered along each axis; the
    /// covered indices are start, start + 1, ..., start + length - 1 modulo K (a periodic arc).
    int3 start{0, 0, 0};
    int3 length{0, 0, 0};
    std::vector<double> values{};   ///< length.x * length.y * length.z, x-major.
    std::vector<double> anchors{};  ///< Per charged atom: q, u_x, u_y, u_z (mesh units).
    std::vector<std::uint32_t> histogramX{}, histogramY{}, histogramZ{};  ///< Anchor counts per mesh plane.
  };
  std::vector<ThreadBuffer> threadBuffers{};
  void clearAnchors(ThreadBuffer& buffer);
  double3 meshPosition(const double3& position) const;
  void addAnchor(ThreadBuffer& buffer, double q, const double3& u);
  void spreadAnchors(ThreadBuffer& buffer, bool direct);

  std::vector<std::array<double, 2>> permanentSpectrum{};
  std::vector<double> influence{};  ///< G(m) on the half spectrum.
  std::vector<double> bsplineModulusX{}, bsplineModulusY{}, bsplineModulusZ{};
  double singleIonSum{0.0};
  double3x3 ionStrain{};
  std::vector<Dipole> spreadFramework(const SimulationBox& box, double alphaValue, int3 size, std::size_t orderValue,
      double conversion, std::span<const Atom> atoms, std::span<const BondDipoleSite> sites);
  double3x3 reciprocalStrain{};
  std::vector<double> partialIonSum{};        ///< Per-thread single-ion sums of the influence-function slabs.
  std::vector<double3x3> partialIonStrain{};  ///< Per-thread single-ion strain tensors of the slabs.
  std::vector<double> partialEnergy{};        ///< Per-thread reciprocal energies of the applyInfluence slabs.
  std::vector<double3x3> partialStrain{};     ///< Per-thread reciprocal strain tensors of the slabs.

  std::size_t realSize() const;
  std::size_t complexSize() const;
  void computeBsplineModuli();
  void computeInfluenceFunction(const SimulationBox& box);
};
