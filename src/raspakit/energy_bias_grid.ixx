module;

export module energy_bias_grid;

import std;

import archive;
import int3;
import uint3;
import double3;
import double3x3;
import randomnumbers;
import units;
import atom;
import simulationbox;
import forcefield;
import framework;
import component;
import interpolation_energy_grid;
import mc_cell_list;
import ewald_structure_factor;
import mbx_engine;

export enum class EnergyBiasMode : std::uint8_t { Auto = 0, Classical = 1, MBXDirectPolarization = 2, MBXFull = 3 };

export [[nodiscard]] constexpr std::string_view energyBiasModeName(EnergyBiasMode mode) noexcept
{
  switch (mode)
  {
    case EnergyBiasMode::Auto:
      return "Auto";
    case EnergyBiasMode::Classical:
      return "Classical";
    case EnergyBiasMode::MBXDirectPolarization:
      return "MBXDirectPolarization";
    case EnergyBiasMode::MBXFull:
      return "MBXFull";
  }
  return "Unknown";
}

export struct EnergyBiasSettings
{
  /// (new since RASPA 3.1.0: one version, whatever is added before the next release)
  std::uint64_t versionNumber{1};

  bool enabled{false};
  EnergyBiasMode mode{EnergyBiasMode::Auto};
  std::optional<double> spacing{};
  std::optional<uint3> gridSize{};
  std::size_t numberOfOrientations{0};
  double tempering{1.0};
  bool temperingSpecified{false};
  double floorFraction{1.0e-6};
  bool boundaryEnvelope{true};
  /// Accepted framework/volume moves between automatic rebuilds on flexible/variable-box hosts during initialization
  /// and equilibration (default 25; 0 = the startup map for the whole run, no drift or volume rebuilds either;
  /// 1 = rebuilt at every accepted host move, also in production).
  std::optional<std::size_t> rebuildEveryFrameworkMoves{};
  /// RMS framework atom displacement [Angstrom] triggering an immediate rebuild before 'rebuildEveryFrameworkMoves'
  /// (e.g. gate-opening; 0.0 = disabled; inactive when 'rebuildEveryFrameworkMoves' is 0).
  double rebuildRMSDrift{0.35};

  [[nodiscard]] bool isDefault() const noexcept
  {
    return !enabled && mode == EnergyBiasMode::Auto && !spacing.has_value() && !gridSize.has_value() &&
           numberOfOrientations == 0 && tempering == 1.0 && !temperingSpecified && floorFraction == 1.0e-6 &&
           boundaryEnvelope && !rebuildEveryFrameworkMoves.has_value() && rebuildRMSDrift == 0.35;
  }

  bool operator==(const EnergyBiasSettings&) const = default;

  friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const EnergyBiasSettings& s);
  friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, EnergyBiasSettings& s);
};

/**
 * \brief Pretabulated 3D unit-cell energy-bias map and O(1) Walker alias sampler for Widom, CBMC, and GCMC insertions
 *        (Snurr, Bell, Theodorou, J. Phys. Chem. 1993, 97, 13742; Murthi & Snurr, Langmuir 2004, 20, 2489).
 *
 * Tabulates orientation-averaged Boltzmann weights over one periodic unit cell of a rigid framework, using either:
 *  - Mode A ('Classical'): whole-molecule / root-fragment host-guest classical force field (VDW + Ewald
 * electrostatics), or
 *  - Mode B ('MBXDirectPolarization' / 'MBXFull'): 1-guest MBX host-guest energy (permanent PME electrostatics +
 *    direct or full polarization + MBX dispersion) combined with classical host-guest VDW and overlap screening.
 *
 * Positions are sampled in O(1) time via Walker's alias table over unit-cell voxels and replicated uniformly across
 * the supercell. Every sampled or retraced position returns log(rho_bar / rho(r)), which cancels the non-uniform
 * proposal density q(r) = rho(r) / (V * rho_bar) in log space to preserve exact Widom expectations and super-detailed
 * balance.
 */
export struct EnergyBiasGrid
{
  struct Sample
  {
    double3 position{};
    double logImportanceWeight{0.0};  ///< ln(rho_bar / rho_v) = ln(q_uniform(r) / q_bias(r))
  };

  struct BuildInput
  {
    bool hasExternalField{false};
    const ForceField& forceField;
    const SimulationBox& superCellBox;
    const Framework& framework;
    std::span<const Atom> frameworkAtoms;
    const MCCellList* frameworkCellList{nullptr};
    const std::vector<std::optional<InterpolationEnergyGrid>>& interpolationGrids;
    const std::optional<InterpolationEnergyGrid>& externalFieldInterpolationGrid;
    std::span<const Component> allComponents;
    std::size_t componentId{0};
    double netChargeFramework{0.0};
    double beta{0.0};
    bool usesMBX{false};
    bool mbxFlexibleWater{false};
    const std::string& mbxSettings;
    double mbxFrameworkPermanentEnergy{0.0};
    EnergyBiasSettings settings{};
    bool hasDynamicFramework{false};
    bool verbose{true};
  };

  SimulationBox unitCellBox{};
  SimulationBox referenceSuperCellBox{};
  int3 numberOfUnitCells{1, 1, 1};
  uint3 dimensions{1, 1, 1};
  bool fullSuperCellGrid{false};
  EnergyBiasMode resolvedMode{EnergyBiasMode::Classical};
  std::size_t orientationsUsed{1};
  double effectiveTempering{1.0};
  std::size_t accessibleVoxels{0};
  double accessibleFraction{0.0};
  double minimumEnergyKelvin{0.0};
  double minLogImportanceWeight{0.0};
  double maxLogImportanceWeight{0.0};
  double buildWallSeconds{0.0};

  /// Per-voxel ln(rho_bar / rho_v), indexed by (ix * Ny + iy) * Nz + iz.
  std::vector<double> logWeights{};
  /// Walker alias table probabilities in [0, 1] and fallback indices.
  std::vector<double> aliasProb{};
  std::vector<std::size_t> aliasIndex{};

  EnergyBiasGrid() = default;

  void build(std::ostream& stream, const BuildInput& input);

  [[nodiscard]] bool empty() const noexcept { return logWeights.empty(); }

  /// Samples a random position inside 'superCellBox' from q(r) = rho_v / (V * rho_bar) in O(1) time.
  [[nodiscard]] Sample samplePosition(RandomNumber& random, const SimulationBox& superCellBox) const noexcept;

  /// Evaluates ln(rho_bar / rho_v) at an arbitrary Cartesian position 'pos' in the live 'currentSuperCellBox'
  /// (fractional-coordinate invariant under cell volume/shape changes and flexible-framework deformations).
  [[nodiscard]] double logImportanceWeight(const double3& pos, const SimulationBox& currentSuperCellBox) const noexcept;
  [[nodiscard]] double logImportanceWeight(const double3& pos) const noexcept;

  /// Maps a Cartesian position in 'currentSuperCellBox' to its voxel linear index in [0, Nx*Ny*Nz).
  [[nodiscard]] std::size_t voxelIndex(const double3& pos, const SimulationBox& currentSuperCellBox) const noexcept;
  [[nodiscard]] std::size_t voxelIndex(const double3& pos) const noexcept;
};
