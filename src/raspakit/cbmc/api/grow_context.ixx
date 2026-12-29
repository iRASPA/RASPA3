module;

export module cbmc_grow_context;

import atom;
import forcefield;
import framework;
import simulationbox;
import interpolation_energy_grid;
import energy_bias_grid;
import cross_links;
export import mc_cell_list;
export import interactions_neighbourhood;

import std;

export namespace CBMC
{
/**
 * \brief A pair of a trial atom and a background atom that the overlap test of the external energy leaves alone.
 *
 * The pairs a cross-link excludes (the linked sites, and the 1-3 pairs across the link) sit at bond distance, far
 * above 'energyOverlapCriteria', while their non-bonded energy is removed again by the link's terms; an overlap
 * flagged by such a pair would close every direction of the regrowth. An exempt pair above the criterion is left
 * out of the external energy, and the link's terms (the tethers) leave its non-bonded energy out of the exclusion
 * likewise, by the same rule on the same positions: counting it and subtracting it again would leave the noise of
 * the difference of two huge numbers. 'trialAtom' indexes the evaluated trial set, 'backgroundAtom' the context's
 * molecule atoms.
 */
struct OverlapExemption
{
  std::size_t trialAtom{};
  std::size_t backgroundAtom{};
};

/**
 * \brief Which cut-offs a growth context evaluates the external energies with.
 *
 *  - Growth: the cut-offs the CBMC grow/retrace itself uses -- the inner 'dualCutOff' for all three
 *    when the force field enables the dual cut-off scheme, the full cut-offs otherwise. The dual
 *    cut-off decision is made here, once; the entry points of the 'cbmc' module correct their results
 *    to the full cut-offs before returning them whenever the context actually grew at the inner
 *    cut-off ('GrowContext::growsAtInnerCutOff').
 *  - Full: the force field's full cut-offs regardless of the dual cut-off setting (e.g. the initial
 *    configuration and the reference grows). No correction is applied for such a context.
 *  - Inner: the inner 'dualCutOff' for all three (the other side of the dual cut-off correction).
 */
enum class CutOffMode : std::size_t
{
  Growth = 0,
  Full = 1,
  Inner = 2,
};

/**
 * \brief Which scheme grows and retraces the chain beyond the first bead.
 *
 *  - ConfigurationalBias: the Rosenbluth scheme; the per-step weight is the sum of the Boltzmann
 *    factors of the trial directions. Its weight is the classic Rosenbluth weight, so its average over
 *    fresh insertions is the Widom estimator of the excess chemical potential.
 *  - RecoilGrowth: the recoil-growth scheme (Consta et al. 1999); the per-step weight counts the
 *    available (open, feeler-viable) directions and divides by the openness probability. Its weight
 *    is only established as a valid factor in a Metropolis acceptance RATIO; it is not the Rosenbluth
 *    weight whose average is the Widom estimator. Widom sampling therefore always grows with
 *    configurational bias, whatever the production moves use.
 *
 * The force field's 'useRecoilGrowth' sets the default of a context; a caller that needs a specific
 * scheme derives it with 'withChainScheme'.
 */
enum class ChainScheme : std::size_t
{
  ConfigurationalBias = 0,
  RecoilGrowth = 1,
};

/**
 * \brief The sampling parameters of a CBMC grow or retrace.
 *
 * None of these changes the sampled distribution, only the efficiency (and cost) of the sampling.
 * They are read from the force field file into 'ForceField::settings' and copied into every 'GrowContext'
 * at construction ('fromForceField'); a caller that needs different parameters for one grow (a test, the Widom
 * estimator, the ideal-gas reference grows) derives a context with 'GrowContext::withSettings' or
 * 'withChainScheme' instead of editing the force field.
 */
struct GrowthSettings
{
  /// Chain scheme beyond the first bead.
  ChainScheme chainScheme{ChainScheme::ConfigurationalBias};
  /// Trial positions of the first bead ('FirstBeadScheme::MultipleFirstBead' and 'Reinsertion').
  std::size_t numberOfFirstBeadPositions{10};
  /// Trial directions 'k' per configurational-bias step.
  std::size_t numberOfTrialDirections{10};
  /// Trial spins per trial direction among which the torsion orientation is Rosenbluth-selected.
  std::size_t numberOfTorsionTrialDirections{100};
  /// Internal Metropolis moves per placed bead of the rigid-body tilt and ring-closure samplers.
  std::size_t numberOfTrialMovesPerOpenBead{150};
  /// Attempt probability of the large-angle ring crankshaft per internal ring move.
  double ringCrankshaftProbability{0.2};
  /// Attempt probability of the whole-ring junction tilt per internal ring move.
  double ringTiltProbability{0.25};
  /// A grow whose weight (of any step) falls below this is reported as failed (std::nullopt); 0.0 (the
  /// default) is no floor. A positive floor is not applied to the retrace and breaks detailed balance (see
  /// 'ForceFieldSettings::minimumRosenbluthFactor').
  double minimumRosenbluthFactor{0.0};
  /// Trial directions 'k' per recoil-growth step.
  std::size_t recoilGrowthNumberOfTrialDirections{5};
  /// Recoil (feeler) length 'l' of recoil growth.
  std::size_t recoilGrowthMaximumRecoilLength{2};

  [[nodiscard]] static GrowthSettings fromForceField(const ForceField &forceField)
  {
    return GrowthSettings{
        .chainScheme = forceField.settings.useRecoilGrowth ? ChainScheme::RecoilGrowth : ChainScheme::ConfigurationalBias,
        .numberOfFirstBeadPositions = forceField.settings.numberOfFirstBeadPositions,
        .numberOfTrialDirections = forceField.settings.numberOfTrialDirections,
        .numberOfTorsionTrialDirections = forceField.settings.numberOfTorsionTrialDirections,
        .numberOfTrialMovesPerOpenBead = forceField.settings.numberOfTrialMovesPerOpenBead,
        .ringCrankshaftProbability = forceField.settings.cbmcRingCrankshaftProbability,
        .ringTiltProbability = forceField.settings.cbmcRingTiltProbability,
        .minimumRosenbluthFactor = forceField.settings.minimumRosenbluthFactor,
        .recoilGrowthNumberOfTrialDirections = std::max<std::size_t>(1, forceField.settings.recoilGrowthNumberOfTrialDirections),
        .recoilGrowthMaximumRecoilLength = std::max<std::size_t>(1, forceField.settings.recoilGrowthMaximumRecoilLength)};
  }
};

/**
 * \brief Everything a CBMC grow or retrace needs to know about its environment: the force field,
 * the box, the framework and its atoms, the background molecule atoms, the inverse temperature, the
 * cut-offs to evaluate external energies with, and the sampling parameters ('GrowthSettings').
 *
 * Holds references and spans into the owning system, so it is a cheap value and must not outlive it.
 * Build one with 'System::makeGrowContext' (or the constructor for an environment that is not a
 * system, e.g. the ideal-gas grows), and derive variants with the 'with...' members: a different
 * background ('withMoleculeAtoms', used by moves that grow against an edited copy of the molecule
 * atoms; 'withSkippedMolecule', used by moves whose trial molecule carries a different id than the
 * molecule it replaces), different cut-offs ('withCutOffMode', 'withFullCutOffs', 'withInnerCutOffs',
 * used by the dual cut-off correction), or different sampling parameters ('withSettings',
 * 'withChainScheme'; Widom sampling and the ideal-gas reference grows must use configurational
 * bias). Those are the only fields a caller ever varies; every other field is fixed by the system,
 * which is why there is no aggregate initialization to keep in sync.
 *
 * Background exclusion: the inter-molecular energy never pairs a trial atom with a background atom
 * of the same molecule id, so a molecule regrown under its own id (reinsertion, partial
 * reinsertion, reptation) is automatically excluded from its own background. Only when the trial
 * atoms carry a NEW id while the old molecule is still in the background (identity change) must
 * the old molecule be excluded explicitly, with 'withSkippedMolecule'. The exclusion is part of the
 * environment, so every evaluation through the context (grow, retrace, dual cut-off correction)
 * applies it consistently.
 */
struct GrowContext
{
  GrowContext(bool hasExternalField, const ForceField &forceField, const SimulationBox &simulationBox,
              const std::vector<std::optional<InterpolationEnergyGrid>> &interpolationGrids,
              const std::optional<InterpolationEnergyGrid> &externalFieldInterpolationGrid,
              const std::optional<Framework> &framework, std::span<const Atom> frameworkAtoms,
              std::span<const Atom> moleculeAtoms, double beta, CutOffMode cutOffMode = CutOffMode::Growth)
      : hasExternalField(hasExternalField),
        forceField(forceField),
        simulationBox(simulationBox),
        interpolationGrids(interpolationGrids),
        externalFieldInterpolationGrid(externalFieldInterpolationGrid),
        framework(framework),
        frameworkAtoms(frameworkAtoms),
        moleculeAtoms(moleculeAtoms),
        beta(beta),
        cutOffMode(cutOffMode),
        cutOffFrameworkVDW(frameworkVDWCutOff(forceField, cutOffMode)),
        cutOffMoleculeVDW(moleculeVDWCutOff(forceField, cutOffMode)),
        cutOffCoulomb(coulombCutOff(forceField, cutOffMode)),
        settings(GrowthSettings::fromForceField(forceField))
  {
  }

  bool hasExternalField;
  const ForceField &forceField;
  const SimulationBox &simulationBox;
  const std::vector<std::optional<InterpolationEnergyGrid>> &interpolationGrids;
  const std::optional<InterpolationEnergyGrid> &externalFieldInterpolationGrid;
  const std::optional<Framework> &framework;
  std::span<const Atom> frameworkAtoms;
  std::span<const Atom> moleculeAtoms;
  // Only ordinary insertion, deletion and reinsertion mark their accepted background. A copied trial
  // environment never owns a committed guest buffer. The host coordinates remain authoritative.
  const void *acceptedGuestOwner{};
  /// Cell list built over exactly 'moleculeAtoms' (the system's, see 'System::cellList'), or nullptr for the
  /// brute-force background loop. Reset by 'withMoleculeAtoms' since the list no longer describes the
  /// background; set with 'withCellList'.
  const MCCellList *cellList{nullptr};
  /// The background gathered once for a batch of trial sets (see Interactions::Neighbourhood), or nullptr.
  /// An evaluation uses it when it covers the trial set and the cut-offs ('Neighbourhood::covers'), and
  /// gathers for itself otherwise. Gathered over 'moleculeAtoms' with 'skipBackgroundMolecule' left out,
  /// so it is reset by 'withMoleculeAtoms' and 'withSkippedMolecule'; set with 'withNeighbourhood'.
  const Interactions::Neighbourhood* neighbourhood{nullptr};
  /// Cell list built over exactly 'frameworkAtoms' (see 'System::frameworkCellList'), or nullptr for the
  /// brute-force framework loop. The framework-molecule energy of a trial set then gathers the framework atoms
  /// around the set (or reads 'frameworkNeighbourhood' when it covers the set) and evaluates with the dense
  /// kernels; the atoms with an interpolation grid read the grid as before. Set with 'withFrameworkCellList'.
  const MCCellList* frameworkCellList{nullptr};
  /// The framework atoms gathered once for a batch of trial sets, or nullptr. Set with 'withFrameworkNeighbourhood'.
  const Interactions::Neighbourhood* frameworkNeighbourhood{nullptr};
  /// Per-component pretabulated energy-bias insertion grids of the owning system, or nullptr when unused / ideal-gas.
  const std::vector<std::optional<EnergyBiasGrid>> *energyBiasGrids{nullptr};
  /// Molecule id whose atoms in 'moleculeAtoms' are ignored by every energy evaluation (see the
  /// class comment); std::nullopt skips nothing beyond the same-id rule.
  std::optional<std::size_t> skipBackgroundMolecule{};
  double beta;
  /// Which cut-offs the three values below hold (see 'CutOffMode'); decides whether the dual cut-off
  /// correction applies to a result grown with this context.
  CutOffMode cutOffMode;
  double cutOffFrameworkVDW;
  double cutOffMoleculeVDW;
  double cutOffCoulomb;
  GrowthSettings settings;
  /// The cross-links of the molecule being regrown, with the partner side frozen (see CrossLinkTether).
  /// Their terms are added to the external energy of the growth step that places the last atom they
  /// depend on, so the Rosenbluth weights and the returned energies include them. Empty for a molecule
  /// without links (and for every grow of a new molecule). Set with 'withCrossLinkTethers'.
  std::span<const CrossLinkTether> crossLinkTethers{};

  /// Whether a grow or retrace with this context evaluates its external energies at the inner cut-off
  /// of the dual cut-off scheme, i.e. whether the entry points correct their results to the full cut-offs.
  [[nodiscard]] bool growsAtInnerCutOff() const
  {
    return cutOffMode == CutOffMode::Growth && forceField.settings.useDualCutOff;
  }

  /// The same environment with the molecule background replaced (e.g. the system's molecule atoms
  /// with a pair removed, or with already grown group members appended).
  [[nodiscard]] GrowContext withMoleculeAtoms(std::span<const Atom> background) const
  {
    GrowContext copy(*this);
    copy.moleculeAtoms = background;
    copy.acceptedGuestOwner = nullptr;
    copy.cellList = nullptr;
    copy.neighbourhood = nullptr;
    return copy;
  }

  /// The same environment with the inter-molecular background queried through 'list' (built over this
  /// context's 'moleculeAtoms'); nullptr restores the brute-force loop.
  [[nodiscard]] GrowContext withCellList(const MCCellList *list) const
  {
    GrowContext copy(*this);
    copy.cellList = list;
    return copy;
  }

  /// The same environment with the background of a batch of trial sets pre-gathered in 'gathered' (over
  /// this context's 'moleculeAtoms' and skipped molecule); nullptr restores the per-evaluation gather.
  [[nodiscard]] GrowContext withNeighbourhood(const Interactions::Neighbourhood* gathered) const
  {
    GrowContext copy(*this);
    copy.neighbourhood = gathered;
    return copy;
  }

  /// The same environment with the framework atoms queried through 'list' (built over this context's
  /// 'frameworkAtoms'); nullptr restores the brute-force loop.
  [[nodiscard]] GrowContext withFrameworkCellList(const MCCellList* list) const
  {
    GrowContext copy(*this);
    copy.frameworkCellList = list;
    return copy;
  }

  /// The same environment with the framework atoms around a batch of trial sets pre-gathered in 'gathered'
  /// (a 'Background::Framework' neighbourhood over this context's 'frameworkAtoms'); nullptr restores the
  /// per-evaluation gather.
  [[nodiscard]] GrowContext withFrameworkNeighbourhood(const Interactions::Neighbourhood* gathered) const
  {
    GrowContext copy(*this);
    copy.frameworkNeighbourhood = gathered;
    return copy;
  }

  /// The same environment with per-component pretabulated energy-bias grids attached.
  [[nodiscard]] GrowContext withEnergyBiasGrids(const std::vector<std::optional<EnergyBiasGrid>> *grids) const
  {
    GrowContext copy(*this);
    copy.energyBiasGrids = grids;
    return copy;
  }

  /// Returns the active energy-bias grid for 'componentId', or nullptr when disabled or unbuilt.
  [[nodiscard]] const EnergyBiasGrid *energyBiasGridFor(std::size_t componentId) const noexcept
  {
    if (energyBiasGrids && componentId < energyBiasGrids->size() && (*energyBiasGrids)[componentId].has_value() &&
        !(*energyBiasGrids)[componentId]->empty())
    {
      return &(*(*energyBiasGrids)[componentId]);
    }
    return nullptr;
  }

  /// The same environment with the atoms of background molecule 'moleculeId' ignored (identity
  /// change: the trial molecule has a new id, the old molecule is still in the background).
  [[nodiscard]] GrowContext withSkippedMolecule(std::size_t moleculeId) const
  {
    GrowContext copy(*this);
    copy.skipBackgroundMolecule = moleculeId;
    copy.neighbourhood = nullptr;
    return copy;
  }

  /// The same environment with the cross-link tethers of the molecule being regrown (the caller keeps
  /// the tethers alive for the duration of the grow and retrace).
  [[nodiscard]] GrowContext withCrossLinkTethers(std::span<const CrossLinkTether> tethers) const
  {
    GrowContext copy(*this);
    copy.crossLinkTethers = tethers;
    return copy;
  }

  /// The same environment grown with the given sampling parameters.
  [[nodiscard]] GrowContext withSettings(const GrowthSettings &growthSettings) const
  {
    GrowContext copy(*this);
    copy.settings = growthSettings;
    return copy;
  }

  /// The same environment grown with the given chain scheme (see 'ChainScheme').
  [[nodiscard]] GrowContext withChainScheme(ChainScheme scheme) const
  {
    GrowContext copy(*this);
    copy.settings.chainScheme = scheme;
    return copy;
  }

  /// The same environment for a grow that places a molecule outside the Markov chain: the molecules a system is
  /// created with, the walkers grown to the start of their window, a molecule moved to its cage before the
  /// equilibration. Such a placement has no reverse move to be symmetric with, so it may carry a floor on the
  /// Rosenbluth factor: a grow whose factor falls below 'placementMinimumRosenbluthFactor' is taken as failed
  /// and tried again, which keeps the high-energy placements below the overlap criterion out of the starting
  /// configuration and lets a packing probe see that a box is full. The Monte Carlo moves carry no floor (see
  /// 'ForceFieldSettings::minimumRosenbluthFactor').
  static constexpr double placementMinimumRosenbluthFactor = 1e-150;
  [[nodiscard]] GrowContext forPlacement() const
  {
    GrowContext copy(*this);
    copy.settings.minimumRosenbluthFactor =
        std::max(copy.settings.minimumRosenbluthFactor, placementMinimumRosenbluthFactor);
    return copy;
  }

  /// The same environment evaluated with the cut-offs of 'mode'.
  [[nodiscard]] GrowContext withCutOffMode(CutOffMode mode) const
  {
    GrowContext copy(*this);
    copy.cutOffMode = mode;
    copy.cutOffFrameworkVDW = frameworkVDWCutOff(forceField, mode);
    copy.cutOffMoleculeVDW = moleculeVDWCutOff(forceField, mode);
    copy.cutOffCoulomb = coulombCutOff(forceField, mode);
    return copy;
  }
  [[nodiscard]] GrowContext withFullCutOffs() const { return withCutOffMode(CutOffMode::Full); }
  [[nodiscard]] GrowContext withInnerCutOffs() const { return withCutOffMode(CutOffMode::Inner); }

 private:
  static bool usesInner(const ForceField &forceField, CutOffMode mode)
  {
    return mode == CutOffMode::Inner || (mode == CutOffMode::Growth && forceField.settings.useDualCutOff);
  }
  // The inner cut-off never exceeds the full one. The reader holds 'DualCutOff' below every explicitly set full
  // cut-off, but an automatic cut-off (half the smallest perpendicular width) is only known once the box is, and
  // shrinks with it in a volume move: an inner cut-off left above it reached past the cells the cell list covers
  // and past the minimum image. Held at the full cut-off, the inner and the full evaluation coincide and the
  // dual cut-off correction of that interaction is zero.
  static double frameworkVDWCutOff(const ForceField &forceField, CutOffMode mode)
  {
    return usesInner(forceField, mode) ? std::min(forceField.settings.dualCutOff, forceField.cutOffFrameworkVDW)
                                       : forceField.cutOffFrameworkVDW;
  }
  static double moleculeVDWCutOff(const ForceField &forceField, CutOffMode mode)
  {
    return usesInner(forceField, mode) ? std::min(forceField.settings.dualCutOff, forceField.cutOffMoleculeVDW)
                                       : forceField.cutOffMoleculeVDW;
  }
  static double coulombCutOff(const ForceField &forceField, CutOffMode mode)
  {
    return usesInner(forceField, mode) ? std::min(forceField.settings.dualCutOff, forceField.cutOffCoulomb)
                                       : forceField.cutOffCoulomb;
  }
};
}  // namespace CBMC
