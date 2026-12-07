module;

export module cbmc;

import std;

import atom;
import molecule;
import double3;
import randomnumbers;
import running_energy;
import component;
export import cbmc_results;  // FirstBeadScheme, GrowResult, RetraceResult
export import cbmc_grow_context;
export import cbmc_grow_step;

// The entry points of the CBMC / recoil-growth machinery: grow a new molecule, regrow (part of) an
// existing one, retrace an existing one, and the base-sampler normalization of a growth plan (for
// moves that pair the weights of two plans).
//
// A grow or retrace has two stages: the first bead is placed with the 'FirstBeadScheme' of the
// request, the remaining beads are grown fragment by fragment with the operator engine using the
// chain scheme of the context ('GrowContext::settings.chainScheme'). The two Rosenbluth weights
// multiply (their logarithms add) and the energies add.
//
// Dual cut-off scheme: when the context grows at the inner cut-off ('GrowContext::growsAtInnerCutOff':
// mode 'Growth' with the scheme enabled in the force field) every entry point corrects its result from
// the inner cut-off to the full cut-offs before returning it -- the external energy is re-evaluated at
// the full cut-offs and the Rosenbluth weight is multiplied by exp(-beta dU) -- so a returned result
// always behaves as if grown or retraced at the full cut-offs. Callers never apply a correction
// themselves.
//
// Error contract:
//  - A grow returns std::nullopt when the trial molecule can not be constructed (every trial of some
//    step overlaps or falls below 'minimumRosenbluthFactor', a recoil-growth dead end, an overlap at
//    the full cut-offs of the dual cut-off scheme, ...). This is an ordinary outcome of the move -- the
//    caller counts it as a rejection.
//  - retraceMolecule requires the pinned old configuration to have proposal support. In MBX
//    moves the target can admit a guest pair excluded by the classical proposal; retraceForMove
//    lets those moves reject that specific zero-probability reverse path.
//  - The functions throw std::runtime_error when the simulation state itself is inconsistent: no
//    growth step can be built for the requested placed set, the exact base sampler exhausts its
//    rejection budget, or the existing molecule overlaps with its environment (at the growth or at the
//    full cut-offs). No weight is defined in these cases and silently continuing would corrupt the
//    acceptance rule, so the error propagates to the driver, which reports the message and stops. The
//    entry points are therefore deliberately NOT noexcept.
export namespace CBMC
{
/// Identity and scaling attributes stamped on every atom of a freshly grown molecule.
struct NewMoleculeIdentity
{
  std::size_t componentId;
  std::size_t moleculeId;
  double scaling{1.0};
  std::uint8_t groupId{0};
  bool isFractional{false};
};

/// The empty placed set: the default of 'GrowRequest::beadsAlreadyPlaced' and
/// 'RetraceRequest::beadsAlreadyPlaced' for every scheme but 'AlreadyPlaced'.
inline const std::vector<std::size_t> noBeadsAlreadyPlaced{};

/// What to grow. Designated initializers keep call sites readable:
///   CBMC::GrowRequest{.firstBead = CBMC::FirstBeadScheme::Pinned, .firstBeadPosition = old.position}
struct GrowRequest
{
  FirstBeadScheme firstBead{FirstBeadScheme::MultipleFirstBead};
  /// Position of the first bead; required for 'Pinned' and 'Fixed'.
  std::optional<double3> firstBeadPosition{};
  /// Indices (into the component's atoms) of the beads that keep their positions; required for
  /// 'AlreadyPlaced'. Must be a valid placed set of the component's fragment graph. A reference: the
  /// component's growth plans are cached by placed set, so the caller's vector is looked up directly.
  const std::vector<std::size_t> &beadsAlreadyPlaced{noBeadsAlreadyPlaced};
};

/// What to retrace; mirrors 'GrowRequest'.
struct RetraceRequest
{
  FirstBeadScheme firstBead{FirstBeadScheme::MultipleFirstBead};
  /// The log of the retained partial first-bead weight of the matching grow ('GrowResult::firstBeadLogStoredR');
  /// 'Reinsertion' only.
  std::optional<double> logStoredR{};
  /// See 'GrowRequest::beadsAlreadyPlaced'; 'AlreadyPlaced' only.
  const std::vector<std::size_t> &beadsAlreadyPlaced{noBeadsAlreadyPlaced};
};

// The background a molecule is grown or retraced against is the context's (see GrowContext): atoms
// with the molecule's own id are never paired with it, and 'GrowContext::withSkippedMolecule'
// excludes one more molecule (identity change). The dual cut-off correction uses the same context,
// so the exclusion is applied consistently to grow, retrace, and correction.

/// Grows a new molecule of 'component' from its reference geometry with the attributes of 'identity'.
/// First-bead schemes: MultipleFirstBead, Pinned, Fixed; any other throws std::invalid_argument.
[[nodiscard]] std::optional<GrowResult> growNewMolecule(RandomNumber &random, const GrowContext &context,
                                                        const Component &component,
                                                        const NewMoleculeIdentity &identity,
                                                        const GrowRequest &request = {});

/// Regrows an existing molecule: the identity, charge, and scaling attributes are those of
/// 'moleculeAtoms' and the molecule record ('atomIndex', 'numberOfAtoms') is that of 'molecule'.
/// First-bead schemes: Reinsertion (the whole molecule at a new position), AlreadyPlaced (part of
/// the molecule, the placed beads keep their positions); any other throws std::invalid_argument.
[[nodiscard]] std::optional<GrowResult> regrowMolecule(RandomNumber &random, const GrowContext &context,
                                                       const Component &component, const Molecule &molecule,
                                                       std::span<const Atom> moleculeAtoms,
                                                       const GrowRequest &request = {.firstBead =
                                                                                         FirstBeadScheme::Reinsertion});

/// The Rosenbluth weight and energies of an existing molecule, with the first bead weighted by the
/// scheme of the request. The trial directions of the remaining beads are drawn from 'random' for
/// every scheme, so the move stays reproducible under a fixed seed.
[[nodiscard]] RetraceResult retraceMolecule(RandomNumber &random, const GrowContext &context,
                                            const Component &component, std::span<const Atom> moleculeAtoms,
                                            const RetraceRequest &request = {});

/// The MBX target can visit configurations excluded by the classical proposal's guest overlap filter.
/// For rigid MBX deletion and whole-molecule reinsertion, 'rejectGuestOverlap' returns std::nullopt
/// when the pinned old pose fails that filter (zero reverse proposal probability). Other errors propagate.
[[nodiscard]] std::optional<RetraceResult> retraceForMove(RandomNumber &random, const GrowContext &context,
                                                          const Component &component, std::span<const Atom> moleculeAtoms,
                                                          bool rejectGuestOverlap, const RetraceRequest &request = {});

/// The log of the base-sampler normalization of a growth plan ('Component::growthPlan'). The Rosenbluth
/// weights of a grow and a retrace are comparable only up to the ratio of their plans' normalizations:
/// one for moves that grow and retrace with the same plan, but a move that pairs two different plans
/// (reptation: the plan of one chain end against that of the other) must add
/// logBaseSamplerNormalization(growPlan) - logBaseSamplerNormalization(retracePlan) to its log
/// acceptance. 'beta' must be the temperature the component's plans were prepared for.
[[nodiscard]] double logBaseSamplerNormalization(double beta, const Component &component,
                                                 const std::vector<GrowStep> &plan);
}  // namespace CBMC
