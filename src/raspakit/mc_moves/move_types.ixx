module;

export module mc_moves_move_types;

import std;

export struct Move
{
  enum class Types : std::size_t
  {
    Translation = 0,
    RandomTranslation = 1,
    Rotation = 2,
    RandomRotation = 3,
    TranslationSmartMC = 4,           // force-biased (smart MC) translation of a single molecule
    TranslationSmartMCAll = 5,        // force-biased (smart MC) translation of all molecules simultaneously
    RotationSmartMC = 6,              // torque-biased (smart MC) rotation of a single molecule
    RotationSmartMCAll = 7,           // torque-biased (smart MC) rotation of all molecules simultaneously
    TranslationRotationSmartMC = 8,   // combined force- and torque-biased (smart MC) move of a single molecule
    VolumeChange = 9,
    AnisotropicVolumeChange = 10,
    ReinsertionCBMC = 11,
    PartialReinsertionCBMC = 12,
    IdentityChangeCBMC = 13,
    IdentitySwitchCBMC = 14,          // canonical pair identity exchange (MCCCS-MN 'swatch')
    Swap = 15,
    SwapCBMC = 16,
    SwapCFCMC = 17,
    SwapCBCFCMC = 18,
    GibbsVolume = 19,
    GibbsSwapCBMC = 20,
    GibbsConventionalCFCMC = 21,      // parallel CFCMC Gibbs
    GibbsConventionalCBCFCMC = 22,    // parallel CFCMC/CBMC Gibbs
    GibbsSwapCFCMC = 23,              // serial CFCMC Gibbs
    GibbsSwapCBCFCMC = 24,            // serial CFCMC/CBMC Gibbs
    GibbsIdentityChangeCBMC = 25,
    Widom = 26,
    WidomCFCMC = 27,
    WidomCBCFCMC = 28,
    ParallelTempering = 29,
    HybridMC = 30,
    ReactionCBMC = 31,
    ReactionConventionalCFCMC = 32,    // parallel CFCMC reaction MC
    ReactionConventionalCBCFCMC = 33,  // parallel CFCMC/CBMC reaction MC
    ReactionCFCMC = 34,                // serial CFCMC reaction MC
    ReactionCBCFCMC = 35,              // serial CFCMC/CBMC reaction MC
    PairSwap = 36,
    PairSwapCBMC = 37,
    PairSwapCFCMC = 38,
    PairSwapCBCFCMC = 39,
    GroupSwap = 40,                   // insertion/deletion of a neutral group of molecules (conventional)
    GroupSwapCBMC = 41,               // insertion/deletion of a neutral group of molecules (CBMC)
    GroupSwapCFCMC = 42,              // CFCMC insertion/deletion of a neutral group of molecules
    GroupSwapCBCFCMC = 43,            // CB/CFCMC insertion/deletion of a neutral group of molecules
    TetheredProtonHop = 44,           // relocation of a tethered proton among its discrete candidate sites
    Pivot = 45,                       // rotation of a chain part about a randomly selected non-ring bond
    Crankshaft = 46,                  // rotation of a small chain segment about the axis through its two anchors
    Reptation = 47,                   // slithering-snake move: one repeat unit removed at one chain end, regrown at the other
    ConcertedRotation = 48,           // ConRot: driver torsion change with re-bridging of the following trimer (Dodd, Boone, Theodorou)
    BeadDisplacement = 49,            // Random displacement of a single flexible bead
    BeadFlip = 50,                    // Bond-length-preserving rotation of a single bead (kink jump / end rotation)
    DoubleBridging = 51,              // Connectivity-altering exchange of chain tails between two chains (Karayiannis, Mavrantzas, Theodorou)
    IntramolecularDoubleRebridging = 52,  // Connectivity-altering reversal of a chain segment via two closures (IDR)
    CrossLinkSwap = 53,                   // Bond-count-conserving relocation of one end of a cross-link (system move)
    CrossLinkFormationScission = 54,      // Formation or scission of a cross-link between two reactive sites (system move)
    CrossLinkExchange = 55,               // Two cross-links trade partners, (a,b)+(c,d) -> (a,c)+(b,d) (system move)
    PivotCBMC = 56,                       // Pivot with Rosenbluth selection of the rotation angle among k trial angles
    SwapMultiTrialCBMC = 57,              // Multiple-try CBMC insertion/deletion: M trial molecules, selection by weight
    ReinsertionMultiTrialCBMC = 58,       // Multiple-try CBMC reinsertion
    GibbsSwapMultiTrialCBMC = 59,         // Multiple-try CBMC Gibbs swap (cross-system move)
    FractionalReinsertionCBMC = 60,       // CBMC reinsertion of a fractional molecule at its current lambda
    FractionalIdentityExchange = 61,     // Exchange coupling with an integer molecule of the same species
    Count = 62
  };

  /**
   * \brief Sub-timing labels recorded per Monte Carlo move.
   *
   * This is the union of all timing components any move can report. Each move stores a
   * fixed-size array indexed by these labels; the subset that a given move actually uses
   * is described by Move::timingKeys.
   */
  enum class Timing : std::size_t
  {
    Total = 0,
    ExternalField,
    Framework,
    Molecule,
    NonEwald,
    Ewald,
    Tail,
    ExternalFieldMolecule,
    FrameworkMolecule,
    MoleculeMolecule,
    InsertionTotal,
    InsertionExternalField,
    InsertionFramework,
    InsertionMolecule,
    InsertionNonEwald,
    InsertionEwald,
    InsertionTail,
    DeletionTotal,
    DeletionExternalField,
    DeletionFramework,
    DeletionMolecule,
    DeletionNonEwald,
    DeletionEwald,
    DeletionTail,
    LambdaExternalField,
    LambdaFramework,
    LambdaMolecule,
    LambdaNonEwald,
    LambdaEwald,
    LambdaTail,
    LambdaInterchangeNonEwald,
    LambdaInterchangeEwald,
    LambdaInterchangeTail,
    LambdaChangeNonEwald,
    LambdaChangeEwald,
    LambdaChangeTail,
    LambdaShuffleNonEwald,
    LambdaShuffleEwald,
    LambdaShuffleTail,
    Energy,
    Fugacity,
    Integration,
    MBX,
    InsertionPolarization,
    DeletionPolarization,
    // Ordinary trials and fractional lambda hops are disjoint move types.
    // They can share a timer column.
    Polarization,
    LambdaPolarization = Polarization,
    Count
  };

  /// The number of move types before 'FractionalReinsertionCBMC' was added: the length of the per-move arrays in
  /// the binary-restart files written up to then.
  static constexpr std::size_t countBeforeFractionalReinsertion = 60;

  static std::array<std::string, std::to_underlying(Move::Types::Count)> moveNames;

  ///< Display names for each Timing label (index by std::to_underlying(Timing)).
  static std::array<std::string, std::to_underlying(Move::Timing::Count)> timingNames;

  ///< Ordered list of sub-timings (excluding Total) that each move reports; drives output.
  static std::array<std::vector<Move::Timing>, std::to_underlying(Move::Types::Count)> timingKeys;
};


export inline std::unordered_set<Move::Types> componentMoves = {Move::Types::Translation,        Move::Types::RandomTranslation,
                                                                Move::Types::Rotation,           Move::Types::RandomRotation,
                                                                Move::Types::TranslationSmartMC,
                                                                Move::Types::RotationSmartMC,
                                                                Move::Types::TranslationRotationSmartMC,
                                                                Move::Types::ReinsertionCBMC,    Move::Types::PartialReinsertionCBMC,
                                                                Move::Types::ReinsertionMultiTrialCBMC,
                                                                Move::Types::FractionalReinsertionCBMC,
                                                                Move::Types::FractionalIdentityExchange,
                                                                Move::Types::SwapMultiTrialCBMC,
                                                                Move::Types::Pivot,
                                                                Move::Types::PivotCBMC,
                                                                Move::Types::Crankshaft,
                                                                Move::Types::Reptation,
                                                                Move::Types::ConcertedRotation,
                                                                Move::Types::BeadDisplacement,
                                                                Move::Types::BeadFlip,
                                                                Move::Types::DoubleBridging,
                                                                Move::Types::IntramolecularDoubleRebridging,
                                                                Move::Types::IdentityChangeCBMC,
                                                                Move::Types::IdentitySwitchCBMC, Move::Types::Swap,
                                                                Move::Types::SwapCBMC,           Move::Types::PairSwapCBMC,
                                                                Move::Types::PairSwap,
                                                                Move::Types::GroupSwap,          Move::Types::GroupSwapCBMC,
                                                                Move::Types::GroupSwapCFCMC,     Move::Types::GroupSwapCBCFCMC,
                                                                Move::Types::PairSwapCFCMC,      Move::Types::PairSwapCBCFCMC,
                                                                Move::Types::SwapCFCMC,          Move::Types::SwapCBCFCMC,
                                                                Move::Types::TetheredProtonHop,
                                                                Move::Types::Widom,
                                                                Move::Types::WidomCFCMC,         Move::Types::WidomCBCFCMC};

export inline std::unordered_set<Move::Types> systemMoves = {Move::Types::VolumeChange, Move::Types::AnisotropicVolumeChange,
                                                           Move::Types::HybridMC, Move::Types::TranslationSmartMCAll,
                                                           Move::Types::RotationSmartMCAll, Move::Types::CrossLinkSwap,
                                                           Move::Types::CrossLinkFormationScission,
                                                           Move::Types::CrossLinkExchange};

export inline std::unordered_set<Move::Types> crossSystemMoves = {Move::Types::GibbsVolume, Move::Types::GibbsSwapCBMC,
                                                                  Move::Types::GibbsSwapCFCMC,
                                                                  Move::Types::GibbsSwapCBCFCMC,
                                                                  Move::Types::GibbsConventionalCFCMC,
                                                                  Move::Types::GibbsConventionalCBCFCMC,
                                                                  Move::Types::GibbsIdentityChangeCBMC,
                                                                  Move::Types::GibbsSwapMultiTrialCBMC,
                                                                  Move::Types::ParallelTempering};

export inline std::unordered_set<Move::Types> groupMoves = {Move::Types::ReactionCBMC, Move::Types::ReactionConventionalCFCMC,
                                                            Move::Types::ReactionConventionalCBCFCMC,
                                                            Move::Types::ReactionCFCMC,
                                                            Move::Types::ReactionCBCFCMC};

/// Whether a move is one of the whole system, whose probability is that of the system and not of a component: the
/// Gibbs transfers go between two systems but are moves of a component.
export inline bool isMoveOfTheSystem(Move::Types move)
{
  return systemMoves.contains(move) || groupMoves.contains(move) || move == Move::Types::GibbsVolume ||
         move == Move::Types::ParallelTempering;
}
