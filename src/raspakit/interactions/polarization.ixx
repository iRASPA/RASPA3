module;

export module interactions_polarization;

import std;

import double3;
import double3x3;
import atom;
import running_energy;
import energy_status;
import simulationbox;
import forcefield;
import framework;
import component;
import system;
import ewald_structure_factor;

export namespace Interactions
{
/**
 * \brief Polarization energy change -1/2 sum_i alpha_i (|E_new,i|^2 - |E_old,i|^2) of the atoms
 *        \p moleculeAtomPositions; the new field comes first. An empty \p electricField (an insertion) has no old
 *        term.
 */
RunningEnergy computePolarizationEnergyDifference(const ForceField &forceField, std::span<double3> electricFieldNew,
                                                  std::span<double3> electricField,
                                                  std::span<Atom> moleculeAtomPositions);

/**
 * \brief The same with separate new and old atoms (a regrowth, an insertion with empty old atoms or a deletion with
 *        empty new atoms); \p electricFieldNew belongs to \p moleculeAtomPositionsNew and \p electricField to
 *        \p moleculeAtomPositionsOld.
 */
RunningEnergy computePolarizationEnergyDifference(const ForceField &forceField, std::span<double3> electricFieldNew,
                                                  std::span<double3> electricField,
                                                  std::span<Atom> moleculeAtomPositionsNew,
                                                  std::span<Atom> moleculeAtomPositionsOld);

/**
 * \brief Polarization energy change of the "neighbor" atoms whose field changed because another molecule moved.
 *
 * Given the stored (pre-move) electric field \p electricField and the field change \p electricFieldDelta of every
 * atom in the system, returns the change in polarization energy summed over all atoms:
 * \f$-\tfrac12\sum_i \alpha_i\,(|\mathbf{E}_i+\Delta\mathbf{E}_i|^2 - |\mathbf{E}_i|^2)\f$. Atoms whose field is
 * unchanged (\f$\Delta\mathbf{E}_i = 0\f$) contribute nothing, so the moved molecule's own atoms may be included
 * harmlessly. This makes molecule-molecule polarization an O(N) incremental update rather than an O(N^2) rebuild.
 */
RunningEnergy computePolarizationEnergyNeighborDifference(const ForceField &forceField,
                                                          std::span<const double3> electricField,
                                                          std::span<const double3> electricFieldDelta,
                                                          std::span<const Atom> moleculeAtoms,
                                                          std::span<double3> updated = {});

/// Commit a complete staged guest field before changing the molecule layout.
void acceptGuestField(System& system);

/**
 * \brief Polarization contribution to dU/dlambda of a dUdlambda group (thermodynamic integration).
 *
 * The polarization energy is \f$U = -\tfrac12 \sum_i s_i \alpha_i |\mathbf{E}_i|^2\f$ with \f$s_i\f$ the
 * atom's Coulomb scaling. The lambda of group \p groupId enters twice: through the coupling \f$s_i\f$ of the
 * group's own atoms, and through the field the group's atoms produce at atoms of other molecules (which is
 * proportional to the source's scaling). Returns
 * \f$-\tfrac12 \sum_{i \in g} \alpha_i |\mathbf{E}_i|^2 - \sum_j s_j \alpha_j (\mathbf{E}_j \cdot \mathbf{f}_j)\f$
 * where \f$\mathbf{f}_j\f$ is the unscaled field of the group's atoms at \p j, including reciprocal
 * images and intramolecular exclusions when useEwaldGuestPolarization is enabled. The caller multiplies by
 * \f$d s_\mathrm{coul}/d\lambda\f$. Evaluated on demand from the stored field; it is not maintained
 * incrementally in RunningEnergy like the VDW/charge/Ewald parts.
 */
double computePolarizationDUdlambda(const System& system, std::size_t groupId);

/// A short trial field survives layout changes during acceptance. Larger
/// molecules use contiguous dynamic storage with the same lifetime.
class TrialField
{
 public:
  std::span<double3> reset(std::size_t count)
  {
    size = count;
    if (size <= 8) local.emplace();
    else extended.assign(size, double3{});
    return values();
  }

  std::span<double3> values()
  {
    if (!size) return {};
    return size <= 8 ? std::span(*local).first(size) : std::span(extended);
  }

 private:
  std::size_t size{};
  std::optional<std::array<double3, 8>> local;
  std::vector<double3> extended;
};

/// Solve on the staged guest field without changing the live atom layout.
/// Insertions have no slot yet. Deletions still have their old slots.
double mutualTrialDifference(System& system, std::span<const Atom> added, std::span<const Atom> removed,
                             std::span<const double3> inserted = {});

/// Simultaneous replacements in one box. Stage the background and surviving slots in electricFieldNew.
/// Commit before permuting/deleting slots. Newly grown molecules receive their fields in growth order.
class PolarizationTrial
{
 public:
  [[nodiscard]] double evaluate(System& system, std::span<const Atom> added, std::span<const Atom> removed,
                                const EwaldStructureFactor* original = nullptr, std::uint8_t rescaledGroup = 0,
                                bool energyOnly = false, bool directScreen = false);
  std::span<const double3> insertedField() { return inserted.values(); }
  void accept(System& system) const;
  void insert(System& system, std::size_t component, std::size_t slot);

 private:
  TrialField inserted;
  std::size_t next{};
  bool staged{};
};

/// Gather the complete reciprocal field at new guest sites and remove primary intramolecular terms.
void addTrialGuestField(const System& system, std::span<const Atom> atoms, std::span<double3> field);
/// Gather the combined reciprocal field change once, after all members have updated trialEik.
void addReciprocalNeighborDelta(const System& system, std::span<double3> delta);

/// Add real-space and exclusion changes for one molecule at fixed coordinates. Optional indices may repeat.
void accumulateRescaledField(const System& system, std::span<const Atom> newAtoms, std::span<const Atom> oldAtoms,
                             std::span<double3> delta, std::vector<std::size_t>* touched = nullptr);

/// The field difference lives in the box scratch space until commit.
/// Apply it to the old layout before inserting or removing any molecule.
std::span<double3> fractionalNeighborDelta(System& system);

/// Commit the additive field change while the fractional slots still have their old indices.
void acceptFractionalField(System& system, std::span<const double3> neighborDelta);

/// The live slot has its new scaling. The previous atoms have the same coordinates.
struct FractionalRescaling
{
  std::span<Atom> current;
  std::span<Atom> previous;
};

/// A deletion also parks the outgoing fractional slots at zero coupling.
RunningEnergy fractionalRescalePolarization(System& system, std::span<const FractionalRescaling> rescaled,
                                            std::span<double3>& neighborDelta,
                                            std::span<const FractionalRescaling> removed = {});

/// The live fractional slot already has its integer scaling. The trial is a separate new molecule.
struct FractionalInsertion
{
  std::span<Atom> integer;
  std::span<Atom> previous;
  std::span<Atom> trial;
  TrialField& field;
};

RunningEnergy fractionalInsertionPolarization(System& system, std::span<const FractionalInsertion> insertions,
                                               std::span<double3>& neighborDelta);
}  // namespace Interactions
