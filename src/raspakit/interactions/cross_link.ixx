module;

export module interactions_cross_link;

import std;

import double3;
import double3x3;
import atom;
import atom_dynamics;
import running_energy;
import simulationbox;
import forcefield;
import component;
import cross_links;

/**
 * Energies, gradients and strain derivatives of the cross-links of a system (see CrossLinkTable).
 *
 * A cross-link is an inter-molecular bonded interaction between two reactive sites. Its energy is the
 * bond potential (plus the constant formation energy and the optional junction bends) minus the
 * non-bonded pair interactions that the inter-molecular sum counted for the linked pair and the 1-3
 * pairs across the link: the inter-molecular kernels are left untouched (they still sum over these
 * pairs, because the atoms belong to different molecules) and the correction here removes exactly
 * what they added and adds what an intramolecular pair would have received (the Ewald exclusion
 * -erf(alpha r)/r, or the shifted-potential completion of the finite-cutoff charge methods). The
 * net effect is that a linked pair is treated exactly like a bonded pair inside one molecule. Two
 * links of one site (valence above one) form the bend (partner, site, partner) of the site
 * ('ReactiveSite::linkBend') and make the two partners a 1-3 pair, whose non-bonded interaction is
 * removed in the same way when the partners are on different molecules (partners on the same molecule
 * keep the treatment of that molecule's own topology). Several links can reach the same pair (links
 * between adjacent sites, or a pair that is both a 1-2 and a 1-3 pair); the pair is excluded once,
 * because the inter-molecular sum counted it once.
 *
 * The corrections are booked in the same RunningEnergy slots as the terms they cancel
 * (moleculeMoleculeVDW, moleculeMoleculeCharge, ewald_exclusion); the bonded part goes to
 * 'crossLink'. All routines return zero immediately when the table holds no link.
 */
export namespace Interactions
{
/**
 * \brief Resolves a CrossLinkSite to an index in the molecule-atom span.
 *
 * Molecules of a component are stored contiguously per component in component order, each with the
 * fixed number of atoms of its component.
 */
struct CrossLinkAtomLayout
{
  std::vector<std::size_t> componentOffset{};
  std::vector<std::size_t> atomsPerMolecule{};

  static CrossLinkAtomLayout make(const std::vector<Component> &components,
                                  const std::vector<std::size_t> &numberOfMoleculesPerComponent);

  std::size_t moleculeStart(std::size_t componentId, std::size_t moleculeIndex) const
  {
    return componentOffset[componentId] + moleculeIndex * atomsPerMolecule[componentId];
  }
  std::size_t index(const CrossLinkSite &site) const
  {
    return moleculeStart(site.componentId, site.moleculeIndex) + site.atomIndex;
  }
};

/// The pairs of atoms (indices in the molecule-atom span) whose non-bonded interaction the cross-link terms take
/// out of the inter-molecular sum again: the linked pair and the 1-3 pairs across every link, and the two
/// partners of a site with two links when they are on different molecules. Each pair once. They stand at bond
/// distances, far above the overlap criterion, and a sum that tests for an overlap has to pass them by.
std::vector<std::array<std::uint32_t, 2>> crossLinkExcludedPairs(
    const std::vector<Component> &components, const std::vector<std::size_t> &numberOfMoleculesPerComponent,
    const CrossLinkTable &table);

/// Adds to 'potential' (per molecule atom) the electrostatic potential of the pairs 'crossLinkExcludedPairs' gives:
/// the pair potential the inter-molecular potential sum counted for them taken off, their exclusion term added (as
/// the energy, 'computeCrossLinkEnergy', does). The potential at a site carries the scaling of its partner.
void computeCrossLinkElectrostaticPotential(const ForceField &forceField, const SimulationBox &simulationBox,
                                            const std::vector<Component> &components,
                                            const std::vector<std::size_t> &numberOfMoleculesPerComponent,
                                            std::span<const Atom> moleculeAtoms, const CrossLinkTable &table,
                                            std::span<double> potential);

/// Total cross-link energy of the current configuration.
RunningEnergy computeCrossLinkEnergy(const ForceField &forceField, const SimulationBox &simulationBox,
                                     const std::vector<Component> &components,
                                     const std::vector<std::size_t> &numberOfMoleculesPerComponent,
                                     std::span<const Atom> moleculeAtoms, const CrossLinkTable &table);

/// Energy of exactly the given links (which need not be present in the table; their bondTypeId refers
/// to the table's bond types) in the current configuration, as if they were the only links: the terms
/// of every link and the terms two of the links form at a shared site.
RunningEnergy computeCrossLinkEnergyOfLinks(const ForceField &forceField, const SimulationBox &simulationBox,
                                            const std::vector<Component> &components,
                                            const std::vector<std::size_t> &numberOfMoleculesPerComponent,
                                            std::span<const Atom> moleculeAtoms, const CrossLinkTable &table,
                                            std::span<const CrossLink> links);

/// Change of the total cross-link energy when the links 'removed' are replaced by the links 'added'. A
/// pair stays excluded while another link reaches it, and a link forms terms with the other links of its
/// sites, so this is not the difference of the energies of the separate links. The other links of the
/// table are taken as they are, whether or not 'removed' are still in it. Used by the topology moves.
RunningEnergy computeCrossLinkTopologyChangeEnergy(const ForceField &forceField, const SimulationBox &simulationBox,
                                                   const std::vector<Component> &components,
                                                   const std::vector<std::size_t> &numberOfMoleculesPerComponent,
                                                   std::span<const Atom> moleculeAtoms, const CrossLinkTable &table,
                                                   std::span<const CrossLink> removed,
                                                   std::span<const CrossLink> added);

/// Change of the cross-link energy when the atoms of molecule 'moleculeIndex' of 'componentId' move
/// from 'oldAtoms' to 'newAtoms' (both spans in the molecule's local atom order); all other atoms are
/// taken from 'moleculeAtoms'.
RunningEnergy computeCrossLinkEnergyDifference(const ForceField &forceField, const SimulationBox &simulationBox,
                                               const std::vector<Component> &components,
                                               const std::vector<std::size_t> &numberOfMoleculesPerComponent,
                                               std::span<const Atom> moleculeAtoms, const CrossLinkTable &table,
                                               std::size_t componentId, std::size_t moleculeIndex,
                                               std::span<const Atom> newAtoms, std::span<const Atom> oldAtoms);

/// Whether an atom of 'trialAtoms' (the whole molecule 'moleculeIndex' of 'componentId', local atom order) stands
/// above the overlap criterion with an atom of another molecule. The pairs the links exclude
/// ('crossLinkExcludedPairs') are passed by, and only those: a linked molecule meets every other atom at the same
/// hard wall as an unlinked one, which is the wall the total energy and a regrowth test.
bool crossLinkedMoleculeOverlaps(const ForceField &forceField, const SimulationBox &simulationBox,
                                 const std::vector<Component> &components,
                                 const std::vector<std::size_t> &numberOfMoleculesPerComponent,
                                 std::span<const Atom> moleculeAtoms, const CrossLinkTable &table,
                                 std::size_t componentId, std::size_t moleculeIndex,
                                 std::span<const Atom> trialAtoms);

/// Whether replacing the links 'removed' by the links 'added' leaves a pair above the overlap criterion that no
/// link excludes any more: the state a coordinate move could leave but never enter. The other links of the table
/// are taken as they are, whether or not 'removed' are still in it.
bool crossLinkTopologyChangeOverlaps(const ForceField &forceField, const SimulationBox &simulationBox,
                                     const std::vector<Component> &components,
                                     const std::vector<std::size_t> &numberOfMoleculesPerComponent,
                                     std::span<const Atom> moleculeAtoms, const CrossLinkTable &table,
                                     std::span<const CrossLink> removed, std::span<const CrossLink> added);

/// The tethers of molecule 'moleculeIndex' of 'componentId': one per link of the molecule, with the
/// partner side frozen at its current positions (see CrossLinkTether). Empty for an unlinked molecule.
std::vector<CrossLinkTether> makeCrossLinkTethers(const std::vector<Component> &components,
                                                  const std::vector<std::size_t> &numberOfMoleculesPerComponent,
                                                  std::span<const Atom> moleculeAtoms, const CrossLinkTable &table,
                                                  std::size_t componentId, std::size_t moleculeIndex);

/// The energy of the tethers 'selected' (indices into 'tethers') for the trial conformation
/// 'moleculeAtoms' of the regrown molecule (local atom order). The same terms as the table-based
/// energy of the link (bond, formation energy, junction bends, and the non-bonded exclusions across
/// the link), so the energies of a regrowth are consistent with the system's accounting.
/// 'takenEarlier' lists the exclusions, as (tether, atom of the regrown molecule), that an earlier growth step
/// already subtracted ('computeCrossLinkTetherExclusionEnergy'); they are left out here.
RunningEnergy computeCrossLinkTetherEnergy(const ForceField &forceField, const SimulationBox &simulationBox,
                                           const Component &component, std::span<const Atom> moleculeAtoms,
                                           std::span<const CrossLinkTether> tethers,
                                           std::span<const std::size_t> selected,
                                           std::span<const std::pair<std::size_t, std::size_t>> takenEarlier = {});

/// The non-bonded exclusions alone of the pairs 'selected', as (tether, atom of the regrown molecule): every
/// pair of that atom the tether excludes. Evaluated at the growth step that places the atom, so the excluded
/// pair is taken out of the external energy of the step that put it in.
RunningEnergy computeCrossLinkTetherExclusionEnergy(const ForceField &forceField, const SimulationBox &simulationBox,
                                                    std::span<const Atom> moleculeAtoms,
                                                    std::span<const CrossLinkTether> tethers,
                                                    std::span<const std::pair<std::size_t, std::size_t>> selected);

/// Total cross-link energy with the gradients added to 'moleculeDynamics' (indexed like 'moleculeAtoms').
RunningEnergy computeCrossLinkGradient(const ForceField &forceField, const SimulationBox &simulationBox,
                                       const std::vector<Component> &components,
                                       const std::vector<std::size_t> &numberOfMoleculesPerComponent,
                                       std::span<const Atom> moleculeAtoms, std::span<AtomDynamics> moleculeDynamics,
                                       const CrossLinkTable &table);

/// Total cross-link energy, gradients and the strain-derivative tensor (same convention as the
/// inter-molecular strain routines: sum of gradient (x) separation).
std::pair<RunningEnergy, double3x3> computeCrossLinkEnergyStrainDerivative(
    const ForceField &forceField, const SimulationBox &simulationBox, const std::vector<Component> &components,
    const std::vector<std::size_t> &numberOfMoleculesPerComponent, std::span<const Atom> moleculeAtoms,
    std::span<AtomDynamics> moleculeDynamics, const CrossLinkTable &table);
}  // namespace Interactions
