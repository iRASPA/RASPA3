module;

module mc_moves_partial_reinsertion;

import std;

import mc_moves_acceptance;
import mbx_proposal_performance;

import component;
import atom;
import molecule;
import double3;
import double3x3;
import simd_quatd;
import simulationbox;
import cbmc;
import cross_links;
import randomnumbers;
import system;
import energy_status;
import energy_status_inter;
import running_energy;
import property_lambda_probability_histogram;
import property_widom;
import averages;
import forcefield;
import interactions_framework_molecule;
import interactions_intermolecular;
import interactions_neighbourhood;
import mc_cell_list;
import interactions_ewald;
import interactions_external_field;
import interactions_polarization;
import mc_moves_move_types;
import mc_moves_cputime;

namespace
{
// Partial CBMC of one hydrogen. Both trial sets are conditioned only on the two
// fixed sites. Distances are in angstroms. These widths tune the proposal, not
// the MB-pol potential. There are no rigid-bond constraints on either end.
struct WaterHydrogenProposal
{
  static constexpr double bond = 0.958;
  static constexpr double widthR = 0.035;
  static constexpr double widthCos = 0.085;
  const double cosAngle = std::cos(104.52 * std::numbers::pi / 180.0);
  double3 origin, axis, u, v;

  WaterHydrogenProposal(double3 oxygen, double3 fixedH) : origin(oxygen), axis((fixedH - oxygen).normalized())
  {
    const auto helper = std::abs(axis.x) < 0.8 ? double3(1, 0, 0) : double3(0, 1, 0);
    u = double3::cross(axis, helper).normalized();
    v = double3::cross(axis, u);
  }

  double3 draw(RandomNumber& random) const
  {
    double r, c;
    do r = random.Gaussian(bond, widthR);
    while (r <= 0.0);
    do c = random.Gaussian(cosAngle, widthCos);
    while (c < -1.0 || c > 1.0);
    const double phi = 2.0 * std::numbers::pi * random.uniform();
    const auto radial = u * std::cos(phi) + v * std::sin(phi);
    return origin + (axis * c + radial * std::sqrt(1.0 - c * c)) * r;
  }

  // d^3r = r^2 dr d(cos theta) d(phi). The fixed truncation constants
  // and uniform azimuth cancel between the two ends of the move.
  double logDensity(double3 position) const
  {
    const double3 delta = position - origin;
    const double r = delta.length();
    const double x = (r - bond) / widthR;
    const double y = (double3::dot(delta, axis) / r - cosAngle) / widthCos;
    return -0.5 * (x * x + y * y) - 2.0 * std::log(r);
  }
};

struct HydrogenTrial
{
  double3 position;
  double logWeight;
  double deltaLocal;
};

// Streaming Rosenbluth sum and, on the forward pass, one weighted draw.
// The old position on the reverse pass has weight one in this common
// energy reference. Excluded overlaps carry zero weight without redraw.
struct HydrogenTrials
{
  std::optional<HydrogenTrial> selected;
  double logSum{};

  void add(const HydrogenTrial& trial, RandomNumber* draw)
  {
    if (!selected)
    {
      selected = trial;
      logSum = trial.logWeight;
      return;
    }
    const double high = std::max(logSum, trial.logWeight);
    logSum = high + std::log1p(MC_Moves::boundedExp(std::min(logSum, trial.logWeight) - high));
    if (draw && draw->uniform() < MC_Moves::boundedExp(trial.logWeight - logSum)) selected = trial;
  }
};

std::optional<RunningEnergy> regrowWaterHydrogen(RandomNumber& random, System& system, std::size_t selectedComponent,
                                                 std::size_t selectedMolecule)
{
  constexpr auto move = Move::Types::PartialReinsertionCBMC;
  auto& component = system.components[selectedComponent];
  auto& stats = component.mc_moves_statistics;
  stats.addTrial(move);
  if (!system.numberOfMoleculesPerComponent[selectedComponent]) return std::nullopt;
  const bool direct = system.mbxSingleTest(move, selectedComponent);
  MBXStageOneScope stageOne(&system, move, [&] { return !direct; });
  const auto& sets = component.partialReinsertionFixedAtoms;
  const auto index = random.uniform_integer(0, sets.empty() ? 1 : sets.size() - 1);
  const auto fixed = sets.empty() ? index + 1 : std::max(sets[index][0], sets[index][1]);
  const std::size_t moved = 3 - fixed;
  if (!sets.empty()) stats.addSubTrial(move, index, sets.size());
  auto current = system.spanOfMolecule(selectedComponent, selectedMolecule);
  if (!((current[fixed].position - current[0].position).length() > 0.0) ||
      !((current[moved].position - current[0].position).length() > 0.0))
    throw std::runtime_error("Cannot regrow water with a zero O-H bond");
  const WaterHydrogenProposal proposal(current[0].position, current[fixed].position);
  std::array<Atom, 3> trial{current[0], current[1], current[2]};
  const std::size_t count = component.numberOfTrialMolecules;
  HydrogenTrials forward, reverse;
  const bool constructed = MC_Moves::timed(
      system, component, move, Move::Timing::NonEwald,
      [&]
      {
        const auto& intra = component.intraMolecularPotentials;
        const auto oldInternal = intra.computeInternalEnergies(system.forceField, system.simulationBox, current);
        // One background for both sets. Preserve the original random draw order and
        // allow the unbounded radial proposal to fall back outside the gathered sphere.
        const auto oldH = std::span<const Atom>(&current[moved], 1);
        const auto& ff = system.forceField;
        const auto& box = system.simulationBox;
        const auto& cells = system.cellList();
        const auto atoms = system.spanOfMoleculeAtoms();
        thread_local Interactions::Neighbourhood neighbors;
        std::optional<RunningEnergy> oldEnergy;
        if (system.mbxMCAcceleration.waterCBMCSharedNeighbors && count > 1 && !ff.omitInterInteractions)
        {
          const bool usable = cells.enabled && cells.valid && cells.numberOfAtoms == atoms.size();
          const double radius = std::max(1.25, (current[moved].position - proposal.origin).length());
          neighbors.gather(box, usable ? &cells : nullptr, atoms, proposal.origin, radius,
                           std::max(ff.cutOffMoleculeVDW, ff.useCharge ? ff.cutOffCoulomb : 0.0));
          oldEnergy = Interactions::computeNeighbourhoodEnergy(ff, box, neighbors, oldH, ff.cutOffMoleculeVDW,
                                                               ff.cutOffCoulomb, -1.0, false);
        }
        const auto hydrogenEnergy = [&](std::span<const Atom> next) -> std::optional<RunningEnergy>
        {
          if (!oldEnergy || !neighbors.covers(next, ff.cutOffMoleculeVDW, ff.cutOffCoulomb, ff.useCharge))
            return Interactions::computeInterMolecularEnergyDifference(ff, box, cells, atoms, next, oldH, true);
          const auto energy = Interactions::computeNeighbourhoodEnergy(ff, box, neighbors, next, ff.cutOffMoleculeVDW,
                                                                       ff.cutOffCoulomb, 1.0, true);
          if (!energy) return std::nullopt;
          return *energy + *oldEnergy;
        };
        const auto candidate = [&](HydrogenTrials& trials, RandomNumber* draw)
        {
          trial[moved].position = proposal.draw(random);
          if (system.insideBlockedPockets(component, trial) || !intra.preservesChiralCenters(trial)) return;
          const auto pair = hydrogenEnergy(std::span<const Atom>(&trial[moved], 1));
          if (!pair) return;
          const auto internal = intra.computeInternalEnergies(system.forceField, system.simulationBox, trial);
          const double local = (*pair + (internal - oldInternal)).potentialEnergy();
          trials.add({trial[moved].position, -system.beta * local, local}, draw);
        };
        for (std::size_t i = 0; i < count; ++i) candidate(forward, &random);
        if (!forward.selected) return false;
        reverse.add({current[moved].position, 0.0, 0.0}, nullptr);
        for (std::size_t i = 1; i < count; ++i) candidate(reverse, nullptr);
        return true;
      });
  if (!constructed) return std::nullopt;
  stats.addConstructed(move);
  if (!sets.empty()) stats.addSubConstructed(move, index);

  const auto& chosen = *forward.selected;
  trial[moved].position = chosen.position;
  const std::array<std::size_t, 1> changed{moved};
  // Only the selected trial may populate trialEik. Fixed connectivity, N,
  // and volume imply no change of the tail correction or pressure term.
  const auto fourier =
      MC_Moves::timed(system, component, move, Move::Timing::Ewald,
                      [&]
                      {
                        return Interactions::energyDifferenceEwaldFourierMovedAtoms(
                            system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik,
                            system.forceField, system.simulationBox, system.components, trial, current, changed);
                      });
  // Keep the actual proposal density and Rosenbluth weights unchanged.
  // The selected monomer's deformation enters both DA ratios with opposite signs.
  const double correction =
      fourier.potentialEnergy() +
      (system.mbxMCAcceleration.waterOneBodyDA && !direct ? system.waterDeformationDifference(trial, current) : 0.0);
  const double deltaClassical = chosen.deltaLocal + correction;
  // log(q_rev/q_fwd) includes the trial density and the probability of
  // selecting the old state in the reverse set. For K=1 only log(qx/qy) remains.
  const double densityRatio = proposal.logDensity(current[moved].position) - proposal.logDensity(chosen.position);
  const double logProposal = densityRatio + (forward.logSum - chosen.logWeight) - reverse.logSum;
  RunningEnergy difference{};
  std::array<double, 7> terms{};
  auto* logTerms = system.writeEnergyLog ? &terms : nullptr;
  const RunningEnergy noHost{};
  if (direct)
    difference = MC_Moves::timed(
        system, component, move, Move::Timing::MBX,
        [&] { return system.mbxTrialDifference(selectedComponent, selectedMolecule, trial, noHost, logTerms); });
  const double logRatio = direct ? logProposal - system.beta * difference.potentialEnergy()
                                 : densityRatio + forward.logSum - reverse.logSum - system.beta * correction;
  double probability = MC_Moves::boundedExp(std::min(0.0, logRatio));
  if (!stageOne.decision(random.uniform() < probability)) return std::nullopt;
  if (!direct && !stageOne.secondDecision(system.acceptMBX(random, move, selectedComponent, selectedMolecule, trial,
                                                           noHost, deltaClassical, difference, logTerms, &probability)))
    return std::nullopt;

  stats.addAccepted(move);
  if (!sets.empty()) stats.addSubAccepted(move, index);
  Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
  std::copy(trial.begin(), trial.end(), current.begin());
  system.cellListAtomsMoved(current);
  auto& molecule = system.moleculeData[system.moleculeIndexOfComponent(selectedComponent, selectedMolecule)];
  molecule.centerOfMassPosition = component.computeCenterOfMass(current);
  if (system.writeEnergyLog)
    system.writeAcceptedEnergyLog("partial reinsertion CBMC", selectedComponent, system.runningEnergies + difference,
                                  terms, difference.potentialEnergy(), probability);
  return difference;
}
}  // namespace

std::optional<RunningEnergy> MC_Moves::partialReinsertionMove(RandomNumber &random, System &system,
                                                              std::size_t selectedComponent,
                                                              std::size_t selectedMolecule)
{
  Move::Types move = Move::Types::PartialReinsertionCBMC;
  Component &component = system.components[selectedComponent];

  if (system.usesMBX() && system.mbxFlexibleWater)
    return regrowWaterHydrogen(random, system, selectedComponent, selectedMolecule);

  if (component.partialReinsertionFixedAtoms.empty())
  {
    return std::nullopt;
  }

  // Increment move counts for reinsertion CBMC statistics.
  component.mc_moves_statistics.addTrial(move);

  // If no molecules of selected component are present, exit the move.
  if (system.numberOfMoleculesPerComponent[selectedComponent] == 0)
  {
    return std::nullopt;
  }

  // only now: with no molecule of the component the span and the molecule index read past the molecule data
  std::span<Atom> molecule_atoms = system.spanOfMolecule(selectedComponent, selectedMolecule);
  Molecule& molecule = system.moleculeData[system.moleculeIndexOfComponent(selectedComponent, selectedMolecule)];

  std::size_t selected_configuration = random.uniform_integer(0, component.partialReinsertionFixedAtoms.size() - 1);
  component.mc_moves_statistics.addSubTrial(move, selected_configuration,
                                            component.partialReinsertionFixedAtoms.size());

  std::vector<std::size_t> beads_already_placed = component.partialReinsertionFixedAtoms[selected_configuration];

  // A cross-linked molecule keeps its linked sites in place as well (added to the fixed atoms), and the
  // links' terms enter the Rosenbluth weights through the tethers of the grow context. Nothing to
  // regrow when every atom is fixed or a linked site.
  std::vector<CrossLinkTether> tethers{};
  if (system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule))
  {
    std::optional<std::vector<std::size_t>> placedSet =
        system.crossLinkRegrowthPlacedSet(selectedComponent, selectedMolecule, beads_already_placed);
    if (!placedSet.has_value()) return std::nullopt;
    beads_already_placed = std::move(placedSet.value());
    tethers = system.crossLinkTethers(selectedComponent, selectedMolecule);
  }

  const CBMC::GrowContext context = system.makeGrowContext().withCrossLinkTethers(tethers);

  // Attempt to grow the molecule using CBMC reinsertion.
  std::optional<CBMC::GrowResult> growData =
      timed(system, component, move, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::regrowMolecule(
                  random, context, component, molecule, molecule_atoms,
                  {.firstBead = CBMC::FirstBeadScheme::AlreadyPlaced, .beadsAlreadyPlaced = beads_already_placed});
            });

  // If growth was unsuccessful, exit the move.
  if (!growData) return std::nullopt;

  // Get the new molecule configuration.
  std::span<const Atom> newMolecule = std::span(growData->atoms.begin(), growData->atoms.end());

  std::vector<Atom> old_molecule = std::vector(molecule_atoms.begin(), molecule_atoms.end());
  std::vector<double3> old_electric_field = std::vector<double3>(old_molecule.size());
  std::vector<double3> new_electric_field = std::vector<double3>(old_molecule.size());

  // Increment the constructed moves count.
  component.mc_moves_statistics.addConstructed(move);
  component.mc_moves_statistics.addSubConstructed(move, selected_configuration);

  // Retrace the old molecule configuration using CBMC retracing.
  CBMC::RetraceResult retraceData =
      timed(system, component, move, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::retraceMolecule(
                  random, context, component, molecule_atoms,
                  {.firstBead = CBMC::FirstBeadScheme::AlreadyPlaced, .beadsAlreadyPlaced = beads_already_placed});
            });

  // Compute the energy difference in the Fourier space due to Ewald summation. Only the regrown beads
  // changed position: the beads kept in place contribute identically to the new and the old structure
  // factor, so the difference is evaluated for the moved beads alone (plus the exclusion corrections of
  // the moved/kept pairs), instead of for the whole molecule.
  const std::vector<std::size_t> movedIndices = Interactions::movedAtomIndices(newMolecule, molecule_atoms);
  RunningEnergy energyFourierDifference =
      timed(system, component, move, Move::Timing::Ewald,
            [&]
            {
              return Interactions::energyDifferenceEwaldFourierMovedAtoms(
                  system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik,
                  system.forceField, system.simulationBox, system.components, newMolecule, molecule_atoms, movedIndices);
            });

  std::vector<double3> electricFieldNeighborDelta;
  RunningEnergy polarizationDifference;
  if (system.forceField.computePolarization)
  {
    Interactions::computeFrameworkMoleculeElectricFieldDifference(system.forceField, system.simulationBox,
                                                                  system.spanOfFrameworkAtoms(), new_electric_field,
                                                                  old_electric_field, growData->atoms, old_molecule);

    Interactions::computeEwaldFourierElectricFieldDifference(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.trialEik, system.forceField, system.simulationBox, new_electric_field, old_electric_field,
        growData->atoms, old_molecule);

    // Molecule-molecule polarization (inter-molecular energy already handled via CBMC; discard returned energy).
    if (!system.forceField.omitInterPolarization)
    {
      electricFieldNeighborDelta.assign(system.spanOfMoleculeAtoms().size(), double3(0.0, 0.0, 0.0));
      [[maybe_unused]] std::optional<RunningEnergy> interPolarizationEnergy =
          Interactions::computeInterMolecularPolarizationElectricFieldDifference(
              system.forceField, system.simulationBox, electricFieldNeighborDelta, new_electric_field,
              old_electric_field, system.spanOfMoleculeAtoms(), growData->atoms, old_molecule);
    }

    // Compute polarization energy difference
    polarizationDifference = Interactions::computePolarizationEnergyDifference(
        system.forceField, new_electric_field, old_electric_field, growData->atoms, old_molecule);

    if (!system.forceField.omitInterPolarization)
    {
      polarizationDifference += Interactions::computePolarizationEnergyNeighborDifference(
          system.forceField, system.spanOfMoleculeElectricField(), electricFieldNeighborDelta,
          system.spanOfMoleculeAtoms());
    }
  }

  // Metropolis acceptance with the weight ratio evaluated in log space: the raw Rosenbluth weights of a
  // long regrown segment underflow to zero, turning the raw quotient into NaN (silent reject) or inf
  // (unconditional accept). The log difference is exact for any segment length.
  double logAcceptance =
      -system.beta * (energyFourierDifference.potentialEnergy() + polarizationDifference.potentialEnergy()) +
      growData->logRosenbluthWeight - retraceData.logRosenbluthWeight;

  // Apply Metropolis acceptance criterion.
  // the exponent held to the range of a double: a regrowth out of a high-energy state overflowed to infinity
  if (random.uniform() < MC_Moves::boundedExp(logAcceptance))
  {
    // Move is accepted; update statistics and state.
    component.mc_moves_statistics.addAccepted(move);
    component.mc_moves_statistics.addSubAccepted(move, selected_configuration);

    Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
    std::copy(newMolecule.begin(), newMolecule.end(), molecule_atoms.begin());
    system.cellListAtomsMoved(molecule_atoms);

    if (system.forceField.computePolarization)
    {
      if (!system.forceField.omitInterPolarization)
      {
        std::span<double3> storedElectricField = system.spanOfMoleculeElectricField();
        for (std::size_t i = 0; i < storedElectricField.size(); ++i)
        {
          storedElectricField[i] += electricFieldNeighborDelta[i];
        }
      }

      std::span<double3> electricFieldMolecule = system.spanElectricFieldOld(selectedComponent, selectedMolecule);
      std::copy(new_electric_field.begin(), new_electric_field.end(), electricFieldMolecule.begin());
    }

    // the grown record carries the new center of mass and orientation; the position of the molecule in the atom
    // array is unchanged and is not part of a grow result
    const std::size_t atomIndex = molecule.atomIndex;
    molecule = growData->molecule;
    molecule.atomIndex = atomIndex;

    return (growData->energies - retraceData.energies) + energyFourierDifference + polarizationDifference;
  };

  // Move is rejected.
  return std::nullopt;
}
