module;

module minimization;

import std;

import finite_value;

import archive;
import graceful_shutdown;
import input_reader;
import atom;
import atom_dynamics;
import system;
import randomnumbers;
import mc_moves;
import property_lambda_probability_histogram;
import component;
import intra_molecular_potentials;
import bond_potential;
import bend_potential;
import int3;
import double3;
import double3x3;
import simulationbox;
import framework;
import forcefield;
import skbandpath;
import skspacegroup;
import sksymmetrycell;
import generalized_hessian;
import minimization_dof_layout;
import minimization_evaluate_derivatives;
import minimization_cell_layout;
import minimization_rigid_body_modes;
import elastic_constants;
import normal_modes;
import phonon_kpath;
import phonon_dynamical_matrix;
import units;
import system_preparation;

namespace
{
void clipCellStep(BakerStep& step, const MinimizationDofLayout& layout, const CellMinimizationLayout& cellLayout,
                  double maximumNorm)
{
  if (cellLayout.empty()) return;
  double3x3 strain{};
  for (std::size_t a = 0; a < cellLayout.size(); ++a)
  {
    strain += step.displacement[*layout.cellDof(a)] * cellLayout.bases[a];
  }
  double normSquared = 0.0;
  for (std::size_t column = 0; column < 3; ++column)
  {
    for (std::size_t row = 0; row < 3; ++row)
    {
      normSquared += strain.mm[column][row] * strain.mm[column][row];
    }
  }
  const double norm = std::sqrt(normSquared);
  if (norm <= maximumNorm || norm == 0.0) return;
  // The whole step is shortened, not the cell part alone: the position part of a rational-function step answers
  // the cell part (it takes back the affine deformation of the stiff bonds), and applied in full against a
  // fraction of the strain it stretched or compressed those bonds by the inverse of that fraction.
  const double scale = maximumNorm / norm;
  for (double& value : step.displacement) value *= scale;
  step.stepNorm =
      std::sqrt(std::inner_product(step.displacement.begin(), step.displacement.end(), step.displacement.begin(), 0.0));
}

// A trial geometry of a line search can make the MBX evaluation fail: overlapping sites, a non-finite term, a
// breakdown of the dipole solver, or a strained cell narrower than twice a cutoff. Such a trial is rejected like
// an uphill one, and the step is shortened. Errors of the input or of the memory are not a property of the trial.
template <class Evaluate>
bool rejectedMBXTrial(Evaluate&& evaluate, std::string& reason)
{
  try
  {
    evaluate();
    return false;
  }
  catch (const std::invalid_argument&)
  {
    throw;
  }
  catch (const std::bad_alloc&)
  {
    throw;
  }
  catch (const std::exception& e)
  {
    reason = e.what();
    return true;
  }
}

// Merge per-run GPU water derivative counters and latest polarization diagnostics from a trial copy back to the live
// system.
struct WaterDerivativeStatsMerge
{
  System& target;
  System& trial;
  WaterDerivativeStatsMerge(System& dst, System& src) : target(dst), trial(src) { trial.mbx.waterDerivativeStats = {}; }
  ~WaterDerivativeStatsMerge()
  {
    for (std::size_t k = 0; k < 4; ++k) target.mbx.waterDerivativeStats[k] += trial.mbx.waterDerivativeStats[k];
    if (trial.mbx.waterDerivativeStats[2] > 0.0 || trial.mbx.waterDerivativeStats[3] > 0.0 ||
        trial.mbx.waterDerivativeStats[4] != 0.0 || trial.mbx.waterDerivativeStats[5] != 0.0)
      std::copy_n(trial.mbx.waterDerivativeStats.begin() + 4, 4, target.mbx.waterDerivativeStats.begin() + 4);
  }
};

// The smallest change of the MBX energy that a line search can resolve. The polynomials of MB-pol and the CO2 models
// cancel large terms, which leaves a scatter well above the rounding of the total energy.
double mbxEnergyResolution(double energy)
{
  return std::max(5.0e-11 * Units::KCalPerMolToEnergy,
                  32.0 * std::numeric_limits<double>::epsilon() * std::abs(energy));
}

#include "mbx/mbx_lbfgs.inc"

bool useNegativeModeEscape(BakerStep& step, std::span<const double> gradient, const MinimizationOptions& options)
{
  if (step.negativeModes == 0 || step.lowestMode.size() != step.displacement.size())
  {
    return false;
  }
  // The step as the rational function gave it: the adaptive maximum holds the step to the rms gradient, which is
  // below this threshold for every well-behaved step near a saddle of a large system, so the held norm said the
  // step had collapsed, a valid step was thrown away and the fixed jump along the mode went back and forth across
  // the saddle.
  const double collapseThreshold = std::min(1.0e-2, 0.1 * options.maximumStepLength);
  if (step.unclampedStepNorm >= collapseThreshold)
  {
    return false;
  }

  const double escapeLength = std::min(5.0e-2, options.maximumStepLength);
  const double projection = std::inner_product(gradient.begin(), gradient.end(), step.lowestMode.begin(), 0.0);
  const double sign = projection > 0.0 ? -1.0 : 1.0;
  for (std::size_t i = 0; i < step.displacement.size(); ++i)
  {
    step.displacement[i] = sign * escapeLength * step.lowestMode[i];
  }
  step.stepNorm = escapeLength;
  step.convergenceReason = "escaping lowest negative Hessian mode";
  return true;
}

double applyMBXDescentStep(System& system, const MinimizationDofLayout& layout, const MinimizationOptions& options,
                           BakerStep& step, std::span<const double> gradient, double energy, bool saddleEscape)
{
  System trial = system;
  const std::size_t n = gradient.size();
  std::vector<double> displacement(n), trialGradient(n);
  GeneralizedHessian unusedHessian;
  DerivativeResults candidate{.gradient = trialGradient, .hessian = unusedHessian};
  const DerivativeCapabilities capabilities{.energy = true, .gradient = true};
  const double gradientNorm = std::sqrt(std::inner_product(gradient.begin(), gradient.end(), gradient.begin(), 0.0));
  // (a saddle point is left on the energy alone, also by a change that the rounding hardly resolves)
  const double resolution = step.negativeModes
                                ? 32.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, std::abs(energy))
                                : mbxEnergyResolution(energy);
  std::string rejection;

  auto search = [&](bool negativeMode) -> double
  {
    const double slope = std::inner_product(gradient.begin(), gradient.end(), step.displacement.begin(), 0.0);
    if (!(slope < 0.0 || (negativeMode && slope == 0.0))) return 0.0;
    for (double alpha = 1.0; alpha >= 1.0e-10; alpha *= 0.5)
    {
      // Always move from the same accepted coordinates, including rigid quaternions and fragment centers.
      trial.atomData = system.atomData;
      trial.moleculeData = system.moleculeData;
      trial.groupData = system.groupData;
      std::ranges::transform(step.displacement, displacement.begin(), [alpha](double d) { return alpha * d; });
      applyGeneralizedDisplacement(trial, layout, displacement);
      bool failed{};
      {
        WaterDerivativeStatsMerge mergeStats(system, trial);
        failed = rejectedMBXTrial([&] { evaluateDerivatives(trial, layout, capabilities, candidate); }, rejection);
      }
      if (failed) continue;
      if (!isFiniteValue(candidate.energy) ||
          !std::ranges::all_of(trialGradient, [](double g) { return isFiniteValue(g); }))
        continue;
      const bool downhill =
          candidate.energy < energy - resolution && candidate.energy <= energy + 1.0e-4 * alpha * slope;
      // Near a minimum a step can change the energy by less than MBX resolves, and the sign of the change is then
      // accidental. The gradient is still resolved: accept the step if it shortens the gradient in proportion to
      // its length, or brings both gradient measures inside the specified tolerances.
      const double trialNorm =
          std::sqrt(std::inner_product(trialGradient.begin(), trialGradient.end(), trialGradient.begin(), 0.0));
      const bool gradientConverged =
          std::ranges::all_of(trialGradient, [&](double g) { return std::abs(g) < options.maxGradientTolerance; }) &&
          trialNorm < std::sqrt(static_cast<double>(n)) * options.rmsGradientTolerance;
      const bool gradientReduced = !step.negativeModes && std::abs(candidate.energy - energy) <= resolution &&
                                   (gradientConverged || trialNorm <= (1.0 - 0.1 * alpha) * gradientNorm);
      if (downhill || gradientReduced)
      {
        applyGeneralizedDisplacement(system, layout, displacement);
        step.stepNorm =
            std::sqrt(std::inner_product(displacement.begin(), displacement.end(), displacement.begin(), 0.0));
        return alpha;
      }
    }
    return 0.0;
  };

  if (double alpha = search(saddleEscape); alpha > 0.0) return alpha;
  if (gradientNorm > 0.0)
  {
    std::ranges::transform(gradient, step.displacement.begin(),
                           [&](double g) { return -options.maximumStepLength * (g / gradientNorm); });
    if (double alpha = search(false); alpha > 0.0) return alpha;
  }
  throw std::runtime_error(
      std::format("MBX minimization could not resolve a downhill step; E={:.17g}, max gradient={:.6g}{}{}", energy,
                  step.maxGradient, rejection.empty() ? "" : "; last rejected trial: ", rejection));
}

// Build a symmetry-aware default phonon band path (HPKOT high-symmetry points and recommended path) for the
// framework of `system`. Symmetry is detected on the final (minimized) simulation cell together with all of
// its framework atoms: findSpaceGroup reduces the supercell to its true primitive cell internally, so the
// returned transformation maps the conventional cell directly onto the minimized simulation cell and the
// high-symmetry points can be expressed in the simulation-cell reciprocal basis without any extra supercell
// bookkeeping. Returns an empty list when no framework is present or the symmetry could not be detected, in
// which case the caller falls back to a simple reciprocal-axis star.
std::vector<PhononPathNode> symmetryDefaultPhononPath(const System& system, double symmetryPrecision)
{
  std::vector<PhononPathNode> nodes;
  if (!system.framework.has_value()) return nodes;

  const SimulationBox& box = system.simulationBox;

  std::vector<std::tuple<double3, std::size_t, double>> atoms;
  std::span<const Atom> frameworkAtoms = system.spanOfFrameworkAtoms();
  atoms.reserve(frameworkAtoms.size());
  // The species is the pair (type, charge) and the precision the configured one, as the reduction to the primitive
  // cell just before takes them: keyed on the type alone (and at a fixed 1e-4), a structure whose partial charges
  // break the symmetry of one pseudo-atom type was given the path of a supergroup, the high-symmetry points of
  // another Brillouin zone than that of the cell the phonons are computed in.
  std::map<std::pair<std::size_t, std::int64_t>, std::size_t> speciesForTypeAndCharge;
  for (const Atom& atom : frameworkAtoms)
  {
    double3 fractional = box.inverseCell * atom.position;
    const auto [entry, inserted] = speciesForTypeAndCharge.try_emplace(
        {static_cast<std::size_t>(atom.type), std::llround(atom.charge * 1.0e6)}, speciesForTypeAndCharge.size());
    atoms.emplace_back(fractional, entry->second, 1.0);
  }
  if (atoms.empty()) return nodes;

  std::optional<SKBandPath> bandPath =
      SKBrillouinZonePath(box.cell, atoms, /*allowPartialOccupancies=*/false, symmetryPrecision);
  if (!bandPath) return nodes;

  auto toNode = [&](const std::string& label) -> std::optional<PhononPathNode>
  {
    std::optional<double3> coordinates = bandPath->coordinatesForLabel(label);
    if (!coordinates) return std::nullopt;
    // Map from the primitive reciprocal basis directly into the (minimized) simulation-cell reciprocal basis.
    double3 fractional = bandPath->reciprocalFractionalInAnalyzedCell(*coordinates);
    std::string display = (label == "GAMMA") ? std::string{"G"} : label;
    return PhononPathNode{.kPoint = fractional, .label = display};
  };

  std::string previousLabel;
  for (const auto& [from, to] : bandPath->segments)
  {
    std::optional<PhononPathNode> endNode = toNode(to);
    if (!endNode)
    {
      nodes.clear();
      return nodes;
    }
    if (nodes.empty())
    {
      std::optional<PhononPathNode> startNode = toNode(from);
      if (!startNode)
      {
        nodes.clear();
        return nodes;
      }
      nodes.push_back(*startNode);
    }
    else if (from != previousLabel)
    {
      // Discontinuity in the recommended path: anchor a new sub-path at `from`.
      std::optional<PhononPathNode> startNode = toNode(from);
      if (!startNode)
      {
        nodes.clear();
        return nodes;
      }
      startNode->startsNewSegment = true;
      nodes.push_back(*startNode);
    }
    nodes.push_back(*endNode);
    previousLabel = to;
  }
  return nodes;
}

// Reduce the minimized simulation cell to its primitive cell (SymmetryKit) and retarget the given System in
// place to that primitive cell. The intramolecular topology is re-derived from the retained framework
// definitions on the reduced atoms, and the configured van der Waals cutoff is kept: periodic-image replicas
// satisfy the minimum-image convention on the (small) primitive cell, while Ewald falls back to a half-box
// real-space cutoff. Returns false and leaves \p system unchanged when there is no flexible framework, no
// retained definition, or the symmetry/primitive reduction fails, in which case the caller keeps the
// simulation cell. This is called only after the elastic constants and normal modes have been computed, so
// consuming (overwriting) the minimized conventional cell is safe.
bool reduceSystemToPrimitiveFramework(System& system, double symmetryPrecision)
{
  if (!system.framework.has_value() || system.framework->rigid) return false;
  const Framework& framework = *system.framework;
  if (framework.frameworkDefinitionName.empty()) return false;
  // The reduction rebuilds the framework only: the molecules of a host-guest system would stay as they are, packed
  // into the primitive cell, and the groups, fixed atoms and group ids of a mixed framework would be lost. Both keep
  // the simulation cell.
  if (!system.moleculeData.empty() || framework.isMixed()) return false;

  const SimulationBox& box = system.simulationBox;
  const std::span<const Atom> frameworkAtoms = system.spanOfFrameworkAtoms();
  if (frameworkAtoms.empty()) return false;

  // The symmetry species is the pair (type, charge): atoms of one pseudo-atom type with distinct partial charges (as
  // from REPEAT, DDEC or EQeq) are symmetry-inequivalent, and keying on the type alone merged them and gave all the
  // charge of the first one.
  struct Species
  {
    std::size_t type;
    double charge;
  };
  std::vector<Species> species;
  std::map<std::pair<std::size_t, std::int64_t>, std::size_t> speciesForTypeAndCharge;
  std::vector<std::tuple<double3, std::size_t, double>> atoms;
  atoms.reserve(frameworkAtoms.size());
  for (const Atom& atom : frameworkAtoms)
  {
    const std::size_t type = static_cast<std::size_t>(atom.type);
    const std::int64_t chargeKey = std::llround(atom.charge * 1.0e6);
    const auto [entry, inserted] = speciesForTypeAndCharge.try_emplace({type, chargeKey}, species.size());
    if (inserted) species.push_back({type, atom.charge});
    atoms.emplace_back(box.inverseCell * atom.position, entry->second, 1.0);
  }

  // Species-aware: with partial occupancies allowed the translations are searched over all positions regardless of
  // species, and an ordered structure whose sites form a finer lattice (A-B-C along a chain, an Si/Al ordering) was
  // reduced to a cell with atoms of different species stacked on one site.
  std::optional<SKSpaceGroup::FoundPrimitiveCellInfo> primitive =
      SKSpaceGroup::SKFindPrimitive(box.cell, atoms, /*allowPartialOccupancies=*/false, symmetryPrecision);
  if (!primitive || primitive->atoms.empty()) return false;

  const double3x3 primitiveCell = primitive->cell.unitCell();
  const SimulationBox primitiveBox(primitiveCell);

  std::vector<Atom> primitiveFractionalAtoms;
  primitiveFractionalAtoms.reserve(primitive->atoms.size());
  for (const auto& [fractional, speciesIndex, occupancy] : primitive->atoms)
  {
    const Species& atomSpecies = species.at(speciesIndex);
    primitiveFractionalAtoms.emplace_back(fractional, atomSpecies.charge, 1.0, 0,
                                          static_cast<std::uint16_t>(atomSpecies.type), 0, 0,
                                          static_cast<std::uint8_t>(true));
  }

  try
  {
    Framework primitiveFramework(system.forceField, framework.name + "-primitive", primitiveBox, 1,
                                 primitiveFractionalAtoms, primitiveFractionalAtoms, int3(1, 1, 1));
    // Re-derive connectivity and all intramolecular potentials (bonds/bends/torsions/vdw/coulomb) on the
    // reduced atoms directly from the parent framework's retained type-based definitions and exclusion/
    // scaling options, i.e. without re-reading the definition file. All fallible work happens here on local
    // objects, so `system` is left untouched if the primitive framework cannot be constructed.
    primitiveFramework.rigid = framework.rigid;
    primitiveFramework.frameworkDefinitionName = framework.frameworkDefinitionName;
    primitiveFramework.bondDefinitions = framework.bondDefinitions;
    primitiveFramework.bendDefinitions = framework.bendDefinitions;
    primitiveFramework.torsionDefinitions = framework.torsionDefinitions;
    primitiveFramework.improperTorsionDefinitions = framework.improperTorsionDefinitions;
    primitiveFramework.excludeIntra12Interactions = framework.excludeIntra12Interactions;
    primitiveFramework.excludeIntra13Interactions = framework.excludeIntra13Interactions;
    primitiveFramework.excludeIntraBondInteractions = framework.excludeIntraBondInteractions;
    primitiveFramework.excludeIntraBendInteractions = framework.excludeIntraBendInteractions;
    primitiveFramework.intra14VanDerWaalsScaling = framework.intra14VanDerWaalsScaling;
    primitiveFramework.intra14ChargeChargeScaling = framework.intra14ChargeChargeScaling;
    primitiveFramework.generateIntraMolecularPotentials(system.forceField);

    // The bonded terms are found per pair of atoms, at the nearest image: an atom bonded to two images of one atom
    // (or to its own image) has one bond there (or none), and the bends and torsions through it go the same way.
    // In the simulation cell those are different atoms; in a primitive cell of a few atoms they are not, and the
    // reduced framework was then a softer material than the one that was minimized. The reduction is only taken
    // when it keeps every bonded term: as many per primitive cell as the simulation cell has.
    {
      const std::size_t numberOfPrimitiveAtoms = primitive->atoms.size();
      if (frameworkAtoms.size() % numberOfPrimitiveAtoms != 0uz) return false;
      const std::size_t numberOfCells = frameworkAtoms.size() / numberOfPrimitiveAtoms;
      const Potentials::IntraMolecularPotentials& reduced = primitiveFramework.intraMolecularPotentials;
      const Potentials::IntraMolecularPotentials& original = framework.intraMolecularPotentials;
      if (reduced.bonds.size() * numberOfCells != original.bonds.size() ||
          reduced.bends.size() * numberOfCells != original.bends.size() ||
          reduced.torsions.size() * numberOfCells != original.torsions.size() ||
          reduced.improperTorsions.size() * numberOfCells != original.improperTorsions.size())
      {
        return false;
      }

      // The same for the topology itself, which also decides the exclusions and the 1-4 pairs where no bonded term
      // is defined: the number of 1-2, 1-3 and 1-4 paths (counted from the neighbours of each atom). A bond to an
      // image of the atom itself, or two bonds to two images of one atom, are one bond or none in the reduced cell.
      const auto pathCounts = [](const Framework& f) -> std::array<std::size_t, 3>
      {
        std::array<std::size_t, 3> counts{};
        if (f.connectivityTable.table.empty()) return counts;
        std::vector<std::size_t> degree(f.atoms.size());
        for (std::size_t atom = 0; atom < f.atoms.size(); ++atom)
        {
          degree[atom] = f.connectivityTable.findAllNeighbors(atom).size();
          counts[0] += degree[atom];
          if (degree[atom] > 1uz) counts[1] += degree[atom] * (degree[atom] - 1uz) / 2uz;
        }
        for (const std::array<std::size_t, 2>& bond : f.connectivityTable.findAllBonds())
        {
          counts[2] += (degree[bond[0]] - 1uz) * (degree[bond[1]] - 1uz);
        }
        counts[0] /= 2uz;
        return counts;
      };
      const std::array<std::size_t, 3> reducedPaths = pathCounts(primitiveFramework);
      const std::array<std::size_t, 3> originalPaths = pathCounts(framework);
      for (std::size_t order = 0; order < 3uz; ++order)
      {
        if (reducedPaths[order] * numberOfCells != originalPaths[order]) return false;
      }
    }

    // The exclusions and the 1-4 scaling are applied at the minimum image of a pair of atoms. In a primitive cell of
    // a few atoms a 1-3 or 1-4 path can be longer than half the cell (the 1-3 paths of alpha-quartz, 2.6 and 3.1 A,
    // in a cell of half-width 2.1 A): it then ends at another image than the nearest one, two paths end at two images
    // of one atom, or a path ends at an image of its own start, and the covalent partner was counted as a full
    // non-bonded pair while a non-bonded image was excluded. The simulation cell is kept.
    if (!primitiveFramework.bondedPathsAreShorterThanHalfTheCell(primitiveBox)) return false;

    // Retarget the minimized system in place to the primitive cell. Keep the (finalized) van der Waals cutoff
    // so the force constants are computed at the same range; periodic-image replicas satisfy the minimum-image
    // convention on the small primitive cell. Only the real-space Coulomb cutoff is clamped to the primitive
    // half-box (Ewald is exact for any box at a half-box real-space cutoff).
    const double3 primitiveWidths = primitiveBox.perpendicularWidths();
    const double halfSmallestWidth =
        std::nextafter(0.5 * std::min({primitiveWidths.x, primitiveWidths.y, primitiveWidths.z}), 0.0);
    // A shorter Coulomb cutoff leaves the Hamiltonian as it is only for Ewald with automatic parameters, which are
    // re-derived for the primitive box below: an explicit alpha would lose accuracy at the shorter cutoff, and the
    // Wolf, DSF and shifted methods are a different potential at another cutoff. Those keep the simulation cell.
    if (system.forceField.useCharge && halfSmallestWidth < system.forceField.cutOffCoulomb &&
        !(system.forceField.chargeMethod == ForceField::ChargeMethod::Ewald && system.forceField.automaticEwald))
    {
      return false;
    }
    // Retargeted on a copy and taken over whole: each of the steps below can throw (the Ewald parameters of a
    // short cutoff, the image list of a narrow cell), and the caller then goes on with the simulation cell. Done
    // in place, it went on with the cutoff of the primitive cell and the alpha of the simulation cell.
    System reduced = system;
    reduced.forceField.cutOffFrameworkVDWAutomatic = false;
    reduced.forceField.cutOffMoleculeVDWAutomatic = false;
    reduced.forceField.cutOffCoulomb = std::min(reduced.forceField.cutOffCoulomb, halfSmallestWidth);
    reduced.forceField.initializeEwaldParameters(primitiveBox);

    reduced.rebuildForFramework(primitiveFramework, primitiveBox);
    reduced.framework->regenerateVanDerWaalsImageList(reduced.forceField, primitiveBox,
                                                      reduced.forceField.cutOffFrameworkVDW);
    system = std::move(reduced);
    return true;
  }
  catch (const std::exception&)
  {
    return false;
  }
}

}  // namespace

Minimization::Minimization(InputReader& inputReader)
    : options(inputReader.minimizationOptions),
      numberOfPreInitializationCycles(inputReader.numberOfPreInitializationCycles),
      numberOfInitializationCycles(inputReader.numberOfInitializationCycles),
      numberOfEquilibrationCycles(inputReader.numberOfEquilibrationCycles),
      printEvery(std::max(1uz, inputReader.printEvery)),
      writeBinaryRestartEvery(inputReader.writeBinaryRestartEvery),
      rescaleWangLandauEvery(std::max(1uz, inputReader.rescaleWangLandauEvery)),
      optimizeMCMovesEvery(std::max(1uz, inputReader.optimizeMCMovesEvery)),
      randomSeed(inputReader.randomSeed),
      random(RandomNumber(inputReader.randomSeed)),
      systems(std::move(inputReader.systems))
{
}

Minimization::Minimization(const MinimizationOptions& options, std::vector<System> systems, bool outputToFiles)
    : options(options), outputToFiles(outputToFiles), systems(std::move(systems))
{
}

void Minimization::setup()
{
  // on a binary restart the deserialized results (of the already-minimized systems) are kept
  if (results.size() != systems.size())
  {
    results.assign(systems.size(), {});
  }
  // on a binary-restart resume append to the existing output files (and skip re-printing the
  // headers) so each log continues where the interrupted run left off
  const bool resumedFromBinaryRestart = simulationStage != SimulationStage::Uninitialized;

  if (outputToFiles)
  {
    std::filesystem::create_directories("output");
    for (std::size_t systemIndex = 0; systemIndex < systems.size(); ++systemIndex)
    {
      streams.emplace_back(std::format("output/minimization.s{}.txt", systemIndex),
                           resumedFromBinaryRestart ? std::ios::app : std::ios::out);
    }
  }

  for (std::size_t systemIndex = 0; systemIndex < systems.size(); ++systemIndex)
  {
    System& system = systems[systemIndex];
    // A FIXED term between flexible atoms has no energy, gradient or Hessian: the dynamics holds it as a constraint
    // (SHAKE/RATTLE), and the minimizer, the normal modes and the elastic constants, which move every flexible atom
    // freely, would pull the bond apart and count it as a mode of zero frequency.
    for (const Component& component : system.components)
    {
      if (!component.distanceConstraints.empty())
      {
        throw std::runtime_error(std::format(
            "Minimization: component '{}' has FIXED bonds, Urey-Bradley distances or bends between flexible atoms, "
            "which the minimization does not hold; use stiff potentials for these terms, or make the atoms one rigid "
            "group\n",
            component.name));
      }
    }
    if (system.framework.has_value() && !system.framework->rigid &&
        (std::ranges::any_of(system.framework->intraMolecularPotentials.bonds,
                             [](const auto& bond) { return bond.type == BondType::Fixed; }) ||
         std::ranges::any_of(system.framework->intraMolecularPotentials.bends, [](const auto& bend)
                             { return bend.type == BendType::Fixed || bend.type == BendType::Rigid; })))
    {
      throw std::runtime_error(
          "Minimization: the flexible framework has FIXED bonds or FIXED/RIGID bends, which the minimization does not "
          "hold; use stiff potentials for these terms, or make the atoms a rigid group\n");
    }
    if (system.usesMBX())
    {
      system.validateMBXMinimization();
      if (numberOfPreInitializationCycles || numberOfInitializationCycles || numberOfEquilibrationCycles)
        throw std::invalid_argument(
            "MBX minimization starts from the input geometry; MC preparation cycles must be zero");
      const bool variableCell =
          !makeCellMinimizationLayout(system.cellMinimizationType, system.monoclinicAngleType).empty();
      if (variableCell && (!system.mbx.minimizationLBFGS || system.mbx.minimizationCluster))
        throw std::invalid_argument("Variable-cell MBX minimization requires periodic MBX and L-BFGS");
      if (options.computeElasticConstants || options.computePhononDispersion || options.computePhononDensityOfStates)
        throw std::invalid_argument("MBX minimization supports Gamma-point vibrational analysis only");
      // Retain the initial integer FFT dimensions throughout the line search and across restarts.
      if (variableCell) system.prepareMBXMinimizationMeshes();
      if (outputToFiles && !resumedFromBinaryRestart)
        std::print(streams[systemIndex],
                   "{}\nMBX {} minimization ({}), objective {}\nMBX three-body energy and gradients: {}\n",
                   system.writeOutputHeader(), system.mbx.minimizationLBFGS ? "L-BFGS" : "Baker",
                   system.mbx.minimizationCluster ? "Cluster" : "Periodic", variableCell ? "U + P V" : "U",
                   system.mbx.minimizationGPUWaterTrimerCalls ? "CUDA MB-pol water trimer" : "native CPU");
      continue;
    }
    // A variable-cell minimization keeps the cut-offs and Ewald parameters of the starting cell while the cell
    // changes (the energy surface stays one surface); on a resume they are those of the checkpoint, and deriving
    // them again from the partly minimized cell changed the Hamiltonian in the middle of the minimization.
    if (!resumedFromBinaryRestart)
    {
      system.forceField.initializeAutomaticCutOff(system.simulationBox);
      system.forceField.initializeEwaldParameters(system.simulationBox);
    }
    else
    {
      // the tabulated erfc(alpha r)/r is not stored in a restart: built for the checkpointed alpha and cutoff
      system.forceField.updateEwaldRealSpaceTable();
    }
    // The Monte Carlo stages before the minimization run the moves of MonteCarlo, which set up their fractional
    // molecules as in MonteCarlo::setup (the state comes from the restart on a resume).
    if (!resumedFromBinaryRestart)
    {
      system.setContainsTheFractionalMolecules(!(system.usesGibbsSwapCFCMC() && systemIndex != 0uz));
      system.initializeGibbsSwapFractionalMoleculeGroupIds();
      if (system.usesGibbsConventionalCFCMC())
      {
        system.initializeGibbsConventionalFractionalMolecules(systemIndex != 0uz);
        system.precomputeTotalRigidEnergy();
        system.runningEnergies = system.computeTotalEnergies();
      }
    }
    // An external field read from a grid file exists only as the interpolation grid (there is no analytic form to
    // fall back on), so it is built here as in MonteCarlo, also on a resume (grids are not stored in a restart). The
    // framework grids are left out: the moves and the analytic derivatives of the minimizer then both use the exact
    // pair energies.
    {
      std::ostringstream discarded;
      std::ostream log(outputToFiles ? static_cast<std::streambuf*>(streams[systemIndex].rdbuf())
                                     : static_cast<std::streambuf*>(discarded.rdbuf()));
      system.createExternalFieldInterpolationGrid(log, systemIndex);
    }
    // For cells smaller than twice the van der Waals cutoff a single minimum image is insufficient;
    // regenerate the framework van der Waals pair list with periodic-image replicas so the minimization
    // energy, gradient and Hessian (and the downstream phonon force constants) remain exact.
    if (system.framework.has_value() && !system.framework->rigid)
    {
      system.framework->regenerateVanDerWaalsImageList(system.forceField, system.simulationBox,
                                                       system.forceField.cutOffFrameworkVDW,
                                                       system.spanOfFrameworkAtoms());
    }
    system.precomputeTotalRigidEnergy();
    if (outputToFiles && !resumedFromBinaryRestart)
    {
      std::print(streams[systemIndex], "{}", system.writeOutputHeader());
      std::print(streams[systemIndex], "{}\n", system.writeSystemStatus());
      std::print(streams[systemIndex],
                 "Baker minimization: maxSteps={} maxStep={} maxCellStep={} rmsTolerance={} maxTolerance={} "
                 "minEigenvalue={} computeElasticConstants={} elasticEigenvalueTolerance={} computeNormalModes={} "
                 "normalModeMovies={} normalModeMoviePeriods={} normalModeMoviePointsPerPeriod={} "
                 "normalModeMovieAmplitude={} computePhononDispersion={} phononDispersionPointsPerSegment={}\n\n",
                 options.maximumNumberOfSteps, options.maximumStepLength, options.maximumCellStepLength,
                 options.rmsGradientTolerance, options.maxGradientTolerance, options.minimumEigenvalue,
                 options.computeElasticConstants, options.elasticEigenvalueTolerance, options.computeNormalModes,
                 options.normalModeMovies, options.normalModeMoviePeriods, options.normalModeMoviePointsPerPeriod,
                 options.normalModeMovieAmplitude, options.computePhononDispersion,
                 options.phononDispersionPointsPerSegment);
    }
  }

  // what the Monte Carlo stages before the minimization need worked out: the ideal-gas Rosenbluth weight of the
  // flexible molecules that are inserted, deleted or probed with configurational bias and were given none
  if (numberOfPreInitializationCycles || numberOfInitializationCycles || numberOfEquilibrationCycles ||
      std::ranges::none_of(systems, [](const System& system) { return system.usesMBX(); }))
    Preparation::prepareSystems(systems);
}

void Minimization::performCycle()
{
  std::size_t totalNumberOfMolecules{0uz};
  std::size_t totalNumberOfComponents{0uz};
  std::size_t numberOfStepsPerCycle{0uz};

  totalNumberOfMolecules = std::transform_reduce(
      systems.begin(), systems.end(), 0uz, [](const std::size_t& acc, const std::size_t& b) { return acc + b; },
      [](const System& system) { return system.numberOfMolecules(); });
  totalNumberOfComponents = systems.front().numerOfAdsorbateComponents();

  // a step addresses the component of the two paired systems by one index: they must hold the same components
  if (std::ranges::any_of(
          systems, [&](const System& system) { return system.components.size() != systems.front().components.size(); }))
  {
    throw std::runtime_error(
        "the systems of a Monte Carlo simulation must have the same components: a step pairs two systems and "
        "addresses the component of both by one index\n");
  }
  numberOfStepsPerCycle = std::max(totalNumberOfMolecules, 20uz) * totalNumberOfComponents;

  for (std::size_t j = 0uz; j != numberOfStepsPerCycle; j++)
  {
    std::pair<std::size_t, std::size_t> selectedSystemPair = random.randomPairAdjacentIntegers(systems.size());
    System& selectedSystem = systems[selectedSystemPair.first];
    System& selectedSecondSystem = systems[selectedSystemPair.second];
    // with a single system both references alias the same system: sample it once, not twice
    const bool hasSecondSystem = &selectedSecondSystem != &selectedSystem;

    std::size_t selectedComponent = selectedSystem.randomComponent(random);

    switch (simulationStage)
    {
      case SimulationStage::Uninitialized:
        break;
      case SimulationStage::PreInitialization:
        MC_Moves::performRandomMovePreInitialization(random, selectedSystem, selectedSecondSystem, selectedComponent,
                                                     fractionalMoleculeSystem);
        break;
      case SimulationStage::Initialization:
        MC_Moves::performRandomMoveInitialization(random, selectedSystem, selectedSecondSystem, selectedComponent,
                                                  fractionalMoleculeSystem);
        break;
      case SimulationStage::Equilibration:
        MC_Moves::performRandomMoveEquilibration(random, selectedSystem, selectedSecondSystem, selectedComponent,
                                                 fractionalMoleculeSystem);

        selectedSystem.components[selectedComponent].lambdaGC.WangLandauIteration(
            PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample,
            selectedSystem.lambdaWangLandauIsActive(selectedComponent));
        if (hasSecondSystem)
          selectedSecondSystem.components[selectedComponent].lambdaGC.WangLandauIteration(
              PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample,
              selectedSecondSystem.lambdaWangLandauIsActive(selectedComponent));

        if (selectedSystem.components[selectedComponent].usesGibbsConventionalCFCMC())
        {
          selectedSystem.components[selectedComponent].lambdaGibbs.WangLandauIteration(
              PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample, true);
          if (hasSecondSystem)
            selectedSecondSystem.components[selectedComponent].lambdaGibbs.WangLandauIteration(
                PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample, true);
        }

        selectedSystem.pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);
        if (hasSecondSystem)
          selectedSecondSystem.pairSwapLambdaWangLandauIteration(
              PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);

        selectedSystem.reactionLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);
        if (hasSecondSystem)
          selectedSecondSystem.reactionLambdaWangLandauIteration(
              PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);
        break;
      case SimulationStage::Run:
        break;
    }

    selectedSystem.components[selectedComponent].lambdaGC.sampleOccupancy(
        selectedSystem.gcFractionalMoleculeIsActive(selectedComponent));
    if (selectedSystem.components[selectedComponent].usesGibbsConventionalCFCMC())
    {
      selectedSystem.components[selectedComponent].lambdaGibbs.sampleOccupancy(true);
    }
    selectedSystem.pairSwapLambdaSampleOccupancy();
    selectedSystem.reactionLambdaSampleOccupancy();
    if (hasSecondSystem)
    {
      selectedSecondSystem.components[selectedComponent].lambdaGC.sampleOccupancy(
          selectedSecondSystem.gcFractionalMoleculeIsActive(selectedComponent));
      if (selectedSecondSystem.components[selectedComponent].usesGibbsConventionalCFCMC())
      {
        selectedSecondSystem.components[selectedComponent].lambdaGibbs.sampleOccupancy(true);
      }
      selectedSecondSystem.pairSwapLambdaSampleOccupancy();
      selectedSecondSystem.reactionLambdaSampleOccupancy();
    }
  }
}

void Minimization::preInitialize()
{
  if (simulationStage == SimulationStage::PreInitialization) goto continuePreInitializationStage;
  simulationStage = SimulationStage::PreInitialization;

  // As MonteCarlo does at the start of this stage: the running energies, the stored structure factor and the
  // electric field of the starting configuration. Left as constructed (zero, empty) until the equilibration, the
  // Monte Carlo stages before it took their Ewald differences against an empty structure factor and their volume
  // and polarization differences against zero.
  for (System& system : systems)
  {
    if (system.usesMBX()) continue;  // MBX enters directly at the supplied configuration.
    system.precomputeTotalRigidEnergy();
    system.runningEnergies = system.computeTotalEnergies();
  }

  for (currentCycle = 0uz; currentCycle != numberOfPreInitializationCycles; ++currentCycle, ++absoluteCurrentCycle)
  {
    performCycle();

    for (System& system : systems)
    {
      system.samplePropertiesEvolution(absoluteCurrentCycle);
    }

    if (currentCycle % printEvery == 0uz && outputToFiles)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        std::print(streams[system_id], "{}",
                   system.writePreInitializationStatusReport(currentCycle, numberOfPreInitializationCycles));
        std::flush(streams[system_id]);
        ++system_id;
      }
    }

    if (currentCycle % optimizeMCMovesEvery == 0uz)
    {
      for (System& system : systems)
      {
        system.optimizeMCMoves();
      }
    }

    checkpointIfDue(currentCycle);

  continuePreInitializationStage:;
  }
}

void Minimization::initialize()
{
  if (simulationStage == SimulationStage::Initialization) goto continueInitializationStage;
  simulationStage = SimulationStage::Initialization;

  for (currentCycle = 0uz; currentCycle != numberOfInitializationCycles; ++currentCycle, ++absoluteCurrentCycle)
  {
    performCycle();

    for (System& system : systems)
    {
      system.samplePropertiesEvolution(absoluteCurrentCycle);
    }

    if (currentCycle % printEvery == 0uz && outputToFiles)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        std::print(streams[system_id], "{}",
                   system.writeInitializationStatusReport(currentCycle, numberOfInitializationCycles));
        std::flush(streams[system_id]);
        ++system_id;
      }
    }

    if (currentCycle % optimizeMCMovesEvery == 0uz)
    {
      for (System& system : systems)
      {
        system.optimizeMCMoves();
      }
    }

    checkpointIfDue(currentCycle);

  continueInitializationStage:;
  }
}

void Minimization::equilibrate()
{
  if (simulationStage == SimulationStage::Equilibration) goto continueEquilibrationStage;
  simulationStage = SimulationStage::Equilibration;

  for (System& system : systems)
  {
    if (system.usesMBX()) continue;
    system.runningEnergies = system.computeTotalEnergies();
    for (Component& component : system.components)
    {
      component.lambdaGC.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize);
      component.lambdaGC.clear();
      if (component.usesGibbsConventionalCFCMC())
      {
        component.lambdaGibbs.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize,
                                                  true);
        component.lambdaGibbs.clear();
      }
    }
    system.pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize);
    system.pairSwapLambdaClearBookkeeping();
    system.reactionLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize);
    system.reactionLambdaClearBookkeeping();
  }

  for (currentCycle = 0uz; currentCycle != numberOfEquilibrationCycles; ++currentCycle, ++absoluteCurrentCycle)
  {
    performCycle();

    for (System& system : systems)
    {
      system.samplePropertiesEvolution(absoluteCurrentCycle);
    }

    if (currentCycle % printEvery == 0uz && outputToFiles)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        std::print(streams[system_id], "{}",
                   system.writeEquilibrationStatusReportMC(currentCycle, numberOfEquilibrationCycles));
        std::flush(streams[system_id]);
        ++system_id;
      }
    }

    if (currentCycle % optimizeMCMovesEvery == 0uz)
    {
      for (System& system : systems)
      {
        system.optimizeMCMoves();
      }
    }

    if ((currentCycle + 1uz) % rescaleWangLandauEvery == 0uz)
    {
      for (System& system : systems)
      {
        for (Component& component : system.components)
        {
          component.lambdaGC.WangLandauIteration(
              PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors);
          if (component.usesGibbsConventionalCFCMC())
          {
            component.lambdaGibbs.WangLandauIteration(
                PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors, true);
          }
        }
        system.pairSwapLambdaWangLandauIteration(
            PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors);
        system.reactionLambdaWangLandauIteration(
            PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors);
      }
    }

    checkpointIfDue(currentCycle);

  continueEquilibrationStage:;
  }
}

void Minimization::runPhase()
{
  // binary restart: resume at the checkpointed system and Baker iteration. The systems before
  // 'runSystemIndex' are already minimized and analyzed (their results were deserialized); the
  // Baker temporaries (generalized Hessian, gradient, DOF layout) are rebuilt below from the
  // deserialized system state.
  const bool resumed = (simulationStage == SimulationStage::Run);
  const std::size_t startSystemIndex = resumed ? runSystemIndex : 0uz;
  const std::size_t resumeIteration = resumed ? runIteration : 0uz;
  simulationStage = SimulationStage::Run;

  for (std::size_t systemIndex = startSystemIndex; systemIndex < systems.size(); ++systemIndex)
  {
    System& system = systems[systemIndex];
    MinimizationSystemResult& systemResult = results[systemIndex];
    const std::size_t numberOfFrameworkAtoms =
        system.framework ? system.spanOfFrameworkAtoms().size() : 0;
    const Framework* frameworkPtr = system.framework ? &*system.framework : nullptr;
    const CellMinimizationLayout cellLayout =
        makeCellMinimizationLayout(system.cellMinimizationType, system.monoclinicAngleType);
    // the derivative evaluation (and the force constants of the phonons) has no external-field term
    if (system.hasExternalField)
    {
      throw std::runtime_error(
          "Minimization does not support an external field: the derivative evaluation has no "
          "external-field term");
    }
    // nor cross-link or polymer-link terms: the linked atoms would be pushed apart by their full non-bonded repulsion
    if (!system.crossLinks.empty() || !system.polymerLinks.empty())
    {
      throw std::runtime_error(
          "Minimization does not support cross-links or polymer links: the derivative evaluation has no link "
          "bonded terms or link exclusions");
    }
    if (options.computeElasticConstants) throwIfElasticConstantsUnsupported(system);
    const MinimizationDofLayout layout = buildMinimizationDofLayout(
        system.moleculeData, system.components, numberOfFrameworkAtoms, cellLayout.size(), frameworkPtr);
    // Seed the authoritative rigid-group state once (single Procrustes fit); afterwards
    // applyGeneralizedDisplacement advances the stored quaternions directly.
    system.initializeGroupData();
    system.initializeFrameworkGroupData();
    const bool useLBFGS = system.usesMBX() && system.mbx.minimizationLBFGS;
    std::optional<MBXLBFGS> lbfgs;
    GeneralizedHessian hessian;
    if (useLBFGS)
      lbfgs.emplace(system, layout, cellLayout);
    else
      hessian.resize(layout.numDofs(), 0);
    std::vector<double> gradient(layout.numDofs(), 0.0);
    std::vector<double> acceptedGradient(useLBFGS ? layout.numDofs() : 0);
    double acceptedEnergy{};
    bool haveAcceptedEvaluation = false;

    DerivativeCapabilities capabilities{};
    capabilities.energy = true;
    capabilities.gradient = true;
    capabilities.hessianPositionPosition = !useLBFGS;

    DerivativeResults derivatives{.gradient = gradient, .hessian = hessian};
    const std::size_t startIteration = (systemIndex == startSystemIndex) ? resumeIteration : 0uz;
    // The pair kernels of the molecules take one image of a pair, the nearest, which is every image inside the
    // cutoff only while the cell is at least twice the cutoff across. The cutoffs are held while the cell is
    // stepped, so a cell that shrinks can come to be narrower than that, and the pairs between half a width and
    // the cutoff are then silently one image short. A run whose cell was wide enough is stopped when it is not.
    // The periodic-image pair list of a flexible framework in a narrow cell is that of the positions it was built
    // at (the set-up); Monte Carlo stages ahead of the minimization have moved on from there, and the first
    // evaluation would take the stale list.
    if (system.framework.has_value() && !system.framework->rigid)
    {
      system.framework->regenerateVanDerWaalsImageList(system.forceField, system.simulationBox,
                                                       system.forceField.cutOffFrameworkVDW,
                                                       system.spanOfFrameworkAtoms());
    }
    const auto minimumImageHolds = [&]()
    {
      if (system.moleculeData.empty()) return true;
      double reach = system.forceField.cutOffMoleculeVDW;
      if (system.framework.has_value()) reach = std::max(reach, system.forceField.cutOffFrameworkVDW);
      if (system.forceField.useCharge) reach = std::max(reach, system.forceField.cutOffCoulomb);
      const double3 widths = system.simulationBox.perpendicularWidths();
      return std::min({widths.x, widths.y, widths.z}) >= 2.0 * reach * (1.0 - 1.0e-12);
    };
    const bool minimumImageHeldAtStart = !useLBFGS && layout.numberOfCellDofs() != 0 && minimumImageHolds();
    for (std::size_t iteration = startIteration; iteration < options.maximumNumberOfSteps; ++iteration)
    {
      if (haveAcceptedEvaluation)
      {
        std::ranges::copy(acceptedGradient, gradient.begin());
        derivatives.energy = acceptedEnergy;
      }
      else
        evaluateDerivatives(system, layout, capabilities, derivatives);
      if (useLBFGS && !cellLayout.empty())
      {
        systemResult.finalCellGradient.assign(gradient.begin() + layout.numberOfPositionDofs(), gradient.end());
        if (iteration == startIteration)
        {
          systemResult.initialCellGradient = systemResult.finalCellGradient;
          systemResult.cellGradientStartIteration = iteration;
        }
      }
      if (!isFiniteValue(derivatives.energy))
      {
        throw std::runtime_error(std::format("Minimization system {} produced a non-finite energy", systemIndex));
      }
      if (!useLBFGS && system.usesMBX() && system.mbx.minimizationCluster)
      {
        // An isolated cluster turns freely. Away from the minimum the turns have a small curvature, proportional to
        // the gradient: above the threshold of the zero modes the step followed them, which lowers no energy.
        projectOutModes(hessian.positionPosition(), rigidBodyModes(system, layout));
      }
      BakerStep step =
          useLBFGS ? lbfgs->step(gradient, options) : computeBakerStep(hessian.positionPosition(), gradient, options);
      // also for a fixed cell: at a symmetric saddle the gradient has no component along the negative mode, the
      // rational-function step vanishes, and the minimization sat on the hilltop until the step limit
      const bool negativeModeEscape = !useLBFGS && useNegativeModeEscape(step, gradient, options);
      clipCellStep(step, layout, cellLayout, options.maximumCellStepLength);
      if (iteration == 0)
      {
        systemResult.initialEnergy = derivatives.energy;
      }
      systemResult.iterations = iteration;
      systemResult.finalEnergy = derivatives.energy;
      systemResult.rmsGradient = step.rmsGradient;
      systemResult.maxGradient = step.maxGradient;
      systemResult.negativeModes = step.negativeModes;
      systemResult.zeroModes = step.zeroModes;
      systemResult.converged = step.converged;

      const double currentVolume = system.simulationBox.volume;
      system.updateSamplePDBMovie(systemIndex, iteration);

      double acceptedScale = 1.0;
      if (!step.converged && iteration + 1 < options.maximumNumberOfSteps)
      {
        if (useLBFGS)
        {
          acceptedScale = lbfgs->advance(system, layout, cellLayout, options, step, gradient, derivatives.energy,
                                         acceptedGradient, acceptedEnergy);
          haveAcceptedEvaluation = true;
        }
        else if (system.usesMBX())
          acceptedScale =
              applyMBXDescentStep(system, layout, options, step, gradient, derivatives.energy, negativeModeEscape);
        else
          applyGeneralizedDisplacement(system, layout, step.displacement);
      }
      if (minimumImageHeldAtStart && !minimumImageHolds())
      {
        // an automatic cutoff is half the width of the starting cell, and held from there: the first step that
        // narrows the cell undercuts it, which the advice of a shorter cutoff did not tell
        const bool automatic =
            system.forceField.cutOffMoleculeVDWAutomatic ||
            (system.framework.has_value() && system.forceField.cutOffFrameworkVDWAutomatic) ||
            (system.forceField.useCharge && system.forceField.cutOffCoulombAutomatic);
        throw std::runtime_error(std::format(
            "Minimization system {}: the cell has become narrower than twice the cutoff at step {}; the pairs of "
            "the molecules are summed over one image only. {}\n",
            systemIndex, iteration,
            automatic ? "An automatic cutoff is half the width of the starting cell, which leaves a variable cell "
                        "no room to contract: give the cutoffs explicitly (shorter than half the width the cell "
                        "can reach), or use more unit cells."
                      : "Use more unit cells or a shorter cutoff."));
      }

      if (iteration % std::max<std::size_t>(1, options.printEvery) == 0 || step.converged)
      {
        const std::string status =
            useLBFGS ? std::format(
                           "MBX L-BFGS s{} step {:6d}: {}={: .12e} rms(g)={:.5e} max(g)={:.5e} |dx|={:.5e} "
                           "alpha={:.5e} V={:.8e}\n",
                           systemIndex, iteration, cellLayout.empty() ? "U" : "H", derivatives.energy, step.rmsGradient,
                           step.maxGradient, step.stepNorm, acceptedScale, currentVolume)
                     : std::format(
                           "Minimization s{} step {:6d}: E={: .12e} rms(g)={:.5e} max(g)={:.5e} "
                           "negative={} zero={} |dx|={:.5e} alpha={:.5e} V={:.8e}{}\n",
                           systemIndex, iteration, derivatives.energy, step.rmsGradient, step.maxGradient,
                           step.negativeModes, step.zeroModes, step.stepNorm, acceptedScale, currentVolume,
                           negativeModeEscape ? " negative-mode escape" : "");
        std::cout << status;
        if (outputToFiles)
        {
          streams[systemIndex] << status;
        }
      }

      const auto checkpointIteration =
          useLBFGS && iteration + 1uz == options.maximumNumberOfSteps ? iteration : iteration + 1uz;
      // A capped L-BFGS iteration has only evaluated the stored geometry. Repeat
      // that evaluation on restart so the increased step limit permits a move.
      // Otherwise the next evaluation follows the displacement just applied.
      if (writeBinaryRestartEvery != 0uz && (iteration + 1uz) % writeBinaryRestartEvery == 0uz && !step.converged &&
          outputToFiles)
      {
        runSystemIndex = systemIndex;
        runIteration = checkpointIteration;
        writeBinaryRestartFile();
      }

      if (GracefulShutdown::requested() && !step.converged)
      {
        runSystemIndex = systemIndex;
        runIteration = checkpointIteration;
        writeBinaryRestartFile();
        // std::exit skips stack unwinding: flush the text output streams explicitly
        for (std::ofstream& outputStream : streams) std::flush(outputStream);
        GracefulShutdown::exitAfterCheckpoint();
      }

      if (step.converged)
      {
        break;
      }
    }
    if (systemResult.converged)
    {
      if (options.computeElasticConstants)
      {
        systemResult.elasticConstants = computeElasticConstants(system, options.elasticEigenvalueTolerance);
      }
      if (options.computeNormalModes || options.normalModeMovies)
      {
        systemResult.normalModes = computeNormalModes(system);
        if (options.normalModeMovies && outputToFiles)
        {
          writeNormalModeMovies(system, *systemResult.normalModes, systemIndex, options.normalModeMoviePeriods,
                                options.normalModeMoviePointsPerPeriod, options.normalModeMovieAmplitude);
        }
      }
      if (options.computePhononDispersion || options.computePhononDensityOfStates)
      {
        // The phonon post-processing is the final step: the elastic constants and normal modes above are
        // already computed and stored, so the minimized conventional cell is no longer needed and can be
        // consumed here. Optionally reduce a copy of it to the primitive cell so both the dispersion and the
        // density of states describe the true unfolded spectrum over the primitive Brillouin zone (no zone
        // folding). The reduction is a no-op (system left unchanged) when it is unavailable (rigid/no
        // framework, no retained definition, or symmetry detection fails). An explicit dispersion path is
        // given in the simulation-cell reciprocal basis, so it is only meaningful on the simulation cell;
        // primitive reduction is used only together with the default symmetry-derived path.
        // (on a copy: reduced in place, the minimized conventional cell was gone from 'systems' for whoever reads
        // it after the run, the Python interface, and the binary restart written next)
        System phononSystem = system;
        if (options.phononUsePrimitiveCell && options.phononDispersionPath.empty())
        {
          reduceSystemToPrimitiveFramework(phononSystem, options.phononPrimitiveCellSymmetryPrecision);
        }

        if (options.computePhononDispersion)
        {
          std::vector<PhononPathNode> nodes = options.phononDispersionPath;
          if (nodes.empty())
          {
            // Prefer a symmetry-aware HPKOT path derived from the framework's space group.
            nodes = symmetryDefaultPhononPath(phononSystem, options.phononPrimitiveCellSymmetryPrecision);
          }
          if (nodes.empty())
          {
            // Fall back to a connected G-X-G-Y-G-Z star along the reciprocal axes.
            nodes = {{double3(0.0, 0.0, 0.0), "G"}, {double3(0.5, 0.0, 0.0), "X"}, {double3(0.0, 0.0, 0.0), "G"},
                     {double3(0.0, 0.5, 0.0), "Y"}, {double3(0.0, 0.0, 0.0), "G"}, {double3(0.0, 0.0, 0.5), "Z"}};
          }
          systemResult.phononDispersion =
              computePhononDispersionAlongPath(phononSystem, nodes, options.phononDispersionPointsPerSegment);
        }

        if (options.computePhononDensityOfStates)
        {
          systemResult.phononDensityOfStates = computePhononDensityOfStates(
              phononSystem, options.phononDOSMesh, options.phononDOSNumberOfBins, options.phononDOSBroadening);
        }
      }
    }

    if (useLBFGS && !systemResult.converged)
    {
      runSystemIndex = systemIndex;
      // Preserve the checkpointed iteration when the step limit did not allow any new step to run.
      if (startIteration < options.maximumNumberOfSteps) runIteration = systemResult.iterations;
      if (writeBinaryRestartEvery != 0uz && outputToFiles) writeBinaryRestartFile();
      // Preserve the unfinished system as the restart target.
      break;
    }
    // checkpoint after this system is fully done (its analyses are stored in the result), so a
    // resumed run continues with the next system
    runSystemIndex = systemIndex + 1uz;
    runIteration = 0uz;
    if (writeBinaryRestartEvery != 0uz)
    {
      writeBinaryRestartFile();
    }

    if (GracefulShutdown::requested())
    {
      writeBinaryRestartFile();
      // std::exit skips stack unwinding: flush the text output streams explicitly
      for (std::ofstream& outputStream : streams) std::flush(outputStream);
      GracefulShutdown::exitAfterCheckpoint();
    }
  }

  // includes the systems minimized before a binary restart
  const bool allConverged =
      std::ranges::all_of(results, [](const MinimizationSystemResult& result) { return result.converged; });
  if (!allConverged)
  {
    const bool anyLBFGS =
        std::ranges::any_of(systems, [](const System& s) { return s.usesMBX() && s.mbx.minimizationLBFGS; });
    if (anyLBFGS && outputToFiles) output();
    throw std::runtime_error(anyLBFGS ? "Minimization did not converge for all systems"
                                      : "Baker minimization did not converge for all systems");
  }
}

void Minimization::run()
{
  // Semi-flexible molecules built from rigid/flexible 'Groups' are minimized with per-group rigid-body
  // degrees of freedom (six per rigid group) plus Cartesian degrees of freedom for the flexible atoms.
  // Variable-cell minimization is supported: the cell strain drives the rigid-group centers of mass
  // (the internal group geometry does not scale) and the flexible atoms individually. Electrostatics
  // is supported: the Ewald reciprocal-space and exclusion Hessians resolve rigid bodies per atom
  // (whole molecules and rigid groups alike). Higher-order cross terms (bond-bond, bond-bend,
  // bend-bend, bond/bend-torsion, inversion and out-of-plane bends) are supported as well: their
  // dense Cartesian per-term Hessian is projected onto the generalized (flexible Cartesian +
  // rigid-body) degrees of freedom.
  // on a binary restart (stage != Uninitialized) the setup still runs: it recreates the output
  // streams and re-derives the force-field state (cutoffs, Ewald parameters, image lists, rigid
  // energies) from the deserialized systems; the restored results are kept
  switch (simulationStage)
  {
    case SimulationStage::Uninitialized:
      setup();
      break;
    case SimulationStage::PreInitialization:
      setup();
      goto continuePreInitializationStage;
    case SimulationStage::Initialization:
      setup();
      goto continueInitializationStage;
    case SimulationStage::Equilibration:
      setup();
      goto continueEquilibrationStage;
    case SimulationStage::Run:
      setup();
      goto continueRunStage;
    default:
      // an unlisted stage (e.g. a newly added stage without resume dispatch) must fail loudly
      // instead of silently rerunning the simulation from the beginning
      throw std::runtime_error("Minimization::run(): no resume dispatch for the checkpointed simulation stage");
  }

continuePreInitializationStage:
  preInitialize();
continueInitializationStage:
  initialize();
continueEquilibrationStage:
  equilibrate();
continueRunStage:
  runPhase();

  tearDown();
}

void Minimization::output()
{
  const auto writeArray = [](std::ofstream& stream, std::span<const double> values, double conversion)
  {
    std::print(stream, "[");
    for (std::size_t index = 0; index < values.size(); ++index)
    {
      std::print(stream, "{:.17g}{}", conversion * values[index], index + 1 == values.size() ? "" : ", ");
    }
    std::print(stream, "]");
  };

  for (std::size_t systemIndex = 0; systemIndex < systems.size(); ++systemIndex)
  {
    System& system = systems[systemIndex];
    const MinimizationSystemResult& result = results[systemIndex];
    if (simulationStage == SimulationStage::Run && systemIndex > runSystemIndex) break;
    const bool useLBFGS = system.usesMBX() && system.mbx.minimizationLBFGS;
    std::ofstream json(std::format("output/minimization.s{}.json", systemIndex), std::ios::out);
    std::print(
        json,
        "{{\n  \"algorithm\": \"{}\",\n  \"converged\": {},\n  \"iterations\": {},\n  \"initialEnergy\": {:.17g},\n"
        "  \"finalEnergy\": {:.17g},\n  \"rmsGradient\": {:.17g},\n  \"maxGradient\": {:.17g},\n"
        "  \"negativeModes\": {},\n  \"zeroModes\": {},\n  \"atomPositions\": [\n",
        useLBFGS ? "L-BFGS" : "Baker", result.converged, result.iterations, result.initialEnergy, result.finalEnergy,
        result.rmsGradient, result.maxGradient, useLBFGS ? "null" : std::to_string(result.negativeModes),
        useLBFGS ? "null" : std::to_string(result.zeroModes));
    const std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
    for (std::size_t atom = 0; atom < atoms.size(); ++atom)
    {
      std::print(json, "    [{:.17g}, {:.17g}, {:.17g}]{}", atoms[atom].position.x, atoms[atom].position.y,
                 atoms[atom].position.z, atom + 1 == atoms.size() ? "" : ",");
      std::print(json, "\n");
    }
    std::print(json, "  ]");
    if (system.usesMBX())
    {
      // A binary checkpoint of an already minimized system stores its coordinates, but no runtime gradient arrays.
      const auto cell = makeCellMinimizationLayout(system.cellMinimizationType, system.monoclinicAngleType);
      std::vector<double> finalCellGradient = result.finalCellGradient;
      double energy{};
      if (finalCellGradient.size() == cell.size())
        energy = system.mbxMinimizationEnergyGradient();
      else
      {
        const auto layout =
            buildMinimizationDofLayout(system.moleculeData, system.components, system.spanOfFrameworkAtoms().size(),
                                       cell.size(), system.framework ? &*system.framework : nullptr);
        std::vector<double> gradient(layout.numDofs());
        GeneralizedHessian unused;
        DerivativeResults final{.gradient = gradient, .hessian = unused};
        evaluateDerivatives(system, layout, {.energy = true, .gradient = true}, final);
        energy = final.energy - system.pressure * system.simulationBox.volume;
        finalCellGradient.assign(gradient.begin() + layout.numberOfPositionDofs(), gradient.end());
      }
      std::print(json, ",\n  \"mbx\": {{\"boundary\": \"{}\", \"energyKcalPerMol\": {:.17g}, ",
                 system.mbx.minimizationCluster ? "Cluster" : "Periodic", Units::EnergyToKCalPerMol * energy);
      if (cell.empty())
        std::print(json, "\"objective\": \"U\", \"initialEnergyKcalPerMol\": {:.17g}, ",
                   Units::EnergyToKCalPerMol * result.initialEnergy);
      else
      {
        const double pv = system.pressure * system.simulationBox.volume;
        std::print(json,
                   "\"objective\": \"U + PV\", \"initialEnthalpyKcalPerMol\": {:.17g}, "
                   "\"enthalpyKcalPerMol\": {:.17g}, \"pressureVolumeKcalPerMol\": {:.17g}, "
                   "\"externalPressurePa\": {:.17g}, \"volumeAngstrom3\": {:.17g}, \"cellVectorsAngstrom\": [",
                   Units::EnergyToKCalPerMol * result.initialEnergy, Units::EnergyToKCalPerMol * (energy + pv),
                   Units::EnergyToKCalPerMol * pv, system.pressure * Units::PressureConversionFactor,
                   system.simulationBox.volume);
        const auto& matrix = system.simulationBox.cell;
        for (std::size_t col = 0; col < 3; ++col)
          std::print(json, "{}[{:.17g}, {:.17g}, {:.17g}]", col ? ", " : "", matrix.mm[col][0], matrix.mm[col][1],
                     matrix.mm[col][2]);
        std::print(json,
                   "], \"cellGradientStartIteration\": {}, \"shearDerivativeMethod\": \"{}\", "
                   "\"initialCellGradientKcalPerMol\": ",
                   result.cellGradientStartIteration,
                   cell.size() == 1 ? "not applicable" : (system.mbx.numericalShear ? "central difference" : "virial"));
        if (result.initialCellGradient.empty())
          std::print(json, "null");
        else
          writeArray(json, result.initialCellGradient, Units::EnergyToKCalPerMol);
        std::print(json, ", \"finalCellGradientKcalPerMol\": ");
        writeArray(json, finalCellGradient, Units::EnergyToKCalPerMol);
        std::print(json, ", \"fixedPMEGrids\": {}, ", system.mbxMinimizationMeshesJSON());
      }
      const auto& ws = system.mbx.waterDerivativeStats;
      std::print(json,
                 "\"gpuWaterRequested\": {}, \"waterDerivativeTerms\": {}, "
                 "\"gpuDimerCalls\": {}, \"gpuDispersionCalls\": {}, \"gpuElectrostaticCalls\": {}, "
                 "\"nativeElectrostaticFallbacks\": {}, \"lastPermanentKcalMol\": {}, "
                 "\"lastInducedKcalMol\": {}, \"lastIterations\": {}, \"lastResidual\": {}, "
                 "\"gradientsKcalPerMolAngstrom\": [",
                 system.mbx.minimizationGPUWater || system.mbx.minimizationWaterTerms != 0,
                 system.mbx.minimizationWaterTerms, ws[0], ws[1], ws[2], ws[3], ws[4], ws[5], ws[6], ws[7]);
      const auto dynamics = system.spanOfMoleculeDynamics();
      for (std::size_t i = 0; i < dynamics.size(); ++i)
      {
        const double3 g = Units::EnergyToKCalPerMol * dynamics[i].gradient;
        std::print(json, "{}[{:.17g}, {:.17g}, {:.17g}]", i == 0 ? "" : ", ", g.x, g.y, g.z);
      }
      const auto gpuTrimerCalls =
          system.mbx.minimizationGPUWaterTrimerCalls ? system.mbx.minimizationGPUWaterTrimerCalls->load() : 0uz;
      std::print(json, "], \"threeBodyBackend\": \"{}\", \"gpuWaterTrimerEnergyGradientCalls\": {}}}",
                 gpuTrimerCalls != 0 ? "CUDA" : "CPU", gpuTrimerCalls);
    }
    if (result.elasticConstants)
    {
      const ElasticConstantsResult& elastic = *result.elasticConstants;
      const bool reduced = Units::unitSystem == Units::System::ReducedUnits;
      const double pressureConversion = reduced ? 1.0 : 1.0e-9 * Units::PressureConversionFactor;
      const double complianceConversion = reduced ? 1.0 : 1.0 / pressureConversion;
      std::print(json, ",\n  \"elasticConstants\": {{\n");
      std::print(json, "    \"voigtOrder\": [\"xx\", \"yy\", \"zz\", \"yz\", \"xz\", \"xy\"],\n");
      std::print(json, "    \"pressureUnit\": \"{}\",\n", reduced ? "reduced" : "GPa");
      std::print(json, "    \"born\": ");
      writeArray(json, elastic.born, pressureConversion);
      std::print(json, ",\n    \"relaxation\": ");
      writeArray(json, elastic.relaxation, pressureConversion);
      std::print(json, ",\n    \"pressureCorrection\": ");
      writeArray(json, elastic.pressureCorrection, pressureConversion);
      std::print(json, ",\n    \"stiffness\": ");
      writeArray(json, elastic.stiffness, pressureConversion);
      std::print(json, ",\n    \"stabilityEigenvalues\": ");
      writeArray(json, elastic.stabilityEigenvalues, pressureConversion);
      std::print(json, ",\n    \"discardedInternalModes\": {},\n    \"complianceAvailable\": {}",
                 elastic.discardedInternalModes, elastic.complianceAvailable);
      if (elastic.complianceAvailable)
      {
        std::print(json, ",\n    \"complianceUnit\": \"{}\",\n    \"compliance\": ",
                   reduced ? "inverse reduced pressure" : "GPa^-1");
        writeArray(json, elastic.compliance, complianceConversion);
        std::print(json, ",\n    \"youngModuli\": ");
        writeArray(json, elastic.youngModuli, pressureConversion);
        std::print(json, ",\n    \"poissonRatios\": ");
        writeArray(json, elastic.poissonRatios, 1.0);
        std::print(json,
                   ",\n    \"bulkModulus\": {{\"voigt\": {:.17g}, \"reuss\": {:.17g}, \"hill\": {:.17g}}},"
                   "\n    \"shearModulus\": {{\"voigt\": {:.17g}, \"reuss\": {:.17g}, \"hill\": {:.17g}}}",
                   pressureConversion * elastic.bulkModulusVoigt, pressureConversion * elastic.bulkModulusReuss,
                   pressureConversion * elastic.bulkModulusHill, pressureConversion * elastic.shearModulusVoigt,
                   pressureConversion * elastic.shearModulusReuss, pressureConversion * elastic.shearModulusHill);
      }
      std::print(json, "\n  }}");
    }
    if (result.normalModes)
    {
      const NormalModesResult& modes = *result.normalModes;
      const bool reduced = Units::unitSystem == Units::System::ReducedUnits;
      std::print(json, ",\n  \"normalModes\": {{\n");
      std::print(json,
                 "    \"numberOfModes\": {},\n    \"negativeModes\": {},\n    \"zeroModes\": {},\n"
                 "    \"discardedRotationalDofs\": {},\n",
                 modes.numberOfModes, modes.negativeModes, modes.zeroModes, modes.discardedRotationalDofs);
      std::print(json, "    \"eigenvalueUnit\": \"{}\",\n    \"eigenvalues\": ",
                 reduced ? "reduced omega^2" : "ps^-2");
      writeArray(json, modes.eigenvalues, 1.0);
      std::print(json, ",\n    \"frequencyUnit\": \"{}\",\n    \"frequencies\": ", reduced ? "reduced" : "cm^-1");
      writeArray(json, normalModeFrequencies(modes), 1.0);
      std::print(json, "\n  }}");
    }
    if (result.phononDispersion)
    {
      const PhononDispersionResult& dispersion = *result.phononDispersion;
      const bool reduced = Units::unitSystem == Units::System::ReducedUnits;
      const std::size_t numberOfBands =
          dispersion.modes.empty() ? 0 : dispersion.modes.front().eigenvalues.size();
      std::print(json, ",\n  \"phononDispersion\": {{\n");
      std::print(json,
                 "    \"numberOfKPoints\": {},\n    \"numberOfBands\": {},\n"
                 "    \"eigenvalueUnit\": \"{}\",\n    \"frequencyUnit\": \"{}\",\n    \"kPoints\": [\n",
                 dispersion.path.size(), numberOfBands, reduced ? "reduced omega^2" : "ps^-2",
                 reduced ? "reduced" : "cm^-1");
      for (std::size_t index = 0; index < dispersion.path.size(); ++index)
      {
        const PhononKPoint& point = dispersion.path[index];
        std::print(json,
                   "      {{\"label\": \"{}\", \"kFractional\": [{:.17g}, {:.17g}, {:.17g}], "
                   "\"pathCoordinate\": {:.17g},\n        \"eigenvalues\": ",
                   point.label, point.kFractional.x, point.kFractional.y, point.kFractional.z, point.pathCoordinate);
        writeArray(json, dispersion.modes[index].eigenvalues, 1.0);
        std::print(json, ",\n        \"frequencies\": ");
        writeArray(json, phononFrequenciesWavenumber(dispersion.modes[index].eigenvalues), 1.0);
        std::print(json, "}}{}\n", index + 1 == dispersion.path.size() ? "" : ",");
      }
      std::print(json, "    ]\n  }}");

      // Gnuplot-friendly band file: one row per k-point, "pathCoordinate band0 band1 ...".
      std::ofstream bands(std::format("output/phonon_dispersion.s{}.txt", systemIndex), std::ios::out);
      std::print(bands, "# phonon dispersion, frequencies in {}\n", reduced ? "reduced units" : "cm^-1");
      std::print(bands, "# column 1: path coordinate, columns 2..{}: bands; labeled k-points annotated with #\n",
                 numberOfBands + 1);
      for (std::size_t index = 0; index < dispersion.path.size(); ++index)
      {
        const PhononKPoint& point = dispersion.path[index];
        std::print(bands, "{:.17g}", point.pathCoordinate);
        for (const double frequency : phononFrequenciesWavenumber(dispersion.modes[index].eigenvalues))
        {
          std::print(bands, " {:.17g}", frequency);
        }
        if (!point.label.empty()) std::print(bands, "  # {}", point.label);
        std::print(bands, "\n");
      }
    }
    if (result.phononDensityOfStates)
    {
      const PhononDensityOfStates& dos = *result.phononDensityOfStates;
      const bool reduced = Units::unitSystem == Units::System::ReducedUnits;
      std::print(json, ",\n  \"phononDensityOfStates\": {{\n");
      std::print(json,
                 "    \"mesh\": [{}, {}, {}],\n    \"numberOfQPoints\": {},\n"
                 "    \"frequencyUnit\": \"{}\",\n    \"frequency\": ",
                 dos.mesh.x, dos.mesh.y, dos.mesh.z, dos.numberOfQPoints, reduced ? "reduced" : "cm^-1");
      writeArray(json, dos.frequency, 1.0);
      std::print(json, ",\n    \"dos\": ");
      writeArray(json, dos.dos, 1.0);
      std::print(json, "\n  }}");

      // Gnuplot-friendly two-column file: "frequency dos".
      std::ofstream dosStream(std::format("output/phonon_dos.s{}.txt", systemIndex), std::ios::out);
      std::print(dosStream, "# phonon density of states, frequencies in {}\n", reduced ? "reduced units" : "cm^-1");
      std::print(dosStream, "# q-mesh {} x {} x {} ({} q-points); integral of column 2 = number of branches (3N)\n",
                 dos.mesh.x, dos.mesh.y, dos.mesh.z, dos.numberOfQPoints);
      std::print(dosStream, "# column 1: frequency, column 2: DOS\n");
      for (std::size_t index = 0; index < dos.frequency.size(); ++index)
      {
        std::print(dosStream, "{:.17g} {:.17g}\n", dos.frequency[index], dos.dos[index]);
      }
    }
    std::print(json, "\n}}\n");
  }
}

void Minimization::writeBinaryRestartFile() noexcept
{
  ::writeBinaryRestartFile(*this);
}

void Minimization::checkpointIfDue(std::size_t currentCycle)
{
  // periodic binary restart file
  // After every 'writeBinaryRestartEvery' cycles of the stage: the cycle counted here is the one that has just been
  // done, from zero, and the test on it wrote after the first cycle and then one cycle after each interval, and
  // never at the end of a stage of exactly that many cycles.
  // (and only where the run writes files at all, as the other drivers)
  if (writeBinaryRestartEvery != 0uz && (currentCycle + 1uz) % writeBinaryRestartEvery == 0uz && outputToFiles)
  {
    writeBinaryRestartFile();
  }

  // graceful shutdown: checkpoint at this cycle boundary and exit cleanly
  if (GracefulShutdown::requested())
  {
    writeBinaryRestartFile();
    // std::exit skips stack unwinding: flush the text output streams explicitly
    for (std::ofstream& outputStream : streams) std::flush(outputStream);
    GracefulShutdown::exitAfterCheckpoint();
  }
}

void Minimization::tearDown()
{
  if (outputToFiles)
  {
    output();
    for (std::size_t systemIndex = 0; systemIndex < results.size(); ++systemIndex)
    {
      const MinimizationSystemResult& result = results[systemIndex];
      std::print(streams[systemIndex],
                 "\nFinal minimization status: converged={} iterations={} initialEnergy={:.12e} "
                 "finalEnergy={:.12e} rmsGradient={:.5e} maxGradient={:.5e}\n",
                 result.converged, result.iterations, result.initialEnergy, result.finalEnergy, result.rmsGradient,
                 result.maxGradient);
      if (result.elasticConstants)
      {
        std::print(streams[systemIndex], "{}", writeElasticConstants(*result.elasticConstants));
      }
      if (result.normalModes)
      {
        std::print(streams[systemIndex], "{}", writeNormalModes(*result.normalModes));
      }
      if (result.phononDispersion)
      {
        std::print(streams[systemIndex], "{}", writePhononDispersion(*result.phononDispersion));
      }
      if (result.phononDensityOfStates)
      {
        std::print(streams[systemIndex], "{}", writePhononDensityOfStates(*result.phononDensityOfStates));
      }
    }
  }
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const MinimizationSystemResult& r)
{
  archive << r.converged;
  archive << r.iterations;
  archive << r.initialEnergy;
  archive << r.finalEnergy;
  archive << r.rmsGradient;
  archive << r.maxGradient;
  archive << r.negativeModes;
  archive << r.zeroModes;
  archive << r.elasticConstants;
  archive << r.normalModes;
  archive << r.phononDispersion;
  archive << r.phononDensityOfStates;
  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, MinimizationSystemResult& r)
{
  archive >> r.converged;
  archive >> r.iterations;
  archive >> r.initialEnergy;
  archive >> r.finalEnergy;
  archive >> r.rmsGradient;
  archive >> r.maxGradient;
  archive >> r.negativeModes;
  archive >> r.zeroModes;
  archive >> r.elasticConstants;
  archive >> r.normalModes;
  archive >> r.phononDispersion;
  archive >> r.phononDensityOfStates;
  return archive;
}

// The MinimizationOptions are not serialized: they are reconstructed from the input file on a
// restart. The Baker temporaries (generalized Hessian, gradient, DOF layout) are not serialized
// either; they are rebuilt from the stored system state.
Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const Minimization& m)
{
  archive << m.versionNumber;

  archive << m.numberOfPreInitializationCycles;
  archive << m.numberOfInitializationCycles;
  archive << m.numberOfEquilibrationCycles;

  archive << m.printEvery;
  archive << m.writeBinaryRestartEvery;
  archive << m.rescaleWangLandauEvery;
  archive << m.optimizeMCMovesEvery;

  archive << m.currentCycle;
  archive << m.absoluteCurrentCycle;
  archive << m.simulationStage;
  archive << m.runSystemIndex;
  archive << m.runIteration;

  archive << m.randomSeed;
  archive << m.random;
  archive << m.fractionalMoleculeSystem;

  archive << m.systems;
  archive << m.results;

  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex

  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, Minimization& m)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > m.versionNumber)
  {
    const std::source_location& location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'Minimization' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> m.numberOfPreInitializationCycles;
  archive >> m.numberOfInitializationCycles;
  archive >> m.numberOfEquilibrationCycles;

  archive >> m.printEvery;
  archive >> m.writeBinaryRestartEvery;
  archive >> m.rescaleWangLandauEvery;
  archive >> m.optimizeMCMovesEvery;

  archive >> m.currentCycle;
  archive >> m.absoluteCurrentCycle;
  archive >> m.simulationStage;
  archive >> m.runSystemIndex;
  archive >> m.runIteration;

  archive >> m.randomSeed;
  archive >> m.random;
  archive >> m.fractionalMoleculeSystem;

  archive.readObjectVector(m.systems, [](auto& input, System& system) { System::readArchive(input, system, true); });
  archive >> m.results;

  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("Minimization: Error in binary restart\n"));
  }

  return archive;
}
