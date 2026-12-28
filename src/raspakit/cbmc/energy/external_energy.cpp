module;
#include <cstdio>

#include "../../raspa27_profile.hpp"
#ifdef RASPA_MBX_GPU_CBMC
#include "trial_pairs.h"
#endif

#ifdef BUILD_MBX
#include <cstddef>
extern "C" int raspa_cbmc_trial_workers(std::size_t, void *, void (*)(void *, std::size_t));
#endif

module cbmc_external_energy;

import std;

import atom;
import finite_value;
import pseudo_atom;
import running_energy;
import framework;
import component;
import double3;
import double4;
import forcefield;
#ifdef RASPA_MBX_GPU_CBMC
import vdwparameters;
import units;
#endif
import simulationbox;
import threadpool;
import interpolation_energy_grid;
import interactions_external_field;
import interactions_pair_kernel;
import potential_pair_derivatives;
import potential_pair_vdw;
import potential_pair_coulomb;
import mc_cell_list;
import interactions_neighbourhood;
import interactions_framework_molecule;
import cbmc_grow_context;
import cbmc_results;

// ---------------------------------------------------------------------------------------------------
// Blocking pockets.
// ---------------------------------------------------------------------------------------------------

bool CBMC::insideBlockedPockets(const std::optional<Framework> &framework, const Component &component,
                                std::span<const Atom> molecule_atoms)
{
  if (framework.has_value() && !component.blockingPockets.empty())
  {
    // the shortest image of the unit cell, also beyond half its perpendicular width: the pockets are found with
    // the Wigner-Seitz reduction of a skewed cell (BlockingPockets::compute), and tested with the rounded
    // fractional coordinates alone a sphere wider than that let insertions into the part it covers across the cell
    const double rangeSquared = framework->simulationBox.minimumImageRangeSquared();
    for (std::size_t i = 0; i != component.blockingPockets.size(); ++i)
    {
      double radius_squared = component.blockingPockets[i].w * component.blockingPockets[i].w;
      double3 pos =
          framework->simulationBox.cell *
          double3(component.blockingPockets[i].x, component.blockingPockets[i].y, component.blockingPockets[i].z);
      for (const Atom &atom : molecule_atoms)
      {
        double3 dr = atom.position - pos;

        // compute the periodic boundary conditions with the single unit cell of the framework
        const double rr = framework->simulationBox.shortestImageDistanceSquared(dr, rangeSquared);

        // A decoupled molecule is an ideal-gas molecule and has the whole volume: the excess chemical potential is
        // measured from it. Above lambda = 0 the pocket has its full radius. With a radius that grows with lambda a
        // molecule can settle in a pocket that is still small, and the free energy of the growing pocket is in none
        // of the averages of dU/dlambda; now it is all in the first step (PropertyLambdaProbabilityHistogram).
        if (atom.scalingVDW > 0.0 && rr < radius_squared)
        {
          return true;
        }
      }
    }
  }
  return false;
}

// ---------------------------------------------------------------------------------------------------
// External field.
// ---------------------------------------------------------------------------------------------------

[[nodiscard]] std::optional<RunningEnergy> CBMC::computeExternalFieldEnergy(
    bool hasExternalField, const ForceField &forceField, const SimulationBox &simulationBox,
    const std::optional<InterpolationEnergyGrid> &externalFieldInterpolationGrid, [[maybe_unused]] double cutOffVDW,
    [[maybe_unused]] double cutOffCoulomb, std::span<const Atom> atoms) noexcept
{
  RunningEnergy energySum{};

  if (!hasExternalField) return energySum;

  const double4 externalFieldGeometryParameters = forceField.externalFieldGeometryParameters;

  // A confining geometry (cylinder / rectangle along an axis) contributes zero energy inside and an
  // overlap outside: the distance of 'posA' to the axis through the cell centre along 'axisDirection'.
  const auto insideCylinder = [&](const double3 &posA, const double3 &axisBegin, const double3 &axisEnd)
  {
    const double3 v = (axisEnd - axisBegin).normalized();
    const double3 w = double3::cross(posA - axisBegin, v);
    return w.length_squared() < externalFieldGeometryParameters.x * externalFieldGeometryParameters.x;
  };
  // 'first' and 'second' index the two transverse directions (0 = x, 1 = y, 2 = z) compared against the
  // half-widths in 'externalFieldGeometryParameters.x' and '.y'; the same cyclic choice as in
  // Interactions::computeExternalFieldEnergy: (y, z) along x, (z, x) along y, (x, y) along z. One function for
  // both, so that the growth and the total energy keep the same channel in a cell that is not orthorhombic.
  const auto insideRectangle = [&](const double3 &posA, const double3 &axisBegin, const double3 &axisEnd,
                                   std::size_t first, std::size_t second)
  {
    return Interactions::insideRectangularChannel(posA, axisBegin, axisEnd, first, second,
                                                  externalFieldGeometryParameters.x,
                                                  externalFieldGeometryParameters.y);
  };

  for (const Atom &atom : atoms)
  {
    const std::uint8_t groupIdA = atom.groupId;
    const double scalingVDWA = atom.scalingVDW;
    const double3 posA = atom.position;

    // The field couples through the VDW scaling, U = scalingVDW * U_ext with dU/d(scalingVDW) = U_ext, and a
    // decoupled atom feels neither the field nor the confining geometry (see Interactions::computeExternalFieldEnergy).
    if (scalingVDWA == 0.0) continue;

    // 'dUdlambda' collects the unscaled field U_ext; the scaled energy is formed after the switch
    Potentials::PairDerivatives<0> energyFactor{0.0, 0.0};

    // an analytic surface is no periodic field: beyond the cell of its grid it is evaluated itself
    if (externalFieldInterpolationGrid.has_value() && externalFieldInterpolationGrid->covers(posA))
    {
      energyFactor.dUdlambda = externalFieldInterpolationGrid->interpolate(posA);
    }
    else
    {
      energyFactor.dUdlambda = Interactions::analyticExternalFieldEnergy(forceField, posA);
      // the confining geometry is periodic: test the position wrapped into the unit cell (as the interpolation
      // grid does), not the unwrapped one against the channel of the home cell
      const double3 wrappedA = simulationBox.cell * double3::fract(simulationBox.inverseCell * posA);
      switch (forceField.potentialEnergySurfaceType)
      {
        case ForceField::PotentialEnergySurfaceType::None:
          break;
        case ForceField::PotentialEnergySurfaceType::GridFile:
          // A nonperiodic file has no continuation outside its interpolation domain.
          return std::nullopt;
        case ForceField::PotentialEnergySurfaceType::CylinderX:
          if (!insideCylinder(wrappedA, simulationBox.cell * double3{0.0, 0.5, 0.5},
                              simulationBox.cell * double3{1.0, 0.5, 0.5}))
            return std::nullopt;
          break;
        case ForceField::PotentialEnergySurfaceType::CylinderY:
          if (!insideCylinder(wrappedA, simulationBox.cell * double3{0.5, 0.0, 0.5},
                              simulationBox.cell * double3{0.5, 1.0, 0.5}))
            return std::nullopt;
          break;
        case ForceField::PotentialEnergySurfaceType::CylinderZ:
          if (!insideCylinder(wrappedA, simulationBox.cell * double3{0.5, 0.5, 0.0},
                              simulationBox.cell * double3{0.5, 0.5, 1.0}))
            return std::nullopt;
          break;
        case ForceField::PotentialEnergySurfaceType::RectangleX:
          if (!insideRectangle(wrappedA, simulationBox.cell * double3{0.0, 0.5, 0.5},
                               simulationBox.cell * double3{1.0, 0.5, 0.5}, 1, 2))
            return std::nullopt;
          break;
        case ForceField::PotentialEnergySurfaceType::RectangleY:
          if (!insideRectangle(wrappedA, simulationBox.cell * double3{0.5, 0.0, 0.5},
                               simulationBox.cell * double3{0.5, 1.0, 0.5}, 2, 0))
            return std::nullopt;
          break;
        case ForceField::PotentialEnergySurfaceType::RectangleZ:
          if (!insideRectangle(wrappedA, simulationBox.cell * double3{0.5, 0.5, 0.0},
                               simulationBox.cell * double3{0.5, 0.5, 1.0}, 0, 1))
            return std::nullopt;
          break;
        default:
          break;
      }
    }
    energyFactor.energy = scalingVDWA * energyFactor.dUdlambda;
    energySum.externalFieldVDW += energyFactor.energy;
    energySum.addDudlambdaVDW(groupIdA, 0, 1.0, 1.0, energyFactor.dUdlambda);
  }

  return energySum;
}

// ---------------------------------------------------------------------------------------------------
// Framework-molecule.
// ---------------------------------------------------------------------------------------------------

namespace
{
/// Adds one framework-molecule pair to 'energySum'. False on a hard overlap (the VDW energy exceeds
/// 'energyOverlapCriteria'), in which case 'energySum' is meaningless and the caller abandons the trial.
bool accumulateFrameworkPair(const ForceField &forceField, const SimulationBox &simulationBox,
                             const Atom &frameworkAtom, const Atom &atom, double cutOffVDWSquared,
                             double cutOffChargeSquared, RunningEnergy &energySum)
{
  bool overlap = false;
  Interactions::evaluatePair<0>(
      forceField, simulationBox, frameworkAtom, atom, cutOffVDWSquared, cutOffChargeSquared, forceField.useCharge,
      [&](const Potentials::PairDerivatives<0> &factors, const double3 &dr)
      {
        if (factors.energy > forceField.energyOverlapCriteria)
        {
          overlap = true;
          return;
        }
        energySum.frameworkMoleculeVDW += factors.energy;
        if (!forceField.logMorseSite.empty())
          Interactions::recordFrameworkPair(energySum, forceField, frameworkAtom.type, atom.type,
                                            double3::dot(dr, dr), factors.energy);
        energySum.addDudlambdaVDW(frameworkAtom.groupId, atom.groupId, frameworkAtom.scalingVDW, atom.scalingVDW,
                                  factors.dUdlambda);
      },
      [&](const Potentials::PairDerivatives<0> &factors, const double3 &)
      {
        if (overlap) return;
        energySum.frameworkMoleculeCharge += factors.energy;
        energySum.addDudlambdaCharge(frameworkAtom.groupId, atom.groupId, frameworkAtom.scalingCoulomb,
                                     atom.scalingCoulomb, factors.dUdlambda);
      });
  return !overlap;
}

/// Whether a trial atom reads its framework energy from an interpolation grid: one exists for its type, the atom
/// is fully coupled (the grids hold the unscaled energies), and, with charges on, the charge method is Ewald, whose
/// real-space part the Coulomb grid tabulates. The same rule as the full evaluation and the moves
/// (Interactions::computeFrameworkMoleculeEnergy); under another charge method with charges on no grid is built
/// (System::createFrameworkInterpolationGrids).
inline bool readsGrid(const ForceField& forceField,
                      const std::vector<std::optional<InterpolationEnergyGrid>>& interpolationGrids,
                      const std::optional<Framework>& framework, const Atom& atom)
{
  // a grid holds the framework as it was built: with mobile framework atoms the pairs are evaluated, as everywhere
  if (framework.has_value() && framework->hasMobileAtoms()) return false;
  // and, with charges on, the Coulomb grid (the last entry): read with the Van der Waals grid alone, its missing value
  // threw inside this noexcept evaluation (as in Interactions::computeFrameworkMoleculeEnergy, a pseudo-atom grid
  // never stands in the last entry)
  const std::size_t type = static_cast<std::size_t>(atom.type);
  // (the charge method matters only with charges on: without them the Van der Waals grid is the whole interaction)
  return type + 1 < interpolationGrids.size() && interpolationGrids[type].has_value() && atom.isFullyCoupled() &&
         (!forceField.useCharge ||
          (forceField.chargeMethod == ForceField::ChargeMethod::Ewald && interpolationGrids.back().has_value()));
}

/// The energy of one trial atom from its interpolation grid (VDW, and the Coulomb grid when charges
/// are on); false when the grid energy signals an overlap.
bool accumulateGridEnergy(const ForceField &forceField,
                          const std::vector<std::optional<InterpolationEnergyGrid>> &interpolationGrids,
                          const Atom &atom, RunningEnergy &energySum)
{
  const std::size_t type = static_cast<std::size_t>(atom.type);
  if (forceField.useCharge)
  {
    // both grids in one pass: the position is located once and the two memory fetches overlap
    const auto [energyVDW, energyCoulomb] =
        interpolationGrids[type]->interpolate(interpolationGrids.back().value(), atom.position);
    if (energyVDW > forceField.energyOverlapCriteria) return false;
    energySum.frameworkMoleculeVDW += energyVDW;
    energySum.frameworkMoleculeCharge += atom.charge * energyCoulomb;
    return true;
  }
  const double energy = interpolationGrids[type]->interpolate(atom.position);
  if (energy > forceField.energyOverlapCriteria) return false;
  energySum.frameworkMoleculeVDW += energy;
  return true;
}

/// Starts fetching the grid data of every trial atom that reads a grid, so the evaluations that follow find it in
/// the cache instead of each waiting for memory in turn.
void prefetchGridEnergies(const ForceField& forceField,
                          const std::vector<std::optional<InterpolationEnergyGrid>>& interpolationGrids,
                          const std::optional<Framework>& framework, std::span<const Atom> atoms)
{
  for (const Atom& atom : atoms)
  {
    if (!readsGrid(forceField, interpolationGrids, framework, atom)) continue;
    interpolationGrids[static_cast<std::size_t>(atom.type)]->prefetch(atom.position);
    if (forceField.useCharge) interpolationGrids.back()->prefetch(atom.position);
  }
}

[[nodiscard]] std::optional<RunningEnergy> computeFrameworkSerial(
    const ForceField& forceField, const SimulationBox& simulationBox,
    const std::vector<std::optional<InterpolationEnergyGrid>>& interpolationGrids,
    const std::optional<Framework>& framework, std::span<const Atom> frameworkAtoms, double cutOffVDW,
    double cutOffCoulomb, std::span<const Atom> atoms) noexcept
{
  const double cutOffVDWSquared = cutOffVDW * cutOffVDW;
  const double cutOffChargeSquared = cutOffCoulomb * cutOffCoulomb;

  RunningEnergy energySum;
  prefetchGridEnergies(forceField, interpolationGrids, framework, atoms);
  for (const Atom &atom : atoms)
  {
    if (readsGrid(forceField, interpolationGrids, framework, atom))
    {
      if (!accumulateGridEnergy(forceField, interpolationGrids, atom, energySum)) return std::nullopt;
      continue;
    }

    for (const Atom &frameworkAtom : frameworkAtoms)
    {
      if (!accumulateFrameworkPair(forceField, simulationBox, frameworkAtom, atom, cutOffVDWSquared,
                                   cutOffChargeSquared, energySum))
      {
        return std::nullopt;
      }
    }
  }
  return energySum;
}

// Thread-pool variant: the framework atoms are split into blocks, one per helper thread plus the
// calling thread; an overlap in any block cancels the others. Grids are not used here.
[[nodiscard]] std::optional<RunningEnergy> computeFrameworkThreaded(const ForceField &forceField,
                                                                    const SimulationBox &simulationBox,
                                                                    std::span<const Atom> frameworkAtoms,
                                                                    double cutOffVDW, double cutOffCoulomb,
                                                                    std::span<const Atom> atoms) noexcept
{
  std::atomic_flag cancel;

  auto &pool = ThreadPool::ThreadPool<ThreadPool::details::default_function_type, std::jthread>::instance();
  const std::size_t numberOfHelperThreads = pool.getThreadCount();

  std::vector<std::future<RunningEnergy>> threads(numberOfHelperThreads);
  const std::size_t blockSize = frameworkAtoms.size() / (numberOfHelperThreads + 1);

  auto task = [cutOffVDW, cutOffCoulomb, atoms, &cancel, &forceField, &simulationBox](
                  std::span<const Atom>::iterator begin, std::span<const Atom>::iterator end) -> RunningEnergy
  {
    const double cutOffVDWSquared = cutOffVDW * cutOffVDW;
    const double cutOffChargeSquared = cutOffCoulomb * cutOffCoulomb;

    RunningEnergy energySum;
    for (std::span<const Atom>::iterator it = begin; it != end; ++it)
    {
      if (cancel.test()) return energySum;
      for (const Atom &atom : atoms)
      {
        if (!accumulateFrameworkPair(forceField, simulationBox, *it, atom, cutOffVDWSquared, cutOffChargeSquared,
                                     energySum))
        {
          cancel.test_and_set();
          return energySum;
        }
      }
    }
    return energySum;
  };

  std::span<const Atom>::iterator blockStart = frameworkAtoms.begin();
  for (std::size_t i = 0; i != numberOfHelperThreads; ++i)
  {
    std::span<const Atom>::iterator blockEnd = blockStart;
    std::advance(blockEnd, blockSize);
    threads[i] = pool.enqueue(task, blockStart, blockEnd);
    blockStart = blockEnd;
  }
  RunningEnergy energy = task(blockStart, frameworkAtoms.end());

  for (std::size_t i = 0; i != numberOfHelperThreads; ++i)
  {
    energy += threads[i].get();
  }
  if (cancel.test()) return std::nullopt;

  return energy;
}
}  // namespace

[[nodiscard]] std::optional<RunningEnergy> CBMC::computeFrameworkMoleculeEnergy(
    const ForceField& forceField, const SimulationBox& simulationBox,
    const std::vector<std::optional<InterpolationEnergyGrid>>& interpolationGrids,
    const std::optional<Framework>& framework, std::span<const Atom> frameworkAtoms, double cutOffVDW,
    double cutOffCoulomb, std::span<const Atom> atoms) noexcept
{
  // No framework, no framework energy. Checked before the grids are touched, so an isolated-molecule
  // context ('System::makeIdealGasGrowContext') may pass an empty grid vector.
  if (frameworkAtoms.empty()) return RunningEnergy{};

  auto &pool = ThreadPool::ThreadPool<ThreadPool::details::default_function_type, std::jthread>::instance();
  switch (pool.getThreadingType())
  {
    default:
    case ThreadPool::ThreadingType::Serial:
      return computeFrameworkSerial(forceField, simulationBox, interpolationGrids, framework, frameworkAtoms, cutOffVDW,
                                    cutOffCoulomb, atoms);
    case ThreadPool::ThreadingType::ThreadPool:
    {
      // The threaded kernel evaluates framework pairs only. An atom that reads its energy from an interpolation
      // grid (one exists for its type and the atom is fully coupled) has to get the grid value, as in the full
      // evaluation and in the moves; dispatching it to the pair kernel, as was done, gave CBMC a different
      // framework energy than the rest of the code under the thread pool, and the running energies drifted.
      const bool anyGridAtom = std::ranges::any_of(
          atoms, [&](const Atom& atom) { return readsGrid(forceField, interpolationGrids, framework, atom); });
      if (anyGridAtom)
      {
        return computeFrameworkSerial(forceField, simulationBox, interpolationGrids, framework, frameworkAtoms,
                                      cutOffVDW, cutOffCoulomb, atoms);
      }
      return computeFrameworkThreaded(forceField, simulationBox, frameworkAtoms, cutOffVDW, cutOffCoulomb, atoms);
    }
  }
}

namespace
{
inline bool readsFrameworkGrid(const CBMC::GrowContext& context, const Atom& atom)
{
  return readsGrid(context.forceField, context.interpolationGrids, context.framework, atom);
}

/// The trial atoms of the sets that are evaluated by framework pairs (not from a grid), in 'pairAtoms'; false
/// when the batch needs no framework pairs at all.
bool frameworkPairAtoms(const CBMC::GrowContext& context, std::span<const std::span<const Atom>> trialSets,
                        std::vector<Atom>& pairAtoms)
{
  pairAtoms.clear();
  if (!context.frameworkCellList || context.frameworkAtoms.empty()) return false;
  for (std::span<const Atom> set : trialSets)
  {
    for (const Atom& atom : set)
    {
      if (!readsFrameworkGrid(context, atom)) pairAtoms.push_back(atom);
    }
  }
  return !pairAtoms.empty();
}

inline double frameworkGatherCutOff(const CBMC::GrowContext& context)
{
  // gathered at the full cut-offs, so the dual cut-off correction is covered as well
  return std::max(context.forceField.cutOffFrameworkVDW,
                  context.forceField.useCharge ? context.forceField.cutOffCoulomb : 0.0);
}
}  // namespace

[[nodiscard]] std::optional<RunningEnergy> CBMC::computeFrameworkMoleculeEnergy(const GrowContext& context,
                                                                                std::span<const Atom> atoms) noexcept
{
  if (context.frameworkAtoms.empty()) return RunningEnergy{};
  if (!context.frameworkCellList)
  {
    return computeFrameworkMoleculeEnergy(context.forceField, context.simulationBox, context.interpolationGrids,
                                          context.framework, context.frameworkAtoms, context.cutOffFrameworkVDW,
                                          context.cutOffCoulomb, atoms);
  }

  // the atoms with a grid are settled here, the others by pairs against the gathered framework atoms
  RunningEnergy energySum{};
  thread_local std::vector<Atom> pairAtoms{};
  pairAtoms.clear();
  prefetchGridEnergies(context.forceField, context.interpolationGrids, context.framework, atoms);
  for (const Atom& atom : atoms)
  {
    if (!readsFrameworkGrid(context, atom))
    {
      pairAtoms.push_back(atom);
      continue;
    }
    if (!accumulateGridEnergy(context.forceField, context.interpolationGrids, atom, energySum)) return std::nullopt;
  }
  if (pairAtoms.empty()) return energySum;

  std::optional<RunningEnergy> pairEnergy;
  if (context.frameworkNeighbourhood &&
      context.frameworkNeighbourhood->covers(pairAtoms, context.cutOffFrameworkVDW, context.cutOffCoulomb,
                                             context.forceField.useCharge))
  {
    pairEnergy = Interactions::computeNeighbourhoodEnergy(context.forceField, context.simulationBox,
                                                          *context.frameworkNeighbourhood, pairAtoms,
                                                          context.cutOffFrameworkVDW, context.cutOffCoulomb, 1.0, true);
  }
  else
  {
    // a one-off gather around this set; a single atom with no usable list is cheaper by the direct loop
    const MCCellList& list = *context.frameworkCellList;
    const bool usableList = list.enabled && list.valid && list.numberOfAtoms == context.frameworkAtoms.size();
    if (!usableList && pairAtoms.size() < 2)
    {
      pairEnergy = computeFrameworkSerial(context.forceField, context.simulationBox, context.interpolationGrids,
                                          context.framework, context.frameworkAtoms, context.cutOffFrameworkVDW,
                                          context.cutOffCoulomb, pairAtoms);
    }
    else if (pairAtoms.size() == 1)
    {
      // a lone trial atom (a first bead): straight out of the cells, without the gather
      pairEnergy = Interactions::computeCellListAtomEnergy(
          context.forceField, context.simulationBox, list, pairAtoms[0], context.cutOffFrameworkVDW,
          context.cutOffCoulomb, 1.0, true, std::nullopt, Interactions::Neighbourhood::Background::Framework);
    }
    else
    {
      thread_local Interactions::Neighbourhood scratch{};
      const auto [centre, radius] = Interactions::Neighbourhood::boundingSphere(pairAtoms);
      scratch.gatherFramework(context.simulationBox, usableList ? &list : nullptr, context.frameworkAtoms, centre,
                              radius, frameworkGatherCutOff(context));
      pairEnergy =
          Interactions::computeNeighbourhoodEnergy(context.forceField, context.simulationBox, scratch, pairAtoms,
                                                   context.cutOffFrameworkVDW, context.cutOffCoulomb, 1.0, true);
    }
  }
  if (!pairEnergy.has_value()) return std::nullopt;
  return energySum + pairEnergy.value();
}

bool CBMC::gatherFrameworkNeighbourhood(const GrowContext& context, Interactions::Neighbourhood& neighbourhood,
                                        std::span<const std::span<const Atom>> trialSets, double extraRadius) noexcept
{
  thread_local std::vector<Atom> pairAtoms{};
  if (!frameworkPairAtoms(context, trialSets, pairAtoms)) return false;
  const auto [centre, radius] = Interactions::Neighbourhood::boundingSphere(pairAtoms);
  neighbourhood.gatherFramework(context.simulationBox, context.frameworkCellList, context.frameworkAtoms, centre,
                                radius + extraRadius, frameworkGatherCutOff(context));
  return true;
}

// ---------------------------------------------------------------------------------------------------
// Inter-molecular.
// ---------------------------------------------------------------------------------------------------

[[nodiscard]] std::optional<RunningEnergy> CBMC::computeInterMolecularEnergy(
    const ForceField &forceField, const SimulationBox &simulationBox, std::span<const Atom> moleculeAtoms,
    double cutOffVDW, double cutOffCoulomb, std::span<const Atom> atoms,
    std::optional<std::size_t> skipBackgroundMolecule, std::span<const OverlapExemption> overlapExempt) noexcept
{
  const bool useCharge = forceField.useCharge;
  const double overlapCriteria = forceField.energyOverlapCriteria;
  const double cutOffVDWSquared = cutOffVDW * cutOffVDW;
  const double cutOffChargeSquared = cutOffCoulomb * cutOffCoulomb;

  // only consulted on a pair above the criterion, so the exemptions cost nothing on the usual path; an exempt
  // pair above it is left out of the energy (its energy is then left out of the link's exclusion as well: a
  // difference of two huge numbers would be noise)
  auto exempt = [&](const Atom &backgroundAtom, const Atom &atom)
  {
    const std::size_t backgroundIndex = static_cast<std::size_t>(&backgroundAtom - moleculeAtoms.data());
    const std::size_t trialIndex = static_cast<std::size_t>(&atom - atoms.data());
    return std::ranges::any_of(overlapExempt,
                               [&](const OverlapExemption &exemption)
                               { return exemption.trialAtom == trialIndex && exemption.backgroundAtom == backgroundIndex; });
  };

  RunningEnergy energySum;
  bool overlap = false;

  for (const Atom &backgroundAtom : moleculeAtoms)
  {
    const std::size_t backgroundMolecule = static_cast<std::size_t>(backgroundAtom.moleculeId);
    if (skipBackgroundMolecule == backgroundMolecule) continue;

    for (const Atom &atom : atoms)
    {
      // Atoms of the same molecule never interact (a molecule regrown under its own id).
      if (backgroundMolecule == static_cast<std::size_t>(atom.moleculeId)) continue;

      bool leftOut = false;
      Interactions::evaluatePair<0>(
          forceField, simulationBox, backgroundAtom, atom, cutOffVDWSquared, cutOffChargeSquared, useCharge,
          [&](const Potentials::PairDerivatives<0> &factors, const double3 &)
          {
            if (factors.energy > overlapCriteria)
            {
              if (exempt(backgroundAtom, atom))
              {
                leftOut = true;
                return;
              }
              overlap = true;
              return;
            }
            energySum.moleculeMoleculeVDW += factors.energy;
            energySum.addDudlambdaVDW(backgroundAtom.groupId, atom.groupId, backgroundAtom.scalingVDW, atom.scalingVDW,
                                      factors.dUdlambda);
          },
          [&](const Potentials::PairDerivatives<0> &factors, const double3 &)
          {
            if (overlap || leftOut) return;
            energySum.moleculeMoleculeCharge += factors.energy;
            energySum.addDudlambdaCharge(backgroundAtom.groupId, atom.groupId, backgroundAtom.scalingCoulomb,
                                         atom.scalingCoulomb, factors.dUdlambda);
          });
      if (overlap) return std::nullopt;
    }
  }

  return energySum;
}

[[nodiscard]] std::optional<RunningEnergy> CBMC::computeInterMolecularEnergy(
    const ForceField &forceField, const SimulationBox &simulationBox, const MCCellList &cellList,
    std::span<const Atom> moleculeAtoms, double cutOffVDW, double cutOffCoulomb, std::span<const Atom> atoms,
    std::optional<std::size_t> skipBackgroundMolecule) noexcept
{
  if (atoms.empty()) return RunningEnergy{};

  // A one-off neighbourhood of this trial set: the background within the cut-off of its bounding sphere,
  // gathered through the cells when the list is usable and by a pass over all atoms otherwise, into the
  // thread's scratch buffer and evaluated with the dense kernel. The pass over all atoms only pays off when
  // it is amortised over several trial atoms: a single atom (a first bead) is cheaper by the direct loop.
  const bool usableList = cellList.enabled && cellList.valid && cellList.numberOfAtoms == moleculeAtoms.size();
  if (!usableList && atoms.size() < 2)
  {
    return computeInterMolecularEnergy(forceField, simulationBox, moleculeAtoms, cutOffVDW, cutOffCoulomb, atoms,
                                       skipBackgroundMolecule);
  }
  const std::optional<std::uint32_t> skipped =
      skipBackgroundMolecule.has_value() ? std::optional{static_cast<std::uint32_t>(skipBackgroundMolecule.value())}
                                         : std::nullopt;
  if (atoms.size() == 1)
  {
    // a lone trial atom (a first bead): straight out of the cells, without the gather
    return Interactions::computeCellListAtomEnergy(forceField, simulationBox, cellList, atoms[0], cutOffVDW,
                                                   cutOffCoulomb, 1.0, true, skipped,
                                                   Interactions::Neighbourhood::Background::Molecules);
  }
  thread_local Interactions::Neighbourhood scratch{};
  const auto [centre, radius] = Interactions::Neighbourhood::boundingSphere(atoms);
  scratch.gather(simulationBox, usableList ? &cellList : nullptr, moleculeAtoms, centre, radius,
                 std::max(cutOffVDW, forceField.useCharge ? cutOffCoulomb : 0.0), skipped);

  return Interactions::computeNeighbourhoodEnergy(forceField, simulationBox, scratch, atoms, cutOffVDW, cutOffCoulomb,
                                                  1.0, true);
}

[[nodiscard]] std::optional<RunningEnergy> CBMC::computeInterMolecularEnergy(
    const ForceField& forceField, const SimulationBox& simulationBox, const Interactions::Neighbourhood& neighbourhood,
    double cutOffVDW, double cutOffCoulomb, std::span<const Atom> atoms) noexcept
{
  return Interactions::computeNeighbourhoodEnergy(forceField, simulationBox, neighbourhood, atoms, cutOffVDW,
                                                  cutOffCoulomb, 1.0, true);
}

void CBMC::gatherNeighbourhood(const GrowContext& context, Interactions::Neighbourhood& neighbourhood,
                               std::span<const std::span<const Atom>> trialSets, double extraRadius) noexcept
{
  const auto [centre, baseRadius] = Interactions::Neighbourhood::boundingSphere(trialSets);
  const double radius = baseRadius + extraRadius;
  const std::optional<std::uint32_t> skipped =
      context.skipBackgroundMolecule.has_value()
          ? std::optional{static_cast<std::uint32_t>(context.skipBackgroundMolecule.value())}
          : std::nullopt;
  // gathered at the full cut-offs, so the dual cut-off correction (which evaluates at the full and the
  // inner cut-offs) is covered as well
  const double cutOff = std::max(context.forceField.cutOffMoleculeVDW,
                                 context.forceField.useCharge ? context.forceField.cutOffCoulomb : 0.0);
  neighbourhood.gather(context.simulationBox, context.cellList, context.moleculeAtoms, centre, radius, cutOff, skipped);
}

// ---------------------------------------------------------------------------------------------------
// The combined evaluation and the dual cut-off correction.
// ---------------------------------------------------------------------------------------------------

namespace
{
// Only the rigid trial *energy* path is generic. The separate tilt geometry
// shortcut remains restricted to a carbon and two oxygens.
bool rigidTrialSites(const ForceField &ff, const Component &c) noexcept
{
  if (!c.rigid || c.atoms.empty() || c.atoms.size() > 3) return false;
  for (const auto &a : c.atoms)
    if (a.type >= ff.pseudoAtoms.size() || !ff.pseudoAtoms[a.type].atomicNumber ||
        (!ff.declaredElement.empty() && (a.type >= ff.declaredElement.size() || !ff.declaredElement[a.type])) ||
        !isFiniteValue(a.charge))
      return false;
  return true;
}
}  // namespace

bool CBMC::rigidCO2Composition(const ForceField &forceField, const Component &component) noexcept
{
  if (!component.rigid || component.atoms.size() != 3) return false;
  unsigned carbon = 0, oxygen = 0;
  for (const Atom &atom : component.atoms)
  {
    if (atom.type >= forceField.pseudoAtoms.size()) return false;
    const auto element = forceField.pseudoAtoms[atom.type].atomicNumber;
    carbon += element == 6;
    oxygen += element == 8;
  }
  return carbon == 1 && oxygen == 2;
}

bool CBMC::rigidTrialGPUCompatible(const ForceField &ff, const Component &component, const SimulationBox &box) noexcept
{
#ifdef RASPA_MBX_GPU_CBMC
  const auto n = ff.numberOfPseudoAtoms;
  if (!rigidTrialSites(ff, component) || !n || n > 256 || ff.data.size() != n * n || ff.computePolarization ||
      (ff.useCharge && ff.chargeMethod != ForceField::ChargeMethod::Ewald) ||
      (ff.truncationMethod != ForceField::TruncationMethod::Truncated &&
       ff.truncationMethod != ForceField::TruncationMethod::Shifted))
    return false;
  for (const auto &site : component.atoms)
    if (site.type >= n) return false;
  const double cutoff = std::max({ff.cutOffFrameworkVDW, ff.cutOffMoleculeVDW, ff.useCharge ? ff.cutOffCoulomb : 0.0});
  if (!(cutoff > 0 && cutoff * cutoff < box.minimumImageRangeSquared())) return false;
  // The trial kernel indexes [background type, trial type]. Unsupported
  // interactions between two *other* species do not enter this trial.
  for (const auto &site : component.atoms)
    for (std::size_t other = 0; other < n; ++other)
    {
      const auto &pair = ff(other, site.type);
      if (pair.type == VDWParameters::Type::None) continue;
      if (pair.type != VDWParameters::Type::LennardJones && pair.type != VDWParameters::Type::Morse) return false;
      if (!isFiniteValue(pair.parameters.x) || !isFiniteValue(pair.parameters.y) || !isFiniteValue(pair.shift) ||
          (pair.type == VDWParameters::Type::Morse && !isFiniteValue(pair.parameters.z)))
        return false;
    }
  return true;
#else
  return false;
#endif
}

bool CBMC::rigidCO2TrialBatchEnabled(const ForceField &forceField, const Component &component) noexcept
{
  static const bool legacyDefault = []
  {
    const char *value = std::getenv("RASPA_MBX_CBMC_TRIAL_BATCH");
    return value && std::string_view(value) == "1";
  }();
  return forceField.mbxCBMC.parallelCO2.value_or(legacyDefault) && rigidCO2Composition(forceField, component);
}

bool CBMC::rigidCO2TrialEnergyBatchEnabled(const ForceField &forceField, const Component &component) noexcept
{
#ifdef RASPA_MBX_GPU_CBMC
  if (forceField.mbxCBMC.gpuTrialEnergies && rigidTrialSites(forceField, component)) return true;
#endif
  return rigidCO2TrialBatchEnabled(forceField, component);
}

#ifdef RASPA_MBX_GPU_CBMC
#include "gpu_trial_pairs.inc"
#endif

std::optional<RunningEnergy> CBMC::gpuFrameworkDifference(const GrowContext &context, const Component &component,
                                                          std::span<const Atom> oldSites,
                                                          std::span<const Atom> newSites) noexcept
{
#ifdef RASPA_MBX_GPU_CBMC
  Raspa27Scope p27_fw_pair("framework_pair_difference");
  if (context.frameworkAtoms.empty() ||
      !rigidTrialGPUCompatible(context.forceField, component, context.simulationBox) ||
      !context.moleculeAtoms.empty() || oldSites.size() != component.atoms.size() || newSites.size() != oldSites.size())
    return {};
  const std::array<std::span<const Atom>, 2> sites{oldSites, newSites};
  GPUTrialEnergies result(2);
  if (!gpuTrialPairs(context, component, sites, result, nullptr) || !result[0] || !result[1]) return {};
  RunningEnergy diff{};
  if (std::getenv("RASPA29_FRAMEWORK_COMPARE"))
  {
    for (std::size_t i = 0; i < 2; ++i)
    {
      const auto xyz = sites[i];
      const auto empty = std::span<const Atom>{};
      const auto cpu = context.frameworkCellList
                           ? Interactions::computeFrameworkMoleculeEnergyDifference(
                                 context.forceField, context.simulationBox, context.interpolationGrids,
                                 context.framework, *context.frameworkCellList, context.frameworkAtoms, xyz, empty)
                           : Interactions::computeFrameworkMoleculeEnergyDifference(
                                 context.forceField, context.simulationBox, context.interpolationGrids,
                                 context.framework, context.frameworkAtoms, xyz, empty);
      if (!cpu)
      {
        std::fprintf(stderr, "R29_FW_CLASH %zu\n", i);
        continue;
      }
      std::fprintf(stderr, "R29_FW %s %zu %.17g %.17g %.17g %.17g\n",
                   oldSites.data() == newSites.data() ? "snapshot" : "trial", i,
                   cpu->frameworkMoleculeVDW * Units::EnergyToKCalPerMol,
                   result[i]->frameworkMoleculeVDW * Units::EnergyToKCalPerMol,
                   cpu->frameworkMoleculeCharge * Units::EnergyToKCalPerMol,
                   result[i]->frameworkMoleculeCharge * Units::EnergyToKCalPerMol);
    }
  }
  diff.frameworkMoleculeVDW = result[1]->frameworkMoleculeVDW - result[0]->frameworkMoleculeVDW;
  diff.frameworkMoleculeCharge = result[1]->frameworkMoleculeCharge - result[0]->frameworkMoleculeCharge;
  return diff;
#else
  return {};
#endif
}

std::vector<std::optional<RunningEnergy>> CBMC::rigidCO2TrialEnergies(const GrowContext &context,
                                                                      const Component &component,
                                                                      std::span<const std::span<const Atom>> sets,
                                                                      bool firstBeads, bool *oldGuestOverlap) noexcept
{
  return scoreRigidCO2TrialBatch(context, component, sets, firstBeads, oldGuestOverlap, false);
}

std::vector<std::optional<RunningEnergy>> CBMC::scoreRigidCO2TrialBatch(const GrowContext &inputContext,
                                                                        const Component &component,
                                                                        std::span<const std::span<const Atom>> sets,
                                                                        bool firstBeads, bool *oldGuestOverlap,
                                                                        bool deferredGather) noexcept
{
  Raspa27Scope p27_cbmc_scoring("cbmc_scoring");
  GrowContext context = inputContext;
  thread_local Interactions::Neighbourhood neighbours, hostNeighbours;
  const auto gather = [&]
  {
    if (!deferredGather) return;
    CBMC::gatherNeighbourhood(inputContext, neighbours, sets);
    context.neighbourhood = &neighbours;
    if (CBMC::gatherFrameworkNeighbourhood(inputContext, hostNeighbours, sets))
      context.frameworkNeighbourhood = &hostNeighbours;
    deferredGather = false;
  };
  std::vector<std::optional<RunningEnergy>> energies(sets.size());
  if (sets.empty()) return energies;
#ifdef RASPA_MBX_GPU_CBMC
  if (context.forceField.mbxCBMC.gpuTrialEnergies &&
      rigidTrialGPUCompatible(context.forceField, component, context.simulationBox) && !context.hasExternalField &&
      std::ranges::none_of(component.atoms, [&](const Atom &atom) { return readsFrameworkGrid(context, atom); }))
  {
    thread_local GPUTrialCounts counts;
    if (gpuTrialPairs(context, component, sets, energies, oldGuestOverlap))
    {
      ++counts.batches;
      counts.trials += sets.size();
      if (cbmcFlag("RASPA_MBX_VERIFY_GPU_CBMC"))
      {
        gather();
        verifyGPUTrialPairs(context, component, sets, energies, oldGuestOverlap, counts);
      }
      return energies;
    }
    ++counts.fallbacks;
    if (cbmcFlag("RASPA_MBX_VERIFY_GPU_CBMC"))
    {
      std::fprintf(stderr, "GPU CBMC verification requested, but the candidate batch fell back to CPU\n");
      std::abort();
    }
  }
#endif
  gather();
  struct Work
  {
    const GrowContext &context;
    const Component &component;
    std::span<const std::span<const Atom>> sets;
    std::span<std::optional<RunningEnergy>> energies;
    bool *oldGuestOverlap;
  } work{context, component, sets, energies, oldGuestOverlap};
  auto evaluate = [](void *data, std::size_t i)
  {
    auto &w = *static_cast<Work *>(data);
    w.energies[i] = computeExternalNonOverlappingEnergy(w.context, w.component, w.sets[i], {},
                                                        i == 0 ? w.oldGuestOverlap : nullptr);
  };
  Raspa27Scope p27_cpu("cbmc_CPU_trial_scoring");
  int workers = 1;
#ifdef BUILD_MBX
  // The thread-pool framework path already distributes a single trial across its workers.
  auto &pool = ThreadPool::ThreadPool<ThreadPool::details::default_function_type, std::jthread>::instance();
  const bool nestedFramework = !context.frameworkCellList && !context.frameworkAtoms.empty() &&
                               pool.getThreadingType() == ThreadPool::ThreadingType::ThreadPool;
  // The framework is work for the threads only where a trial atom is evaluated by its pairs: an atom that reads
  // the interpolation grid costs less than the start of the threads. (The sets are placements of one molecule.)
  const bool frameworkPairs = context.frameworkAtoms.size() >= 64 &&
                              std::ranges::any_of(sets.front(), [&context](const Atom &atom)
                                                  { return !readsFrameworkGrid(context, atom); });
  if (sets.size() >= 2 && !nestedFramework && rigidCO2TrialBatchEnabled(context.forceField, component) &&
      (frameworkPairs || context.moleculeAtoms.size() >= 64))
  {
    // lennardJonesRow lazily populates a shared cache. All placements have the same species
    // and scaling. Materialise the possible rows before the workers read the neighbourhoods.
    for (const auto *neighbours : {context.neighbourhood, context.frameworkNeighbourhood})
    {
      if (!neighbours) continue;
      for (const Atom &atom : sets.front())
      {
        if (Interactions::neighbourhoodFastKernelApplies(context.forceField, *neighbours, {&atom, 1}))
          (void)neighbours->lennardJonesRow(context.forceField, atom.type);
      }
    }
    workers = raspa_cbmc_trial_workers(sets.size(), &work, evaluate);
  }
  else
#endif
  {
    for (std::size_t i = 0; i < sets.size(); ++i) evaluate(&work, i);
  }

  static const bool report = []
  {
    const char *value = std::getenv("RASPA_MBX_CACHE_STATS");
    return value && std::string_view(value) == "1";
  }();
  if (report)
  {
    struct Counts
    {
      std::size_t first{}, grow{}, retrace{}, trials{}, parallel{};
      ~Counts()
      {
        ::fprintf(stderr, "RASPA_CO2_CBMC_BATCH first=%zu grow=%zu retrace=%zu trials=%zu parallel=%zu\n", first, grow,
                  retrace, trials, parallel);
      }
    };
    thread_local Counts counts;
    ++(firstBeads ? counts.first : oldGuestOverlap ? counts.retrace : counts.grow);
    counts.trials += sets.size();
    counts.parallel += workers > 1;
  }
  return energies;
}

[[nodiscard]] std::vector<CBMC::FirstBeadTrial> CBMC::computeExternalNonOverlappingEnergies(
    const GrowContext &context, const Component &component, std::span<const Atom> trialPositions) noexcept
{
  std::vector<CBMC::FirstBeadTrial> energies{};
  energies.reserve(trialPositions.size());

  // Each first-bead trial is a one-atom trial set. The trials are spread over the whole box, so they share
  // no local neighbourhood; when the system's cell list (molecule or framework) is not usable (a box too
  // small for one) they instead share one unshifted copy of all atoms, over which the dense kernels apply the
  // minimum image per pair -- cheaper than the atom-by-atom loop, provided the copy is amortised over several
  // trials. A context without a cell list keeps the brute-force loop.
  GrowContext shared(context);
  if (trialPositions.size() >= 2)
  {
    const bool usableList = context.cellList && context.cellList->enabled && context.cellList->valid &&
                            context.cellList->numberOfAtoms == context.moleculeAtoms.size();
    if (context.cellList && !usableList && !context.neighbourhood && !context.moleculeAtoms.empty())
    {
      thread_local Interactions::Neighbourhood all{};
      const std::optional<std::uint32_t> skipped =
          context.skipBackgroundMolecule.has_value()
              ? std::optional{static_cast<std::uint32_t>(context.skipBackgroundMolecule.value())}
              : std::nullopt;
      const double cutOff = std::max(context.forceField.cutOffMoleculeVDW,
                                     context.forceField.useCharge ? context.forceField.cutOffCoulomb : 0.0);
      all.gatherAll(context.moleculeAtoms, cutOff, skipped);
      shared.neighbourhood = &all;
    }

    const bool usableFrameworkList = context.frameworkCellList && context.frameworkCellList->enabled &&
                                     context.frameworkCellList->valid &&
                                     context.frameworkCellList->numberOfAtoms == context.frameworkAtoms.size();
    if (context.frameworkCellList && !usableFrameworkList && !context.frameworkNeighbourhood)
    {
      thread_local std::vector<Atom> pairAtoms{};
      if (frameworkPairAtoms(context, std::span<const std::span<const Atom>>(&trialPositions, 1), pairAtoms))
      {
        thread_local Interactions::Neighbourhood allFramework{};
        allFramework.gatherAllFramework(context.frameworkAtoms, frameworkGatherCutOff(context));
        shared.frameworkNeighbourhood = &allFramework;
      }
    }
  }

  // The trials are random positions in the box: their grid cells are fetched for all of them up front, so the
  // per-trial evaluations do not each wait for memory.
  if (!context.frameworkAtoms.empty())
  {
    prefetchGridEnergies(context.forceField, context.interpolationGrids, context.framework, trialPositions);
  }

  if (trialPositions.size() >= 2 && context.settings.chainScheme == ChainScheme::ConfigurationalBias &&
      context.crossLinkTethers.empty() && rigidCO2TrialEnergyBatchEnabled(context.forceField, component))
  {
    std::vector<std::span<const Atom>> sets;
    sets.reserve(trialPositions.size());
    for (const Atom &trial : trialPositions) sets.emplace_back(&trial, 1);
    const auto batch = rigidCO2TrialEnergies(shared, component, sets, true);
    for (std::size_t i = 0; i < batch.size(); ++i)
      if (batch[i]) energies.push_back({trialPositions[i], *batch[i]});
    return energies;
  }

  for (const Atom &trialPosition : trialPositions)
  {
    std::optional<RunningEnergy> energy = computeExternalNonOverlappingEnergy(shared, component, {&trialPosition, 1});
    if (!energy.has_value()) continue;
    energies.push_back({trialPosition, energy.value()});
  }
  return energies;
}

bool CBMC::exemptPairOverlaps(const GrowContext &context, std::span<const Atom> trialPositionSet,
                              std::span<const OverlapExemption> overlapExempt) noexcept
{
  const double cutOffVDWSquared = context.cutOffMoleculeVDW * context.cutOffMoleculeVDW;
  const double cutOffChargeSquared = context.cutOffCoulomb * context.cutOffCoulomb;
  for (const OverlapExemption &exemption : overlapExempt)
  {
    bool above = false;
    Interactions::evaluatePair<0>(
        context.forceField, context.simulationBox, context.moleculeAtoms[exemption.backgroundAtom],
        trialPositionSet[exemption.trialAtom], cutOffVDWSquared, cutOffChargeSquared, false,
        [&](const Potentials::PairDerivatives<0> &factors, const double3 &)
        { above = factors.energy > context.forceField.energyOverlapCriteria; },
        [](const Potentials::PairDerivatives<0> &, const double3 &) {});
    if (above) return true;
  }
  return false;
}

std::optional<RunningEnergy> CBMC::computeExternalNonOverlappingEnergy(
    const GrowContext &context, const Component &component, std::span<const Atom> trialPositionSet,
    std::span<const OverlapExemption> overlapExempt, bool *guestOverlap) noexcept
{
  if (guestOverlap) *guestOverlap = false;
  if (CBMC::insideBlockedPockets(context.framework, component, trialPositionSet))
  {
    return std::nullopt;
  }

  std::optional<RunningEnergy> externalFieldEnergy =
      CBMC::computeExternalFieldEnergy(context.hasExternalField, context.forceField, context.simulationBox,
                                       context.externalFieldInterpolationGrid, context.cutOffFrameworkVDW,
                                       context.cutOffCoulomb, trialPositionSet);
  if (!externalFieldEnergy.has_value()) return std::nullopt;

  std::optional<RunningEnergy> frameworkEnergy = CBMC::computeFrameworkMoleculeEnergy(context, trialPositionSet);
  if (!frameworkEnergy.has_value()) return std::nullopt;

  std::optional<RunningEnergy> interEnergy;
  if (context.forceField.omitInterInteractions)
  {
    // the other molecules are not part of the energy, nor of the overlaps: a grown molecule sees the framework
    // and the external field only (as the full evaluation and the single-molecule moves do)
    interEnergy = RunningEnergy{};
  }
  else if (context.neighbourhood && context.neighbourhood->covers(trialPositionSet, context.cutOffMoleculeVDW,
                                                                  context.cutOffCoulomb, context.forceField.useCharge))
  {
    interEnergy = CBMC::computeInterMolecularEnergy(context.forceField, context.simulationBox, *context.neighbourhood,
                                                    context.cutOffMoleculeVDW, context.cutOffCoulomb, trialPositionSet);
  }
  else if (context.cellList)
  {
    interEnergy = CBMC::computeInterMolecularEnergy(
        context.forceField, context.simulationBox, *context.cellList, context.moleculeAtoms, context.cutOffMoleculeVDW,
        context.cutOffCoulomb, trialPositionSet, context.skipBackgroundMolecule);
  }
  else
  {
    interEnergy = CBMC::computeInterMolecularEnergy(context.forceField, context.simulationBox, context.moleculeAtoms,
                                                    context.cutOffMoleculeVDW, context.cutOffCoulomb, trialPositionSet,
                                                    context.skipBackgroundMolecule);
  }
  if (!interEnergy.has_value())
  {
    // an overlap flagged by a pair that the caller exempts (a pair a cross-link excludes): the direct loop, with
    // the exemptions, decides; a flagged set none of whose exempt pairs is above the criterion overlaps elsewhere
    if (!overlapExempt.empty() && exemptPairOverlaps(context, trialPositionSet, overlapExempt))
    {
      interEnergy = CBMC::computeInterMolecularEnergy(context.forceField, context.simulationBox, context.moleculeAtoms,
                                                      context.cutOffMoleculeVDW, context.cutOffCoulomb, trialPositionSet,
                                                      context.skipBackgroundMolecule, overlapExempt);
    }
    if (!interEnergy.has_value())
    {
      if (guestOverlap) *guestOverlap = true;
      return std::nullopt;
    }
  }

  return externalFieldEnergy.value() + interEnergy.value() + frameworkEnergy.value();
}

std::optional<RunningEnergy> CBMC::computeDualCutOffCorrection(const GrowContext &context, const Component &component,
                                                               std::span<const Atom> trialPositionSet,
                                                               std::span<const OverlapExemption> overlapExempt,
                                                               bool *guestOverlap) noexcept
{
  // The same configuration and background evaluated at the full and at the inner cut-offs.
  const GrowContext fullCutOffContext = context.withFullCutOffs();
  const GrowContext innerCutOffContext = context.withInnerCutOffs();

  std::optional<RunningEnergy> fullCutOffEnergy =
      CBMC::computeExternalNonOverlappingEnergy(fullCutOffContext, component, trialPositionSet, overlapExempt, guestOverlap);
  if (!fullCutOffEnergy.has_value()) return std::nullopt;

  std::optional<RunningEnergy> innerCutOffEnergy =
      CBMC::computeExternalNonOverlappingEnergy(innerCutOffContext, component, trialPositionSet, overlapExempt, guestOverlap);
  if (!innerCutOffEnergy.has_value()) return std::nullopt;

  return fullCutOffEnergy.value() - innerCutOffEnergy.value();
}
