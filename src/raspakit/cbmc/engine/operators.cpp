module;
#if defined(__ELF__) && (defined(__clang__) || defined(__GNUC__))
extern "C" int raspa_gpu_co2_trial_geometry(int, const double *, const double *, const double *, double *)
    __attribute__((weak));
extern "C" int raspa_gpu_co2_trial_geometry_inline(int, const double *, const double *, const double *, double *)
    __attribute__((weak));
#else
#if defined(RASPA_MBX_HAS_CO2_TRIAL_GEOMETRY)
extern "C" int raspa_gpu_co2_trial_geometry(int, const double *, const double *, const double *, double *);
#else
inline constexpr auto raspa_gpu_co2_trial_geometry =
    static_cast<int (*)(int, const double *, const double *, const double *, double *)>(nullptr);
#endif
#if defined(RASPA_MBX_HAS_CO2_TRIAL_GEOMETRY_INLINE)
extern "C" int raspa_gpu_co2_trial_geometry_inline(int, const double *, const double *, const double *, double *);
#else
inline constexpr auto raspa_gpu_co2_trial_geometry_inline =
    static_cast<int (*)(int, const double *, const double *, const double *, double *)>(nullptr);
#endif
#endif

module cbmc_operators;

import std;

import randomnumbers;
import forcefield;
import simulationbox;
import cbmc_grow_context;
import component;
import atom;
import double3;
import double3x3;
import cbmc_external_energy;
import bond_potential;
import chiral_center;
import cbmc_util;
import cbmc_constants;
import cbmc_grow_step;
import intra_molecular_potentials;
import cbmc_torsion_selection;
import cbmc_flexible_base;
import cbmc_rigid_tilt;
import cbmc_ring_closure;
import cbmc_bridge_closure;

// The dispatch is written once, as three primitives that grow, retrace, and recoil growth share:
//
//   seedTrials(pinnedOld)   -- a seed step (no orientational reference): n independent uniformly
//                              oriented placements, or the old one pinned as trial 0 plus n-1 fresh.
//   spinTrials(base, pinOld) -- a step with a junction: one shared base conformation spun about the
//                              previous-current axis, one torsion selection per trial; on the retrace
//                              the old positions ARE the base and are pinned as spin 0 of trial 0.
//   bridgeTrials(pinOld)    -- a bridge-closure step: one independently drawn bipolar base per trial
//                              direction (an infeasible draw is a dead direction), each spun about the
//                              anchor-closure axis by a torsion selection; on the retrace the old
//                              position is trial 0. The direction's 'logTorsionWeight' carries the base
//                              weight times the spin weight.
//
// grow    = seedTrials(none)      | spinTrials(sampleBase(),   pin = false) | bridgeTrials(false)
// retrace = seedTrials(old)       | spinTrials(oldBase(),      pin = true)  | bridgeTrials(true)
// recoil  = the grow with n = 1;  the old torsion weight of recoil = the retrace with n = 1.
//
// The random-number draw order of every primitive equals that of the former per-operator ladders, so
// seeded trajectories are unchanged.
namespace
{
namespace Constants = CBMC::Constants;

// Flexible single-bond seed: a Boltzmann bond length in a uniformly random direction.
Atom placeFlexibleSeedBead(RandomNumber &random, double beta, const std::vector<Atom> &chainAtoms,
                           const CBMC::GrowStep &step)
{
  const BondPotential *bond = step.intra.bonds.empty() ? nullptr : &step.intra.bonds.front();
  double bond_length = bond ? bond->generateBondLength(random, beta) : Constants::defaultBondLength;
  double3 unit_vector = random.randomVectorOnUnitSphere();
  Atom trial_atom = chainAtoms[step.nextBeads[0]];
  trial_atom.position = chainAtoms[step.currentBead].position + bond_length * unit_vector;
  return trial_atom;
}

// Base-conformation dispatch of a step with a junction: ring closure and rigid fragments keep their
// internal Monte-Carlo samplers (no clamp weight), every flexible step draws its base from the exact
// bonded sampler.
CBMC::FlexibleBase sampleBase(RandomNumber &random, const CBMC::GrowthSettings &settings, double beta,
                              const Component &component, std::vector<Atom> &chainAtoms, const CBMC::GrowStep &step)
{
  if (step.kind == CBMC::GrowStep::Kind::CloseRing)
  {
    std::optional<std::vector<Atom>> ring =
        CBMC::generateRingConformation(random, settings, beta, component, chainAtoms, step);
    if (!ring.has_value()) return {CBMC::stepBeadPositions(chainAtoms, step), 0.0, true};
    return {std::move(ring.value()), 0.0};
  }
  if (step.rigidBody)
  {
    std::optional<std::vector<Atom>> tilt =
        CBMC::generateRigidTilt(random, settings.numberOfTrialMovesPerOpenBead, beta, component, chainAtoms, step);
    // no tilt with the declared chirality of the hinge: every direction is dead
    if (!tilt.has_value()) return {CBMC::stepBeadPositions(chainAtoms, step), 0.0, true};
    return {std::move(tilt.value()), 0.0};
  }
  return CBMC::sampleExactFlexibleBase(random, beta, component, chainAtoms, step);
}

// The old positions as the base of a retrace: they carry the clamp-excess weight a fresh draw of
// exactly these positions would have carried (one for ring and rigid steps).
// Whether the old positions of a step have the parity the growth gives every chiral centre the step decides without
// its spin: the centres of a flexible base (drawn until they hold), of a rigid tilt and of a ring conformation (kept
// by their samplers), each by the test of its sampler. No growth makes a configuration that fails it, so its retrace
// is a dead direction: taken with a weight, the reverse of a move no forward move makes was accepted (a centre of
// the wrong parity in a restart file, or inverted by a move that does not guard it).
bool oldStepParityHolds(const Component &component, const std::vector<Atom> &chainAtoms, const CBMC::GrowStep &step)
{
  if (step.kind == CBMC::GrowStep::Kind::CloseRing)
  {
    for (const ChiralCenter &center : step.ring.monitoredChiralCenters)
    {
      if (CBMC::chiralSignedVolume(center.ids, chainAtoms) * CBMC::chiralSignedVolume(center.ids, component.atoms) <
          0.0)
        return false;
    }
    // (the centres of an anchored ring with a placed atom outside its frame, tested on the conformation drawn)
    for (const ChiralCenter &center : step.ring.outsideChiralCenters)
    {
      if (CBMC::chiralSignedVolume(center.ids, chainAtoms) * CBMC::chiralSignedVolume(center.ids, component.atoms) <
          0.0)
        return false;
    }
    return true;
  }
  if (step.rigidBody)
  {
    for (const ChiralCenter &center : step.rigidTilt.chiralCenters)
    {
      if (!(CBMC::chiralSignedVolume(center.ids, chainAtoms) * CBMC::chiralSignedVolume(center.ids, component.atoms) >
            0.0))
        return false;
    }
    return true;
  }
  for (const ChiralCenter &center : step.base.determinedChiralCenters)
  {
    const double referenceSign = center.type == ChiralCenter::Chirality::R_Chiral ? 1.0 : -1.0;
    if (!(referenceSign * CBMC::chiralSignedVolume(center.ids, chainAtoms) > 0.0)) return false;
  }
  return true;
}

CBMC::FlexibleBase oldBase(double beta, const Component &component, const std::vector<Atom> &chainAtoms,
                           const CBMC::GrowStep &step)
{
  return {CBMC::stepBeadPositions(chainAtoms, step), CBMC::flexibleBaseLogClampWeight(beta, component, step, chainAtoms),
          !oldStepParityHolds(component, chainAtoms, step)};
}

// The previous-current axis of a step with a junction (a degenerate axis falls back to z). The one
// definition of the torsion-spin axis for grow, retrace, and recoil: the three must spin about the
// same axis for their torsion weights to be comparable.
double3 junctionAxis(const std::vector<Atom> &chainAtoms, const CBMC::GrowStep &step)
{
  double3 last_bond_vector =
      chainAtoms[step.previousBead.value()].position - chainAtoms[step.currentBead].position;
  if (last_bond_vector.length() < Constants::degenerateAxisLength) last_bond_vector = double3{0.0, 0.0, 1.0};
  return last_bond_vector.normalized();
}

// A flexible seed bead that carries closure guides (fixed-endpoint regrowth started from a fixed bead
// without a placed neighbour, e.g. a fixed chain end): there is no junction to spin about, so the
// guide bias is applied to the direction itself. Of m independent seed positions one is selected
// with probability g / sum g, and the trial's torsion weight is sum g / (m g_selected): the guide
// cancels exactly (the same construction as in the torsion selection), the seed is merely steered
// towards positions from which the segment can still close. With 'pinnedOld' the old position is
// candidate 0 and is the one selected (retrace).
CBMC::StepTrial guidedFlexibleSeedTrial(RandomNumber &random, const CBMC::GrowthSettings &settings, double beta,
                                        const std::vector<Atom> &chainAtoms, const CBMC::GrowStep &step,
                                        std::optional<Atom> pinnedOld)
{
  const std::size_t m = settings.numberOfTorsionTrialDirections;
  std::vector<Atom> candidates(m);
  std::vector<double> logGuides(m, 0.0);
  for (std::size_t s = 0; s != m; ++s)
  {
    candidates[s] = (pinnedOld.has_value() && s == 0) ? pinnedOld.value()
                                                      : placeFlexibleSeedBead(random, beta, chainAtoms, step);
    for (const CBMC::GrowStep::SpinSelectionData::ClosureGuide &guide : step.spin.guides)
    {
      if (!guide.table)
      {
        throw std::logic_error(std::format(
            "CBMC: seed step at bead {} carries a closure guide (bead {} -> {}) without a prepared table; "
            "call Component::prepareGrowthPlans(beta) before growing with it\n",
            step.currentBead, step.nextBeads[guide.nextBeadIndex], guide.targetBead));
      }
      logGuides[s] +=
          guide.table->logGuideAt((candidates[s].position - chainAtoms[guide.targetBead].position).length());
    }
  }

  std::size_t selected = 0;
  double logSum;
  if (pinnedOld.has_value())
  {
    const double maxLogGuide = *std::max_element(logGuides.begin(), logGuides.end());
    logSum = maxLogGuide + std::log(std::accumulate(logGuides.begin(), logGuides.end(), 0.0,
                                                    [&](const double& acc, const double& logGuide)
                                                    { return acc + std::exp(logGuide - maxLogGuide); }));
  }
  else
  {
    const CBMC::TrialSelection selection = CBMC::selectTrialPosition(random, logGuides);
    selected = selection.index;
    logSum = selection.logSum;
  }
  return {{candidates[selected]}, logSum - logGuides[selected] - std::log(static_cast<double>(m))};
}

// Seed step: no orientational reference exists yet, every orientation is equally likely and every
// torsion weight is one. With 'pinnedOld' the old orientation is trial 0 and only n-1 are generated.
//  - rigid seed: each direction an independent uniform orientation of the body about the anchor;
//  - ring seed: one internal conformation (sampled, or the old one), rigidly rotated for the others;
//  - flexible seed: a Boltzmann bond length in a uniformly random direction per direction.
std::vector<CBMC::StepTrial> seedTrials(RandomNumber &random, const CBMC::GrowthSettings &settings, double beta,
                                        const ForceField &forceField, const Component &component,
                                        std::vector<Atom> &chainAtoms, const CBMC::GrowStep &step,
                                        std::size_t numberOfTrialDirections, std::optional<std::vector<Atom>> pinnedOld)
{
  std::vector<CBMC::StepTrial> trials(numberOfTrialDirections);
  const std::size_t first = pinnedOld.has_value() ? 1 : 0;

  if (numberOfTrialDirections >= 2 && step.rigidBody && step.nextBeads.size() == 2 &&
      step.kind == CBMC::GrowStep::Kind::PlaceSeedFragment && !step.previousBead &&
      step.rigidTilt.chiralCenters.empty() && settings.chainScheme == CBMC::ChainScheme::ConfigurationalBias &&
      CBMC::rigidCO2TrialBatchEnabled(forceField, component))
  {
    // Uniform rigid tilts need just one rotation per trial. The two template atoms,
    // their body offsets and the anchor are shared across the complete orientation batch.
    const std::size_t a = step.nextBeads[0], b = step.nextBeads[1];
    const double3 origin = component.atoms[step.currentBead].position;
    const double3 da = component.atoms[a].position - origin, db = component.atoms[b].position - origin;
    const double3 anchor = chainAtoms[step.currentBead].position;
    if (pinnedOld) trials[0] = {std::move(*pinnedOld), 0.0};
    if (forceField.mbxCBMC.gpuTrialGeometry && forceField.mbxCBMC.gpuTrialEnergies)
    {
      const auto count = numberOfTrialDirections - first;
      const auto computeGeometry =
          forceField.mbxCBMC.gpuInlineRotations ? raspa_gpu_co2_trial_geometry_inline : raspa_gpu_co2_trial_geometry;
      if (!computeGeometry || count > std::size_t(std::numeric_limits<int>::max()))
        throw std::runtime_error("GPU rigid-CO2 trial geometry is unavailable");
      thread_local std::vector<double> rotations, sites;
      rotations.resize(9 * count);
      sites.resize(6 * count);
      for (std::size_t i = 0; i < count; ++i)
      {
        // Keep the uniform orientation source and its order identical for forward and reverse growth.
        const auto q = random.randomRotationMatrix();
        const std::array<double, 9> rowMajor{q.m11, q.m12, q.m13, q.m21, q.m22, q.m23, q.m31, q.m32, q.m33};
        std::copy(rowMajor.begin(), rowMajor.end(), rotations.data() + 9 * i);
      }
      const std::array<double, 3> at{anchor.x, anchor.y, anchor.z};
      const std::array<double, 6> offsets{da.x, da.y, da.z, db.x, db.y, db.z};
      if (computeGeometry(static_cast<int>(count), rotations.data(), at.data(), offsets.data(), sites.data()))
        throw std::runtime_error("GPU rigid-CO2 trial geometry evaluation failed");
      for (std::size_t i = 0; i < count; ++i)
      {
        auto &positions = trials[first + i].positions;
        positions = {chainAtoms[a], chainAtoms[b]};
        positions[0].position = {sites[6 * i], sites[6 * i + 1], sites[6 * i + 2]};
        positions[1].position = {sites[6 * i + 3], sites[6 * i + 4], sites[6 * i + 5]};
      }
      return trials;
    }
    for (std::size_t i = first; i < numberOfTrialDirections; ++i)
    {
      const double3x3 rotation = random.randomRotationMatrix();
      auto &positions = trials[i].positions;
      positions = {chainAtoms[a], chainAtoms[b]};
      positions[0].position = anchor + rotation * da;
      positions[1].position = anchor + rotation * db;
    }
    return trials;
  }

  if (step.rigidBody)
  {
    for (std::size_t i = first; i != numberOfTrialDirections; ++i)
    {
      std::optional<std::vector<Atom>> tilt =
          CBMC::generateRigidTilt(random, settings.numberOfTrialMovesPerOpenBead, beta, component, chainAtoms, step);
      trials[i] = tilt.has_value() ? CBMC::StepTrial{std::move(tilt.value()), 0.0}
                                   : CBMC::StepTrial{CBMC::stepBeadPositions(chainAtoms, step), 0.0, true};
    }
    if (pinnedOld.has_value())
    {
      trials[0] = {std::move(pinnedOld.value()), 0.0, !oldStepParityHolds(component, chainAtoms, step)};
    }
    return trials;
  }

  if (step.kind == CBMC::GrowStep::Kind::CloseRing)
  {
    // (the old conformation of a retrace is still in the chain here)
    const bool oldDead = pinnedOld.has_value() && !oldStepParityHolds(component, chainAtoms, step);
    std::optional<std::vector<Atom>> generated =
        pinnedOld.has_value() ? std::move(pinnedOld)
                              : CBMC::generateRingConformation(random, settings, beta, component, chainAtoms, step);
    if (!generated.has_value())
    {
      // no seed with the declared chirality: every direction is dead
      for (std::size_t i = 0; i != numberOfTrialDirections; ++i)
        trials[i] = {CBMC::stepBeadPositions(chainAtoms, step), 0.0, true};
      return trials;
    }
    std::vector<Atom> base = std::move(generated.value());
    const double3 anchor = chainAtoms[step.currentBead].position;
    for (std::size_t i = 1; i != numberOfTrialDirections; ++i)
    {
      trials[i] = {CBMC::randomlyOrientRing(random, base, anchor), 0.0};
    }
    trials[0] = {std::move(base), 0.0, oldDead};
    return trials;
  }

  if (!step.spin.guides.empty())
  {
    for (std::size_t i = 0; i != numberOfTrialDirections; ++i)
    {
      trials[i] = guidedFlexibleSeedTrial(random, settings, beta, chainAtoms, step,
                                          (pinnedOld.has_value() && i == 0) ? std::optional<Atom>(pinnedOld->front())
                                                                            : std::nullopt);
    }
    return trials;
  }

  for (std::size_t i = first; i != numberOfTrialDirections; ++i)
  {
    trials[i] = {{placeFlexibleSeedBead(random, beta, chainAtoms, step)}, 0.0};
  }
  if (pinnedOld.has_value()) trials[0] = {std::move(pinnedOld.value()), 0.0};
  return trials;
}

// Anchored ring closure (a ring closed from a placed rigid unit it is bonded to at a second atom, see
// 'GrowStep::RingSamplerData::placedFrame'): the ring has no orientation and no spin to choose, so the trial
// directions are independent conformations of the ring, each drawn by the internal Monte-Carlo on the bonded
// terms of the step among the unit and the ring. The bends and torsions that reach another placed atom are the
// torsion weight of the trial, exp(-beta U_outside), and a centre with such an atom of the wrong parity makes it a
// dead one (see 'GrowStep::RingSamplerData::outsidePotentials'). With 'pinOld' the old conformation is trial 0, with
// the weight of its own outside terms.
std::vector<CBMC::StepTrial> anchoredRingTrials(RandomNumber &random, const CBMC::GrowthSettings &settings, double beta,
                                                const Component &component, std::vector<Atom> &chainAtoms,
                                                const CBMC::GrowStep &step, std::size_t numberOfTrialDirections,
                                                bool pinOld)
{
  std::vector<CBMC::StepTrial> trials(numberOfTrialDirections);
  const Potentials::IntraMolecularPotentials &outside = step.ring.outsidePotentials;
  const bool weighed = !outside.bends.empty() || !outside.torsions.empty();
  // the weight of the conformation the chain holds
  const auto logOutsideWeight = [&]()
  {
    if (!weighed) return 0.0;
    return -beta * (outside.calculateBendSmallMCEnergies(chainAtoms) + outside.calculateTorsionEnergies(chainAtoms));
  };
  std::size_t first = 0;
  const std::vector<Atom> held = CBMC::stepBeadPositions(chainAtoms, step);
  if (pinOld)
  {
    trials[0] = {held, logOutsideWeight(), !oldStepParityHolds(component, chainAtoms, step)};
    first = 1;
  }
  for (std::size_t i = first; i != numberOfTrialDirections; ++i)
  {
    std::optional<std::vector<Atom>> ring =
        CBMC::generateRingConformation(random, settings, beta, component, chainAtoms, step);
    if (!ring.has_value())
    {
      trials[i] = CBMC::StepTrial{CBMC::stepBeadPositions(chainAtoms, step), 0.0, true};
      continue;
    }
    CBMC::placeStepBeads(chainAtoms, step, ring.value());
    const bool parity = step.ring.outsideChiralCenters.empty() || oldStepParityHolds(component, chainAtoms, step);
    const double logWeight = logOutsideWeight();
    trials[i] = CBMC::StepTrial{std::move(ring.value()), parity ? logWeight : 0.0, !parity};
  }
  // (the chain as it was handed over: the old beads of a retrace)
  CBMC::placeStepBeads(chainAtoms, step, held);
  return trials;
}

// Step with a junction: one shared base, one torsion spin per direction about the junction bond. The
// base's clamp-excess weight rides on every direction. With 'pinOld' the base positions themselves are
// spin 0 of trial direction 0 (the retrace's old configuration).
std::vector<CBMC::StepTrial> spinTrials(RandomNumber &random, const CBMC::GrowthSettings &settings, double beta,
                                        const ForceField &forceField, const SimulationBox &simulationBox,
                                        std::vector<Atom> &chainAtoms, const CBMC::GrowStep &step,
                                        const CBMC::FlexibleBase &base, std::size_t numberOfTrialDirections,
                                        bool pinOld)
{
  std::vector<CBMC::StepTrial> trials(numberOfTrialDirections);
  const double3 axis = junctionAxis(chainAtoms, step);

  for (std::size_t i = 0; i != numberOfTrialDirections; ++i)
  {
    const bool pinned = pinOld && i == 0;
    if (base.dead && !pinned)
    {
      trials[i] = {base.nextBeadAtoms, 0.0, true};
      continue;
    }
    CBMC::TorsionOrientation torsion = CBMC::selectTorsionOrientation(
        random, settings.numberOfTorsionTrialDirections, beta, forceField, simulationBox, chainAtoms, base.nextBeadAtoms,
        step, axis, pinned);
    trials[i] = {pinned ? base.nextBeadAtoms : std::move(torsion.positions),
                 torsion.logRosenbluthWeight + base.logClampWeight, torsion.dead || base.dead};
  }
  return trials;
}

// Bridge-closure step: every trial direction draws its own bipolar base (the two bond lengths), so a
// draw that cannot span the anchor-closure distance costs one direction, not the step, and the
// directions differ in more than their spin. Each feasible base is spun about the anchor-closure axis
// by the torsion selection (all bends but the mid bend, all torsions, and the unsampled terms are
// spin-variant here, see cbmc_step_terms); the direction's weight is base weight x spin weight. Dead
// directions are simply left out: the schemes normalise by the requested number of directions, and
// the pinned old position (retrace) is always trial 0.
std::vector<CBMC::StepTrial> bridgeTrials(RandomNumber &random, const CBMC::GrowthSettings &settings, double beta,
                                          const ForceField &forceField, const SimulationBox &simulationBox,
                                          std::vector<Atom> &chainAtoms, const CBMC::GrowStep &step,
                                          std::size_t numberOfTrialDirections, bool pinOld)
{
  std::vector<CBMC::StepTrial> trials{};
  trials.reserve(numberOfTrialDirections);
  const double3 axis = CBMC::bridgeClosureAxis(chainAtoms, step);

  std::size_t first = 0;
  if (pinOld)
  {
    const std::vector<Atom> old = CBMC::stepBeadPositions(chainAtoms, step);
    const std::optional<double> logBaseWeight = CBMC::bridgeClosureLogBaseWeight(beta, chainAtoms, step);
    CBMC::TorsionOrientation torsion = CBMC::selectTorsionOrientation(
        random, settings.numberOfTorsionTrialDirections, beta, forceField, simulationBox, chainAtoms, old, step, axis, true);
    trials.push_back(
        {old, torsion.logRosenbluthWeight + logBaseWeight.value_or(0.0), torsion.dead || !logBaseWeight.has_value()});
    first = 1;
  }

  for (std::size_t i = first; i != numberOfTrialDirections; ++i)
  {
    const std::optional<CBMC::BridgeClosureBase> base = CBMC::sampleBridgeClosureBase(random, beta, chainAtoms, step);
    if (!base.has_value()) continue;
    CBMC::TorsionOrientation torsion = CBMC::selectTorsionOrientation(
        random, settings.numberOfTorsionTrialDirections, beta, forceField, simulationBox, chainAtoms, {base->atom}, step,
        axis, false);
    if (torsion.dead) continue;  // every spin behind a chiral wall: a dead direction
    trials.push_back({std::move(torsion.positions), torsion.logRosenbluthWeight + base->logWeight});
  }
  return trials;
}
}  // namespace

bool CBMC::stepHandlesUnsampledInternalTerms(const GrowStep &step)
{
  return step.flexibleAttach || step.kind == GrowStep::Kind::CloseBridge;
}

std::vector<CBMC::StepTrial> CBMC::generateGrowTrials(RandomNumber &random, const GrowthSettings &settings, double beta,
                                                      const ForceField &forceField,
                                                      const SimulationBox &simulationBox, const Component &component, std::vector<Atom> &chainAtoms,
                                                      const GrowStep &step, std::size_t numberOfTrialDirections)
{
  if (step.kind == GrowStep::Kind::CloseBridge)
  {
    return bridgeTrials(random, settings, beta, forceField, simulationBox, chainAtoms, step, numberOfTrialDirections,
                        false);
  }
  if (step.kind == GrowStep::Kind::CloseRing && step.ring.anchored())
  {
    return anchoredRingTrials(random, settings, beta, component, chainAtoms, step, numberOfTrialDirections, false);
  }
  if (!step.previousBead.has_value())
  {
    return seedTrials(random, settings, beta, forceField, component, chainAtoms, step, numberOfTrialDirections,
                      std::nullopt);
  }
  const FlexibleBase base = sampleBase(random, settings, beta, component, chainAtoms, step);
  return spinTrials(random, settings, beta, forceField, simulationBox, chainAtoms, step, base, numberOfTrialDirections,
                    false);
}

std::vector<CBMC::StepTrial> CBMC::generateRetraceTrials(RandomNumber &random, const GrowthSettings &settings,
                                                         double beta, const ForceField &forceField,
                                                         const SimulationBox &simulationBox,
                                                         const Component &component, std::vector<Atom> &chainAtoms,
                                                         const GrowStep &step, std::size_t numberOfTrialDirections)
{
  if (step.kind == GrowStep::Kind::CloseBridge)
  {
    return bridgeTrials(random, settings, beta, forceField, simulationBox, chainAtoms, step, numberOfTrialDirections,
                        true);
  }
  if (step.kind == GrowStep::Kind::CloseRing && step.ring.anchored())
  {
    return anchoredRingTrials(random, settings, beta, component, chainAtoms, step, numberOfTrialDirections, true);
  }
  if (!step.previousBead.has_value())
  {
    return seedTrials(random, settings, beta, forceField, component, chainAtoms, step, numberOfTrialDirections,
                      CBMC::stepBeadPositions(chainAtoms, step));
  }
  const FlexibleBase base = oldBase(beta, component, chainAtoms, step);
  return spinTrials(random, settings, beta, forceField, simulationBox, chainAtoms, step, base, numberOfTrialDirections,
                    true);
}

CBMC::StepTrial CBMC::generateRecoilTrial(RandomNumber &random, const GrowthSettings &settings, double beta,
                                          const ForceField &forceField, const SimulationBox &simulationBox,
                                          const Component &component, std::vector<Atom> &contextAtoms,
                                          const GrowStep &step)
{
  std::vector<StepTrial> trials =
      generateGrowTrials(random, settings, beta, forceField, simulationBox, component, contextAtoms, step, 1);
  // A bridge closure whose single base draw was infeasible has no direction: report a dead trial (zero
  // weight, the current positions), which recoil growth treats as closed.
  if (trials.empty()) return {stepBeadPositions(contextAtoms, step), 0.0, true};
  return std::move(trials.front());
}

double CBMC::oldConfigurationLogTorsionWeight(RandomNumber& random, const GrowthSettings& settings, double beta,
                                              const ForceField& forceField, const SimulationBox& simulationBox,
                                              const Component& component, std::vector<Atom>& oldAtoms,
                                              const GrowStep& step)
{
  const std::vector<StepTrial> trials =
      generateRetraceTrials(random, settings, beta, forceField, simulationBox, component, oldAtoms, step, 1);
  // An existing configuration behind the wall of a chiral junction has no weight to retrace with (the chain
  // scheme refuses it as a first trial that did not survive); taken at the weight of one it was retraced as
  // if it had the declared parity. An accepted configuration can not be there: it was read in so.
  if (trials.front().dead)
  {
    throw std::runtime_error(std::format(
        "CBMC: the existing configuration of a molecule of component '{}' does not have the chirality declared "
        "for it, so it has no weight to retrace with\n",
        component.name));
  }
  return trials.front().logTorsionWeight;
}
