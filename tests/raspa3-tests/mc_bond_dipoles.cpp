#include <gtest/gtest.h>

import std;

import double3;
import atom;
import atom_dynamics;
import molecule;
import component;
import forcefield;
import framework;
import int3;
import simulationbox;
import system;
import walker_ewald_workspace;
import monte_carlo;
import randomnumbers;
import reaction;
import reactions;
import running_energy;
import mc_moves_move_types;
import mc_moves_electrostatics;
import mc_moves_acceptance;
import mc_moves_translation;
import mc_moves_volume;
import mc_moves_translation_smart_mc;
import mc_moves_rotation_smart_mc;
import mc_moves_translation_rotation_smart_mc;
import mc_moves_translation_smart_mc_all;
import mc_moves_rotation_smart_mc_all;
import mc_moves_random_translation;
import mc_moves_rotation;
import mc_moves_random_rotation;
import mc_moves_reinsertion;
import mc_moves_insertion;
import mc_moves_deletion;
import mc_moves_insertion_cbmc;
import mc_moves_deletion_cbmc;
import mc_moves_identity_change;
import mc_moves_identity_switch;
import mc_moves_gibbs_identity_change;
import mc_moves_hybridmc;
import mc_moves_parallel_tempering_swap;
import mc_moves_multi_trial_common;
import mc_moves_swap_multi_trial_cbmc;
import mc_moves_swap_cfcmc;
import mc_moves_swap_cfcmc_cbmc;
import mc_moves_reinsertion_multi_trial_cbmc;
import mc_moves_gibbs_swap_multi_trial_cbmc;
import mc_moves_statistics;
import move_statistics;
import ewald_structure_factor;
import mc_moves_probabilities;
import mc_moves_gibbs_swap_cbmc;
import mc_moves_gibbs_swap_cfcmc;
import mc_moves_gibbs_swap_cbcfcmc;
import mc_moves_gibbs_conventional_common;
import mc_moves_reaction;
import mc_moves_reaction_cfcmc;
import mc_moves_reaction_cbcfcmc;
import mc_moves_reaction_conventional_cfcmc;
import mc_moves_reaction_conventional_cbcfcmc;

namespace
{
ForceField polarizedForceField(bool reciprocal)
{
  auto ff = ForceField::makeZeoliteForceField(10.0, true, false, true);
  ff.computePolarization = true;
  ff.omitInterPolarization = false;
  ff.useEwaldGuestPolarization = reciprocal;
  for (auto& type : ff.pseudoAtoms) type.polarizability = 0.8;
  return ff;
}

void enableMutual(ForceField& ff)
{
  using P = ForceFieldSettings::Polarization;
  ff.settings.polarization = {P::Model::Mutual, P::Damping::Thole, 0.39, 1.e-11, 100};
}

// Recompute on a copy so a stale field cannot be repaired between moves.
void checkFields(const System& system, bool spectrum = false)
{
  System reference = system;
  const auto full = reference.computeTotalEnergies();
  ASSERT_NEAR(system.runningEnergies.polarization, full.polarization, 1.e-8);
  ASSERT_NEAR(system.runningEnergies.potentialEnergy(), full.potentialEnergy(), 1.e-7);
  if (spectrum)
  {
    ASSERT_EQ(reference.storedEik.size(), system.storedEik.size());
    for (std::size_t k = 0; k < system.storedEik.size(); ++k)
    {
      ASSERT_NEAR(std::abs(reference.storedEik.sum[k] - system.storedEik.sum[k]), 0.0, 1.e-9) << k;
      const auto& groups = reference.storedEik.groups(k);
      for (std::size_t g = 0; g < groups.size(); ++g)
        ASSERT_NEAR(std::abs(groups[g] - system.storedEik.groups(k)[g]), 0.0, 1.e-9) << k << " group " << g;
    }
  }
  const auto fields = reference.spanOfMoleculeElectricField();
  const auto stored = system.spanOfMoleculeElectricField();
  ASSERT_EQ(stored.size(), fields.size());
  for (std::size_t i = 0; i < fields.size(); ++i) ASSERT_NEAR((stored[i] - fields[i]).length(), 0.0, 1.e-7) << i;
}

TEST(BondDipoles, RandomizedMixtureTrialFieldsAndForces)
{
  for (const bool reciprocal : {false, true})
  {
    SCOPED_TRACE(reciprocal);
    auto ff = polarizedForceField(reciprocal);
    auto a = Component::makeCO2(ff, 0, true);
    auto b = Component::makeCO2(ff, 1, true);
    a.bondDipoles = {{0, 1, 0.19}, {1, 2, -0.07}};
    System box(ff, SimulationBox(26, 28, 30, 1.38, 1.47, 1.59), false, 300.0, 1.e4, 1.0, {}, {a, b}, {}, {2, 2}, 5);
    RandomNumber random(7143);
    const auto offset = [&] { return double3(random.uniform() - 0.5, random.uniform() - 0.5, random.uniform() - 0.5); };
    for (std::size_t m = 0; m < 4; ++m)
    {
      const auto center =
          double3(0.1 + 5.4 * static_cast<double>(m % 2), 5.4 * static_cast<double>(m / 2), 3.0) + offset();
      auto atoms = box.spanOfMolecule(m / 2, m % 2);
      for (std::size_t i = 0; i < atoms.size(); ++i)
        atoms[i].position = center + double3(0, 0, (static_cast<double>(i) - 1.0) * 1.149);
    }
    box.runningEnergies = box.computeTotalEnergies();
    for (std::size_t step = 0; step < 16; ++step)
    {
      SCOPED_TRACE(step);
      const auto id = step % 2, slot = (step / 2) % 2;
      auto old = box.spanOfMolecule(id, slot);
      const auto direction = offset();
      // Differentiate the incremental energy and compare with the independent
      // full-system force evaluation, leaving the live caches untouched.
      if (step % 4 < 2)
      {
        auto full = box;
        full.precomputeTotalGradients();
        const auto first = static_cast<std::size_t>(old.data() - box.spanOfMoleculeAtoms().data());
        // Alternate translations with rotations about the molecular centre.
        const bool rotate = step >= 8;
        const auto dynamics = full.spanOfMoleculeDynamics().subspan(first, old.size());
        double derivative = 0.0;
        for (std::size_t i = 0; i < old.size(); ++i)
        {
          const auto arm = old[i].position - old[1].position;
          const auto tangent = rotate ? double3(arm.z, 0, -arm.x) : direction;
          derivative += double3::dot(dynamics[i].gradient, tangent);
        }
        const auto displaced = [&](double h)
        {
          std::vector<Atom> atoms(old.begin(), old.end());
          for (auto& atom : atoms)
          {
            const auto arm = atom.position - old[1].position;
            if (rotate)
              atom.position = old[1].position + double3(arm.x * std::cos(h) + arm.z * std::sin(h), arm.y,
                                                        arm.z * std::cos(h) - arm.x * std::sin(h));
            else
              atom.position += h * direction;
          }
          MC_Moves::PairFieldTrial trial(box, atoms, old);
          const auto move = rotate ? Move::Types::Rotation : Move::Types::Translation;
          return trial.displacement(move, id, slot).value().potentialEnergy();
        };
        constexpr double h = 2.e-5;
        const double plus = displaced(h), minus = displaced(-h);
        EXPECT_NEAR((plus - minus) / (2 * h), derivative, 2.e-5);
      }
      auto other = box;
      auto next = other.spanOfMolecule(id, slot);
      for (auto& atom : next) atom.position += 0.25 * direction;
      other.cellListAtomsMoved(next);
      const auto exact = other.computeTotalEnergies();
      MC_Moves::PairFieldTrial trial(box, next, old);
      const auto delta = trial.displacement(Move::Types::Translation, id, slot);
      ASSERT_TRUE(delta);
      EXPECT_NEAR(delta->potentialEnergy(), (exact - box.runningEnergies).potentialEnergy(), 1.e-7);
      EXPECT_NEAR(delta->polarization, exact.polarization - box.runningEnergies.polarization, 1.e-8);
      if (random.uniform() < 0.65)
      {
        trial.accept();
        std::ranges::copy(next, old.begin());
        box.cellListAtomsMoved(old);
        box.runningEnergies += *delta;
      }
      ASSERT_NO_FATAL_FAILURE(checkFields(box));
    }
  }
}

TEST(BondDipoles, SharedFrameworkSumsDetachOnRebuild)
{
  WalkerEwaldWorkspace::FrameworkPool pool;
  EwaldStructureFactor a;
  a.beginFill(3);
  a.set(1, {1.0, -4.0}, {});
  auto b = a;
  auto other = a;
  other.set(1, {1.0, 4.0}, {});
  pool.share(a);
  pool.share(b);
  pool.share(other);
  EXPECT_EQ(a.values().data(), b.values().data());
  EXPECT_NE(a.values().data(), other.values().data());
  auto helper = b;
  EXPECT_EQ(helper.values().data(), a.values().data());
  b.beginFill(2);
  b.set(1, {5.0, 2.0}, {});
  helper.set(1, {7.0, 0.0}, {});
  EXPECT_FALSE(helper.sharedFramework());
  EXPECT_NE(helper.values().data(), a.values().data());
  helper.clear();
  EXPECT_TRUE(helper.empty());
  ASSERT_EQ(a.size(), 3uz);
  EXPECT_EQ(a.values()[1], std::complex<double>(1.0, -4.0));
  EXPECT_EQ(b.values()[1], std::complex<double>(5.0, 2.0));
}

TEST(BondDipoles, LambdaTrialCoversInlineAndLargerMolecules)
{
  MC_Moves::LambdaTrialAtoms buffer;
  for (auto count : {3uz, 8uz, 19uz, 2uz})
  {
    std::vector<Atom> atoms(count);
    for (auto& atom : atoms) atom.setScalingToFractional(0.6, 1);
    auto trial = buffer.prepare(atoms, 0.9);
    ASSERT_EQ(trial.size(), count);
    EXPECT_NE(trial.data(), atoms.data());
    for (std::size_t i = 0; i < count; ++i)
    {
      EXPECT_EQ(trial[i].groupId, atoms[i].groupId);
      EXPECT_GT(trial[i].scalingCoulomb, atoms[i].scalingCoulomb);
    }
  }
}

TEST(BondDipoles, WalkerScratchReturnsAfterRejectedFractionalTrial)
{
  auto ff = polarizedForceField(true);
  auto guest = Component::makeCO2(ff, 0, true);
  guest.bondDipoles = {{0, 1, 0.13}, {1, 2, -0.08}};
  System first(ff, SimulationBox(32, 34, 36), false, 300.0, 1.e4, 1.0, {}, {guest}, {}, {5}, 5);
  System second(ff, SimulationBox(24, 26, 28), false, 300.0, 1.e4, 1.0, {}, {guest}, {}, {2}, 5);
  for (auto& atom : first.spanOfMolecule(0, 0)) atom.setScalingToFractional(0.25, 1);
  first.runningEnergies = first.computeTotalEnergies();
  second.runningEnergies = second.computeTotalEnergies();
  const auto accepted = first.storedEik;
  ASSERT_TRUE(accepted.hasGroupSums);
  ASSERT_FALSE(second.storedEik.hasGroupSums);

  WalkerEwaldWorkspace worker;
  const std::complex<double>* allocation{};
  struct Interrupted {};
  try
  {
    WalkerEwaldWorkspace::Scope scope(worker, first);
    auto current = first.spanOfMolecule(0, 0);
    std::vector<Atom> proposed(current.begin(), current.end());
    for (auto& atom : proposed) atom.setScaling(0.85);
    MC_Moves::ElectrostaticTrial trial;
    static_cast<void>(trial.rescale(first, proposed, current));
    ASSERT_TRUE(first.trialEik.hasGroupSums);
    allocation = first.trialEik.sum.data();
    throw Interrupted{};
  }
  catch (const Interrupted&)
  {
  }
  EXPECT_TRUE(first.eik_x.empty());
  EXPECT_TRUE(first.trialEik.empty());
  EXPECT_FALSE(first.trialEik.hasGroupSums);
  EXPECT_EQ(first.storedEik, accepted);
  {
    WalkerEwaldWorkspace::Scope scope(worker, second);
    EXPECT_EQ(second.trialEik.sum.data(), allocation);
    EXPECT_FALSE(second.trialEik.hasGroupSums);
    EXPECT_NEAR(second.computeTotalEnergies().potentialEnergy(), second.runningEnergies.potentialEnergy(), 1.e-7);
  }
  EXPECT_TRUE(second.eik_xy.empty());
  EXPECT_TRUE(second.trialEik.empty());
  checkFields(first);
  checkFields(second);
}

TEST(BondDipoles, LambdaHopAfterRejectedElectrostaticTrial)
{
  for (const bool reciprocal : {false, true})
  {
    auto ff = polarizedForceField(reciprocal);
    auto guest = Component::makeCO2(ff, 0, true);
    guest.bondDipoles = {{0, 1, 0.13}, {1, 2, -0.08}};
    System box(ff, SimulationBox(26, 28, 30), false, 300.0, 1.e4, 1.0, {}, {guest}, {}, {3}, 5);
    auto current = box.spanOfMolecule(0, 0);
    for (auto& atom : current) atom.setScalingToFractional(0.12, 1);
    auto energy = box.computeTotalEnergies();
    RandomNumber random(228);
    MC_Moves::ElectrostaticTrial trial;
    for (std::size_t step = 0; step < 16; ++step)
    {
      SCOPED_TRACE(step);
      const double lambda = step == 0 ? 0.92 : step == 1 ? 0.41 : random.uniform();
      auto reference = box;
      auto proposed = reference.spanOfMolecule(0, 0);
      for (auto& atom : proposed) atom.setScaling(lambda);
      reference.cellListAtomsMoved(proposed);
      const auto exact = reference.computeTotalEnergies();
      const auto delta = trial.rescale(box, proposed, current);
      EXPECT_NEAR(delta.CoulombEnergy(), exact.CoulombEnergy() - energy.CoulombEnergy(), 1.e-7);
      EXPECT_NEAR(delta.polarization, exact.polarization - energy.polarization, 1.e-8);
      if (step % 3 == 0) continue;
      trial.accept(box);
      std::ranges::copy(proposed, current.begin());
      box.cellListAtomsMoved(current);
      energy += delta;
      const auto expected = reference.spanOfMoleculeElectricField();
      for (std::size_t i = 0; i < expected.size(); ++i)
        ASSERT_NEAR((box.spanOfMoleculeElectricField()[i] - expected[i]).length(), 0.0, 1.e-7);
      ASSERT_EQ(box.storedEik.size(), reference.storedEik.size());
      for (std::size_t k = 0; k < box.storedEik.size(); ++k)
        ASSERT_NEAR(std::abs(box.storedEik.sum[k] - reference.storedEik.sum[k]), 0.0, 1.e-10);
    }
  }
}

TEST(BondDipoles, TaggedLambdaTrialsRespectOtherSourcesInTheGroup)
{
  for (const bool shared : {false, true})
  {
    SCOPED_TRACE(shared);
    auto ff = polarizedForceField(true);
    auto guest = Component::makeCO2(ff, 0, true);
    guest.bondDipoles = {{0, 1, -0.21}, {1, 2, 0.06}};
    System box(ff, SimulationBox(26, 28, 30, 1.38, 1.47, 1.59), false, 300.0, 1.e4, 1.0, {}, {guest}, {}, {4}, 5);
    for (auto& atom : box.spanOfMolecule(0, 0)) atom.setScalingToFractional(0.7, 1);
    for (auto& atom : box.spanOfMolecule(0, 1)) atom.setScalingToFractional(0.8, shared ? 1 : 2);
    auto energy = box.computeTotalEnergies();
    RandomNumber random(948);
    for (std::size_t step = 0; step < 20; ++step)
    {
      SCOPED_TRACE(step);
      const auto slot = random.uniform_integer(0, 1);
      const auto current = box.spanOfMolecule(0, slot);
      auto reference = box;
      const auto proposed = reference.spanOfMolecule(0, slot);
      const auto lambda = step % 5 == 0 ? 0.0 : 0.5 + 0.5 * random.uniform();
      for (auto& atom : proposed) atom.setScaling(lambda);
      reference.cellListAtomsMoved(proposed);
      const auto exact = reference.computeTotalEnergies();
      MC_Moves::ElectrostaticTrial trial;
      const auto delta = trial.rescale(box, proposed, current);
      EXPECT_NEAR(delta.CoulombEnergy(), exact.CoulombEnergy() - energy.CoulombEnergy(), 1.e-7);
      EXPECT_NEAR(delta.polarization, exact.polarization - energy.polarization, 1.e-8);
      for (std::size_t g = 0; g < 2; ++g)
        EXPECT_NEAR(delta.dudlambdaEwald[g], exact.dudlambdaEwald[g] - energy.dudlambdaEwald[g], 1.e-8);
      if (random.uniform() < 0.3) continue;
      trial.accept(box);
      std::ranges::copy(proposed, current.begin());
      box.cellListAtomsMoved(current);
      energy = exact;
      const auto field = box.spanOfMoleculeElectricField();
      for (std::size_t i = 0; i < field.size(); ++i)
        ASSERT_NEAR((field[i] - reference.spanOfMoleculeElectricField()[i]).length(), 0.0, 1.e-7);
    }
  }
}

TEST(BondDipoles, RandomizedMixedMovesKeepTheAcceptedSpectrumAndFields)
{
  for (const auto seed : {127uz, 991uz})
  {
    auto ff = polarizedForceField(true);
    auto first = Component::makeCO2(ff, 0, true);
    auto second = Component::makeCO2(ff, 1, false);
    first.bondDipoles = {{0, 1, 0.15}, {1, 2, -0.07}};
    second.bondDipoles = {{0, 2, -0.12}};
    first.molFraction = second.molFraction = 0.5;
    first.fugacityCoefficient = second.fugacityCoefficient = 1.0;
    System box(ff, SimulationBox(24, 26, 28, 1.39, 1.44, 1.62), false, 300.0, 2.e6, 1.0, {},
               {first, second}, {}, {4, 4}, 5);
    box.runningEnergies = box.computeTotalEnergies();
    RandomNumber random(seed);
    std::size_t accepted = 0, rejected = 0;
    for (std::size_t step = 0; step < 96; ++step)
    {
      const auto id = random.uniform_integer(0, 1);
      const auto count = box.numberOfMoleculesPerComponent[id];
      const auto slot = count ? random.uniform_integer(0, count - 1) : 0;
      const auto move = count ? random.uniform_integer(0, 6) : 0;
      SCOPED_TRACE(::testing::Message() << seed << " step " << step << " move " << move << " component " << id);
      std::optional<RunningEnergy> delta;
      switch (move)
      {
        case 0: delta = MC_Moves::insertionMove(random, box, id).first; break;
        case 1: delta = MC_Moves::insertionMoveCBMC(random, box, id).first; break;
        case 2: delta = MC_Moves::translationMove(random, box, id, slot); break;
        case 3: delta = MC_Moves::rotationMove(random, box, id, slot); break;
        case 4: delta = MC_Moves::reinsertionMove(random, box, id, slot); break;
        case 5: delta = MC_Moves::deletionMove(random, box, id, slot).first; break;
        case 6: delta = MC_Moves::deletionMoveCBMC(random, box, id, slot).first; break;
      }
      if (delta)
      {
        ++accepted;
        if (move >= 5) box.runningEnergies -= *delta;
        else box.runningEnergies += *delta;
      }
      else ++rejected;
      ASSERT_NO_FATAL_FAILURE(checkFields(box, true));
    }
    EXPECT_GT(accepted, 0uz);
    EXPECT_GT(rejected, 0uz);
  }
}

TEST(BondDipoles, SmartMCForwardAndReverseDriftsMatchFullForces)
{
  for (const int mode : {0, 1, 2, 3})
    for (const bool moments : {false, true})
    {
      SCOPED_TRACE(mode);
      SCOPED_TRACE(moments);
      auto ff = polarizedForceField(mode == 2);
      ff.computePolarization = mode != 0;
      ff.omitInterPolarization = mode == 3;
      const auto t = static_cast<std::uint16_t>(*ff.findPseudoAtom("O"));
      const std::vector<Atom> unit = {Atom({0.18, 0.46, 0.5}, 0.25, 1.0, 0, t, 0, 0, true),
                                      Atom({0.26, 0.54, 0.5}, -0.25, 1.0, 0, t, 0, 0, true)};
      Framework host(ff, "fixed", SimulationBox(26, 28, 30), 1, unit, unit, {1, 1, 1});
      auto guest = Component::makeCO2(ff, 0, true);
      if (moments)
      {
        host.setBondDipoles({{0, 1, -0.31}});
        guest.bondDipoles = {{0, 1, 0.19}, {1, 2, -0.07}};
      }
      System box(ff, std::nullopt, false, 300.0, 1.e4, 1.0, {host}, {guest}, {}, {3}, 5);
      for (std::size_t i = 0; i < 3; ++i)
      {
        auto atoms = box.spanOfMolecule(0, i);
        const double3 center(6.0 + 4.8 * static_cast<double>(i), 9.0, 14.0);
        for (std::size_t j = 0; j < atoms.size(); ++j)
          atoms[j].position = center + (static_cast<double>(j) - 1.0) * double3(0, 0, 1.149);
      }
      box.rebuildConfigurationDerivedState();
      box.fixedFrameworkStoredEik.freezeFramework();
      auto old = box.spanOfMolecule(0, 1);
      const auto compare = [&](System reference, const MC_Moves::PairFieldTrial* trial)
      {
        auto selected = reference.spanOfMolecule(0, 1);
        auto rotating = reference.moleculeData[1];
        rotating.centerOfMassPosition = selected[1].position;
        const auto local = MC_Moves::smartMoleculeDrift(box, selected, false, &rotating, trial);
        reference.precomputeTotalGradients();
        const auto full = reference.spanOfMoleculeDynamics().subspan(3, 3);
        auto [net, torque] = local;
        for (std::size_t i = 0; i < 3; ++i)
        {
          net += full[i].gradient;
          torque += double3::cross(selected[i].position - selected[1].position, full[i].gradient);
        }
        EXPECT_NEAR(net.length(), 0.0, 1.e-7);
        EXPECT_NEAR(torque.length(), 0.0, 1.e-7);
      };
      compare(box, nullptr);
      auto proposed = box;
      auto moved = proposed.spanOfMolecule(0, 1);
      for (auto& atom : moved) atom.position += double3(0.3, -0.2, 0.1);
      proposed.rebuildConfigurationDerivedState();
      MC_Moves::PairFieldTrial fields(box, moved, old);
      const auto change = fields.fullDisplacement(Move::Types::TranslationSmartMC, 0, 1);
      ASSERT_TRUE(change);
      EXPECT_NEAR(change->potentialEnergy(), proposed.runningEnergies.potentialEnergy() -
                                                box.runningEnergies.potentialEnergy(), 1.e-7);
      compare(proposed, &fields);
      // Discard the proposal and verify that neither drift committed the trial.
      checkFields(box, true);
      if (ff.useEwaldGuestPolarization)
      {
        compare(box, nullptr);
        compare(box, nullptr);  // Same spectrum on a second lookup.
        // Identical coordinates with different induced moments must miss the cache.
        for (auto& type : box.forceField.pseudoAtoms) type.polarizability *= 0.5;
        box.runningEnergies = box.computeTotalEnergies();
        compare(box, nullptr);
      }
    }
}

TEST(BondDipoles, SmartMCMovesKeepAcceptedFieldsAndSpectrum)
{
  for (bool reciprocal : {false, true})
  {
    auto ff = polarizedForceField(reciprocal);
    auto guest = Component::makeCO2(ff, 0, true);
    guest.bondDipoles = {{0, 1, 0.19}, {1, 2, -0.07}};
    using enum Move::Types;
    for (auto move : {TranslationSmartMC, RotationSmartMC, TranslationRotationSmartMC})
      guest.mc_moves_probabilities.setProbability(move, 1.0);
    MCMoveProbabilities probabilities;
    for (auto move : {TranslationSmartMCAll, RotationSmartMCAll}) probabilities.setProbability(move, 1.0);
    System box(ff, SimulationBox(26, 28, 30), false, 300.0, 1.e4, 1.0, {}, {guest}, {}, {8}, 5, probabilities);
    ASSERT_NO_THROW(box.validateBondDipoles());
    box.runningEnergies = box.computeTotalEnergies();
    RandomNumber random(54);
    auto& stats = box.components[0].mc_moves_statistics;
    stats.setMaxChange(TranslationSmartMC, 0.005);
    stats.setMaxChange(RotationSmartMC, 0.005);
    stats.setMaxChange(TranslationRotationSmartMC, double3(0.005, 0.005, 0.005));
    for (auto move : {TranslationSmartMCAll, RotationSmartMCAll}) box.mc_moves_statistics.setMaxChange(move, 0.005);
    for (auto move : {MC_Moves::translationSmartMCMove, MC_Moves::rotationSmartMCMove,
                      MC_Moves::translationRotationSmartMCMove})
    {
      const auto delta = move(random, box, 0, 3);
      ASSERT_TRUE(delta);
      box.runningEnergies += *delta;
      ASSERT_NO_FATAL_FAILURE(checkFields(box, true));
    }
    for (auto move : {MC_Moves::translationSmartMCMoveAll, MC_Moves::rotationSmartMCMoveAll})
    {
      ASSERT_TRUE(move(random, box));
      ASSERT_NO_FATAL_FAILURE(checkFields(box, true));
    }
  }
}

TEST(BondDipoles, DetailedBalanceForPolarizedTranslations)
{
  for (auto [reciprocal, mutual] : {std::pair{false, false}, {true, false}, {true, true}})
  {
    auto ff = polarizedForceField(reciprocal);
    if (mutual) enableMutual(ff);
    auto guest = Component::makeCO2(ff, 0, true);
    guest.bondDipoles = {{0, 1, 0.19}, {1, 2, -0.07}};
    System box(ff, SimulationBox(26, 28, 30, 1.38, 1.47, 1.59), false, 300.0, 1.e4, 1.0, {}, {guest}, {}, {3}, 5);
    for (std::size_t i = 0; i < 3; ++i)
    {
      auto atoms = box.spanOfMolecule(0, i);
      const double3 center(1.0 + 5.2 * static_cast<double>(i), 2.0, 3.0);
      for (std::size_t j = 0; j < atoms.size(); ++j)
        atoms[j].position = center + double3(0, 0, (static_cast<double>(j) - 1.0) * 1.149);
    }
    box.runningEnergies = box.computeTotalEnergies();
    const auto transition = [](System& from, System& to)
    {
      MC_Moves::PairFieldTrial trial(from, to.spanOfMolecule(0, 0), from.spanOfMolecule(0, 0));
      auto delta = trial.displacement(Move::Types::Translation, 0, 0);
      if (!delta) throw std::runtime_error("Unexpected overlap");
      double probability = MC_Moves::boundedExp(-from.beta * delta->potentialEnergy());
      const double direct = delta->polarization;
      RandomNumber random(94);
      const bool accepted = trial.secondStage(random, *delta, &probability);
      const double exact = to.runningEnergies.polarization - from.runningEnergies.polarization;
      if (accepted) EXPECT_NEAR(delta->polarization, exact, 1.e-9);
      if (from.forceField.mutualPolarization())
      {
        const double correction = MC_Moves::boundedExp(-from.beta * (exact - direct));
        const double screen = MC_Moves::boundedExp(-from.beta * (to.runningEnergies.potentialEnergy() -
            from.runningEnergies.potentialEnergy() - exact + direct));
        EXPECT_NEAR(probability, std::min(1.0, screen) * std::min(1.0, correction), 1.e-9);
      }
      return std::min(1.0, probability);
    };
    for (const double x : {-1.6, -0.5, 0.34, 0.9})
    {
      auto other = box;
      for (auto& atom : other.spanOfMolecule(0, 0)) atom.position += double3(x, 0.2, 0.3);
      other.runningEnergies = other.computeTotalEnergies();
      const auto forward = transition(box, other);
      const auto reverse = transition(other, box);
      ASSERT_GT(forward, 0.0);
      ASSERT_GT(reverse, 0.0);
      // Symmetric proposal densities cancel. Compare both incremental transition weights
      // with the equilibrium weight ratio from two independent full evaluations.
      const double logRatio = -box.beta * (other.runningEnergies.potentialEnergy() - box.runningEnergies.potentialEnergy());
      EXPECT_NEAR(std::log(forward) - std::log(reverse), logRatio, 1.e-9);
    }
    checkFields(box);
  }
}

TEST(BondDipoles, RigidAndCBMCMovesShareCommittedFields)
{
  for (auto [dipoles, reciprocal, mutual] : {std::tuple{false, false, 0}, {true, false, 0},
                                             {true, true, 0}, {false, true, 1}, {true, true, 1}, {true, true, 2}})
  {
    SCOPED_TRACE(dipoles);
    SCOPED_TRACE(reciprocal);
    SCOPED_TRACE(mutual);
    auto ff = polarizedForceField(reciprocal);
    if (mutual) enableMutual(ff);
    if (mutual == 2)
    {
      ff.settings.polarization.damping = ForceFieldSettings::Polarization::Damping::TholeFull;
      ff.settings.polarization.thole = 0.012;
    }
    auto guest = Component::makeCO2(ff, 0, true);
    auto other = Component::makeCO2(ff, 1, true);
    if (dipoles) guest.bondDipoles.push_back({0, 1, 0.17});
    guest.molFraction = 1.0;
    guest.fugacityCoefficient = 1.0;
    // Inserting into the first component shifts the other component's fields.
    System box(ff, SimulationBox(22.0, 22.0, 22.0), false, 300.0, 3.e6, 1.0, {}, {guest, other}, {}, {8, 3}, 5);
    box.runningEnergies = box.computeTotalEnergies();
    RandomNumber random(54);
    const std::array rigid = {&MC_Moves::translationMove, &MC_Moves::randomTranslationMove,
                              &MC_Moves::rotationMove, &MC_Moves::randomRotationMove};
    std::array<int, 9> accepted{};
    for (int step = 0; step < 24; ++step)
    {
      SCOPED_TRACE(step);
      const auto update = [&](std::size_t index, const std::optional<RunningEnergy>& delta)
      {
        if (delta)
        {
          ++accepted[index];
          box.runningEnergies += *delta;
        }
        checkFields(box);
      };
      ASSERT_NO_FATAL_FAILURE(update(7, MC_Moves::insertionMove(random, box, 0).first));
      ASSERT_NO_FATAL_FAILURE(update(4, MC_Moves::insertionMoveCBMC(random, box, 0).first));
      if (!box.numberOfMoleculesPerComponent[0]) continue;
      for (std::size_t i = 0; i < rigid.size(); ++i)
        ASSERT_NO_FATAL_FAILURE(update(i, rigid[i](random, box, 0, 0)));
      ASSERT_NO_FATAL_FAILURE(update(5, MC_Moves::reinsertionMove(random, box, 0, 0)));
      if (auto removed = MC_Moves::deletionMoveCBMC(random, box, 0, 0).first)
      {
        ++accepted[6];
        box.runningEnergies -= *removed;
      }
      ASSERT_NO_FATAL_FAILURE(checkFields(box));
      if (auto removed = MC_Moves::deletionMove(random, box, 0, 0).first)
      {
        ++accepted[8];
        box.runningEnergies -= *removed;
      }
      ASSERT_NO_FATAL_FAILURE(checkFields(box));
    }
    for (std::size_t i = 0; i < accepted.size(); ++i) EXPECT_GT(accepted[i], 0) << i;
  }
}

TEST(MutualPolarization, VolumeAndDisplacementUseTheSameAcceptedField)
{
  auto ff = polarizedForceField(true);
  enableMutual(ff);
  auto guest = Component::makeCO2(ff, 0, true);
  guest.bondDipoles = {{0, 1, 0.12}};
  System box(ff, SimulationBox(26, 28, 30), false, 300.0, 1.e4, 1.0, {}, {guest}, {}, {8}, 5);
  box.runningEnergies = box.computeTotalEnergies();
  RandomNumber random(94);
  box.mc_moves_statistics.setMaxChange(Move::Types::VolumeChange, 0.15);
  int accepted{};
  for (int step = 0; step < 24; ++step)
  {
    if (auto delta = MC_Moves::volumeMove(random, box))
    {
      box.runningEnergies += *delta;
      ++accepted;
    }
    ASSERT_NO_FATAL_FAILURE(checkFields(box, true));
    if (auto delta = MC_Moves::randomTranslationMove(random, box, 0, 0)) box.runningEnergies += *delta;
    ASSERT_NO_FATAL_FAILURE(checkFields(box, true));
  }
  EXPECT_GT(accepted, 0);
  EXPECT_LT(accepted, 24);
  EXPECT_GT(box.mutualMC.screens, 0uz);
  EXPECT_GE(box.mutualMC.screens, box.mutualMC.solves);
  EXPECT_GE(box.mutualMC.solves, box.mutualMC.accepted);
}

TEST(MutualPolarization, RejectedScreenAndFailedSolvePreserveTheBox)
{
  auto ff = polarizedForceField(true);
  enableMutual(ff);
  auto guest = Component::makeCO2(ff, 0, true);
  guest.bondDipoles = {{0, 1, 0.19}};
  System box(ff, SimulationBox(26, 28, 30), false, 300.0, 1.e4, 1.0, {}, {guest}, {}, {8}, 5);
  box.runningEnergies = box.computeTotalEnergies();
  const auto original = box.storedEik;
  const auto fields = box.electricField;
  auto old = box.spanOfMolecule(0, 0);
  std::vector<Atom> moved(old.begin(), old.end());
  for (auto& atom : moved) atom.position.x += 0.01;
  // With a one-iteration budget a premature solve in the screen would fail.
  box.forceField.settings.polarization.maximumIterations = 1;
  MC_Moves::ElectrostaticTrial trial{MC_Moves::ElectrostaticTrial::Test::Delayed};
  auto delta = trial.displace(box, box.components[0], Move::Types::ReinsertionCBMC, moved, old);
  RandomNumber random(14);
  EXPECT_THROW(static_cast<void>(trial.secondStage(random, box, delta)), std::runtime_error);
  EXPECT_EQ(original, box.storedEik);
  EXPECT_EQ(fields, box.electricField);
  box.forceField.settings.polarization.maximumIterations = 100;
  EXPECT_EQ(box.mutualMC.screens, 1uz);
  EXPECT_EQ(box.mutualMC.solves, 0uz);
  // Make a second-stage rejection deterministic without mutating the live state.
  delta.polarization -= 1000.0 / box.beta;
  EXPECT_FALSE(trial.secondStage(random, box, delta));
  EXPECT_EQ(box.mutualMC.solves, 1uz);
  EXPECT_EQ(box.mutualMC.accepted, 0uz);

  const double volume = box.simulationBox.volume;
  box.forceField.settings.polarization.maximumIterations = 1;
  std::get<MoveStatistics<double3>>(
      box.mc_moves_statistics.stats[std::to_underlying(Move::Types::AnisotropicVolumeChange)])
      .maxChange = double3(0.01, 0.01, 0.01);
  EXPECT_THROW(static_cast<void>(MC_Moves::anisotropicVolumeMove(random, box)), std::runtime_error);
  box.forceField.settings.polarization.maximumIterations = 100;
  EXPECT_EQ(volume, box.simulationBox.volume);
  EXPECT_EQ(original, box.storedEik);
  EXPECT_EQ(fields, box.electricField);
  checkFields(box, true);
}

TEST(BondDipoles, WidomUsesOnlyPolarizableTargetsAndRetainsAllSources)
{
  for (bool mutual : {false, true})
  for (bool active : {false, true})
  {
    auto ff = polarizedForceField(true);
    if (mutual) enableMutual(ff);
    auto guest = Component::makeCO2(ff, 0, true);
    guest.bondDipoles.push_back({0, 1, 0.31});
    for (auto& type : ff.pseudoAtoms) type.polarizability = 0.0;
    if (active) ff.pseudoAtoms[*ff.findPseudoAtom("C_co2")].polarizability = 0.8;
    System box(ff, SimulationBox(36, 36, 36), false, 300.0, 1.e4, 1.0, {}, {guest}, {}, {32}, 5);
    box.runningEnergies = box.computeTotalEnergies();
    auto probe = guest.atoms;
    for (auto& atom : probe)
    {
      atom.position += double3(9.4, 11.6, 17.3);
      atom.moleculeId = 32;
    }
    const auto fields = box.electricField;
    MC_Moves::ElectrostaticTrial full, widom;
    const auto reference = full.replace(box, probe, {});
    const auto delta = widom.replace(box, probe, {}, MC_Moves::EwaldTiming{box, box.components[0], Move::Types::Widom});
    if (active) EXPECT_GT(std::abs(reference.polarization), 1.e-10);
    EXPECT_NEAR(delta.polarization, reference.polarization, 1.e-8);
    EXPECT_EQ(box.electricField, fields);
  }
}

TEST(BondDipoles, MultiTrialWeightsUseTheSameReference)
{
  using Correction = MC_Moves::MultiTrialCorrection;
  auto ff = polarizedForceField(true);
  // Ensure that the multiple-try reference also exercises a nonzero tail.
  const auto oxygen = *ff.findPseudoAtom("O_co2");
  ff(oxygen, oxygen).tailCorrectionEnergy = -2.0;
  // Uncharged molecules isolate the dipole terms from the charge energy already in the CBMC weights.
  auto guest = Component::makeCO2(ff, 0, false);
  guest.bondDipoles.push_back({0, 1, 0.21});
  const auto makeBox = [&](std::size_t n)
  { return System(ff, SimulationBox(24.0, 24.0, 24.0), false, 300.0, 1.e4, 1.0, {}, {guest}, {}, {n}, 5); };
  const auto place = [](System& box, std::size_t slot, double x)
  {
    auto atoms = box.spanOfMolecule(0, slot);
    for (std::size_t i = 0; i < atoms.size(); ++i) atoms[i].position = {x, 5.0, 6.0 + 1.149 * static_cast<double>(i)};
  };
  const auto correctionEnergy = [](System& box)
  {
    const auto full = box.computeTotalEnergies();
    return full.moleculeMoleculeCharge + full.ewald_fourier + full.ewald_self + full.ewald_exclusion +
           full.polarization + full.tail;
  };
  auto background = makeBox(1);
  auto current = makeBox(2);
  place(background, 0, 3.0);
  place(current, 0, 3.0);
  place(current, 1, 9.0);
  const double empty = correctionEnergy(background);
  const double original = correctionEnergy(current);
  const auto old = current.spanOfMolecule(0, 1);
  const auto stored = current.storedEik.sum;
  const auto fields = current.electricField;
  Correction insertion(background, Correction::Mode::Insertion);
  Correction deletion(current, Correction::Mode::Deletion, old);
  EXPECT_NEAR(deletion.weights()(old), original - empty, 1.e-9);
  for (const double x : {7.5, 11.0, 14.5})
  {
    auto candidate = current;
    place(candidate, 1, x);
    const double trial = correctionEnergy(candidate);
    const auto atoms = candidate.spanOfMolecule(0, 1);
    EXPECT_NEAR(insertion.weights()(atoms), trial - empty, 1.e-9);
    EXPECT_NEAR(deletion.weights()(atoms), trial - empty, 1.e-9);
    Correction reinsertion(current, Correction::Mode::Reinsertion, old);
    EXPECT_DOUBLE_EQ(reinsertion.weights()(old), 0.0);
    EXPECT_NEAR(reinsertion.weights()(atoms), trial - original, 1.e-9);
  }
  EXPECT_EQ(current.storedEik.sum, stored);
  EXPECT_EQ(current.electricField, fields);
}

TEST(BondDipoles, MultiTrialSelectedFields)
{
  for (bool moments : {false, true})
  for (const auto& [polarize, reciprocal] : {std::pair{false, false}, {true, false}, {true, true}})
    for (const auto count : {1uz, 4uz})
    {
      SCOPED_TRACE(moments);
      SCOPED_TRACE(count);
      SCOPED_TRACE(polarize);
      SCOPED_TRACE(reciprocal);
      auto ff = polarizedForceField(reciprocal);
      ff.computePolarization = polarize;
      auto guest = Component::makeCO2(ff, 0, true);
      if (moments) guest.bondDipoles.push_back({0, 1, 0.17});
      guest.molFraction = 1.0;
      guest.fugacityCoefficient = 1.0;
      guest.numberOfTrialMolecules = count;
      for (auto move : {Move::Types::SwapMultiTrialCBMC, Move::Types::ReinsertionMultiTrialCBMC,
                        Move::Types::GibbsSwapMultiTrialCBMC})
        guest.mc_moves_probabilities.setProbability(move, 1.0);
      const SimulationBox box(22.0, 22.0, 22.0);
      System first(ff, box, false, 300.0, 3.e6, 1.0, {}, {guest}, {}, {8}, 5);
      System second(ff, box, false, 300.0, 3.e6, 1.0, {}, {guest}, {}, {10}, 5);
      first.runningEnergies = first.computeTotalEnergies();
      second.runningEnergies = second.computeTotalEnergies();
      RandomNumber random(54);
      int inserts = 0, deletes = 0, regrows = 0, transfers = 0;
      for (int step = 0; step < 24; ++step)
      {
        SCOPED_TRACE(step);
        if (auto delta = MC_Moves::insertionMoveMultiTrialCBMC(random, first, 0).first)
        {
          first.runningEnergies += *delta;
          ++inserts;
        }
        ASSERT_NO_FATAL_FAILURE(checkFields(first));
        if (first.numberOfMolecules())
        {
          if (auto delta = MC_Moves::reinsertionMoveMultiTrialCBMC(random, first, 0, 0))
          {
            first.runningEnergies += *delta;
            ++regrows;
          }
          ASSERT_NO_FATAL_FAILURE(checkFields(first));
          if (auto delta = MC_Moves::deletionMoveMultiTrialCBMC(random, first, 0, 0).first)
          {
            first.runningEnergies -= *delta;
            ++deletes;
          }
          ASSERT_NO_FATAL_FAILURE(checkFields(first));
        }
        auto& a = step % 2 ? first : second;
        auto& b = step % 2 ? second : first;
        if (auto delta = MC_Moves::GibbsSwapMoveMultiTrialCBMC(random, a, b, 0))
        {
          a.runningEnergies += delta->first;
          b.runningEnergies += delta->second;
          ++transfers;
        }
        ASSERT_NO_FATAL_FAILURE(checkFields(first));
        ASSERT_NO_FATAL_FAILURE(checkFields(second));
      }
      EXPECT_GT(inserts, 0);
      EXPECT_GT(deletes, 0);
      EXPECT_GT(regrows, 0);
      EXPECT_GT(transfers, 0);
    }
}

TEST(BondDipoles, IdentityMovesChangeSiteCount)
{
  for (const auto& [polarize, reciprocal] : {std::pair{false, false}, {true, false}, {true, true}})
    for (const auto move :
         {Move::Types::IdentityChangeCBMC, Move::Types::IdentitySwitchCBMC, Move::Types::GibbsIdentityChangeCBMC})
    {
      SCOPED_TRACE(Move::moveNames[std::to_underlying(move)]);
      SCOPED_TRACE(polarize);
      SCOPED_TRACE(reciprocal);
      auto ff = polarizedForceField(reciprocal);
      ff.computePolarization = polarize;
      auto a = Component::makeCO2(ff, 0, true);
      const auto type = static_cast<std::uint16_t>(*ff.findPseudoAtom("O_co2"));
      Component b(ff, "dimer", 300.0, 7.e6, 0.1,
                  {Atom({0, 0, 0.6}, 0.18, 1.0, 0, type, 1, false, false),
                   Atom({0, 0, -0.6}, -0.18, 1.0, 0, type, 1, false, false)},
                  {}, {}, 5, 21);
      a.bondDipoles.push_back({0, 1, 0.17});
      b.bondDipoles.push_back({0, 1, -0.08});
      a.molFraction = b.molFraction = 0.5;
      a.mc_moves_probabilities.setProbability(move, 1.0);
      a.identityChanges = a.identitySwitches = a.gibbsIdentityChanges = {1};
      const SimulationBox box(22.0, 22.0, 22.0);
      System first(ff, box, false, 300.0, 1.e4, 1.0, {}, {a, b}, {}, {6, 8}, 5);
      System second(ff, box, false, 300.0, 1.e4, 1.0, {}, {a, b}, {}, {8, 6}, 5);
      first.runningEnergies = first.computeTotalEnergies();
      second.runningEnergies = second.computeTotalEnergies();
      RandomNumber random(17);
      int accepted = 0;
      for (int step = 0; step < 60; ++step)
      {
        SCOPED_TRACE(step);
        if (move == Move::Types::GibbsIdentityChangeCBMC)
        {
          if (const auto delta = MC_Moves::GibbsIdentityChangeMove_CBMC(random, first, second, 0))
          {
            first.runningEnergies += delta->first;
            second.runningEnergies += delta->second;
            ++accepted;
          }
          ASSERT_NO_FATAL_FAILURE(checkFields(second));
        }
        else if (const auto delta = move == Move::Types::IdentityChangeCBMC
                                        ? MC_Moves::identityChangeMove(random, first, 0)
                                        : MC_Moves::identitySwitchMove(random, first, 0))
        {
          first.runningEnergies += *delta;
          ++accepted;
        }
        ASSERT_NO_FATAL_FAILURE(checkFields(first));
      }
      EXPECT_GT(accepted, 0);
      EXPECT_LT(accepted, 60);
    }
}

TEST(BondDipoles, MobileFrameworkPolarizedMC)
{
  for (bool moments : {false, true})
  for (bool mixed : {false, true})
    for (auto [omit, reciprocal] : {std::pair{true, false}, {false, false}, {false, true}})
    {
      SCOPED_TRACE(moments);
      SCOPED_TRACE(mixed);
      SCOPED_TRACE(omit);
      SCOPED_TRACE(reciprocal);
      auto ff = polarizedForceField(reciprocal);
      ff.omitInterPolarization = omit;
      const auto t = static_cast<std::uint16_t>(*ff.findPseudoAtom("O"));
      const std::vector<Atom> unit = {Atom({0.96, 0.46, 0.5}, 0.25, 1.0, 0, t, 0, 0, true),
                                      Atom({0.04, 0.54, 0.5}, -0.25, 1.0, 0, t, 0, 0, true),
                                      Atom({0.17, 0.54, 0.55}, 0.23, 1.0, 0, t, 0, 0, true),
                                      Atom({0.28, 0.52, 0.57}, -0.23, 1.0, 0, t, 0, 0, true)};
      Framework host(ff, "live", SimulationBox(26, 28, 30), 1, unit, unit, {1, 1, 1});
      host.rigid = false;
      host.mixed = mixed;
      host.fixedAtomCount = mixed ? 2 : 0;
      host.flexibleAtomCount = 4 - host.fixedAtomCount;
      if (mixed)
      {
        host.groups = {{FrameworkGroupType::Fixed, {0, 1}}, {FrameworkGroupType::Flexible, {2, 3}}};
        host.atomGroupIds = {0, 0, 1, 1};
      }
      if (moments) host.setBondDipoles({{0, 1, -0.31}, {1, 2, 0.08}, {2, 3, 0.16}});
      auto guest = Component::makeCO2(ff, 0, true);
      if (moments) guest.bondDipoles.push_back({0, 1, 0.17});
      MCMoveProbabilities probabilities;
      probabilities.setProbability(Move::Types::HybridMC, 1.0);
      System s(ff, std::nullopt, false, 300.0, 1.e4, 1.0, {host}, {guest}, {}, {4}, 5, probabilities);
      MonteCarlo driver({0, 0, 0, 0, 1000, 10000, 5000, 5000}, {s}, 54uz, 5, false);
      ASSERT_NO_THROW(driver.setup());
      s.hybridMCUseForceEngine = false;
      s.numberOfHybridMCSteps = 2;
      s.mc_moves_statistics.setMaxChange(Move::Types::HybridMC, 1.e-5);
      s.spanOfFrameworkAtoms()[2].position.y += 0.21;
      s.runningEnergies = s.computeTotalEnergies();
      RandomNumber random(54);
      System partner = s;
      const auto initial = s.spanOfFrameworkAtoms()[2].position;
      const auto accepted = MC_Moves::hybridMCMove(random, s);
      ASSERT_TRUE(accepted);
      s.runningEnergies = *accepted;
      const auto moved = s.spanOfFrameworkAtoms()[2].position;
      EXPECT_NE(initial, moved);
      EXPECT_FALSE(MC_Moves::ParallelTemperingLogAcceptance(s, partner));
      ASSERT_TRUE(MC_Moves::ParallelTemperingSwap(random, s, partner, true));
      EXPECT_EQ(initial, s.spanOfFrameworkAtoms()[2].position);
      EXPECT_EQ(moved, partner.spanOfFrameworkAtoms()[2].position);
      ASSERT_NO_FATAL_FAILURE(checkFields(s));
      ASSERT_NO_FATAL_FAILURE(checkFields(partner));
      for (int step = 0; step < 3; ++step)
      {
        if (step == 1)
        {
          const double threshold = s.forceField.energyOverlapCriteria;
          s.forceField.energyOverlapCriteria = -1.e20;
          ASSERT_FALSE(MC_Moves::hybridMCMove(random, s));
          s.forceField.energyOverlapCriteria = threshold;
        }
        if (auto delta = MC_Moves::translationMove(random, s, 0, 0)) s.runningEnergies += *delta;
        ASSERT_NO_FATAL_FAILURE(checkFields(s));
        if (auto delta = MC_Moves::reinsertionMove(random, s, 0, 1)) s.runningEnergies += *delta;
        ASSERT_NO_FATAL_FAILURE(checkFields(s));
      }
    }
}

TEST(BondDipoles, PolarizedHybridMC)
{
  for (bool engine : {false, true})
    for (bool reciprocal : {false, true})
    {
      SCOPED_TRACE(engine);
      SCOPED_TRACE(reciprocal);
      auto ff = polarizedForceField(reciprocal);
      auto guest = Component::makeCO2(ff, 0, true);
      guest.bondDipoles.push_back({0, 1, 0.17});
      MCMoveProbabilities probabilities;
      probabilities.setProbability(Move::Types::HybridMC, 1.0);
      System system(ff, SimulationBox(26.0, 26.0, 26.0), false, 300.0, 1.e4, 1.0, {}, {guest}, {}, {24}, 5,
                    probabilities);
      system.hybridMCUseForceEngine = engine;
      system.numberOfHybridMCSteps = 3;
      system.mc_moves_statistics.setMaxChange(Move::Types::HybridMC, 1.e-4);
      system.runningEnergies = system.computeTotalEnergies();
      const auto initial = system.spanOfMoleculeAtoms().front().position;
      RandomNumber random(13);
      const auto accepted = MC_Moves::hybridMCMove(random, system);
      ASSERT_TRUE(accepted);
      EXPECT_EQ(system.hybridMCForceEngine != nullptr, engine);
      EXPECT_LT(accepted->polarization, 0.0);
      EXPECT_GT((system.spanOfMoleculeAtoms().front().position - initial).length(), 0.0);
      system.runningEnergies = *accepted;
      ASSERT_NO_FATAL_FAILURE(checkFields(system));

      // Force the exact endpoint overlap test to reject after the trial fields have been evaluated.
      const auto atoms = system.atomData;
      const auto sums = system.storedEik.sum;
      const auto fields = system.electricField;
      system.forceField.energyOverlapCriteria = -1.e20;
      ASSERT_FALSE(MC_Moves::hybridMCMove(random, system));
      EXPECT_EQ(system.storedEik.sum, sums);
      EXPECT_EQ(system.electricField, fields);
      for (std::size_t i = 0; i < atoms.size(); ++i) EXPECT_EQ(system.atomData[i].position, atoms[i].position);
      ASSERT_NO_FATAL_FAILURE(checkFields(system));
    }
}

// Interleave local changes with moves that change molecule order or fractional ownership.
void perturbInteger(RandomNumber& random, System& box, std::size_t id)
{
  if (box.numberOfIntegerMoleculesPerComponent[id] == 0) return;
  const auto slot = box.randomIntegerMoleculeOfComponent(random, id);
  const auto delta = random.uniform_integer(0, 1) ? MC_Moves::translationMove(random, box, id, slot)
                                                 : MC_Moves::rotationMove(random, box, id, slot);
  if (delta) box.runningEnergies += *delta;
  ASSERT_NO_FATAL_FAILURE(checkFields(box, true));
}

TEST(BondDipoles, RandomizedFractionalMixture)
{
  for (const auto seed : {127uz, 991uz})
  {
    SCOPED_TRACE(seed);
    auto ff = polarizedForceField(true);
    auto a = Component::makeCO2(ff, 0, true);
    auto b = Component::makeCO2(ff, 1, false);
    a.bondDipoles = {{0, 1, 0.17}};
    b.bondDipoles = {{0, 2, -0.12}};
    a.molFraction = b.molFraction = 0.5;
    a.fugacityCoefficient = b.fugacityCoefficient = 1.0;
    a.mc_moves_probabilities.setProbability(Move::Types::SwapCFCMC, 1.0);
    b.mc_moves_probabilities.setProbability(Move::Types::SwapCBCFCMC, 1.0);
    System box(ff, SimulationBox(24, 26, 28), false, 300.0, 2.e6, 1.0, {}, {a, b}, {}, {4, 4}, 5);
    box.runningEnergies = box.computeTotalEnergies();
    RandomNumber random(seed);
    std::array<std::size_t, 2> changes{}, rejected{};
    for (std::size_t step = 0; step < 240; ++step)
    {
      const auto id = random.uniform_integer(0, 1);
      SCOPED_TRACE(::testing::Message() << "step " << step << " component " << id);
      if (random.uniform_integer(0, 3) == 0) ASSERT_NO_FATAL_FAILURE(perturbInteger(random, box, 1 - id));
      const auto count = box.numberOfIntegerMoleculesPerComponent[id];
      const auto delta = id == 0 ? MC_Moves::swapMove_CFCMC(random, box, id).first
                                 : MC_Moves::swapMove_CFCMC_CBMC(random, box, id).first;
      if (delta) box.runningEnergies += *delta;
      else ++rejected[id];
      if (count != box.numberOfIntegerMoleculesPerComponent[id]) ++changes[id];
      ASSERT_NO_FATAL_FAILURE(checkFields(box, true));
    }
    for (const auto count : changes) EXPECT_GT(count, 0uz);
    for (const auto count : rejected) EXPECT_GT(count, 0uz);
  }
}

TEST(BondDipoles, PolarizedGibbsTransfers)
{
  for (bool moments : {false, true})
  for (const bool reciprocal : {false, true})
    for (const auto move : {Move::Types::GibbsSwapCBMC, Move::Types::GibbsSwapCFCMC, Move::Types::GibbsSwapCBCFCMC,
                            Move::Types::GibbsConventionalCFCMC, Move::Types::GibbsConventionalCBCFCMC})
    {
      SCOPED_TRACE(moments);
      SCOPED_TRACE(Move::moveNames[std::to_underlying(move)]);
      SCOPED_TRACE(reciprocal);
      auto ff = polarizedForceField(reciprocal);
      auto guest = Component::makeCO2(ff, 0, true);
      if (moments) guest.bondDipoles.push_back({0, 1, 0.17});
      guest.mc_moves_probabilities.setProbability(move, 1.0);
      auto spectator = Component::makeCO2(ff, 1, false);
      if (moments) spectator.bondDipoles = {{0, 2, -0.12}};
      const SimulationBox box(22.0, 22.0, 22.0);
      std::vector<System> boxes{System(ff, box, false, 300.0, 1.e4, 1.0, {}, {guest, spectator}, {}, {6, 2}, 5),
                                System(ff, box, false, 300.0, 1.e4, 1.0, {}, {guest, spectator}, {}, {8, 3}, 5)};
      MonteCarlo mc({0, 0, 0, 0, 1000, 10000, 5000, 5000}, boxes, 42uz, 5, false);
      mc.setup();
      for (auto& boxSystem : mc.systems) boxSystem.runningEnergies = boxSystem.computeTotalEnergies();
      RandomNumber random(42);
      std::size_t active = 0;
      int transfers = 0;
      for (std::size_t step = 0; step < 60; ++step)
      {
        SCOPED_TRACE(step);
        const bool serial = move == Move::Types::GibbsSwapCFCMC || move == Move::Types::GibbsSwapCBCFCMC;
        const std::size_t i = serial ? (mc.systems[0].containsTheFractionalMolecule(0) ? 0 : 1)
                                     : random.uniform_integer(0, 1);
        auto& a = mc.systems[i];
        auto& b = mc.systems[1 - i];
        if (random.uniform_integer(0, 2) == 0) ASSERT_NO_FATAL_FAILURE(perturbInteger(random, a, 1));
        const auto count = a.numberOfMolecules();
        std::optional<std::pair<RunningEnergy, RunningEnergy>> delta;
        if (move == Move::Types::GibbsSwapCBMC)
          delta = MC_Moves::GibbsSwapMove_CBMC(random, a, b, 0);
        else if (move == Move::Types::GibbsSwapCFCMC)
          delta = MC_Moves::GibbsSwapMove_CFCMC(random, a, b, 0, active);
        else if (move == Move::Types::GibbsSwapCBCFCMC)
          delta = MC_Moves::GibbsSwapMove_CBCFCMC(random, a, b, 0, active);
        else
          delta = MC_Moves::GibbsConventionalCommon::gibbsConventionalMove(
              random, a, b, 0, move == Move::Types::GibbsConventionalCBCFCMC);
        if (delta)
        {
          a.runningEnergies += delta->first;
          b.runningEnergies += delta->second;
          if (count != a.numberOfMolecules()) ++transfers;
        }
        EXPECT_EQ(a.numberOfIntegerMoleculesPerComponent[1], 2uz + i);
        EXPECT_EQ(b.numberOfIntegerMoleculesPerComponent[1], 3uz - i);
        if (serial || move == Move::Types::GibbsSwapCBMC)
          EXPECT_EQ(a.numberOfIntegerMoleculesPerComponent[0] + b.numberOfIntegerMoleculesPerComponent[0], 14uz);
        ASSERT_NO_FATAL_FAILURE(checkFields(a, true));
        ASSERT_NO_FATAL_FAILURE(checkFields(b, true));
      }
      EXPECT_GT(transfers, 0);
    }
}

TEST(BondDipoles, PolarizedReactionBatches)
{
  for (bool moments : {false, true})
  for (const bool reciprocal : {false, true})
    for (const auto move : {Move::Types::ReactionCBMC, Move::Types::ReactionCFCMC, Move::Types::ReactionCBCFCMC,
                            Move::Types::ReactionConventionalCFCMC, Move::Types::ReactionConventionalCBCFCMC})
    {
      SCOPED_TRACE(moments);
      SCOPED_TRACE(Move::moveNames[std::to_underlying(move)]);
      SCOPED_TRACE(reciprocal);
      auto ff = polarizedForceField(reciprocal);
      auto a = Component::makeCO2(ff, 0, true);
      auto b = Component::makeMethane(ff, 1);
      if (moments) a.bondDipoles.push_back({0, 1, 0.17});
      a.lnPartitionFunction = b.lnPartitionFunction = 1.0;
      MCMoveProbabilities probabilities;
      probabilities.setProbability(move, 1.0);
      System system(ff, SimulationBox(22.0, 22.0, 22.0), false, 300.0, 1.e4, 1.0, {}, {a, b}, {}, {6, 6}, 5,
                    probabilities);
      Reaction reaction(0, {2, 0}, {0, 2});
      reaction.reactionMove = move;
      reaction.maximumLambdaChange = 0.4;
      reaction.lambdaSwitchPoint = 0.5;
      system.reactions.list.push_back(reaction);
      system.createReactionFractionalMolecules();
      system.runningEnergies = system.computeTotalEnergies();
      RandomNumber random(42);
      int transfers = 0;
      for (int step = 0; step < 80; ++step)
      {
        SCOPED_TRACE(step);
        if (random.uniform_integer(0, 2) == 0) ASSERT_NO_FATAL_FAILURE(perturbInteger(random, system, 0));
        const auto count = system.numberOfMoleculesPerComponent[0];
        std::optional<RunningEnergy> delta;
        if (move == Move::Types::ReactionCBMC)
          delta = MC_Moves::reactionMove_CBMC(random, system);
        else if (move == Move::Types::ReactionCFCMC)
          delta = MC_Moves::reactionMove_CFCMC(random, system);
        else if (move == Move::Types::ReactionCBCFCMC)
          delta = MC_Moves::reactionMove_CBCFCMC(random, system);
        else if (move == Move::Types::ReactionConventionalCFCMC)
          delta = MC_Moves::reactionMove_ConventionalCFCMC(random, system);
        else
          delta = MC_Moves::reactionMove_ConventionalCBCFCMC(random, system);
        if (delta)
        {
          system.runningEnergies += *delta;
          if (count != system.numberOfMoleculesPerComponent[0]) ++transfers;
        }
        // A reaction converts pairs, even when it crosses a fractional boundary.
        for (const auto n : system.numberOfIntegerMoleculesPerComponent) EXPECT_EQ(n % 2, 0uz);
        ASSERT_NO_FATAL_FAILURE(checkFields(system, true));
      }
      EXPECT_GT(transfers, 0);
    }
}
}  // namespace
