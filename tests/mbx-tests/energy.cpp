#include <gtest/gtest.h>

import std;
import atom;
import component;
import double3;
import forcefield;
import framework;
import json;
import int3;
import randomnumbers;
import mc_moves_deletion;
import mc_moves_insertion;
import mc_moves_deletion_cbmc;
import mc_moves_insertion_cbmc;
import units;
import running_energy;
import energy_status;
import system;
import simulationbox;

namespace
{
double3 centroid(std::span<const Atom> moleculeAtoms) noexcept
{
  double3 center(0.0);

  for (const Atom& atom : moleculeAtoms)
  {
    center += atom.position;
  }

  return center / static_cast<double>(moleculeAtoms.size());
}

void translateAndRotateMolecule(std::span<Atom> moleculeAtoms, const double3& displacement,
                                const double3& rotationVector) noexcept
{
  const double3 center = centroid(moleculeAtoms);
  const double theta = rotationVector.length();

  if (theta < 1e-14)
  {
    for (Atom& atom : moleculeAtoms)
    {
      atom.position += displacement;
    }
    return;
  }

  const double3 axis = rotationVector / theta;

  for (Atom& atom : moleculeAtoms)
  {
    const double3 relative = atom.position - center;
    // The archived reference coordinates used a clockwise-positive rotation.
    atom.position = center + axis.rotateAroundAxis(relative, -theta) + displacement;
  }
}

}  // namespace

TEST(MBX, TwoComponentEnergyAndExchange)
{
  ForceField ff = ForceField::makeZeoliteForceField(12.0, true, true, true);
  std::vector<Component> components;
  for (std::size_t i = 0; i < 2; ++i)
  {
    Component co2 = Component::makeCO2(ff, i, true);
    co2.name = "co2";
    std::swap(co2.definedAtoms[0], co2.definedAtoms[1]);
    components.push_back(co2);
  }
  System system(ff, std::nullopt, false, 300.0, 1e4, 1.0, Framework::makeMFI(ff, int3(2, 2, 2)), components, {}, {1, 1},
                5);
  system.configureMBX(MBX_SETTINGS_FILE);
  // The reuse of state energies is on by default. This test sets it to off.
  // Each comparison below then uses two independent MBX evaluations.
  system.mbx.reuseStateEnergy = false;
  for (std::size_t c = 0; c < 2; ++c)
  {
    auto atoms = system.spanOfMolecule(c, 0);
    const double y = c == 0 ? 6.97475 : 2.97475;
    atoms[0].position = double3(10.011, y, 0.0);
    atoms[1].position = double3(10.011, y, 1.149);
    atoms[2].position = double3(10.011, y, -1.149);
  }

  system.runningEnergies = system.computeTotalEnergies();
  // Reference from the original RASPA–MBX two-CO2 MFI fixture, in RASPA internal units.
  EXPECT_NEAR(444.5797675540443, system.runningEnergies.mbxEnergy, 1e-6);
  auto molecule = system.spanOfMolecule(1, 0);
  EXPECT_NEAR(0.0, system.mbxTrialDifference(1, 0, molecule, {}).mbxEnergy, 1e-6);
  std::vector<Atom> copy(molecule.begin(), molecule.end());
  auto translated = copy;
  for (auto& atom : translated) atom.position.y += 0.17;
  const auto replacement = system.mbxTrialDifference(1, 0, translated, {});
  const double beforeReplacement = system.mbxEnergy();
  std::ranges::copy(translated, molecule.begin());
  EXPECT_NEAR(replacement.mbxEnergy, system.mbxEnergy() - beforeReplacement, 1e-6);
  std::ranges::copy(copy, molecule.begin());
  const auto deletion = system.mbxTrialDifference(1, 0, {}, {});
  const RunningEnergy old = system.runningEnergies;
  system.deleteMolecule(1, 0, molecule);
  system.runningEnergies = system.computeTotalEnergies();
  EXPECT_NEAR(system.runningEnergies.mbxEnergy - old.mbxEnergy, deletion.mbxEnergy, 1e-6);
  EXPECT_NEAR(system.runningEnergies.tail - old.tail, deletion.tail, 1e-8);
  EXPECT_NE(0.0, deletion.tail);
  const auto insertion = system.mbxTrialDifference(1, {}, copy, {});
  EXPECT_NEAR(-deletion.mbxEnergy, insertion.mbxEnergy, 1e-6);
  EXPECT_NEAR(-deletion.tail, insertion.tail, 1e-8);
}


// The energy of a flexible framework with itself is classical with MBX as well, with the charges of its atoms: the
// averages have the one of the same framework without MBX. The sampling of the pressure took it from the force field
// that MBX leaves, which has no charges, and the averages lacked the Coulomb energy among the atoms of the framework.
// (Without molecules, so that MBX itself has nothing to evaluate.)
TEST(MBX, FlexibleFrameworkKeepsItsCoulombEnergyInTheAverages)
{
  const ForceField ff({{"A", true, 12.0, 0.8, 0.0, 6, false}, {"B", true, 16.0, -0.8, 0.0, 8, false}},
                      {{0.0, 3.0}, {0.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, false,
                      false, true);
  const SimulationBox box(40.0, 40.0, 40.0);
  const std::vector<Atom> atoms{Atom({0.20, 0.25, 0.25}, 0.8, 1.0, 0, 0, 0, 0, true),
                                Atom({0.30, 0.25, 0.25}, -0.8, 1.0, 0, 1, 0, 0, true)};
  Framework framework(ff, "two-ions", box, 1, atoms, atoms, int3(1, 1, 1));
  framework.rigid = false;
  // (the list of the pairs within the framework: without it the real-space part of the Coulomb energy is not there)
  framework.generateIntraMolecularPotentials(ff);
  ASSERT_EQ(framework.intraMolecularPotentials.coulombs.size(), 1uz);
  System system(ff, box, false, 300.0, 1e4, 1.0, framework, {}, {}, {}, 5);

  // The two ions are 4 Angstrom apart, and have no other energy than that of their charges: the one of two charges in
  // vacuum, but for their images at 40 Angstrom. The sum over the pairs and the Ewald sum are both needed for it.
  const double classical = system.computeMolecularPressure().first.frameworkEnergy.energy;
  const double vacuum = -0.8 * 0.8 * Units::CoulombicConversionFactor / 4.0;
  const double tolerance = 1.0e-9 * std::abs(vacuum);
  ASSERT_NEAR(classical, vacuum, 0.01 * std::abs(vacuum));
  EXPECT_NEAR(system.computeTotalEnergies().potentialEnergy(), classical, tolerance);

  // the averages and the energy that the moves sample
  system.configureMBX(MBX_SETTINGS_FILE);
  EXPECT_NEAR(system.computeMolecularPressure().first.frameworkEnergy.energy, classical, tolerance);
  EXPECT_NEAR(system.computeTotalEnergies().potentialEnergy(), classical, tolerance);
  EXPECT_TRUE(system.forceField.useCharge);
}

// Forward and reverse ratios must be determined by the configurations, including after a bad
// accumulated energy has been restored. Compare the two native rigid moves with the direct fixture.
TEST(MBX, RigidMovesUseCurrentCoordinatesWhenRunningEnergyIsStale)
{
  ForceField ff = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component co2 = Component::makeCO2(ff, 0, true);
  co2.name = "co2";
  std::swap(co2.definedAtoms[0], co2.definedAtoms[1]);
  System system(ff, std::nullopt, false, 300.0, 1e4, 1.0, Framework::makeMFI(ff, int3(2, 2, 2)),
                {co2}, {}, {2}, 5);
  system.configureMBX(MBX_SETTINGS_FILE);
  auto atoms = system.spanOfMoleculeAtoms();
  for (std::size_t i = 0; i < 2; ++i)
  {
    const double y = i == 0 ? 6.97475 : 2.97475;
    atoms[3*i].position = {10.011, y, 0.0};
    atoms[3*i+1].position = {10.011, y, 1.149};
    atoms[3*i+2].position = {10.011, y, -1.149};
  }
  std::vector<Atom> trial(atoms.begin(), atoms.end());
  auto next = std::span<Atom>(trial);
  translateAndRotateMolecule(atoms.first(3), {0.010, -0.015, 0.020}, {0.004, -0.003, 0.002});
  translateAndRotateMolecule(atoms.last(3), {-0.012, 0.008, -0.010}, {-0.002, 0.005, -0.004});
  translateAndRotateMolecule(next.first(3), {0.035, -0.006, 0.016}, {0.011, -0.007, 0.006});
  translateAndRotateMolecule(next.last(3), {-0.025, 0.021, -0.018}, {-0.006, 0.009, -0.005});
  const double oldMBX = system.mbxEnergy();
  EXPECT_NEAR(oldMBX, 444.1757421121683, 1e-6);
  system.runningEnergies.mbxEnergy = oldMBX + 10000.0;
  RunningEnergy external;
  external.externalFieldVDW = 2.5;
  external.externalFieldCharge = -0.75;
  const auto first = system.mbxTrialDifference(0, 0, next.first(3), external);
  EXPECT_DOUBLE_EQ(first.externalFieldVDW, external.externalFieldVDW);
  EXPECT_DOUBLE_EQ(first.externalFieldCharge, external.externalFieldCharge);
  EXPECT_NEAR(first.mbxEnergy, -3.20172544713563, 1e-6);
  std::ranges::copy(next.first(3), atoms.begin());
  const auto second = system.mbxTrialDifference(0, 1, next.last(3), {});
  EXPECT_NEAR(second.mbxEnergy, -5.412401968369863, 1e-6);
  std::ranges::copy(next.last(3), atoms.begin() + 3);
  const double newMBX = system.mbxEnergy();
  EXPECT_NEAR(newMBX, 435.5616147453709, 1e-6);
  EXPECT_NEAR(first.mbxEnergy + second.mbxEnergy, newMBX - oldMBX, 1e-6);
}


// With a single trial for each growth stage, the rigid proposal is uniform. The Rosenbluth
// factor and dual-cutoff correction must collapse to the ordinary GCMC energy difference.
// Compare both the surrogate ratio and the induction-corrected ratio with full-state energies.
TEST(MBX, SingleTrialDualCutoffGrandCanonicalRatio)
{
  ForceField ff = ForceField::makeZeoliteForceField(12.0, true, true, true);
  ff.settings.useDualCutOff = true;
  ff.settings.dualCutOff = 3.5;
  ff.settings.numberOfTrialDirections = 1;
  ff.settings.numberOfFirstBeadPositions = 1;
  ff.settings.numberOfTorsionTrialDirections = 1;
  Component co2 = Component::makeCO2(ff, 0, true);
  co2.name = "co2";
  std::swap(co2.definedAtoms[0], co2.definedAtoms[1]);
  co2.fugacityCoefficient = 1.0;
  co2.molFraction = 1.0;
  co2.idealGasRosenbluthWeight = 1.0;
  System system(ff, std::nullopt, false, 300.0, 1e4, 1.0, Framework::makeMFI(ff, int3(2, 2, 2)),
                {co2}, {}, {2}, 5);
  system.configureMBX(MBX_SETTINGS_FILE);
  // The reuse of state energies is on by default. This test sets it to off, and the copy below keeps the value.
  // Each full-state energy is then an independent MBX evaluation.
  system.mbx.reuseStateEnergy = false;
  system.mbx.delayedAcceptance = false;  // the ratios below are those of the single test on the MBX energy
  for (std::size_t i = 0; i < 2; ++i)
  {
    auto atoms = system.spanOfMolecule(0, i);
    const double y = i == 0 ? 6.97475 : 2.97475;
    atoms[0].position = {10.011, y, 0.0};
    atoms[1].position = {10.011, y, 1.149};
    atoms[2].position = {10.011, y, -1.149};
  }

  // Exact deletion endpoints are constructed independently of the CBMC trial kernel.
  System one = system;
  one.deleteMolecule(0, 1, one.spanOfMolecule(0, 1));
  std::array<double, 7> oldTerms{}, newTerms{};
  const double exactOld = system.computeTotalEnergies(std::span<double>(oldTerms)).potentialEnergy();
  const double exactNew = one.computeTotalEnergies(std::span<double>(newTerms)).potentialEnergy();
  // The reference potential has the direct polarization (the dipoles in the field of the permanent charges): the
  // full potential adds the mutual induction to it, the induced energy minus the direct polarization.
  const double inductionDifference = ((newTerms[6] - one.mbxDirectPolarization()) -
                                      (oldTerms[6] - system.mbxDirectPolarization())) /
                                     Units::EnergyToKCalPerMol;
  ASSERT_GT(std::abs(inductionDifference * system.beta), 1.e-5);
  // (and it is the smaller part of the induction)
  EXPECT_LT(std::abs(inductionDifference), std::abs(newTerms[6] - oldTerms[6]) / Units::EnergyToKCalPerMol);
  system.mbx.blockSurrogate = one.mbx.blockSurrogate = true;
  system.runningEnergies = system.computeTotalEnergies();
  const double surrogateOld = system.runningEnergies.potentialEnergy();
  const double surrogateNew = one.computeTotalEnergies().potentialEnergy();
  const double mutualNew = (newTerms[6] - one.mbxDirectPolarization()) / Units::EnergyToKCalPerMol;
  ASSERT_NEAR((exactNew - exactOld) - (surrogateNew - surrogateOld), inductionDifference, 1.e-6);

  // Choose the fugacity so the unbiased deletion ratio is 2 and the native deletion really occurs.
  const double volume = system.simulationBox.volume;
  const double expectedDeletionRatio = 2.0;
  system.pressure = 2.0 * std::exp(-system.beta * (surrogateNew - surrogateOld)) /
                    (expectedDeletionRatio * system.beta * volume);
  RandomNumber random(41431);
  const auto [deleted, deletionWeights] = MC_Moves::deletionMoveCBMC(random, system, 0, 1);
  ASSERT_TRUE(deleted.has_value());
  ASSERT_EQ(1uz, system.numberOfIntegerMoleculesPerComponent[0]);
  EXPECT_NEAR(std::log(deletionWeights.x), std::log(expectedDeletionRatio), 1.e-7);
  EXPECT_NEAR(deleted->potentialEnergy(), surrogateOld - surrogateNew, 1.e-6);
  const double deletionLogPrefactor = std::log(2.0 / (system.beta * system.pressure * volume));
  EXPECT_NEAR(std::log(deletionWeights.x) - system.beta * inductionDifference,
              deletionLogPrefactor - system.beta * (exactNew - exactOld), 1.e-7);
  system.runningEnergies = system.computeTotalEnergies();

  // With K=1 the insertion trial uses the same uniform measure. Use a high fugacity to obtain
  // an accepted candidate in a short run, then recompute both targets directly at its coordinates.
  system.pressure = 1.e8 / (system.beta * volume);
  for (std::size_t i = 0; i < 512; ++i)
  {
    const auto [added, insertionWeights] = MC_Moves::insertionMoveCBMC(random, system, 0);
    if (!added) continue;
    ASSERT_EQ(2uz, system.numberOfIntegerMoleculesPerComponent[0]);
    const double surrogateFinal = system.computeTotalEnergies().potentialEnergy();
    system.mbx.blockSurrogate = false;
    std::array<double,7> finalTerms{};
    const double fullFinal = system.computeTotalEnergies(std::span<double>(finalTerms)).potentialEnergy();
    // (the mutual induction again: what the full potential adds to the reference)
    const double inductionIncrease =
        (finalTerms[6] - system.mbxDirectPolarization()) / Units::EnergyToKCalPerMol - mutualNew;
    const double insertionLogPrefactor = std::log(system.beta * system.pressure * volume / 2.0);
    ASSERT_GT(std::abs(inductionIncrease * system.beta), 1.e-5);
    EXPECT_NEAR(added->potentialEnergy(), surrogateFinal - surrogateNew, 1.e-6);
    EXPECT_NEAR(std::log(insertionWeights.z),
                insertionLogPrefactor - system.beta * (surrogateFinal - surrogateNew), 1.e-7);
    EXPECT_NEAR(std::log(insertionWeights.z) - system.beta * inductionIncrease,
                insertionLogPrefactor - system.beta * (fullFinal - exactNew), 1.e-7);
    return;
  }
  FAIL() << "No successful insertion to compare with the independently evaluated target";
}

// Positive fugacity tests the physical energy correction; zero fugacity tests the log prefactor's limit.
TEST(MBX, ConventionalDeletionUsesFullMBXAndHandlesZeroFugacity)
{
  ForceField ff = ForceField::makeZeoliteForceField(12.0, true, true, true);
  auto co2 = Component::makeCO2(ff, 0, true);
  co2.name = "co2";
  std::swap(co2.definedAtoms[0], co2.definedAtoms[1]);
  System start(ff, std::nullopt, false, 300.0, 1e4, 1.0, Framework::makeMFI(ff, int3(2, 2, 2)),
               {co2}, {}, {1}, 5);
  start.configureMBX(MBX_SETTINGS_FILE);
  start.mbx.delayedAcceptance = false;  // the ratio below is that of the single test on the MBX energy
  auto atoms = start.spanOfMolecule(0, 0);
  atoms[0].position = {10.011, 6.97475, 0.0};
  atoms[1].position = {10.011, 6.97475, 1.149};
  atoms[2].position = {10.011, 6.97475, -1.149};
  start.components[0].fugacityCoefficient = 1.0;
  start.components[0].molFraction = 1.0;
  const double u1 = (start.runningEnergies = start.computeTotalEnergies()).potentialEnergy();
  auto empty = start;
  empty.deleteMolecule(0, 0, empty.spanOfMolecule(0, 0));
  const double u0 = empty.computeTotalEnergies().potentialEnergy();
  const double pressureForRatioTwo = std::exp(-start.beta * (u0 - u1)) /
                                     (2.0 * start.beta * start.simulationBox.volume);
  for (const double pressure : {pressureForRatioTwo, 0.0})
  {
    auto system = start;
    system.pressure = pressure;
    RandomNumber rng(15733);
    const auto [delta, weights] = MC_Moves::deletionMove(rng, system, 0, 0);
    ASSERT_TRUE(delta.has_value());
    EXPECT_EQ(system.numberOfIntegerMoleculesPerComponent[0], 0uz);
    if (pressure > 0.0)
    {
      EXPECT_NEAR(weights.x, 2.0, 1e-6);
    }
    else
    {
      EXPECT_GE(weights.x, 1.0);
      system.runningEnergies = system.computeTotalEnergies();
      const auto [insertion, insertWeights] = MC_Moves::insertionMove(rng, system, 0);
      EXPECT_FALSE(insertion.has_value());
      EXPECT_EQ(insertWeights.z, 0.0);
    }
  }
}

TEST(MBX, FrameworkSiteFieldsPreserveTrialEnergies)
{
  ForceField ff = ForceField::makeZeoliteForceField(12.0, true, true, true);
  auto co2 = Component::makeCO2(ff, 0, true);
  co2.name = "co2";
  std::swap(co2.definedAtoms[0], co2.definedAtoms[1]);
  co2.molFraction = 1.0;
  co2.fugacityCoefficient = 1.0;
  System start(ff, std::nullopt, false, 300.0, 1e4, 1.0, Framework::makeMFI(ff, int3(2, 2, 2)),
               {co2}, {}, {2}, 5);
  start.configureMBX(MBX_SETTINGS_FILE);
  for (std::size_t i = 0; i < 2; ++i)
  {
    auto atoms = start.spanOfMolecule(0, i);
    const double y = i == 0 ? 6.97475 : 2.97475;
    atoms[0].position = {10.011, y, 0.0};
    atoms[1].position = {10.011, y, 1.149};
    atoms[2].position = {10.011, y, -1.149};
  }

  struct Trace
  {
    std::vector<std::array<double, 7>> terms;  // MBX components in kcal/mol, including permanent and induction.
    double rejectedDeletionLogRatio{};
  };
  auto evaluateHistory = [&](bool reuseSites, bool reuseEnergy, bool surrogate)
  {
    System s = start;
    s.mbx.cacheFrameworkField = true;
    s.mbx.reuseStateEnergy = reuseEnergy;
    s.mbx.reuseFrameworkSiteFields = reuseSites;
    s.mbx.blockSurrogate = surrogate;
    Trace trace;
    auto record = [&](std::optional<std::size_t> removed = {}, std::span<const Atom> proposal = {})
    {
      auto& terms = trace.terms.emplace_back();
      s.mbxEnergy(0, removed, proposal, &terms);
    };
    s.runningEnergies = s.computeTotalEnergies();
    record();

    // Force a native conventional deletion to reach the Metropolis draw and be rejected.
    s.pressure = 1.e20 / (s.beta * s.simulationBox.volume);
    RandomNumber rng(15733);
    const auto [deleted, weights] = MC_Moves::deletionMove(rng, s, 0, 0);
    EXPECT_FALSE(deleted.has_value());
    EXPECT_GT(weights.x, 0.0);
    EXPECT_LT(weights.x, 1.0);
    trace.rejectedDeletionLogRatio = std::log(weights.x);

    auto first = s.spanOfMolecule(0, 0);
    std::vector<Atom> initial(first.begin(), first.end());
    auto oneSite = initial;
    oneSite[2].position.z -= 0.01;
    record(0, oneSite);  // Isolated energy probe with one oxygen displaced by 0.01 Angstrom.
    auto rotation = initial;
    translateAndRotateMolecule(rotation, {0.0, 0.0, 0.0}, {0.35, 0.0, 0.0});
    record(0, rotation);  // The central site stays fixed. The two O sites move.
    record();             // Discard the trial and recover the retained configuration.
    record(0, initial);   // Append the same molecule last, changing MBX ordering.
    record(0);            // Delete the first molecule while the other one stays in place.
    s.deleteMolecule(0, 0, first);
    record();             // Storage indices are compacted by the actual deletion.
    record({}, initial);  // Reverse insertion, then discard it.
    record();

    // Same guest sites after moving the charged rigid host; its field must be invalidated.
    for (Atom& atom : s.spanOfFrameworkAtoms()) atom.position.x += 0.25;
    s.refreshMBXFrameworkEnergy();
    record();
    record();  // The retained configuration may hit again without constructing an MBX system.

    s.spanOfFrameworkAtoms()[0].charge += 0.125;
    s.refreshMBXFrameworkEnergy();
    record();
    s.simulationBox = SimulationBox(42.0, 40.25, 31.5);
    s.refreshMBXFrameworkEnergy();
    record();

    const auto initialModel = s.mbx.settings;
    auto changedModel = nlohmann::json::parse(initialModel);
    changedModel["MBX"]["alpha_ewald_elec"] = 0.385;
    s.mbx.settings = changedModel.dump();
    s.refreshMBXFrameworkEnergy();
    record();
    s.mbx.settings = initialModel;
    s.refreshMBXFrameworkEnergy();
    record();
    return trace;
  };

  for (bool surrogate : {false, true})
  {
    SCOPED_TRACE(surrogate ? "surrogate" : "full");
    const auto uncached = evaluateHistory(false, false, surrogate);
    for (bool reuseEnergy : {false, true})
    {
      SCOPED_TRACE(reuseEnergy ? "state and site caches" : "site cache only");
      const auto cached = evaluateHistory(true, reuseEnergy, surrogate);
      ASSERT_EQ(uncached.terms.size(), cached.terms.size());
      EXPECT_NEAR(uncached.rejectedDeletionLogRatio, cached.rejectedDeletionLogRatio, 1e-10);
      for (std::size_t i = 0; i < uncached.terms.size(); ++i)
      {
        SCOPED_TRACE(i);
        for (std::size_t term = 0; term < uncached.terms[i].size(); ++term)
          EXPECT_NEAR(uncached.terms[i][term], cached.terms[i][term], 1e-10);
      }
      EXPECT_GT(std::abs(cached.terms.back()[5] - cached.terms[cached.terms.size() - 2][5]), 1.e-8);
    }
  }
}

TEST(MBX, CachedWaterAndIonMixturesMatchExplicitEnergies)
{
  ForceField ff = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const std::vector<Atom> waterAtoms{
      Atom({0.0, 0.0, 0.0}, -0.672, 1.0, 0, 9, 0, false, false),
      Atom({0.0, 0.757, 0.586}, 0.336, 1.0, 0, 10, 0, false, false),
      Atom({0.0, -0.757, 0.586}, 0.336, 1.0, 0, 10, 0, false, false)};
  Component water(ff, "h2o", 647.1, 2.2e7, 0.344, waterAtoms, {}, {}, 5, 21);
  Component sodium(ff, "na+", 1.0, 1.0, 0.0, {Atom({0.0, 0.0, 0.0}, 1.0, 1.0, 0, 4, 1, false, false)}, {}, {}, 5, 21);
  Component chloride(ff, "cl-", 1.0, 1.0, 0.0, {Atom({0.0, 0.0, 0.0}, -1.0, 1.0, 0, 5, 2, false, false)}, {}, {}, 5, 21);

  for (bool withHost : {false, true})
  {
    SCOPED_TRACE(withHost ? "charged framework" : "bulk");
    std::optional<Framework> framework;
    if (withHost) framework.emplace(Framework::makeMFI(ff, int3(2, 2, 2)));
    System initial(ff, SimulationBox(40.0, 40.0, 40.0), false, 300.0, 1.e4, 1.0, framework,
                   {water, sodium, chloride}, {}, {1, 1, 0}, 5);
    if (withHost) initial.spanOfFrameworkAtoms()[0].charge += 0.125;
    initial.configureMBX(MBX_SETTINGS_FILE);
    auto waterSites = initial.spanOfMolecule(0, 0);
    for (std::size_t i = 0; i < waterSites.size(); ++i)
      waterSites[i].position = double3(10.011, 6.97475, 0.0) + waterAtoms[i].position;
    initial.spanOfMolecule(1, 0)[0].position = {10.011, 3.77475, 0.0};

    auto history = [&](bool useHost, bool useSites, bool useEnergy)
    {
      auto s = initial;
      s.mbx.cacheFrameworkField = useHost;
      s.mbx.reuseFrameworkSiteFields = useSites;
      s.mbx.reuseStateEnergy = useEnergy;
      std::vector<std::array<double, 7>> energies;
      auto record = [&](std::size_t component, std::optional<std::size_t> removed = {}, std::span<const Atom> trial = {})
      {
        s.mbxEnergy(component, removed, trial, &energies.emplace_back());
      };
      // The water M site is generated by MBX. Replacing water appends it after the sodium ion.
      const auto currentWater = s.spanOfMolecule(0, 0);
      auto moved = std::vector<Atom>(currentWater.begin(), currentWater.end());
      translateAndRotateMolecule(moved, {0.05, 0.12, -0.03}, {0.15, -0.08, 0.03});
      for (bool surrogate : {false, true, false})
      {
        s.mbx.blockSurrogate = surrogate;
        record(0);
        record(0, 0, currentWater);
        record(0, 0, moved);
        record(0);
      }

      auto cation = s.spanOfMolecule(1, 0);
      const auto cationTrial = std::vector<Atom>(cation.begin(), cation.end());
      auto anionTrial = s.components[2].atoms;
      anionTrial[0].position = cationTrial[0].position;
      s.deleteMolecule(1, 0, cation);
      record(1, {}, cationTrial);
      record(2, {}, anionTrial);
      record(1, {}, cationTrial);
      EXPECT_GT(std::abs(energies[12][5] - energies[13][5]), 0.01);
      return energies;
    };

    const auto explicitEnergies = history(false, false, false);
    for (bool useEnergy : {false, true})
    {
      const auto cached = history(true, true, useEnergy);
      ASSERT_EQ(explicitEnergies.size(), cached.size());
      for (std::size_t i = 0; i < cached.size(); ++i)
      {
        SCOPED_TRACE(i);
        for (std::size_t term = 0; term < cached[i].size(); ++term)
          EXPECT_NEAR(explicitEnergies[i][term], cached[i][term], 1.e-7);  // kcal/mol per box
      }
    }
  }
}

TEST(MBX, BulkWaterReferenceInvalidatesChangedTemplate)
{
  ForceField ff = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const std::vector<Atom> waterAtoms{Atom({0.0, 0.0, 0.0}, -0.672, 1.0, 0, 9, 0, false, false),
                                     Atom({0.0, 0.757, 0.586}, 0.336, 1.0, 0, 10, 0, false, false),
                                     Atom({0.0, -0.757, 0.586}, 0.336, 1.0, 0, 10, 0, false, false)};
  Component water(ff, "h2o", 647.1, 2.2e7, 0.344, waterAtoms, {}, {}, 5, 21);
  System system(ff, SimulationBox(26.0, 26.0, 26.0), false, 298.0, 1.e5, 1.0, std::nullopt, {water}, {}, {2}, 5);
  system.configureMBX(MBX_SETTINGS_FILE);
  for (std::size_t m = 0; m < 2; ++m)
  {
    auto sites = system.spanOfMolecule(0, m);
    for (std::size_t i = 0; i < 3; ++i)
      sites[i].position = waterAtoms[i].position + double3(5.0 + 3.0 * static_cast<double>(m), 5.0, 5.0);
  }
  ASSERT_EQ(system.mbxGuestEwaldIneligibility(), "");
  system.mbx.blockSurrogate = true;
  system.mbx.blockGuestEwaldActive = true;
  const double original = system.mbxEnergy();
  const auto position = system.components[0].atoms[1].position;
  system.components[0].atoms[1].position.y += 0.08;
  const double changed = system.mbxEnergy();
  System fresh = system;
  EXPECT_NEAR(changed, fresh.mbxEnergy(), 1.e-8);
  EXPECT_GT(std::abs(original - changed), 1.e-3);
  system.components[0].atoms[1].position = position;
  EXPECT_NEAR(original, system.mbxEnergy(), 1.e-8);
}
