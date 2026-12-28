#include <gtest/gtest.h>

import std;

import units;
import int3;
import double3;
import double4;
import atom;
import forcefield;
import simulationbox;
import framework;
import van_der_waals_potential;
import vdwparameters;
import intra_molecular_potentials;
import intra_molecular_exclusions;
import potential_pair_vdw;
import potential_pair_derivatives;
import potential_pair_coulomb;
import interactions_internal;
import component;
import system;

namespace
{
// Seed the framework van der Waals pair list exactly as the construction path does: one entry per
// unordered atom pair at the minimum image. This makes the list non-empty (so the replica regeneration
// engages) and provides the minimum-image baseline for cells large enough not to need replicas.
void seedMinimumImageVanDerWaals(Framework& framework, const ForceField& forceField, const SimulationBox& box)
{
  framework.intraMolecularPotentials.vanDerWaals.clear();
  framework.intraMolecularImageShifts.vanDerWaals.clear();
  const std::vector<Atom>& atoms = framework.atoms;
  for (std::size_t i = 0; i + 1 < atoms.size(); ++i)
  {
    for (std::size_t j = i + 1; j < atoms.size(); ++j)
    {
      const std::size_t typeA = static_cast<std::size_t>(atoms[i].type);
      const std::size_t typeB = static_cast<std::size_t>(atoms[j].type);
      const double4 parameters = forceField(typeA, typeB).parameters;
      framework.intraMolecularPotentials.vanDerWaals.emplace_back(
          std::array<std::size_t, 2>{i, j}, VDWParameters::Type::LennardJones,
          std::vector<double>{parameters.x * Units::EnergyToKelvin, parameters.y, parameters.z, parameters.w}, 1.0);

      const double3 raw = atoms[i].position - atoms[j].position;
      const double3 wrapped = box.applyPeriodicBoundaryConditions(raw);
      const double3 fractional = box.inverseCell * (raw - wrapped);
      const int3 shift(static_cast<int>(std::llround(fractional.x)), static_cast<int>(std::llround(fractional.y)),
                       static_cast<int>(std::llround(fractional.z)));
      framework.intraMolecularImageShifts.vanDerWaals.push_back({int3{}, shift});
    }
  }
}

// Independent reference: the full symmetric lattice sum E = 1/2 sum_{i,j,n, (i,n)!=(j,0)} U(r_i - r_j - L n)
// over every periodic image within the cutoff. Enumerated over all shells (positive and negative) with a
// 1/2 prefactor, i.e. a different code path from the implementation's (i<j, all images) + (self, positive
// half-shell) enumeration, so agreement validates the double-counting and self-image bookkeeping.
double bruteForceLatticeVanDerWaals(const std::vector<Atom>& atoms, const ForceField& forceField,
                                    const SimulationBox& box, double cutOff, int shells)
{
  const double cutOffSquared = cutOff * cutOff;
  double energy = 0.0;
  for (std::size_t i = 0; i < atoms.size(); ++i)
  {
    for (std::size_t j = 0; j < atoms.size(); ++j)
    {
      const std::size_t typeA = static_cast<std::size_t>(atoms[i].type);
      const std::size_t typeB = static_cast<std::size_t>(atoms[j].type);
      for (int a = -shells; a <= shells; ++a)
      {
        for (int b = -shells; b <= shells; ++b)
        {
          for (int c = -shells; c <= shells; ++c)
          {
            if (i == j && a == 0 && b == 0 && c == 0) continue;
            const double3 dr = atoms[i].position - (atoms[j].position + box.cell * double3(static_cast<double>(a),
                                                                                           static_cast<double>(b),
                                                                                           static_cast<double>(c)));
            const double rr = double3::dot(dr, dr);
            if (rr < cutOffSquared)
            {
              energy += 0.5 * Potentials::potentialVDW<0>(forceField, 1.0, 1.0, rr, typeA, typeB).energy;
            }
          }
        }
      }
    }
  }
  return energy;
}

Framework makeSmallFramework(const ForceField& forceField, const SimulationBox& box)
{
  const std::vector<Atom> atoms{Atom({0.10, 0.15, 0.20}, 0.0, 1.0, 0, 0, 0, 0, true),
                                Atom({0.60, 0.35, 0.80}, 0.0, 1.0, 0, 0, 0, 0, true),
                                Atom({0.30, 0.70, 0.45}, 0.0, 1.0, 0, 0, 0, 0, true)};
  Framework framework(forceField, "replica-test", box, 1, atoms, atoms, int3(1, 1, 1));
  framework.rigid = false;
  return framework;
}
}  // namespace

// With a fixed cutoff larger than half the cell, the regenerated replica list must reproduce the exact
// periodic lattice van der Waals energy computed by an independent brute-force sum over image cells.
TEST(framework_vdw_replicas, replica_energy_matches_brute_force_lattice_sum)
{
  const double cutOff = 10.0;
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{100.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, cutOff, cutOff, cutOff, false, false, false);
  const SimulationBox box(8.0, 8.0, 8.0);  // width 8 < 2 * cutOff, so a single minimum image is insufficient

  Framework framework = makeSmallFramework(forceField, box);
  seedMinimumImageVanDerWaals(framework, forceField, box);
  framework.regenerateVanDerWaalsImageList(forceField, box, cutOff);

  const double replicaEnergy =
      Interactions::computeFrameworkIntraMolecularEnergy(forceField, framework, box, framework.atoms).intraVDW;
  const double referenceEnergy = bruteForceLatticeVanDerWaals(framework.atoms, forceField, box, cutOff, 4);

  EXPECT_NEAR(replicaEnergy, referenceEnergy, 1.0e-6 * (1.0 + std::abs(referenceEnergy)));
}

// When the cell is at least twice the cutoff the minimum image is exact and regeneration must be a no-op,
// leaving the construction-time list (and hence the energy) untouched.
TEST(framework_vdw_replicas, large_cell_is_left_as_single_minimum_image)
{
  const double cutOff = 10.0;
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{100.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, cutOff, cutOff, cutOff, false, false, false);
  const SimulationBox box(25.0, 25.0, 25.0);  // width 25 >= 2 * cutOff

  Framework framework = makeSmallFramework(forceField, box);
  seedMinimumImageVanDerWaals(framework, forceField, box);
  const std::size_t entriesBefore = framework.intraMolecularPotentials.vanDerWaals.size();

  framework.regenerateVanDerWaalsImageList(forceField, box, cutOff);

  EXPECT_EQ(framework.intraMolecularPotentials.vanDerWaals.size(), entriesBefore);

  const double replicaEnergy =
      Interactions::computeFrameworkIntraMolecularEnergy(forceField, framework, box, framework.atoms).intraVDW;
  const double referenceEnergy = bruteForceLatticeVanDerWaals(framework.atoms, forceField, box, cutOff, 2);
  EXPECT_NEAR(replicaEnergy, referenceEnergy, 1.0e-6 * (1.0 + std::abs(referenceEnergy)));
}

// A small cell with a Fixed group {0, 1}, a Rigid five-atom chain {2..6} and a Flexible atom {7}. Fixed atoms have no energy
// among themselves in any image, and neither has a Rigid group in its own geometry (the minimum-image pairs). A Rigid
// atom does interact with the replicas of its group: that distance changes when the group rotates.
TEST(framework_vdw_replicas, replicas_respect_fixed_and_rigid_groups)
{
  const double cutOff = 13.0;
  ForceField forceField({{"C", true, 12.0, 0.0, 0.0, 6, true}}, {{100.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, cutOff, cutOff, cutOff, false, false, false);
  const SimulationBox box(12.0, 12.0, 12.0);
  std::vector<Atom> atoms;
  // chains with ~1.45 A spacing, the bond detection connects the atoms of each group
  // (the chain ends are a nonbonded pair of the group, closer than half the cell)
  for (const double3& position : {double3(1.0, 1.0, 1.0), double3(2.4, 1.3, 1.0), double3(3.0, 6.0, 6.0),
                                  double3(4.4, 6.3, 6.0), double3(5.8, 5.8, 6.0), double3(7.2, 6.3, 6.0),
                                  double3(8.6, 6.0, 6.0), double3(1.5, 10.0, 10.0)})
  {
    atoms.push_back(Atom(position / 12.0, 0.0, 1.0, 0, 0, 0, 0, true));
  }
  Framework framework(forceField, "replica-groups", box, 1, atoms, atoms, int3(1, 1, 1));

  const std::filesystem::path definition = std::filesystem::temp_directory_path() / "raspa3-replica-groups.json";
  std::ofstream(definition) << R"({"Type": "Flexible",
                                   "Groups": [{"Type": "Fixed", "Atoms": [0, 1]},
                                              {"Type": "Rigid", "Atoms": [2, 3, 4, 5, 6]},
                                              {"Type": "Flexible", "Atoms": [7]}],
                                   "Intra14VanDerWaalsScalingValue": 0.0,
                                   "Intra14ChargeChargeScalingValue": 0.0})";
  framework.readFrameworkDefinition(forceField, definition.string());
  std::filesystem::remove(definition);
  ASSERT_TRUE(framework.isMixed());

  framework.regenerateVanDerWaalsImageList(forceField, box, cutOff);

  const auto isFixed = [](std::size_t atom) { return atom < 2; };
  const auto isRigid = [](std::size_t atom) { return atom >= 2 && atom < 7; };
  const auto minimumImageShift = [&](std::size_t i, std::size_t j)
  {
    const double3 raw = framework.atoms[i].position - framework.atoms[j].position;
    const double3 fractional = box.inverseCell * (raw - box.applyPeriodicBoundaryConditions(raw));
    return int3(static_cast<int>(std::llround(fractional.x)), static_cast<int>(std::llround(fractional.y)),
                static_cast<int>(std::llround(fractional.z)));
  };

  std::vector<std::size_t> rigidReplicaTerms;
  std::size_t fixedRigidTerms{0};
  const auto& terms = framework.intraMolecularPotentials.vanDerWaals;
  for (std::size_t index = 0; index < terms.size(); ++index)
  {
    const std::size_t i = terms[index].identifiers[0];
    const std::size_t j = terms[index].identifiers[1];
    const int3 shift = framework.intraMolecularImageShifts.vanDerWaals[index][1];
    EXPECT_FALSE(isFixed(i) && isFixed(j)) << "pair " << i << " " << j;
    if (i != j && isRigid(i) && isRigid(j))
    {
      const int3 minimum = minimumImageShift(i, j);
      EXPECT_FALSE(shift.x == minimum.x && shift.y == minimum.y && shift.z == minimum.z) << "pair " << i << " " << j;
    }
    if (isRigid(i) && isRigid(j) && i != j) rigidReplicaTerms.push_back(index);
    if ((isFixed(i) && isRigid(j)) || (isRigid(i) && isFixed(j))) ++fixedRigidTerms;
  }
  EXPECT_GT(fixedRigidTerms, 0uz);
  ASSERT_FALSE(rigidReplicaTerms.empty());

  // those replica terms are real: their energy depends on the orientation of the group
  const auto replicaEnergy = [&](const std::array<double3, 5>& positions)
  {
    double energy{0.0};
    for (const std::size_t index : rigidReplicaTerms)
    {
      const std::size_t i = terms[index].identifiers[0];
      const std::size_t j = terms[index].identifiers[1];
      const int3 shift = framework.intraMolecularImageShifts.vanDerWaals[index][1];
      const double3 dr = positions[i - 2] - (positions[j - 2] + box.cell * double3(static_cast<double>(shift.x),
                                                                                  static_cast<double>(shift.y),
                                                                                  static_cast<double>(shift.z)));
      energy += Potentials::potentialVDW<0>(forceField, 1.0, 1.0, double3::dot(dr, dr), 0, 0).energy;
    }
    return energy;
  };
  std::array<double3, 5> positions{};
  double3 center{};
  for (std::size_t k = 0; k < 5; ++k)
  {
    positions[k] = framework.atoms[k + 2].position;
    center = center + positions[k] / 5.0;
  }
  std::array<double3, 5> rotated{};
  const double cosine = std::cos(0.5);
  const double sine = std::sin(0.5);
  for (std::size_t k = 0; k < 5; ++k)
  {
    const double3 d = positions[k] - center;
    rotated[k] = center + double3(cosine * d.x - sine * d.y, sine * d.x + cosine * d.y, d.z);
  }
  EXPECT_GT(std::abs(replicaEnergy(rotated) - replicaEnergy(positions)), 1e-3);
}

// One atom per small cell: the generated home-cell pair list is empty (no pairs), but the atom interacts with its own
// periodic images within the cutoff. The regeneration returned on the empty list and dropped them all; it now returns
// only for a framework whose list was never generated (no connectivity table either).
TEST(framework_vdw_replicas, empty_generated_list_still_gets_the_periodic_images)
{
  const double cutOff = 10.0;
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{100.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, cutOff, cutOff, cutOff, false, false, false);
  const SimulationBox box(4.0, 4.5, 5.0);
  const std::vector<Atom> atoms{Atom({0.1, 0.2, 0.3}, 0.0, 1.0, 0, 0, 0, 0, true)};
  Framework framework(forceField, "single-atom", box, 1, atoms, atoms, int3(1, 1, 1));
  framework.rigid = false;
  framework.generateIntraMolecularPotentials(forceField);
  ASSERT_TRUE(framework.intraMolecularPotentials.vanDerWaals.empty());

  framework.regenerateVanDerWaalsImageList(forceField, box, cutOff);
  const double replicaEnergy =
      Interactions::computeFrameworkIntraMolecularEnergy(forceField, framework, box, framework.atoms).intraVDW;
  const double referenceEnergy = bruteForceLatticeVanDerWaals(framework.atoms, forceField, box, cutOff, 4);
  EXPECT_LT(referenceEnergy, -1.0);
  EXPECT_NEAR(replicaEnergy, referenceEnergy, 1.0e-6 * (1.0 + std::abs(referenceEnergy)));
}

// A framework 1-4 pair takes the 1-4 parameters of the force field (as the 1-4 pairs of a molecule do), also with a
// 1-4 scaling of one (as in CHARMM); before, it used the regular table, and the 1-4 pair was recognized by a scaling
// other than one only.
TEST(framework_vdw_replicas, framework_one_four_pairs_use_the_one_four_parameters)
{
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{100.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, false, false, false);
  forceField.setPair14SelfInteraction(0, VDWParameters(40.0, 3.4));
  forceField.preComputeCutOffDependentParameters();

  // a trans-planar butane-like chain, far from its periodic images: one 1-4 pair (0, 3), all others 1-2 or 1-3
  const SimulationBox box(30.0, 30.0, 30.0);
  const std::array<double3, 4> positions{double3(10.0, 10.0, 10.0), double3(11.26, 10.89, 10.0),
                                         double3(12.52, 10.0, 10.0), double3(13.78, 10.89, 10.0)};
  std::vector<Atom> atoms;
  for (const double3& position : positions) atoms.emplace_back(box.inverseCell * position, 0.0, 1.0, 0, 0, 0, 0, true);

  for (const double scaling : {1.0, 0.5})
  {
    Framework framework(forceField, "chain", box, 1, atoms, atoms, int3(1, 1, 1));
    framework.rigid = false;
    framework.intra14VanDerWaalsScaling = scaling;
    framework.generateIntraMolecularPotentials(forceField);
    ASSERT_EQ(framework.intraMolecularPotentials.vanDerWaals.size(), 1uz);

    const double3 dr = framework.atoms[0].position - framework.atoms[3].position;
    const double expected =
        scaling * Potentials::potentialVDW<0>(forceField.pair14(0, 0), 1.0, 1.0, double3::dot(dr, dr)).energy;
    const double energy =
        Interactions::computeFrameworkIntraMolecularEnergy(forceField, framework, box, framework.atoms).intraVDW;
    EXPECT_NEAR(energy, expected, 1e-10 * std::abs(expected)) << "scaling " << scaling;
    EXPECT_GT(std::abs(expected -
                       scaling * Potentials::potentialVDW<0>(forceField, 1.0, 1.0, double3::dot(dr, dr), 0, 0).energy),
              1.0);
  }
}

// The Coulomb pairs are replicated like the van der Waals pairs when the Coulomb cutoff is more than half the cell:
// every pair image and every self image inside it, as the brute-force lattice sum. They were left at the single
// minimum image (and without the self images) while the van der Waals pairs were replicated.
TEST(framework_vdw_replicas, coulomb_replica_energy_matches_brute_force_lattice_sum)
{
  const double cutOff = 10.0;
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{100.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, cutOff, cutOff, cutOff, false, false, true);
  forceField.chargeMethod = ForceField::ChargeMethod::Coulomb;
  const SimulationBox box(8.0, 8.0, 8.0);
  const std::vector<Atom> atoms{Atom({0.10, 0.15, 0.20}, 0.5, 1.0, 0, 0, 0, 0, true),
                                Atom({0.60, 0.35, 0.80}, -0.3, 1.0, 0, 0, 0, 0, true),
                                Atom({0.30, 0.70, 0.45}, -0.2, 1.0, 0, 0, 0, 0, true)};
  Framework framework(forceField, "coulomb-replica-test", box, 1, atoms, atoms, int3(1, 1, 1));
  framework.rigid = false;
  seedMinimumImageVanDerWaals(framework, forceField, box);
  framework.regenerateVanDerWaalsImageList(forceField, box, cutOff);

  const double replicaEnergy =
      Interactions::computeFrameworkIntraMolecularEnergy(forceField, framework, box, framework.atoms).intraCoul;
  double referenceEnergy = 0.0;
  for (std::size_t i = 0; i < framework.atoms.size(); ++i)
    for (std::size_t j = 0; j < framework.atoms.size(); ++j)
      for (int a = -4; a <= 4; ++a)
        for (int b = -4; b <= 4; ++b)
          for (int c = -4; c <= 4; ++c)
          {
            if (i == j && a == 0 && b == 0 && c == 0) continue;
            const double3 dr =
                framework.atoms[i].position - (framework.atoms[j].position + box.cell * double3(a, b, c));
            const double r = dr.length();
            if (r < cutOff)
              referenceEnergy +=
                  0.5 * Potentials::potentialCoulomb<0>(forceField, 1.0, 1.0, r, framework.atoms[i].charge,
                                                        framework.atoms[j].charge)
                            .energy;
          }
  ASSERT_GT(std::abs(referenceEnergy), 1.0);
  EXPECT_NEAR(replicaEnergy, referenceEnergy, 1.0e-8 * std::abs(referenceEnergy));
}

// In a cell at least twice the cutoff each pair is listed once, at the minimum image of the positions the list was
// made for. An atom that then moves across the half-box plane of its partner (a mobile ion, a long dynamics run)
// has another nearest image: the pair is evaluated there, and not at the image of the list (which put the pair at
// 26 A instead of 6 A here, and left it out).
TEST(framework_vdw_replicas, minimum_image_pairs_follow_the_atoms)
{
  const double cutOff = 10.0;
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{100.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, cutOff, cutOff, cutOff, false, false, false);
  const SimulationBox box(25.0, 25.0, 25.0);

  Framework framework = makeSmallFramework(forceField, box);
  seedMinimumImageVanDerWaals(framework, forceField, box);
  framework.regenerateVanDerWaalsImageList(forceField, box, cutOff);

  std::vector<Atom> moved = framework.atoms;
  moved[1].position = moved[0].position + double3(-20.0, 3.0, 0.0);
  const double energy = Interactions::computeFrameworkIntraMolecularEnergy(forceField, framework, box, moved).intraVDW;
  const double referenceEnergy = bruteForceLatticeVanDerWaals(moved, forceField, box, cutOff, 2);
  EXPECT_NE(referenceEnergy, 0.0);
  EXPECT_NEAR(energy, referenceEnergy, 1.0e-6 * (1.0 + std::abs(referenceEnergy)));
}

// A list replicated for a cell narrower than twice the cutoff goes back to the minimum-image list it replaced once the
// cell is wide enough again (a variable-cell minimization that grows past twice the cutoff), also when only one of the
// two cutoffs still needs the images. The pruned list of the narrow cell was kept for the rest of the run.
TEST(framework_vdw_replicas, a_cell_that_grows_past_twice_the_cutoff_gets_the_minimum_image_list_back)
{
  const double cutOff = 10.0;
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{100.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, cutOff, cutOff, cutOff, false, false, false);
  const SimulationBox narrow(8.0, 8.0, 8.0);
  const SimulationBox wide(25.0, 25.0, 25.0);

  Framework framework = makeSmallFramework(forceField, narrow);
  seedMinimumImageVanDerWaals(framework, forceField, narrow);
  const std::size_t entriesBefore = framework.intraMolecularPotentials.vanDerWaals.size();

  framework.regenerateVanDerWaalsImageList(forceField, narrow, cutOff);
  ASSERT_TRUE(framework.intraMolecularImageShifts.vanDerWaalsReplicated);
  ASSERT_GT(framework.intraMolecularPotentials.vanDerWaals.size(), entriesBefore);
  // a second narrow step keeps the list it replaced
  framework.regenerateVanDerWaalsImageList(forceField, narrow, cutOff);

  framework.regenerateVanDerWaalsImageList(forceField, wide, cutOff);
  EXPECT_FALSE(framework.intraMolecularImageShifts.vanDerWaalsReplicated);
  EXPECT_EQ(framework.intraMolecularPotentials.vanDerWaals.size(), entriesBefore);
  EXPECT_EQ(framework.intraMolecularImageShifts.vanDerWaals.size(), entriesBefore);

  // the atoms spread over the wide cell: pairs further apart than in the narrow cell, at their minimum images
  std::vector<Atom> spread = framework.atoms;
  for (Atom& atom : spread) atom.position = wide.cell * (narrow.inverseCell * atom.position);
  const double energy = Interactions::computeFrameworkIntraMolecularEnergy(forceField, framework, wide, spread).intraVDW;
  const double referenceEnergy = bruteForceLatticeVanDerWaals(spread, forceField, wide, cutOff, 2);
  EXPECT_NEAR(energy, referenceEnergy, 1.0e-6 * (1.0 + std::abs(referenceEnergy)));

  // only the van der Waals cutoff fits the cell: its list goes back, the Coulomb list stays replicated
  ForceField charged({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{100.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot,
                     cutOff, cutOff, cutOff, false, false, true);
  charged.chargeMethod = ForceField::ChargeMethod::Coulomb;
  Framework both = makeSmallFramework(charged, narrow);
  seedMinimumImageVanDerWaals(both, charged, narrow);
  both.regenerateVanDerWaalsImageList(charged, narrow, cutOff);
  ASSERT_TRUE(both.intraMolecularImageShifts.vanDerWaalsReplicated);
  ASSERT_TRUE(both.intraMolecularImageShifts.coulombsReplicated);
  both.regenerateVanDerWaalsImageList(charged, narrow, 3.5);
  EXPECT_FALSE(both.intraMolecularImageShifts.vanDerWaalsReplicated);
  EXPECT_TRUE(both.intraMolecularImageShifts.coulombsReplicated);
  EXPECT_EQ(both.intraMolecularPotentials.vanDerWaals.size(), entriesBefore);
}

// The periodic-image list of a narrow cell holds the images inside the cutoff at the positions it was made for and is
// not rebuilt as the atoms move in molecular dynamics or hybrid MC: a pair that came inside the cutoff later had no
// energy and no force. The dynamics refuses such a cell (the minimization rebuilds the list after every step).
TEST(framework_vdw_replicas, dynamics_refuses_a_mobile_framework_with_a_replicated_list)
{
  const double cutOff = 10.0;
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{100.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, cutOff, cutOff, cutOff, false, false, false);
  for (const double width : {8.0, 25.0})
  {
    SCOPED_TRACE(width);
    const SimulationBox box(width, width, width);
    Framework framework = makeSmallFramework(forceField, box);
    framework.generateIntraMolecularPotentials(forceField);
    System system(forceField, box, false, 300.0, 1.0e4, 1.0, {framework}, {}, {}, {}, 5);
    ASSERT_TRUE(system.framework.has_value());
    EXPECT_EQ(system.framework->hasReplicatedNonBondedPairs(), width < 2.0 * cutOff);
    if (width < 2.0 * cutOff)
    {
      EXPECT_THROW(system.requireSupportedDynamicsConstraints(), std::runtime_error);
    }
    else
    {
      EXPECT_NO_THROW(system.requireSupportedDynamicsConstraints());
    }
  }
}

// Beyond half the smallest perpendicular width of a skewed cell, rounding the fractional separation does not give
// the shortest image: in a hexagonal cell of 8 A the 1-4 pair at (0.4, 3.8, 0) A (3.82 A) rounds to the image one
// cell along b, at 5.40 A. The bonded image is the shortest one. The pair loop took the rounded one: the list of a
// large framework left the bonded 1-4 pair at full strength and scaled the image that is not bonded, and the listed
// pairs of a small framework gave that image the 1-4 parameters.
TEST(framework_vdw_replicas, the_bonded_image_in_a_skewed_cell_is_the_shortest_one)
{
  const double cutOff = 10.0;
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{100.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, cutOff, cutOff, cutOff, false, false, false);
  forceField.setPair14SelfInteraction(0, VDWParameters(40.0, 3.4));
  forceField.preComputeCutOffDependentParameters();

  const SimulationBox box(8.0, 8.0, 12.0, 0.5 * std::numbers::pi, 0.5 * std::numbers::pi, 2.0 * std::numbers::pi / 3.0);
  const double3 origin(2.0, 0.5, 5.0);
  const std::array<double3, 4> positions{origin, origin + double3(0.2, 1.2, 1.4), origin + double3(0.2, 2.6, 1.4),
                                         origin + double3(0.4, 3.8, 0.0)};
  {
    const double3 separation = positions[0] - positions[3];
    const double3 roundedImage = box.applyPeriodicBoundaryConditions(separation);
    ASSERT_GT(roundedImage.length(), separation.length() + 1.0);
    ASSERT_NEAR(box.shortestImage(separation, box.minimumImageRangeSquared()).length(), separation.length(), 1.0e-12);
  }
  std::vector<Atom> atoms;
  for (const double3& position : positions) atoms.emplace_back(box.inverseCell * position, 0.0, 1.0, 0, 0, 0, 0, true);

  const double scaling = 0.5;
  Framework listed(forceField, "skewed-chain", box, 1, atoms, atoms, int3(1, 1, 1));
  listed.rigid = false;
  listed.intra14VanDerWaalsScaling = scaling;
  listed.generateIntraMolecularPotentials(forceField);
  ASSERT_EQ(listed.connectivityTable.findAllBonds().size(), 3uz);
  ASSERT_FALSE(listed.usesImplicitPairs());

  // the same framework with the exclusion table of a large one in place of the listed pairs
  Framework implicit = listed;
  implicit.intraMolecularPotentials.vanDerWaals.clear();
  implicit.intraMolecularImageShifts.vanDerWaals.clear();
  implicit.intraMolecularPotentials.exclusions =
      IntraMolecularExclusions::fromPairs(4, {{0, 1}, {1, 2}, {2, 3}, {0, 2}, {1, 3}});
  implicit.intraMolecularPotentials.exclusions.setScaledPairs({{0, 3, scaling, 1.0, true}});
  ASSERT_TRUE(implicit.usesImplicitPairs());

  // every image inside the cutoff, the bonded image of a pair left out (1-2, 1-3) or scaled with the 1-4 parameters
  double reference = 0.0;
  for (std::size_t i = 0; i < positions.size(); ++i)
    for (std::size_t j = i; j < positions.size(); ++j)
      for (int a = -4; a <= 4; ++a)
        for (int b = -4; b <= 4; ++b)
          for (int c = -4; c <= 4; ++c)
          {
            const bool bondedImage = a == 0 && b == 0 && c == 0;
            if (bondedImage && j - i < 3) continue;
            const double3 dr = listed.atoms[i].position - (listed.atoms[j].position + box.cell * double3(a, b, c));
            const double rr = double3::dot(dr, dr);
            if (rr >= cutOff * cutOff) continue;
            reference += bondedImage
                             ? scaling * Potentials::potentialVDW<0>(forceField.pair14(0, 0), 1.0, 1.0, rr).energy
                             : (i == j ? 0.5 : 1.0) * Potentials::potentialVDW<0>(forceField, 1.0, 1.0, rr, 0, 0).energy;
          }
  ASSERT_GT(std::abs(reference), 1.0);

  for (Framework* framework : {&listed, &implicit})
  {
    SCOPED_TRACE(framework->usesImplicitPairs() ? "exclusion table" : "listed pairs");
    framework->regenerateVanDerWaalsImageList(forceField, box, cutOff);
    ASSERT_TRUE(framework->hasReplicatedNonBondedPairs());
    const double energy =
        Interactions::computeFrameworkIntraMolecularEnergy(forceField, *framework, box, framework->atoms).intraVDW;
    EXPECT_NEAR(energy, reference, 1.0e-8 * std::abs(reference));
  }
}
