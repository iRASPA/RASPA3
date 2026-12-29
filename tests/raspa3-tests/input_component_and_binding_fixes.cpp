#include <gtest/gtest.h>

#include "../test_support.hpp"
#include "molecule_fixtures.hpp"

import std;

import double3;
import atom;
import forcefield;
import component;
import connectivity_table;
import intra_molecular_potentials;
import bond_potential;
import mc_moves_probabilities;

// The component as it is made from its file and in code: what the constructors record of what they are handed, and
// what they derive from the atoms.

namespace
{
ForceField makeCarbonForceField()
{
  return ForceField({{"CH3", false, 15.04, 0.0, 0.0, 6, false}, {"CH2", false, 14.03, 0.0, 0.0, 6, false}},
                    {{98.0, 3.75}, {46.0, 3.95}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true,
                    true, false);
}

Atom carbon(double3 position, std::uint16_t type = 0) { return Atom(position, 0.0, 1.0, 0, type, 0, false, false); }

// a chain of four beads with harmonic bonds, or without any bond (one rigid body)
Component makeChain(const ForceField& forceField, bool flexible, std::optional<double> fugacityCoefficient = {})
{
  ConnectivityTable connectivity(4);
  Potentials::IntraMolecularPotentials potentials;
  if (flexible)
  {
    for (std::size_t i = 0; i + 1 < 4; ++i)
    {
      connectivity[i, i + 1] = true;
      connectivity[i + 1, i] = true;
      potentials.bonds.push_back(BondPotential({i, i + 1}, BondType::Harmonic, {96500.0, 1.54}));
    }
  }
  return Component(forceField, "chain", 425.0, 3.8e6, 0.2,
                   {carbon({0.0, 0.0, 0.0}), carbon({1.54, 0.0, 0.0}, 1), carbon({2.0, 1.4, 0.0}, 1),
                    carbon({3.5, 1.5, 0.3})},
                   connectivity, potentials, 5, 21, MCMoveProbabilities(), fugacityCoefficient);
}
}  // namespace

// A fugacity coefficient handed to a constructor is one that was given. The flag that says so stayed false, so that
// everything that computes the coefficients that were not given anew (a pressure set afterwards, the replicas of
// the ladder drivers, the equation of state of the Python interface) replaced it by the one of the equation of
// state: a coefficient of 1 for an ideal gas became the Peng-Robinson value.
TEST(INPUT_COMPONENT_AND_BINDING_FIXES, a_fugacity_coefficient_handed_to_a_constructor_is_a_given_one)
{
  const ForceField forceField = makeCarbonForceField();

  const Component given = makeChain(forceField, false, 1.0);
  ASSERT_TRUE(given.fugacityCoefficient.has_value());
  EXPECT_EQ(*given.fugacityCoefficient, 1.0);
  EXPECT_TRUE(given.fugacityCoefficientGiven);

  const Component computed = makeChain(forceField, false);
  EXPECT_FALSE(computed.fugacityCoefficient.has_value());
  EXPECT_FALSE(computed.fugacityCoefficientGiven);

  // the constructor that reads the molecule from its file
  TemporaryFile file("propane.json", molecule_fixtures::kPropaneJson);
  const Component fromFileGiven(Component::Type::Adsorbate, 0, forceField, "propane", file.stemPath().string(), 5, 21,
                                MCMoveProbabilities(), 0.5, false);
  EXPECT_TRUE(fromFileGiven.fugacityCoefficientGiven);
  const Component fromFileComputed(Component::Type::Adsorbate, 0, forceField, "propane", file.stemPath().string(), 5,
                                   21, MCMoveProbabilities(), std::nullopt, false);
  EXPECT_FALSE(fromFileComputed.fugacityCoefficientGiven);
}

// A flexible molecule built in code has its two ends, as the same molecule read from a file has: the end points of
// the longest path through its bonds. They were left unset, so that its end-to-end distance, backbone and shape
// analyses and the double-bridging move had no backbone to work on.
TEST(INPUT_COMPONENT_AND_BINDING_FIXES, a_flexible_component_built_in_code_has_its_ends)
{
  const ForceField forceField = makeCarbonForceField();

  const Component chain = makeChain(forceField, true);
  ASSERT_FALSE(chain.rigid);
  ASSERT_TRUE(chain.endToEndAtoms.has_value());
  EXPECT_EQ(*chain.endToEndAtoms, (std::array<std::size_t, 2>{0, 3}));
  EXPECT_EQ(chain.backboneAtoms(), (std::vector<std::size_t>{0, 1, 2, 3}));

  // a rigid molecule has none
  const Component rigid = makeChain(forceField, false);
  ASSERT_TRUE(rigid.rigid);
  EXPECT_FALSE(rigid.endToEndAtoms.has_value());
}

// The principal moments that count as zero are those small against the sum of the three. With the absolute floor
// the threshold had, a small rigid body could have two moments below it and the third above: one rotational degree
// of freedom, which no body has. A small planar body is non-linear, a small pair of atoms is linear, and only a
// body without extent is a point.
TEST(INPUT_COMPONENT_AND_BINDING_FIXES, a_small_rigid_body_has_three_two_or_no_rotational_degrees_of_freedom)
{
  const ForceField forceField = makeCarbonForceField();
  const double a = 4.0e-5;

  const Component triangle(forceField, "triangle", 300.0, 1.0e6, 0.1,
                           {carbon({a, 0.0, 0.0}), carbon({-a, 0.0, 0.0}), carbon({0.0, a, 0.0})}, {}, {}, 5, 21);
  EXPECT_EQ(triangle.rotationalDegreesOfFreedom, 3uz);
  EXPECT_EQ(triangle.shapeType, Component::Shape::NonLinear);
  EXPECT_GT(triangle.inverseInertiaVector.x, 0.0);
  EXPECT_GT(triangle.inverseInertiaVector.y, 0.0);
  EXPECT_GT(triangle.inverseInertiaVector.z, 0.0);

  const Component pair(forceField, "pair", 300.0, 1.0e6, 0.1, {carbon({a, 0.0, 0.0}), carbon({-a, 0.0, 0.0})}, {}, {},
                       5, 21);
  EXPECT_EQ(pair.rotationalDegreesOfFreedom, 2uz);
  EXPECT_EQ(pair.shapeType, Component::Shape::Linear);

  const Component point(forceField, "point", 300.0, 1.0e6, 0.1, {carbon({0.3, 0.2, 0.1})}, {}, {}, 5, 21);
  EXPECT_EQ(point.rotationalDegreesOfFreedom, 0uz);
  EXPECT_EQ(point.shapeType, Component::Shape::Point);

  // a molecule of ordinary size is what it was: a linear one has two
  const Component rod(forceField, "rod", 300.0, 1.0e6, 0.1,
                      {carbon({0.0, 0.0, 1.149}), carbon({0.0, 0.0, 0.0}, 1), carbon({0.0, 0.0, -1.149})}, {}, {}, 5,
                      21);
  EXPECT_EQ(rod.rotationalDegreesOfFreedom, 2uz);
  EXPECT_EQ(rod.shapeType, Component::Shape::Linear);
}
