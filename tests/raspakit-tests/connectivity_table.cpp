#include <gtest/gtest.h>

import std;

import units;
import connectivity_table;
import bend_potential;

// The bonded terms enumerated from the connectivity of a molecule, and the printing of a bend.

namespace
{
ConnectivityTable ring(std::size_t n)
{
  ConnectivityTable table(n);
  for (std::size_t i = 0; i < n; ++i)
  {
    const std::size_t j = (i + 1) % n;
    table[i, j] = true;
    table[j, i] = true;
  }
  return table;
}
}  // namespace

// A three-membered ring has three bends and no torsion: a torsion needs four different atoms, and on the ring the
// neighbour that would extend a bend is the far end of the bend itself.
TEST(connectivity_table, three_membered_ring_has_no_torsions)
{
  const ConnectivityTable triangle = ring(3);
  EXPECT_EQ(triangle.findAllBonds().size(), 3uz);
  EXPECT_EQ(triangle.findAllBends().size(), 3uz);
  EXPECT_TRUE(triangle.findAllTorsions().empty());
}

TEST(connectivity_table, ring_torsions_have_four_different_atoms)
{
  for (const std::size_t n : {4uz, 5uz, 6uz})
  {
    const ConnectivityTable cycle = ring(n);
    const std::vector<std::array<std::size_t, 4>> torsions = cycle.findAllTorsions();
    EXPECT_EQ(torsions.size(), n) << "ring of " << n;
    for (const std::array<std::size_t, 4>& torsion : torsions)
    {
      std::array<std::size_t, 4> sorted = torsion;
      std::ranges::sort(sorted);
      EXPECT_EQ(std::ranges::unique(sorted).begin(), sorted.end()) << "ring of " << n;
    }
  }
  // a chain of five: two torsions
  ConnectivityTable chain(5);
  for (std::size_t i = 0; i + 1 < 5; ++i)
  {
    chain[i, i + 1] = true;
    chain[i + 1, i] = true;
  }
  EXPECT_EQ(chain.findAllTorsions().size(), 2uz);
}

// The printed equilibrium angle of every bend with one is in degrees.
TEST(bend_potential, print_reports_the_equilibrium_angle_in_degrees)
{
  const BendPotential harmonic({0, 1, 2}, BendType::Harmonic, {62500.0, 112.0});
  const BendPotential quartic({0, 1, 2}, BendType::Quartic, {62500.0, 112.0, 100.0, 10.0});
  const BendPotential cffQuartic({0, 1, 2}, BendType::CFF_Quartic, {62500.0, 112.0, 100.0, 10.0});
  for (const BendPotential& bend : {harmonic, quartic, cffQuartic})
  {
    const std::string text = bend.print();
    EXPECT_NE(text.find("p_1=112 [degrees]"), std::string::npos) << text;
  }
}

// Whether a set of beads hangs together is found by walking the bonds. It was read from the second-smallest
// eigenvalue of the Laplacian of the set against 1e-8: for a chain that eigenvalue is about (pi / N)^2, so that a
// chain of 31416 beads or more was called disconnected (and the dense eigenvalue problem was cubic in N).
TEST(connectivity_table, a_long_chain_is_a_connected_set)
{
  const std::size_t n = 40000;
  ConnectivityTable chain;
  chain.numberOfBeads = n;
  chain.adjacency.resize(n);
  for (std::size_t i = 0; i + 1 < n; ++i)
  {
    chain.adjacency[i].push_back(i + 1);
    chain.adjacency[i + 1].push_back(i);
  }
  for (std::vector<std::size_t>& row : chain.adjacency) std::ranges::sort(row);

  std::vector<std::size_t> all(n);
  std::iota(all.begin(), all.end(), 0uz);
  EXPECT_TRUE(chain.checkIsConnectedSubgraph(all));

  // without one bead in the middle the set is two pieces
  std::vector<std::size_t> broken = all;
  broken.erase(broken.begin() + static_cast<std::ptrdiff_t>(n / 2));
  EXPECT_FALSE(chain.checkIsConnectedSubgraph(broken));
}

TEST(connectivity_table, connected_sets_of_a_small_molecule)
{
  // 0 - 1 - 2 - 3 and a separate 4 - 5
  ConnectivityTable table(6);
  for (const auto& [a, b] : {std::pair{0uz, 1uz}, std::pair{1uz, 2uz}, std::pair{2uz, 3uz}, std::pair{4uz, 5uz}})
  {
    table[a, b] = true;
    table[b, a] = true;
  }
  EXPECT_TRUE(table.checkIsConnectedSubgraph({}));
  EXPECT_TRUE(table.checkIsConnectedSubgraph({3}));
  EXPECT_TRUE(table.checkIsConnectedSubgraph({2, 0, 1}));
  EXPECT_TRUE(table.checkIsConnectedSubgraph({4, 5}));
  // joined only through a bead that is not in the set
  EXPECT_FALSE(table.checkIsConnectedSubgraph({0, 2}));
  EXPECT_FALSE(table.checkIsConnectedSubgraph({0, 1, 2, 3, 4, 5}));
  // a bead listed twice hangs together through its neighbour, and not by itself
  EXPECT_TRUE(table.checkIsConnectedSubgraph({0, 0, 1}));
  EXPECT_FALSE(table.checkIsConnectedSubgraph({0, 0}));
  // a bead the molecule does not have is bonded to nothing
  EXPECT_FALSE(table.checkIsConnectedSubgraph({0, 1, 7}));
}
