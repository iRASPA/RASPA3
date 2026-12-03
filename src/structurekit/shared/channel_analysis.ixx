module;

export module channel_analysis;

import std;

import int3;
import voronoi_network;

// Identification of channels and pockets of a pore network for a given probe radius, and their
// dimensionality.
//
// After pruning nodes and edges that are too narrow for the probe, each connected component is examined for
// periodic self-connection: if a depth-first walk reaches a node it has already visited but at a different
// periodic image, the component percolates and is a channel; otherwise it is an isolated pocket. The
// dimensionality (1/2/3) is the rank of the set of lattice-translation vectors along which the component
// connects to itself.
//
// What this asks of the network is only that a node carry the room there is at it and an edge the narrowest
// point of the passage it stands for, which the radical Voronoi diagram, the Apollonius diagram and a
// roadmap of samples all supply. So it lives here rather than with any of them.

export struct VoronoiPore
{
  bool isChannel{false};  // true = channel (percolates), false = pocket
  int dimensionality{0};  // 0 pocket, 1/2/3 channel
  // How many channels of the crystal this component of the cell is: the index of the lattice of its cycles (see
  // 'latticeSublatticeIndex'). They are translates of each other and share the nodes of the cell, so they share
  // this entry and its pore index; 'numberOfChannels' counts each of them.
  std::size_t multiplicity{1};
  std::vector<std::size_t> nodeIndices;
};

export struct ChannelAnalysis
{
  std::vector<VoronoiPore> pores;
  std::vector<std::int32_t> nodePoreId;  // pore index per node, or -1 if pruned
  std::size_t numberOfChannels{0};
  std::size_t numberOfPockets{0};

  // Per node, the lattice translation carrying it into the frame of the first node of its pore, so that
  // the positions `nodes[i].position + cell * nodeLatticeOffset[i]` over a pore are one connected lift of
  // it rather than one representative of each periodic family. Zero for a pruned node.
  //
  // The walk below accumulates this already, to decide whether a component closes on a translate of
  // itself; it is kept because anything integrating over the boundary of a bounded pore has to assemble
  // that boundary in a single frame first, the pieces belonging to different lifts otherwise. Within a
  // pocket it is well defined: a second path to a node that disagreed with the first would be a loop with
  // a non-zero net translation, which is what makes a component a channel instead.
  std::vector<int3> nodeLatticeOffset;

  // The dimensionality of the pore system as a whole: the widest-running of its channels.
  int dimensionality() const;

  static ChannelAnalysis compute(const VoronoiNetwork& network, double probeRadius);
};

// Rank (0..3) of a set of integer lattice vectors, i.e. the dimensionality they span.
export int latticeVectorRank(const std::vector<int3>& vectors);

// The lattice a set of integer lattice vectors generates, as at most three vectors that generate the same one.
export std::vector<int3> latticeBasis(const std::vector<int3>& vectors);

// The index of that lattice in the lattice of all the integer vectors in the directions it spans (the product of
// the invariant factors of its Smith normal form); one for no vectors at all.
// The rank says in how many directions a pore closes on a translate of itself; this says on which translates. A
// pore whose cycles generate every lattice vector of its directions (index one) is one pore in the crystal. One
// whose cycles generate a sublattice of index m is m of them: its translates by the lattice vectors that are not
// among its cycles are other pores, disjoint from it, that fall on the same points of the unit cell. Two
// interpenetrating nets that close by (1,1,0), (1,0,1) and (0,1,1) only (index two), and a channel that returns to
// itself after two cells and not after one, are each one connected piece of the cell and two in the crystal.
export std::size_t latticeSublatticeIndex(const std::vector<int3>& vectors);
