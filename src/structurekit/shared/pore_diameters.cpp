module;

module pore_diameters;

import std;

import int3;
import voronoi_network;

// Union-find over network nodes that also tracks the integer lattice offset of each node
// relative to its set representative. Merging two nodes that are already connected with a
// different net offset signals a path that percolates through the periodic boundary.
//
// The sets are kept shallow in the two usual ways, as in the percolation of the grids: a find points every node it
// passed straight at the representative, with the offset that then takes, and of two sets that meet the smaller is
// hung under the larger. Without either, edges that came in the order of a chain left a set as deep as it was long,
// and reading the sets off at the end cost the square of the number of nodes.
struct PeriodicUnionFind
{
  std::vector<std::size_t> parent;
  std::vector<int3> offset;  // lattice offset of node relative to parent
  std::vector<std::size_t> size;  // of a representative: the nodes of its set

  explicit PeriodicUnionFind(std::size_t n) : parent(n), offset(n, int3(0, 0, 0)), size(n, 1)
  {
    std::iota(parent.begin(), parent.end(), std::size_t{0});
  }

  std::pair<std::size_t, int3> find(std::size_t x)
  {
    std::size_t root = x;
    int3 accumulated(0, 0, 0);
    while (parent[root] != root)
    {
      accumulated += offset[root];
      root = parent[root];
    }

    // Point everything along the way straight at the representative, with the offset it needs.
    std::size_t current = x;
    int3 remaining = accumulated;
    while (parent[current] != current)
    {
      const std::size_t next = parent[current];
      const int3 rest = remaining - offset[current];
      parent[current] = root;
      offset[current] = remaining;
      current = next;
      remaining = rest;
    }
    return {root, accumulated};
  }

  // Makes one set of the sets of two representatives, `shift` being the offset the second takes under the first:
  // the smaller is hung under the larger, with the offset turned round where that is the first under the second.
  void unite(std::size_t rootFrom, std::size_t rootTo, const int3 &shift)
  {
    if (size[rootFrom] >= size[rootTo])
    {
      parent[rootTo] = rootFrom;
      offset[rootTo] = shift;
      size[rootFrom] += size[rootTo];
    }
    else
    {
      parent[rootFrom] = rootTo;
      offset[rootFrom] = int3(0, 0, 0) - shift;
      size[rootTo] += size[rootFrom];
    }
  }
};

PercolatingPath widestPercolatingPath(const VoronoiNetwork& network, std::span<const std::size_t> nodes)
{
  PercolatingPath path;
  if (network.nodes.empty() || network.edges.empty() || nodes.empty()) return path;

  std::vector<char> inSubset(network.nodes.size(), 0);
  for (std::size_t node : nodes) inSubset[node] = 1;

  // How wide a sphere passes an edge: it stands at both ends of it on the way, so no wider than the room at either
  // node, which is how the channel analysis has it (a node is left out below its own radius, and its edges with it).
  // In either diagram the clearance at a node is at least that along the edges that meet there, but a node gathered
  // from several vertices carries the least of theirs, which can be less, by about the distance they are gathered
  // over. Taken on the edge alone, the free sphere came out wider than the widest probe the channel analysis finds a
  // channel for, and a probe between the two was told there is a way through that the analysis then did not have.
  auto passable = [&](const VoronoiEdge& edge)
  { return std::min({edge.radius, network.nodes[edge.from].radius, network.nodes[edge.to].radius}); };

  // Process edges from widest to narrowest; the first edge that closes a loop with a
  // non-zero net lattice offset marks the percolation threshold (the free sphere).
  std::vector<std::size_t> order;
  order.reserve(network.edges.size());
  for (std::size_t i = 0; i < network.edges.size(); ++i)
  {
    const VoronoiEdge& edge = network.edges[i];
    if (inSubset[edge.from] != 0 && inSubset[edge.to] != 0) order.push_back(i);
  }
  std::sort(order.begin(), order.end(),
            [&](std::size_t a, std::size_t b) { return passable(network.edges[a]) > passable(network.edges[b]); });

  // The components are read off once every edge as wide as the bottleneck has been added, not when the
  // first of them closed the loop: a node behind a neck exactly that wide is reachable at the bottleneck's
  // radius, so it is on the path, and which of two tied edges the sort put first cannot decide that. The same
  // goes for a second channel closing a loop of its own at that radius, so every loop closed at it is kept.
  PeriodicUnionFind unionFind(network.nodes.size());
  std::vector<std::size_t> percolatingMembers;

  for (std::size_t index : order)
  {
    const VoronoiEdge& edge = network.edges[index];
    const double width = passable(edge);
    // an edge with no clearance is buried in the atoms (the network keeps them): no sphere passes it, so a
    // structure that percolates only through such edges does not percolate; nor does one pass an edge that ends at
    // a vertex inside the atoms, as the channel analysis has it
    if (width <= 0.0) break;
    if (path.percolates && width < path.radius) break;

    auto [rootFrom, accFrom] = unionFind.find(edge.from);
    auto [rootTo, accTo] = unionFind.find(edge.to);

    if (rootFrom == rootTo)
    {
      int3 net = accFrom + edge.delta - accTo;
      if (net.x != 0 || net.y != 0 || net.z != 0)
      {
        if (!path.percolates)
        {
          path.percolates = true;
          path.limitingEdge = index;
          path.radius = width;
        }
        percolatingMembers.push_back(edge.from);
      }
    }
    else
    {
      unionFind.unite(rootFrom, rootTo, accFrom + edge.delta - accTo);
    }
  }

  if (!path.percolates) return path;

  std::set<std::size_t> percolatingRoots;
  for (std::size_t member : percolatingMembers) percolatingRoots.insert(unionFind.find(member).first);
  for (std::size_t node : nodes)
  {
    if (percolatingRoots.contains(unionFind.find(node).first)) path.componentNodes.push_back(node);
  }

  return path;
}

PoreDiameters PoreDiameters::compute(const VoronoiNetwork& network)
{
  PoreDiameters diameters;
  diameters.includedSphereDiameter = network.largestIncludedSphereDiameter();

  std::vector<std::size_t> allNodes(network.nodes.size());
  std::iota(allNodes.begin(), allNodes.end(), std::size_t{0});

  PercolatingPath path = widestPercolatingPath(network, allNodes);
  if (!path.percolates) return diameters;

  diameters.freeSphereDiameter = 2.0 * path.radius;

  // Dif: the largest node radius reachable at the free sphere's width, in whichever channel it is.
  double maximumIncluded = 0.0;
  for (std::size_t node : path.componentNodes)
  {
    maximumIncluded = std::max(maximumIncluded, network.nodes[node].maximalRadius);
  }
  diameters.includedAlongFreePathDiameter = 2.0 * maximumIncluded;

  return diameters;
}
