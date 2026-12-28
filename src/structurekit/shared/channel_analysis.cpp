module;

module channel_analysis;

import std;

import int3;
import int128;
import voronoi_network;

int latticeVectorRank(const std::vector<int3>& vectors)
{
  // In integers throughout. These are lattice translations, so how many directions they span is a property of
  // the integers themselves and there is no tolerance to choose: a vector is off a line when its cross product
  // with that line does not vanish, and off a plane when its product with the plane's normal does not, and
  // both tests are decided rather than estimated. Rounding here would be a threshold on how nearly parallel
  // two directions of a channel system may be before they are called one, and there is no such thing.
  using vector = std::array<std::int64_t, 3>;
  auto cross = [](const vector& u, const vector& v) {
    return vector{u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]};
  };
  auto nonZero = [](const vector& u) { return u[0] != 0 || u[1] != 0 || u[2] != 0; };
  // A direction is what matters and not its length, so each is brought down to its lowest terms: left as they
  // came, the normal grew as the square of the entries and its product with a third as their cube, past what
  // sixty-four bits hold for translations of a million cells or so, and three independent ones counted as two.
  auto reduced = [](vector u) {
    const std::int64_t divisor = std::gcd(std::gcd(u[0], u[1]), u[2]);
    if (divisor > 1)
      for (std::int64_t& entry : u) entry /= divisor;
    return u;
  };

  vector along{}, normal{};
  int rank = 0;
  for (const int3& v : vectors)
  {
    vector row{v.x, v.y, v.z};
    if (!nonZero(row)) continue;

    if (rank == 0)
    {
      along = reduced(row);
      rank = 1;
    }
    else if (rank == 1)
    {
      vector off = cross(along, reduced(row));
      if (nonZero(off))
      {
        normal = reduced(off);
        rank = 2;
      }
    }
    else if (static_cast<int128>(normal[0]) * row[0] + static_cast<int128>(normal[1]) * row[1] +
             static_cast<int128>(normal[2]) * row[2] != 0)
    {
      return 3;
    }
  }
  return rank;
}

namespace
{
// The lattice the vectors generate, as a basis in row echelon form over the integers (at most three vectors, one to
// a leading column), by the extended Euclidean algorithm on the leading entries.
std::vector<std::array<int128, 3>> echelonBasis(const std::vector<int3>& vectors)
{
  using wide = int128;
  using row = std::array<wide, 3>;
  std::array<row, 3> pivot{};
  std::array<bool, 3> held{};
  for (const int3& v : vectors)
  {
    row r{v.x, v.y, v.z};
    for (std::size_t column = 0; column < 3; ++column)
    {
      if (r[column] == 0) continue;
      if (!held[column])
      {
        pivot[column] = r;
        held[column] = true;
        break;
      }
      // g = x p + y q for the two leading entries: the pivot takes the combination that leads with g, and the
      // vector the one that leads with zero, a change of basis of determinant one
      wide p = pivot[column][column], q = r[column];
      wide x = 1, y = 0, x1 = 0, y1 = 1, a = p, b = q;
      while (b != 0)
      {
        const wide quotient = a / b;
        std::tie(a, b) = std::pair<wide, wide>{b, a - quotient * b};
        std::tie(x, x1) = std::pair<wide, wide>{x1, x - quotient * x1};
        std::tie(y, y1) = std::pair<wide, wide>{y1, y - quotient * y1};
      }
      row combined{}, rest{};
      for (std::size_t k = 0; k < 3; ++k)
      {
        combined[k] = x * pivot[column][k] + y * r[k];
        rest[k] = (p / a) * r[k] - (q / a) * pivot[column][k];
      }
      pivot[column] = combined;
      r = rest;
    }
    // the entries above a later pivot are kept below it, so that they do not grow with the number of vectors
    for (std::size_t column = 0; column < 3; ++column)
    {
      if (!held[column]) continue;
      if (pivot[column][column] < 0)
        for (wide& entry : pivot[column]) entry = -entry;
      for (std::size_t later = column + 1; later < 3; ++later)
      {
        if (!held[later] || pivot[later][later] == 0) continue;
        wide multiple = pivot[column][later] / pivot[later][later];
        if (pivot[column][later] - multiple * pivot[later][later] < 0) multiple += pivot[later][later] > 0 ? -1 : 1;
        for (std::size_t k = 0; k < 3; ++k) pivot[column][k] -= multiple * pivot[later][k];
      }
    }
  }
  std::vector<row> basis;
  for (std::size_t column = 0; column < 3; ++column)
    if (held[column]) basis.push_back(pivot[column]);
  return basis;
}
}  // namespace

std::vector<int3> latticeBasis(const std::vector<int3>& vectors)
{
  // The entries of the reduced basis are bounded by the minors of the vectors, their products, and need not fit
  // the 32 bits of the vectors themselves (windings of tens of thousands of cells). Cut down to 32 bits they
  // wrapped, and the basis kept, reduced again with every further winding, was that of another lattice, of
  // another rank even. No pore of a crystal winds that far: it is refused, not wrapped.
  const auto narrow = [](int128 value)
  {
    if (value > std::numeric_limits<std::int32_t>::max() || value < std::numeric_limits<std::int32_t>::min())
    {
      throw std::overflow_error("latticeBasis: a basis vector of the winding lattice does not fit 32 bits\n");
    }
    return static_cast<int>(value);
  };
  std::vector<int3> basis;
  for (const std::array<int128, 3>& row : echelonBasis(vectors))
  {
    basis.push_back(int3(narrow(row[0]), narrow(row[1]), narrow(row[2])));
  }
  return basis;
}

std::size_t latticeSublatticeIndex(const std::vector<int3>& vectors)
{
  using wide = int128;
  const std::vector<std::array<wide, 3>> basis = echelonBasis(vectors);
  const auto magnitude = [](wide value) { return value < 0 ? -value : value; };
  const auto gcd = [&](wide a, wide b)
  {
    a = magnitude(a);
    b = magnitude(b);
    while (b != 0) std::tie(a, b) = std::pair<wide, wide>{b, a % b};
    return a;
  };
  // the greatest common divisor of the minors of the size of the rank: the product of the invariant factors
  wide index = 1;
  if (basis.size() == 1)
  {
    index = gcd(gcd(basis[0][0], basis[0][1]), basis[0][2]);
  }
  else if (basis.size() == 2)
  {
    const auto minor = [&](std::size_t i, std::size_t j) { return basis[0][i] * basis[1][j] - basis[0][j] * basis[1][i]; };
    index = gcd(gcd(minor(0, 1), minor(0, 2)), minor(1, 2));
  }
  else if (basis.size() == 3)
  {
    index = magnitude(basis[0][0] * basis[1][1] * basis[2][2]);
  }
  const wide largest = std::numeric_limits<std::size_t>::max();
  return static_cast<std::size_t>(std::clamp<wide>(index, 1, largest));
}

int ChannelAnalysis::dimensionality() const
{
  int widest = 0;
  for (const VoronoiPore& pore : this->pores) widest = std::max(widest, pore.dimensionality);
  return widest;
}

ChannelAnalysis ChannelAnalysis::compute(const VoronoiNetwork& network, double probeRadius)
{
  ChannelAnalysis analysis;
  const std::size_t numberOfNodes = network.nodes.size();
  analysis.nodePoreId.assign(numberOfNodes, -1);
  analysis.nodeLatticeOffset.assign(numberOfNodes, int3(0, 0, 0));

  // Adjacency list restricted to nodes/edges wide enough for the probe.
  std::vector<bool> nodeActive(numberOfNodes, false);
  for (std::size_t i = 0; i < numberOfNodes; ++i) nodeActive[i] = network.nodes[i].radius > probeRadius;

  std::vector<std::vector<std::pair<std::size_t, int3>>> adjacency(numberOfNodes);
  for (const VoronoiEdge& edge : network.edges)
  {
    if (edge.radius <= probeRadius) continue;
    if (!nodeActive[edge.from] || !nodeActive[edge.to]) continue;
    adjacency[edge.from].push_back({edge.to, edge.delta});
  }

  std::vector<bool> visited(numberOfNodes, false);

  for (std::size_t start = 0; start < numberOfNodes; ++start)
  {
    if (!nodeActive[start] || visited[start]) continue;

    // Depth-first walk tracking the accumulated periodic displacement of each node.
    std::unordered_map<std::size_t, int3> displacement;
    std::vector<std::size_t> componentNodes;
    std::vector<int3> loopVectors;

    std::vector<std::pair<std::size_t, int3>> stack;
    stack.push_back({start, int3(0, 0, 0)});
    displacement[start] = int3(0, 0, 0);
    visited[start] = true;

    while (!stack.empty())
    {
      auto [node, disp] = stack.back();
      stack.pop_back();
      componentNodes.push_back(node);

      for (const auto& [neighbor, delta] : adjacency[node])
      {
        int3 newDisp = disp + delta;
        auto it = displacement.find(neighbor);
        if (it == displacement.end())
        {
          displacement[neighbor] = newDisp;
          visited[neighbor] = true;
          stack.push_back({neighbor, newDisp});
        }
        else
        {
          int3 loop = newDisp - it->second;
          if (loop.x != 0 || loop.y != 0 || loop.z != 0) loopVectors.push_back(loop);
        }
      }
    }

    int dimensionality = latticeVectorRank(loopVectors);

    VoronoiPore pore;
    pore.isChannel = dimensionality > 0;
    pore.dimensionality = dimensionality;
    // (every cycle of the component is among 'loopVectors' up to the lattice they generate: the walk closes each
    // edge that is not of its spanning tree)
    pore.multiplicity = latticeSublatticeIndex(loopVectors);
    pore.nodeIndices = componentNodes;

    std::int32_t poreId = static_cast<std::int32_t>(analysis.pores.size());
    for (std::size_t node : componentNodes)
    {
      analysis.nodePoreId[node] = poreId;
      analysis.nodeLatticeOffset[node] = displacement[node];
    }
    // A component whose cycles generate a sublattice of index m is m channels of the crystal that fall on the
    // same nodes of the cell (see 'latticeSublatticeIndex'); it was counted as one.
    if (pore.isChannel)
      analysis.numberOfChannels += pore.multiplicity;
    else
      ++analysis.numberOfPockets;
    analysis.pores.push_back(std::move(pore));
  }

  return analysis;
}
