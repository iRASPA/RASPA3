module;

export module connectivity_table;

import std;

import stringutils;
import archive;

export struct ConnectivityTable
{
  std::uint64_t versionNumber{2};

  std::size_t numberOfBeads{0};
  std::vector<bool> table{};

  // Framework supercells store sorted neighbour rows. Small molecular graphs keep the dense matrix.
  std::vector<std::vector<std::size_t>> adjacency{};
  bool empty() const { return table.empty() && adjacency.empty(); }

  ConnectivityTable() = default;
  ConnectivityTable(std::size_t numberOfBeads) : numberOfBeads(numberOfBeads), table(numberOfBeads * numberOfBeads) {};

  bool operator[](std::size_t i, std::size_t j) const
  {
    return adjacency.empty() ? table[i * numberOfBeads + j] : std::ranges::binary_search(adjacency[i], j);
  }

  struct Reference
  {
    ConnectivityTable &graph;
    std::size_t i, j;
    operator bool() const { return std::as_const(graph)[i, j]; }
    Reference &operator=(const Reference &other) { return *this = static_cast<bool>(other); }
    Reference &operator=(bool connected)
    {
      if (graph.adjacency.empty())
        graph.table[i * graph.numberOfBeads + j] = connected;
      else
      {
        auto &row = graph.adjacency[i];
        auto it = std::ranges::lower_bound(row, j);
        if (it == row.end() || *it != j)
        {
          if (connected) row.insert(it, j);
        }
        else if (!connected) row.erase(it);
      }
      return *this;
    }
  };
  Reference operator[](std::size_t i, std::size_t j) { return {*this, i, j}; }

  std::string print(const std::string &prestring) const;

  bool checkIsConnectedSubgraph(const std::vector<std::size_t> &set);
  std::optional<std::vector<std::size_t>> checkValidityNextBeads(const std::vector<std::size_t> &placedBeads) const;

  std::vector<std::size_t> findAllNeighbors(std::size_t currentBead) const;

  /// Shortest path (in bonds) between two beads via breadth-first search, both endpoints included;
  /// empty when no path exists.
  std::vector<std::size_t> shortestPath(std::size_t source, std::size_t target) const;

  /// The endpoints of a longest shortest path of the bond graph (the topological diameter), found
  /// with a double breadth-first search; ties break to the lowest bead index. For a linear chain
  /// these are the two chain termini. Nullopt for molecules with fewer than two beads or without
  /// any bond.
  std::optional<std::array<std::size_t, 2>> graphDiameterEndpoints() const;

  std::vector<std::array<std::size_t, 2>> findAllBonds() const;
  std::vector<std::array<std::size_t, 3>> findAllBends() const;
  std::vector<std::array<std::size_t, 4>> findAllTorsions() const;
  std::vector<std::array<std::size_t, 2>> findAllVanDerWaals() const;

  const std::string printConnectivityTable() const;

  std::tuple<std::optional<std::size_t>, std::size_t, std::vector<std::size_t>> nextBeads(
      const std::vector<std::size_t> &placedBeads) const;

  friend Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const ConnectivityTable &b);
  friend Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, ConnectivityTable &b);
};
