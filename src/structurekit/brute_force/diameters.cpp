module;

module brute_force_diameters;

import std;

import int3;
import double3;
import double3x3;
import unit_cell;
import brute_force_structure;
import brute_force_voxels;
import structure_parallel;
import grid_connected_components;

namespace
{
// Union-find over voxels carrying the lattice translation to the root, so that a second route back to a
// voxel already reached shows up as the vector the piece repeats under.
struct PeriodicUnionFind
{
  std::vector<std::size_t> parent;
  std::vector<int3> offset;

  explicit PeriodicUnionFind(std::size_t count) : parent(count), offset(count, int3(0, 0, 0))
  {
    std::iota(parent.begin(), parent.end(), std::size_t{0});
  }

  std::pair<std::size_t, int3> find(std::size_t node)
  {
    std::size_t root = node;
    int3 total(0, 0, 0);
    while (parent[root] != root)
    {
      total = int3(total.x + offset[root].x, total.y + offset[root].y, total.z + offset[root].z);
      root = parent[root];
    }

    // Flatten, so that the next walk is short.
    std::size_t walk = node;
    int3 remaining = total;
    while (parent[walk] != walk)
    {
      std::size_t next = parent[walk];
      int3 step = offset[walk];

      parent[walk] = root;
      offset[walk] = remaining;

      remaining = int3(remaining.x - step.x, remaining.y - step.y, remaining.z - step.z);
      walk = next;
    }

    return {root, total};
  }

  // Joins two voxels; returns the lattice vector the piece is found to repeat under, when there is one.
  std::optional<int3> join(std::size_t a, std::size_t b, const int3 &crossing)
  {
    auto [rootA, toRootA] = find(a);
    auto [rootB, toRootB] = find(b);

    int3 between(toRootA.x + crossing.x - toRootB.x, toRootA.y + crossing.y - toRootB.y,
                 toRootA.z + crossing.z - toRootB.z);

    if (rootA == rootB)
    {
      if (between.x != 0 || between.y != 0 || between.z != 0) return between;
      return std::nullopt;
    }

    parent[rootB] = rootA;
    offset[rootB] = between;
    return std::nullopt;
  }

  // Whether 'join' would find out anything: the two are not yet known to be joined by this very way.
  bool isNew(std::size_t a, std::size_t b, const int3 &crossing)
  {
    auto [rootA, toRootA] = find(a);
    auto [rootB, toRootB] = find(b);
    return rootA != rootB || toRootA.x + crossing.x != toRootB.x || toRootA.y + crossing.y != toRootB.y ||
           toRootA.z + crossing.z != toRootB.z;
  }
};


// One hop between neighbouring voxels, and how wide a sphere it takes.
struct Hop
{
  std::size_t from;
  std::size_t to;
  int3 crossing;
  float width;
  bool measured;  // whether `width` is the room along the hop, or still that at its ends
};
}  // namespace

BruteForceDiameters BruteForceDiameters::compute(const BruteForceStructure &structure,
                                                 const BruteForceVoxels &voxels)
{
  std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();

  // (a cell without atoms: the clearance of its points is unbounded, and no diameter comes out of it)
  if (structure.positions.empty())
  {
    throw std::runtime_error("BruteForceDiameters: the structure has no atoms\n");
  }

  BruteForceDiameters self;
  self.spacing = voxels.spacing;
  self.numberOfVoidVoxels = voxels.numberOfVoidVoxels;

  std::size_t numberOfVoxels = voxels.clearance.size();
  if (numberOfVoxels == 0) return self;

  // The roomiest few of a set of voxels, each walked uphill, and the best of where the walks ended. Starting
  // from more than one guards against the best voxel sitting in a basin that is not the deepest: the room at
  // the middle of a voxel is short of the room at the peak beside it by as much as the peak is off the middle,
  // so the roomiest voxel is in the deepest basin only if the basins differ by more than a voxel.
  //
  // One walk consults nothing but the structure, and how far each climbs varies, so the starts are dealt out
  // one at a time. Each worker keeps the best of its own walks and the best of those is taken afterwards in
  // worker order, so which start wins a tie is settled by arithmetic rather than by which walk finished
  // first.
  constexpr std::size_t mostStarts = 64;
  const double firstStep = std::max({voxels.spacing.x, voxels.spacing.y, voxels.spacing.z});
  auto bestOfTheWalksFrom = [&](std::vector<std::size_t> &ranked, double minimumClearance = -1.0) -> std::pair<double3, double>
  {
    const std::size_t starts = std::min<std::size_t>(mostStarts, ranked.size());
    std::partial_sort(ranked.begin(), ranked.begin() + static_cast<std::ptrdiff_t>(starts), ranked.end(),
                      [&](std::size_t a, std::size_t b)
                      {
                        return voxels.clearance[a] > voxels.clearance[b] ||
                               (voxels.clearance[a] == voxels.clearance[b] && a < b);
                      });

    const std::size_t workers = workersAvailable();
    std::vector<double> bestClearanceOfWorker(workers, -std::numeric_limits<double>::max());
    std::vector<double3> bestPositionOfWorker(workers);

    forEachIndex(starts, workers,
                 [&](std::size_t worker, std::size_t index)
                 {
                   auto [position, clearance] =
                       structure.walkUphill(voxels.centre(structure, ranked[index]), firstStep, minimumClearance);

                   if (clearance > bestClearanceOfWorker[worker])
                   {
                     bestClearanceOfWorker[worker] = clearance;
                     bestPositionOfWorker[worker] = position;
                   }
                 });

    double bestClearance = -std::numeric_limits<double>::max();
    double3 bestPosition{};
    for (std::size_t worker = 0; worker < workers; ++worker)
    {
      if (bestClearanceOfWorker[worker] > bestClearance)
      {
        bestClearance = bestClearanceOfWorker[worker];
        bestPosition = bestPositionOfWorker[worker];
      }
    }
    return {bestPosition, bestClearance};
  };

  // Di: the roomiest few voxels of the void, each walked uphill.
  {
    std::vector<std::size_t> ranked;
    ranked.reserve(voxels.numberOfVoidVoxels);
    for (std::size_t voxel = 0; voxel < numberOfVoxels; ++voxel)
    {
      if (voxels.regionOf[voxel] >= 0) ranked.push_back(voxel);
    }

    double bestOnTheGrid = 0.0;
    for (std::size_t voxel : ranked)
    {
      bestOnTheGrid = std::max(bestOnTheGrid, static_cast<double>(voxels.clearance[voxel]));
    }

    if (!ranked.empty())
    {
      auto [bestPosition, bestClearance] = bestOfTheWalksFrom(ranked);
      bestClearance = std::max(bestClearance, 0.0);

      self.includedSphereDiameter = 2.0 * bestClearance;
      self.includedSphereCentre = bestPosition;
      self.walkGainedForDi = bestClearance - bestOnTheGrid;
    }
  }

  // Df: every pair of neighbouring void voxels is a hop, and the hops are taken widest first until the
  // piece being built arrives back at a voxel it already holds by a route that crossed the boundary. The
  // width at which that happens is how wide a sphere can get all the way through the crystal.
  //
  // The width of a hop between face neighbours is the room at its narrower end. The room along the hop can be
  // less than that, but by no more than half its length, the clearance changing by no more than the distance
  // moved; so the same pass run with that subtracted gives a width every sphere is shown to manage, and the two
  // together bracket the answer. (That holds of a hop with room all along it; one whose ends do not show as much
  // is measured first, as a diagonal is: see where the hops are made.)
  //
  // A diagonal hop passes between voxels it does not visit, and those can be in the wall. Two voxels of one piece
  // are not joined by just any line between them: across the corner of a wall, or from a shut cage to its own image,
  // the line runs through an atom, and taken by the room at its ends it made a cage with thin walls run through the
  // crystal. So a diagonal is as wide as the room along it, and is no hop at all where that is negative.
  std::vector<Hop> hops;
  hops.reserve(voxels.numberOfVoidVoxels * 13);

  {
    const std::array<int3, 13> steps{int3(1, 0, 0),   int3(0, 1, 0),   int3(0, 0, 1),  int3(1, 1, 0),
                                     int3(1, -1, 0),  int3(1, 0, 1),   int3(1, 0, -1), int3(0, 1, 1),
                                     int3(0, 1, -1),  int3(1, 1, 1),   int3(1, 1, -1), int3(1, -1, 1),
                                     int3(1, -1, -1)};

    // (the length of a hop between face neighbours along each of the three axes)
    const std::array<double, 3> faceHopLength{
        (structure.unitCell.cell * double3(1.0 / static_cast<double>(voxels.counts.x), 0.0, 0.0)).length(),
        (structure.unitCell.cell * double3(0.0, 1.0 / static_cast<double>(voxels.counts.y), 0.0)).length(),
        (structure.unitCell.cell * double3(0.0, 0.0, 1.0 / static_cast<double>(voxels.counts.z))).length()};

    for (std::int32_t k = 0; k < voxels.counts.z; ++k)
    {
      for (std::int32_t j = 0; j < voxels.counts.y; ++j)
      {
        for (std::int32_t i = 0; i < voxels.counts.x; ++i)
        {
          std::size_t here = voxels.indexOf(i, j, k);
          if (voxels.regionOf[here] < 0) continue;

          for (const int3 &step : steps)
          {
            std::int32_t ni = i + step.x;
            std::int32_t nj = j + step.y;
            std::int32_t nk = k + step.z;

            int3 crossing(0, 0, 0);
            auto wrap = [](std::int32_t &value, std::int32_t count, std::int32_t &carry)
            {
              if (value >= count)
              {
                value -= count;
                carry = 1;
              }
              else if (value < 0)
              {
                value += count;
                carry = -1;
              }
            };
            wrap(ni, voxels.counts.x, crossing.x);
            wrap(nj, voxels.counts.y, crossing.y);
            wrap(nk, voxels.counts.z, crossing.z);

            std::size_t there = voxels.indexOf(ni, nj, nk);
            if (voxels.regionOf[there] < 0) continue;
            // A diagonal between voxels of two pieces of the void is a hop as any other: it is as wide as the room
            // along it, which is measured before it joins anything ('roomAlong' below), and is no hop where that
            // is negative, so that one through the wall between a shut cage and a channel joins nothing. Such
            // diagonals were left out by the pieces of the voxels, from the time a diagonal was taken by the room
            // at its ends; the pieces are found with a limited number of lines to a pair, so that a free diagonal
            // between two of them was no hop here either.


            // A hop between face neighbours is taken by the room at its ends where that shows there is room all
            // along it: the room changes by no more than the distance moved, so along a hop of length L it is
            // nowhere less than half of (the room at one end + the room at the other - L). Every such hop was
            // taken so, and a wall thinner than the step stands between two voxels with room at their centres: a
            // shut cage then ran through the crystal by the hops through its own wall, with a free sphere of the
            // room next to the wall. Where the ends do not show it, the hop is measured as a diagonal is.
            const bool faceNeighbours = std::abs(step.x) + std::abs(step.y) + std::abs(step.z) == 1;
            const bool roomAllAlong =
                faceNeighbours &&
                static_cast<double>(voxels.clearance[here]) + static_cast<double>(voxels.clearance[there]) >=
                    faceHopLength[step.x != 0 ? 0uz : (step.y != 0 ? 1uz : 2uz)] + 1.0e-5;

            hops.push_back(Hop{.from = here,
                               .to = there,
                               .crossing = crossing,
                               .width = std::min(voxels.clearance[here], voxels.clearance[there]),
                               .measured = roomAllAlong});
          }
        }
      }
    }
  }
  self.numberOfEdges = hops.size();

  // The room along a hop, which is never more than the room at its ends.
  auto roomAlong = [&](const Hop &hop)
  {
    const double3 from = voxels.fractionalCentre(hop.from);
    const double3 to = voxels.fractionalCentre(hop.to) + double3(static_cast<double>(hop.crossing.x),
                                                                 static_cast<double>(hop.crossing.y),
                                                                 static_cast<double>(hop.crossing.z));
    return structure.segmentClearance(structure.unitCell.cell * from, structure.unitCell.cell * (to - from));
  };

  // The pass. Returns the hop at which the void first runs away through the crystal, the vectors the piece
  // that ran away repeats under, and the pieces as they stand with every hop of that width in.
  //
  // The pass stops where the hops get narrower than the one that closed the loop, not some fixed number of
  // hops later: every hop as wide as that one is on the path, since a sphere of the bottleneck's width
  // manages it, and none narrower is, since one does not. Running on would credit the path with directions
  // it only gains at a lower width, and a path that runs one way is to be reported as running one way.
  //
  // Every piece that closes a loop at that width is a way through as good as any other, but they do not add up:
  // a vector one of them runs away along says nothing about the directions of another. So the repeats are kept
  // piece by piece, and the dimensionality is that of the piece that runs the most ways.
  //
  // The room along a diagonal takes a pass over the atoms, and most diagonals join voxels the wider hops have joined
  // already, for which it does not matter. So it is measured when a diagonal comes up that would join something, and
  // a diagonal that turns out narrower than its ends goes back among the rest to come up again at its own width.
  struct WayThrough
  {
    std::optional<Hop> closedBy;  // the hop the void first ran away with, when it did
    std::map<std::size_t, std::vector<int3>> repeatsOfPiece;  // by the root of each piece that ran away
    PeriodicUnionFind pieces;
  };
  auto widestWayThrough = [&]()
  {
    WayThrough way{std::nullopt, {}, PeriodicUnionFind(numberOfVoxels)};
    std::vector<std::pair<std::size_t, int3>> found;  // a voxel of the piece, and the vector it repeats under

    auto narrower = [](const Hop &a, const Hop &b) { return a.width < b.width; };
    std::ranges::make_heap(hops, narrower);
    while (!hops.empty())
    {
      std::ranges::pop_heap(hops, narrower);
      Hop hop = hops.back();
      hops.pop_back();
      if (way.closedBy.has_value() && hop.width < way.closedBy->width) break;
      // No sphere passes where there is no room, and no hop that is left has any: atoms that touch leave nothing
      // between them, and a crystal that runs through at such points only does not percolate, which is how the other
      // backends have it. (The loop was closed at a width of zero there: a crystal that percolates with a Df of zero,
      // and the diameter of its shut cage for Dif.)
      if (hop.width <= 0.0f) break;

      if (!hop.measured)
      {
        if (!way.pieces.isNew(hop.from, hop.to, hop.crossing)) continue;
        const double room = roomAlong(hop);
        if (room < 0.0) continue;
        hop.measured = true;
        if (static_cast<float>(room) < hop.width)
        {
          hop.width = static_cast<float>(room);
          hops.push_back(hop);
          std::ranges::push_heap(hops, narrower);
          continue;
        }
      }

      if (std::optional<int3> repeat = way.pieces.join(hop.from, hop.to, hop.crossing); repeat.has_value())
      {
        if (!way.closedBy.has_value()) way.closedBy = hop;
        found.emplace_back(hop.from, repeat.value());
      }
    }

    // Which piece a loop belongs to is settled only once every hop of the width is in, as two pieces that
    // closed loops of their own can be joined by a later hop of the same width.
    for (const auto &[voxel, repeat] : found) way.repeatsOfPiece[way.pieces.find(voxel).first].push_back(repeat);

    return way;
  };

  // The hop lengths differ, so the penalty that makes every width one a sphere is shown to manage is half
  // the longest of them, which is the longest body diagonal of a voxel. That is not the spacings in
  // quadrature: the spacings are the widths across a voxel rather than its edges, and on a triclinic cell
  // the edges are not perpendicular, so the longest of the four diagonals has to be measured as such.
  // Applying the worst case to all of them keeps the bracket honest and the pass single.
  double longestHop = structure.unitCell.longestDiagonal(double3(1.0 / static_cast<double>(voxels.counts.x),
                                                                 1.0 / static_cast<double>(voxels.counts.y),
                                                                 1.0 / static_cast<double>(voxels.counts.z)));

  WayThrough way = widestWayThrough();

  self.percolates = way.closedBy.has_value();
  double width = self.percolates ? static_cast<double>(way.closedBy->width) : 0.0;
  for (const auto &[root, repeats] : way.repeatsOfPiece)
  {
    self.dimensionality = std::max(self.dimensionality, static_cast<std::size_t>(latticeVectorRank(repeats)));
  }
  self.freeSphereDiameter = 2.0 * width;
  self.guaranteedFreeSphereDiameter = 2.0 * std::max(width - 0.5 * longestHop, 0.0);

  // Dif: the roomiest place that can be reached without ever passing anywhere narrower than the bottleneck,
  // walked uphill from the roomiest few voxels of those components. They are the pieces a loop closed in, as the
  // pass left them: every hop as wide as the bottleneck is in, and nothing narrower. Only those: the piece of
  // whichever hop of that width happened to sort last is not the same thing, and on a crystal with a pocket that
  // is somewhere exactly as wide as the bottleneck, that read Dif off the pocket. And all of them: of two channels
  // that never meet and share a bottleneck, a sphere of that width goes down either.
  //
  // The roomiest few and not the roomiest one, for the reason given for Di, which holds as well of the cavities
  // along a path as of the cavities of the whole void: two of them a hair apart in size are told apart by the
  // walks and not by which had a voxel nearer its middle.
  if (self.percolates)
  {
    PeriodicUnionFind &pieces = way.pieces;

    std::vector<std::size_t> onThePath;
    for (std::size_t voxel = 0; voxel < numberOfVoxels; ++voxel)
    {
      if (voxels.regionOf[voxel] < 0) continue;
      if (static_cast<double>(voxels.clearance[voxel]) < width) continue;
      if (!way.repeatsOfPiece.contains(pieces.find(voxel).first)) continue;
      onThePath.push_back(voxel);
    }
    if (onThePath.empty()) onThePath.push_back(way.closedBy->from);

    auto [position, clearance] = bestOfTheWalksFrom(onThePath, width);

    self.includedAlongFreePathDiameter = 2.0 * clearance;
    self.includedAlongFreePathCentre = position;
  }

  std::chrono::duration<double> timing = std::chrono::steady_clock::now() - begin;
  self.seconds = timing.count();

  return self;
}
