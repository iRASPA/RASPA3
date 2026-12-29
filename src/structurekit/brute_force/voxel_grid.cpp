module;

module brute_force_voxels;

import std;

import int3;
import double3;
import double3x3;
import unit_cell;
import brute_force_structure;
import structure_parallel;
import grid_connected_components;

namespace
{
// Union-find over the void voxels, carrying with each voxel the lattice translation between it and the root
// of its piece. Joining two voxels already in the same piece by a route with a different translation finds
// a vector the piece repeats under, which is what percolation is.
struct PeriodicUnionFind
{
  std::vector<std::size_t> parent;
  std::vector<int3> offset;  // from a voxel to its parent, in cells
  std::vector<std::vector<int3>> cycles;  // per root, the translations found

  explicit PeriodicUnionFind(std::size_t count) : parent(count), offset(count, int3(0, 0, 0)), cycles(count)
  {
    std::iota(parent.begin(), parent.end(), std::size_t{0});
  }

  // The root of a voxel's piece and the translation to it, flattening the tree as it goes. A walk and not a
  // recursion: a fine grid chains a million voxels along a slit before the first flattening, deeper than the stack.
  std::pair<std::size_t, int3> find(std::size_t node)
  {
    std::size_t root = node;
    int3 total(0, 0, 0);
    while (parent[root] != root)
    {
      total = int3(total.x + offset[root].x, total.y + offset[root].y, total.z + offset[root].z);
      root = parent[root];
    }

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

  void join(std::size_t a, std::size_t b, const int3 &crossing)
  {
    auto [rootA, toRootA] = find(a);
    auto [rootB, toRootB] = find(b);

    // Going a -> b costs `crossing`; the same trip through the roots costs -toRootA + (translation between
    // the roots) + toRootB, which is what fixes the translation when the roots differ.
    int3 between(toRootA.x + crossing.x - toRootB.x, toRootA.y + crossing.y - toRootB.y,
                 toRootA.z + crossing.z - toRootB.z);

    if (rootA == rootB)
    {
      // Two routes to the same place. Where they disagree, the difference repeats the piece.
      if (between.x != 0 || between.y != 0 || between.z != 0) cycles[rootA].push_back(between);
      return;
    }

    parent[rootB] = rootA;
    offset[rootB] = between;

    std::vector<int3> &into = cycles[rootA];
    into.insert(into.end(), cycles[rootB].begin(), cycles[rootB].end());
    cycles[rootB].clear();
    cycles[rootB].shrink_to_fit();
  }
};

}  // namespace

double3 BruteForceVoxels::fractionalCentre(std::size_t index) const
{
  std::size_t nx = static_cast<std::size_t>(this->counts.x);
  std::size_t ny = static_cast<std::size_t>(this->counts.y);

  std::size_t i = index % nx;
  std::size_t j = (index / nx) % ny;
  std::size_t k = index / (nx * ny);

  return double3((static_cast<double>(i) + 0.5) / static_cast<double>(this->counts.x),
                 (static_cast<double>(j) + 0.5) / static_cast<double>(this->counts.y),
                 (static_cast<double>(k) + 0.5) / static_cast<double>(this->counts.z));
}

double3 BruteForceVoxels::centre(const BruteForceStructure &structure, std::size_t index) const
{
  return structure.unitCell.cell * this->fractionalCentre(index);
}

std::size_t BruteForceVoxels::voxelOf(const BruteForceStructure &structure, const double3 &position) const
{
  double3 s = structure.wrappedFractional(position);

  auto axis = [](double coordinate, std::int32_t count)
  {
    std::int32_t index = static_cast<std::int32_t>(coordinate * static_cast<double>(count));
    return std::clamp(index, std::int32_t{0}, count - 1);
  };

  return this->indexOf(axis(s.x, this->counts.x), axis(s.y, this->counts.y), axis(s.z, this->counts.z));
}

std::int32_t BruteForceVoxels::regionNear(const BruteForceStructure &structure, const double3 &position,
                                          std::int32_t rings) const
{
  std::size_t here = this->voxelOf(structure, position);
  if (this->regionOf[here] >= 0) return this->regionOf[here];

  std::size_t nx = static_cast<std::size_t>(this->counts.x);
  std::size_t ny = static_cast<std::size_t>(this->counts.y);

  std::int32_t i0 = static_cast<std::int32_t>(here % nx);
  std::int32_t j0 = static_cast<std::int32_t>((here / nx) % ny);
  std::int32_t k0 = static_cast<std::int32_t>(here / (nx * ny));

  double3 wanted = structure.wrappedFractional(position);

  std::int32_t best = -1;
  double nearest = std::numeric_limits<double>::max();

  for (std::int32_t dk = -rings; dk <= rings; ++dk)
  {
    for (std::int32_t dj = -rings; dj <= rings; ++dj)
    {
      for (std::int32_t di = -rings; di <= rings; ++di)
      {
        std::int32_t i = ((i0 + di) % this->counts.x + this->counts.x) % this->counts.x;
        std::int32_t j = ((j0 + dj) % this->counts.y + this->counts.y) % this->counts.y;
        std::int32_t k = ((k0 + dk) % this->counts.z + this->counts.z) % this->counts.z;

        std::size_t voxel = this->indexOf(i, j, k);
        std::int32_t region = this->regionOf[voxel];
        if (region < 0) continue;

        double3 to = structure.nearestImage(structure.unitCell.cell * wanted,
                                            this->centre(structure, voxel));
        double distance = double3::dot(to, to);
        if (distance < nearest)
        {
          nearest = distance;
          best = region;
        }
      }
    }
  }

  return best;
}

bool BruteForceVoxels::isInVoid(const BruteForceStructure &structure, const double3 &position) const
{
  return this->regionOf[this->voxelOf(structure, position)] >= 0;
}

bool BruteForceVoxels::isAccessible(const BruteForceStructure &structure, const double3 &position) const
{
  std::int32_t region = this->regionOf[this->voxelOf(structure, position)];
  return region >= 0 && this->regions[static_cast<std::size_t>(region)].percolates;
}

BruteForceVoxels BruteForceVoxels::build(const BruteForceStructure &structure, double targetSpacing,
                                         double threshold)
{
  std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();

  BruteForceVoxels self;

  const UnitCell &box = structure.unitCell;

  // The number of voxels along an axis is the length of the cell vector over the spacing asked for, and the spacing
  // kept is the step between neighbouring centres along that axis. Both were taken from the perpendicular widths
  // of the cell, the distances between its faces: along an axis that leans, the width is shorter than the vector by
  // the sine of the lean, so a cell with an angle of thirty degrees had half the voxels asked for along two of its
  // axes, steps of twice the spacing, and a spacing on record of half the step. What is compared with the grid in
  // mind (the validation's two grid steps, the first step of a walk uphill) was held to the smaller number.
  const double3 lengths((box.cell * double3(1.0, 0.0, 0.0)).length(), (box.cell * double3(0.0, 1.0, 0.0)).length(),
                        (box.cell * double3(0.0, 0.0, 1.0)).length());
  // (the distance between neighbouring planes of voxels, which is what a reach in Å is counted in below)
  const double3 widths = box.perpendicularWidths();

  auto along = [&](double length)
  {
    return static_cast<std::int32_t>(
        std::clamp(std::round(length / std::max(targetSpacing, 1.0e-6)), 4.0, 1024.0));
  };
  self.counts = int3(along(lengths.x), along(lengths.y), along(lengths.z));

  self.spacing = double3(lengths.x / static_cast<double>(self.counts.x), lengths.y / static_cast<double>(self.counts.y),
                         lengths.z / static_cast<double>(self.counts.z));
  const double3 planeSpacing(widths.x / static_cast<double>(self.counts.x), widths.y / static_cast<double>(self.counts.y),
                             widths.z / static_cast<double>(self.counts.z));

  std::size_t numberOfVoxels = static_cast<std::size_t>(self.counts.x) * static_cast<std::size_t>(self.counts.y) *
                               static_cast<std::size_t>(self.counts.z);
  self.voxelVolume = box.volume / static_cast<double>(numberOfVoxels);

  // The clearance at every voxel centre, the long way round.
  self.clearance.assign(numberOfVoxels, 0.0f);

  forEachBlock(numberOfVoxels, workersAvailable(),
               [&](std::size_t, std::size_t begin, std::size_t end)
               {
                 for (std::size_t voxel = begin; voxel < end; ++voxel)
                 {
                   // (held to what a float holds: a structure without atoms has the largest double for a
                   // clearance, which no float is)
                   self.clearance[voxel] = static_cast<float>(
                       std::min(structure.clearance(self.centre(structure, voxel)),
                                static_cast<double>(std::numeric_limits<float>::max())));
                 }
               });

  // Flood the voxels with room in them, joining each to the three neighbours ahead of it so that every pair
  // is looked at once, and noting which joins crossed a cell boundary.
  self.regionOf.assign(numberOfVoxels, -1);
  self.imageOf.assign(numberOfVoxels, int3(0, 0, 0));

  std::vector<std::size_t> voidVoxels;
  for (std::size_t voxel = 0; voxel < numberOfVoxels; ++voxel)
  {
    if (self.clearance[voxel] >= static_cast<float>(threshold)) voidVoxels.push_back(voxel);
  }
  self.numberOfVoidVoxels = voidVoxels.size();

  PeriodicUnionFind pieces(numberOfVoxels);

  const std::array<int3, 3> steps{int3(1, 0, 0), int3(0, 1, 0), int3(0, 0, 1)};

  // Which of the three steps ahead of a voxel a sphere of the threshold's size is shown to manage. Two neighbouring
  // voxels with room at their centres were joined with nothing asked about the line between them, and a wall
  // thinner than the step stands between two such centres: a cage shut by it was flooded into its neighbour, or
  // into its own image and so made a channel, which is the one mistake the pieces are said not to make (they may
  // be finer than the truth and never coarser). The room changes by no more than the distance moved, so along a
  // step of length L it is nowhere less than half of (the room at one end + the room at the other - L); where
  // that is not enough the room along the step is worked out as it is for a neck.
  const std::array<double3, 3> stepVectors{box.cell * double3(1.0 / static_cast<double>(self.counts.x), 0.0, 0.0),
                                           box.cell * double3(0.0, 1.0 / static_cast<double>(self.counts.y), 0.0),
                                           box.cell * double3(0.0, 0.0, 1.0 / static_cast<double>(self.counts.z))};
  std::vector<std::uint8_t> stepIsFree(numberOfVoxels, 0);
  forEachBlock(numberOfVoxels, workersAvailable(),
               [&](std::size_t, std::size_t firstVoxel, std::size_t lastVoxel)
               {
                 for (std::size_t voxel = firstVoxel; voxel < lastVoxel; ++voxel)
                 {
                   if (self.clearance[voxel] < static_cast<float>(threshold)) continue;

                   const std::array<std::int32_t, 3> at{
                       static_cast<std::int32_t>(voxel % static_cast<std::size_t>(self.counts.x)),
                       static_cast<std::int32_t>((voxel / static_cast<std::size_t>(self.counts.x)) %
                                                 static_cast<std::size_t>(self.counts.y)),
                       static_cast<std::int32_t>(voxel / (static_cast<std::size_t>(self.counts.x) *
                                                          static_cast<std::size_t>(self.counts.y)))};
                   for (std::size_t s = 0; s < steps.size(); ++s)
                   {
                     const std::size_t there = self.indexOf((at[0] + steps[s].x) % self.counts.x,
                                                            (at[1] + steps[s].y) % self.counts.y,
                                                            (at[2] + steps[s].z) % self.counts.z);
                     if (self.clearance[there] < static_cast<float>(threshold)) continue;

                     // (the rooms are kept as floats: a hair is allowed for what that rounds away)
                     const double atLeast = 0.5 * (static_cast<double>(self.clearance[voxel]) +
                                                   static_cast<double>(self.clearance[there]) - stepVectors[s].length());
                     if (atLeast - 1.0e-5 >= threshold ||
                         structure.segmentClearance(self.centre(structure, voxel), stepVectors[s]) >= threshold)
                     {
                       stepIsFree[voxel] |= static_cast<std::uint8_t>(1u << s);
                     }
                   }
                 }
               });

  for (std::int32_t k = 0; k < self.counts.z; ++k)
  {
    for (std::int32_t j = 0; j < self.counts.y; ++j)
    {
      for (std::int32_t i = 0; i < self.counts.x; ++i)
      {
        std::size_t here = self.indexOf(i, j, k);
        if (self.clearance[here] < static_cast<float>(threshold)) continue;

        for (std::size_t s = 0; s < steps.size(); ++s)
        {
          if ((stepIsFree[here] & static_cast<std::uint8_t>(1u << s)) == 0) continue;

          const int3 &step = steps[s];
          std::int32_t ni = i + step.x;
          std::int32_t nj = j + step.y;
          std::int32_t nk = k + step.z;

          // Which way the step left the cell, which is the translation the join carries.
          int3 crossing(0, 0, 0);
          if (ni >= self.counts.x)
          {
            ni -= self.counts.x;
            crossing.x = 1;
          }
          if (nj >= self.counts.y)
          {
            nj -= self.counts.y;
            crossing.y = 1;
          }
          if (nk >= self.counts.z)
          {
            nk -= self.counts.z;
            crossing.z = 1;
          }

          std::size_t there = self.indexOf(ni, nj, nk);
          if (self.clearance[there] < static_cast<float>(threshold)) continue;

          pieces.join(here, there, crossing);
        }
      }
    }
  }

  // The necks the grid stepped over.
  //
  // Two void voxels near each other but in different pieces are either side of something the flood could
  // not cross. Sometimes that something is a wall, and sometimes it is a passage the probe fits through
  // whose centre-line no voxel centre happened to land on. Which of the two it is can be settled without
  // refining anything: the room a sphere has along a straight segment is the distance from the nearest atom
  // to that segment less its radius, so one call says whether the whole line is passable.
  //
  // Only voxels against a wall start a search, since a voxel the flood stepped out of on all six sides is not
  // next to anything it failed to cross. Candidates are tried nearest first, because the nearest is the most
  // likely to be a passage and one success spares the rest.
  {
    double coarsest = std::max({self.spacing.x, self.spacing.y, self.spacing.z});
    double reach = std::max(1.0, 6.0 * coarsest);

    // The rings of voxels round one that hold everything within the reach: the reach over the distance between
    // neighbouring planes of voxels, which along an axis that leans is less than the step along it. They were held
    // to half the cell, on the thought that the rest is the same voxels again; but those are other images of
    // them, at other distances and with other translations to carry. In a cell that leans the image nearest in
    // space is often not the one fewest voxels away, and in a cell a few voxels across a line to the next image of
    // a voxel is the shortest proof there is that its piece runs away: both were never offered. The box of
    // voxels this makes leans with the cell and reaches far along its long diagonal, so what is offered is
    // held to the distance the corner of the box is at in a cell that does not lean.
    auto ringsAlong = [&](double step)
    {
      return std::max(1, static_cast<std::int32_t>(std::min(std::ceil(reach / std::max(step, 1.0e-9)), 4096.0)));
    };
    int3 rings(ringsAlong(planeSpacing.x), ringsAlong(planeSpacing.y), ringsAlong(planeSpacing.z));
    const double furthestSquared = 3.0 * reach * reach;

    // How many lines one pair of pieces is worth trying. Two pieces separated by a wall thinner than the
    // reach offer a great many pairs and none of them will do, so the search is not allowed to spend the
    // run on a wall it has already failed to get through.
    //
    // The tries are counted by the voxel they start from as well, for two pieces as for a piece and its own image.
    // Across a thin wall one voxel has more voxels of the other piece within its reach than the 512 lines a pair
    // was allowed in all, so the first voxel against the wall spent them, wherever along the wall the window was,
    // and two pieces joined by a window narrower than a voxel stayed apart.
    const std::size_t mostTriesPerPair = 65536;
    const std::size_t mostTriesPerVoxel = 32;
    const std::size_t mostTriesPerCycle = 65536;
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> tried;

    // Two voxels of one piece whose line goes round the cell: the translation the piece would be found to repeat
    // under if the line is passable, when that is one its translations so far do not span. With one cage to a cell
    // the two sides of a window the flood stepped over are the same piece, the cage and its own image, and a pair
    // of one piece was never tried: the cage stayed a pocket, and a channel whose side windows were stepped over
    // stayed one-dimensional.
    std::map<std::tuple<std::size_t, std::int32_t, std::int32_t, std::int32_t>, std::size_t> triedCycles;
    struct SpanOfPiece
    {
      std::size_t numberOfCycles{std::numeric_limits<std::size_t>::max()};
      std::vector<int3> basis;
    };
    std::unordered_map<std::size_t, SpanOfPiece> spans;
    auto closesNewCycle = [&](std::size_t a, std::size_t b, const int3 &crossing) -> std::optional<int3>
    {
      auto [rootA, toRootA] = pieces.find(a);
      auto [rootB, toRootB] = pieces.find(b);
      if (rootA != rootB) return std::nullopt;
      const int3 between(toRootA.x + crossing.x - toRootB.x, toRootA.y + crossing.y - toRootB.y,
                         toRootA.z + crossing.z - toRootB.z);
      if (between.x == 0 && between.y == 0 && between.z == 0) return std::nullopt;
      // (the translations of a piece are many, one for every join that went round the cell: a basis of the
      // lattice they generate is kept, at most three vectors, and found again when the piece has gained one)
      SpanOfPiece &span = spans[rootA];
      const std::vector<int3> &cycles = pieces.cycles[rootA];
      if (span.numberOfCycles != cycles.size())
      {
        span.basis = latticeBasis(cycles);
        span.numberOfCycles = cycles.size();
      }
      // A translation that is already among those of the piece joins nothing. One outside their lattice does,
      // whether it adds a direction or lies in the directions there are: the piece is then fewer pieces of the
      // crystal than its translations so far say (see 'latticeSublatticeIndex').
      std::vector<int3> extended = span.basis;
      extended.push_back(between);
      if (latticeBasis(extended) == span.basis) return std::nullopt;
      return between;
    };

    struct Candidate
    {
      double distanceSquared;
      std::size_t voxel;
      int3 crossing;
    };
    std::vector<Candidate> candidates;
    std::vector<std::pair<std::size_t, std::size_t>> triesFromHereTo;  // the other piece, and the lines tried to it

    const double3x3 &cell = structure.unitCell.cell;

    for (std::size_t here : voidVoxels)
    {
      std::int32_t i0 = static_cast<std::int32_t>(here % static_cast<std::size_t>(self.counts.x));
      std::int32_t j0 = static_cast<std::int32_t>((here / static_cast<std::size_t>(self.counts.x)) %
                                                  static_cast<std::size_t>(self.counts.y));
      std::int32_t k0 = static_cast<std::int32_t>(here / (static_cast<std::size_t>(self.counts.x) *
                                                          static_cast<std::size_t>(self.counts.y)));

      auto wrapped = [&](std::int32_t i, std::int32_t j, std::int32_t k)
      {
        return self.indexOf((i % self.counts.x + self.counts.x) % self.counts.x,
                            (j % self.counts.y + self.counts.y) % self.counts.y,
                            (k % self.counts.z + self.counts.z) % self.counts.z);
      };

      // Against a wall is where the flood did not take one of the six steps: to a neighbour without room, or to
      // one with room across something the step does not clear ('stepIsFree', which has no bit for either). It
      // was asked of the room of the neighbours alone. A wall thinner than a voxel that stands between two planes
      // of voxel centres leaves every voxel with room on all six sides, so that no voxel was against it and no
      // line was tried: a hole in such a wall that no step between face neighbours goes through, but a line
      // between two other voxels does, was never found, and the two sides stayed apart.
      bool againstAWall = false;
      for (std::size_t s = 0; s < steps.size(); ++s)
      {
        const int3 &step = steps[s];
        const std::uint8_t bit = static_cast<std::uint8_t>(1u << s);
        if ((stepIsFree[here] & bit) == 0 ||
            (stepIsFree[wrapped(i0 - step.x, j0 - step.y, k0 - step.z)] & bit) == 0)
        {
          againstAWall = true;
          break;
        }
      }
      if (!againstAWall) continue;

      double3 from = cell * self.fractionalCentre(here);
      std::size_t rootHere = pieces.find(here).first;

      candidates.clear();

      for (std::int32_t dk = -rings.z; dk <= rings.z; ++dk)
      {
        for (std::int32_t dj = -rings.y; dj <= rings.y; ++dj)
        {
          for (std::int32_t di = -rings.x; di <= rings.x; ++di)
          {
            if (di == 0 && dj == 0 && dk == 0) continue;

            // (the line from here to there, which is the same for every voxel: the steps along the cell vectors)
            const double3 gap = static_cast<double>(di) * stepVectors[0] + static_cast<double>(dj) * stepVectors[1] +
                                static_cast<double>(dk) * stepVectors[2];
            const double gapSquared = double3::dot(gap, gap);
            if (gapSquared > furthestSquared) continue;

            std::size_t there = wrapped(i0 + di, j0 + dj, k0 + dk);
            if (self.clearance[there] < static_cast<float>(threshold)) continue;

            // Which way round the cell the walk went, which is the translation the join carries.
            auto crossed = [](std::int32_t start, std::int32_t step, std::int32_t count)
            {
              return static_cast<std::int32_t>(std::floor(static_cast<double>(start + step) /
                                                          static_cast<double>(count)));
            };
            int3 crossing(crossed(i0, di, self.counts.x), crossed(j0, dj, self.counts.y),
                          crossed(k0, dk, self.counts.z));

            // A pair of one piece is of no use, unless the line between them goes round the cell a way the piece
            // is not yet known to: see 'closesNewCycle'.
            if (pieces.find(there).first == rootHere && !closesNewCycle(here, there, crossing).has_value()) continue;

            candidates.push_back(Candidate{.distanceSquared = gapSquared, .voxel = there, .crossing = crossing});
          }
        }
      }

      std::ranges::sort(candidates, {}, &Candidate::distanceSquared);

      std::size_t triesFromHere = 0;
      triesFromHereTo.clear();
      for (const Candidate &candidate : candidates)
      {
        std::size_t rootThere = pieces.find(candidate.voxel).first;
        rootHere = pieces.find(here).first;
        std::optional<int3> cycle{};
        if (rootThere == rootHere)
        {
          cycle = closesNewCycle(here, candidate.voxel, candidate.crossing);
          if (!cycle.has_value()) continue;
        }

        std::pair<std::size_t, std::size_t> pair{std::min(rootHere, rootThere), std::max(rootHere, rootThere)};
        // (a piece against its own image has its tries counted by the way round the cell that is tried)
        // A piece against its own image has its tries counted by the way round the cell that is tried, and by the
        // voxel they start from: the wall between a cage and its image is all of the cage's wall, and the tries
        // one pair of pieces is allowed were spent on the first voxel against it, wherever the window was.
        if (cycle.has_value())
        {
          if (triesFromHere >= mostTriesPerVoxel) continue;
          ++triesFromHere;
        }
        else
        {
          // (and to each other piece its own count, so that a piece that is near does not use up the lines to one
          // that is further off)
          auto to = std::ranges::find(triesFromHereTo, rootThere, &std::pair<std::size_t, std::size_t>::first);
          if (to == triesFromHereTo.end()) to = triesFromHereTo.insert(to, {rootThere, 0uz});
          if (to->second >= mostTriesPerVoxel) continue;
          ++to->second;
        }
        std::size_t &spent =
            cycle.has_value() ? triedCycles[{rootHere, cycle->x, cycle->y, cycle->z}] : tried[pair];
        if (spent >= (cycle.has_value() ? mostTriesPerCycle : mostTriesPerPair)) continue;
        ++spent;
        ++self.necksTried;

        double3 to = cell * (self.fractionalCentre(candidate.voxel) +
                             double3(static_cast<double>(candidate.crossing.x),
                                     static_cast<double>(candidate.crossing.y),
                                     static_cast<double>(candidate.crossing.z)));

        if (structure.segmentClearance(from, to - from) < threshold) continue;

        pieces.join(here, candidate.voxel, candidate.crossing);
        ++self.necksProved;
      }
    }
  }

  // Number the pieces in the order their roots are met, so that the numbering does not depend on the flood.
  std::unordered_map<std::size_t, std::int32_t> numbering;
  for (std::size_t voxel : voidVoxels)
  {
    auto [root, toRoot] = pieces.find(voxel);
    self.imageOf[voxel] = toRoot;

    auto [entry, inserted] = numbering.try_emplace(root, static_cast<std::int32_t>(self.regions.size()));
    if (inserted)
    {
      BruteForceRegion region;
      region.dimensionality = static_cast<std::size_t>(latticeVectorRank(pieces.cycles[root]));
      region.multiplicity = latticeSublatticeIndex(pieces.cycles[root]);
      region.percolates = region.dimensionality > 0;
      region.deepestVoxel = voxel;
      region.deepestClearance = self.clearance[voxel];
      self.regions.push_back(region);
    }

    std::int32_t id = entry->second;
    self.regionOf[voxel] = id;

    BruteForceRegion &region = self.regions[static_cast<std::size_t>(id)];
    ++region.numberOfVoxels;
    if (self.clearance[voxel] > region.deepestClearance)
    {
      region.deepestClearance = self.clearance[voxel];
      region.deepestVoxel = voxel;
    }
  }

  for (BruteForceRegion &region : self.regions)
  {
    region.volume = static_cast<double>(region.numberOfVoxels) * self.voxelVolume;

    // A piece whose translations generate a sublattice of index m is m channels of the crystal that fall on the
    // same voxels of the cell; it was counted as one.
    if (region.percolates)
      self.numberOfChannels += region.multiplicity;
    else
      ++self.numberOfPockets;
  }

  double perVoxel = 1.0 / static_cast<double>(numberOfVoxels);
  self.voidFraction = static_cast<double>(self.numberOfVoidVoxels) * perVoxel;

  std::size_t accessibleVoxels = 0;
  for (const BruteForceRegion &region : self.regions)
  {
    if (region.percolates) accessibleVoxels += region.numberOfVoxels;
  }
  self.accessibleFraction = static_cast<double>(accessibleVoxels) * perVoxel;
  self.blockedFraction = self.voidFraction - self.accessibleFraction;

  std::chrono::duration<double> timing = std::chrono::steady_clock::now() - begin;
  self.seconds = timing.count();

  return self;
}
