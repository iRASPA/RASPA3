module;

module grid_connected_components;

import std;

import int3;
import int128;
import uint3;
import double3;


int latticeVectorRank(const std::vector<int3> &vectors)
{
  using vector = std::array<std::int64_t, 3>;
  auto cross = [](const vector &u, const vector &v)
  { return vector{u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]}; };
  auto nonZero = [](const vector &u) { return u[0] != 0 || u[1] != 0 || u[2] != 0; };
  // A direction is what matters and not its length, so each is brought down to its lowest terms: left as they
  // came, the normal grew as the square of the entries and its product with a third as their cube, past what
  // sixty-four bits hold for windings of a million or so, and three independent vectors were counted as two.
  auto reduced = [](vector u)
  {
    const std::int64_t divisor = std::gcd(std::gcd(u[0], u[1]), u[2]);
    if (divisor > 1)
      for (std::int64_t &entry : u) entry /= divisor;
    return u;
  };

  vector along{}, normal{};
  int rank = 0;
  for (const int3 &v : vectors)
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


// (as in 'channel_analysis', which this module does not import)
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


GridComponents::GridComponents() {}


GridComponents::~GridComponents() {}


double GridComponents::occupiedFraction() const
{
  if (this->voxelPore.empty()) return 0.0;
  return static_cast<double>(this->numberOfOpenVoxels) / static_cast<double>(this->voxelPore.size());
}


double GridComponents::channelFraction() const
{
  if (this->voxelPore.empty()) return 0.0;

  std::size_t channelVoxels = 0;
  for (const GridPore &pore : this->pores)
  {
    if (pore.isChannel) channelVoxels += pore.numberOfVoxels;
  }
  return static_cast<double>(channelVoxels) / static_cast<double>(this->voxelPore.size());
}


GridComponents GridComponents::compute(uint3 gridSize, std::span<const float> openness, double lowestOpenness)
{
  std::chrono::steady_clock::time_point time_begin = std::chrono::steady_clock::now();

  GridComponents components;
  components.lowestOpenness = lowestOpenness;

  const std::int32_t nx = static_cast<std::int32_t>(gridSize.x);
  const std::int32_t ny = static_cast<std::int32_t>(gridSize.y);
  const std::int32_t nz = static_cast<std::int32_t>(gridSize.z);
  const std::size_t numberOfVoxels = openness.size();

  // a voxel is named by a 32-bit number throughout, and its strides are worked out in one
  if (numberOfVoxels > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
  {
    throw std::runtime_error(std::format("GridComponents: a grid of {} voxels is more than a 32-bit index can name ({})\n",
                                         numberOfVoxels, std::numeric_limits<std::int32_t>::max()));
  }
  components.voxelPore.assign(numberOfVoxels, -1);
  if (numberOfVoxels == 0) return components;

  const float threshold = static_cast<float>(lowestOpenness);

  // Two open points touching only at an edge or a corner share a passage of no cross-section, so the void is
  // followed through faces alone. That is also what keeps a structure from being called percolating and
  // sealed at once: the void takes the six face neighbours and the solid gets the diagonals.
  const std::array<int3, 6> directions{int3(1, 0, 0),  int3(-1, 0, 0), int3(0, 1, 0),
                                       int3(0, -1, 0), int3(0, 0, 1),  int3(0, 0, -1)};

  // Only the points the probe fits at are labelled, and the walk below works on those labels, so the
  // bookkeeping is proportional to the open space rather than to the cell.
  std::vector<std::int32_t> label(numberOfVoxels, -1);
  std::vector<std::int32_t> labelVoxel;
  labelVoxel.reserve(numberOfVoxels / 4);
  for (std::size_t v = 0; v < numberOfVoxels; ++v)
  {
    if (openness[v] >= threshold)
    {
      label[v] = static_cast<std::int32_t>(labelVoxel.size());
      labelVoxel.push_back(static_cast<std::int32_t>(v));
    }
  }
  components.numberOfOpenVoxels = labelVoxel.size();
  if (labelVoxel.empty())
  {
    std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - time_begin;
    components.seconds = elapsed.count();
    return components;
  }

  std::vector<int3> displacement(labelVoxel.size(), int3(0, 0, 0));
  std::vector<std::uint8_t> visited(labelVoxel.size(), 0);
  std::vector<std::int32_t> stack;

  for (std::size_t start = 0; start < labelVoxel.size(); ++start)
  {
    if (visited[start]) continue;

    GridPore pore;
    std::vector<int3> windings;
    std::size_t poreVoxels = 0;
    double3 centreSum(0.0, 0.0, 0.0);

    stack.clear();
    stack.push_back(static_cast<std::int32_t>(start));
    visited[start] = 1;
    displacement[start] = int3(0, 0, 0);

    std::int32_t poreId = static_cast<std::int32_t>(components.pores.size());

    {
      std::int32_t v = labelVoxel[start];
      std::int32_t k = v / (nx * ny);
      std::int32_t j = (v / nx) % ny;
      std::int32_t i = v % nx;
      pore.exampleVoxel = int3(i, j, k);
      pore.widestVoxel = pore.exampleVoxel;
      pore.largestOpenness = static_cast<double>(openness[static_cast<std::size_t>(v)]);
    }

    while (!stack.empty())
    {
      const std::size_t current = static_cast<std::size_t>(stack.back());
      stack.pop_back();

      const std::int32_t voxel = labelVoxel[current];
      components.voxelPore[static_cast<std::size_t>(voxel)] = poreId;
      ++poreVoxels;

      const double room = static_cast<double>(openness[static_cast<std::size_t>(voxel)]);
      const std::int32_t k = voxel / (nx * ny);
      const std::int32_t j = (voxel / nx) % ny;
      const std::int32_t i = voxel % nx;
      if (room > pore.largestOpenness)
      {
        pore.largestOpenness = room;
        pore.widestVoxel = int3(i, j, k);
      }

      const int3 here = displacement[current];

      centreSum += double3((static_cast<double>(i) / static_cast<double>(nx)) + static_cast<double>(here.x),
                           (static_cast<double>(j) / static_cast<double>(ny)) + static_cast<double>(here.y),
                           (static_cast<double>(k) / static_cast<double>(nz)) + static_cast<double>(here.z));

      for (const int3 &direction : directions)
      {
        // Where the step leaves the cell it comes back in on the far side, one cell over, and that cell is
        // the translation the step crosses. Adding those up along a walk is what makes a loop back to the
        // starting point report the translation it returned by rather than nothing at all.
        std::int32_t ni = i + direction.x;
        std::int32_t nj = j + direction.y;
        std::int32_t nk = k + direction.z;
        int3 crossed(0, 0, 0);

        if (ni < 0)
        {
          ni += nx;
          crossed.x = -1;
        }
        else if (ni >= nx)
        {
          ni -= nx;
          crossed.x = 1;
        }
        if (nj < 0)
        {
          nj += ny;
          crossed.y = -1;
        }
        else if (nj >= ny)
        {
          nj -= ny;
          crossed.y = 1;
        }
        if (nk < 0)
        {
          nk += nz;
          crossed.z = -1;
        }
        else if (nk >= nz)
        {
          nk -= nz;
          crossed.z = 1;
        }

        const std::size_t neighbourVoxel = static_cast<std::size_t>((nk * ny + nj) * nx + ni);
        if (label[neighbourVoxel] < 0) continue;
        const std::size_t neighbour = static_cast<std::size_t>(label[neighbourVoxel]);

        const int3 there = here + crossed;
        if (!visited[neighbour])
        {
          visited[neighbour] = 1;
          displacement[neighbour] = there;
          stack.push_back(static_cast<std::int32_t>(neighbour));
        }
        else
        {
          int3 loop = there - displacement[neighbour];
          if (loop.x != 0 || loop.y != 0 || loop.z != 0)
          {
            // Only what generates the lattice of the translations is kept, at most three vectors, so a channel
            // of a million points does not carry a million copies of the same direction. (Kept were the first
            // translations to widen the span, which fix the rank but not the lattice: a later one inside the
            // span and outside the lattice of those says the pore is fewer pieces of the crystal than they do.)
            windings.push_back(loop);
            windings = latticeBasis(windings);
          }
        }
      }
    }

    pore.numberOfVoxels = poreVoxels;
    if (poreVoxels > 0)
    {
      double3 centre = centreSum / static_cast<double>(poreVoxels);
      pore.centroidFractional = double3::fract(centre);
    }
    pore.windingVectors = windings;
    pore.dimensionality = latticeVectorRank(windings);
    pore.isChannel = pore.dimensionality > 0;
    pore.multiplicity = latticeSublatticeIndex(windings);

    // A pore whose translations generate a sublattice of index m is m channels of the crystal that fall on the
    // same points of the cell (see 'latticeSublatticeIndex'); it was counted as one.
    if (pore.isChannel)
      components.numberOfChannels += pore.multiplicity;
    else
      ++components.numberOfPockets;

    if (!pore.isChannel && pore.numberOfVoxels == 1) ++components.numberOfSinglePointPockets;

    components.dimensionality = std::max(components.dimensionality, pore.dimensionality);
    components.pores.push_back(pore);
  }

  // Channels first, then the roomiest pores, so that what a report shows first is what holds the most.
  std::vector<std::int32_t> ordering(components.pores.size());
  std::iota(ordering.begin(), ordering.end(), std::int32_t{0});
  std::ranges::sort(ordering, [&components](std::int32_t a, std::int32_t b)
                    {
                      const GridPore &left = components.pores[static_cast<std::size_t>(a)];
                      const GridPore &right = components.pores[static_cast<std::size_t>(b)];
                      if (left.isChannel != right.isChannel) return left.isChannel;
                      if (left.dimensionality != right.dimensionality) return left.dimensionality > right.dimensionality;
                      return left.numberOfVoxels > right.numberOfVoxels;
                    });

  std::vector<std::int32_t> renumbered(components.pores.size());
  std::vector<GridPore> sorted(components.pores.size());
  for (std::size_t position = 0; position < ordering.size(); ++position)
  {
    renumbered[static_cast<std::size_t>(ordering[position])] = static_cast<std::int32_t>(position);
    sorted[position] = components.pores[static_cast<std::size_t>(ordering[position])];
  }
  components.pores = sorted;
  for (std::int32_t &pore : components.voxelPore)
  {
    if (pore >= 0) pore = renumbered[static_cast<std::size_t>(pore)];
  }

  std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - time_begin;
  components.seconds = elapsed.count();

  return components;
}
