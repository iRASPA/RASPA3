module;

module skvoronoi;

import std;

import int3;
import double3;
import double3x3;
import finite_value;

// Implementation notes
// --------------------
// The interface is fractional-native, but each Voronoi cell is constructed as a convex
// polyhedron in Cartesian displacement coordinates x = r - r_i (relative to the site):
// candidate separations are mapped through the cell matrix h once, after which every
// bisector is the plain Euclidean plane x·Δ = ½|Δ|². This is algebraically identical to
// cutting in fractional space with the metric tensor M = hᵀh (the plane distances are the
// same dot products), but avoids one matrix-vector product per candidate and per vertex
// bound. Fractional vertex positions are recovered through h⁻¹ on output only.
//
// Candidates are found with a cell list over the fractional unit cube: bins are walked
// outward in Chebyshev shells (wrapping periodically, so lattice images are enumerated on
// the fly), and the walk terminates once the Cartesian lower bound of the next shell
// exceeds twice the largest vertex distance of the current cell — beyond that no plane
// can intersect it.

namespace
{
struct PolyFace
{
  std::vector<std::size_t> vertexIndices;
  bool hasSource{false};
  std::size_t neighborIndex{};
  int3 neighborImage{};
  double rsq{};
  double3 delta{};  // Cartesian displacement towards the neighbor [Å]
};

struct Polyhedron
{
  std::vector<double3> vertices;  // Cartesian, relative to the site [Å]
  std::vector<PolyFace> faces;
};

struct Candidate
{
  double rsq;
  double3 delta;  // Cartesian displacement towards the neighbor [Å]
  std::size_t index;
  int3 image;
};

// Reusable scratch buffers; one instance is shared across all plane cuts of a cell (and
// across cells in computeAllCells), so steady-state cutting performs no heap allocation.
struct Workspace
{
  std::vector<double> distance;
  std::vector<std::int8_t> side;
  std::vector<std::size_t> clipped;  // clipped polygon under construction
  struct EdgeCut
  {
    std::size_t a;
    std::size_t b;
    std::size_t index;
  };
  std::vector<EdgeCut> edgeCuts;
  // the edges of the faces that are left in the cutting plane, those of them without a twin (reversed), and
  // which of the latter a closing face has taken
  std::vector<std::pair<std::size_t, std::size_t>> planeEdges;
  std::vector<std::pair<std::size_t, std::size_t>> openEdges;
  std::vector<std::size_t> chain;
  std::vector<std::uint8_t> edgeUsed;
  std::vector<std::size_t> remap;
  std::vector<double3> compactedVertices;
  std::vector<Candidate> shellCandidates;
  // (distance, candidate) pairs, so that putting a shell in order of distance moves sixteen bytes per
  // candidate rather than the whole of one.
  std::vector<std::pair<double, std::uint32_t>> shellOrder;
  // the offsets of a shell along each axis whose layer of bins holds a site
  std::array<std::vector<int>, 3> shellOffsets;
};

Polyhedron makeInitialCube(double halfWidth)
{
  Polyhedron poly;
  poly.vertices.reserve(64);
  poly.faces.reserve(32);
  poly.vertices = {double3(-halfWidth, -halfWidth, -halfWidth), double3(halfWidth, -halfWidth, -halfWidth),
                   double3(halfWidth, halfWidth, -halfWidth),   double3(-halfWidth, halfWidth, -halfWidth),
                   double3(-halfWidth, -halfWidth, halfWidth),  double3(halfWidth, -halfWidth, halfWidth),
                   double3(halfWidth, halfWidth, halfWidth),    double3(-halfWidth, halfWidth, halfWidth)};
  poly.faces.resize(6);
  poly.faces[0].vertexIndices = {0, 3, 2, 1};  // z = -h
  poly.faces[1].vertexIndices = {4, 5, 6, 7};  // z = +h
  poly.faces[2].vertexIndices = {0, 1, 5, 4};  // y = -h
  poly.faces[3].vertexIndices = {2, 3, 7, 6};  // y = +h
  poly.faces[4].vertexIndices = {0, 4, 7, 3};  // x = -h
  poly.faces[5].vertexIndices = {1, 2, 6, 5};  // x = +h
  return poly;
}

void compactVertices(Polyhedron &poly, Workspace &ws)
{
  ws.remap.assign(poly.vertices.size(), std::numeric_limits<std::size_t>::max());
  ws.compactedVertices.clear();
  for (PolyFace &face : poly.faces)
  {
    for (std::size_t &index : face.vertexIndices)
    {
      if (ws.remap[index] == std::numeric_limits<std::size_t>::max())
      {
        ws.remap[index] = ws.compactedVertices.size();
        ws.compactedVertices.push_back(poly.vertices[index]);
      }
      index = ws.remap[index];
    }
  }
  std::swap(poly.vertices, ws.compactedVertices);
}

// Cuts the polyhedron by the halfspace { x : x·n <= b }, with n the vector to the neighbor. The closing face
// inherits the neighbor bookkeeping of `source`. `extent` is the half-width of the cube that the polyhedron was
// cut from. Returns true when the plane actually cut something.
bool cutByPlane(Polyhedron &poly, const double3 &n, double b, double extent, const PolyFace &source, Workspace &ws)
{
  // A vertex counts as on the plane within 1e-10 of the distance to it (of half the distance between the two sites
  // where a radical plane passes closer by), and within the rounding of x·n. The coordinates of a vertex come out of
  // cuts of edges as long as the first cube, so that they carry some ten rounding units of its size, however small the
  // cell has become.
  // (The tolerance was at least 1e-10 Å^2, which is 1e-10 / |n| as a distance: more than the width of the cell between
  // two sites less than 1e-5 Å apart, whose cells were taken for those of hidden sites and had no volume.)
  const double tolerance = std::max(1.0e-10 * std::max(0.5 * n.length_squared(), std::fabs(b)),
                                    16.0 * std::numeric_limits<double>::epsilon() * extent * n.length());
  const std::size_t oldVertexCount = poly.vertices.size();

  ws.distance.resize(oldVertexCount);
  ws.side.resize(oldVertexCount);
  bool anyOutside = false;
  bool anyInside = false;
  for (std::size_t i = 0; i < oldVertexCount; ++i)
  {
    ws.distance[i] = double3::dot(poly.vertices[i], n) - b;
    ws.side[i] = ws.distance[i] > tolerance ? 1 : (ws.distance[i] < -tolerance ? -1 : 0);
    anyOutside = anyOutside || (ws.side[i] > 0);
    anyInside = anyInside || (ws.side[i] < 0);
  }
  if (!anyOutside) return false;
  if (!anyInside)
  {
    // Every remaining vertex is on the far side of the plane: the radical plane of a
    // heavier neighbour has clipped the cell away entirely. This is a hidden site (its
    // power cell is empty), exactly as voro++ reports for a fully engulfed atom. Signal
    // the empty cell by clearing the polyhedron.
    poly.vertices.clear();
    poly.faces.clear();
    return true;
  }

  // Clip every face polygon in place; interpolated vertices are cached per polyhedron
  // edge (linear scan — a cut crosses only a handful of edges) so adjacent faces share
  // them.
  ws.edgeCuts.clear();
  for (PolyFace &face : poly.faces)
  {
    std::size_t count = face.vertexIndices.size();
    bool touched = false;
    for (std::size_t k = 0; k < count && !touched; ++k) touched = (ws.side[face.vertexIndices[k]] >= 0);
    if (!touched) continue;  // face strictly inside; unchanged

    // A face without a vertex strictly inside lies in the cutting plane (or beyond it): the closing face below
    // takes its place, as the edges of its neighbours along it are then open. (That holds for a face whose
    // vertices are all within the tolerance on the inner side of the plane too: with a vertex of the cell beyond
    // the plane such a face is of the size of the tolerance, and counts as in the plane.)
    bool inside = false;
    for (std::size_t k = 0; k < count && !inside; ++k) inside = (ws.side[face.vertexIndices[k]] < 0);
    if (!inside)
    {
      face.vertexIndices.clear();
      continue;
    }

    ws.clipped.clear();
    for (std::size_t k = 0; k < count; ++k)
    {
      std::size_t a = face.vertexIndices[k];
      std::size_t b2 = face.vertexIndices[(k + 1) % count];
      if (ws.side[a] <= 0) ws.clipped.push_back(a);
      if (static_cast<int>(ws.side[a]) * static_cast<int>(ws.side[b2]) < 0)
      {
        std::size_t lo = std::min(a, b2), hi = std::max(a, b2);
        std::size_t newIndex = std::numeric_limits<std::size_t>::max();
        for (const Workspace::EdgeCut &cut : ws.edgeCuts)
        {
          if (cut.a == lo && cut.b == hi)
          {
            newIndex = cut.index;
            break;
          }
        }
        if (newIndex == std::numeric_limits<std::size_t>::max())
        {
          double t = ws.distance[a] / (ws.distance[a] - ws.distance[b2]);
          poly.vertices.push_back(poly.vertices[a] + t * (poly.vertices[b2] - poly.vertices[a]));
          newIndex = poly.vertices.size() - 1;
          ws.edgeCuts.push_back({lo, hi, newIndex});
        }
        ws.clipped.push_back(newIndex);
      }
    }
    face.vertexIndices.assign(ws.clipped.begin(), ws.clipped.end());
  }
  std::erase_if(poly.faces, [](const PolyFace &face) { return face.vertexIndices.size() < 3; });

  // The closing face is the border of the faces that are left: their edges in the cutting plane that no other
  // face has in the opposite direction, chained in that opposite direction, which is right-handed around the
  // outward normal as the faces are. A vertex within the tolerance of the plane counts as on it, and an edge can
  // only be open if both its ends are: a new vertex of a cut edge, or such a vertex on the plane.
  // (The vertices on the plane were sorted by their angle about the centroid of all of them. A face that the plane
  // grazes, with a vertex on either side of it and three or more within the tolerance, keeps those vertices, and
  // they all went into the closing face as well, which then lay over that face: its edges were there twice in the
  // same direction, the cell was no closed surface, and its volume counted the pyramid of the face twice, 6% of a
  // truncated octahedron for one of its hexagons. Sites displaced by 1e-10 from a cubic lattice, where the planes
  // of the further neighbours pass through the edges and the corners of the cell, gave this for half the cells.)
  const auto onPlane = [&](std::size_t index) { return index >= oldVertexCount || ws.side[index] == 0; };
  ws.planeEdges.clear();
  for (const PolyFace &face : poly.faces)
  {
    const std::size_t count = face.vertexIndices.size();
    for (std::size_t k = 0; k < count; ++k)
    {
      const std::size_t from = face.vertexIndices[k];
      const std::size_t to = face.vertexIndices[(k + 1) % count];
      if (onPlane(from) && onPlane(to)) ws.planeEdges.push_back({from, to});
    }
  }
  ws.openEdges.clear();
  for (const auto &[from, to] : ws.planeEdges)
  {
    if (std::ranges::find(ws.planeEdges, std::pair{to, from}) == ws.planeEdges.end())
    {
      ws.openEdges.push_back({to, from});
    }
  }
  // One loop for a convex cell; vertices that the tolerance places on the plane against the geometry (a face of
  // the size of the tolerance away from the cut) can give a second one, which is closed as well.
  // A loop is closed where the chain comes back to a vertex that it has passed, whichever that is, and the chain
  // goes on from there with what came before it. Two loops that touch in one vertex, which then has two open
  // edges out of it, are two faces this way: followed to the start of the chain only, the first open edge out
  // of that vertex could be the one of the other loop, and the two became one face that passes the vertex
  // twice.
  ws.edgeUsed.assign(ws.openEdges.size(), 0);
  for (std::size_t start = 0; start < ws.openEdges.size(); ++start)
  {
    if (ws.edgeUsed[start]) continue;
    ws.chain.clear();
    for (std::size_t current = start;;)
    {
      ws.edgeUsed[current] = 1;
      ws.chain.push_back(ws.openEdges[current].first);
      const std::size_t end = ws.openEdges[current].second;
      const auto passed = std::ranges::find(ws.chain, end);
      if (passed != ws.chain.end())
      {
        if (ws.chain.end() - passed >= 3)
        {
          PolyFace closing = source;
          closing.vertexIndices.assign(passed, ws.chain.end());
          poly.faces.push_back(std::move(closing));
        }
        ws.chain.erase(passed, ws.chain.end());
        // back at the start: what is left of the open edges there starts a chain of its own
        if (ws.chain.empty()) break;
      }
      std::size_t next = ws.openEdges.size();
      for (std::size_t j = 0; j < ws.openEdges.size() && next == ws.openEdges.size(); ++j)
      {
        if (!ws.edgeUsed[j] && ws.openEdges[j].first == end) next = j;
      }
      // a chain that does not close: not the border of a closed surface, and no face
      if (next == ws.openEdges.size()) break;
      current = next;
    }
  }

  compactVertices(poly, ws);
  return true;
}

double maximumRadiusSquared(const Polyhedron &poly)
{
  double maximum = 0.0;
  for (const double3 &x : poly.vertices)
  {
    maximum = std::max(maximum, x.length_squared());
  }
  return maximum;
}

// The bin of a fractional coordinate of [0, 1) along an axis of 'extent' bins, on the grid whatever the rounding.
int binOf(double fraction, int extent)
{
  return std::clamp(static_cast<int>(fraction * static_cast<double>(extent)), 0, extent - 1);
}
}  // namespace

SKVoronoi::SKVoronoi(const double3x3 &unitCell, const std::vector<double3> &fractionalPositions,
                     const std::vector<double> &radii)
    : _unitCell(unitCell)
{
  // What is given is a set of numbers: the comparisons below are false of a NaN, which went through them all (an
  // infinite determinant as well), and the conversion of a NaN to the index of a bin is anything at all, a bin
  // outside the grid among them, while a shell search over bins of no width, or up to a search radius that is not
  // a number, does not end. They are read off their bits ('isFiniteValue'), a comparison with a NaN being whatever
  // the optimiser makes of it under -ffast-math.
  for (std::size_t column = 0; column < 3; ++column)
  {
    if (!isFiniteValue(unitCell[column].x) || !isFiniteValue(unitCell[column].y) ||
        !isFiniteValue(unitCell[column].z))
    {
      throw std::runtime_error("SKVoronoi: the unit cell is not finite");
    }
  }
  double determinant = unitCell.determinant();
  if (!isFiniteValue(determinant) || std::fabs(determinant) < 1.0e-12)
  {
    throw std::runtime_error("SKVoronoi: singular unit cell");
  }
  if (fractionalPositions.empty())
  {
    throw std::runtime_error("SKVoronoi: no positions given");
  }
  if (!radii.empty() && radii.size() != fractionalPositions.size())
  {
    throw std::runtime_error("SKVoronoi: radii size does not match positions size");
  }
  for (const double3 &position : fractionalPositions)
  {
    if (!isFiniteValue(position.x) || !isFiniteValue(position.y) || !isFiniteValue(position.z))
    {
      throw std::runtime_error("SKVoronoi: a position is not finite");
    }
  }
  for (const double radius : radii)
  {
    // (the square as well, which is what the planes are placed by: that of a finite radius can be infinite)
    if (!isFiniteValue(radius) || !isFiniteValue(radius * radius))
    {
      throw std::runtime_error("SKVoronoi: a radius is not finite");
    }
    // A sphere has no negative radius. Only the square is used here, so -r was taken for a sphere of radius r
    // without a word, where the caller that hands one on (a radius less something larger, say) means no sphere of
    // that size; and SKApolloniusDiagram, which seeds its search with this diagram, reads a radius signed. (No
    // caller passes one: the radii are those of atoms, with the radius of a probe added.)
    if (radius < 0.0)
    {
      throw std::runtime_error("SKVoronoi: a radius is negative");
    }
  }

  // Squared radii; the unweighted diagram is the special case of all radii zero.
  _radiiSquared.assign(fractionalPositions.size(), 0.0);
  if (!radii.empty())
  {
    for (std::size_t i = 0; i < radii.size(); ++i) _radiiSquared[i] = radii[i] * radii[i];
    _maximumRadiusSquared = *std::max_element(_radiiSquared.begin(), _radiiSquared.end());
  }

  _inverseUnitCell = unitCell.inverse();
  _metricTensor = unitCell.transpose() * unitCell;
  _cellVolume = std::fabs(determinant);

  double3 a = double3(unitCell[0].x, unitCell[0].y, unitCell[0].z);
  double3 b = double3(unitCell[1].x, unitCell[1].y, unitCell[1].z);
  double3 c = double3(unitCell[2].x, unitCell[2].y, unitCell[2].z);
  _perpendicularWidths = double3(_cellVolume / double3::cross(b, c).length(),
                                 _cellVolume / double3::cross(c, a).length(),
                                 _cellVolume / double3::cross(a, b).length());

  _positions.reserve(fractionalPositions.size());
  _cartesianPositions.reserve(fractionalPositions.size());
  for (const double3 &position : fractionalPositions)
  {
    _positions.push_back(double3::fract(position));
    _cartesianPositions.push_back(_unitCell * _positions.back());
  }

  // Size the cell-list grid to roughly four sites per bin, with bin counts proportional
  // to the perpendicular widths so that the bins are approximately metrically cubic.
  double targetBinSize = std::cbrt(_cellVolume / std::max(1.0, static_cast<double>(_positions.size()) / 4.0));
  // (no more bins along an axis than there are sites, which is as many as are of use: the number is converted
  // within the range of an int, which that of a needle of a cell with a few sites in it is not, and is one where
  // the width is not a number the bins can be counted by)
  const double mostBins = std::max(1.0, std::min(static_cast<double>(_positions.size()), 1048576.0));
  auto binsAlong = [&](double width)
  {
    const double bins = width / targetBinSize;
    return isFiniteValue(bins) ? static_cast<int>(std::clamp(bins, 1.0, mostBins)) : 1;
  };
  _gridSize = int3(binsAlong(_perpendicularWidths.x), binsAlong(_perpendicularWidths.y),
                   binsAlong(_perpendicularWidths.z));
  // (and no more bins in all than there are sites: a cell that is thin along one axis had as many along each of the
  // other two)
  while (static_cast<std::size_t>(_gridSize.x) * static_cast<std::size_t>(_gridSize.y) *
             static_cast<std::size_t>(_gridSize.z) >
         std::max(_positions.size(), 1uz))
  {
    std::int32_t &widest = _gridSize.x >= _gridSize.y && _gridSize.x >= _gridSize.z
                               ? _gridSize.x
                               : (_gridSize.y >= _gridSize.z ? _gridSize.y : _gridSize.z);
    if (widest <= 1) break;
    widest = (widest + 1) / 2;
  }
  _minimumBinWidth = std::min({_perpendicularWidths.x / static_cast<double>(_gridSize.x),
                               _perpendicularWidths.y / static_cast<double>(_gridSize.y),
                               _perpendicularWidths.z / static_cast<double>(_gridSize.z)});
  // (the shells of bins are walked until their distance, a number of bins times this width, is past the search
  // radius: a width that is zero or not a number, of a cell whose volume or faces are out of the range of a
  // double, is never past it)
  if (!isFiniteValue(_minimumBinWidth) || !(_minimumBinWidth > 0.0))
  {
    throw std::runtime_error("SKVoronoi: the unit cell is too flat or too large to bin");
  }
  // The cells of the sites together reach across the cell along its widest direction, so that one of them at least is
  // as wide as that over the number of sites, and its walk goes as far out. In a needle that is more shells than an
  // integer counts (a walk that does not end); it is refused from half of that on, as in SKApolloniusDiagram.
  const double widest = std::max({_perpendicularWidths.x, _perpendicularWidths.y, _perpendicularWidths.z});
  const double shells = widest / (static_cast<double>(_positions.size()) * _minimumBinWidth);
  if (!(shells < static_cast<double>(std::numeric_limits<std::int32_t>::max() / 2)))
  {
    throw std::runtime_error("SKVoronoi: the unit cell is too thin for its length to search for neighbors");
  }

  _bins.assign(static_cast<std::size_t>(_gridSize.x) * static_cast<std::size_t>(_gridSize.y) *
                   static_cast<std::size_t>(_gridSize.z),
               {});
  _layerOccupied[0].assign(static_cast<std::size_t>(_gridSize.x), 0);
  _layerOccupied[1].assign(static_cast<std::size_t>(_gridSize.y), 0);
  _layerOccupied[2].assign(static_cast<std::size_t>(_gridSize.z), 0);
  for (std::size_t i = 0; i < _positions.size(); ++i)
  {
    int bx = binOf(_positions[i].x, _gridSize.x);
    int by = binOf(_positions[i].y, _gridSize.y);
    int bz = binOf(_positions[i].z, _gridSize.z);
    _bins[binIndex(bx, by, bz)].push_back(i);
    _layerOccupied[0][static_cast<std::size_t>(bx)] = 1;
    _layerOccupied[1][static_cast<std::size_t>(by)] = 1;
    _layerOccupied[2][static_cast<std::size_t>(bz)] = 1;
  }

  // The Voronoi cell of any site is contained in the Voronoi cell of the lattice itself,
  // which lies within a ball of radius half the longest body diagonal (the covering
  // radius bound); use that as the half-width of the initial bounding cube.
  double maximumBodyDiagonal = 0.0;
  for (double sx : {-1.0, 1.0})
  {
    for (double sy : {-1.0, 1.0})
    {
      maximumBodyDiagonal = std::max(maximumBodyDiagonal, (_unitCell * double3(sx, sy, 1.0)).length());
    }
  }
  // A larger radius pushes this site's faces outward by up to ½(rᵢ²−rⱼ²)/|Δ|, so the power
  // cell of the biggest atom can extend beyond the geometric bound; add that margin.
  _initialHalfWidth = 0.5 * maximumBodyDiagonal + 1.0 + std::sqrt(_maximumRadiusSquared);
}

SKVoronoiCell SKVoronoi::computeCell(std::size_t siteIndex) const
{
  // (the index was not looked at: one past the sites read beyond the positions and the radii)
  if (siteIndex >= _positions.size())
  {
    throw std::runtime_error(
        std::format("SKVoronoi: the cell of site {} was asked of {} sites", siteIndex, _positions.size()));
  }

  const double3 site = _positions[siteIndex];
  const double3 siteCartesian = _cartesianPositions[siteIndex];

  const int3 siteBin(binOf(site.x, _gridSize.x), binOf(site.y, _gridSize.y), binOf(site.z, _gridSize.z));

  // Reused across calls (per thread) so that steady-state construction does not allocate.
  static thread_local Workspace ws;

  const double siteRadiusSquared = _radiiSquared[siteIndex];

  Polyhedron poly = makeInitialCube(_initialHalfWidth);
  double maxRadiusSquared = maximumRadiusSquared(poly);

  // Farthest a cutting site can be and still trim the current cell. For the unweighted
  // diagram a bisector at Cartesian distance D sits at D/2, so D must be below twice the
  // circumradius R. With radical planes the plane between this site and a neighbour of
  // radius rⱼ sits at ½(D + (rᵢ²−rⱼ²)/D); a heavier neighbour pulls it inward, so the
  // search must extend to the D where even the heaviest possible neighbour's plane just
  // reaches R: D = R + sqrt(R² + max(0, rmax² − rᵢ²)). This reduces to 2R when unweighted.
  auto searchRadiusSquaredOf = [&](double circumRadiusSquared)
  {
    double c = std::max(0.0, _maximumRadiusSquared - siteRadiusSquared);
    double s = std::sqrt(circumRadiusSquared) + std::sqrt(circumRadiusSquared + c);
    return s * s;
  };
  double searchRadiusSquared = searchRadiusSquaredOf(maxRadiusSquared);

  // Walk bin shells outward: shell k holds all bins with Chebyshev offset k from the
  // site's bin. Offsets beyond the grid size wrap around and carry a periodic image, so
  // arbitrary images are enumerated without a preset range. Every bin in shell k has all
  // of its sites at Cartesian distance at least (k-1)·(minimum bin width) from the site,
  // so the walk can stop once that bound exceeds the search radius above.
  auto binAndImage = [](int coordinate, int gridExtent) -> std::pair<int, int>
  {
    int image = (coordinate >= 0) ? coordinate / gridExtent : -((-coordinate + gridExtent - 1) / gridExtent);
    return {coordinate - image * gridExtent, image};
  };

  std::vector<Candidate> &shellCandidates = ws.shellCandidates;
  std::vector<std::pair<double, std::uint32_t>> &shellOrder = ws.shellOrder;
  for (int k = 0;; ++k)
  {
    double lowerBound = static_cast<double>(k - 1) * _minimumBinWidth;
    if (k > 0 && lowerBound * lowerBound > searchRadiusSquared) break;

    shellCandidates.clear();
    // The bins of the shell, in the order of their offsets (x, then y, then z): those on the surface of the
    // cube of half-width k, and of those the ones in a layer of bins that holds a site along every axis. Every
    // bin of the whole cube was gone through for each shell, the surface picked out of it by its offsets: k^3
    // bins a shell where k^2 are on it, and in a cell far longer than it is wide, a slab with a vacuum, where
    // the walk goes on for hundreds of shells of bins without a site, that took minutes for one cell.
    const std::array<int, 3> siteBins{siteBin.x, siteBin.y, siteBin.z};
    const std::array<int, 3> extents{_gridSize.x, _gridSize.y, _gridSize.z};
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
      ws.shellOffsets[axis].clear();
      for (int offset = -k; offset <= k; ++offset)
      {
        const int layer = binAndImage(siteBins[axis] + offset, extents[axis]).first;
        if (_layerOccupied[axis][static_cast<std::size_t>(layer)]) ws.shellOffsets[axis].push_back(offset);
      }
    }
    // the offsets at the two faces of the shell along an axis, which are all a bin off the other faces has
    const auto endsOf = [&](std::size_t axis)
    {
      const std::vector<int> &offsets = ws.shellOffsets[axis];
      std::span<const int> all(offsets);
      if (all.empty()) return std::pair{all, all};
      const std::size_t atLow = (all.front() == -k) ? 1uz : 0uz;
      const std::size_t atHigh = (k > 0 && all.back() == k) ? 1uz : 0uz;
      return std::pair{all.first(atLow), all.last(atHigh)};
    };
    const auto [lowY, highY] = endsOf(1);
    const auto [lowZ, highZ] = endsOf(2);
    const bool facesOfZ = !lowZ.empty() || !highZ.empty();
    const auto visitBin = [&](int ox, int oy, int oz)
    {
          auto [bx, lx] = binAndImage(siteBin.x + ox, _gridSize.x);
          auto [by, ly] = binAndImage(siteBin.y + oy, _gridSize.y);
          auto [bz, lz] = binAndImage(siteBin.z + oz, _gridSize.z);

          // One image-offset transform per bin; candidates then need plain dot products.
          double3 imageShift =
              _unitCell * double3(static_cast<double>(lx), static_cast<double>(ly), static_cast<double>(lz)) -
              siteCartesian;

          for (std::size_t j : _bins[binIndex(bx, by, bz)])
          {
            if (j == siteIndex && lx == 0 && ly == 0 && lz == 0) continue;
            double3 delta = _cartesianPositions[j] + imageShift;
            double rsq = delta.length_squared();
            if (rsq < 1.0e-16)
            {
              throw std::runtime_error("SKVoronoi: coinciding sites");
            }
            shellCandidates.push_back({rsq, delta, j, int3(lx, ly, lz)});
          }
    };
    const auto visitRow = [&](int ox, int oy, bool onShell)
    {
      if (onShell)
      {
        for (int oz : ws.shellOffsets[2]) visitBin(ox, oy, oz);
      }
      else
      {
        for (int oz : lowZ) visitBin(ox, oy, oz);
        for (int oz : highZ) visitBin(ox, oy, oz);
      }
    };
    for (int ox : ws.shellOffsets[0])
    {
      const bool onShellX = std::abs(ox) == k;
      if (onShellX || facesOfZ)
      {
        for (int oy : ws.shellOffsets[1]) visitRow(ox, oy, onShellX || std::abs(oy) == k);
      }
      else
      {
        for (int oy : lowY) visitRow(ox, oy, true);
        for (int oy : highY) visitRow(ox, oy, true);
      }
    }
    // Nearest first, both so that the loop below can stop at the first candidate out of range and so
    // that the cell shrinks as fast as it can, every cut narrowing the range left to search. What is
    // put in order is a distance and a position in the shell rather than the candidates themselves,
    // which are seven times the size and would be carried through every swap.
    shellOrder.resize(shellCandidates.size());
    for (std::size_t c = 0; c < shellCandidates.size(); ++c)
      shellOrder[c] = {shellCandidates[c].rsq, static_cast<std::uint32_t>(c)};
    std::sort(shellOrder.begin(), shellOrder.end(),
              [](const std::pair<double, std::uint32_t> &lhs, const std::pair<double, std::uint32_t> &rhs)
              { return lhs.first < rhs.first; });

    for (const auto &[candidateDistance, candidateIndex] : shellOrder)
    {
      const Candidate &candidate = shellCandidates[candidateIndex];
      // Candidates in this shell are sorted by distance; once one is beyond the search
      // radius so are the rest (the circumradius only shrinks as cuts proceed).
      if (candidate.rsq > searchRadiusSquared) break;

      PolyFace source;
      source.hasSource = true;
      source.neighborIndex = candidate.index;
      source.neighborImage = candidate.image;
      source.rsq = candidate.rsq;
      source.delta = candidate.delta;

      // Radical (power) plane offset; ½|Δ|² for the unweighted case (all radii zero).
      double offset = 0.5 * (candidate.rsq + siteRadiusSquared - _radiiSquared[candidate.index]);

      if (cutByPlane(poly, candidate.delta, offset, _initialHalfWidth, source, ws))
      {
        if (poly.faces.empty()) break;  // hidden site: radical cell is empty
        maxRadiusSquared = maximumRadiusSquared(poly);
        searchRadiusSquared = searchRadiusSquaredOf(maxRadiusSquared);
      }
    }
    if (poly.faces.empty()) break;
  }

  // A hidden site (engulfed by a heavier neighbour in the power metric) has an empty cell,
  // exactly as voro++ reports; return a degenerate zero-volume cell for it.
  if (poly.vertices.empty())
  {
    SKVoronoiCell cell;
    cell.siteIndex = siteIndex;
    cell.sitePositionFractional = site;
    cell.volume = 0.0;
    cell.centroidCartesian = double3(0.0, 0.0, 0.0);
    return cell;
  }

  // The initial cube provably contains the cell, so all of its faces must have been cut.
  if (std::any_of(poly.faces.begin(), poly.faces.end(), [](const PolyFace &face) { return !face.hasSource; }))
  {
    throw std::runtime_error("SKVoronoi: cell construction failed (initial bounding cube face survived)");
  }

  // Assemble the result; fractional vertices are recovered through the inverse cell matrix.
  SKVoronoiCell cell;
  cell.siteIndex = siteIndex;
  cell.sitePositionFractional = site;
  cell.verticesCartesian = std::move(poly.vertices);
  cell.verticesFractional.reserve(cell.verticesCartesian.size());
  for (const double3 &x : cell.verticesCartesian)
  {
    cell.verticesFractional.push_back(_inverseUnitCell * x);
  }

  cell.faces.reserve(poly.faces.size());
  for (PolyFace &face : poly.faces)
  {
    SKVoronoiFace outputFace;
    outputFace.neighborIndex = face.neighborIndex;
    outputFace.neighborImage = face.neighborImage;
    outputFace.neighborDistance = std::sqrt(face.rsq);
    outputFace.vertexIndices = std::move(face.vertexIndices);
    outputFace.normalCartesian = double3::normalize(face.delta);

    double3 areaVector(0.0, 0.0, 0.0);
    const double3 &p0 = cell.verticesCartesian[outputFace.vertexIndices[0]];
    for (std::size_t k = 1; k + 1 < outputFace.vertexIndices.size(); ++k)
    {
      const double3 &p1 = cell.verticesCartesian[outputFace.vertexIndices[k]];
      const double3 &p2 = cell.verticesCartesian[outputFace.vertexIndices[k + 1]];
      areaVector += double3::cross(p1 - p0, p2 - p0);
    }
    outputFace.area = 0.5 * areaVector.length();

    cell.faces.push_back(std::move(outputFace));
  }

  // Volume and centroid from the fan of tetrahedra spanned by the site and the triangulated
  // faces. Every face is ordered right-handed around its outward normal, so the signed
  // contributions must be summed as they are: in a radical diagram the site need not lie
  // inside its own cell (the plane towards a much larger neighbour can be pushed past the
  // site's centre), and the faces facing away from the cell then contribute negatively.
  // Taking the magnitude per face would add those regions instead of subtracting them.
  double volume = 0.0;
  double3 centroid(0.0, 0.0, 0.0);
  for (const SKVoronoiFace &face : cell.faces)
  {
    const double3 &p0 = cell.verticesCartesian[face.vertexIndices[0]];
    for (std::size_t k = 1; k + 1 < face.vertexIndices.size(); ++k)
    {
      const double3 &p1 = cell.verticesCartesian[face.vertexIndices[k]];
      const double3 &p2 = cell.verticesCartesian[face.vertexIndices[k + 1]];
      double tetrahedronVolume = double3::dot(p0, double3::cross(p1, p2)) / 6.0;
      volume += tetrahedronVolume;
      centroid += tetrahedronVolume * 0.25 * (p0 + p1 + p2);
    }
  }
  cell.volume = volume;
  // A cut that leaves every vertex on or beyond its plane clears the cell, so a cell with vertices has
  // thickness and a volume to divide by; the guard is for a flat cell nothing above produces, so that if
  // one ever arrives its centroid is a point and not a NaN.
  cell.centroidCartesian = (volume != 0.0) ? centroid / volume : double3(0.0, 0.0, 0.0);

  return cell;
}

std::vector<SKVoronoiCell> SKVoronoi::computeAllCells() const
{
  std::vector<SKVoronoiCell> cells;
  cells.reserve(_positions.size());
  for (std::size_t i = 0; i < _positions.size(); ++i)
  {
    cells.push_back(computeCell(i));
  }
  return cells;
}
