#include <gtest/gtest.h>

import std;

import int3;
import double3;
import double3x3;
import skvoronoi;

// A single site in a cubic cell: the Voronoi cell is the cube itself.
TEST(voronoi, single_site_cubic_cell)
{
  double3x3 unitCell(double3(10.0, 0.0, 0.0), double3(0.0, 10.0, 0.0), double3(0.0, 0.0, 10.0));
  SKVoronoi voronoi(unitCell, {double3(0.25, 0.5, 0.75)});

  SKVoronoiCell cell = voronoi.computeCell(0);

  EXPECT_NEAR(cell.volume, 1000.0, 1.0e-8);
  EXPECT_EQ(cell.faces.size(), 6);
  EXPECT_EQ(cell.verticesFractional.size(), 8);
  for (const SKVoronoiFace &face : cell.faces)
  {
    EXPECT_EQ(face.neighborIndex, 0);          // all faces come from periodic self-images
    EXPECT_NEAR(face.area, 100.0, 1.0e-8);
    EXPECT_NEAR(face.neighborDistance, 10.0, 1.0e-8);
  }
}

// A single site in an orthorhombic cell: the Voronoi cell is the full (non-cubic) box.
// A construction that ignored the metric would return a cell with equal face areas.
TEST(voronoi, single_site_orthorhombic_cell)
{
  double3x3 unitCell(double3(10.0, 0.0, 0.0), double3(0.0, 20.0, 0.0), double3(0.0, 0.0, 30.0));
  SKVoronoi voronoi(unitCell, {double3(0.1, 0.2, 0.3)});

  SKVoronoiCell cell = voronoi.computeCell(0);

  EXPECT_NEAR(cell.volume, 6000.0, 1.0e-8);
  EXPECT_EQ(cell.faces.size(), 6);

  std::multiset<int> distances;
  for (const SKVoronoiFace &face : cell.faces)
  {
    distances.insert(static_cast<int>(std::round(face.neighborDistance)));
  }
  EXPECT_EQ(distances, (std::multiset<int>{10, 10, 20, 20, 30, 30}));
}

// Two sites forming a bcc lattice: each Voronoi cell is the truncated octahedron with
// 8 hexagonal and 6 square faces and half the cell volume.
TEST(voronoi, bcc_truncated_octahedron)
{
  double a = 8.0;
  double3x3 unitCell(double3(a, 0.0, 0.0), double3(0.0, a, 0.0), double3(0.0, 0.0, a));
  SKVoronoi voronoi(unitCell, {double3(0.0, 0.0, 0.0), double3(0.5, 0.5, 0.5)});

  SKVoronoiCell cell = voronoi.computeCell(0);

  EXPECT_NEAR(cell.volume, 0.5 * a * a * a, 1.0e-8);
  EXPECT_EQ(cell.faces.size(), 14);

  std::size_t hexagons = 0;
  std::size_t squares = 0;
  for (const SKVoronoiFace &face : cell.faces)
  {
    if (face.vertexIndices.size() == 6) ++hexagons;
    if (face.vertexIndices.size() == 4) ++squares;
  }
  EXPECT_EQ(hexagons, 8);  // bisectors towards the 8 body-diagonal neighbors
  EXPECT_EQ(squares, 6);   // bisectors towards the 6 axial self-images
}

// The metric matters: in fractional coordinates the two sites are separated along x by 0.5,
// and the dividing face must lie at fractional x = 0.25 with area b*c.
TEST(voronoi, metric_aware_bisector_plane)
{
  double3x3 unitCell(double3(10.0, 0.0, 0.0), double3(0.0, 20.0, 0.0), double3(0.0, 0.0, 30.0));
  SKVoronoi voronoi(unitCell, {double3(0.0, 0.0, 0.0), double3(0.5, 0.0, 0.0)});

  SKVoronoiCell cell = voronoi.computeCell(0);
  EXPECT_NEAR(cell.volume, 0.5 * 6000.0, 1.0e-8);

  bool found = false;
  for (const SKVoronoiFace &face : cell.faces)
  {
    if (face.neighborIndex == 1 && face.neighborImage == int3(0, 0, 0))
    {
      found = true;
      EXPECT_NEAR(face.neighborDistance, 5.0, 1.0e-8);
      EXPECT_NEAR(face.area, 20.0 * 30.0, 1.0e-8);
      for (std::size_t index : face.vertexIndices)
      {
        EXPECT_NEAR(cell.verticesFractional[index].x, 0.25, 1.0e-8);
      }
    }
  }
  EXPECT_TRUE(found);
}

// The Voronoi cells of an arbitrary configuration tile the periodic cell: the volumes must
// sum to the cell volume. Uses a triclinic cell to exercise the full metric tensor.
TEST(voronoi, volumes_tile_triclinic_cell)
{
  double3x3 unitCell(double3(12.0, 0.0, 0.0), double3(3.0, 11.0, 0.0), double3(2.0, 1.5, 9.0));
  std::mt19937 generator(12345);
  std::uniform_real_distribution<double> uniform(0.0, 1.0);

  std::vector<double3> positions;
  for (std::size_t i = 0; i < 24; ++i)
  {
    positions.push_back(double3(uniform(generator), uniform(generator), uniform(generator)));
  }

  SKVoronoi voronoi(unitCell, positions);
  std::vector<SKVoronoiCell> cells = voronoi.computeAllCells();

  double totalVolume = 0.0;
  for (const SKVoronoiCell &cell : cells)
  {
    EXPECT_GT(cell.volume, 0.0);
    totalVolume += cell.volume;
  }
  EXPECT_NEAR(totalVolume, voronoi.cellVolume(), 1.0e-6);
}

// The radical (power) cells also tile the periodic cell, so their volumes must sum to the
// cell volume just as in the unweighted case.
TEST(voronoi, radical_volumes_tile_cell)
{
  double3x3 unitCell(double3(12.0, 0.0, 0.0), double3(3.0, 11.0, 0.0), double3(2.0, 1.5, 9.0));
  std::mt19937 generator(2024);
  std::uniform_real_distribution<double> uniform(0.0, 1.0);
  std::uniform_real_distribution<double> radius(0.5, 2.5);

  std::vector<double3> positions;
  std::vector<double> radii;
  for (std::size_t i = 0; i < 24; ++i)
  {
    positions.push_back(double3(uniform(generator), uniform(generator), uniform(generator)));
    radii.push_back(radius(generator));
  }

  SKVoronoi voronoi(unitCell, positions, radii);
  std::vector<SKVoronoiCell> cells = voronoi.computeAllCells();

  double totalVolume = 0.0;
  for (const SKVoronoiCell &cell : cells) totalVolume += cell.volume;
  EXPECT_NEAR(totalVolume, voronoi.cellVolume(), 1.0e-6);
}

// In a radical diagram a site can lie outside its own cell: the plane between a small and a
// much larger neighbour is pushed past the small site's centre. Here the plane towards site 0
// sits 0.45 A behind site 1, so site 1 is outside its own power cell. The two cells still
// tile the box.
TEST(voronoi, radical_site_outside_own_cell)
{
  double a = 10.0;
  double3x3 unitCell(double3(a, 0.0, 0.0), double3(0.0, a, 0.0), double3(0.0, 0.0, a));
  double separation = 1.6;
  std::vector<double3> positions{double3(0.5, 0.5, 0.5), double3(0.5 + separation / a, 0.5, 0.5)};
  std::vector<double> radii{2.5, 1.5};

  SKVoronoi voronoi(unitCell, positions, radii);
  std::vector<SKVoronoiCell> cells = voronoi.computeAllCells();

  // Signed distance from site 1 to the radical plane towards site 0; negative means the
  // site lies outside its own cell.
  double offset = (separation * separation + radii[1] * radii[1] - radii[0] * radii[0]) / (2.0 * separation);
  EXPECT_LT(offset, 0.0);

  EXPECT_NEAR(cells[0].volume + cells[1].volume, a * a * a, 1.0e-6);
}

// Voronoi neighbor relations are symmetric: if j is a neighbor of i through image L, then
// i must be a neighbor of j through image -L, and the shared faces have equal area.
TEST(voronoi, faces_are_symmetric)
{
  double3x3 unitCell(double3(9.0, 0.0, 0.0), double3(0.0, 13.0, 0.0), double3(1.0, 2.0, 11.0));
  std::mt19937 generator(6789);
  std::uniform_real_distribution<double> uniform(0.0, 1.0);

  std::vector<double3> positions;
  for (std::size_t i = 0; i < 12; ++i)
  {
    positions.push_back(double3(uniform(generator), uniform(generator), uniform(generator)));
  }

  SKVoronoi voronoi(unitCell, positions);
  std::vector<SKVoronoiCell> cells = voronoi.computeAllCells();

  for (std::size_t i = 0; i < cells.size(); ++i)
  {
    for (const SKVoronoiFace &face : cells[i].faces)
    {
      bool found = false;
      for (const SKVoronoiFace &other : cells[face.neighborIndex].faces)
      {
        if (other.neighborIndex == i && other.neighborImage == -face.neighborImage)
        {
          EXPECT_NEAR(other.area, face.area, 1.0e-8);
          found = true;
        }
      }
      EXPECT_TRUE(found);
    }
  }
}

namespace
{

// A cell is a closed surface: every edge of a face is an edge of one other face in the opposite direction, and
// vertices - edges + faces is two. Returns what is wrong with it, or nothing.
std::string surfaceFault(const SKVoronoiCell &cell)
{
  std::map<std::pair<std::size_t, std::size_t>, std::size_t> directed;
  std::set<std::size_t> vertices;
  for (const SKVoronoiFace &face : cell.faces)
  {
    if (face.vertexIndices.size() < 3) return "a face with fewer than three vertices";
    if (std::set<std::size_t>(face.vertexIndices.begin(), face.vertexIndices.end()).size() != face.vertexIndices.size())
      return "a face that passes a vertex twice";
    for (std::size_t i = 0; i < face.vertexIndices.size(); ++i)
    {
      const std::size_t from = face.vertexIndices[i];
      const std::size_t to = face.vertexIndices[(i + 1) % face.vertexIndices.size()];
      if (from >= cell.verticesCartesian.size() || to >= cell.verticesCartesian.size()) return "a vertex out of range";
      if (from == to) return "an edge from a vertex to itself";
      ++directed[{from, to}];
      vertices.insert(from);
    }
  }
  for (const auto &[edge, count] : directed)
  {
    if (count != 1) return "an edge that two faces run along in the same direction";
    if (!directed.contains({edge.second, edge.first})) return "an edge without a face on its other side";
  }
  const std::ptrdiff_t characteristic = static_cast<std::ptrdiff_t>(vertices.size()) -
                                        static_cast<std::ptrdiff_t>(directed.size() / 2) +
                                        static_cast<std::ptrdiff_t>(cell.faces.size());
  if (characteristic != 2) return std::format("an Euler characteristic of {}", characteristic);
  return {};
}

}  // namespace

// Sites a rounding error away from a lattice: the planes of the second neighbours pass through the edges and the
// corners of the cell within the tolerance, cutting nothing or a sliver. The face that closes a cut was made of
// the vertices on the plane sorted by angle, which for vertices within the tolerance of each other is no order:
// faces crossed themselves or left the surface open, and the volumes no longer added up to the cell.
TEST(voronoi, cells_of_sites_next_to_a_lattice_are_closed_and_fill_the_cell)
{
  double3x3 unitCell(double3(10.0, 0.0, 0.0), double3(0.0, 10.0, 0.0), double3(0.0, 0.0, 10.0));
  for (const double noise : {0.0, 1.0e-13, 1.0e-12, 1.0e-11, 1.0e-10, 1.0e-9, 1.0e-8, 1.0e-6})
  {
    // (two or three sites along an axis, with several sets of displacements for each)
    for (const std::size_t set : {2uz, 3uz, 12uz, 13uz, 22uz, 23uz, 32uz, 33uz})
    {
      const std::size_t count = set % 10;
      std::uint64_t state = 0x9e3779b97f4a7c15ull + set;
      const auto uniform = [&state]
      {
        state = state * 6364136223846793005ull + 1442695040888963407ull;
        return static_cast<double>(state >> 11) / 9007199254740992.0 - 0.5;
      };
      std::vector<double3> positions;
      for (std::size_t i = 0; i < count; ++i)
        for (std::size_t j = 0; j < count; ++j)
          for (std::size_t k = 0; k < count; ++k)
            positions.push_back(double3((static_cast<double>(i) + 0.5) / static_cast<double>(count) + noise * uniform(),
                                        (static_cast<double>(j) + 0.5) / static_cast<double>(count) + noise * uniform(),
                                        (static_cast<double>(k) + 0.5) / static_cast<double>(count) + noise * uniform()));
      SKVoronoi voronoi(unitCell, positions);
      double total = 0.0;
      for (const SKVoronoiCell &cell : voronoi.computeAllCells())
      {
        EXPECT_EQ(surfaceFault(cell), "") << "noise " << noise << ", " << count << " sites along an axis";
        // (a site moved by d changes its cell by the area of a face times d)
        EXPECT_NEAR(cell.volume, 1000.0 / static_cast<double>(count * count * count), 1.0e-9 + 2.0e3 * noise)
            << "noise " << noise << ", " << count << " sites along an axis";
        total += cell.volume;
      }
      EXPECT_NEAR(total, 1000.0, 1.0e-7) << "noise " << noise << ", " << count << " sites along an axis";
    }
  }
}

// The same for the lattices with cells that have vertices where more than three planes meet (body-centred and
// face-centred cubic, with their sites moved by a rounding error) and for a radical diagram of sites of
// different radii.
TEST(voronoi, cells_with_vertices_of_many_planes_and_radical_cells_are_closed)
{
  double3x3 unitCell(double3(10.0, 0.0, 0.0), double3(0.0, 10.0, 0.0), double3(0.0, 0.0, 10.0));
  const std::vector<double3> bodyCentred{double3(0.0, 0.0, 0.0), double3(0.5, 0.5, 0.5)};
  const std::vector<double3> faceCentred{double3(0.0, 0.0, 0.0), double3(0.5, 0.5, 0.0), double3(0.5, 0.0, 0.5),
                                         double3(0.0, 0.5, 0.5)};
  for (const std::vector<double3> &lattice : {bodyCentred, faceCentred})
  {
    for (const double noise : {0.0, 1.0e-12, 1.0e-10, 1.0e-8})
    {
      std::vector<double3> positions = lattice;
      for (std::size_t i = 0; i < positions.size(); ++i)
        positions[i] = positions[i] + noise * double3(0.3 * static_cast<double>(i + 1), -0.7, 0.45);
      SKVoronoi voronoi(unitCell, positions);
      double total = 0.0;
      for (const SKVoronoiCell &cell : voronoi.computeAllCells())
      {
        EXPECT_EQ(surfaceFault(cell), "") << "noise " << noise << ", " << lattice.size() << " sites";
        total += cell.volume;
      }
      EXPECT_NEAR(total, 1000.0, 1.0e-7) << "noise " << noise << ", " << lattice.size() << " sites";
    }
  }

  SKVoronoi radical(unitCell, {double3(0.1, 0.1, 0.1), double3(0.5, 0.5, 0.5), double3(0.9, 0.5, 0.2)},
                    {1.0, 2.5, 1.7});
  double total = 0.0;
  for (const SKVoronoiCell &cell : radical.computeAllCells())
  {
    EXPECT_EQ(surfaceFault(cell), "");
    total += cell.volume;
  }
  EXPECT_NEAR(total, 1000.0, 1.0e-7);
}

// A cell, a position or a radius that is not a finite number is refused. The checks were comparisons, which are
// false of a NaN: it went through them, and its conversion to the index of a bin is anything at all (a bin outside
// the grid among them), while the shells of bins of a cell without a width are walked without end. (The values are
// made from their bits: the tests are compiled with -ffast-math as the kits are.)
TEST(voronoi, inputs_that_are_not_finite_are_refused)
{
  const double notANumber = std::bit_cast<double>(std::uint64_t{0x7FF8000000000000ull});
  const double infinite = std::bit_cast<double>(std::uint64_t{0x7FF0000000000000ull});
  const double3x3 cubic(double3(4.0, 0.0, 0.0), double3(0.0, 4.0, 0.0), double3(0.0, 0.0, 4.0));
  const std::vector<double3> sites{double3(0.1, 0.2, 0.3), double3(0.6, 0.7, 0.8)};

  for (const double value : {notANumber, infinite, -infinite})
  {
    double3x3 cell = cubic;
    cell.by = value;
    EXPECT_THROW(SKVoronoi(cell, sites, {}), std::runtime_error);

    std::vector<double3> moved = sites;
    moved[1].z = value;
    EXPECT_THROW(SKVoronoi(cubic, moved, {}), std::runtime_error);

    EXPECT_THROW(SKVoronoi(cubic, sites, {1.0, value}), std::runtime_error);
  }
  // a radius whose square is out of the range of a double
  EXPECT_THROW(SKVoronoi(cubic, sites, {1.0, 1.0e200}), std::runtime_error);

  // and what is finite is taken as before: the two cells fill the cell
  SKVoronoi voronoi(cubic, sites, {});
  EXPECT_NEAR(voronoi.computeCell(0).volume + voronoi.computeCell(1).volume, 64.0, 1.0e-9);
}
