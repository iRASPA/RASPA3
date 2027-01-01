#include <gtest/gtest.h>

import std;

import finite_value;
import marching_cubes;
import int3;

TEST(marchingcubes, opposite_caps_stay_disconnected_for_both_polarities)
{
  constexpr std::array<double, 8> values{10, 1, 1, -1, 1, -0.5, 1, 2};
  MarchingCubes cubes(2, 2, 2);
  cubes.init_all();
  for (double sign : {1.0, -1.0})
  {
    for (int p = 0; p < 8; ++p)
      cubes.set_data(sign * values[p], (p ^ (p >> 1)) & 1, (p >> 1) & 1, p >> 2);
    cubes.run(0.0);
    EXPECT_EQ(cubes.ntrigs(), 2uz);
  }
}

// The surface of a field does not depend on the size of its numbers. The face test took a difference of products
// below epsilon as a tie, which for values below 1.5e-8 is every face, and values within epsilon of the level were
// made positive, the negative ones among them.
TEST(marchingcubes, a_field_of_small_numbers_has_the_surface_of_the_field_scaled_to_one)
{
  constexpr std::array<double, 8> values{10, 1, 1, -1, 1, -0.5, 1, 2};
  MarchingCubes cubes(2, 2, 2);
  cubes.init_all();
  for (double scale : {1.0, 1.0e-9, 1.0e-17, 1.0e-30})
  {
    for (double sign : {1.0, -1.0})
    {
      for (int p = 0; p < 8; ++p)
        cubes.set_data(scale * sign * values[p], (p ^ (p >> 1)) & 1, (p >> 1) & 1, p >> 2);
      cubes.run(0.0);
      EXPECT_EQ(cubes.ntrigs(), 2uz) << scale << " " << sign;
    }
  }
}

TEST(marchingcubes, Test_a_second_run_does_not_append_to_the_first)
{
  // the distance from the centre of a 12^3 grid, so isosurfaces are spheres
  constexpr std::size_t n = 12;
  MarchingCubes cubes(static_cast<int>(n), static_cast<int>(n), static_cast<int>(n));
  cubes.init_all();
  for (std::size_t k = 0; k < n; ++k)
    for (std::size_t j = 0; j < n; ++j)
      for (std::size_t i = 0; i < n; ++i)
      {
        double x = static_cast<double>(i) - 5.5;
        double y = static_cast<double>(j) - 5.5;
        double z = static_cast<double>(k) - 5.5;
        cubes.set_data(std::sqrt(x * x + y * y + z * z), i, j, k);
      }

  cubes.run(3.0);
  std::size_t vertices = cubes.nverts();
  std::size_t triangles = cubes.ntrigs();
  ASSERT_GT(triangles, 0uz);

  cubes.run(3.0);
  EXPECT_EQ(cubes.nverts(), vertices);
  EXPECT_EQ(cubes.ntrigs(), triangles);

  // a smaller sphere on the same instance has fewer triangles, and every triangle refers to a current vertex
  cubes.run(2.0);
  EXPECT_LT(cubes.ntrigs(), triangles);
  for (std::size_t t = 0; t < cubes.ntrigs(); ++t)
  {
    EXPECT_LT(static_cast<std::size_t>(cubes.triangles()[t].v1), cubes.nverts());
    EXPECT_LT(static_cast<std::size_t>(cubes.triangles()[t].v2), cubes.nverts());
    EXPECT_LT(static_cast<std::size_t>(cubes.triangles()[t].v3), cubes.nverts());
  }
}

namespace
{
// the trilinear interpolation of the values on the eight corners of a cube
struct TrilinearCube
{
  std::array<double, 8> corners;  // x + 2 y + 4 z

  double operator()(double x, double y, double z) const
  {
    double value = 0.0;
    for (std::size_t p = 0; p < 8; ++p)
      value += corners[p] * ((p & 1) ? x : 1.0 - x) * ((p & 2) ? y : 1.0 - y) * ((p & 4) ? z : 1.0 - z);
    return value;
  }

  // Whether a face is about to change the corners that it joins: its saddle point is then too close to zero for any
  // lattice to tell on which side it is.
  bool undecidedFace() const
  {
    constexpr std::array<std::array<std::size_t, 4>, 6> faces{
        {{0, 1, 3, 2}, {4, 5, 7, 6}, {0, 1, 5, 4}, {2, 3, 7, 6}, {0, 2, 6, 4}, {1, 3, 7, 5}}};
    return std::ranges::any_of(faces,
                               [&](const std::array<std::size_t, 4> &face)
                               {
                                 const double a = corners[face[0]], b = corners[face[1]];
                                 const double c = corners[face[2]], d = corners[face[3]];
                                 return std::abs(a * c - b * d) < 1.0e-3 * std::abs(a + c - b - d);
                               });
  }

  // the number of connected regions of either sign on a lattice of n^3 points
  std::pair<int, int> regions(std::size_t n) const
  {
    std::vector<bool> positive(n * n * n), seen(n * n * n);
    const auto index = [n](std::size_t i, std::size_t j, std::size_t k) { return i + n * (j + n * k); };
    const double h = 1.0 / static_cast<double>(n - 1);
    for (std::size_t k = 0; k < n; ++k)
      for (std::size_t j = 0; j < n; ++j)
        for (std::size_t i = 0; i < n; ++i)
          positive[index(i, j, k)] =
              (*this)(static_cast<double>(i) * h, static_cast<double>(j) * h, static_cast<double>(k) * h) > 0.0;
    std::pair<int, int> count{0, 0};
    std::vector<std::array<std::size_t, 3>> stack;
    for (std::size_t start = 0; start < n * n * n; ++start)
    {
      if (seen[start]) continue;
      (positive[start] ? count.first : count.second)++;
      seen[start] = true;
      stack.push_back({start % n, start / n % n, start / (n * n)});
      while (!stack.empty())
      {
        const auto point = stack.back();
        stack.pop_back();
        for (std::size_t axis = 0; axis < 3; ++axis)
          for (const bool up : {false, true})
          {
            if (up ? point[axis] + 1 == n : point[axis] == 0) continue;
            auto next = point;
            next[axis] = up ? next[axis] + 1 : next[axis] - 1;
            const std::size_t to = index(next[0], next[1], next[2]);
            if (seen[to] || positive[to] != positive[start]) continue;
            seen[to] = true;
            stack.push_back(next);
          }
      }
    }
    return count;
  }
};

struct MeshTopology
{
  int pieces;   // the connected pieces of the mesh
  int borders;  // the closed curves in which it meets the faces of the cube: more than the pieces with a tunnel
};

// The topology of the mesh of one cube, or a description of what is wrong with the mesh: an edge inside the cube has a
// triangle on either side, that pass it in opposite directions, and no piece has a handle.
std::expected<MeshTopology, std::string> meshTopology(MarchingCubes &cubes)
{
  std::vector<int> parent(cubes.nverts()), border(cubes.nverts());
  std::iota(parent.begin(), parent.end(), 0);
  std::iota(border.begin(), border.end(), 0);
  const auto root = [](const std::vector<int> &group, int v)
  {
    while (group[static_cast<std::size_t>(v)] != v) v = group[static_cast<std::size_t>(v)];
    return v;
  };
  std::map<std::pair<int, int>, int> directed;
  std::set<int> used;
  for (std::size_t t = 0; t < cubes.ntrigs(); ++t)
  {
    const Triangle &triangle = cubes.triangles()[t];
    const std::array v{triangle.v1, triangle.v2, triangle.v3};
    for (std::size_t e = 0; e < 3; ++e)
    {
      used.insert(v[e]);
      parent[static_cast<std::size_t>(root(parent, v[e]))] = root(parent, v[(e + 1) % 3]);
      if (++directed[{v[e], v[(e + 1) % 3]}] > 1) return std::unexpected("an edge is passed twice in one direction");
    }
  }
  const auto onOneFace = [&](int a, int b)
  {
    const Vertex &p = *cubes.vert(a), &q = *cubes.vert(b);
    for (const auto &[u, w] : {std::pair{p.x, q.x}, std::pair{p.y, q.y}, std::pair{p.z, q.z}})
      if (u == w && (u == 0.0 || u == 1.0)) return true;
    return false;
  };
  std::set<int> onBorder;
  for (const auto &[edge, count] : directed)
  {
    if (directed.contains({edge.second, edge.first})) continue;
    if (!onOneFace(edge.first, edge.second)) return std::unexpected("the mesh has a border inside the cube");
    border[static_cast<std::size_t>(root(border, edge.first))] = root(border, edge.second);
    onBorder.insert({edge.first, edge.second});
  }
  const MeshTopology topology{
      static_cast<int>(std::ranges::count_if(used, [&](int v) { return root(parent, v) == v; })),
      static_cast<int>(std::ranges::count_if(onBorder, [&](int v) { return root(border, v) == v; }))};
  // Euler: an edge inside the cube has two triangles, one on the border has one
  const int halfEdges = static_cast<int>(directed.size());
  const int borderEdges = static_cast<int>(onBorder.size());
  const int characteristic =
      static_cast<int>(used.size()) - (halfEdges + borderEdges) / 2 + static_cast<int>(cubes.ntrigs());
  if (characteristic != 2 * topology.pieces - topology.borders)
    return std::unexpected("a piece of the mesh has a handle");
  return topology;
}
}  // namespace

// The mesh of a cube separates the regions of the trilinear field: k surfaces leave k + 1 regions. The regions are
// counted here from the field itself. The test of the interior of the cube read one slice where a tunnel can not be
// seen, for the cases 6, 7, 12 and 13, and case 13.5 had the tunnel of one of its two isolated corners only.
TEST(marchingcubes, the_mesh_of_a_cube_has_the_topology_of_the_trilinear_field)
{
  std::mt19937_64 generator(20261226);
  std::uniform_real_distribution<double> magnitude(0.1, 1.0);
  std::map<int, int> tested;  // by the number of positive corners; 100 is the checkerboard of case 13
  std::map<std::string, int> failures;
  std::array<int, 2> tunnels{};  // with the signs of case 13, and with any other signs
  MarchingCubes cubes(2, 2, 2);
  cubes.init_all();
  const auto mesh = [&](const TrilinearCube &field, double sign)
  {
    for (std::size_t p = 0; p < 8; ++p)
      cubes.set_data(sign * field.corners[p], p & 1, (p >> 1) & 1, p >> 2);
    cubes.run(0.0);
    return meshTopology(cubes);
  };
  for (int sample = 0; sample < 12000; ++sample)
  {
    // every second cube has the alternating signs of case 13, the one with the most ways to connect
    const bool checkerboard = sample % 2 == 0;
    const std::uint64_t bits = generator();
    TrilinearCube field;
    for (std::size_t p = 0; p < 8; ++p)
    {
      const bool positive = checkerboard ? std::popcount(p) % 2 == (sample / 2) % 2 : ((bits >> p) & 1) != 0;
      // (a wide range of magnitudes: the tunnels need corners of a different weight)
      const double u = magnitude(generator);
      field.corners[p] = (positive ? 1.0 : -1.0) * u * u;
    }
    if (field.undecidedFace()) continue;
    const auto count = field.regions(17);
    if (count.first == 0 || count.second == 0) continue;
    // A region that the coarse lattice cuts or joins differently is too thin to be counted.
    if (field.regions(24) != count) continue;
    int expected = count.first + count.second - 1;
    ++tested[checkerboard ? 100 : static_cast<int>(std::popcount(bits & 255))];
    for (const double sign : {1.0, -1.0})
    {
      const auto topology = mesh(field, sign);
      // (a tunnel thinner than the spacing of both lattices is seen by a finer one)
      for (std::size_t n = 48; n <= 192 && topology && topology->pieces != expected; n *= 2)
      {
        const auto finer = field.regions(n);
        expected = finer.first + finer.second - 1;
      }
      if (!topology)
        ++failures[topology.error()];
      else if (topology->pieces != expected)
        ++failures[std::format("{} pieces instead of {}", topology->pieces, expected)];
      else if (topology->borders > topology->pieces)
        ++tunnels[checkerboard ? 0 : 1];
    }
  }
  for (const auto &[what, count] : failures) ADD_FAILURE() << what << ": " << count << " meshes";
  EXPECT_GT(tested[100], 2000);
  EXPECT_GT(tested[4], 500);
  EXPECT_GT(tunnels[0], 20);
  EXPECT_GT(tunnels[1], 5);
}

// Case 13.5 with the tunnel of its negative corner is drawn from the table of the complementary field, by the faces
// of that field. A face whose saddle lies on the level joins its positive corners, in the field and in its complement
// alike, so the faces of the complement tested anew were not the inverse of those of the field, and what they gave was
// no subconfiguration of 13.5: here the sixth of its four, read past the end of the table.
TEST(marchingcubes, case_13_5_with_the_saddle_of_a_face_on_the_level_is_drawn_from_its_table)
{
  // the face 0 4 5 1 has 1 * 1 = (-1) * (-1); the interior joins the negative corner 3 to the other three
  constexpr std::array<double, 8> values{1, -1, 3, -2, -1, 1, -2, 0.1};
  MarchingCubes cubes(2, 2, 2);
  cubes.init_all();
  for (double sign : {1.0, -1.0})
  {
    for (int p = 0; p < 8; ++p) cubes.set_data(sign * values[p], (p ^ (p >> 1)) & 1, (p >> 1) & 1, p >> 2);
    cubes.run(0.0);
    const auto topology = meshTopology(cubes);
    ASSERT_TRUE(topology.has_value()) << topology.error() << " (sign " << sign << ")";
    for (std::size_t t = 0; t < cubes.ntrigs(); ++t)
    {
      EXPECT_LT(static_cast<std::size_t>(cubes.triangles()[t].v1), cubes.nverts());
      EXPECT_LT(static_cast<std::size_t>(cubes.triangles()[t].v2), cubes.nverts());
      EXPECT_LT(static_cast<std::size_t>(cubes.triangles()[t].v3), cubes.nverts());
    }
    // the tunnel of 13.5.2 for the field; its complement has one face more that joins the positive corners (13.3)
    if (sign > 0.0) EXPECT_EQ(cubes.ntrigs(), 10uz);
  }
}

// The four subconfigurations of 13.5 are each other's complements: with every face inverted, and read in the order of
// the faces of the complementary configuration, one of them is another of them.
TEST(marchingcubes, the_complement_of_case_13_5_is_case_13_5)
{
  for (int config = 0; config < 2; ++config)
  {
    int found = 0;
    for (int faces = 0; faces < 64; ++faces)
    {
      const int kind = MarchingCubes::subconfig13[faces];
      if (kind < 23 || kind > 26) continue;
      ++found;
      std::array<bool, 7> joined{};  // by the number of the face
      for (int i = 0; i < 6; ++i) joined[static_cast<std::size_t>(MarchingCubes::test13[config][i])] = (faces >> i) & 1;
      int inverted = 0;
      for (int i = 0; i < 6; ++i)
        if (!joined[static_cast<std::size_t>(MarchingCubes::test13[1 - config][i])]) inverted += 1 << i;
      const int other = MarchingCubes::subconfig13[inverted];
      EXPECT_TRUE(other >= 23 && other <= 26) << "configuration " << config << ", faces " << faces;
    }
    EXPECT_EQ(found, 4);
  }
}

// A corner exactly on the level counts as above it, with the value zero. It was given the value epsilon, which is one
// of the field too: next to corners 1e-20 below the level the vertices of its edges were put at the far ends, so
// that the surface of a field depended on the unit it was given in. (With the smallest normal number in its place they
// were put halfway next to corners that are as far below the level.)
TEST(marchingcubes, a_corner_on_the_level_keeps_its_vertices_whatever_the_size_of_the_field)
{
  MarchingCubes cubes(2, 2, 2);
  cubes.init_all();
  for (double scale : {1.0, 1.0e-9, 1.0e-20, 1.0e-100, std::numeric_limits<double>::min()})
  {
    for (int p = 0; p < 8; ++p) cubes.set_data(p == 0 ? 0.0 : -scale, p & 1, (p >> 1) & 1, p >> 2);
    cubes.run(0.0);
    ASSERT_EQ(cubes.ntrigs(), 1uz) << scale;
    ASSERT_EQ(cubes.nverts(), 3uz) << scale;
    for (std::ptrdiff_t v = 0; v < 3; ++v)
    {
      EXPECT_NEAR(cubes.vert(v)->x, 0.0, 1.0e-6) << scale;
      EXPECT_NEAR(cubes.vert(v)->y, 0.0, 1.0e-6) << scale;
      EXPECT_NEAR(cubes.vert(v)->z, 0.0, 1.0e-6) << scale;
    }
  }
}

// A grid with a dimension of zero has no edges to index: the tables are filled by their range, where a memset was
// given the null pointer of an empty vector.
TEST(marchingcubes, a_grid_without_points_is_initialised)
{
  MarchingCubes cubes(0, 2, 2);
  cubes.init_all();
  EXPECT_EQ(cubes.nverts(), 0uz);
  EXPECT_EQ(cubes.ntrigs(), 0uz);
}

// A corner on the level next to an ambiguous face. The face was decided by the sign of the value of that corner, the
// smallest normal number then, times the difference of the two products of the face: a zero for a difference below
// one, which reads as "joined" whatever the sign of the difference. The two positive
// corners of this face are not joined, as they are not for a corner that is above the level by any other amount.
TEST(marchingcubes, an_ambiguous_face_with_a_corner_on_the_level_is_decided_by_its_saddle)
{
  MarchingCubes cubes(2, 2, 2);
  cubes.init_all();
  for (const double size : {1.0, 1.0e-3, 1.0e-8, 1.0e-12})
  {
    // the corners 0 and 2 of the bottom face above the level, the saddle of that face below it
    for (const auto &[first, third] : {std::pair{0.0, 1.0}, std::pair{1.0, 0.0}, std::pair{1.0e-30, 1.0},
                                       std::pair{1.0, 1.0e-30}, std::pair{0.5, 1.0}})
    {
      const std::array<double, 8> values{first * size, -size, third * size, -size, -size, -size, -size, -size};
      for (int p = 0; p < 8; ++p) cubes.set_data(values[p], (p ^ (p >> 1)) & 1, (p >> 1) & 1, p >> 2);
      cubes.run(0.0);
      EXPECT_EQ(cubes.ntrigs(), 2uz) << size << " " << first << " " << third;
    }
    // and joined where the saddle is above the level
    const std::array<double, 8> joined{2.0 * size, -size, 2.0 * size, -size, -size, -size, -size, -size};
    for (int p = 0; p < 8; ++p) cubes.set_data(joined[p], (p ^ (p >> 1)) & 1, (p >> 1) & 1, p >> 2);
    cubes.run(0.0);
    EXPECT_EQ(cubes.ntrigs(), 4uz) << size;
  }
}

// Every triangle knows the cube it was cut from. The cube was looked for again afterwards from the centroid of the
// triangle, which lies on a face of the cube, or on an edge, for a triangle that does: the lookup rounded to
// either of the cubes that share it.
TEST(marchingcubes, every_triangle_knows_the_cube_it_was_cut_from)
{
  constexpr std::size_t n = 12;
  MarchingCubes cubes(static_cast<int>(n), static_cast<int>(n), static_cast<int>(n));
  cubes.init_all();
  for (std::size_t k = 0; k < n; ++k)
    for (std::size_t j = 0; j < n; ++j)
      for (std::size_t i = 0; i < n; ++i)
      {
        // a plane on a layer of grid points, where triangles lie in the faces of the cubes, and a sphere
        const double x = static_cast<double>(i) - 5.5;
        const double y = static_cast<double>(j) - 5.5;
        const double z = static_cast<double>(k) - 5.5;
        cubes.set_data(std::min(std::sqrt(x * x + y * y + z * z), static_cast<double>(k) + 1.0), i, j, k);
      }

  for (const double level : {3.0, 2.0})
  {
    cubes.run(level);
    ASSERT_GT(cubes.ntrigs(), 0uz);
    for (std::size_t t = 0; t < cubes.ntrigs(); ++t)
    {
      const int3 cube = cubes.cubeOfTriangle(t);
      ASSERT_GE(cube.x, 0);
      ASSERT_GE(cube.y, 0);
      ASSERT_GE(cube.z, 0);
      ASSERT_LT(cube.x, static_cast<int>(n) - 1);
      ASSERT_LT(cube.y, static_cast<int>(n) - 1);
      ASSERT_LT(cube.z, static_cast<int>(n) - 1);
      // the three corners of the triangle are on edges of that cube
      for (const auto index : {cubes.triangles()[t].v1, cubes.triangles()[t].v2, cubes.triangles()[t].v3})
      {
        const auto& vertex = cubes.vertices()[index];
        EXPECT_GE(vertex.x, static_cast<double>(cube.x) - 1.0e-9) << "triangle " << t;
        EXPECT_LE(vertex.x, static_cast<double>(cube.x) + 1.0 + 1.0e-9) << "triangle " << t;
        EXPECT_GE(vertex.y, static_cast<double>(cube.y) - 1.0e-9) << "triangle " << t;
        EXPECT_LE(vertex.y, static_cast<double>(cube.y) + 1.0 + 1.0e-9) << "triangle " << t;
        EXPECT_GE(vertex.z, static_cast<double>(cube.z) - 1.0e-9) << "triangle " << t;
        EXPECT_LE(vertex.z, static_cast<double>(cube.z) + 1.0 + 1.0e-9) << "triangle " << t;
      }
    }
  }
}

// A corner on the level is nearer to it than any other, however near that one is: the positive corners of this face,
// one of them on the level, are not joined over two that are 1e-160 below it. (With the smallest normal number for the
// corner on the level the product of the positive ones was the larger.)
TEST(marchingcubes, a_corner_on_the_level_is_nearer_to_it_than_the_smallest_values_of_the_field)
{
  MarchingCubes cubes(2, 2, 2);
  cubes.init_all();
  for (const double below : {1.0e-3, 1.0e-150, 1.0e-160, 1.0e-200, 1.0e-300})
  {
    for (const auto& [first, third] : {std::pair{0.0, 1.0}, std::pair{1.0, 0.0}, std::pair{0.0, 1.0e300}})
    {
      const std::array<double, 8> values{first, -below, third, -below, -1.0, -1.0, -1.0, -1.0};
      for (std::size_t p = 0; p < 8; ++p) cubes.set_data(values[p], (p ^ (p >> 1)) & 1, (p >> 1) & 1, p >> 2);
      cubes.run(0.0);
      EXPECT_EQ(cubes.ntrigs(), 2uz) << below << " " << first << " " << third;
    }
  }
}

// The mesh of a field is that of the field in any other unit, over the whole range of a double: the tests of the faces
// and of the interior of a cube compare products of two values, which were all zero for values below 1e-162 (the
// weights exp(-U / kT) of repulsive energies) and infinite for values above 1e154. Every ambiguous face was then
// joined, and no cube had a tunnel. (A unit that is a power of two changes no digit of the values.)
TEST(marchingcubes, the_mesh_does_not_depend_on_the_unit_of_the_field_over_the_whole_range)
{
  constexpr std::size_t n = 7;
  std::mt19937_64 generator(20270101);
  std::uniform_int_distribution<int> value(-9, 9);  // (integers: corners and saddles on the level among them)
  for (int field = 0; field < 8; ++field)
  {
    std::vector<double> data(n * n * n);
    for (double& x : data) x = value(generator);
    MarchingCubes reference(n, n, n);
    for (const int exponent : {0, -1020, -1000, -540, -300, 300, 540, 1000, 1018})
    {
      MarchingCubes cubes(n, n, n);
      cubes.init_all();
      for (std::size_t k = 0; k < n; ++k)
        for (std::size_t j = 0; j < n; ++j)
          for (std::size_t i = 0; i < n; ++i) cubes.set_data(std::ldexp(data[i + n * (j + n * k)], exponent), i, j, k);
      cubes.run(0.0);
      if (exponent == 0)
      {
        reference = cubes;
        ASSERT_GT(reference.ntrigs(), 100uz);
        continue;
      }
      ASSERT_EQ(cubes.ntrigs(), reference.ntrigs()) << "field " << field << ", unit 2^" << exponent;
      ASSERT_EQ(cubes.nverts(), reference.nverts()) << "field " << field << ", unit 2^" << exponent;
      std::size_t different = 0;
      for (std::size_t t = 0; t < cubes.ntrigs(); ++t)
      {
        const Triangle &a = cubes.triangles()[t], &b = reference.triangles()[t];
        if (a.v1 != b.v1 || a.v2 != b.v2 || a.v3 != b.v3) ++different;
      }
      for (std::size_t v = 0; v < cubes.nverts(); ++v)
      {
        const Vertex &a = cubes.vertices()[v], &b = reference.vertices()[v];
        const double distance = std::abs(a.x - b.x) + std::abs(a.y - b.y) + std::abs(a.z - b.z);
        const double turn = std::abs(a.nx - b.nx) + std::abs(a.ny - b.ny) + std::abs(a.nz - b.nz);
        if (!(distance <= 1.0e-12) || !(turn <= 1.0e-12)) ++different;
      }
      EXPECT_EQ(different, 0uz) << "field " << field << ", unit 2^" << exponent;
    }
  }
}

// Two cubes that share an ambiguous face decide it alike for values of any size next to one another: the mesh has no
// border inside the grid. With products beyond the range of a double they did not, and there were holes.
TEST(marchingcubes, a_field_over_the_whole_range_of_a_double_has_a_closed_mesh)
{
  constexpr int n = 8;
  std::mt19937_64 generator(9);
  std::uniform_real_distribution<double> uniform(-1.0, 1.0);
  MarchingCubes cubes(n, n, n);
  cubes.init_all();
  int open = 0;
  for (int field = 0; field < 60; ++field)
  {
    for (std::size_t k = 0; k < n; ++k)
      for (std::size_t j = 0; j < n; ++j)
        for (std::size_t i = 0; i < n; ++i)
        {
          const double sign = generator() % 2 == 0 ? 1.0 : -1.0;
          const double size = generator() % 10 == 0 ? 0.0 : std::pow(10.0, 300.0 * uniform(generator));
          cubes.set_data(sign * size, i, j, k);
        }
    cubes.run(0.0);
    std::map<std::pair<int, int>, int> directed;
    for (std::size_t t = 0; t < cubes.ntrigs(); ++t)
    {
      const Triangle &triangle = cubes.triangles()[t];
      for (const auto &edge : {std::pair{triangle.v1, triangle.v2}, std::pair{triangle.v2, triangle.v3},
                               std::pair{triangle.v3, triangle.v1}})
        ++directed[edge];
    }
    // an edge that has no triangle on its other side lies on a face of the grid
    const bool closed = std::ranges::all_of(
        directed,
        [&](const auto &entry)
        {
          const auto &[edge, count] = entry;
          const auto other = directed.find({edge.second, edge.first});
          if (other != directed.end() && other->second == count) return true;
          const Vertex &p = *cubes.vert(edge.first), &q = *cubes.vert(edge.second);
          return std::ranges::any_of(std::array{std::pair{p.x, q.x}, std::pair{p.y, q.y}, std::pair{p.z, q.z}},
                                     [](const auto &c)
                                     { return c.first == c.second && (c.first == 0.0 || c.first == n - 1); });
        });
    if (!closed) ++open;
  }
  EXPECT_EQ(open, 0);
}

// A field that reaches the end of the range of a double. The difference of the two ends of an edge was an infinity,
// which put its vertex at one of them, as were the differences of a gradient and the sum of the twelve at most that are
// averaged for a vertex inside a cube: their normals were not numbers.
TEST(marchingcubes, a_field_at_the_end_of_the_range_has_the_mesh_of_the_field_in_a_unit_of_one)
{
  constexpr std::size_t n = 9;
  std::mt19937_64 generator(11);
  std::vector<double> data(n * n * n);
  for (double& x : data)
  {
    const double size = 0.05 + 0.94 * static_cast<double>(generator() >> 11) / 9007199254740992.0;
    x = generator() % 2 == 0 ? size : -size;
  }
  for (const bool periodic : {false, true})
  {
    for (const double level : {0.0, 0.5})
    {
      std::vector<MarchingCubes> meshes;
      for (const int exponent : {0, 1022, 1023, 1024})
      {
        MarchingCubes cubes(n, n, n);
        cubes.init_all();
        cubes.set_periodic(periodic);
        for (std::size_t k = 0; k < n; ++k)
          for (std::size_t j = 0; j < n; ++j)
            for (std::size_t i = 0; i < n; ++i)
              cubes.set_data(std::ldexp(data[i + n * (j + n * k)], exponent), i, j, k);
        // (twice: the field is as it was after a run)
        for (int pass = 0; pass < 2; ++pass)
        {
          cubes.run(std::ldexp(level, exponent));
          ASSERT_EQ(cubes.get_data(int3(1, 2, 3)), std::ldexp(data[1 + n * (2 + n * 3)], exponent));
          if (meshes.empty()) meshes.push_back(cubes);
          const MarchingCubes& reference = meshes.front();
          ASSERT_GT(reference.nverts(), 500uz);
          ASSERT_EQ(cubes.nverts(), reference.nverts()) << exponent;
          ASSERT_EQ(cubes.ntrigs(), reference.ntrigs()) << exponent;
          std::size_t different = 0;
          for (std::size_t v = 0; v < cubes.nverts(); ++v)
          {
            const Vertex &a = *cubes.vert(static_cast<std::ptrdiff_t>(v));
            const Vertex &b = *reference.vert(static_cast<std::ptrdiff_t>(v));
            const double distance = std::abs(a.x - b.x) + std::abs(a.y - b.y) + std::abs(a.z - b.z);
            const double turn = std::abs(a.nx - b.nx) + std::abs(a.ny - b.ny) + std::abs(a.nz - b.nz);
            if (!isFiniteValue(distance + turn) || !(distance <= 1.0e-12) || !(turn <= 1.0e-12)) ++different;
          }
          EXPECT_EQ(different, 0uz) << "unit 2^" << exponent << ", level " << level << ", periodic " << periodic;
        }
      }
    }
  }
}
