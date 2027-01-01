module;

#define CL_TARGET_OPENCL_VERSION 120
#define CL_SILENCE_DEPRECATION
#ifdef __APPLE__
#include <OpenCL/cl.h>
#elif _WIN32
#include <CL/cl.h>
#else
#include <CL/opencl.h>
#endif

module energy_opencl_lewiner_isosurface;

import std;

import opencl;
import uint3;
import double3;
import marching_cubes;

namespace
{
void check(cl_int err, const char *what, int line)
{
  if (err != CL_SUCCESS)
  {
    throw std::runtime_error(
        std::format("LewinerIsosurface: OpenCL {} failed at {} (err {})\n", what, line, err));
  }
}

void emitChars(std::string &out, const char *name, const signed char *data, std::size_t n)
{
  out += std::format("__constant char {}[{}] = {{", name, n);
  for (std::size_t i = 0; i < n; ++i)
  {
    if (i != 0) out += ',';
    if (i % 20 == 0) out += '\n';
    out += std::to_string(static_cast<int>(data[i]));
  }
  out += "};\n";
}

template <typename T>
void emitTable(std::string &out, const char *name, const T &table)
{
  emitChars(out, name, reinterpret_cast<const signed char *>(&table), sizeof(table));
}

std::string tableSource()
{
  std::string out;
  emitTable(out, "lewinerCases", MarchingCubes::cases);
  emitTable(out, "tiling1", MarchingCubes::tiling1);
  emitTable(out, "tiling2", MarchingCubes::tiling2);
  emitTable(out, "test3", MarchingCubes::test3);
  emitTable(out, "tiling3_1", MarchingCubes::tiling3_1);
  emitTable(out, "tiling3_2", MarchingCubes::tiling3_2);
  emitTable(out, "test4", MarchingCubes::test4);
  emitTable(out, "tiling4_1", MarchingCubes::tiling4_1);
  emitTable(out, "tiling4_2", MarchingCubes::tiling4_2);
  emitTable(out, "tiling5", MarchingCubes::tiling5);
  emitTable(out, "test6", MarchingCubes::test6);
  emitTable(out, "tiling6_1_1", MarchingCubes::tiling6_1_1);
  emitTable(out, "tiling6_1_2", MarchingCubes::tiling6_1_2);
  emitTable(out, "tiling6_2", MarchingCubes::tiling6_2);
  emitTable(out, "test7", MarchingCubes::test7);
  emitTable(out, "tiling7_1", MarchingCubes::tiling7_1);
  emitTable(out, "tiling7_2", MarchingCubes::tiling7_2);
  emitTable(out, "tiling7_3", MarchingCubes::tiling7_3);
  emitTable(out, "tiling7_4_1", MarchingCubes::tiling7_4_1);
  emitTable(out, "tiling7_4_2", MarchingCubes::tiling7_4_2);
  emitTable(out, "tiling8", MarchingCubes::tiling8);
  emitTable(out, "tiling9", MarchingCubes::tiling9);
  emitTable(out, "test10", MarchingCubes::test10);
  emitTable(out, "tiling10_1_1", MarchingCubes::tiling10_1_1);
  emitTable(out, "tiling10_1_1_", MarchingCubes::tiling10_1_1_);
  emitTable(out, "tiling10_1_2", MarchingCubes::tiling10_1_2);
  emitTable(out, "tiling10_2", MarchingCubes::tiling10_2);
  emitTable(out, "tiling10_2_", MarchingCubes::tiling10_2_);
  emitTable(out, "tiling11", MarchingCubes::tiling11);
  emitTable(out, "test12", MarchingCubes::test12);
  emitTable(out, "tiling12_1_1", MarchingCubes::tiling12_1_1);
  emitTable(out, "tiling12_1_1_", MarchingCubes::tiling12_1_1_);
  emitTable(out, "tiling12_1_2", MarchingCubes::tiling12_1_2);
  emitTable(out, "tiling12_2", MarchingCubes::tiling12_2);
  emitTable(out, "tiling12_2_", MarchingCubes::tiling12_2_);
  emitTable(out, "test13", MarchingCubes::test13);
  emitTable(out, "subconfig13", MarchingCubes::subconfig13);
  emitTable(out, "tiling13_1", MarchingCubes::tiling13_1);
  emitTable(out, "tiling13_1_", MarchingCubes::tiling13_1_);
  emitTable(out, "tiling13_2", MarchingCubes::tiling13_2);
  emitTable(out, "tiling13_2_", MarchingCubes::tiling13_2_);
  emitTable(out, "tiling13_3", MarchingCubes::tiling13_3);
  emitTable(out, "tiling13_3_", MarchingCubes::tiling13_3_);
  emitTable(out, "tiling13_4", MarchingCubes::tiling13_4);
  emitTable(out, "tiling13_5_1", MarchingCubes::tiling13_5_1);
  emitTable(out, "tiling13_5_2", MarchingCubes::tiling13_5_2);
  emitTable(out, "tiling14", MarchingCubes::tiling14);
  return out;
}

const char *kernelSource = R"CL(

int wrap_index(int a, int n)
{
  int r = a % n;
  return r < 0 ? r + n : r;
}

float sample_field(__global const float *field, int x, int y, int z, int nx, int ny, int nz)
{
  return field[(wrap_index(z, nz) * ny + wrap_index(y, ny)) * nx + wrap_index(x, nx)];
}

__constant int faceCorners[24] = {
  0, 4, 5, 1,
  1, 5, 6, 2,
  2, 6, 7, 3,
  3, 7, 4, 0,
  0, 3, 2, 1,
  4, 7, 6, 5
};

// The product of two numbers as a mantissa and the power of two it is in units of.
float product_of(float x, float y, __private int *exponent)
{
  int exponentOfX = 0, exponentOfY = 0;
  float mantissa = frexp(x, &exponentOfX) * frexp(y, &exponentOfY);
  *exponent = exponentOfX + exponentOfY;
  return mantissa;
}

// Numbers in units of the power of two next to the largest of them, which changes no digit.
void in_units_of_the_largest(__private const float *values, __private float *scaled, int n)
{
  float largest = 0.0f;
  for (int i = 0; i < n; ++i) largest = fmax(largest, fabs(values[i]));
  int exponent = 0;
  frexp(largest, &exponent);
  for (int i = 0; i < n; ++i) scaled[i] = ldexp(values[i], -exponent);
}

// (As in 'MarchingCubes' the products of two corners are compared in units of the larger one. Those of an energy, which
// is held below 1e10 K, and of a clearance stay within the range of a float as they are, but those of a field of
// numbers below 1e-18 or above 1e18 do not, and the two extractors have to draw one surface of any field.)
int test_face(char face, __private const float *cube)
{
  int idx = (face < 0 ? -face : face) - 1;
  float A = cube[faceCorners[idx * 4 + 0]];
  float B = cube[faceCorners[idx * 4 + 1]];
  float C = cube[faceCorners[idx * 4 + 2]];
  float D = cube[faceCorners[idx * 4 + 3]];
  // A saddle on the level is one whose two products are equal to their rounding, and not below a fixed number: the
  // difference is of the size of the field squared, and with corners within 3e-4 of the level (0.04 K of an energy,
  // 3e-4 Angstrom of a clearance) every face was below 1e-7 and "on the level" whatever its sign, where the test
  // in the interior takes the sign as it is. The two then disagreed, and a cube of case 13 came out as a
  // combination that has no tiling: no triangles, a hole in the surface.
  int exponentAC = 0, exponentBD = 0;
  float AC = product_of(A, C, &exponentAC);
  float BD = product_of(B, D, &exponentBD);
  if (AC != 0.0f && BD != 0.0f)
  {
    int larger = max(exponentAC, exponentBD);
    AC = ldexp(AC, exponentAC - larger);
    BD = ldexp(BD, exponentBD - larger);
  }
  float det = AC - BD;
  if (fabs(det) <= 4.0f * FLT_EPSILON * (fabs(AC) + fabs(BD))) return face >= 0;
  // (by the signs of the face and of A, and not as a product with A: a corner on the level is zero, and so is that
  // product, of which ">= 0" is true whatever the sign of the difference)
  return ((face > 0) == (A >= 0.0f)) ? det >= 0.0f : det <= 0.0f;
}

void join_corners(__private int *group, int i, int j)
{
  int from = group[i], to = group[j];
  for (int p = 0; p < 8; ++p)
    if (group[p] == from) group[p] = to;
}

// The corners that are joined through the interior of the cube, and not over its faces: 1 for two positive corners, -1
// for two negative ones, 0 when the interior joins nothing (see 'MarchingCubes::interior_tunnel').
int interior_tunnel(__private const float *cube)
{
  // (what follows is of the second degree in the corners; their signs are asked of them as they are)
  float scaled[8];
  in_units_of_the_largest(cube, scaled, 8);

  float a = (scaled[4] - scaled[0]) * (scaled[6] - scaled[2]) - (scaled[7] - scaled[3]) * (scaled[5] - scaled[1]);
  float b = scaled[2] * (scaled[4] - scaled[0]) + scaled[0] * (scaled[6] - scaled[2]) -
            scaled[1] * (scaled[7] - scaled[3]) - scaled[3] * (scaled[5] - scaled[1]);
  if (a == 0.0f) return 0;
  float t = -b / (2.0f * a);
  if (t <= 0.0f || t >= 1.0f) return 0;

  float slice[4];
  for (int i = 0; i < 4; ++i) slice[i] = scaled[i] + (scaled[i + 4] - scaled[i]) * t;
  in_units_of_the_largest(slice, slice, 4);
  float difference = slice[0] * slice[2] - slice[1] * slice[3];

  // a maximum can join the edges 0 and 2, a minimum the edges 1 and 3
  int first = a < 0.0f ? 0 : 1;
  if (a < 0.0f ? difference <= 0.0f : difference >= 0.0f) return 0;
  // (an edge has the sign of its two ends where they have one, also where it lies in the level and the slice is zero)
  int signs[4];
  for (int i = 0; i < 4; ++i)
  {
    int sign = cube[i] >= 0.0f;
    signs[i] = (cube[i + 4] >= 0.0f) == sign ? sign : slice[i] > 0.0f;
  }
  int positive = signs[first];
  if (signs[first + 2] != positive || signs[first + 1] == positive || signs[(first + 3) % 4] == positive) return 0;

  // the corners joined by the edges and the faces
  int group[8];
  for (int p = 0; p < 8; ++p) group[p] = p;
  for (int i = 0; i < 4; ++i)
  {
    int next = (i + 1) % 4;
    if ((cube[i] >= 0.0f) == (cube[next] >= 0.0f)) join_corners(group, i, next);
    if ((cube[i + 4] >= 0.0f) == (cube[next + 4] >= 0.0f)) join_corners(group, i + 4, next + 4);
    if ((cube[i] >= 0.0f) == (cube[i + 4] >= 0.0f)) join_corners(group, i, i + 4);
  }
  for (int face = 0; face < 6; ++face)
  {
    int c0 = faceCorners[face * 4], c1 = faceCorners[face * 4 + 1];
    int c2 = faceCorners[face * 4 + 2], c3 = faceCorners[face * 4 + 3];
    int sign = cube[c0] >= 0.0f;
    if ((cube[c2] >= 0.0f) != sign || (cube[c1] >= 0.0f) == sign || (cube[c3] >= 0.0f) == sign) continue;
    if (test_face((char)(face + 1), cube) == sign)
      join_corners(group, c0, c2);
    else
      join_corners(group, c1, c3);
  }

  int from = (cube[first] >= 0.0f) == positive ? first : first + 4;
  int to = (cube[first + 2] >= 0.0f) == positive ? first + 2 : first + 6;
  if (group[from] == group[to]) return 0;
  return positive ? 1 : -1;
}

int fill_edges(__private char *edges, __constant char *table, int base, int n)
{
  int count = 3 * n;
  for (int i = 0; i < count; ++i) edges[i] = table[base + i];
  return n;
}

int tessellate(__private const float *cube, __private char *edges)
{
  int lut = 0;
  for (int p = 0; p < 8; ++p)
  {
    if (cube[p] >= 0.0f) lut += 1 << p;
  }

  char caseId = lewinerCases[lut * 2];
  char config = lewinerCases[lut * 2 + 1];
  char subconfig = 0;

  if (caseId == 0) return 0;
  if (caseId == 1) return fill_edges(edges, tiling1, config * 3, 1);
  if (caseId == 2) return fill_edges(edges, tiling2, config * 6, 2);
  if (caseId == 3)
  {
    if (test_face(test3[config], cube)) return fill_edges(edges, tiling3_2, config * 12, 4);
    return fill_edges(edges, tiling3_1, config * 6, 2);
  }
  if (caseId == 4)
  {
    if (!interior_tunnel(cube))
      return fill_edges(edges, tiling4_1, config * 6, 2);
    return fill_edges(edges, tiling4_2, config * 18, 6);
  }
  if (caseId == 5) return fill_edges(edges, tiling5, config * 9, 3);
  if (caseId == 6)
  {
    if (test_face(test6[config * 3], cube)) return fill_edges(edges, tiling6_2, config * 15, 5);
    if (!interior_tunnel(cube))
      return fill_edges(edges, tiling6_1_1, config * 9, 3);
    return fill_edges(edges, tiling6_1_2, config * 27, 9);
  }
  if (caseId == 7)
  {
    if (test_face(test7[config * 5], cube)) subconfig += 1;
    if (test_face(test7[config * 5 + 1], cube)) subconfig += 2;
    if (test_face(test7[config * 5 + 2], cube)) subconfig += 4;
    if (subconfig == 0) return fill_edges(edges, tiling7_1, config * 9, 3);
    if (subconfig == 1) return fill_edges(edges, tiling7_2, (config * 3 + 0) * 15, 5);
    if (subconfig == 2) return fill_edges(edges, tiling7_2, (config * 3 + 1) * 15, 5);
    if (subconfig == 3) return fill_edges(edges, tiling7_3, (config * 3 + 0) * 27, 9);
    if (subconfig == 4) return fill_edges(edges, tiling7_2, (config * 3 + 2) * 15, 5);
    if (subconfig == 5) return fill_edges(edges, tiling7_3, (config * 3 + 1) * 27, 9);
    if (subconfig == 6) return fill_edges(edges, tiling7_3, (config * 3 + 2) * 27, 9);
    if (interior_tunnel(cube))
      return fill_edges(edges, tiling7_4_2, config * 27, 9);
    return fill_edges(edges, tiling7_4_1, config * 15, 5);
  }
  if (caseId == 8) return fill_edges(edges, tiling8, config * 6, 2);
  if (caseId == 9) return fill_edges(edges, tiling9, config * 12, 4);
  if (caseId == 10)
  {
    if (test_face(test10[config * 3], cube))
    {
      if (test_face(test10[config * 3 + 1], cube))
      {
        char other = lewinerCases[(255 - lut) * 2 + 1];
        if (!interior_tunnel(cube))
          return fill_edges(edges, tiling10_1_1_, config * 12, 4);
        for (int i = 0; i < 24; ++i) edges[i] = tiling10_1_2[other * 24 + 23 - i];
        return 8;
      }
      return fill_edges(edges, tiling10_2, config * 24, 8);
    }
    if (test_face(test10[config * 3 + 1], cube)) return fill_edges(edges, tiling10_2_, config * 24, 8);
    if (!interior_tunnel(cube))
      return fill_edges(edges, tiling10_1_1, config * 12, 4);
    return fill_edges(edges, tiling10_1_2, config * 24, 8);
  }
  if (caseId == 11) return fill_edges(edges, tiling11, config * 12, 4);
  if (caseId == 12)
  {
    if (test_face(test12[config * 4], cube))
    {
      if (test_face(test12[config * 4 + 1], cube))
      {
        char other = lewinerCases[(255 - lut) * 2 + 1];
        if (!interior_tunnel(cube))
          return fill_edges(edges, tiling12_1_1_, config * 12, 4);
        for (int i = 0; i < 24; ++i) edges[i] = tiling12_1_2[other * 24 + 23 - i];
        return 8;
      }
      return fill_edges(edges, tiling12_2, config * 24, 8);
    }
    if (test_face(test12[config * 4 + 1], cube)) return fill_edges(edges, tiling12_2_, config * 24, 8);
    if (!interior_tunnel(cube))
      return fill_edges(edges, tiling12_1_1, config * 12, 4);
    return fill_edges(edges, tiling12_1_2, config * 24, 8);
  }
  if (caseId == 13)
  {
    if (test_face(test13[config * 7], cube)) subconfig += 1;
    if (test_face(test13[config * 7 + 1], cube)) subconfig += 2;
    if (test_face(test13[config * 7 + 2], cube)) subconfig += 4;
    if (test_face(test13[config * 7 + 3], cube)) subconfig += 8;
    if (test_face(test13[config * 7 + 4], cube)) subconfig += 16;
    if (test_face(test13[config * 7 + 5], cube)) subconfig += 32;
    char kind = subconfig13[subconfig];
    if (kind == 0) return fill_edges(edges, tiling13_1, config * 12, 4);
    if (kind >= 1 && kind <= 6) return fill_edges(edges, tiling13_2, (config * 6 + (kind - 1)) * 18, 6);
    if (kind >= 7 && kind <= 18) return fill_edges(edges, tiling13_3, (config * 12 + (kind - 7)) * 30, 10);
    if (kind >= 19 && kind <= 22) return fill_edges(edges, tiling13_4, (config * 4 + (kind - 19)) * 36, 12);
    if (kind >= 23 && kind <= 26)
    {
      char faceSub = (char)(kind - 23);
      int tunnel = interior_tunnel(cube);
      if (tunnel == 0) return fill_edges(edges, tiling13_5_1, (config * 4 + faceSub) * 18, 6);
      if (tunnel > 0) return fill_edges(edges, tiling13_5_2, (config * 4 + faceSub) * 30, 10);
      // The tunnel of the negative corner is that of the complementary field, with the winding reversed. The faces
      // of the complement are those of the field inverted, which is again a subconfiguration of 13.5. They are not
      // tested on the complement: a face with its saddle on the level joins its positive corners in either field, and
      // the index then came out past the end of the table (see 'MarchingCubes::add_case_13_5').
      char other = lewinerCases[(255 - lut) * 2 + 1];
      int faces = 0;
      for (int i = 0; i < 6; ++i)
        if (!test_face(test13[other * 7 + i], cube)) faces += 1 << i;
      int base = (other * 4 + subconfig13[faces] - 23) * 30;
      for (int i = 0; i < 30; ++i) edges[i] = tiling13_5_2[base + 29 - i];
      return 10;
    }
    if (kind >= 27 && kind <= 38) return fill_edges(edges, tiling13_3_, (config * 12 + (kind - 27)) * 30, 10);
    if (kind >= 39 && kind <= 44) return fill_edges(edges, tiling13_2_, (config * 6 + (kind - 39)) * 18, 6);
    if (kind == 45) return fill_edges(edges, tiling13_1_, config * 12, 4);
    // (faces no trilinear field joins this way: reached only where the tolerance of 'test_face' decides a face
    // against the sign of its saddle, see the same case of 'MarchingCubes::process_cube'; no table is read)
    return 0;
  }
  if (caseId == 14) return fill_edges(edges, tiling14, config * 12, 4);
  return 0;
}

void load_cube(__global const float *field, int i, int j, int k, int nx, int ny, int nz, float iso,
               __private float *cube)
{
  const int ox[8] = {0, 1, 1, 0, 0, 1, 1, 0};
  const int oy[8] = {0, 0, 1, 1, 0, 0, 1, 1};
  const int oz[8] = {0, 0, 0, 0, 1, 1, 1, 1};
  // (A corner on the level counts as above it, as in 'MarchingCubes::run': its value stays zero, and wherever the sign
  // of a corner is asked it is asked as '>= 0'. It was made the smallest normal float, a value of the field as well.)
  for (int p = 0; p < 8; ++p) cube[p] = sample_field(field, i + ox[p], j + oy[p], k + oz[p], nx, ny, nz) - iso;
}

__constant int edgeA[12] = {0, 1, 3, 0, 4, 5, 7, 4, 0, 1, 2, 3};
__constant int edgeB[12] = {1, 2, 2, 3, 5, 6, 6, 7, 4, 5, 6, 7};
__constant int edgeD0[36] = {
  0,0,0,  1,0,0,  0,1,0,  0,0,0,
  0,0,1,  1,0,1,  0,1,1,  0,0,1,
  0,0,0,  1,0,0,  1,1,0,  0,1,0
};
__constant int edgeD1[36] = {
  1,0,0,  1,1,0,  1,1,0,  0,1,0,
  1,0,1,  1,1,1,  1,1,1,  0,1,1,
  0,0,1,  1,0,1,  1,1,1,  0,1,1
};

float3 grid_grad(__global const float *field, int x, int y, int z, int nx, int ny, int nz)
{
  return (float3)(
      0.5f * (sample_field(field, x + 1, y, z, nx, ny, nz) - sample_field(field, x - 1, y, z, nx, ny, nz)),
      0.5f * (sample_field(field, x, y + 1, z, nx, ny, nz) - sample_field(field, x, y - 1, z, nx, ny, nz)),
      0.5f * (sample_field(field, x, y, z + 1, nx, ny, nz) - sample_field(field, x, y, z - 1, nx, ny, nz)));
}

void interpolate_edge(__global const float *field, int i, int j, int k, int nx, int ny, int nz,
                      __private const float *cube, int edge, __private float3 *pos, __private float3 *nrm)
{
  int a = edgeA[edge];
  int b = edgeB[edge];
  // (in units of the power of two next to the larger: near the end of the range the difference is an infinity)
  int exponent = 0;
  frexp(fmax(fabs(cube[a]), fabs(cube[b])), &exponent);
  float atA = ldexp(cube[a], -exponent);
  float u = atA / (atA - ldexp(cube[b], -exponent));
  float3 d0 = (float3)((float)edgeD0[edge * 3], (float)edgeD0[edge * 3 + 1], (float)edgeD0[edge * 3 + 2]);
  float3 d1 = (float3)((float)edgeD1[edge * 3], (float)edgeD1[edge * 3 + 1], (float)edgeD1[edge * 3 + 2]);
  *pos = (float3)((float)i, (float)j, (float)k) + d0 + (d1 - d0) * u;
)CL"
R"CL(
  int ax = i + edgeD0[edge * 3];
  int ay = j + edgeD0[edge * 3 + 1];
  int az = k + edgeD0[edge * 3 + 2];
  int bx = i + edgeD1[edge * 3];
  int by = j + edgeD1[edge * 3 + 1];
  int bz = k + edgeD1[edge * 3 + 2];
  *nrm = (1.0f - u) * grid_grad(field, ax, ay, az, nx, ny, nz) +
         u * grid_grad(field, bx, by, bz, nx, ny, nz);
}

void interior_vertex(__global const float *field, int i, int j, int k, int nx, int ny, int nz,
                     __private const float *cube, __private float3 *pos, __private float3 *nrm)
{
  float3 p = (float3)(0.0f);
  float3 n = (float3)(0.0f);
  float weight = 0.0f;
  for (int e = 0; e < 12; ++e)
  {
    // (an edge without a vertex has two corners of one sign. Not by their product: with a corner on the level that is
    // zero, and the edge counted as one with a vertex)
    if ((cube[edgeA[e]] >= 0.0f) == (cube[edgeB[e]] >= 0.0f)) continue;
    float3 ep, en;
    interpolate_edge(field, i, j, k, nx, ny, nz, cube, e, &ep, &en);
    p += ep;
    n += en;
    weight += 1.0f;
  }
  if (weight > 0.0f)
  {
    p /= weight;
    n /= weight;
  }
  *pos = p;
  *nrm = n;
}

__kernel void classifyLewiner(__global const float *field,
                              __global uint *counts,
                              const int nx, const int ny, const int nz,
                              const float iso,
                              const uint nCubes)
{
  uint gid = get_global_id(0);
  if (gid >= nCubes)
  {
    counts[gid] = 0;
    return;
  }
  int i = (int)(gid % (uint)nx);
  int j = (int)((gid / (uint)nx) % (uint)ny);
  int k = (int)(gid / ((uint)nx * (uint)ny));
  float cube[8];
  char edges[36];
  load_cube(field, i, j, k, nx, ny, nz, iso, cube);
  counts[gid] = (uint)tessellate(cube, edges);
}

#define SCAN_MAX 256

__kernel void exclusiveScanBlocks(__global const uint *input,
                                  __global uint *output,
                                  __global uint *blockSums,
                                  const uint n)
{
  __local uint temp[SCAN_MAX];
  uint lid = get_local_id(0);
  uint gid = get_global_id(0);
  uint ls = get_local_size(0);
  uint val = (gid < n) ? input[gid] : 0;
  temp[lid] = val;
  barrier(CLK_LOCAL_MEM_FENCE);

  for (uint offset = 1; offset < ls; offset <<= 1)
  {
    uint t = temp[lid];
    if (lid >= offset) t += temp[lid - offset];
    barrier(CLK_LOCAL_MEM_FENCE);
    temp[lid] = t;
    barrier(CLK_LOCAL_MEM_FENCE);
  }

  if (gid < n) output[gid] = temp[lid] - val;
  if (lid == ls - 1) blockSums[get_group_id(0)] = temp[lid];
}

__kernel void addBlockExclusive(__global uint *output,
                                __global const uint *blockExclusive,
                                const uint n)
{
  uint gid = get_global_id(0);
  if (gid < n) output[gid] += blockExclusive[get_group_id(0)];
}

__kernel void emitLewiner(__global const float *field,
                          __global const uint *offsets,
                          __global float *vertices,
                          const int nx, const int ny, const int nz,
                          const float iso,
                          const uint nCubes)
{
  uint gid = get_global_id(0);
  if (gid >= nCubes) return;

  int i = (int)(gid % (uint)nx);
  int j = (int)((gid / (uint)nx) % (uint)ny);
  int k = (int)(gid / ((uint)nx * (uint)ny));
  float cube[8];
  char edges[36];
  load_cube(field, i, j, k, nx, ny, nz, iso, cube);
  int nTriangles = tessellate(cube, edges);
  if (nTriangles == 0) return;

  float3 interiorPos, interiorNrm;
  int haveInterior = 0;
  uint base = offsets[gid];
  float invx = 1.0f / (float)nx;
  float invy = 1.0f / (float)ny;
  float invz = 1.0f / (float)nz;

  for (int t = 0; t < nTriangles; ++t)
  {
    for (int v = 0; v < 3; ++v)
    {
      int edge = edges[t * 3 + v];
      float3 pos, nrm;
      if (edge == 12)
      {
        if (!haveInterior)
        {
          interior_vertex(field, i, j, k, nx, ny, nz, cube, &interiorPos, &interiorNrm);
          haveInterior = 1;
        }
        pos = interiorPos;
        nrm = interiorNrm;
      }
      else
      {
        interpolate_edge(field, i, j, k, nx, ny, nz, cube, edge, &pos, &nrm);
      }
      float4 scaled = (float4)(pos.x * invx, pos.y * invy, pos.z * invz, 1.0f);
      float4 gradient = (float4)(nrm.x, nrm.y, nrm.z, 0.0f);
      uint slot = (base + (uint)t) * 6 + (uint)v * 2;
      vstore4(scaled, slot, vertices);
      vstore4(gradient, slot + 1, vertices);
    }
  }
}

)CL";

struct LewinerGpu
{
  cl_context context{};
  cl_program program{};
  cl_kernel classify{};
  cl_kernel scan{};
  cl_kernel addBlocks{};
  cl_kernel emit{};
  bool ready{false};

  // each handle by itself: a build that throws part of the way has made some of them and is not ready
  void release()
  {
    if (emit != nullptr) clReleaseKernel(emit);
    if (addBlocks != nullptr) clReleaseKernel(addBlocks);
    if (scan != nullptr) clReleaseKernel(scan);
    if (classify != nullptr) clReleaseKernel(classify);
    if (program != nullptr) clReleaseProgram(program);
    emit = addBlocks = scan = classify = nullptr;
    program = nullptr;
    ready = false;
  }

  LewinerGpu() = default;
  LewinerGpu(const LewinerGpu &) = delete;
  LewinerGpu &operator=(const LewinerGpu &) = delete;
  LewinerGpu(LewinerGpu &&other) noexcept { *this = std::move(other); }
  LewinerGpu &operator=(LewinerGpu &&other) noexcept
  {
    if (this == &other) return *this;
    release();
    context = other.context;
    program = other.program;
    classify = other.classify;
    scan = other.scan;
    addBlocks = other.addBlocks;
    emit = other.emit;
    ready = other.ready;
    other.program = nullptr;
    other.classify = other.scan = other.addBlocks = other.emit = nullptr;
    other.ready = false;
    return *this;
  }
  ~LewinerGpu() { release(); }
};

LewinerGpu buildGpu()
{
  if (!OpenCL::clContext.has_value() || !OpenCL::clDeviceId.has_value() || !OpenCL::clCommandQueue.has_value())
  {
    throw std::runtime_error("LewinerIsosurface: no OpenCL device found\n");
  }

  std::string source = tableSource() + kernelSource;
  const char *ptr = source.c_str();
  cl_int err = CL_SUCCESS;
  LewinerGpu gpu;
  gpu.program = clCreateProgramWithSource(OpenCL::clContext.value(), 1, &ptr, nullptr, &err);
  check(err, "clCreateProgramWithSource", __LINE__);

  err = clBuildProgram(gpu.program, 0, nullptr, nullptr, nullptr, nullptr);
  if (err != CL_SUCCESS)
  {
    std::size_t length = 0;
    clGetProgramBuildInfo(gpu.program, OpenCL::clDeviceId.value(), CL_PROGRAM_BUILD_LOG, 0, nullptr, &length);
    std::string log(length, '\0');
    clGetProgramBuildInfo(gpu.program, OpenCL::clDeviceId.value(), CL_PROGRAM_BUILD_LOG, length, log.data(),
                          nullptr);
    // (the program is released with 'gpu' as the throw leaves)
    throw std::runtime_error(std::format("LewinerIsosurface: OpenCL failed to build program (error: {})\n", log));
  }

  gpu.classify = clCreateKernel(gpu.program, "classifyLewiner", &err);
  check(err, "clCreateKernel classifyLewiner", __LINE__);
  gpu.scan = clCreateKernel(gpu.program, "exclusiveScanBlocks", &err);
  check(err, "clCreateKernel exclusiveScanBlocks", __LINE__);
  gpu.addBlocks = clCreateKernel(gpu.program, "addBlockExclusive", &err);
  check(err, "clCreateKernel addBlockExclusive", __LINE__);
  gpu.emit = clCreateKernel(gpu.program, "emitLewiner", &err);
  check(err, "clCreateKernel emitLewiner", __LINE__);
  gpu.context = OpenCL::clContext.value();
  gpu.ready = true;
  return gpu;
}

LewinerGpu &device()
{
  static LewinerGpu gpu;
  // (without a context, after OpenCL was shut down following an earlier run, the handles of that run are let go
  // and 'buildGpu' says that there is no device: asked for its value, the empty context threw
  // std::bad_optional_access first, with the handles still held)
  if (!gpu.ready || !OpenCL::clContext.has_value() || gpu.context != OpenCL::clContext.value())
  {
    gpu.release();
    gpu = buildGpu();
  }
  return gpu;
}

cl_mem buffer(cl_mem_flags flags, std::size_t bytes, const void *host)
{
  cl_mem mem = OpenCL::createBuffer(flags, bytes);
  if (host != nullptr && bytes > 0)
  {
    OpenCL::writeBuffer(mem, bytes, host);
  }
  return mem;
}

void exclusiveScan(LewinerGpu &gpu, cl_mem counts, cl_mem offsets, std::size_t nCubes, cl_uint &total)
{
  std::size_t maxGroup = 256;
  check(clGetKernelWorkGroupInfo(gpu.scan, OpenCL::clDeviceId.value(), CL_KERNEL_WORK_GROUP_SIZE, sizeof(std::size_t),
                                 &maxGroup, nullptr),
        "clGetKernelWorkGroupInfo", __LINE__);
  std::size_t group = 256;
  while (group > maxGroup) group /= 2;
  if (group < 1) group = 1;

  std::size_t nBlocks = (nCubes + group - 1) / group;
  std::size_t global = nBlocks * group;
  cl_uint n = static_cast<cl_uint>(nCubes);

  // what is made on the device below is released on leaving, by a return or a throw (it was released
  // by hand at the end only, and an error on the way left it on the device)
  OpenCL::Handles made;
  cl_mem blockSums = made.keep(buffer(CL_MEM_READ_WRITE, nBlocks * sizeof(cl_uint), nullptr));

  check(clSetKernelArg(gpu.scan, 0, sizeof(cl_mem), &counts), "clSetKernelArg scan", __LINE__);
  check(clSetKernelArg(gpu.scan, 1, sizeof(cl_mem), &offsets), "clSetKernelArg scan", __LINE__);
  check(clSetKernelArg(gpu.scan, 2, sizeof(cl_mem), &blockSums), "clSetKernelArg scan", __LINE__);
  check(clSetKernelArg(gpu.scan, 3, sizeof(cl_uint), &n), "clSetKernelArg scan", __LINE__);
  check(clEnqueueNDRangeKernel(OpenCL::clCommandQueue.value(), gpu.scan, 1, nullptr, &global, &group, 0, nullptr,
                               nullptr),
        "clEnqueueNDRangeKernel scan", __LINE__);

  std::vector<cl_uint> sums(nBlocks, 0);
  check(clEnqueueReadBuffer(OpenCL::clCommandQueue.value(), blockSums, CL_TRUE, 0, nBlocks * sizeof(cl_uint),
                            sums.data(), 0, nullptr, nullptr),
        "clEnqueueReadBuffer blockSums", __LINE__);

  std::vector<cl_uint> exclusive(nBlocks, 0);
  // Counted wider than the device counts: the emitting kernel writes six entries a triangle at a 32-bit slot,
  // so past a sixth of that range the slots wrapped round and wrote over the start of the buffer.
  std::uint64_t running = 0;
  for (std::size_t i = 0; i < nBlocks; ++i)
  {
    exclusive[i] = static_cast<cl_uint>(running);
    running += sums[i];
  }
  if (running > std::numeric_limits<cl_uint>::max() / 6)
  {
    throw std::runtime_error(std::format(
        "LewinerIsosurface: a surface of {} triangles is more than the device kernels can index ({})\n", running,
        std::numeric_limits<cl_uint>::max() / 6));
  }
  total = static_cast<cl_uint>(running);
  if (total == 0)
  {
    return;
  }

  check(clEnqueueWriteBuffer(OpenCL::clCommandQueue.value(), blockSums, CL_TRUE, 0, nBlocks * sizeof(cl_uint),
                             exclusive.data(), 0, nullptr, nullptr),
        "clEnqueueWriteBuffer blockExclusive", __LINE__);
  check(clSetKernelArg(gpu.addBlocks, 0, sizeof(cl_mem), &offsets), "clSetKernelArg addBlocks", __LINE__);
  check(clSetKernelArg(gpu.addBlocks, 1, sizeof(cl_mem), &blockSums), "clSetKernelArg addBlocks", __LINE__);
  check(clSetKernelArg(gpu.addBlocks, 2, sizeof(cl_uint), &n), "clSetKernelArg addBlocks", __LINE__);
  check(clEnqueueNDRangeKernel(OpenCL::clCommandQueue.value(), gpu.addBlocks, 1, nullptr, &global, &group, 0, nullptr,
                               nullptr),
        "clEnqueueNDRangeKernel addBlocks", __LINE__);
}

}  // namespace

std::vector<double3> trianglesOfLewinerIsosurface(std::span<const float> field, uint3 gridSize, double isoValue,
                                                  std::vector<double3> *gradients)
{
  const std::size_t nx = gridSize.x;
  const std::size_t ny = gridSize.y;
  const std::size_t nz = gridSize.z;
  const std::size_t nVoxels = nx * ny * nz;
  // the device kernels index the grid with a 32-bit int
  if (nVoxels > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
  {
    throw std::runtime_error(
        std::format("LewinerIsosurface: a grid of {} voxels is more than the device kernels can index ({})\n", nVoxels,
                    std::numeric_limits<std::int32_t>::max()));
  }
  if (field.size() < nVoxels)
  {
    throw std::runtime_error(std::format(
        "LewinerIsosurface: the field has {} values, too few for a {} x {} x {} grid\n", field.size(), nx, ny, nz));
  }
  if (nVoxels == 0)
  {
    if (gradients != nullptr) gradients->clear();
    return {};
  }

  // one set of kernels, whose arguments are set call by call: one surface at a time
  static std::mutex oneAtATime;
  std::lock_guard<std::mutex> lock(oneAtATime);

  LewinerGpu &gpu = device();
  const std::size_t nCubes = nVoxels;
  const cl_uint nCubesU = static_cast<cl_uint>(nCubes);
  const cl_int cnx = static_cast<cl_int>(nx);
  const cl_int cny = static_cast<cl_int>(ny);
  const cl_int cnz = static_cast<cl_int>(nz);
  const cl_float iso = static_cast<cl_float>(isoValue);

  std::size_t maxGroup = 256;
  check(clGetKernelWorkGroupInfo(gpu.classify, OpenCL::clDeviceId.value(), CL_KERNEL_WORK_GROUP_SIZE,
                                 sizeof(std::size_t), &maxGroup, nullptr),
        "clGetKernelWorkGroupInfo classify", __LINE__);
  // The emitting kernel runs over the same range in the same groups and is the heavier of the two: a device
  // that allows it a smaller group than the classifier refused the classifier's (CL_INVALID_WORK_GROUP_SIZE).
  std::size_t maxEmitGroup = maxGroup;
  check(clGetKernelWorkGroupInfo(gpu.emit, OpenCL::clDeviceId.value(), CL_KERNEL_WORK_GROUP_SIZE,
                                 sizeof(std::size_t), &maxEmitGroup, nullptr),
        "clGetKernelWorkGroupInfo emit", __LINE__);
  maxGroup = std::max<std::size_t>(std::min(maxGroup, maxEmitGroup), 1);
  std::size_t group = std::min(maxGroup, std::size_t{256});
  std::size_t global = ((nCubes + group - 1) / group) * group;

  // what is made on the device below is released on leaving, by a return or a throw (it was released
  // by hand at the end only, and an error on the way left it on the device)
  OpenCL::Handles made;
  cl_mem fieldBuf = made.keep(buffer(CL_MEM_READ_ONLY, nVoxels * sizeof(cl_float), field.data()));
  cl_mem counts = made.keep(buffer(CL_MEM_READ_WRITE, global * sizeof(cl_uint), nullptr));
  cl_mem offsets = made.keep(buffer(CL_MEM_READ_WRITE, global * sizeof(cl_uint), nullptr));

  check(clSetKernelArg(gpu.classify, 0, sizeof(cl_mem), &fieldBuf), "clSetKernelArg classify", __LINE__);
  check(clSetKernelArg(gpu.classify, 1, sizeof(cl_mem), &counts), "clSetKernelArg classify", __LINE__);
  check(clSetKernelArg(gpu.classify, 2, sizeof(cl_int), &cnx), "clSetKernelArg classify", __LINE__);
  check(clSetKernelArg(gpu.classify, 3, sizeof(cl_int), &cny), "clSetKernelArg classify", __LINE__);
  check(clSetKernelArg(gpu.classify, 4, sizeof(cl_int), &cnz), "clSetKernelArg classify", __LINE__);
  check(clSetKernelArg(gpu.classify, 5, sizeof(cl_float), &iso), "clSetKernelArg classify", __LINE__);
  check(clSetKernelArg(gpu.classify, 6, sizeof(cl_uint), &nCubesU), "clSetKernelArg classify", __LINE__);
  check(clEnqueueNDRangeKernel(OpenCL::clCommandQueue.value(), gpu.classify, 1, nullptr, &global, &group, 0, nullptr,
                               nullptr),
        "clEnqueueNDRangeKernel classify", __LINE__);

  cl_uint total = 0;
  exclusiveScan(gpu, counts, offsets, nCubes, total);
  if (total == 0)
  {
    if (gradients != nullptr) gradients->clear();
    return {};
  }

  cl_mem vertices =
      made.keep(buffer(CL_MEM_WRITE_ONLY, static_cast<std::size_t>(total) * 6 * sizeof(cl_float4), nullptr));
  check(clSetKernelArg(gpu.emit, 0, sizeof(cl_mem), &fieldBuf), "clSetKernelArg emit", __LINE__);
  check(clSetKernelArg(gpu.emit, 1, sizeof(cl_mem), &offsets), "clSetKernelArg emit", __LINE__);
  check(clSetKernelArg(gpu.emit, 2, sizeof(cl_mem), &vertices), "clSetKernelArg emit", __LINE__);
  check(clSetKernelArg(gpu.emit, 3, sizeof(cl_int), &cnx), "clSetKernelArg emit", __LINE__);
  check(clSetKernelArg(gpu.emit, 4, sizeof(cl_int), &cny), "clSetKernelArg emit", __LINE__);
  check(clSetKernelArg(gpu.emit, 5, sizeof(cl_int), &cnz), "clSetKernelArg emit", __LINE__);
  check(clSetKernelArg(gpu.emit, 6, sizeof(cl_float), &iso), "clSetKernelArg emit", __LINE__);
  check(clSetKernelArg(gpu.emit, 7, sizeof(cl_uint), &nCubesU), "clSetKernelArg emit", __LINE__);
  check(clEnqueueNDRangeKernel(OpenCL::clCommandQueue.value(), gpu.emit, 1, nullptr, &global, &group, 0, nullptr,
                               nullptr),
        "clEnqueueNDRangeKernel emit", __LINE__);

  std::vector<float> packed(static_cast<std::size_t>(total) * 6 * 4);
  OpenCL::readBuffer(vertices, packed.size() * sizeof(float), packed.data());


  std::vector<double3> corners;
  corners.reserve(3 * static_cast<std::size_t>(total));
  if (gradients != nullptr)
  {
    gradients->clear();
    gradients->reserve(3 * static_cast<std::size_t>(total));
  }

  for (std::size_t t = 0; t < static_cast<std::size_t>(total); ++t)
  {
    for (std::size_t v = 0; v < 3; ++v)
    {
      const std::size_t base = (t * 6 + v * 2) * 4;
      corners.emplace_back(static_cast<double>(packed[base]), static_cast<double>(packed[base + 1]),
                           static_cast<double>(packed[base + 2]));
      if (gradients != nullptr)
      {
        gradients->emplace_back(static_cast<double>(packed[base + 4]), static_cast<double>(packed[base + 5]),
                                static_cast<double>(packed[base + 6]));
      }
    }
  }
  return corners;
}
