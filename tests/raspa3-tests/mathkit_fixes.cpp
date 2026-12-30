#include <gtest/gtest.h>

import std;

#if !(defined(__has_include) && __has_include(<mdspan>))
import mdspan;
#endif
import bool3;
import int128;
import double3;
import float3;
import double4;
import float4;
import double3x3;
import double4x4;
import int3x3;
import matrix;
import simd_quatd;
import ring;
import ringmatrix;
import cubic;
import polint;
import randomnumbers;
import marching_cubes;
import special_functions;
import finite_value;
import entity_hessian_layout;
import symmetric_matrix_layout;

TEST(MATHKIT_FIXES, normalise_divides_by_the_four_dimensional_length)
{
  double4 d(1.0, 2.0, 2.0, 4.0);
  d.normalise();
  EXPECT_NEAR(d.x * d.x + d.y * d.y + d.z * d.z + d.w * d.w, 1.0, 1e-12);
  EXPECT_NEAR(d.x, 0.2, 1e-12);

  float4 f(1.0f, 2.0f, 2.0f, 4.0f);
  f.normalise();
  EXPECT_NEAR(f.x * f.x + f.y * f.y + f.z * f.z + f.w * f.w, 1.0f, 1e-6f);
}

TEST(MATHKIT_FIXES, float4_subtraction_subtracts_every_component)
{
  float4 a(5.0f, 6.0f, 7.0f, 8.0f);
  a -= float4(1.0f, 2.0f, 3.0f, 4.0f);
  EXPECT_EQ(a.w, 4.0f);
  EXPECT_EQ(a.x, 4.0f);
}

TEST(MATHKIT_FIXES, double4x4_transpose_swaps_every_element)
{
  double4x4 m(11.0, 21.0, 31.0, 41.0, 12.0, 22.0, 32.0, 42.0, 13.0, 23.0, 33.0, 43.0, 14.0, 24.0, 34.0, 44.0);
  const double4x4 t = m.transpose();
  EXPECT_EQ(t.m32, 23.0);
  EXPECT_EQ(t.m23, 32.0);
  EXPECT_EQ(t.m42, 24.0);
  EXPECT_EQ(t.m24, 42.0);
}

TEST(MATHKIT_FIXES, symmetric_eigen_system_pairs_each_eigenvalue_with_its_eigenvector)
{
  double3x3 tensor(double3(4.0, 1.0, 0.5), double3(1.0, 3.0, 0.2), double3(0.5, 0.2, 1.0));
  double3 eigenvalues{};
  double3x3 eigenvectors{};
  double3x3 copy = tensor;
  copy.EigenSystemSymmetric(eigenvalues, eigenvectors);

  EXPECT_NEAR(eigenvectors.determinant(), 1.0, 1e-12);
  for (std::size_t i = 0; i < 3; ++i)
  {
    const double3 v = eigenvectors[i];
    const double3 Av = tensor * v;
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
      EXPECT_NEAR(Av[axis], eigenvalues[i] * v[axis], 1e-10) << "eigenpair " << i;
    }
  }
}

TEST(MATHKIT_FIXES, euler_angles_return_the_attitude_angle)
{
  // a rotation by 0.6 about z: the attitude (second) angle is 0.6
  const double angle = 0.6;
  simd_quatd q(0.0, 0.0, std::sin(0.5 * angle), std::cos(0.5 * angle));
  EXPECT_NEAR(q.EulerAngles().y, angle, 1e-12);
}

TEST(MATHKIT_FIXES, zero_vector_and_zero_quaternion_normalize_to_zero_instead_of_nan)
{
  const double3 v = double3::normalize(double3(0.0, 0.0, 0.0));
  EXPECT_EQ(v.x, 0.0);
  EXPECT_EQ(v.y, 0.0);
  EXPECT_EQ(v.z, 0.0);
  const double3 unit = double3::normalize(double3(0.0, 3.0, 4.0));
  EXPECT_NEAR(unit.y, 0.6, 1e-15);
  EXPECT_NEAR(unit.z, 0.8, 1e-15);

  const simd_quatd q = simd_quatd(0.0, 0.0, 0.0, 0.0).normalized();
  for (std::size_t i = 0; i < 4; ++i) EXPECT_EQ(q.v[i], 0.0) << "component " << i;
  const simd_quatd u = simd_quatd(0.0, 3.0, 0.0, 4.0).normalized();
  EXPECT_NEAR(u.iy, 0.6, 1e-15);
  EXPECT_NEAR(u.r, 0.8, 1e-15);

  // the Euler angles of the zero quaternion were asin(0 / 0)
  const double3 angles = simd_quatd().EulerAngles();
  EXPECT_EQ(angles.x, 0.0);
  EXPECT_EQ(angles.y, 0.0);
  EXPECT_EQ(angles.z, 0.0);
}

TEST(MATHKIT_FIXES, quaternion_inverse_of_a_non_unit_quaternion_gives_the_identity_product)
{
  // the inverse used to be the conjugate, which is the inverse only for a unit quaternion
  const simd_quatd q(1.0, -2.0, 3.0, 4.0);
  for (const simd_quatd& product : {q * q.inverse(), q.inverse() * q})
  {
    EXPECT_NEAR(product.ix, 0.0, 1e-14);
    EXPECT_NEAR(product.iy, 0.0, 1e-14);
    EXPECT_NEAR(product.iz, 0.0, 1e-14);
    EXPECT_NEAR(product.r, 1.0, 1e-14);
  }
  // a unit quaternion keeps its conjugate as inverse
  const simd_quatd unit = q.normalized();
  const simd_quatd inverse = unit.inverse();
  EXPECT_NEAR(inverse.ix, -unit.ix, 1e-15);
  EXPECT_NEAR(inverse.iy, -unit.iy, 1e-15);
  EXPECT_NEAR(inverse.iz, -unit.iz, 1e-15);
  EXPECT_NEAR(inverse.r, unit.r, 1e-15);
}

TEST(MATHKIT_FIXES, member_and_static_fract_agree_bit_for_bit)
{
  // the member delegates to the static form; both land in [0, 1) for values near integers and half-integers
  for (int k = -50; k <= 50; ++k)
  {
    for (double offset : {0.0, 1e-17, -1e-17, 1e-12, -1e-12, 0.25, 0.5, 0.5 + 1e-16, 0.5 - 1e-16, 0.75, 0.999999})
    {
      const double3 v(k + offset, -(k + offset) * 1e3, (k + offset) * 1e-3);
      const double3 member = v.fract();
      const double3 fixed = double3::fract(v);
      EXPECT_EQ(member.x, fixed.x) << v.x;
      EXPECT_EQ(member.y, fixed.y) << v.y;
      EXPECT_EQ(member.z, fixed.z) << v.z;
      for (double f : {member.x, member.y, member.z})
      {
        EXPECT_GE(f, 0.0) << v.x;
        EXPECT_LT(f, 1.0) << v.x;
      }
    }
  }
  EXPECT_EQ(double3(-0.25, -5e-17, 3.0).fract(), double3(0.75, 0.0, 0.0));

  const float3 f = float3(-0.25f, -1e-9f, 3.75f).fract();
  EXPECT_EQ(f.x, 0.75f);
  EXPECT_EQ(f.y, 0.0f);
  EXPECT_EQ(f.z, 0.75f);
}

TEST(MATHKIT_FIXES, cubic_returns_a_double_root_twice)
{
  // (x - 1)^2 (x + 2) = x^3 - 3x + 2: discriminant exactly zero
  double coefficients[4] = {2.0, -3.0, 0.0, 1.0};
  double roots[3] = {0.0, 0.0, 0.0};
  int numberOfRoots = 0;
  cubic(coefficients, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 3);
  EXPECT_NEAR(roots[0], -2.0, 1e-12);
  EXPECT_NEAR(roots[1], 1.0, 1e-12);
  EXPECT_NEAR(roots[2], 1.0, 1e-12);
}

TEST(MATHKIT_FIXES, cubic_newton_step_leaves_a_double_root_in_place)
{
  // (x - 5)^2 (x - 2) = x^3 - 12x^2 + 45x - 50: the trigonometric form lands a few ulps from the double root,
  // where the derivative is rounding noise; the Newton step used to jump that root from 5 to 7
  double coefficients[4] = {-50.0, 45.0, -12.0, 1.0};
  double roots[3] = {0.0, 0.0, 0.0};
  int numberOfRoots = 0;
  cubic(coefficients, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 3);
  EXPECT_NEAR(roots[0], 2.0, 1e-12);
  EXPECT_NEAR(roots[1], 5.0, 1e-12);
  EXPECT_NEAR(roots[2], 5.0, 1e-12);
  EXPECT_LE(roots[0], roots[1]);
  EXPECT_LE(roots[1], roots[2]);
}

TEST(MATHKIT_FIXES, cubic_finds_a_double_root_whose_discriminant_rounds_positive)
{
  // (x - 3)^2 (x + 1) = x^3 - 5x^2 + 3x + 9: A[2] / 3 rounds, the discriminant comes out +1e-14 and the
  // solver used to return the single root -1
  double coefficients[4] = {9.0, 3.0, -5.0, 1.0};
  double roots[3] = {0.0, 0.0, 0.0};
  int numberOfRoots = 0;
  cubic(coefficients, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 3);
  EXPECT_NEAR(roots[0], -1.0, 1e-12);
  EXPECT_NEAR(roots[1], 3.0, 1e-12);
  EXPECT_NEAR(roots[2], 3.0, 1e-12);
}

TEST(MATHKIT_FIXES, cubic_returns_a_triple_root_three_times)
{
  // (x - 1)^3 and (3x - 1)^3, the latter with non-dyadic root and rounded intermediates
  double dyadic[4] = {-1.0, 3.0, -3.0, 1.0};
  double roots[3] = {0.0, 0.0, 0.0};
  int numberOfRoots = 0;
  cubic(dyadic, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 3);
  for (std::size_t i = 0; i < 3; ++i) EXPECT_DOUBLE_EQ(roots[i], 1.0) << "root " << i;

  double nonDyadic[4] = {-1.0, 9.0, -27.0, 27.0};
  cubic(nonDyadic, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 3);
  for (std::size_t i = 0; i < 3; ++i) EXPECT_NEAR(roots[i], 1.0 / 3.0, 1e-15) << "root " << i;
}

// Roots more than a hundred orders of magnitude apart: on the scale of the largest one the constant term is below
// the smallest normal number, and the smallest root was lost with it.
TEST(MATHKIT_FIXES, cubic_keeps_the_small_roots_next_to_a_very_large_one)
{
  // (x + 1e120) (x + 1) (x + 1e-120), whose smallest root came out as zero
  double separated[4] = {1.0, 1.0e120, 1.0e120, 1.0};
  double roots[3] = {0.0, 0.0, 0.0};
  int numberOfRoots = 0;
  cubic(separated, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 3);
  EXPECT_NEAR(roots[0] / -1.0e120, 1.0, 1.0e-12);
  EXPECT_NEAR(roots[1], -1.0, 1.0e-12);
  EXPECT_NEAR(roots[2] / -1.0e-120, 1.0, 1.0e-12);

  // (x + 1e120) (x + 1e-120)^2, whose double root came out as zero and twice its value
  double doubleRoot[4] = {1.0e-120, 2.0, 1.0e120, 1.0};
  cubic(doubleRoot, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 3);
  EXPECT_NEAR(roots[0] / -1.0e120, 1.0, 1.0e-12);
  EXPECT_NEAR(roots[1] / -1.0e-120, 1.0, 1.0e-6);
  EXPECT_NEAR(roots[2] / -1.0e-120, 1.0, 1.0e-6);

  // (x + 1e165) (x + 1e-165)^2: the constant term over the largest root is below the smallest normal number too
  double furtherApart[4] = {1.0e-165, 2.0, 1.0e165, 1.0};
  cubic(furtherApart, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 3);
  EXPECT_NEAR(roots[0] / -1.0e165, 1.0, 1.0e-12);
  EXPECT_NEAR(roots[1] / -1.0e-165, 1.0, 1.0e-6);
  EXPECT_NEAR(roots[2] / -1.0e-165, 1.0, 1.0e-6);

  // 1e-200 (x + 1e120) (x + 1) (x + 1e-120): coefficients that are all small
  double smallCoefficients[4] = {1.0e-200, 1.0e-80, 1.0e-80, 1.0e-200};
  cubic(smallCoefficients, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 3);
  EXPECT_NEAR(roots[0] / -1.0e120, 1.0, 1.0e-12);
  EXPECT_NEAR(roots[1], -1.0, 1.0e-12);
  EXPECT_NEAR(roots[2] / -1.0e-120, 1.0, 1.0e-12);

  // 1e-250 (x + 1e250) (x + 1e75)^2: a large constant term and a small leading coefficient
  double smallLeading[4] = {1.0e150, 2.0e75, 1.0, 1.0e-250};
  cubic(smallLeading, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 3);
  EXPECT_NEAR(roots[0] / -1.0e250, 1.0, 1.0e-12);
  EXPECT_NEAR(roots[1] / -1.0e75, 1.0, 1.0e-6);
  EXPECT_NEAR(roots[2] / -1.0e75, 1.0, 1.0e-6);

  // (x - 1e120) (x^2 + x + 1): one real root, the pair is complex
  double complexPair[4] = {-1.0e120, -1.0e120, -1.0e120, 1.0};
  cubic(complexPair, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 1);
  EXPECT_NEAR(roots[0] / 1.0e120, 1.0, 1.0e-12);

  // (x^2 + 1e150 x + 1e300) (x + 1e-160): the real root is the small one
  double smallReal[4] = {1.0e140, 1.0e300, 1.0e150, 1.0};
  cubic(smallReal, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 1);
  EXPECT_NEAR(roots[0] / -1.0e-160, 1.0, 1.0e-12);

  // x^2 + 1e165 x + 1, whose smaller root came out as zero
  double quadratic[4] = {1.0, 1.0e165, 1.0, 0.0};
  cubic(quadratic, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 2);
  EXPECT_NEAR(roots[0] / -1.0e165, 1.0, 1.0e-12);
  EXPECT_NEAR(roots[1] / -1.0e-165, 1.0, 1.0e-12);
}

TEST(MATHKIT_FIXES, cubic_keeps_three_distinct_and_single_real_roots)
{
  // (x + 2)(x - 1)(x - 4) = x^3 - 3x^2 - 6x + 8
  double distinct[4] = {8.0, -6.0, -3.0, 1.0};
  double roots[3] = {0.0, 0.0, 0.0};
  int numberOfRoots = 0;
  cubic(distinct, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 3);
  EXPECT_NEAR(roots[0], -2.0, 1e-12);
  EXPECT_NEAR(roots[1], 1.0, 1e-12);
  EXPECT_NEAR(roots[2], 4.0, 1e-12);

  // (x - 2)(x^2 + 1) = x^3 - 2x^2 + x - 2: one real root
  double single[4] = {-2.0, 1.0, -2.0, 1.0};
  cubic(single, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 1);
  EXPECT_NEAR(roots[0], 2.0, 1e-12);
}

TEST(MATHKIT_FIXES, random_vector_on_cone_redraws_a_direction_parallel_to_the_axis)
{
  // the axis is the unit vector the seeded generator draws first, so the sampler's first draw is exactly
  // (anti)parallel to it and its perpendicular component vanishes; it used to return +-axis
  for (const double sign : {1.0, -1.0})
  {
    RandomNumber draw(7);
    const double3 axis = sign * draw.randomVectorOnUnitSphere();
    RandomNumber random(7);
    const double angle = 0.4;
    const double3 w = random.randomVectorOnCone(axis, angle);
    EXPECT_NEAR(double3::angle(axis, w), angle, 1e-10) << "sign " << sign;
    EXPECT_NEAR(w.length(), 1.0, 1e-12) << "sign " << sign;
  }
}

TEST(MATHKIT_FIXES, marching_cubes_degenerate_interior_test_keeps_the_vertices_finite)
{
  // a single cube with opposite corners 0 and 6 positive (case 4) whose interior-test quadratic has a == b == 0,
  // so the stationary point -b / (2a) is NaN; the components stay separated: two triangles
  MarchingCubes cubes(2, 2, 2);
  cubes.init_all();
  const double corner[8] = {1.0, -1.0, -1.0, -3.0, -1.0, -3.0, 1.0, -1.0};
  for (std::size_t p = 0; p < 8; ++p)
  {
    cubes.set_data(corner[p], (p ^ (p >> 1)) & 1, (p >> 1) & 1, p >> 2);
  }
  cubes.run(0.0);
  EXPECT_EQ(cubes.ntrigs(), 2uz);
  ASSERT_GT(cubes.nverts(), 0uz);
  for (std::size_t v = 0; v < cubes.nverts(); ++v)
  {
    const Vertex& vertex = cubes.vertices()[v];
    EXPECT_TRUE(std::isfinite(vertex.x) && std::isfinite(vertex.y) && std::isfinite(vertex.z)) << "vertex " << v;
    EXPECT_TRUE(std::isfinite(vertex.nx) && std::isfinite(vertex.ny) && std::isfinite(vertex.nz)) << "vertex " << v;
  }
}

TEST(MATHKIT_FIXES, marching_cubes_periodic_single_plane_has_a_finite_gradient)
{
  // a periodic grid of one plane along x: its gradient along x used to take a remainder modulo zero; the field
  // changes sign along y, so the intersection pass evaluates gradients at every point of the plane
  MarchingCubes cubes(1, 4, 4);
  cubes.init_all();
  cubes.set_periodic(true);
  for (std::size_t k = 0; k < 4; ++k)
    for (std::size_t j = 0; j < 4; ++j) cubes.set_data(static_cast<double>(j) - 1.5, 0, j, k);
  cubes.run(0.0);
  ASSERT_GT(cubes.nverts(), 0uz);
  for (std::size_t v = 0; v < cubes.nverts(); ++v)
  {
    const Vertex& vertex = cubes.vertices()[v];
    EXPECT_TRUE(std::isfinite(vertex.x) && std::isfinite(vertex.y) && std::isfinite(vertex.z)) << "vertex " << v;
    EXPECT_TRUE(std::isfinite(vertex.nx) && std::isfinite(vertex.ny) && std::isfinite(vertex.nz)) << "vertex " << v;
    EXPECT_NEAR(vertex.ny, 1.0, 1e-12) << "vertex " << v;
  }
}

TEST(MATHKIT_FIXES, hypergeometric_series_sums_to_machine_precision)
{
  // 2F1(1, 1; 2; x) = -log(1 - x) / x: the old absolute tolerance of 1e-3 stopped after a few terms
  EXPECT_NEAR(hypergeometric(1.0, 1.0, 2.0, 0.3), -std::log(0.7) / 0.3, 1e-14);
  // a first term below 1e-3 with a slowly decaying tail: (1 - x)^(-a) with a = 0.001, x = 0.9
  EXPECT_NEAR(hypergeometric(0.001, 1.0, 1.0, 0.9), std::pow(0.1, -0.001), 1e-14);
  // terminating series: 2F1(-2, 1; 1; x) = (1 - x)^2
  EXPECT_NEAR(hypergeometric(-2.0, 1.0, 1.0, 0.4), 0.36, 1e-15);
  EXPECT_EQ(hypergeometric(0.0, 5.0, 2.0, 0.9), 1.0);
}

TEST(MATHKIT_FIXES, hypergeometric_2F1_at_unit_argument_follows_gauss)
{
  // Gauss: Gamma(c) Gamma(c-a-b) / (Gamma(c-a) Gamma(c-b)) for c - a - b > 0; the recurrence divided by z - 1
  EXPECT_NEAR(hypergeometric2F1(1.0, 1.0, 3.0, 1.0), 2.0, 1e-14);
  EXPECT_NEAR(hypergeometric2F1(0.5, 0.5, 2.0, 1.0), 4.0 / std::numbers::pi, 1e-14);
  // terminating series are finite for any c - a - b: 2F1(-1, 3; 2; z) = 1 - 1.5 z and 2F1(-2, 1; 1; z) = (1 - z)^2
  EXPECT_NEAR(hypergeometric2F1(-1.0, 3.0, 2.0, 1.0), -0.5, 1e-15);
  EXPECT_EQ(hypergeometric2F1(-2.0, 1.0, 1.0, 1.0), 0.0);
  // unbounded for c - a - b <= 0: -log(1 - z) / z and (1 - z)^(-1/2)
  EXPECT_EQ(hypergeometric2F1(1.0, 1.0, 2.0, 1.0), std::numeric_limits<double>::infinity());
  EXPECT_EQ(hypergeometric2F1(0.5, 0.5, 0.5, 1.0), std::numeric_limits<double>::infinity());
  // the recurrence itself, below and above the series switch at |z| = 1/2
  EXPECT_NEAR(hypergeometric2F1(1.0, 1.0, 2.0, 0.3), -std::log(0.7) / 0.3, 1e-14);
  EXPECT_NEAR(hypergeometric2F1(1.0, 1.0, 2.0, 0.75), -std::log(0.25) / 0.75, 1e-14);
  EXPECT_NEAR(hypergeometric2F1(1.0, 1.0, 2.0, -3.0), std::log(4.0) / 3.0, 1e-14);
}

TEST(MATHKIT_FIXES, entity_hessian_layout_reports_its_row_major_properties)
{
  // the mapping lacked the LayoutMapping observers; row-major storage is unique, exhaustive and strided
  using extents = std::dextents<std::size_t, 2>;
  const layout_entity_hessian::mapping<extents> mapping(extents(3, 3));
  EXPECT_EQ(mapping.required_span_size(), 9uz);
  EXPECT_EQ(mapping(1, 2), 5uz);
  EXPECT_TRUE(mapping.is_always_unique());
  EXPECT_TRUE(mapping.is_always_exhaustive());
  EXPECT_TRUE(mapping.is_always_strided());
  EXPECT_TRUE(mapping.is_unique());
  EXPECT_TRUE(mapping.is_exhaustive());
  EXPECT_TRUE(mapping.is_strided());
  EXPECT_EQ(mapping.stride(0), 3uz);
  EXPECT_EQ(mapping.stride(1), 1uz);
  static_assert(std::is_same_v<layout_entity_hessian::mapping<extents>::layout_type, layout_entity_hessian>);

  std::vector<double> storage(mapping.required_span_size());
  std::mdspan<double, extents, layout_entity_hessian> hessian(storage.data(), extents(3, 3));
  hessian[2, 1] = 7.0;
  EXPECT_EQ(storage[7], 7.0);
  EXPECT_EQ((hessian[1, 2]), 0.0);
}

TEST(MATHKIT_FIXES, int3x3_from_a_value_is_diagonal)
{
  const int3x3 m(5);
  for (std::size_t i = 0; i < 9; ++i) EXPECT_EQ(m.m[i], (i % 4 == 0) ? 5 : 0) << "element " << i;
}

TEST(MATHKIT_FIXES, hermite_and_smith_normal_forms_transform_the_matrix)
{
  // a rank-deficient (rank one) and a full-rank matrix with more rows than the rank or equal to it
  for (const RingMatrix& input : {RingMatrix(3, 2, {{2, 4}, {1, 2}, {3, 6}}), RingMatrix(2, 2, {{2, 1}, {1, 3}}),
                                  RingMatrix(3, 3, {{2, 0, 1}, {4, 1, 3}, {6, 1, 4}})})
  {
    RingMatrix A = input;
    const auto [T, H, rankProfile] = A.HermiteNormalForm();
    const RingMatrix TA = T * input;
    for (std::size_t i = 0; i < input.rows(); ++i)
    {
      for (std::size_t j = 0; j < input.columns(); ++j)
      {
        EXPECT_EQ(TA(i, j), H(i, j)) << "Hermite: T A != H at " << i << " " << j;
      }
    }

    RingMatrix B = input;
    const auto [U, V, S] = B.SmithNormalForm();
    const RingMatrix UAV = U * input * V;
    for (std::size_t i = 0; i < input.rows(); ++i)
    {
      for (std::size_t j = 0; j < input.columns(); ++j)
      {
        EXPECT_EQ(UAV(i, j), S(i, j)) << "Smith: U A V != S at " << i << " " << j;
        if (i != j) EXPECT_EQ(S(i, j), 0) << "Smith form not diagonal at " << i << " " << j;
      }
    }
  }
}

// The transformation of the Hermite normal form is unimodular: an integer matrix of determinant +1 or -1, a change
// of basis of the lattice. T A = H alone does not say so (a row of T that belongs to a zero row of H can be replaced
// by any vector of the left null space, or scaled, and T A = H still holds): the extraction that left out the row
// of the border pivot and took the last row of the padded transformation instead gave such a T for most inputs.
TEST(MATHKIT_FIXES, hermite_normal_form_transformation_is_unimodular)
{
  // fraction-free (Bareiss) determinant in 128 bits
  const auto determinant = [](const RingMatrix& matrix)
  {
    const std::size_t n = matrix.rows();
    std::vector<int128> m(n * n);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n; ++j) m[i * n + j] = matrix(i, j);
    int128 previous = 1;
    int sign = 1;
    for (std::size_t k = 0; k + 1 < n; ++k)
    {
      if (m[k * n + k] == 0)
      {
        std::size_t swap = k + 1;
        while (swap < n && m[swap * n + k] == 0) ++swap;
        if (swap == n) return static_cast<long long>(0);
        for (std::size_t j = 0; j < n; ++j) std::swap(m[k * n + j], m[swap * n + j]);
        sign = -sign;
      }
      for (std::size_t i = k + 1; i < n; ++i)
        for (std::size_t j = k + 1; j < n; ++j)
          m[i * n + j] = (m[i * n + j] * m[k * n + k] - m[i * n + k] * m[k * n + j]) / previous;
      previous = m[k * n + k];
    }
    return static_cast<long long>(sign * m[n * n - 1]);
  };

  std::srand(23);
  std::vector<RingMatrix> inputs{RingMatrix(3, 2, {{2, 4}, {1, 2}, {3, 6}}), RingMatrix(3, 3, {{1, 2, 3}, {2, 4, 6}, {0, 0, 0}}),
                                 RingMatrix(2, 2, {{0, 0}, {0, 0}})};
  for (std::size_t trial = 0; trial < 300; ++trial)
  {
    inputs.push_back(RingMatrix::createRandomRingMatrix(3, 3, 4));
    inputs.push_back(RingMatrix::createRandomRingMatrix(9, 3, 3));
    inputs.push_back(RingMatrix::createRandomRingMatrix(3, 5, 3));
  }
  std::size_t notUnimodular = 0;
  for (const RingMatrix& input : inputs)
  {
    RingMatrix A = input;
    const auto [T, H, rankProfile] = A.HermiteNormalForm();
    ASSERT_EQ(T * input, H);
    const long long det = determinant(T);
    if (det != 1 && det != -1) ++notUnimodular;
  }
  EXPECT_EQ(notUnimodular, 0uz) << "of " << inputs.size() << " matrices";
}

TEST(MATHKIT_FIXES, random_ring_matrix_spans_both_signs)
{
  std::srand(7);
  const RingMatrix m = RingMatrix::createRandomRingMatrix(20, 20, 3);
  bool negative = false;
  bool positive = false;
  for (std::size_t i = 0; i < m.rows(); ++i)
  {
    for (std::size_t j = 0; j < m.columns(); ++j)
    {
      EXPECT_GE(m(i, j), -3);
      EXPECT_LE(m(i, j), 3);
      negative = negative || m(i, j) < 0;
      positive = positive || m(i, j) > 0;
    }
  }
  EXPECT_TRUE(negative);
  EXPECT_TRUE(positive);
}

TEST(MATHKIT_FIXES, smith_normal_form_of_random_matrices)
{
  std::srand(11);
  for (std::size_t trial = 0; trial < 50; ++trial)
  {
    const RingMatrix input = RingMatrix::createRandomRingMatrix(3, 3, 4);
    RingMatrix B = input;
    const auto [U, V, S] = B.SmithNormalForm();
    const RingMatrix UAV = U * input * V;
    for (std::size_t i = 0; i < 3; ++i)
    {
      for (std::size_t j = 0; j < 3; ++j)
      {
        EXPECT_EQ(UAV(i, j), S(i, j)) << "trial " << trial << ": U A V != S at " << i << " " << j;
        if (i != j) EXPECT_EQ(S(i, j), 0) << "trial " << trial << ": Smith form not diagonal at " << i << " " << j;
      }
    }
  }
}

TEST(MATHKIT_FIXES, ring_floor_division_and_modulo_round_down_and_accept_a_zero_divisor)
{
  EXPECT_EQ(Ring::floorDivision(7, 2), 3);
  EXPECT_EQ(Ring::floorDivision(-7, 2), -4);
  EXPECT_EQ(Ring::floorDivision(7, -2), -4);
  EXPECT_EQ(Ring::floorDivision(-7, -2), 3);
  EXPECT_EQ(Ring::floorDivision(-8, 2), -4);
  EXPECT_EQ(Ring::modulo(7, 2), 1);
  EXPECT_EQ(Ring::modulo(-7, 2), 1);
  // (the remainder is the least non-negative one for a divisor of either sign)
  EXPECT_EQ(Ring::modulo(7, -2), 1);
  EXPECT_EQ(Ring::modulo(-7, -2), 1);
  EXPECT_EQ(Ring::modulo(-8, 2), 0);

  // a zero divisor used to cast an infinite double to int; it gives 0, as divisionModulo does
  EXPECT_EQ(Ring::floorDivision(5, 0), 0);
  EXPECT_EQ(Ring::modulo(5, 0), 0);
  EXPECT_EQ(Ring::divisionModulo(5, 0), std::make_pair(0, 0));
}

TEST(MATHKIT_FIXES, ring_matrix_from_nested_data_drops_entries_beyond_its_size)
{
  // an extra column in the last row, and an extra row, used to index past the storage
  const RingMatrix extraColumn(2, 2, {{1, 2}, {3, 4, 5}});
  EXPECT_EQ(extraColumn, RingMatrix(2, 2, {{1, 2}, {3, 4}}));
  const RingMatrix extraRow(2, 2, {{1, 2}, {3, 4}, {5, 6}});
  EXPECT_EQ(extraRow, RingMatrix(2, 2, {{1, 2}, {3, 4}}));
}

TEST(MATHKIT_FIXES, hermite_and_smith_normal_forms_of_large_entries_keep_the_rank)
{
  // 65536 * 65536 wraps to 0 in int, so the rank test of the second column used to see a dependent column
  const RingMatrix input(2, 2, {{65536, 0}, {0, 65536}});
  RingMatrix A = input;
  const auto [T, H, rankProfile] = A.HermiteNormalForm();
  EXPECT_EQ(rankProfile, (std::vector<std::size_t>{0, 1}));
  EXPECT_EQ(T * input, H);
  EXPECT_EQ(H, input);

  RingMatrix B = input;
  const auto [U, V, D] = B.SmithNormalForm();
  EXPECT_EQ(U * input * V, D);
  EXPECT_EQ(D, input);
}

TEST(MATHKIT_FIXES, matrix_products_refuse_mismatched_shapes)
{
  // a 2 x 3 times a 2 x 2 used to read the right factor past its storage
  const Matrix wide(2, 3, 1.0);
  const Matrix square(2, 2, 1.0);
  const RingMatrix ringWide(2, 3, 1);
  const RingMatrix ringSquare(2, 2, 1);
  EXPECT_THROW(wide * square, std::invalid_argument);
  EXPECT_THROW(ringWide * ringSquare, std::invalid_argument);
  EXPECT_THROW(ringWide * square, std::invalid_argument);
  EXPECT_THROW(wide * ringSquare, std::invalid_argument);

  // matching shapes multiply: a 2 x 3 of ones times a 3 x 2 of twos is a 2 x 2 of sixes
  const Matrix tall(3, 2, 2.0);
  const RingMatrix ringTall(3, 2, 2);
  for (const Matrix& product : {wide * tall, ringWide * tall, wide * ringTall})
  {
    ASSERT_EQ(product.rows(), 2uz);
    ASSERT_EQ(product.columns(), 2uz);
    for (std::size_t i = 0; i < 2; ++i)
      for (std::size_t j = 0; j < 2; ++j) EXPECT_EQ(product(i, j), 6.0) << i << " " << j;
  }
  EXPECT_EQ(ringWide * ringTall, RingMatrix(2, 2, 6));
}

TEST(MATHKIT_FIXES, bool3_indices_are_its_components)
{
  const bool3 flags(true, false, true);
  EXPECT_TRUE(flags[0]);
  EXPECT_FALSE(flags[1]);
  EXPECT_TRUE(flags[2]);
  const bool3 cleared;
  EXPECT_FALSE(cleared.x || cleared.y || cleared.z);
  EXPECT_EQ(sizeof(bool3), 3uz);
}

TEST(MATHKIT_FIXES, matrix_inverse_inverts_and_refuses_singular_and_non_square_matrices)
{
  Matrix a(3, 3, 0.0);
  const double values[3][3] = {{4.0, 1.0, 2.0}, {1.0, 3.0, 0.5}, {2.0, 0.5, 5.0}};
  for (std::size_t i = 0; i < 3; ++i)
    for (std::size_t j = 0; j < 3; ++j) a(i, j) = values[i][j];
  Matrix inverse = a;
  ASSERT_TRUE(inverse.inverse());
  const Matrix product = a * inverse;
  for (std::size_t i = 0; i < 3; ++i)
    for (std::size_t j = 0; j < 3; ++j) EXPECT_NEAR(product(i, j), i == j ? 1.0 : 0.0, 1e-12);

  Matrix singular(2, 2, 1.0);
  EXPECT_FALSE(singular.inverse());

  Matrix nonSquare(2, 3, 1.0);
  EXPECT_FALSE(nonSquare.inverse());
}

TEST(MATHKIT_FIXES, cubic_linear_and_repeated_quadratic_roots)
{
  // 2 + 4 x = 0
  double linear[4] = {2.0, 4.0, 0.0, 0.0};
  double roots[3] = {0.0, 0.0, 0.0};
  int numberOfRoots = 0;
  cubic(linear, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 1);
  EXPECT_DOUBLE_EQ(roots[0], -0.5);

  // x^2 - 2 x + 1 = 0: the repeated root 1
  double quadratic[4] = {1.0, -2.0, 1.0, 0.0};
  cubic(quadratic, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 2);
  EXPECT_DOUBLE_EQ(roots[0], 1.0);
  EXPECT_DOUBLE_EQ(roots[1], 1.0);
}

// The categorical draw never picks a category without weight (a trailing zero-weight move was picked whenever the
// draw exceeded the rounded sum of the normalised weights), and weights without a positive sum have no
// distribution: they used to fill the table with NaN and hand std::upper_bound an unordered range.
TEST(MATHKIT_FIXES, categorical_distribution_skips_zero_weights_and_refuses_an_empty_total)
{
  RandomNumber random(std::size_t{17});
  const std::array<double, 9> weights{0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0};
  std::array<std::size_t, 9> counts{};
  for (std::size_t draw = 0; draw != 200000; ++draw) ++counts[random.categoricalDistribution(weights)];
  for (std::size_t i = 0; i != weights.size(); ++i)
  {
    if (weights[i] == 0.0)
      EXPECT_EQ(counts[i], 0uz) << "category " << i;
    else
      EXPECT_NEAR(static_cast<double>(counts[i]) / 200000.0, 1.0 / 6.0, 0.01) << "category " << i;
  }

  const std::array<double, 3> none{0.0, 0.0, 0.0};
  EXPECT_THROW(static_cast<void>(random.categoricalDistribution(none)), std::invalid_argument);
  EXPECT_THROW(static_cast<void>(random.categoricalDistribution(std::span<const double>{})), std::invalid_argument);
}

// Products and sums of entries are formed in 64 bits and refused when they leave the int range: they wrapped
// silently before, giving a wrong matrix.
TEST(MATHKIT_FIXES, ring_matrix_products_refuse_to_overflow)
{
  const RingMatrix large(1, 1, {{70000}});
  EXPECT_THROW(static_cast<void>(large * large), std::overflow_error);
  const RingMatrix fits(1, 1, {{40000}});
  EXPECT_EQ((fits * fits)(0, 0), 1600000000);
}

// A shifted cubic (x - x0)((x - x0)^2 + delta) with a tiny delta > 0 has a single real root: the near-zero
// discriminant took the double-root branch and its sqrt(-p) of a positive p (three NaN roots).
TEST(MATHKIT_FIXES, cubic_with_a_tiny_positive_p_has_one_real_root)
{
  const double delta = 1.0e-12;
  double coefficients[4] = {1.0 / 27.0 + delta / 3.0, 1.0 / 3.0 + delta, 1.0, 1.0};
  double roots[3]{};
  int numberOfRoots{};
  cubic(coefficients, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 1);
  EXPECT_NE(std::to_string(roots[0]), std::to_string(std::numeric_limits<double>::quiet_NaN()));
  // a near-triple root is determined to about the cube root of the rounding of the coefficients
  EXPECT_NEAR(roots[0], -1.0 / 3.0, 1e-5);
  const double x = roots[0];
  EXPECT_LT(std::abs(coefficients[0] + x * (coefficients[1] + x * (coefficients[2] + x * coefficients[3]))), 1e-15);
}

// 2F1 for |z| > 1/2 through Pfaff's transformation and the connection formula in 1 - z: Gosper's recurrence diverged
// for 2 sqrt(2) - 2 < z < 1 and z <= -4 (NaN at 2F1(1, 1; 2; 0.99)).
TEST(MATHKIT_FIXES, hypergeometric_2F1_converges_for_every_z_below_one)
{
  for (const double z : {0.6, 0.85, 0.9, 0.99, 0.999999, -0.7, -2.0, -4.0, -10.0, -1000.0})
  {
    // c - a - b = 0, 1 (logarithmic forms), -1 and non-integer
    EXPECT_NEAR(hypergeometric2F1(1.0, 1.0, 2.0, z) / (-std::log(1.0 - z) / z), 1.0, 1e-12) << z;
    EXPECT_NEAR(hypergeometric2F1(1.0, 1.0, 3.0, z) / (2.0 * (z + (1.0 - z) * std::log(1.0 - z)) / (z * z)), 1.0, 1e-12)
        << z;
    EXPECT_NEAR(hypergeometric2F1(1.0, 2.0, 2.0, z) * (1.0 - z), 1.0, 1e-12) << z;
    EXPECT_NEAR(hypergeometric2F1(0.3, 1.7, 1.7, z) / std::pow(1.0 - z, -0.3), 1.0, 1e-12) << z;
  }
  // against the power series where it still converges
  for (const double z : {0.55, 0.7, 0.85, -0.6, -0.9})
  {
    EXPECT_NEAR(hypergeometric2F1(0.3, -1.2, 2.9, z) / hypergeometric(0.3, -1.2, 2.9, z), 1.0, 1e-10) << z;
    EXPECT_NEAR(hypergeometric2F1(1.5, 2.5, 2.0, z) / hypergeometric(1.5, 2.5, 2.0, z), 1.0, 1e-10) << z;
  }
}

// A negative weight makes the running sums fall, which the search for the draw assumes they never do (it could step
// back past the first category); refused.
TEST(MATHKIT_FIXES, categorical_distribution_refuses_a_negative_weight)
{
  RandomNumber random(std::size_t{17});
  const std::array<double, 3> weights{1.0, -0.5, 1.0};
  EXPECT_THROW(static_cast<void>(random.categoricalDistribution(weights)), std::invalid_argument);
}

// The eigenvalues in ascending order for every matrix: a matrix whose eigenvectors came out as an improper
// orthogonal matrix had the last two swapped (about every other matrix), with the eigenvectors swapped along.
TEST(MATHKIT_FIXES, symmetric_eigensystem_is_ascending_and_a_rotation)
{
  RandomNumber random(std::size_t{29});
  for (std::size_t trial = 0; trial < 200; ++trial)
  {
    double3x3 matrix{};
    matrix.ax = random.uniform();
    matrix.by = 2.0 + random.uniform();
    matrix.cz = 4.0 + random.uniform();
    matrix.ay = matrix.bx = 0.3 * (random.uniform() - 0.5);
    matrix.az = matrix.cx = 0.3 * (random.uniform() - 0.5);
    matrix.bz = matrix.cy = 0.3 * (random.uniform() - 0.5);
    double3 eigenvalues{};
    double3x3 eigenvectors{};
    matrix.EigenSystemSymmetric(eigenvalues, eigenvectors);
    EXPECT_LE(eigenvalues.x, eigenvalues.y);
    EXPECT_LE(eigenvalues.y, eigenvalues.z);
    EXPECT_NEAR(eigenvectors.determinant(), 1.0, 1.0e-10);
    // each column is the eigenvector of the eigenvalue at its place
    const double3 v3 = eigenvectors * double3(0.0, 0.0, 1.0);
    EXPECT_NEAR((matrix * v3 - eigenvalues.z * v3).length(), 0.0, 1.0e-10);
  }
}

// A matrix with an entry that is not finite has no eigen system: neither the entries nor the status of LAPACK were
// looked at, and what LAPACK left in the arrays was returned.
TEST(MATHKIT_FIXES, the_symmetric_eigen_system_refuses_a_matrix_that_is_not_finite)
{
  // (from their bits: this file is compiled like the kits, with a compiler that holds every value to be finite)
  const double notANumber = std::bit_cast<double>(std::uint64_t{0x7FF8000000000000ull});
  const double infinite = std::bit_cast<double>(std::uint64_t{0x7FF0000000000000ull});
  for (const double broken : {notANumber, infinite, -infinite})
  {
    for (std::size_t entry = 0; entry < 9; ++entry)
    {
      double3x3 matrix(double3(4.0, 1.0, 0.5), double3(1.0, 3.0, 0.2), double3(0.5, 0.2, 1.0));
      matrix[entry / 3][entry % 3] = broken;
      double3 eigenvalues{};
      double3x3 eigenvectors{};
      EXPECT_THROW(matrix.EigenSystemSymmetric(eigenvalues, eigenvectors), std::runtime_error) << "entry " << entry;
    }
  }
}

// Of a matrix that is symmetric up to rounding (the two entries of a pair differ), the eigen system is that of its
// symmetric part: LAPACK read the upper triangle alone, so that the result followed one of the two entries.
TEST(MATHKIT_FIXES, the_symmetric_eigen_system_is_that_of_the_symmetric_part)
{
  double3x3 symmetric(double3(4.0, 1.0, 0.5), double3(1.0, 3.0, 0.2), double3(0.5, 0.2, 1.0));
  double3x3 skewed = symmetric;
  const double difference = 1.0e-3;
  skewed.ay += difference;
  skewed.bx -= difference;
  skewed.az -= 2.0 * difference;
  skewed.cx += 2.0 * difference;
  skewed.bz += 3.0 * difference;
  skewed.cy -= 3.0 * difference;

  double3 expected{}, eigenvalues{};
  double3x3 expectedVectors{}, eigenvectors{};
  symmetric.EigenSystemSymmetric(expected, expectedVectors);
  skewed.EigenSystemSymmetric(eigenvalues, eigenvectors);
  EXPECT_NEAR(eigenvalues.x, expected.x, 1.0e-12);
  EXPECT_NEAR(eigenvalues.y, expected.y, 1.0e-12);
  EXPECT_NEAR(eigenvalues.z, expected.z, 1.0e-12);
}

// The mean of an off-diagonal pair is formed of the halves: the sum of two finite entries near the largest number is
// an infinity, which was then passed to LAPACK past the test of the entries.
TEST(MATHKIT_FIXES, the_symmetric_eigen_system_of_entries_near_the_largest_number_stays_finite)
{
  const double large = 1.2e308;
  double3x3 matrix(double3(1.0, large, 0.0), double3(large, 2.0, 0.0), double3(0.0, 0.0, 3.0));
  double3 eigenvalues{};
  double3x3 eigenvectors{};
  matrix.EigenSystemSymmetric(eigenvalues, eigenvectors);
  // the eigenvalues of the block of the pair are 1.5 -+ large, and the third is 3
  EXPECT_TRUE(isFiniteValue(eigenvalues.x) && isFiniteValue(eigenvalues.y) && isFiniteValue(eigenvalues.z))
      << std::to_string(eigenvalues.x) << " " << std::to_string(eigenvalues.y) << " " << std::to_string(eigenvalues.z);
  EXPECT_NEAR(eigenvalues.x / large, -1.0, 1.0e-12);
  EXPECT_NEAR(eigenvalues.y, 3.0, 1.0e-9);
  EXPECT_NEAR(eigenvalues.z / large, 1.0, 1.0e-12);
}

// The zero quaternion (a default-constructed one) is no rotation: the identity, and not 0 / 0 in every entry.
TEST(MATHKIT_FIXES, the_zero_quaternion_is_the_identity_rotation)
{
  const double3x3 matrix(simd_quatd{});
  EXPECT_EQ(matrix.ax, 1.0);
  EXPECT_EQ(matrix.by, 1.0);
  EXPECT_EQ(matrix.cz, 1.0);
  EXPECT_EQ(matrix.ay, 0.0);
  EXPECT_EQ(matrix.cx, 0.0);
}

// A cubic with one real root far from the complex pair, and a quadratic with a tiny root: the roots that were the
// difference of two nearly equal numbers keep their relative precision.
TEST(MATHKIT_FIXES, cubic_and_quadratic_roots_keep_their_precision)
{
  // (x + 1e-6) (x^2 + x + 1): the real root -1e-6, a complex pair of modulus one
  double cubicCoefficients[4] = {1.0e-6, 1.0 + 1.0e-6, 1.0 + 1.0e-6, 1.0};
  double roots[3]{};
  int numberOfRoots = 0;
  cubic(cubicCoefficients, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 1);
  EXPECT_NEAR(roots[0] / -1.0e-6, 1.0, 1.0e-9);

  // x^2 + 1e8 x + 1: the roots -1e-8 and -1e8
  double quadraticCoefficients[4] = {1.0, 1.0e8, 1.0, 0.0};
  cubic(quadraticCoefficients, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 2);
  EXPECT_NEAR(roots[0] / -1.0e8, 1.0, 1.0e-12);
  EXPECT_NEAR(roots[1] / -1.0e-8, 1.0, 1.0e-9);
}

// The error estimate of the interpolation through a single point is zero; it was left unset.
TEST(MATHKIT_FIXES, polynomial_interpolation_through_one_point_has_no_error)
{
  double y = 0.0;
  double dy = 123.0;
  Interpolation::polint<1>({2.0}, {5.0}, 3.0, &y, &dy);
  EXPECT_EQ(y, 5.0);
  EXPECT_EQ(dy, 0.0);
}

// For z < 0 the series alternates; with large positive a and b its terms reach 1e14 before they fall, and the sum of
// 1.7e-10 came out as 0.025. Pfaff's transformation gives a series of positive terms.
TEST(MATHKIT_FIXES, hypergeometric_series_of_a_negative_argument_does_not_cancel)
{
  const double value = hypergeometric2F1(60.0, 60.0, 65.0, -0.5);
  EXPECT_NEAR(value, 1.71637e-10, 1.0e-14);
  // continuous across z = -1/2, where the transformation was already taken
  EXPECT_NEAR(hypergeometric2F1(60.0, 60.0, 65.0, -0.500001), value, 1.0e-3 * value);
  // and unchanged where the series was accurate
  EXPECT_NEAR(hypergeometric2F1(1.0, 1.0, 2.0, -0.5), std::log(1.5) / 0.5, 1.0e-13);
}

// The remainder is an int, but b times the quotient need not be.
TEST(MATHKIT_FIXES, division_modulo_forms_its_product_in_64_bits)
{
  const std::pair<int, int> result = Ring::divisionModulo(-1500000000, 1200000000);
  EXPECT_EQ(result.first, -2);
  EXPECT_EQ(result.second, 900000000);
  EXPECT_EQ(Ring::modulo(std::numeric_limits<int>::min(), 3), 1);
  EXPECT_EQ(Ring::divisionModulo(7, -2), std::make_pair(-3, 1));
  EXPECT_EQ(Ring::divisionModulo(-7, -2), std::make_pair(4, 1));
  // the smallest int by -1 is one past the largest: refused, where it was cut to the smallest int
  EXPECT_THROW((void)Ring::divisionModulo(std::numeric_limits<int>::min(), -1), std::overflow_error);
  EXPECT_EQ(Ring::divisionModulo(std::numeric_limits<int>::min(), 1),
            std::make_pair(std::numeric_limits<int>::min(), 0));
  EXPECT_EQ(Ring::divisionModulo(-7, 2), std::make_pair(-4, 1));
}

// With c at or below the larger of a and b the transformed series has a negative second parameter and was not
// taken: the direct, alternating series returned -120 for a value of 3.6e-12.
TEST(MATHKIT_FIXES, hypergeometric_series_of_a_negative_argument_with_a_small_c)
{
  const double value = hypergeometric2F1(60.0, 60.0, 55.5, -0.5);
  EXPECT_GT(value, 0.0);
  EXPECT_NEAR(value, hypergeometric2F1(60.0, 60.0, 55.5, -0.500001), 1.0e-3 * value);
  EXPECT_NEAR(value, 3.6288e-12, 1.0e-15);
}

// Gamma(c) overflows beyond c = 171.6 while the product with 1 / Gamma(c - a) is of order one.
TEST(MATHKIT_FIXES, hypergeometric_near_one_with_a_large_c_is_finite)
{
  // 2F1(1, 1; c; z) = sum_n n! z^n / (c)_n
  double reference = 0.0;
  double term = 1.0;
  for (int n = 0; n < 200; ++n)
  {
    reference += term;
    term *= static_cast<double>(n + 1) * 0.8 / (200.5 + static_cast<double>(n));
  }
  EXPECT_NEAR(hypergeometric2F1(1.0, 1.0, 200.5, 0.8), reference, 1.0e-10);
}

// The remainder of the smallest int by -1 and the Bezout products are formed in 64 bits.
TEST(MATHKIT_FIXES, greatest_common_divisors_of_the_smallest_int)
{
  const int smallest = std::numeric_limits<int>::min();
  EXPECT_EQ(Ring::greatestCommonDivisor(smallest, -1), 1);
  EXPECT_EQ(Ring::greatestCommonDivisor(smallest, 6), 2);
  EXPECT_THROW(Ring::greatestCommonDivisor(smallest, 0), std::overflow_error);
  const std::tuple<int, int, int> bezout = Ring::extendedGreatestCommonDivisor(1, smallest);
  EXPECT_EQ(std::get<0>(bezout), 1);
  EXPECT_EQ(static_cast<long long>(std::get<1>(bezout)) + static_cast<long long>(std::get<2>(bezout)) * smallest, 1);
  EXPECT_EQ(Ring::extendedGreatestCommonDivisor(12, 18), std::make_tuple(6, -1, 1));
}

// A default-built mapping of static extents has the stride of those extents (every row was row 0).
TEST(MATHKIT_FIXES, entity_hessian_layout_of_static_extents_has_their_stride)
{
  std::array<double, 9> buffer{};
  std::mdspan<double, std::extents<std::size_t, 3, 3>, layout_entity_hessian> hessian(buffer.data());
  EXPECT_EQ(hessian.mapping().required_span_size(), 9uz);
  hessian[1, 2] = 5.0;
  EXPECT_EQ(buffer[5], 5.0);
  EXPECT_EQ(buffer[2], 0.0);

  // extents that are not square stay inside their span
  const layout_entity_hessian::mapping<std::dextents<std::size_t, 2>> rectangular(std::dextents<std::size_t, 2>(2, 3));
  EXPECT_EQ(rectangular.required_span_size(), 6uz);
  EXPECT_EQ(rectangular(1, 2), 5uz);
}

// With c - a - b an integer the logarithmic form is taken, whose gamma functions (Gamma(c) with the 1 / m! of the
// sum) are beyond a double from c = 172 on while their product is not.
TEST(MATHKIT_FIXES, hypergeometric_near_one_with_a_large_integer_difference_is_finite)
{
  // 2F1(1, 1; c; z) = sum_n n! z^n / (c)_n
  double reference = 0.0;
  double term = 1.0;
  for (int n = 0; n < 400; ++n)
  {
    reference += term;
    term *= static_cast<double>(n + 1) * 0.8 / (200.0 + static_cast<double>(n));
  }
  EXPECT_NEAR(hypergeometric2F1(1.0, 1.0, 200.0, 0.8), reference, 1.0e-10);
  // Pfaff: 2F1(1, 199; 200; z) = (1 - z)^-1 2F1(1, 1; 200; z / (z - 1))
  EXPECT_NEAR(hypergeometric2F1(1.0, 199.0, 200.0, -4.0), 0.2 * reference, 1.0e-10);
}

// One negative and one large positive parameter at a negative argument: the transformation is taken with the
// positive one (the direct series alternates with terms far above its sum).
TEST(MATHKIT_FIXES, hypergeometric_of_a_negative_argument_with_one_negative_parameter)
{
  // 2F1(-1/2, 120; 1; z) = (1 - z)^-120 2F1(120, 3/2; 1; z / (z - 1)), a series of positive terms
  const auto reference = [](double z)
  {
    const double x = z / (z - 1.0);
    double sum = 0.0;
    double term = 1.0;
    for (int n = 0; n < 2000; ++n)
    {
      sum += term;
      term *= (120.0 + n) * (1.5 + n) / ((1.0 + n) * (1.0 + n)) * x;
    }
    return std::pow(1.0 - z, -120.0) * sum;
  };
  for (const double z : {-0.3, -0.5, -0.7, -3.0})
  {
    const double expected = reference(z);
    EXPECT_NEAR(hypergeometric2F1(-0.5, 120.0, 1.0, z), expected, 1.0e-9 * std::fabs(expected)) << z;
    EXPECT_NEAR(hypergeometric2F1(120.0, -0.5, 1.0, z), expected, 1.0e-9 * std::fabs(expected)) << z;
  }
}

// The quotient of the smallest int by -1 is not an int: refused, where the cast gave the smallest int back. The
// multipliers of the Hermite normal form are negated in 64 bits.
TEST(MATHKIT_FIXES, floor_division_of_the_smallest_int_and_its_hermite_normal_form)
{
  const int smallest = std::numeric_limits<int>::min();
  EXPECT_THROW(Ring::floorDivision(smallest, -1), std::overflow_error);
  EXPECT_EQ(Ring::floorDivision(smallest, 1), smallest);
  EXPECT_EQ(Ring::floorDivision(-7, 2), -4);

  // (an intermediate entry of this reduction is 2^31: refused, where the negation in 32 bits was undefined)
  RingMatrix A(2, 2, std::vector<std::vector<int>>{{1, smallest}, {0, -1}});
  EXPECT_THROW(A.HermiteNormalForm(), std::overflow_error);
  RingMatrix B(2, 2, std::vector<std::vector<int>>{{1, smallest + 1}, {0, -1}});
  const auto [T, H, rankProfile] = B.HermiteNormalForm();
  EXPECT_EQ(rankProfile.size(), 2uz);
  EXPECT_EQ(H(0, 0), 1);
  EXPECT_EQ(H(1, 1), 1);
  EXPECT_EQ(H(0, 1), 0);
}

// The members of a layout mapping, and a span that covers every index the extents allow.
TEST(MATHKIT_FIXES, symmetric_matrix_layout_is_a_layout_mapping)
{
  std::array<double, 6> buffer{};
  std::mdspan<double, std::extents<std::size_t, 3, 3>, layout_symmetric_matrix> matrix(buffer.data());
  EXPECT_EQ(matrix.mapping().required_span_size(), 6uz);
  matrix[2, 1] = 4.0;
  EXPECT_EQ((matrix[1, 2]), 4.0);
  EXPECT_EQ(buffer[4], 4.0);

  using Mapping = layout_symmetric_matrix::mapping<std::dextents<std::size_t, 2>>;
  EXPECT_TRUE(Mapping(std::dextents<std::size_t, 2>(3, 3)) == Mapping(std::dextents<std::size_t, 2>(3, 3)));
  EXPECT_FALSE(Mapping(std::dextents<std::size_t, 2>(3, 3)) == Mapping(std::dextents<std::size_t, 2>(4, 4)));
}

// The discriminant of a cubic is of the sixth power of its roots: taken unscaled it left the range of a double for
// roots beyond 1e51, and one NaN "root" was returned for a polynomial with three representable ones.
TEST(MATHKIT_FIXES, cubic_with_large_roots_keeps_its_three_roots)
{
  const double a = 1.0e55, b = 2.0e55, c = 3.0e55;
  double coefficients[4] = {-a * b * c, a * b + a * c + b * c, -(a + b + c), 1.0};
  double roots[3] = {0.0, 0.0, 0.0};
  int numberOfRoots = 0;
  cubic(coefficients, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 3);
  EXPECT_NEAR(roots[0] / a, 1.0, 1e-9);
  EXPECT_NEAR(roots[1] / b, 1.0, 1e-9);
  EXPECT_NEAR(roots[2] / c, 1.0, 1e-9);

  // one real root of that size
  double single[4] = {-a * a * a, 0.0, 0.0, 1.0};
  cubic(single, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 1);
  EXPECT_NEAR(roots[0] / a, 1.0, 1e-9);
}

// Two roots close together on the scale of the third: the discriminant of the depressed cubic, taken on the scale
// of the largest root, was rounding noise for a separation below about 1e-7 of that root. It was read as a double
// root at the mean of the two (x (x - 1) (x - 1e8) returned 0.5, 0.5, 1e8) or, by its sign, as three real roots
// where the cubic has one.
TEST(MATHKIT_FIXES, cubic_keeps_two_roots_that_are_close_on_the_scale_of_the_third)
{
  // x (x - 1) (x - 1e8) = x^3 - (1e8 + 1) x^2 + 1e8 x
  double integerRoots[4] = {0.0, 1.0e8, -(1.0e8 + 1.0), 1.0};
  double roots[3]{};
  int numberOfRoots = 0;
  cubic(integerRoots, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 3);
  EXPECT_NEAR(roots[0], 0.0, 1.0e-12);
  EXPECT_NEAR(roots[1], 1.0, 1.0e-12);
  EXPECT_NEAR(roots[2] / 1.0e8, 1.0, 1.0e-12);

  // the compressibilities of a cubic equation of state at low pressure: a vapour root at one, the liquid and the
  // middle root nine orders of magnitude below it
  const double liquid = 5.3e-10, middle = 3.1e-9, vapour = 1.0;
  double lowPressure[4] = {-liquid * middle * vapour, liquid * middle + liquid * vapour + middle * vapour,
                           -(liquid + middle + vapour), 1.0};
  cubic(lowPressure, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 3);
  EXPECT_NEAR(roots[0] / liquid, 1.0, 1.0e-6);
  EXPECT_NEAR(roots[1] / middle, 1.0, 1.0e-6);
  EXPECT_NEAR(roots[2] / vapour, 1.0, 1.0e-12);

  // (x - 1) ((x - 1e-9)^2 + 1e-18): one real root, the complex pair is not turned into two real ones
  double single[4] = {-2.0e-18, 2.0e-18 + 2.0e-9, -(1.0 + 2.0e-9), 1.0};
  cubic(single, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 1);
  EXPECT_NEAR(roots[0], 1.0, 1.0e-12);

  // roots beyond the cube root of the largest double, and a leading coefficient far from one
  const double a = 1.0e120, b = 2.0e120, c = 3.0e120, leading = 1.0e-150;
  double large[4] = {-leading * a * b * c, leading * (a * b + a * c + b * c), -leading * (a + b + c), leading};
  large[0] = -(leading * a) * b * c;
  large[1] = (leading * a) * b + (leading * a) * c + (leading * b) * c;
  cubic(large, roots, &numberOfRoots);
  ASSERT_EQ(numberOfRoots, 3);
  EXPECT_NEAR(roots[0] / a, 1.0, 1.0e-9);
  EXPECT_NEAR(roots[1] / b, 1.0, 1.0e-9);
  EXPECT_NEAR(roots[2] / c, 1.0, 1.0e-9);
}

// The poles of the Euler angles were taken from an attitude of 89.6 degrees on: an orientation within 0.36 degrees
// of a pole came back as the pole itself, with a bank of zero.
TEST(MATHKIT_FIXES, euler_angles_close_to_a_pole_are_not_snapped_to_it)
{
  const double toRadians = std::numbers::pi / 180.0;
  for (const double attitude : {89.7, 89.9, 89.99, -89.7, -89.99})
  {
    const double3 angles(0.3, attitude * toRadians, -0.2);
    simd_quatd q(angles);
    const double3 found = q.EulerAngles();
    EXPECT_NEAR(found.x, angles.x, 1.0e-8) << attitude;
    EXPECT_NEAR(found.y, angles.y, 1.0e-8) << attitude;
    EXPECT_NEAR(found.z, angles.z, 1.0e-8) << attitude;
  }
  // at the pole the heading and the bank are one angle, returned as the heading
  simd_quatd pole(double3(0.3, 0.5 * std::numbers::pi, 0.0));
  const double3 found = pole.EulerAngles();
  EXPECT_NEAR(found.y, 0.5 * std::numbers::pi, 1.0e-12);
  EXPECT_NEAR(found.x, 0.3, 1.0e-6);
  EXPECT_EQ(found.z, 0.0);
}

// A repeated root of a quadratic whose root is no binary fraction: the coefficients were divided by the first one, and
// the discriminant of the rounded quotients came out a few ulps below zero, without a root.
TEST(MATHKIT_FIXES, quadratic_keeps_a_repeated_root_and_the_range_of_its_coefficients)
{
  const auto solve = [](double c, double b, double a)
  {
    double coefficients[4] = {c, b, a, 0.0};
    double roots[3] = {0.0, 0.0, 0.0};
    int numberOfRoots = 0;
    cubic(coefficients, roots, &numberOfRoots);
    return std::vector<double>(roots, roots + numberOfRoots);
  };

  // (p x - q)^2, exact in doubles
  std::size_t missed = 0;
  for (int p = 1; p <= 60; ++p)
  {
    for (int q = -60; q <= 60; ++q)
    {
      const std::vector<double> roots =
          solve(static_cast<double>(q * q), -2.0 * static_cast<double>(p * q), static_cast<double>(p * p));
      const double root = static_cast<double>(q) / static_cast<double>(p);
      if (roots.size() != 2uz)
      {
        ++missed;
        continue;
      }
      EXPECT_NEAR(roots[0], root, 4.0e-16 * std::abs(root)) << p << " " << q;
      EXPECT_NEAR(roots[1], root, 4.0e-16 * std::abs(root)) << p << " " << q;
    }
  }
  EXPECT_EQ(missed, 0uz);

  // two roots, close together or far apart: (x - 1) (x - 1 - 2^-20), (x - 1e-9) (x - 1e9)
  const double close = 1.0 + std::ldexp(1.0, -20);
  const std::vector<double> pair = solve(close, -(1.0 + close), 1.0);
  ASSERT_EQ(pair.size(), 2uz);
  EXPECT_NEAR(pair[0], 1.0, 1.0e-15);
  EXPECT_NEAR(pair[1], close, 1.0e-15);
  const std::vector<double> apart = solve(1.0, -(1.0e9 + 1.0e-9), 1.0);
  ASSERT_EQ(apart.size(), 2uz);
  EXPECT_NEAR(apart[0], 1.0e-9, 1.0e-24);
  EXPECT_NEAR(apart[1], 1.0e9, 1.0e-6);

  // squares beyond the range of a double: (x - 2) (x - 3) with coefficients of 1e200 and 1e-200
  for (const double scale : {1.0e200, 1.0e-200, -1.0e200})
  {
    const std::vector<double> roots = solve(6.0 * scale, -5.0 * scale, scale);
    ASSERT_EQ(roots.size(), 2uz) << scale;
    EXPECT_NEAR(roots[0], 2.0, 1.0e-14) << scale;
    EXPECT_NEAR(roots[1], 3.0, 1.0e-14) << scale;
  }

  // no real root, however close: x^2 + 2^-60 and (x - 1)^2 + 2^-40
  EXPECT_TRUE(solve(std::ldexp(1.0, -60), 0.0, 1.0).empty());
  EXPECT_TRUE(solve(1.0 + std::ldexp(1.0, -40), -2.0, 1.0).empty());
}

// The rotation of one set of positions onto another needs two sets of one size: the second was read beyond its end.
TEST(MATHKIT_FIXES, the_rotation_of_a_set_of_positions_refuses_another_size)
{
  std::vector<double3> a{double3(1.0, 0.0, 0.0), double3(0.0, 1.0, 0.0), double3(0.0, 0.0, 2.0)};
  std::vector<double3> b{double3(1.0, 0.0, 0.0), double3(0.0, 1.0, 0.0)};
  const double3 origin(0.0, 0.0, 0.0);
  EXPECT_THROW(std::ignore = double3x3::computeRotationMatrix(origin, a, origin, b), std::invalid_argument);

  // a rotation is recovered, and a mirror image gives a rotation as well
  const double3x3 rotation = double3x3::buildRotationMatrix(simd_quatd::fromAxisAngle(0.7, double3(0.6, 0.0, 0.8)));
  std::vector<double3> rotated;
  for (const double3& position : a) rotated.push_back(rotation * position);
  const double3x3 fitted = double3x3::computeRotationMatrix(origin, a, origin, rotated);
  for (std::size_t i = 0; i != a.size(); ++i) EXPECT_LT((fitted * a[i] - rotated[i]).length(), 1.0e-14);
  for (double3& position : rotated) position = -position;
  EXPECT_NEAR(double3x3::computeRotationMatrix(origin, a, origin, rotated).determinant(), 1.0, 1.0e-14);
}

// A sum of positive terms for 2F1 inside the unit circle, as the reference of the tests below.
namespace
{
long double hypergeometricSeries(long double a, long double b, long double c, long double z)
{
  long double sum = 1.0L;
  long double term = 1.0L;
  for (int n = 0; n < 20'000'000; ++n)
  {
    term *= (a + n) * (b + n) * z / ((c + n) * (n + 1.0L));
    sum += term;
    if (n > 64 && std::fabs(term) < 1.0e-22L * std::fabs(sum)) break;
  }
  return sum;
}
}  // namespace

// Near z = 1 with c - a - b in the hundreds the two terms of the connection formula are a quotient of gamma
// functions that overflows times a power of 1 - z that underflows: infinity times zero, where the value is an
// ordinary number. The power goes into the exponent of the quotient now. (References from the series in 120
// digits.)
TEST(MATHKIT_FIXES, hypergeometric_near_one_with_a_large_difference_of_the_parameters)
{
  const double general = hypergeometric2F1(300.0, 300.0, 1000.5, 0.99999);
  EXPECT_NEAR(general, 4.850097876900653e+57, 1.0e-8 * 4.850097876900653e+57);
  const double integer = hypergeometric2F1(250.0, 250.0, 1000.0, 0.99999);
  EXPECT_NEAR(integer, 8.282309448209760e+36, 1.0e-8 * 8.282309448209760e+36);
}

// A parameter 1e-12 from a negative integer with c - a - b an integer to rounding: the digamma function of the
// logarithmic case is taken a distance of 1e-12 from its poles, where its reflection lost the phase of the
// cotangent (pi x for x near -10 has an error of 1e-15, which is a part in a thousand of the distance to the pole).
TEST(MATHKIT_FIXES, hypergeometric_next_to_a_pole_of_the_digamma_function)
{
  const double a = -10.0 + 1.0e-12;
  const double c = 40.0 + 1.0e-12;
  const double reference = -6.305619889685855e-09;
  EXPECT_NEAR(hypergeometric2F1(a, 50.0, c, 0.75), reference, 1.0e-6 * std::fabs(reference));
  EXPECT_NEAR(hypergeometric2F1(50.0, a, c, 0.75), reference, 1.0e-6 * std::fabs(reference));
}

// c - a - b an integer above the range of an int: the cast was undefined (it gave the smallest int, and with it a
// sum without terms or one that never ended). Such a function is one to within 1e-9 near z = 1 and is summed
// directly.
TEST(MATHKIT_FIXES, hypergeometric_with_an_integer_difference_beyond_the_range_of_an_int)
{
  for (const double z : {0.9, 0.99, 0.999999})
  {
    for (const double c : {3.0e9 + 2.0, 1.0e7 + 5.0, 6.0e15})
    {
      const double expected = static_cast<double>(hypergeometricSeries(1.0L, 1.0L, c, z));
      const double value = hypergeometric2F1(1.0, 1.0, c, z);
      EXPECT_NEAR(value, expected, 1.0e-12 * expected) << c << " " << z;
    }
  }
}

// 1e-305 x^3 - 1e305 x + 1 has the roots -1e305, 1e-305 and 1e305. The linear and the leading coefficient are more
// than 2^2023 apart: no power of two brings both into the range of a double, and the linear one overflowed where
// the two smaller roots are divided out of the largest.
TEST(MATHKIT_FIXES, cubic_with_coefficients_that_no_common_scale_keeps_in_range)
{
  double coefficients[4] = {1.0, -1.0e305, 0.0, 1.0e-305};
  double roots[3]{};
  int count = 0;
  cubic(coefficients, roots, &count);
  ASSERT_EQ(count, 3);
  EXPECT_NEAR(roots[0], -1.0e305, 1.0e293);
  EXPECT_NEAR(roots[1], 1.0e-305, 1.0e-317);
  EXPECT_NEAR(roots[2], 1.0e305, 1.0e293);
}

// c - a - b a negative integer -m and a parameter next to a negative integer: 2F1(a, b; c; z) near z = 1 has the
// prefactor Gamma(c) Gamma(m) / (Gamma(a) Gamma(b)), which was taken with a - m and b - m brought back up by m
// steps of the recurrence. With a = -5 + delta the difference a - m is -25 + delta', and delta' is delta rounded to
// the spacing of the doubles near 25: the product of the steps then had the factor (a - m + 20) = delta' in place of
// delta, an error of the size of the function itself for delta near 1e-15. The references are sums of the
// terminating-like series in exact rational arithmetic.
TEST(MATHKIT_FIXES, hypergeometric_with_a_negative_integer_difference_next_to_a_pole)
{
  {
    const double delta = std::ldexp(1.0, -50);
    const double reference = -186.11042000000512;
    EXPECT_NEAR(hypergeometric2F1(-5.0 + delta, 28.0, 3.0 + delta, 0.7), reference, 1.0e-7 * std::fabs(reference));
    EXPECT_NEAR(hypergeometric2F1(28.0, -5.0 + delta, 3.0 + delta, 0.7), reference, 1.0e-7 * std::fabs(reference));
  }
  for (const auto& [delta, reference] : {std::pair{1.0e-14, -186.11042000005608},
                                         std::pair{1.0e-13, -186.11042000057762},
                                         std::pair{1.0e-12, -186.1104200057546}})
  {
    const double a = -5.0 + delta;
    const double c = 3.0 + delta;
    // (the difference is the integer -20 exactly: the two deltas are rounded alike)
    ASSERT_EQ(c - a - 28.0, -20.0);
    EXPECT_NEAR(hypergeometric2F1(a, 28.0, c, 0.7), reference, 1.0e-7 * std::fabs(reference)) << delta;
  }
}

// The power of 1 - z of Pfaff's and Euler's transformations was worked out on its own. Below the range of a double
// it is zero, and so were the value and its error estimate, whatever the series it multiplies comes to: an
// estimate that looked exact and was returned. 2F1(-100, 399; 400; 0.9999) = 6.37e-108 is (1e-4)^100 = 1e-400 times
// a sum of 6e292, and came out as 0. (The reference is the polynomial in exact rational arithmetic.)
TEST(MATHKIT_FIXES, hypergeometric_with_a_power_below_the_range_of_a_double)
{
  const double reference = 6.3716003377878214e-108;
  EXPECT_NEAR(hypergeometric2F1(-100.0, 399.0, 400.0, 0.9999), reference, 1.0e-9 * reference);
  EXPECT_NEAR(hypergeometric2F1(399.0, -100.0, 400.0, 0.9999), reference, 1.0e-9 * reference);
  // (and where the power is an ordinary number, as before)
  const double ordinary = 9.1261900410229473e-108;
  EXPECT_NEAR(hypergeometric2F1(-100.0, 399.0, 400.0, 0.999), ordinary, 1.0e-9 * ordinary);
}

// Far below -1 Pfaff's transformation is the function next to one times a power of 1 - z, and for large parameters
// the two are of opposite extremes: the gamma functions of the connection formula below the range of a double and
// the power beyond it, or the other way round. Zero times an infinity was taken for an exact zero (the first two,
// which came out as 0), and an infinity times zero was not a number (the others). The power now goes into the
// exponents of the gamma functions. (The references are from a multiprecision library at 80 digits; the gamma
// functions of arguments of 1e5 leave ten digits.)
TEST(MATHKIT_FIXES, hypergeometric_with_gamma_functions_and_a_power_of_opposite_extremes)
{
  const std::array<std::array<double, 5>, 7> cases{{
      {-100.5, -0.25, 100000.5, -1.0e5, -1.5760045657347365808e+156},
      {-100.5, -0.5, 100000.5, -1.0e6, -8.762046001318313591e+255},
      {2.25, -69.25, 70264.5, -4.5e7, 1.9213436112892513959e+295},
      {-45.25, 9.5, 697.5, -2.5e7, 2.1322074841963747316e+271},
      {0.625, -45.5, 15.25, -9.9e6, 1.5366655275756926269e+304},
      {183.25, -66.25, 97009.5, -92885.75, 2.4464838410363774717e+153},
      {-120.5, -149.5, 17008.25, -21601.75, -1.2189525358445120998e+246},
  }};
  for (const auto& [a, b, c, z, reference] : cases)
  {
    // (relative to the reference: the values are beyond the range in which a difference is a number)
    EXPECT_NEAR(hypergeometric2F1(a, b, c, z) / reference, 1.0, 1.0e-8) << a << " " << b << " " << c << " " << z;
    EXPECT_NEAR(hypergeometric2F1(b, a, c, z) / reference, 1.0, 1.0e-8) << b << " " << a << " " << c << " " << z;
  }
}

// The same where only one of the two terms of the connection formula is below the range of a double: the other
// one alone, an ordinary number, was put together with a power beyond the range, and what came out was a finite
// number with a small error estimate (-9.7e32 and -2.6e76 for these two). (References from the series of Pfaff's
// transformation, whose terms are of one sign here, summed in decimal arithmetic of 60 digits.)
TEST(MATHKIT_FIXES, hypergeometric_with_one_term_of_the_connection_formula_below_the_range)
{
  const std::array<std::array<double, 5>, 2> cases{{
      {-130.5, -0.25, 100000.5, -300.0, 8.83473593001043556e-01},
      {-140.5, -0.25, 100000.5, -200.0, 9.20929861730652610e-01},
  }};
  for (const auto& [a, b, c, z, reference] : cases)
  {
    EXPECT_NEAR(hypergeometric2F1(a, b, c, z) / reference, 1.0, 1.0e-8) << a << " " << b << " " << c << " " << z;
    EXPECT_NEAR(hypergeometric2F1(b, a, c, z) / reference, 1.0, 1.0e-8) << b << " " << a << " " << c << " " << z;
  }
}

// And where the power is an ordinary number while a gamma ratio of the connection formula is below the range: the
// ratio was nought and its term left out, as the term of a pole of a gamma function in the denominator is, while
// its series is as large as the ratio is small and the term cancels the other one. What came out was the other
// term alone, with the error of that term (-3.8e46, -5.7e81 and, next to one without a transformation, -3.0e-203
// for these). The two terms are put together in the exponent, which gives their difference with the error of
// both, and the value is that of a representation that does not cancel. (References as above, the last two from
// Euler's transformation.)
TEST(MATHKIT_FIXES, hypergeometric_with_a_gamma_ratio_below_the_range_that_is_no_pole)
{
  const std::array<std::array<double, 5>, 6> cases{{
      {-100.5, -0.25, 100000.5, -300.0, 9.14359210814513323e-01},
      {-130.5, -0.25, 100000.5, -200.0, 9.27256954937597411e-01},
      {-120.5, -0.25, 50000.5, -250.0, 7.95401057895048225e-01},
      {-60.5, -0.25, 100000.5, -3000.0, -5.09463101786119068e+02},
      {-100.5, 100000.75, 100000.5, 1.0 - 1.0 / 301.0, 7.33135141195893568e-250},
      {-80.5, 50000.75, 50000.5, 1.0 - 1.0 / 201.0, 3.55335345715943415e-186},
  }};
  for (const auto& [a, b, c, z, reference] : cases)
  {
    EXPECT_NEAR(hypergeometric2F1(a, b, c, z) / reference, 1.0, 1.0e-8) << a << " " << b << " " << c << " " << z;
    EXPECT_NEAR(hypergeometric2F1(b, a, c, z) / reference, 1.0, 1.0e-8) << b << " " << a << " " << c << " " << z;
  }
}

// Far below -1 with a third parameter far above the others the forms next to one cancel: their terms are of the
// size of the gamma function of that parameter, and what came out was what was left of them, 4.5e65 for 1.5e29 and
// -1.1e12 for 1.24, or not a number where they left the range. The series of Pfaff's transformation does not
// cancel there (its terms are of one sign), but takes of the order of 40 (1 - z) terms and sums to more than a
// double holds before its power brings it back: it is given those terms, and its sum is kept with a power of two.
// (References as above.)
TEST(MATHKIT_FIXES, hypergeometric_far_below_minus_one_where_the_forms_next_to_one_cancel)
{
  const std::array<std::array<double, 5>, 10> cases{{
      {100.5, 101.5, 100000.5, -1.0e4, 1.0903345691154484089e-83},
      {0.875, -23.75, 694539.5, -6509.0, 1.2430310492065022997},
      {-24.5, 42.25, 375319.5, -2362.75, 443.44984646827154987},
      {62.0, 5.5, 528211.5, -11049.5, 0.011302584080602228724},
      {145.75, 127.25, 133479.5, -2812.5, 2.9148918944633957766e-64},
      {110.5, 76.5, 136707.25, -2.5e6, 1.3813836192678563953e-237},
      {100.25, 286.5, 67297.5, -11325.5, 4.6171278754820807839e-162},
      {-3.75, 285.5, 10.5, -2.5e6, 1.5313034648930441549e+29},
      {300.5, 2.25, 10.5, -1.0e6, 1.1519234680660949046e-17},
      {113.5, 1.75, 9.5, -856.5, 7.4455987628043034181e-8},
  }};
  for (const auto& [a, b, c, z, reference] : cases)
  {
    EXPECT_NEAR(hypergeometric2F1(a, b, c, z) / reference, 1.0, 1.0e-8) << a << " " << b << " " << c << " " << z;
    EXPECT_NEAR(hypergeometric2F1(b, a, c, z) / reference, 1.0, 1.0e-8) << b << " " << a << " " << c << " " << z;
  }
  // beyond the range of a double there is no value, and none is made up
  EXPECT_FALSE(isFiniteValue(hypergeometric2F1(-300.5, 2.25, 10.5, -1.0e6)));
}

// A polynomial of high degree next to z = 1: Pfaff's form of it is (1 - z)^m times a series in z / (z - 1), a power
// below the range of a double times terms beyond it, and what was left was the polynomial itself, whose terms
// alternate there and are far larger than their sum. It is now also summed term by term from its last term down,
// where nothing is out of range. (The references are the polynomials in exact rational arithmetic.)
TEST(MATHKIT_FIXES, hypergeometric_polynomial_of_high_degree_next_to_one)
{
  for (const auto& [m, q, c, z, reference] :
       {std::tuple{60.0, 0.5, 2.5, 1.0 - 1.0e-10, 0.16916711359107339},
        std::tuple{200.0, 0.5, 2.5, 0.999, 0.093636556872980128},
        std::tuple{55.0, 3.0, 50.0, 1.0 - 1.0e-6, 0.10117312139572096},
        std::tuple{300.0, 2.0, 900.5, 0.99, 0.56501460488528754}})
  {
    EXPECT_NEAR(hypergeometric2F1(-m, q, c, z), reference, 1.0e-9 * reference) << m << " " << z;
    EXPECT_NEAR(hypergeometric2F1(q, -m, c, z), reference, 1.0e-9 * reference) << m << " " << z;
  }
}
