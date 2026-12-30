#include <gtest/gtest.h>

import std;

import int3;
import int3x3;
import double3;
import skdefinitions;
import skrotationmatrix;
import skseitzintegermatrix;
import skspacegroup;
import skspacegroupdatabase;
import skspacegroupsetting;
import skasymmetricunit;
import skintegersymmetryoperationset;
import skpointgroup;
import sktransformationmatrix;
import skboundingbox;
import double4;
import double4x4;

// The symmetry operations of every space-group setting are held in the database as a
// string, three characters per operation and one character per row of the Seitz matrix.
// Nothing in the reader validates that string: SKSeitzIntegerMatrix::SeitzMatrices takes
// its length divided by three as the number of operations and indexes the row table
// without a bounds check. A string of the wrong length therefore yields the wrong number
// of operations, and, because the grouping shifts, garbage for every operation after the
// damage. The atoms that follow are then at wrong positions rather than on top of each
// other, so the coincident-image merge in the CIF reader cannot repair or even notice it.
//
// The tests below check the invariants that make such a string detectable.

namespace
{
// Translations are stored with a denominator of 24. Composition can drive a component
// negative, and the built-in comparison uses the sign-preserving %, so reduce into
// [0, 24) before comparing.
int3 reducedTranslation(int3 translation)
{
  const auto wrap = [](int value) { return ((value % 24) + 24) % 24; };
  return int3(wrap(translation.x), wrap(translation.y), wrap(translation.z));
}

using OperationKey = std::array<int, 12>;

OperationKey keyOf(const SKSeitzIntegerMatrix& matrix)
{
  const int3x3& r = matrix.rotation.int3x3_m;
  const int3 t = reducedTranslation(matrix.translation);
  return OperationKey{r.m11, r.m12, r.m13, r.m21, r.m22, r.m23, r.m31, r.m32, r.m33, t.x, t.y, t.z};
}

// spaceGroupData[0] is a placeholder; the settings proper are 1 through 530.
constexpr std::size_t firstHallNumber = 1;
constexpr std::size_t lastHallNumber = 530;

std::string describe(std::size_t hallNumber)
{
  const SKSpaceGroupSetting& setting = SKSpaceGroupDataBase::spaceGroupData[hallNumber];
  return std::format("Hall {} (space group {}, '{}', Hall symbol '{}', qualifier '{}')", hallNumber,
                     setting.number(), setting.HMString(), setting.HallString(), setting.qualifier());
}
}  // namespace

TEST(SpaceGroupDatabase, EncodedSeitzStringHoldsThreeCharactersPerOperation)
{
  for (std::size_t hallNumber = firstHallNumber; hallNumber <= lastHallNumber; ++hallNumber)
  {
    const SKSpaceGroupSetting& setting = SKSpaceGroupDataBase::spaceGroupData[hallNumber];
    EXPECT_EQ(setting.encodedSeitz().size(), 3 * setting.order()) << describe(hallNumber);
  }
}

TEST(SpaceGroupDatabase, EncodedSeitzStringUsesOnlyKnownRows)
{
  const std::size_t rows = SKSeitzIntegerMatrix::SeitzData.size();
  for (std::size_t hallNumber = firstHallNumber; hallNumber <= lastHallNumber; ++hallNumber)
  {
    const SKSpaceGroupSetting& setting = SKSpaceGroupDataBase::spaceGroupData[hallNumber];
    for (const char character : setting.encodedSeitz())
    {
      const int index = character - '0';
      EXPECT_GE(index, 0) << describe(hallNumber) << ", character '" << character << "'";
      EXPECT_LT(static_cast<std::size_t>(index), rows)
          << describe(hallNumber) << ", character '" << character << "'";
    }
  }
}

TEST(SpaceGroupDatabase, EverySettingExpandsToAGroupOfItsDeclaredOrder)
{
  for (std::size_t hallNumber = firstHallNumber; hallNumber <= lastHallNumber; ++hallNumber)
  {
    const SKSpaceGroupSetting& setting = SKSpaceGroupDataBase::spaceGroupData[hallNumber];
    const std::string where = describe(hallNumber);

    const auto operations = setting.fullSeitzMatrices().operations;
    ASSERT_EQ(operations.size(), setting.order()) << where;

    std::vector<SKSeitzIntegerMatrix> elements(operations.begin(), operations.end());
    std::set<OperationKey> present;
    for (const SKSeitzIntegerMatrix& element : elements)
    {
      present.insert(keyOf(element));
    }
    ASSERT_EQ(present.size(), setting.order()) << where << ": operations are not distinct modulo a lattice vector";

    // Every element is a proper crystallographic rotation.
    for (const SKSeitzIntegerMatrix& element : elements)
    {
      SKRotationMatrix rotation = element.rotation;
      EXPECT_EQ(std::abs(rotation.determinant()), 1) << where << ": rotation with a determinant that is not +-1";
    }

    EXPECT_TRUE(present.contains(keyOf(SKSeitzIntegerMatrix(SKRotationMatrix::identity, int3(0, 0, 0)))))
        << where << ": the identity is missing";

    // Closed under composition. Report the first failure rather than one per pair.
    std::optional<std::pair<std::size_t, std::size_t>> notClosed;
    for (std::size_t i = 0; i < elements.size() && !notClosed; ++i)
    {
      for (std::size_t j = 0; j < elements.size(); ++j)
      {
        if (!present.contains(keyOf(elements[i] * elements[j])))
        {
          notClosed = std::make_pair(i, j);
          break;
        }
      }
    }
    EXPECT_FALSE(notClosed.has_value()) << where << ": the operations are not closed under composition";
  }
}

TEST(SpaceGroupDatabase, HexagonalSettingsOfRhombohedralGroupsCarryTheirCentringTranslations)
{
  // These seven are the only settings whose encoded string needs the row '-x+y+1/3',
  // which is a single backslash, so they are the ones an escaping slip in the C++ source
  // silently corrupts. Reading a CIF in any of them then gives a structure that is wrong
  // in both the atom count and the atom positions, with no diagnostic.
  const std::vector<std::pair<std::size_t, std::size_t>> hexagonalSettings = {
      {433, 9}, {436, 18}, {444, 18}, {450, 18}, {452, 18}, {458, 36}, {460, 36}};

  // (2/3, 1/3, 1/3) and (1/3, 2/3, 2/3), with a denominator of 24.
  const std::vector<int3> centringTranslations = {int3(16, 8, 8), int3(8, 16, 16)};

  for (const auto& [hallNumber, expectedOrder] : hexagonalSettings)
  {
    const SKSpaceGroupSetting& setting = SKSpaceGroupDataBase::spaceGroupData[hallNumber];
    const std::string where = describe(hallNumber);

    ASSERT_EQ(setting.qualifier(), "H") << where;
    ASSERT_EQ(setting.centring(), Centring::r) << where;
    ASSERT_EQ(setting.order(), expectedOrder) << where;

    const auto operations = setting.fullSeitzMatrices().operations;
    ASSERT_EQ(operations.size(), expectedOrder) << where;

    std::set<OperationKey> present;
    for (const SKSeitzIntegerMatrix& element : operations)
    {
      present.insert(keyOf(element));
    }

    for (const int3& translation : centringTranslations)
    {
      EXPECT_TRUE(present.contains(keyOf(SKSeitzIntegerMatrix(SKRotationMatrix::identity, translation))))
          << where << ": the R-centring translation (" << translation.x << ", " << translation.y << ", "
          << translation.z << ")/24 is not among the operations";
    }
  }
}

TEST(SpaceGroupDatabase, ExpandingAGeneralPositionGivesOneImagePerOperation)
{
  // A point in general position has as many distinct images as the group has operations.
  // Rhombohedral R -3 m, the setting DDR is given in, is the case that matters most here.
  const double3 generalPosition = double3(0.7267, 0.0511, 0.07);

  for (std::size_t hallNumber = firstHallNumber; hallNumber <= lastHallNumber; ++hallNumber)
  {
    const SKSpaceGroupSetting& setting = SKSpaceGroupDataBase::spaceGroupData[hallNumber];
    const std::vector<double3> positions = SKSpaceGroup(hallNumber).listOfSymmetricPositions(generalPosition);
    EXPECT_EQ(positions.size(), setting.order()) << describe(hallNumber);
  }
}

// A Hall number past the table is refused instead of read past the end of it.
TEST(SpaceGroupDatabase, SettingOfAHallNumberPastTheTableIsRefused)
{
  EXPECT_NO_THROW(static_cast<void>(SKSpaceGroupDataBase::setting(530)));
  EXPECT_THROW(static_cast<void>(SKSpaceGroupDataBase::setting(531)), std::out_of_range);
}

// The centring of a basis with two lattice points per cell (its columns the conventional axes in the primitive
// basis) is the centring vector t with basis * t integer. The tests on single rows of the matrix took the A-centred
// basis (0, 1, 0), (1, 1, 0), (1, 1, 2) for body centred and the A-centred (1, 0, 0), (1, 1, 0), (1, 1, 2) for no
// centring.
TEST(space_group_database, centring_of_a_skewed_basis_is_its_centring_vector)
{
  SKPointGroup pointGroup = SKPointGroup::pointGroupData[1];
  EXPECT_EQ(pointGroup.computeCentering(SKTransformationMatrix(int3(0, 1, 0), int3(1, 1, 0), int3(1, 1, 2))),
            Centring::a_face);
  EXPECT_EQ(pointGroup.computeCentering(SKTransformationMatrix(int3(1, 0, 0), int3(1, 1, 0), int3(1, 1, 2))),
            Centring::a_face);
  // the standard forms
  EXPECT_EQ(pointGroup.computeCentering(SKTransformationMatrix(int3(1, 1, 0), int3(-1, 1, 0), int3(0, 0, 1))),
            Centring::c_face);
  EXPECT_EQ(pointGroup.computeCentering(SKTransformationMatrix(int3(1, 0, 1), int3(0, 1, 0), int3(-1, 0, 1))),
            Centring::b_face);
  EXPECT_EQ(pointGroup.computeCentering(SKTransformationMatrix(int3(0, 1, 1), int3(1, 0, 1), int3(1, 1, 0))),
            Centring::body);
  // one axis doubled: no centring
  EXPECT_EQ(pointGroup.computeCentering(SKTransformationMatrix(int3(1, 0, 0), int3(0, 1, 0), int3(0, 0, 2))),
            Centring::none);
}

// The axis of an improper rotation is that of its proper part: the mirror m_z and the rotoinversion -4 about z have
// the z axis. The eigenvector of eigenvalue 1 of the matrix itself is a direction in the mirror plane, and there is
// none for -4.
TEST(space_group_database, rotation_axis_of_an_improper_rotation_is_that_of_its_proper_part)
{
  const SKRotationMatrix mirror(int3(1, 0, 0), int3(0, 1, 0), int3(0, 0, -1));
  const SKRotationMatrix rotoinversion(int3(0, -1, 0), int3(1, 0, 0), int3(0, 0, -1));
  for (const SKRotationMatrix& m : {mirror, rotoinversion})
  {
    const int3 axis = m.rotationAxis();
    EXPECT_EQ(axis.x, 0);
    EXPECT_EQ(axis.y, 0);
    EXPECT_EQ(std::abs(axis.z), 1);
  }
}

// The bounding box under a transformation: the translation (the fourth column) moves it, and was left out; a box of no
// size has the aspect ratio of a cube rather than 0 / 0.
TEST(space_group_database, bounding_box_follows_the_translation_and_a_point_has_an_aspect_ratio)
{
  SKBoundingBox box(double3(0.0, 0.0, 0.0), double3(2.0, 2.0, 2.0));
  double4x4 translation(1.0, 1.0, 1.0, 1.0);
  translation[3] = double4(5.0, -1.0, 0.5, 1.0);
  const SKBoundingBox moved = box.adjustForTransformation(translation);
  EXPECT_NEAR(moved.minimum().x, 5.0, 1e-12);
  EXPECT_NEAR(moved.minimum().y, -1.0, 1e-12);
  EXPECT_NEAR(moved.maximum().z, 2.5, 1e-12);

  SKBoundingBox point(double3(1.0, 1.0, 1.0), double3(1.0, 1.0, 1.0));
  const double3 ratio = point.aspectRatio();
  EXPECT_EQ(std::to_string(ratio.x), std::to_string(1.0));
  EXPECT_EQ(std::to_string(ratio.z), std::to_string(1.0));
}

// The transformation of a setting, (M, t), takes the standard setting of its space group to it: a point at x in the
// standard setting is at M x + t here (t in 24ths), so that an operation (W, w) of the standard setting is
// (M W M^-1, M w + (1 - M W M^-1) t) in this one. The table did not hold that for 103 settings: the monoclinic cell
// choices whose matrix is not a permutation had the transposed inverse, the groups with two origin choices had
// their shift on the standard setting and none on the others, and six centred settings that differ from the
// standard one by a quarter of the cell had the identity. The operations of the standard setting, carried over,
// have to be the operations of the setting, for every setting.
TEST(SpaceGroupDatabase, EveryTransformationCarriesTheStandardSettingToItsOwn)
{
  using Matrix = std::array<std::array<long long, 3>, 3>;
  const auto matrixOf = [](const int3x3& m)
  {
    return Matrix{{{m.m11, m.m12, m.m13}, {m.m21, m.m22, m.m23}, {m.m31, m.m32, m.m33}}};
  };
  const auto product = [](const Matrix& a, const Matrix& b)
  {
    Matrix c{};
    for (std::size_t i = 0; i < 3; ++i)
      for (std::size_t j = 0; j < 3; ++j)
        for (std::size_t k = 0; k < 3; ++k) c[i][j] += a[i][k] * b[k][j];
    return c;
  };

  // the standard setting of every space group: exactly one
  std::map<std::size_t, std::size_t> standardOfGroup;
  for (std::size_t hallNumber = firstHallNumber; hallNumber <= lastHallNumber; ++hallNumber)
  {
    const SKSpaceGroupSetting& setting = SKSpaceGroupDataBase::spaceGroupData[hallNumber];
    if (!setting.standardSetting()) continue;
    EXPECT_TRUE(standardOfGroup.emplace(setting.number(), hallNumber).second) << describe(hallNumber);
  }
  ASSERT_EQ(standardOfGroup.size(), 230uz);

  for (std::size_t hallNumber = firstHallNumber; hallNumber <= lastHallNumber; ++hallNumber)
  {
    const SKSpaceGroupSetting& setting = SKSpaceGroupDataBase::spaceGroupData[hallNumber];
    const SKSpaceGroupSetting& standard = SKSpaceGroupDataBase::spaceGroupData[standardOfGroup.at(setting.number())];
    const std::string where = describe(hallNumber);

    const SKTransformationMatrix transformation = setting.transformationMatrix();
    const Matrix M = matrixOf(transformation.transformation);
    const std::array<long long, 3> t{transformation.translation.x, transformation.translation.y,
                                     transformation.translation.z};
    if (setting.standardSetting())
    {
      EXPECT_EQ(M, (Matrix{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}})) << where;
      EXPECT_EQ(t, (std::array<long long, 3>{0, 0, 0})) << where;
    }

    // det(M) M^-1, the transposed matrix of cofactors
    Matrix adjugate{};
    for (std::size_t i = 0; i < 3; ++i)
      for (std::size_t j = 0; j < 3; ++j)
      {
        const std::size_t r0 = (j + 1) % 3, r1 = (j + 2) % 3, c0 = (i + 1) % 3, c1 = (i + 2) % 3;
        adjugate[i][j] = M[r0][c0] * M[r1][c1] - M[r0][c1] * M[r1][c0];
      }
    const long long determinant = M[0][0] * adjugate[0][0] + M[0][1] * adjugate[1][0] + M[0][2] * adjugate[2][0];
    ASSERT_NE(determinant, 0) << where;

    const auto ownOperations = setting.fullSeitzMatrices().operations;
    std::set<OperationKey> own;
    for (const SKSeitzIntegerMatrix& operation : ownOperations) own.insert(keyOf(operation));

    const auto standardOperations = standard.fullSeitzMatrices().operations;
    std::set<OperationKey> carried;
    bool integral = true;
    for (const SKSeitzIntegerMatrix& operation : standardOperations)
    {
      const Matrix W = matrixOf(operation.rotation.int3x3_m);
      const std::array<long long, 3> w{operation.translation.x, operation.translation.y, operation.translation.z};
      Matrix rotation = product(product(M, W), adjugate);
      OperationKey key{};
      for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
        {
          integral = integral && rotation[i][j] % determinant == 0;
          rotation[i][j] /= determinant;
          key[3 * i + j] = static_cast<int>(rotation[i][j]);
        }
      for (std::size_t i = 0; i < 3; ++i)
      {
        long long translation = t[i];
        for (std::size_t j = 0; j < 3; ++j) translation += M[i][j] * w[j] - rotation[i][j] * t[j];
        key[9 + i] = static_cast<int>(((translation % 24) + 24) % 24);
      }
      carried.insert(key);
    }
    EXPECT_TRUE(integral) << where << ": the carried rotations are not matrices of integers";
    EXPECT_EQ(carried, own) << where;
  }
}

// The asymmetric unit of a setting is a box that holds one image of every point of the cell. The box of the first
// origin choice of P n -3 m (Hall 521) was [1/2, 1) x [1/2, 1) x [1/4, 3/4], open at one with its lower bound above
// nought: a coordinate of nought was in it at neither end, and no image of a point on (0, y, 1/2) was inside, so
// that an atom there was left where it was instead of moved into the unit. Asked of every setting here, on the
// points of a grid that holds the special positions.
TEST(SpaceGroupDatabase, EveryPointHasAnImageInTheAsymmetricUnit)
{
  for (std::size_t hallNumber = firstHallNumber; hallNumber <= lastHallNumber; ++hallNumber)
  {
    const SKSpaceGroupSetting& setting = SKSpaceGroupDataBase::spaceGroupData[hallNumber];
    const SKAsymmetricUnit unit = setting.asymmetricUnit();
    const auto operations = setting.fullSeitzMatrices().operations;
    const int grid = hallNumber == 521 ? 24 : 12;
    std::size_t outside = 0;
    double3 example{};
    for (int i = 0; i < grid; ++i)
    {
      for (int j = 0; j < grid; ++j)
      {
        for (int k = 0; k < grid; ++k)
        {
          const double3 point(double(i) / grid, double(j) / grid, double(k) / grid);
          const bool inside = std::ranges::any_of(operations, [&](const SKSeitzIntegerMatrix& operation)
          {
            return unit.contains(operation.rotation * point +
                                 double3(double(operation.translation.x) / 24.0, double(operation.translation.y) / 24.0,
                                         double(operation.translation.z) / 24.0));
          });
          if (!inside)
          {
            if (outside == 0) example = point;
            ++outside;
          }
        }
      }
    }
    EXPECT_EQ(outside, 0uz) << describe(hallNumber) << ": no image of (" << example.x << ", " << example.y << ", "
                            << example.z << ") is in the asymmetric unit";
  }
}
