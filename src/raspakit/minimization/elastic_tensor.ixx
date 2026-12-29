module;

export module elastic_tensor;

import std;

export constexpr std::size_t elasticVoigtSize = 6;
export constexpr std::array<std::size_t, elasticVoigtSize> elasticRegularToVoigt = {0, 3, 5, 4, 2, 1};

export struct ElasticDerivedProperties
{
  std::array<double, 36> compliance{};
  std::array<double, 6> stabilityEigenvalues{};
  std::array<double, 3> youngModuli{};
  std::array<double, 9> poissonRatios{};
  double bulkModulusVoigt{};
  double shearModulusVoigt{};
  double bulkModulusReuss{};
  double shearModulusReuss{};
  double bulkModulusHill{};
  double shearModulusHill{};
  bool complianceAvailable{};
};

export double& elasticAt(std::array<double, 36>& matrix, std::size_t row, std::size_t column);
export double elasticAt(const std::array<double, 36>& matrix, std::size_t row, std::size_t column);
export void symmetrizeElasticTensor(std::span<double> matrix, std::size_t size = elasticVoigtSize);
// 'referenceScale' is the size of the terms the stiffness is a difference of, where the caller knows them (zero:
// the eigenvalues are judged against the largest of them alone).
export ElasticDerivedProperties deriveElasticProperties(const std::array<double, 36>& stiffness,
                                                        double relativeTolerance = 1.0e-8,
                                                        double referenceScale = 0.0);
export std::string elasticMatrixString(const std::array<double, 36>& matrix, double conversion);

// What the stress of the reference state adds to a second derivative of the energy to give the stress-strain
// coefficients (Wallace; Barron and Klein), for a stress of any shape:
//   B_ijkl - C_ijkl = a (s_ik d_jl + s_il d_jk + s_jk d_il + s_jl d_ik) - 1/2 (s_ij d_kl + s_kl d_ij),
// with a = 1/2 from the Green-Lagrange stiffness (the fluctuation formula) and a = 1/4 from the second derivative
// with respect to the infinitesimal strain (the static route), and the last term the part of -s_ij d_kl that is
// symmetric in the two pairs. 'stress' is the Cauchy stress in Voigt order (xx yy zz yz xz xy), minus the pressure
// tensor. For a hydrostatic stress -P this is the scalar correction; a stress with a deviatoric part (a crystal
// that is not cubic, a cell held away from its minimum) has entries the scalar form does not.
export inline std::array<double, 36> elasticPrestressCorrection(const std::array<double, 6>& stress,
                                                                double strainFactor)
{
  constexpr std::array<std::array<std::size_t, 2>, 6> pairs{{{0, 0}, {1, 1}, {2, 2}, {1, 2}, {0, 2}, {0, 1}}};
  constexpr std::array<std::array<std::size_t, 3>, 3> voigt{{{0, 5, 4}, {5, 1, 3}, {4, 3, 2}}};
  const auto s = [&](std::size_t a, std::size_t b) { return stress[voigt[a][b]]; };
  const auto d = [](std::size_t a, std::size_t b) { return a == b ? 1.0 : 0.0; };
  std::array<double, 36> correction{};
  for (std::size_t row = 0; row < elasticVoigtSize; ++row)
  {
    for (std::size_t column = 0; column < elasticVoigtSize; ++column)
    {
      const std::size_t i = pairs[row][0], j = pairs[row][1], k = pairs[column][0], l = pairs[column][1];
      correction[row * elasticVoigtSize + column] =
          strainFactor * (s(i, k) * d(j, l) + s(i, l) * d(j, k) + s(j, k) * d(i, l) + s(j, l) * d(i, k)) -
          0.5 * (s(i, j) * d(k, l) + s(k, l) * d(i, j));
    }
  }
  return correction;
}
