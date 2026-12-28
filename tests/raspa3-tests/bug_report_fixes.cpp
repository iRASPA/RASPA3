#include <gtest/gtest.h>

import std;

import finite_value;
import int3;
import double3;
import double3x3;
import units;
import atom;
import forcefield;
import component;
import system;
import simulationbox;
import mc_moves_move_types;
import mc_moves_probabilities;
import generalized_hessian;
import minimization_hessian_scatter;
import torsion_potential;
import skdefinitions;
import skrotationmatrix;
import skseitzintegermatrix;
import skseitzmatrix;
import skspacegroupsetting;
import skrotationalchangeofbasis;
import skspacegroupdatabase;
import skspacegroup;
import property_lambda_probability_histogram;
import archive;
import json;
import reaction;

namespace
{
Component makeMethane(const ForceField& forceField)
{
  MCMoveProbabilities probabilities = MCMoveProbabilities();
  probabilities.setProbability(Move::Types::Translation, 1.0);
  return Component(forceField, "methane", 190.564, 4599200, 0.01142,
                   {Atom({0, 0, 0}, 0.0, 1.0, 0, 6, 0, false, false)}, {}, {}, 5, 21, probabilities, std::nullopt,
                   false);
}

// the operations of a tabulated setting (translations in fractions of the cell)
std::vector<SKSeitzMatrix> operationsOfSetting(std::size_t hallNumber)
{
  std::vector<SKSeitzMatrix> operations;
  for (const SKSeitzIntegerMatrix& m : SKSpaceGroup(hallNumber).spaceGroupSetting().fullSeitzMatrices().operations)
  {
    operations.emplace_back(m.rotation, double3(m.translation.x, m.translation.y, m.translation.z) / 24.0);
  }
  return operations;
}
}  // namespace

// An atom and its own periodic image (the image lists of a cell narrower than twice the cutoff) move together: the
// separation is the lattice vector whatever the displacement, and the pair adds nothing to the position-position
// Hessian. One +B on the diagonal gave the uniform translation of the crystal a curvature.
TEST(BUG_REPORT_FIXES, periodic_self_image_pair_adds_no_position_position_hessian)
{
  GeneralizedHessian hessian(6, 0);
  Minimization::scatterAtomicPositionPositionByDof(hessian, 3, 3, -0.3, 0.7, double3(1.0, 2.0, 3.0));
  for (std::size_t i = 0; i < 6; ++i)
  {
    for (std::size_t j = 0; j < 6; ++j) EXPECT_EQ(hessian(i, j), 0.0);
  }

  // two atoms: the blocks +B, +B, -B, -B, whose sum over the columns of a row (a uniform translation) is zero
  Minimization::scatterAtomicPositionPositionByDof(hessian, 0, 3, -0.3, 0.7, double3(1.0, 2.0, 3.0));
  for (std::size_t i = 0; i < 6; ++i)
  {
    for (std::size_t axis = 0; axis < 3; ++axis) EXPECT_NEAR(hessian(i, axis) + hessian(i, 3 + axis), 0.0, 1.0e-14);
  }
  EXPECT_NE(hessian(0, 0), 0.0);
}

// Three atoms of a torsion on a line: the angle is undefined. The gradients divided by the length of the
// perpendicular arm, zero, and came out as NaN; they are zero, and the energy is that of the energy routine.
TEST(BUG_REPORT_FIXES, collinear_torsion_has_finite_energy_and_zero_gradient)
{
  const TorsionPotential torsion({0, 1, 2, 3}, TorsionType::TraPPE, {0.0, 355.03, -68.19, 791.32});
  const double3 a(0.0, 0.0, 0.0), b(1.5, 0.0, 0.0), c(3.0, 0.0, 0.0), d(4.0, 1.0, 0.0);

  const auto [energy, gradient, strain] = torsion.potentialEnergyGradientStrain(a, b, c, d);
  EXPECT_TRUE(isFiniteValue(energy));
  EXPECT_NEAR(energy, torsion.calculateEnergy(a, b, c, d), 1.0e-10 * std::max(1.0, std::abs(energy)));
  for (const double3& g : gradient)
  {
    EXPECT_EQ(g.x, 0.0);
    EXPECT_EQ(g.y, 0.0);
    EXPECT_EQ(g.z, 0.0);
  }
  EXPECT_TRUE(isFiniteValue(strain.ax) && isFiniteValue(strain.by) && isFiniteValue(strain.cz));

  // a bent geometry is untouched: a gradient that sums to zero and is not zero
  const auto [bentEnergy, bentGradient, bentStrain] =
      torsion.potentialEnergyGradientStrain(double3(0.0, 1.0, 0.0), b, c, double3(4.0, 0.5, 0.8));
  const double3 sum = bentGradient[0] + bentGradient[1] + bentGradient[2] + bentGradient[3];
  EXPECT_NEAR(sum.x, 0.0, 1.0e-9);
  EXPECT_NEAR(sum.y, 0.0, 1.0e-9);
  EXPECT_NEAR(sum.z, 0.0, 1.0e-9);
  EXPECT_GT(double3::dot(bentGradient[0], bentGradient[0]), 0.0);
  EXPECT_TRUE(isFiniteValue(bentEnergy));
}

// The ideal-gas Rosenbluth weight of a long chain is not a double: exp(-800) is zero, and the acceptance rules took
// its logarithm, minus infinity. A computed weight keeps the logarithm it was computed as.
TEST(BUG_REPORT_FIXES, ideal_gas_rosenbluth_weight_is_used_through_its_logarithm)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  Component methane = makeMethane(forceField);

  EXPECT_EQ(methane.logIdealGasRosenbluthWeight(), 0.0);

  methane.idealGasRosenbluthWeight = 0.5;
  EXPECT_NEAR(methane.logIdealGasRosenbluthWeight(), std::log(0.5), 1.0e-14);

  methane.idealGasRosenbluthWeight = std::exp(-800.0);
  methane.idealGasRosenbluthWeightEstimate = Component::IdealGasRosenbluthWeightEstimate{
      .temperature = 300.0, .logRosenbluthWeight = -800.0, .relativeError = 0.01, .numberOfGrows = 100, .converged = true};
  EXPECT_EQ(methane.idealGasRosenbluthWeight.value(), 0.0);
  EXPECT_EQ(methane.logIdealGasRosenbluthWeight(), -800.0);

  // a weight set by hand after one was computed is the weight
  methane.idealGasRosenbluthWeight = 0.25;
  EXPECT_NEAR(methane.logIdealGasRosenbluthWeight(), std::log(0.25), 1.0e-14);
}

// A system built in code: no initial molecule counts is no molecules (the counts were read past the end of the
// empty list), fewer of them than components and a temperature that is not positive are refused.
TEST(BUG_REPORT_FIXES, system_checks_the_arguments_the_input_reader_checks_for_a_file)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  const Component methane = makeMethane(forceField);
  const SimulationBox box(25.0, 25.0, 25.0);

  const System system(forceField, box, false, 300.0, 1.0e4, 1.0, {}, {methane}, {}, {}, 5);
  EXPECT_EQ(system.numberOfMolecules(), 0uz);

  EXPECT_THROW(System(forceField, box, false, 300.0, 1.0e4, 1.0, {}, {methane, methane}, {}, {1}, 5),
               std::runtime_error);
  EXPECT_THROW(System(forceField, box, false, 0.0, 1.0e4, 1.0, {}, {methane}, {}, {0}, 5), std::runtime_error);
  EXPECT_THROW(System(forceField, box, false, -10.0, 1.0e4, 1.0, {}, {methane}, {}, {0}, 5), std::runtime_error);
}

// A precision in Angstrom is a distance: with c = 30 Angstrom the screw translation 1/6 of P 6_1 is 5 Angstrom, and
// compared as a fraction with a precision of 0.2 it passed for no translation, P 6.
TEST(BUG_REPORT_FIXES, screw_translation_is_measured_in_the_lattice)
{
  const std::size_t p6 = SKSpaceGroupDataBase::spaceGroupHallData[168].front();
  const std::size_t p61 = SKSpaceGroupDataBase::spaceGroupHallData[169].front();
  const std::vector<SKSeitzMatrix> operations = operationsOfSetting(p61);
  ASSERT_EQ(operations.size(), 6uz);

  const double3x3 hexagonal(double3(10.0, 0.0, 0.0), double3(-5.0, 5.0 * std::sqrt(3.0), 0.0),
                            double3(0.0, 0.0, 30.0));
  EXPECT_FALSE(SKSpaceGroup::getOriginShift(p6, Centring::primitive, SKRotationalChangeOfBasis::identity, operations,
                                            hexagonal, 0.2)
                   .has_value());
  EXPECT_TRUE(SKSpaceGroup::getOriginShift(p61, Centring::primitive, SKRotationalChangeOfBasis::identity, operations,
                                           hexagonal, 0.2)
                  .has_value());
  EXPECT_FALSE(SKSpaceGroup::matchSpaceGroup(p6, hexagonal, Centring::primitive, operations, 0.2).has_value());
  EXPECT_TRUE(SKSpaceGroup::matchSpaceGroup(p61, hexagonal, Centring::primitive, operations, 0.2).has_value());
}

// Without samples at lambda = 1, or without molecules, the total chemical potential and the fugacity have no
// estimate: zero, rather than the ideal-gas term alone (the ideal-gas pressure as the fugacity), or the excess
// term alone.
TEST(BUG_REPORT_FIXES, lambda_histogram_reports_no_chemical_potential_without_an_estimate)
{
  const double beta = 1.0 / 300.0;
  PropertyLambdaProbabilityHistogram lambda(5, 11);
  for (std::size_t block = 0; block < 5; ++block)
  {
    lambda.setCurrentBin(0);
    lambda.sampleHistogram(block, 1.0e-3, 0.0, true, 1.0, 1.0);
  }
  ASSERT_FALSE(lambda.sampledAtBothEnds());
  EXPECT_EQ(lambda.averageTotalChemicalPotential(beta, 0.0).first, 0.0);
  EXPECT_EQ(lambda.averageFugacity(beta, 0.0).first, 0.0);
  EXPECT_EQ(lambda.averageFugacityDUdlambda(beta).first, 0.0);
  EXPECT_NEAR(lambda.averageIdealGasChemicalPotential(beta).first, std::log(1.0e-3) / beta, 1.0e-9);

  // both ends sampled and molecules: an estimate
  for (std::size_t block = 0; block < 5; ++block)
  {
    lambda.setCurrentBin(10);
    lambda.sampleHistogram(block, 1.0e-3, 0.0, true, 1.0, 1.0);
  }
  ASSERT_TRUE(lambda.sampledAtBothEnds());
  EXPECT_NE(lambda.averageTotalChemicalPotential(beta, 0.0).first, 0.0);
  EXPECT_GT(lambda.averageFugacity(beta, 0.0).first, 0.0);
}

// A restart written by a later version of the histogram is refused as that of every other property is: its version
// number was read into the object, and the fields that followed were read by the layout of this version.
TEST(BUG_REPORT_FIXES, lambda_histogram_of_a_later_version_is_refused)
{
  const std::filesystem::path path = std::filesystem::temp_directory_path() / "raspa3_lambda_histogram_version.bin";
  const auto write = [&](std::uint64_t version)
  {
    PropertyLambdaProbabilityHistogram histogram(5, 21);
    histogram.versionNumber = version;
    std::ofstream stream(path, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << histogram;
  };
  const auto read = [&]
  {
    PropertyLambdaProbabilityHistogram histogram(5, 21);
    std::ifstream stream(path, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> histogram;
    return histogram.numberOfSamplePoints;
  };
  const std::uint64_t current = PropertyLambdaProbabilityHistogram(5, 21).versionNumber;
  write(current);
  EXPECT_EQ(read(), 21uz);
  write(current + 1);
  EXPECT_THROW(read(), std::runtime_error);
  std::filesystem::remove(path);
}

// (made in memory that is not zero: the identifier was left as it was found)
TEST(BUG_REPORT_FIXES, a_default_reaction_has_an_identifier)
{
  alignas(Reaction) std::array<std::byte, sizeof(Reaction)> storage;
  storage.fill(std::byte{0xff});
  Reaction* reaction = new (storage.data()) Reaction();
  EXPECT_EQ(reaction->id, 0uz);
  reaction->~Reaction();
}

// The lambda of the conventional Gibbs CFCMC moves is walked under the biases of both boxes, eta_A(k) +
// eta_B(M - 1 - k), and the free-energy profile along it takes that sum out. With the bias of the one box taken
// out, the bias of the other stayed in the profile and in the difference of its ends.
TEST(BUG_REPORT_FIXES, the_lambda_profile_of_a_conventional_gibbs_move_takes_out_the_bias_of_both_boxes)
{
  const double beta = 1.0 / 300.0;
  const std::size_t bins = 11;
  PropertyLambdaProbabilityHistogram lambda(5, bins);
  std::vector<double> partner(bins);
  for (std::size_t k = 0; k < bins; ++k)
  {
    lambda.biasFactor[k] = 0.3 * static_cast<double>(k);
    partner[k] = 0.05 * static_cast<double>(k * k);
  }
  for (std::size_t block = 0; block < 5; ++block)
  {
    for (std::size_t k = 0; k < bins; ++k)
    {
      lambda.setCurrentBin(k);
      for (std::size_t sample = 0; sample <= k + block; ++sample)
      {
        lambda.sampleHistogram(block, 1.0e-3, 0.0, true, 1.0, 1.0);
      }
    }
  }

  const std::vector<double> sampled = lambda.sampledBias(&partner);
  ASSERT_EQ(sampled.size(), bins);
  for (std::size_t k = 0; k < bins; ++k) EXPECT_DOUBLE_EQ(sampled[k], lambda.biasFactor[k] + partner[k]);
  EXPECT_EQ(lambda.sampledBias(), lambda.biasFactor);
  // a bias of another length is not that of the other box of the pair
  const std::vector<double> other(bins + 1, 1.0);
  EXPECT_EQ(lambda.sampledBias(&other), lambda.biasFactor);

  const std::vector<double> alone = lambda.averageLandauFreeEnergyHistogram(beta).first;
  const std::vector<double> both = lambda.averageLandauFreeEnergyHistogram(beta, &partner).first;
  ASSERT_EQ(alone.size(), bins);
  ASSERT_EQ(both.size(), bins);
  // the profile with both biases is the profile of a histogram that holds their sum
  PropertyLambdaProbabilityHistogram summed = lambda;
  summed.biasFactor = sampled;
  const std::vector<double> reference = summed.averageLandauFreeEnergyHistogram(beta).first;
  for (std::size_t k = 0; k < bins; ++k)
  {
    EXPECT_NEAR(both[k], reference[k], 1.0e-9 * std::max(1.0, std::abs(reference[k]))) << "bin " << k;
  }
  // and differs from the profile with the one bias by the bias of the other box
  EXPECT_NEAR(std::abs((both[bins - 1] - both[0]) - (alone[bins - 1] - alone[0])),
              (partner[bins - 1] - partner[0]) / beta, 1.0e-6 * (partner[bins - 1] - partner[0]) / beta);
}

// The dU/dlambda statistics of a lambda path whose samples at an end all lie inside the blocking pockets: the free
// energy of the pockets has no estimate (-ln 0). It was written as zero, in the text and in the JSON.
TEST(BUG_REPORT_FIXES, the_pocket_free_energy_of_a_fully_blocked_end_has_no_estimate)
{
  const double beta = 1.0 / 300.0;
  const auto sampled = [&](bool endIsOpen)
  {
    PropertyLambdaProbabilityHistogram lambda(5, 11);
    lambda.computeDUdlambda = true;
    for (std::size_t block = 0; block < 5; ++block)
    {
      for (std::size_t bin = 0; bin < 11; ++bin)
      {
        lambda.setCurrentBin(bin);
        // every decoupled molecule inside a pocket, or half of them
        lambda.sampleHistogram(block, 1.0e-3, -10.0, true, 1.0, 1.0, bin != 0uz);
        lambda.sampleHistogram(block, 1.0e-3, -10.0, true, 1.0, 1.0, bin != 0uz || endIsOpen);
      }
    }
    return lambda;
  };
  {
    const PropertyLambdaProbabilityHistogram lambda = sampled(false);
    ASSERT_TRUE(lambda.pathIsRestricted());
    const nlohmann::json status = lambda.jsonDUdLambdaStatistics(beta, std::nullopt, std::nullopt);
    ASSERT_TRUE(status.contains("blockingPockets"));
    EXPECT_EQ(status["blockingPockets"]["fractionOutside"].get<double>(), 0.0);
    bool found = false;
    for (const auto& [key, value] : status["blockingPockets"].items())
    {
      if (!key.starts_with("freeEnergy")) continue;
      found = true;
      EXPECT_TRUE(value.is_null()) << key;
    }
    EXPECT_TRUE(found);
    const std::string text = lambda.writeDUdLambdaStatistics(beta, std::nullopt, std::nullopt);
    EXPECT_NE(text.find("WARNING: no sample at this end of the path is outside the blocking pockets"),
              std::string::npos);
    EXPECT_EQ(text.find("Free energy of the blocking pockets"), std::string::npos);
  }
  {
    const PropertyLambdaProbabilityHistogram lambda = sampled(true);
    ASSERT_TRUE(lambda.pathIsRestricted());
    const nlohmann::json status = lambda.jsonDUdLambdaStatistics(beta, std::nullopt, std::nullopt);
    EXPECT_DOUBLE_EQ(status["blockingPockets"]["fractionOutside"].get<double>(), 0.5);
    for (const auto& [key, value] : status["blockingPockets"].items())
    {
      if (!key.starts_with("freeEnergy")) continue;
      ASSERT_TRUE(value.is_number()) << key;
      // -ln(1/2) / beta
      const double expected = Units::EnergyToKelvin * std::log(2.0) / beta;
      EXPECT_NEAR(value.get<double>(), expected, 1.0e-6 * expected) << key;
    }
    const std::string text = lambda.writeDUdLambdaStatistics(beta, std::nullopt, std::nullopt);
    EXPECT_NE(text.find("Free energy of the blocking pockets"), std::string::npos);
  }
}

// The lambda that the two boxes of the conventional Gibbs CFCMC moves share: the integral of dU/dlambda of a box is
// its part of the free-energy difference of the pair, and was written as the total chemical potential and the
// fugacity of the box. And where the bias of the other box is not known, the profile does not say that the biases
// of both boxes were taken out.
TEST(BUG_REPORT_FIXES, the_statistics_of_a_shared_gibbs_lambda_give_no_chemical_potential_of_one_box)
{
  const double beta = 1.0 / 300.0;
  PropertyLambdaProbabilityHistogram lambda(5, 11);
  lambda.computeDUdlambda = true;
  for (std::size_t block = 0; block < 5; ++block)
  {
    for (std::size_t bin = 0; bin < 11; ++bin)
    {
      lambda.setCurrentBin(bin);
      lambda.sampleHistogram(block, 1.0e-3, -10.0 * static_cast<double>(bin), true, 1.0, 1.0);
    }
  }
  const nlohmann::json one = lambda.jsonDUdLambdaStatistics(beta, std::nullopt, std::nullopt);
  EXPECT_TRUE(one.contains("totalChemicalPotential"));
  EXPECT_TRUE(one.contains("measuredFugacity"));
  const nlohmann::json shared = lambda.jsonDUdLambdaStatistics(beta, std::nullopt, std::nullopt, true);
  EXPECT_TRUE(shared.contains("integralOfDUdlambdaOfThisBox"));
  EXPECT_FALSE(shared.contains("totalChemicalPotential"));
  EXPECT_FALSE(shared.contains("idealChemicalPotential"));
  EXPECT_FALSE(shared.contains("measuredFugacity"));
  EXPECT_EQ(shared["integralOfDUdlambdaOfThisBox"]["blocks"], one["excessChemicalPotential"]["blocks"]);
  const std::string text = lambda.writeDUdLambdaStatistics(beta, std::nullopt, std::nullopt, true);
  EXPECT_NE(text.find("Integral of du/dlambda of this box"), std::string::npos);
  EXPECT_EQ(text.find("fugacity"), std::string::npos);
  EXPECT_EQ(text.find("Total chemical potential"), std::string::npos);

  // the bias of the other box known, and not known
  const std::vector<double> partner(11, 0.25);
  const std::vector<double> unknown{};
  const std::string both = lambda.writeAveragesStatistics(beta, std::nullopt, std::nullopt, &partner);
  EXPECT_NE(both.find("with the biases of both boxes taken out"), std::string::npos);
  EXPECT_EQ(both.find("WARNING: the bias of the other box is not known"), std::string::npos);
  // (the sign of what is printed: -ln(P(1) / P(0)) / beta)
  EXPECT_NE(both.find("-(ln(P(lambda=1))-ln(P(lambda=0)))"), std::string::npos);
  const std::string alone = lambda.writeAveragesStatistics(beta, std::nullopt, std::nullopt, &unknown);
  EXPECT_EQ(alone.find("with the biases of both boxes taken out"), std::string::npos);
  EXPECT_NE(alone.find("WARNING: the bias of the other box is not known"), std::string::npos);
  EXPECT_TRUE(lambda.jsonAveragesStatistics(beta, std::nullopt, std::nullopt, &partner)["biasOfBothBoxesTakenOut"]
                  .get<bool>());
  EXPECT_FALSE(lambda.jsonAveragesStatistics(beta, std::nullopt, std::nullopt, &unknown)["biasOfBothBoxesTakenOut"]
                   .get<bool>());
}
