#include <gtest/gtest.h>

import std;

import double3;
import double3x3;
import units;
import atom;
import forcefield;
import component;
import system;
import simulationbox;
import running_energy;
import energy_status;
import energy_status_inter;
import property_lambda_probability_histogram;
import property_widom;
import mc_moves_move_types;
import mc_moves_probabilities;
import potential_coulomb_real_space;
import property_conventional_rdf;
import property_density_grid;
import int3;
import framework;

// Regression tests of the property-sampling fixes: the lambda histograms count a sample with the weight of the
// other fractional molecules, and the tail correction between two components is booked like their pair energies.

// The histogram along one lambda and dU/dlambda per lambda are kept under the bias of that histogram, which the
// results take out, and are sampled in the configurations in which the other fractional molecules are decoupled:
// a sample counts with the weight of the others. The density of the fugacity identity is taken where every
// fractional molecule is decoupled, this one included.
TEST(PROPERTY_SAMPLING, a_lambda_histogram_counts_a_sample_with_the_weight_of_the_other_fractional_molecules)
{
  PropertyLambdaProbabilityHistogram histogram(5, 3);
  histogram.biasFactor = {-2.0, 0.5, 1.0};
  histogram.setCurrentBin(0);

  // alone in the box, decoupled: the sample counts one, whatever the bias of its bin, and so does its density
  histogram.sampleHistogram(0, 2.0, 10.0, true, 1.0, 1.0);
  EXPECT_DOUBLE_EQ(histogram.bookKeepingLambda[0][0], 1.0);
  EXPECT_DOUBLE_EQ(histogram.bookKeepingDUdlambda[0][0].first, 10.0);
  EXPECT_DOUBLE_EQ(histogram.bookKeepingDUdlambda[0][0].second, 1.0);
  EXPECT_DOUBLE_EQ(histogram.density.averaged(0), 2.0);

  // coupled: the lambda is counted, the density of that configuration is not
  histogram.setCurrentBin(2);
  histogram.sampleHistogram(0, 50.0, 10.0, true, 1.0, 0.0);
  EXPECT_DOUBLE_EQ(histogram.bookKeepingLambda[0][2], 1.0);
  EXPECT_DOUBLE_EQ(histogram.density.averaged(0), 2.0);

  // beside another fractional molecule that is coupled: no sample of this lambda either
  histogram.sampleHistogram(1, 1.0, 10.0, true, 0.0, 0.0);
  EXPECT_DOUBLE_EQ(histogram.bookKeepingLambda[1][2], 0.0);
  EXPECT_DOUBLE_EQ(histogram.bookKeepingDUdlambda[1][2].second, 0.0);

  // a box without the fractional molecule does not count
  histogram.sampleHistogram(3, 1.0, 10.0, false, 1.0, 1.0);
  EXPECT_DOUBLE_EQ(histogram.bookKeepingLambda[3][2], 0.0);
}

// The energy a finite-cutoff charge method gives the isolated molecule is in the free energy along lambda and in
// the integral of dU/dlambda, and is no excess chemical potential: both estimates take it off.
TEST(PROPERTY_SAMPLING, the_excess_chemical_potential_along_lambda_is_less_the_energy_of_the_isolated_molecule)
{
  const double beta = 1.0 / 300.0;
  PropertyLambdaProbabilityHistogram histogram(1, 3);
  for (std::size_t bin = 0; bin != 3; ++bin)
  {
    histogram.setCurrentBin(bin);
    histogram.sampleHistogram(0, 1.0e-3, -240.0, true, 1.0, bin == 0 ? 1.0 : 0.0);
  }
  // equal visits and no bias: no free-energy difference; a constant dU/dlambda of -240 integrates to -240
  EXPECT_NEAR(histogram.averagedExcessChemicalPotential(beta), 0.0, 1.0e-12);
  EXPECT_NEAR(histogram.averagedExcessChemicalPotentialDUdlambda(beta), -240.0, 1.0e-10);
  histogram.isolatedMoleculeEnergy = -240.0;
  EXPECT_NEAR(histogram.averagedExcessChemicalPotential(beta), 240.0, 1.0e-10);
  EXPECT_NEAR(histogram.averagedExcessChemicalPotentialDUdlambda(beta), 0.0, 1.0e-10);
}

// The pair energies of two components are booked half on (A, B) and half on (B, A), and the report of the pair
// adds the two. The tail correction was booked whole on (A, B): the report doubled it.
TEST(PROPERTY_SAMPLING, the_tail_correction_between_two_components_is_booked_like_their_pair_energy)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, false, true, false);
  const std::uint16_t type = static_cast<std::uint16_t>(*forceField.findPseudoAtom("CH4"));
  const auto methane = [&](std::string name, std::uint8_t componentId)
  {
    return Component(forceField, std::move(name), 190.564, 4599200, 0.01142,
                     {Atom({0, 0, 0}, 0.0, 1.0, 0, type, componentId, false, false)}, {}, {}, 5, 21, {}, std::nullopt,
                     false);
  };
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {},
                {methane("first", 0), methane("second", 1)}, {}, {7, 11}, 5);

  const RunningEnergy total = system.computeTotalEnergies();
  ASSERT_NE(total.tail, 0.0);
  EnergyStatus status = system.computeMolecularPressure().first;

  const double firstFirst = status.componentEnergy(0, 0).VanDerWaalsTailCorrection.energy;
  const double secondSecond = status.componentEnergy(1, 1).VanDerWaalsTailCorrection.energy;
  const double firstSecond = status.componentEnergy(0, 1).VanDerWaalsTailCorrection.energy;
  const double secondFirst = status.componentEnergy(1, 0).VanDerWaalsTailCorrection.energy;
  EXPECT_NEAR(firstSecond, secondFirst, 1.0e-12 * std::abs(firstSecond));
  EXPECT_NEAR(firstFirst + secondSecond + firstSecond + secondFirst, total.tail, 1.0e-10 * std::abs(total.tail));
  // identical species: the tail energies go as the products of the counts, 7 x 7 : 11 x 11 : 2 x 7 x 11
  EXPECT_NEAR((firstSecond + secondFirst) / firstFirst, 2.0 * 7.0 * 11.0 / (7.0 * 7.0), 1.0e-10);
  EXPECT_NEAR(secondSecond / firstFirst, 121.0 / 49.0, 1.0e-10);
}

// The structural samplers take the weight of the configuration, as the thermodynamic averages do: under a biased
// walk a configuration counts with its weight (they counted every configuration once, so their results were those
// of the biased walk and disagreed with the reweighted loadings).
TEST(PROPERTY_SAMPLING, the_conventional_rdf_counts_a_configuration_with_its_weight)
{
  const SimulationBox box(20.0, 20.0, 20.0);
  auto pairAt = [](double distance)
  {
    std::vector<Atom> atoms(2);
    atoms[0].position = double3(5.0, 5.0, 5.0);
    atoms[1].position = double3(5.0 + distance, 5.0, 5.0);
    atoms[1].moleculeId = 1;
    return atoms;
  };
  std::vector<Atom> near = pairAt(2.1);
  std::vector<Atom> far = pairAt(4.1);
  std::vector<Atom> noFramework{};

  PropertyConventionalRadialDistributionFunction rdf(1, 1, 40, 10.0, 1, std::nullopt);
  rdf.sample(box, noFramework, near, 0, 0, 3.0);
  rdf.sample(box, noFramework, far, 1, 0, 1.0);

  // the pair at 2.1 counts three times the pair at 4.1: 3/4 and 1/4 of the weighted pairs, over the shell volume
  const auto results = rdf.result();
  const std::vector<double>& g = std::get<1>(results[0][0]);
  const double deltaR = 0.25;
  auto expected = [&](std::size_t bin, double fraction)
  {
    // the volume of the shell between bin dr and (bin + 1) dr (not that of the mid-point radius times dr)
    const double inner = static_cast<double>(bin) * deltaR;
    const double outer = inner + deltaR;
    const double shell = (4.0 / 3.0) * std::numbers::pi * (outer * outer * outer - inner * inner * inner);
    return fraction * box.volume / shell;
  };
  EXPECT_NEAR(g[8], expected(8, 0.75), 1e-9 * expected(8, 0.75));
  EXPECT_NEAR(g[16], expected(16, 0.25), 1e-9 * expected(16, 0.25));

  // a configuration with a fractional molecule only is no sample
  std::vector<Atom> fractionalOnly(1);
  fractionalOnly[0].isFractional = true;
  const double volumeSamples = rdf.volumeSampleCount;
  rdf.sample(box, noFramework, fractionalOnly, 2, 0, 1.0);
  EXPECT_DOUBLE_EQ(rdf.volumeSampleCount, volumeSamples);
}

TEST(PROPERTY_SAMPLING, the_density_grid_counts_a_configuration_with_its_weight)
{
  const SimulationBox box(20.0, 20.0, 20.0);
  PropertyDensityGrid grid(0, 1, int3(4, 4, 4), 1, 1, {}, PropertyDensityGrid::Normalization::NumberDensity,
                           PropertyDensityGrid::Binning::Standard);
  std::vector<Atom> one(1);
  one[0].position = double3(1.0, 1.0, 1.0);
  std::vector<Atom> three(3);
  for (Atom& atom : three) atom.position = double3(11.0, 11.0, 11.0);

  grid.sample(std::nullopt, box, one, 0, 3.0);
  grid.sample(std::nullopt, box, three, 1, 1.0);

  // the weighted number of atoms over the weight: (3 * 1 + 1 * 3) / 4
  const double atoms = std::accumulate(grid.grid_cell.begin(), grid.grid_cell.end(), 0.0);
  EXPECT_DOUBLE_EQ(atoms / grid.weightSum, 1.5);
  EXPECT_DOUBLE_EQ(grid.volumeSum / grid.weightSum, box.volume);
}

// A point on the boundary of two voxels belongs half to each of them. The equitable binning took the voxel of
// the point as ceil(g), which for a point on a boundary is the voxel below it: the two halves went to the voxels
// one to the left, and at the first boundary one half went to the last voxel, across the box.
TEST(PROPERTY_SAMPLING, the_equitable_density_grid_splits_a_point_on_a_voxel_boundary_over_its_two_voxels)
{
  const SimulationBox box(20.0, 20.0, 20.0);
  auto depositAt = [&](double x)
  {
    PropertyDensityGrid grid(0, 1, int3(4, 4, 4), 1, 1, {}, PropertyDensityGrid::Normalization::NumberDensity,
                             PropertyDensityGrid::Binning::Equitable);
    std::vector<Atom> atom(1);
    // (the centre of the first voxel along y and z: all of the weight in that voxel)
    atom[0].position = double3(x, 2.5, 2.5);
    grid.sample(std::nullopt, box, atom, 0, 1.0);
    // the weight per voxel along x
    std::array<double, 4> alongX{};
    for (std::size_t i = 0; i < 4; ++i)
      for (std::size_t j = 0; j < 16; ++j) alongX[i] += grid.grid_cell[16 * i + j];
    EXPECT_NEAR(grid.grid_cell[0] + grid.grid_cell[16] + grid.grid_cell[32] + grid.grid_cell[48], 1.0, 1e-12);
    return alongX;
  };

  // the boundary of the voxels 1 and 2 (the special position 1/2)
  std::array<double, 4> weights = depositAt(10.0);
  EXPECT_NEAR(weights[1], 0.5, 1e-12);
  EXPECT_NEAR(weights[2], 0.5, 1e-12);
  // the boundary of the voxels 0 and 1
  weights = depositAt(5.0);
  EXPECT_NEAR(weights[0], 0.5, 1e-12);
  EXPECT_NEAR(weights[1], 0.5, 1e-12);
  EXPECT_NEAR(weights[3], 0.0, 1e-12);
  // the origin is the boundary of the last voxel and the first
  weights = depositAt(0.0);
  EXPECT_NEAR(weights[3], 0.5, 1e-12);
  EXPECT_NEAR(weights[0], 0.5, 1e-12);
  // and the binning is continuous across a boundary
  weights = depositAt(10.0 + 1e-9);
  EXPECT_NEAR(weights[1], 0.5, 1e-6);
  EXPECT_NEAR(weights[2], 0.5, 1e-6);
}

// An empty box has no fugacity: the ideal-gas chemical potential is minus infinity. With that term left at zero,
// the excess chemical potential alone was turned into a fugacity.
TEST(PROPERTY_SAMPLING, the_lambda_histogram_reports_no_fugacity_for_an_empty_box)
{
  const double beta = 1.0 / 300.0;
  PropertyLambdaProbabilityHistogram histogram(2, 5);
  for (std::size_t block = 0; block < 2; ++block)
  {
    for (std::size_t bin = 0; bin < 5; ++bin)
    {
      histogram.bookKeepingLambda[block][bin] = 100.0 * static_cast<double>(bin + 1);
      histogram.bookKeepingDUdlambda[block][bin] = {-50.0, 1.0};
    }
  }
  // (no density sample: no integer molecule was ever in the box)
  EXPECT_DOUBLE_EQ(histogram.averageFugacity(beta, 0.0).first, 0.0);
  EXPECT_DOUBLE_EQ(histogram.averageFugacityDUdlambda(beta).first, 0.0);

  // with molecules it is exp(beta mu) / beta
  histogram.density.addSample(0, 0.01, 1.0);
  histogram.density.addSample(1, 0.01, 1.0);
  EXPECT_GT(histogram.averageFugacity(beta, 0.0).first, 0.0);
  EXPECT_GT(histogram.averageFugacityDUdlambda(beta).first, 0.0);

  // a block that did not visit every lambda has no integral over lambda: it takes no part in the error
  histogram.bookKeepingDUdlambda[1][2] = {0.0, 0.0};
  EXPECT_TRUE(histogram.blockSampledAtEveryLambda(0));
  EXPECT_FALSE(histogram.blockSampledAtEveryLambda(1));
}

// With a fixed number of molecules the insertion gives F(N + 1) - F(N): the fugacity is (N + 1) / (beta <V W>),
// with beta mu_ex = -ln(<V W> / <V>) where the volume fluctuates. Paired with <N / V> and <W>, the fugacity was
// low by N / (N + 1) (none for an empty box), and off by the covariance of V and W.
TEST(PROPERTY_SAMPLING, widom_insertions_into_a_fixed_number_of_molecules_use_one_molecule_more_and_the_volume_weight)
{
  const double beta = 1.0 / 300.0;
  PropertyWidom closed(1);
  // a box that breathes: no room in the small one
  closed.addWidomSample(0, 0.0, 4, 800.0, 1.0, true);
  closed.addWidomSample(0, 1.0, 4, 1600.0, 1.0, true);
  const WidomData mu = closed.averagedChemicalPotential(beta);
  // <V W> = 800, <V> = 1200, N + 1 = 5
  EXPECT_NEAR(mu.excess, -std::log(800.0 / 1200.0) / beta, 1.0e-9);
  EXPECT_NEAR(mu.idealGas, std::log(5.0 / 1200.0) / beta, 1.0e-9);
  EXPECT_NEAR(mu.total, std::log(5.0 / 800.0) / beta, 1.0e-9);

  // an empty box of a fixed number of molecules has an estimate: one molecule in the volume
  PropertyWidom empty(1);
  empty.addWidomSample(0, 0.5, 0, 1000.0, 1.0, true);
  EXPECT_NEAR(empty.averagedChemicalPotential(beta).total, std::log(1.0 / 500.0) / beta, 1.0e-9);

  // an open ensemble keeps <N / V> and <W>
  PropertyWidom open(1);
  open.addWidomSample(0, 0.5, 4, 1000.0, 1.0);
  EXPECT_NEAR(open.averagedChemicalPotential(beta).idealGas, std::log(4.0 / 1000.0) / beta, 1.0e-9);
  EXPECT_NEAR(open.averagedChemicalPotential(beta).excess, -std::log(0.5) / beta, 1.0e-9);
}

// The self term of the modified shifted force is half the limit of the pair term less 1/r at r = 0: for beta -> 0
// it is that of the damped shifted force, and it has no pole in beta. The exponential term carried the derivative
// of the long-range part in the place of that of the short-range part, which left exp(-beta r_c) / (2 beta r_c^2).
TEST(PROPERTY_SAMPLING, the_self_energy_of_the_modified_shifted_force_goes_to_the_damped_shifted_force)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  forceField.EwaldAlpha = 0.2;
  forceField.chargeMethod = ForceField::ChargeMethod::DampedShiftedForce;
  const double dsf = Potentials::coulombSelfEnergyPrefactor(forceField);

  forceField.chargeMethod = ForceField::ChargeMethod::ModifiedShiftedForce;
  forceField.modifiedShiftedForceBeta = 1.0e-7;
  EXPECT_NEAR(Potentials::coulombSelfEnergyPrefactor(forceField), dsf, 1.0e-7 * std::abs(dsf));

  // closed form at a finite beta: -(1/2) [erfc(a rc)/rc + 2 a/sqrt(pi) + phi_sr'(rc) (exp(-beta rc) - 1) / beta]
  forceField.modifiedShiftedForceBeta = 0.3;
  const double alpha = 0.2, cutoff = forceField.cutOffCoulomb, b = 0.3;
  const double erfc = std::erfc(alpha * cutoff);
  const double shortRangePrime = -erfc / (cutoff * cutoff) - 2.0 * alpha * std::exp(-alpha * alpha * cutoff * cutoff) *
                                                                 std::numbers::inv_sqrtpi / cutoff;
  const double expected = -0.5 * (erfc / cutoff + 2.0 * alpha * std::numbers::inv_sqrtpi +
                                  shortRangePrime * (std::exp(-b * cutoff) - 1.0) / b);
  EXPECT_NEAR(Potentials::coulombSelfEnergyPrefactor(forceField), expected, 1.0e-14);
  // of the size of the damped-shifted-force term, not exp(-beta r_c) / (2 beta r_c^2) away from it
  EXPECT_NEAR(Potentials::coulombSelfEnergyPrefactor(forceField), dsf, 1.0e-3);
}

// The averages of a box with a fractional molecule are those of its integer molecules: taken where the
// fractional molecule is decoupled, and, where the volume changes, less the factor V that a volume move gives the
// scaled centre of mass of the fractional slot. A box of fixed volume has no such factor, and a pinned lambda is
// the state point asked for.
TEST(PROPERTY_SAMPLING, the_weight_of_a_configuration_is_that_of_the_integer_molecules)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, false, true, false);
  const std::uint16_t type = static_cast<std::uint16_t>(*forceField.findPseudoAtom("CH4"));
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::SwapCFCMC, 1.0);
  const Component methane(forceField, "methane", 190.564, 4599200, 0.01142,
                          {Atom({0, 0, 0}, 0.0, 1.0, 0, type, 0, false, false)}, {}, {}, 5, 21, probabilities,
                          std::nullopt, false);
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {methane}, {}, {7}, 5);
  ASSERT_TRUE(system.usesGCLambda(0uz));
  Component& component = system.components[0];
  std::ranges::fill(component.lambdaGC.biasFactor, 3.0);

  component.lambdaGC.setCurrentBin(0);
  EXPECT_FALSE(system.volumeFluctuates());
  EXPECT_DOUBLE_EQ(system.weight(), 1.0);
  component.lambdaGC.setCurrentBin(10);
  EXPECT_DOUBLE_EQ(system.weight(), 0.0);
  // its own histogram is sampled at every lambda
  EXPECT_DOUBLE_EQ(system.decoupledWeight(&component.lambdaGC), 1.0);

  // a volume move: one V per fractional slot
  system.mc_moves_probabilities.setProbability(Move::Types::VolumeChange, 1.0);
  ASSERT_TRUE(system.volumeFluctuates());
  component.lambdaGC.setCurrentBin(0);
  EXPECT_NEAR(system.weight() * 27000.0, 1.0, 1.0e-12);
  EXPECT_DOUBLE_EQ(system.decoupledWeight(nullptr), 1.0);

  // the number of molecules of a component with a swap move is not fixed; without one it is
  EXPECT_FALSE(system.numberOfMoleculesIsFixed(0uz));
  component.mc_moves_probabilities.setProbability(Move::Types::SwapCFCMC, 0.0);
  component.mc_moves_probabilities.setProbability(Move::Types::WidomCFCMC, 1.0);
  EXPECT_TRUE(system.numberOfMoleculesIsFixed(0uz));
}

// Whether the number of molecules of a component is fixed selects its fugacity estimator (N + 1 over <V W> against
// <N / V> over <W>). It is read from the moves of every component and from the reactions the component takes part
// in: the partner of a pair swap and the target of an identity change fluctuate through the table of another
// component, an inert species of a reactive system does not fluctuate at all, and neither does the component of a
// transition-matrix window of a single molecule count.
TEST(PROPERTY_SAMPLING, the_number_of_molecules_is_fixed_unless_a_move_or_a_reaction_changes_it)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, false, true, false);
  const std::uint16_t type = static_cast<std::uint16_t>(*forceField.findPseudoAtom("CH4"));
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Widom, 1.0);
  const auto bead = [&](const std::string& name)
  {
    return Component(forceField, name, 190.564, 4599200, 0.01142, {Atom({0, 0, 0}, 0.0, 1.0, 0, type, 0, false, false)},
                     {}, {}, 5, 21, probabilities, std::nullopt, false);
  };
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {},
                {bead("a"), bead("b"), bead("c")}, {}, {3, 3, 3}, 5);
  for (std::size_t componentId = 0; componentId < 3; ++componentId)
    EXPECT_TRUE(system.numberOfMoleculesIsFixed(componentId));

  // the partner of a pair swap that is configured on the other species only
  system.components[0].pairComponentId = 1uz;
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::PairSwap, 1.0);
  EXPECT_FALSE(system.numberOfMoleculesIsFixed(0uz));
  EXPECT_FALSE(system.numberOfMoleculesIsFixed(1uz));
  EXPECT_TRUE(system.numberOfMoleculesIsFixed(2uz));
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::PairSwap, 0.0);
  system.components[0].pairComponentId.reset();

  // the satellites of a group swap
  system.components[0].groupComponentIds = {2uz};
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::GroupSwapCBMC, 1.0);
  EXPECT_FALSE(system.numberOfMoleculesIsFixed(0uz));
  EXPECT_TRUE(system.numberOfMoleculesIsFixed(1uz));
  EXPECT_FALSE(system.numberOfMoleculesIsFixed(2uz));
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::GroupSwapCBMC, 0.0);
  system.components[0].groupComponentIds.clear();

  // the target of an identity change
  system.components[0].identityChanges = {1uz};
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::IdentityChangeCBMC, 1.0);
  EXPECT_FALSE(system.numberOfMoleculesIsFixed(0uz));
  EXPECT_FALSE(system.numberOfMoleculesIsFixed(1uz));
  EXPECT_TRUE(system.numberOfMoleculesIsFixed(2uz));
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::IdentityChangeCBMC, 0.0);
  system.components[0].identityChanges.clear();

  // a reaction a <-> b with c as an inert solvent: nothing changes while no reaction move is on
  system.reactions.list.emplace_back(0uz, std::vector<std::size_t>{1, 0, 0}, std::vector<std::size_t>{0, 1, 0});
  for (std::size_t componentId = 0; componentId < 3; ++componentId)
    EXPECT_TRUE(system.numberOfMoleculesIsFixed(componentId));
  system.mc_moves_probabilities.setProbability(Move::Types::ReactionCBMC, 1.0);
  EXPECT_FALSE(system.numberOfMoleculesIsFixed(0uz));
  EXPECT_FALSE(system.numberOfMoleculesIsFixed(1uz));
  EXPECT_TRUE(system.numberOfMoleculesIsFixed(2uz));
  // a catalyst, with the same stoichiometry on both sides, is taken out and put back by the same move
  system.reactions.list.clear();
  system.reactions.list.emplace_back(0uz, std::vector<std::size_t>{1, 0, 1}, std::vector<std::size_t>{0, 1, 1});
  EXPECT_FALSE(system.numberOfMoleculesIsFixed(0uz));
  EXPECT_FALSE(system.numberOfMoleculesIsFixed(1uz));
  EXPECT_TRUE(system.numberOfMoleculesIsFixed(2uz));
  system.mc_moves_probabilities.setProbability(Move::Types::ReactionCBMC, 0.0);
  system.reactions.list.clear();

  // a transition-matrix window of one molecule count refuses every swap of the tracked component
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::Swap, 1.0);
  ASSERT_FALSE(system.numberOfMoleculesIsFixed(0uz));
  system.tmmc.doTMMC = true;
  ASSERT_EQ(system.tmmcComponent(), 0uz);
  system.tmmc.minMacrostate = 3uz;
  system.tmmc.maxMacrostate = 3uz;
  EXPECT_TRUE(system.numberOfMoleculesIsFixed(0uz));
  // a wider window, or one the walls of which are open, does not
  system.tmmc.maxMacrostate = 4uz;
  EXPECT_FALSE(system.numberOfMoleculesIsFixed(0uz));
  system.tmmc.maxMacrostate = 3uz;
  system.tmmc.rejectOutOfBound = false;
  EXPECT_FALSE(system.numberOfMoleculesIsFixed(0uz));
}

TEST(PROPERTY_SAMPLING, thermodynamic_integration_uses_physical_nodes_and_the_vdw_endpoint)
{
  PropertyLambdaProbabilityHistogram h(1, 5);
  h.physicalLambda = {0, 0.1, 0.2, 0.35, 1};
  EXPECT_NEAR(h.simpsonIntegral({0, 0.01, 0.04, 0.1225, 1}), 1.0 / 3.0, 1.e-13);
  h.vdwOnlyGrid = true;
  // dU/dlambda = lambda (0.5 - lambda) below 0.5 and zero above.
  EXPECT_NEAR(h.simpsonIntegral({0, 0.04, 0.06, 0.0525, 0}), 1.0 / 48.0, 1.e-13);
}

// The density of a lambda histogram, and with it the fugacity, is that of a box without the fractional molecules of
// the other lambdas. A decoupled molecule still favours a large box (a factor V in the weight of a volume move), which
// was not taken out for the molecules of the other lambdas: the densities of a mixture at constant pressure were those
// of a larger box.
TEST(PROPERTY_SAMPLING, the_density_of_a_lambda_is_without_the_volume_factor_of_the_other_lambdas)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, false, true, false);
  const std::uint16_t type = static_cast<std::uint16_t>(*forceField.findPseudoAtom("CH4"));
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::SwapCFCMC, 1.0);
  const auto methane = [&](const std::string& name)
  {
    return Component(forceField, name, 190.564, 4599200, 0.01142, {Atom({0, 0, 0}, 0.0, 1.0, 0, type, 0, false, false)},
                     {}, {}, 5, 21, probabilities, std::nullopt, false);
  };

  // the samples of two volumes: 'integers' molecules each, every fractional molecule decoupled
  const std::array<double, 2> lengths{30.0, 45.0};
  const auto sampledDensities = [&](const std::vector<Component>& components, const std::vector<std::size_t>& integers)
  {
    System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, components, {}, integers, 5);
    system.mc_moves_probabilities.setProbability(Move::Types::VolumeChange, 1.0);
    for (Component& component : system.components) component.lambdaGC.setCurrentBin(0);
    for (const double length : lengths)
    {
      system.simulationBox = SimulationBox(length, length, length);
      system.sampleProperties(0, 0, 0);
    }
    std::vector<double> densities;
    for (const Component& component : system.components) densities.push_back(component.lambdaGC.averagedDensity(0));
    return densities;
  };
  const auto expectedDensity = [&](double molecules, double slotsOfOtherLambdas)
  {
    double sum = 0.0, sumOfWeights = 0.0;
    for (const double length : lengths)
    {
      const double volume = length * length * length;
      const double weight = std::pow(volume, -slotsOfOtherLambdas);
      sum += weight * molecules / volume;
      sumOfWeights += weight;
    }
    return sum / sumOfWeights;
  };

  // one component: its own fractional molecule is part of the identity, and the samples have equal weights
  const std::vector<double> pure = sampledDensities({methane("a")}, {4});
  EXPECT_NEAR(pure[0], expectedDensity(4.0, 0.0), 1.0e-12 * pure[0]);

  // two components: for each of them the fractional molecule of the other
  const std::vector<double> mixture = sampledDensities({methane("a"), methane("b")}, {3, 5});
  EXPECT_NEAR(mixture[0], expectedDensity(3.0, 1.0), 1.0e-12 * mixture[0]);
  EXPECT_NEAR(mixture[1], expectedDensity(5.0, 1.0), 1.0e-12 * mixture[1]);
}
