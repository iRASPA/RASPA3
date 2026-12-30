#include <gtest/gtest.h>

import std;

import archive;
import atom;
import blocking_pockets;
import component;
import double3;
import double4;
import forcefield;
import framework;
import int3;
import mc_moves_move_types;
import mc_moves_probabilities;
import monte_carlo;
import property_lambda_probability_histogram;
import pseudo_atom;
import randomnumbers;
import reaction;
import simulationbox;
import system;
import vdwparameters;

// The excess chemical potential of a component with blocking pockets. A decoupled molecule has the whole volume and a
// coupled one the part outside the pockets. The lambda histogram counts both ends and has the free energy of that
// step; the integral of dU/dlambda does not, and is completed with -ln f / beta, with f the fraction of the decoupled
// molecules outside the pockets. A molecule without interactions has nothing else:
// mu_ex = -ln(1 - V_pocket / V) / beta.

namespace
{

constexpr double cellLength = 20.0;
constexpr double pocketRadius = 7.0;
constexpr double openFraction =
    1.0 - 4.0 / 3.0 * std::numbers::pi * pocketRadius * pocketRadius * pocketRadius /
              (cellLength * cellLength * cellLength);

ForceField makeForceFieldWithoutInteractions()
{
  return ForceField({{"wall", true, 1.0, 0.0, 0.0, 1, false}, {"bead", false, 1.0, 0.0, 0.0, 1, false}},
                    {{0.0, 1.0}, {0.0, 1.0}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, false, false,
                    false);
}

Component makeBead(const ForceField& forceField, const std::string& name, const std::vector<Move::Types>& moves)
{
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::RandomTranslation, 1.0);
  for (Move::Types move : moves) probabilities.setProbability(move, 1.0);
  Component bead(forceField, name, 190.564, 4599200, 0.01142, {Atom({0, 0, 0}, 0.0, 1.0, 0, 1, 0, false, false)}, {},
                 {}, 5, 11, probabilities, std::nullopt, false);
  bead.blockingPockets.push_back(double4(0.5, 0.5, 0.5, pocketRadius));
  bead.lambdaGC.computeDUdlambda = true;
  return bead;
}

System makeSystem(const std::vector<Component>& components, const ForceField& forceField)
{
  const Framework framework(forceField, "box", SimulationBox(cellLength, cellLength, cellLength), 1,
                            {Atom({0, 0, 0}, 0.0, 1.0, 0, 0, 0, false, true)}, int3(1, 1, 1));
  // (a pressure with about one molecule in the box, for the moves that exchange molecules)
  return System(forceField, std::nullopt, false, 300.0, 5.0e5, 1.0, {framework}, components, {},
                std::vector<std::size_t>(components.size(), 0uz), 5);
}

template <typename T>
T throughArchive(const T& original, std::string_view name)
{
  const std::filesystem::path path = std::filesystem::temp_directory_path() / std::format("raspa3_{}.bin", name);
  T restored{};
  {
    std::ofstream stream(path, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << original;
  }
  {
    std::ifstream stream(path, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> restored;
  }
  std::filesystem::remove(path);
  return restored;
}

constexpr double beta = 0.5;

// every bin sampled, with 'open' of the 100 samples at lambda = 0 outside the pockets
PropertyLambdaProbabilityHistogram makeHistogram(const std::vector<std::size_t>& openPerBlock)
{
  PropertyLambdaProbabilityHistogram histogram(openPerBlock.size(), 5);
  histogram.computeDUdlambda = true;
  for (std::size_t block = 0; block < openPerBlock.size(); ++block)
  {
    for (std::size_t bin = 0; bin < 5; ++bin)
    {
      histogram.setCurrentBin(bin);
      for (std::size_t sample = 0; sample < 100; ++sample)
      {
        // inside the framework dU/dlambda of a decoupled molecule is large
        const bool outside = bin != 0 || sample < openPerBlock[block];
        histogram.sampleHistogram(block, 0.0, outside ? 3.0 : 1.0e6, true, 1.0, 1.0, outside);
      }
    }
  }
  return histogram;
}

class POCKET_FREE_ENERGY : public testing::TestWithParam<Move::Types>
{
};

}  // namespace

TEST(BLOCKING_POCKET_FREE_ENERGY, a_pocket_does_not_act_on_a_decoupled_molecule_and_has_its_full_radius_above)
{
  const ForceField forceField = makeForceFieldWithoutInteractions();
  const System system = makeSystem({makeBead(forceField, "bead", {})}, forceField);
  std::vector<Atom> molecule{Atom({10.0, 10.0, 10.0 + 0.99 * pocketRadius}, 0.0, 1.0, 0, 1, 0, false, false)};
  for (double scaling : {1.0, 0.5, 0.01, 1.0e-6})
  {
    molecule.front().scalingVDW = scaling;
    EXPECT_TRUE(system.insideBlockedPockets(system.components[0], molecule)) << scaling;
  }
  molecule.front().scalingVDW = 0.0;
  EXPECT_FALSE(system.insideBlockedPockets(system.components[0], molecule));
  molecule.front().scalingVDW = 1.0;
  molecule.front().position.z = 10.0 + 1.01 * pocketRadius;
  EXPECT_FALSE(system.insideBlockedPockets(system.components[0], molecule));
}

// The automatic pockets are the whole sodalite cages of FAU. They were the positions of the centre of the helium, a
// sphere of 1.9 Angstrom in a cage with 2.5 Angstrom of room at its centre: a partly coupled molecule, or a small atom
// of a molecule, sat around it.
TEST(BLOCKING_POCKET_FREE_ENERGY, the_automatic_pockets_are_the_whole_cavities)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const Framework framework = Framework::makeFAU(forceField, int3(1, 1, 1));
  const std::vector<double4> pockets = BlockingPockets::compute(framework, forceField);
  ASSERT_EQ(pockets.size(), 8uz);

  constexpr double helium = 0.5 * BlockingPockets::heliumProbeSizeParameter;
  const SimulationBox& box = framework.simulationBox;
  RandomNumber random(5uz);
  std::size_t inCage = 0, inChannel = 0;
  for (std::size_t i = 0; i < 40000; ++i)
  {
    const double3 position = box.cell * double3(random.uniform(), random.uniform(), random.uniform());
    double clearance = std::numeric_limits<double>::max();
    for (const Atom& atom : framework.unitCellAtoms)
    {
      const std::size_t type = static_cast<std::size_t>(atom.type);
      const double3 delta = box.applyPeriodicBoundaryConditions(position - atom.position);
      clearance = std::min(clearance, delta.length() - 0.5 * forceField(type, type).sizeParameter());
    }
    if (clearance < helium) continue;
    double toCentre = std::numeric_limits<double>::max(), radius = 0.0;
    for (const double4& pocket : pockets)
    {
      const double3 delta =
          box.applyPeriodicBoundaryConditions(position - box.cell * double3(pocket.x, pocket.y, pocket.z));
      if (delta.length() < toCentre) toCentre = delta.length(), radius = pocket.w;
    }
    if (toCentre < 4.0)
    {
      ++inCage;
      EXPECT_LE(toCentre + helium, radius + 1.0e-6);
    }
    else
    {
      ++inChannel;
      EXPECT_GE(toCentre - helium, radius - 1.0e-6);
    }
  }
  EXPECT_GT(inCage, 100uz);
  EXPECT_GT(inChannel, 1000uz);
}

TEST(BLOCKING_POCKET_FREE_ENERGY, the_integral_is_completed_with_the_fraction_of_open_samples)
{
  const PropertyLambdaProbabilityHistogram histogram = makeHistogram({50, 40, 60, 50, 50});
  EXPECT_TRUE(histogram.pathIsRestricted());
  EXPECT_NEAR(histogram.endSamples(0uz).openFraction(), 0.5, 1e-12);
  // the samples inside the pockets are not in the first point of the integrand
  EXPECT_NEAR(histogram.averagedDUdlambda().front(), 3.0, 1e-12);
  EXPECT_NEAR(histogram.averagedDUdlambda(1).front(), 3.0, 1e-12);
  EXPECT_NEAR(histogram.averagedExcessChemicalPotentialDUdlambda(beta), 3.0 - std::log(0.5) / beta, 1e-10);
  EXPECT_NEAR(histogram.averagedExcessChemicalPotentialDUdlambda(1, beta), 3.0 - std::log(0.4) / beta, 1e-10);
  EXPECT_NEAR(histogram.averagedExcessChemicalPotentialDUdlambda(2, beta), 3.0 - std::log(0.6) / beta, 1e-10);
  // the scatter of the fraction over the blocks is in the error
  EXPECT_GT(histogram.averageExcessChemicalPotentialDUdlambda(beta).second, 0.1);

  // without pockets nothing changes
  const PropertyLambdaProbabilityHistogram open = makeHistogram({100, 100, 100});
  EXPECT_FALSE(open.pathIsRestricted());
  EXPECT_DOUBLE_EQ(open.averagedPocketFreeEnergy(beta), 0.0);
  EXPECT_NEAR(open.averagedExcessChemicalPotentialDUdlambda(beta), 3.0, 1e-12);

  // a block without a sample outside the pockets has no estimate; the run does
  const PropertyLambdaProbabilityHistogram closed = makeHistogram({50, 0, 50});
  EXPECT_FALSE(closed.blockSampledAtEveryLambda(1));
  EXPECT_DOUBLE_EQ(closed.averagedExcessChemicalPotentialDUdlambda(1, beta), 0.0);
  EXPECT_TRUE(closed.sampledAtEveryLambda());
  EXPECT_FALSE(makeHistogram({0, 0, 0}).sampledAtEveryLambda());
}

// The reactants of a parallel reaction are decoupled at lambda = 1: the path ends by giving them the volume back.
TEST(BLOCKING_POCKET_FREE_ENERGY, molecules_that_decouple_at_the_end_of_the_path_enter_with_the_opposite_sign)
{
  PropertyLambdaProbabilityHistogram histogram(1, 3);
  histogram.computeDUdlambda = true;
  for (std::size_t bin = 0; bin < 3; ++bin)
  {
    histogram.setCurrentBin(bin);
    for (std::size_t sample = 0; sample < 100; ++sample)
      histogram.sampleHistogram(0, 0.0, 0.0, true, 1.0, 1.0, sample < (bin == 0 ? 80uz : bin == 1 ? 100uz : 20uz));
  }
  EXPECT_NEAR(histogram.averagedPocketFreeEnergy(beta), (std::log(0.2) - std::log(0.8)) / beta, 1e-12);
}

TEST(BLOCKING_POCKET_FREE_ENERGY, the_counts_are_in_the_restart_file_and_start_at_zero_from_an_older_one)
{
  PropertyLambdaProbabilityHistogram original = makeHistogram({50, 40, 60});
  EXPECT_EQ(throughArchive(original, "pocket_histogram"), original);

  original.versionNumber = 1;
  PropertyLambdaProbabilityHistogram older = throughArchive(original, "pocket_histogram_version_1");
  EXPECT_EQ(older.versionNumber, 2uz);
  ASSERT_EQ(older.bookKeepingEnds.size(), 3uz);
  EXPECT_FALSE(older.pathIsRestricted());
  EXPECT_DOUBLE_EQ(older.averagedPocketFreeEnergy(beta), 0.0);
  older.setCurrentBin(0);
  for (bool outside : {true, false}) older.sampleHistogram(0, 0.0, 3.0, true, 1.0, 1.0, outside);
  EXPECT_NEAR(older.averagedPocketFreeEnergy(beta), -std::log(0.5) / beta, 1e-12);
}

// Only the decoupled molecules of the path itself count, and every one of them.
TEST(BLOCKING_POCKET_FREE_ENERGY, the_decoupled_molecules_are_those_of_the_path)
{
  const ForceField forceField = makeForceFieldWithoutInteractions();
  System system = makeSystem({makeBead(forceField, "a", {Move::Types::SwapCFCMC}),
                              makeBead(forceField, "b", {Move::Types::SwapCFCMC})},
                             forceField);
  const std::array<std::uint8_t, 2> groups{system.components[0].lambdaGC.dUdlambdaGroupId,
                                           system.components[1].lambdaGC.dUdlambdaGroupId};
  ASSERT_NE(groups[0], groups[1]);
  const auto place = [&](std::size_t componentId, double3 position, double scaling)
  {
    const std::size_t slot = system.indexOfFractionalMoleculeForMove(Move::Types::SwapCFCMC, componentId);
    for (Atom& atom : system.spanOfMolecule(componentId, slot))
    {
      atom.position = position;
      atom.setScalingToFractional(scaling, groups[componentId]);
    }
  };
  const double3 inside(10.0, 10.0, 10.0), outside(1.0, 1.0, 1.0);
  place(0, inside, 0.0);
  place(1, outside, 0.0);
  EXPECT_FALSE(system.decoupledMoleculesOutsidePockets({groups[0]}));
  EXPECT_TRUE(system.decoupledMoleculesOutsidePockets({groups[1]}));
  EXPECT_FALSE(system.decoupledMoleculesOutsidePockets({groups[1], groups[0]}));
  place(0, outside, 0.0);
  EXPECT_TRUE(system.decoupledMoleculesOutsidePockets({groups[0], groups[1]}));
}

// The two routes to the excess chemical potential, sampled by the moves, against the exact value.
TEST_P(POCKET_FREE_ENERGY, the_histogram_and_the_integral_give_the_exact_chemical_potential)
{
  const ForceField forceField = makeForceFieldWithoutInteractions();
  std::vector<System> systems{makeSystem({makeBead(forceField, "bead", {GetParam()})}, forceField)};
  constexpr std::size_t production = 60000;
  MonteCarlo mc({production, 0, 500, 5000, 1000000, 10000000, 500, 5000}, systems, 12uz, 5, false);
  mc.run();

  const System& system = mc.systems.front();
  const PropertyLambdaProbabilityHistogram& histogram = system.components[0].lambdaGC;
  ASSERT_TRUE(histogram.sampledAtEveryLambda());
  EXPECT_NEAR(histogram.endSamples(0uz).openFraction(), openFraction, 0.03);

  const double exact = -std::log(openFraction);  // 0.196 for this pocket
  const double fromIntegral = system.beta * histogram.averagedExcessChemicalPotentialDUdlambda(system.beta);
  // the histogram is sampled with the bias, which the report puts back
  const double fromHistogram = system.beta * histogram.averagedExcessChemicalPotential(system.beta) +
                               histogram.biasFactor.back() - histogram.biasFactor.front();
  EXPECT_NEAR(fromIntegral, exact, 0.04);
  EXPECT_NEAR(fromHistogram, exact, 0.08);
}

// A molecule is outside the pockets when none of its atoms is inside one. For two atoms at a distance L the positions
// that are refused fill two spheres shifted by L, whatever the orientation: twice the sphere less their overlap.
TEST(BLOCKING_POCKET_FREE_ENERGY, every_atom_of_a_molecule_counts)
{
  constexpr double bond = 3.0;
  constexpr double sphere = 4.0 / 3.0 * std::numbers::pi * pocketRadius * pocketRadius * pocketRadius;
  constexpr double overlap = std::numbers::pi * (4.0 * pocketRadius + bond) * (2.0 * pocketRadius - bond) *
                             (2.0 * pocketRadius - bond) / 12.0;
  constexpr double openToDimer = 1.0 - (2.0 * sphere - overlap) / (cellLength * cellLength * cellLength);

  const ForceField forceField = makeForceFieldWithoutInteractions();
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::RandomTranslation, 1.0);
  probabilities.setProbability(Move::Types::RandomRotation, 1.0);
  probabilities.setProbability(Move::Types::WidomCFCMC, 1.0);
  Component dimer(forceField, "dimer", 190.564, 4599200, 0.01142,
                  {Atom({0, 0, 0}, 0.0, 1.0, 0, 1, 0, false, false),
                   Atom({bond, 0, 0}, 0.0, 1.0, 0, 1, 0, false, false)},
                  {}, {}, 5, 11, probabilities, std::nullopt, false);
  dimer.blockingPockets.push_back(double4(0.5, 0.5, 0.5, pocketRadius));
  dimer.lambdaGC.computeDUdlambda = true;
  std::vector<System> systems{makeSystem({dimer}, forceField)};
  MonteCarlo mc({100000, 0, 500, 5000, 1000000, 10000000, 500, 5000}, systems, 12uz, 5, false);
  mc.run();

  const System& system = mc.systems.front();
  const PropertyLambdaProbabilityHistogram& histogram = system.components[0].lambdaGC;
  ASSERT_TRUE(histogram.sampledAtEveryLambda());
  const double exact = -std::log(openToDimer);
  ASSERT_GT(exact, -std::log(openFraction) + 0.05);  // more than for one atom
  EXPECT_NEAR(histogram.endSamples(0uz).openFraction(), openToDimer, 0.02);
  EXPECT_NEAR(system.beta * histogram.averagedExcessChemicalPotentialDUdlambda(system.beta), exact, 0.03);
  EXPECT_NEAR(system.beta * histogram.averagedExcessChemicalPotential(system.beta) + histogram.biasFactor.back() -
                  histogram.biasFactor.front(),
              exact, 0.08);
}

INSTANTIATE_TEST_SUITE_P(MOVES, POCKET_FREE_ENERGY,
                         testing::Values(Move::Types::WidomCFCMC, Move::Types::WidomCBCFCMC, Move::Types::SwapCFCMC,
                                         Move::Types::SwapCBCFCMC),
                         [](const testing::TestParamInfo<Move::Types>& info)
                         {
                           switch (info.param)
                           {
                             case Move::Types::WidomCFCMC: return "WidomCFCMC";
                             case Move::Types::WidomCBCFCMC: return "WidomCBCFCMC";
                             case Move::Types::SwapCFCMC: return "SwapCFCMC";
                             default: return "SwapCBCFCMC";
                           }
                         });

// The automatic pockets are found between hard atoms of half their Lennard-Jones size, each widened by the radius of
// the helium. A site that carries a charge and no van der Waals interaction was one of them: a point that the helium
// was kept 1.32 Angstrom away from (and half the sigma that such a site is given for the mixing rule). At the centre
// of a sodalite cage that leaves the helium no room in the cage, which then is no cavity and gets no pocket.
TEST(BLOCKING_POCKET_FREE_ENERGY, a_site_without_van_der_waals_interaction_takes_no_room_from_the_helium)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const Framework framework = Framework::makeFAU(forceField, int3(1, 1, 1));
  const std::vector<double4> pockets = BlockingPockets::compute(framework, forceField);
  ASSERT_EQ(pockets.size(), 8uz);

  Framework withCharges = framework;
  const std::size_t chargeSite = forceField.findPseudoAtom("Lw").value();
  ASSERT_EQ(forceField(chargeSite, chargeSite).parameters.x, 0.0);
  for (const double4& pocket : pockets)
  {
    Atom site = framework.unitCellAtoms.front();
    site.position = framework.simulationBox.cell * double3(pocket.x, pocket.y, pocket.z);
    site.type = static_cast<decltype(site.type)>(chargeSite);
    site.charge = -0.241;
    withCharges.unitCellAtoms.push_back(site);
  }
  const std::vector<double4> withSites = BlockingPockets::compute(withCharges, forceField);
  ASSERT_EQ(withSites.size(), pockets.size());
  for (std::size_t i = 0; i < pockets.size(); ++i)
  {
    EXPECT_NEAR(withSites[i].x, pockets[i].x, 1.0e-9) << i;
    EXPECT_NEAR(withSites[i].y, pockets[i].y, 1.0e-9) << i;
    EXPECT_NEAR(withSites[i].z, pockets[i].z, 1.0e-9) << i;
    EXPECT_NEAR(withSites[i].w, pockets[i].w, 1.0e-9) << i;
  }

  // An atom that does interact and has no size (a Morse pair has no distance that stands for one) is not a point:
  // the room around it is not known.
  ForceField withoutSize = forceField;
  const std::size_t oxygen = forceField.findPseudoAtom("O").value();
  withoutSize(oxygen, oxygen) = VDWParameters(double4(100.0, 2.0, 3.0, 0.0), 0.0, 0.0, 0.0, VDWParameters::Type::Morse);
  EXPECT_THROW((void)BlockingPockets::compute(framework, withoutSize), std::runtime_error);
}

// A 'probe-He' that the force field names without a self-interaction was a probe of radius zero: a point passes every
// window, so that no cavity was closed and no pocket made, without a message. It is the helium of the standard size.
TEST(BLOCKING_POCKET_FREE_ENERGY, a_helium_probe_without_self_interaction_has_the_standard_size)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const Framework framework = Framework::makeFAU(forceField, int3(1, 1, 1));
  const std::vector<double4> pockets = BlockingPockets::compute(framework, forceField);
  ASSERT_EQ(pockets.size(), 8uz);

  const std::size_t probe = forceField.findPseudoAtom("probe-He").value();
  ASSERT_EQ(forceField(probe, probe).parameters.y, BlockingPockets::heliumProbeSizeParameter);
  for (const VDWParameters& none :
       {VDWParameters(double4(0.0, 0.0, 0.0, 0.0), 0.0, 0.0, 0.0, VDWParameters::Type::None), VDWParameters(10.9, 0.0)})
  {
    ForceField withoutProbeSize = forceField;
    withoutProbeSize(probe, probe) = none;
    const std::vector<double4> found = BlockingPockets::compute(framework, withoutProbeSize);
    ASSERT_EQ(found.size(), pockets.size());
    for (std::size_t i = 0; i < pockets.size(); ++i)
    {
      EXPECT_NEAR(found[i].w, pockets[i].w, 1.0e-9) << i;
    }
  }
}
