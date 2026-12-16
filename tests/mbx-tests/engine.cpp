#include <gtest/gtest.h>

#include "../test_support.hpp"

import std;

import archive;
import ideal_gas_reference;
import int3;
import double3;
import double3x3;
import units;
import randomnumbers;
import atom;
import atom_dynamics;
import forcefield;
import framework;
import component;
import system;
import simulationbox;
import running_energy;
import energy_status;
import mbx_engine;
import mc_moves_translation;
import mc_moves_rotation;
import mc_moves_reinsertion;
import mc_moves_insertion;
import mc_moves_deletion;
import mc_moves_insertion_cbmc;
import mc_moves_deletion_cbmc;
import mc_moves_volume;
import mc_moves_hybridmc;
import mc_moves_move_types;

namespace
{
// The settings of the periodic carbon dioxide examples of MBX. The induced dipoles are converged far enough for
// the numerical derivatives below.
std::string settings(bool withoutThreeBodyPolynomials = false, bool withoutTwoBodyPolynomials = false)
{
  return std::format(
      R"({{"MBX": {{"box": [], "twobody_cutoff": 9.0, "threebody_cutoff": 5.0, "dipole_tolerance": 1e-16, )"
      R"("dipole_method": "cg", "alpha_ewald_elec": 0.6, "grid_density_elec": 2.5, "spline_order_elec": 6, )"
      R"("alpha_ewald_disp": 0.6, "grid_density_disp": 2.5, "spline_order_disp": 6, "ignore_2b_poly": [{}], )"
      R"("ignore_3b_poly": [{}]}}}})",
      withoutTwoBodyPolynomials ? R"(["co2", "co2"])" : "",
      withoutThreeBodyPolynomials ? R"(["co2", "co2", "co2"])" : "");
}

// The settings of the MBX examples of RASPA.
std::string exampleSettings()
{
  std::ifstream file(MBX_SETTINGS_FILE);
  return std::string(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
}

void configure(System& system, const std::string& mbxSettings)
{
  const TemporaryDirectory directory;
  directory.write("mbx.json", mbxSettings);
  system.configureMBX((directory.path() / "mbx.json").string());
}

// carbon dioxide with its atoms in the order of the MBX monomer: C, O, O
// Carbon dioxide with its atoms in the order of the MBX monomer (C, O, O). Swapping the 'definedAtoms' of
// 'Component::makeCO2' is not enough: the atoms the molecules are made of would stay O, C, O.
Component carbonDioxide(const ForceField& forceField)
{
  const std::uint16_t carbon = static_cast<std::uint16_t>(forceField.findPseudoAtom("C_co2").value());
  const std::uint16_t oxygen = static_cast<std::uint16_t>(forceField.findPseudoAtom("O_co2").value());
  return Component(forceField, "co2", 304.1282, 7377300.0, 0.22394,
                   {Atom({0.0, 0.0, 0.0}, 0.6512, 1.0, 0, carbon, 0, false, false),
                    Atom({0.0, 0.0, 1.149}, -0.3256, 1.0, 0, oxygen, 0, false, false),
                    Atom({0.0, 0.0, -1.149}, -0.3256, 1.0, 0, oxygen, 0, false, false)},
                   {}, {}, 5, 21);
}

// The positions of the atoms (C, O, O) of a carbon dioxide molecule along an axis.
std::array<double3, 3> carbonDioxideAt(const double3& center, std::size_t axis)
{
  double3 bond(0.0, 0.0, 0.0);
  bond[axis] = 1.149;
  return {center, center + bond, center - bond};
}

// The molecules on a lattice with a spacing of 4.4 Angstrom, each along another axis than its neighbours: no pair
// of atoms is at a cutoff of MBX, where the second derivative of the energy jumps.
std::vector<double3> lattice(std::size_t numberOfMolecules)
{
  std::vector<double3> positions;
  for (std::size_t i = 0; i < numberOfMolecules; ++i)
  {
    const double3 site(static_cast<double>(i % 3), static_cast<double>((i / 3) % 3), static_cast<double>(i / 9));
    positions.append_range(carbonDioxideAt(double3(4.0, 4.0, 4.0) + 4.4 * site, (i + i / 3 + i / 9) % 3));
  }
  return positions;
}

// The molecules along the straight channel of MFI.
std::vector<double3> channel(std::size_t numberOfMolecules)
{
  std::vector<double3> positions;
  for (std::size_t i = 0; i < numberOfMolecules; ++i)
  {
    positions.append_range(carbonDioxideAt(double3(10.011, 2.97475 + 4.0 * static_cast<double>(i), 0.0), 2 - i % 2));
  }
  return positions;
}

System carbonDioxideBox(std::size_t numberOfMolecules, double boxLength, const std::string& mbxSettings = settings())
{
  const ForceField forceField = ForceField::makeZeoliteForceField(9.0, true, false, true);
  System system(forceField, SimulationBox(boxLength, boxLength, boxLength), false, 300.0, 5e6, 1.0, std::nullopt,
                {carbonDioxide(forceField)}, {lattice(numberOfMolecules)}, {0}, 5);
  configure(system, mbxSettings);
  return system;
}

System carbonDioxideInMFI(std::size_t numberOfMolecules, const std::string& mbxSettings = settings())
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  System system(forceField, std::nullopt, false, 300.0, 1e4, 1.0, Framework::makeMFI(forceField, int3(2, 2, 2)),
                {carbonDioxide(forceField)}, {channel(numberOfMolecules)}, {0}, 5);
  configure(system, mbxSettings);
  return system;
}

void expectTermsNear(const MBXEngine::Terms& actual, const MBXEngine::Terms& expected, double tolerance)
{
  for (std::size_t term = 0; term < actual.size(); ++term) EXPECT_NEAR(actual[term], expected[term], tolerance) << term;
}

// An engine that is kept through a sequence of configurations (a molecule moved, replaced by a trial, removed and
// added, with and without induction) gives the energies of an engine that is new for each of them.
void expectKeptEngineAnswersAsNewOnes(System& system, const std::array<double3, 3>& inserted)
{
  RandomNumber random(31);
  MBXEngine kept;
  const MBXEngine::Host host = system.mbxHost();
  const auto compare = [&](const MBXEngine::Configuration& configuration)
  {
    for (const bool withoutInduction : {false, true})
    {
      const MBXEngine::Options options{.withoutInduction = withoutInduction};
      MBXEngine fresh;
      expectTermsNear(
          kept.energy(system.mbx.settings, host, system.mbx.frameworkPermanentEnergy, configuration, options),
          fresh.energy(system.mbx.settings, host, system.mbx.frameworkPermanentEnergy, configuration, options), 1e-8);
    }
  };

  const std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  const std::size_t numberOfMolecules = atoms.size() / 3;
  for (std::size_t step = 0; step < 4; ++step)
  {
    const std::size_t molecule = step % numberOfMolecules;
    const std::span<Atom> moved = atoms.subspan(3 * molecule, 3);
    const double3 displacement = 0.3 * double3(random.uniform() - 0.5, random.uniform() - 0.5, random.uniform() - 0.5);
    for (Atom& atom : moved) atom.position += displacement;
    compare(system.mbxConfiguration(atoms));

    std::vector<Atom> trial(moved.begin(), moved.end());
    for (Atom& atom : trial) atom.position += double3(0.15, -0.1, 0.2);
    compare(system.mbxConfiguration(atoms, 0, molecule, trial));
    compare(system.mbxConfiguration(atoms, 0, molecule));
    for (std::size_t k = 0; k < 3; ++k) trial[k].position = inserted[k];
    compare(system.mbxConfiguration(atoms, 0, std::nullopt, trial));
  }
  // the configurations of N - 1, N and N + 1 molecules each kept their MBX system
  EXPECT_EQ(kept.statistics.rebuilds, 6uz);
  EXPECT_EQ(kept.statistics.reuses, 26uz);
}

// The energy RASPA takes from MBX for the molecules at 'xyz' in 'host', with an engine of its own.
double retainedEnergy(const System& system, const MBXEngine::Host& host, MBXEngine::Configuration configuration,
                      std::vector<double> xyz, bool withoutMutualInduction = false)
{
  MBXEngine engine;
  configuration.xyz = std::move(xyz);
  return MBXEngine::retainedEnergy(engine.energy(system.mbx.settings, host,
                                                 engine.bareHostEnergy(system.mbx.settings, host), configuration,
                                                 {.withoutInduction = withoutMutualInduction}));
}

// The gradients against the five-point derivative of the energy. 'tolerance' is what the round-off of the energies
// leaves of that derivative.
void expectGradientsAreDerivatives(System& system, std::initializer_list<std::size_t> atomsToCheck, double tolerance)
{
  const std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  std::vector<AtomDynamics> dynamics(atoms.size());
  const RunningEnergy energy = system.mbxGradients(atoms, dynamics);
  EXPECT_NEAR(energy.mbxEnergy, system.mbxEnergy(), 1e-6);

  const double delta = 1e-3;
  for (const std::size_t atom : atomsToCheck)
  {
    for (std::size_t direction = 0; direction < 3; ++direction)
    {
      const double3 saved = atoms[atom].position;
      const auto energyAt = [&](double steps)
      {
        atoms[atom].position[direction] = saved[direction] + steps * delta;
        return system.mbxEnergy();
      };
      const double numerical =
          (energyAt(-2.0) - 8.0 * energyAt(-1.0) + 8.0 * energyAt(1.0) - energyAt(2.0)) / (12.0 * delta);
      atoms[atom].position = saved;
      EXPECT_NEAR(dynamics[atom].gradient[direction], numerical, tolerance);
    }
  }
}

// The excess pressure of the molecular virial is -dU/dV with the molecules scaled by their centres of mass. The
// particle-mesh sums of MBX leave noise of about 1e-5 of the energy, so the volume step is large and the
// agreement is to a part in a thousand.
void expectPressureIsVolumeDerivative(System& system)
{
  system.mbx.reuseStateEnergy = false;
  const double volume = system.simulationBox.volume;
  const std::pair<EnergyStatus, double3x3> pressure = system.computeMolecularPressure();
  const double analytic = pressure.second.trace() / (3.0 * volume);

  const double delta = 1e-2;
  const auto energyAt = [&](double volumeScale)
  {
    const double scale = std::cbrt(volumeScale);
    System scaled(system);
    scaled.simulationBox = SimulationBox(22.0 * scale, 22.0 * scale, 22.0 * scale);
    const std::span<Atom> atoms = scaled.spanOfMoleculeAtoms();
    for (std::size_t molecule = 0; molecule < atoms.size() / 3; ++molecule)
    {
      double3 centerOfMass(0.0, 0.0, 0.0);
      double mass = 0.0;
      for (const Atom& atom : atoms.subspan(3 * molecule, 3))
      {
        const double atomMass = scaled.forceField.pseudoAtoms[static_cast<std::size_t>(atom.type)].mass;
        centerOfMass += atomMass * atom.position;
        mass += atomMass;
      }
      centerOfMass = centerOfMass / mass;
      for (Atom& atom : atoms.subspan(3 * molecule, 3)) atom.position += (scale - 1.0) * centerOfMass;
    }
    return std::pair{scaled.computeTotalEnergies().potentialEnergy(), scaled.simulationBox.volume};
  };
  const auto [energyPlus, volumePlus] = energyAt(1.0 + delta);
  const auto [energyMinus, volumeMinus] = energyAt(1.0 - delta);
  const double numerical = -(energyPlus - energyMinus) / (volumePlus - volumeMinus);

  EXPECT_NEAR(analytic, numerical, 2e-3 * std::abs(numerical));
  // the energy status holds the sampled energy
  EXPECT_NEAR(pressure.first.totalEnergy.energy, system.computeTotalEnergies().potentialEnergy(), 1e-4);
}

// The diagonal of the virial against the derivative of the energy to a scaling of the cell along an axis.
void expectVirialIsStrainDerivative(System& system, bool withoutMutualInduction)
{
  const MBXEngine::Host host = system.mbxHost();
  const MBXEngine::Configuration configuration = system.mbxConfiguration(system.spanOfMoleculeAtoms());

  MBXEngine engine;
  std::vector<double> gradients(configuration.xyz.size());
  std::array<double, 9> virial{};
  const MBXEngine::Terms terms =
      engine.energyAndGradients(system.mbx.settings, host, system.mbx.frameworkPermanentEnergy, configuration,
                                gradients, virial, withoutMutualInduction);
  EXPECT_NEAR(MBXEngine::retainedEnergy(terms), retainedEnergy(system, host, configuration, configuration.xyz, withoutMutualInduction), 1e-7);

  const double delta = 5e-4;
  for (std::size_t axis = 0; axis < 3; ++axis)
  {
    const auto energyAt = [&](double scale)
    {
      MBXEngine::Host scaledHost = host;
      scaledHost.cell[4 * axis] *= scale;
      for (std::size_t i = axis; i < scaledHost.xyz.size(); i += 3) scaledHost.xyz[i] *= scale;
      std::vector<double> xyz = configuration.xyz;
      for (std::size_t i = axis; i < xyz.size(); i += 3) xyz[i] *= scale;
      return retainedEnergy(system, scaledHost, configuration, std::move(xyz), withoutMutualInduction);
    };
    const double numerical = (energyAt(1.0 + delta) - energyAt(1.0 - delta)) / (2.0 * delta);
    EXPECT_NEAR(-virial[4 * axis], numerical, 2e-3 * std::max(1.0, std::abs(numerical))) << axis;
  }
}

// The classical energy of the retained force field is not what the second test is about: the difference of the
// classical force field is any number the first test was made with.
struct SecondTest
{
  bool accepted;
  double probability;
  RunningEnergy energyDifference;
};

SecondTest secondTest(System& system, RandomNumber& random, std::size_t molecule, std::span<const Atom> trial,
                      double classicalEnergyDifference)
{
  SecondTest result{
      .accepted = false, .probability = std::exp(-system.beta * classicalEnergyDifference), .energyDifference = {}};
  result.accepted = system.acceptMBX(random, Move::Types::Translation, 0, molecule, trial, {},
                                     classicalEnergyDifference, result.energyDifference, nullptr, &result.probability);
  return result;
}
}  // namespace

TEST(mbx_engine, kept_systems_answer_as_new_ones)
{
  System system = carbonDioxideBox(8, 22.0);
  expectKeptEngineAnswersAsNewOnes(system, carbonDioxideAt(double3(13.0, 13.0, 13.0), 0));
}

TEST(mbx_engine, kept_systems_answer_as_new_ones_in_a_framework)
{
  System system = carbonDioxideInMFI(2);
  expectKeptEngineAnswersAsNewOnes(system, carbonDioxideAt(double3(10.011, 10.97475, 0.0), 2));
}

// An engine is a value: the copy of a system builds the MBX systems it needs, and neither sees what the other does.
TEST(mbx_engine, a_copied_system_evaluates_on_its_own)
{
  System system = carbonDioxideBox(8, 22.0);
  system.mbx.reuseStateEnergy = false;
  const double energy = system.mbxEnergy();
  ASSERT_EQ(system.mbx.engine.statistics.rebuilds, 1uz);

  System copy(system);
  EXPECT_NEAR(copy.mbxEnergy(), energy, 1e-5);
  EXPECT_EQ(copy.mbx.engine.statistics.rebuilds, 2uz);
  EXPECT_EQ(system.mbx.engine.statistics.rebuilds, 1uz);

  for (Atom& atom : copy.spanOfMoleculeAtoms().first(3)) atom.position += double3(0.2, 0.1, -0.3);
  EXPECT_GT(std::abs(copy.mbxEnergy() - energy), 1e-3);
  EXPECT_NEAR(system.mbxEnergy(), energy, 1e-5);
  EXPECT_EQ(system.mbx.engine.statistics.rebuilds, 1uz);
  EXPECT_EQ(system.mbx.engine.statistics.reuses, 1uz);
}

// A remembered energy belongs to the molecules, the cell and the settings it was computed for.
TEST(mbx_engine, remembered_energies_follow_the_configuration_and_the_cell)
{
  System system = carbonDioxideBox(8, 22.0);
  system.mbx.reuseStateEnergy = true;
  const double energy = system.mbxEnergy();
  EXPECT_EQ(system.mbxEnergy(), energy);
  EXPECT_EQ(system.mbx.engine.statistics.exactCalls, 1uz);
  EXPECT_EQ(system.mbx.engine.statistics.exactHits, 1uz);

  system.simulationBox = SimulationBox(24.0, 24.0, 24.0);
  System larger(system);
  larger.mbx.engine.clear();
  const double energyInLargerBox = system.mbxEnergy();
  EXPECT_EQ(system.mbx.engine.statistics.exactCalls, 2uz);
  EXPECT_GT(std::abs(energyInLargerBox - energy), 1e-3);
  EXPECT_NEAR(energyInLargerBox, larger.mbxEnergy(), 1e-5);

  for (Atom& atom : system.spanOfMoleculeAtoms().first(3)) atom.position += double3(0.2, 0.1, -0.3);
  System moved(system);
  moved.mbx.engine.clear();
  EXPECT_NEAR(system.mbxEnergy(), moved.mbxEnergy(), 1e-5);
  EXPECT_EQ(system.mbx.engine.statistics.exactCalls, 3uz);
}

TEST(mbx_engine, remembered_energy_does_not_hide_an_unsupported_trimer_model)
{
  // The specialized trimer route requires the native pair model when the trimer is active.
  System system = carbonDioxideBox(8, 22.0, settings(false, true));
  system.mbx.reuseStateEnergy = true;
  const double original = system.mbxEnergy();
  ASSERT_EQ(system.mbx.engine.memo[0].size(), 1uz);
  system.mbx.acceleration.gpuCO2Trimers = true;
  EXPECT_THROW(system.mbxEnergy(), std::invalid_argument);
  EXPECT_EQ(system.mbx.engine.statistics.exactHits, 0uz);
  system.mbx.acceleration.gpuCO2Trimers = false;
  EXPECT_EQ(system.mbxEnergy(), original);
  EXPECT_EQ(system.mbx.engine.statistics.exactHits, 1uz);
}

TEST(mbx_engine, explicitly_omitted_trimer_stays_zero_across_a_cache_mode_change)
{
  System system = carbonDioxideBox(8, 22.0, settings(true));
  system.mbx.reuseStateEnergy = true;
  MBXEngine::Terms native{}, omitted{};
  const double original = system.mbxEnergy(0, {}, {}, &native);
  system.mbx.acceleration.gpuCO2Trimers = true;
  const double result = system.mbxEnergy(0, {}, {}, &omitted);
  EXPECT_NEAR(result, original, 1e-7);
  expectTermsNear(omitted, native, 1e-10);
  EXPECT_EQ(omitted[MBXEngine::ThreeBody], 0.0);
  EXPECT_EQ(system.mbx.engine.statistics.exactCalls, 2uz);
  EXPECT_EQ(system.mbx.engine.statistics.exactHits, 0uz);
  EXPECT_EQ(system.mbxEnergy(), result);
  EXPECT_EQ(system.mbx.engine.statistics.exactHits, 1uz);
}

TEST(mbx_engine, exact_memo_requires_matching_dipole_solver)
{
  System system = carbonDioxideBox(8, 22.0);
  system.mbx.reuseStateEnergy = true;
  const double expected = system.mbxEnergy();
  ASSERT_EQ(system.mbx.engine.memo[0].size(), 1uz);
  // Model a cached result from the other solver at these same coordinates.
  system.mbx.engine.memo[0].front().molecularPCG = true;
  system.mbx.engine.memo[0].front().terms[MBXEngine::InducedElectrostatics] = 1e6;
  // (a second evaluation equals the first up to the order in which the threads add their parts)
  const double evaluated = system.mbxEnergy();
  EXPECT_NEAR(evaluated, expected, 1e-7);
  EXPECT_EQ(system.mbx.engine.statistics.exactCalls, 2uz);
  EXPECT_EQ(system.mbx.engine.statistics.exactHits, 0uz);
  EXPECT_EQ(system.mbxEnergy(), evaluated);
  EXPECT_EQ(system.mbx.engine.statistics.exactHits, 1uz);
}

// The four molecules of examples/PEFs/035_co2-co2_mb-nrg_2bnb of MBX, in its periodic box of 20 Angstrom. The
// expected output of that example holds the gradient of every atom, including that of the one-body term, which
// is left out here. The one-body term exerts no net force on a molecule, so the sum over the atoms of a molecule
// is the same.
TEST(mbx_engine, net_gradient_per_molecule_of_the_MBX_example)
{
  System system = carbonDioxideBox(4, 20.0, settings(true));
  const std::array<double3, 12> positions = {
      double3(-0.8419791301, 0.2981344918, 0.7119076351),  double3(-1.8419219106, 0.9047459525, 0.7620641948),
      double3(0.1599883493, -0.3031020849, 0.6599355445),  double3(-3.2948198847, -1.4151144755, -1.4314187751),
      double3(-2.3067160876, -1.733330557, -0.886494474),  double3(-4.2723603122, -1.1016996178, -1.9876095026),
      double3(-1.207477323, -2.9527196541, 1.5846527406),  double3(-0.574356287, -3.7550817218, 1.0197558981),
      double3(-1.8424461038, -2.1521645918, 2.1591944626), double3(-4.1695031251, -0.3459604652, 2.173343226),
      double3(-3.8371678465, 0.1070779975, 3.1978892027),  double3(-4.5143711569, -0.7988282957, 1.149694297)};
  const std::array<double3, 4> expected = {
      double3(-0.2143432, -0.3931391, -0.0187980), double3(0.0945344, 0.0633792, 0.5626065),
      double3(-0.2996457, 0.4700196, -0.2400739), double3(0.4196037, -0.1400461, -0.3037408)};

  const std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  ASSERT_EQ(atoms.size(), positions.size());
  for (std::size_t i = 0; i < atoms.size(); ++i) atoms[i].position = positions[i];

  std::vector<AtomDynamics> dynamics(atoms.size());
  system.mbxGradients(atoms, dynamics);

  for (std::size_t molecule = 0; molecule < 4; ++molecule)
  {
    const double3 sum =
        Units::EnergyToKCalPerMol *
        (dynamics[3 * molecule].gradient + dynamics[3 * molecule + 1].gradient + dynamics[3 * molecule + 2].gradient);
    EXPECT_NEAR(sum.x, expected[molecule].x, 1e-5);
    EXPECT_NEAR(sum.y, expected[molecule].y, 1e-5);
    EXPECT_NEAR(sum.z, expected[molecule].z, 1e-5);
  }
}

TEST(mbx_engine, gradient_is_the_derivative_of_the_energy)
{
  System system = carbonDioxideBox(6, 20.0);
  system.mbx.reuseStateEnergy = false;
  expectGradientsAreDerivatives(system, {0uz, 4uz, 11uz}, 1e-4);
}

// The charges of the framework are part of the MBX system; the energy they have among themselves is not sampled
// and exerts no force on a molecule. It is eight orders of magnitude larger than the forces, which limits the
// numerical derivative.
TEST(mbx_engine, gradient_is_the_derivative_of_the_energy_in_a_framework)
{
  System system = carbonDioxideInMFI(2);
  system.mbx.reuseStateEnergy = false;
  system.mbx.cacheFrameworkField = false;
  expectGradientsAreDerivatives(system, {1uz, 3uz}, 5e-3);
}

TEST(mbx_engine, pressure_is_the_volume_derivative_of_the_energy)
{
  System system = carbonDioxideBox(12, 22.0);
  expectPressureIsVolumeDerivative(system);
}

// With a framework the virial holds the strain derivative of the energy of the molecules with each other and with
// the charges of the framework, without that of the charges of the framework among themselves: a diagonal element
// is minus the derivative of the energy with respect to a scaling of the cell and of every position in it along
// that axis. The scaling is small enough to leave the number of grid points of the particle-mesh sums as it is.
TEST(mbx_engine, virial_in_a_framework_is_the_strain_derivative_of_the_energy)
{
  System system = carbonDioxideInMFI(2);
  expectVirialIsStrainDerivative(system, false);
}

// Without mutual induction ('MBXMutualInduction' false) the induced energy is the direct polarization, the energy
// -1/2 sum a E^2 of dipoles in the field of the permanent charges. Its derivatives are not those MBX gives, which
// are of dipoles that solve the dipole equations: the prepared MBX leaves out what the dipoles exert on each
// other (mbx/gpu-pme/prepare.py), and what remains are the derivatives of the energy that is sampled, for the
// molecules among themselves and in the field of a framework.
TEST(mbx_without_mutual_induction, gradient_is_the_derivative_of_the_energy)
{
  System system = carbonDioxideBox(6, 20.0);
  system.mbx.reuseStateEnergy = false;
  const double full = system.mbxEnergy();
  system.mbx.mutualInduction = false;
  // (the model differs from MBX, by more than the derivatives are compared to)
  EXPECT_GT(std::abs(system.mbxEnergy() - full), 1e-5);
  if (!MBXEngine::gradientsWithoutMutualInduction())
  {
    auto atoms = system.spanOfMoleculeAtoms();
    std::vector<AtomDynamics> dynamics(atoms.size());
    EXPECT_THROW((void)system.mbxGradients(atoms, dynamics), std::runtime_error);
    return;
  }
  expectGradientsAreDerivatives(system, {0uz, 4uz, 11uz}, 1e-4);
  // no dipole equations were solved for them
  EXPECT_EQ(system.mbx.engine.statistics.exactCalls, 1uz);
}

TEST(mbx_without_mutual_induction, gradient_is_the_derivative_of_the_energy_in_a_framework)
{
  System system = carbonDioxideInMFI(2);
  system.mbx.reuseStateEnergy = false;
  system.mbx.cacheFrameworkField = false;
  system.mbx.mutualInduction = false;
  if (!MBXEngine::gradientsWithoutMutualInduction())
  {
    auto atoms = system.spanOfMoleculeAtoms();
    std::vector<AtomDynamics> dynamics(atoms.size());
    EXPECT_THROW((void)system.mbxGradients(atoms, dynamics), std::runtime_error);
    return;
  }
  expectGradientsAreDerivatives(system, {1uz, 3uz}, 5e-3);
}

TEST(mbx_without_mutual_induction, pressure_is_the_volume_derivative_of_the_energy)
{
  System system = carbonDioxideBox(12, 22.0);
  system.mbx.mutualInduction = false;
  EXPECT_EQ(system.hasMolecularPressure(), MBXEngine::gradientsWithoutMutualInduction());
  if (!MBXEngine::gradientsWithoutMutualInduction())
  {
    const auto expected = system.computeTotalEnergies().potentialEnergy();
    auto [status, virial] = system.computeMolecularPressure();
    EXPECT_NEAR(status.totalEnergy.energy, expected, 1e-4);
    // Check the unavailable marker even in release builds with finite-math optimizations.
    EXPECT_EQ(std::bit_cast<std::uint64_t>(virial.ax),
              std::bit_cast<std::uint64_t>(std::numeric_limits<double>::quiet_NaN()));
    system.updateMolecularPressureForMC();
    EXPECT_EQ(system.mbx.pressureTotals.nativeAnalytic, 0uz);
    EXPECT_EQ(system.mbx.pressureTotals.samples, 0uz);
    EXPECT_NEAR(system.currentEnergyStatus.totalEnergy.energy, expected, 1e-4);
    return;
  }
  expectPressureIsVolumeDerivative(system);
}

TEST(mbx_without_mutual_induction, virial_in_a_framework_is_the_strain_derivative_of_the_energy)
{
  System system = carbonDioxideInMFI(2);
  system.mbx.mutualInduction = false;
  if (!MBXEngine::gradientsWithoutMutualInduction())
  {
    auto atoms = system.spanOfMoleculeAtoms();
    std::vector<AtomDynamics> dynamics(atoms.size());
    double3x3 virial{};
    EXPECT_THROW((void)system.mbxGradients(atoms, dynamics, &virial), std::runtime_error);
    return;
  }
  expectVirialIsStrainDerivative(system, true);
}

TEST(mbx_without_mutual_induction, hybrid_monte_carlo_follows_the_sampled_energy)
{
  System system = carbonDioxideBox(10, 22.0, exampleSettings());
  system.mbx.mutualInduction = false;
  system.mc_moves_probabilities.setProbability(Move::Types::HybridMC, 1.0);
  if (!MBXEngine::gradientsWithoutMutualInduction())
  {
    EXPECT_THROW(system.validateMBX(), std::runtime_error);
    return;
  }
  EXPECT_NO_THROW(system.validateMBX());
  RandomNumber random(7);
  system.runningEnergies = system.computeTotalEnergies();

  std::size_t acceptedTrajectories = 0;
  for (std::size_t cycle = 0; cycle < 6; ++cycle)
  {
    if (const auto energy = MC_Moves::hybridMCMove(random, system))
    {
      system.runningEnergies = *energy;
      ++acceptedTrajectories;
    }
  }
  EXPECT_GE(acceptedTrajectories, 4uz);
  EXPECT_GT(system.mbx.engine.statistics.gradientCalls, 0uz);
  EXPECT_EQ(system.mbx.engine.statistics.exactCalls, 0uz);
  EXPECT_NEAR(system.runningEnergies.potentialEnergy(), system.computeTotalEnergies().potentialEnergy(), 1e-4);
}

// The second test of the delayed acceptance: with the first one, on any classical energy difference, the ratio of
// the acceptance of a move and of its reverse is exp(-beta dU) of the sampled energy.
TEST(mbx_delayed_acceptance, second_test_restores_the_ratio_of_the_sampled_energy)
{
  System system = carbonDioxideBox(8, 22.0);
  RandomNumber random(3);
  const std::size_t molecule = 4;
  const std::span<Atom> current = system.spanOfMoleculeAtoms().subspan(3 * molecule, 3);
  const std::vector<Atom> old(current.begin(), current.end());
  std::vector<Atom> trial = old;
  for (Atom& atom : trial) atom.position += double3(0.35, -0.2, 0.25);
  const double sampledDifference = system.mbxTrialDifference(0, molecule, trial, {}).potentialEnergy();
  ASSERT_GT(std::abs(sampledDifference), 1.0);

  for (const double classicalDifference : {sampledDifference - 150.0, sampledDifference + 150.0, -40.0, 0.0, 250.0})
  {
    const std::array<std::size_t, 2> counts = system.mbx.acceptance[std::to_underlying(Move::Types::Translation)];
    const SecondTest forward = secondTest(system, random, molecule, trial, classicalDifference);
    const double expected = std::min(1.0, std::exp(-system.beta * classicalDifference)) *
                            std::min(1.0, std::exp(-system.beta * (sampledDifference - classicalDifference)));
    EXPECT_NEAR(forward.probability, expected, 1e-9 * expected);
    EXPECT_EQ(system.mbx.acceptance[std::to_underlying(Move::Types::Translation)][0], counts[0] + 1);
    EXPECT_EQ(system.mbx.acceptance[std::to_underlying(Move::Types::Translation)][1],
              counts[1] + (forward.accepted ? 1uz : 0uz));
    // an accepted move hands on the difference of the sampled energy, a rejected one nothing
    EXPECT_NEAR(forward.energyDifference.potentialEnergy(), forward.accepted ? sampledDifference : 0.0, 1e-6);
    // what the classical force field underestimates is always accepted
    if (classicalDifference >= sampledDifference) EXPECT_TRUE(forward.accepted);

    std::ranges::copy(trial, current.begin());
    const SecondTest reverse = secondTest(system, random, molecule, old, -classicalDifference);
    std::ranges::copy(old, current.begin());
    EXPECT_NEAR(forward.probability / reverse.probability, std::exp(-system.beta * sampledDifference),
                1e-6 * std::exp(-system.beta * sampledDifference));
  }

  // a single test on the sampled energy leaves nothing to a second one
  system.mbx.delayedAcceptance = false;
  const std::array<std::size_t, 2> counts = system.mbx.acceptance[std::to_underlying(Move::Types::Translation)];
  const SecondTest single = secondTest(system, random, molecule, trial, 1e6);
  EXPECT_TRUE(single.accepted);
  EXPECT_EQ(system.mbx.acceptance[std::to_underlying(Move::Types::Translation)], counts);
}

// Every move leaves the running energy equal to the energy of the configuration computed from scratch, which is
// the sampled energy: the classical terms MBX leaves in place and MBX. The classical force field proposes, so the
// second test saw fewer moves than were tried. A volume move is tested once, on the sampled energy: the classical
// energy change of a whole box is no proposal for that of MBX.
TEST(mbx_delayed_acceptance, running_energy_follows_the_moves)
{
  System system = carbonDioxideBox(10, 22.0, exampleSettings());
  RandomNumber random(12);
  system.runningEnergies = system.computeTotalEnergies();

  const auto add = [&](const std::optional<RunningEnergy>& difference)
  {
    if (difference) system.runningEnergies += *difference;
    return difference.has_value();
  };
  // a deletion returns the energy it took away
  const auto subtract = [&](const std::optional<RunningEnergy>& removed)
  {
    if (removed) system.runningEnergies -= *removed;
    return removed.has_value();
  };
  std::size_t tried = 0;
  std::size_t accepted = 0;
  std::size_t deleted = 0;
  std::size_t volumes = 0;
  for (std::size_t cycle = 0; cycle < 40; ++cycle)
  {
    accepted += add(MC_Moves::insertionMoveCBMC(random, system, 0).first);
    if (const std::size_t numberOfMolecules = system.numberOfMoleculesPerComponent[0]; numberOfMolecules > 0)
    {
      const std::size_t molecule = static_cast<std::size_t>(random.uniform() * static_cast<double>(numberOfMolecules));
      accepted += add(MC_Moves::translationMove(random, system, 0, molecule));
      accepted += add(MC_Moves::rotationMove(random, system, 0, molecule));
      accepted += add(MC_Moves::reinsertionMove(random, system, 0, molecule));
      tried += 3;
    }
    accepted += add(MC_Moves::insertionMove(random, system, 0).first);
    if (system.numberOfMoleculesPerComponent[0] > 1)
    {
      const std::size_t before = accepted;
      accepted += subtract(MC_Moves::deletionMoveCBMC(random, system, 0, 0).first);
      accepted += subtract(MC_Moves::deletionMove(random, system, 0, 0).first);
      deleted += accepted - before;
      tried += 2;
    }
    volumes += add(MC_Moves::volumeMove(random, system));
    tried += 2;
  }
  EXPECT_GT(accepted, 0uz);
  EXPECT_GT(deleted, 0uz);
  EXPECT_GT(volumes, 0uz);
  EXPECT_EQ(system.mbx.acceptance[std::to_underlying(Move::Types::VolumeChange)], (std::array<std::size_t, 2>{}));

  std::size_t tested = 0;
  std::size_t passed = 0;
  for (const std::array<std::size_t, 2>& counts : system.mbx.acceptance)
  {
    tested += counts[0];
    passed += counts[1];
  }
  EXPECT_EQ(passed, accepted);
  EXPECT_GE(tested, passed);
  EXPECT_LT(tested, tried);

  const RunningEnergy recomputed = system.computeTotalEnergies();
  EXPECT_NEAR(system.runningEnergies.potentialEnergy(), recomputed.potentialEnergy(), 1e-4);
  EXPECT_NEAR(system.runningEnergies.mbxEnergy, recomputed.mbxEnergy, 1e-4);
  // nothing of the interactions MBX replaces is left in the sampled energy
  EXPECT_EQ(recomputed.moleculeMoleculeVDW, 0.0);
  EXPECT_EQ(recomputed.moleculeMoleculeCharge, 0.0);
  EXPECT_EQ(recomputed.ewaldFourier(), 0.0);
  EXPECT_NE(recomputed.mbxEnergy, 0.0);
}

TEST(mbx_delayed_acceptance, running_energy_follows_the_moves_in_a_framework)
{
  System system = carbonDioxideInMFI(4, exampleSettings());
  system.pressure *= 0.01;  // a reservoir that takes molecules back
  RandomNumber random(8);
  system.runningEnergies = system.computeTotalEnergies();

  const auto add = [&](const std::optional<RunningEnergy>& difference)
  {
    if (difference) system.runningEnergies += *difference;
    return difference.has_value();
  };
  // a deletion returns the energy it took away
  const auto subtract = [&](const std::optional<RunningEnergy>& removed)
  {
    if (removed) system.runningEnergies -= *removed;
    return removed.has_value();
  };
  std::size_t accepted = 0;
  std::size_t deleted = 0;
  for (std::size_t cycle = 0; cycle < 12; ++cycle)
  {
    accepted += add(MC_Moves::insertionMoveCBMC(random, system, 0).first);
    const std::size_t numberOfMolecules = system.numberOfMoleculesPerComponent[0];
    const std::size_t molecule = static_cast<std::size_t>(random.uniform() * static_cast<double>(numberOfMolecules));
    accepted += add(MC_Moves::translationMove(random, system, 0, molecule));
    accepted += add(MC_Moves::rotationMove(random, system, 0, molecule));
    accepted += add(MC_Moves::reinsertionMove(random, system, 0, molecule));
    accepted += add(MC_Moves::insertionMove(random, system, 0).first);
    if (system.numberOfMoleculesPerComponent[0] > 2)
    {
      const std::size_t before = accepted;
      accepted += subtract(MC_Moves::deletionMoveCBMC(random, system, 0, 0).first);
      accepted += subtract(MC_Moves::deletionMove(random, system, 0, 0).first);
      deleted += accepted - before;
    }
  }
  EXPECT_GT(accepted, 0uz);
  EXPECT_GT(deleted, 0uz);

  std::size_t passed = 0;
  for (const std::array<std::size_t, 2>& counts : system.mbx.acceptance) passed += counts[1];
  EXPECT_EQ(passed, accepted);

  const RunningEnergy recomputed = system.computeTotalEnergies();
  EXPECT_NEAR(system.runningEnergies.potentialEnergy(), recomputed.potentialEnergy(), 1e-4);
  EXPECT_NEAR(system.runningEnergies.mbxEnergy, recomputed.mbxEnergy, 1e-4);
  EXPECT_NE(recomputed.frameworkMoleculeVDW, 0.0);
  EXPECT_EQ(recomputed.frameworkMoleculeCharge, 0.0);
}

// Without the delayed acceptance every trial is tested once, on the sampled energy.
TEST(mbx_delayed_acceptance, switched_off_every_move_is_tested_once)
{
  System system = carbonDioxideBox(10, 22.0, exampleSettings());
  system.mbx.delayedAcceptance = false;
  RandomNumber random(12);
  system.runningEnergies = system.computeTotalEnergies();

  for (std::size_t cycle = 0; cycle < 10; ++cycle)
  {
    const std::size_t numberOfMolecules = system.numberOfMoleculesPerComponent[0];
    const std::size_t molecule = static_cast<std::size_t>(random.uniform() * static_cast<double>(numberOfMolecules));
    if (const auto difference = MC_Moves::translationMove(random, system, 0, molecule))
      system.runningEnergies += *difference;
    if (const auto difference = MC_Moves::rotationMove(random, system, 0, molecule))
      system.runningEnergies += *difference;
    if (const auto difference = MC_Moves::insertionMove(random, system, 0).first) system.runningEnergies += *difference;
    if (const auto difference = MC_Moves::volumeMove(random, system)) system.runningEnergies += *difference;
  }
  for (const std::array<std::size_t, 2>& counts : system.mbx.acceptance) EXPECT_EQ(counts[0], 0uz);
  EXPECT_NEAR(system.runningEnergies.potentialEnergy(), system.computeTotalEnergies().potentialEnergy(), 1e-4);
}

// A system without the delayed acceptance is written in the layout that holds the option, and is read back (the
// reader refused the version it wrote, so no such run could be resumed).
TEST(mbx_delayed_acceptance, switched_off_survives_a_checkpoint)
{
  System system = carbonDioxideBox(4, 22.0, exampleSettings());
  system.mbx.delayedAcceptance = false;
  TemporaryDirectory directory;
  const std::filesystem::path path = directory.path() / "system.bin";
  {
    std::ofstream stream(path, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << system;
  }
  System restored;
  std::ifstream stream(path, std::ios::binary);
  Archive<std::ifstream> archive(stream);
  ASSERT_NO_THROW(archive >> restored);
  EXPECT_FALSE(restored.mbx.delayedAcceptance);
  EXPECT_FALSE(restored.mbx.volumeDelayedAcceptance.has_value());

  // (version 3 holds every option, set or not)
  system.mbx.delayedAcceptance = true;
  system.mbx.volumeDelayedAcceptance = true;
  system.mbx.reuseFrameworkSiteFields = false;
  {
    std::ofstream output(path, std::ios::binary);
    Archive<std::ofstream> written(output);
    written << system;
  }
  System second;
  std::ifstream input(path, std::ios::binary);
  Archive<std::ifstream> read(input);
  ASSERT_NO_THROW(read >> second);
  EXPECT_TRUE(second.mbx.delayedAcceptance);
  EXPECT_EQ(second.mbx.volumeDelayedAcceptance, std::optional<bool>(true));
  EXPECT_EQ(second.mbx.reuseFrameworkSiteFields, std::optional<bool>(false));
  EXPECT_FALSE(second.mbx.blockDuringEquilibration.has_value());
}

// A finite-cutoff charge method gives the classical proposal an energy of the molecule in isolation. The sampled
// energy has none: no ideal-gas weight is made of it, and none is taken off the energy of adsorption (it shifted
// the chemical potential of the growing insertions and of the Widom probe, and the enthalpy of adsorption).
TEST(mbx_isolated_charge_energy, of_the_classical_proposal_is_no_part_of_the_sampled_model)
{
  ForceField forceField = ForceField::makeZeoliteForceField(9.0, true, false, true);
  forceField.chargeMethod = ForceField::ChargeMethod::Wolf;
  System system(forceField, SimulationBox(22.0, 22.0, 22.0), false, 300.0, 5e6, 1.0, std::nullopt,
                {carbonDioxide(forceField)}, {lattice(4)}, {0}, 5);
  // (the classical system has the energy, and its Boltzmann factor for an ideal-gas weight)
  ASSERT_NE(system.isolatedChargeCorrectionEnergy(system.spanOfMolecule(0, 0)), 0.0);
  EXPECT_NE(system.logIsolatedChargeWeightOfRigidComponent(0), 0.0);

  configure(system, exampleSettings());
  EXPECT_NE(system.isolatedChargeCorrectionEnergy(system.spanOfMolecule(0, 0)), 0.0);
  EXPECT_EQ(system.logIsolatedChargeWeightOfRigidComponent(0), 0.0);
  std::vector<System> systems{system};
  Preparation::prepareIdealGasRosenbluthWeights(systems);
  EXPECT_EQ(systems.front().components[0].logIdealGasRosenbluthWeight(), 0.0);
}

// A hybrid Monte Carlo trajectory follows the forces of the sampled energy (the retained classical terms and
// MBX), so it conserves that energy and is accepted.
TEST(mbx_gradients, hybrid_monte_carlo_follows_the_sampled_energy)
{
  System system = carbonDioxideBox(10, 22.0, exampleSettings());
  RandomNumber random(7);
  system.runningEnergies = system.computeTotalEnergies();

  std::size_t acceptedTrajectories = 0;
  for (std::size_t cycle = 0; cycle < 6; ++cycle)
  {
    if (const auto energy = MC_Moves::hybridMCMove(random, system))
    {
      system.runningEnergies = *energy;
      ++acceptedTrajectories;
    }
  }
  EXPECT_GE(acceptedTrajectories, 4uz);
  EXPECT_GT(system.mbx.engine.statistics.gradientCalls, 0uz);
  EXPECT_NEAR(system.runningEnergies.potentialEnergy(), system.computeTotalEnergies().potentialEnergy(), 1e-4);
}

// In a transition-matrix run the insertions and deletions of the tracked component are accepted in a single test
// that holds MBX, and the probability handed to the collection matrix is the acceptance of the sampled energy:
// for a conventional insertion beta f V / (N + 1) exp(-beta dU).
TEST(mbx_delayed_acceptance, transition_matrix_swaps_record_the_acceptance_of_the_sampled_energy)
{
  System system = carbonDioxideBox(4, 22.0, exampleSettings());
  system.tmmc.doTMMC = true;
  system.tmmc.minMacrostate = 0;
  system.tmmc.maxMacrostate = 20;
  system.tmmc.initialize();
  system.runningEnergies = system.computeTotalEnergies();
  RandomNumber random(5);

  const Component& component = system.components[0];
  const double fugacity = component.molFraction * component.fugacityCoefficient.value_or(1.0) * system.pressure;
  std::size_t checked = 0;
  for (std::size_t attempt = 0; attempt < 200 && checked < 3; ++attempt)
  {
    const double energyBefore = system.runningEnergies.potentialEnergy();
    const double numberOfMolecules = static_cast<double>(system.numberOfIntegerMoleculesPerComponent[0]);
    const auto [difference, acceptance] = MC_Moves::insertionMove(random, system, 0);
    if (!difference) continue;
    system.runningEnergies += *difference;

    const double energyChange = system.computeTotalEnergies().potentialEnergy() - energyBefore;
    const double expected = system.beta * fugacity * system.simulationBox.volume / (numberOfMolecules + 1.0) *
                            std::exp(-system.beta * energyChange);
    EXPECT_NEAR(acceptance.z, expected, 1e-6 * expected);
    ++checked;
  }
  EXPECT_GE(checked, 1uz);

  for (std::size_t attempt = 0; attempt < 20; ++attempt)
  {
    if (system.numberOfMoleculesPerComponent[0] > 1)
    {
      if (const auto deleted = MC_Moves::deletionMoveCBMC(random, system, 0, 0).first)
        system.runningEnergies -= *deleted;
    }
    if (const auto inserted = MC_Moves::insertionMoveCBMC(random, system, 0).first) system.runningEnergies += *inserted;
  }
  // the swaps were not tested a second time, and the running energy is the sampled one
  EXPECT_EQ(system.mbx.acceptance[std::to_underlying(Move::Types::Swap)][0], 0uz);
  EXPECT_EQ(system.mbx.acceptance[std::to_underlying(Move::Types::SwapCBMC)][0], 0uz);
  EXPECT_NEAR(system.runningEnergies.potentialEnergy(), system.computeTotalEnergies().potentialEnergy(), 1e-4);
}

TEST(MBXDimerSearch, ExecutionModesAndRequirements)
{
  using Options = MBXEngine::Options;
  const Options baseline{};
  const auto modes = baseline.localEnergyModes(false);
  for (auto member :
       {&Options::dimerModelCutoff, &Options::dimerLinearSearch, &Options::gpuDimerList,
        &Options::gpuIncrementalDimerSum, &Options::dimerSkipHostPairRecords, &Options::gpuCompactDimerList})
  {
    auto options = baseline;
    options.*member = true;
    EXPECT_NE(modes, options.localEnergyModes(false));
    EXPECT_THROW(MBXEngine::validateDimerSearch(options, false), std::invalid_argument);
  }
  Options host{};
  host.acceptedDimerCache = host.dimerLinearSearch = host.dimerModelCutoff = true;
  EXPECT_NO_THROW(MBXEngine::validateDimerSearch(host, false));
  Options device{};
  device.gpuAcceptedDimerCache = device.gpuCompactDimerList = true;
  EXPECT_THROW(MBXEngine::validateDimerSearch(device, true), std::invalid_argument);
  device.gpuDimerList = device.gpuIncrementalDimerSum = true;
  EXPECT_THROW(MBXEngine::validateDimerSearch(device, false), std::invalid_argument);
  EXPECT_NO_THROW(MBXEngine::validateDimerSearch(device, true));
}
