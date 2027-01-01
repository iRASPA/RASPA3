#include <stdlib.h>

#include <gtest/gtest.h>

import std;

import int3;
import double3;
import units;
import archive;
import atom;
import forcefield;
import framework;
import component;
import system;
import simulationbox;
import running_energy;
import randomnumbers;
import averages;
import mbx_engine;
import mbx_input;
import mbx_block_clock;
import mbx_monte_carlo;

#define ORIENTATION_KERNEL_IMPORT_STD
#include "../../src/raspakit/mbx/orientation_kernel.hpp"
#undef ORIENTATION_KERNEL_IMPORT_STD

namespace
{
// A number that is not finite, made of its bits and read back through a volatile, so that no compiler flag can
// assume it away at the place where it is used.
double fromBits(std::uint64_t pattern)
{
  volatile std::uint64_t opaque = pattern;
  return std::bit_cast<double>(std::uint64_t{opaque});
}
const std::uint64_t notANumber = 0x7FF8000000000000ull;

bool isFinite(double value) { return ((std::bit_cast<std::uint64_t>(value) >> 52) & 0x7FFull) != 0x7FFull; }

// A file below the current directory that is removed again.
struct LocalFile
{
  std::filesystem::path path;
  LocalFile(std::string_view name, std::string_view contents) : path(std::filesystem::current_path() / name)
  {
    std::ofstream stream(path);
    stream << contents;
  }
  ~LocalFile()
  {
    std::error_code ignored;
    std::filesystem::remove(path, ignored);
  }
};

// Two host atoms 12 A apart in a cubic cell of 30 A: beyond the 10 A of the Lennard-Jones sum of the host, so that
// the energy of the host is the one bond between them and never uses sigma or epsilon.
System makeTwoAtomHost()
{
  ForceField forceField({{"A", true, 12.0, 0.0, 0.0, 6, false}}, {{0.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot,
                        8.0, 8.0, 8.0, false, false, false);
  forceField.useCharge = false;
  forceField.omitEwaldFourier = true;
  const SimulationBox box(30.0, 30.0, 30.0);
  // (fractional positions: 9 and 21 A along the first axis)
  std::vector<Atom> atoms{Atom({0.3, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, false),
                          Atom({0.7, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, false)};
  Framework framework(forceField, "two-atom", box, 1, atoms, atoms, int3(1, 1, 1));
  return System(forceField, box, false, 300.0, 1.0e4, 1.0, framework, {}, {}, {}, 5);
}

// The topology of that host: the atoms as the system holds them, with the given sigma and epsilon for the first
// atom and the given force constant for the bond.
std::string twoAtomTopology(const System& system, std::string_view sigma, std::string_view epsilon,
                            std::string_view forceConstant)
{
  const auto atoms = system.spanOfFrameworkAtoms();
  std::string text = "2 30 30 30\n";
  for (std::size_t i = 0; i < 2; ++i)
    text += std::format("0 {:.17g} {:.17g} {:.17g} {:.17g} {} {}\n", atoms[i].position.x, atoms[i].position.y,
                        atoms[i].position.z, atoms[i].charge, i == 0 ? sigma : "3.0", i == 0 ? epsilon : "0.1");
  text += std::format("0\n1\n1 0 1 -1 -1 {} 12.0\n", forceConstant);
  return text;
}

std::string refusal(System& system, const std::string& topology, double amplitude = 0.1, std::size_t mdSteps = 0,
                    double timeStep = 0.0)
{
  const LocalFile file("mbx_host_and_input_fixes.uff", topology);
  try
  {
    system.configureUFFHost(file.path.string(), mdSteps > 0, 1, 0, amplitude, false, mdSteps, timeStep, false, 0);
  }
  catch (const std::exception& error)
  {
    return error.what();
  }
  return "";
}
const std::string_view incompatible = "Incompatible UFF topology, host coordinates or fixed cell";

// A variable of the environment that is set while this lives.
struct EnvironmentVariable
{
  const char* name;
  EnvironmentVariable(const char* variable, const char* value) : name(variable)
  {
#ifdef _WIN32
    _putenv_s(name, value);
#else
    setenv(name, value, 1);
#endif
  }
  ~EnvironmentVariable()
  {
#ifdef _WIN32
    _putenv_s(name, "");
#else
    unsetenv(name);
#endif
  }
};

// What is written to the standard output while this lives.
struct CapturedOutput
{
  std::ostringstream text;
  std::streambuf* previous;
  CapturedOutput() : previous(std::cout.rdbuf(text.rdbuf())) {}
  ~CapturedOutput() { std::cout.rdbuf(previous); }
};

// The energy that the orientation terms of one host site give to a trial molecule of CO2, as the trial difference of
// a system prints it on request. 'place' puts the molecule somewhere with respect to the site.
struct OrientationTrial
{
  std::string line;
  double overlapEnergy{};  // of one overlap, in kcal/mol

  OrientationTrial(bool angular, const std::array<double, 13>& parameters,
                   const std::function<void(std::vector<Atom>&, const double3&)>& place)
  {
    ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
    forceField.useCharge = false;
    forceField.omitEwaldFourier = true;
    const std::size_t site = forceField.findPseudoAtom("Si").value();
    const std::size_t carbon = forceField.findPseudoAtom("C_co2").value();
    const std::size_t oxygen = forceField.findPseudoAtom("O_co2").value();
    forceField.orientationRows.push_back({site, carbon, oxygen, angular, parameters, 0.0});

    const SimulationBox box(30.0, 30.0, 30.0);
    // (a fractional position: the middle of the cell)
    std::vector<Atom> atoms{Atom({0.5, 0.5, 0.5}, 0.0, 1.0, 0, static_cast<std::uint16_t>(site), 0, 0, false)};
    Framework framework(forceField, "one-site", box, 1, atoms, atoms, int3(1, 1, 1));
    const Component co2 = Component::makeCO2(forceField, 0, false);
    System system(forceField, box, false, 300.0, 1.0e4, 1.0, framework, {co2}, {}, {0}, 5);
    overlapEnergy = 10.0 * system.forceField.energyOverlapCriteria * Units::EnergyToKCalPerMol;

    std::vector<Atom> trial(co2.atoms.begin(), co2.atoms.end());
    if (trial.size() != 3 || trial[0].type != oxygen || trial[1].type != carbon)
      throw std::runtime_error("the molecule is expected as oxygen, carbon, oxygen");
    place(trial, system.spanOfFrameworkAtoms()[0].position);

    const EnvironmentVariable verifying("RASPA_VERIFY_ORIENTATION", "1");
    const CapturedOutput output;
    try
    {
      (void)system.mbxTrialDifference(0, std::nullopt, trial, RunningEnergy{});
    }
    catch (const std::exception&)
    {
      // without the library the difference ends where MBX is asked; the orientation terms are done by then
    }
    line = output.text.str();
  }

  void expectOneOverlap() const
  {
    const std::string key = "delta_kcal=";
    const auto at = line.find(key);
    ASSERT_NE(at, std::string::npos) << line;
    const std::string value = line.substr(at + key.size(), line.find(' ', at) - at - key.size());
    // (as text: an infinity or a value that is not a number prints as "inf" or "nan")
    ASSERT_TRUE(std::ranges::all_of(value, [](char c) { return std::string_view("0123456789.e+-").contains(c); }))
        << line;
    // the line holds 14 digits
    EXPECT_NEAR(std::stod(value), overlapEnergy, 1.0e-12 * overlapEnergy) << line;
    EXPECT_NE(line.find("error_kcal=0"), std::string::npos) << line;
  }
};
}  // namespace

// A pair of the orientation terms without a defined axis has no energy. The kernel says so with a flag and a zero
// energy: an infinite energy is a value the flags of its callers say a function never returns.
TEST(mbx_host_and_input_fixes, the_orientation_kernel_flags_a_pair_without_an_axis_and_returns_no_infinite_energy)
{
  using OrientationKernel::angular;
  using OrientationKernel::orient;
  const OrientationKernel::AngularMorse morse{120, 2, 2.4, 1, -0.5, 25, 3, 2.3, 4, 5};
  const OrientationKernel::Gaussian gaussian{3.0, 0.5, 1.5, -0.7, 6.0};
  const double3 zero(0.0, 0.0, 0.0), inside(0.3, 1.9, 0.2), axis(0.1, -0.2, 1.1);

  const auto expectOverlap = [](const OrientationKernel::PairResult<double3>& term)
  {
    EXPECT_TRUE(term.overlap);
    EXPECT_EQ(term.energy, 0.0);
    EXPECT_EQ(double3::dot(term.first, term.first), 0.0);
    EXPECT_EQ(double3::dot(term.second, term.second), 0.0);
  };
  // a host site on the terminal atom, a centre on its terminal atom
  expectOverlap(angular(zero, axis, morse));
  expectOverlap(angular(inside, zero, morse));
  expectOverlap(orient(zero, axis, gaussian));
  expectOverlap(orient(inside, zero, gaussian));

  // a coordinate that is not a number is no distance beyond the cut-off and gives no energy that is not a number
  const double3 undefined(fromBits(notANumber), 1.9, 0.2);
  expectOverlap(angular(undefined, axis, morse));
  expectOverlap(angular(inside, undefined, morse));
  expectOverlap(orient(undefined, axis, gaussian));
  expectOverlap(orient(inside, undefined, gaussian));

  // an ordinary pair, and one beyond the cut-off
  const auto pair = angular(inside, axis, morse);
  EXPECT_FALSE(pair.overlap);
  EXPECT_TRUE(isFinite(pair.energy));
  EXPECT_NE(pair.energy, 0.0);
  const auto far = angular(double3(0.0, 0.0, 5.5), axis, morse);
  EXPECT_FALSE(far.overlap);
  EXPECT_EQ(far.energy, 0.0);
  EXPECT_FALSE(orient(inside, axis, gaussian).overlap);
}

// A trial molecule with a terminal atom on a host site of the orientation terms is an overlap. The sum of the
// terms gives it the finite energy of an overlap, ten times the overlap criterion as for the external field, which
// every acceptance rule rejects. The kernel returned an infinity for it before, in a file whose flags say there is
// none: the compiled sum then held no test for the overlap, and the trial came out with an energy of zero.
TEST(mbx_host_and_input_fixes, a_trial_molecule_on_an_orientation_site_gets_the_finite_energy_of_an_overlap)
{
  // (with the library the trial goes on into MBX itself, which this system does not set up)
  if (MBXEngine::available()) GTEST_SKIP() << "the trial difference of a system without MBX settings stops at MBX";

  // The angular term of the site reaches 1 A: the oxygen on the site is within it, the other one, 2.3 A away,
  // is not, so that the overlap is all there is.
  // (the first atom of the molecule is an oxygen: put it on the site)
  const OrientationTrial trial(true, {120, 2, 2.4, 1, -0.5, 25, 3, 2.3, 4, 1.0, 0.0, 0.0, 0.0},
                               [](std::vector<Atom>& molecule, const double3& site)
                               {
                                 const double3 shift = site - molecule[0].position;
                                 for (Atom& atom : molecule) atom.position += shift;
                               });
  trial.expectOneOverlap();
}

// A coordinate that is not a number is no distance beyond the cut-off either, for each of the two kinds of terms.
TEST(mbx_host_and_input_fixes, a_trial_molecule_with_an_undefined_coordinate_is_an_overlap_of_the_orientation_terms)
{
  if (MBXEngine::available()) GTEST_SKIP() << "the trial difference of a system without MBX settings stops at MBX";

  // the molecule far from the site, and one coordinate of its first oxygen (angular terms: the other oxygen is
  // beyond the cut-off, and its axis is defined) or of its carbon (the radial term is that of the centre)
  const auto undefined = [](std::size_t index)
  {
    return [index](std::vector<Atom>& molecule, const double3& site)
    {
      const double3 shift = site + double3(0.0, 0.0, 10.0) - molecule[1].position;
      for (Atom& atom : molecule) atom.position += shift;
      molecule[index].position.y = fromBits(notANumber);
    };
  };
  OrientationTrial(true, {120, 2, 2.4, 1, -0.5, 25, 3, 2.3, 4, 1.0, 0.0, 0.0, 0.0}, undefined(0)).expectOneOverlap();
  OrientationTrial(false, {3.0, 0.5, 1.5, -0.7, 6.0}, undefined(1)).expectOneOverlap();
}

// The topology of a UFF host is read from a text file. A sigma, an epsilon, a force constant or a cell length that
// is not finite is refused as an incompatible topology, however the stream of the standard library reads "inf",
// "nan" or a number beyond the range of a double: here the atoms are farther apart than the cut-off, so that the
// energy of the host would not show an infinite sigma.
TEST(mbx_host_and_input_fixes, a_uff_topology_with_a_value_that_is_not_finite_is_refused)
{
  System system = makeTwoAtomHost();
  ASSERT_EQ(system.spanOfFrameworkAtoms().size(), 2uz);
  ASSERT_NEAR(system.spanOfFrameworkAtoms()[1].position.x - system.spanOfFrameworkAtoms()[0].position.x, 12.0, 1e-12);

  EXPECT_EQ(refusal(system, twoAtomTopology(system, "3.0", "0.1", "100.0")), "");
  ASSERT_TRUE(system.uffHost);
  EXPECT_EQ(system.uffHost->sigma, (std::vector<double>{3.0, 3.0}));

  EXPECT_EQ(refusal(system, twoAtomTopology(system, "inf", "0.1", "100.0")), incompatible);
  EXPECT_EQ(refusal(system, twoAtomTopology(system, "3.0", "inf", "100.0")), incompatible);
  EXPECT_EQ(refusal(system, twoAtomTopology(system, "nan", "0.1", "100.0")), incompatible);
  EXPECT_EQ(refusal(system, twoAtomTopology(system, "3.0", "nan", "100.0")), incompatible);
  EXPECT_EQ(refusal(system, twoAtomTopology(system, "3.0", "0.1", "inf")), incompatible);
  EXPECT_EQ(refusal(system, twoAtomTopology(system, "3.0", "0.1", "nan")), incompatible);
  EXPECT_EQ(refusal(system, twoAtomTopology(system, "1e999", "0.1", "100.0")), incompatible);
  EXPECT_EQ(refusal(system, twoAtomTopology(system, "3.0", "1e999", "100.0")), incompatible);
  EXPECT_EQ(refusal(system, twoAtomTopology(system, "3.0", "0.1", "1e999")), incompatible);

  // a cell length that is not a number does not pass for the cell of the system
  std::string topology = twoAtomTopology(system, "3.0", "0.1", "100.0");
  topology.replace(0, topology.find('\n'), "2 nan 30 30");
  EXPECT_EQ(refusal(system, topology), incompatible);
}

// The same for what does not come from the file: the size of the displacements, the time step, and the cell and the
// atoms of the system. Each is compared with its bounds under flags that let a value that is not a number pass.
TEST(mbx_host_and_input_fixes, a_uff_host_is_refused_for_a_displacement_time_step_cell_or_atom_that_is_not_finite)
{
  const System reference = makeTwoAtomHost();
  const std::string topology = twoAtomTopology(reference, "3.0", "0.1", "100.0");
  const double undefined = fromBits(notANumber), infinite = fromBits(0x7FF0000000000000ull);
  {
    System system = reference;
    EXPECT_EQ(refusal(system, topology), "");
    EXPECT_EQ(refusal(system, topology, undefined), incompatible);
    EXPECT_EQ(refusal(system, topology, infinite), incompatible);
    // the time step of the hybrid Monte Carlo of the host
    EXPECT_EQ(refusal(system, topology, 0.1, 1, undefined), incompatible);
    EXPECT_EQ(refusal(system, topology, 0.1, 1, infinite), incompatible);
  }
  for (const double value : {undefined, infinite})
  {
    System system = reference;
    system.simulationBox.cell.ax = value;
    EXPECT_EQ(refusal(system, topology), incompatible);
  }
  for (const double value : {undefined, infinite})
  {
    // the atom of the system that the first line of the topology stands for
    System system = reference;
    system.spanOfFrameworkAtoms()[0].position.y = value;
    EXPECT_EQ(refusal(system, topology), "UFF atom 0 not matched to CIF by position and charge");
  }
}

// The cut-off that MBX adds to the choice of the number of unit cells comes from its library. A build without it has
// none to add, also for a system whose input asks for MBX: the input is refused at another place, and not here.
TEST(mbx_host_and_input_fixes, the_input_adds_no_minimum_image_cut_off_without_mbx)
{
  MBXSystemInput input;
  EXPECT_EQ(input.minimumImageCutOff(), 0.0);
  input.enabled = true;
  EXPECT_EQ(input.minimumImageCutOff(), 0.0);
  if (MBXEngine::available()) GTEST_SKIP() << "with the library: mbx_input.the_minimum_image_cut_off_* in mbx-tests";
  input.settingsPath = "no-such-file.json";
  EXPECT_EQ(input.minimumImageCutOff(), 0.0);
}

// The joint hybrid Monte Carlo of a UFF host puts the evaluation of the energy of the bare host off, and says so with
// a flag. While it is set there is no such energy: nothing that subtracts it may go on with the number in its place,
// and the number is not written to a restart file, which does not hold the flag.
TEST(mbx_host_and_input_fixes, a_deferred_energy_of_the_bare_host_is_not_subtracted_and_not_archived)
{
  System system = makeTwoAtomHost();
  ASSERT_EQ(refusal(system, twoAtomTopology(system, "3.0", "0.1", "100.0")), "");
  const std::string_view deferred = "[MBX]: the energy of the bare host was deferred and is asked for";

  const auto messageOf = [](const std::function<void()>& call) -> std::string
  {
    try
    {
      call();
    }
    catch (const std::exception& error)
    {
      return error.what();
    }
    return "";
  };
  const LocalFile file("mbx_host_and_input_fixes.archive", "");
  const auto write = [&]
  {
    std::ofstream stream(file.path, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    system.writeMBXArchive(archive);
  };
  const auto gradients = [&] { (void)system.mbxGradients({}, {}); };

  system.mbx.frameworkPermanentEnergy = -12.5;
  system.mbx.frameworkPermanentEnergyDeferred = true;
  EXPECT_EQ(messageOf(gradients), deferred);
  EXPECT_EQ(messageOf(write), deferred);

  // without the flag the energy is written; the gradients then go on to the library, whatever that says
  system.mbx.frameworkPermanentEnergyDeferred = false;
  EXPECT_NE(messageOf(gradients), deferred);
  ASSERT_EQ(messageOf(write), "");

  // the flag is not in the file: a system that is read has an energy, also one that had put it off before
  System restored = makeTwoAtomHost();
  restored.mbx.frameworkPermanentEnergyDeferred = true;
  {
    std::ifstream stream(file.path, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    restored.readMBXArchive(archive, true, false);
    EXPECT_TRUE(stream.good());
    EXPECT_EQ(stream.peek(), std::ifstream::traits_type::eof());
  }
  EXPECT_FALSE(restored.mbx.frameworkPermanentEnergyDeferred);
  EXPECT_EQ(restored.mbx.frameworkPermanentEnergy, -12.5);
}

// No pressure is reported with MBX next to a framework, rigid or not, and the name of the estimator says so. Next to a
// flexible one it named the molecular virial, of which there was no value.
TEST(mbx_host_and_input_fixes, no_pressure_estimator_is_named_with_a_flexible_framework_either)
{
  System system = makeTwoAtomHost();
  for (const bool rigid : {true, false})
  {
    system.framework->rigid = rigid;
    EXPECT_EQ(system.mbxPressureEstimator(), "not computed: no pressure is reported with a framework") << rigid;
  }
}

// The flag of an energy that was put off is taken away by the evaluation that makes up for it, once there is a number.
// It was cleared before: an evaluation that failed left the zero in the place of the energy without the flag, and the
// system could be written to a restart file with it.
TEST(mbx_host_and_input_fixes, a_failed_evaluation_of_the_bare_host_leaves_its_energy_deferred)
{
  if (MBXEngine::available()) GTEST_SKIP() << "without the library every evaluation fails, which is what this needs";
  System system = makeTwoAtomHost();
  ASSERT_EQ(refusal(system, twoAtomTopology(system, "3.0", "0.1", "100.0")), "");
  system.mbx.frameworkPermanentEnergy = 0.0;
  system.mbx.frameworkPermanentEnergyDeferred = true;
  EXPECT_ANY_THROW(system.refreshMBXFrameworkEnergy());
  EXPECT_TRUE(system.mbx.frameworkPermanentEnergyDeferred);

  const LocalFile file("mbx_host_and_input_fixes.failed.archive", "");
  std::ofstream stream(file.path, std::ios::binary);
  Archive<std::ofstream> archive(stream);
  EXPECT_ANY_THROW(system.writeMBXArchive(archive));

  // without a host there is nothing to evaluate, and the energy is nought and known
  system.framework.reset();
  EXPECT_NO_THROW(system.refreshMBXFrameworkEnergy());
  EXPECT_FALSE(system.mbx.frameworkPermanentEnergyDeferred);
  EXPECT_TRUE(system.mbx.frameworkPermanentEnergyValid);
}

// The moves in blocks are refused for a host with orientational terms. The option 'MBXCBMCBlockLength' was, and the
// same length given by RASPA_MBX_CBMC_BLOCK was not: the run started its blocks.
TEST(mbx_host_and_input_fixes, blocks_of_the_environment_are_refused_with_orientational_host_terms)
{
  const auto startOfABlock = [](bool orientational) -> std::string
  {
    ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
    forceField.useCharge = false;
    forceField.omitEwaldFourier = true;
    const std::size_t site = forceField.findPseudoAtom("Si").value();
    if (orientational)
      forceField.orientationRows.push_back({site, forceField.findPseudoAtom("C_co2").value(),
                                            forceField.findPseudoAtom("O_co2").value(), false, {}, 0.0});
    const SimulationBox box(30.0, 30.0, 30.0);
    std::vector<Atom> atoms{Atom({0.5, 0.5, 0.5}, 0.0, 1.0, 0, static_cast<std::uint16_t>(site), 0, 0, false)};
    Framework framework(forceField, "one-site", box, 1, atoms, atoms, int3(1, 1, 1));
    const Component co2 = Component::makeCO2(forceField, 0, false);
    std::vector<System> systems;
    systems.emplace_back(forceField, box, false, 300.0, 1.0e4, 1.0, framework, std::vector<Component>{co2},
                         std::vector<std::vector<double3>>{}, std::vector<std::size_t>{0}, 5);
    systems.front().mbx.settings = "{}";  // (a system with MBX; the block ends where the library is asked)

    MBXGrandBlockClock clock;
    RandomNumber random(std::optional<std::size_t>{12uz});
    const BlockErrorEstimation estimation(5, 10);
    std::size_t stepsPerCycle = 4, steps = 0, fractionalSystem = 0;
    try
    {
      MBXCycle cycle(systems, clock, random, 0, true, false);
      (void)cycle.performBlocks(stepsPerCycle, steps, fractionalSystem, estimation, false, [](std::size_t) {});
    }
    catch (const std::exception& error)
    {
      return error.what();
    }
    return "";
  };
  const std::string_view refused = "MBX blocks are unsupported with orientational host terms";

  EXPECT_EQ(startOfABlock(true), "");  // no blocks asked for
  const EnvironmentVariable blocks("RASPA_MBX_CBMC_BLOCK", "4");
  EXPECT_EQ(startOfABlock(true), refused);
  EXPECT_NE(startOfABlock(false), refused);
}
