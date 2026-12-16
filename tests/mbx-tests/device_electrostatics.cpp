#include <gtest/gtest.h>

#include <cstdlib>

#include "../test_support.hpp"

import std;

import int3;
import double3;
import atom;
import atom_dynamics;
import pseudo_atom;
import vdwparameters;
import forcefield;
import framework;
import component;
import system;
import simulationbox;
import mbx_engine;
import mbx_device_electrostatics;

// The electrostatics of MBX on the device contexts (src/raspakit/mbx/device): every backend this machine has a
// device for is compared with the CPU. A device in double precision has to agree to the convergence of the
// induced dipoles, one in single precision to the rounding of its fields.
namespace
{
std::vector<MBXDevice::Backend> backends()
{
  std::vector<MBXDevice::Backend> result;
  for (const MBXDevice::Backend backend :
       {MBXDevice::Backend::OpenCL, MBXDevice::Backend::Metal, MBXDevice::Backend::CUDA})
  {
    if (MBXDevice::available(backend)) result.push_back(backend);
  }
  return result;
}

std::string_view nameOf(MBXDevice::Backend backend)
{
  switch (backend)
  {
    case MBXDevice::Backend::OpenCL:
      return "OpenCL";
    case MBXDevice::Backend::Metal:
      return "Metal";
    case MBXDevice::Backend::CUDA:
      return "CUDA";
    default:
      return "automatic";
  }
}

/// An environment variable for the scope. A test that ends early (a fatal assertion, an exception) leaves the
/// variable as it found it for the tests after it.
class Environment
{
 public:
  Environment(const char* name, const char* value) : name(name)
  {
    if (const char* current = std::getenv(name)) previous = current;
    setenv(name, value, 1);
  }
  ~Environment()
  {
    if (previous)
      setenv(name, previous->c_str(), 1);
    else
      unsetenv(name);
  }
  Environment(const Environment&) = delete;
  Environment& operator=(const Environment&) = delete;

 private:
  const char* name;
  std::optional<std::string> previous;
};

/// Sets MBX_GPU_ELECTROSTATICS for the scope: 1 takes the full electrostatics to the device, 0 the mesh only.
struct FullElectrostatics : Environment
{
  explicit FullElectrostatics(bool on) : Environment("MBX_GPU_ELECTROSTATICS", on ? "1" : "0") {}
};

/// The device of a backend for the scope; the automatic choice after it, however the scope is left.
struct SelectedBackend
{
  explicit SelectedBackend(MBXDevice::Backend backend) { MBXDevice::select(backend); }
  ~SelectedBackend() { MBXDevice::select(MBXDevice::Backend::Automatic); }
  SelectedBackend(const SelectedBackend&) = delete;
  SelectedBackend& operator=(const SelectedBackend&) = delete;
};

// The induced dipoles are converged far enough that the CPU and the device are compared, not their last iterations.
// (with `mesh`: the mesh of the electrostatics, where MBX would take one from the density)
std::string settings(double tolerance = 1e-14, std::string_view mesh = {})
{
  return std::format(
      R"({{"MBX": {{"box": [], {}"twobody_cutoff": 9.0, "threebody_cutoff": 5.0, "dipole_tolerance": {}, )"
      R"("dipole_method": "cg", "alpha_ewald_elec": 0.6, "grid_density_elec": 2.5, "spline_order_elec": 6, )"
      R"("alpha_ewald_disp": 0.6, "grid_density_disp": 2.5, "spline_order_disp": 6, "ignore_2b_poly": [], )"
      R"("ignore_3b_poly": []}}}})",
      mesh.empty() ? std::string() : std::format(R"("grid_fftdim_elec": {}, )", mesh), tolerance);
}

void configure(System& system, const std::string& mbxSettings)
{
  const TemporaryDirectory directory;
  directory.write("mbx.json", mbxSettings);
  system.configureMBX((directory.path() / "mbx.json").string());
  system.mbx.reuseStateEnergy = false;
}

// carbon dioxide with its atoms in the order of the MBX monomer: C, O, O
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

std::array<double3, 3> carbonDioxideAt(const double3& center, std::size_t axis)
{
  double3 bond(0.0, 0.0, 0.0);
  bond[axis] = 1.149;
  return {center, center + bond, center - bond};
}

System carbonDioxideBox(std::size_t numberOfMolecules, double boxLength)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(9.0, true, false, true);
  std::vector<double3> positions;
  for (std::size_t i = 0; i < numberOfMolecules; ++i)
  {
    const double3 site(static_cast<double>(i % 3), static_cast<double>((i / 3) % 3), static_cast<double>(i / 9));
    positions.append_range(carbonDioxideAt(double3(4.0, 4.0, 4.0) + 4.4 * site, (i + i / 3 + i / 9) % 3));
  }
  System system(forceField, SimulationBox(boxLength, boxLength, boxLength), false, 300.0, 5e6, 1.0, std::nullopt,
                {carbonDioxide(forceField)}, {positions}, {0}, 5);
  configure(system, settings());
  return system;
}

System carbonDioxideInMFI(const std::vector<double3>& positions)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  System system(forceField, std::nullopt, false, 300.0, 1e4, 1.0, Framework::makeMFI(forceField, int3(2, 2, 2)),
                {carbonDioxide(forceField)}, {positions}, {0}, 5);
  configure(system, settings());
  // the full electrostatics of CO2 takes the framework from its potential and field at the sites
  system.mbx.cacheFrameworkField = true;
  return system;
}

System carbonDioxideInMFI(std::size_t numberOfMolecules)
{
  std::vector<double3> positions;
  for (std::size_t i = 0; i < numberOfMolecules; ++i)
  {
    positions.append_range(carbonDioxideAt(double3(10.011, 2.97475 + 4.0 * static_cast<double>(i), 0.0), 2 - i % 2));
  }
  return carbonDioxideInMFI(positions);
}

System waterBox(std::size_t numberOfMolecules, double boxLength)
{
  ForceField forceField({PseudoAtom("Ow", false, 15.9996, -0.84760, 0.0, 8, true),
                         PseudoAtom("Hw", false, 1.0008, 0.42380, 0.0, 1, true)},
                        {VDWParameters(78.19743111, 3.16555789), VDWParameters(0.0, 1.0)},
                        ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, false, false, true);
  const std::array<double3, 3> molecule{double3(0.0, 0.0, 0.0), double3(-0.7569503272636612, 0.0, -0.5858822766182950),
                                        double3(0.7569503272636612, 0.0, -0.5858822766182950)};
  Component water(forceField, "h2o", 647.096, 22064000.0, 0.3442920843,
                  {Atom(molecule[0], -0.84760, 1.0, 0, 0, 0, false, false),
                   Atom(molecule[1], 0.42380, 1.0, 0, 1, 0, false, false),
                   Atom(molecule[2], 0.42380, 1.0, 0, 1, 0, false, false)},
                  {}, {}, 5, 21);
  std::vector<double3> positions;
  for (std::size_t i = 0; i < numberOfMolecules; ++i)
  {
    const double3 site(static_cast<double>(i % 3), static_cast<double>((i / 3) % 3), static_cast<double>(i / 9));
    const double3 center = double3(3.0, 3.2, 3.4) + 3.1 * site;
    // every other molecule points the other way
    const double sign = (i % 2 == 0) ? 1.0 : -1.0;
    for (const double3& atom : molecule) positions.push_back(center + sign * atom);
  }
  System system(forceField, SimulationBox(boxLength, boxLength, boxLength), false, 300.0, 1e5, 1.0, std::nullopt,
                {water}, {positions}, {0}, 5);
  configure(system, settings());
  return system;
}

struct Evaluation
{
  MBXEngine::Terms terms;
  std::size_t meshCalls;  ///< Evaluations on the device: meshes, or the one of the full electrostatics.
};

Evaluation evaluate(System& system, bool onDevice)
{
  system.mbx.useGPUPME = onDevice;
  system.mbx.engine.clear();
  const std::size_t before = system.mbx.engine.statistics.gpuPMECalls;
  MBXEngine::Terms terms{};
  (void)system.mbxEnergy(0, {}, {}, &terms);
  return {terms, system.mbx.engine.statistics.gpuPMECalls - before};
}

/// The electrostatic terms of the device against those of the CPU, in kcal/mol.
void expectElectrostaticsNear(const Evaluation& device, const Evaluation& cpu)
{
  // Single precision: the fields of the device carry about seven digits. The permanent energy of water is the
  // least accurate (some 1e-3 kcal/mol for 18 molecules): its intramolecular pairs are close and strongly charged,
  // and their distances come from positions rounded to single precision.
  const double relative = MBXDevice::doublePrecision() ? 1.0e-7 : 1.0e-3;
  for (const std::size_t term : {MBXEngine::PermanentElectrostatics, MBXEngine::InducedElectrostatics})
  {
    const double scale = std::max(1.0, std::abs(cpu.terms[term]));
    std::println("    term {}: device {:.9f} cpu {:.9f} difference {:.3e}", term, device.terms[term], cpu.terms[term],
                 device.terms[term] - cpu.terms[term]);
    EXPECT_NEAR(device.terms[term], cpu.terms[term], relative * scale) << "term " << term;
  }
  // the terms the device has no part in are those of the CPU
  // (to the rounding of sums that the threads of MBX take in an order of their own)
  for (const std::size_t term : {MBXEngine::TwoBody, MBXEngine::ThreeBody, MBXEngine::Dispersion})
    EXPECT_NEAR(device.terms[term], cpu.terms[term], 1.0e-12 * std::max(1.0, std::abs(cpu.terms[term])))
        << "term " << term;
}
}  // namespace

TEST(mbx_device_electrostatics, a_device_is_available)
{
  ASSERT_FALSE(backends().empty());
  for (const MBXDevice::Backend backend : backends())
  {
    const SelectedBackend selected(backend);
    EXPECT_FALSE(MBXDevice::deviceName().empty()) << nameOf(backend);
    std::println("    {}: {} ({} precision)", nameOf(backend), MBXDevice::deviceName(),
                 MBXDevice::doublePrecision() ? "double" : "single");
  }
}

// The transform of the device, for a mesh whose dimensions have the prime factors 2, 3, 5 and 13, against the sum
// it stands for.
TEST(mbx_device_electrostatics, transform_is_the_discrete_fourier_transform)
{
  const std::array<int, 3> n{12, 10, 26};
  const std::size_t total = static_cast<std::size_t>(n[0] * n[1] * n[2]);
  std::mt19937_64 generator(7);
  std::uniform_real_distribution<double> uniform(-1.0, 1.0);
  std::vector<std::complex<double>> input(total);
  for (std::complex<double>& value : input) value = {uniform(generator), uniform(generator)};

  for (const MBXDevice::Backend backend : backends())
  {
    const SelectedBackend selected(backend);
    const double tolerance = (MBXDevice::doublePrecision() ? 1.0e-10 : 2.0e-4) * std::sqrt(static_cast<double>(total));
    for (const bool inverse : {false, true})
    {
      std::vector<std::complex<double>> mesh = input;
      MBXDevice::transform(n, mesh, inverse);
      const double sign = inverse ? 1.0 : -1.0;
      // a sample of the points
      for (std::size_t point = 0; point < total; point += 97)
      {
        const int kx = static_cast<int>(point % 12), ky = static_cast<int>((point / 12) % 10),
                  kz = static_cast<int>(point / 120);
        std::complex<double> expected{};
        for (std::size_t source = 0; source < total; ++source)
        {
          const int x = static_cast<int>(source % 12), y = static_cast<int>((source / 12) % 10),
                    z = static_cast<int>(source / 120);
          const double phase = sign * 2.0 * std::numbers::pi *
                               (static_cast<double>(kx * x) / 12.0 + static_cast<double>(ky * y) / 10.0 +
                                static_cast<double>(kz * z) / 26.0);
          expected += input[source] * std::complex<double>(std::cos(phase), std::sin(phase));
        }
        EXPECT_NEAR(mesh[point].real(), expected.real(), tolerance) << nameOf(backend) << " point " << point;
        EXPECT_NEAR(mesh[point].imag(), expected.imag(), tolerance) << nameOf(backend) << " point " << point;
      }
    }
  }
}

// The convolution of a real mesh on half of its spectrum (what the particle-mesh Ewald runs) against the transform
// of the whole complex mesh, with the influence function taken to the full spectrum as the complex-to-real
// transform of FFTW implies: the other half is the conjugate, and the imaginary part of the end planes drops out.
// Even and odd first dimensions, with the prime factors 2, 3, 5, 7 and 13.
TEST(mbx_device_electrostatics, convolution_on_the_half_spectrum_is_that_of_the_full_one)
{
  for (const std::array<int, 3>& n : {std::array<int, 3>{12, 10, 26}, std::array<int, 3>{15, 9, 14}})
  {
    const std::size_t na = static_cast<std::size_t>(n[0]), nb = static_cast<std::size_t>(n[1]),
                      nc = static_cast<std::size_t>(n[2]);
    const std::size_t total = na * nb * nc, halfA = na / 2 + 1;
    std::mt19937_64 generator(11);
    std::uniform_real_distribution<double> uniform(-1.0, 1.0);
    std::vector<double> input(total), influence(halfA * nb * nc);
    for (double& value : input) value = uniform(generator);
    for (double& value : influence) value = uniform(generator);
    const auto factor = [&](std::size_t x, std::size_t y, std::size_t z)
    {
      if (x > na / 2)
      {
        x = na - x;
        y = (nb - y) % nb;
        z = (nc - z) % nc;
      }
      double value = influence[(y * halfA + x) * nc + z];
      if (x == 0 || 2 * x == na) value = 0.5 * value + 0.5 * influence[(((nb - y) % nb) * halfA + x) * nc + (nc - z) % nc];
      return value;
    };

    for (const MBXDevice::Backend backend : backends())
    {
      const SelectedBackend selected(backend);
      std::vector<std::complex<double>> reference(input.begin(), input.end());
      MBXDevice::transform(n, reference, false);
      for (std::size_t i = 0; i < total; ++i) reference[i] *= factor(i % na, (i / na) % nb, i / (na * nb));
      reference[0] = 0.0;
      MBXDevice::transform(n, reference, true);

      std::vector<double> mesh = input;
      MBXDevice::convolve(n, mesh, influence);
      const double tolerance = (MBXDevice::doublePrecision() ? 1.0e-9 : 2.0e-3) * std::sqrt(static_cast<double>(total));
      double largest = 0.0;
      for (std::size_t i = 0; i < total; ++i) largest = std::max(largest, std::abs(mesh[i] - reference[i].real()));
      EXPECT_LT(largest, tolerance) << nameOf(backend) << " mesh " << n[0] << "x" << n[1] << "x" << n[2];
      EXPECT_GT(std::abs(reference[1].real()), 1.0);
    }
  }
}

// The particle-mesh Ewald of the molecules on the device; the real-space sums and the dipole solver stay in MBX.
TEST(mbx_device_electrostatics, mesh_of_carbon_dioxide_agrees_with_the_cpu)
{
  const FullElectrostatics meshOnly(false);
  System system = carbonDioxideBox(12, 24.0);
  const Evaluation cpu = evaluate(system, false);
  EXPECT_EQ(cpu.meshCalls, 0uz);
  ASSERT_NE(cpu.terms[MBXEngine::InducedElectrostatics], 0.0);
  for (const MBXDevice::Backend backend : backends())
  {
    const SelectedBackend selected(backend);
    const Evaluation device = evaluate(system, true);
    EXPECT_GT(device.meshCalls, 0uz) << nameOf(backend);
    expectElectrostaticsNear(device, cpu);
  }
}

// The full electrostatics of water on the device: real space, mesh and the induced dipoles.
TEST(mbx_device_electrostatics, full_electrostatics_of_water_agrees_with_the_cpu)
{
  System system = waterBox(18, 20.0);
  const Evaluation cpu = evaluate(system, false);
  ASSERT_NE(cpu.terms[MBXEngine::InducedElectrostatics], 0.0);
  const FullElectrostatics full(true);
  for (const MBXDevice::Backend backend : backends())
  {
    const SelectedBackend selected(backend);
    const Evaluation device = evaluate(system, true);
    // the mesh of MBX was not asked: the solver of the device answered
    EXPECT_EQ(device.meshCalls, 1uz) << nameOf(backend);
    expectElectrostaticsNear(device, cpu);
  }
}

// Molecules that have drifted many cells away are the same configuration. A device in single precision would lose
// the distances within a molecule on such positions: they reach it wrapped, each molecule as a whole.
TEST(mbx_device_electrostatics, molecules_far_outside_the_cell_give_the_energy_of_those_inside)
{
  System system = waterBox(18, 20.0);
  const Evaluation inside = evaluate(system, false);
  for (std::size_t molecule = 0; molecule < 18; ++molecule)
  {
    const double3 shift(20.0 * 4000.0 * static_cast<double>(molecule % 3), -20.0 * 2500.0, 20.0 * 100000.0);
    for (Atom& atom : system.spanOfMolecule(0, molecule)) atom.position += shift;
  }
  // (the CPU on the same positions, for the terms the device has no part in; its electrostatics are those of the
  // molecules inside the cell to the rounding of the shifted positions)
  const Evaluation cpu = evaluate(system, false);
  EXPECT_NEAR(cpu.terms[MBXEngine::PermanentElectrostatics], inside.terms[MBXEngine::PermanentElectrostatics], 1e-6);
  EXPECT_NEAR(cpu.terms[MBXEngine::InducedElectrostatics], inside.terms[MBXEngine::InducedElectrostatics], 1e-6);
  const FullElectrostatics full(true);
  for (const MBXDevice::Backend backend : backends())
  {
    const SelectedBackend selected(backend);
    expectElectrostaticsNear(evaluate(system, true), cpu);
  }
}

// The cut-offs of MBX are part of the minimum-image check of a system: a cell that is narrower than twice the
// largest of them is refused at the start, as the volume move refuses it as a trial.
TEST(mbx_device_electrostatics, cell_below_twice_the_cutoff_of_mbx_is_refused)
{
  System fits = waterBox(2, 20.0);
  EXPECT_NO_THROW(fits.checkMinimumImageCutOffs());
  System narrow = waterBox(2, 17.0);  // the two-body cut-off of the settings is 9
  narrow.forceField.cutOffMoleculeVDW = 8.0;
  narrow.forceField.cutOffCoulomb = 8.0;
  EXPECT_THROW(narrow.checkMinimumImageCutOffs(), std::runtime_error);
}

// The induced energy in its two parts. The direct polarization is that of dipoles in the field E of the permanent
// charges, -1/2 sum a E^2 (the values below are that sum, taken from the field of the device solver); the mutual
// induction is what the converged dipoles add. Without 'MBXMutualInduction' the first is the induced energy that
// is sampled, on the CPU and on every device, and no dipole equations are solved.
TEST(mbx_device_electrostatics, direct_polarization_and_mutual_induction)
{
  struct Case
  {
    System system;
    double direct;  // kcal/mol
  };
  std::vector<Case> cases;
  cases.push_back({waterBox(18, 20.0), -3.84145});
  cases.push_back({carbonDioxideInMFI(4), -0.567301});
  for (Case& entry : cases)
  {
    System& system = entry.system;
    const Evaluation full = evaluate(system, false);
    EXPECT_NEAR(system.mbxDirectPolarization(), entry.direct, 2.0e-5);
    // (the mutual induction is the smaller part, and here it weakens the dipoles)
    const double mutual = full.terms[MBXEngine::InducedElectrostatics] - system.mbxDirectPolarization();
    EXPECT_GT(mutual, 0.0);
    EXPECT_LT(mutual, 0.25 * std::abs(entry.direct));

    std::vector<AtomDynamics> withMutualInduction(system.spanOfMoleculeAtoms().size());
    (void)system.mbxGradients(system.spanOfMoleculeAtoms(), withMutualInduction);

    system.mbx.mutualInduction = false;
    const std::size_t solved = system.mbx.engine.statistics.exactCalls;
    const Evaluation cpu = evaluate(system, false);
    EXPECT_EQ(system.mbx.engine.statistics.exactCalls, solved);
    EXPECT_NEAR(cpu.terms[MBXEngine::InducedElectrostatics], entry.direct, 2.0e-5);
    EXPECT_NEAR(cpu.terms[MBXEngine::PermanentElectrostatics], full.terms[MBXEngine::PermanentElectrostatics], 1e-10);
    EXPECT_NEAR(cpu.terms[MBXEngine::InducedElectrostatics], system.mbxDirectPolarization(), 1.0e-12);
    // the gradients are those of this energy (water has the larger dipoles), without solving for dipoles
    {
      const auto reuse = std::exchange(system.mbx.reuseStateEnergy, false);
      const std::span<Atom> atoms = system.spanOfMoleculeAtoms();
      std::vector<AtomDynamics> dynamics(atoms.size());
      (void)system.mbxGradients(atoms, dynamics);
      EXPECT_EQ(system.mbx.engine.statistics.exactCalls, solved);
      const double delta = 1e-3;
      double distinct = 0.0;
      for (const std::size_t atom : {0uz, 4uz})
      {
        const double3 saved = atoms[atom].position;
        const auto energyAt = [&](double steps)
        {
          atoms[atom].position.x = saved.x + steps * delta;
          return system.mbxEnergy();
        };
        const double numerical =
            (energyAt(-2.0) - 8.0 * energyAt(-1.0) + 8.0 * energyAt(1.0) - energyAt(2.0)) / (12.0 * delta);
        atoms[atom].position = saved;
        EXPECT_NEAR(dynamics[atom].gradient.x, numerical, 5e-3 * std::max(1.0, std::abs(numerical)));
        distinct = std::max(distinct, std::abs(dynamics[atom].gradient.x - withMutualInduction[atom].gradient.x));
      }
      // (and not those of MBX with its converged dipoles)
      EXPECT_GT(distinct, 1.0);
      system.mbx.reuseStateEnergy = reuse;
    }

    const FullElectrostatics onDevice(true);
    for (const MBXDevice::Backend backend : backends())
    {
      const SelectedBackend selected(backend);
      expectElectrostaticsNear(evaluate(system, true), cpu);
    }
  }
}

// A block and hybrid Monte Carlo need the mutual induction and the gradients it gives.
TEST(mbx_device_electrostatics, moves_that_need_the_mutual_induction_are_refused_without_it)
{
  System system = waterBox(2, 20.0);
  EXPECT_NO_THROW(system.validateMBX());
  system.mbx.mutualInduction = false;
  EXPECT_NO_THROW(system.validateMBX());
  system.mbx.cbmcBlockLength = 5;
  EXPECT_THROW(system.validateMBX(), std::runtime_error);
}

// The full electrostatics of carbon dioxide in the field of a rigid framework.
TEST(mbx_device_electrostatics, full_electrostatics_of_carbon_dioxide_in_a_framework_agrees_with_the_cpu)
{
  System system = carbonDioxideInMFI(4);
  const Evaluation cpu = evaluate(system, false);
  ASSERT_NE(cpu.terms[MBXEngine::InducedElectrostatics], 0.0);
  const FullElectrostatics full(true);
  for (const MBXDevice::Backend backend : backends())
  {
    const SelectedBackend selected(backend);
    const Evaluation device = evaluate(system, true);
    EXPECT_EQ(device.meshCalls, 1uz) << nameOf(backend);
    expectElectrostaticsNear(device, cpu);
  }
}

// The same with the potential and field of the framework at the sites sampled on the device
// (MBX_GPU_FRAMEWORK_FIELD=1), not on the CPU.
TEST(mbx_device_electrostatics, framework_field_on_the_device_agrees_with_the_cpu)
{
  System system = carbonDioxideInMFI(4);
  const Evaluation cpu = evaluate(system, false);
  const FullElectrostatics full(true);
  for (const MBXDevice::Backend backend : backends())
  {
    const SelectedBackend selected(backend);
    const Evaluation sampledOnHost = evaluate(system, true);
    EXPECT_EQ(system.mbx.engine.statistics.gpuFrameworkCalls, 0uz) << nameOf(backend);
    const std::size_t samplesOfHost = system.mbx.engine.statistics.siteEvaluations;
    const Evaluation device = [&]
    {
      const Environment frameworkOnDevice("MBX_GPU_FRAMEWORK_FIELD", "1");
      return evaluate(system, true);
    }();
    EXPECT_EQ(system.mbx.engine.statistics.gpuFrameworkCalls, 1uz) << nameOf(backend);
    EXPECT_EQ(system.mbx.engine.statistics.gpuFrameworkFallbacks, 0uz) << nameOf(backend);
    EXPECT_EQ(system.mbx.engine.statistics.siteEvaluations, samplesOfHost) << nameOf(backend);
    EXPECT_EQ(device.meshCalls, 1uz) << nameOf(backend);
    expectElectrostaticsNear(device, cpu);
    std::println("    {}: permanent {:.9f} (field of the host: {:.9f}, cpu: {:.9f}) kcal/mol", nameOf(backend),
                 device.terms[MBXEngine::PermanentElectrostatics],
                 sampledOnHost.terms[MBXEngine::PermanentElectrostatics],
                 cpu.terms[MBXEngine::PermanentElectrostatics]);
    system.mbx.engine.statistics = {};
  }
}

// Two molecules in a framework with an oxygen of each close to one of the other: the damped potential and field
// of such a pair are differences of terms that grow as 1/r and 1/r^3, which a device in single precision has to
// take without that difference.
TEST(mbx_device_electrostatics, sites_of_two_molecules_that_are_close_agree_with_the_cpu)
{
  const FullElectrostatics full(true);
  for (const double separation : {0.5, 0.05, 0.002})
  {
    std::vector<double3> positions;
    positions.append_range(carbonDioxideAt(double3(10.011, 2.97475, 0.0), 2));
    positions.append_range(carbonDioxideAt(double3(10.011 + separation + 1.149, 2.97475, 1.149), 0));
    positions.append_range(carbonDioxideAt(double3(10.011, 10.97475, 0.0), 1));
    System system = carbonDioxideInMFI(positions);
    const Evaluation cpu = evaluate(system, false);
    for (const MBXDevice::Backend backend : backends())
    {
      const SelectedBackend selected(backend);
      std::println("    {} at {} A", nameOf(backend), separation);
      const Evaluation device = evaluate(system, true);
      EXPECT_EQ(device.meshCalls, 1uz) << nameOf(backend);
      expectElectrostaticsNear(device, cpu);
    }
  }
}

// Cells that are not orthorhombic, for the mesh of the device: the splines of the sites and the influence function
// are those of a triclinic cell (helPME takes it with the first lattice vector along x).
TEST(mbx_device_electrostatics, mesh_in_a_triclinic_cell_agrees_with_the_cpu)
{
  const double degrees = std::numbers::pi / 180.0;
  const FullElectrostatics meshOnly(false);
  System carbonDioxide = carbonDioxideBox(12, 24.0);
  carbonDioxide.simulationBox = SimulationBox(24.0, 25.0, 26.0, 80.0 * degrees, 95.0 * degrees, 75.0 * degrees);
  System water = waterBox(18, 20.0);
  water.simulationBox = SimulationBox(22.0, 23.0, 24.0, 80.0 * degrees, 95.0 * degrees, 75.0 * degrees);
  for (System* system : {&carbonDioxide, &water})
  {
    const Evaluation cpu = evaluate(*system, false);
    EXPECT_EQ(cpu.meshCalls, 0uz);
    ASSERT_NE(cpu.terms[MBXEngine::InducedElectrostatics], 0.0);
    for (const MBXDevice::Backend backend : backends())
    {
      const SelectedBackend selected(backend);
      const Evaluation device = evaluate(*system, true);
      EXPECT_GT(device.meshCalls, 0uz) << nameOf(backend);
      expectElectrostaticsNear(device, cpu);
    }
  }
}

// The full electrostatics in a triclinic framework (chabazite: a rhombohedral cell of 94 degrees), with the field
// of the framework sampled on the host and on the device.
TEST(mbx_device_electrostatics, full_electrostatics_in_a_triclinic_framework_agrees_with_the_cpu)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  std::vector<double3> positions;
  positions.append_range(carbonDioxideAt(double3(4.7, 4.7, 4.7), 2));
  positions.append_range(carbonDioxideAt(double3(14.0, 13.0, 12.0), 0));
  System system(forceField, std::nullopt, false, 300.0, 1e4, 1.0, Framework::makeCHA(forceField, int3(3, 3, 3)),
                {carbonDioxide(forceField)}, {positions}, {0}, 5);
  configure(system, settings());
  system.mbx.cacheFrameworkField = true;
  ASSERT_GT(std::abs(system.simulationBox.cell.bx), 1.0);  // (the cell is not orthorhombic)
  const Evaluation cpu = evaluate(system, false);
  ASSERT_NE(cpu.terms[MBXEngine::InducedElectrostatics], 0.0);
  const FullElectrostatics full(true);
  for (const MBXDevice::Backend backend : backends())
  {
    const SelectedBackend selected(backend);
    for (const bool frameworkOnDevice : {false, true})
    {
      const Environment field("MBX_GPU_FRAMEWORK_FIELD", frameworkOnDevice ? "1" : "0");
      system.mbx.engine.statistics = {};
      const Evaluation device = evaluate(system, true);
      EXPECT_EQ(device.meshCalls, 1uz) << nameOf(backend);
      EXPECT_EQ(system.mbx.engine.statistics.gpuFrameworkCalls, frameworkOnDevice ? 1uz : 0uz) << nameOf(backend);
      EXPECT_EQ(system.mbx.engine.statistics.gpuFrameworkFallbacks, 0uz) << nameOf(backend);
      expectElectrostaticsNear(device, cpu);
    }
  }
}

// Sites of two molecules on the same point have no energy. The device says so with an exception, where a value
// that is not a number would have gone on into the acceptance of a move; the evaluation after it is not affected.
// (No comparison with the CPU here: the dipole solver of MBX ends the process on such a configuration.)
TEST(mbx_device_electrostatics, coincident_sites_are_refused_with_an_exception)
{
  const FullElectrostatics full(true);
  std::vector<double3> positions;
  positions.append_range(carbonDioxideAt(double3(10.011, 2.97475, 0.0), 2));
  // (an oxygen of the second molecule on one of the first)
  positions.append_range(carbonDioxideAt(double3(10.011 + 1.149, 2.97475, 1.149), 0));
  System coincident = carbonDioxideInMFI(positions);
  System apart = carbonDioxideInMFI(2);
  const Evaluation cpu = evaluate(apart, false);
  for (const MBXDevice::Backend backend : backends())
  {
    const SelectedBackend selected(backend);
    for (const bool frameworkOnDevice : {false, true})
    {
      const Environment field("MBX_GPU_FRAMEWORK_FIELD", frameworkOnDevice ? "1" : "0");
      EXPECT_THROW((void)evaluate(coincident, true), std::exception) << nameOf(backend);
      expectElectrostaticsNear(evaluate(apart, true), cpu);
    }
  }
}

// The same for a site on a charge of the framework, with the field of the framework sampled on the device.
TEST(mbx_device_electrostatics, a_site_on_a_framework_charge_is_refused_with_an_exception)
{
  const FullElectrostatics full(true);
  System system = carbonDioxideInMFI(2);
  const Evaluation cpu = evaluate(system, false);
  System onCharge = carbonDioxideInMFI(2);
  const double3 shift = onCharge.spanOfFrameworkAtoms()[5].position - onCharge.spanOfMolecule(0, 1)[1].position;
  for (Atom& atom : onCharge.spanOfMolecule(0, 1)) atom.position += shift;
  const Environment field("MBX_GPU_FRAMEWORK_FIELD", "1");
  for (const MBXDevice::Backend backend : backends())
  {
    const SelectedBackend selected(backend);
    EXPECT_THROW((void)evaluate(onCharge, true), std::exception) << nameOf(backend);
    expectElectrostaticsNear(evaluate(system, true), cpu);
  }
}
