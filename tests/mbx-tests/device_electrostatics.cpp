#include <gtest/gtest.h>

#include <cstdlib>

#include "../test_support.hpp"

import std;

import int3;
import double3;
import atom;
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

/// Sets MBX_GPU_ELECTROSTATICS for the scope: 1 takes the full electrostatics to the device, 0 the mesh only.
struct FullElectrostatics
{
  explicit FullElectrostatics(bool on) { setenv("MBX_GPU_ELECTROSTATICS", on ? "1" : "0", 1); }
  ~FullElectrostatics() { unsetenv("MBX_GPU_ELECTROSTATICS"); }
};

// The induced dipoles are converged far enough that the CPU and the device are compared, not their last iterations.
std::string settings(double tolerance = 1e-14)
{
  return std::format(
      R"({{"MBX": {{"box": [], "twobody_cutoff": 9.0, "threebody_cutoff": 5.0, "dipole_tolerance": {}, )"
      R"("dipole_method": "cg", "alpha_ewald_elec": 0.6, "grid_density_elec": 2.5, "spline_order_elec": 6, )"
      R"("alpha_ewald_disp": 0.6, "grid_density_disp": 2.5, "spline_order_disp": 6, "ignore_2b_poly": [], )"
      R"("ignore_3b_poly": []}}}})",
      tolerance);
}

void configure(System& system, const std::string& mbxSettings)
{
  const TemporaryDirectory directory;
  directory.write("mbx.json", mbxSettings);
  system.configureMBX((directory.path() / "mbx.json").string());
  system.mbxReuseStateEnergy = false;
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

System carbonDioxideInMFI(std::size_t numberOfMolecules)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  std::vector<double3> positions;
  for (std::size_t i = 0; i < numberOfMolecules; ++i)
  {
    positions.append_range(carbonDioxideAt(double3(10.011, 2.97475 + 4.0 * static_cast<double>(i), 0.0), 2 - i % 2));
  }
  System system(forceField, std::nullopt, false, 300.0, 1e4, 1.0, Framework::makeMFI(forceField, int3(2, 2, 2)),
                {carbonDioxide(forceField)}, {positions}, {0}, 5);
  configure(system, settings());
  // the full electrostatics of CO2 takes the framework from its potential and field at the sites
  system.mbxCacheFrameworkField = true;
  return system;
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
  std::size_t meshCalls;  ///< Particle-mesh Ewald evaluations on the device (none with the full electrostatics).
};

Evaluation evaluate(System& system, bool onDevice)
{
  system.mbxUseGPUPME = onDevice;
  system.mbx.clear();
  const std::size_t before = system.mbx.statistics.gpuPMECalls;
  MBXEngine::Terms terms{};
  (void)system.mbxEnergy(0, {}, {}, &terms);
  return {terms, system.mbx.statistics.gpuPMECalls - before};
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
  for (const std::size_t term : {MBXEngine::TwoBody, MBXEngine::ThreeBody, MBXEngine::Dispersion})
    EXPECT_DOUBLE_EQ(device.terms[term], cpu.terms[term]) << "term " << term;
}
}  // namespace

TEST(mbx_device_electrostatics, a_device_is_available)
{
  ASSERT_FALSE(backends().empty());
  for (const MBXDevice::Backend backend : backends())
  {
    MBXDevice::select(backend);
    EXPECT_FALSE(MBXDevice::deviceName().empty()) << nameOf(backend);
    std::println("    {}: {} ({} precision)", nameOf(backend), MBXDevice::deviceName(),
                 MBXDevice::doublePrecision() ? "double" : "single");
  }
  MBXDevice::select(MBXDevice::Backend::Automatic);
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
    MBXDevice::select(backend);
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
  MBXDevice::select(MBXDevice::Backend::Automatic);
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
    MBXDevice::select(backend);
    const Evaluation device = evaluate(system, true);
    EXPECT_GT(device.meshCalls, 0uz) << nameOf(backend);
    expectElectrostaticsNear(device, cpu);
  }
  MBXDevice::select(MBXDevice::Backend::Automatic);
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
    MBXDevice::select(backend);
    const Evaluation device = evaluate(system, true);
    // the mesh of MBX was not asked: the solver of the device answered
    EXPECT_EQ(device.meshCalls, 0uz) << nameOf(backend);
    expectElectrostaticsNear(device, cpu);
  }
  MBXDevice::select(MBXDevice::Backend::Automatic);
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
    MBXDevice::select(backend);
    const Evaluation device = evaluate(system, true);
    EXPECT_EQ(device.meshCalls, 0uz) << nameOf(backend);
    expectElectrostaticsNear(device, cpu);
  }
  MBXDevice::select(MBXDevice::Backend::Automatic);
}
