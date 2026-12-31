#include <gtest/gtest.h>

import std;

import finite_value;
import double3;
import double3x3;
import units;
import atom;
import atom_dynamics;
import pseudo_atom;
import vdwparameters;
import forcefield;
import component;
import molecule;
import simd_quatd;
import system;
import simulationbox;
import running_energy;
import integrators_update;
import spatial_decomposition_settings;
import spatial_decomposition_force_engine;
import spatial_decomposition_device_step;
import spatial_decomposition_device_context;
import spatial_decomposition_device_kernels;

namespace
{
/// Whether a single-precision value that a device handed back is a finite number, read off its bits: this file is
/// compiled like the kits, with a compiler that holds every value to be finite.
bool isFiniteFloat(float value)
{
  volatile std::uint32_t bits = std::bit_cast<std::uint32_t>(value);
  const std::uint32_t copy = bits;
  return (copy & 0x7F800000u) != 0x7F800000u;
}

bool isFiniteVector(const double3& v) { return isFiniteValue(v.x) && isFiniteValue(v.y) && isFiniteValue(v.z); }

std::vector<PairDevice> availableDevices()
{
  std::vector<PairDevice> devices;
  for (const PairDevice device : {PairDevice::OpenCL, PairDevice::Metal, PairDevice::CUDA})
  {
    if (DeviceStep::available(device)) devices.push_back(device);
  }
  return devices;
}

/// The largest (sigma / r)^6 at which the single-precision kernels evaluate a Lennard-Jones term of strength
/// 4 epsilon, from its definition: 2^k with k = (108 - e) / 2 rounded down, e the binary exponent of 4 epsilon held
/// between 0 and 108. With (sigma / r)^6 <= 2^k and 1 / r^2 <= 1e4 < 2^14 the gradient factor
/// 12 * 4 epsilon (sigma / r)^6 ((sigma / r)^6 - 1/2) / r^2 is below 2^4 2^(e+1) 2^(2k) 2^14 <= 2^127.
float lennardJonesBound(float epsilon4)
{
  const int exponent = std::clamp(std::ilogb(epsilon4), 0, 108);
  return std::ldexp(1.0f, (108 - exponent) / 2);
}

// A xenon-like atom (sigma 4.10 A, epsilon 221 K): 4 epsilon is 735 in the units of the program, between 2^9 and
// 2^10, so the bound on (sigma / r)^6 is 2^49 = 5.6e14, and at the 0.01 A the kernels hold a pair at
// (sigma / r)^6 = 4.75e15 is above it. Unbounded, the gradient factor there is 12 * 735 * (4.75e15)^2 * 1e4 = 2e39,
// beyond a float (3.4e38).
constexpr double xenonSigma = 4.10;
constexpr double xenonEpsilon = 221.0;

ForceField makeXenonForceField()
{
  return ForceField({{"Xe", false, 131.293, 0.0, 0.0, 54, false}}, {{xenonEpsilon, xenonSigma}},
                    ForceField::MixingRule::Lorentz_Berthelot, 10.0, 10.0, 10.0, false, false, false);
}

Component makeXenon(const ForceField& forceField)
{
  return Component(forceField, "Xe", 289.7, 5.84e6, 0.0, {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)},
                   {}, {}, 5, 21);
}

/// Xenon atoms on a cubic lattice of 'perAxis' sites per axis in a box of 26 A.
System makeXenonLattice(const ForceField& forceField, const Component& xenon, std::size_t perAxis)
{
  System system(forceField, SimulationBox(26.0, 26.0, 26.0), false, 300.0, 1e4, 1.0, {}, {xenon}, {}, {0}, 5);
  const double spacing = 26.0 / static_cast<double>(perAxis);
  for (std::size_t ix = 0; ix < perAxis; ++ix)
    for (std::size_t iy = 0; iy < perAxis; ++iy)
      for (std::size_t iz = 0; iz < perAxis; ++iz)
      {
        const double3 position = spacing * double3(static_cast<double>(ix) + 0.5, static_cast<double>(iy) + 0.5,
                                                   static_cast<double>(iz) + 0.5);
        Atom atom = xenon.atoms[0];
        atom.position = position;
        system.insertMolecule(0, Molecule(position, simd_quatd(), xenon.totalMass, 0, 1), {atom});
      }
  return system;
}

SpatialDecompositionSettings settingsFor(std::size_t threads)
{
  SpatialDecompositionSettings settings;
  settings.numberOfThreads = threads;
  settings.verletSkin = 1.0;
  settings.meshSpacing = 0.5;
  settings.interpolationOrder = 5;
  return settings;
}

/// Two xenon atoms of different molecules inside the 0.01 A at which the single-precision pair kernels hold a pair,
/// among 62 others at ordinary distances: on one point, and 1/256 A apart along x (a separation with two components
/// that are zero). The pair is evaluated with (sigma / r)^6 at its bound B = 2^49, so its energy is
/// 4 epsilon (B^2 - B) and its gradient factor -12 * 4 epsilon B (B - 1/2) * 1e4, which times the separation is zero
/// for the pair on one point and along x for the other. Unbounded, the factor was an infinity and the gradients of
/// both atoms and the strain were infinity times zero.
/// With a switched potential the pair is next to others that are in the switching region (8 to 10 A; the lattice has
/// neighbours at 9.2 A) and is below it itself: its energy is the same, but for the constant of the force switch.
/// The atom that is moved to the first one is 'moved' of the lattice: which atoms share a register with it depends on
/// the order of the atoms in space.
void expectPairInsideTheClampDistanceIsFinite(
    const SpatialDecompositionSettings& settings,
    ForceField::TruncationMethod truncation = ForceField::TruncationMethod::Truncated, std::size_t moved = 1)
{
  ForceField forceField = makeXenonForceField();
  const float epsilon4 = static_cast<float>(4.0 * forceField(0, 0).parameters.x);
  forceField.setTruncationMethod(truncation, 8.0);
  const Component xenon = makeXenon(forceField);
  const double bound = static_cast<double>(lennardJonesBound(epsilon4));
  ASSERT_EQ(bound, std::ldexp(1.0, 49));
  ASSERT_GT(std::pow(xenonSigma, 6) * 1.0e12, bound);
  const double pairEnergy = static_cast<double>(epsilon4) * (bound * bound - bound);

  for (const double separation : {0.0, 1.0 / 256.0})
  {
    SCOPED_TRACE(std::format("separation {} A", separation));
    System system = makeXenonLattice(forceField, xenon, 4);
    std::span<Atom> atoms = system.spanOfMoleculeAtoms();
    ASSERT_EQ(atoms.size(), 64uz);
    atoms[moved].position = atoms[0].position + double3(separation, 0.0, 0.0);
    system.moleculeData[moved].centerOfMassPosition = atoms[moved].position;

    SpatialDecompositionForceEngine engine(settings);
    engine.initialize(system);
    ASSERT_TRUE(engine.usesFastKernel());
    ASSERT_EQ(engine.usesDevice(), settings.pairDevice != PairDevice::CPU);
    const RunningEnergy energy = engine.computeGradients(system, true);

    // the energy of the pair, next to which those of the lattice (some 1e4) are below the rounding of a double;
    // the kernels form it in single precision with a handful of operations, each good to 2^-24 = 6e-8
    EXPECT_TRUE(isFiniteValue(energy.moleculeMoleculeVDW));
    EXPECT_NEAR(energy.moleculeMoleculeVDW, pairEnergy, 1.0e-6 * pairEnergy);

    const std::span<const AtomDynamics> dynamics = system.spanOfMoleculeDynamics();
    for (std::size_t i = 0; i < dynamics.size(); ++i)
    {
      EXPECT_TRUE(isFiniteVector(dynamics[i].gradient)) << "atom " << i;
    }
    const double3x3 pressure = engine.molecularPressureTensor();
    for (const double element : {pressure.ax, pressure.ay, pressure.az, pressure.bx, pressure.by, pressure.bz,
                                 pressure.cx, pressure.cy, pressure.cz})
    {
      EXPECT_TRUE(isFiniteValue(element));
    }

    if (separation > 0.0)
    {
      // the gradient of the first atom points at the second, and the other way round. The kernels know the
      // separation to the rounding of two single-precision positions of some 10 A (1e-6 A each), 5e-4 of 1/256 A.
      const double gradient = 12.0 * static_cast<double>(epsilon4) * bound * (bound - 0.5) * 1.0e4 * separation;
      EXPECT_NEAR(dynamics[0].gradient.x, gradient, 1.0e-3 * gradient);
      EXPECT_NEAR(dynamics[moved].gradient.x, -gradient, 1.0e-3 * gradient);
    }
  }
}

/// The PolymerParameters struct of polymer_kernel_source.cpp, field for field.
struct PolymerParameters
{
  float cell[9]{};
  float inverseCell[9]{};
  float cutOffVDWSquared{};
  float cutOffChargeSquared{};
  float alpha{};
  float alphaSquared{};
  float alphaOverSqrtPi{};
  float twoAlphaOverSqrtPi{};
  float coulombFactor{};
  std::uint32_t useCharge{};
  std::uint32_t orthorhombic{};
  std::uint32_t numberOfTerms{};
  std::uint32_t numberOfAtoms{};
  std::uint32_t switchMode{};
  float switchDistanceSquared{};
  float switchDistance{};
  float switchInverseWidth{};
  float switchInverseCutOff3{};
  float switchA12{1.0f};
  float switchA6{1.0f};
  std::uint32_t fourier{};
  std::uint32_t retypeStart{}, retypeOffset{}, padding{};
};
static_assert(sizeof(PolymerParameters) == 160);

/// The BondedParameters struct of bonded_kernel_source.cpp (without the dipole part), field for field.
struct BondedParameters
{
  float alpha{};
  float twoAlphaOverSqrtPi{};
  float selfPrefactor{};
  float coulombFactor{};
  std::uint32_t useCharge{};
  std::uint32_t numberOfSlots{};
  std::uint32_t numberOfInstances{};
  std::uint32_t atomPartialOffset{};
  float cutOffVDWSquared{};
  float cutOffChargeSquared{};
  std::uint32_t fourier{};
  std::uint32_t switchMode{};
  float switchDistanceSquared{};
  float switchDistance{};
  float switchInverseWidth{};
  float switchInverseCutOff3{};
  float switchA12{1.0f};
  float switchA6{1.0f};
  float cell[9]{};
  float inverseCell[9]{};
  std::uint32_t orthorhombic{};
  float chargeCutoffLow{}, cutoffBand{};
  std::uint32_t atoms{};
};
static_assert(sizeof(BondedParameters) == 160);

// A kernel that calls one term function of the bonded and of the polymer kernels per work-item, with the arguments
// of its case, and hands back what the function returned. Appended to the two sources, as the polymer kernels are.
// A case is four float4: (function, selector, a, b), parameters 0..3, parameters 4..5, the separation. Functions:
// 0 polymerPairState (selector: the treatment, a: the squared separation, b: the product of the charges; back come
// the three energies and the gradient factor), 1 pairTerm (selector: the kind, a and b: the charges; back come the
// energy and the gradient on the first atom), 2 bondTerm (selector: the type; back the same), 3 to 6 fields of the
// two parameter structs, which say that the structs of this file are laid out as those of the kernels.
const char* const termProbeSource = R"CLC(
KERNEL_GROUP_SIZE(POLYMER_GROUP)
void termProbe(GLOBAL const float4* RESTRICT input, CONSTANT const PolymerParameters* p,
               CONSTANT const BondedParameters* b, GLOBAL float4* RESTRICT output,
               VALUE_ARG(uint, numberOfCases) KERNEL_INDEX_ARGS)
{
  const uint g = GLOBAL_ID();
  if (g < numberOfCases)
  {
    const float4 what = input[4 * g];
    const float4 first = input[4 * g + 1];
    const float4 second = input[4 * g + 2];
    const float4 separation = input[4 * g + 3];
    const uint function = (uint)what.x;
    const uint selector = (uint)what.y;
    float P[6];
    P[0] = first.x;
    P[1] = first.y;
    P[2] = first.z;
    P[3] = first.w;
    P[4] = second.x;
    P[5] = second.y;
    float4 result = FLOAT4(0.0f, 0.0f, 0.0f, 0.0f);
    float3 gA = FLOAT3(0.0f, 0.0f, 0.0f);
    float3 gB = FLOAT3(0.0f, 0.0f, 0.0f);
    if (function == 0u)
    {
      float uVDW = 0.0f;
      float uCoulomb = 0.0f;
      float uExclusion = 0.0f;
      float factor = 0.0f;
      polymerPairState(selector, P, what.z, what.w, p, &uVDW, &uCoulomb, &uExclusion, &factor);
      result = FLOAT4(uVDW, uCoulomb, uExclusion, factor);
    }
    else if (function == 1u)
    {
      const float U = pairTerm(selector, P, FLOAT4(separation.x, separation.y, separation.z, what.z),
                               FLOAT4(0.0f, 0.0f, 0.0f, what.w), b, &gA, &gB);
      result = FLOAT4(U, gA.x, gA.y, gA.z);
    }
    else if (function == 2u)
    {
      const float U = bondTerm(selector, P, separation.xyz, FLOAT3(0.0f, 0.0f, 0.0f), &gA, &gB);
      result = FLOAT4(U, gA.x, gA.y, gA.z);
    }
    else if (function == 3u)
    {
      result = FLOAT4(p->cutOffVDWSquared, p->cutOffChargeSquared, p->alpha, p->twoAlphaOverSqrtPi);
    }
    else if (function == 4u)
    {
      result = FLOAT4(p->coulombFactor, (float)p->useCharge, (float)p->fourier, (float)p->switchMode);
    }
    else if (function == 5u)
    {
      result = FLOAT4(b->cutOffVDWSquared, b->cutOffChargeSquared, b->alpha, b->twoAlphaOverSqrtPi);
    }
    else if (function == 6u)
    {
      result = FLOAT4(b->coulombFactor, (float)b->useCharge, (float)b->fourier, (float)b->switchMode);
    }
    output[g] = result;
  }
}
)CLC";

struct ProbeCase
{
  std::uint32_t function{};
  std::uint32_t selector{};
  float a{};
  float b{};
  std::array<float, 6> parameters{};
  std::array<float, 3> separation{};
};

using Float4 = std::array<float, 4>;

constexpr double pi = 3.14159265358979323846;
constexpr float probeCutOffVDWSquared = 144.0f;
constexpr float probeCutOffChargeSquared = 121.0f;
constexpr float probeAlpha = 0.25f;

/// The term probe on one device: compiled once, launched for a set of cases with or without the Fourier sum.
class TermProbe
{
 public:
  explicit TermProbe(PairDevice device)
  {
    step.initialize(device);
    const std::string source = std::string(deviceKernelBondedSource) + deviceKernelPolymerSource + termProbeSource;
    kernel = step.deviceContext().compileKernel("termProbe", source.c_str(), DeviceMath::Relaxed, "termProbe");
  }

  static float coulombFactor() { return static_cast<float>(Units::CoulombicConversionFactor); }

  std::vector<Float4> run(bool fourier, const std::vector<ProbeCase>& cases)
  {
    DeviceContext& context = step.deviceContext();
    PolymerParameters polymer{};
    polymer.cutOffVDWSquared = probeCutOffVDWSquared;
    polymer.cutOffChargeSquared = probeCutOffChargeSquared;
    polymer.alpha = probeAlpha;
    polymer.alphaSquared = probeAlpha * probeAlpha;
    polymer.alphaOverSqrtPi = static_cast<float>(static_cast<double>(probeAlpha) / std::sqrt(pi));
    polymer.twoAlphaOverSqrtPi = static_cast<float>(2.0 * static_cast<double>(probeAlpha) / std::sqrt(pi));
    polymer.coulombFactor = coulombFactor();
    polymer.useCharge = 1;
    polymer.fourier = fourier ? 1 : 0;
    BondedParameters bonded{};
    bonded.alpha = polymer.alpha;
    bonded.twoAlphaOverSqrtPi = polymer.twoAlphaOverSqrtPi;
    bonded.coulombFactor = polymer.coulombFactor;
    bonded.useCharge = 1;
    bonded.cutOffVDWSquared = polymer.cutOffVDWSquared;
    bonded.cutOffChargeSquared = polymer.cutOffChargeSquared;
    bonded.fourier = polymer.fourier;

    // the cases, and after them the four that hand back fields of the two structs
    std::vector<ProbeCase> all = cases;
    for (const std::uint32_t function : {3u, 4u, 5u, 6u}) all.push_back(ProbeCase{.function = function});
    const std::uint32_t count = static_cast<std::uint32_t>(all.size());
    if (count > groupSize) throw std::runtime_error("too many cases for one work-group of the probe");
    std::vector<Float4> input;
    for (const ProbeCase& c : all)
    {
      input.push_back({static_cast<float>(c.function), static_cast<float>(c.selector), c.a, c.b});
      input.push_back({c.parameters[0], c.parameters[1], c.parameters[2], c.parameters[3]});
      input.push_back({c.parameters[4], c.parameters[5], 0.0f, 0.0f});
      input.push_back({c.separation[0], c.separation[1], c.separation[2], 0.0f});
    }

    DeviceBufferOwner inputBuffer, polymerBuffer, bondedBuffer, outputBuffer;
    inputBuffer.allocate(context, input.size() * sizeof(Float4), DeviceMemory::Device);
    context.write(inputBuffer.get(), 0, input.size() * sizeof(Float4), input.data(), true);
    polymerBuffer.allocate(context, sizeof(PolymerParameters), DeviceMemory::Device);
    context.write(polymerBuffer.get(), 0, sizeof(PolymerParameters), &polymer, true);
    bondedBuffer.allocate(context, sizeof(BondedParameters), DeviceMemory::Device);
    context.write(bondedBuffer.get(), 0, sizeof(BondedParameters), &bonded, true);
    std::vector<Float4> output(groupSize, Float4{});
    outputBuffer.allocate(context, output.size() * sizeof(Float4), DeviceMemory::Device);
    context.write(outputBuffer.get(), 0, output.size() * sizeof(Float4), output.data(), true);

    const DeviceArg arguments[] = {DeviceArg::of(inputBuffer.get()), DeviceArg::of(polymerBuffer.get()),
                                   DeviceArg::of(bondedBuffer.get()), DeviceArg::of(outputBuffer.get()),
                                   DeviceArg::value(count)};
    context.launch(kernel, arguments, 1, groupSize);
    context.read(outputBuffer.get(), 0, output.size() * sizeof(Float4), output.data());
    context.finish();

    // the structs of this file are those of the kernels
    const std::size_t echo = cases.size();
    EXPECT_EQ(output[echo], (Float4{polymer.cutOffVDWSquared, polymer.cutOffChargeSquared, polymer.alpha,
                                    polymer.twoAlphaOverSqrtPi}));
    EXPECT_EQ(output[echo + 1], (Float4{polymer.coulombFactor, 1.0f, fourier ? 1.0f : 0.0f, 0.0f}));
    EXPECT_EQ(output[echo + 2], (Float4{bonded.cutOffVDWSquared, bonded.cutOffChargeSquared, bonded.alpha,
                                        bonded.twoAlphaOverSqrtPi}));
    EXPECT_EQ(output[echo + 3], (Float4{bonded.coulombFactor, 1.0f, fourier ? 1.0f : 0.0f, 0.0f}));
    output.resize(cases.size());
    return output;
  }

 private:
  /// POLYMER_GROUP of the kernel source
  static constexpr std::size_t groupSize = 64;
  DeviceStep step;
  DeviceKernel kernel{};
};

void expectFinite(const Float4& values, const std::string& label)
{
  for (std::size_t k = 0; k < values.size(); ++k)
  {
    EXPECT_TRUE(isFiniteFloat(values[k])) << label << ", value " << k;
  }
}

// What the term functions make of a value in single precision: some tens of operations, each good to 2^-24 = 6e-8,
// and an erfc that the Metal dialect supplies to 1.2e-7. The defects these tests are about are infinities, values
// that are no number, and energies that were left out.
constexpr double termTolerance = 1.0e-5;

void expectClose(float actual, double expected, const std::string& label)
{
  EXPECT_TRUE(isFiniteFloat(actual)) << label;
  EXPECT_NEAR(static_cast<double>(actual), expected, termTolerance * std::abs(expected)) << label;
}
}  // namespace

// The single-precision pair kernels hold a pair at no less than 0.01 A, which keeps the energy of two atoms on one
// point finite but not the gradient factor: for ordinary parameters it is beyond a float there, and the infinity
// times a component of the separation that is zero is no number, in the forces of both atoms and in the strain.
// The device pair kernel, with two atoms of different molecules on one point and with two closer than 0.01 A.
TEST(DEVICE_KERNEL_OVERFLOW_FIXES, device_pair_kernel_keeps_a_pair_inside_the_clamp_distance_finite)
{
  const std::vector<PairDevice> devices = availableDevices();
  if (devices.empty()) GTEST_SKIP() << "no device";
  for (const PairDevice device : devices)
  {
    SCOPED_TRACE(pairDeviceName(device));
    SpatialDecompositionSettings settings = settingsFor(2);
    settings.pairDevice = device;
    expectPairInsideTheClampDistanceIsFinite(settings);
    for (const auto truncation : {ForceField::TruncationMethod::Switched, ForceField::TruncationMethod::ForceSwitched})
    {
      SCOPED_TRACE(ForceField::truncationMethodName(truncation));
      expectPairInsideTheClampDistanceIsFinite(settings, truncation);
    }
  }
}

// The same in the single-precision cluster kernel of the host (mixed precision), which holds the pair at the same
// bound as the device pair kernel: the two count the same energy for it.
TEST(DEVICE_KERNEL_OVERFLOW_FIXES, mixed_precision_cluster_kernel_keeps_a_pair_inside_the_clamp_distance_finite)
{
  SpatialDecompositionSettings settings = settingsFor(2);
  settings.pairPrecision = PairPrecision::Mixed;
  expectPairInsideTheClampDistanceIsFinite(settings);
}

// And with a switched potential. The kernel works out the switch for all lanes of a register as soon as one of them is
// in the switching region, and blends it in with a weight of nought for the others: for the pair inside the clamp
// distance that was nought times an infinity, also with (sigma / r)^6 at its bound.
TEST(DEVICE_KERNEL_OVERFLOW_FIXES, mixed_precision_cluster_kernel_keeps_such_a_pair_finite_next_to_a_switched_one)
{
  SpatialDecompositionSettings settings = settingsFor(2);
  settings.pairPrecision = PairPrecision::Mixed;
  for (const auto truncation : {ForceField::TruncationMethod::Switched, ForceField::TruncationMethod::ForceSwitched})
  {
    for (std::size_t moved = 1; moved < 64; ++moved)
    {
      SCOPED_TRACE(std::format("{}, atom {}", ForceField::truncationMethodName(truncation), moved));
      expectPairInsideTheClampDistanceIsFinite(settings, truncation, moved);
    }
  }
}

// The bound is one function of the kernel sources, formed from the exponent bits of 4 epsilon with integer
// arithmetic, so that every device and the host hold a pair at the same number: the power of two of its definition.
TEST(DEVICE_KERNEL_OVERFLOW_FIXES, lennard_jones_bound_of_the_device_kernels_is_the_power_of_two_of_its_definition)
{
  const std::vector<PairDevice> devices = availableDevices();
  if (devices.empty()) GTEST_SKIP() << "no device";
  // strengths below one (held at the bound of one), ordinary ones, the two sides of a power of two, those at which
  // the bound reaches one (2^108 and above), and zero
  const std::vector<float> strengths = {0.0f,
                                        1.0e-30f,
                                        0.75f,
                                        1.0f,
                                        1.9999999f,
                                        2.0f,
                                        3.9999998f,
                                        4.0f,
                                        260.0f,
                                        735.0f,
                                        1024.0f,
                                        1.6e10f,
                                        std::ldexp(1.0f, 107),
                                        std::ldexp(1.0f, 108),
                                        std::ldexp(1.0f, 109),
                                        std::numeric_limits<float>::max()};
  const char* const probe = R"CLC(
KERNEL_GROUP_SIZE(64)
void boundProbe(GLOBAL const float* RESTRICT strength, GLOBAL float* RESTRICT bound,
                VALUE_ARG(uint, count) KERNEL_INDEX_ARGS)
{
  const uint g = GLOBAL_ID();
  if (g < count) bound[g] = lennardJonesBound(strength[g]);
}
)CLC";
  for (const PairDevice device : devices)
  {
    SCOPED_TRACE(pairDeviceName(device));
    DeviceStep step;
    step.initialize(device);
    DeviceContext& context = step.deviceContext();
    // in the program of the pair kernel, with its arithmetic
    const std::string source = std::string(deviceKernelPairSource) + probe;
    const DeviceKernel kernel = context.compileKernel("boundProbe", source.c_str(), DeviceMath::Fast, "boundProbe");

    std::vector<float> input(64, 0.0f), output(64, 0.0f);
    std::copy(strengths.begin(), strengths.end(), input.begin());
    DeviceBufferOwner inputBuffer, outputBuffer;
    inputBuffer.allocate(context, input.size() * sizeof(float), DeviceMemory::Device);
    context.write(inputBuffer.get(), 0, input.size() * sizeof(float), input.data(), true);
    outputBuffer.allocate(context, output.size() * sizeof(float), DeviceMemory::Device);
    context.write(outputBuffer.get(), 0, output.size() * sizeof(float), output.data(), true);
    const std::uint32_t count = static_cast<std::uint32_t>(strengths.size());
    const DeviceArg arguments[] = {DeviceArg::of(inputBuffer.get()), DeviceArg::of(outputBuffer.get()),
                                   DeviceArg::value(count)};
    context.launch(kernel, arguments, 1, 64);
    context.read(outputBuffer.get(), 0, output.size() * sizeof(float), output.data());
    context.finish();

    for (std::size_t i = 0; i < strengths.size(); ++i)
    {
      EXPECT_EQ(std::bit_cast<std::uint32_t>(output[i]), std::bit_cast<std::uint32_t>(lennardJonesBound(strengths[i])))
          << "4 epsilon = " << strengths[i] << ": " << output[i];
    }
  }
}

// The scaled pairs and the Lennard-Jones bonds of the bonded kernel, and the full pairs of the polymer kernel,
// 1/256 A apart along x: their gradient factors overflowed like that of the pair kernel, and the infinity times the
// two components of the separation that are zero was no number.
TEST(DEVICE_KERNEL_OVERFLOW_FIXES, bonded_and_polymer_lennard_jones_terms_are_finite_inside_the_clamp_distance)
{
  const std::vector<PairDevice> devices = availableDevices();
  if (devices.empty()) GTEST_SKIP() << "no device";
  const double epsilon = xenonEpsilon * Units::KelvinToEnergy;
  const float epsilon4 = static_cast<float>(4.0 * epsilon);
  const float sigma2 = static_cast<float>(xenonSigma * xenonSigma);
  const float sigma6 = static_cast<float>(std::pow(xenonSigma, 6));
  const float separation = 1.0f / 256.0f;
  // LJ_12_6 with the coefficients of the same pair: A / r^12 - B / r^6
  const float coefficient12 = static_cast<float>(4.0 * epsilon * std::pow(xenonSigma, 12));
  const float coefficient6 = static_cast<float>(4.0 * epsilon * std::pow(xenonSigma, 6));

  // The Lennard-Jones bond is held at the bound of epsilon, not of 4 epsilon. The strength for which that leaves the
  // least room has an even binary exponent e, so that k = (108 - e) / 2 is not rounded, and is just below the next
  // power of two: the gradient factor 48 epsilon 2^(2k) * 1e4 is then 3.1e38 of the 3.4e38 of a float.
  const float largestEpsilon = std::nextafter(512.0f, 0.0f);

  const std::vector<ProbeCase> cases = {
      // a scaled pair of full strength: 4 epsilon, sigma^2, no shift, the squared cutoff, the switching distance
      ProbeCase{.function = 1,
                .selector = 4,
                .parameters = {epsilon4, sigma2, 0.0f, probeCutOffVDWSquared, 12.0f, 0.0f},
                .separation = {separation, 0.0f, 0.0f}},
      ProbeCase{.function = 2,
                .selector = 5,
                .parameters = {coefficient12, coefficient6, 0.0f, 0.0f, 0.0f, 0.0f},
                .separation = {separation, 0.0f, 0.0f}},
      ProbeCase{.function = 2,
                .selector = 6,
                .parameters = {static_cast<float>(epsilon), static_cast<float>(xenonSigma), 0.0f, 0.0f, 0.0f, 0.0f},
                .separation = {separation, 0.0f, 0.0f}},
      ProbeCase{.function = 2,
                .selector = 6,
                .parameters = {largestEpsilon, static_cast<float>(xenonSigma), 0.0f, 0.0f, 0.0f, 0.0f},
                .separation = {separation, 0.0f, 0.0f}},
      // a full pair of the polymer kernel: 4 epsilon, sigma^6, no shift
      ProbeCase{.function = 0,
                .selector = 0,
                .a = separation * separation,
                .b = 0.0f,
                .parameters = {epsilon4, sigma6, 0.0f, 0.0f, 0.0f, 0.0f}}};

  // every term is taken at 0.01 A with its 1 / r^6 at the bound of its strength
  const double bound = static_cast<double>(lennardJonesBound(epsilon4));
  const double bound12 = static_cast<double>(lennardJonesBound(coefficient12));
  ASSERT_GT(static_cast<double>(sigma6) * 1.0e12, bound);
  ASSERT_GT(1.0e12, bound12);
  const double energy = static_cast<double>(epsilon4) * (bound * bound - bound);
  const double factor = -12.0 * static_cast<double>(epsilon4) * bound * (bound - 0.5) * 1.0e4;
  const double a12 = static_cast<double>(coefficient12);
  const double b6 = static_cast<double>(coefficient6);
  const double energy12 = a12 * bound12 * bound12 - b6 * bound12;
  const double factor12 = 6.0 * (b6 * bound12 - 2.0 * a12 * bound12 * bound12) * 1.0e4;
  const auto bond = [](float strength)
  {
    const double held = static_cast<double>(lennardJonesBound(strength));
    const double scale = 4.0 * static_cast<double>(strength);
    return std::pair(scale * (held * held - held), -12.0 * scale * held * (held - 0.5) * 1.0e4);
  };
  const auto [bondEnergy, bondFactor] = bond(static_cast<float>(epsilon));
  const auto [largestEnergy, largestFactor] = bond(largestEpsilon);
  ASSERT_GT(static_cast<double>(sigma6) * 1.0e12, static_cast<double>(lennardJonesBound(largestEpsilon)));
  ASSERT_GT(std::abs(largestFactor), 0.9 * static_cast<double>(std::numeric_limits<float>::max()));

  for (const PairDevice device : devices)
  {
    SCOPED_TRACE(pairDeviceName(device));
    TermProbe probe(device);
    const std::vector<Float4> result = probe.run(true, cases);
    ASSERT_EQ(result.size(), cases.size());

    expectFinite(result[0], "scaled pair");
    expectClose(result[0][0], energy, "scaled pair, energy");
    expectClose(result[0][1], factor * static_cast<double>(separation), "scaled pair, gradient");
    EXPECT_EQ(result[0][2], 0.0f);
    EXPECT_EQ(result[0][3], 0.0f);

    expectFinite(result[1], "bond LJ_12_6");
    expectClose(result[1][0], energy12, "bond LJ_12_6, energy");
    expectClose(result[1][1], factor12 * static_cast<double>(separation), "bond LJ_12_6, gradient");
    EXPECT_EQ(result[1][2], 0.0f);
    EXPECT_EQ(result[1][3], 0.0f);

    expectFinite(result[2], "bond LennardJones");
    expectClose(result[2][0], bondEnergy, "bond LennardJones, energy");
    expectClose(result[2][1], bondFactor * static_cast<double>(separation), "bond LennardJones, gradient");
    EXPECT_EQ(result[2][2], 0.0f);
    EXPECT_EQ(result[2][3], 0.0f);

    expectFinite(result[3], "strongest bond LennardJones");
    expectClose(result[3][0], largestEnergy, "strongest bond LennardJones, energy");
    expectClose(result[3][1], largestFactor * static_cast<double>(separation), "strongest bond LennardJones, gradient");
    EXPECT_EQ(result[3][2], 0.0f);
    EXPECT_EQ(result[3][3], 0.0f);

    expectFinite(result[4], "polymer full pair");
    expectClose(result[4][0], energy, "polymer full pair, energy");
    expectClose(result[4][3], factor, "polymer full pair, gradient factor");
  }
}

// The polymer kernel replaces what the pair kernel and the bonded kernel counted for a pair, so the three have to
// count the same for two sites on one point. It returned nothing there, while the pair kernel counts the
// Lennard-Jones energy and the real-space Ewald term at 0.01 A, and the bonded kernel the Lennard-Jones energy of a
// scaled pair at 0.01 A.
TEST(DEVICE_KERNEL_OVERFLOW_FIXES, polymer_pair_on_one_point_counts_what_the_pair_and_bonded_kernels_count)
{
  const std::vector<PairDevice> devices = availableDevices();
  if (devices.empty()) GTEST_SKIP() << "no device";
  const double epsilon = xenonEpsilon * Units::KelvinToEnergy;
  const float epsilon4 = static_cast<float>(4.0 * epsilon);
  const float sigma2 = static_cast<float>(xenonSigma * xenonSigma);
  const float sigma6 = static_cast<float>(std::pow(xenonSigma, 6));
  // the oxygen of a water model (sigma 3.166 A, epsilon 78.2 K): at 0.01 A its (sigma / r)^6 = 1.0e15 is below the
  // bound of its strength (2^50 = 1.1e15), so it is taken as it is
  const float waterEpsilon4 = static_cast<float>(4.0 * 78.19743111 * Units::KelvinToEnergy);
  const float waterSigma6 = static_cast<float>(std::pow(3.16555789, 6));
  const float scaling = 0.5f;
  const float charges = -0.5f;

  const std::vector<ProbeCase> cases = {
      // full, without and with charges
      ProbeCase{.function = 0, .selector = 0, .parameters = {epsilon4, sigma6, 0.0f, 0.0f, 0.0f, 0.0f}},
      ProbeCase{.function = 0, .selector = 0, .parameters = {waterEpsilon4, waterSigma6, 0.0f, 0.0f, 0.0f, 0.0f}},
      ProbeCase{.function = 0, .selector = 0, .b = charges, .parameters = {0.0f, 1.0f, 0.0f, 0.0f, 0.0f, 0.0f}},
      // scaled by a half, in the polymer kernel and in the bonded kernel
      ProbeCase{.function = 0, .selector = 1, .parameters = {scaling * epsilon4, sigma6, 0.0f, 0.0f, 0.0f, 0.0f}},
      ProbeCase{.function = 1,
                .selector = 4,
                .parameters = {scaling * epsilon4, sigma2, 0.0f, probeCutOffVDWSquared, 12.0f, 0.0f}}};

  const double bound = static_cast<double>(lennardJonesBound(epsilon4));
  const double scaledBound = static_cast<double>(lennardJonesBound(scaling * epsilon4));
  const double atClamp = static_cast<double>(sigma6) * 1.0e12;
  const double waterAtClamp = static_cast<double>(waterSigma6) * 1.0e12;
  ASSERT_GT(atClamp, bound);
  ASSERT_GT(atClamp, scaledBound);
  ASSERT_LT(waterAtClamp, static_cast<double>(lennardJonesBound(waterEpsilon4)));
  const double coulomb = static_cast<double>(TermProbe::coulombFactor()) * static_cast<double>(charges) *
                         std::erfc(static_cast<double>(probeAlpha) * 0.01) / 0.01;

  for (const PairDevice device : devices)
  {
    SCOPED_TRACE(pairDeviceName(device));
    TermProbe probe(device);
    const std::vector<Float4> result = probe.run(true, cases);
    ASSERT_EQ(result.size(), cases.size());

    expectFinite(result[0], "full pair");
    expectClose(result[0][0], static_cast<double>(epsilon4) * (bound * bound - bound), "full pair, energy");

    expectFinite(result[1], "full pair below the bound");
    expectClose(result[1][0], static_cast<double>(waterEpsilon4) * (waterAtClamp * waterAtClamp - waterAtClamp),
                "full pair below the bound, energy");

    expectFinite(result[2], "full pair of charges");
    expectClose(result[2][1], coulomb, "full pair of charges, energy");

    expectFinite(result[3], "scaled pair");
    expectClose(result[3][0], static_cast<double>(scaling * epsilon4) * (scaledBound * scaledBound - scaledBound),
                "scaled pair, energy");
    // the bonded kernel counts the same for the pair
    expectFinite(result[4], "scaled pair of the bonded kernel");
    expectClose(result[4][0], static_cast<double>(result[3][0]), "scaled pair of the bonded kernel, energy");
  }
}

// A scaled pair at a separation that a float can square but not cube (1e-14 A: a core and its shell, a virtual site
// on its atom). The bare Coulomb term divided by the separation as it is: 1 / r^3 is beyond a float below 1e-13 A,
// an infinite gradient factor, and for a pair whose Coulomb scaling is zero zero times it. The term is held at
// 1e-10 A, as Potentials::intraMolecularCoulomb holds it, in the polymer kernel and in the bonded kernel alike.
TEST(DEVICE_KERNEL_OVERFLOW_FIXES, scaled_coulomb_pair_is_finite_at_a_separation_that_a_float_cannot_cube)
{
  const std::vector<PairDevice> devices = availableDevices();
  if (devices.empty()) GTEST_SKIP() << "no device";
  const float r = 1.0e-14f;
  const float charges = -0.5f;
  const float scaling = 0.5f;
  const std::vector<ProbeCase> cases = {
      // polymer kernel, scaled, no Lennard-Jones: Coulomb scaling zero and a half
      ProbeCase{.function = 0, .selector = 1, .a = r * r, .b = charges, .parameters = {0.0f, 1.0f, 0.0f, 0.0f}},
      ProbeCase{.function = 0, .selector = 1, .a = r * r, .b = charges, .parameters = {0.0f, 1.0f, 0.0f, scaling}},
      // bonded kernel, the same two pairs (its first parameter is the scaling, the charges come with the positions)
      ProbeCase{.function = 1, .selector = 5, .a = charges, .b = 1.0f, .separation = {r, 0.0f, 0.0f}},
      ProbeCase{.function = 1,
                .selector = 5,
                .a = charges,
                .b = 1.0f,
                .parameters = {scaling, 0.0f, 0.0f, 0.0f},
                .separation = {r, 0.0f, 0.0f}}};

  const double prefactor = static_cast<double>(TermProbe::coulombFactor()) * static_cast<double>(charges);
  const double alpha = static_cast<double>(probeAlpha);
  // the limits at r = 0 of the long-range part the Fourier sum counted, C qq erf(alpha r) / r, and of its gradient
  // factor: 2 alpha / sqrt(pi) and -4 alpha^3 / (3 sqrt(pi)); 1e-14 A is not told from zero by either
  const double longRange = prefactor * 2.0 * alpha / std::sqrt(pi);
  const double longRangeFactor = prefactor * 4.0 * alpha * alpha * alpha / (3.0 * std::sqrt(pi));
  // the bare term held at 1e-10 A
  const double bare = prefactor * static_cast<double>(scaling) * 1.0e10;
  const double bareFactor = -prefactor * static_cast<double>(scaling) * 1.0e30;

  for (const PairDevice device : devices)
  {
    for (const bool fourier : {true, false})
    {
      SCOPED_TRACE(std::format("{}, {} the Fourier sum", pairDeviceName(device), fourier ? "with" : "without"));
      TermProbe probe(device);
      const std::vector<Float4> result = probe.run(fourier, cases);
      ASSERT_EQ(result.size(), cases.size());
      for (std::size_t i = 0; i < result.size(); ++i) expectFinite(result[i], std::format("case {}", i));

      // without the Fourier sum a scaled pair is its scaled real-space term, which is the bare one at this
      // separation, and a pair of no scaling is nothing
      expectClose(result[0][1], fourier ? -longRange : 0.0, "polymer, no scaling, energy");
      expectClose(result[0][3], fourier ? longRangeFactor : 0.0, "polymer, no scaling, gradient factor");
      expectClose(result[1][1], bare - (fourier ? longRange : 0.0), "polymer, scaled, energy");
      expectClose(result[1][3], bareFactor, "polymer, scaled, gradient factor");

      // the bonded kernel: the same energies, and the gradient on the first atom is the factor times the separation
      expectClose(result[2][0], static_cast<double>(result[0][1]), "bonded, no scaling, energy");
      expectClose(result[2][1], static_cast<double>(result[0][3]) * static_cast<double>(r),
                  "bonded, no scaling, gradient");
      expectClose(result[3][0], static_cast<double>(result[1][1]), "bonded, scaled, energy");
      expectClose(result[3][1], static_cast<double>(result[1][3]) * static_cast<double>(r),
                  "bonded, scaled, gradient");
      for (const std::size_t i : {2uz, 3uz})
      {
        EXPECT_EQ(result[i][2], 0.0f) << i;
        EXPECT_EQ(result[i][3], 0.0f) << i;
      }
    }
  }
}

// The three factors (1/r d/dr)^n of the interaction between charges and dipoles go up to 1/r^7, which is beyond a float
// below 2.6e-5 A, and were taken at the separation as it is. Two sites that nearly meet are held at 0.01 A, as in the
// pair kernel; from there on the factors are those of erfc(alpha r)/r. The damped factors of two polarizable sites need
// no such bound, and are finite at any separation.
TEST(DEVICE_KERNEL_OVERFLOW_FIXES, dipole_factors_are_finite_where_two_sites_nearly_meet)
{
  const std::vector<PairDevice> devices = availableDevices();
  if (devices.empty()) GTEST_SKIP() << "no device";
  const char* const probe = R"CLC(
KERNEL_GROUP_SIZE(64)
void factorProbe(GLOBAL const float4* RESTRICT input, CONSTANT const BondedParameters* p,
                 GLOBAL float4* RESTRICT output, VALUE_ARG(uint, count) KERNEL_INDEX_ARGS)
{
  const uint g = GLOBAL_ID();
  if (g < count)
  {
    const float rr = input[g].x * input[g].x;
    float potential;
    const float3 bare = dipoleFactorsAndPotential(rr, false, p, &potential);
    const float3 damped = mutualFactors(rr, false, input[g].y, input[g].z, input[g].z, p);
    output[2*g] = FLOAT4(bare.x, bare.y, bare.z, potential);
    output[2*g+1] = FLOAT4(damped.x, damped.y, damped.z, p->coulombFactor);
  }
}
)CLC";
  const std::vector<float> separations = {0.0f,    1.0e-30f, 1.0e-20f, 1.0e-15f, 1.0e-10f, 1.0e-7f, 1.0e-6f, 1.0e-5f,
                                          2.5e-5f, 1.0e-4f,  1.0e-3f,  0.0099f,  0.0101f,  0.1f,    1.0f,    4.0f};
  const float thole = 0.39f, polarizability = 1.0f;

  BondedParameters parameters{};
  parameters.alpha = probeAlpha;
  parameters.twoAlphaOverSqrtPi = static_cast<float>(2.0 * static_cast<double>(probeAlpha) / std::sqrt(pi));
  parameters.coulombFactor = TermProbe::coulombFactor();
  parameters.useCharge = 1;
  parameters.fourier = 1;
  parameters.cutOffChargeSquared = probeCutOffChargeSquared;

  for (const PairDevice device : devices)
  {
    SCOPED_TRACE(pairDeviceName(device));
    DeviceStep step;
    step.initialize(device);
    DeviceContext& context = step.deviceContext();
    // (the program of the dipole kernels, see 'dipoleSource' there; its parameters go on after those of this file)
    const std::string source = std::string("#define DIPOLE_PARAMETERS 1\n#define DIPOLE_LANES 4u\n") +
                               deviceKernelDoubleFloatSource + deviceKernelBondedSource + deviceKernelDipoleSource +
                               probe;
    const DeviceKernel kernel = context.compileKernel("factorProbe", source.c_str(), DeviceMath::Relaxed, "factorProbe");
    std::vector<Float4> input(64, Float4{}), output(128, Float4{});
    for (std::size_t i = 0; i < separations.size(); ++i) input[i] = {separations[i], thole, polarizability, 0.0f};
    DeviceBufferOwner inputBuffer, parameterBuffer, outputBuffer;
    inputBuffer.allocate(context, input.size() * sizeof(Float4), DeviceMemory::Device);
    context.write(inputBuffer.get(), 0, input.size() * sizeof(Float4), input.data(), true);
    std::vector<std::byte> block(1024, std::byte{0});
    std::memcpy(block.data(), &parameters, sizeof(BondedParameters));
    parameterBuffer.allocate(context, block.size(), DeviceMemory::Device);
    context.write(parameterBuffer.get(), 0, block.size(), block.data(), true);
    outputBuffer.allocate(context, output.size() * sizeof(Float4), DeviceMemory::Device);
    context.write(outputBuffer.get(), 0, output.size() * sizeof(Float4), output.data(), true);
    const std::uint32_t count = static_cast<std::uint32_t>(separations.size());
    const DeviceArg arguments[] = {DeviceArg::of(inputBuffer.get()), DeviceArg::of(parameterBuffer.get()),
                                   DeviceArg::of(outputBuffer.get()), DeviceArg::value(count)};
    context.launch(kernel, arguments, 1, 64);
    context.read(outputBuffer.get(), 0, output.size() * sizeof(Float4), output.data());
    context.finish();

    for (std::size_t i = 0; i < separations.size(); ++i)
    {
      SCOPED_TRACE(std::format("{} A", separations[i]));
      expectFinite(output[2 * i], "factors of two dipoles");
      expectFinite(output[2 * i + 1], "damped factors");
      EXPECT_EQ(output[2 * i + 1][3], parameters.coulombFactor);
      // (two sites on one point have no direction, and no factors; closer than a float can square is the same point)
      if (separations[i] < 1.0e-18f) continue;
      const double r = std::max(static_cast<double>(separations[i]), 0.01);
      const double alpha = static_cast<double>(probeAlpha), c = static_cast<double>(parameters.coulombFactor);
      const double potential = c * std::erfc(alpha * r) / r;
      const double gaussian = c * 2.0 * alpha / std::sqrt(pi) * std::exp(-alpha * alpha * r * r);
      const double f1 = -(potential + gaussian) / (r * r);
      const double f2 = (2.0 * alpha * alpha * gaussian - 3.0 * f1) / (r * r);
      const double f3 = (-4.0 * std::pow(alpha, 4) * gaussian - 5.0 * f2) / (r * r);
      expectClose(output[2 * i][0], f1, "first factor");
      expectClose(output[2 * i][1], f2, "second factor");
      expectClose(output[2 * i][2], f3, "third factor");
      expectClose(output[2 * i][3], potential, "potential");
    }
  }
}

// The pack kernel of the resident integrator reduces the squared displacements of a work-group to their maximum.
// fmax returns its other argument when one of the two is no number, so the displacement of an atom whose position
// is not finite was lost whenever another lane held a number (the zero of the padding is one). It is reported as
// the largest float. Three atoms in one work-group: one in place, one 0.5 A from its reference, one broken.
TEST(DEVICE_KERNEL_OVERFLOW_FIXES, resident_pack_reports_a_position_that_is_not_finite_as_the_largest_displacement)
{
  const std::vector<PairDevice> devices = availableDevices();
  if (devices.empty()) GTEST_SKIP() << "no device";
  const float notANumber = std::bit_cast<float>(std::uint32_t{0x7FC00000u});
  const float infinite = std::bit_cast<float>(std::uint32_t{0x7F800000u});
  const std::uint32_t largest = std::bit_cast<std::uint32_t>(std::numeric_limits<float>::max());
  // ATOM_GROUP of the kernel source
  const std::size_t groupSize = 256;

  for (const PairDevice device : devices)
  {
    DeviceStep step;
    step.initialize(device);
    DeviceContext& context = step.deviceContext();
    const std::string source = std::string(deviceKernelDoubleFloatSource) + deviceKernelResidentSource;
    const DeviceKernel kernel = context.compileKernel("residentPackAlone", source.c_str(), DeviceMath::Strict,
                                                      "residentPack");

    // (the third atom: in place, with an x that is no number, with a z that is infinite)
    for (const int broken : {0, 1, 2})
    {
      SCOPED_TRACE(std::format("{}, case {}", pairDeviceName(device), broken));
      const std::uint32_t numberOfAtoms = 3;
      std::vector<Float4> positionHi = {{1.0f, 1.0f, 1.0f, 0.0f}, {2.5f, 1.0f, 1.0f, 0.0f}, {3.0f, 1.0f, 1.0f, 0.0f}};
      std::vector<Float4> positionLo(numberOfAtoms, Float4{});
      // (a double that is no number splits into two floats that are no number)
      if (broken == 1) positionHi[2][0] = positionLo[2][0] = notANumber;
      if (broken == 2) positionHi[2][2] = infinite;
      const std::vector<Float4> reference = {
          {1.0f, 1.0f, 1.0f, 0.0f}, {2.0f, 1.0f, 1.0f, 0.0f}, {3.0f, 1.0f, 1.0f, 0.0f}};
      // no wrap, and a cell that has not changed since the build and the compaction
      const std::vector<std::array<std::int32_t, 4>> wrap(numberOfAtoms, std::array<std::int32_t, 4>{});
      const std::vector<Float4> cellTable(12, Float4{});
      const std::vector<std::uint32_t> slotOfAtom = {0, 1, 2};
      const std::vector<std::array<std::uint32_t, 4>> atomInfo(numberOfAtoms, std::array<std::uint32_t, 4>{});
      std::vector<Float4> slotPosition(numberOfAtoms, Float4{});
      std::vector<float> partials = {-1.0f, -1.0f};

      const auto bufferOf = [&](const auto& values)
      {
        DeviceBufferOwner buffer;
        const std::size_t bytes = values.size() * sizeof(values[0]);
        buffer.allocate(context, bytes, DeviceMemory::Device);
        context.write(buffer.get(), 0, bytes, values.data(), true);
        return buffer;
      };
      const DeviceBufferOwner positionHiBuffer = bufferOf(positionHi), positionLoBuffer = bufferOf(positionLo);
      const DeviceBufferOwner wrapBuffer = bufferOf(wrap), cellBuffer = bufferOf(cellTable);
      const DeviceBufferOwner slotOfAtomBuffer = bufferOf(slotOfAtom), atomInfoBuffer = bufferOf(atomInfo);
      const DeviceBufferOwner buildBuffer = bufferOf(reference), compactBuffer = bufferOf(reference);
      const DeviceBufferOwner slotPositionBuffer = bufferOf(slotPosition), relativeBuffer = bufferOf(slotPosition);
      const DeviceBufferOwner partialBuffer = bufferOf(partials);
      const std::uint32_t writeRelative = 0;
      const DeviceArg arguments[] = {DeviceArg::of(positionHiBuffer.get()), DeviceArg::of(positionLoBuffer.get()),
                                     DeviceArg::of(wrapBuffer.get()),       DeviceArg::of(cellBuffer.get()),
                                     DeviceArg::of(slotOfAtomBuffer.get()), DeviceArg::of(atomInfoBuffer.get()),
                                     DeviceArg::of(buildBuffer.get()),      DeviceArg::of(compactBuffer.get()),
                                     DeviceArg::of(slotPositionBuffer.get()), DeviceArg::of(relativeBuffer.get()),
                                     DeviceArg::of(partialBuffer.get()),    DeviceArg::value(numberOfAtoms),
                                     DeviceArg::value(writeRelative)};
      context.launch(kernel, arguments, 1, groupSize);
      context.read(partialBuffer.get(), 0, partials.size() * sizeof(float), partials.data());
      context.finish();

      for (const float partial : partials)
      {
        if (broken == 0)
        {
          // the atom that moved by 0.5 A
          EXPECT_EQ(partial, 0.25f);
        }
        else
        {
          EXPECT_EQ(std::bit_cast<std::uint32_t>(partial), largest) << partial;
        }
      }
    }
  }
}

// The comparison of the displacement since the compaction with the prune skin holds for no value that is no
// number, so the compacted lists were kept for it.
TEST(DEVICE_KERNEL_OVERFLOW_FIXES, a_displacement_that_is_not_finite_exhausts_the_prune_skin)
{
  const double notANumber = std::bit_cast<double>(std::uint64_t{0x7FF8000000000000ull});
  const double infinite = std::bit_cast<double>(std::uint64_t{0x7FF0000000000000ull});
  // a prune skin of 0.3 A in a cell that has not changed: an atom may move by half of it
  EXPECT_FALSE(DeviceStep::pruneSkinExhausted(0.3, 12.0, 0.0, 0.14 * 0.14));
  EXPECT_TRUE(DeviceStep::pruneSkinExhausted(0.3, 12.0, 0.0, 0.16 * 0.16));
  EXPECT_TRUE(DeviceStep::pruneSkinExhausted(0.3, 12.0, 0.0, notANumber));
  EXPECT_TRUE(DeviceStep::pruneSkinExhausted(0.3, 12.0, 0.0, infinite));
  // the signal of the host reduction for a displacement that is not finite
  EXPECT_TRUE(DeviceStep::pruneSkinExhausted(0.3, 12.0, 0.0, std::numeric_limits<double>::max()));
}

// A resident run in which the position of one atom has become no number while every velocity is finite. The
// displacement check of the step lost it (in the maximum of the pack kernel, in that of the host, and in the
// comparison with the skin), so the lists were kept: an atom without a listed neighbour left the kinetic energy
// finite and the run went on with a position that is no number. The check asks for the rebuild, whose binning
// names the atom and stops the run. Eight atoms 13 A apart (none within the list cutoff of 11 A of another), and 64
// atoms 6.5 A apart.
TEST(DEVICE_KERNEL_OVERFLOW_FIXES, resident_step_stops_at_a_position_that_is_not_finite)
{
  const std::vector<PairDevice> devices = availableDevices();
  if (devices.empty()) GTEST_SKIP() << "no device";
  const double notANumber = std::bit_cast<double>(std::uint64_t{0x7FF8000000000000ull});
  const ForceField forceField = makeXenonForceField();
  const Component xenon = makeXenon(forceField);
  for (const PairDevice device : devices)
  {
    for (const std::size_t perAxis : {2uz, 4uz})
    {
      SCOPED_TRACE(std::format("{}, {} atoms", pairDeviceName(device), perAxis * perAxis * perAxis));
      System system = makeXenonLattice(forceField, xenon, perAxis);
      system.timeStep = 0.0005;
      SpatialDecompositionSettings settings = settingsFor(2);
      settings.pairDevice = device;
      settings.resident = true;
      SpatialDecompositionForceEngine engine(settings);
      engine.initialize(system);
      ASSERT_TRUE(engine.usesResident()) << engine.writeStatus();
      engine.computeGradients(system, true);
      Integrators::updateCenterOfMassAndQuaternionGradients(
          system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
          system.spanOfGroupData(), system.framework, system.spanOfFrameworkDynamics(),
          system.spanOfFrameworkGroupData());

      // the state goes to the device with the first resident step, which does not bin it again
      const std::size_t broken = 5;
      system.spanOfMoleculeAtoms()[broken].position.y = notANumber;
      system.moleculeData[broken].centerOfMassPosition.y = notANumber;
      std::string message;
      try
      {
        engine.residentVelocityVerlet(system);
      }
      catch (const std::runtime_error& error)
      {
        message = error.what();
      }
      EXPECT_NE(message.find(std::format("the position of atom {} is not finite", broken)), std::string::npos)
          << "'" << message << "'";
    }
  }
}
