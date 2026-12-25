// Part of RASPA3 (MIT license), src/raspakit/mbx/gpu-pme. Compares the CUDA path of the patched MBX helPME with its
// CPU path, call by call, and counts the device calls. Before this comparison, it checks the mesh warnings of
// the patched helPME on the CPU. With the argument --mesh-only, it stops after the mesh warnings and does not
// use the device. README.md (section "Numerical check") shows how to build and run this program on a GPU.
// tests/check-cpu-standin.sh runs it without a GPU.
//
// Rules of this program:
// - MBX makes a new PMEInstance for each evaluation and turns the device on before the setup. Most checks
//   do the same: the device runs first, on a new instance that did not do a CPU call.
// - ~PMEInstance calls fftw_cleanup(). After that call, the FFTW plans of all other instances are not
//   valid. Thus an instance with FFTW plans is never alive while a different instance is destroyed.
// - The FFTW planner is not thread safe. Only the main thread makes CPU calls. The worker threads make
//   device calls only, and the main thread destroys their instances after the threads stop.
// - Each value must agree: |cpu - device| <= 5e-11 (1 + |cpu|). With one helPME thread, a CPU result on an
//   instance that was set up for the device must be equal bit for bit to the result of a new CPU instance.
//   With more threads, helPME's CPU sums can have a different order in each call.
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdint>
#include <exception>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

#include "potential/electrostatics/helpme.h"

namespace
{

using Matrix = helpme::Matrix<double>;
using Pme = helpme::PMEInstance<double>;
using Values = std::vector<double>;

// Edge lengths a, b and c (Angstrom), then the angles alpha, beta and gamma (degree).
using Cell = std::array<double, 6>;

struct Setup
{
  double kappa;  // Ewald attenuation parameter (1/Angstrom)
  int order;     // B-spline order
  int a, b, c;   // grid points along the three cell vectors
  Cell cell;
  int threads = 1;     // helPME threads. MBX gives 0, that is all OpenMP threads.
  double scale = 1.0;  // helPME scale factor
};

// The arguments of one computePRec or computePVRec call. The coordinate and parameter arrays have one row
// per site. The probes are the same array as the sources for the same-site calls of MBX.
struct Call
{
  int parameterAngMom;  // 0: charges, 1: charges and dipoles, -1: dipoles only
  Values *parameters;
  Values *sources;      // [site][x, y, z] (Angstrom)
  Values *probes;       // [probe][x, y, z] (Angstrom)
  int derivativeLevel;  // as computePRec. A negative value gives that shell only.
  int columns;          // columns of the potential matrix. MBX gives 10 for its second derivatives.
  double initial;       // initial value of each element of the potential matrix
  const char *name;
};

double largest = 0;
std::atomic<unsigned long long> deviceCalls{0};

std::string describe(const Setup &s)
{
  std::ostringstream text;
  text << "mesh " << s.a << 'x' << s.b << 'x' << s.c << ", order " << s.order << ", kappa " << s.kappa << ", scale "
       << s.scale << ", threads " << s.threads << ", cell";
  for (double value : s.cell) text << ' ' << value;
  return text.str();
}

// Deterministic numbers in [0, 1), equal on all platforms.
class Generator
{
  std::uint64_t state_;

 public:
  explicit Generator(std::uint64_t seed) : state_(seed) {}
  double next()
  {
    state_ = state_ * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(state_ >> 11) * 0x1.0p-53;
  }
  double between(double low, double high) { return low + (high - low) * next(); }
};

// Sites with fractional coordinates from -0.2 to 1.2, thus also outside the cell.
Values randomSites(const Cell &cell, int count, Generator &random)
{
  const double degree = std::acos(-1.0) / 180;
  const double ca = std::cos(cell[3] * degree), cb = std::cos(cell[4] * degree);
  const double cg = std::cos(cell[5] * degree), sg = std::sin(cell[5] * degree);
  const double cy = (ca - cb * cg) / sg;
  const double vectors[3][3] = {{cell[0], 0, 0},
                                {cell[1] * cg, cell[1] * sg, 0},
                                {cell[2] * cb, cell[2] * cy, cell[2] * std::sqrt(1 - cb * cb - cy * cy)}};
  Values xyz;
  for (int site = 0; site < count; ++site)
  {
    const double f[3] = {random.between(-0.2, 1.2), random.between(-0.2, 1.2), random.between(-0.2, 1.2)};
    for (int k = 0; k < 3; ++k) xyz.push_back(f[0] * vectors[0][k] + f[1] * vectors[1][k] + f[2] * vectors[2][k]);
  }
  return xyz;
}

// Charges with a sum of zero.
Values randomCharges(int count, Generator &random)
{
  Values charges;
  for (int site = 0; site < count; ++site) charges.push_back(random.between(-1, 1));
  double sum = 0;
  for (double q : charges) sum += q;
  for (double &q : charges) q -= sum / count;
  return charges;
}

Values randomValues(std::size_t count, double size, Generator &random)
{
  Values values;
  for (std::size_t i = 0; i < count; ++i) values.push_back(random.between(-size, size));
  return values;
}

void configure(Pme &pme, const Setup &s)
{
  pme.setup(1, s.kappa, s.order, s.a, s.b, s.c, s.scale, s.threads);
  pme.setLatticeVectors(s.cell[0], s.cell[1], s.cell[2], s.cell[3], s.cell[4], s.cell[5], Pme::LatticeType::XAligned);
}

// Turns the device path on or off for this thread while it exists.
struct Device
{
  explicit Device(bool on) { mbx_gpu_pme_set_enabled(on); }
  ~Device() { mbx_gpu_pme_set_enabled(0); }
  Device(const Device &) = delete;
  Device &operator=(const Device &) = delete;
};

Matrix view(Values &values, std::size_t rows) { return Matrix(values.data(), rows, values.size() / rows); }

// Does one call on pme and returns the potential matrix, then the virial if withVirial. There must be one
// device call if the device is on, and none for the CPU path and for computePVRec.
Values run(Pme &pme, const Call &call, bool device, bool withVirial = false)
{
  const std::size_t sources = call.sources->size() / 3, probes = call.probes->size() / 3;
  Matrix parameters = view(*call.parameters, sources);
  Matrix coordinates = view(*call.sources, sources);
  Matrix points = call.probes == call.sources ? coordinates : view(*call.probes, probes);
  Matrix potential(probes, call.columns);
  potential.setConstant(call.initial);
  Matrix virial(1, 6);
  const auto before = mbx_gpu_pme_call_count();
  {
    Device on(device);
    if (withVirial)
      pme.computePVRec(call.parameterAngMom, parameters, coordinates, points, call.derivativeLevel, potential, virial);
    else
      pme.computePRec(call.parameterAngMom, parameters, coordinates, points, call.derivativeLevel, potential);
  }
  const auto calls = mbx_gpu_pme_call_count() - before;
  if (calls != (device && !withVirial ? 1U : 0U))
    throw std::runtime_error(std::string("unexpected number of CUDA calls (") + std::to_string(calls) + ") for " +
                             call.name);
  deviceCalls += calls;
  Values result(potential[0], potential[0] + probes * call.columns);
  if (withVirial) result.insert(result.end(), virial[0], virial[0] + 6);
  return result;
}

void compare(const Values &cpu, const Values &device, const std::string &label, bool exact = false)
{
  if (cpu.size() != device.size()) throw std::runtime_error("different result sizes in " + label);
  for (std::size_t i = 0; i < cpu.size(); ++i)
  {
    const double error = std::abs(cpu[i] - device[i]);
    if (!std::isfinite(error) || (exact ? cpu[i] != device[i] : error > 5e-11 * (1 + std::abs(cpu[i]))))
    {
      std::ostringstream text;
      text.precision(17);
      text << (exact ? "CPU/CPU" : "CPU/CUDA") << " mismatch in " << label << ", value " << i << ": CPU " << cpu[i]
           << ", other " << device[i];
      throw std::runtime_error(text.str());
    }
    largest = std::max(largest, error);
  }
}

// The device runs first, on a new instance that was set up with the device on, as in MBX. Then a new CPU
// instance gives the reference. With withVirial, both use the CPU path of helPME.
void check(const Setup &s, const Call &call, bool withVirial = false)
{
  Values device, reference;
  {
    Pme pme;
    {
      Device on(true);
      configure(pme, s);
    }
    device = run(pme, call, true, withVirial);
  }
  {
    Pme pme;
    configure(pme, s);
    reference = run(pme, call, false, withVirial);
  }
  compare(reference, device, describe(s) + ": " + call.name, withVirial && s.threads == 1);
}

// A program can also turn the device on after the setup. The instance then has its FFTW back end, and here
// a CPU call on the same instance comes first.
void checkAfterCpu(const Setup &s, const Call &call)
{
  Pme pme;
  configure(pme, s);
  const Values reference = run(pme, call, false);
  const Values device = run(pme, call, true);
  compare(reference, device, describe(s) + ", device after CPU on one instance: " + call.name);
}

// Four sites, three or four separate probes and their parameters.
struct Small
{
  Values xyz{0.0, 0.0, 0.0, 1.8, 2.4, -2.1, 13.6, -0.3, 6.1, 4.3, 7.8, 9.2};
  Values probe{0.2, 1.7, 1.2, 12.9, 1.5, 0.0, -0.2, 7.1, 5.1};
  Values probe4{0.2, 1.7, 1.2, 12.9, 1.5, 0.0, -0.2, 7.1, 5.1, 3.3, 9.9, 2.2};  // one probe for each site
  Values charges{0.63, -0.77, 0.33, -0.19};
  Values dipoles{-0.1, 0.3, 0.7, 0.01, 0.11, -0.4, 0.2, -0.17, 0.4, 0.09, -0.03, 0.02};
  Values multipoles{0.63, -0.1, 0.3, 0.7, -0.77, 0.01, 0.11, -0.4, 0.33, 0.2, -0.17, 0.4, -0.19, 0.09, -0.03, 0.02};
};

// All call forms that the bridge sends to the device, and a virial call.
void checkAll(const Setup &s, Small &d)
{
  const Call calls[] = {
      // Same-site calls of MBX: permanent potential and field, dipole field, and the gradient path.
      {0, &d.charges, &d.xyz, &d.xyz, 1, 4, 0, "charges, same sites, level 1"},
      {-1, &d.dipoles, &d.xyz, &d.xyz, -1, 3, 0, "dipoles, same sites, level -1"},
      {-1, &d.dipoles, &d.xyz, &d.xyz, 2, 10, 0, "dipoles, same sites, level 2"},
      {0, &d.charges, &d.xyz, &d.xyz, -2, 6, 0, "charges, same sites, level -2, 6 columns"},
      {0, &d.charges, &d.xyz, &d.xyz, -2, 10, 0, "charges, same sites, level -2, 10 columns (MBX)"},
      {0, &d.charges, &d.xyz, &d.xyz, -2, 10, 0.25, "charges, same sites, level -2, 10 columns, nonzero"},
      {-1, &d.dipoles, &d.xyz, &d.xyz, 2, 10, 0.25, "dipoles, same sites, level 2, nonzero"},
      {1, &d.multipoles, &d.xyz, &d.xyz, 1, 4, 0, "charges and dipoles, same sites, level 1"},
      // Separate probes, added to a nonzero matrix.
      {0, &d.charges, &d.xyz, &d.probe, 1, 4, 0.017, "charges, probes, level 1"},
      {-1, &d.dipoles, &d.xyz, &d.probe, -1, 3, 0.017, "dipoles, probes, level -1"},
      {-1, &d.dipoles, &d.xyz, &d.probe, 2, 10, 0.017, "dipoles, probes, level 2"},
      {0, &d.charges, &d.xyz, &d.probe, -2, 6, 0.017, "charges, probes, level -2"},
      // As many probes as sites, with the same degree. The probes are not the sites, so the companion
      // must not use the source table for them.
      {-1, &d.dipoles, &d.xyz, &d.probe4, -1, 3, 0.017, "dipoles, as many probes as sites, level -1"},
  };
  for (const Call &call : calls) check(s, call);
  check(s, calls[0], true);

  // Public computePRec requires an exact input width. Exercise the protected
  // device bridge directly with charges in the first of four columns.
  struct Bridge : Pme
  {
    using Pme::tryCudaPotential;
  } pme;
  configure(pme, s);
  const Values reference = run(pme, calls[0], false);
  Matrix coordinates = view(d.xyz, 4), padded = view(d.multipoles, 4), potential(4, 4), empty(0, 0);
  potential.setConstant(0.0);
  Device on(true);
  if (!pme.tryCudaPotential(0, false, padded, coordinates, coordinates, 1, false, potential, empty))
    throw std::runtime_error("CUDA bridge declined the padded source test");
  ++deviceCalls;
  compare(reference, Values(potential[0], potential[0] + 16), describe(s) + ": padded monopole sources");
  try
  {
    pme.tryCudaPotential(1, false, view(d.charges, 4), coordinates, coordinates, 1, false, potential, empty);
    throw std::runtime_error("CUDA bridge accepted an undersized source matrix");
  }
  catch (const std::invalid_argument&)
  {
  }
}

// helPME builds its influence function again only when one of its "has changed" flags is set. setup() and
// setLatticeVectors() with unchanged values clear these flags. A device call does not update the copy of
// helPME. Thus a later CPU energy call on the same instance must not use an old or an empty copy. Each
// sequence runs on one instance. Then a new CPU instance in the final state gives the reference, which must
// be equal bit for bit (one helPME thread).
// The public calls forwardTransform and inverseTransform on an instance that was set up for the device. The
// device setup does not build the CPU FFT back end. prepare.py makes each of these calls build it first. The
// result must be equal bit for bit to the result of an instance that was set up with the device off. Thus s must
// have one helPME thread. Only one instance with FFTW plans exists at a time.
void checkPublicTransforms(const Setup &s)
{
  const std::size_t real = std::size_t(s.a) * s.b * s.c, complex = std::size_t(s.a / 2 + 1) * s.b * s.c;
  for (const bool inverse : {false, true})
  {
    Values result[2];
    for (int device = 0; device < 2; ++device)
    {
      Pme pme;
      {
        Device on(device == 1);
        configure(pme, s);
      }
      if (inverse)
      {
        std::vector<std::complex<double>> grid(complex);
        for (std::size_t i = 0; i < complex; ++i) grid[i] = {std::sin(0.37 * i), std::cos(0.11 * i)};
        const double *out = pme.inverseTransform(grid.data());
        result[device].assign(out, out + real);
      }
      else
      {
        Values grid(real);
        for (std::size_t i = 0; i < real; ++i) grid[i] = std::sin(0.37 * i);
        const auto *out = reinterpret_cast<const double *>(pme.forwardTransform(grid.data()));
        result[device].assign(out, out + 2 * complex);
      }
    }
    if (result[0] != result[1])
      throw std::runtime_error(std::string(inverse ? "inverseTransform" : "forwardTransform") +
                               " on an instance that was set up for the device is not equal to the CPU result");
  }
}

void checkStaleInfluence(const Setup &s)
{
  Small d;
  const Call call{0, &d.charges, &d.xyz, &d.xyz, 1, 4, 0, "charges, same sites"};
  Cell moved = s.cell;
  moved[0] += 1.0;
  const auto lattice = [](Pme &pme, const Cell &cell)
  {
    Device on(true);
    pme.setLatticeVectors(cell[0], cell[1], cell[2], cell[3], cell[4], cell[5], Pme::LatticeType::XAligned);
  };
  const auto again = [&](Pme &pme)
  {
    Device on(true);
    configure(pme, s);
  };
  const auto energy = [&](Pme &pme) { return pme.computeERec(0, view(d.charges, 4), view(d.xyz, 4)); };
  const char *names[] = {
      "device call, same setup again, CPU energy",
      "CPU call, new cell, device call, same cell again, CPU energy",
      "CPU call, new cell, device call, CPU virial call, same cell again, CPU energy",
      "device call, CPU virial call, same setup again, CPU energy",
  };
  for (int sequence = 0; sequence < 4; ++sequence)
  {
    const bool newCell = sequence == 1 || sequence == 2;
    double value;
    {
      Pme pme;
      again(pme);
      if (newCell)
      {
        run(pme, call, false);  // helPME makes its copy for the first cell
        again(pme);             // clears the other flags
        lattice(pme, moved);
      }
      run(pme, call, true);
      if (sequence >= 2) run(pme, call, false, true);  // convolveEV does not make the copy
      if (newCell)
        lattice(pme, moved);
      else
        again(pme);
      value = energy(pme);
    }
    Setup last = s;
    if (newCell) last.cell = moved;
    Pme pme;
    configure(pme, last);
    compare({energy(pme)}, {value}, describe(last) + ": " + names[sequence], true);
  }
}

// Gives helPME's spline starts of a site and its reciprocal vectors.
struct Inspect : Pme
{
  std::array<int, 3> starts(const double *site) const
  {
    const auto splines = makeBSplines(site, 0);
    return {{std::get<0>(splines).startingGridPoint(), std::get<1>(splines).startingGridPoint(),
             std::get<2>(splines).startingGridPoint()}};
  }
};

// The calls of one sequence. A reference session does each call on a new CPU instance with the current
// setup. A device session keeps one instance and changes it in place, as MBX does in one evaluation.
class Session
{
 public:
  explicit Session(bool device) : device_(device) {}
  bool device() const { return device_; }
  const Setup &current() const { return setup_; }

  void setup(const Setup &s)
  {
    setup_ = s;
    if (!device_) return;
    if (!pme_) pme_.reset(new Pme);
    Device on(true);
    configure(*pme_, s);
  }

  void lattice(const Cell &cell)
  {
    setup_.cell = cell;
    if (!device_) return;
    Device on(true);
    pme_->setLatticeVectors(cell[0], cell[1], cell[2], cell[3], cell[4], cell[5], Pme::LatticeType::XAligned);
  }

  // The device path in a device session.
  void call(const Call &c, const char *step) { record(c, step, Kind::device); }
  // The CPU path with the device off.
  void cpu(const Call &c, const char *step) { record(c, step, Kind::cpu); }
  // computePVRec with the device on. helPME must use its CPU path.
  void virial(const Call &c, const char *step) { record(c, step, Kind::virial); }
  // computeERec with the device on. This CPU entry point of helPME does not go through the bridge.
  void energy(Values &charges, Values &xyz, const char *step)
  {
    double value;
    const std::size_t n = xyz.size() / 3;
    if (device_)
    {
      Device on(true);
      value = pme_->computeERec(0, view(charges, n), view(xyz, n));
    }
    else
    {
      Pme pme;
      configure(pme, setup_);
      value = pme.computeERec(0, view(charges, n), view(xyz, n));
    }
    results.push_back({value});
    labels.push_back(std::string(step) + " (" + describe(setup_) + ")");
    exact.push_back(setup_.threads == 1);
  }

  // The last two results must be equal bit for bit.
  void requireRepeat() const
  {
    if (results.size() < 2 || results.back() != results[results.size() - 2])
      throw std::runtime_error("a repeated call on identical input gave a different result (" + labels.back() + ")");
  }

  std::vector<Values> results;
  std::vector<std::string> labels;
  std::vector<bool> exact;

 private:
  enum class Kind
  {
    device,
    cpu,
    virial
  };

  void record(const Call &c, const char *step, Kind kind)
  {
    if (device_)
    {
      results.push_back(run(*pme_, c, kind != Kind::cpu, kind == Kind::virial));
    }
    else
    {
      Pme pme;
      configure(pme, setup_);
      results.push_back(run(pme, c, false, kind == Kind::virial));
    }
    labels.push_back(std::string(step) + ": " + c.name + " (" + describe(setup_) + ")");
    exact.push_back(kind != Kind::device && setup_.threads == 1);
  }

  bool device_;
  Setup setup_{};
  std::unique_ptr<Pme> pme_;
};

void compareSessions(const Session &reference, const Session &device, const std::string &label)
{
  if (reference.results.size() != device.results.size())
    throw std::runtime_error("different number of results in " + label);
  for (std::size_t i = 0; i < reference.results.size(); ++i)
    compare(reference.results[i], device.results[i], label + ", step " + std::to_string(i) + ", " + reference.labels[i],
            device.exact[i]);
}

// One MBX evaluation, then changes as between evaluations. Each change must replace exactly the cached data
// that depend on it: the influence function (key), the spline tables (coordinates, reciprocal vectors, mesh,
// order, degree), the row lists (starts, mesh, order) and the FFT plans (mesh). With full, the device
// instance also does CPU calls, which make FFTW plans. Only the main thread may do that.
void evaluation(Session &s, const Setup &first, const Setup &second, bool full, std::uint64_t seed)
{
  Generator random(seed);
  // 30 sites with dipoles, then 10 external charges, as MBX orders its sites. The dipole sites are a
  // separate array with the same values as the leading rows (MBX keeps its own copy).
  constexpr int n = 30, all = 40;
  Values xyzAll = randomSites(first.cell, all, random);
  Values xyz(xyzAll.begin(), xyzAll.begin() + 3 * n);
  const Values startAll = xyzAll, start = xyz;
  Values charges = randomCharges(all, random);
  Values dipoles = randomValues(3 * n, 0.3, random);
  Values dipoles2 = randomValues(3 * n, 0.3, random);
  const Call permanent{0, &charges, &xyzAll, &xyzAll, 1, 4, 0, "permanent potential and field, all sites"};
  const Call field{-1, &dipoles, &xyz, &xyz, -1, 3, 0, "dipole field, leading rows"};
  const Call field2{-1, &dipoles2, &xyz, &xyz, -1, 3, 0, "dipole field, leading rows, other dipoles"};
  const Call gradient{-1, &dipoles, &xyz, &xyz, 2, 10, 0, "dipole gradient path, leading rows"};
  const Call second2{0, &charges, &xyzAll, &xyzAll, -2, 10, 0, "charge second derivatives, all sites"};
  // Moves one site of both arrays in place.
  const auto move = [&](int site, int axis, double distance)
  {
    xyzAll[3 * site + axis] += distance;
    if (site < n) xyz[3 * site + axis] += distance;
  };

  s.setup(first);
  s.call(permanent, "evaluation");
  s.call(field, "first dipole iteration");
  s.call(field2, "next dipole iteration");
  s.call(field2, "same dipoles again");
  s.requireRepeat();
  s.call(gradient, "gradient");
  s.call(second2, "gradient");
  s.call(field, "dipole field after the degree-2 tables");
  if (full)
  {
    // The setup did not build the CPU back end. The first CPU call must build it.
    s.virial(permanent, "CPU virial call on the device instance");
    s.call(permanent, "device after the CPU virial call");
    s.cpu(field, "CPU call with the device off");
    s.call(field, "device after the CPU calls");
  }

  // Coordinates change in the same arrays, as after a Monte Carlo move.
  std::array<int, 3> before{}, after{};
  if (!s.device())
  {
    Inspect inspect;
    configure(inspect, s.current());
    before = inspect.starts(&xyzAll[15]);
    move(5, 0, 1e-3);
    after = inspect.starts(&xyzAll[15]);
    move(5, 0, -1e-3);
    if (before != after) throw std::logic_error("test design: the small move must keep the spline starts");
  }
  move(5, 0, 1e-3);
  s.call(permanent, "site 5 moved by 0.001 Angstrom, same starts");
  s.call(field, "site 5 moved by 0.001 Angstrom, same starts");
  move(5, 1, 0.7);
  s.call(permanent, "site 5 moved by 0.7 Angstrom");
  s.call(field, "site 5 moved by 0.7 Angstrom");
  move(35, 2, 0.3);
  s.call(permanent, "external charge 35 moved");
  s.call(field, "external charge 35 moved");
  std::copy(startAll.begin(), startAll.end(), xyzAll.begin());
  std::copy(start.begin(), start.end(), xyz.begin());
  s.call(permanent, "first coordinates again");
  for (int site = 0; site < all; ++site)
  {
    move(site, 1, 0.37);
    move(site, 2, 0.41);
  }
  s.call(permanent, "all sites moved along y and z, same site count");
  s.call(gradient, "all sites moved along y and z, same site count");

  // Changes of the cell and of the PME parameters.
  Cell cell = first.cell;
  cell[0] *= 1.01;
  cell[5] += 3;
  s.lattice(cell);
  s.call(permanent, "cell changed in place");
  s.call(field, "cell changed in place");
  s.setup(second);
  if (full) s.energy(charges, xyzAll, "CPU energy call first after a new setup");
  s.call(permanent, "second setup");
  s.call(field, "second setup");
  s.call(gradient, "second setup");

  // One parameter changes at a time, and the first setup comes back after each change. The bridge keeps
  // the influence function of the last two keys. Thus the entry of the first setup is still there when
  // the changed setup asks for its influence function. A key that does not contain the changed parameter
  // then gives the wrong entry.
  const auto change = [&](const Setup &changed, const char *step, const Call *other)
  {
    s.setup(changed);
    s.call(permanent, step);
    if (other) s.call(*other, step);
    s.setup(first);
    s.call(permanent, "first setup again after one change");
  };
  s.setup(first);
  s.call(permanent, "first setup again");
  Setup changed = first;
  changed.kappa *= 1.1;
  change(changed, "kappa changed", nullptr);
  changed = first;
  changed.scale = 0.5;
  change(changed, "scale factor changed", nullptr);
  changed = first;
  changed.order -= 1;
  change(changed, "spline order changed", &gradient);
  changed = first;
  std::swap(changed.a, changed.b);
  change(changed, "mesh dimensions a and b exchanged", nullptr);

  // Other reciprocal vectors and the same volume bits. For a rectangular cell helPME gives the volume
  // (A B) C. When the edges a and b change places, this product does not change.
  Setup box = first;
  box.cell = {first.cell[0], first.cell[1], first.cell[2], 90.0, 90.0, 90.0};
  Setup exchanged = box;
  std::swap(exchanged.cell[0], exchanged.cell[1]);
  if (!s.device())
  {
    double volume[2];
    for (int i = 0; i < 2; ++i)
    {
      Inspect inspect;  // one instance at a time, see the rules at the top
      configure(inspect, i == 0 ? box : exchanged);
      volume[i] = inspect.cellVolume();
    }
    if (volume[0] != volume[1] || box.cell[0] == box.cell[1])
      throw std::logic_error("test design: exchanged edges must keep the volume and change the cell");
  }
  s.setup(box);
  s.call(permanent, "rectangular cell");
  s.setup(exchanged);
  s.call(permanent, "rectangular cell, edges a and b exchanged");
  s.call(field, "rectangular cell, edges a and b exchanged");
  s.setup(first);
  s.call(permanent, "first setup again");
  s.call(field, "first setup again");
}

// helPME computes the fractional coordinate s = x r - 1e-6 and then s - floor(s). For a very small negative
// s the result rounds to 1, and the spline start is then equal to the grid dimension (the CPU path of
// helPME then reads past the end of its grid index table). The device path must use start 0. The CPU
// reference uses the next larger coordinate that has start 0.
void checkStartWrap()
{
  const Setup s{0.4, 5, 24, 28, 30, {12.0, 13.0, 15.0, 90.0, 90.0, 90.0}, 1};
  Small edge, inside;
  {
    Inspect inspect;
    configure(inspect, s);
    double site[3] = {static_cast<double>(1e-6f) * s.cell[0], 0.3, 0.4};  // near helPME's shift
    int steps = 0;
    while (inspect.starts(site)[0] != s.a)
    {
      if (++steps > 100000) throw std::logic_error("test design: no coordinate with start == mesh found");
      site[0] = std::nextafter(site[0], -1.0);
    }
    std::copy(site, site + 3, edge.xyz.begin());
    std::copy(site, site + 3, edge.probe.begin());
    while (inspect.starts(site)[0] != 0) site[0] = std::nextafter(site[0], 1.0);
    std::copy(site, site + 3, inside.xyz.begin());
    std::copy(site, site + 3, inside.probe.begin());
  }
  const Call calls[][2] = {
      {{0, &edge.charges, &edge.xyz, &edge.xyz, 1, 4, 0, "start == mesh: charges, same sites"},
       {0, &inside.charges, &inside.xyz, &inside.xyz, 1, 4, 0, "start 0: charges, same sites"}},
      {{-1, &edge.dipoles, &edge.xyz, &edge.xyz, 2, 10, 0, "start == mesh: dipoles, same sites, level 2"},
       {-1, &inside.dipoles, &inside.xyz, &inside.xyz, 2, 10, 0, "start 0: dipoles, same sites, level 2"}},
      {{0, &edge.charges, &inside.xyz, &edge.probe, 1, 4, 0, "start == mesh: probe"},
       {0, &inside.charges, &inside.xyz, &inside.probe, 1, 4, 0, "start 0: probe"}},
  };
  for (const auto &pair : calls)
  {
    Values device, reference;
    {
      Pme pme;
      {
        Device on(true);
        configure(pme, s);
      }
      device = run(pme, pair[0], true);
    }
    {
      Pme pme;
      configure(pme, s);
      reference = run(pme, pair[1], false);
    }
    compare(reference, device, describe(s) + ": " + pair[0].name);
  }
}

// The row lists of the spread depend on the mesh dimensions b and c and on the spline order, also when no
// spline start changes. A site next to the origin has the starts (0, 0, 0) on each mesh below. The two sites
// after it have the starts (0, 0, 22) on meshes that differ only in c.
void checkRowListKeys()
{
  Values corner{0.05, 0.05, 0.05}, high{0.05, 0.05, 11.25}, higher{0.05, 0.05, 13.5}, unit{1.0};
  const Cell box{12.0, 13.0, 15.0, 90.0, 90.0, 90.0};
  for (const auto &mesh : {std::array<int, 4>{24, 28, 30, 6}, {24, 27, 30, 6}, {24, 27, 25, 6}, {24, 27, 25, 5}})
    check({0.4, mesh[3], mesh[0], mesh[1], mesh[2], box},
          {0, &unit, &corner, &corner, 1, 4, 0, "one site at the origin"});
  check({0.4, 6, 24, 27, 30, box}, {0, &unit, &high, &high, 1, 4, 0, "one site, starts 0 0 22"});
  check({0.4, 6, 24, 27, 25, box}, {0, &unit, &higher, &higher, 1, 4, 0, "one site, starts 0 0 22"});
}

// More than 2048 sites: the bridge then makes the spline tables in an OpenMP loop (OMP_NUM_THREADS > 1).
void checkManySites()
{
  const Setup s{0.4, 5, 20, 21, 22, {20.0, 21.0, 22.0, 85.0, 95.0, 100.0}, 0};
  Generator random(7);
  Values xyz = randomSites(s.cell, 2100, random);
  Values charges = randomCharges(2100, random);
  Values dipoles = randomValues(3 * 2100, 0.3, random);
  check(s, {0, &charges, &xyz, &xyz, 1, 4, 0, "2100 sites: charges, level 1"});
  check(s, {-1, &dipoles, &xyz, &xyz, 2, 10, 0, "2100 sites: dipoles, level 2"});
}

// Two host threads use the device at the same time with different cells, meshes and parameters. Each thread
// has its own caches. The references come from the main thread.
void checkThreads()
{
  const Setup first{0.4, 6, 24, 28, 30, {12.0, 13.0, 15.0, 80.0, 95.0, 105.0}, 1};
  const Setup second{0.5, 5, 25, 27, 32, {13.5, 12.5, 16.0, 90.0, 90.0, 100.0}, 1};
  const Setup setups[2][2] = {{first, second}, {second, first}};
  Session references[2] = {Session(false), Session(false)};
  for (int t = 0; t < 2; ++t) evaluation(references[t], setups[t][0], setups[t][1], false, 11 + t);
  constexpr int rounds = 2;
  std::vector<std::unique_ptr<Session>> sessions;
  for (int i = 0; i < 2 * rounds; ++i) sessions.emplace_back(new Session(true));
  std::exception_ptr errors[2];
  std::vector<std::thread> workers;
  for (int t = 0; t < 2; ++t)
  {
    workers.emplace_back(
        [&, t]
        {
          try
          {
            for (int round = 0; round < rounds; ++round)
              evaluation(*sessions[2 * round + t], setups[t][0], setups[t][1], false, 11 + t);
          }
          catch (...)
          {
            errors[t] = std::current_exception();
          }
        });
  }
  for (auto &worker : workers) worker.join();
  for (auto &error : errors)
    if (error) std::rethrow_exception(error);
  for (int i = 0; i < 2 * rounds; ++i)
    compareSessions(references[i % 2], *sessions[i],
                    "thread " + std::to_string(i % 2) + ", round " + std::to_string(i / 2));
}  // The main thread destroys the device instances here.

// The mesh warnings of the prepared helPME (warnIfDistortedMesh in guest_pme_bridge.inc), with the actual mesh
// dimensions and a periodic translation. The CPU path only. Each reason gives one warning per process, thus
// main() runs this check before all other checks.
void checkMeshWarnings()
{
  Matrix charges(2, 1);
  charges[0][0] = 0.7;
  charges[1][0] = -0.7;
  auto trial =
      [&](int power, const std::vector<int> &mesh, double lengthA, double gamma, double translation, bool expectWarning)
  {
    Pme solver;
    solver.SetFFTDimension(mesh);
    solver.setup(power, 0.4, 4, 20, 20, 20, 1.0, 1);
    std::ostringstream log;
    auto *old = std::cerr.rdbuf(log.rdbuf());
    try
    {
      solver.setLatticeVectors(lengthA, 12, 12, 90, 90, gamma, Pme::LatticeType::XAligned);
    }
    catch (...)
    {
      std::cerr.rdbuf(old);
      throw;
    }
    std::cerr.rdbuf(old);
    const auto message = log.str();
    if (solver.GetFFTDimension() != mesh || (message.find("[MBX PME] Warning:") != std::string::npos) != expectWarning)
      throw std::runtime_error("Unexpected PME grid or warning: " + message);
    if (expectWarning)
    {
      if (message.find("axis spacings") == std::string::npos || message.find("|V|/(abc)=") == std::string::npos)
        throw std::runtime_error("Missing mesh geometry in warning");
      std::cerr << message;
    }
    const Matrix sites{{1.2 + translation, 2.3, 3.4}, {5.6 + translation, 1.2, 2.2}};
    return solver.computeERec(0, charges, sites);
  };
  const std::vector<int> cubic{20, 20, 20};
  const double cubicEnergy = trial(1, cubic, 12, 90, 0, false);
  if (std::abs(trial(1, cubic, 12, 90, 12, false) - cubicEnergy) > 1.e-11)
    throw std::runtime_error("Periodic translation changed the cubic-mesh energy");
  trial(1, cubic, 12, 60, 0, false);
  trial(1, cubic, 12, 120, 0, false);
  trial(1, cubic, 12, 20, 0, true);
  trial(1, cubic, 12, 20, 0, false);
  trial(1, cubic, 12, 90, 0, false);
  trial(1, cubic, 12, 20, 0, false);
  trial(1, {60, 20, 20}, 36, 90, 0, false);  // Long cell with proportional mesh.
  trial(1, {60, 20, 20}, 12, 90, 0, true);   // Fixed cubic cell, 3:1 spacing ratio.
  trial(6, {60, 20, 20}, 12, 90, 0, true);   // Independent dispersion warning.
}

}  // namespace

int main(int argc, char **argv) {
  try
  {
    checkMeshWarnings();
    // "--mesh-only" stops after the mesh warnings. This part does not use the device.
    if (argc == 2 && std::string(argv[1]) == "--mesh-only") return 0;
    mbx_gpu_pme_require_device();
    // The symbol is weak (guest_pme_cuda.h). A companion of interface version 1 does not define it.
    if (&mbx_gpu_pme_library_version == nullptr || mbx_gpu_pme_library_version() != MBX_GPU_PME_ABI_VERSION)
      throw std::runtime_error("the companion library and guest_pme_cuda.h have different interface versions");
    if (mbx_gpu_pme_is_enabled()) throw std::runtime_error("CUDA must default to off");
    Small data;

    // Even and odd sizes on each axis. One axis changes while the other two stay, and the spline order
    // changes on the same mesh. The second cell has the same mesh and another influence function.
    for (const auto &mesh : {std::array<int, 4>{24, 28, 30, 6},
                             {25, 28, 30, 6},
                             {24, 28, 30, 6},
                             {24, 27, 30, 6},
                             {24, 27, 25, 6},
                             {24, 27, 25, 5},
                             {24, 28, 30, 5}})
      for (const double gamma : {90.0, 104.0})
        checkAll({0.4, mesh[3], mesh[0], mesh[1], mesh[2], {12.0, 13.0, 15.0, 90.0, 90.0, gamma}}, data);
    checkAll({0.4, 6, 24, 28, 30, {12.0, 13.0, 15.0, 78.0, 83.0, 104.0}, 0}, data);

    // Coarse meshes in a fully triclinic cell give weight to the planes x = 0 and x = a/2, where
    // convolve() projects onto Hermitian input. On x = a/2 (even a) the influence differs between
    // (y, z) and (-y, -z) if a* is not orthogonal to b* or c*. On x = 0 it differs only at the Nyquist
    // index of an even b or c. Thus both branches need even and odd a and b. MBX's default order is 5.
    for (int order : {4, 5, 6})
      for (int a : {8, 9})
        for (int b : {8, 9}) checkAll({0.4, order, a, b, 7, {12.0, 13.0, 15.0, 78.0, 95.0, 104.0}, 0}, data);
    // A large kappa on finer meshes, odd b and c, and spline orders 4, 6 and 8 on one mesh.
    for (const auto &mesh : {std::array<int, 3>{24, 28, 30}, {25, 28, 30}, {25, 27, 33}})
      for (int order : {4, 6, 8})
        checkAll({1.2, order, mesh[0], mesh[1], mesh[2], {12.0, 13.0, 15.0, 75.0, 100.0, 110.0}, 0}, data);
    checkAll({1.1, 4, 8, 9, 10, {12.0, 13.0, 15.0, 78.0, 83.0, 104.0}, 0}, data);
    checkAll({1.1, 4, 8, 10, 9, {12.0, 13.0, 15.0, 90.0, 83.0, 90.0}, 0}, data);

    const Setup triclinic{0.4, 5, 24, 28, 30, {12.0, 13.0, 15.0, 80.0, 95.0, 105.0}, 1};
    checkAfterCpu(triclinic, {0, &data.charges, &data.xyz, &data.xyz, 1, 4, 0, "charges, same sites"});
    checkAfterCpu(triclinic, {-1, &data.dipoles, &data.xyz, &data.probe, 2, 10, 0.017, "dipoles, probes"});
    checkStaleInfluence(triclinic);
    checkPublicTransforms(triclinic);
    checkRowListKeys();
    checkStartWrap();
    checkManySites();

    // One instance through an evaluation and the changes after it, then the same on two threads.
    const Setup second{0.5, 6, 25, 27, 32, {13.5, 12.5, 16.0, 90.0, 90.0, 100.0}, 0};
    Session reference(false), device(true);
    evaluation(reference, triclinic, second, true, 3);
    evaluation(device, triclinic, second, true, 3);
    compareSessions(reference, device, "one instance");
    checkThreads();

    std::cout << "CUDA reciprocal calls = " << deviceCalls << ", maximum absolute CPU/CUDA difference = " << largest
              << '\n';
    return 0;
  }
  catch (const std::exception &error)
  {
    std::cerr << "check-reciprocal: FAILED: " << error.what() << '\n';
    return 1;
  }
}
