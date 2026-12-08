// Standalone test of src/raspakit/mbx/guest_ewald.h. It needs only a C++20 compiler: no MBX, no GoogleTest.
// The program prints one line per section and returns 0 when all checks pass, else 1.
//
// Build and run from the repository root:
//   c++ -std=c++20 -O2 tests/mbx-tests/guest_ewald_standalone.cpp -o guest_ewald_standalone
//   ./guest_ewald_standalone
//
// Units: lengths in A, charges in e, energies in kcal/mol.

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <optional>
#include <random>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../../src/raspakit/mbx/guest_ewald.h"

namespace
{
using MBXGuestEwald::Settings;
using MBXGuestEwald::SiteParameters;
using MBXGuestEwald::Sum;
using Vec3 = std::array<double, 3>;
using Box = std::array<double, 9>;

constexpr double pi = 3.14159265358979323846;

// Bit patterns of a quiet NaN and of +infinity.
constexpr std::uint64_t quietNaNBits = 0x7ff8000000000000ULL;
constexpr std::uint64_t infinityBits = 0x7ff0000000000000ULL;

// Writes a bit pattern into a double in memory. With -ffinite-math-only (part of -ffast-math), clang marks each double
// argument and each double return value as finite. A NaN or an infinity that goes through such a value is undefined
// behaviour. Thus the tests write a non-finite value directly into the memory that the code under test reads.
void setBits(double& target, std::uint64_t bits) { std::memcpy(&target, &bits, sizeof bits); }

int failures = 0;
int checks = 0;

bool check(bool condition, const std::string& text)
{
  ++checks;
  if (!condition)
  {
    ++failures;
    std::printf("  FAIL: %s\n", text.c_str());
  }
  return condition;
}

// Checks |value - reference| <= tolerance and returns the absolute difference.
double checkNear(double value, double reference, double tolerance, const std::string& text)
{
  const double difference = std::fabs(value - reference);
  ++checks;
  if (!(difference <= tolerance))
  {
    ++failures;
    std::printf("  FAIL: %s: value %.17g, reference %.17g, difference %.3e, tolerance %.3e\n", text.c_str(), value,
                reference, difference, tolerance);
  }
  return difference;
}

template <class Exception, class Function>
void checkThrows(Function&& function, const std::string& text)
{
  bool thrown = false;
  try
  {
    function();
  }
  catch (const Exception&)
  {
    thrown = true;
  }
  catch (...)
  {
  }
  check(thrown, text);
}

std::vector<SiteParameters> co2Sites() { return {{0.502742, 1.2046}, {-0.251371, 0.6722}, {-0.251371, 0.6722}}; }

// Cell rows from the lengths in A and the angles in degrees: a along x, b in the xy plane.
Box cellRows(double a, double b, double c, double alphaDegrees, double betaDegrees, double gammaDegrees)
{
  const double ca = std::cos(alphaDegrees * pi / 180.0);
  const double cb = std::cos(betaDegrees * pi / 180.0);
  const double cg = std::cos(gammaDegrees * pi / 180.0);
  const double sg = std::sin(gammaDegrees * pi / 180.0);
  const double cx = c * cb;
  const double cy = c * (ca - cb * cg) / sg;
  const double cz = std::sqrt(c * c - cx * cx - cy * cy);
  return {a, 0.0, 0.0, b * cg, b * sg, 0.0, cx, cy, cz};
}

Vec3 latticePoint(const Box& box, double fa, double fb, double fc)
{
  return {fa * box[0] + fb * box[3] + fc * box[6], fa * box[1] + fb * box[4] + fc * box[7],
          fa * box[2] + fb * box[5] + fc * box[8]};
}

class Random
{
 public:
  explicit Random(unsigned long long seed) : engine_(seed) {}
  double uniform() { return std::uniform_real_distribution<double>(0.0, 1.0)(engine_); }
  std::size_t index(std::size_t n) { return std::uniform_int_distribution<std::size_t>(0, n - 1)(engine_); }
  Vec3 unitVector()
  {
    const double z = 2.0 * uniform() - 1.0;
    const double phi = 2.0 * pi * uniform();
    const double s = std::sqrt(1.0 - z * z);
    return {s * std::cos(phi), s * std::sin(phi), z};
  }
  std::mt19937_64& engine() { return engine_; }

 private:
  std::mt19937_64 engine_;
};

// Linear co2: C at the center, O at center +/- d axis.
std::vector<double> co2At(const Vec3& center, const Vec3& axis, double d = 1.16)
{
  return {center[0],
          center[1],
          center[2],
          center[0] + d * axis[0],
          center[1] + d * axis[1],
          center[2] + d * axis[2],
          center[0] - d * axis[0],
          center[1] - d * axis[1],
          center[2] - d * axis[2]};
}

std::vector<double> randomCo2(const Box& box, Random& random)
{
  // Separate statements fix the order of the random numbers. The order of function arguments is not fixed.
  const double fa = random.uniform();
  const double fb = random.uniform();
  const double fc = random.uniform();
  const Vec3 axis = random.unitVector();
  return co2At(latticePoint(box, fa, fb, fc), axis);
}

// Smallest nearest-image distance in A between the sites of 'sites' and all sites of xyz.
double closestDistance(const MBXGuestEwald::detail::Cell& cell, const std::vector<double>& xyz,
                       const std::vector<double>& sites)
{
  double best = std::numeric_limits<double>::max();
  for (std::size_t a = 0; a < sites.size(); a += 3)
  {
    for (std::size_t j = 0; j < xyz.size(); j += 3)
    {
      best = std::min(best, std::sqrt(cell.nearestImageR2(sites.data() + a, xyz.data() + j)));
    }
  }
  return best;
}

// n random co2 molecules with a minimum site-site distance between molecules.
std::vector<double> randomConfiguration(const Box& box, std::size_t n, double minimumDistance, Random& random)
{
  const MBXGuestEwald::detail::Cell cell(box);
  std::vector<double> xyz;
  std::size_t attempts = 0;
  while (xyz.size() < 9 * n)
  {
    if (++attempts > 1000000) throw std::runtime_error("randomConfiguration: the cell is too full");
    const std::vector<double> molecule = randomCo2(box, random);
    if (closestDistance(cell, xyz, molecule) < minimumDistance) continue;
    xyz.insert(xyz.end(), molecule.begin(), molecule.end());
  }
  return xyz;
}

std::vector<double> moleculeOf(const std::vector<double>& xyz, std::size_t index)
{
  return std::vector<double>(xyz.begin() + 9 * index, xyz.begin() + 9 * index + 9);
}

std::vector<double> replaced(std::vector<double> xyz, std::size_t index, const std::vector<double>& sites)
{
  std::copy(sites.begin(), sites.end(), xyz.begin() + 9 * index);
  return xyz;
}

std::vector<double> erased(std::vector<double> xyz, std::size_t index)
{
  xyz.erase(xyz.begin() + 9 * index, xyz.begin() + 9 * index + 9);
  return xyz;
}

std::vector<double> appended(std::vector<double> xyz, const std::vector<double>& sites)
{
  xyz.insert(xyz.end(), sites.begin(), sites.end());
  return xyz;
}

// Rotation of the sites about site 0 by 'angle' (radians) about the unit vector 'axis' (Rodrigues formula).
std::vector<double> rotated(const std::vector<double>& sites, const Vec3& axis, double angle)
{
  const double c = std::cos(angle), s = std::sin(angle);
  std::vector<double> out(sites);
  for (std::size_t i = 3; i < sites.size(); i += 3)
  {
    const Vec3 v{sites[i] - sites[0], sites[i + 1] - sites[1], sites[i + 2] - sites[2]};
    const double dot = axis[0] * v[0] + axis[1] * v[1] + axis[2] * v[2];
    const Vec3 cross{axis[1] * v[2] - axis[2] * v[1], axis[2] * v[0] - axis[0] * v[2], axis[0] * v[1] - axis[1] * v[0]};
    for (int k = 0; k < 3; ++k) out[i + k] = sites[k] + v[k] * c + cross[k] * s + axis[k] * dot * (1.0 - c);
  }
  return out;
}

enum class MoveType
{
  translation,
  rotation,
  reinsertion,
  insertion,
  deletion
};

const char* moveName(MoveType type)
{
  switch (type)
  {
    case MoveType::translation:
      return "translation";
    case MoveType::rotation:
      return "rotation";
    case MoveType::reinsertion:
      return "reinsertion";
    case MoveType::insertion:
      return "insertion";
    case MoveType::deletion:
      return "deletion";
  }
  return "";
}

// One proposed change: the arguments of Sum::trial and the configuration after the change.
struct Move
{
  std::optional<std::size_t> removed;
  std::vector<double> added;
  std::vector<double> next;
};

Move makeMove(MoveType type, const Box& box, const std::vector<double>& xyz, Random& random)
{
  const std::size_t n = xyz.size() / 9;
  Move move;
  switch (type)
  {
    case MoveType::translation:
    {
      const std::size_t i = random.index(n);
      move.removed = i;
      move.added = moleculeOf(xyz, i);
      const Vec3 shift{2.0 * random.uniform() - 1.0, 2.0 * random.uniform() - 1.0, 2.0 * random.uniform() - 1.0};
      for (std::size_t s = 0; s < 9; ++s) move.added[s] += shift[s % 3];
      move.next = replaced(xyz, i, move.added);
      break;
    }
    case MoveType::rotation:
    {
      const std::size_t i = random.index(n);
      move.removed = i;
      const Vec3 axis = random.unitVector();
      const double angle = pi * (2.0 * random.uniform() - 1.0);
      move.added = rotated(moleculeOf(xyz, i), axis, angle);
      move.next = replaced(xyz, i, move.added);
      break;
    }
    case MoveType::reinsertion:
    {
      const std::size_t i = random.index(n);
      move.removed = i;
      move.added = randomCo2(box, random);
      move.next = replaced(xyz, i, move.added);
      break;
    }
    case MoveType::insertion:
    {
      move.added = randomCo2(box, random);
      move.next = appended(xyz, move.added);
      break;
    }
    case MoveType::deletion:
    {
      const std::size_t i = random.index(n);
      move.removed = i;
      move.next = erased(xyz, i);
      break;
    }
  }
  return move;
}

// Wave-vector cutoff of the automatic rule, written again here for the independent checks (1/A).
double waveVectorCutoff(double alpha, double cutoff, double precision)
{
  const double tol = std::sqrt(std::fabs(std::log(precision * cutoff)));
  const double tol1 = std::sqrt(-std::log(precision * cutoff * (2.0 * tol * alpha) * (2.0 * tol * alpha)));
  return 2.0 * alpha * tol1;
}

// Reciprocal vectors a*, b*, c* (without 2 pi) of the cell rows.
std::array<Vec3, 3> reciprocalVectors(const Box& box)
{
  const Vec3 a{box[0], box[1], box[2]}, b{box[3], box[4], box[5]}, c{box[6], box[7], box[8]};
  auto cross = [](const Vec3& u, const Vec3& v) -> Vec3
  { return {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]}; };
  const Vec3 bc = cross(b, c), ca = cross(c, a), ab = cross(a, b);
  const double volume = a[0] * bc[0] + a[1] * bc[1] + a[2] * bc[2];
  std::array<Vec3, 3> result{};
  for (int k = 0; k < 3; ++k)
  {
    result[0][k] = bc[k] / volume;
    result[1][k] = ca[k] / volume;
    result[2][k] = ab[k] / volume;
  }
  return result;
}

// Independent reference of the energy parts. It uses all wave vectors of the full sphere, phases from long double
// sine and cosine of k.r, the true nearest image from a search over neighbour cells, and the public pairKernel.
struct Reference
{
  double reciprocal{}, real{}, constant{};
  std::size_t fullSphereVectors{};
};

Reference independentReference(const Box& box, const std::vector<SiteParameters>& sites, double alpha, double cutoff,
                               double precision, const std::vector<double>& xyz)
{
  const std::size_t ns = sites.size();
  const std::size_t n = xyz.size() / 3;
  const auto star = reciprocalVectors(box);
  const Vec3 a{box[0], box[1], box[2]}, b{box[3], box[4], box[5]}, c{box[6], box[7], box[8]};
  const double volume =
      a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
  const double kmax = waveVectorCutoff(alpha, cutoff, precision);
  const int range = 4 + static_cast<int>(kmax *
                                         std::max({std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]),
                                                   std::sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]),
                                                   std::sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2])}) /
                                         (2.0 * pi));
  Reference reference;
  long double reciprocal = 0.0L;
  for (int h = -range; h <= range; ++h)
  {
    for (int k = -range; k <= range; ++k)
    {
      for (int l = -range; l <= range; ++l)
      {
        if (h == 0 && k == 0 && l == 0) continue;
        Vec3 kv{};
        for (int d = 0; d < 3; ++d) kv[d] = 2.0 * pi * (h * star[0][d] + k * star[1][d] + l * star[2][d]);
        const double k2 = kv[0] * kv[0] + kv[1] * kv[1] + kv[2] * kv[2];
        if (!(k2 < kmax * kmax)) continue;
        ++reference.fullSphereVectors;
        long double re = 0.0L, im = 0.0L;
        for (std::size_t s = 0; s < n; ++s)
        {
          const long double phase = static_cast<long double>(kv[0]) * xyz[3 * s] +
                                    static_cast<long double>(kv[1]) * xyz[3 * s + 1] +
                                    static_cast<long double>(kv[2]) * xyz[3 * s + 2];
          re += sites[s % ns].charge * std::cos(phase);
          im += sites[s % ns].charge * std::sin(phase);
        }
        const long double w = MBXGuestEwald::coulomb * (2.0L * pi / volume) *
                              std::exp(-static_cast<long double>(k2) / (4.0L * alpha * alpha)) / k2;
        reciprocal += w * (re * re + im * im);
      }
    }
  }
  reference.reciprocal = static_cast<double>(reciprocal);

  long double real = 0.0L;
  for (std::size_t i = 0; i < n; ++i)
  {
    for (std::size_t j = i + 1; j < n; ++j)
    {
      if (i / ns == j / ns) continue;
      const Vec3 d{xyz[3 * i] - xyz[3 * j], xyz[3 * i + 1] - xyz[3 * j + 1], xyz[3 * i + 2] - xyz[3 * j + 2]};
      Vec3 f{};
      for (int e = 0; e < 3; ++e) f[e] = star[e][0] * d[0] + star[e][1] * d[1] + star[e][2] * d[2];
      for (int e = 0; e < 3; ++e) f[e] -= std::round(f[e]);
      double best = std::numeric_limits<double>::max();
      for (int u = -1; u <= 1; ++u)
        for (int v = -1; v <= 1; ++v)
          for (int w = -1; w <= 1; ++w)
          {
            const Vec3 r = latticePoint(box, f[0] + u, f[1] + v, f[2] + w);
            best = std::min(best, std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]));
          }
      if (best < cutoff)
      {
        real += static_cast<long double>(sites[i % ns].charge) * sites[j % ns].charge *
                MBXGuestEwald::pairKernel(best, sites[i % ns].polfac, sites[j % ns].polfac, alpha, cutoff);
      }
    }
  }
  reference.real = static_cast<double>(MBXGuestEwald::coulomb * real);

  long double constant = 0.0L;
  for (std::size_t m = 0; m < n / ns; ++m)
  {
    for (std::size_t i = 0; i < ns; ++i)
    {
      constant -=
          MBXGuestEwald::coulomb * alpha / std::sqrt(static_cast<long double>(pi)) * sites[i].charge * sites[i].charge;
      for (std::size_t j = i + 1; j < ns; ++j)
      {
        const double* p = xyz.data() + 3 * (m * ns + i);
        const double* q = xyz.data() + 3 * (m * ns + j);
        const double r =
            std::sqrt((p[0] - q[0]) * (p[0] - q[0]) + (p[1] - q[1]) * (p[1] - q[1]) + (p[2] - q[2]) * (p[2] - q[2]));
        constant -= MBXGuestEwald::coulomb * sites[i].charge * sites[j].charge * std::erf(alpha * r) / r;
      }
    }
  }
  reference.constant = static_cast<double>(constant);
  return reference;
}

// Nearest-image vector of p - q in A, from fractional rounding and a search over the neighbour cells.
Vec3 nearestImageVector(const Box& box, const double* p, const double* q)
{
  const auto star = reciprocalVectors(box);
  const Vec3 d{p[0] - q[0], p[1] - q[1], p[2] - q[2]};
  Vec3 f{};
  for (int e = 0; e < 3; ++e) f[e] = star[e][0] * d[0] + star[e][1] * d[1] + star[e][2] * d[2];
  for (int e = 0; e < 3; ++e) f[e] -= std::round(f[e]);
  Vec3 best{};
  double bestR2 = std::numeric_limits<double>::max();
  for (int u = -1; u <= 1; ++u)
    for (int v = -1; v <= 1; ++v)
      for (int w = -1; w <= 1; ++w)
      {
        const Vec3 r = latticePoint(box, f[0] + u, f[1] + v, f[2] + w);
        const double r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
        if (r2 < bestR2)
        {
          bestR2 = r2;
          best = r;
        }
      }
  return best;
}

double norm(const Vec3& v) { return std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); }

struct GammaReference
{
  double a, x, q;
};

// Q(a, x) from the power series of the lower function in 260-digit decimal arithmetic (Python decimal module),
// with Gamma(a) from the Stirling series after a shift by 400. Rounded to double.
const GammaReference gammaReferences[] = {
    {0.5, 1e-12, 9.99998871620832896e-01},  {0.5, 1e-6, 9.98871621209030724e-01},
    {0.5, 0.001, 9.64329408270320099e-01},  {0.5, 0.1, 6.54720846018577052e-01},
    {0.5, 0.5, 3.17310507862914093e-01},    {0.5, 1, 1.57299207050285134e-01},
    {0.5, 1.5, 8.32645166635504058e-02},    {0.5, 1.7, 6.51964190781300357e-02},
    {0.5, 1.75, 6.13688291394021701e-02},   {0.5, 1.8, 5.77795711235972453e-02},
    {0.5, 2, 4.55002638963584172e-02},      {0.5, 2.5, 2.53473186774682627e-02},
    {0.5, 3, 1.43058784354296396e-02},      {0.5, 4, 4.67773498104726623e-03},
    {0.5, 5.5, 9.11118877153712877e-04},    {0.5, 7, 1.82810632981835044e-04},
    {0.5, 10, 7.74421643104408415e-06},     {0.5, 15, 4.32046305782749748e-08},
    {0.5, 20, 2.53962858947086494e-10},     {0.5, 30, 9.48573757107384779e-15},
    {0.5, 40, 3.74409738420289890e-19},     {0.5, 60, 6.32606826367726126e-28},
    {0.5, 100, 2.08848758376254488e-45},    {0.5, 200, 5.50724823721246747e-89},
    {0.75, 1e-12, 9.99999998911934695e-01}, {0.75, 1e-6, 9.99965592370349987e-01},
    {0.75, 0.001, 9.93883980882599327e-01}, {0.75, 0.1, 8.14546433253315549e-01},
    {0.75, 0.5, 4.72062890165328208e-01},   {0.75, 1, 2.60019969469741319e-01},
    {0.75, 1.5, 1.47599554364750446e-01},   {0.75, 1.7, 1.18230944001022548e-01},
    {0.75, 1.75, 1.11886492889871930e-01},  {0.75, 1.8, 1.05894429719163602e-01},
    {0.75, 2, 8.50555148616813084e-02},     {0.75, 2.5, 4.94696026530436553e-02},
    {0.75, 3, 2.89548329549063933e-02},     {0.75, 4, 1.00469371503942966e-02},
    {0.75, 5.5, 2.09524055232954316e-03},   {0.75, 7, 4.43408972441532471e-04},
    {0.75, 10, 2.03669535028976992e-05},    {0.75, 15, 1.24885981265974415e-07},
    {0.75, 20, 7.85988534141883950e-10},    {0.75, 30, 3.23674787100371835e-14},
    {0.75, 40, 1.37018741218846446e-18},    {0.75, 60, 2.55701128418042986e-27},
    {0.75, 100, 9.57622248444806718e-45},   {0.75, 200, 2.99931774404758037e-88},
    {1, 1e-12, 9.99999999999000022e-01},    {1, 1e-6, 9.99999000000500016e-01},
    {1, 0.001, 9.99000499833375022e-01},    {1, 0.1, 9.04837418035959629e-01},
    {1, 0.5, 6.06530659712633424e-01},      {1, 1, 3.67879441171442334e-01},
    {1, 1.5, 2.23130160148429818e-01},      {1, 1.7, 1.82683524052734664e-01},
    {1, 1.75, 1.73773943450445140e-01},     {1, 1.8, 1.65298888221586532e-01},
    {1, 2, 1.35335283236612702e-01},        {1, 2.5, 8.20849986238988000e-02},
    {1, 3, 4.97870683678639445e-02},        {1, 4, 1.83156388887341787e-02},
    {1, 5.5, 4.08677143846406660e-03},      {1, 7, 9.11881965554516244e-04},
    {1, 10, 4.53999297624848542e-05},       {1, 15, 3.05902320501825786e-07},
    {1, 20, 2.06115362243855787e-09},       {1, 30, 9.35762296884017482e-14},
    {1, 40, 4.24835425529158887e-18},       {1, 60, 8.75651076269652004e-27},
    {1, 100, 3.72007597602083612e-44},      {1, 200, 1.38389652673673756e-87},
    {1.5, 1e-12, 1.00000000000000000e+00},  {1.5, 1e-6, 9.99999999247747628e-01},
    {1.5, 0.001, 9.99976225946348052e-01},  {1.5, 0.1, 9.77589297761649378e-01},
    {1.5, 0.5, 8.01251956901200768e-01},    {1.5, 1, 5.72406704470879824e-01},
    {1.5, 1.5, 3.91625176271088948e-01},    {1.5, 1.7, 3.33965249090160510e-01},
    {1.5, 1.75, 3.20762120805639039e-01},   {1.5, 1.8, 3.08022171558993363e-01},
    {1.5, 2, 2.61464129949110613e-01},      {1.5, 2.5, 1.71797144296733123e-01},
    {1.5, 3, 1.11610225094712565e-01},      {1.5, 4, 4.60117056892313733e-02},
    {1.5, 5.5, 1.17258755784213891e-02},    {1.5, 7, 2.90515277426743731e-03},
    {1.5, 10, 1.69742435552826433e-04},     {1.5, 15, 1.38005703129325468e-06},
    {1.5, 20, 1.06550903342558611e-08},     {1.5, 30, 5.87823072790691230e-13},
    {1.5, 40, 3.06927748617241699e-17},     {1.5, 60, 7.71679035563415900e-26},
    {1.5, 100, 4.21854110719204256e-43},    {1.5, 200, 2.21388659310111761e-86},
    {2.5, 1e-12, 1.00000000000000000e+00},  {2.5, 1e-6, 9.99999999999999667e-01},
    {2.5, 0.001, 9.99999990491465374e-01},  {2.5, 0.1, 9.99113861211187504e-01},
    {2.5, 0.5, 9.62565773247296419e-01},    {2.5, 1, 8.49145036084609672e-01},
    {2.5, 1.5, 6.99985835878627505e-01},    {2.5, 1.7, 6.38569923103795123e-01},
    {2.5, 1.75, 6.23387627749582007e-01},   {2.5, 1.8, 6.08313292081468671e-01},
    {2.5, 2, 5.49415951352780207e-01},      {2.5, 2.5, 4.15880186995507939e-01},
    {2.5, 3, 3.06218918413278418e-01},      {2.5, 4, 1.56235627577722330e-01},
    {2.5, 5.5, 5.13799834830695329e-02},    {2.5, 7, 1.56094161002669155e-02},
    {2.5, 10, 1.24973056303137532e-03},     {2.5, 15, 1.47485810384430522e-05},
    {2.5, 20, 1.49336790005039517e-07},     {2.5, 30, 1.21545697771830397e-11},
    {2.5, 40, 8.39182511483161056e-16},     {2.5, 60, 3.13857977275529587e-24},
    {2.5, 100, 2.84062289864153151e-41},    {2.5, 200, 2.96664465908288476e-84},
    {5, 1e-12, 1.00000000000000000e+00},    {5, 1e-6, 1.00000000000000000e+00},
    {5, 0.001, 1.00000000000000000e+00},    {5, 0.1, 9.99999923321983175e-01},
    {5, 0.5, 9.99827884370044107e-01},      {5, 1, 9.96340153172656340e-01},
    {5, 1.5, 9.81424063777859290e-01},      {5, 1.7, 9.70385193695467940e-01},
    {5, 1.75, 9.67098380273611724e-01},     {5, 1.8, 9.63593338998916527e-01},
    {5, 2, 9.47346982656288805e-01},        {5, 2.5, 8.91178018914151271e-01},
    {5, 3, 8.15263244523772079e-01},        {5, 4, 6.28836935179873491e-01},
    {5, 5.5, 3.57518002427925530e-01},      {5, 7, 1.72991607882071352e-01},
    {5, 10, 2.92526880769610718e-02},       {5, 15, 8.56641210775300425e-04},
    {5, 20, 1.69447439300673853e-05},       {5, 30, 3.62430095206148823e-09},
    {5, 40, 5.02046431882913354e-13},       {5, 60, 5.06004606584257393e-21},
    {5, 100, 1.61393053369773050e-37},      {5, 200, 9.41329199118347631e-80},
};

struct KernelReference
{
  double r, polfacI, polfacJ, alpha, f;
};

// f(r) of the MBX pair kernel (cutoff 9 A) in 260-digit decimal arithmetic: erfc(z) = Q(1/2, z^2), Q as above.
const KernelReference kernelReferences[] = {
    {0.3, 1.2046, 1.2046, 0.4, 4.63904840150687392e-01},
    {0.7, 1.2046, 1.2046, 0.4, 4.40960401298601201e-01},
    {1.0, 1.2046, 1.2046, 0.4, 3.90008082044286997e-01},
    {1.16, 1.2046, 1.2046, 0.4, 3.50109713858349048e-01},
    {1.6, 1.2046, 1.2046, 0.4, 2.21691678107555218e-01},
    {2.0, 1.2046, 1.2046, 0.4, 1.28810114671763565e-01},
    {2.4, 1.2046, 1.2046, 0.4, 7.27398576479873354e-02},
    {2.8, 1.2046, 1.2046, 0.4, 4.04328963490933821e-02},
    {3.2, 1.2046, 1.2046, 0.4, 2.19580646832568116e-02},
    {3.6, 1.2046, 1.2046, 0.4, 1.15842862220653410e-02},
    {4.0, 1.2046, 1.2046, 0.4, 5.91290416383899800e-03},
    {5.0, 1.2046, 1.2046, 0.4, 9.35546996209453137e-04},
    {6.5, 1.2046, 1.2046, 0.4, 3.63129871583614159e-05},
    {8.0, 1.2046, 1.2046, 0.4, 7.53220143970261901e-07},
    {8.95, 1.2046, 1.2046, 0.4, 4.61407762160196041e-08},
    {0.3, 1.2046, 0.6722, 0.4, 5.56092645184152246e-01},
    {0.7, 1.2046, 0.6722, 0.4, 5.18174714305628670e-01},
    {1.0, 1.2046, 0.6722, 0.4, 4.41338022868329793e-01},
    {1.16, 1.2046, 0.6722, 0.4, 3.85164713300289230e-01},
    {1.6, 1.2046, 0.6722, 0.4, 2.26494357519503475e-01},
    {2.0, 1.2046, 0.6722, 0.4, 1.28940220614127632e-01},
    {2.4, 1.2046, 0.6722, 0.4, 7.27401445126136664e-02},
    {2.8, 1.2046, 0.6722, 0.4, 4.04328963695503654e-02},
    {3.2, 1.2046, 0.6722, 0.4, 2.19580646832568289e-02},
    {3.6, 1.2046, 0.6722, 0.4, 1.15842862220653410e-02},
    {4.0, 1.2046, 0.6722, 0.4, 5.91290416383899800e-03},
    {5.0, 1.2046, 0.6722, 0.4, 9.35546996209453137e-04},
    {6.5, 1.2046, 0.6722, 0.4, 3.63129871583614159e-05},
    {8.0, 1.2046, 0.6722, 0.4, 7.53220143970261901e-07},
    {8.95, 1.2046, 0.6722, 0.4, 4.61407762160196041e-08},
    {0.3, 0.6722, 0.6722, 0.4, 6.57197121324114675e-01},
    {0.7, 0.6722, 0.6722, 0.4, 5.97626042850225248e-01},
    {1.0, 0.6722, 0.6722, 0.4, 4.86417002195842552e-01},
    {1.16, 0.6722, 0.6722, 0.4, 4.11532012121111124e-01},
    {1.6, 0.6722, 0.6722, 0.4, 2.28054371875429984e-01},
    {2.0, 0.6722, 0.6722, 0.4, 1.28949319749949720e-01},
    {2.4, 0.6722, 0.6722, 0.4, 7.27401459810273487e-02},
    {2.8, 0.6722, 0.6722, 0.4, 4.04328963695519128e-02},
    {3.2, 0.6722, 0.6722, 0.4, 2.19580646832568289e-02},
    {3.6, 0.6722, 0.6722, 0.4, 1.15842862220653410e-02},
    {4.0, 0.6722, 0.6722, 0.4, 5.91290416383899800e-03},
    {5.0, 0.6722, 0.6722, 0.4, 9.35546996209453137e-04},
    {6.5, 0.6722, 0.6722, 0.4, 3.63129871583614159e-05},
    {8.0, 0.6722, 0.6722, 0.4, 7.53220143970261901e-07},
    {8.95, 0.6722, 0.6722, 0.4, 4.61407762160196041e-08},
    {0.3, 0, 1.2046, 0.4, 2.88413882726693327e+00},
    {0.7, 0, 1.2046, 0.4, 9.88742759958522788e-01},
    {1.0, 0, 1.2046, 0.4, 5.71607644953331495e-01},
    {1.16, 0, 1.2046, 0.4, 4.41119487737048344e-01},
    {1.6, 0, 1.2046, 0.4, 2.28383856798661689e-01},
    {2.0, 0, 1.2046, 0.4, 1.28949517646169770e-01},
    {2.4, 0, 1.2046, 0.4, 7.27401459817423879e-02},
    {2.8, 0, 1.2046, 0.4, 4.04328963695519128e-02},
    {3.2, 0, 1.2046, 0.4, 2.19580646832568289e-02},
    {3.6, 0, 1.2046, 0.4, 1.15842862220653410e-02},
    {4.0, 0, 1.2046, 0.4, 5.91290416383899800e-03},
    {5.0, 0, 1.2046, 0.4, 9.35546996209453137e-04},
    {6.5, 0, 1.2046, 0.4, 3.63129871583614159e-05},
    {8.0, 0, 1.2046, 0.4, 7.53220143970261901e-07},
    {8.95, 0, 1.2046, 0.4, 4.61407762160196041e-08},
    {0.3, 0, 0, 0.4, 2.88413882726693327e+00},
    {0.7, 0, 0, 0.4, 9.88742759958522788e-01},
    {1.0, 0, 0, 0.4, 5.71607644953331495e-01},
    {1.16, 0, 0, 0.4, 4.41119487737048344e-01},
    {1.6, 0, 0, 0.4, 2.28383856798661689e-01},
    {2.0, 0, 0, 0.4, 1.28949517646169770e-01},
    {2.4, 0, 0, 0.4, 7.27401459817423879e-02},
    {2.8, 0, 0, 0.4, 4.04328963695519128e-02},
    {3.2, 0, 0, 0.4, 2.19580646832568289e-02},
    {3.6, 0, 0, 0.4, 1.15842862220653410e-02},
    {4.0, 0, 0, 0.4, 5.91290416383899800e-03},
    {5.0, 0, 0, 0.4, 9.35546996209453137e-04},
    {6.5, 0, 0, 0.4, 3.63129871583614159e-05},
    {8.0, 0, 0, 0.4, 7.53220143970261901e-07},
    {8.95, 0, 0, 0.4, 4.61407762160196041e-08},
    {0.3, 1.2046, 1.2046, 0.6, 2.43313216154768336e-01},
    {0.7, 1.2046, 1.2046, 0.6, 2.41549615017185026e-01},
    {1.0, 1.2046, 1.2046, 0.6, 2.14544346243029538e-01},
    {1.16, 1.2046, 1.2046, 0.6, 1.89138198143685266e-01},
    {1.6, 1.2046, 1.2046, 0.6, 1.02418040281507125e-01},
    {2.0, 1.2046, 1.2046, 0.6, 4.47036079107761275e-02},
    {2.4, 1.2046, 1.2046, 0.6, 1.73761409993429643e-02},
    {2.8, 1.2046, 1.2046, 0.6, 6.25257605008974759e-03},
    {3.2, 1.2046, 1.2046, 0.6, 2.06930466969224578e-03},
    {3.6, 1.2046, 1.2046, 0.6, 6.25791045220099474e-04},
    {4.0, 1.2046, 1.2046, 0.6, 1.72128474161269645e-04},
    {5.0, 1.2046, 1.2046, 0.6, 4.41809939971708807e-06},
    {6.5, 1.2046, 1.2046, 0.6, 5.35265363034334526e-09},
    {8.0, 1.2046, 1.2046, 0.6, 1.41901794811524512e-12},
    {8.95, 1.2046, 1.2046, 0.6, 3.45694523848685786e-15},
    {0.3, 1.2046, 0.6722, 0.6, 3.35501021188233217e-01},
    {0.7, 1.2046, 0.6722, 0.6, 3.18763928024212495e-01},
    {1.0, 1.2046, 0.6722, 0.6, 2.65874287067072335e-01},
    {1.16, 1.2046, 0.6722, 0.6, 2.24193197585625448e-01},
    {1.6, 1.2046, 0.6722, 0.6, 1.07220719693455382e-01},
    {2.0, 1.2046, 0.6722, 0.6, 4.48337138531401738e-02},
    {2.4, 1.2046, 0.6722, 0.6, 1.73764278639692848e-02},
    {2.8, 1.2046, 0.6722, 0.6, 6.25257607054672745e-03},
    {3.2, 1.2046, 0.6722, 0.6, 2.06930466969226009e-03},
    {3.6, 1.2046, 0.6722, 0.6, 6.25791045220099474e-04},
    {4.0, 1.2046, 0.6722, 0.6, 1.72128474161269645e-04},
    {5.0, 1.2046, 0.6722, 0.6, 4.41809939971708807e-06},
    {6.5, 1.2046, 0.6722, 0.6, 5.35265363034334526e-09},
    {8.0, 1.2046, 0.6722, 0.6, 1.41901794811524512e-12},
    {8.95, 1.2046, 0.6722, 0.6, 3.45694523848685786e-15},
    {0.3, 0.6722, 0.6722, 0.6, 4.36605497328195646e-01},
    {0.7, 0.6722, 0.6722, 0.6, 3.98215256568809128e-01},
    {1.0, 0.6722, 0.6722, 0.6, 3.10953266394585093e-01},
    {1.16, 0.6722, 0.6722, 0.6, 2.50560496406447342e-01},
    {1.6, 0.6722, 0.6722, 0.6, 1.08780734049381891e-01},
    {2.0, 0.6722, 0.6722, 0.6, 4.48428129889622620e-02},
    {2.4, 0.6722, 0.6722, 0.6, 1.73764293323829706e-02},
    {2.8, 0.6722, 0.6722, 0.6, 6.25257607054827570e-03},
    {3.2, 0.6722, 0.6722, 0.6, 2.06930466969226009e-03},
    {3.6, 0.6722, 0.6722, 0.6, 6.25791045220099474e-04},
    {4.0, 0.6722, 0.6722, 0.6, 1.72128474161269645e-04},
    {5.0, 0.6722, 0.6722, 0.6, 4.41809939971708807e-06},
    {6.5, 0.6722, 0.6722, 0.6, 5.35265363034334526e-09},
    {8.0, 0.6722, 0.6722, 0.6, 1.41901794811524512e-12},
    {8.95, 0.6722, 0.6722, 0.6, 3.45694523848685786e-15},
    {0.3, 0, 1.2046, 0.6, 2.66354720327101413e+00},
    {0.7, 0, 1.2046, 0.6, 7.89331973677106724e-01},
    {1.0, 0, 1.2046, 0.6, 3.96143909152074092e-01},
    {1.16, 0, 1.2046, 0.6, 2.80147972022384562e-01},
    {1.6, 0, 1.2046, 0.6, 1.09110218972613582e-01},
    {2.0, 0, 1.2046, 0.6, 4.48430108851823120e-02},
    {2.4, 0, 1.2046, 0.6, 1.73764293330980098e-02},
    {2.8, 0, 1.2046, 0.6, 6.25257607054827570e-03},
    {3.2, 0, 1.2046, 0.6, 2.06930466969226009e-03},
    {3.6, 0, 1.2046, 0.6, 6.25791045220099474e-04},
    {4.0, 0, 1.2046, 0.6, 1.72128474161269645e-04},
    {5.0, 0, 1.2046, 0.6, 4.41809939971708807e-06},
    {6.5, 0, 1.2046, 0.6, 5.35265363034334526e-09},
    {8.0, 0, 1.2046, 0.6, 1.41901794811524512e-12},
    {8.95, 0, 1.2046, 0.6, 3.45694523848685786e-15},
    {0.3, 0, 0, 0.6, 2.66354720327101413e+00},
    {0.7, 0, 0, 0.6, 7.89331973677106724e-01},
    {1.0, 0, 0, 0.6, 3.96143909152074092e-01},
    {1.16, 0, 0, 0.6, 2.80147972022384562e-01},
    {1.6, 0, 0, 0.6, 1.09110218972613582e-01},
    {2.0, 0, 0, 0.6, 4.48430108851823120e-02},
    {2.4, 0, 0, 0.6, 1.73764293330980098e-02},
    {2.8, 0, 0, 0.6, 6.25257607054827570e-03},
    {3.2, 0, 0, 0.6, 2.06930466969226009e-03},
    {3.6, 0, 0, 0.6, 6.25791045220099474e-04},
    {4.0, 0, 0, 0.6, 1.72128474161269645e-04},
    {5.0, 0, 0, 0.6, 4.41809939971708807e-06},
    {6.5, 0, 0, 0.6, 5.35265363034334526e-09},
    {8.0, 0, 0, 0.6, 1.41901794811524512e-12},
    {8.95, 0, 0, 0.6, 3.45694523848685786e-15},
};

void testConstants()
{
  // MBX tools/constants.h, step by step. Volatile values keep the order of the operations and the true divisions
  // with -ffast-math.
  volatile double c0 = 299792458.0;
  volatile double e = 1.602176565e-19;
  volatile double na = 6.02214129e+23;
  volatile double kcal = 4184.0;
  volatile double scale = 1.0e-7;
  volatile double divisor = 1.0e-10;
  volatile double product = c0;
  product = product * e;
  product = product * c0;
  product = product * e;
  volatile double energy = scale * product;
  energy = energy / divisor;
  volatile double value = energy * na;
  value = value / kcal;
  check(value == MBXGuestEwald::coulomb, "coulomb equals the MBX expression");
  checkNear(MBXGuestEwald::coulomb, 332.0637137413, 1.0e-10, "coulomb value");
  check(MBXGuestEwald::detail::dampingCC14 == std::pow(0.4, 0.25), "dampingCC^(1/4) equals std::pow(0.4, 0.25)");
  checkNear(MBXGuestEwald::detail::gamma34, std::tgamma(0.75), 4.0e-16, "Gamma(3/4)");
  std::printf("constants: coulomb = %.17g kcal A/(mol e^2)\n", MBXGuestEwald::coulomb);
}

void testGammaQ()
{
  double worst = 0.0;
  for (const GammaReference& reference : gammaReferences)
  {
    const double q = MBXGuestEwald::gammaQ(reference.a, reference.x);
    const double relative = std::fabs(q - reference.q) / reference.q;
    worst = std::max(worst, relative);
    check(relative <= 5.0e-15, "gammaQ(" + std::to_string(reference.a) + ", " + std::to_string(reference.x) +
                                   ") relative error " + std::to_string(relative));
  }
  double worstClosed = 0.0;
  Random random(7);
  for (int i = 0; i < 2000; ++i)
  {
    const double x = 60.0 * random.uniform();
    const double q1 = std::exp(-x);
    const double q2 = std::exp(-x) * (1.0 + x);
    const double e1 = std::fabs(MBXGuestEwald::gammaQ(1.0, x) - q1) / q1;
    const double e2 = std::fabs(MBXGuestEwald::gammaQ(2.0, x) - q2) / q2;
    worstClosed = std::max({worstClosed, e1, e2});
  }
  check(worstClosed <= 5.0e-15, "gammaQ(1, x) = exp(-x) and gammaQ(2, x) = exp(-x) (1 + x)");
  check(MBXGuestEwald::gammaQ(0.75, 0.0) == 1.0, "gammaQ(a, 0) = 1");
  checkThrows<std::domain_error>([] { (void)MBXGuestEwald::gammaQ(0.0, 1.0); }, "gammaQ throws for a = 0");
  checkThrows<std::domain_error>([] { (void)MBXGuestEwald::gammaQ(0.75, -1.0); }, "gammaQ throws for x < 0");
#if defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__
  // A NaN double argument is undefined behaviour with -ffinite-math-only, thus this build cannot do this check.
  std::printf("gammaQ: the check of a NaN argument is not done (-ffinite-math-only)\n");
#else
  checkThrows<std::domain_error>([] { (void)MBXGuestEwald::gammaQ(std::numeric_limits<double>::quiet_NaN(), 1.0); },
                                 "gammaQ throws for NaN");
#endif
  std::printf("gammaQ: %zu reference values, largest relative error %.2e; closed forms %.2e\n",
              std::size(gammaReferences), worst, worstClosed);
}

void testPairKernel()
{
  double worst = 0.0;
  for (const KernelReference& reference : kernelReferences)
  {
    const double f = MBXGuestEwald::pairKernel(reference.r, reference.polfacI, reference.polfacJ, reference.alpha, 9.0);
    worst = std::max(worst, std::fabs(f - reference.f));
    checkNear(f, reference.f, 1.0e-15 + 2.0e-14 * std::fabs(reference.f),
              "pairKernel(r = " + std::to_string(reference.r) + ")");
  }
  const double cut = 9.0;
  check(MBXGuestEwald::pairKernel(cut, 1.2046, 0.6722, 0.6, cut) == 0.0, "pairKernel is 0 at r = cutoff");
  check(MBXGuestEwald::pairKernel(9.0000001, 1.2046, 0.6722, 0.4, cut) == 0.0, "pairKernel is 0 beyond the cutoff");
  check(MBXGuestEwald::pairKernel(12.0, 1.2046, 0.6722, 0.4, cut) == 0.0, "pairKernel is 0 far beyond the cutoff");
  check(MBXGuestEwald::pairKernel(8.9999999, 1.2046, 0.6722, 0.4, cut) > 0.0, "pairKernel is not 0 inside the cutoff");
  check(MBXGuestEwald::pairKernel(2.3, 1.2046, 0.6722, 0.6, cut) ==
            MBXGuestEwald::pairKernel(2.3, 0.6722, 1.2046, 0.6, cut),
        "pairKernel is symmetric");
  checkNear(MBXGuestEwald::pairKernel(2.3, 0.0, 0.6722, 0.6, cut), std::erfc(0.6 * 2.3) / 2.3,
            4.0e-16 * std::erfc(0.6 * 2.3) / 2.3, "pairKernel without damping is erfc(alpha r)/r");
  // Limit r -> 0: a^(1/4) Gamma(3/4) / A - 2 alpha / sqrt(pi).
  const double a = std::pow(1.2046 * 1.2046, 1.0 / 6.0);
  const double limit = std::pow(0.4, 0.25) * std::tgamma(0.75) / a - 2.0 * 0.6 / std::sqrt(pi);
  checkNear(MBXGuestEwald::pairKernel(1.0e-6, 1.2046, 1.2046, 0.6, cut), limit, 1.0e-8, "pairKernel at r = 1e-6 A");
  checkThrows<std::domain_error>([] { (void)MBXGuestEwald::pairKernel(0.0, 1.2, 1.2, 0.6, 9.0); },
                                 "pairKernel throws for r = 0");
  checkThrows<std::domain_error>([] { (void)MBXGuestEwald::pairKernel(5.0e-9, 1.2, 1.2, 0.6, 9.0); },
                                 "pairKernel throws for r < 1e-8 A");
  checkThrows<std::invalid_argument>([] { (void)MBXGuestEwald::pairKernel(2.0, 1.2, 1.2, 0.0, 9.0); },
                                     "pairKernel throws for alpha = 0");
  checkThrows<std::invalid_argument>([] { (void)MBXGuestEwald::pairKernel(2.0, -1.0, 1.2, 0.6, 9.0); },
                                     "pairKernel throws for a negative polarizability factor");
  std::printf("pairKernel: %zu reference values, largest absolute error %.2e 1/A\n", std::size(kernelReferences),
              worst);
}

// Rock salt with ion pairs as molecules (charges +1 and -1, no damping). The molecule excludes the pair at the
// distance r0, so E_gg = -N C (M - 1) / r0 for N pairs. Returns M from E_gg.
double madelungConstant(const Box& box, const std::array<double, 9>& rotation, int cells, double r0, double alpha,
                        double cutoff)
{
  const double a0 = 2.0 * r0;
  const std::array<Vec3, 4> fcc{Vec3{0.0, 0.0, 0.0}, Vec3{0.0, 0.5, 0.5}, Vec3{0.5, 0.0, 0.5}, Vec3{0.5, 0.5, 0.0}};
  std::vector<double> xyz;
  auto rotate = [&](const Vec3& v) -> Vec3
  {
    return {rotation[0] * v[0] + rotation[1] * v[1] + rotation[2] * v[2],
            rotation[3] * v[0] + rotation[4] * v[1] + rotation[5] * v[2],
            rotation[6] * v[0] + rotation[7] * v[1] + rotation[8] * v[2]};
  };
  for (int i = 0; i < cells; ++i)
    for (int j = 0; j < cells; ++j)
      for (int k = 0; k < cells; ++k)
        for (const Vec3& f : fcc)
        {
          const Vec3 na{a0 * (i + f[0]) + 0.1, a0 * (j + f[1]) + 0.2, a0 * (k + f[2]) + 0.3};
          const Vec3 cl{na[0] + r0, na[1], na[2]};
          for (const Vec3& p : {rotate(na), rotate(cl)}) xyz.insert(xyz.end(), p.begin(), p.end());
        }
  const Sum sum(Settings{box, alpha, cutoff, 1.0e-14}, {{1.0, 0.0}, {-1.0, 0.0}});
  const double energy = sum.evaluate(xyz);
  const double pairs = static_cast<double>(xyz.size() / 6);
  return 1.0 - energy * r0 / (pairs * MBXGuestEwald::coulomb);
}

void testMadelung()
{
  const double reference = 1.7475645946331822;
  const std::array<double, 9> identity{1, 0, 0, 0, 1, 0, 0, 0, 1};
  // Rotation about the unit vector (1, 2, 2)/3 by 40 degrees.
  std::array<double, 9> rotation{};
  {
    const Vec3 u{1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0};
    const double c = std::cos(40.0 * pi / 180.0), s = std::sin(40.0 * pi / 180.0);
    rotation = {c + u[0] * u[0] * (1 - c),        u[0] * u[1] * (1 - c) - u[2] * s, u[0] * u[2] * (1 - c) + u[1] * s,
                u[1] * u[0] * (1 - c) + u[2] * s, c + u[1] * u[1] * (1 - c),        u[1] * u[2] * (1 - c) - u[0] * s,
                u[2] * u[0] * (1 - c) - u[1] * s, u[2] * u[1] * (1 - c) + u[0] * s, c + u[2] * u[2] * (1 - c)};
  }
  const double r0 = 2.0;
  const double cubic = madelungConstant({12, 0, 0, 0, 12, 0, 0, 0, 12}, identity, 3, r0, 0.9, 5.9);
  // The rows of the rotated box are the rotated lattice vectors.
  Box rotatedBox{};
  for (int row = 0; row < 3; ++row)
    for (int k = 0; k < 3; ++k) rotatedBox[3 * row + k] = 12.0 * rotation[3 * k + row];
  const double turned = madelungConstant(rotatedBox, rotation, 3, r0, 0.9, 5.9);
  // Same lattice, other cell: b' = a + b. The heights are 16/sqrt(2), 16/sqrt(2) and 16 A.
  const double sheared = madelungConstant({16, 0, 0, 16, 16, 0, 0, 0, 16}, identity, 4, r0, 0.95, 5.6);
  checkNear(cubic, reference, 1.0e-9 * reference, "Madelung constant, cubic cell");
  checkNear(turned, reference, 1.0e-9 * reference, "Madelung constant, rotated cubic cell");
  checkNear(sheared, reference, 1.0e-9 * reference, "Madelung constant, sheared cell");
  std::printf("Madelung: cubic %.13f, rotated %.13f, sheared %.13f (reference %.13f)\n", cubic, turned, sheared,
              reference);
}

void testIndependentReference()
{
  const Box box = cellRows(24.0, 25.0, 23.0, 80.0, 100.0, 115.0);
  const double alpha = 0.45, cutoff = 8.0, precision = 1.0e-6;
  Random random(11);
  const std::vector<double> xyz = randomConfiguration(box, 25, 2.6, random);
  Sum sum(Settings{box, alpha, cutoff, precision}, co2Sites());
  sum.rebuild(xyz);
  const Sum::Parts parts = sum.parts();
  const Reference reference = independentReference(box, co2Sites(), alpha, cutoff, precision, xyz);
  check(2 * sum.numberOfWaveVectors() == reference.fullSphereVectors,
        "the half-space list has half of the vectors of the full sphere");
  checkNear(parts.reciprocal, reference.reciprocal, 1.0e-11 * std::max(1.0, std::fabs(reference.reciprocal)),
            "reciprocal part against the independent sum");
  checkNear(parts.real, reference.real, 1.0e-12, "real part against the independent sum");
  checkNear(parts.constant, reference.constant, 1.0e-11, "constant part against the independent sum");
  check(sum.sitesPerMolecule() == 3, "sitesPerMolecule");
  std::printf(
      "independent reference: %zu half-space vectors; reciprocal %.12f (diff %.1e), real %.12f (diff %.1e), "
      "constant %.12f (diff %.1e) kcal/mol\n",
      sum.numberOfWaveVectors(), parts.reciprocal, parts.reciprocal - reference.reciprocal, parts.real,
      parts.real - reference.real, parts.constant, parts.constant - reference.constant);
}

void testAlphaIndependence()
{
  const Box box = cellRows(24.0, 24.0, 21.0, 90.0, 90.0, 120.0);
  const double cutoff = 9.0;
  Random random(13);
  const std::vector<double> xyz = randomConfiguration(box, 40, 2.8, random);
  const std::array<double, 4> alphas{0.5, 0.55, 0.6, 0.7};
  std::array<double, 4> energies{};
  for (std::size_t i = 0; i < alphas.size(); ++i)
  {
    energies[i] = Sum(Settings{box, alphas[i], cutoff, 1.0e-12}, co2Sites()).evaluate(xyz);
  }
  double sumAbsCharge = 0.0;
  for (std::size_t s = 0; s < xyz.size() / 3; ++s) sumAbsCharge += std::fabs(co2Sites()[s % 3].charge);
  const double tolerance =
      10.0 * MBXGuestEwald::coulomb * sumAbsCharge * 0.502742 * std::erfc(alphas[0] * cutoff) / cutoff;
  double spread = 0.0;
  for (std::size_t i = 1; i < alphas.size(); ++i)
  {
    spread = std::max(spread, std::fabs(energies[i] - energies[0]));
    checkNear(energies[i], energies[0], tolerance, "E_gg does not depend on alpha");
  }
  std::printf("alpha independence: E_gg = %.12f kcal/mol at alpha 0.5; largest deviation %.2e (tolerance %.2e)\n",
              energies[0], spread, tolerance);
}

// Incremental energies against full evaluations with the same wave vectors, in one cell.
void testIncremental(const char* name, const Box& box, unsigned long long seed)
{
  const double cutoff = 9.0;
  const Settings settings{box, 0.5, cutoff};
  Random random(seed);
  std::vector<double> xyz = randomConfiguration(box, 60, 2.8, random);
  Sum sum(settings, co2Sites());
  const double start = sum.rebuild(xyz);
  check(start == sum.evaluate(xyz), std::string(name) + ": rebuild equals evaluate");
  const std::string prefix = std::string(name) + ": ";

  // Single moves; every second trial is committed.
  Sum independent(settings, co2Sites());
  double worstTotal = 0.0, worstDifference = 0.0;
  for (MoveType type :
       {MoveType::translation, MoveType::rotation, MoveType::reinsertion, MoveType::insertion, MoveType::deletion})
  {
    for (int sample = 0; sample < 20; ++sample)
    {
      const Move move = makeMove(type, box, xyz, random);
      const double before = sum.energy();
      const double beforeFull = sum.evaluate(xyz);
      const double trialEnergy = sum.trial(xyz, move.removed, move.added);
      const double full = sum.evaluate(move.next);
      check(sum.hasTrial(), prefix + "trial state exists");
      check(sum.energy() == before, prefix + "trial does not change the current state");
      worstTotal = std::max(worstTotal, checkNear(trialEnergy, full, 1.0e-10, prefix + moveName(type) + " energy"));
      worstDifference = std::max(worstDifference, checkNear(trialEnergy - before, full - beforeFull, 1.0e-10,
                                                            prefix + moveName(type) + " difference"));
      if (sample % 2 == 1)
      {
        sum.commit();
        xyz = move.next;
        const auto parts = sum.parts();
        // The three saved terms may be summed in a different order at the two call sites under fast-math.
        const double scale = std::fabs(parts.real) + std::fabs(parts.reciprocal) + std::fabs(parts.constant);
        checkNear(sum.energy(), trialEnergy, 4.0 * std::numeric_limits<double>::epsilon() * scale,
                  prefix + "commit makes the trial current");
        independent.rebuild(xyz);
        const auto ref = independent.parts();
        checkNear(parts.real, ref.real, 1.0e-10, prefix + "committed real-space energy");
        checkNear(parts.reciprocal, ref.reciprocal, 1.0e-10, prefix + "committed reciprocal energy");
        checkNear(parts.constant, ref.constant, 1.0e-10, prefix + "committed constant energy");
      }
      else
      {
        sum.discardTrial();
        check(sum.energy() == before, prefix + "discard keeps the current state");
      }
      check(!sum.hasTrial(), prefix + "no trial after commit or discard");
    }
  }

  // Forward move, commit, reverse move: the energy returns to its start value.
  double worstReverse = 0.0;
  for (MoveType type : {MoveType::translation, MoveType::rotation, MoveType::reinsertion})
  {
    for (int sample = 0; sample < 10; ++sample)
    {
      const double e0 = sum.energy();
      const Move move = makeMove(type, box, xyz, random);
      const std::vector<double> old = moleculeOf(xyz, *move.removed);
      sum.trial(xyz, move.removed, move.added);
      sum.commit();
      const double e2 = sum.trial(move.next, move.removed, old);
      sum.commit();
      worstReverse = std::max(worstReverse, checkNear(e2, e0, 1.0e-11, prefix + "forward then reverse"));
    }
  }
  for (int sample = 0; sample < 10; ++sample)
  {
    const double e0 = sum.energy();
    const std::vector<double> molecule = randomCo2(box, random);
    sum.trial(xyz, std::nullopt, molecule);
    sum.commit();
    const std::vector<double> inserted = appended(xyz, molecule);
    const double e2 = sum.trial(inserted, inserted.size() / 9 - 1, {});
    sum.commit();
    worstReverse = std::max(worstReverse, checkNear(e2, e0, 1.0e-11, prefix + "insertion then deletion"));
    const std::size_t i = random.index(xyz.size() / 9);
    const std::vector<double> old = moleculeOf(xyz, i);
    sum.trial(xyz, i, {});
    sum.commit();
    const std::vector<double> removed = erased(xyz, i);
    const double e4 = sum.trial(removed, std::nullopt, old);
    sum.commit();
    xyz = appended(removed, old);
    worstReverse = std::max(worstReverse, checkNear(e4, e0, 1.0e-11, prefix + "deletion then insertion"));
  }

  // Moves that take a site pair across the cutoff, outward and inward.
  const MBXGuestEwald::detail::Cell cell(box);
  int crossings = 0;
  double worstCrossing = 0.0;
  const std::size_t n = xyz.size() / 9;
  for (std::size_t m1 = 0; m1 < n && crossings < 20; ++m1)
  {
    for (std::size_t m2 = 0; m2 < n && crossings < 20; ++m2)
    {
      if (m1 == m2) continue;
      for (std::size_t a = 0; a < 3; ++a)
      {
        for (std::size_t b = 0; b < 3; ++b)
        {
          const double* pa = xyz.data() + 9 * m1 + 3 * a;
          const double* pb = xyz.data() + 9 * m2 + 3 * b;
          const Vec3 d = nearestImageVector(box, pa, pb);
          const double r = norm(d);
          double step = 0.0;
          if (r > cutoff - 0.2 && r < cutoff - 0.02) step = 0.3;   // outward
          if (r > cutoff + 0.02 && r < cutoff + 0.2) step = -0.3;  // inward
          if (step == 0.0) continue;
          std::vector<double> moved = moleculeOf(xyz, m1);
          for (std::size_t s = 0; s < 9; ++s) moved[s] += step * d[s % 3] / r;
          const double after = std::sqrt(cell.nearestImageR2(moved.data() + 3 * a, pb));
          if ((step > 0.0) != (after > cutoff)) continue;
          const double before = sum.energy();
          const double trialEnergy = sum.trial(xyz, m1, moved);
          const double full = sum.evaluate(replaced(xyz, m1, moved));
          sum.discardTrial();
          worstCrossing = std::max(worstCrossing, checkNear(trialEnergy, full, 1.0e-10, prefix + "cutoff crossing"));
          checkNear(trialEnergy - before, full - sum.evaluate(xyz), 1.0e-10, prefix + "cutoff crossing difference");
          ++crossings;
        }
      }
    }
  }
  check(crossings >= 10, prefix + "enough cutoff crossings");

  // Long chain of accepted moves.
  const int chain = 3000;
  for (int step = 0; step < chain; ++step)
  {
    const std::size_t count = xyz.size() / 9;
    const double u = random.uniform();
    MoveType type = MoveType::translation;
    if (u > 0.3) type = MoveType::rotation;
    if (u > 0.6) type = MoveType::reinsertion;
    if (u > 0.8) type = count < 80 ? MoveType::insertion : MoveType::deletion;
    if (u > 0.9) type = count > 40 ? MoveType::deletion : MoveType::insertion;
    const Move move = makeMove(type, box, xyz, random);
    sum.trial(xyz, move.removed, move.added);
    sum.commit();
    xyz = move.next;
  }
  const double chainError = checkNear(sum.energy(), sum.evaluate(xyz), 1.0e-9, prefix + "energy after a long chain");
  Sum fresh(settings, co2Sites());
  fresh.rebuild(xyz);
  double probeError = 0.0;
  for (int probe = 0; probe < 10; ++probe)
  {
    const std::vector<double> molecule = randomCo2(box, random);
    const double drifted = sum.trial(xyz, std::nullopt, molecule) - sum.energy();
    const double rebuilt = fresh.trial(xyz, std::nullopt, molecule) - fresh.energy();
    probeError = std::max(probeError, checkNear(drifted, rebuilt, 1.0e-11, prefix + "probe insertion after a chain"));
    sum.discardTrial();
    fresh.discardTrial();
  }

  // Empty cell, first molecule, empty cell.
  Sum empty(settings, co2Sites());
  check(empty.rebuild(std::span<const double>{}) == 0.0, prefix + "empty cell has zero energy");
  double worstEmpty = 0.0;
  for (int sample = 0; sample < 5; ++sample)
  {
    const std::vector<double> molecule = randomCo2(box, random);
    const double e1 = empty.trial(std::span<const double>{}, std::nullopt, molecule);
    worstEmpty = std::max(worstEmpty, checkNear(e1, empty.evaluate(molecule), 1.0e-12, prefix + "first molecule"));
    empty.commit();
    const double e2 = empty.trial(molecule, 0, {});
    worstEmpty = std::max(worstEmpty, checkNear(e2, 0.0, 1.0e-12, prefix + "back to the empty cell"));
    empty.commit();
    const Sum::Parts p = empty.parts();
    checkNear(p.reciprocal, 0.0, 1.0e-12, prefix + "reciprocal part of the empty cell");
    checkNear(p.real, 0.0, 1.0e-12, prefix + "real part of the empty cell");
    checkNear(p.constant, 0.0, 1.0e-12, prefix + "constant part of the empty cell");
  }

  std::printf(
      "%s: moves %.2e (energy) %.2e (difference); reverse %.2e; %d cutoff crossings %.2e; chain of %d "
      "drift %.2e, probes %.2e; empty cell %.2e kcal/mol\n",
      name, worstTotal, worstDifference, worstReverse, crossings, worstCrossing, chain, chainError, probeError,
      worstEmpty);
}

// Results do not depend on the molecule order or on lattice shifts of molecules or sites.
void testInvariance()
{
  const Box box = cellRows(26.0, 26.0, 22.0, 90.0, 90.0, 120.0);
  Random random(17);
  const std::vector<double> xyz = randomConfiguration(box, 30, 2.8, random);
  Sum sum(Settings{box, 0.5, 9.0}, co2Sites());
  const double reference = sum.evaluate(xyz);

  std::vector<std::size_t> order(30);
  for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
  std::shuffle(order.begin(), order.end(), random.engine());
  std::vector<double> permuted;
  for (std::size_t i : order) permuted = appended(permuted, moleculeOf(xyz, i));
  checkNear(sum.evaluate(permuted), reference, 1.0e-11, "molecule order");

  std::vector<double> shifted = xyz;
  const Vec3 t = latticePoint(box, 2.0, -1.0, 1.0);
  for (std::size_t s = 9 * 3; s < 9 * 4; ++s) shifted[s] += t[s % 3];
  const Vec3 u = latticePoint(box, -1.0, 0.0, 3.0);
  for (std::size_t s = 9 * 5 + 3; s < 9 * 5 + 6; ++s) shifted[s] += u[s % 3];
  checkNear(sum.evaluate(shifted), reference, 1.0e-11, "lattice shift of a molecule and of one site");

  // A trial on another molecule order gives the same energy.
  sum.rebuild(xyz);
  const std::vector<double> moved = randomCo2(box, random);
  const double e1 = sum.trial(xyz, 7, moved);
  const std::size_t position = static_cast<std::size_t>(std::find(order.begin(), order.end(), 7) - order.begin());
  const double e2 = sum.trial(permuted, position, moved);
  checkNear(e2, e1, 1.0e-11, "trial with another molecule order");
  std::printf("invariance: order, lattice shifts and trial order agree\n");
}

void testInterface()
{
  const Box box = cellRows(26.0, 26.0, 22.0, 90.0, 90.0, 120.0);
  const Settings good{box, 0.5, 9.0};
  checkThrows<std::invalid_argument>([&] { Sum(Settings{box, 0.0, 9.0}, co2Sites()); }, "alpha = 0");
  checkThrows<std::invalid_argument>([&] { Sum(Settings{box, -0.5, 9.0}, co2Sites()); }, "alpha < 0");
  Settings nanAlpha = good;
  setBits(nanAlpha.alpha, quietNaNBits);
  checkThrows<std::invalid_argument>([&] { Sum(nanAlpha, co2Sites()); }, "alpha NaN");
  Settings infiniteCutoff = good;
  setBits(infiniteCutoff.cutoff, infinityBits);
  checkThrows<std::invalid_argument>([&] { Sum(infiniteCutoff, co2Sites()); }, "cutoff infinite");
  Settings nanPrecision = good;
  setBits(nanPrecision.precision, quietNaNBits);
  checkThrows<std::invalid_argument>([&] { Sum(nanPrecision, co2Sites()); }, "precision NaN");
  Settings nanCell = good;
  setBits(nanCell.box[4], quietNaNBits);
  checkThrows<std::invalid_argument>([&] { Sum(nanCell, co2Sites()); }, "cell value NaN");
  std::vector<SiteParameters> nanCharge = co2Sites();
  setBits(nanCharge[1].charge, quietNaNBits);
  checkThrows<std::invalid_argument>([&] { Sum(good, nanCharge); }, "site charge NaN");
  std::vector<SiteParameters> infinitePolfac = co2Sites();
  setBits(infinitePolfac[0].polfac, infinityBits);
  checkThrows<std::invalid_argument>([&] { Sum(good, infinitePolfac); }, "site polfac infinite");
  checkThrows<std::invalid_argument>([&] { Sum(Settings{box, 0.5, 0.0}, co2Sites()); }, "cutoff = 0");
  checkThrows<std::invalid_argument>([&] { Sum(Settings{box, 0.5, 9.0, 0.0}, co2Sites()); }, "precision = 0");
  checkThrows<std::invalid_argument>([&] { Sum(Settings{box, 0.5, 9.0, 1.0}, co2Sites()); }, "precision = 1");
  checkThrows<std::invalid_argument>([&] { Sum(Settings{box, 0.5, 11.5}, co2Sites()); }, "cutoff above half height");
  // The perpendicular height of this cubic cell is exactly 16 A in binary arithmetic.
  checkThrows<std::invalid_argument>([&] { Sum(Settings{{16, 0, 0, 0, 16, 0, 0, 0, 16}, 0.5, 8.0}, co2Sites()); },
                                     "cutoff = half height");
  check(Sum(Settings{{16, 0, 0, 0, 16, 0, 0, 0, 16}, 0.5, 7.999}, co2Sites()).sitesPerMolecule() == 3,
        "cutoff below half height");
  const Box leftHanded{box[3], box[4], box[5], box[0], box[1], box[2], box[6], box[7], box[8]};
  checkThrows<std::invalid_argument>([&] { Sum(Settings{leftHanded, 0.5, 9.0}, co2Sites()); }, "left-handed cell");
  checkThrows<std::invalid_argument>([&] { Sum(good, {}); }, "empty molecule");
  checkThrows<std::invalid_argument>([&] { Sum(good, {{0.5, 1.0}, {-0.4, 1.0}}); }, "charged molecule");
  checkThrows<std::invalid_argument>([&] { Sum(good, {{0.5, -1.0}, {-0.5, 1.0}}); }, "negative polfac");
  // MBX co2 charges do not add up to zero exactly in binary; the test of the net charge has a tolerance.
  check(Sum(good, co2Sites()).numberOfWaveVectors() > 0, "co2 is neutral");

  Sum sum(good, co2Sites());
  Random random(19);
  std::vector<double> xyz = randomConfiguration(box, 10, 2.8, random);
  check(!sum.hasState() && !sum.hasTrial(), "no state at the start");
  checkThrows<std::logic_error>([&] { sum.trial(xyz, 0, {}); }, "trial without state");
  checkThrows<std::logic_error>([&] { (void)sum.energy(); }, "energy without state");
  checkThrows<std::logic_error>([&] { sum.commit(); }, "commit without trial");
  const double e0 = sum.rebuild(xyz);
  check(sum.hasState() && !sum.hasTrial(), "state after rebuild");
  checkThrows<std::invalid_argument>([&] { sum.trial(std::span<const double>(xyz).first(xyz.size() - 9), 0, {}); },
                                     "trial with another number of molecules");
  checkThrows<std::invalid_argument>([&] { sum.trial(std::span<const double>(xyz).first(xyz.size() - 1), 0, {}); },
                                     "trial with a partial molecule");
  checkThrows<std::out_of_range>([&] { sum.trial(xyz, 10, {}); }, "trial with a removed index out of range");
  const std::vector<double> shortMolecule(6, 1.0);
  checkThrows<std::invalid_argument>([&] { sum.trial(xyz, std::nullopt, shortMolecule); }, "added molecule too short");
  std::vector<double> overlap = moleculeOf(xyz, 2);
  for (double& value : overlap) value += 0.0;
  for (std::size_t s = 0; s < 9; ++s) overlap[s] = xyz[9 * 4 + s % 3] + (overlap[s] - overlap[s % 3]);
  checkThrows<std::domain_error>([&] { sum.trial(xyz, std::nullopt, overlap); }, "coincident sites");
  check(!sum.hasTrial() && sum.energy() == e0, "state unchanged after a failed trial");
  std::vector<double> nanCoordinates = xyz;
  setBits(nanCoordinates[13], quietNaNBits);
  checkThrows<std::invalid_argument>([&] { (void)sum.evaluate(nanCoordinates); }, "evaluate with a NaN coordinate");
  checkThrows<std::invalid_argument>([&] { sum.trial(nanCoordinates, 0, {}); }, "trial with a NaN coordinate");
  std::vector<double> infiniteMolecule = moleculeOf(xyz, 2);
  setBits(infiniteMolecule[4], infinityBits);
  checkThrows<std::invalid_argument>([&] { sum.trial(xyz, 2, infiniteMolecule); },
                                     "added molecule with an infinite coordinate");
  check(!sum.hasTrial() && sum.energy() == e0, "state unchanged after non-finite coordinates");
  checkThrows<std::invalid_argument>([&] { sum.rebuild(nanCoordinates); }, "rebuild with a NaN coordinate");
  check(!sum.hasState() && !sum.hasTrial(), "no state after a failed rebuild");
  check(sum.rebuild(xyz) == e0, "rebuild after a failed rebuild");
  sum.trial(xyz, 3, randomCo2(box, random));
  sum.discardTrial();
  checkThrows<std::logic_error>([&] { sum.commit(); }, "commit after discard");
  sum.trial(xyz, 3, randomCo2(box, random));
  sum.rebuild(xyz);
  check(!sum.hasTrial(), "rebuild discards the trial");
  const double before = sum.energy();
  (void)sum.evaluate(randomConfiguration(box, 5, 2.8, random));
  check(sum.energy() == before, "evaluate does not change the state");
  const double same = sum.trial(xyz, std::nullopt, {});
  check(same == before, "trial without a change");
  sum.commit();
  check(sum.energy() == before, "commit of a trial without a change");
  std::printf("interface: exceptions and state rules behave as documented\n");
}
}  // namespace

int main()
{
  testConstants();
  testGammaQ();
  testPairKernel();
  testMadelung();
  testIndependentReference();
  testAlphaIndependence();
  testIncremental("triclinic cell (gamma 120)", cellRows(26.0, 26.0, 22.0, 90.0, 90.0, 120.0), 101);
  testIncremental("cubic cell", cellRows(24.0, 24.0, 24.0, 90.0, 90.0, 90.0), 202);
  testInvariance();
  testInterface();
  std::printf("%d of %d checks failed\n", failures, checks);
  return failures == 0 ? 0 : 1;
}
