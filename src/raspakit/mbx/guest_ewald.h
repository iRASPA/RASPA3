#pragma once

// Guest-guest permanent electrostatic energy of rigid MBX monomers in a periodic cell, with an Ewald sum that can
// change one molecule at a time.
//
// The terms follow MBX at commit 0e01b75 (paths below are relative to the MBX src directory):
//   - Pair kernel of two sites of different molecules (potential/electrostatics/fields.cpp,
//     CalcPermanentElecField and CalcPermanentElecField_Optimized):
//       f(r) = erfc(alpha r)/r - exp(-a u^4)/r + a^(1/4) Gamma(3/4) Q(3/4, a u^4)/A,  u = r/A,
//     with a = 0.4 (aCC_), A = (polfac_i polfac_j)^(1/6) and Q the regularized upper incomplete gamma function
//     (potential/electrostatics/electrostatics.cpp, aCC_, g34_, aCC1_4_ and the A > EPS test).
//   - Cut rule: one nearest image by rounding of fractional coordinates, no cell replicas. A pair counts when
//     r^2 < rc^2 (neighbour list, FindMonomersWithinCutoff) and not 1/r < 1/rc (kernel). This is the true nearest
//     image only when rc is below half of each perpendicular cell height. The constructor requires that.
//   - Excluded intramolecular pairs (all pairs of a molecule): -q_i q_j erf(alpha d)/d, same image and cut rule.
//   - Self term: -(alpha/sqrt(pi)) sum_i q_i^2 (electrostatics.cpp, the Ewald self potential).
//   - Reciprocal part: the helPME influence function exp(-pi^2 m^2/alpha^2)/(pi V m^2) written as a direct sum,
//     E = sum over k != 0 of w_k |S(k)|^2, w_k = C (2 pi/V) exp(-k^2/(4 alpha^2))/k^2. The code keeps one vector
//     of each pair +k, -k and uses the weight 2 w_k.
//   - No net-charge term. The constructor requires a neutral molecule.
// The wave vectors follow the automatic rule of RASPA (forcefield.cpp) with the precision eps:
//   tol = sqrt(|ln(eps rc)|), tol1 = sqrt(-ln(eps rc (2 tol alpha)^2)), kmax = 2 alpha tol1, keep |k| < kmax.
//
// The header has no MBX, helPME or RASPA include. It needs C++20.
// Units: lengths in A, charges in e, polarizability factors in A^3, energies in kcal/mol.

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace MBXGuestEwald
{
// MBX constants::COULOMB (tools/constants.h) in kcal A mol^-1 e^-2. MBX computes it from CODATA 2010 values as
// 1.0e-7 * (c0 * e * c0 * e) / 1.0e-10 * Na / 4184.0. The literal is the exact double of that expression
// (0x1.4c104f8b33157p+8).
inline constexpr double coulomb = 332.06371374127542;
// Damping parameter aCC_ of MBX for charge-charge pairs (dimensionless).
inline constexpr double dampingCC = 0.4;
// Default precision of the automatic wave-vector rule (dimensionless).
inline constexpr double defaultPrecision = 1.0e-6;

struct SiteParameters
{
  double charge;  // e
  double polfac;  // A^3
};

struct Settings
{
  std::array<double, 9> box;  // Rows are the lattice vectors a, b, c in A (layout of MBX SetPBC).
  double alpha;               // Ewald screening parameter in 1/A.
  double cutoff;              // Real-space cutoff in A.
  double precision = defaultPrecision;
};

namespace detail
{
inline constexpr double pi = std::numbers::pi;
// Gamma(3/4). MBX uses exp(gammln(0.75)).
inline constexpr double gamma34 = 1.2254167024651776;
// dampingCC^(1/4), equal to std::pow(0.4, 0.25). MBX uses std::pow(aCC_, 0.25).
inline constexpr double dampingCC14 = 0.79527072876705063;
// Shortest distance in A between two sites. A shorter distance means coincident sites.
inline constexpr double minimumDistance = 1.0e-8;
// The code does not evaluate the damping terms when a u^4 is larger than this value. Each term is then below
// exp(-60) = 8.8e-27 times its prefactor, which is less than one unit in the last place of erfc(alpha r)/r for
// alpha r below 3.5.
inline constexpr double dampingLimit = 60.0;
// Largest index range of the wave vectors along one axis.
inline constexpr int maximumIndex = 100000;

// Finite test on the bit pattern. It stays correct with -ffast-math for a value that the code reads from memory
// (cell, settings, sites and coordinates). With -ffinite-math-only (part of -ffast-math), clang marks each double
// argument and each double return value as finite (nofpclass). A reference argument does not get this mark, thus the
// parameter is a reference. A NaN or an infinity in a double argument of gammaQ or pairKernel is undefined behaviour
// in such a build. The test of that argument is then not reliable.
inline bool finite(const double& x) noexcept
{
  return (std::bit_cast<std::uint64_t>(x) & 0x7ff0000000000000ULL) != 0x7ff0000000000000ULL;
}

// x^a exp(-x) / Gamma(a) for a > 0 and x > 0.
inline double gammaPrefactor(double a, double x)
{
  if (x < 700.0 && a < 100.0) return std::exp(-x) * std::pow(x, a) / std::tgamma(a);
  return std::exp(a * std::log(x) - x - std::lgamma(a));
}
}  // namespace detail

// Regularized upper incomplete gamma function Q(a, x) = Gamma(a, x) / Gamma(a) for a > 0 and x >= 0.
// It uses the power series of P = 1 - Q for x < a + 1 and the continued fraction of Q (modified Lentz method)
// for larger x, as MBX potential/electrostatics/gammq.cpp does. Throws std::domain_error for other arguments. With
// -ffinite-math-only, a NaN or an infinite argument is undefined behaviour and the compiler can remove this check.
inline double gammaQ(double a, double x)
{
  if (!detail::finite(a) || !detail::finite(x) || !(a > 0.0) || !(x >= 0.0))
  {
    throw std::domain_error("MBXGuestEwald::gammaQ: the function needs a > 0 and x >= 0");
  }
  if (x == 0.0) return 1.0;
  constexpr double eps = std::numeric_limits<double>::epsilon();
  constexpr int maximumIterations = 100000;
  if (x < a + 1.0)
  {
    double ap = a;
    double term = 1.0 / a;
    double sum = term;
    for (int n = 0; n < maximumIterations; ++n)
    {
      ap += 1.0;
      term *= x / ap;
      sum += term;
      if (term < sum * (0.5 * eps)) return 1.0 - sum * detail::gammaPrefactor(a, x);
    }
    throw std::runtime_error("MBXGuestEwald::gammaQ: the series does not converge");
  }
  constexpr double tiny = std::numeric_limits<double>::min() / eps;
  double b = x + 1.0 - a;
  double c = 1.0 / tiny;
  double d = 1.0 / b;
  double h = d;
  for (int i = 1; i < maximumIterations; ++i)
  {
    const double an = -static_cast<double>(i) * (static_cast<double>(i) - a);
    b += 2.0;
    d = an * d + b;
    if (std::fabs(d) < tiny) d = tiny;
    c = b + an / c;
    if (std::fabs(c) < tiny) c = tiny;
    d = 1.0 / d;
    const double delta = d * c;
    h *= delta;
    if (std::fabs(delta - 1.0) <= eps) return h * detail::gammaPrefactor(a, x);
  }
  throw std::runtime_error("MBXGuestEwald::gammaQ: the continued fraction does not converge");
}

namespace detail
{
// Damping data of one pair of site types.
struct Damping
{
  bool on{false};
  double asqsqi{0.0};  // 1/A^4 in A^-4
  double factor{0.0};  // a^(1/4) Gamma(3/4) / A in 1/A
};

// MBX damps a pair when polfac_i polfac_j > DBL_EPSILON. Else it sets 1/A = 1e50, which removes the damping terms.
inline Damping damping(double polfacI, double polfacJ)
{
  const double product = polfacI * polfacJ;
  if (!(product > std::numeric_limits<double>::epsilon())) return {};
  const double ai = 1.0 / std::pow(product, 1.0 / 6.0);
  return {true, ai * ai * ai * ai, dampingCC14 * ai * gamma34};
}

// Kernel f(r) in 1/A of two sites of different molecules. The input is the squared nearest-image distance r2 in
// A^2. The caller applies the test r2 < rc^2 first. This function applies the test of the MBX kernel.
inline double kernel(double r2, const Damping& d, double alpha, double inverseCutoff)
{
  if (r2 < minimumDistance * minimumDistance)
  {
    throw std::domain_error("MBXGuestEwald: two sites are closer than 1e-8 A");
  }
  const double r = std::sqrt(r2);
  const double rinv = 1.0 / r;
  if (rinv < inverseCutoff) return 0.0;
  const double screened = std::erfc(alpha * r) * rinv;
  if (!d.on) return screened;
  const double x = dampingCC * r2 * r2 * d.asqsqi;
  if (!(x < dampingLimit)) return screened;
  return (screened - std::exp(-x) * rinv) + d.factor * gammaQ(0.75, x);
}

// Lattice data. The box rows are the lattice vectors. The inverse has the layout of MBX InvertUnitCell, so the
// fractional coordinate along a is inverse[0] x + inverse[3] y + inverse[6] z.
struct Cell
{
  std::array<double, 9> box{};
  std::array<double, 9> inverse{};
  double volume{};                 // A^3
  std::array<double, 3> length{};  // |a|, |b|, |c| in A
  std::array<double, 3> height{};  // perpendicular heights in A

  explicit Cell(const std::array<double, 9>& rows) : box(rows)
  {
    for (double value : box)
    {
      if (!finite(value)) throw std::invalid_argument("MBXGuestEwald: the cell has a value that is not finite");
    }
    const double determinant = box[0] * (box[4] * box[8] - box[7] * box[5]) -
                               box[1] * (box[3] * box[8] - box[5] * box[6]) +
                               box[2] * (box[3] * box[7] - box[4] * box[6]);
    if (!(determinant > 0.0))
    {
      throw std::invalid_argument("MBXGuestEwald: the cell vectors are not right-handed or the volume is zero");
    }
    volume = determinant;
    const double determinantInverse = 1.0 / determinant;
    inverse[0] = (box[4] * box[8] - box[7] * box[5]) * determinantInverse;
    inverse[1] = (box[2] * box[7] - box[1] * box[8]) * determinantInverse;
    inverse[2] = (box[1] * box[5] - box[2] * box[4]) * determinantInverse;
    inverse[3] = (box[5] * box[6] - box[3] * box[8]) * determinantInverse;
    inverse[4] = (box[0] * box[8] - box[2] * box[6]) * determinantInverse;
    inverse[5] = (box[3] * box[2] - box[0] * box[5]) * determinantInverse;
    inverse[6] = (box[3] * box[7] - box[6] * box[4]) * determinantInverse;
    inverse[7] = (box[6] * box[1] - box[0] * box[7]) * determinantInverse;
    inverse[8] = (box[0] * box[4] - box[3] * box[1]) * determinantInverse;
    for (int i = 0; i < 3; ++i)
    {
      const double* v = box.data() + 3 * i;
      length[i] = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
      // The reciprocal vector of axis i is column i of the inverse. The height is 1 / |reciprocal vector|.
      const double x = inverse[i], y = inverse[3 + i], z = inverse[6 + i];
      height[i] = 1.0 / std::sqrt(x * x + y * y + z * z);
    }
  }

  // Squared distance in A^2 of the nearest image of ri - rj, with the operations of MBX.
  double nearestImageR2(const double* ri, const double* rj) const
  {
    const double dx = ri[0] - rj[0];
    const double dy = ri[1] - rj[1];
    const double dz = ri[2] - rj[2];
    double fa = inverse[0] * dx + inverse[3] * dy + inverse[6] * dz;
    double fb = inverse[1] * dx + inverse[4] * dy + inverse[7] * dz;
    double fc = inverse[2] * dx + inverse[5] * dy + inverse[8] * dz;
    fa -= std::floor(fa + 0.5);
    fb -= std::floor(fb + 0.5);
    fc -= std::floor(fc + 0.5);
    const double x = box[0] * fa + box[3] * fb + box[6] * fc;
    const double y = box[1] * fa + box[4] * fb + box[7] * fc;
    const double z = box[2] * fa + box[5] * fb + box[8] * fc;
    return x * x + y * y + z * z;
  }

  // Fractional coordinates of r, put in [0, 1).
  void fractional(const double* r, double* s) const
  {
    for (int i = 0; i < 3; ++i)
    {
      const double value = inverse[i] * r[0] + inverse[3 + i] * r[1] + inverse[6 + i] * r[2];
      s[i] = value - std::floor(value);
    }
  }
};
}  // namespace detail

// Pair kernel f(r) in 1/A of two sites of different molecules at the nearest-image distance r in A (see the top of
// this file). Returns 0 when the MBX cut rule removes the pair. Throws std::domain_error for r < 1e-8 A and
// std::invalid_argument for alpha <= 0, cutoff <= 0 or a negative polarizability factor. With -ffinite-math-only, a
// NaN or an infinite argument is undefined behaviour and the compiler can remove these checks.
inline double pairKernel(double r, double polfacI, double polfacJ, double alpha, double cutoff)
{
  if (!detail::finite(r) || !(r >= detail::minimumDistance))
  {
    throw std::domain_error("MBXGuestEwald::pairKernel: the distance is below 1e-8 A or not finite");
  }
  if (!detail::finite(alpha) || !(alpha > 0.0) || !detail::finite(cutoff) || !(cutoff > 0.0) ||
      !detail::finite(polfacI) || !(polfacI >= 0.0) || !detail::finite(polfacJ) || !(polfacJ >= 0.0))
  {
    throw std::invalid_argument("MBXGuestEwald::pairKernel: the parameters are not valid");
  }
  const double r2 = r * r;
  if (!(r2 < cutoff * cutoff)) return 0.0;
  return detail::kernel(r2, detail::damping(polfacI, polfacJ), alpha, 1.0 / cutoff);
}

// Guest-guest permanent energy E_gg of n identical rigid molecules (see the top of this file) with a current state
// and at most one trial state. A state holds the structure factor S(k) of all guest sites and the energy parts.
class Sum
{
 public:
  // Energy parts in kcal/mol. The constant part is the self term plus the intramolecular exclusion term.
  struct Parts
  {
    double reciprocal{}, real{}, constant{};
  };

  // Throws std::invalid_argument for: alpha <= 0, cutoff <= 0, precision not in (0, 1), a precision that gives no
  // wave-vector cutoff, a cell that is not right-handed, a perpendicular cell height <= 2 cutoff, an empty molecule,
  // a site value that is not finite, a negative polarizability factor or |net charge| > 1e-12 e.
  Sum(const Settings& settings, std::vector<SiteParameters> molecule)
      : cell_(settings.box), alpha_(settings.alpha), cutoff_(settings.cutoff), precision_(settings.precision)
  {
    if (!detail::finite(alpha_) || !(alpha_ > 0.0))
    {
      throw std::invalid_argument("MBXGuestEwald::Sum: alpha must be larger than zero");
    }
    if (!detail::finite(cutoff_) || !(cutoff_ > 0.0))
    {
      throw std::invalid_argument("MBXGuestEwald::Sum: the cutoff must be larger than zero");
    }
    if (!detail::finite(precision_) || !(precision_ > 0.0) || !(precision_ < 1.0))
    {
      throw std::invalid_argument("MBXGuestEwald::Sum: the precision must be in (0, 1)");
    }
    for (double h : cell_.height)
    {
      if (!(h > 2.0 * cutoff_))
      {
        throw std::invalid_argument("MBXGuestEwald::Sum: a perpendicular cell height is not larger than two times "
                                    "the cutoff");
      }
    }
    if (molecule.empty()) throw std::invalid_argument("MBXGuestEwald::Sum: the molecule has no sites");
    double netCharge = 0.0;
    double sumSquares = 0.0;
    for (const SiteParameters& site : molecule)
    {
      if (!detail::finite(site.charge) || !detail::finite(site.polfac) || !(site.polfac >= 0.0))
      {
        throw std::invalid_argument("MBXGuestEwald::Sum: a site has a charge or polarizability factor that is not "
                                    "valid");
      }
      netCharge += site.charge;
      sumSquares += site.charge * site.charge;
    }
    if (!(std::fabs(netCharge) <= 1.0e-12))
    {
      throw std::invalid_argument("MBXGuestEwald::Sum: the molecule is not neutral");
    }
    sites_ = molecule.size();
    charge_.resize(sites_);
    damping_.resize(sites_ * sites_);
    for (std::size_t i = 0; i < sites_; ++i)
    {
      charge_[i] = molecule[i].charge;
      for (std::size_t j = 0; j < sites_; ++j)
      {
        damping_[i * sites_ + j] = detail::damping(molecule[i].polfac, molecule[j].polfac);
      }
    }
    molecule_ = std::move(molecule);
    cutoff2_ = cutoff_ * cutoff_;
    inverseCutoff_ = 1.0 / cutoff_;
    halfHeight_ = 0.5 * std::min({cell_.height[0], cell_.height[1], cell_.height[2]});
    selfConstant_ = -coulomb * alpha_ / std::sqrt(detail::pi) * sumSquares;
    buildWaveVectors();
  }

  std::size_t sitesPerMolecule() const { return sites_; }
  std::size_t numberOfWaveVectors() const { return weight_.size(); }

  // Absolute E_gg in kcal/mol of the coordinates xyz (3 * sitesPerMolecule * n values in A, molecules contiguous,
  // sites in molecule order). The state does not change.
  double evaluate(std::span<const double> xyz) const
  {
    Workspace workspace;
    return total(full(xyz, nullptr, workspace));
  }

  // Absolute E_gg in kcal/mol. The configuration xyz becomes the current state. The function discards a trial.
  double rebuild(std::span<const double> xyz)
  {
    hasState_ = false;
    hasTrial_ = false;
    current_.resize(weight_.size());
    pending_.resize(weight_.size());
    currentParts_ = full(xyz, current_.data(), workspace_);
    currentMolecules_ = xyz.size() / (3 * sites_);
    hasState_ = true;
    return total(currentParts_);
  }

  // Precondition: xyz holds the configuration of the current state (any molecule order). Returns the absolute E_gg
  // in kcal/mol of the configuration with the molecule 'removed' (index in xyz) taken out and the molecule 'added'
  // (3 * sitesPerMolecule coordinates in A, or empty) put in. The result becomes the trial state. The current state
  // does not change. A new call replaces the trial state.
  double trial(std::span<const double> xyz, std::optional<std::size_t> removed, std::span<const double> added)
  {
    if (!hasState_) throw std::logic_error("MBXGuestEwald::Sum::trial: there is no current state");
    hasTrial_ = false;
    const std::size_t molecules = moleculeCount(xyz);
    if (molecules != currentMolecules_)
    {
      throw std::invalid_argument("MBXGuestEwald::Sum::trial: the number of molecules is not that of the current "
                                  "state");
    }
    if (removed && *removed >= molecules)
    {
      throw std::out_of_range("MBXGuestEwald::Sum::trial: the removed molecule is not in the configuration");
    }
    const std::size_t stride = 3 * sites_;
    if (!added.empty())
    {
      if (added.size() != stride)
      {
        throw std::invalid_argument("MBXGuestEwald::Sum::trial: the added molecule has the wrong number of values");
      }
      for (double value : added)
      {
        if (!detail::finite(value))
        {
          throw std::invalid_argument("MBXGuestEwald::Sum::trial: a coordinate is not finite");
        }
      }
    }
    const std::size_t skip = removed ? *removed : molecules;
    const double* removedSites = removed ? xyz.data() + stride * *removed : nullptr;

    // Real space: the removed and the added sites with all other sites, never with each other. Constant part.
    const double* addedSites = added.empty() ? nullptr : added.data();
    double realRemoved = 0.0;
    double realAdded = 0.0;
    double constantChange = 0.0;
    if (removedSites || addedSites)
    {
      const double radiusRemoved = removedSites ? moleculeRadius(removedSites) : 0.0;
      const double radiusAdded = addedSites ? moleculeRadius(addedSites) : 0.0;
      for (std::size_t m = 0; m < molecules; ++m)
      {
        if (m == skip) continue;
        const double* other = xyz.data() + stride * m;
        const double radius = moleculeRadius(other);
        if (removedSites && mayInteract(removedSites, radiusRemoved, other, radius))
        {
          realRemoved += pairSum(removedSites, other);
        }
        if (addedSites && mayInteract(addedSites, radiusAdded, other, radius))
        {
          realAdded += pairSum(addedSites, other);
        }
      }
    }
    if (removedSites) constantChange -= moleculeConstant(removedSites);
    if (addedSites) constantChange += moleculeConstant(addedSites);

    // Reciprocal part: dS = s_added - s_removed and dE = sum 2 w_k [2 Re(conj(S) dS) + |dS|^2].
    std::size_t n = 0;
    workspace_.fractional.resize(6 * sites_);
    workspace_.charge.resize(2 * sites_);
    if (removedSites)
    {
      // (a site without charge has no term in the structure factor)
      for (std::size_t i = 0; i < sites_; ++i)
      {
        if (charge_[i] == 0.0) continue;
        cell_.fractional(removedSites + 3 * i, workspace_.fractional.data() + 3 * n);
        workspace_.charge[n++] = -charge_[i];
      }
    }
    if (addedSites)
    {
      for (std::size_t i = 0; i < sites_; ++i)
      {
        if (charge_[i] == 0.0) continue;
        cell_.fractional(addedSites + 3 * i, workspace_.fractional.data() + 3 * n);
        workspace_.charge[n++] = charge_[i];
      }
    }
    double reciprocalChange = 0.0;
    const std::complex<double>* stored = current_.data();
    std::complex<double>* next = pending_.data();
    const double* weight = weight_.data();
    forEachWaveVector(workspace_, n,
                      [&](std::size_t v, double re, double im)
                      {
                        const double sr = stored[v].real();
                        const double si = stored[v].imag();
                        reciprocalChange += weight[v] * (2.0 * (sr * re + si * im) + (re * re + im * im));
                        next[v] = std::complex<double>(sr + re, si + im);
                      });

    pendingParts_.reciprocal = currentParts_.reciprocal + reciprocalChange;
    pendingParts_.real = currentParts_.real + coulomb * (realAdded - realRemoved);
    pendingParts_.constant = currentParts_.constant + constantChange;
    pendingMolecules_ = molecules - (removed ? 1 : 0) + (addedSites ? 1 : 0);
    if (pendingMolecules_ == 0)
    {
      // the empty cell: zero, and not what rounding left of the last molecule
      pendingParts_ = Parts{};
      std::fill(pending_.begin(), pending_.end(), std::complex<double>{});
    }
    hasTrial_ = true;
    return total(pendingParts_);
  }

  // The trial state becomes the current state. Throws std::logic_error when there is no trial state.
  void commit()
  {
    if (!hasTrial_) throw std::logic_error("MBXGuestEwald::Sum::commit: there is no trial state");
    std::swap(current_, pending_);
    currentParts_ = pendingParts_;
    currentMolecules_ = pendingMolecules_;
    hasTrial_ = false;
  }

  void discardTrial() { hasTrial_ = false; }
  bool hasState() const { return hasState_; }
  bool hasTrial() const { return hasTrial_; }

  // Energy in kcal/mol of the current state. Throws std::logic_error when there is no current state.
  double energy() const { return total(parts()); }
  Parts parts() const
  {
    if (!hasState_) throw std::logic_error("MBXGuestEwald::Sum: there is no current state");
    return currentParts_;
  }

 private:
  // Wave vectors of one (h, k) pair with l = lFirst ... lLast, stored from 'offset' on.
  struct Row
  {
    int h, k, lFirst, lLast;
    std::size_t offset;
  };

  // Scratch arrays. Tables have the layout [m * n + i] for site i and index m >= 0.
  struct Workspace
  {
    std::vector<double> fractional;  // 3 n, in [0, 1)
    std::vector<double> charge;      // n, in e
    std::vector<double> hRe, hIm, kRe, kIm, lRe, lIm;
    std::vector<double> xRe, xIm;  // q_i exp(i 2 pi (h s_a + k s_b)) for one row
    std::vector<double> part;      // four sums per |l|
  };

  // The energy of a state is one sum of its three parts, in one order: the energy that a trial returns is the one
  // that energy() gives after its commit, to the bit. Inlined into trial(), a compiler that may reassociate (RASPA
  // is built with -ffast-math) adds the changes and the parts in another order, and a trial that changes nothing
  // then differs from the energy of the state in its last bit.
#if defined(_MSC_VER) && !defined(__clang__)
  __declspec(noinline)
#else
  __attribute__((noinline))
#endif
  static double total(const Parts& p) { return (p.reciprocal + p.real) + p.constant; }

  std::size_t moleculeCount(std::span<const double> xyz) const
  {
    const std::size_t stride = 3 * sites_;
    if (xyz.size() % stride != 0)
    {
      throw std::invalid_argument("MBXGuestEwald::Sum: the number of coordinates is not a multiple of 3 times the "
                                  "sites per molecule");
    }
    for (double value : xyz)
    {
      if (!detail::finite(value)) throw std::invalid_argument("MBXGuestEwald::Sum: a coordinate is not finite");
    }
    return xyz.size() / stride;
  }

  void buildWaveVectors()
  {
    // (the rule is for a precision times cutoff below one: above it the logarithm changes sign and the absolute
    // value gave a wave-vector range without meaning)
    if (!(precision_ * cutoff_ < 1.0))
    {
      throw std::invalid_argument("MBXGuestEwald::Sum: the precision gives no wave-vector cutoff for this alpha and "
                                  "cutoff");
    }
    const double tol = std::sqrt(-std::log(precision_ * cutoff_));
    const double argument = precision_ * cutoff_ * (2.0 * tol * alpha_) * (2.0 * tol * alpha_);
    if (!(argument < 1.0))
    {
      throw std::invalid_argument("MBXGuestEwald::Sum: the precision gives no wave-vector cutoff for this alpha and "
                                  "cutoff");
    }
    const double tol1 = std::sqrt(-std::log(argument));
    const double kmax = 2.0 * alpha_ * tol1;
    const double kmax2 = kmax * kmax;
    std::array<int, 3> maximum{};
    for (int i = 0; i < 3; ++i)
    {
      const double bound = std::floor(kmax * cell_.length[i] / (2.0 * detail::pi));
      if (!(bound <= static_cast<double>(detail::maximumIndex)))
      {
        throw std::invalid_argument("MBXGuestEwald::Sum: the wave-vector range is too large");
      }
      maximum[i] = static_cast<int>(bound);
    }
    maxH_ = maximum[0];
    maxK_ = maximum[1];
    maxL_ = maximum[2];
    const std::array<double, 9>& inv = cell_.inverse;
    const double twoPi = 2.0 * detail::pi;
    const double prefactor = 2.0 * coulomb * twoPi / cell_.volume;
    const double inverseFourAlpha2 = 1.0 / (4.0 * alpha_ * alpha_);
    for (int h = 0; h <= maxH_; ++h)
    {
      for (int k = (h == 0 ? 0 : -maxK_); k <= maxK_; ++k)
      {
        const double bx = twoPi * (h * inv[0] + k * inv[1]);
        const double by = twoPi * (h * inv[3] + k * inv[4]);
        const double bz = twoPi * (h * inv[6] + k * inv[7]);
        bool open = false;
        for (int l = -maxL_; l <= maxL_; ++l)
        {
          if (h == 0 && k == 0 && l <= 0) continue;
          const double x = bx + twoPi * l * inv[2];
          const double y = by + twoPi * l * inv[5];
          const double z = bz + twoPi * l * inv[8];
          const double k2 = x * x + y * y + z * z;
          if (!(k2 < kmax2))
          {
            open = false;
            continue;
          }
          if (!open)
          {
            rows_.push_back(Row{h, k, l, l, weight_.size()});
            open = true;
          }
          rows_.back().lLast = l;
          weight_.push_back(prefactor * std::exp(-k2 * inverseFourAlpha2) / k2);
        }
      }
    }
  }

  // exp(i 2 pi m s) for m = 0 ... maximum and the n sites, by recursion from m = 1.
  static void phaseTable(const std::vector<double>& fractional, std::size_t n, int axis, int maximum,
                         std::vector<double>& re, std::vector<double>& im)
  {
    const std::size_t size = static_cast<std::size_t>(maximum + 1) * n;
    if (re.size() < size) re.resize(size);
    if (im.size() < size) im.resize(size);
    for (std::size_t i = 0; i < n; ++i)
    {
      re[i] = 1.0;
      im[i] = 0.0;
    }
    if (maximum < 1) return;
    for (std::size_t i = 0; i < n; ++i)
    {
      const double angle = 2.0 * detail::pi * fractional[3 * i + static_cast<std::size_t>(axis)];
      re[n + i] = std::cos(angle);
      im[n + i] = std::sin(angle);
    }
    for (int m = 2; m <= maximum; ++m)
    {
      const double* previousRe = re.data() + static_cast<std::size_t>(m - 1) * n;
      const double* previousIm = im.data() + static_cast<std::size_t>(m - 1) * n;
      double* nextRe = re.data() + static_cast<std::size_t>(m) * n;
      double* nextIm = im.data() + static_cast<std::size_t>(m) * n;
      for (std::size_t i = 0; i < n; ++i)
      {
        nextRe[i] = previousRe[i] * re[n + i] - previousIm[i] * im[n + i];
        nextIm[i] = previousRe[i] * im[n + i] + previousIm[i] * re[n + i];
      }
    }
  }

  // Calls visit(v, Re, Im) with sum_i q_i exp(i k_v . r_i) for every stored wave vector v in list order. The
  // workspace holds the wrapped fractional coordinates and the charges of n sites.
  template <class Visit>
  void forEachWaveVector(Workspace& ws, std::size_t n, Visit&& visit) const
  {
    phaseTable(ws.fractional, n, 0, maxH_, ws.hRe, ws.hIm);
    phaseTable(ws.fractional, n, 1, maxK_, ws.kRe, ws.kIm);
    phaseTable(ws.fractional, n, 2, maxL_, ws.lRe, ws.lIm);
    if (ws.xRe.size() < n) ws.xRe.resize(n);
    if (ws.xIm.size() < n) ws.xIm.resize(n);
    const std::size_t partSize = 4 * static_cast<std::size_t>(maxL_ + 1);
    if (ws.part.size() < partSize) ws.part.resize(partSize);
    const double* q = ws.charge.data();
    double* xr = ws.xRe.data();
    double* xi = ws.xIm.data();
    double* part = ws.part.data();
    for (const Row& row : rows_)
    {
      // x_i = q_i exp(i 2 pi h s_a) exp(i 2 pi k s_b); a negative k uses the complex conjugate.
      const double* hr = ws.hRe.data() + static_cast<std::size_t>(row.h) * n;
      const double* hi = ws.hIm.data() + static_cast<std::size_t>(row.h) * n;
      const std::size_t kIndex = static_cast<std::size_t>(row.k < 0 ? -row.k : row.k);
      const double* kr = ws.kRe.data() + kIndex * n;
      const double* ki = ws.kIm.data() + kIndex * n;
      const double sign = row.k < 0 ? -1.0 : 1.0;
      for (std::size_t i = 0; i < n; ++i)
      {
        const double br = kr[i];
        const double bi = sign * ki[i];
        xr[i] = q[i] * (hr[i] * br - hi[i] * bi);
        xi[i] = q[i] * (hr[i] * bi + hi[i] * br);
      }
      // Four sums per |l| serve both signs of l.
      int mFirst, mLast;
      if (row.lFirst >= 0)
      {
        mFirst = row.lFirst;
        mLast = row.lLast;
      }
      else if (row.lLast <= 0)
      {
        mFirst = -row.lLast;
        mLast = -row.lFirst;
      }
      else
      {
        mFirst = 0;
        mLast = std::max(-row.lFirst, row.lLast);
      }
      for (int m = mFirst; m <= mLast; ++m)
      {
        const double* lr = ws.lRe.data() + static_cast<std::size_t>(m) * n;
        const double* li = ws.lIm.data() + static_cast<std::size_t>(m) * n;
        double a = 0.0, b = 0.0, c = 0.0, d = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
          a += xr[i] * lr[i];
          b += xi[i] * li[i];
          c += xr[i] * li[i];
          d += xi[i] * lr[i];
        }
        double* p = part + 4 * m;
        p[0] = a;
        p[1] = b;
        p[2] = c;
        p[3] = d;
      }
      std::size_t v = row.offset;
      int l = row.lFirst;
      for (; l < 0 && l <= row.lLast; ++l, ++v)
      {
        const double* p = part + 4 * (-l);
        visit(v, p[0] + p[1], p[3] - p[2]);
      }
      for (; l <= row.lLast; ++l, ++v)
      {
        const double* p = part + 4 * l;
        visit(v, p[0] - p[1], p[2] + p[3]);
      }
    }
  }

  // Largest nearest-image distance in A of a site of the molecule from its first site.
  double moleculeRadius(const double* sites) const
  {
    double largest = 0.0;
    for (std::size_t i = 1; i < sites_; ++i) largest = std::max(largest, cell_.nearestImageR2(sites + 3 * i, sites));
    return std::sqrt(largest);
  }

  // False only when no site pair of the two molecules can be within the cutoff. The rounded image of the first
  // sites has the length d0. Every other image has a fractional component of at least 1/2 and is at least half of
  // the smallest height away. So the true nearest distance of the first sites is at least min(d0, h_min/2), and a
  // site pair is at least that distance minus the two radii apart. A margin of 1e-6 A covers the rounding.
  bool mayInteract(const double* first, double firstRadius, const double* second, double secondRadius) const
  {
    const double reach = cutoff_ + firstRadius + secondRadius + 1.0e-6;
    if (!(halfHeight_ > reach)) return true;
    return !(cell_.nearestImageR2(first, second) > reach * reach);
  }

  // Sum in e^2/A of q_i q_j f(r_ij) over all site pairs of two different molecules.
  double pairSum(const double* first, const double* second) const
  {
    double sum = 0.0;
    for (std::size_t i = 0; i < sites_; ++i)
    {
      for (std::size_t j = 0; j < sites_; ++j)
      {
        const double r2 = cell_.nearestImageR2(first + 3 * i, second + 3 * j);
        if (r2 < cutoff2_)
        {
          // A site without charge (the oxygen of MB-pol water) has no term in the sum: its kernel (erfc, exp and
          // the incomplete gamma function) is not evaluated. The refusal of the kernel stays.
          const double product = charge_[i] * charge_[j];
          if (product == 0.0)
          {
            if (r2 < detail::minimumDistance * detail::minimumDistance)
            {
              throw std::domain_error("MBXGuestEwald: two sites are closer than 1e-8 A");
            }
            continue;
          }
          sum += product * detail::kernel(r2, damping_[i * sites_ + j], alpha_, inverseCutoff_);
        }
      }
    }
    return sum;
  }

  // Self term plus intramolecular exclusion term in kcal/mol of one molecule at 'sites'.
  double moleculeConstant(const double* sites) const
  {
    double intra = 0.0;
    for (std::size_t i = 0; i + 1 < sites_; ++i)
    {
      for (std::size_t j = i + 1; j < sites_; ++j)
      {
        const double r2 = cell_.nearestImageR2(sites + 3 * i, sites + 3 * j);
        if (r2 < detail::minimumDistance * detail::minimumDistance)
        {
          throw std::domain_error("MBXGuestEwald: two sites of one molecule are closer than 1e-8 A");
        }
        const double r = std::sqrt(r2);
        const double rinv = 1.0 / r;
        if (!(rinv < inverseCutoff_)) intra += charge_[i] * charge_[j] * std::erf(alpha_ * r) * rinv;
      }
    }
    return selfConstant_ - coulomb * intra;
  }

  // All parts from the coordinates. Writes S(k) to 'structureFactor' when it is not null.
  Parts full(std::span<const double> xyz, std::complex<double>* structureFactor, Workspace& ws) const
  {
    const std::size_t molecules = moleculeCount(xyz);
    const std::size_t stride = 3 * sites_;
    Parts parts;

    std::vector<double> radius(molecules);
    for (std::size_t m = 0; m < molecules; ++m) radius[m] = moleculeRadius(xyz.data() + stride * m);
    double real = 0.0;
    for (std::size_t m1 = 0; m1 + 1 < molecules; ++m1)
    {
      const double* p1 = xyz.data() + stride * m1;
      for (std::size_t m2 = m1 + 1; m2 < molecules; ++m2)
      {
        const double* p2 = xyz.data() + stride * m2;
        if (mayInteract(p1, radius[m1], p2, radius[m2])) real += pairSum(p1, p2);
      }
    }
    parts.real = coulomb * real;

    double constant = 0.0;
    for (std::size_t m = 0; m < molecules; ++m) constant += moleculeConstant(xyz.data() + stride * m);
    parts.constant = constant;

    // The sites with a charge: the others have no term in the structure factor.
    const std::size_t all = molecules * sites_;
    ws.fractional.resize(3 * all);
    ws.charge.resize(all);
    std::size_t n = 0;
    for (std::size_t s = 0; s < all; ++s)
    {
      const double charge = charge_[s % sites_];
      if (charge == 0.0) continue;
      cell_.fractional(xyz.data() + 3 * s, ws.fractional.data() + 3 * n);
      ws.charge[n++] = charge;
    }
    double reciprocal = 0.0;
    const double* weight = weight_.data();
    forEachWaveVector(ws, n,
                      [&](std::size_t v, double re, double im)
                      {
                        reciprocal += weight[v] * (re * re + im * im);
                        if (structureFactor) structureFactor[v] = std::complex<double>(re, im);
                      });
    parts.reciprocal = reciprocal;
    return parts;
  }

  detail::Cell cell_;
  double alpha_{};
  double cutoff_{};
  double precision_{};
  double cutoff2_{};
  double inverseCutoff_{};
  double halfHeight_{};    // half of the smallest perpendicular height in A
  double selfConstant_{};  // kcal/mol per molecule
  std::size_t sites_{};
  std::vector<SiteParameters> molecule_;
  std::vector<double> charge_;
  std::vector<detail::Damping> damping_;  // sites x sites

  int maxH_{}, maxK_{}, maxL_{};
  std::vector<Row> rows_;
  std::vector<double> weight_;  // 2 w_k in kcal/mol/e^2, one per stored wave vector

  bool hasState_{false};
  bool hasTrial_{false};
  std::vector<std::complex<double>> current_;
  std::vector<std::complex<double>> pending_;
  Parts currentParts_{};
  Parts pendingParts_{};
  std::size_t currentMolecules_{};
  std::size_t pendingMolecules_{};
  Workspace workspace_;
};
}  // namespace MBXGuestEwald
