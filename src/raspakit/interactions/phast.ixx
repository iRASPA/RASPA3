module;

export module interactions_phast;

import std;
// (the finite tests off the bits: this module is built with -ffast-math, under which std::isfinite is true of
// everything and a comparison with a value that is not a number may go either way)
import finite_value;
import atom;
import double3;
import double3x3;
import forcefield;
import simulationbox;

namespace PhastDetail
{
// A_ij = a I + b r r^T. The tensor uses every minimum-image pair, including
// framework-framework pairs. Only the permanent charge field is cut off.
//
// With x = damping * r the two damping functions are what is left of the exponential series after its first terms,
//   f2 = 1 - exp(-x) (1 + x + x^2/2)          = exp(-x) sum_{k >= 3} x^k / k!   (x^3/6 for a small x),
//   f3 = 1 - exp(-x) (1 + x + x^2/2 + x^3/6)  = exp(-x) sum_{k >= 4} x^k / k!   (x^4/24),
// and a = f2 / r^3, b = -3 f3 / r^5. Taken as the differences from one they lose a digit for every digit that
// f2 and f3 are below one, and the division by r^3 and r^5 brings what is left up to the size of the result: at
// damping * r = 2e-5 the diagonal was 10 % off and b had the wrong sign, and below 1e-5 there was nothing but
// rounding (a = 0 at 2e-6, 1e8 at 2e-8). Two sites that close have a positive definite tensor, and the one that
// came out was not: its factorization failed, or went through with dipoles that mean nothing. Below x = 2 the
// sums themselves are taken, with the powers of r divided out of them term by term: all of their terms are
// positive and nothing cancels. (At x = 2 the differences are 0.32 and 0.14, less than a digit lost.)
export struct Tensor
{
  double a, b, da, db;

  explicit Tensor(double r, double damping)
  {
    const double x = damping * r;
    const double ex = std::exp(-x);
    const double inv = 1.0 / r;
    if (x < 2.0)
    {
      // s5 = sum_{k >= 5} x^(k - 5) / k!, and from it s4 and s3 of the sums that start one and two terms earlier
      double term = 1.0 / 120.0;
      double s5 = term;
      for (double k = 6.0; k < 60.0; k += 1.0)
      {
        term *= x / k;
        s5 += term;
        if (term <= 1.0e-18 * s5) break;
      }
      const double s4 = 1.0 / 24.0 + x * s5;
      const double s3 = 1.0 / 6.0 + x * s4;
      const double cube = damping * damping * damping;
      a = cube * ex * s3;
      b = -3.0 * cube * damping * ex * s4 * inv;
      da = b * r;
      // -5 b / r - damping exp(-x) x^3 / (2 r^5): 15 s4 - 1/2 with the 5/8 of its first term taken off by hand
      db = cube * damping * ex * (0.125 + 15.0 * x * s5) * inv * inv;
      return;
    }
    const double f2 = 1.0 - ex * (1.0 + x + 0.5 * x * x);
    const double f3 = f2 - ex * x * x * x / 6.0;
    const double inv3 = inv * inv * inv;
    a = f2 * inv3;
    b = -3.0 * f3 * inv3 * inv * inv;
    da = b * r;
    db = -5.0 * b * inv - 0.5 * damping * ex * x * x * x * inv3 * inv * inv;
  }
};

inline constexpr double minSiteSeparationSquared = 1.0e-60;

inline double distance(double3 dr)
{
  const double rr = double3::dot(dr, dr);
  if (!isFiniteValue(rr) || !(rr > minSiteSeparationSquared))
    throw std::runtime_error("PHAST: coincident polarization sites");
  return std::sqrt(rr);
}

// Resolve all Wigner-Seitz minimum-image separations (and average exact boundary ties)
// in both orthorhombic and triclinic/rotated cells. In trial mode coincident sites
// return false so Monte Carlo moves reject the overlap instead of aborting the run.
bool forDipoleImages(const SimulationBox& box, double3 rawDelta, bool trial, const auto& visit)
{
  const auto fail = [&]() -> bool
  {
    if (trial) return false;
    throw std::runtime_error("PHAST: coincident polarization sites");
  };

  if (box.type == SimulationBox::Type::Rectangular && !box.rotated())
  {
    const double3 dr = box.applyPeriodicBoundaryConditions(rawDelta);
    const double rr = double3::dot(dr, dr);
    if (!isFiniteValue(rr) || !(rr > minSiteSeparationSquared)) return fail();
    const double r = std::sqrt(rr);
    unsigned ties = 0;
    const double lengths[] = {box.cell.ax, box.cell.by, box.cell.cz};
    for (std::size_t k = 0; k < 3; ++k)
      if (std::abs(std::abs(dr[k]) - 0.5 * lengths[k]) < 1e-12 * lengths[k]) ties |= 1u << k;
    if (!ties)
    {
      visit(dr, r, 1.0);
      return true;
    }
    const double weight = 1.0 / static_cast<double>(1u << std::popcount(ties));
    for (unsigned mask = ties;; mask = (mask - 1) & ties)
    {
      double3 image = dr;
      for (std::size_t k = 0; k < 3; ++k)
        if (mask & (1u << k)) image[k] = -image[k];
      visit(image, r, weight);
      if (!mask) break;
    }
    return true;
  }

  const double3 wrapped = box.applyPeriodicBoundaryConditions(rawDelta);
  const double rrWrapped = double3::dot(wrapped, wrapped);
  if (!isFiniteValue(rrWrapped)) return fail();
  const double rangeSq = box.minimumImageRangeSquared();
  if (rrWrapped < (1.0 - 1.0e-10) * rangeSq)
  {
    if (!(rrWrapped > minSiteSeparationSquared)) return fail();
    visit(wrapped, std::sqrt(rrWrapped), 1.0);
    return true;
  }

  const double3 widths = box.perpendicularWidths();
  const double length = std::sqrt(rrWrapped);
  // (a width that is not a number, of a cell that has no volume, is no width: the count of a degenerate cell went
  // through the clamp and into the conversion to an integer as it was, which is not defined for it)
  const auto shells = [length](double width)
  {
    if (!isFiniteValue(width) || !(width > 0.0)) return 1;
    const double count = std::ceil(length / width + 0.5);
    return isFiniteValue(count) ? static_cast<int>(std::clamp(count, 1.0, 1.0e3)) : 1;
  };
  const int nx = shells(widths.x), ny = shells(widths.y), nz = shells(widths.z);
  double minRR = rrWrapped;
  for (int ix = -nx; ix <= nx; ++ix)
    for (int iy = -ny; iy <= ny; ++iy)
      for (int iz = -nz; iz <= nz; ++iz)
      {
        if (ix == 0 && iy == 0 && iz == 0) continue;
        const double3 image =
            wrapped + box.cell * double3(static_cast<double>(ix), static_cast<double>(iy), static_cast<double>(iz));
        minRR = std::min(minRR, double3::dot(image, image));
      }
  if (!isFiniteValue(minRR) || !(minRR > minSiteSeparationSquared)) return fail();
  const double minR = std::sqrt(minRR);
  const double tol = 1.0e-12 * minR;

  std::array<double3, 32> stackTies{};
  std::vector<double3> extraTies;
  std::size_t count = 0;
  for (int ix = -nx; ix <= nx; ++ix)
    for (int iy = -ny; iy <= ny; ++iy)
      for (int iz = -nz; iz <= nz; ++iz)
      {
        const double3 image = (ix == 0 && iy == 0 && iz == 0)
                                  ? wrapped
                                  : wrapped + box.cell * double3(static_cast<double>(ix), static_cast<double>(iy),
                                                                 static_cast<double>(iz));
        if (std::abs(std::sqrt(double3::dot(image, image)) - minR) <= tol)
        {
          if (count < stackTies.size())
            stackTies[count] = image;
          else
            extraTies.push_back(image);
          ++count;
        }
      }
  if (count == 0)
  {
    visit(wrapped, minR, 1.0);
    return true;
  }
  const double weight = 1.0 / static_cast<double>(count);
  const std::size_t stackCount = std::min(count, stackTies.size());
  for (std::size_t k = 0; k < stackCount; ++k) visit(stackTies[k], minR, weight);
  for (const double3& image : extraTies) visit(image, minR, weight);
  return true;
}

inline bool shortestSeparation(const SimulationBox& box, double3 rawDelta, bool trial, double3& outDr, double& outR)
{
  if (box.type == SimulationBox::Type::Rectangular && !box.rotated())
  {
    outDr = box.applyPeriodicBoundaryConditions(rawDelta);
    const double rr = double3::dot(outDr, outDr);
    if (!isFiniteValue(rr) || !(rr > minSiteSeparationSquared))
    {
      if (trial) return false;
      throw std::runtime_error("PHAST: coincident polarization sites");
    }
    outR = std::sqrt(rr);
    return true;
  }
  bool captured = false;
  const bool ok = forDipoleImages(box, rawDelta, trial,
                                  [&](double3 image, double r, double)
                                  {
                                    if (!captured)
                                    {
                                      outDr = image;
                                      outR = r;
                                      captured = true;
                                    }
                                  });
  return ok && captured;
}

inline bool tensorBlock(double* block, std::size_t ld, const SimulationBox& box, double3 rawDelta, double damping,
                        bool trial = false)
{
  std::optional<Tensor> t;
  return forDipoleImages(box, rawDelta, trial,
                         [&](double3 image, double r, double weight)
                         {
                           if (!t) t.emplace(r, damping);
                           for (std::size_t j = 0; j < 3; ++j)
                             for (std::size_t i = 0; i < 3; ++i)
                               block[i + j * ld] += weight * ((i == j ? t->a : 0.0) + t->b * image[i] * image[j]);
                         });
}

inline std::vector<Atom> trialGuests(std::span<const Atom> guests, std::span<const Atom> added,
                                     std::span<const Atom> old)
{
  if (added.size() > 1 || old.size() > 1) throw std::invalid_argument("PHAST: expected a single changed guest");
  std::vector<Atom> trial;
  trial.reserve(guests.size() + added.size());
  for (const Atom& a : guests)
    if (old.empty() || &a != old.data()) trial.push_back(a);
  if (trial.size() + old.size() != guests.size())
    throw std::invalid_argument("PHAST: old guest is not part of the supplied configuration");
  trial.insert(trial.end(), added.begin(), added.end());
  return trial;
}
}  // namespace PhastDetail

export namespace Interactions
{
// Raises an error if a requested CUDA backend is missing or cannot initialize.
void requirePHASTGPU();

// The correction replaces the damped C6 energy already included in the ordinary
// pair sums. The reference state is an empty rigid framework and free atoms.
double phastDispersion(const ForceField& ff, const SimulationBox& box, std::span<const Atom> host,
                       std::span<const Atom> guests, double3x3* strain = nullptr);
std::optional<double> phastDispersionDifference(const ForceField& ff, const SimulationBox& box,
                                                std::span<const Atom> host, std::span<const Atom> guests,
                                                std::span<const Atom> added, std::span<const Atom> old,
                                                double currentEnergy);

// Rigid charged framework, neutral monatomic guests. The returned energy excludes
// the empty framework. If requested, strain receives dU/dF at fixed fractional positions.
double phastInduction(const ForceField& ff, const SimulationBox& box, std::span<const Atom> host,
                      std::span<const Atom> guests, double3x3* strain = nullptr);

// A trial outside the positive definite domain is rejected. Old must be a subspan of guests.
std::optional<double> phastInductionDifference(const ForceField& ff, const SimulationBox& box,
                                               std::span<const Atom> host, std::span<const Atom> guests,
                                               std::span<const Atom> added, std::span<const Atom> old,
                                               double currentEnergy);
}  // namespace Interactions
