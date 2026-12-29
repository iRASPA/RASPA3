module;

export module interactions_phast;

import std;
import atom;
import double3;
import double3x3;
import forcefield;
import simulationbox;

namespace PhastDetail
{
// A_ij = a I + b r r^T. The tensor uses every minimum-image pair, including
// framework-framework pairs. Only the permanent charge field is cut off.
struct Tensor
{
  double a, b, da, db;

  explicit Tensor(double r, double damping)
  {
    const double x = damping * r;
    const double ex = std::exp(-x);
    const double f2 = 1.0 - ex * (1.0 + x + 0.5 * x * x);
    const double f3 = f2 - ex * x * x * x / 6.0;
    const double inv = 1.0 / r;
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
  if (!(rr > minSiteSeparationSquared) || !std::isfinite(rr))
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
    if (!(rr > minSiteSeparationSquared) || !std::isfinite(rr)) return fail();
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
  if (!std::isfinite(rrWrapped)) return fail();
  const double rangeSq = box.minimumImageRangeSquared();
  if (rrWrapped < (1.0 - 1.0e-10) * rangeSq)
  {
    if (!(rrWrapped > minSiteSeparationSquared)) return fail();
    visit(wrapped, std::sqrt(rrWrapped), 1.0);
    return true;
  }

  const double3 widths = box.perpendicularWidths();
  const double length = std::sqrt(rrWrapped);
  const auto shells = [length](double width)
  {
    const double count = (width > 0.0) ? std::ceil(length / width + 0.5) : 1.0;
    return std::isfinite(count) ? static_cast<int>(std::clamp(count, 1.0, 1.0e3)) : 1;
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
  if (!(minRR > minSiteSeparationSquared) || !std::isfinite(minRR)) return fail();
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
    if (!(rr > minSiteSeparationSquared) || !std::isfinite(rr))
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
