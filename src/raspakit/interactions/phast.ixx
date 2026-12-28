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

inline double distance(double3 dr)
{
  const double r = std::sqrt(double3::dot(dr, dr));
  if (!(r > 0.0)) throw std::runtime_error("PHAST: coincident polarization sites");
  return r;
}

// At exactly half an orthorhombic box the signs of the off-diagonal tensor
// elements would otherwise depend on the rounding of the CIF coordinates.
// Average over the degenerate images in both the matrix and its strain derivative.
void forDipoleImages(const SimulationBox& box, double3 dr, const auto& visit)
{
  unsigned ties = 0;
  if (box.type == SimulationBox::Type::Rectangular)
  {
    const double lengths[] = {box.cell.ax, box.cell.by, box.cell.cz};
    for (std::size_t k = 0; k < 3; ++k)
      if (std::abs(std::abs(dr[k]) - 0.5 * lengths[k]) < 1e-12 * lengths[k]) ties |= 1u << k;
  }
  if (!ties) return visit(dr, 1.0);
  const double weight = 1.0 / static_cast<double>(1u << std::popcount(ties));
  for (unsigned mask = ties;; mask = (mask - 1) & ties)
  {
    double3 image = dr;
    for (std::size_t k = 0; k < 3; ++k)
      if (mask & (1u << k)) image[k] = -image[k];
    visit(image, weight);
    if (!mask) break;
  }
}

inline void tensorBlock(double* block, std::size_t ld, const SimulationBox& box, double3 dr, double damping)
{
  const Tensor t(distance(dr), damping);
  forDipoleImages(box, dr,
                  [&](double3 image, double weight)
                  {
                    for (std::size_t j = 0; j < 3; ++j)
                      for (std::size_t i = 0; i < 3; ++i)
                        block[i + j * ld] += weight * ((i == j ? t.a : 0.0) + t.b * image[i] * image[j]);
                  });
}

inline std::vector<Atom> trialGuests(std::span<const Atom> guests, std::span<const Atom> added, std::span<const Atom> old)
{
  if (added.size() > 1 || old.size() > 1)
    throw std::invalid_argument("PHAST: expected a single changed guest");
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
