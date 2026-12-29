module;

#ifdef RASPA_PHAST_CUDA
#include "cuda/phast_cuda.h"
#endif

module interactions_phast;

import std;
import atom;
import double3;
import double3x3;
import finite_value;
import forcefield;
import interactions_pair_kernel;
import simulationbox;
import units;

namespace
{
#ifdef BLAS_ILP64
using BlasInt = long long;
#else
using BlasInt = int;
#endif

extern "C"
{
  void dpotrf_(const char*, const BlasInt*, double*, const BlasInt*, BlasInt*);
  void dtrsm_(const char*, const char*, const char*, const char*, const BlasInt*, const BlasInt*, const double*,
              const double*, const BlasInt*, double*, const BlasInt*);
  void dsyrk_(const char*, const char*, const BlasInt*, const BlasInt*, const double*, const double*, const BlasInt*,
              const double*, double*, const BlasInt*);
}

// MPMC exponential Thole tensor and shifted Wolf charge field (HKUST-1 tutorial).
// Positions in A, alpha in A^3, charges in e. All matrices are column-major.
constexpr double damping = 2.1304;
constexpr double wolf = 0.13;
constexpr double one = 1.0;
constexpr double minusOne = -1.0;
constexpr double twoAlpha = 2.0 * wolf * std::numbers::inv_sqrtpi;

struct Site
{
  double3 position;
  double alpha;
  double charge;
  bool operator==(const Site&) const = default;
};

double wolfField(double r) { return (std::erfc(wolf * r) / r + twoAlpha * std::exp(-wolf * wolf * r * r)) / r; }

using namespace PhastDetail;

BlasInt dimension(std::size_t n)
{
  if (n > std::numeric_limits<BlasInt>::max() / 3 || (n && n > std::vector<double>().max_size() / 9 / n))
    throw std::length_error("PHAST: polarization matrix too large");
  return static_cast<BlasInt>(3 * n);
}

bool diagonalBlock(const SimulationBox& box, const std::vector<Site>& sites, bool trial, std::vector<double>& a)
{
  const auto n = static_cast<std::size_t>(dimension(sites.size()));
  a.assign(n * n, 0.0);
  for (std::size_t i = 0; i < sites.size(); ++i)
  {
    for (std::size_t k = 3 * i; k < 3 * i + 3; ++k) a[k * (n + 1)] = 1.0 / sites[i].alpha;
    for (std::size_t j = 0; j < i; ++j)
    {
      if (!tensorBlock(a.data() + 3 * (i + j * n), n, box, sites[i].position - sites[j].position, damping, trial))
        return false;
    }
  }
  return std::ranges::all_of(a, isFiniteValue);
}

bool factor(BlasInt n, std::vector<double>& a)
{
  BlasInt info = 0;
  dpotrf_("L", &n, a.data(), &n, &info);
  if (info < 0) throw std::runtime_error("PHAST: invalid Cholesky arguments");
  return info == 0;
}

void solve(const std::vector<double>& l, BlasInt n, double* b, BlasInt cols, const char* transpose)
{
  dtrsm_("L", "L", transpose, "N", &n, &cols, &one, l.data(), &n, b, &n);
}

// Eliminate the rigid host exactly. For A_HH = L L^T, each guest stores the three
// columns of W = L^-1 A_HG. A move changes only one of these blocks. Cache keys
// include all static inputs, never atom addresses, molecule IDs or acceptance flags.
struct HostResponse
{
  double3x3 cell{};
  SimulationBox::Type type{SimulationBox::Type::Rectangular};
  std::vector<Site> sites;
  std::vector<double> lower;
  bool gpu{false};
  struct Columns
  {
    double3 position;
    std::vector<double> values;
  };
  std::vector<Columns> columns;

  void prepare(const SimulationBox& box, const std::vector<Site>& host, bool useGPU)
  {
    if (cell == box.cell && type == box.type && sites == host && gpu == useGPU) return;
    std::vector<double> matrix;
    if (!diagonalBlock(box, host, false, matrix))
      throw std::runtime_error("PHAST: framework dipole matrix is nonfinite");
    if (!host.empty() && !factor(dimension(host.size()), matrix))
      throw std::runtime_error("PHAST: framework dipole matrix is not positive definite");
    if (useGPU)
    {
      Interactions::requirePHASTGPU();
#ifdef RASPA_PHAST_CUDA
      const BlasInt h = dimension(host.size());
      if (h > std::numeric_limits<int>::max()) throw std::length_error("PHAST CUDA: matrix too large");
      std::vector<double> inverse(matrix.size());
      for (std::size_t i = 0; i < 3 * host.size(); ++i) inverse[i * (3 * host.size() + 1)] = 1.0;
      solve(matrix, h, inverse.data(), h, "N");
      phast_cuda_set_host(static_cast<int>(h), inverse.data(), true);
#endif
    }
    gpu = useGPU;
    lower = std::move(matrix);
    cell = box.cell;
    type = box.type;
    sites = host;
    columns.clear();
  }

  bool project(const SimulationBox& box, const std::vector<Site>& guests, bool trial, std::vector<double>& w)
  {
    const BlasInt h = dimension(sites.size());
    std::vector<Columns> next;
    next.reserve(guests.size());
    for (const auto& g : guests)
    {
      auto it = std::ranges::find(columns, g.position, &Columns::position);
      if (it != columns.end() && !it->values.empty())
        next.push_back(std::move(*it));
      else
      {
        auto& entry = next.emplace_back(g.position, std::vector<double>(9 * sites.size()));
        for (std::size_t i = 0; i < sites.size(); ++i)
          if (!tensorBlock(entry.values.data() + 3 * i, 3 * sites.size(), box, sites[i].position - g.position, damping,
                           trial))
            return false;
        if (!std::ranges::all_of(entry.values, isFiniteValue)) return false;
#ifdef RASPA_PHAST_CUDA
        if (gpu)
          phast_cuda_project(static_cast<int>(h), entry.values.data(), entry.values.data(), true);
        else
#endif
          solve(lower, h, entry.values.data(), 3, "N");
        if (!std::ranges::all_of(entry.values, isFiniteValue)) return false;
      }
      const auto& v = next.back().values;
      w.insert(w.end(), v.begin(), v.end());
    }
    columns = std::move(next);
    return true;
  }
};

// At the minimum of 1/2 mu^T A mu - mu^T E, only the explicit strain
// derivatives of A and E enter the virial. The Wolf cutoff is held fixed.
void addStrain(double3x3& strain, const SimulationBox& box, const std::vector<Site>& sites, std::size_t nh,
               const std::vector<double>& mu, double rc)
{
  for (std::size_t i = 0; i < sites.size(); ++i)
  {
    const double3 u(mu[3 * i], mu[3 * i + 1], mu[3 * i + 2]);
    for (std::size_t j = 0; j < i; ++j)
    {
      const double3 v(mu[3 * j], mu[3 * j + 1], mu[3 * j + 2]);
      std::optional<Tensor> t;
      forDipoleImages(
          box, sites[i].position - sites[j].position, false,
          [&](double3 dr, double r, double weight)
          {
            if (!t) t.emplace(r, damping);
            const double ur = double3::dot(u, dr);
            const double vr = double3::dot(v, dr);
            double3 grad = ((t->da * double3::dot(u, v) + t->db * ur * vr) / r) * dr + t->b * (vr * u + ur * v);
            if (i >= nh && j < nh && r < rc)
            {
              const double rad = wolfField(r);
              const double g = (rad - wolfField(rc)) / r;
              const double dg = -2.0 * rad / r - 2.0 * wolf * wolf * twoAlpha * std::exp(-wolf * wolf * r * r);
              grad -= sites[j].charge * (g * u + ((dg - g) * ur / (r * r)) * dr);
            }
            // (the displacement first: the gradient is not along it. The sum over the pairs is symmetric at the
            // minimum of the dipoles, so that the order did not show.)
            Interactions::accumulateStrainDerivative(strain, dr, (weight * Units::CoulombicConversionFactor) * grad);
          });
    }
  }
}

std::optional<double> induction(const ForceField& ff, const SimulationBox& box, std::span<const Atom> framework,
                                std::span<const Atom> molecules, bool trial, double3x3* strain)
{
  if (molecules.empty() || framework.empty()) return 0.0;
  std::vector<Site> host, guests;
  host.reserve(framework.size());
  guests.reserve(molecules.size());
  for (const Atom& atom : framework)
  {
    const double alpha = ff.pseudoAtoms[atom.type].polarizability;
    if (!(alpha > 0.0 && isFiniteValue(alpha)))
      throw std::invalid_argument("PHAST mutual induction needs positive framework polarizabilities");
    host.push_back({atom.position, alpha, atom.charge});
  }
  for (const Atom& atom : molecules)
  {
    const double alpha = ff.pseudoAtoms[atom.type].polarizability;
    if (!(alpha > 0.0 && isFiniteValue(alpha)) || atom.charge != 0.0)
      throw std::invalid_argument("PHAST mutual induction needs neutral polarizable guests");
    guests.push_back({atom.position, alpha, 0.0});
  }

  static thread_local HostResponse cache;
  cache.prepare(box, host, ff.phastGPU);
  const BlasInt h = dimension(host.size());
  const BlasInt n = dimension(guests.size());
  const double rc = ff.cutOffCoulomb;
  const double offset = wolfField(rc);
  std::vector<double> field(3 * guests.size());
  for (std::size_t i = 0; i < guests.size(); ++i)
  {
    double3 e{};
    for (const auto& site : host)
    {
      double3 dr{};
      double r{};
      if (!shortestSeparation(box, guests[i].position - site.position, trial, dr, r)) return std::nullopt;
      if (r < rc) e += (site.charge * (wolfField(r) - offset) / r) * dr;
    }
    for (std::size_t k = 0; k < 3; ++k) field[3 * i + k] = e[k];
  }
  if (!std::ranges::all_of(field, isFiniteValue))
  {
    if (trial) return std::nullopt;
    throw std::runtime_error("PHAST: nonfinite permanent electric field");
  }

  // No permanent field on the host from its own charges or from neutral guests.
  // Solve (A_GG - W^T W) mu_G = E_G and recover mu_H only when needed.
  std::vector<double> w;
  w.reserve(9 * host.size() * guests.size());
  std::vector<double> schur;
  if (!cache.project(box, guests, trial, w) || !diagonalBlock(box, guests, trial, schur))
  {
    if (trial) return std::nullopt;
    throw std::runtime_error("PHAST: nonfinite dipole matrix");
  }
  dsyrk_("L", "T", &n, &h, &minusOne, w.data(), &h, &one, schur.data(), &n);
  if (!std::ranges::all_of(schur, isFiniteValue) || !factor(n, schur)) return std::nullopt;
  auto mu = field;
  solve(schur, n, mu.data(), 1, "N");
  solve(schur, n, mu.data(), 1, "T");
  const double energy =
      -0.5 * Units::CoulombicConversionFactor * std::inner_product(mu.begin(), mu.end(), field.begin(), 0.0);
  if (!isFiniteValue(energy))
  {
    if (trial) return std::nullopt;
    throw std::runtime_error("PHAST: nonfinite induction energy");
  }
  if (strain)
  {
    std::vector<double> allMu(3 * host.size());
    for (std::size_t j = 0; j < mu.size(); ++j)
      for (std::size_t i = 0; i < allMu.size(); ++i) allMu[i] -= w[j * allMu.size() + i] * mu[j];
    solve(cache.lower, h, allMu.data(), 1, "T");
    allMu.insert(allMu.end(), mu.begin(), mu.end());
    host.insert(host.end(), guests.begin(), guests.end());
    addStrain(*strain, box, host, framework.size(), allMu, rc);
  }
  return energy;
}
}  // namespace

void Interactions::requirePHASTGPU()
{
#ifdef RASPA_PHAST_CUDA
  phast_cuda_initialize();
#else
  throw std::runtime_error("PHASTGPU requires a build configured with -DBUILD_PHAST_CUDA=ON");
#endif
}

double Interactions::phastInduction(const ForceField& ff, const SimulationBox& box, std::span<const Atom> host,
                                    std::span<const Atom> guests, double3x3* strain)
{
  const auto energy = induction(ff, box, host, guests, false, strain);
  if (!energy) throw std::runtime_error("PHAST: dipole matrix is not positive definite");
  return *energy;
}

std::optional<double> Interactions::phastInductionDifference(const ForceField& ff, const SimulationBox& box,
                                                             std::span<const Atom> host, std::span<const Atom> guests,
                                                             std::span<const Atom> added, std::span<const Atom> old,
                                                             double currentEnergy)
{
  const auto trial = PhastDetail::trialGuests(guests, added, old);
  const auto energy = induction(ff, box, host, trial, true, nullptr);
  if (!energy) return std::nullopt;
  return *energy - currentEnergy;
}
