module;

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

// A_ij = a I + b r r^T. The tensor uses every minimum-image pair, including
// framework-framework pairs. Only the permanent charge field is cut off.
struct Tensor
{
  double a, b, da, db;

  explicit Tensor(double r)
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

double distance(double3 dr)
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

void tensorBlock(double* block, std::size_t ld, const SimulationBox& box, double3 dr)
{
  const Tensor t(distance(dr));
  forDipoleImages(box, dr,
                  [&](double3 image, double weight)
                  {
                    for (std::size_t j = 0; j < 3; ++j)
                      for (std::size_t i = 0; i < 3; ++i)
                        block[i + j * ld] += weight * ((i == j ? t.a : 0.0) + t.b * image[i] * image[j]);
                  });
}

BlasInt dimension(std::size_t n)
{
  if (n > std::numeric_limits<BlasInt>::max() / 3 || (n && n > std::vector<double>().max_size() / 9 / n))
    throw std::length_error("PHAST: polarization matrix too large");
  return static_cast<BlasInt>(3 * n);
}

std::vector<double> diagonalBlock(const SimulationBox& box, const std::vector<Site>& sites)
{
  const auto n = static_cast<std::size_t>(dimension(sites.size()));
  std::vector<double> a(n * n);
  for (std::size_t i = 0; i < sites.size(); ++i)
  {
    for (std::size_t k = 3 * i; k < 3 * i + 3; ++k) a[k * (n + 1)] = 1.0 / sites[i].alpha;
    for (std::size_t j = 0; j < i; ++j)
    {
      double3 dr = box.applyPeriodicBoundaryConditions(sites[i].position - sites[j].position);
      tensorBlock(a.data() + 3 * (i + j * n), n, box, dr);
    }
  }
  return a;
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
  struct Columns
  {
    double3 position;
    std::vector<double> values;
  };
  std::vector<Columns> columns;

  void prepare(const SimulationBox& box, const std::vector<Site>& host)
  {
    if (cell == box.cell && type == box.type && sites == host) return;
    auto matrix = diagonalBlock(box, host);
    if (!host.empty() && !factor(dimension(host.size()), matrix))
      throw std::runtime_error("PHAST: framework dipole matrix is not positive definite");
    lower = std::move(matrix);
    cell = box.cell;
    type = box.type;
    sites = host;
    columns.clear();
  }

  void project(const SimulationBox& box, const std::vector<Site>& guests, std::vector<double>& w)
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
          tensorBlock(entry.values.data() + 3 * i, 3 * sites.size(), box,
                      box.applyPeriodicBoundaryConditions(sites[i].position - g.position));
        solve(lower, h, entry.values.data(), 3, "N");
      }
      const auto& v = next.back().values;
      w.insert(w.end(), v.begin(), v.end());
    }
    columns = std::move(next);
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
      const double3 delta = box.applyPeriodicBoundaryConditions(sites[i].position - sites[j].position);
      const double r = distance(delta);
      const Tensor t(r);
      forDipoleImages(
          box, delta,
          [&](double3 dr, double weight)
          {
            const double ur = double3::dot(u, dr);
            const double vr = double3::dot(v, dr);
            double3 grad = ((t.da * double3::dot(u, v) + t.db * ur * vr) / r) * dr + t.b * (vr * u + ur * v);
            if (i >= nh && j < nh && r < rc)
            {
              const double rad = wolfField(r);
              const double g = (rad - wolfField(rc)) / r;
              const double dg = -2.0 * rad / r - 2.0 * wolf * wolf * twoAlpha * std::exp(-wolf * wolf * r * r);
              grad -= sites[j].charge * (g * u + ((dg - g) * ur / (r * r)) * dr);
            }
            Interactions::accumulateStrainDerivative(strain, (weight * Units::CoulombicConversionFactor) * grad, dr);
          });
    }
  }
}

std::optional<double> induction(const ForceField& ff, const SimulationBox& box, std::span<const Atom> framework,
                                std::span<const Atom> molecules, double3x3* strain)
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
  cache.prepare(box, host);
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
      double3 dr = box.applyPeriodicBoundaryConditions(guests[i].position - site.position);
      const double r = distance(dr);
      if (r < rc) e += (site.charge * (wolfField(r) - offset) / r) * dr;
    }
    for (std::size_t k = 0; k < 3; ++k) field[3 * i + k] = e[k];
  }

  // No permanent field on the host from its own charges or from neutral guests.
  // Solve (A_GG - W^T W) mu_G = E_G and recover mu_H only when needed.
  std::vector<double> w;
  w.reserve(9 * host.size() * guests.size());
  cache.project(box, guests, w);
  auto schur = diagonalBlock(box, guests);
  dsyrk_("L", "T", &n, &h, &minusOne, w.data(), &h, &one, schur.data(), &n);
  if (!factor(n, schur)) return std::nullopt;
  auto mu = field;
  solve(schur, n, mu.data(), 1, "N");
  solve(schur, n, mu.data(), 1, "T");
  const double energy =
      -0.5 * Units::CoulombicConversionFactor * std::inner_product(mu.begin(), mu.end(), field.begin(), 0.0);
  if (!isFiniteValue(energy)) throw std::runtime_error("PHAST: nonfinite induction energy");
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

double Interactions::phastInduction(const ForceField& ff, const SimulationBox& box, std::span<const Atom> host,
                                    std::span<const Atom> guests, double3x3* strain)
{
  const auto energy = induction(ff, box, host, guests, strain);
  if (!energy) throw std::runtime_error("PHAST: dipole matrix is not positive definite");
  return *energy;
}

std::optional<double> Interactions::phastInductionDifference(const ForceField& ff, const SimulationBox& box,
                                                             std::span<const Atom> host, std::span<const Atom> guests,
                                                             std::span<const Atom> added, std::span<const Atom> old,
                                                             double currentEnergy)
{
  std::vector<Atom> trial;
  trial.reserve(guests.size() + added.size());
  for (const Atom& a : guests)
    if (old.empty() || &a != old.data()) trial.push_back(a);
  if (old.size() > 1 || trial.size() + old.size() != guests.size())
    throw std::invalid_argument("PHAST: expected a single original guest or an empty span");
  trial.insert(trial.end(), added.begin(), added.end());
  const auto energy = induction(ff, box, host, trial, nullptr);
  if (!energy) return std::nullopt;
  return *energy - currentEnergy;
}
