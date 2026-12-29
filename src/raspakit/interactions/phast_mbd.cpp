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
import vdwparameters;

namespace
{
using namespace PhastDetail;
using Matrix = std::vector<double>;
#ifdef BLAS_ILP64
using BlasInt = long long;
#else
using BlasInt = int;
#endif
extern "C"
{
  void dsyevd_(const char*, const char*, const BlasInt*, double*, const BlasInt*, double*, double*, const BlasInt*,
               BlasInt*, const BlasInt*, BlasInt*);
  void dgemm_(const char*, const char*, const BlasInt*, const BlasInt*, const BlasInt*, const double*, const double*,
              const BlasInt*, const double*, const BlasInt*, const double*, double*, const BlasInt*);
  void dsyrk_(const char*, const char*, const BlasInt*, const BlasInt*, const double*, const double*, const BlasInt*,
              const double*, double*, const BlasInt*);
  void dpotrf_(const char*, const BlasInt*, double*, const BlasInt*, BlasInt*);
}

constexpr double one = 1.0, zero = 0.0;
constexpr double hartreePerKelvin = 3.166811429e-6;  // Same as the PHAST pair conversion.
double pairHartree() { return Units::KelvinToEnergy / hartreePerKelvin; }

// Keep MPMC vdw.c's oscillator conversion separate from pairs.c's C6 conversion.
// The two historical constants differ by 3.65 ppm.
double zeroPointUnit() { return Units::KelvinToEnergy * (3.81911146e-12 * 4.13412763705e16); }

struct Oscillator
{
  double3 position;
  std::size_t type;
  double omega, scale;
  bool operator==(const Oscillator&) const = default;
};

using Sites = std::vector<Oscillator>;

BlasInt dim(std::size_t count)
{
  if (count > std::numeric_limits<int>::max() / 3 || (count && count > Matrix().max_size() / 9 / count))
    throw std::length_error("PHAST-MBD: matrix too large");
  return static_cast<BlasInt>(3 * count);
}

Sites oscillators(const ForceField& ff, std::span<const Atom> atoms)
{
  Sites sites;
  dim(atoms.size());
  sites.reserve(atoms.size());
  for (const auto& a : atoms)
  {
    const std::size_t i = a.type;
    const auto& p = ff(i, i);
    const double alpha = ff.pseudoAtoms[i].polarizability;
    if (p.type != VDWParameters::Type::PHAST || !(alpha > 0.0 && p.parameters.z > 0.0))
      throw std::invalid_argument("PHAST-MBD needs positive PHAST C6 and polarizability");
    // London single-pole relation. The Angstrom^6 in C6 cancels alpha^2.
    const double omega = (4.0 / 3.0) * p.parameters.z / (pairHartree() * alpha * alpha);
    if (!(omega > 0.0) || !isFiniteValue(omega)) throw std::invalid_argument("PHAST-MBD: invalid oscillator frequency");
    sites.push_back({a.position, i, omega, omega * std::sqrt(alpha)});
  }
  return sites;
}

bool coupling(double* block, std::size_t ld, const SimulationBox& box, const Oscillator& a, const Oscillator& b,
              double damping, bool trial)
{
  if (!tensorBlock(block, ld, box, a.position - b.position, damping, trial)) return false;
  for (std::size_t j = 0; j < 3; ++j)
    for (std::size_t i = 0; i < 3; ++i) block[i + j * ld] *= a.scale * b.scale;
  return true;
}

// Lower triangle of the mass-weighted oscillator matrix. Each diagonal is omega^2.
bool oscillatorMatrix(const SimulationBox& box, const Sites& sites, double damping, bool trial, Matrix& a)
{
  const std::size_t n = static_cast<std::size_t>(dim(sites.size()));
  a.assign(n * n, 0.0);
  for (std::size_t i = 0; i < sites.size(); ++i)
  {
    for (std::size_t k = 3 * i; k < 3 * i + 3; ++k) a[k * (n + 1)] = sites[i].omega * sites[i].omega;
    for (std::size_t j = 0; j < i; ++j)
      if (!coupling(a.data() + 3 * (i + n * j), n, box, sites[i], sites[j], damping, trial)) return false;
  }
  return std::ranges::all_of(a, isFiniteValue);
}

// LAPACK and cuSOLVER both consume the lower triangle. Never clip an unstable mode.
struct Spectrum
{
  Matrix vectors, lambda, inverseRoot;

  bool evaluate(Matrix matrix, BlasInt n, bool gpu, bool strain, bool trial = false)
  {
    vectors = std::move(matrix);
    lambda.resize(static_cast<std::size_t>(n));
    if (strain) inverseRoot.resize(vectors.size());
    if (!n) return true;
    if (!std::ranges::all_of(vectors, isFiniteValue))
    {
      if (trial) return false;
      throw std::runtime_error("PHAST-MBD: nonfinite oscillator matrix");
    }
    if (gpu)
    {
      Interactions::requirePHASTGPU();
#ifdef RASPA_PHAST_CUDA
      // An eigensolver that does not converge is the same on the device as with LAPACK below: a trial with such a
      // matrix is rejected, and a state that has to be evaluated stops the run. (The device threw for both, so that
      // a trial move ended a run on the GPU that the CPU went on with.) The eigenvectors are asked for where the
      // LAPACK job asks for them.
      const int info = phast_cuda_spectrum(static_cast<int>(n), vectors.data(), lambda.data(),
                                           strain ? inverseRoot.data() : nullptr, strain);
      if (info)
      {
        if (trial) return false;
        throw std::runtime_error(std::format("PHAST-MBD: Dsyevd failed ({})", info));
      }
#endif
    }
    else
    {
      BlasInt info = 0, lwork = -1, liwork = -1, iquery = 0;
      double query = 0.0;
      const char* job = strain ? "V" : "N";
      dsyevd_(job, "L", &n, vectors.data(), &n, lambda.data(), &query, &lwork, &iquery, &liwork, &info);
      if (info || !(query > 0.0 && query <= std::numeric_limits<BlasInt>::max()) || iquery <= 0)
        throw std::runtime_error("PHAST-MBD: invalid LAPACK workspace");
      lwork = static_cast<BlasInt>(query);
      liwork = iquery;
      Matrix work(static_cast<std::size_t>(lwork));
      std::vector<BlasInt> iwork(static_cast<std::size_t>(liwork));
      dsyevd_(job, "L", &n, vectors.data(), &n, lambda.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
      if (info)
      {
        if (trial) return false;
        throw std::runtime_error(std::format("PHAST-MBD: dsyevd failed ({})", info));
      }
      if (strain && lambda.front() > 0.0)
      {
        const auto ld = static_cast<std::size_t>(n);
        for (std::size_t col = 0; col < ld; ++col)
        {
          const double s = 1.0 / std::sqrt(std::sqrt(lambda[col]));
          for (std::size_t i = 0; i < ld; ++i) work[i + col * ld] = s * vectors[i + col * ld];
        }
        dsyrk_("L", "N", &n, &n, &one, work.data(), &n, &zero, inverseRoot.data(), &n);
      }
    }
    if (!isFiniteValue(lambda.front()) || !isFiniteValue(lambda.back()))
    {
      if (trial) return false;
      throw std::runtime_error("PHAST-MBD: nonfinite spectrum");
    }
    return lambda.front() > 0.0;
  }

  long double traceRoot() const
  {
    long double sum = 0.0L;
    for (double x : lambda) sum += static_cast<long double>(std::sqrt(x));
    return sum;
  }
};

// Remove precisely the pair term already included by the ordinary truncated
// PHAST kernel. The collective contribution itself uses every minimum image.
bool removeC6(const ForceField& ff, const SimulationBox& box, const Sites& sites, std::size_t nh, bool trial,
              double3x3* strain, double& outResult)
{
  double result = 0.0;
  for (std::size_t i = nh; i < sites.size(); ++i)
    for (std::size_t j = 0; j < i; ++j)
    {
      double3 dr{};
      double r{};
      if (!shortestSeparation(box, sites[i].position - sites[j].position, trial, dr, r)) return false;
      if (r >= (j < nh ? ff.cutOffFrameworkVDW : ff.cutOffMoleculeVDW)) continue;
      const auto& p = ff(sites[i].type, sites[j].type);
      const double x = p.parameters.y * r;
      const double x2 = x * x, x6 = x2 * x2 * x2, ex = std::exp(-x);
      double f6 =
          1.0 -
          ex * (1.0 + x * (1.0 + x / 2.0 * (1.0 + x / 3.0 * (1.0 + x / 4.0 * (1.0 + x / 5.0 * (1.0 + x / 6.0))))));
      if (x < 2.0)
      {
        double term = x6 * x / 5040.0;
        f6 = term;
        for (int k = 8; k <= 32; ++k) f6 += (term *= x / k);
        f6 *= ex;
      }
      const double r2 = r * r;
      const double c = p.parameters.z / (r2 * r2 * r2);
      result += c * f6;
      if (strain)
      {
        const double factor = c * (ex * x6 * x / 720.0 - 6.0 * f6) / r2;
        Interactions::accumulateStrainDerivative(*strain, factor * dr, dr);
      }
    }
  outResult = result;
  return true;
}

// d Tr(sqrt(C)) = Tr(C^(-1/2) dC)/2. Each symmetric cross block occurs twice.
// Host-host derivatives include the change in the host response on adsorption.
void dispersionStrain(const SimulationBox& box, const Sites& sites, double damping, const Matrix& root,
                      const Matrix& hostRoot, std::size_t nh, double3x3& strain)
{
  const std::size_t h = 3 * nh, n = 3 * sites.size();
  for (std::size_t i = 0; i < sites.size(); ++i)
    for (std::size_t j = 0; j < i; ++j)
    {
      std::optional<Tensor> t;
      forDipoleImages(box, sites[i].position - sites[j].position, false,
                      [&](double3 dr, double r, double weight)
                      {
                        if (!t) t.emplace(r, damping);
                        double trace = 0.0, quadratic = 0.0;
                        double3 grad{};
                        for (std::size_t k = 0; k < 3; ++k)
                          for (std::size_t l = 0; l < 3; ++l)
                          {
                            const std::size_t row = 3 * i + k, col = 3 * j + l;
                            const double m = root[row + n * col] - (i < nh ? hostRoot[row + h * col] : 0.0);
                            if (k == l) trace += m;
                            quadratic += m * dr[k] * dr[l];
                            grad[k] += t->b * m * dr[l];
                            grad[l] += t->b * m * dr[k];
                          }
                        grad += ((t->da * trace + t->db * quadratic) / r) * dr;
                        const double factor = zeroPointUnit() * weight * sites[i].scale * sites[j].scale;
                        // (the displacement first: the gradient is not along it. The trace is invariant under
                        // a rotation of all the sites, so that the sum over the pairs is symmetric either way.)
                        Interactions::accumulateStrainDerivative(strain, dr, factor * grad);
                      });
    }
}

// Integrate Tr sqrt(C) - Tr sqrt(C_ref) = int_0^inf log(det(C+u^2)/det(C_ref+u^2)) du/pi.
// The first two entries only test positivity and the lower spectral bound.
// At soft modes outside the quadrature interval we use the full eigensolver.
constexpr double minSquared = 0.0025;
constexpr std::size_t order = 48, nq = order + 2;
struct Quadrature
{
  std::array<double, nq> u2{}, weight{};
  Quadrature()
  {
    u2[1] = -minSquared;
    constexpr double scale = 0.7;
    for (std::size_t i = 0; i < order; ++i)
    {
      double x = std::cos(std::numbers::pi * (static_cast<double>(i) + 0.75) / (order + 0.5));
      double slope = 0.0;
      for (int step = 0; step < 12; ++step)
      {
        double a = 1.0, b = x;
        for (std::size_t k = 2; k <= order; ++k)
        {
          const double degree = static_cast<double>(k);
          const double next = ((2 * degree - 1) * x * b - (degree - 1) * a) / degree;
          a = b;
          b = next;
        }
        slope = order * (a - x * b) / (1.0 - x * x);
        x -= b / slope;
        if (std::abs(b / slope) < 2e-16) break;
      }
      const double u = scale * (1.0 + x) / (1.0 - x);
      u2[i + 2] = u * u;
      weight[i + 2] = 4.0 * scale / ((1.0 - x * x) * slope * slope * (1.0 - x) * (1.0 - x));
    }
  }
};

// One 3x3 block at every frequency. A cached row holds only the lower triangle
// of the host-mediated interaction, including the site's self response.
using Block = std::array<double, 9 * nq>;
struct Row
{
  Oscillator site;
  Matrix projection;
  std::vector<Block> blocks;
};

struct Response
{
  double3x3 cell{};
  SimulationBox::Type type{};
  double damping{};
  bool gpu{};
  Sites host;
  Spectrum spectrum;
  Quadrature grid;
  Matrix weights;
  std::vector<Row> rows;

  void prepare(const SimulationBox& box, const ForceField& ff, Sites sites)
  {
    if (box.cell == cell && box.type == type && damping == ff.phastMBDDamping && gpu == ff.phastGPU && sites == host)
      return;
    if (!(ff.phastMBDDamping > 0.0 && isFiniteValue(ff.phastMBDDamping)))
      throw std::invalid_argument("PHAST-MBD: invalid damping");
    if (ff.phastGPU) Interactions::requirePHASTGPU();
    const BlasInt h = dim(sites.size());
    Matrix hostMatrix;
    if (!oscillatorMatrix(box, sites, ff.phastMBDDamping, false, hostMatrix))
      throw std::runtime_error("PHAST-MBD: nonfinite host oscillator matrix");
    Spectrum fresh;
    if (!fresh.evaluate(std::move(hostMatrix), h, ff.phastGPU, true, false))
      throw std::runtime_error("PHAST-MBD: unstable host spectrum, check polarizabilities and damping");
    Matrix w;
    if (h && fresh.lambda.front() > minSquared && fresh.lambda.back() < 196.0)
    {
      w.reserve(nq * fresh.lambda.size());
      for (double u2 : grid.u2)
        for (double value : fresh.lambda) w.push_back(1.0 / (value + u2));
#ifdef RASPA_PHAST_CUDA
      if (ff.phastGPU)
      {
        phast_cuda_set_host(static_cast<int>(h), fresh.vectors.data(), false);
        phast_cuda_set_weights(static_cast<int>(h), nq, w.data());
      }
#endif
    }
    cell = box.cell;
    type = box.type;
    damping = ff.phastMBDDamping;
    gpu = ff.phastGPU;
    host = std::move(sites);
    spectrum = std::move(fresh);
    weights = std::move(w);
    rows.clear();
  }

  // A full diagonalization is independent of the trial cache. Use this path
  // for recomputed energies, strain, bulk systems and soft-mode fallbacks.
  std::optional<double> exact(const SimulationBox& box, const Sites& sites, bool isTrial, double3x3* strain) const
  {
    Matrix fullMatrix;
    if (!oscillatorMatrix(box, sites, damping, isTrial, fullMatrix)) return std::nullopt;
    Spectrum full;
    if (!full.evaluate(std::move(fullMatrix), dim(sites.size()), gpu, strain != nullptr, isTrial)) return std::nullopt;
    long double delta = full.traceRoot() - spectrum.traceRoot();
    for (std::size_t i = host.size(); i < sites.size(); ++i) delta -= 3.0L * static_cast<long double>(sites[i].omega);
    if (strain) dispersionStrain(box, sites, damping, full.inverseRoot, spectrum.inverseRoot, host.size(), *strain);
    return zeroPointUnit() * static_cast<double>(delta);
  }

  bool append(const SimulationBox& box, const Oscillator& site, bool isTrial)
  {
    const BlasInt h = dim(host.size()), n = dim(rows.size() + 1), three = 3, cols = 3 * nq;
    const std::size_t ld = static_cast<std::size_t>(h);
    Matrix b(3 * ld);
    for (std::size_t i = 0; i < host.size(); ++i)
      if (!coupling(b.data() + 3 * i, ld, box, host[i], site, damping, isTrial)) return false;
    if (!std::ranges::all_of(b, isFiniteValue))
    {
      if (isTrial) return false;
      throw std::runtime_error("PHAST-MBD: nonfinite guest-host coupling");
    }
    Row row{site, Matrix(b.size()), std::vector<Block>(rows.size() + 1)};
    Matrix p;
    const auto count = static_cast<std::size_t>(n);
    p.reserve(ld * count);
    for (const Row& r : rows) p.insert(p.end(), r.projection.begin(), r.projection.end());
    Matrix out(3 * nq * count);
    if (gpu)
    {
#ifdef RASPA_PHAST_CUDA
      phast_cuda_project(static_cast<int>(h), b.data(), row.projection.data(), false);
      p.insert(p.end(), row.projection.begin(), row.projection.end());
      phast_cuda_screen(static_cast<int>(h), static_cast<int>(n), nq, p.data(), out.data());
#endif
    }
    else
    {
      dgemm_("T", "N", &h, &three, &h, &one, spectrum.vectors.data(), &h, b.data(), &h, &zero, row.projection.data(),
             &h);
      p.insert(p.end(), row.projection.begin(), row.projection.end());
      Matrix weighted(3 * nq * ld);
      for (std::size_t k = 0; k < 3; ++k)
        for (std::size_t q = 0; q < nq; ++q)
          for (std::size_t i = 0; i < ld; ++i)
            weighted[(k * nq + q) * ld + i] = weights[q * ld + i] * row.projection[k * ld + i];
      dgemm_("T", "N", &n, &cols, &h, &one, p.data(), &h, weighted.data(), &h, &zero, out.data(), &n);
    }
    if (!std::ranges::all_of(row.projection, isFiniteValue) || !std::ranges::all_of(out, isFiniteValue))
    {
      if (isTrial) return false;
      throw std::runtime_error("PHAST-MBD: nonfinite screened coupling");
    }
    for (std::size_t j = 0; j < row.blocks.size(); ++j)
      for (std::size_t q = 0; q < nq; ++q)
        for (std::size_t k = 0; k < 3; ++k)
          for (std::size_t l = 0; l < 3; ++l) row.blocks[j][q * 9 + k + 3 * l] = out[3 * j + l + (k * nq + q) * count];
    rows.push_back(std::move(row));
    return true;
  }

  // A rejected trial may have occupied the cache. Reconcile by complete site
  // identity, independent of molecule renumbering on deletion and swap moves.
  bool reconcile(const SimulationBox& box, const Sites& guests, bool isTrial)
  {
    for (std::size_t i = rows.size(); i-- > 0;)
    {
      if (std::ranges::find(guests, rows[i].site) != guests.end()) continue;
      rows.erase(rows.begin() + static_cast<std::ptrdiff_t>(i));
      for (std::size_t j = i; j < rows.size(); ++j)
        rows[j].blocks.erase(rows[j].blocks.begin() + static_cast<std::ptrdiff_t>(i));
    }
    for (const auto& g : guests)
      if (std::ranges::find(rows, g, &Row::site) == rows.end())
        if (!append(box, g, isTrial)) return false;
    if (rows.size() != guests.size())
    {
      if (isTrial) return false;
      throw std::runtime_error("PHAST-MBD: coincident guest oscillators");
    }
    return true;
  }

  std::optional<double> trial(const SimulationBox& box, const Sites& guests, const Sites& all)
  {
    if (weights.empty() || std::ranges::any_of(guests, [](const auto& s) { return s.omega > 10.0; }))
      return exact(box, all, true, nullptr);
    if (!reconcile(box, guests, true)) return std::nullopt;
    Sites ordered;
    for (const Row& row : rows) ordered.push_back(row.site);
    const BlasInt n = dim(ordered.size());
    const std::size_t ld = static_cast<std::size_t>(n);
    Matrix base;
    if (!oscillatorMatrix(box, ordered, damping, true, base)) return std::nullopt;
    Matrix s(base.size()), diagonal(ld);
    double integral = 0.0;
    for (std::size_t q = 0; q < nq; ++q)
    {
      // Eliminate H in C+u^2 I and divide out the *isolated* guest determinant.
      s = base;
      for (std::size_t i = 0; i < rows.size(); ++i)
        for (std::size_t j = 0; j <= i; ++j)
        {
          const auto& block = rows[i].blocks[j];
          for (std::size_t l = 0; l < 3; ++l)
            for (std::size_t k = 0; k < 3; ++k) s[3 * i + k + (3 * j + l) * ld] -= block[q * 9 + k + 3 * l];
        }
      for (std::size_t i = 0; i < ld; ++i)
      {
        diagonal[i] = base[i * (ld + 1)] + grid.u2[q];
        s[i * (ld + 1)] += grid.u2[q];
      }
      if (!std::ranges::all_of(s, isFiniteValue)) return std::nullopt;
      BlasInt info = 0;
      dpotrf_("L", &n, s.data(), &n, &info);
      if (info < 0) throw std::runtime_error("PHAST-MBD: invalid Schur factorization");
      if (info > 0)
      {
        if (q == 0) return std::nullopt;
        return exact(box, all, true, nullptr);
      }
      if (q < 2) continue;
      double logdet = 0.0;
      for (std::size_t i = 0; i < ld; ++i)
      {
        // log(L_ii^2 / diagonal_i), retaining small differences at high u.
        double loss = rows[i / 3].blocks[i / 3][9 * q + 4 * (i % 3)];
        for (std::size_t j = 0; j < i; ++j) loss += s[i + j * ld] * s[i + j * ld];
        logdet += std::log1p(-loss / diagonal[i]);
      }
      integral += grid.weight[q] * logdet;
    }
    return (zeroPointUnit() / std::numbers::pi) * integral;
  }
};

std::optional<double> correction(const ForceField& ff, const SimulationBox& box, std::span<const Atom> host,
                                 std::span<const Atom> guests, bool trial, double3x3* strain)
{
  static thread_local Response response;
  response.prepare(box, ff, oscillators(ff, host));
  if (guests.empty() || (host.empty() && guests.size() == 1)) return 0.0;
  Sites gas = oscillators(ff, guests);
  Sites all = response.host;
  all.insert(all.end(), gas.begin(), gas.end());
  const auto energy = trial ? response.trial(box, gas, all) : response.exact(box, all, false, strain);
  if (!energy) return std::nullopt;
  double removed = 0.0;
  if (!removeC6(ff, box, all, host.size(), trial, strain, removed)) return std::nullopt;
  const double value = *energy + removed;
  if (!isFiniteValue(value))
  {
    if (trial) return std::nullopt;
    throw std::runtime_error("PHAST-MBD: nonfinite dispersion correction");
  }
  return value;
}
}  // namespace

double Interactions::phastDispersion(const ForceField& ff, const SimulationBox& box, std::span<const Atom> host,
                                     std::span<const Atom> guests, double3x3* strain)
{
  const auto value = correction(ff, box, host, guests, false, strain);
  if (!value) throw std::runtime_error("PHAST-MBD: unstable oscillator spectrum");
  return *value;
}

std::optional<double> Interactions::phastDispersionDifference(const ForceField& ff, const SimulationBox& box,
                                                              std::span<const Atom> host, std::span<const Atom> guests,
                                                              std::span<const Atom> added, std::span<const Atom> old,
                                                              double currentEnergy)
{
  const auto trial = PhastDetail::trialGuests(guests, added, old);
  const auto value = correction(ff, box, host, trial, true, nullptr);
  if (!value) return std::nullopt;
  return *value - currentEnergy;
}
