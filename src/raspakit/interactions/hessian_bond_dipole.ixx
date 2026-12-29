module;

export module interactions_hessian_bond_dipole;

import std;
import bond_dipole_definition;
import atom;
import molecule;
import atom_dynamics;
import double3;
import double3x3;
import forcefield;
import simulationbox;
import units;
import running_energy;
import generalized_hessian;
import minimization_cell_layout;
import minimization_dof_layout;
import minimization_rigid_kinematics;
import interactions_intramolecular_hyper_dual;
import interactions_pair_kernel;
import interactions_bond_dipole;
import interactions_ewald_kvector;

export namespace Interactions::DipoleHessian
{
struct EwaldSite
{
  std::size_t moleculeIndex{};
  std::size_t localAtom{};
  bool rigid{};
  double3 internalOffset{};
  std::optional<std::size_t> positionBase{};
  std::optional<std::size_t> orientationBase{};
  const Minimization::RigidAtomDerivatives* derivatives{};
};

// Differentiate a site once per geometry. A rigid body can drive both endpoints,
// and a bond spanning two fragments can depend on two different rotations.
struct Direction
{
  std::size_t index;
  double3 center{}, arm{}, moment{};
  bool rotation{};
};
struct Second
{
  double3 center{}, moment{};
};
struct Site
{
  std::size_t a{}, b{}, molecule{};
  bool fixed{}, dipole{}, framework{}, fixedA{}, fixedB{};
  double3 imageShift{};  // Translation of endpoint B relative to the stored atom.
  double charge{};
  double3 r{}, mu{}, offset{}, affineArm{}, unit{};
  double inverseLength{}, scale{};
  std::vector<Direction> first;
  std::vector<Second> second;

  double3 project(double3 v) const { return scale * BondDipoles::dipoleTransverse(unit, v, 1.0); }

  void gradient(std::span<AtomDynamics> dynamics, double3 g, double3 gm) const
  {
    if (fixed || dynamics.empty()) return;
    if (dipole)
    {
      const double3 torque = project(gm);
      if (!fixedA) dynamics[a].gradient += 0.5 * g - torque;
      if (!fixedB) dynamics[b].gradient += 0.5 * g + torque;
    }
    else
      dynamics[a].gradient += g;
  }

  void build(const CellMinimizationLayout& cell, std::size_t n, std::span<const EwaldSite> atoms, double3 arm,
             bool purePositionStrain = false, bool hessian = true)
  {
    const auto endpoint = [&](std::size_t index, double weight, double sign)
    {
      const auto& atom = atoms[index];
      offset += weight * atom.internalOffset;
      affineArm -= sign * atom.internalOffset;
      const auto add = [&](std::size_t dof, double3 v, bool rotation)
      {
        auto it = std::ranges::find(first, dof, &Direction::index);
        auto& d = it == first.end() ? first.emplace_back(Direction{dof}) : *it;
        d.center += weight * v;
        d.arm += sign * v;
        d.rotation = rotation;
      };
      if (atom.positionBase)
        for (std::size_t j = 0; j < 3; ++j)
        {
          double3 v{};
          v[j] = 1.0;
          add(*atom.positionBase + j, v, false);
        }
      if (atom.orientationBase)
      {
        const auto& d = *atom.derivatives;
        add(*atom.orientationBase, d.dVecX, true);
        add(*atom.orientationBase + 1, d.dVecY, true);
        add(*atom.orientationBase + 2, d.dVecZ, true);
      }
    };
    if (!hessian) first.reserve(cell.size());
    affineArm = arm;
    if (!fixed)
    {
      molecule = atoms[a].moleculeIndex;
      endpoint(a, dipole ? 0.5 : 1.0, dipole ? -1.0 : 0.0);
      if (dipole) endpoint(b, 0.5, 1.0);
    }
    if (dipole && arm.length_squared() > 0.0)
    {
      inverseLength = 1.0 / arm.length();
      unit = inverseLength * arm;
      scale = inverseLength * double3::dot(unit, mu);
    }
    for (std::size_t i = 0; i < cell.size(); ++i)
      first.push_back({n + i, cell.bases[i] * (r - offset), cell.bases[i] * affineArm});
    for (auto& d : first) d.moment = project(d.arm);

    if (!hessian) return;
    second.reserve(first.size() * first.size());
    for (const auto& x : first)
      for (const auto& y : first)
      {
        double3 dr{}, dv{};
        if (x.index >= n && y.index >= n)
        {
          const auto basis = cellStrainSecondDerivative(cell, x.index - n, y.index - n);
          dr = basis * (r - offset);
          dv = basis * affineArm;
        }
        else if (x.index >= n || y.index >= n)
        {
          // Translation precedes the cell map. Rigid internal offsets do not scale.
          const auto& p = x.index < n ? x : y;
          if (!p.rotation && !purePositionStrain)
          {
            const auto& basis = cell.bases[std::max(x.index, y.index) - n];
            dr = basis * p.center;
            dv = basis * p.arm;
          }
        }
        else if (x.rotation && y.rotation)
        {
          const auto curvature = [&](std::size_t index, double weight, double sign)
          {
            const auto& atom = atoms[index];
            if (!atom.orientationBase) return;
            const auto i = x.index - *atom.orientationBase, j = y.index - *atom.orientationBase;
            if (i >= 3 || j >= 3) return;
            const auto& d = *atom.derivatives;
            const double3 dd[3][3] = {{d.ddVecAX, d.ddVecAY, d.ddVecAZ},
                                      {d.ddVecAY, d.ddVecBY, d.ddVecBZ},
                                      {d.ddVecAZ, d.ddVecBZ, d.ddVecCZ}};
            dr += weight * dd[i][j];
            dv += sign * dd[i][j];
          };
          curvature(a, dipole ? 0.5 : 1.0, dipole ? -1.0 : 0.0);
          if (dipole) curvature(b, 0.5, 1.0);
        }
        // Second derivative of the signed, fixed-length moment mu = magnitude * arm / |arm|.
        second.push_back({dr, project(dv) - inverseLength * (double3::dot(unit, x.arm) * y.moment +
                                                             double3::dot(unit, y.arm) * x.moment +
                                                             double3::dot(x.arm, y.moment) * unit)});
      }
  }

  // Express derivatives in the inverse-deformed frame, where k stays constant.
  void reciprocalFrame(const CellMinimizationLayout& cell, std::size_t n)
  {
    std::size_t entry = 0;
    for (const auto& x : first)
    {
      if (second.empty()) break;
      for (const auto& y : first)
      {
        auto& dd = second[entry++];
        if (x.index >= n)
        {
          dd.center -= cell.bases[x.index - n] * y.center;
          dd.moment -= cell.bases[x.index - n] * y.moment;
        }
        if (y.index >= n)
        {
          dd.center -= cell.bases[y.index - n] * x.center;
          dd.moment -= cell.bases[y.index - n] * x.moment;
          if (x.index >= n)
          {
            const auto basis = cellStrainSecondDerivative(cell, x.index - n, y.index - n);
            dd.center += basis * r;
            dd.moment += basis * mu;
          }
        }
      }
    }
    for (auto& d : first)
      if (d.index >= n)
      {
        d.center -= cell.bases[d.index - n] * r;
        d.moment -= cell.bases[d.index - n] * mu;
      }
  }
};

using BondDipoles::radial;

using Partial = HyperDual::Dual<9>;
inline Partial pairEnergy(const Site& i, const Site& j, double3 r, const std::array<double, 5>& f)
{
  // Cartesian partials in (r_i - r_j, mu_i, mu_j). Only the radial factors
  // need custom derivatives. Products use the same dual algebra as bonded terms.
  const auto factor = [&](std::size_t n)
  {
    auto v = Partial::constant(f[n]);
    for (std::size_t a = 0; a < 3; ++a)
    {
      v.g[a] = f[n + 1] * r[a];
      for (std::size_t b = 0; b < 3; ++b) v.h[a][b] = (a == b ? f[n + 1] : 0.0) + f[n + 2] * r[a] * r[b];
    }
    return v;
  };
  Partial mr{}, nr{}, mn{};
  for (std::size_t a = 0; a < 3; ++a)
  {
    const auto x = Partial::variable(r[a], a);
    const auto m = Partial::variable(i.mu[a], a + 3);
    mr = mr + m * x;
    if (j.dipole)
    {
      const auto v = Partial::variable(j.mu[a], a + 6);
      nr = nr + v * x;
      mn = mn + m * v;
    }
  }
  if (!j.dipole) return j.charge * factor(1) * mr;
  return -1.0 * factor(1) * mn - factor(2) * mr * nr;
}

// Phonons first assemble Cartesian derivatives, including for molecules
// that will subsequently be projected onto rigid-body coordinates.
inline std::vector<EwaldSite> cartesianMetadata(std::span<const Molecule> molecules, std::size_t count)
{
  std::vector<EwaldSite> result(count);
  for (std::size_t index = 0; index < molecules.size(); ++index)
    for (std::size_t local = 0; local < molecules[index].numberOfAtoms; ++local)
    {
      const auto a = molecules[index].atomIndex + local;
      result[a].positionBase = 3 * a;
      result[a].moleculeIndex = index;
    }
  return result;
}

inline std::vector<Site> buildSites(std::span<const BondDipoles::Site> bonds, bool fixed, std::span<const Atom> atoms,
                                    std::span<const EwaldSite> metadata, const CellMinimizationLayout& cell,
                                    std::size_t n, bool purePositionStrain = false, bool mobileHost = false,
                                    bool hessian = true)
{
  std::vector<Site> result;
  result.reserve(bonds.size());
  for (const auto& d : bonds)
  {
    auto& s = result.emplace_back();
    s.a = d.a;
    s.b = d.b;
    s.fixed = fixed;
    s.framework = fixed || mobileHost;
    s.dipole = true;
    s.r = d.position;
    s.mu = d.scaling * d.moment;
    // The fixed moment already encodes the chosen periodic image and sign.
    double3 arm = fixed ? d.moment : atoms[d.b].position - atoms[d.a].position;
    if (mobileHost)
    {
      s.fixedA = !metadata[d.a].positionBase;
      s.fixedB = !metadata[d.b].positionBase;
      const auto wrapped = 2.0 * (d.position - atoms[d.a].position);
      s.imageShift = wrapped - arm;
      arm = wrapped;
    }
    s.build(cell, n, metadata, arm, purePositionStrain, hessian);
  }
  return result;
}

// The callback receives the relative image of the column with respect to the
// row: +1 for i -> j, -1 for j -> i, 0 for two coordinates of the same site.
template <typename Add>
void projectPair(const CellMinimizationLayout& cell, std::size_t n, const Site& i, const Site& j, const Partial& u,
                 double3 r, Add add)
{
  const double3 shift = r - (i.r - j.r);
  const double3 g{u.g[0], u.g[1], u.g[2]}, gi{u.g[3], u.g[4], u.g[5]}, gj{u.g[6], u.g[7], u.g[8]};
  // J^T H J + gradient contracted with site curvature. The chosen periodic
  // image translates with the cell and is included once on the first site.
  struct Column
  {
    std::size_t index;
    std::array<double, 9> v{};
  };
  std::array<Column, 2 * (12 + 7)> local;
  std::vector<Column> extra;
  const auto size = i.first.size() + j.first.size();
  if (size > local.size()) extra.resize(size);
  auto* columns = extra.empty() ? local.data() : extra.data();
  std::size_t count = 0;
  const auto emit = [&](std::size_t x, std::size_t y, bool xRight, bool yRight, double value)
  {
    if constexpr (std::is_invocable_v<Add, std::size_t, std::size_t, bool, bool, double>)
      add(x, y, xRight, yRight, value);
    else
      add(x, y, int(yRight) - int(xRight), value);
  };
  const auto append = [&](const Site& s, bool left)
  {
    const auto moment = left ? gi : gj;
    const auto center = left ? g : -g;
    std::size_t entry = 0;
    for (const auto& x : s.first)
    {
      auto& col = columns[count++];
      col.index = x.index;
      auto dr = left ? x.center : -x.center;
      if (left && x.index >= n) dr += cell.bases[x.index - n] * shift;
      for (std::size_t a = 0; a < 3; ++a)
      {
        col.v[a] = dr[a];
        col.v[(left ? 3 : 6) + a] = x.moment[a];
      }
      for (const auto& y : s.first)
      {
        auto dd = s.second[entry++];
        if (left && x.index >= n && y.index >= n)
          dd.center += cellStrainSecondDerivative(cell, x.index - n, y.index - n) * shift;
        emit(x.index, y.index, !left, !left, double3::dot(center, dd.center) + double3::dot(moment, dd.moment));
      }
    }
  };
  append(i, true);
  const std::size_t split = count;
  append(j, false);
  for (std::size_t a = 0; a < count; ++a)
  {
    std::array<double, 9> hv{};
    for (std::size_t k = 0; k < 9; ++k)
      if (columns[a].v[k] != 0.0)
        for (std::size_t l = 0; l < 9; ++l) hv[l] += columns[a].v[k] * u.h[k][l];
    for (std::size_t b = 0; b < count; ++b)
      emit(columns[a].index, columns[b].index, a >= split, b >= split,
           std::inner_product(hv.begin(), hv.end(), columns[b].v.begin(), 0.0));
  }
}

template <typename Scatter>
void forEachPair(const CellMinimizationLayout& cell, std::size_t n, RunningEnergy& energy, const ForceField& ff,
                 const SimulationBox& box, std::span<const Site> guests, std::span<const Site> hosts,
                 std::span<const Atom> atoms, std::span<const Atom> framework, std::span<const EwaldSite> metadata,
                 bool includeReal, Scatter scatter, std::span<const Site> liveHosts = {},
                 std::span<const EwaldSite> hostMetadata = {})
{
  const double alpha = ff.EwaldAlpha;
  const auto charges = [&](std::span<const Atom> data, bool host)
  {
    std::vector<Site> result;
    for (std::size_t a = 0; a < data.size(); ++a)
    {
      const double q = data[a].charge * data[a].scalingCoulomb;
      if (q == 0.0) continue;
      auto& s = result.emplace_back();
      s.a = a;
      s.r = data[a].position;
      s.framework = host;
      s.fixed = host && (hostMetadata.empty() || !hostMetadata[a].positionBase);
      s.charge = q;
      s.build(cell, n, host ? hostMetadata : metadata, {});
    }
    return result;
  };
  const auto mobile = charges(atoms, false);
  const auto frameworkCharges = !liveHosts.empty() || (includeReal && (!guests.empty() || !hosts.empty()))
                                    ? charges(framework, true)
                                    : std::vector<Site>{};
  const double rangeSquared = box.minimumImageRangeSquared();
  const auto pair = [&](const Site& i, const Site& j)
  {
    if (i.fixed && j.fixed) return;
    const bool host = i.framework || j.framework;
    const bool internal = i.framework && j.framework;
    const bool exclusion = internal ? (j.dipole ? BondDipoles::sharesEndpoint(i, j) : BondDipoles::endpoint(i, j.a))
                                    : !host && i.molecule == j.molecule;
    auto r = i.r - j.r;
    // (an excluded pair of the framework at its shortest image, as 'BondDipoles::hostInternal' takes it: the
    // second derivatives are those of the energy and the forces computed there)
    if (internal && exclusion)
    {
      r = box.shortestImage(r, rangeSquared);
    }
    else if (host || !exclusion)
    {
      r = box.applyPeriodicBoundaryConditions(r);
    }
    if (!exclusion && (!includeReal || r.length_squared() >= ff.cutOffCoulomb * ff.cutOffCoulomb)) return;
    const auto u = pairEnergy(i, j, r, radial(alpha, r.length_squared(), exclusion));
    if (exclusion)
      energy.ewald_exclusion += u.v;
    else if (internal)
      energy.intraCoul += u.v;
    else if (host)
      energy.frameworkMoleculeCharge += u.v;
    else
      energy.moleculeMoleculeCharge += u.v;
    scatter(i, j, u, r);
  };
  const auto self = [&](const Site& d)
  {
    energy.ewald_self += BondDipoles::selfEnergy(alpha, d.mu.length_squared());
  };
  for (std::size_t a = 0; a < guests.size(); ++a)
  {
    const auto& d = guests[a];
    for (const auto& q : frameworkCharges) pair(d, q);
    for (const auto& e : hosts) pair(d, e);
    for (const auto& e : liveHosts) pair(d, e);
    if (ff.omitInterInteractions) continue;
    self(d);
    for (const auto& q : mobile) pair(d, q);
    for (const auto& e : guests.first(a)) pair(d, e);
  }
  for (const auto& d : hosts)
  {
    for (const auto& q : mobile) pair(d, q);
    if (!hostMetadata.empty())
      for (const auto& q : frameworkCharges) pair(d, q);
  }
  for (std::size_t a = 0; a < liveHosts.size(); ++a)
  {
    const auto& d = liveHosts[a];
    self(d);
    for (const auto& q : frameworkCharges) pair(d, q);
    for (const auto& q : mobile) pair(d, q);
    for (const auto& e : hosts) pair(d, e);
    for (const auto& e : liveHosts.first(a)) pair(d, e);
  }
}

// For S = i (k.mu) exp(i k.r), use -i dS in the outer product, the same
// convention as the charge amplitudes. Both phonons and minimization use d2S.
struct FourierDerivative
{
  using Complex = std::complex<double>;
  double3 k;
  Complex phase;
  double t;

  Complex first(const Direction& x) const
  {
    return phase * Complex(double3::dot(k, x.moment), t * double3::dot(k, x.center));
  }

  Complex second(const Direction& x, const Direction& y, const Second& dd) const
  {
    const double px = double3::dot(k, x.center), tx = double3::dot(k, x.moment);
    const double py = double3::dot(k, y.center), ty = double3::dot(k, y.moment);
    return Complex(-phase.imag(), phase.real()) *
           Complex(double3::dot(k, dd.moment) - t * px * py, tx * py + ty * px + t * double3::dot(k, dd.center));
  }
};

struct Assembly
{
  const MinimizationDofLayout& layout;
  const CellMinimizationLayout& cell;
  GeneralizedHessian& hessian;
  std::span<AtomDynamics> dynamics, frameworkDynamics;

  void add(std::size_t a, std::size_t b, double value) const
  {
    if (a < layout.numDofs() && b < layout.numDofs())
      hessian.add(a, b, value);
    else if (a == b)
      hessian.addStrainStrain(0, 0, value);
    else if (a < layout.numberOfPositionDofs())
      hessian.addPositionStrain(a, 0, value);
  }

  void scatter(const Site& i, const Site& j, const Partial& u, double3 r) const
  {
    const std::size_t n = layout.numberOfPositionDofs();
    const double3 g{u.g[0], u.g[1], u.g[2]}, gi{u.g[3], u.g[4], u.g[5]}, gj{u.g[6], u.g[7], u.g[8]};
    i.gradient(i.framework ? frameworkDynamics : dynamics, g, gi);
    j.gradient(j.framework ? frameworkDynamics : dynamics, -g, gj);
    accumulateStrainDerivative(hessian.strainGradient(), r - i.offset + j.offset, g);
    accumulateStrainDerivative(hessian.strainGradient(), i.affineArm, i.project(gi));
    accumulateStrainDerivative(hessian.strainGradient(), j.affineArm, j.project(gj));

    projectPair(cell, n, i, j, u, r, [&](std::size_t a, std::size_t b, int, double value) { add(a, b, value); });
  }

  using Complex = std::complex<double>;
  void wave(std::span<const Site> sites, const BondDipoles::Fourier& table, std::ptrdiff_t kz, double3 k,
            double prefactor, Complex total, std::span<Complex> phase, std::span<Complex> mixed,
            std::span<Complex> first, std::span<Complex> second, std::span<Complex> mobileFirst,
            std::span<Complex> mobileSecond) const
  {
    const auto n = layout.numberOfPositionDofs();
    const auto contract = [&](Complex v) { return 2.0 * prefactor * (v * std::conj(total)).real(); };
    for (std::size_t a = 0; a < sites.size(); ++a)
    {
      const auto& s = sites[a];
      const Complex e = Ewald::eikPhase(table.z, table.xy, sites.size(), a, kz);
      const Complex ie(-e.imag(), e.real());
      const double t = double3::dot(k, s.mu);
      const double3 g = contract(-t * e) * k, gm = contract(ie) * k;
      s.gradient(s.framework ? frameworkDynamics : dynamics, g, gm);
      accumulateStrainDerivative(hessian.strainGradient(), -s.offset, g);
      accumulateStrainDerivative(hessian.strainGradient(), s.affineArm, s.project(gm));
      accumulateStrainDerivative(hessian.strainGradient(), -s.mu, gm);

      const FourierDerivative derivative{k, e, t};
      std::size_t entry = 0;
      for (const auto& x : s.first)
      {
        const Complex v = derivative.first(x);
        if (x.index < n)
          phase[x.index] += v;
        else
        {
          const Complex ds(-v.imag(), v.real());
          first[x.index - n] += ds;
          if (!s.fixed) mobileFirst[x.index - n] += ds;
        }
        for (const auto& y : s.first)
        {
          const auto& dd = s.second[entry++];
          if (x.index >= n && y.index < n) continue;
          const Complex dds = derivative.second(x, y, dd);
          if (y.index < n)
            hessian.add(x.index, y.index, contract(dds));
          else if (x.index < n)
            mixed[(y.index - n) * layout.numDofs() + x.index] += dds;
          else
          {
            const auto ab = (x.index - n) * cell.size() + y.index - n;
            second[ab] += dds;
            if (!s.fixed) mobileSecond[ab] += dds;
          }
        }
      }
    }
  }
};
}  // namespace Interactions::DipoleHessian
