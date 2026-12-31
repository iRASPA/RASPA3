module;

export module interactions_polarization_operator;

import std;
import atom;
import component;
import atom_dynamics;
import double3;
import double3x3;
import int3;
import simulationbox;
import forcefield;
import units;
import finite_value;
import mc_cell_list;
import interactions_ewald;
import interactions_ewald_kvector;
import interactions_dipole_tensor;
import interactions_polarization_energy;
import interactions_polarization_damping;

export namespace Interactions::Polarization
{
// Whether a molecule of 'atoms' has a site within 'cutOff' of a periodic image of itself, while its own copy of that
// site is beyond it. The real-space kernels skip same-molecule sources, so the image would be missing its
// short-range complement: the operator refuses such a cell, and a trial box in which it happens is to be rejected.
// Checks actual contacts, including permanent bond centres.
[[nodiscard]] inline bool reachesOwnPeriodicImage(const ForceField& ff, const SimulationBox& box, double cutOff,
                                                  std::span<const Atom> atoms,
                                                  std::span<const Component> components = {})
{
  const double rc2 = cutOff * cutOff;
  const auto widths = box.perpendicularWidths();
  const double safeRadius = 0.5 * (std::min({widths.x, widths.y, widths.z}) - cutOff);
  const auto meetsImage = [&](double3 dr)
  { return dr.length_squared() >= rc2 && box.applyPeriodicBoundaryConditions(dr).length_squared() < rc2; };
  for (std::size_t first = 0, end; first < atoms.size(); first = end)
  {
    end = first + 1;
    while (end < atoms.size() && atoms[end].componentId == atoms[first].componentId &&
           atoms[end].moleculeId == atoms[first].moleculeId)
      ++end;
    if (end == first + 1) continue;
    // Most molecules fit in a sphere whose diameter plus rc is below
    // every perpendicular cell width. Their midpoints fit there too.
    const auto molecule = atoms.subspan(first, end - first);
    if (safeRadius > 0.0 && std::ranges::all_of(molecule, [&](const Atom& atom)
        { return (atom.position - molecule.front().position).length_squared() < safeRadius * safeRadius; }))
      continue;
    for (const Atom& site : molecule)
    {
      if (scaledPolarizability(ff, site) == 0.0) continue;
      for (const Atom& source : molecule)
        if ((source.charge != 0.0 || scaledPolarizability(ff, source) != 0.0) &&
            meetsImage(site.position - source.position))
          return true;
      if (components.empty()) continue;
      for (const auto& bond : components[molecule.front().componentId].bondDipoles)
      {
        const auto start = molecule[bond.A].position;
        const auto finish = molecule[bond.B].position;
        if (meetsImage(site.position - (start + 0.5 * (finish - start)))) return true;
      }
    }
  }
  return false;
}

// Matrix-free symmetric operator for one configuration. Only pair tensors,
// per-axis phases and one reciprocal row are stored, never an N x N matrix.
struct Operator
{
  using Complex = std::complex<double>;
  struct Pair
  {
    std::size_t i, j;
    double3 r;
    double f1, f2, f3;
  };
  std::vector<std::size_t> active;
  std::vector<double> alpha;
  std::vector<Pair> pairs;
  MCCellList cells;
  double self{}, inverseFourAlphaSquared{};
  std::vector<PolarizationWave> waves;
  std::vector<Complex> x, y, z, xy, phase;

  void prepare(const ForceField& ff, const SimulationBox& box, std::span<const Atom> atoms,
               std::span<const Component> components = {})
  {
    active.clear();
    pairs.clear();
    waves.clear();
    alpha.resize(atoms.size());
    // the polarizabilities at full coupling, for the width of the Thole screening of a pair (see 'add')
    std::vector<double> unscaled(atoms.size());
    for (std::size_t i = 0; i < atoms.size(); ++i)
    {
      alpha[i] = scaledPolarizability(ff, atoms[i]);
      unscaled[i] = scaledPolarizability(ff, atoms[i], 1.0);
      if (!isFiniteValue(alpha[i]) || alpha[i] < 0.0)
        throw std::runtime_error("Invalid scaled polarizability in mutual polarization");
      if (alpha[i] > 0.0) active.push_back(i);
    }
    if (active.empty()) return;
    const auto& p = ff.settings.polarization;
    const double a = ff.EwaldAlpha;
    const double c = Units::CoulombicConversionFactor;
    // Remove the smooth self tensor included by the reciprocal sum.
    self = (4.0 / 3.0) * std::numbers::inv_sqrtpi * c * a * a * a;
    inverseFourAlphaSquared = 0.25 / (a * a);
    const auto same = [&](std::size_t i, std::size_t j)
    { return atoms[i].componentId == atoms[j].componentId && atoms[i].moleculeId == atoms[j].moleculeId; };
    if (reachesOwnPeriodicImage(ff, box, ff.cutOffCoulomb, atoms, components))
      throw std::runtime_error(
          "Mutual polarization requires a larger cell: a guest interacts with its own periodic image");
    // Exclude the complete primary molecule, even beyond the real cutoff.
    // Molecules are contiguous and unwrapped, just as for permanent fields.
    for (std::size_t u = 0; u < active.size(); ++u)
    {
      const auto i = active[u];
      for (std::size_t v = u + 1; v < active.size() && same(i, active[v]); ++v)
      {
        const auto j = active[v];
        const auto r = atoms[i].position - atoms[j].position;
        const auto f = DipoleTensor::radial(a, r.length_squared(), true);
        pairs.emplace_back(i, j, r, f[1], f[2], f[3]);
      }
    }
    const auto add = [&](std::size_t i, std::size_t j)
    {
      if (alpha[i] == 0.0 || alpha[j] == 0.0 || same(i, j)) return;
      const auto r = box.applyPeriodicBoundaryConditions(atoms[i].position - atoms[j].position);
      const double rr = r.length_squared();
      if (rr >= ff.cutOffCoulomb * ff.cutOffCoulomb) return;
      const bool damp = p.damping != ForceFieldSettings::Polarization::Damping::None;
      if (!damp && rr == 0.0) throw std::runtime_error("Coincident undamped polarizable sites");
      // The width of the screening belongs to the two sites and not to their coupling: it comes from the
      // polarizabilities at full coupling, as the width of the permanent field does ('permanentRadial') and as the
      // device kernels take it. With the scaled ones the exponent grew as one over the root of the two couplings:
      // a site that was being decoupled lost its screening on the way, and its response went to that of the
      // undamped tensor. (The values are kept per site: at full coupling the exponent is then the number it was,
      // which a product that is formed in one expression is not under -ffast-math.)
      const auto f = damp ? dampedRadial(a, rr, p.thole / (c * std::sqrt(unscaled[i] * unscaled[j])))
                          : DipoleTensor::radial(a, rr, false);
      pairs.emplace_back(i, j, r, f[1], f[2], f[3]);
    };
    if (active.size() >= 128 && MCCellList::wouldBeEnabled(box, ff.cutOffCoulomb))
    {
      cells.build(atoms, box, ff.cutOffCoulomb);
      cells.forEachPairOnce([&](const auto& i, const auto& j) { add(i.atomIndex, j.atomIndex); });
    }
    else
      for (std::size_t u = 0; u < active.size(); ++u)
        for (std::size_t v = u + 1; v < active.size(); ++v) add(active[u], active[v]);

    polarizationOperatorWaves(ff, box, waves);
    const auto k = ff.numberOfWaveVectors;
    phase.resize(active.size());
    Ewald::buildEikTables(x, y, z, xy, active.size(), static_cast<std::size_t>(k.x), static_cast<std::size_t>(k.y),
                          static_cast<std::size_t>(k.z), box.inverseCell,
                          [&](std::size_t i) { return atoms[active[i]].position; });
  }

  template <typename Visit>
  void reciprocal(std::span<const double3> mu, Visit visit)
  {
    int3 row{-1, 0, 0};
    for (const auto& wave : waves)
    {
      if (row.x != wave.index.x || row.y != wave.index.y)
      {
        row = wave.index;
        Ewald::fillEikXYRow(xy, x, y, active.size(), row.x, row.y);
      }
      Complex sum{};
      for (std::size_t u = 0; u < active.size(); ++u)
      {
        phase[u] = Ewald::eikPhase(z, xy, active.size(), u, wave.index.z);
        sum += double3::dot(wave.k, mu[active[u]]) * phase[u];
      }
      visit(wave.k, wave.weight, sum);
    }
  }

  void apply(std::span<const double3> mu, std::span<double3> result)
  {
    if (active.size() != result.size()) std::ranges::fill(result, double3{});
    for (auto i : active) result[i] = (1.0 / alpha[i] - self) * mu[i];
    for (const auto& p : pairs)
    {
      result[p.i] -= DipoleTensor::momentField(p.f1, p.f2, mu[p.j], p.r);
      result[p.j] -= DipoleTensor::momentField(p.f1, p.f2, mu[p.i], p.r);
    }
    reciprocal(mu,
               [&](double3 k, double weight, Complex sum)
               {
                 const auto factor = weight * std::conj(sum);
                 for (std::size_t u = 0; u < active.size(); ++u) result[active[u]] += (factor * phase[u]).real() * k;
               });
  }

  // Differentiate 1/2 mu^T A mu at fixed, converged Cartesian moments.
  void derivatives(std::span<const double3> mu, std::span<AtomDynamics> dynamics, std::span<const double3x3> bases,
                   std::span<const double3> offsets, std::span<double> strain)
  {
    for (const auto& p : pairs)
    {
      const auto g = DipoleTensor::dipolePairGradient(p.f2, p.f3, mu[p.i], mu[p.j], p.r);
      if (!dynamics.empty())
      {
        dynamics[p.i].gradient += g;
        dynamics[p.j].gradient -= g;
      }
      for (std::size_t b = 0; b < bases.size(); ++b)
        strain[b] += double3::dot(g, bases[b] * (p.r - offsets[p.i] + offsets[p.j]));
    }
    reciprocal(mu,
               [&](double3 k, double weight, Complex sum)
               {
                 if (!dynamics.empty())
                   for (std::size_t u = 0; u < active.size(); ++u)
                   {
                     const auto i = active[u];
                     dynamics[i].gradient -= weight * double3::dot(k, mu[i]) * (phase[u] * std::conj(sum)).imag() * k;
                   }
                 // k -> F^-T k. Only the internal offset from the molecular COM
                 // contributes a phase derivative. Keep one-sided shears distinct.
                 if (bases.empty()) return;
                 double3 dsReal{}, dsImaginary{};
                 for (std::size_t u = 0; u < active.size(); ++u)
                 {
                   const auto i = active[u];
                   const auto arm = double3::dot(k, mu[i]) * offsets[i];
                   dsReal += phase[u].real() * mu[i] - phase[u].imag() * arm;
                   dsImaginary += phase[u].imag() * mu[i] + phase[u].real() * arm;
                 }
                 const auto derivative = sum.real() * dsReal + sum.imag() * dsImaginary;
                 for (std::size_t b = 0; b < bases.size(); ++b)
                 {
                   const auto dk = -(bases[b].transpose() * k);
                   const double dw = -bases[b].trace() -
                                     2.0 * (inverseFourAlphaSquared + 1.0 / k.length_squared()) * double3::dot(k, dk);
                   strain[b] += weight * (0.5 * dw * std::norm(sum) + double3::dot(derivative, dk));
                 }
               });
  }
};
}  // namespace Interactions::Polarization
