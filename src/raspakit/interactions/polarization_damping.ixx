module;

export module interactions_polarization_damping;

import std;
import units;
import atom;
import forcefield;
import potential_pair_coulomb;
import potential_pair_derivatives;
import interactions_dipole_tensor;

export namespace Interactions::Polarization
{
// Exponential Thole screening for fields and induced responses.
// The long-range Ewald tensor is unchanged. For close pairs add the damped
// free-space tensor to -erf/r to avoid subtracting two singular tensors.
// f[n] = (1/r d/dr)^n V, including the derivative of the screening function.
inline std::array<double, 5> dampedRadial(double ewaldAlpha, double rr, double exponent)
{
  const double r = std::sqrt(rr);
  const double t = exponent * rr * r;
  if (t > 50.0) return DipoleTensor::radial(ewaldAlpha, rr, false);
  auto f = DipoleTensor::radial(ewaldAlpha, rr, true);
  const double c = Units::CoulombicConversionFactor;
  if (rr == 0.0)
  {
    f[1] -= c * exponent;
    return f;
  }
  const double decay = std::exp(-t);
  const double lambda3 = -std::expm1(-t);
  const double lambda5 = t < 1e-3 ? t * t * (0.5 + t * (-1.0 / 3.0 + t * (0.125 - t / 30.0))) : lambda3 - t * decay;
  const double lambda7 = lambda5 - 0.6 * t * t * decay;
  const double scale = c / (rr * r);
  f[1] -= scale * lambda3;
  f[2] += 3.0 * scale * lambda5 / rr;
  f[3] -= 15.0 * scale * lambda7 / (rr * rr);
  // the next member of the recursion lambda_{2n+1} = lambda_{2n-1} - r lambda_{2n-1}' / (2n - 1)
  const double lambda9 = lambda7 + (3.0 / 35.0) * (1.0 - 3.0 * t) * t * t * decay;
  f[4] += 105.0 * scale * lambda9 / (rr * rr * rr);
  return f;
}

// The point source uses its polarizability volume. A permanent bond carries
// the mean of the endpoint volumes. For a point with no volume of its own,
// use the responding site's volume (single-cloud limit). No Coulomb coupling
// enters the width. The caller applies the permanent source strength once.
inline std::array<double, 5> permanentRadial(const ForceField& ff, double rr, const Atom& probe,
                                             const Atom& first, const Atom& last)
{
  const auto& types = ff.pseudoAtoms;
  const double a = types[probe.type].polarizability;
  const double b = 0.5 * (types[first.type].polarizability + types[last.type].polarizability);
  const double volume = a > 0.0 && b > 0.0 ? std::sqrt(a * b) : std::max(a, b);
  // Two sites without a polarizability have no screening, and the tensor of point charges, which is taken as it
  // is: at a distance of nought it divides by that distance, and these factors are put in the place of those of
  // the Coulomb pair, which are nought there and are taken at 1e-10 Angstrom below it ('potentialCoulomb'). Two
  // such sites on top of each other (sites without Van der Waals interaction, which nothing keeps apart) then
  // put an infinity times a displacement of nought, which is not a number, into the electric field, where no
  // later move takes it out. The same two rules hold here.
  if (!(volume > 0.0))
  {
    if (!(rr > 0.0)) return {};
    return DipoleTensor::radial(ff.EwaldAlpha, std::max(rr, 1.0e-20), false);
  }
  return dampedRadial(ff.EwaldAlpha, rr, ff.settings.polarization.thole / volume);
}

// Replace only the field derivatives. Permanent-permanent energies, forces
// and the primary-molecule Ewald exclusions retain their original factors.
template <typename Factors>
inline Factors fieldFactors(const ForceField& ff, double rr, const Atom& probe, const Atom& first, const Atom& last,
                            Factors raw)
{
  if (!ff.dampPermanentField()) return raw;
  const auto f = permanentRadial(ff, rr, probe, first, last);
  raw.firstDerivativeFactor = f[1];
  if constexpr (requires { raw.secondDerivativeFactor; }) raw.secondDerivativeFactor = f[2];
  if constexpr (requires { raw.thirdDerivativeFactor; }) raw.thirdDerivativeFactor = f[3];
  return raw;
}

// Standalone field requests need only one set of factors. Pair kernels
// that also evaluate permanent energies use the overload above.
template <std::size_t Order>
inline auto fieldFactors(const ForceField& ff, double rr, const Atom& probe, const Atom& first, const Atom& last)
{
  if (ff.dampPermanentField())
    return fieldFactors(ff, rr, probe, first, last, Potentials::PairDerivatives<Order>{});
  return Potentials::potentialCoulomb<Order>(ff, 1.0, 1.0, std::sqrt(rr), 1.0, 1.0);
}
}  // namespace Interactions::Polarization
