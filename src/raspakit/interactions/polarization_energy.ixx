module;

export module interactions_polarization_energy;

import atom;
import double3;
import forcefield;
import units;

export namespace Interactions
{
// The target decouples with its Coulomb scaling. Use an explicit scale
// for a coupling derivative or the difference of two lambda values.
inline double scaledPolarizability(const ForceField& ff, const Atom& atom, double scale)
{
  return scale * ff.pseudoAtoms[atom.type].polarizability / Units::CoulombicConversionFactor;
}

inline double scaledPolarizability(const ForceField& ff, const Atom& atom)
{
  return scaledPolarizability(ff, atom, atom.scalingCoulomb);
}

// (a site without polarizability has no such energy, whatever its field is: nought times a field that is not a
// number is not a number, and took the energy of every later move with it)
inline double polarizationEnergy(const ForceField& ff, const Atom& atom, const double3& field)
{
  const double polarizability = scaledPolarizability(ff, atom);
  if (polarizability == 0.0) return 0.0;
  return -0.5 * polarizability * field.length_squared();
}
}  // namespace Interactions
