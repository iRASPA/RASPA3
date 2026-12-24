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

inline double polarizationEnergy(const ForceField& ff, const Atom& atom, const double3& field)
{
  return -0.5 * scaledPolarizability(ff, atom) * field.length_squared();
}
}  // namespace Interactions
