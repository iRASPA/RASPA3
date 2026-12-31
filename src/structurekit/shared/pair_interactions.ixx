module;

export module pair_interactions;

import std;

// What one atom of the structure does to one atom of the probe, for every pair of types that can meet, and
// nothing else that a force field happens to know.
//
// A force field is a large object with a mixing rule, a charge method, Ewald parameters, tail corrections and
// a temperature, and none of that is a question about a pore. The routines here ask three numbers of a pair
// and two cutoffs of the whole, so what they are given is those numbers, already mixed, already shifted, in a
// square table indexed by type. The mixing rule stays where it belongs, in whatever built this, and is
// applied once rather than being reapplied here in a way that might not agree.
//
// Everything is in the internal units of the caller. Sizes are in Ångström, strengths and shifts in whatever
// energy unit the report headers are later written in.
export struct PairParameters
{
  double sizeParameter{0.0};      // σ, Å
  double strengthParameter{0.0};  // ε
  double shift{0.0};              // what is subtracted so the potential reaches the cutoff at zero
};

export struct PairInteractions
{
  std::size_t numberOfTypes{0};

  // Per type, for the report headers and for the charge a probe site carries.
  std::vector<std::string> names;
  std::vector<double> charges;

  // Row-major over (type, type), so `numberOfTypes * numberOfTypes` long. Symmetric in practice, but stored
  // in full because that is what an indexed lookup in an inner loop wants.
  std::vector<PairParameters> parameters;

  double cutOffVDW{12.0};
  double cutOffCoulomb{12.0};

  // Row-major like `parameters`: the name of the form of a pair that is not the Lennard-Jones 12-6 pair of its
  // size and strength, truncated or shifted at the cutoff, which is the only pair that is evaluated here. Empty
  // for a pair that is, and for no interaction; empty altogether when every pair is. A table held three numbers
  // of a pair and not what they were numbers of: a Buckingham or a Morse pair, which has no sigma and no epsilon,
  // came in as no interaction at all (every atom of radius nought, every energy nought), a 9-6, exp-6 or
  // repulsive pair as the 12-6 pair of its zero crossing and well depth, and a switched or force-shifted pair as
  // the plain one. A geometric route can read the size of the second kind and of the third; an energy route can
  // evaluate none of the three, and says so (`lennardJones`), as a geometric route does of a pair with a form
  // and no size (`radius`).
  std::vector<std::string> otherForms;

  // The pair of two types, and the pair of a type with itself. The second is what a probe's own size and
  // strength are read from, before any mixing.
  const PairParameters& operator()(std::size_t row, std::size_t column) const
  {
    return parameters[row * numberOfTypes + column];
  }
  const PairParameters& operator[](std::size_t row) const { return parameters[row * numberOfTypes + row]; }

  // The pair of two types for a route that works out its energy: refused when it is of another form than the one
  // that is evaluated.
  const PairParameters& lennardJones(std::size_t row, std::size_t column) const
  {
    if (!otherForms.empty() && !otherForms[row * numberOfTypes + column].empty()) refuseEnergyOf(row, column);
    return parameters[row * numberOfTypes + column];
  }

  // The radius of a type for a route that takes the atoms for hard spheres, half the size of the pair with
  // itself: nought for a type without interaction, refused for one with an interaction of a form without a size.
  double radius(std::size_t type) const
  {
    const PairParameters& self = parameters[type * numberOfTypes + type];
    if (!otherForms.empty() && !otherForms[type * numberOfTypes + type].empty() && !(self.sizeParameter > 0.0))
    {
      refuseSizeOf(type);
    }
    return 0.5 * self.sizeParameter;
  }

  [[noreturn]] void refuseEnergyOf(std::size_t row, std::size_t column) const;
  [[noreturn]] void refuseSizeOf(std::size_t type) const;

  // The index of a named type, or nothing when the name is not one of them. This is how a probe named on a
  // command line becomes a row of the table.
  std::optional<std::size_t> findType(const std::string& name) const;

  // The probe that labels a surface reachable or sealed, which is helium whatever the surface is measured with. A
  // surface probe smaller than helium reaches everything helium does and more, and is then its own label; so is any
  // probe of a table that has no helium. A probe that the table does not have ('probe-N2', the name an unchosen probe
  // of the command line falls back to) has no size to compare: helium is there then, and it labels.
  std::string reachabilityProbe(const std::string& surfaceProbe) const;

  // Append a spherical, uncharged LJ probe that is not part of any force-field table: one new type whose
  // self-term is (`size`, `strength`) and whose cross terms with every existing type are Lorentz–Berthelot.
  // Shifts are filled when the table already carries them (a shifted cutoff), otherwise left at zero.
  // `strength` and `shift` use the same energy units as the rest of the table. Returns the new type index.
  // If `name` is already present it is replaced in place so a CLI can rebuild the ephemeral probe once.
  //
  // `form` names the potential the size and the strength are of where that is not the Lennard-Jones pair (a
  // probe given a size on the command line and the strength of a type of the force field, whose own pair is
  // switched or a 9-6 pair): the probe's pair with itself and with every type then carries that name, so that a
  // geometric route reads the size and an energy route refuses the pair, as for the types of the table.
  std::size_t addSphericalProbe(std::string name, double strength, double size, std::string form = {});

  // The same table with every size multiplied by `factor`: for a geometric analysis that takes an atom to be as
  // large as the distance at which its well is deepest, 2^(1/6) σ, rather than the distance at which its
  // potential crosses zero. A mixed size is a mean of two sizes under any of the mixing rules, so scaling the
  // table scales every contact distance and every radius read off it, the probe's with the atoms'.
  //
  // It is a table of sizes and no longer one of interactions: the strengths and the shifts are left as they
  // were and belong to the sizes they were mixed with, so an energy worked out from what comes back is the
  // energy of nothing. It is for the routes that read sizes alone.
  PairInteractions withSizesScaledBy(double factor) const;
};
