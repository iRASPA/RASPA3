module;

export module framework_pairs;

import std;
import atom;
import double3;
import double3x3;
import int3;
import simulationbox;
import forcefield;
import framework;
import framework_neighbors;
import intra_molecular_exclusions;
import intra_molecular_potentials;
import van_der_waals_potential;
import coulomb_potential;
import potential_pair_derivatives;
import potential_pair_vdw;
import potential_pair_coulomb;
import potential_intra_pair;

export namespace Interactions
{
// Views are for immediate use and valid until the next topology lookup on this thread.
std::span<const std::array<std::uint32_t, 2>> frameworkChargePairs(const Framework& host);
std::span<const std::array<std::size_t, 2>> explicitFramework14Pairs(const Framework& host);

inline bool isFramework14Pair(std::span<const std::array<std::size_t, 2>> pairs, std::size_t i, std::size_t j)
{
  return std::ranges::binary_search(pairs, std::array{std::min(i, j), std::max(i, j)});
}

struct FrameworkPair
{
  std::size_t a, b;
  std::array<int3, 2> images;
  double3 dr;
};

// One image and scaling convention for energy, forces, strain, Hessian and phonons.
template <std::size_t Order, typename Visit>
void forEachFrameworkPair(const ForceField& ff, const Framework& host, const SimulationBox& box,
                          std::span<const Atom> atoms, Visit visit)
{
  const auto& terms = host.intraMolecularPotentials;
  const double vdw2 = ff.cutOffFrameworkVDW * ff.cutOffFrameworkVDW;
  const double coul2 = ff.cutOffCoulomb * ff.cutOffCoulomb;
  const auto evaluate = [&](const FrameworkPair& pair, bool is14, double vdw, double coul, double qa, double qb)
  {
    const double rr = double3::dot(pair.dr, pair.dr);
    if (vdw != 0.0 && rr < vdw2)
      visit(pair, Potentials::potentialVDW<Order>(ff.pair(atoms[pair.a].type, atoms[pair.b].type, is14),
                                                 1.0, 1.0, rr), vdw, false);
    if (!ff.useCharge || coul == 0.0) return;
    if (is14 && coul != 1.0)
      visit(pair, Potentials::frameworkScaledPairCoulomb<Order>(ff, coul, std::sqrt(rr), qa, qb), 1.0, true);
    else if (rr < coul2)
      visit(pair, Potentials::potentialCoulomb<Order>(ff, 1.0, 1.0, std::sqrt(rr), qa, qb), coul, true);
  };
  const auto shifted = [&](std::size_t i, int3 shift)
  {
    return atoms[i].position + box.cell * double3(shift.x, shift.y, shift.z);
  };
  // The image that rounding the fractional separation gives. It is the shortest image up to half the smallest
  // perpendicular width of the cell, and the centre of the shells that hold every image inside a cutoff.
  const auto rounded = [&](std::size_t i, std::size_t j)
  {
    const double3 s = box.inverseCell * (atoms[i].position - atoms[j].position);
    return int3(static_cast<int>(std::round(s.x)), static_cast<int>(std::round(s.y)), static_cast<int>(std::round(s.z)));
  };
  // The shortest image, which is the bonded one of an excluded or scaled pair (Framework::periodicImageShift,
  // bondedPartnersAreNearestImages). Beyond half the smallest perpendicular width a skewed cell can hold a shorter
  // image than the rounded one: in a hexagonal cell of 8 A a pair at (0.4, 3.8, 0) A rounds to the image at 5.4 A.
  // The bonded partner then got the full pair interaction and its scaling went to an image that is not bonded.
  const double range2 = box.minimumImageRangeSquared();
  const auto shortestFrom = [&](std::size_t i, std::size_t j, int3 shift)
  {
    if (box.type == SimulationBox::Type::Rectangular) return shift;
    const double3 wrapped = atoms[i].position - shifted(j, shift);
    if (double3::dot(wrapped, wrapped) <= range2) return shift;
    const double3 s = box.inverseCell * (wrapped - box.shortestImage(wrapped, range2));
    return shift + int3(static_cast<int>(std::round(s.x)), static_cast<int>(std::round(s.y)),
                        static_cast<int>(std::round(s.z)));
  };
  const auto nearest = [&](std::size_t i, std::size_t j) { return shortestFrom(i, j, rounded(i, j)); };
  if (!host.usesImplicitPairs())
  {
    // Preserve listed charges, scaling and replicated images in older archives and custom frameworks.
    const auto pairs14 = explicitFramework14Pairs(host);
    const auto listed = [&](const auto& potentials, bool charge)
    {
      const auto& shifts = host.intraMolecularImageShifts;
      const auto& images = charge ? shifts.coulombs : shifts.vanDerWaals;
      const bool replicated = charge ? shifts.coulombsReplicated : shifts.vanDerWaalsReplicated;
      for (std::size_t k = 0; k < potentials.size(); ++k)
      {
        const auto& term = potentials[k];
        const auto [i, j] = term.identifiers;
        const auto image = replicated ? images[k] : std::array{int3{}, nearest(i, j)};
        const double3 dr = shifted(i, image[0]) - shifted(j, image[1]);
        bool is14 = isFramework14Pair(pairs14, i, j);
        if constexpr (requires { term.pair14; }) is14 |= term.pair14;
        if (is14 && replicated)
        {
          const double3 minimum = box.shortestImage(dr, range2);
          is14 = double3::dot(dr, dr) <= double3::dot(minimum, minimum) * (1.0 + 1.0e-10);
        }
        const FrameworkPair pair{i, j, image, dr};
        if constexpr (requires { term.chargeA; })
          evaluate(pair, is14, 0.0, term.scaling, term.chargeA, term.chargeB);
        else
          evaluate(pair, is14, term.scaling, 0.0, 0.0, 0.0);
      }
    };
    listed(terms.vanDerWaals, false);
    if (ff.useCharge) listed(terms.coulombs, true);
    return;
  }

  const auto& topology = terms.exclusions;
  const auto& images = host.intraMolecularImageShifts;
  const double cutoff = std::max(ff.cutOffFrameworkVDW, ff.useCharge ? ff.cutOffCoulomb : 0.0);
  const double replicaCutoff = std::max(images.vanDerWaalsReplicated ? ff.cutOffFrameworkVDW : 0.0,
                                      images.coulombsReplicated && ff.useCharge ? ff.cutOffCoulomb : 0.0);
  const double3 widths = box.perpendicularWidths();
  const auto shells = [&](double width) { return static_cast<int>(std::floor(replicaCutoff / width + 0.5)); };
  const int3 shell(shells(widths.x), shells(widths.y), shells(widths.z));
  const auto emit = [&](std::size_t i, std::size_t j, int3 shift, bool is14, double vdw, double coul)
  {
    evaluate({i, j, {int3{}, shift}, atoms[i].position - shifted(j, shift)}, is14, vdw, coul,
             atoms[i].charge, atoms[j].charge);
  };
  // Every image inside the replica cutoff but 'primary', which the caller excludes, scales or emits itself. The
  // shells are around the rounded image 'origin': an image n cells from it is at least (|n_k| - 1/2) w_k away.
  const auto replicas = [&](std::size_t i, std::size_t j, int3 origin, int3 primary)
  {
    for (int x = -shell.x; x <= shell.x; ++x)
      for (int y = -shell.y; y <= shell.y; ++y)
        for (int z = -shell.z; z <= shell.z; ++z)
        {
          const int3 image = origin + int3(x, y, z);
          if (image == primary) continue;
          if (i == j && std::array{x, y, z} < std::array{0, 0, 0}) continue;
          emit(i, j, image, false, images.vanDerWaalsReplicated, images.coulombsReplicated);
        }
  };

  frameworkVerletList().visitPairs(atoms, box, cutoff, [&](std::size_t i, std::size_t j)
  {
    if (host.isFixedAtom(i) && host.isFixedAtom(j)) return;
    const bool excluded = topology.isExcludedFromPairList(i, j);
    if (excluded && replicaCutoff == 0.0) return;
    const int3 origin = rounded(i, j);
    const int3 shift = shortestFrom(i, j, origin);
    if (!excluded) emit(i, j, shift, false, 1.0, 1.0);
    if (replicaCutoff > 0.0) replicas(i, j, origin, shift);
  });
  if (replicaCutoff > 0.0)
    for (std::size_t i = 0; i < atoms.size(); ++i)
      if (!host.isFixedAtom(i)) replicas(i, i, int3{}, int3{});

  // The scaled Coulomb interaction can extend beyond the real-space cutoff.
  for (const auto& pair : topology.scaledPairs)
    emit(pair.atomA, pair.atomB, nearest(pair.atomA, pair.atomB), pair.pair14, pair.scalingVDW, pair.scalingCoulomb);
}
}
