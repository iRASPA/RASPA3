module;

module energy_well_field;

import std;

import int3;
import uint3;
import double3;
import double3x3;
import unit_cell;
import crystal;
import pair_interactions;
import blocking_spheres;
import energy_shared_linear_probe;
import energy_shared_electrostatic_potential_grid;
import energy_shared_well_field;
import energy_shared_blocking_mask;
import structure_parallel;

namespace
{
double smoothPotentialAt(std::span<const float> smoothPotential, double3 s, uint3 gridSize)
{
  s.x -= std::floor(s.x);
  s.y -= std::floor(s.y);
  s.z -= std::floor(s.z);

  double3 scaled(s.x * static_cast<double>(gridSize.x), s.y * static_cast<double>(gridSize.y),
                 s.z * static_cast<double>(gridSize.z));

  std::size_t lowX = static_cast<std::size_t>(std::floor(scaled.x)) % gridSize.x;
  std::size_t lowY = static_cast<std::size_t>(std::floor(scaled.y)) % gridSize.y;
  std::size_t lowZ = static_cast<std::size_t>(std::floor(scaled.z)) % gridSize.z;

  double fracX = scaled.x - std::floor(scaled.x);
  double fracY = scaled.y - std::floor(scaled.y);
  double fracZ = scaled.z - std::floor(scaled.z);

  std::size_t highX = (lowX + 1) % gridSize.x;
  std::size_t highY = (lowY + 1) % gridSize.y;
  std::size_t highZ = (lowZ + 1) % gridSize.z;

  auto at = [&](std::size_t i, std::size_t j, std::size_t k)
  { return static_cast<double>(smoothPotential[(k * gridSize.y + j) * gridSize.x + i]); };
  auto mix = [](double a, double b, double t) { return a + t * (b - a); };

  double c00 = mix(at(lowX, lowY, lowZ), at(highX, lowY, lowZ), fracX);
  double c10 = mix(at(lowX, highY, lowZ), at(highX, highY, lowZ), fracX);
  double c01 = mix(at(lowX, lowY, highZ), at(highX, lowY, highZ), fracX);
  double c11 = mix(at(lowX, highY, highZ), at(highX, highY, highZ), fracX);

  return mix(mix(c00, c10, fracY), mix(c01, c11, fracY), fracZ);
}

struct AtomImage
{
  double3 cartesian{};
  std::size_t atom{0};
};

struct Neighbourhood
{
  UnitCell unitCell{};
  std::vector<double3> positions{};
  std::vector<ProbeSite> sites{};
  std::vector<SitePair> pairs{};
  std::vector<double3> axes{};
  std::vector<double3> fractionalOffsets{};
  std::size_t numberOfOrientations{1};
  double thermalEnergy{0.0};
  double halfSpan{0.0};
  double extraReach{0.0};
  std::vector<BlockingSphere> spheres{};
  int3 shells{0, 0, 0};
  double cutOff{12.0};
  double cutOffSquared{144.0};
  double longestCutOff{12.0};
  double ceiling{0.0};
  double blockedEnergyPerAngstrom{0.0};
  double3 widths{};

  bool useCharges{false};
  double coulombCutOffSquared{0.0};
  double dummyCore2{wellDummyCoreRadius * wellDummyCoreRadius};
  ScreenedCoulomb screened{};
  std::span<const float> smoothPotential{};
  uint3 potentialGridSize{0, 0, 0};

  // Linked cells over the replicated atom images. Built once per neighbourhood (and again when
  // widenFor changes the shell count); gather then only opens bins that can hold a neighbour.
  std::vector<AtomImage> images{};
  int3 cellCount{1, 1, 1};
  int3 cellSpan{0, 0, 0};
  double3 cellOrigin{0.0, 0.0, 0.0};
  double3 cellScale{1.0, 1.0, 1.0};  // bins per fractional unit along each axis of the domain
  std::vector<std::size_t> cellOffset{};
  std::vector<std::size_t> cellImages{};

  void rebuildCells()
  {
    this->images.clear();
    this->cellOffset.clear();
    this->cellImages.clear();

    const double reach = this->longestCutOff + this->halfSpan + this->extraReach;
    if (this->positions.empty() || !(reach > 0.0))
    {
      this->cellCount = int3(1, 1, 1);
      this->cellSpan = int3(0, 0, 0);
      this->cellOffset = {0, 0};
      return;
    }

    // Replicate far enough that every atom image within `reach` of a point in the
    // primary cell is present. ceil(reach / width) is the geometric padding; at least
    // one shell keeps the periodic minimum-image case when the cutoff is small.
    const int3 pad(
        std::max(static_cast<std::int32_t>(std::ceil(reach / std::max(this->widths.x, 1.0e-12))), std::int32_t{1}),
        std::max(static_cast<std::int32_t>(std::ceil(reach / std::max(this->widths.y, 1.0e-12))), std::int32_t{1}),
        std::max(static_cast<std::int32_t>(std::ceil(reach / std::max(this->widths.z, 1.0e-12))), std::int32_t{1}));

    this->images.reserve(this->positions.size() * static_cast<std::size_t>(2 * pad.x + 1) *
                         static_cast<std::size_t>(2 * pad.y + 1) * static_cast<std::size_t>(2 * pad.z + 1));
    for (std::size_t iatom = 0; iatom < this->positions.size(); ++iatom)
    {
      for (std::int32_t a = -pad.x; a <= pad.x; ++a)
      {
        for (std::int32_t b = -pad.y; b <= pad.y; ++b)
        {
          for (std::int32_t c = -pad.z; c <= pad.z; ++c)
          {
            double3 fractional =
                this->positions[iatom] + double3(static_cast<double>(a), static_cast<double>(b), static_cast<double>(c));
            this->images.push_back(AtomImage{this->unitCell.cell * fractional, iatom});
          }
        }
      }
    }

    // Fractional domain covering every replicated image: [-pad, 1 + pad] on each axis.
    this->cellOrigin =
        double3(-static_cast<double>(pad.x), -static_cast<double>(pad.y), -static_cast<double>(pad.z));
    const double3 domain(1.0 + 2.0 * static_cast<double>(pad.x), 1.0 + 2.0 * static_cast<double>(pad.y),
                         1.0 + 2.0 * static_cast<double>(pad.z));

    // Aim for bins about one cutoff on a side so a gather opens a small stencil. Perpendicular
    // widths turn the fractional domain into Ångströms without assuming an orthogonal cell.
    auto binsAlong = [&](double lengthFrac, double widthAngstrom) -> std::int32_t
    {
      double domainAngstrom = lengthFrac * widthAngstrom;
      return std::max(std::int32_t{1}, static_cast<std::int32_t>(std::ceil(domainAngstrom / reach)));
    };
    this->cellCount = int3(binsAlong(domain.x, this->widths.x), binsAlong(domain.y, this->widths.y),
                           binsAlong(domain.z, this->widths.z));
    this->cellScale = double3(static_cast<double>(this->cellCount.x) / domain.x,
                              static_cast<double>(this->cellCount.y) / domain.y,
                              static_cast<double>(this->cellCount.z) / domain.z);

    const double binWidthX = domain.x / static_cast<double>(this->cellCount.x) * this->widths.x;
    const double binWidthY = domain.y / static_cast<double>(this->cellCount.y) * this->widths.y;
    const double binWidthZ = domain.z / static_cast<double>(this->cellCount.z) * this->widths.z;
    // +1 covers a query sitting on a bin face; +1 more absorbs the triclinic gap between
    // perpendicular-width bounds and true Cartesian distance.
    this->cellSpan =
        int3(static_cast<std::int32_t>(std::ceil(reach / std::max(binWidthX, 1.0e-12))) + 2,
             static_cast<std::int32_t>(std::ceil(reach / std::max(binWidthY, 1.0e-12))) + 2,
             static_cast<std::int32_t>(std::ceil(reach / std::max(binWidthZ, 1.0e-12))) + 2);

    const std::size_t nCells = static_cast<std::size_t>(this->cellCount.x) *
                               static_cast<std::size_t>(this->cellCount.y) *
                               static_cast<std::size_t>(this->cellCount.z);
    std::vector<std::size_t> counts(nCells, 0);
    auto binIndex = [&](const double3 &cartesian) -> std::size_t
    {
      double3 fractional = this->unitCell.inverseCell * cartesian;
      std::int32_t bx = static_cast<std::int32_t>(std::floor((fractional.x - this->cellOrigin.x) * this->cellScale.x));
      std::int32_t by = static_cast<std::int32_t>(std::floor((fractional.y - this->cellOrigin.y) * this->cellScale.y));
      std::int32_t bz = static_cast<std::int32_t>(std::floor((fractional.z - this->cellOrigin.z) * this->cellScale.z));
      bx = std::clamp(bx, 0, this->cellCount.x - 1);
      by = std::clamp(by, 0, this->cellCount.y - 1);
      bz = std::clamp(bz, 0, this->cellCount.z - 1);
      return (static_cast<std::size_t>(bz) * static_cast<std::size_t>(this->cellCount.y) +
              static_cast<std::size_t>(by)) *
                 static_cast<std::size_t>(this->cellCount.x) +
             static_cast<std::size_t>(bx);
    };

    for (const AtomImage &image : this->images) ++counts[binIndex(image.cartesian)];

    this->cellOffset.resize(nCells + 1);
    this->cellOffset[0] = 0;
    for (std::size_t i = 0; i < nCells; ++i) this->cellOffset[i + 1] = this->cellOffset[i] + counts[i];
    this->cellImages.resize(this->images.size());
    std::vector<std::size_t> cursor(this->cellOffset.begin(), this->cellOffset.end() - 1);
    for (std::size_t i = 0; i < this->images.size(); ++i)
    {
      std::size_t bin = binIndex(this->images[i].cartesian);
      this->cellImages[cursor[bin]++] = i;
    }
  }

  void widenFor(double distance)
  {
    this->extraReach = distance;
    double reach = this->longestCutOff + this->halfSpan + distance;
    this->shells = int3(static_cast<std::int32_t>(std::floor(reach / this->widths.x + 0.5)),
                        static_cast<std::int32_t>(std::floor(reach / this->widths.y + 0.5)),
                        static_cast<std::int32_t>(std::floor(reach / this->widths.z + 0.5)));
    this->rebuildCells();
  }

  std::pair<double *, double *> scratch() const
  {
    static thread_local std::vector<double> buffer;
    if (buffer.size() < 2 * this->numberOfOrientations) buffer.assign(2 * this->numberOfOrientations, 0.0);
    return {buffer.data(), buffer.data() + this->numberOfOrientations};
  }

  const std::vector<NearbyImage> &gather(double3 centre) const
  {
    static thread_local std::vector<NearbyImage> nearby;
    nearby.clear();
    this->forEachNearby(centre, [&](double3 dr, std::size_t atom) { nearby.push_back(NearbyImage{dr, atom}); });
    return nearby;
  }

  // One site at the centre of mass, no charge, one orientation: energy, Apollonius clearance and
  // softmin reliability in two cell-list walks with no NearbyImage vector and none of the
  // multi-orientation bookkeeping. This is the Argon / probe-He / --probe-size-parameter path.
  bool isSphericalUncharged() const
  {
    return !this->useCharges && this->numberOfOrientations == 1 && this->sites.size() == 1 &&
           this->sites[0].dispersion && this->sites[0].offset == 0.0;
  }

  void sampleSpherical(double3 centre, double &energy, double &clearance, double &reliability) const
  {
    energy = 0.0;
    clearance = 1.0e10;
    reliability = 1.0;

    static thread_local std::vector<NearbyImage> nearby;
    nearby.clear();
    bool overlap = false;
    this->forEachNearby(centre,
                        [&](double3 dr, std::size_t atom)
                        {
                          nearby.push_back(NearbyImage{dr, atom});
                          const SitePair &pair = this->pairs[atom];
                          const double rr = double3::dot(dr, dr);
                          if (!(rr < this->cutOffSquared)) return;
                          const double clamped = std::max(rr, 1.0e-8);
                          const double ratio = pair.sigma2 / clamped;
                          const double ratio3 = ratio * ratio * ratio;
                          const double pairEnergy = pair.epsilon4 * ratio3 * (ratio3 - 1.0) - pair.shift;
                          if (pairEnergy >= this->ceiling) overlap = true;
                          energy += std::min(pairEnergy, this->ceiling);
                          // a pair without dispersion has no wall: it sets no clearance
                          if (pair.epsilon4 > 0.0) clearance = std::min(clearance, std::sqrt(clamped) - pair.contact);
                        });

    // Each pair is held to the ceiling, and so is their sum, as the molecular route and the device both do:
    // a voxel on top of several atoms is at the ceiling, not several times it.
    // A pair at the ceiling is an overlap, and the site is at the ceiling outright (the rule of the molecular
    // route, of the device and of the vertex refinement): summed with the attraction of the atoms around it, a
    // voxel inside an atom came out below the ceiling.
    energy = overlap ? this->ceiling : std::min(energy, this->ceiling);

    if (!(clearance < 1.0e9) || clearance < -0.5)
    {
      // No neighbour, or deep inside a wall: not a medial / filament voxel.
      reliability = clearance < -0.5 ? 1.0 : 0.0;
      return;
    }

    double3 directionSum{};
    double weightSum = 0.0;
    for (const NearbyImage &image : nearby)
    {
      const SitePair &pair = this->pairs[image.atom];
      const double r = image.dr.length();
      if (!(r > 1.0e-6) || !(pair.epsilon4 > 0.0)) continue;
      const double weighted = r - pair.contact;
      if (weighted - clearance > 6.0 * wellSoftminTau) continue;
      const double w = std::exp(-(weighted - clearance) / wellSoftminTau);
      directionSum += (-image.dr / r) * w;
      weightSum += w;
    }
    if (!(weightSum > 0.0))
    {
      reliability = 0.0;
      return;
    }
    reliability = directionSum.length() / weightSum;
  }

  template <typename Visitor>
  void forEachNearby(double3 centre, Visitor &&visit) const
  {
    if (this->images.empty()) return;

    const double reach = this->longestCutOff + this->halfSpan + this->extraReach;
    const double reachSquared = reach * reach;
    const double3 centreCartesian = this->unitCell.cell * centre;

    std::int32_t cx = static_cast<std::int32_t>(std::floor((centre.x - this->cellOrigin.x) * this->cellScale.x));
    std::int32_t cy = static_cast<std::int32_t>(std::floor((centre.y - this->cellOrigin.y) * this->cellScale.y));
    std::int32_t cz = static_cast<std::int32_t>(std::floor((centre.z - this->cellOrigin.z) * this->cellScale.z));
    cx = std::clamp(cx, 0, this->cellCount.x - 1);
    cy = std::clamp(cy, 0, this->cellCount.y - 1);
    cz = std::clamp(cz, 0, this->cellCount.z - 1);

    const std::int32_t x0 = std::max(0, cx - this->cellSpan.x);
    const std::int32_t x1 = std::min(this->cellCount.x - 1, cx + this->cellSpan.x);
    const std::int32_t y0 = std::max(0, cy - this->cellSpan.y);
    const std::int32_t y1 = std::min(this->cellCount.y - 1, cy + this->cellSpan.y);
    const std::int32_t z0 = std::max(0, cz - this->cellSpan.z);
    const std::int32_t z1 = std::min(this->cellCount.z - 1, cz + this->cellSpan.z);

    for (std::int32_t bz = z0; bz <= z1; ++bz)
    {
      for (std::int32_t by = y0; by <= y1; ++by)
      {
        for (std::int32_t bx = x0; bx <= x1; ++bx)
        {
          const std::size_t bin =
              (static_cast<std::size_t>(bz) * static_cast<std::size_t>(this->cellCount.y) +
               static_cast<std::size_t>(by)) *
                  static_cast<std::size_t>(this->cellCount.x) +
              static_cast<std::size_t>(bx);
          for (std::size_t slot = this->cellOffset[bin]; slot < this->cellOffset[bin + 1]; ++slot)
          {
            const AtomImage &image = this->images[this->cellImages[slot]];
            double3 dr = centreCartesian - image.cartesian;
            if (double3::dot(dr, dr) >= reachSquared) continue;
            visit(dr, image.atom);
          }
        }
      }
    }
  }

  template <bool WithCharges, bool WantClearance, bool WithLJ>
  void addPair(double rr, const SitePair &pair, bool dispersion, double &total, double &nearest,
               char *skipSmooth, char *dummyHit, char *overlapHit) const
  {
    if constexpr (WithLJ)
    {
      if (dispersion && rr < this->cutOffSquared)
      {
        double clamped = std::max(rr, 1.0e-8);
        double ratio = pair.sigma2 / clamped;
        double ratio3 = ratio * ratio * ratio;
        const double pairEnergy = pair.epsilon4 * ratio3 * (ratio3 - 1.0) - pair.shift;
        total += std::min(pairEnergy, this->ceiling);

        // A pair is an overlap when its dispersion has reached the ceiling, and not before. Sigma is where the
        // pair energy crosses nought, not a wall: a site a little inside it costs a few epsilon, a pose like
        // that is sampled, and its electrostatics belong to it as much as its dispersion does.
        if (overlapHit != nullptr && pairEnergy >= this->ceiling) *overlapHit = 1;

        // a pair without dispersion (epsilon 0) has no wall: it sets no clearance
        if constexpr (WantClearance)
        {
          if (pair.epsilon4 > 0.0) nearest = std::min(nearest, std::sqrt(clamped) - pair.contact);
        }
      }
    }

    // A charge with no dispersion against this atom has no wall of its own to keep its 1/r off the nucleus,
    // so it is given a floor of one Ångström, which is not a contact wall. That is a massless charge site
    // (N_com) against every atom, and a dispersing site against an atom it has only charge in common with.
    // A pair that does have dispersion needs none: its r^-12 outruns any 1/r long before the ceiling.
    // An atom without a charge has no 1/r to be kept off, and no floor: the site is not held from it at all.
    const bool chargeOnly = (!dispersion || pair.epsilon4 == 0.0) && pair.chargeProduct != 0.0;
    const bool dummyCore = chargeOnly && rr < this->dummyCore2;
    if (dummyCore)
    {
      if (dummyHit != nullptr) *dummyHit = 1;
      if (skipSmooth != nullptr) *skipSmooth = 1;
    }

    if constexpr (WithCharges)
    {
      if (!dummyCore && rr < this->coulombCutOffSquared && pair.chargeProduct != 0.0)
      {
        total += std::min(pair.chargeProduct * this->screened.at(rr), this->ceiling);
      }
    }
  }

  template <bool WithCharges, bool WantClearance, bool WithLJ>
  void walkAll(const std::vector<NearbyImage> &nearby, double3 shift, double *energies, double *clearances,
               char *skipSmooth, char *dummyHit, char *overlapHit, const char *skipElectro) const
  {
    const std::size_t numberOfSites = this->sites.size();
    const std::size_t orientations = this->numberOfOrientations;
    const double3 *directions = this->axes.data();

    std::fill(energies, energies + orientations, 0.0);
    if constexpr (WantClearance) std::fill(clearances, clearances + orientations, 1.0e10);
    if (dummyHit != nullptr) std::fill(dummyHit, dummyHit + orientations, 0);
    if (overlapHit != nullptr) std::fill(overlapHit, overlapHit + orientations, 0);

    double commonEnergy = 0.0;
    double commonClearance = 1.0e10;
    static thread_local std::vector<char> commonSkip;
    static thread_local std::vector<char> commonDummy;
    static thread_local std::vector<char> commonOverlap;
    commonSkip.assign(numberOfSites, 0);
    commonDummy.assign(numberOfSites, 0);
    commonOverlap.assign(numberOfSites, 0);

    const double outerReach = this->longestCutOff + this->halfSpan;
    const double outerReachSquared = outerReach * outerReach;

    for (const NearbyImage &image : nearby)
    {
      const double3 base = image.dr + shift;
      if (double3::dot(base, base) > outerReachSquared) continue;

      const SitePair *here = this->pairs.data() + image.atom * numberOfSites;

      for (std::size_t s = 0; s < numberOfSites; ++s)
      {
        const SitePair pair = here[s];
        const double offset = this->sites[s].offset;
        const bool dispersion = this->sites[s].dispersion;

        if (offset == 0.0)
        {
          this->addPair<WithCharges, WantClearance, WithLJ>(double3::dot(base, base), pair, dispersion, commonEnergy,
                                                            commonClearance, commonSkip.data() + s,
                                                            commonDummy.data() + s, commonOverlap.data() + s);
          continue;
        }

        for (std::size_t o = 0; o < orientations; ++o)
        {
          if (skipElectro != nullptr && skipElectro[o]) continue;
          double3 d = base + offset * directions[o];
          char *skip = skipSmooth == nullptr ? nullptr : skipSmooth + o * numberOfSites + s;
          char *dummy = dummyHit == nullptr ? nullptr : dummyHit + o;
          char *overlap = overlapHit == nullptr ? nullptr : overlapHit + o;
          this->addPair<WithCharges, WantClearance, WithLJ>(double3::dot(d, d), pair, dispersion, energies[o],
                                                            clearances[o], skip, dummy, overlap);
        }
      }
    }

    for (std::size_t o = 0; o < orientations; ++o)
    {
      if (skipElectro != nullptr && skipElectro[o]) continue;
      energies[o] += commonEnergy;
    }
    if constexpr (WantClearance)
    {
      for (std::size_t o = 0; o < orientations; ++o) clearances[o] = std::min(clearances[o], commonClearance);
    }
    if (skipSmooth != nullptr)
    {
      for (std::size_t o = 0; o < orientations; ++o)
      {
        for (std::size_t s = 0; s < numberOfSites; ++s)
        {
          if (commonSkip[s]) skipSmooth[o * numberOfSites + s] = 1;
        }
      }
    }
    if (dummyHit != nullptr)
    {
      for (std::size_t s = 0; s < numberOfSites; ++s)
      {
        if (!commonDummy[s]) continue;
        for (std::size_t o = 0; o < orientations; ++o) dummyHit[o] = 1;
      }
    }
    if (overlapHit != nullptr)
    {
      for (std::size_t s = 0; s < numberOfSites; ++s)
      {
        if (!commonOverlap[s]) continue;
        for (std::size_t o = 0; o < orientations; ++o) overlapHit[o] = 1;
      }
    }
  }

  void addSmoothPotential(double3 point, double *energies, const char *skipSmooth, const char *skipElectro) const
  {
    const std::size_t numberOfSites = this->sites.size();
    for (std::size_t o = 0; o < this->numberOfOrientations; ++o)
    {
      if (skipElectro != nullptr && skipElectro[o]) continue;
      const double3 *fractional = this->fractionalOffsets.data() + o * numberOfSites;
      double sum = 0.0;
      for (std::size_t s = 0; s < numberOfSites; ++s)
      {
        if (this->sites[s].charge == 0.0) continue;
        if (skipSmooth != nullptr && skipSmooth[o * numberOfSites + s]) continue;
        sum += this->sites[s].charge *
               smoothPotentialAt(this->smoothPotential, point + fractional[s], this->potentialGridSize);
      }
      energies[o] += sum;
    }
  }

  template <bool WantClearance>
  double reduce(const std::vector<NearbyImage> &nearby, double3 centre, double3 shiftFractional,
                double3 shiftCartesian, double &clearance, std::size_t &bestOrientation,
                float *orientationOut = nullptr) const
  {
    auto [energies, clearances] = this->scratch();

    // The energy of an orientation is its dispersion and its electrostatics together, everywhere the model
    // has an energy: on the inner shoulder between sigma and rmin, and inside sigma too, where the dispersion
    // is only a few epsilon and the pose is still one a simulation visits. The electrostatics are refused in
    // two places only, and for the whole orientation at once, so that a quadrupole is never summed with one
    // of its charges left out. One is a pair whose dispersion has reached the ceiling: the orientation is as
    // high as anything here goes, and a Coulomb term left in would dig a hole under it at a vanishing
    // separation. The other is a charge with no dispersion inside its one Ångström floor, which is put at
    // the ceiling outright. This is the rule the molecular energy grid goes by.
    static thread_local std::vector<char> dummyHit;
    static thread_local std::vector<char> overlapHit;
    static thread_local std::vector<char> skipElectro;
    dummyHit.assign(this->numberOfOrientations, 0);
    overlapHit.assign(this->numberOfOrientations, 0);
    skipElectro.assign(this->numberOfOrientations, 0);
    this->walkAll<false, true, true>(nearby, shiftCartesian, energies, clearances, nullptr, dummyHit.data(),
                                    overlapHit.data(), nullptr);
    for (std::size_t o = 0; o < this->numberOfOrientations; ++o)
    {
      skipElectro[o] = (dummyHit[o] || overlapHit[o]) ? 1 : 0;
    }

    if (this->useCharges)
    {
      static thread_local std::vector<double> lj;
      static thread_local std::vector<char> skipSmooth;
      lj.assign(energies, energies + this->numberOfOrientations);
      skipSmooth.assign(this->numberOfOrientations * this->sites.size(), 0);
      this->walkAll<true, false, false>(nearby, shiftCartesian, energies, clearances, skipSmooth.data(), nullptr,
                                       nullptr, skipElectro.data());
      this->addSmoothPotential(centre + shiftFractional, energies, skipSmooth.data(), skipElectro.data());
      for (std::size_t o = 0; o < this->numberOfOrientations; ++o)
      {
        // (an overlap is the ceiling itself: held there for the one pair alone, the attraction of every
        // other pair was still added and left an orientation inside a wall below it)
        if (dummyHit[o] || overlapHit[o])
          energies[o] = this->ceiling;
        else
          energies[o] = std::min(lj[o] + energies[o], this->ceiling);
      }
    }
    else
    {
      for (std::size_t o = 0; o < this->numberOfOrientations; ++o)
      {
        if (dummyHit[o] || overlapHit[o]) energies[o] = this->ceiling;
      }
    }

    double least = std::numeric_limits<double>::max();
    double sum = 0.0;
    double best = 1.0e10;
    bestOrientation = 0;
    const double beta = this->thermalEnergy > 0.0 ? 1.0 / this->thermalEnergy : 0.0;
    for (std::size_t o = 0; o < this->numberOfOrientations; ++o)
    {
      double energy = std::min(energies[o], this->ceiling);
      if (orientationOut != nullptr) orientationOut[o] = static_cast<float>(energy);

      if constexpr (WantClearance)
      {
        if (o == 0 || clearances[o] > best)
        {
          best = clearances[o];
          bestOrientation = o;
        }
      }

      if (beta > 0.0)
      {
        if (energy < least)
        {
          // (The first orientation has nothing gathered to scale, and the floor it is measured from is the largest
          // double: times a beta above one, in reduced units below T* = 1, that is beyond a double, and the
          // release build is compiled to assume no infinity is ever made. As in the molecular energy grid.)
          sum = (sum > 0.0 ? sum * std::exp(-beta * (least - energy)) : 0.0) + 1.0;
          least = energy;
        }
        else
        {
          sum += std::exp(-beta * (energy - least));
        }
      }
      else
      {
        least = std::min(least, energy);
      }
    }

    clearance = best;
    if (beta > 0.0)
    {
      return std::min(
          least - this->thermalEnergy * std::log(sum / static_cast<double>(this->numberOfOrientations)),
          this->ceiling);
    }
    return least;
  }

  double energyAlong(const std::vector<NearbyImage> &nearby, double3 centre, double3 shiftFractional,
                     double3 shiftCartesian) const
  {
    double clearance = 0.0;
    std::size_t ignored = 0;
    return this->reduce<false>(nearby, centre, shiftFractional, shiftCartesian, clearance, ignored);
  }

  double3 softminDirection(const std::vector<NearbyImage> &nearby, std::size_t orientation, double nearest,
                           double &reliability) const
  {
    double3 directionSum{};
    double weightSum = 0.0;
    const std::size_t numberOfSites = this->sites.size();
    const double3 axis = this->axes[orientation];
    for (const NearbyImage &image : nearby)
    {
      const SitePair *here = this->pairs.data() + image.atom * numberOfSites;
      for (std::size_t s = 0; s < numberOfSites; ++s)
      {
        if (!this->sites[s].dispersion || !(here[s].epsilon4 > 0.0)) continue;
        double3 d = image.dr + this->sites[s].offset * axis;
        if (!(double3::dot(d, d) < this->cutOffSquared)) continue;
        double r = d.length();
        if (!(r > 1.0e-6)) continue;
        double weighted = r - here[s].contact;
        if (weighted - nearest > 6.0 * wellSoftminTau) continue;
        double w = std::exp(-(weighted - nearest) / wellSoftminTau);
        directionSum += (-d / r) * w;
        weightSum += w;
      }
    }
    if (!(weightSum > 0.0))
    {
      reliability = 0.0;
      return double3{};
    }
    reliability = directionSum.length() / weightSum;
    return double3::normalize(directionSum);
  }
};

double3 wrapUnit(double3 fractional)
{
  fractional.x -= std::floor(fractional.x);
  fractional.y -= std::floor(fractional.y);
  fractional.z -= std::floor(fractional.z);
  return fractional;
}

Neighbourhood makeNeighbourhood(const PairInteractions &interactions, const Crystal &framework,
                                const LinearProbe &probe, std::size_t numberOfOrientations, double thermalEnergy,
                                std::span<const BlockingSphere> blockingSpheres, double blockedEnergyPerAngstrom,
                                double ceiling, const ElectrostaticPotentialGrid *potential, double coulombFactor)
{
  Neighbourhood neighbourhood;
  neighbourhood.unitCell = framework.unitCell;
  neighbourhood.spheres.assign(blockingSpheres.begin(), blockingSpheres.end());
  neighbourhood.blockedEnergyPerAngstrom = blockedEnergyPerAngstrom;
  neighbourhood.ceiling = ceiling;
  neighbourhood.thermalEnergy = thermalEnergy;
  neighbourhood.cutOff = interactions.cutOffVDW;
  neighbourhood.cutOffSquared = neighbourhood.cutOff * neighbourhood.cutOff;
  neighbourhood.widths = framework.unitCell.perpendicularWidths();

  neighbourhood.useCharges = probe.isCharged() && potential != nullptr && potential->numberOfVoxels() > 0;
  double coulombCutOff = 0.0;
  if (neighbourhood.useCharges)
  {
    if (coulombFactor == 0.0)
    {
      throw std::runtime_error(
          "Well field: the near half of the electrostatic sum needs the same charge-to-energy conversion "
          "the far half was built with\n");
    }
    coulombCutOff = potential->cutOff;
    neighbourhood.coulombCutOffSquared = coulombCutOff * coulombCutOff;
    neighbourhood.screened.build(potential->alpha, neighbourhood.coulombCutOffSquared);
    neighbourhood.smoothPotential = std::span<const float>(potential->smoothPotential);
    neighbourhood.potentialGridSize = potential->gridSize;
  }
  neighbourhood.longestCutOff = std::max(neighbourhood.cutOff, coulombCutOff);

  const std::size_t numberOfAtoms = framework.atoms.size();
  // Into the home cell, which is what the images are counted out from: they are laid out a whole number of cells
  // either side of an atom, far enough to reach every point of the cell only from an atom that is in it.
  // (a list of positions that is not one for every atom is refused there: it was read past its end)
  neighbourhood.positions = framework.fractionalPositionsOfAtoms();
  for (double3 &position : neighbourhood.positions) position = wrapUnit(position);

  std::vector<std::size_t> kept;
  for (std::size_t s = 0; s < probe.sites.size(); ++s)
  {
    const LinearProbe::Site &site = probe.sites[s];
    double charge = neighbourhood.useCharges ? site.charge : 0.0;
    bool carriesDispersion = false;
    for (std::size_t i = 0; i < numberOfAtoms; ++i)
    {
      carriesDispersion =
          carriesDispersion || interactions.lennardJones(site.type, framework.atoms[i].type).strengthParameter != 0.0;
    }
    if (!carriesDispersion && charge == 0.0) continue;

    kept.push_back(s);
    neighbourhood.sites.push_back(ProbeSite{site.offset, charge, carriesDispersion});
  }
  // (a framework without atoms has nothing for a site to disperse against, and is not the probe's fault)
  if (numberOfAtoms > 0 && !std::ranges::any_of(neighbourhood.sites, &ProbeSite::dispersion))
  {
    throw std::runtime_error(
        std::format("Well field: probe '{}' has no site with any dispersion against this framework\n", probe.name));
  }

  const std::size_t numberOfSites = neighbourhood.sites.size();
  neighbourhood.pairs.resize(numberOfAtoms * numberOfSites);
  for (std::size_t i = 0; i < numberOfAtoms; ++i)
  {
    for (std::size_t s = 0; s < numberOfSites; ++s)
    {
      const PairParameters &pair = interactions.lennardJones(probe.sites[kept[s]].type, framework.atoms[i].type);
      neighbourhood.pairs[i * numberOfSites + s] =
          SitePair{.epsilon4 = 4.0 * pair.strengthParameter,
                   .sigma2 = pair.sizeParameter * pair.sizeParameter,
                   .contact = wellContactPrefactor * pair.sizeParameter,
                   .shift = pair.shift,
                   .chargeProduct = coulombFactor * neighbourhood.sites[s].charge * framework.atoms[i].charge};
    }
  }
  // Massless charge sites have no LJ. Their only electrostatic core is 1 Å: enough to keep 1/r off the
  // nucleus, not a contact wall. VDW overlap of the dispersing sites is decided before Coulomb is added.
  const double dummyCore2 = wellDummyCoreRadius * wellDummyCoreRadius;
  for (std::size_t i = 0; i < numberOfAtoms; ++i)
  {
    for (std::size_t s = 0; s < numberOfSites; ++s)
    {
      if (!neighbourhood.sites[s].dispersion) neighbourhood.pairs[i * numberOfSites + s].sigma2 = dummyCore2;
    }
  }

  double span = 0.0;
  for (const ProbeSite &site : neighbourhood.sites) span = std::max(span, std::abs(site.offset));
  neighbourhood.halfSpan = span;
  neighbourhood.axes = (span > 0.0 && numberOfOrientations > 1)
                           ? orientationSet(numberOfOrientations, probe.headTailSymmetric)
                           : std::vector<double3>{double3(0.0, 0.0, 1.0)};
  neighbourhood.numberOfOrientations = neighbourhood.axes.size();
  neighbourhood.fractionalOffsets.resize(neighbourhood.axes.size() * numberOfSites);
  for (std::size_t o = 0; o < neighbourhood.axes.size(); ++o)
  {
    for (std::size_t s = 0; s < numberOfSites; ++s)
    {
      neighbourhood.fractionalOffsets[o * numberOfSites + s] =
          framework.unitCell.inverseCell * (neighbourhood.sites[s].offset * neighbourhood.axes[o]);
    }
  }

  neighbourhood.widenFor(0.0);
  return neighbourhood;
}

double3 quantizeFractional(double3 fractional)
{
  auto quantize = [](double x)
  {
    double r = std::rint(x * 1048576.0);
    if (r == 1048576.0) r = 0.0;
    return r / 1048576.0;
  };
  return double3(quantize(fractional.x), quantize(fractional.y), quantize(fractional.z));
}

double smoothstep(double edge0, double edge1, double x)
{
  if (edge1 <= edge0) return x >= edge1 ? 1.0 : 0.0;
  double t = std::clamp((x - edge0) / (edge1 - edge0), 0.0, 1.0);
  return t * t * (3.0 - 2.0 * t);
}


void refineVertices(std::vector<double3> &corners, std::vector<double> &energies, const Neighbourhood &neighbourhood,
                    float isovalue)
{
  energies.assign(corners.size(), 0.0);
  const double3x3 inverseCell = neighbourhood.unitCell.inverseCell;
  const float iso = isovalue;

  forEachIndex(corners.size(), workersAvailable(),
               [&](std::size_t, std::size_t vertex)
               {
                 double3 point = quantizeFractional(wrapUnit(corners[vertex]));

                 const std::vector<NearbyImage> &nearby = neighbourhood.gather(point);

                 // a point in a blocking sphere has the blocked ramp's energy, as on the field: the bare framework
                 // energy there (an attractive inaccessible cage) put the sphere's cap below the cap threshold.
                 // Where the framework's energy is the higher of the two, in the wall the sphere reaches into,
                 // it stays.
                 auto blockedEnergy = [&](double pocket)
                 { return std::min(-pocket * neighbourhood.blockedEnergyPerAngstrom, neighbourhood.ceiling); };
                 double pocket = blockingSphereDistance(point, neighbourhood.unitCell, neighbourhood.spheres);

                 double nearest = 0.0;
                 std::size_t bestOrientation = 0;
                 double energyHere =
                     neighbourhood.reduce<true>(nearby, point, double3{}, double3{}, nearest, bestOrientation);
                 if (pocket < 0.0)
                 {
                   energies[vertex] = std::max(energyHere, blockedEnergy(pocket));
                   return;
                 }
                 energies[vertex] = energyHere;

                 if (energyHere > static_cast<double>(iso) - 0.02 * std::fabs(static_cast<double>(iso)))
                 {
                   return;
                 }

                 if (pocket < nearest) return;
                 // no dispersing atom within the cut-off: the softmin would weigh against the 1e10 sentinel
                 if (!(nearest < 1.0e9)) return;

                 double reliability = 0.0;
                 double3 direction = neighbourhood.softminDirection(nearby, bestOrientation, nearest, reliability);
                 double span = 0.7 * smoothstep(0.25, 0.6, reliability);
                 if (span < 0.05 || direction.length_squared() < 1.0e-16) return;

                 double3 rayFractional = inverseCell * direction;

                 // the ray does not cross into a blocking sphere: a point inside one has the blocked energy
                 auto energyAlong = [&](double s)
                 {
                   const double3 moved = wrapUnit(point + rayFractional * s);
                   const double pocketThere =
                       blockingSphereDistance(moved, neighbourhood.unitCell, neighbourhood.spheres);
                   const double energyThere = neighbourhood.energyAlong(nearby, point, rayFractional * s, direction * s);
                   if (pocketThere < 0.0) return std::max(energyThere, blockedEnergy(pocketThere));
                   return energyThere;
                 };

                 constexpr int coarse = 14;
                 double sBest = 0.0;
                 double uBest = energyHere;
                 for (int i = -coarse; i <= coarse; ++i)
                 {
                   double s = span * static_cast<double>(i) / static_cast<double>(coarse);
                   double u = energyAlong(s);
                   if (u < uBest)
                   {
                     uBest = u;
                     sBest = s;
                   }
                 }
                 if (std::fabs(sBest) >= span - 0.5 * span / static_cast<double>(coarse)) return;

                 constexpr double invphi = 0.6180339887;
                 double a = sBest - span / static_cast<double>(coarse);
                 double b = sBest + span / static_cast<double>(coarse);
                 double x1 = b - invphi * (b - a);
                 double x2 = a + invphi * (b - a);
                 double f1 = energyAlong(x1);
                 double f2 = energyAlong(x2);
                 for (int iteration = 0; iteration < 20; ++iteration)
                 {
                   if (f1 < f2)
                   {
                     b = x2;
                     x2 = x1;
                     f2 = f1;
                     x1 = b - invphi * (b - a);
                     f1 = energyAlong(x1);
                   }
                   else
                   {
                     a = x1;
                     x1 = x2;
                     f1 = f2;
                     x2 = a + invphi * (b - a);
                     f2 = energyAlong(x2);
                   }
                 }
                 double s = 0.5 * (a + b);
                 corners[vertex] = wrapUnit(point + rayFractional * s);
                 energies[vertex] = energyAlong(s);
               });
}
}  // namespace


WellField WellFieldCPU::compute(const PairInteractions &interactions, const Crystal &framework,
                                const LinearProbe &probe, uint3 gridSize, std::size_t numberOfOrientations,
                                double thermalEnergy, std::span<const BlockingSphere> blockingSpheres,
                                double blockedEnergyPerAngstrom, double ceiling,
                                const ElectrostaticPotentialGrid *potential, double coulombFactor)
{
  if (gridSize.x == 0 || gridSize.y == 0 || gridSize.z == 0)
  {
    throw std::runtime_error("Well field: the grid must have at least one point along each axis\n");
  }
  if (potential != nullptr && potential->numberOfVoxels() > 0 &&
      (potential->gridSize.x != gridSize.x || potential->gridSize.y != gridSize.y ||
       potential->gridSize.z != gridSize.z))
  {
    throw std::runtime_error("Well field: the electrostatic potential is on a different grid than this one\n");
  }

  std::chrono::steady_clock::time_point time_begin = std::chrono::steady_clock::now();

  Neighbourhood neighbourhood = makeNeighbourhood(interactions, framework, probe, numberOfOrientations, thermalEnergy,
                                                  blockingSpheres, blockedEnergyPerAngstrom, ceiling, potential,
                                                  coulombFactor);

  WellField field;
  field.gridSize = gridSize;
  field.unitCell = framework.unitCell;
  field.probe = probe;
  field.probeName = probe.name;
  field.numberOfOrientations = neighbourhood.numberOfOrientations;
  field.thermalEnergy = thermalEnergy;
  field.cutOff = neighbourhood.cutOff;
  field.ceiling = ceiling;
  field.blockedEnergyPerAngstrom = blockedEnergyPerAngstrom;
  field.chargesIncluded = neighbourhood.useCharges;
  field.chargesIgnored = probe.isCharged() && !neighbourhood.useCharges;
  if (neighbourhood.useCharges)
  {
    field.ewaldAlpha = potential->alpha;
    field.numberOfWaveVectors = potential->numberOfWaveVectors;
  }

  const std::size_t numberOfVoxels = static_cast<std::size_t>(gridSize.x) * gridSize.y * gridSize.z;
  field.energy.assign(numberOfVoxels, 0.0f);
  field.distance.assign(numberOfVoxels, 1.0e10f);
  field.reliability.assign(numberOfVoxels, 1.0f);
  // no atoms, no field: flat (the device builder comes here for it)
  if (framework.atoms.empty())
  {
    // (no neighbour, no direction to one: the mark of any point that the framework does not reach)
    std::ranges::fill(field.reliability, 0.0f);
    // (flat for every orientation too: a field asked for orientation by orientation that came back without them
    // was taken for one that did not fit in memory, built a second time, and modelled as a sphere)
    if (field.numberOfOrientations > 1 && numberOfVoxels * field.numberOfOrientations <= 1'000'000'000)
    {
      field.orientationEnergy.assign(numberOfVoxels * field.numberOfOrientations, 0.0f);
    }
    // the blocking spheres that were given block here as well
    if (!neighbourhood.spheres.empty())
    {
      for (std::size_t voxel = 0; voxel < numberOfVoxels; ++voxel)
      {
        const double3 fractional(
            static_cast<double>(voxel % gridSize.x) / static_cast<double>(gridSize.x),
            static_cast<double>((voxel / gridSize.x) % gridSize.y) / static_cast<double>(gridSize.y),
            static_cast<double>(voxel / (static_cast<std::size_t>(gridSize.x) * gridSize.y)) /
                static_cast<double>(gridSize.z));
        const double pocket = blockingSphereDistance(fractional, neighbourhood.unitCell, neighbourhood.spheres);
        field.distance[voxel] = static_cast<float>(std::min(1.0e10, pocket));
        if (!(pocket < 0.0)) continue;
        field.energy[voxel] = static_cast<float>(std::min(-pocket * blockedEnergyPerAngstrom, ceiling));
        if (!field.orientationEnergy.empty())
          std::ranges::fill(std::span(field.orientationEnergy)
                                .subspan(voxel * field.numberOfOrientations, field.numberOfOrientations),
                            field.energy[voxel]);
      }
    }
    field.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - time_begin).count();
    return field;
  }
  const std::size_t nOrient = field.numberOfOrientations;
  // Cap is a soft memory guard for U(r, ω). 128³ × 128 orientations is ~1.07 GB of floats and
  // is the default --nldft --molecule N2 grid; the old 250M cutoff silently dropped that case
  // onto spherical ρ(Helmholtz). Allow up to ~4 GB (1e9 floats) on typical workstation RAM.
  if (nOrient > 1 && numberOfVoxels * nOrient <= 1'000'000'000)
    field.orientationEnergy.assign(numberOfVoxels * nOrient, 0.0f);

  const double invX = 1.0 / static_cast<double>(gridSize.x);
  const double invY = 1.0 / static_cast<double>(gridSize.y);
  const double invZ = 1.0 / static_cast<double>(gridSize.z);

  const bool spherical = neighbourhood.isSphericalUncharged();
  const bool hasBlocking = !neighbourhood.spheres.empty();

  forEachBlock(gridSize.z, workersAvailable(),
               [&](std::size_t, std::size_t begin, std::size_t end)
               {
                 for (std::size_t iz = begin; iz < end; ++iz)
                 {
                   for (std::size_t iy = 0; iy < gridSize.y; ++iy)
                   {
                     for (std::size_t ix = 0; ix < gridSize.x; ++ix)
                     {
                       double3 fractional(static_cast<double>(ix) * invX, static_cast<double>(iy) * invY,
                                          static_cast<double>(iz) * invZ);

                       const double pocket =
                           hasBlocking ? blockingSphereDistance(fractional, neighbourhood.unitCell, neighbourhood.spheres)
                                       : 1.0e10;

                       const std::size_t voxel = (iz * gridSize.y + iy) * gridSize.x + ix;
                       double value = 0.0;
                       double bestClearance = 1.0e10;
                       double reliability = 1.0;

                       if (spherical)
                       {
                         neighbourhood.sampleSpherical(fractional, value, bestClearance, reliability);
                       }
                       else
                       {
                         const std::vector<NearbyImage> &nearby = neighbourhood.gather(fractional);
                         std::size_t bestOrientation = 0;
                         float *orientationOut = field.orientationEnergy.empty()
                                                     ? nullptr
                                                     : field.orientationEnergy.data() + voxel * nOrient;
                         value = neighbourhood.reduce<true>(nearby, fractional, double3{}, double3{}, bestClearance,
                                                            bestOrientation, orientationOut);
                         // The same rule as `sampleSpherical`, so that a single-site probe answers the same
                         // whichever route it takes: no neighbour, or deep inside a wall, is not a medial or
                         // filament voxel and the softmin is not consulted. A voxel on top of an atom would
                         // otherwise see its one image skipped as too close and come out with no weight and a
                         // reliability of zero, which is the mark of a tight channel, not of solid.
                         if (!(bestClearance < 1.0e9) || bestClearance < -0.5)
                         {
                           reliability = bestClearance < -0.5 ? 1.0 : 0.0;
                         }
                         else
                         {
                           neighbourhood.softminDirection(nearby, bestOrientation, bestClearance, reliability);
                         }
                         if (pocket < 0.0 && orientationOut != nullptr)
                         {
                           for (std::size_t o = 0; o < nOrient; ++o)
                             orientationOut[o] = std::max(
                                 orientationOut[o],
                                 static_cast<float>(std::min(-pocket * neighbourhood.blockedEnergyPerAngstrom,
                                                             neighbourhood.ceiling)));
                         }
                       }

                       // the pocket's ramp, and no lower than the framework's own energy: the sphere reaches
                       // into the walls round the pocket, and the foot of the ramp is nought
                       const double energy =
                           pocket < 0.0
                               ? std::max(value, std::min(-pocket * neighbourhood.blockedEnergyPerAngstrom,
                                                          neighbourhood.ceiling))
                               : value;
                       field.energy[voxel] = static_cast<float>(energy);
                       field.distance[voxel] = static_cast<float>(std::min(bestClearance, pocket));
                       field.reliability[voxel] = static_cast<float>(reliability);
                     }
                   }
                 }
               });

  std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - time_begin;
  field.seconds = elapsed.count();
  return field;
}


void WellFieldCPU::refineVertices(std::vector<double3> &corners, std::vector<double> &energies,
                                 const PairInteractions &interactions, const Crystal &framework,
                                 const NeighbourhoodParameters &parameters,
                                 std::span<const BlockingSphere> blockingSpheres, double iso)
{
  Neighbourhood neighbourhood =
      makeNeighbourhood(interactions, framework, parameters.probe, parameters.numberOfOrientations,
                        parameters.thermalEnergy, blockingSpheres, parameters.blockedEnergyPerAngstrom,
                        parameters.ceiling, parameters.potential, parameters.coulombFactor);
  neighbourhood.widenFor(parameters.extraReach > 0.0 ? parameters.extraReach : wellRefinementReach);
  ::refineVertices(corners, energies, neighbourhood, static_cast<float>(iso));
}
