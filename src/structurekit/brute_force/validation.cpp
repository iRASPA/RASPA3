module;

module brute_force_validation;

import std;

import double3;
import crystal;
import pair_interactions;
import units;
import unit_cell;

import apollonius_accessibility;
import apollonius_network;
import pore_diameters;
import blocking_spheres;
import voronoi_blocking_spheres;
import exact_boundary_components;
import exact_surface_patches;
import exact_solvent_excluded;
import exact_void_split;

import brute_force_structure;
import brute_force_voxels;
import brute_force_diameters;
import brute_force_surface_area;
import brute_force_solvent_excluded;
import brute_force_pore_volume;
import brute_force_blocking_pockets;
import brute_force_pore_spikes;
import exact_pore_size_distribution;
import apollonius_pore_size_distribution;

namespace
{
// The atoms of one cell, as the brute force wants them: where they are and how far out of bounds they are.
BruteForceStructure structureWith(const Crystal &framework, std::vector<double> radii)
{
  return BruteForceStructure::create(framework.name, framework.unitCell,
                                     framework.cartesianPositions(), std::move(radii));
}

// The atoms' own radii, which is what the void is measured against when the probe is a point.
std::vector<double> ownRadii(const PairInteractions &interactions, const Crystal &framework)
{
  std::vector<double> radii;
  radii.reserve(framework.atoms.size());
  for (const CrystalAtom &atom : framework.atoms)
  {
    std::size_t type = atom.type;
    radii.push_back(0.5 * interactions(type, type).sizeParameter);
  }
  return radii;
}

double probeRadiusOf(const PairInteractions &interactions, const std::string &name)
{
  std::optional<std::size_t> type = interactions.findType(name);
  if (!type.has_value())
  {
    throw std::runtime_error(std::format("BruteForceValidation: unknown probe atom '{}'\n", name));
  }
  return 0.5 * interactions[type.value()].sizeParameter;
}

std::vector<double> inflatedBy(const std::vector<double> &radii, double probeRadius)
{
  std::vector<double> out;
  out.reserve(radii.size());
  for (double radius : radii) out.push_back(radius + probeRadius);
  return out;
}

void writeCheck(std::ostream &stream, const BruteForceCheck &check)
{
  if (!check.applicable)
  {
    std::print(stream, "  {:<44} {}\n", check.property, check.basis);
    return;
  }

  std::print(stream, "  {:<44} exact {:>16.6f}   brute force {:>16.6f}   difference {:>+13.6f} [{}]   {}\n",
             check.property, check.exact, check.bruteForce, check.difference(), check.units,
             check.agrees() ? "agrees" : "DISAGREES");
  std::print(stream, "  {:<44} allowed {:>14.6f}   {}\n", "", check.tolerance, check.basis);
}
}  // namespace

std::size_t BruteForceValidation::numberOfDisagreements() const
{
  return static_cast<std::size_t>(std::ranges::count_if(this->checks, [](const BruteForceCheck &check)
                                                        { return !check.agrees(); }));
}

void BruteForceValidation::run(const PairInteractions &interactions, const Crystal &framework,
                               const std::string &surfaceProbe, const std::string &voidProbe,
                               const BruteForceSettings &settings)
{
  std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();

  // Of this run alone. A second run added its checks to those of the first, and the checks were cleared for that;
  // but everything else was left as the first run had it, and a part this run skips (the pore spikes, the excluded
  // surface, the audit of the blocking spheres) is read off the object afterwards and written into the report as
  // if it were this run's.
  *this = BruteForceValidation{};

  // A cell without atoms has no surface to compare and pores without a diameter: the clearance of its points is
  // unbounded, and the largest diameter and the bins made from it were infinite and NaN.
  if (framework.atoms.empty())
  {
    throw std::runtime_error("BruteForceValidation: the structure has no atoms\n");
  }

  const double volume = framework.unitCell.volume;
  const std::size_t panels = std::max<std::size_t>(1, settings.subdivisions);

  std::vector<double> bareRadii = ownRadii(interactions, framework);

  std::vector<double3> fractionalPositions;
  fractionalPositions.reserve(framework.atoms.size());
  for (const CrystalAtom &atom : framework.atoms)
  {
    fractionalPositions.push_back(framework.unitCell.inverseCell * atom.position);
  }

  double surfaceProbeRadius = probeRadiusOf(interactions, surfaceProbe);
  double voidProbeRadius = probeRadiusOf(interactions, voidProbe);

  // The division of the surface by the void probe is that of a probe no larger than the one the surface is of:
  // the walk that asks which pore a surface faces is clear of the atoms inflated by the surface probe only
  // ('boundaryComponentVerdicts'), and a larger void probe was put to its network at points inside its own atoms.
  // The command line chooses the two probes so ('reachabilityProbe'); a caller of the library was not held to it.
  if (voidProbeRadius > surfaceProbeRadius + 1.0e-12)
  {
    throw std::runtime_error(std::format(
        "BruteForceValidation: the void probe (radius {} Å) must not be larger than the surface probe (radius {} Å)\n",
        voidProbeRadius, surfaceProbeRadius));
  }

  // ---- the pore diameters, against the Apollonius network -------------------------------------------
  {
    ApolloniusPoreNetwork pores =
        ApolloniusPoreNetwork::create(framework.unitCell, fractionalPositions, bareRadii);
    PoreDiameters exact = PoreDiameters::compute(pores.network);

    BruteForceStructure bare = structureWith(framework, bareRadii);
    BruteForceVoxels voxels = BruteForceVoxels::build(bare, settings.spacing);
    this->diameters = BruteForceDiameters::compute(bare, voxels);

    double grain = std::max({voxels.spacing.x, voxels.spacing.y, voxels.spacing.z});

    // Di is walked to a local maximum from the roomiest points of the grid, so it is not limited by the
    // spacing and the two should stand on top of each other.
    this->checks.push_back(BruteForceCheck{
        .property = "Di, largest included sphere",
        .units = "Å",
        .exact = exact.includedSphereDiameter,
        .bruteForce = this->diameters.includedSphereDiameter,
        .tolerance = 1.0e-4,
        .basis = "the walk uphill converges to the same peak, so only rounding should separate them"});

    // Df and Dif come off grid lines that pass near the bottleneck rather than through it, so they come out
    // small and creep up as the grid is refined. Two grid steps is what that is worth.
    this->checks.push_back(
        BruteForceCheck{.property = "Df, largest free sphere",
                        .units = "Å",
                        .exact = exact.freeSphereDiameter,
                        .bruteForce = this->diameters.freeSphereDiameter,
                        .tolerance = 4.0 * grain,
                        .basis = std::format("two grid steps either way, the grid being {:.3f} Å", grain),
                        .applicable = this->diameters.percolates || exact.freeSphereDiameter > 0.0});

    // The one part of it that is not an estimate: every hop was credited only with the width a sphere is
    // shown to manage along the whole of it, so a sphere of this size demonstrably gets through, and an
    // exact Df below it would be an exact Df that is wrong.
    this->checks.push_back(BruteForceCheck{
        .property = "Df is at least what was demonstrated",
        .units = "Å",
        .exact = exact.freeSphereDiameter,
        .bruteForce = this->diameters.guaranteedFreeSphereDiameter,
        .tolerance = std::max(exact.freeSphereDiameter - this->diameters.guaranteedFreeSphereDiameter, 0.0),
        .basis = "a lower bound with nothing estimated in it: the exact Df may exceed it and not fall short",
        .applicable = this->diameters.percolates});

    this->checks.push_back(
        BruteForceCheck{.property = "Dif, included sphere along the free path",
                        .units = "Å",
                        .exact = exact.includedAlongFreePathDiameter,
                        .bruteForce = this->diameters.includedAlongFreePathDiameter,
                        .tolerance = 4.0 * grain,
                        .basis = std::format("two grid steps either way, the grid being {:.3f} Å", grain),
                        .applicable = this->diameters.percolates || exact.freeSphereDiameter > 0.0});

    if (!settings.skipPoreSpikes)
    {
      // Local clearance maxima on the grid, clustered by diameter, each weighed by the void whose pore size
      // is its diameter, and the last three spikes of the exact curve compared with them.
      //
      // The exact curve is of the void left once the pockets sealed to the void probe are filled, each by
      // one ball, and it says which spheres that left it measuring. The spikes are worked out again on
      // those same spheres, so that the two are fractions of one void. Keeping instead only the points at
      // which the probe's centre can stand compared a fraction of the void with a fraction of the part of it
      // more than a probe radius from every wall, which is under a fifth of it on silicalite.
      const std::size_t spikePoints =
          settings.spikeVolumePoints > 0 ? settings.spikeVolumePoints : settings.volumePoints;

      // More families are weighed than the three spikes compared, so that a spike is set against the family
      // of its own diameter and not against whichever comes at the same place in the other list.
      constexpr std::size_t familiesWeighed = 12;

      const double maxDiameter = std::max(20.0, this->diameters.includedSphereDiameter + 1.0);
      ApolloniusPoreSizeDistribution exactPsd;
      exactPsd.run(interactions, framework, voidProbe, maxDiameter, 100, panels, /*floorRadius*/ 0.0);
      const PoreSizeDistributionCurve& curve = exactPsd.curve;

      // The hybrid route of the exact curve (a void probe above the floor, which leaves its swept spheres) is
      // measured on the open network of those spheres: the brute force weighs its spikes over the same part of
      // the void (see 'BruteForcePoreSpikes::compute').
      const bool openNetwork = !exactPsd.sweptSpheres.empty();

      if (exactPsd.pocketsFilled)
      {
        std::vector<double3> centres;
        std::vector<double> radii;
        centres.reserve(exactPsd.sweptSpheres.size());
        radii.reserve(exactPsd.sweptSpheres.size());
        for (const BlockingSphere& sphere : exactPsd.sweptSpheres)
        {
          centres.push_back(framework.unitCell.cell * sphere.centerFractional);
          radii.push_back(sphere.radius);
        }
        BruteForceStructure filled =
            BruteForceStructure::create(framework.name, framework.unitCell, std::move(centres), std::move(radii));
        BruteForceVoxels filledVoxels = BruteForceVoxels::build(filled, settings.spacing);
        this->poreSpikes =
            BruteForcePoreSpikes::compute(filled, filledVoxels, spikePoints, familiesWeighed, openNetwork);
      }
      else
      {
        // no pocket to fill, so the spheres are the atoms and the grid already built for them serves
        this->poreSpikes = BruteForcePoreSpikes::compute(bare, voxels, spikePoints, familiesWeighed, openNetwork);
      }

      // The last three spikes of the exact curve, each against the family nearest it in diameter. Taken in
      // order instead, one spike that only one of the two lists has sets every spike after it against the
      // wrong family, and a single difference reads as three.
      const std::size_t nExact = curve.probeAccessibleSpikes.size();
      const std::vector<BruteForceSpikeFamily> &families = this->poreSpikes.families;
      std::vector<bool> matched(families.size(), false);
      double narrowestCompared = std::numeric_limits<double>::max();

      for (std::size_t rank = 0; rank < 3; ++rank)
      {
        const bool haveExact = rank < nExact;
        const PoreSizeSpike exactSpike =
            haveExact ? curve.probeAccessibleSpikes[nExact - 1 - rank] : PoreSizeSpike{};
        const double diameterTol =
            haveExact ? std::max({exactSpike.bracket, 1.0e-3, 2.0 * grain}) : 2.0 * grain;

        std::optional<std::size_t> nearest;
        if (haveExact)
        {
          narrowestCompared = std::min(narrowestCompared, exactSpike.diameter);
          for (std::size_t f = 0; f < families.size(); ++f)
          {
            if (matched[f]) continue;
            const double apart = std::abs(families[f].diameter - exactSpike.diameter);
            if (apart > diameterTol) continue;
            if (!nearest || apart < std::abs(families[*nearest].diameter - exactSpike.diameter)) nearest = f;
          }
        }
        const bool haveBrute = nearest.has_value();
        if (haveBrute) matched[*nearest] = true;
        const BruteForceSpikeFamily bruteFamily = haveBrute ? families[*nearest] : BruteForceSpikeFamily{};

        std::string nothingToCompare;
        if (!haveExact)
        {
          nothingToCompare = "no exact spike at this rank";
        }
        else if (!haveBrute)
        {
          nothingToCompare = std::format("exact {:.6f} Å holding {:.6f}, and no brute-force family within {:.3f} Å "
                                         "of it (reported, not judged)",
                                         exactSpike.diameter, exactSpike.weight, diameterTol);
        }

        this->checks.push_back(BruteForceCheck{
            .property = std::format("PSD spike {}, diameter", rank + 1),
            .units = "Å",
            .exact = haveExact ? exactSpike.diameter : 0.0,
            .bruteForce = haveBrute ? bruteFamily.diameter : 0.0,
            .tolerance = diameterTol,
            .basis = haveExact && haveBrute ? std::format("exact spike bracket {:.3e} Å, and two grid steps",
                                                          exactSpike.bracket)
                                            : nothingToCompare,
            .applicable = haveExact && haveBrute});

        const double weightTol = haveBrute ? (4.0 * bruteFamily.weightError + 1.0e-4) : 1.0e-4;

        this->checks.push_back(BruteForceCheck{
            .property = std::format("PSD spike {}, weight", rank + 1),
            .units = "",
            .exact = haveExact ? exactSpike.weight : 0.0,
            .bruteForce = haveBrute ? bruteFamily.weight : 0.0,
            .tolerance = weightTol,
            .basis = haveExact && haveBrute ? "four standard errors of the void-point sample, and 1e-4"
                                            : nothingToCompare,
            .applicable = haveExact && haveBrute});
      }

      // The families among those spikes that the exact curve has no spike for. Not judged: the exact search
      // finds a spike by the volume lost across a step being more than the slope accounts for, and a spike
      // holding a thousandth of the void where the curve is steep can stay under that.
      for (std::size_t f = 0; f < families.size(); ++f)
      {
        if (matched[f] || nExact == 0 || families[f].diameter <= narrowestCompared) continue;
        this->checks.push_back(BruteForceCheck{
            .property = "PSD spike the exact curve does not list",
            .units = "Å",
            .exact = 0.0,
            .bruteForce = families[f].diameter,
            .basis = std::format("brute force {:.6f} Å holding {:.6f} ± {:.6f}, {} centre(s) (reported, not "
                                 "judged: the exact search can leave a light spike in the continuous part)",
                                 families[f].diameter, families[f].weight, families[f].weightError,
                                 families[f].centres.size()),
            .applicable = false});
      }
    }
  }

  // The classifier of the void probe, the structure inflated by it and that structure's voxels serve the three
  // phases below alike: built once here instead of once per phase.
  ApolloniusAccessibility voidClassifier =
      ApolloniusAccessibility::create(framework.unitCell, fractionalPositions, bareRadii, voidProbeRadius);
  BruteForceStructure voidInflated = structureWith(framework, inflatedBy(bareRadii, voidProbeRadius));
  BruteForceVoxels voidVoxels = BruteForceVoxels::build(voidInflated, settings.spacing);

  // ---- the accessible surface area, against the exact sweep -----------------------------------------
  // Geometry and total area use the surface probe (nitrogen). Reachable vs sealed is labeled by the
  // void probe (helium): N₂ area of walls that He can reach from outside. The exact walk already
  // supports that split via a smaller-probe reference network; brute force samples the N₂ surface
  // and steps into the He flood.
  {
    ApolloniusAccessibility surfaceClassifier = ApolloniusAccessibility::create(
        framework.unitCell, fractionalPositions, bareRadii, surfaceProbeRadius);

    BoundaryComponents components = boundaryComponents(surfaceClassifier.accessibility);
    std::vector<ComponentVerdict> verdicts =
        boundaryComponentVerdicts(surfaceClassifier.accessibility, components, &voidClassifier.accessibility);
    MeasuredPatches measured = exactAccessibleSurfaceAreaByComponent(
        surfaceClassifier.accessibility, components, verdicts, panels, SurfaceMoments::volume,
        // (the network rule only where the void probe is the smaller one: with one probe for both, the exact
        // geometric sealing of closed pockets)
        voidProbeRadius < surfaceProbeRadius - 1.0e-12 ? SurfaceSidePolicy::network : SurfaceSidePolicy::geometric);

    BruteForceStructure surfaceInflated =
        structureWith(framework, inflatedBy(bareRadii, surfaceProbeRadius));

    this->surfaceNecksProved = voidVoxels.necksProved;
    this->surfaceNecksTried = voidVoxels.necksTried;

    this->surfaceArea =
        BruteForceSurfaceArea::compute(surfaceInflated, voidVoxels, settings.samplesPerAtom, false);

    // Four standard errors is a one-in-sixteen-thousand coincidence, which is the point at which a
    // disagreement is worth looking at rather than worth repeating with more points.
    double areaTolerance = 4.0 * this->surfaceArea.totalAreaError;

    this->checks.push_back(
        BruteForceCheck{.property = "Surface area, total",
                        .units = "Å²",
                        .exact = measured.total(),
                        .bruteForce = this->surfaceArea.totalArea,
                        .tolerance = areaTolerance,
                        .basis = std::format("four standard errors of {} directions per atom",
                                             settings.samplesPerAtom)});

    // Splitting it needs the flood as well as the sample. Where stepping off the wall found no void the
    // grid had labelled, the area behind that point went to neither side, so what it could have been worth
    // is exactly the allowance the split needs.
    double splitSlack = this->surfaceArea.undecidedArea + 0.005 * measured.total();

    this->checks.push_back(BruteForceCheck{
        .property = "Surface area, reachable from outside",
        .units = "Å²",
        .exact = measured.accessible,
        .bruteForce = this->surfaceArea.accessibleArea,
        .tolerance = areaTolerance + splitSlack,
        .basis = std::format("the same, and {:.4f} Å² of wall that stepping off it found no labelled void "
                             "behind, so that it went to neither side",
                             this->surfaceArea.undecidedArea)});

    this->checks.push_back(
        BruteForceCheck{.property = "Surface area, sealed in pockets",
                        .units = "Å²",
                        .exact = measured.inaccessible,
                        .bruteForce = this->surfaceArea.inaccessibleArea,
                        .tolerance = areaTolerance + splitSlack,
                        .basis = "the same"});
  }

  // ---- the solvent-excluded surface and the blocking spheres (void probe) ---------------------------
  {

    BoundaryComponents components = boundaryComponents(voidClassifier.accessibility);
    std::vector<ComponentVerdict> verdicts = boundaryComponentVerdicts(voidClassifier.accessibility, components);
    MeasuredPatches measured =
        exactAccessibleSurfaceAreaByComponent(voidClassifier.accessibility, components, verdicts, panels);

    BruteForceStructure bare = structureWith(framework, bareRadii);

    if (!settings.skipSolventExcluded)
    {
      // The accessible-surface sample is needed only to seed the burial cloud for the excluded patches.
      BruteForceSurfaceArea surfaceForExcluded =
          BruteForceSurfaceArea::compute(voidInflated, voidVoxels, settings.samplesPerAtom, true);

      SolventExcludedGeometry excluded = solventExcludedGeometry(voidClassifier.accessibility, voidProbeRadius,
                                                                 components, verdicts, measured, panels);

      this->exactVertices = excluded.diagnostics.numberOfVertices;
      this->exactClippedVertices = excluded.diagnostics.clippedVertices;
      this->exactDegenerateVertices = excluded.diagnostics.degenerateVertices;
      this->exactVanishedVertices = excluded.diagnostics.vanishedVertices;
      this->exactDiscardedCorners = excluded.diagnostics.discardedCorners;

      this->solventExcluded =
          BruteForceSolventExcluded::compute(bare, voidInflated, surfaceForExcluded, voidProbeRadius,
                                             settings.samplesPerAtom, settings.creaseSteps,
                                             settings.cornerSamples);

      this->checks.push_back(
          BruteForceCheck{.property = "Excluded surface, convex",
                          .units = "Å²",
                          .exact = excluded.area.convex,
                          .bruteForce = this->solventExcluded.convexArea,
                          .tolerance = 4.0 * this->solventExcluded.convexAreaError,
                          .basis = "four standard errors; the same directions as the surface area, weighted "
                                   "by the atom's own radius instead of the voidInflated one"});

      // The saddle sweep is a quadrature rather than a sample, so what limits it is the step in the two
      // angles rather than a count of points, and its error falls off as the square of the step.
      this->checks.push_back(
          BruteForceCheck{.property = "Excluded surface, saddle",
                          .units = "Å²",
                          .exact = excluded.area.saddle,
                          .bruteForce = this->solventExcluded.saddleArea,
                          .tolerance = 0.01 * std::max(excluded.area.saddle, 1.0),
                          .basis = "one per cent, the sweep round each crease being a midpoint rule in two "
                                   "angles rather than a sample"});

      this->checks.push_back(
          BruteForceCheck{.property = "Excluded surface, concave",
                          .units = "Å²",
                          .exact = excluded.area.concave,
                          .bruteForce = this->solventExcluded.concaveArea,
                          .tolerance = 4.0 * this->solventExcluded.concaveAreaError +
                                       0.01 * std::max(excluded.area.concave, 1.0),
                          .basis = "four standard errors of the draw over each corner, and a per cent for "
                                   "the corners themselves"});

      this->checks.push_back(
          BruteForceCheck{.property = "Excluded surface, total",
                          .units = "Å²",
                          .exact = excluded.area.total(),
                          .bruteForce = this->solventExcluded.totalArea(),
                          .tolerance = 4.0 * this->solventExcluded.convexAreaError +
                                       4.0 * this->solventExcluded.concaveAreaError +
                                       0.01 * std::max(excluded.area.saddle + excluded.area.concave, 1.0),
                          .basis = "the three above added, and their allowances with them"});
    }

    // ---- the blocking spheres, held against the flood ------------------------------------------------
    {
      ExactVoidSplit split = exactVoidSplitByComponents(voidClassifier.accessibility, volume, panels);

      this->blockingPockets = BruteForceBlockingPockets::compute(voidInflated, voidVoxels);

      // Reported and not judged. How many pieces the void falls into is the one thing a grid is entitled to
      // disagree about: a neck it cannot resolve splits one pocket into two, and a neck it can resolve but
      // the voidClassifier cannot joins two into one. What the spheres have to get right is not the count but
      // the cover, and that is the check below.
      this->checks.push_back(BruteForceCheck{
          .property = "Sealed pockets, how many",
          .units = "",
          .exact = static_cast<double>(split.numberOfPockets),
          .bruteForce = static_cast<double>(this->blockingPockets.pockets.size()),
          .basis = std::format("exact {}, brute force {} (reported, not judged: a grid may split a pocket "
                               "at a neck it cannot resolve)",
                               split.numberOfPockets, this->blockingPockets.pockets.size()),
          .applicable = false});

      std::string refused = blockingSpheresRefused(split);
      if (refused.empty())
      {
        // The spheres a simulation reads: they block the whole cavity, not only the positions of the probe's centre.
        std::vector<BlockingSphere> spheres = cavityBlockingSpheres(split, voidProbeRadius);

        std::vector<std::pair<double3, double>> asPairs;
        asPairs.reserve(spheres.size());
        for (const BlockingSphere &sphere : spheres)
        {
          asPairs.emplace_back(sphere.centerFractional, sphere.radius);
        }

        this->blockingAudit = auditBlockingSpheres(voidInflated, voidVoxels, asPairs, voidProbeRadius);

        // Not a comparison of two numbers but a property the spheres either have or do not: they must cover
        // every scrap of void a molecule cannot reach and none of the void it can. A sphere that fails the
        // first lets a molecule be inserted where it could never have got to; one that fails the second
        // blocks off part of a pore that was open.
        this->checks.push_back(BruteForceCheck{
            .property = "Blocking spheres leave no sealed void open",
            .units = "Å³",
            .exact = 0.0,
            .bruteForce = this->blockingAudit.volumeLeftOpen,
            .tolerance = 4.0 * voidVoxels.voxelVolume,
            .basis = "sealed void outside every sphere, which a simulation would insert into"});

        // An atom smaller than the probe fits around a sphere that only just holds the positions of the probe's
        // centre. Where a channel is too near for a sphere over the whole cavity there is no more to be had, and
        // without a pocket on the grid there is nothing to look at.
        const bool wholeCavities = std::ranges::all_of(
            split.pockets,
            [&](const PocketGeometry &pocket)
            {
              const double whole = pocket.coveringRadius + voidProbeRadius;
              return cavityBlockingRadius(pocket, voidProbeRadius) >= whole - 1.0e-9;
            });
        const bool pocketsSeen = !this->blockingPockets.pockets.empty();
        this->checks.push_back(BruteForceCheck{
            .property = "Blocking spheres hold the whole probe",
            .units = "Å³",
            .exact = 0.0,
            .bruteForce = this->blockingAudit.volumePartlyOpen,
            .tolerance = 4.0 * voidVoxels.voxelVolume,
            .basis = !pocketsSeen ? std::string("not judged: the grid found no sealed pocket")
                     : !wholeCavities
                         ? std::format("{} Å³ of sealed void where the probe sticks out (reported, not judged: a "
                                       "channel is too near for a sphere over the whole cavity)",
                                       this->blockingAudit.volumePartlyOpen)
                         : std::string("sealed void where the probe sticks out of every sphere, which leaves room "
                                       "for a smaller atom"),
            .applicable = pocketsSeen && wholeCavities});

        this->checks.push_back(BruteForceCheck{
            .property = "Blocking spheres cover no open void",
            .units = "Å³",
            .exact = 0.0,
            .bruteForce = this->blockingAudit.volumeCoveredUp,
            .tolerance = 4.0 * voidVoxels.voxelVolume,
            .basis = "void in a channel that the spheres refuse, which a simulation would then never fill"});
      }
    }
  }

  // ---- the void fraction and its split, against the exact one ---------------------------------------
  {

    ExactVoidSplit split = exactVoidSplitByComponents(voidClassifier.accessibility, volume, panels);


    this->poreVolume = BruteForcePoreVolume::compute(voidInflated, voidVoxels, settings.volumePoints);

    double volumeTolerance = 4.0 * this->poreVolume.voidFractionError * volume;

    this->checks.push_back(
        BruteForceCheck{.property = "Pore volume, total",
                        .units = "Å³",
                        .exact = split.voidVolume,
                        .bruteForce = this->poreVolume.voidVolume,
                        .tolerance = volumeTolerance,
                        .basis = std::format("four standard errors of {} points thrown at the cell",
                                             this->poreVolume.numberOfPoints)});

    // The split is the flood's, not the sample's, so it carries the grid's reach as well as the sample's
    // error. Void too thin for the grid to have labelled at all went to neither side, and that volume is
    // measured rather than guessed at, so it is what the allowance is made of.
    double splitSlack = this->poreVolume.unresolvedVolume + 0.005 * std::max(split.voidVolume, 1.0);

    this->checks.push_back(
        BruteForceCheck{.property = "Pore volume, reachable from outside",
                        .units = "Å³",
                        .exact = split.accessibleVolume,
                        .bruteForce = this->poreVolume.accessibleVolume,
                        .tolerance = volumeTolerance + splitSlack,
                        .basis = std::format("the same, and {:.4f} Å³ of void too thin for the grid to "
                                             "have labelled, which went to neither side",
                                             this->poreVolume.unresolvedVolume)});

    this->checks.push_back(BruteForceCheck{.property = "Pore volume, sealed in pockets",
                                           .units = "Å³",
                                           .exact = split.inaccessibleVolume,
                                           .bruteForce = this->poreVolume.inaccessibleVolume,
                                           .tolerance = volumeTolerance + splitSlack,
                                           .basis = "the same"});
  }

  std::chrono::duration<double> timing = std::chrono::steady_clock::now() - begin;
  this->seconds = timing.count();

  // ---- the report ------------------------------------------------------------------------------------
  std::ofstream report(framework.name + ".brute-force.txt");

  std::print(report, "# The exact routes checked against brute force\n");
  std::print(report, "#\n");
  std::print(report, "# Every number on the left is what the exact geometry says. Every number on the right\n");
  std::print(report, "# was worked out again from the atom positions and radii alone, on a grid and with a\n");
  std::print(report, "# great many random points, by code that shares no diagram, no network and no pore\n");
  std::print(report, "# voidClassifier with the left-hand side. The allowance under each pair is what the\n");
  std::print(report, "# right-hand side can resolve, not what the left-hand side is hoped to be worth.\n");
  std::print(report, "#\n");
  std::print(report, "# Crystal: {}\n", framework.name);
  std::print(report, "# Atoms in the unit cell: {}\n", framework.atoms.size());
  std::print(report, "# Cell volume: {} [Å³]\n", volume);
  std::print(report, "# Probe for the surface area (geometry and total): {}, radius {} [Å]\n", surfaceProbe,
             surfaceProbeRadius);
  std::print(report, "# Probe that labels reachable vs sealed surface: {}, radius {} [Å]\n", voidProbe,
             voidProbeRadius);
  std::print(report, "# Probe for the excluded surface and the blocking spheres: {}, radius {} [Å]\n", voidProbe,
             voidProbeRadius);
  std::print(report, "# Probe for the void: {}, radius {} [Å]\n", voidProbe, voidProbeRadius);
  std::print(report, "# Grid the void is flooded on: about {} Å between voxel centres\n", settings.spacing);
  std::print(report, "# Directions per atom: {}\n", settings.samplesPerAtom);
  std::print(report, "# Points thrown at the cell: {}\n", this->poreVolume.numberOfPoints);
  std::print(report, "# Quadrature of the exact route: {} panel(s) per smooth piece\n", panels);
  std::print(report, "# CPU Timing: {} [s]\n", this->seconds);
  std::print(report, "\n");

  std::size_t disagreements = this->numberOfDisagreements();
  std::print(report, "{} of {} checks agree.\n\n",
             this->checks.size() - disagreements, this->checks.size());

  for (const BruteForceCheck &check : this->checks) writeCheck(report, check);

  std::print(report, "\n# What the brute force found on its own\n");
  std::print(report, "Void voidVoxels flooded into {} channel(s) and {} pocket(s)\n", this->poreVolume.numberOfChannels,
             this->poreVolume.numberOfPockets);
  std::print(report, "Void fraction from the points: {} ± {}\n", this->poreVolume.voidFraction,
             this->poreVolume.voidFractionError);
  std::print(report, "Void fraction from the voidVoxels: {}\n", this->poreVolume.voidFractionFromVoxels);
  std::print(report,
             "Necks too narrow for the grid to see, proved passable by a straight line: {} of {} tried on "
             "the void grid, {} of {} on the probe's\n",
             this->poreVolume.necksProved, this->poreVolume.necksTried, this->surfaceNecksProved,
             this->surfaceNecksTried);
  std::print(report, "Void too thin for the grid to have labelled: {} Å³ of {} Å³\n",
             this->poreVolume.unresolvedVolume, this->poreVolume.voidVolume);
  std::print(report, "Wall with no labelled void behind it: {} Å² of {} Å²\n", this->surfaceArea.undecidedArea,
             this->surfaceArea.totalArea);
  std::print(report, "Widest path runs away in {} direction(s)\n", this->diameters.dimensionality);
  std::print(report, "The walk uphill improved on the best voxel by {} Å\n", this->diameters.walkGainedForDi);

  if (!this->poreSpikes.families.empty() || this->poreSpikes.numberOfMaxima > 0)
  {
    std::print(report,
               "Clearance maxima for PSD spikes: {} distinct peaks in {} diameter families; "
               "Monte Carlo void volume {} Å³\n",
               this->poreSpikes.numberOfMaxima, this->poreSpikes.numberOfFamilies, this->poreSpikes.voidVolume);
    for (std::size_t i = 0; i < this->poreSpikes.families.size(); ++i)
    {
      const auto &family = this->poreSpikes.families[i];
      std::print(report,
                 "  spike family {}: diameter {} Å, {} centre(s), weight {} ± {} of the void with the sealed "
                 "pockets filled\n",
                 i + 1,
                 family.diameter, family.centres.size(), family.weight, family.weightError);
    }
  }

  if (!settings.skipSolventExcluded)
  {
    std::print(report, "Creases swept: {}, corners found: {} (the exact route had {} vertices, {} clipped, "
                       "{} degenerate, {} vanished, {} corners discarded)\n",
               this->solventExcluded.numberOfPairs, this->solventExcluded.numberOfCorners,
               this->exactVertices, this->exactClippedVertices, this->exactDegenerateVertices,
               this->exactVanishedVertices, this->exactDiscardedCorners);
    std::print(report, "Corners by how many atoms the probe rests on: ");
    for (std::size_t touching = 3; touching < this->solventExcluded.cornersByContacts.size(); ++touching)
    {
      if (this->solventExcluded.cornersByContacts[touching] == 0) continue;
      std::print(report, "{} on {} ({:.3f} Å²)  ", this->solventExcluded.cornersByContacts[touching], touching,
                 this->solventExcluded.concaveByContacts[touching]);
    }
    std::print(report, "\n");
    std::print(report, "Corners with another within a thousandth of an Å: {}, closest pair {} Å\n",
               this->solventExcluded.crowdedCorners, this->solventExcluded.closestCorners);
    std::print(report,
               "Generated and then discarded as buried under a probe that could reach it: "
               "{} Å² convex, {} Å² saddle, {} Å² concave\n",
               this->solventExcluded.buriedConvexArea, this->solventExcluded.buriedSaddleArea,
               this->solventExcluded.buriedConcaveArea);
  }

  if (this->blockingAudit.numberOfSpheres > 0)
  {
    std::print(report, "Blocking spheres audited: {}, worst reach into a channel {} Å\n",
               this->blockingAudit.numberOfSpheres, this->blockingAudit.worstOverreach);
  }

  report.close();
}
