module;

module voronoi_accessible_volume;

import std;

import double3;
import randomnumbers;
import skspacegroupdatabase;
import crystal;
import pair_interactions;
import units;
import pore_accessibility;
import exact_union_volume;
import exact_void_split;

VolumeSample sampleAccessibleVolume(const PoreAccessibility& accessibility, std::size_t numberOfSamples)
{
  RandomNumber random{samplingSeed};

  std::size_t samples = std::max<std::size_t>(1, numberOfSamples);
  std::size_t accessibleCount = 0;
  std::size_t inaccessibleCount = 0;
  for (std::size_t s = 0; s < samples; ++s)
  {
    // One point a sample, and a point the classifier leaves undecided is not drawn again. It is left undecided
    // for want of a node with room for the probe anywhere, which is said of the network and not of the point:
    // another point comes back the same unless it falls in an atom, and to draw until one does is to count void
    // as solid.
    double3 fractional(random.uniform(), random.uniform(), random.uniform());
    const PointClassification classification = accessibility.classify(accessibility.unitCell.cell * fractional);
    if (classification.resample)
    {
      // A cell without atoms has no network to decide a point with, and nothing in the way of the probe either:
      // every point of it is open.
      //
      // With atoms the point is outside every one of them, which the classifier asks first, so it is void; and
      // with no node in a pore there is no channel for it to be part of, so it is void that cannot be reached.
      // The network can be without such a node where there is void: a node that several vertices were gathered
      // into has the least room of them, and none where one of them had none. Such points were dropped as solid,
      // those drawn again that landed in an atom with them, and the void fraction of such a structure came out
      // nought where the measured route, which takes the void from the union of the atoms and not from the
      // nodes, has all of it inaccessible.
      if (accessibility.atomPositions.empty())
        ++accessibleCount;
      else
        ++inaccessibleCount;
      continue;
    }
    if (classification.inside) continue;
    if (classification.accessible)
      ++accessibleCount;
    else
      ++inaccessibleCount;
  }

  return VolumeSample{static_cast<double>(accessibleCount) / static_cast<double>(samples),
                      static_cast<double>(inaccessibleCount) / static_cast<double>(samples)};
}

void VoronoiAccessibleVolume::run(const PairInteractions& interactions, const Crystal& framework,
                                  std::string probePseudoAtom, Method method,
                                  std::optional<std::size_t> numberOfSamples,
                                  std::optional<std::size_t> subdivisions)
{
  std::chrono::steady_clock::time_point time_begin = std::chrono::steady_clock::now();

  // (every member is a result: an object used a second time kept what the second run does not set, the pockets and
  // the measured division of the first when the second fell back to sampling)
  *this = VoronoiAccessibleVolume{};

  std::optional<std::size_t> probeType = interactions.findType(probePseudoAtom);
  if (!probeType.has_value())
  {
    throw std::runtime_error("VoronoiAccessibleVolume: Unknown probe-atom type\n");
  }
  double probeRadius = interactions.radius(probeType.value());

  std::vector<double3> fractionalPositions;
  std::vector<double> radii;
  for (const CrystalAtom& atom : framework.atoms)
  {
    fractionalPositions.push_back(framework.unitCell.inverseCell * atom.position);
    std::size_t type = atom.type;
    radii.push_back(interactions.radius(type));
  }

  PoreAccessibility accessibility =
      PoreAccessibility::create(framework.unitCell, fractionalPositions, radii, probeRadius);

  double volume = framework.unitCell.volume;
  std::size_t samples = numberOfSamples.value_or(static_cast<std::size_t>(200.0 * volume));  // 200 per Å³
  samples = std::max<std::size_t>(1, samples);
  const std::size_t panels = std::max<std::size_t>(1, subdivisions.value_or(1));

  // One classified sweep of the patches carries both halves of the answer: the volume of the union, hence
  // the whole of the void, and the volume of every sealed pore, from the surface that bounds it.
  bool sampled = method != Method::Exact;
  if (method == Method::Exact)
  {
    ExactVoidSplit split = exactVoidSplitByComponents(accessibility, volume, panels);
    voidVolume = split.voidVolume;
    voidFraction = voidVolume / volume;
    closureDefect = split.closureDefect;
    numberOfPockets = split.numberOfPockets;
    numberOfSurfaces = split.numberOfSurfaces;
    provedSurfaces = split.provedSurfaces;
    provedPockets = split.provedPockets;
    numberOfEnclosedSolids = split.numberOfEnclosedSolids;
    signDisagreements = split.signDisagreements;
    signDisagreementVolume = split.signDisagreementVolume;
    splitRejection = split.rejection;
    pockets = split.pockets;

    if (split.reliable)
    {
      splitMeasured = true;
      accessibleVolume = split.accessibleVolume;
      inaccessibleVolume = split.inaccessibleVolume;
      accessibleVolumeFraction = accessibleVolume / volume;
      inaccessibleVolumeFraction = inaccessibleVolume / volume;
    }
    else
    {
      // Surface that faces no pore, or a pocket whose boundary did not close: the arcs cannot be trusted
      // to divide the void, so the division falls back on the sampling it was to have replaced. The total
      // stands either way, belonging to the union of the atoms rather than to the classifier.
      sampled = true;

      // (and the pockets are the rejected division's own, so the table of them goes with it)
      pockets.clear();
    }
  }

  if (sampled)
  {
    VolumeSample sample = sampleAccessibleVolume(accessibility, samples);
    accessibleVolumeFraction = sample.accessibleFraction;
    inaccessibleVolumeFraction = sample.inaccessibleFraction;
    accessibleVolume = accessibleVolumeFraction * volume;
    inaccessibleVolume = inaccessibleVolumeFraction * volume;

    if (method != Method::Exact)
    {
      voidFraction = accessibleVolumeFraction + inaccessibleVolumeFraction;
      voidVolume = voidFraction * volume;
    }
    else
    {
      // The total is the measured one, and what the sampling is asked for is how it divides. Reported as the
      // sample's own two volumes, the parts did not add to the whole they are parts of, and by the scatter of
      // the sample the accessible one could come out the larger of the two. So the sample's proportion is
      // applied to the measured void.
      const double sampledVoid = accessibleVolumeFraction + inaccessibleVolumeFraction;
      // With no sampled void, use the graph to decide whether any channel exists.
      const bool hasChannel = std::ranges::contains(accessibility.nodeAccessible, 1);
      const double accessibleShare = sampledVoid > 0.0 ? accessibleVolumeFraction / sampledVoid : (hasChannel ? 1.0 : 0.0);
      accessibleVolume = accessibleShare * voidVolume;
      inaccessibleVolume = voidVolume - accessibleVolume;
      accessibleVolumeFraction = accessibleVolume / volume;
      inaccessibleVolumeFraction = inaccessibleVolume / volume;
    }
  }

  std::chrono::duration<double> timing = std::chrono::steady_clock::now() - time_begin;

  double densityCrystal = framework.mass / (volume * Units::Angstrom * Units::Angstrom * Units::Angstrom *
                                                    1.0e6 * Units::AvogadroConstant);
  // cm³/g : (fraction * volume[Å³]) converted to cm³ per gram
  // (per gram of a framework that has a mass: one without atoms gave a division by zero)
  double toGravimetric = framework.mass > 0.0 ? (Units::Angstrom * Units::Angstrom * Units::Angstrom * 1.0e6) *
                                                    Units::AvogadroConstant / framework.mass
                                              : 0.0;

  std::ofstream myfile;
  myfile.open(framework.name + ".voronoi.av.txt");
  std::print(myfile, "# Void volume (Voronoi, {})\n", method == Method::Exact ? "exact" : "Monte Carlo");
  std::print(myfile, "# Crystal: {}\n", framework.name);
  std::print(myfile, "# Probe atom: {} radius: {} [Å]\n", probePseudoAtom, probeRadius);
  if (!splitMeasured) std::print(myfile, "# Number of samples: {}\n", samples);
  std::print(myfile, "# Crystal volume: {} [Å³]\n", volume);
  std::print(myfile, "# Crystal density: {} [g/cm³]\n", densityCrystal);
  if (method == Method::Exact)
  {
    std::print(myfile, "# Quadrature behind the patch areas: {} panel(s) per smooth piece\n", panels);
    std::print(myfile, "# Pockets measured: {}\n", numberOfPockets);
    std::print(myfile, "# Connected surfaces: {}, of which {} settled by a free ball; pockets so settled: {}\n",
               numberOfSurfaces, provedSurfaces, provedPockets);
    if (numberOfEnclosedSolids > 0)
    {
      std::print(myfile, "# Clusters standing inside a pocket, whose room was subtracted: {}\n",
                 numberOfEnclosedSolids);
    }
    if (signDisagreements > 0)
    {
      std::print(myfile, "# Pockets the network takes for channels: {} ({} Å³)\n", signDisagreements,
                 signDisagreementVolume);
    }
    if (splitMeasured)
    {
      std::print(myfile, "# Closure defect over the pockets: {} (zero for a boundary that closes)\n", closureDefect);
    }
    else
    {
      std::print(myfile, "# The measured division was rejected ({}); the division below is sampled\n",
                 splitRejection);
    }
  }
  std::print(myfile, "# CPU Timing: {} [s]\n", timing.count());
  std::print(myfile, "Void volume:         fraction {}  {} [Å³]  {} [cm³/g]{}\n", voidFraction, voidVolume,
             voidVolume * toGravimetric, method == Method::Exact ? "  (measured)" : "");
  std::print(myfile, "Accessible volume:   fraction {}  {} [Å³]  {} [cm³/g]{}\n", accessibleVolumeFraction,
             accessibleVolume, accessibleVolume * toGravimetric, splitMeasured ? "  (measured)" : "");
  std::print(myfile, "Inaccessible volume: fraction {}  {} [Å³]  {} [cm³/g]{}\n", inaccessibleVolumeFraction,
             inaccessibleVolume, inaccessibleVolume * toGravimetric, splitMeasured ? "  (measured)" : "");

  if (!pockets.empty())
  {
    std::print(myfile, "\n");
    std::print(myfile, "# Each pocket, from the surface around it. The centre is the centroid of the region, a\n");
    std::print(myfile, "# moment of the same arcs that give the volume. `free` is the largest ball about that\n");
    std::print(myfile, "# centre holding no atom: it is free space and connected, so it cannot cross the neck\n");
    std::print(myfile, "# that sealed the pocket off and lies wholly within it, which makes it a blocking\n");
    std::print(myfile, "# sphere that can be written down without sampling anything. `covering` is the other\n");
    std::print(myfile, "# end of it, the farthest the pocket's own wall gets from the centre, so a ball of that\n");
    std::print(myfile, "# radius holds the whole pocket; it is attained rather than bounded, but whether it also\n");
    std::print(myfile, "# reaches through the neck into a channel only the channel can say. `equivalent` is the\n");
    std::print(myfile, "# radius of the ball of the pocket's own volume and sits between the two, so the three\n");
    std::print(myfile, "# together say how round the pocket is: they agree for a spherical cavity and spread\n");
    std::print(myfile, "# apart for one drawn out along a channel, where one ball will not cover it.\n");
    std::print(myfile, "# `channel` is how far the nearest point of the accessible void is, which is what caps a\n");
    std::print(myfile, "# sphere that would otherwise block part of a pore, and `blocking` is the lesser of it and\n");
    std::print(myfile, "# the covering radius: the sphere this pocket is blocked with, marked where it does not\n");
    std::print(myfile, "# hold the whole of the pocket.\n");
    std::print(myfile,
               "#     s_a         s_b         s_c      volume [Å³]  area [Å²]  free [Å]  equivalent [Å]"
               "  covering [Å]  channel [Å]  blocking [Å]\n");
    for (const PocketGeometry& pocket : pockets)
    {
      std::print(myfile, "Pocket: {:11.7f} {:11.7f} {:11.7f} {:11.5f} {:11.5f} {:9.4f} {:9.4f} {:9.4f} {:>9} {:9.4f}{}\n",
                 pocket.centreFractional.x, pocket.centreFractional.y, pocket.centreFractional.z, pocket.volume,
                 pocket.area, pocket.freeRadius, pocket.equivalentRadius, pocket.coveringRadius,
                 pocket.hasChannel() ? std::format("{:9.4f}", pocket.channelRadius) : "none",
                 pocket.blockingRadius(), pocket.coversPocket() ? "" : "  (capped short of the pocket)");
    }
  }
  myfile.close();
}
