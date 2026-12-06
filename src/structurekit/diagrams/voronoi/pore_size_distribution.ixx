module;

export module voronoi_pore_size_distribution;

import std;

import crystal;
import pair_interactions;
import exact_pore_size_distribution;

// The pore-size distribution of Gelb and Gubbins in closed form, with the pores taken from the radical
// (Voronoi) network.
//
// The curve itself asks nothing of any diagram: it is the volume of the union of the balls of a given radius
// that fit in the void, and that is the volume enclosed by the solvent excluded surface of the framework. What
// the network is for is the one thing the geometry leaves open, which is whether a pocket the probe cannot
// reach ought to count, and that only divides the curve rather than changing it.
export struct VoronoiPoreSizeDistribution
{
  PoreSizeDistributionCurve curve;

  // `probePseudoAtom` is the accessibility / blocking probe. `floorRadius` is the diameter floor of the
  // primary curve (default 0 = hybrid: block sealed pockets, keep bare pore sizes on the rest). A floor below
  // the probe's radius keeps the hybrid route and flattens it below twice the floor; one at or above it takes
  // the probe-occupiable curve from the surfaces directly. With `peaksOnly`, only room-size spikes are
  // evaluated (see `exactPoreSizePeaks`).
  void run(const PairInteractions& interactions, const Crystal& framework, std::string probePseudoAtom,
           std::optional<double> maximumDiameter, std::optional<std::size_t> numberOfBins,
           std::size_t subdivisions = 1, double floorRadius = 0.0, bool peaksOnly = false);
};

// The report both diagrams write, the two differing only in the name in it.
export void writePoreSizeDistribution(const Crystal& framework, const std::string& diagramName,
                                      const std::string& probePseudoAtom, const PoreSizeDistributionCurve& curve);

// Peaks-only report: room diameters and the void fraction that sits at each, without continuous rows.
export void writePoreSizePeaks(const Crystal& framework, const std::string& diagramName,
                               const std::string& probePseudoAtom, const PoreSizeDistributionCurve& curve);

// Promote a bare PSD of the framework with He pockets filled by blocking spheres into the hybrid report
// shape. The open-framework whole-void curve is not computed: only the blocked network is physical for
// adsorption. `accessibilityRadius` is recorded as the blocking probe and `floorRadius`, below it, as the
// floor the blocked sweep was flattened under. Without a floor the bare curve is mirrored into the primary
// columns; with one, the primary columns already hold the flattened curve and are kept.
// `frameworkVoidVolume` is the bare void of the framework before anything was blocked, for the report.
export PoreSizeDistributionCurve hybridFromBlockedCurve(PoreSizeDistributionCurve blocked,
                                                        double accessibilityRadius, double floorRadius = 0.0,
                                                        double frameworkVoidVolume = 0.0);

// Whether a curve is the hybrid: a blocking probe, and a floor short of it.
export bool hybridCurve(const PoreSizeDistributionCurve& curve);

// The hybrid curve of a structure in which the blocking probe has no channel anywhere: nothing is reachable, so
// every volume, weight and row is zero (the framework's own void is kept for the report). The blocked sweep at a
// vanishing probe would otherwise count the void narrower than the probe that still runs through the crystal,
// and the rooms of it no position of the probe is anywhere near, as probe-accessible pores.
export PoreSizeDistributionCurve hybridWithNothingReachable(PoreSizeDistributionCurve curve);
