module;

export module voronoi_blocking_spheres;

import std;

import double3;
import unit_cell;
import crystal;
import pair_interactions;
import pore_accessibility;
import exact_void_split;

// What a blocking sphere is and how it is written out is the same wherever the spheres came from.
// Re-exported because a caller asking this route for them is asking for that type back.
export import blocking_spheres;

// Spheres covering the pockets a probe cannot reach, for a simulation to reject insertions in.
//
// A blocking sphere has two jobs and they pull against each other: it has to hold the pocket, or a molecule
// still gets into the part it misses, and it may not reach any channel, or the simulation loses part of its own
// pore. Both are settled by the surface, pocket by pocket, and neither is sampled.
//
// The boundary of a pocket is a closed surface, so the divergence theorem gives its volume and, with one more
// moment, its centroid; and about that centroid two distances are extrema over the same patches, each of them a
// sinusoid along a bounding circle and so available in closed form. The first is how far the pocket's own wall
// gets from the centre, which is the radius that holds the pocket exactly. The second is how near the boundary
// of the accessible void comes, which is the radius past which a sphere would block a pore. The lesser of the
// two is the sphere, and it needs no allowance for the resolution of anything, there being no resolution.
//
// Two things follow that the sampled route below could not have. Every pocket gets a sphere, however small it
// is, since a pocket is found from its boundary rather than by a point landing inside it. And a pocket gets one
// sphere: over the zeolite atlas, at a helium probe and at a nitrogen one, the covering radius is the lesser of
// the two everywhere --- the channel is never nearer to a pocket's centre than the pocket's own wall is, by
// 0.33 Å at the tightest and about 4 Å in the median --- so a single sphere holds the whole pocket and there is
// nothing left over to cover.
//
// The one case the argument does not reach is a pocket bent far enough round the framework for its centroid to
// lie in the void beyond it, where both radii are measured from the wrong side of a wall. That is refused
// rather than capped, and the structure falls back to sampling; it does not arise on the atlas.
// One sphere per pocket of a measured split: at the pocket's centre, of its blocking radius. They hold the positions
// of the probe's centre only. A simulation needs `cavityBlockingSpheres`.
export std::vector<BlockingSphere> exactBlockingSpheres(const ExactVoidSplit& split);

// The same pockets as balls of the bare structure, which is where the hybrid pore-size routes put them.
//
// These blocking spheres are drawn in the space of the probe's centre. The
// hybrid routes set it among the bare atoms instead and inflate everything by the radius of each row, so the
// sphere has to be carried into that space, and its two limits go opposite ways there. The cavity of a pocket
// reaches a probe radius beyond the wall the probe's centre sees, so the radius that holds it is the covering
// radius plus one; a molecule in a channel comes a probe radius nearer than its centre can, so the radius that
// keeps clear of the channel is the channel radius less one. The lesser of the two, as before. Left in the
// centre's space, a sphere would leave a shell of every cavity open below the probe's diameter and reach a
// probe radius into the channel above it. A pocket whose two limits cross leaves no sphere at all.
export std::vector<BlockingSphere> bareBlockingSpheres(const ExactVoidSplit& split, double probeRadius);

// Whether that one sphere holds the whole cavity of the pocket: whether it is taken out to the wall before it is
// stopped by a channel. Where it is not, part of the cavity is outside it (all of it where the two limits cross),
// and the hybrid routes add the spheres of the sampled route.
export bool bareSphereHoldsThePocket(const PocketGeometry& pocket, double probeRadius);

// The radius a simulation blocks a pocket with: the whole cavity, up to the atoms around it.
//
// A simulation tests the centres of the atoms of a molecule, not the centre of the probe the pocket was found with.
// An atom smaller than the probe, or one that is only partly coupled (CFCMC), fits where the probe's centre does not:
// between the outermost position of that centre and the wall. In a pocket that just holds the probe the positions of
// its centre are a ball of a few hundredths of an Ångström, and a sphere of that radius blocks nothing. So the probe's
// radius is added, as far as the channels allow, for atoms of any size. The sphere is never smaller than the one that
// holds the positions of the probe's centre: that one reaches no position of a probe in a channel either.
export double cavityBlockingRadius(const PocketGeometry& pocket, double probeRadius);
export std::vector<BlockingSphere> cavityBlockingSpheres(const ExactVoidSplit& split, double probeRadius);

// The same for pockets that are sampled ('computeBlockingSpheres'); 'spheres' are those of the probe's centre.
export std::vector<BlockingSphere> cavityBlockingSpheres(const PoreAccessibility& accessibility,
                                                         std::size_t numberOfSamples, double probeRadius,
                                                         const std::vector<BlockingSphere>& spheres);

// The sites of the blocked structure the hybrid pore-size routes sweep: the framework's atoms, and the bare
// blocking spheres of the pockets sealed to the probe of `probeAccessibility` -- measured from `split` where
// that can be, sampled on `numberOfSamples` points where it is refused, and both where a measured sphere does
// not hold the cavity of its pocket -- with the balls hidden inside another dropped, as the diagram would refuse
// them.
//
// With `bare`, the network of the same atoms at a vanishing probe, the rooms the probe cannot touch are filled
// as well; see `untouchedRoomSpheres`.
export std::vector<BlockingSphere> hybridBlockedBalls(const PoreAccessibility& probeAccessibility,
                                                      const ExactVoidSplit& split,
                                                      const std::vector<double3>& fractionalPositions,
                                                      const std::vector<double>& radii, double probeRadius,
                                                      std::size_t numberOfSamples,
                                                      const PoreAccessibility* bare = nullptr);

// Spheres over the rooms of the bare void that the probe cannot touch, among the bare atoms.
//
// The pockets above are places the probe's centre can stand in and not leave. A cavity narrower than the probe
// holds no position of its centre, so it is no pocket and has no sphere: the double four-ring of LTA, the
// hexagonal prism of FAU. Swept bare, such a cavity is joined to the channels through rings no probe passes
// and is counted with the corrugation of their walls, which it is not. What tells the two apart is whether
// the probe touches the room: a room is a peak of the bare clearance, with the sphere of that clearance about
// it, and it is corrugation where some position the probe reaches from a channel puts the probe's own sphere
// across that one, as a probe resting over a dimple of the wall does. A room no reachable position comes that
// near is behind a wall, and it is filled, by the sphere about its peak that stops a probe radius short of the
// nearest reachable position: every point inside is further than the probe's radius from anywhere the probe
// can be, so nothing the probe touches is blocked whatever the sphere swallows.
//
// The distance to the nearest channel-facing patch bounds the radius. The channel graph's free
// balls and passages give an independent limit for narrow channels.
export std::vector<BlockingSphere> untouchedRoomSpheres(const PoreAccessibility& probeAccessibility,
                                                        const PoreAccessibility& bare, double probeRadius);

// Why the measured spheres cannot be written for a structure, and empty where they can. It is the split's own
// rejection, plus the one thing that is a reason here and nowhere else: a pocket whose centroid the classifier
// puts in a channel, which is a centre no radius makes safe.
export std::string measuredSpheresRefused(const ExactVoidSplit& split);

// Why the measured spheres cannot be handed to a simulation as its blocking spheres: the reasons above, and a
// pocket the one sphere about its centroid does not hold, a channel being nearer the centroid than the far end of
// the pocket is (`coversPocket`). The sphere is then capped at the channel, and the rest of the pocket, or all of
// it where the centroid of a bent pocket lies in the wall, stays open to insertion. A simulation is given the
// several spheres of the sampled route instead; the hybrid pore-size routes take the capped sphere together with
// those (`bareSphereHoldsThePocket`).
export std::string blockingSpheresRefused(const ExactVoidSplit& split);

// The balls with nothing of their own to block, dropped. In a sealed, highly symmetric structure a pocket's
// centroid lands on a special position, and that is exactly where the centroid of the small pocket it wraps
// around, or a framework atom, may also sit: a shell-shaped pocket has its centroid at its symmetry centre.
// The contained ball then adds nothing to the union of balls, which is all the blocked geometry is, and carried
// further as a site of a diagram it is refused for coinciding with the ball that holds it. The hybrid pore-size
// routes therefore run the combined list of framework atoms and blocking spheres through this. In the
// additively weighted metric a ball is hidden by another exactly when it is geometrically contained
// (|c₁−c₂| + r₁ ≤ r₂, at the nearest periodic image), so nothing a diagram would have kept is dropped.
export std::vector<BlockingSphere> withoutContainedSpheres(const UnitCell& unitCell,
                                                           std::vector<BlockingSphere> spheres);

// The sampled route, kept for the structures a measured split has to refuse and for the comparison.
//
// Points of the void that a probe cannot reach are grouped by pocket and each pocket covered by spheres taking
// the widest first. A sphere reaches as far as the pocket does and no further than the nearest position the
// probe can occupy from a channel. Both are measured between sample points, which are positions of the probe's
// *centre*, so neither needs a further allowance for the probe's size -- an earlier version added one to the
// first and subtracted one from the second, and since the two limits are typically only a few Å apart that left
// nothing in between: the radii collapsed and a pocket came back covered by hundreds of spheres too small to
// block anything, or was abandoned altogether.
//
// Neither is left to the samples alone. The pockets start from the diagram's own nodes, so that one too small
// for a sample to land in is still covered; and the channel is also the diagram's, the free balls at its
// accessible nodes and the passages between them, which bound a sphere wherever the samples missed a channel too
// thin for them, or all of it.
//
// Below both limits sits a floor that holds regardless: a sphere of the clearance at its centre holds no atom,
// so it lies in the free space, and being connected it cannot cross the neck that made the pocket a pocket.
// Such a sphere is inside the pocket by construction. That floor is the sampled route's version of the argument
// the measured one makes throughout.
//
// It runs over whatever accessibility classifier is handed to it, so that the same spheres can be found from a
// network taken from the radical diagram or from the Apollonius diagram. The probe radius is not a parameter: it
// is already in the inflated radii the classifier carries, which is what the clearance is measured against.
//
// `bareAllowance` is the one case where an allowance is right: the spheres are wanted among the bare atoms, as
// `bareBlockingSpheres` gives the measured ones, and then the reach grows by it and the channel limit comes
// down by it, for the reason given there. So does the floor: the clearance is how near a position of the probe in
// a channel can be, and its ball comes the allowance nearer. Zero, the default, is the space of the probe's centre.
// The spheres are then those the same covering gives among the positions of the probe's centre, with the
// channel limit brought in by twice the allowance, each made the allowance wider: a sampled position is done
// with when the ball of that radius about it is inside a sphere, not when the position is.
export std::vector<BlockingSphere> computeBlockingSpheres(const PoreAccessibility& accessibility,
                                                          std::size_t numberOfSamples, double bareAllowance = 0.0);

// Writes the `.block` file a simulation reads back, which is a count and one line of fractional centre and
// radius per sphere and nothing else, and beside it an account of where the spheres came from.
export void writeBlockingSpheres(const std::string& frameworkName, const std::string& diagramName,
                                 const std::string& probeName, double probeRadius,
                                 const std::vector<BlockingSphere>& spheres, const std::vector<PocketGeometry>& pockets,
                                 const std::string& fallbackReason);

export struct VoronoiBlockingSpheres
{
  // In the space of the probe's centre, for the analyses that place that probe.
  std::vector<BlockingSphere> spheres;

  // The whole cavities, for a simulation ('cavityBlockingRadius').
  std::vector<BlockingSphere> cavities;

  // Whether the spheres came from the surface or from sampling, and why not from the surface when they did not.
  bool measured{false};
  std::string fallbackReason;

  // The pockets the spheres stand for, when they were measured.
  std::vector<PocketGeometry> pockets;

  // Half the probe's Lennard-Jones size, which is what the spheres were found against.
  double probeRadius{0.0};

  // The spheres and nothing else. This is the half a simulation wants, which asks for the pockets of the
  // framework it is about to run in and holds the answer in memory: it has its own output to report them in,
  // and a file named after the framework would be written once per component and read by nobody.
  void compute(const PairInteractions& interactions, const Crystal& framework, std::string probePseudoAtom,
               std::optional<std::size_t> numberOfSamples = std::nullopt);

  // The same, against radii given as lengths rather than read off rows of the table.
  //
  // A probe is not obliged to be a pseudo-atom of the force field the structure was described by. The
  // nitrogen the analyses measure with is a size and nothing else, and a force field written for a
  // simulation has no reason to carry it; asking it to would refuse the structures that answer this best.
  void compute(const UnitCell& unitCell, const std::vector<double3>& fractionalPositions,
               const std::vector<double>& radii, double probeRadius,
               std::optional<std::size_t> numberOfSamples = std::nullopt);

  // The same, and then the `.block` file and the report beside it, which is what a run of the analysis on its
  // own is for.
  void run(const PairInteractions& interactions, const Crystal& framework, std::string probePseudoAtom,
           std::optional<std::size_t> numberOfSamples = std::nullopt);
};
