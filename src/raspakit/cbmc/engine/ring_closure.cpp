module;

module cbmc_ring_closure;

import std;

import atom;
import double3;
import double3x3;
import randomnumbers;
import cbmc_grow_context;
import component;
import move_statistics;
import chiral_center;
import bond_potential;
import bend_potential;
import intra_molecular_potentials;
import cbmc_util;
import cbmc_constants;
import cbmc_statistics;
import cbmc_grow_step;

namespace
{
namespace Constants = CBMC::Constants;

// Samples the internal conformation of a cyclic cluster (kept closed by its closure bonds) plus the
// junction tilt. Carries no Rosenbluth weight. The step-constant data (move units, Fixed-bond pivots,
// crankshaft candidates, monitored chiral centres, the ring-internal bonded terms) was derived once
// when the plan was built ('GrowStep::ring'); the sampler binds it to one chain and runs:
//
//   1. seed:      an independent ring conformation, rigidly oriented about the anchor with the parity
//                 of every monitored chiral centre preserved;
//   2. relax:     an internal Metropolis Monte-Carlo on the ring-internal bonded terms, one of four
//                 symmetric moves per trial (crankshaft, whole-ring tilt, single-atom move, rigid-unit
//                 move), all constraint-preserving, all parity-guarded;
//   3. result:    the positions of the step's next-beads.
//
// A cyclic cluster may pass through rigid-body fragments (e.g. a macrocycle of rigid rings linked by
// flexible bridges); those fragments are moved as whole rigid units so their internal geometry stays
// exact.
class RingSampler
{
 public:
  RingSampler(RandomNumber &random, const CBMC::GrowthSettings &settings, double beta, const Component &component,
              std::vector<Atom> &chainAtoms, const CBMC::GrowStep &step)
      : random_(random),
        settings_(settings),
        beta_(beta),
        component_(component),
        step_(step),
        ring_(step.ring),
        nextBeads_(step.nextBeads),
        chain_(chainAtoms),
        scratch_(chainAtoms, step),
        anchorPosition_(chainAtoms[step.currentBead].position),
        displacementStats_(component.cbmcMoveStatistics[step.currentBead].ringDisplacementChange),
        rotationStats_(component.cbmcMoveStatistics[step.currentBead].ringRotationChange),
        crankshaftStats_(component.cbmcMoveStatistics[step.currentBead].ringCrankshaftMove),
        saved_(step.nextBeads.size())
  {
    // Reference parities of the chiral centres whose four atoms all have positions during this step:
    // the bond/bend/torsion model is achiral (a mirror image has the same energy), so without this
    // guard the internal MC could invert a declared stereocentre, e.g. flip a cis ring fusion to trans.
    monitoredCenters_.reserve(ring_.monitoredChiralCenters.size());
    for (const ChiralCenter &center : ring_.monitoredChiralCenters)
    {
      monitoredCenters_.push_back({center.ids, CBMC::chiralSignedVolume(center.ids, component.atoms)});
    }

    // A rigid unit of four or more atoms off one plane has a handedness as well, declared or not: a mirror image
    // keeps every distance and angle of it (so neither the energy nor the constrained geometry tells), but it is
    // not the unit, and no rotation of the rigid body takes the one into the other (the fit of its orientation for
    // molecular dynamics has none to find; a chiral unit became its enantiomer). One quadruple of each unit placed
    // in this step is monitored like a declared centre, which keeps the mirror images of the seed and the moves of
    // the walk to those that leave the unit as it is.
    std::vector<bool> placed(component.atoms.size(), false);
    for (std::size_t atom : step.nextBeads) placed[atom] = true;
    placed[step.currentBead] = true;
    if (step.previousBead.has_value()) placed[step.previousBead.value()] = true;
    for (const auto &fragment : component.fragmentGraph.fragments)
    {
      if (!fragment.isRigidBody()) continue;
      std::vector<std::size_t> atoms;
      for (std::size_t atom : fragment.atoms)
      {
        if (atom < placed.size() && placed[atom]) atoms.push_back(atom);
      }
      if (atoms.size() < 4) continue;
      // the quadruple of the largest volume from the first atom and its two farthest-apart partners: any with a
      // volume well off zero will do
      double scale = 0.0;
      for (std::size_t atom : atoms)
      {
        scale = std::max(scale, (component.atoms[atom].position - component.atoms[atoms[0]].position).length());
      }
      std::array<std::size_t, 4> best{};
      double bestVolume = 0.0;
      for (std::size_t i = 1; i < atoms.size(); ++i)
      {
        for (std::size_t j = i + 1; j < atoms.size(); ++j)
        {
          for (std::size_t k = j + 1; k < atoms.size(); ++k)
          {
            const std::array<std::size_t, 4> ids{atoms[0], atoms[i], atoms[j], atoms[k]};
            const double volume = CBMC::chiralSignedVolume(ids, component.atoms);
            if (std::abs(volume) > std::abs(bestVolume))
            {
              bestVolume = volume;
              best = ids;
            }
          }
        }
      }
      if (std::abs(bestVolume) > 1.0e-6 * scale * scale * scale) monitoredCenters_.push_back({best, bestVolume});
    }
  }

  // Empty when no orientation of the seed gives every monitored centre its declared parity: the relaxation rejects
  // every move that breaks a parity, so a wrong seed came back unrelaxed and with the wrong chirality.
  std::optional<std::vector<Atom>> sample()
  {
    if (!seed()) return std::nullopt;
    relax();

    std::vector<Atom> result(nextBeads_.size());
    for (std::size_t k = 0; k != nextBeads_.size(); ++k) result[k] = chain_[nextBeads_[k]];
    return result;
  }

 private:
  // ----------------------------------------------------------------------------------------------
  // Seeding.
  // ----------------------------------------------------------------------------------------------

  // Seed geometry: an independent, well-mixed ideal-gas conformation from the reservoir (so different
  // grows start from different ring puckers), or the reference geometry while the reservoir is still
  // being built. A reservoir member keeps the exact internal geometry of any rigid sub-fragment, so
  // rigid parts of the ring stay rigid. The declared chirality reference stays 'component.atoms'.
  const std::vector<Atom> &seedGeometry()
  {
    const std::vector<std::vector<Atom>> &reservoir = component_.conformationReservoir;
    if (reservoir.empty()) return component_.atoms;
    return reservoir[random_.uniform_integer(0, reservoir.size() - 1)];
  }

  void placeSeedWithRotation(const std::vector<Atom> &seedAtoms, const double3x3 &rotation)
  {
    const double3 anchorReference = seedAtoms[step_.currentBead].position;
    for (std::size_t atom : nextBeads_)
    {
      chain_[atom].position = anchorPosition_ + rotation * (seedAtoms[atom].position - anchorReference);
    }
  }

  // Reflects the placed ring body through a plane containing the previous-current axis.
  //
  // A proper rotation of the reference geometry preserves the parity of every chiral centre that lies
  // entirely inside the rigidly placed ring body, so only a centre that also involves the junction's
  // placed neighbour can come out with the wrong parity. Reflecting the body through a plane that
  // contains the axis flips exactly those junction-involving centres while preserving all internal
  // distances and the bend angles to the anchor -- the bonded model is achiral, so the reflected seed
  // has identical energy. Because a reflection is improper it also flips any body-internal centre, so
  // it is only a valid fix when it restores every monitored parity at once: the caller keeps it only
  // when 'parityPreserved()' then holds. This makes the dominant single-junction-stereocentre case an
  // O(1), deterministic correction instead of a random re-roll.
  void reflectThroughJunctionPlane() { reflectThroughPlane(junctionPlaneNormal()); }

  // without a placed neighbour any plane through the anchor will do
  double3 junctionPlaneNormal()
  {
    return step_.previousBead.has_value()
               ? double3::perpendicular((chain_[step_.previousBead.value()].position - anchorPosition_).normalized(),
                                        random_.randomVectorOnUnitSphere())
               : random_.randomVectorOnUnitSphere();
  }

  void reflectThroughPlane(const double3 &normal)
  {
    for (std::size_t atom : nextBeads_)
    {
      const double3 relative = chain_[atom].position - anchorPosition_;
      chain_[atom].position = anchorPosition_ + (relative - 2.0 * double3::dot(relative, normal) * normal);
    }
  }

  // The seed or its mirror image through a plane through the anchor, with equal probability. The seeds are
  // conformations of the whole molecule, and of the two forms of a ring that are each other's mirror image (the
  // two chairs of a six-ring) the molecule prefers the one its substituents sit well on, while to the terms this
  // step samples the two are the same. The walk below seldom takes a ring from one to the other, so the form the
  // substituents dislike was proposed as rarely as the molecule shows it, and then weighted down once more by the
  // growth of the substituents: the diaxial form of a trans-1,2-disubstituted ring came out twenty times too
  // rare. The mirror image is taken only where it is the same to this step: no monitored centre changes its
  // parity, and the energy the walk samples is unchanged (a torsion with a phase tells the two apart, and so
  // does a term to a placed atom off the plane).
  template <typename Normal>
  void takeSeedOrMirrorImage(Normal normal)
  {
    if (!(random_.uniform() < 0.5)) return;
    const double energy = baseEnergy();
    const std::vector<double> constrained = constrainedGeometry();
    saveNextBeads();
    reflectThroughPlane(normal());
    // The energy does not see the constraints: a FIXED bond (and a FIXED or RIGID bend) has no energy at any
    // geometry, so a mirror image that tore a closure bond to an atom of the unit off the plane passed the energy
    // test (and was kept by the relaxation). The constrained lengths and angles have to come out as they were.
    const std::vector<double> reflected = constrainedGeometry();
    bool constraintsHeld = true;
    for (std::size_t i = 0; i < constrained.size(); ++i)
    {
      constraintsHeld =
          constraintsHeld && std::abs(reflected[i] - constrained[i]) <= 1.0e-8 * (1.0 + std::abs(constrained[i]));
    }
    if (!parityPreserved() || !constraintsHeld || std::abs(baseEnergy() - energy) > 1.0e-8 * (1.0 + std::abs(energy)))
    {
      restoreNextBeads();
    }
  }

  // The lengths of the FIXED bonds and the angles of the FIXED and RIGID bends of the ring, in the order of its
  // potentials.
  std::vector<double> constrainedGeometry() const
  {
    const Potentials::IntraMolecularPotentials& intra = ring_.internalPotentials;
    std::vector<double> values;
    for (const BondPotential& bond : intra.bonds)
    {
      if (bond.type != BondType::Fixed) continue;
      values.push_back((chain_[bond.identifiers[0]].position - chain_[bond.identifiers[1]].position).length());
    }
    for (const BendPotential& bend : intra.bends)
    {
      if (bend.type != BendType::Fixed && bend.type != BendType::Rigid) continue;
      const double3 u = chain_[bend.identifiers[0]].position - chain_[bend.identifiers[1]].position;
      const double3 v = chain_[bend.identifiers[2]].position - chain_[bend.identifiers[1]].position;
      values.push_back(std::atan2(double3::cross(u, v).length(), double3::dot(u, v)));
    }
    return values;
  }

  // Anchored ring (see 'GrowStep::RingSamplerData::placedFrame'): the seed is laid onto the placed rigid unit, the
  // rotation that carries the unit of the seed geometry onto the unit in the chain. The unit is rigid, so the two
  // are congruent and the ring leaves the seed closed onto every atom of the unit it is bonded to. A unit whose
  // atoms lie on one line leaves the rotation about that line open: it is drawn at random, and sampled further
  // by 'tiltMove'.
  void placeSeedOnFrame(const std::vector<Atom> &seedAtoms)
  {
    const std::vector<std::size_t> &frame = ring_.placedFrame;
    const double3 seedOrigin = seedAtoms[frame[0]].position;

    // the frame atom farthest from the anchor, and the one farthest from the line through the two
    std::size_t first = frame[1];
    for (std::size_t atom : frame)
    {
      if ((seedAtoms[atom].position - seedOrigin).length() > (seedAtoms[first].position - seedOrigin).length())
        first = atom;
    }
    const double3 seedU = seedAtoms[first].position - seedOrigin;
    std::size_t second = first;
    double largestCross = 0.0;
    for (std::size_t atom : frame)
    {
      const double cross = double3::cross(seedU, seedAtoms[atom].position - seedOrigin).length();
      if (cross > largestCross)
      {
        largestCross = cross;
        second = atom;
      }
    }

    const double3 chainU = chain_[first].position - anchorPosition_;
    if (largestCross < Constants::degenerateAxisLength * seedU.length())
    {
      const double3x3 alignment = double3x3::computeRotationMatrix(seedU.normalized(), chainU.normalized());
      frameAxis_ = chainU.normalized();
      const double angle = 2.0 * std::numbers::pi * random_.uniform();
      for (std::size_t atom : nextBeads_)
      {
        chain_[atom].position = anchorPosition_ + frameAxis_->rotateAroundAxis(
                                                      alignment * (seedAtoms[atom].position - seedOrigin), angle);
      }
      return;
    }

    const auto basisOf = [](const double3 &u, const double3 &v)
    {
      const double3 e1 = u.normalized();
      const double3 e3 = double3::cross(u, v).normalized();
      return std::array<double3, 3>{e1, double3::cross(e3, e1), e3};
    };
    const std::array<double3, 3> seedBasis = basisOf(seedU, seedAtoms[second].position - seedOrigin);
    const std::array<double3, 3> chainBasis = basisOf(chainU, chain_[second].position - anchorPosition_);
    framePlaneNormal_ = chainBasis[2];
    for (std::size_t atom : nextBeads_)
    {
      const double3 relative = seedAtoms[atom].position - seedOrigin;
      chain_[atom].position = anchorPosition_ + double3::dot(relative, seedBasis[0]) * chainBasis[0] +
                              double3::dot(relative, seedBasis[1]) * chainBasis[1] +
                              double3::dot(relative, seedBasis[2]) * chainBasis[2];
    }
  }

  // Returns whether the seed has the declared parity of every monitored centre.
  bool seed()
  {
    const std::vector<Atom> &seedAtoms = seedGeometry();

    if (ring_.anchored())
    {
      // No orientation is drawn again, and neither is the free angle about the line of a unit on one line: a seed
      // of the wrong parity is a dead trial direction (weight zero among the requested number of directions). That
      // is the exact account of the angles the placed atoms off the line exclude. A direction is then drawn from
      // g(b) [parity holds] / Z with one Z for the old and the new chain, although the share of the allowed angles
      // differs between the two (it depends on where the placed substituents of the monitored centres sit about
      // the line). Drawing the angle again until the parity holds would divide by that share instead: a
      // normalization that depends on the placed atoms, for which the acceptance of grow against retrace has no
      // term. (The free ring below does draw again: its centres see one placed neighbour, and the share of the
      // allowed orientations is the same wherever that neighbour is.)
      placeSeedOnFrame(seedAtoms);
      if (!parityPreserved()) return false;
      // The mirror image in the plane of the unit (of its anchor and the two atoms that span it), or in any plane
      // through the line of a unit on one line. Where an atom of the unit off that plane holds the ring, the
      // mirror image does not fit and its energy says so. (An anchored ring was seeded as it came, and the
      // diaxial chair of a trans-disubstituted ring closed onto a rigid unit was a hundred times too rare.)
      if (frameAxis_.has_value())
      {
        takeSeedOrMirrorImage(
            [&] { return double3::perpendicular(frameAxis_.value(), random_.randomVectorOnUnitSphere()); });
      }
      else if (framePlaneNormal_.has_value())
      {
        takeSeedOrMirrorImage([&] { return framePlaneNormal_.value(); });
      }
      return true;
    }

    placeSeedWithRotation(seedAtoms, random_.randomRotationMatrix());
    if (!parityPreserved() && step_.previousBead.has_value())
    {
      saveNextBeads();
      reflectThroughJunctionPlane();
      if (!parityPreserved()) restoreNextBeads();
    }
    for (std::size_t attempt = 0; attempt != Constants::ringParityMaximumReorientations && !parityPreserved();
         ++attempt)
    {
      placeSeedWithRotation(seedAtoms, random_.randomRotationMatrix());
    }
    if (!parityPreserved()) return false;

    takeSeedOrMirrorImage([&] { return junctionPlaneNormal(); });
    return true;
  }

  // ----------------------------------------------------------------------------------------------
  // The internal Monte-Carlo.
  // ----------------------------------------------------------------------------------------------

  // The bonded terms the internal MC samples (bonds, spin-invariant bends and torsions); the
  // spin-variant terms are weighted in the torsion selection.
  double baseEnergy()
  {
    const Potentials::IntraMolecularPotentials &intra = ring_.internalPotentials;
    return intra.calculateBondSmallMCEnergies(chain_) + intra.calculateBendSmallMCEnergies(chain_) +
           intra.calculateTorsionEnergies(chain_);
  }

  bool parityPreserved() const
  {
    for (const auto &[ids, referenceVolume] : monitoredCenters_)
    {
      if (CBMC::chiralSignedVolume(ids, chain_) * referenceVolume < 0.0) return false;
    }
    return true;
  }

  // Adaptive internal-MC step sizes: the maximum displacement and rotation angle are read from the
  // anchor bead's CBMC statistics and adapted towards the target acceptance ratio between sweeps by
  // 'System::optimizeMCMoves'. These moves carry no Rosenbluth weight, so their step size affects
  // only sampling efficiency, not detailed balance.
  void relax()
  {
    currentEnergy_ = baseEnergy();
    // the whole ring turns about its anchor at a junction, or about the line of an anchored ring's collinear unit;
    // an anchored ring held by a unit off one line does not turn at all
    const bool haveJunction = ring_.anchored() ? frameAxis_.has_value() : step_.previousBead.has_value();
    const std::size_t numberOfTrials = 2 * settings_.numberOfTrialMovesPerOpenBead * nextBeads_.size();

    for (std::size_t trial = 0; trial != numberOfTrials; ++trial)
    {
      if (!ring_.crankshafts.empty() && random_.uniform() < settings_.ringCrankshaftProbability)
      {
        crankshaftMove();
      }
      else if (haveJunction && random_.uniform() < settings_.ringTiltProbability)
      {
        tiltMove();
      }
      else
      {
        const std::vector<std::size_t> &unit = ring_.moveUnits[random_.uniform_integer(0, ring_.moveUnits.size() - 1)];
        if (unit.size() == 1)
        {
          singleAtomMove(unit[0]);
        }
        else
        {
          rigidUnitMove(unit);
        }
      }
    }
  }

  // Metropolis on the base energy for a symmetric proposal already written into 'chain_'; 'restore'
  // undoes it on rejection (or on a parity violation).
  template <typename Restore>
  void acceptOrReject(MoveStatistics<double> &stats, Restore restore)
  {
    stats.counts += 1.0;
    stats.totalCounts += 1.0;
    stats.constructed += 1.0;
    stats.totalConstructed += 1.0;
    const double trialEnergy = baseEnergy();
    if (parityPreserved() && random_.uniform() < std::exp(std::min(0.0, -beta_ * (trialEnergy - currentEnergy_))))
    {
      currentEnergy_ = trialEnergy;
      stats.accepted += 1.0;
      stats.totalAccepted += 1.0;
    }
    else
    {
      restore();
    }
  }

  double3 randomDisplacement(double maximum)
  {
    return {(2.0 * random_.uniform() - 1.0) * maximum, (2.0 * random_.uniform() - 1.0) * maximum,
            (2.0 * random_.uniform() - 1.0) * maximum};
  }

  double randomAngle(double maximum) { return (2.0 * random_.uniform() - 1.0) * maximum; }

  // Conformer-hopping crankshaft: a large-angle rotation of one flexible ring atom about the line
  // through two of its positioned bonded neighbours, which preserves both bond lengths exactly while
  // flipping the local pucker (chair <-> twist-boat) and axial <-> equatorial placement -- the barrier
  // crossing the small adaptive moves almost never make. Attempted a fraction of the time
  // ('CBMCRingCrankshaftProbability') so local relaxation still dominates. Tracked in its own
  // statistics: the angle is deliberately full-range and never adapted, and pooling its acceptances
  // into the adaptive rotation statistics would distort that step-size optimization.
  void crankshaftMove()
  {
    const CBMC::GrowStep::RingCrankshaft &c = ring_.crankshafts[random_.uniform_integer(0, ring_.crankshafts.size() - 1)];
    const double3 pivot = chain_[c.axisA].position;
    const double3 axis = (chain_[c.axisB].position - pivot).normalized();
    const double angle = randomAngle(std::numbers::pi);
    const double3 savedPosition = chain_[c.atom].position;
    chain_[c.atom].position = pivot + axis.rotateAroundAxis(savedPosition - pivot, angle);
    acceptOrReject(crankshaftStats_, [&] { chain_[c.atom].position = savedPosition; });
  }

  // Whole-ring tilt about the anchor (junction steps only): relaxes the junction bends.
  void tiltMove()
  {
    const double3 axis = frameAxis_.has_value() ? frameAxis_.value() : random_.randomVectorOnUnitSphere();
    const double angle = randomAngle(rotationStats_.maxChange);
    saveNextBeads();
    for (std::size_t atom : nextBeads_)
    {
      chain_[atom].position = anchorPosition_ + axis.rotateAroundAxis(chain_[atom].position - anchorPosition_, angle);
    }
    acceptOrReject(rotationStats_, [&] { restoreNextBeads(); });
  }

  // Local single-atom move, constraint-preserving. A Fixed bond is a holonomic constraint without
  // energy, so a free displacement would stretch it unpenalized: with no Fixed bond the atom is
  // displaced freely; with Fixed bonds it is rotated about its fixed neighbour(s) so those exact
  // lengths are kept -- one fixed neighbour leaves a full sphere (rotate about a random axis through
  // it), two leave a circle (rotate about the line through both), and three or more pin the atom, so
  // it moves only through the whole-cluster rotation or a concerted move.
  void singleAtomMove(std::size_t atom)
  {
    const std::vector<std::size_t> &fixed = ring_.fixedNeighbors[atom];
    if (fixed.size() > 2) return;

    const double3 savedPosition = chain_[atom].position;
    auto restore = [&] { chain_[atom].position = savedPosition; };
    if (fixed.empty())
    {
      chain_[atom].position += randomDisplacement(displacementStats_.maxChange);
      acceptOrReject(displacementStats_, restore);
      return;
    }
    const double3 pivot = chain_[fixed[0]].position;
    const double3 axis =
        fixed.size() == 1 ? random_.randomVectorOnUnitSphere() : (chain_[fixed[1]].position - pivot).normalized();
    const double angle = randomAngle(rotationStats_.maxChange);
    chain_[atom].position = pivot + axis.rotateAroundAxis(savedPosition - pivot, angle);
    acceptOrReject(rotationStats_, restore);
  }

  // Rotating about either set of attachment points preserves every crossing Fixed bond.
  // The inside pivots also sample junction bends and spins that outside rotations leave invariant.
  void rigidUnitMove(const std::vector<std::size_t> &unit)
  {
    std::vector<std::size_t> outside, inside;
    for (std::size_t atom : unit)
    {
      for (std::size_t neighbour : ring_.fixedNeighbors[atom])
      {
        if (std::ranges::contains(unit, neighbour)) continue;
        if (!std::ranges::contains(outside, neighbour)) outside.push_back(neighbour);
        if (!std::ranges::contains(inside, atom)) inside.push_back(atom);
      }
    }
    if (outside.size() > 2 && inside.size() > 2) return;

    for (std::size_t k = 0; k != unit.size(); ++k) saved_[k] = chain_[unit[k]].position;
    auto restore = [&]
    {
      for (std::size_t k = 0; k != unit.size(); ++k) chain_[unit[k]].position = saved_[k];
    };

    if (outside.empty() && random_.uniform() < 0.5)
    {
      const double3 displacement = randomDisplacement(displacementStats_.maxChange);
      for (std::size_t atom : unit) chain_[atom].position += displacement;
      acceptOrReject(displacementStats_, restore);
      return;
    }

    double3 center{};
    double3 axis{};
    if (outside.empty())
    {
      for (std::size_t atom : unit) center += chain_[atom].position;
      center = center / static_cast<double>(unit.size());
      axis = random_.randomVectorOnUnitSphere();
    }
    else
    {
      const auto& pivots = outside.size() > 2 || (inside.size() <= 2 && random_.uniform() < 0.5) ? inside : outside;
      center = chain_[pivots[0]].position;
      axis = pivots.size() == 1 ? random_.randomVectorOnUnitSphere()
                                : (chain_[pivots[1]].position - center).normalized();
    }
    const double angle = randomAngle(rotationStats_.maxChange);
    for (std::size_t atom : unit)
    {
      chain_[atom].position = center + axis.rotateAroundAxis(chain_[atom].position - center, angle);
    }
    acceptOrReject(rotationStats_, restore);
  }

  void saveNextBeads()
  {
    for (std::size_t k = 0; k != nextBeads_.size(); ++k) saved_[k] = chain_[nextBeads_[k]].position;
  }
  void restoreNextBeads()
  {
    for (std::size_t k = 0; k != nextBeads_.size(); ++k) chain_[nextBeads_[k]].position = saved_[k];
  }

  RandomNumber &random_;
  const CBMC::GrowthSettings &settings_;
  const double beta_;
  const Component &component_;
  const CBMC::GrowStep &step_;
  const CBMC::GrowStep::RingSamplerData &ring_;
  const std::vector<std::size_t> &nextBeads_;

  /// The chain the step grows in; the ring body's beads are edited in place and restored by 'scratch_'
  /// when the sampler is destroyed (see the scratch contract in cbmc_operators).
  std::vector<Atom> &chain_;
  const CBMC::ScratchBeads scratch_;
  const double3 anchorPosition_;
  /// Anchored ring on a unit whose atoms lie on one line: that line, the one rotation left to the ring.
  std::optional<double3> frameAxis_{};
  /// The normal of the plane of an anchored ring's unit that is not on one line.
  std::optional<double3> framePlaneNormal_{};
  std::vector<std::pair<std::array<std::size_t, 4>, double>> monitoredCenters_{};
  double currentEnergy_{0.0};

  MoveStatistics<double> &displacementStats_;
  MoveStatistics<double> &rotationStats_;
  MoveStatistics<double> &crankshaftStats_;
  std::vector<double3> saved_;  ///< Scratch for undoing a multi-atom move (sized to the next-beads).
};
}  // namespace

std::vector<Atom> CBMC::randomlyOrientRing(RandomNumber &random, const std::vector<Atom> &ringAtoms,
                                           double3 anchorPosition)
{
  double3x3 rotation = random.randomRotationMatrix();
  std::vector<Atom> result = ringAtoms;
  for (Atom &atom : result) atom.position = anchorPosition + rotation * (atom.position - anchorPosition);
  return result;
}

std::optional<std::vector<Atom>> CBMC::generateRingConformation(RandomNumber& random, const GrowthSettings& settings,
                                                                double beta, const Component& component,
                                                                std::vector<Atom>& chainAtoms, const GrowStep& step)
{
  return RingSampler(random, settings, beta, component, chainAtoms, step).sample();
}
