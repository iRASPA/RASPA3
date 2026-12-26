module;

module mc_moves_rotation_smart_mc;

import std;

import finite_value;
import mc_moves_acceptance;

import mc_moves_electrostatics;

import component;
import molecule;
import atom;
import double3;
import simd_quatd;
import randomnumbers;
import system;
import running_energy;
import mc_moves_move_types;
import mc_moves_cputime;

static simd_quatd quaternionFromAngularDisplacement(double3 deltaPhi)
{
  const double angle = deltaPhi.length();
  if (angle < 1.0e-14)
  {
    return simd_quatd(0.0, 0.0, 0.0, 1.0);
  }
  return simd_quatd::fromAxisAngle(angle, deltaPhi * (1.0 / angle));
}

double MC_Moves::logRotationProposalRatio(double3 angularDisplacement, double3 driftOld, double3 driftNew, double sigma)
{
  const double twoSigmaSquared = 2.0 * sigma * sigma;
  const double angle = angularDisplacement.length();
  // A torque beyond the range of a double (atoms on top of one another) has no reverse proposal. The sums below would
  // subtract infinities; the value is the one 'logSwapPrefactor' uses for an impossible move. The test is on the
  // largest exponent of the sums: the rotation nearest a large drift is about as long as the drift, so that the
  // square of their difference is at most four times that of the drift (a factor of two is kept in hand).
  const auto outOfRange = [&](const double3& drift)
  { return !isFiniteValue(8.0 * drift.length_squared() / twoSigmaSquared); };
  if (!isFiniteValue(angle) || outOfRange(driftOld) || outOfRange(driftNew))
  {
    return -1.0e300;
  }
  if (angle < 1.0e-14)
  {
    // the identity rotation: the principal term alone (its aliases have no axis)
    return (driftOld.length_squared() - driftNew.length_squared()) / twoSigmaSquared;
  }
  const double3 axis = angularDisplacement * (1.0 / angle);

  // The rotation is reached by every alias sign * axis * (theta + 2 pi k) of the drawn angle, and the density sums
  // them in log space. The alias nearest the drift dominates, k ~ (sign axis . drift - theta) / 2 pi, and that is
  // where each sum is centred, four aliases either side (at a step size of 1.5 radians the fifth lies more than
  // twenty standard deviations out). Centring both on the drawn angle missed the dominant alias of the reverse move
  // whenever |theta + axis . driftNew| exceeded nine pi, as a large (repulsive) torque gives. No infinite sentinel:
  // the fast-math flags of the build fold comparisons with infinity.
  auto logTerm = [&](double theta, const double3& drift, double sign)
  {
    const double3 vector = axis * (sign * theta);
    return 2.0 * std::log(std::abs(theta)) - (vector - drift).length_squared() / twoSigmaSquared;
  };
  auto logAdd = [](double a, double b)
  {
    const double high = std::max(a, b);
    return high + std::log(std::exp(a - high) + std::exp(b - high));
  };
  auto logSum = [&](const double3& drift, double sign)
  {
    const double twoPi = 2.0 * std::numbers::pi;
    const double centre = std::round((sign * double3::dot(axis, drift) - angle) / twoPi);
    double sum = 0.0;
    bool first = true;
    for (int j = -4; j <= 4; ++j)
    {
      const double theta = angle + twoPi * (centre + static_cast<double>(j));
      // A vanishing weight theta^2, at the threshold of the identity above. With a wider one here (1e-12) the
      // principal term of a drawn angle between the two was left out of both sums, and the ratio was that of the
      // aliases at +-2 pi alone.
      if (std::abs(theta) < 1.0e-14) continue;
      const double term = logTerm(theta, drift, sign);
      sum = first ? term : logAdd(sum, term);
      first = false;
    }
    return sum;
  };
  return logSum(driftNew, -1.0) - logSum(driftOld, 1.0);
}

std::optional<RunningEnergy> MC_Moves::rotationSmartMCMove(RandomNumber &random, System &system,
                                                           std::size_t selectedComponent,
                                                           std::size_t selectedMolecule)
{
  std::span<Atom> molecule_atoms = system.spanOfMolecule(selectedComponent, selectedMolecule);
  Molecule &molecule = system.moleculeData[system.moleculeIndexOfComponent(selectedComponent, selectedMolecule)];

  std::chrono::steady_clock::time_point time_begin, time_end;
  Move::Types move = Move::Types::RotationSmartMC;
  Component &component = system.components[selectedComponent];
  const bool linked = system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule);

  // Restriction: monoatomic species have no rotational degrees of freedom. This does not change during a
  // simulation, so the attempts are not counted as trials (counted, they would report a vanishing acceptance
  // and shrink the step for nothing).
  if (molecule.numberOfAtoms < 2)
  {
    return std::nullopt;
  }

  component.mc_moves_statistics.addTrial(move);

  // 'sigma' is the angular standard deviation (radians) of the Gaussian part; the drift follows
  // the smart-MC relation b = beta * sigma^2 / 2.
  double sigma = component.mc_moves_statistics.getMaxChange(move);
  double b = 0.5 * system.beta * sigma * sigma;

  time_begin = std::chrono::steady_clock::now();
  const double3 torqueOld = smartMoleculeDrift(system, molecule_atoms, linked, &molecule).torque;
  time_end = std::chrono::steady_clock::now();
  component.mc_moves_cputime[move][Move::Timing::Integration] += (time_end - time_begin);
  system.mc_moves_cputime[move][Move::Timing::Integration] += (time_end - time_begin);

  // Biased trial rotation vector: Delta phi = b * tau_old + sigma * xi, applied as a quaternion.
  double3 xi(random.Gaussian(), random.Gaussian(), random.Gaussian());
  double3 angularDisplacement = b * torqueOld + sigma * xi;
  simd_quatd rotationQuaternion = quaternionFromAngularDisplacement(angularDisplacement);

  std::pair<Molecule, std::vector<Atom>> trialMolecule =
      component.rotate(molecule, molecule_atoms, rotationQuaternion);

  if (system.insideBlockedPockets(component, trialMolecule.second))
  {
    return std::nullopt;
  }

  PairFieldTrial fields(system, trialMolecule.second, molecule_atoms);
  const auto change = fields.fullDisplacement(move, selectedComponent, selectedMolecule);
  if (!change) return std::nullopt;
  const RunningEnergy energyDifference = *change;

  time_begin = std::chrono::steady_clock::now();
  const double3 torqueNew = smartMoleculeDrift(system, trialMolecule.second, linked, &trialMolecule.first, &fields).torque;
  time_end = std::chrono::steady_clock::now();
  component.mc_moves_cputime[move][Move::Timing::Integration] += (time_end - time_begin);
  system.mc_moves_cputime[move][Move::Timing::Integration] += (time_end - time_begin);

  component.mc_moves_statistics.addConstructed(move);

  // Metropolis-Hastings correction for the asymmetric rotation proposal (the aliased rotation vectors included)
  const double logBias = logRotationProposalRatio(angularDisplacement, b * torqueOld, b * torqueNew, sigma);

  if (random.uniform() < MC_Moves::boundedExp(-system.beta * energyDifference.potentialEnergy() + logBias))
  {
    component.mc_moves_statistics.addAccepted(move);

    fields.accept();

    std::copy(trialMolecule.second.cbegin(), trialMolecule.second.cend(), molecule_atoms.begin());
    system.cellListAtomsMoved(molecule_atoms);
    molecule = trialMolecule.first;

    return energyDifference;
  }

  return std::nullopt;
}
