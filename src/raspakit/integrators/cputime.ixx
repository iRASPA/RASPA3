module;

export module integrators_cputime;

import std;

import double3;
import archive;
import json;

export struct IntegratorsCPUTime
{
  // Constructor
  IntegratorsCPUTime() {};

  // Version number
  std::uint64_t versionNumber{1};

  // Timings
  std::chrono::duration<double> computeTranslationalKineticEnergy{0.0};
  std::chrono::duration<double> computeRotationalKineticEnergy{0.0};
  std::chrono::duration<double> computeCenterOfMass{0.0};
  std::chrono::duration<double> computeCenterOfMassVelocity{0.0};
  std::chrono::duration<double> computeLinearMomentum{0.0};
  std::chrono::duration<double> scaleVelocities{0.0};
  std::chrono::duration<double> removeCenterOfMassVelocity{0.0};
  std::chrono::duration<double> updatePositions{0.0};
  std::chrono::duration<double> updateVelocities{0.0};
  std::chrono::duration<double> createCartesianPositions{0.0};
  std::chrono::duration<double> noSquishFreeRotorOrderTwo{0.0};
  std::chrono::duration<double> noSquishRotate{0.0};
  std::chrono::duration<double> updateCenterOfMassAndQuaternionVelocities{0.0};
  std::chrono::duration<double> updateCenterOfMassAndQuaternionGradients{0.0};
  std::chrono::duration<double> updateGradients{0.0};
  std::chrono::duration<double> velocityVerlet{0.0};

  // Total timing
  /// The time spent in the timed routines. 'velocityVerlet' is an envelope around the routines of a step and is
  /// left out, or the step would be counted twice; so is 'noSquishRotate', the rotations inside the free rotor that
  /// 'noSquishFreeRotorOrderTwo' already holds.
  inline std::chrono::duration<double> total() const
  {
    return computeTranslationalKineticEnergy + computeRotationalKineticEnergy + computeCenterOfMass +
           computeCenterOfMassVelocity + computeLinearMomentum + scaleVelocities + removeCenterOfMassVelocity +
           updatePositions + updateVelocities + createCartesianPositions + noSquishFreeRotorOrderTwo +
           updateCenterOfMassAndQuaternionVelocities + updateCenterOfMassAndQuaternionGradients + updateGradients;
  }

  /// The time spent integrating, for the overhead of a run: the larger of the envelope of the steps and the sum of
  /// the timed routines. Neither is kept by every integrator. A step on the device charges the envelope alone, and
  /// the sum of its routines is zero; the host steps at constant pressure charge their routines and no envelope.
  /// The JSON took the sum and the text report the envelope, and each reported no integration at all, the whole
  /// run as overhead, for the integrator that keeps the other.
  inline std::chrono::duration<double> integration() const { return std::max(velocityVerlet, total()); }

  void clearTimingStatistics()
  {
    computeTranslationalKineticEnergy = std::chrono::duration<double>{0.0};
    computeRotationalKineticEnergy = std::chrono::duration<double>{0.0};
    computeCenterOfMass = std::chrono::duration<double>{0.0};
    computeCenterOfMassVelocity = std::chrono::duration<double>{0.0};
    computeLinearMomentum = std::chrono::duration<double>{0.0};
    scaleVelocities = std::chrono::duration<double>{0.0};
    removeCenterOfMassVelocity = std::chrono::duration<double>{0.0};
    updatePositions = std::chrono::duration<double>{0.0};
    updateVelocities = std::chrono::duration<double>{0.0};
    createCartesianPositions = std::chrono::duration<double>{0.0};
    noSquishFreeRotorOrderTwo = std::chrono::duration<double>{0.0};
    noSquishRotate = std::chrono::duration<double>{0.0};
    updateCenterOfMassAndQuaternionVelocities = std::chrono::duration<double>{0.0};
    updateCenterOfMassAndQuaternionGradients = std::chrono::duration<double>{0.0};
    updateGradients = std::chrono::duration<double>{0.0};
    velocityVerlet = std::chrono::duration<double>{0.0};
  }

  const std::string writeIntegratorsCPUTimeStatistics() const;
  const std::string writeIntegratorsCPUTimeStatistics(std::chrono::duration<double> total) const;

  const nlohmann::json jsonSystemIntegratorsCPUTimeStatistics() const;
  const nlohmann::json jsonOverallIntegratorsCPUTimeStatistics(std::chrono::duration<double> total) const;

  // Default copy constructor
  IntegratorsCPUTime(const IntegratorsCPUTime&) = default;

  // operator=
  IntegratorsCPUTime& operator=(const IntegratorsCPUTime&) = default;

  // operator+=
  inline IntegratorsCPUTime& operator+=(const IntegratorsCPUTime& b)
  {
    computeTranslationalKineticEnergy += b.computeTranslationalKineticEnergy;
    computeRotationalKineticEnergy += b.computeRotationalKineticEnergy;
    computeCenterOfMass += b.computeCenterOfMass;
    computeCenterOfMassVelocity += b.computeCenterOfMassVelocity;
    computeLinearMomentum += b.computeLinearMomentum;
    scaleVelocities += b.scaleVelocities;
    removeCenterOfMassVelocity += b.removeCenterOfMassVelocity;
    updatePositions += b.updatePositions;
    updateVelocities += b.updateVelocities;
    createCartesianPositions += b.createCartesianPositions;
    noSquishFreeRotorOrderTwo += b.noSquishFreeRotorOrderTwo;
    noSquishRotate += b.noSquishRotate;
    updateCenterOfMassAndQuaternionVelocities += b.updateCenterOfMassAndQuaternionVelocities;
    updateCenterOfMassAndQuaternionGradients += b.updateCenterOfMassAndQuaternionGradients;
    updateGradients += b.updateGradients;
    velocityVerlet += b.velocityVerlet;

    return *this;
  }

  friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const IntegratorsCPUTime& t);
  friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, IntegratorsCPUTime& t);
};

export inline IntegratorsCPUTime operator+(const IntegratorsCPUTime& a, const IntegratorsCPUTime& b)
{
  IntegratorsCPUTime m;

  m.computeTranslationalKineticEnergy = a.computeTranslationalKineticEnergy + b.computeTranslationalKineticEnergy;
  m.computeRotationalKineticEnergy = a.computeRotationalKineticEnergy + b.computeRotationalKineticEnergy;
  m.computeCenterOfMass = a.computeCenterOfMass + b.computeCenterOfMass;
  m.computeCenterOfMassVelocity = a.computeCenterOfMassVelocity + b.computeCenterOfMassVelocity;
  m.computeLinearMomentum = a.computeLinearMomentum + b.computeLinearMomentum;
  m.scaleVelocities = a.scaleVelocities + b.scaleVelocities;
  m.removeCenterOfMassVelocity = a.removeCenterOfMassVelocity + b.removeCenterOfMassVelocity;
  m.updatePositions = a.updatePositions + b.updatePositions;
  m.updateVelocities = a.updateVelocities + b.updateVelocities;
  m.createCartesianPositions = a.createCartesianPositions + b.createCartesianPositions;
  m.noSquishFreeRotorOrderTwo = a.noSquishFreeRotorOrderTwo + b.noSquishFreeRotorOrderTwo;
  m.noSquishRotate = a.noSquishRotate + b.noSquishRotate;
  m.updateCenterOfMassAndQuaternionVelocities =
      a.updateCenterOfMassAndQuaternionVelocities + b.updateCenterOfMassAndQuaternionVelocities;
  m.updateCenterOfMassAndQuaternionGradients =
      a.updateCenterOfMassAndQuaternionGradients + b.updateCenterOfMassAndQuaternionGradients;
  m.updateGradients = a.updateGradients + b.updateGradients;
  m.velocityVerlet = a.velocityVerlet + b.velocityVerlet;

  return m;
}

/**
 * \brief NOTE: integratorsCPUTime is a global accumulator (it can not be tracked per system).
 *
 * It is thread-local: the integrator routines are called concurrently from the worker threads of
 * the multithreaded replica-exchange drivers, and every thread accumulates its own timings without
 * synchronization. Single-threaded drivers read the accumulator from the thread that performed the
 * integration; the multithreaded drivers gather the per-thread values at the end of each stage.
 */
export extern thread_local IntegratorsCPUTime integratorsCPUTime;
