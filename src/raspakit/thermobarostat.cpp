module;

module thermobarostat;

import std;

import finite_value;

import archive;
import double3;
import double3x3;
import randomnumbers;
import units;
import minimization_cell_layout;

namespace
{
bool equalCaseInsensitive(std::string_view lhs, std::string_view rhs)
{
  return lhs.size() == rhs.size() &&
         std::ranges::equal(lhs, rhs, [](char a, char b) {
           return std::tolower(static_cast<unsigned char>(a)) == std::tolower(static_cast<unsigned char>(b));
         });
}

double matrixNorm(const double3x3& matrix)
{
  double result{};
  for (std::size_t column = 0; column != 3; ++column)
  {
    double sum{};
    for (std::size_t row = 0; row != 3; ++row) sum += std::abs(matrix.mm[column][row]);
    result = std::max(result, sum);
  }
  return result;
}

std::vector<double> yoshidaSuzukiWeights(std::size_t count)
{
  switch (count)
  {
    case 1:
      return {1.0};
    case 3:
    {
      const double a = 1.0 / (2.0 - std::cbrt(2.0));
      return {a, 1.0 - 2.0 * a, a};
    }
    case 5:
    {
      const double a = 1.0 / (4.0 - std::cbrt(4.0));
      return {a, a, 1.0 - 4.0 * a, a, a};
    }
    case 7:
      return {0.784513610477560, 0.235573213359357, -1.17767998417887,
              1.0 - 2.0 * (0.784513610477560 + 0.235573213359357 - 1.17767998417887),
              -1.17767998417887, 0.235573213359357, 0.784513610477560};
    case 9:
      return {0.192, 0.5549108184097836197, 0.1246596199418886442, -0.8431820635969335053,
              1.0 - 2.0 * (0.192 + 0.5549108184097836197 + 0.1246596199418886442 -
                           0.8431820635969335053),
              -0.8431820635969335053, 0.1246596199418886442, 0.5549108184097836197, 0.192};
    default:
      throw std::runtime_error("Yoshida-Suzuki steps must be 1, 3, 5, 7, or 9");
  }
}

void zeroLowerTriangle(double3x3& matrix)
{
  matrix.ay = 0.0;
  matrix.az = 0.0;
  matrix.bz = 0.0;
}
}  // namespace

std::optional<MolecularDynamicsEnsemble> molecularDynamicsEnsembleFromString(std::string_view value)
{
  for (MolecularDynamicsEnsemble ensemble : {MolecularDynamicsEnsemble::NVE, MolecularDynamicsEnsemble::NVT,
                                             MolecularDynamicsEnsemble::NPT, MolecularDynamicsEnsemble::NPTPR,
                                             MolecularDynamicsEnsemble::MuVT, MolecularDynamicsEnsemble::MuPT,
                                             MolecularDynamicsEnsemble::MuPTPR})
  {
    if (equalCaseInsensitive(value, molecularDynamicsEnsembleName(ensemble))) return ensemble;
  }
  return std::nullopt;
}

std::string molecularDynamicsEnsembleName(MolecularDynamicsEnsemble ensemble)
{
  switch (ensemble)
  {
    case MolecularDynamicsEnsemble::NVE:
      return "NVE";
    case MolecularDynamicsEnsemble::NVT:
      return "NVT";
    case MolecularDynamicsEnsemble::NPT:
      return "NPT";
    case MolecularDynamicsEnsemble::NPTPR:
      return "NPTPR";
    case MolecularDynamicsEnsemble::MuVT:
      return "MuVT";
    case MolecularDynamicsEnsemble::MuPT:
      return "MuPT";
    case MolecularDynamicsEnsemble::MuPTPR:
      return "MuPTPR";
  }
  std::unreachable();
}

std::optional<BarostatCoupling> barostatCouplingFromString(std::string_view value)
{
  for (BarostatCoupling coupling : {BarostatCoupling::Molecular, BarostatCoupling::Atomic})
  {
    if (equalCaseInsensitive(value, barostatCouplingName(coupling))) return coupling;
  }
  return std::nullopt;
}

std::string barostatCouplingName(BarostatCoupling coupling)
{
  switch (coupling)
  {
    case BarostatCoupling::Molecular:
      return "Molecular";
    case BarostatCoupling::Atomic:
      return "Atomic";
  }
  std::unreachable();
}

bool molecularDynamicsUsesThermostat(MolecularDynamicsEnsemble ensemble)
{
  return ensemble != MolecularDynamicsEnsemble::NVE;
}

bool molecularDynamicsUsesIsotropicBarostat(MolecularDynamicsEnsemble ensemble)
{
  return ensemble == MolecularDynamicsEnsemble::NPT || ensemble == MolecularDynamicsEnsemble::MuPT;
}

bool molecularDynamicsUsesFlexibleBarostat(MolecularDynamicsEnsemble ensemble)
{
  return ensemble == MolecularDynamicsEnsemble::NPTPR || ensemble == MolecularDynamicsEnsemble::MuPTPR;
}

bool molecularDynamicsHasParticleExchange(MolecularDynamicsEnsemble ensemble)
{
  return ensemble == MolecularDynamicsEnsemble::MuVT || ensemble == MolecularDynamicsEnsemble::MuPT ||
         ensemble == MolecularDynamicsEnsemble::MuPTPR;
}

std::size_t thermobarostatCellDegreesOfFreedom(CellMinimizationType type)
{
  switch (type)
  {
    case CellMinimizationType::Isotropic:
      return 1;
    case CellMinimizationType::Anisotropic:
      return 3;
    case CellMinimizationType::Monoclinic:
    case CellMinimizationType::MonoclinicUpperTriangle:
      return 4;
    case CellMinimizationType::Regular:
    case CellMinimizationType::RegularUpperTriangle:
      return 6;
    case CellMinimizationType::Fixed:
      return 0;
  }
  std::unreachable();
}

Thermobarostat::Thermobarostat(MolecularDynamicsEnsemble ensemble, CellMinimizationType cellType,
                               MonoclinicAngleType monoclinicAngle, double temperature, double pressure,
                               double timeStep, std::size_t translationalDegreesOfFreedom, std::size_t chainLength,
                               std::size_t numberOfYoshidaSuzukiSteps, double timeScaleParameterBarostat)
    : ensemble(ensemble),
      cellType(molecularDynamicsUsesIsotropicBarostat(ensemble) ? CellMinimizationType::Isotropic : cellType),
      monoclinicAngle(monoclinicAngle),
      temperature(temperature),
      pressure(pressure),
      timeStep(timeStep),
      timeScaleParameterBarostat(timeScaleParameterBarostat),
      translationalDegreesOfFreedom(translationalDegreesOfFreedom),
      cellDegreesOfFreedom(thermobarostatCellDegreesOfFreedom(this->cellType)),
      chainLength(chainLength),
      numberOfYoshidaSuzukiSteps(numberOfYoshidaSuzukiSteps),
      chainDegreesOfFreedom(chainLength),
      chainForce(chainLength),
      chainVelocity(chainLength),
      chainPosition(chainLength),
      chainMass(chainLength),
      yoshidaSuzukiWeights(::yoshidaSuzukiWeights(numberOfYoshidaSuzukiSteps))
{
  if (!molecularDynamicsUsesIsotropicBarostat(ensemble) && !molecularDynamicsUsesFlexibleBarostat(ensemble))
    throw std::runtime_error("Thermobarostat requires an NPT, NPTPR, MuPT, or MuPTPR ensemble");
  if (molecularDynamicsUsesFlexibleBarostat(ensemble) && cellDegreesOfFreedom == 0)
    throw std::runtime_error("NPTPR/MuPTPR requires a variable CellType");
  if (!(temperature > 0.0) || !isFiniteValue(temperature))
    throw std::runtime_error("Thermobarostat temperature must be positive and finite");
  if (!(timeStep > 0.0) || !isFiniteValue(timeStep))
    throw std::runtime_error("Thermobarostat timestep must be positive and finite");
  if (!(timeScaleParameterBarostat > 0.0) || !isFiniteValue(timeScaleParameterBarostat))
    throw std::runtime_error("Thermobarostat time scale must be positive and finite");
  if (!isFiniteValue(pressure)) throw std::runtime_error("Thermobarostat pressure must be finite");
  if (chainLength == 0) throw std::runtime_error("BarostatChainLength must be positive");
  const double particleScale = static_cast<double>(translationalDegreesOfFreedom + 3) * Units::KB * temperature;
  logVolumeMass = particleScale * timeScaleParameterBarostat * timeScaleParameterBarostat;
  cellMass = particleScale * timeScaleParameterBarostat * timeScaleParameterBarostat / 3.0;
}

// Particle exchanges change the number of coupled degrees of freedom and therefore the barostat masses.
// The cell velocity is carried over at the kinetic energy it had (see below); only 'initialize' draws it from
// the canonical distribution.
void Thermobarostat::refreshDegreesOfFreedom(std::size_t newTranslationalDegreesOfFreedom,
                                             std::size_t newCenterOfMassConstraint, double volume)
{
  if (!(volume > 0.0) || !isFiniteValue(volume)) throw std::runtime_error("Thermobarostat requires positive volume");
  translationalDegreesOfFreedom = newTranslationalDegreesOfFreedom;
  centerOfMassConstraint = newCenterOfMassConstraint;

  // The mass of the cell follows the number of degrees of freedom, W = (N_f + 3) k_B T tau^2, and its velocity is
  // distributed as exp(-W v^2 / (2 k_B T)). A move that changes N_f on configurational grounds alone (an insertion
  // or deletion in the hybrid open ensembles, a replica exchange) keeps that distribution only if it keeps W v^2:
  // the velocity goes with sqrt(W_old / W_new). Left as it was, the kinetic energy of the cell jumped with its mass
  // on every change of N, which heats the cell on balance and weighs against expansion: an ideal gas at constant
  // chemical potential and pressure came out a fifth too small.
  const double oldLogVolumeMass = logVolumeMass;
  const double particleScale = static_cast<double>(translationalDegreesOfFreedom + 3) * Units::KB * temperature;
  logVolumeMass = particleScale * timeScaleParameterBarostat * timeScaleParameterBarostat;
  cellMass = particleScale * timeScaleParameterBarostat * timeScaleParameterBarostat / 3.0;
  if (oldLogVolumeMass > 0.0 && logVolumeMass > 0.0 && oldLogVolumeMass != logVolumeMass)
  {
    const double scale = std::sqrt(oldLogVolumeMass / logVolumeMass);
    logVolumeVelocity *= scale;
    for (std::size_t column = 0; column != 3; ++column)
      for (std::size_t row = 0; row != 3; ++row) cellVelocity.mm[column][row] *= scale;
  }
  logVolumePosition = std::log(volume);
}

void Thermobarostat::initialize(RandomNumber& random)
{
  if (molecularDynamicsUsesIsotropicBarostat(ensemble)) cellType = CellMinimizationType::Isotropic;
  cellDegreesOfFreedom = thermobarostatCellDegreesOfFreedom(cellType);
  if (!cellDegreesOfFreedom) throw std::runtime_error("Thermobarostat requires a variable CellType");
  yoshidaSuzukiWeights = ::yoshidaSuzukiWeights(numberOfYoshidaSuzukiSteps);
  if (chainLength == 0) throw std::runtime_error("BarostatChainLength must be positive");
  if (numberOfRespaSteps == 0) throw std::runtime_error("NumberOfRespaSteps must be positive");
  // (a default-built barostat names a chain of five and holds none of it: the chain is sized here)
  chainDegreesOfFreedom.resize(chainLength);
  chainForce.resize(chainLength);
  chainVelocity.resize(chainLength);
  chainPosition.resize(chainLength);
  chainMass.resize(chainLength);
  refreshDegreesOfFreedom(translationalDegreesOfFreedom, centerOfMassConstraint, std::exp(logVolumePosition));
  if (molecularDynamicsUsesIsotropicBarostat(ensemble))
    logVolumeVelocity = random.Gaussian() * std::sqrt(Units::KB * temperature / (logVolumeMass / 9.0));
  if (molecularDynamicsUsesFlexibleBarostat(ensemble))
  {
    for (std::size_t column = 0; column != 3; ++column)
      for (std::size_t row = 0; row != 3; ++row)
        cellVelocity.mm[column][row] = random.Gaussian() * std::sqrt(Units::KB * temperature / cellMass);
    cellVelocity = projectCellTensor(cellVelocity, cellType, monoclinicAngle);
  }

  chainDegreesOfFreedom[0] = static_cast<double>(cellDegreesOfFreedom) * Units::KB * temperature;
  for (std::size_t i = 1; i != chainLength; ++i) chainDegreesOfFreedom[i] = Units::KB * temperature;
  for (std::size_t i = 0; i != chainLength; ++i)
  {
    chainMass[i] = chainDegreesOfFreedom[i] * timeScaleParameterBarostat * timeScaleParameterBarostat;
    // canonical chain momenta: variance of v_i is k_B T / Q_i (not N_cell k_B T / Q_0 for the first element)
    chainVelocity[i] = random.Gaussian() * std::sqrt(Units::KB * temperature / chainMass[i]);
  }
  // forces on the chain elements 1..M-1 for the first inward sweep of 'chainStep' (element 0 needs the
  // barostat kinetic energy and is set on entry of 'chainStep')
  for (std::size_t i = 1; i < chainLength; ++i)
  {
    chainForce[i] =
        (chainMass[i - 1] * chainVelocity[i - 1] * chainVelocity[i - 1] - chainDegreesOfFreedom[i]) / chainMass[i];
  }
}

double Thermobarostat::chainStep(double kineticEnergy)
{
  if (chainLength == 0) return 1.0;
  chainForce[0] = (2.0 * kineticEnergy - chainDegreesOfFreedom[0]) / chainMass[0];
  double scale = 1.0;
  for (std::size_t respa = 0; respa != numberOfRespaSteps; ++respa)
  {
    for (double weight : yoshidaSuzukiWeights)
    {
      const double quarter = weight * timeStep / (4.0 * static_cast<double>(numberOfRespaSteps));
      chainVelocity.back() += chainForce.back() * quarter;
      for (std::size_t k = chainLength - 1; k != 0; --k)
      {
        const double attenuation = std::exp(-0.5 * quarter * chainVelocity[k]);
        chainVelocity[k - 1] = chainVelocity[k - 1] * attenuation * attenuation +
                               chainForce[k - 1] * attenuation * quarter;
      }
      const double attenuation = std::exp(-2.0 * quarter * chainVelocity[0]);
      scale *= attenuation;
      chainForce[0] = (2.0 * kineticEnergy * scale * scale - chainDegreesOfFreedom[0]) / chainMass[0];
      for (std::size_t k = 0; k != chainLength; ++k)
        chainPosition[k] += 2.0 * quarter * chainVelocity[k];
      for (std::size_t k = 0; k + 1 != chainLength; ++k)
      {
        const double coupling = std::exp(-0.5 * quarter * chainVelocity[k + 1]);
        chainVelocity[k] = chainVelocity[k] * coupling * coupling + chainForce[k] * coupling * quarter;
        chainForce[k + 1] =
            (chainMass[k] * chainVelocity[k] * chainVelocity[k] - chainDegreesOfFreedom[k + 1]) /
            chainMass[k + 1];
      }
      chainVelocity.back() += chainForce.back() * quarter;
    }
  }
  return scale;
}

double Thermobarostat::barostatKineticEnergy() const
{
  if (molecularDynamicsUsesIsotropicBarostat(ensemble))
  {
    // x = ln(V) = 3 epsilon carries the mass W/9 (W is the MTK mass of epsilon), so that the kinetic energy
    // W/9 xdot^2 / 2 equals W epsdot^2 / 2 and is consistent with the equation of motion xddot = 3 G_eps / W
    return 0.5 * (logVolumeMass / 9.0) * logVolumeVelocity * logVolumeVelocity;
  }
  double normSquared{};
  for (std::size_t column = 0; column != 3; ++column)
    for (std::size_t row = 0; row != 3; ++row)
      normSquared += cellVelocity.mm[column][row] * cellVelocity.mm[column][row];
  return 0.5 * cellMass * normSquared;
}

double Thermobarostat::energy(double volume) const
{
  double result = pressure * volume + barostatKineticEnergy() -
                  static_cast<double>(volumeMeasureDegreesOfFreedom()) / 3.0 * Units::KB * temperature *
                      std::log(volume);
  for (std::size_t i = 0; i != chainLength; ++i)
    result += 0.5 * chainMass[i] * chainVelocity[i] * chainVelocity[i] +
              chainDegreesOfFreedom[i] * chainPosition[i];
  return result;
}

double Thermobarostat::energy(double volume, const double3x3& cell) const
{
  return energy(volume) + cellMeasurePotential(cell, cellType, monoclinicAngle, temperature);
}

void Thermobarostat::reverseMomenta()
{
  logVolumeVelocity = -logVolumeVelocity;
  cellVelocity = -cellVelocity;
  for (double& velocity : chainVelocity) velocity = -velocity;
}

double3x3 projectCellTensor(const double3x3& tensor, CellMinimizationType type, MonoclinicAngleType angle)
{
  double3x3 result{};
  switch (type)
  {
    case CellMinimizationType::Fixed:
      return result;
    case CellMinimizationType::Isotropic:
    {
      const double average = tensor.trace() / 3.0;
      return double3x3(average, average, average);
    }
    case CellMinimizationType::Anisotropic:
      return double3x3(tensor.ax, tensor.by, tensor.cz);
    case CellMinimizationType::Regular:
      result = 0.5 * (tensor + tensor.transpose());
      return result;
    case CellMinimizationType::RegularUpperTriangle:
      result = tensor;
      zeroLowerTriangle(result);
      return result;
    case CellMinimizationType::Monoclinic:
      result = double3x3(tensor.ax, tensor.by, tensor.cz);
      if (angle == MonoclinicAngleType::Alpha) result.bz = result.cy = 0.5 * (tensor.bz + tensor.cy);
      if (angle == MonoclinicAngleType::Beta) result.az = result.cx = 0.5 * (tensor.az + tensor.cx);
      if (angle == MonoclinicAngleType::Gamma) result.ay = result.bx = 0.5 * (tensor.ay + tensor.bx);
      return result;
    case CellMinimizationType::MonoclinicUpperTriangle:
      result = double3x3(tensor.ax, tensor.by, tensor.cz);
      if (angle == MonoclinicAngleType::Alpha) result.cy = tensor.cy;
      if (angle == MonoclinicAngleType::Beta) result.cx = tensor.cx;
      if (angle == MonoclinicAngleType::Gamma) result.bx = tensor.bx;
      return result;
  }
  std::unreachable();
}

// With hdot = V_g h restricted to an upper-triangular h (and V_g), d ln h_ii / dt = v_ii and the phase-space
// compressibility of the cell is sum_i n_i v_ii, n_i the number of moving entries in row i of h: (3, 2, 1) for
// RegularUpperTriangle, where the full cell (Regular) has 3 Tr V_g. The cell then carries the measure
// prod_i h_ii^-n_i instead of the V^-3 of the full cell, and the QR Jacobian dh_full = dQ h11^2 h22 dh_upper says
// what the upper-triangular cell has to sample to match the full one: the dynamics lacks the weight
// prod_i h_ii^c_i, c = (2, 0, -2), i.e. the potential -k_B T sum_i c_i ln h_ii with the cell force
// -(dPhi/dh) h^T = diag(c_i k_B T) (its lower-triangle part is projected out). The upper-triangular monoclinic cell
// moves (2, 1, 1) (Alpha: (1, 2, 1)) entries per row where its symmetric counterpart, after the QR of the sheared
// plane, has (1, 2, 1) (Alpha and Beta: (1, 1, 2)): c = +1 on the first and -1 on the second axis of the shear plane.
// The coefficients assume the canonical cell of the chosen monoclinic angle (the two other angles at 90 degrees).
double3 cellMeasureCoefficients(CellMinimizationType type, MonoclinicAngleType angle)
{
  switch (type)
  {
    case CellMinimizationType::RegularUpperTriangle:
      return double3(2.0, 0.0, -2.0);
    case CellMinimizationType::MonoclinicUpperTriangle:
      switch (angle)
      {
        case MonoclinicAngleType::Alpha:
          return double3(0.0, 1.0, -1.0);
        case MonoclinicAngleType::Beta:
          return double3(1.0, 0.0, -1.0);
        case MonoclinicAngleType::Gamma:
          return double3(1.0, -1.0, 0.0);
      }
      std::unreachable();
    default:
      return double3(0.0, 0.0, 0.0);
  }
}

double3x3 cellMeasureStress(CellMinimizationType type, MonoclinicAngleType angle, double temperature)
{
  const double3 coefficients = cellMeasureCoefficients(type, angle);
  const double thermalEnergy = Units::KB * temperature;
  return double3x3(coefficients.x * thermalEnergy, coefficients.y * thermalEnergy, coefficients.z * thermalEnergy);
}

double cellMeasurePotential(const double3x3& cell, CellMinimizationType type, MonoclinicAngleType angle,
                            double temperature)
{
  const double3 coefficients = cellMeasureCoefficients(type, angle);
  if (coefficients.x == 0.0 && coefficients.y == 0.0 && coefficients.z == 0.0) return 0.0;
  return -Units::KB * temperature *
         (coefficients.x * std::log(std::abs(cell.ax)) + coefficients.y * std::log(std::abs(cell.by)) +
          coefficients.z * std::log(std::abs(cell.cz)));
}

double3x3 cellForce(const double3x3& configurationalVirial, const double3x3& kineticStress, double volume,
                    double externalPressure, double mass, double temperature, CellMinimizationType type,
                    MonoclinicAngleType angle)
{
  double3x3 force = configurationalVirial + kineticStress -
                    double3x3(externalPressure * volume, externalPressure * volume, externalPressure * volume) +
                    cellMeasureStress(type, angle, temperature);
  return (1.0 / mass) * projectCellTensor(force, type, angle);
}

double sinhc(double value)
{
  if (std::abs(value) < 1.0e-6)
  {
    const double square = value * value;
    return 1.0 + square / 6.0 + square * square / 120.0;
  }
  return std::sinh(value) / value;
}

static int matrixScaling(const double3x3& matrix)
{
  for (std::size_t column = 0; column < 3; ++column)
    for (std::size_t row = 0; row < 3; ++row)
      if (!isFiniteValue(matrix.mm[column][row])) throw std::runtime_error("Nonfinite cell velocity");
  const double norm = matrixNorm(matrix);
  if (!isFiniteValue(norm)) throw std::runtime_error("Cell velocity norm overflow");
  return norm > 0.5 ? static_cast<int>(std::ceil(std::log2(norm))) + 1 : 0;
}

double3x3 matrixExponential(const double3x3& matrix)
{
  const int scaling = matrixScaling(matrix);
  const double3x3 scaled = matrix * std::ldexp(1.0, -scaling);
  double3x3 result = double3x3::identity();
  double3x3 term = result;
  for (std::size_t order = 1; order != 30; ++order)
  {
    term = term * scaled * (1.0 / static_cast<double>(order));
    result += term;
    if (matrixNorm(term) < 1.0e-16) break;
  }
  for (int i = 0; i != scaling; ++i) result = result * result;
  return result;
}

double3x3 matrixPhi1(const double3x3& matrix)
{
  // Scaled and squared as the exponential above: phi_1(2 B) = (1/2) (I + e^B) phi_1(B). The plain series of a
  // matrix of large norm adds terms far larger than its sum (phi_1(-25 I) = 0.04 I came out as -2.2e6 I).
  const int scaling = matrixScaling(matrix);
  const double3x3 scaled = matrix * std::ldexp(1.0, -scaling);
  double3x3 result = double3x3::identity();       // phi_1(B) = sum_k B^k / (k + 1)!
  double3x3 exponential = double3x3::identity();  // e^B = sum_k B^k / k!
  double3x3 term = double3x3::identity();         // B^k / k!
  for (std::size_t order = 1; order != 40; ++order)
  {
    term = term * scaled * (1.0 / static_cast<double>(order));
    exponential += term;
    result += term * (1.0 / static_cast<double>(order + 1));
    if (matrixNorm(term) < 1.0e-17) break;
  }
  for (int i = 0; i != scaling; ++i)
  {
    result = 0.5 * ((double3x3::identity() + exponential) * result);
    exponential = exponential * exponential;
  }
  return result;
}

void propagateCellAndPosition(double3x3& cell, std::span<double3> positions, std::span<const double3> velocities,
                              const double3x3& cellVelocity, double dt, bool upperTriangular)
{
  if (positions.size() != velocities.size()) throw std::runtime_error("Position/velocity span size mismatch");
  const double3x3 argument = dt * cellVelocity;
  double3x3 exponential = matrixExponential(argument);
  double3x3 drift = dt * matrixPhi1(argument);
  for (std::size_t i = 0; i != positions.size(); ++i) positions[i] = exponential * positions[i] + drift * velocities[i];
  cell = exponential * cell;
  if (upperTriangular)
  {
    zeroLowerTriangle(cell);
    zeroLowerTriangle(exponential);
  }
}

double3x3 velocityPropagator(const double3x3& cellVelocity, double dt,
                             std::size_t translationalDegreesOfFreedom)
{
  double3x3 coupling = cellVelocity;
  const double correction = cellVelocity.trace() /
                            static_cast<double>(std::max<std::size_t>(1, translationalDegreesOfFreedom));
  coupling.ax += correction;
  coupling.by += correction;
  coupling.cz += correction;
  return matrixExponential(-dt * coupling);
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const Thermobarostat& value)
{
  archive << value.versionNumber;
  archive << static_cast<std::uint8_t>(value.ensemble);
  archive << static_cast<std::uint8_t>(value.cellType);
  archive << static_cast<std::uint8_t>(value.monoclinicAngle);
  archive << static_cast<std::uint8_t>(value.coupling);
  archive << value.temperature << value.pressure << value.timeStep << value.timeScaleParameterBarostat;
  archive << value.translationalDegreesOfFreedom << value.centerOfMassConstraint << value.cellDegreesOfFreedom
          << value.chainLength;
  archive << value.numberOfRespaSteps << value.numberOfYoshidaSuzukiSteps;
  archive << value.logVolumePosition << value.logVolumeVelocity << value.logVolumeMass;
  archive << value.cellVelocity << value.cellMass;
  archive << value.chainDegreesOfFreedom << value.chainForce << value.chainVelocity << value.chainPosition;
  archive << value.chainMass << value.yoshidaSuzukiWeights;
  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, Thermobarostat& value)
{
  std::uint64_t version{};
  std::uint8_t ensemble{}, cellType{}, angle{};
  archive >> version;
  if (version > value.versionNumber) throw std::runtime_error("Unsupported Thermobarostat restart version");
  archive >> ensemble >> cellType >> angle;
  value.ensemble = static_cast<MolecularDynamicsEnsemble>(ensemble);
  value.cellType = static_cast<CellMinimizationType>(cellType);
  value.monoclinicAngle = static_cast<MonoclinicAngleType>(angle);
  std::uint8_t coupling{};
  archive >> coupling;
  if (coupling > static_cast<std::uint8_t>(BarostatCoupling::Atomic))
    throw std::runtime_error("Invalid Thermobarostat coupling in restart");
  value.coupling = static_cast<BarostatCoupling>(coupling);
  archive >> value.temperature >> value.pressure >> value.timeStep >> value.timeScaleParameterBarostat;
  archive >> value.translationalDegreesOfFreedom;
  archive >> value.centerOfMassConstraint;
  archive >> value.cellDegreesOfFreedom >> value.chainLength;
  archive >> value.numberOfRespaSteps >> value.numberOfYoshidaSuzukiSteps;
  archive >> value.logVolumePosition >> value.logVolumeVelocity >> value.logVolumeMass;
  archive >> value.cellVelocity >> value.cellMass;
  archive >> value.chainDegreesOfFreedom >> value.chainForce >> value.chainVelocity >> value.chainPosition;
  archive >> value.chainMass >> value.yoshidaSuzukiWeights;
  if (!molecularDynamicsUsesIsotropicBarostat(value.ensemble) &&
      !molecularDynamicsUsesFlexibleBarostat(value.ensemble))
    throw std::runtime_error("Invalid Thermobarostat ensemble in restart");
  if (value.cellDegreesOfFreedom != thermobarostatCellDegreesOfFreedom(value.cellType))
    throw std::runtime_error("Inconsistent Thermobarostat cell degrees of freedom in restart");
  if (value.chainLength == 0 || value.numberOfRespaSteps == 0)
    throw std::runtime_error("Invalid Thermobarostat chain configuration in restart");
  if (value.chainDegreesOfFreedom.size() != value.chainLength || value.chainForce.size() != value.chainLength ||
      value.chainVelocity.size() != value.chainLength || value.chainPosition.size() != value.chainLength ||
      value.chainMass.size() != value.chainLength)
    throw std::runtime_error("Inconsistent Thermobarostat chain lengths in restart");
  if (value.yoshidaSuzukiWeights.size() != value.numberOfYoshidaSuzukiSteps)
    throw std::runtime_error("Inconsistent Thermobarostat Yoshida-Suzuki weights in restart");
  return archive;
}
