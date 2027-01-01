module;

module bond_torsion_potential;

import std;

import archive;
import randomnumbers;
import double3;
import double3x3;
import units;

BondTorsionPotential::BondTorsionPotential(std::array<std::size_t, 4> identifiers, BondTorsionType type,
                                           std::vector<double> vector_parameters)
    : identifiers(identifiers), type(type)
{
  for (std::size_t i = 0; i < std::min(vector_parameters.size(), maximumNumberOfBondTorsionParameters); ++i)
  {
    parameters[i] = vector_parameters[i];
  }
  switch (type)
  {
    case BondTorsionType::MM3:
      // (1/2)p_0(r-p_3)(1+cos(phi))+(1/2)p_1(r-p_3)(1+cos(2phi))+(1/2)p_2(r-p_3)(1+cos(3phi))
      // =====================================================================================
      // p_0     [kcal/A mole]
      // p_1     [kcal/A mole]
      // p_2     [kcal/A mole]
      // p_3     [A]
      parameters[0] *= Units::KCalPerMolToEnergy;
      parameters[1] *= Units::KCalPerMolToEnergy;
      parameters[2] *= Units::KCalPerMolToEnergy;
      break;
    default:
      std::unreachable();
  }
}

void BondTorsionPotential::scaleEnergy(double factor)
{
  switch (type)
  {
    case BondTorsionType::MM3:
      parameters[0] *= factor;
      parameters[1] *= factor;
      parameters[2] *= factor;
      break;
  }
}

std::string BondTorsionPotential::print() const
{
  switch (type)
  {
    case BondTorsionType::MM3:
      // (1/2)p_0(r-p_3)(1+cos(phi))+(1/2)p_1(r-p_3)(1+cos(2phi))+(1/2)p_2(r-p_3)(1+cos(3phi))
      // =====================================================================================
      // p_0     [kcal/A mole]
      // p_1     [kcal/A mole]
      // p_2     [kcal/A mole]
      // p_3     [A]
      return std::format(
          "{} - {} - {} - {} : MM3 p_0={:g} [kcal/A mole], p_1={:g} [kcal/A mole], p_2={:g} [kcal/A mole], "
          "p_3={:g} [A]\n",
          identifiers[0], identifiers[1], identifiers[2], identifiers[3], parameters[0] * Units::EnergyToKCalPerMol,
          parameters[1] * Units::EnergyToKCalPerMol, parameters[2] * Units::EnergyToKCalPerMol, parameters[3]);
      break;
    default:
      std::unreachable();
  }
}

double BondTorsionPotential::calculateEnergy(const double3 &posA, const double3 &posB, const double3 &posC,
                                             const double3 &posD) const
{
  double temp;

  double3 Dab = posA - posB;

  double3 Dcb = posC - posB;
  // (the two central atoms on one point have no axis: the length is held off zero so that the term stays a number)
  constexpr double collinearLimit = 1.0e-10;
  double bondLength = std::sqrt(double3::dot(Dcb, Dcb));
  double r_bc = std::max(bondLength, collinearLimit);
  Dcb /= r_bc;

  double3 Ddc = posD - posC;

  double dot_ab = double3::dot(Dab, Dcb);
  double dot_dc = double3::dot(Ddc, Dcb);

  double3 dr = Dab - dot_ab * Dcb;
  double3 ds = Ddc - dot_dc * Dcb;

  // Three atoms on a line or a central bond of no length: no dihedral, and cos(phi) = 0 (see 'DihedralDerivatives').
  // ('normalized()' leaves only an exact zero as it is, and made a unit vector of the rounding of a collinear arm.)
  const bool degenerate =
      !(bondLength > collinearLimit) || !(dr.length() > collinearLimit) || !(ds.length() > collinearLimit);

  // compute Cos(Phi)
  // Phi is defined in protein convention Phi(trans)=Pi
  double cos_phi = degenerate ? 0.0 : std::clamp(double3::dot(dr.normalized(), ds.normalized()), -1.0, 1.0);
  double cos_phi2 = cos_phi * cos_phi;

  switch (type)
  {
    case BondTorsionType::MM3:
      // (1/2)p_0(r-p_3)(1+cos(phi))+(1/2)p_1(r-p_3)(1+cos(2phi))+(1/2)p_2(r-p_3)(1+cos(3phi))
      // =====================================================================================
      // p_0     [kcal/A mole]
      // p_1     [kcal/A mole]
      // p_2     [kcal/A mole]
      // p_3     [A]
      // The half and the ones belong to the potential: the ones are multiplied by (r-p_3), so they are no constant that
      // can be left out, but a force on the bond. (r-p_3)[p_0 cos(phi)+p_1 cos(2phi)+p_2 cos(3phi)], which was computed
      // here as in RASPA2 before 2.1.0, has twice the coupling and another bond length at the minimum.
      temp = (r_bc - parameters[3]);
      return 0.5 * temp *
             (parameters[0] * (1.0 + cos_phi) + parameters[1] * (2.0 * cos_phi2) +
              parameters[2] * (1.0 + 4.0 * cos_phi2 * cos_phi - 3.0 * cos_phi));
    default:
      std::unreachable();
  }
}

std::tuple<double, std::array<double3, 4>, double3x3> BondTorsionPotential::potentialEnergyGradientStrain(
    const double3 &posA, const double3 &posB, const double3 &posC, const double3 &posD) const
{
  double3x3 strain_derivative{};
  double U{}, DCos{}, gamsa{}, gamsb{}, gamsc{};

  double3 Dab = posA - posB;
  double rab = std::sqrt(double3::dot(Dab, Dab));

  double3 Dcb = posC - posB;
  // (the two central atoms on one point have no axis: the length is held off zero so that the term stays a number)
  constexpr double collinearLimit = 1.0e-10;
  double bondLength = std::sqrt(double3::dot(Dcb, Dcb));
  double rbc = std::max(bondLength, collinearLimit);
  double3 Dcb_unit = Dcb / rbc;

  double3 Ddc = posD - posC;
  double rcd = std::sqrt(double3::dot(Ddc, Ddc));

  double dot_ab = double3::dot(Dab, Dcb_unit);
  double dot_cd = double3::dot(Ddc, Dcb_unit);

  double3 dr = Dab - dot_ab * Dcb_unit;
  double r = std::sqrt(double3::dot(dr, dr));
  dr = r > collinearLimit ? dr / r : double3(0.0, 0.0, 0.0);

  double3 ds = Ddc - dot_cd * Dcb_unit;
  double s = std::sqrt(double3::dot(ds, ds));
  ds = s > collinearLimit ? ds / s : double3(0.0, 0.0, 0.0);

  // (collinear arms: no dihedral, cos(phi) = 0 as in 'calculateEnergy', and no angular derivative; the divisions by
  // r and s were NaN. Nor is there one without a central bond, of which only the arms were asked: the derivatives on
  // B and C, which divide by its length, came out 1e10 times too large.)
  const bool degenerate = !(bondLength > collinearLimit) || !(r > collinearLimit) || !(s > collinearLimit);
  double cos_phi = degenerate ? 0.0 : std::clamp(double3::dot(dr, ds), -1.0, 1.0);
  double cos_phi2 = cos_phi * cos_phi;

  switch (type)
  {
    case BondTorsionType::MM3:
    {
      // (the form of 'calculateEnergy')
      const double temp = (rbc - parameters[3]);
      const double angular = parameters[0] * (1.0 + cos_phi) + parameters[1] * (2.0 * cos_phi2) +
                             parameters[2] * (1.0 + 4.0 * cos_phi2 * cos_phi - 3.0 * cos_phi);
      U = 0.5 * temp * angular;
      DCos = 0.5 * temp *
             (parameters[0] + 4.0 * parameters[1] * cos_phi + parameters[2] * (12.0 * cos_phi2 - 3.0));
      gamsa = 0.0;
      gamsb = -0.5 * angular;
      gamsc = 0.0;
      break;
    }
    default:
      std::unreachable();
  }

  const double d = dot_ab / rbc;
  const double e = dot_cd / rbc;

  double3 dtA = degenerate ? double3(0.0, 0.0, 0.0) : (ds - cos_phi * dr) / r;
  double3 dtD = degenerate ? double3(0.0, 0.0, 0.0) : (dr - cos_phi * ds) / s;
  double3 dtB = dtA * (d - 1.0) + e * dtD;
  double3 dtC = -dtD * (e + 1.0) - d * dtA;

  // (an outer bond of no length has no direction: zero, as the collinear arms above; 0 / 0 was a NaN that the
  // zero stretch factors of the outer bonds did not remove)
  double3 Dab_unit = rab > 0.0 ? Dab / rab : double3(0.0, 0.0, 0.0);
  double3 Ddc_unit = rcd > 0.0 ? Ddc / rcd : double3(0.0, 0.0, 0.0);

  double3 du_da = DCos * dtA - gamsa * Dab_unit;
  double3 du_db = DCos * dtB + gamsb * Dcb_unit + gamsa * Dab_unit;
  double3 du_dc = DCos * dtC - gamsb * Dcb_unit + gamsc * Ddc_unit;
  double3 du_dd = DCos * dtD - gamsc * Ddc_unit;

  // Dab, Dcb and Ddc are the unnormalized bond vectors (same form as TorsionPotential).
  strain_derivative.ax += Dcb.x * (du_dc.x + du_dd.x) + Dab.x * du_da.x + Ddc.x * du_dd.x;
  strain_derivative.bx += Dcb.y * (du_dc.x + du_dd.x) + Dab.y * du_da.x + Ddc.y * du_dd.x;
  strain_derivative.cx += Dcb.z * (du_dc.x + du_dd.x) + Dab.z * du_da.x + Ddc.z * du_dd.x;
  strain_derivative.ay += Dcb.x * (du_dc.y + du_dd.y) + Dab.x * du_da.y + Ddc.x * du_dd.y;
  strain_derivative.by += Dcb.y * (du_dc.y + du_dd.y) + Dab.y * du_da.y + Ddc.y * du_dd.y;
  strain_derivative.cy += Dcb.z * (du_dc.y + du_dd.y) + Dab.z * du_da.y + Ddc.z * du_dd.y;
  strain_derivative.az += Dcb.x * (du_dc.z + du_dd.z) + Dab.x * du_da.z + Ddc.x * du_dd.z;
  strain_derivative.bz += Dcb.y * (du_dc.z + du_dd.z) + Dab.y * du_da.z + Ddc.y * du_dd.z;
  strain_derivative.cz += Dcb.z * (du_dc.z + du_dd.z) + Dab.z * du_da.z + Ddc.z * du_dd.z;

  return {U, {du_da, du_db, du_dc, du_dd}, strain_derivative};
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const BondTorsionPotential &b)
{
  archive << b.versionNumber;

  archive << b.type;
  archive << b.identifiers;
  archive << b.parameters;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, BondTorsionPotential &b)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > b.versionNumber)
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'BondTorsionPotential' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> b.type;
  archive >> b.identifiers;
  archive >> b.parameters;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("BondTorsionPotential: Error in binary restart\n"));
  }
#endif

  return archive;
}
