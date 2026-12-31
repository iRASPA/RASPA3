module;

module minimization_internal_coordinate_hessian;

import std;

import double3;
import dihedral_derivatives;

namespace
{
using Minimization::CoordinateBlock;

double component(const double3 &v, std::size_t axis) { return (&v.x)[axis]; }

CoordinateBlock scaledBlock(const CoordinateBlock &block, double scale)
{
  CoordinateBlock result{};
  for (std::size_t a = 0; a < 3; ++a)
  {
    for (std::size_t b = 0; b < 3; ++b)
    {
      result[a][b] = scale * block[a][b];
    }
  }
  return result;
}

CoordinateBlock transposed(const CoordinateBlock &block)
{
  CoordinateBlock result{};
  for (std::size_t a = 0; a < 3; ++a)
  {
    for (std::size_t b = 0; b < 3; ++b)
    {
      result[a][b] = block[b][a];
    }
  }
  return result;
}

CoordinateBlock sumBlocks(const CoordinateBlock &first, const CoordinateBlock &second, double scaleFirst = 1.0,
                          double scaleSecond = 1.0)
{
  CoordinateBlock result{};
  for (std::size_t a = 0; a < 3; ++a)
  {
    for (std::size_t b = 0; b < 3; ++b)
    {
      result[a][b] = scaleFirst * first[a][b] + scaleSecond * second[a][b];
    }
  }
  return result;
}
}  // namespace

Minimization::InternalCoordinate Minimization::distanceInternalCoordinate(const double3 &posI, const double3 &posJ)
{
  InternalCoordinate coordinate{};
  coordinate.numAtoms = 2;

  const double3 difference = posI - posJ;
  const double r = std::sqrt(double3::dot(difference, difference));
  // Two atoms on one point: the distance is zero and has no direction, so no derivative either (the unit vector was
  // 0 / 0, and the NaN went through the chain rule into every block of the Hessian of the cross term).
  if (!(r > 0.0)) return coordinate;
  const double3 unitVector = difference / r;

  coordinate.value = r;
  coordinate.gradient[0] = unitVector;
  coordinate.gradient[1] = -unitVector;

  // d²r/dx dy = (delta_ab - u_a u_b) / r on the same atom, negated across atoms.
  CoordinateBlock block{};
  for (std::size_t a = 0; a < 3; ++a)
  {
    for (std::size_t b = 0; b < 3; ++b)
    {
      block[a][b] = ((a == b ? 1.0 : 0.0) - component(unitVector, a) * component(unitVector, b)) / r;
    }
  }
  coordinate.hessian[0][0] = block;
  coordinate.hessian[1][1] = block;
  coordinate.hessian[0][1] = scaledBlock(block, -1.0);
  coordinate.hessian[1][0] = coordinate.hessian[0][1];

  return coordinate;
}

Minimization::InternalCoordinate Minimization::cosineAngleInternalCoordinate(const double3 &posA, const double3 &posB,
                                                                             const double3 &posC)
{
  InternalCoordinate coordinate{};
  coordinate.numAtoms = 3;

  const double3 RabVector = posA - posB;
  const double rab = std::sqrt(double3::dot(RabVector, RabVector));

  const double3 RbcVector = posC - posB;
  const double rbc = std::sqrt(double3::dot(RbcVector, RbcVector));

  // An arm of no length has no direction and the bend no angle: the coordinate of a right angle (cos = 0) without
  // derivatives, as the dihedral takes its own degenerate case below. The divisions by the lengths filled the
  // gradient and the Hessian with NaN.
  if (!(rab > 0.0) || !(rbc > 0.0)) return coordinate;
  const double3 Rab = RabVector / rab;
  const double3 Rbc = RbcVector / rbc;

  const double cosTheta = std::clamp(double3::dot(Rab, Rbc), -1.0, 1.0);
  coordinate.value = cosTheta;

  // First derivatives of cos(theta).
  const double3 dtA = (Rbc - cosTheta * Rab) / rab;
  const double3 dtC = (Rab - cosTheta * Rbc) / rbc;
  const double3 dtB = -(dtA + dtC);

  // Second derivatives of cos(theta), same expressions as the bend Hessian with DF = 1.
  CoordinateBlock AA{};
  CoordinateBlock CC{};
  CoordinateBlock AC{};
  for (std::size_t a = 0; a < 3; ++a)
  {
    for (std::size_t b = 0; b < 3; ++b)
    {
      AA[a][b] = (cosTheta * component(Rab, a) * component(Rab, b) / rab - component(dtA, a) * component(Rab, b) -
                  component(dtA, b) * component(Rab, a)) /
                     rab -
                 (a == b ? cosTheta / (rab * rab) : 0.0);
      CC[a][b] = (cosTheta * component(Rbc, a) * component(Rbc, b) / rbc - component(dtC, a) * component(Rbc, b) -
                  component(dtC, b) * component(Rbc, a)) /
                     rbc -
                 (a == b ? cosTheta / (rbc * rbc) : 0.0);
      AC[a][b] = (cosTheta * component(Rab, a) * component(Rbc, b) - component(Rab, a) * component(Rab, b) -
                  component(Rbc, a) * component(Rbc, b) + (a == b ? 1.0 : 0.0)) /
                 (rab * rbc);
    }
  }

  // Remaining blocks follow from translational invariance (block rows sum to zero).
  const CoordinateBlock CA = transposed(AC);
  const CoordinateBlock AB = sumBlocks(AA, AC, -1.0, -1.0);
  const CoordinateBlock CB = sumBlocks(CC, CA, -1.0, -1.0);
  const CoordinateBlock BB = sumBlocks(sumBlocks(AA, CC), sumBlocks(AC, CA));

  coordinate.gradient[0] = dtA;
  coordinate.gradient[1] = dtB;
  coordinate.gradient[2] = dtC;
  coordinate.hessian[0][0] = AA;
  coordinate.hessian[0][1] = AB;
  coordinate.hessian[0][2] = AC;
  coordinate.hessian[1][0] = transposed(AB);
  coordinate.hessian[1][1] = BB;
  coordinate.hessian[1][2] = transposed(CB);
  coordinate.hessian[2][0] = CA;
  coordinate.hessian[2][1] = CB;
  coordinate.hessian[2][2] = CC;

  return coordinate;
}

Minimization::InternalCoordinate Minimization::angleInternalCoordinate(const double3 &posA, const double3 &posB,
                                                                       const double3 &posC)
{
  const InternalCoordinate cosine = cosineAngleInternalCoordinate(posA, posB, posC);
  const double cosTheta = cosine.value;

  InternalCoordinate coordinate{};
  coordinate.numAtoms = 3;

  // The sine from the cross product and the angle from the two together, as the bend potential takes them: the arc
  // cosine resolves an angle near 0 or 180 degrees only to about 1.5e-8 rad, and the square root of 1 - cos^2 no
  // better.
  const double3 RabVector = posA - posB;
  const double3 RbcVector = posC - posB;
  const double rabLength = std::sqrt(double3::dot(RabVector, RabVector));
  const double rbcLength = std::sqrt(double3::dot(RbcVector, RbcVector));
  // an arm of no length: a right angle without derivatives, as 'cosineAngleInternalCoordinate' takes it (the unit
  // vectors were 0 / 0 here as well)
  if (!(rabLength > 0.0) || !(rbcLength > 0.0))
  {
    coordinate.value = 0.5 * std::numbers::pi;
    return coordinate;
  }
  const double3 Rab = RabVector / rabLength;
  const double3 Rbc = RbcVector / rbcLength;
  const double3 normal = double3::cross(Rab, Rbc);
  const double sinTrue = std::sqrt(double3::dot(normal, normal));
  constexpr double smallestSine = 1.0e-8;
  const double sinTheta = std::max(smallestSine, sinTrue);
  coordinate.value = std::atan2(sinTrue, cosTheta);

  // Chain rule from cos(theta) to theta: dtheta/dc = -1/sin, d²theta/dc² = -cos/sin³.
  // Within 1e-8 rad of a straight (or closed) angle the sine is held, so that the first factor is a constant there
  // and its derivative is nought. The second factor was still taken as -cos/sin³ of the held sine, 1e24, times the
  // product of two gradients of the cosine, which are of the true sine: a term of up to 1e8 in the plane of the
  // bend that belongs neither to the held factor nor to the angle, and the Hessian was not the derivative of the
  // gradient returned with it.
  const double firstFactor = -1.0 / sinTheta;
  const double secondFactor = sinTrue < smallestSine ? 0.0 : -cosTheta / (sinTheta * sinTheta * sinTheta);
  for (std::size_t i = 0; i < 3; ++i)
  {
    coordinate.gradient[i] = firstFactor * cosine.gradient[i];
    for (std::size_t j = 0; j < 3; ++j)
    {
      for (std::size_t a = 0; a < 3; ++a)
      {
        for (std::size_t b = 0; b < 3; ++b)
        {
          coordinate.hessian[i][j][a][b] = firstFactor * cosine.hessian[i][j][a][b] +
                                           secondFactor * component(cosine.gradient[i], a) *
                                               component(cosine.gradient[j], b);
        }
      }
    }
  }

  return coordinate;
}

Minimization::InternalCoordinate Minimization::dihedralInternalCoordinate(const double3 &posA, const double3 &posB,
                                                                          const double3 &posC, const double3 &posD)
{
  InternalCoordinate coordinate{};
  coordinate.numAtoms = 4;

  const double3 Dab = posA - posB;
  const double3 DcbRaw = posC - posB;
  const double rbc = std::sqrt(double3::dot(DcbRaw, DcbRaw));
  // Collinear arms or a central bond of no length: no dihedral. The coordinate of cos(phi) = 0 (phi = 90 degrees)
  // without derivatives, as the torsion potentials take it; the divisions by r, s and the bond length filled the
  // gradient and the Hessian of the cross terms with NaN.
  constexpr double collinearLimit = 1.0e-10;
  const auto degenerate = [&]()
  {
    coordinate.value = 0.0;
    coordinate.phi = 0.5 * std::numbers::pi;
    coordinate.sinPhi = 1.0;
    return coordinate;
  };
  if (!(rbc > collinearLimit)) return degenerate();
  const double3 Dcb = DcbRaw / rbc;
  const double3 Ddc = posD - posC;

  const double dotAB = double3::dot(Dab, Dcb);
  const double dotCD = double3::dot(Ddc, Dcb);

  double3 dr = Dab - dotAB * Dcb;
  const double r = std::sqrt(double3::dot(dr, dr));
  double3 ds = Ddc - dotCD * Dcb;
  const double s = std::sqrt(double3::dot(ds, ds));
  if (!(r > collinearLimit) || !(s > collinearLimit)) return degenerate();
  dr /= r;
  ds /= s;

  const double cosPhi = std::clamp(double3::dot(dr, ds), -1.0, 1.0);
  coordinate.value = cosPhi;

  // IUPAC sign: positive when, looking from B to C, A turns clockwise onto D (sign of b1 . (b2 x b3), with
  // b1 = B - A, b2 = C - B, b3 = D - C); as AMBER, CHARMM and LAMMPS.
  // The angle from its sine and its cosine together: the two unit vectors across the bond turn about its direction,
  // so that their cross product is sin(phi) along it, with the sign above. (With Pb = Dab x Dcb and Pc = Dcb x Ddc
  // this is -Dcb . (Pb x Pc) / (r s), the sign the angle had before.) The angle was the arc cosine of cos(phi) with
  // that sign, which resolves an angle near cis or trans only to about 1.5e-8 rad: 1e-9 rad came out as nought.
  const double sinPhiFromCross = double3::dot(Dcb, double3::cross(dr, ds));
  coordinate.phi = std::atan2(sinPhiFromCross, cosPhi);
  const double sinPhiRaw = std::sin(coordinate.phi);
  coordinate.sinPhi = std::copysign(std::max(1.0e-8, std::fabs(sinPhiRaw)), sinPhiRaw);

  const double d = dotAB / rbc;
  const double e = dotCD / rbc;

  const double3 dtA = (ds - cosPhi * dr) / r;
  const double3 dtD = (dr - cosPhi * ds) / s;
  const double3 dtB = dtA * (d - 1.0) + e * dtD;
  const double3 dtC = -dtD * (e + 1.0) - d * dtA;

  coordinate.gradient[0] = dtA;
  coordinate.gradient[1] = dtB;
  coordinate.gradient[2] = dtC;
  coordinate.gradient[3] = dtD;

  // Second derivatives of cos(phi); RASPA2 torsion Hessian expressions with DF = 1.
  const double3 DIL = Dcb / rbc;
  const double3 DDJ = ((2.0 * d - 1.0) * Dcb - Dab / rbc) / rbc;
  const double3 DDK = -(2.0 * d * Dcb - Dab / rbc) / rbc;
  const double3 DEJ = (2.0 * e * Dcb - Ddc / rbc) / rbc;
  const double3 DEK = -((2.0 * e + 1.0) * Dcb - Ddc / rbc) / rbc;

  CoordinateBlock AA{};
  CoordinateBlock DD{};
  CoordinateBlock AD{};
  for (std::size_t a = 0; a < 3; ++a)
  {
    for (std::size_t b = 0; b < 3; ++b)
    {
      const double delta = (a == b ? 1.0 : 0.0);
      AA[a][b] = (cosPhi * (component(dr, a) * component(dr, b) + component(Dcb, a) * component(Dcb, b) - delta) / r -
                  component(dr, a) * component(dtA, b) - component(dr, b) * component(dtA, a)) /
                 r;
      DD[a][b] = (cosPhi * (component(ds, a) * component(ds, b) + component(Dcb, a) * component(Dcb, b) - delta) / s -
                  component(ds, a) * component(dtD, b) - component(ds, b) * component(dtD, a)) /
                 s;
      AD[a][b] = (cosPhi * component(dr, a) * component(ds, b) - component(dr, a) * component(dr, b) -
                  component(ds, a) * component(ds, b) - component(Dcb, a) * component(Dcb, b) + delta) /
                 (r * s);
    }
  }

  CoordinateBlock AB{};
  CoordinateBlock AC{};
  CoordinateBlock BD{};
  CoordinateBlock CD{};
  for (std::size_t a = 0; a < 3; ++a)
  {
    for (std::size_t b = 0; b < 3; ++b)
    {
      AB[a][b] = AA[a][b] * (d - 1.0) + AD[a][b] * e + component(DIL, a) * component(dtA, b);
      AC[a][b] = -AA[a][b] * d - AD[a][b] * (e + 1.0) - component(DIL, a) * component(dtA, b);
      BD[a][b] = AD[a][b] * (d - 1.0) + DD[a][b] * e + component(DIL, b) * component(dtD, a);
      CD[a][b] = -AD[a][b] * d - DD[a][b] * (e + 1.0) - component(DIL, b) * component(dtD, a);
    }
  }

  CoordinateBlock BB{};
  CoordinateBlock CC{};
  CoordinateBlock BC{};
  for (std::size_t a = 0; a < 3; ++a)
  {
    for (std::size_t b = 0; b < 3; ++b)
    {
      if (b >= a)
      {
        BB[a][b] = AB[a][b] * (d - 1.0) + BD[b][a] * e + component(DDJ, b) * component(dtA, a) +
                   component(DEJ, b) * component(dtD, a);
        CC[a][b] = -CD[a][b] * (e + 1.0) - AC[b][a] * d - component(DDK, a) * component(dtA, b) -
                   component(DEK, a) * component(dtD, b);
      }
      BC[a][b] = -AB[b][a] * d - BD[a][b] * (e + 1.0) - component(DDJ, a) * component(dtA, b) -
                 component(DEJ, a) * component(dtD, b);
    }
  }
  for (std::size_t a = 0; a < 3; ++a)
  {
    for (std::size_t b = 0; b < a; ++b)
    {
      BB[a][b] = BB[b][a];
      CC[a][b] = CC[b][a];
    }
  }

  coordinate.hessian[0][0] = AA;
  coordinate.hessian[1][1] = BB;
  coordinate.hessian[2][2] = CC;
  coordinate.hessian[3][3] = DD;
  coordinate.hessian[0][1] = AB;
  coordinate.hessian[1][0] = transposed(AB);
  coordinate.hessian[0][2] = AC;
  coordinate.hessian[2][0] = transposed(AC);
  coordinate.hessian[0][3] = AD;
  coordinate.hessian[3][0] = transposed(AD);
  coordinate.hessian[1][2] = BC;
  coordinate.hessian[2][1] = transposed(BC);
  coordinate.hessian[1][3] = BD;
  coordinate.hessian[3][1] = transposed(BD);
  coordinate.hessian[2][3] = CD;
  coordinate.hessian[3][2] = transposed(CD);

  return coordinate;
}

Minimization::InternalCoordinate Minimization::dihedralAngleInternalCoordinate(const double3 &posA, const double3 &posB,
                                                                               const double3 &posC, const double3 &posD)
{
  // The exact derivatives of phi: the phi = f(cos(phi)) chain rule divides by sin(phi), which vanishes at cis and
  // trans while the derivatives of phi do not (it zeroed the gradient and spiked the Hessian there).
  const Potentials::DihedralDerivatives dihedral = Potentials::dihedralAngleDerivatives(posA, posB, posC, posD, true);

  InternalCoordinate coordinate{};
  coordinate.numAtoms = 4;
  coordinate.value = dihedral.phi;
  coordinate.phi = dihedral.phi;
  const double sinPhi = std::sin(dihedral.phi);
  coordinate.sinPhi = std::copysign(std::max(1.0e-8, std::fabs(sinPhi)), sinPhi);
  for (std::size_t i = 0; i < 4; ++i)
  {
    coordinate.gradient[i] = dihedral.gradient[i];
    for (std::size_t j = 0; j < 4; ++j)
    {
      for (std::size_t a = 0; a < 3; ++a)
      {
        for (std::size_t b = 0; b < 3; ++b)
        {
          coordinate.hessian[i][j][a][b] = dihedral.hessian[3 * i + a][3 * j + b];
        }
      }
    }
  }

  return coordinate;
}
