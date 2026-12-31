#include <gtest/gtest.h>

import std;

import double3;
import units;
import bond_potential;
import urey_bradley_potential;
import bend_potential;
import bend_potential_gradient_hessian_strain;
import inversion_bend_potential;
import torsion_potential;
import bond_bond_potential;
import bond_bend_potential;
import bond_torsion_potential;
import bend_bend_potential;
import bend_torsion_potential;
import randomnumbers;

// Parity tests for the internal (intramolecular) potentials against the functional forms in
// RASPA2 'internal_energy.c'. The reference values below are computed with independent
// implementations of the RASPA2 formulas, written directly in this file.

namespace
{

constexpr double DEG2RAD = std::numbers::pi / 180.0;
constexpr double RAD2DEG = 180.0 / std::numbers::pi;

// Generic, non-degenerate test geometry.
const double3 posA{1.10, 0.20, -0.30};
const double3 posB{0.00, 0.00, 0.00};
const double3 posC{1.50, 1.40, 0.10};
const double3 posD{2.30, 1.20, 1.00};

double distance(const double3 &a, const double3 &b)
{
  double3 dr = a - b;
  return std::sqrt(double3::dot(dr, dr));
}

// Bend angle A-B-C as defined in RASPA2 CalculateBendEnergy.
double bendAngle(const double3 &a, const double3 &b, const double3 &c)
{
  double3 rab = (a - b).normalized();
  double3 rbc = (c - b).normalized();
  double cos_theta = std::clamp(double3::dot(rab, rbc), -1.0, 1.0);
  return std::acos(cos_theta);
}

// Dihedral angle A-B-C-D (protein convention), sign included in the IUPAC convention.
double dihedralAngle(const double3 &a, const double3 &b, const double3 &c, const double3 &d)
{
  double3 Dab = a - b;
  double3 Dbc = (c - b).normalized();
  double3 Dcd = d - c;

  double dot_ab = double3::dot(Dab, Dbc);
  double dot_cd = double3::dot(Dcd, Dbc);

  double3 dr = (Dab - dot_ab * Dbc).normalized();
  double3 ds = (Dcd - dot_cd * Dbc).normalized();

  double cos_phi = std::clamp(double3::dot(dr, ds), -1.0, 1.0);

  double3 Pb = double3::cross(Dab, Dbc);
  double3 Pc = double3::cross(Dbc, Dcd);
  // The IUPAC sign (RASPA2 used the opposite one, Dbc . (Pb x Pc)): the phase-dependent forms are compared in the
  // convention RASPA now uses, that of AMBER, CHARMM and LAMMPS.
  double sign = -double3::dot(Dbc, double3::cross(Pb, Pc));
  return std::copysign(std::acos(cos_phi), sign);
}

// Inversion angle chi as defined in RASPA2 CalculateInversionBendEnergy.
// planeBCD=true : reference plane through B-C-D; false: through A-C-D.
double inversionCosChi(const double3 &a, const double3 &b, const double3 &c, const double3 &d, bool planeBCD)
{
  double3 Rab = a - b;
  double3 Rbc = c - b;
  double3 Rbd = d - b;
  double3 Rcd = d - c;
  double3 Rad = d - a;

  double cval;
  if (planeBCD)
  {
    double dot = double3::dot(Rbc, Rbd);
    cval = double3::dot(Rbc, Rbc) * double3::dot(Rbd, Rbd) - dot * dot;
  }
  else
  {
    double dot = double3::dot(Rad, Rcd);
    cval = double3::dot(Rcd, Rcd) * double3::dot(Rad, Rad) - dot * dot;
  }

  double e = double3::dot(Rab, double3::cross(Rbd, Rbc));
  double rrab = std::sqrt(double3::dot(Rab, Rab));
  double cos_chi = std::sqrt(double3::dot(Rab, Rab) - e * e / cval) / rrab;
  return std::clamp(cos_chi, -1.0, 1.0);
}

// RASPA2 Smoothing() from utils.c
double smoothing(double theta)
{
  double on = 170.0 * DEG2RAD;
  double off = 180.0 * DEG2RAD;
  if (theta < on) return 1.0;
  return (off - theta) * (off - theta) * (off + 2.0 * theta - 3.0 * on) / ((off - on) * (off - on) * (off - on));
}

double K2E(double x) { return x * Units::KelvinToEnergy; }

}  // namespace

TEST(internal_potentials, bond_forms_match_RASPA2)
{
  double r = distance(posA, posB);
  double tol = 1e-8;

  // HARMONIC: 0.5*p0*(r-p1)^2
  {
    BondPotential bond({0, 1}, BondType::Harmonic, {96500.0, 1.10});
    double ref = 0.5 * K2E(96500.0) * (r - 1.10) * (r - 1.10);
    EXPECT_NEAR(bond.calculateEnergy(posA, posB), ref, tol * std::abs(ref));
  }

  // CORE_SHELL_SPRING: 0.5*p0*r^2
  {
    BondPotential bond({0, 1}, BondType::CoreShellSpring, {5000.0});
    double ref = 0.5 * K2E(5000.0) * r * r;
    EXPECT_NEAR(bond.calculateEnergy(posA, posB), ref, tol * std::abs(ref));
  }

  // MORSE: p0*[(1-exp(-p1*(r-p2)))^2-1]
  {
    BondPotential bond({0, 1}, BondType::Morse, {600.0, 2.0, 1.2});
    double temp = std::exp(2.0 * (1.2 - r));
    double ref = K2E(600.0) * ((1.0 - temp) * (1.0 - temp) - 1.0);
    EXPECT_NEAR(bond.calculateEnergy(posA, posB), ref, tol * std::abs(ref));
  }

  // LJ_12_6: p0/r^12 - p1/r^6
  {
    BondPotential bond({0, 1}, BondType::LJ_12_6, {1.0e7, 3.0e3});
    double rr = r * r;
    double t = 1.0 / (rr * rr * rr);
    double ref = K2E(1.0e7) * t * t - K2E(3.0e3) * t;
    EXPECT_NEAR(bond.calculateEnergy(posA, posB), ref, tol * std::abs(ref));
  }

  // LENNARD_JONES: 4*p0*((p1/r)^12-(p1/r)^6)
  {
    BondPotential bond({0, 1}, BondType::LennardJones, {120.0, 1.2});
    double t = std::pow((1.2 * 1.2) / (r * r), 3);
    double ref = 4.0 * K2E(120.0) * (t * (t - 1.0));
    EXPECT_NEAR(bond.calculateEnergy(posA, posB), ref, tol * std::abs(ref));
  }

  // BUCKINGHAM: p0*exp(-p1*r)-p2/r^6
  {
    BondPotential bond({0, 1}, BondType::Buckingham, {3.0e5, 3.5, 1.2e4});
    double rr = r * r;
    double ref = K2E(3.0e5) * std::exp(-3.5 * r) - K2E(1.2e4) / (rr * rr * rr);
    EXPECT_NEAR(bond.calculateEnergy(posA, posB), ref, tol * std::abs(ref));
  }

  // RESTRAINED_HARMONIC
  {
    BondPotential bond({0, 1}, BondType::RestrainedHarmonic, {96500.0, 1.0, 0.1});
    double r1 = r - 1.0;
    double ref = 0.5 * K2E(96500.0) * std::pow(std::min(std::fabs(r1), 0.1), 2) +
                 K2E(96500.0) * 0.1 * std::max(std::fabs(r1) - 0.1, 0.0);
    EXPECT_NEAR(bond.calculateEnergy(posA, posB), ref, tol * std::abs(ref));
  }

  // QUARTIC: (1/2)p0*dr^2+(1/3)p2*dr^3+(1/4)p3*dr^4
  {
    BondPotential bond({0, 1}, BondType::Quartic, {96500.0, 1.0, -3000.0, 4000.0});
    double dr = r - 1.0;
    double ref = 0.5 * K2E(96500.0) * dr * dr + (1.0 / 3.0) * K2E(-3000.0) * dr * dr * dr +
                 0.25 * K2E(4000.0) * dr * dr * dr * dr;
    EXPECT_NEAR(bond.calculateEnergy(posA, posB), ref, tol * std::abs(ref));
  }

  // CFF_QUARTIC: p0*dr^2+p2*dr^3+p3*dr^4
  {
    BondPotential bond({0, 1}, BondType::CFF_Quartic, {96500.0, 1.0, -3000.0, 4000.0});
    double dr = r - 1.0;
    double ref = K2E(96500.0) * dr * dr + K2E(-3000.0) * dr * dr * dr + K2E(4000.0) * dr * dr * dr * dr;
    EXPECT_NEAR(bond.calculateEnergy(posA, posB), ref, tol * std::abs(ref));
  }

  // MM3: p0*dr^2*(1-2.55*dr+(7/12)*2.55^2*dr^2), p0 in mdyne/A (x 71.94 kcal/mol)
  {
    BondPotential bond({0, 1}, BondType::MM3, {4.49, 1.0});
    double dr = r - 1.0;
    double p0 = 4.49 * 71.94 * Units::KCalPerMolToEnergy;
    double ref = p0 * dr * dr * (1.0 - 2.55 * dr + (7.0 / 12.0) * 2.55 * 2.55 * dr * dr);
    EXPECT_NEAR(bond.calculateEnergy(posA, posB), ref, tol * std::abs(ref));
  }
}

TEST(internal_potentials, urey_bradley_forms_match_RASPA2)
{
  // Urey-Bradley is a two-body distance potential between atoms A and C of a bend.
  double r = distance(posA, posC);
  double tol = 1e-8;

  {
    UreyBradleyPotential ub({0, 2}, UreyBradleyType::Harmonic, {40000.0, 1.5});
    double ref = 0.5 * K2E(40000.0) * (r - 1.5) * (r - 1.5);
    EXPECT_NEAR(ub.calculateEnergy(posA, posC), ref, tol * std::abs(ref));
  }

  {
    UreyBradleyPotential ub({0, 2}, UreyBradleyType::Morse, {600.0, 2.0, 1.2});
    double temp = std::exp(2.0 * (1.2 - r));
    double ref = K2E(600.0) * ((1.0 - temp) * (1.0 - temp) - 1.0);
    EXPECT_NEAR(ub.calculateEnergy(posA, posC), ref, tol * std::abs(ref));
  }

  {
    UreyBradleyPotential ub({0, 2}, UreyBradleyType::MM3, {4.49, 1.4});
    double dr = r - 1.4;
    double p0 = 4.49 * 71.94 * Units::KCalPerMolToEnergy;
    double ref = p0 * dr * dr * (1.0 - 2.55 * dr + (7.0 / 12.0) * 2.55 * 2.55 * dr * dr);
    EXPECT_NEAR(ub.calculateEnergy(posA, posC), ref, tol * std::abs(ref));
  }
}

TEST(internal_potentials, bend_forms_match_RASPA2)
{
  double theta = bendAngle(posA, posB, posC);
  double cos_theta = std::cos(theta);
  double tol = 1e-8;

  // HARMONIC: 0.5*p0*(theta-p1)^2, p1 in degrees
  {
    BendPotential bend({0, 1, 2}, BendType::Harmonic, {62500.0, 114.0});
    double ref = 0.5 * K2E(62500.0) * std::pow(theta - 114.0 * DEG2RAD, 2);
    EXPECT_NEAR(bend.calculateEnergy(posA, posB, posC, std::nullopt), ref, tol * std::abs(ref));
  }

  // CORE_SHELL
  {
    BendPotential bend({0, 1, 2}, BendType::CoreShell, {62500.0, 114.0});
    double ref = 0.5 * K2E(62500.0) * std::pow(theta - 114.0 * DEG2RAD, 2);
    EXPECT_NEAR(bend.calculateEnergy(posA, posB, posC, std::nullopt), ref, tol * std::abs(ref));
  }

  // QUARTIC
  {
    BendPotential bend({0, 1, 2}, BendType::Quartic, {62500.0, 114.0, -1000.0, 2000.0});
    double dt = theta - 114.0 * DEG2RAD;
    double ref = 0.5 * K2E(62500.0) * dt * dt + (1.0 / 3.0) * K2E(-1000.0) * dt * dt * dt +
                 0.25 * K2E(2000.0) * dt * dt * dt * dt;
    EXPECT_NEAR(bend.calculateEnergy(posA, posB, posC, std::nullopt), ref, tol * std::abs(ref));
  }

  // CFF_QUARTIC
  {
    BendPotential bend({0, 1, 2}, BendType::CFF_Quartic, {62500.0, 114.0, -1000.0, 2000.0});
    double dt = theta - 114.0 * DEG2RAD;
    double ref = K2E(62500.0) * dt * dt + K2E(-1000.0) * dt * dt * dt + K2E(2000.0) * dt * dt * dt * dt;
    EXPECT_NEAR(bend.calculateEnergy(posA, posB, posC, std::nullopt), ref, tol * std::abs(ref));
  }

  // HARMONIC_COSINE: 0.5*p0*(cos(theta)-cos(p1))^2
  {
    BendPotential bend({0, 1, 2}, BendType::HarmonicCosine, {1000.0, 114.0});
    double dt = cos_theta - std::cos(114.0 * DEG2RAD);
    double ref = 0.5 * K2E(1000.0) * dt * dt;
    EXPECT_NEAR(bend.calculateEnergy(posA, posB, posC, std::nullopt), ref, tol * std::abs(ref));
  }

  // COSINE: p0*(1+cos(p1*theta-p2))
  {
    BendPotential bend({0, 1, 2}, BendType::Cosine, {1000.0, 2.0, 60.0});
    double ref = K2E(1000.0) * (1.0 + std::cos(2.0 * theta - 60.0 * DEG2RAD));
    EXPECT_NEAR(bend.calculateEnergy(posA, posB, posC, std::nullopt), ref, tol * std::abs(ref));
  }

  // TAFIPOLSKY: 0.5*p0*(1+cos(theta))*(1+cos(2*theta))
  {
    BendPotential bend({0, 1, 2}, BendType::Tafipolsky, {1000.0});
    double ref = 0.5 * K2E(1000.0) * (1.0 + std::cos(theta)) * (1.0 + std::cos(2.0 * theta));
    EXPECT_NEAR(bend.calculateEnergy(posA, posB, posC, std::nullopt), ref, tol * std::abs(ref));
  }

  // MM3: p0*dt^2*(1-0.014*dt+5.6e-5*dt^2-7e-7*dt^3+2.2e-8*dt^4), dt in degrees, p0 in mdyne A/rad^2
  {
    BendPotential bend({0, 1, 2}, BendType::MM3, {0.59, 114.0});
    double dt = RAD2DEG * (theta - 114.0 * DEG2RAD);
    double p0 = 0.59 * 0.021914 * Units::KCalPerMolToEnergy;
    double ref =
        p0 * dt * dt * (1.0 - 0.014 * dt + 5.6e-5 * dt * dt - 7.0e-7 * dt * dt * dt + 2.2e-8 * dt * dt * dt * dt);
    EXPECT_NEAR(bend.calculateEnergy(posA, posB, posC, std::nullopt), ref, tol * std::abs(ref));
  }

  // MM3_IN_PLANE needs the fourth atom D of the projection, which a bend does not carry: refused (it was evaluated as
  // the ordinary MM3 bend)
  EXPECT_THROW(static_cast<void>(BendPotential({0, 1, 2}, BendType::MM3_inplane, {0.59, 114.0})), std::runtime_error);
}

TEST(internal_potentials, inversion_bend_forms_match_RASPA2)
{
  double tol = 1e-8;

  // HARMONIC (plane B-C-D): 0.5*p0*(chi-p1)^2
  {
    InversionBendPotential inv({0, 1, 2, 3}, InversionBendType::Harmonic, {30000.0, 10.0});
    double chi = std::acos(inversionCosChi(posA, posB, posC, posD, true));
    double ref = 0.5 * K2E(30000.0) * std::pow(chi - 10.0 * DEG2RAD, 2);
    EXPECT_NEAR(inv.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }

  // HARMONIC_COSINE (plane B-C-D): 0.5*p0*(cos(chi)-cos(p1))^2
  {
    InversionBendPotential inv({0, 1, 2, 3}, InversionBendType::HarmonicCosine, {30000.0, 10.0});
    double cos_chi = inversionCosChi(posA, posB, posC, posD, true);
    double dt = cos_chi - std::cos(10.0 * DEG2RAD);
    double ref = 0.5 * K2E(30000.0) * dt * dt;
    EXPECT_NEAR(inv.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }

  // PLANAR (plane B-C-D): p0*(1-cos(chi))
  {
    InversionBendPotential inv({0, 1, 2, 3}, InversionBendType::Planar, {30000.0});
    double cos_chi = inversionCosChi(posA, posB, posC, posD, true);
    double ref = K2E(30000.0) * (1.0 - cos_chi);
    EXPECT_NEAR(inv.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }

  // HARMONIC2/HARMONIC_COSINE2/PLANAR2 use the plane A-C-D
  {
    InversionBendPotential inv({0, 1, 2, 3}, InversionBendType::Harmonic2, {30000.0, 10.0});
    double chi = std::acos(inversionCosChi(posA, posB, posC, posD, false));
    double ref = 0.5 * K2E(30000.0) * std::pow(chi - 10.0 * DEG2RAD, 2);
    EXPECT_NEAR(inv.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }

  {
    InversionBendPotential inv({0, 1, 2, 3}, InversionBendType::Planar2, {30000.0});
    double cos_chi = inversionCosChi(posA, posB, posC, posD, false);
    double ref = K2E(30000.0) * (1.0 - cos_chi);
    EXPECT_NEAR(inv.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }

  // MM3 (plane A-C-D): MM3 sextic expansion in degrees, factor 0.02191418 kcal/mol
  {
    InversionBendPotential inv({0, 1, 2, 3}, InversionBendType::MM3, {0.59, 10.0});
    double chi = std::acos(inversionCosChi(posA, posB, posC, posD, false));
    double dt = RAD2DEG * (chi - 10.0 * DEG2RAD);
    double p0 = 0.59 * 0.02191418 * Units::KCalPerMolToEnergy;
    double ref =
        p0 * dt * dt * (1.0 - 0.014 * dt + 5.6e-5 * dt * dt - 7.0e-7 * dt * dt * dt + 2.2e-8 * dt * dt * dt * dt);
    EXPECT_NEAR(inv.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }
}

TEST(internal_potentials, torsion_forms_match_RASPA2)
{
  double phi = dihedralAngle(posA, posB, posC, posD);
  double cos_phi = std::cos(phi);
  double cos_phi2 = cos_phi * cos_phi;
  double tol = 1e-8;

  // HARMONIC: 0.5*p0*(phi-p1)^2 (with periodic wrapping)
  {
    TorsionPotential torsion({0, 1, 2, 3}, TorsionType::Harmonic, {5000.0, 35.0});
    double dphi = phi - 35.0 * DEG2RAD;
    dphi -= std::rint(dphi / (2.0 * std::numbers::pi)) * 2.0 * std::numbers::pi;
    double ref = 0.5 * K2E(5000.0) * dphi * dphi;
    EXPECT_NEAR(torsion.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }

  // HARMONIC_COSINE: 0.5*p0*(cos(phi)-cos(p1))^2
  {
    TorsionPotential torsion({0, 1, 2, 3}, TorsionType::HarmonicCosine, {1000.0, 35.0});
    double dt = cos_phi - std::cos(35.0 * DEG2RAD);
    double ref = 0.5 * K2E(1000.0) * dt * dt;
    EXPECT_NEAR(torsion.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }

  // THREE_COSINE
  {
    TorsionPotential torsion({0, 1, 2, 3}, TorsionType::ThreeCosine, {700.0, -200.0, 300.0});
    double ref = 0.5 * K2E(700.0) * (1.0 + cos_phi) + K2E(-200.0) * (1.0 - cos_phi2) +
                 0.5 * K2E(300.0) * (1.0 - 3.0 * cos_phi + 4.0 * cos_phi * cos_phi2);
    EXPECT_NEAR(torsion.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }

  // SIX_COSINE (Ryckaert-Bellemans): sum_i p_i cos^i with alternating signs as in RASPA2
  {
    TorsionPotential torsion({0, 1, 2, 3}, TorsionType::RyckaertBellemans,
                             {1204.654, 1947.740, -357.845, -1944.666, 715.690, -1565.572});
    double ref = K2E(1204.654) - K2E(1947.740) * cos_phi + K2E(-357.845) * cos_phi2 -
                 K2E(-1944.666) * cos_phi * cos_phi2 + K2E(715.690) * cos_phi2 * cos_phi2 -
                 K2E(-1565.572) * cos_phi2 * cos_phi2 * cos_phi;
    EXPECT_NEAR(torsion.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }

  // TRAPPE: p0+p1*(1+cos(phi))+p2*(1-cos(2*phi))+p3*(1+cos(3*phi))
  {
    TorsionPotential torsion({0, 1, 2, 3}, TorsionType::TraPPE, {0.0, 355.03, -68.19, 791.32});
    double ref = K2E(0.0) + K2E(355.03) * (1.0 + std::cos(phi)) + K2E(-68.19) * (1.0 - std::cos(2.0 * phi)) +
                 K2E(791.32) * (1.0 + std::cos(3.0 * phi));
    EXPECT_NEAR(torsion.calculateEnergy(posA, posB, posC, posD), ref, 1e-6 * std::abs(ref));
  }

  // TRAPPE_EXTENDED: p0+p1*cos(phi)+p2*cos(2*phi)+p3*cos(3*phi)+p4*cos(4*phi)
  {
    TorsionPotential torsion({0, 1, 2, 3}, TorsionType::TraPPE_Extended, {100.0, 200.0, -300.0, 400.0, -50.0});
    double ref = K2E(100.0) + K2E(200.0) * std::cos(phi) + K2E(-300.0) * std::cos(2.0 * phi) +
                 K2E(400.0) * std::cos(3.0 * phi) + K2E(-50.0) * std::cos(4.0 * phi);
    EXPECT_NEAR(torsion.calculateEnergy(posA, posB, posC, posD), ref, 1e-6 * std::abs(ref));
  }

  // MOD_TRAPPE: TraPPE with a phase shift p4
  {
    TorsionPotential torsion({0, 1, 2, 3}, TorsionType::ModifiedTraPPE, {0.0, 355.03, -68.19, 791.32, 15.0});
    double shifted = phi - 15.0 * DEG2RAD;
    shifted -= std::rint(shifted / (2.0 * std::numbers::pi)) * 2.0 * std::numbers::pi;
    // p0 + p1 (1 + cos phi) + p2 (1 - cos 2 phi) + p3 (1 + cos 3 phi) in the shifted angle, as TRAPPE. (RASPA2's
    // polynomial dropped the constant 2 p2 of the second harmonic, implementing -p2 (1 + cos 2 phi).)
    double ref = K2E(0.0) + K2E(355.03) * (1.0 + std::cos(shifted)) + K2E(-68.19) * (1.0 - std::cos(2.0 * shifted)) +
                 K2E(791.32) * (1.0 + std::cos(3.0 * shifted));
    EXPECT_NEAR(torsion.calculateEnergy(posA, posB, posC, posD), ref, 1e-6 * std::abs(ref));
  }

  // CVFF: p0*(1+cos(p1*phi-p2))
  {
    TorsionPotential torsion({0, 1, 2, 3}, TorsionType::CVFF, {1000.0, 3.0, 30.0});
    double ref = K2E(1000.0) * (1.0 + std::cos(3.0 * phi - 30.0 * DEG2RAD));
    EXPECT_NEAR(torsion.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }

  // CFF: p0*(1-cos(phi))+p1*(1-cos(2*phi))+p2*(1-cos(3*phi))
  {
    TorsionPotential torsion({0, 1, 2, 3}, TorsionType::CFF, {700.0, -200.0, 300.0});
    double ref = K2E(700.0) * (1.0 - std::cos(phi)) + K2E(-200.0) * (1.0 - std::cos(2.0 * phi)) +
                 K2E(300.0) * (1.0 - std::cos(3.0 * phi));
    EXPECT_NEAR(torsion.calculateEnergy(posA, posB, posC, posD), ref, 1e-6 * std::abs(ref));
  }

  // CFF2: p0*(1+cos(phi))+p1*(1+cos(2*phi))+p2*(1+cos(3*phi))
  {
    TorsionPotential torsion({0, 1, 2, 3}, TorsionType::CFF2, {700.0, -200.0, 300.0});
    double ref = K2E(700.0) * (1.0 + std::cos(phi)) + K2E(-200.0) * (1.0 + std::cos(2.0 * phi)) +
                 K2E(300.0) * (1.0 + std::cos(3.0 * phi));
    EXPECT_NEAR(torsion.calculateEnergy(posA, posB, posC, posD), ref, 1e-6 * std::abs(ref));
  }

  // OPLS: (1/2)(p0+p1*(1+cos(phi))+p2*(1-cos(2*phi))+p3*(1+cos(3*phi)))
  {
    TorsionPotential torsion({0, 1, 2, 3}, TorsionType::OPLS, {0.0, 710.06, -136.38, 1582.64});
    double ref = 0.5 * (K2E(0.0) + K2E(710.06) * (1.0 + std::cos(phi)) + K2E(-136.38) * (1.0 - std::cos(2.0 * phi)) +
                        K2E(1582.64) * (1.0 + std::cos(3.0 * phi)));
    EXPECT_NEAR(torsion.calculateEnergy(posA, posB, posC, posD), ref, 1e-6 * std::abs(ref));
  }

  // MM3: three-cosine with parameters in kcal/mol
  {
    TorsionPotential torsion({0, 1, 2, 3}, TorsionType::MM3, {0.2, 0.27, 0.093});
    double p0 = 0.2 * Units::KCalPerMolToEnergy;
    double p1 = 0.27 * Units::KCalPerMolToEnergy;
    double p2 = 0.093 * Units::KCalPerMolToEnergy;
    double ref = 0.5 * p0 * (1.0 + cos_phi) + p1 * (1.0 - cos_phi2) +
                 0.5 * p2 * (1.0 - 3.0 * cos_phi + 4.0 * cos_phi * cos_phi2);
    EXPECT_NEAR(torsion.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }

  // FOURIER_SERIES
  {
    TorsionPotential torsion({0, 1, 2, 3}, TorsionType::FourierSeries, {100.0, 200.0, -300.0, 400.0, -50.0, 60.0});
    // Note: RASPA2's FOURIER_SERIES polynomial implements the 6th term as (1-cos(6*phi)),
    // even though the comment in internal_energy.c writes (1+cos(6*phi)).
    double ref = 0.5 * (K2E(100.0) * (1.0 + std::cos(phi)) + K2E(200.0) * (1.0 - std::cos(2.0 * phi)) +
                        K2E(-300.0) * (1.0 + std::cos(3.0 * phi)) + K2E(400.0) * (1.0 - std::cos(4.0 * phi)) +
                        K2E(-50.0) * (1.0 + std::cos(5.0 * phi)) + K2E(60.0) * (1.0 - std::cos(6.0 * phi)));
    EXPECT_NEAR(torsion.calculateEnergy(posA, posB, posC, posD), ref, 1e-6 * std::abs(ref));
  }

  // FOURIER_SERIES2
  {
    TorsionPotential torsion({0, 1, 2, 3}, TorsionType::FourierSeries2, {100.0, 200.0, -300.0, 400.0, -50.0, 60.0});
    double ref = 0.5 * (K2E(100.0) * (1.0 + std::cos(phi)) + K2E(200.0) * (1.0 - std::cos(2.0 * phi)) +
                        K2E(-300.0) * (1.0 + std::cos(3.0 * phi)) + K2E(400.0) * (1.0 + std::cos(4.0 * phi)) +
                        K2E(-50.0) * (1.0 + std::cos(5.0 * phi)) + K2E(60.0) * (1.0 + std::cos(6.0 * phi)));
    EXPECT_NEAR(torsion.calculateEnergy(posA, posB, posC, posD), ref, 1e-6 * std::abs(ref));
  }

  // CVFF_BLOCKED: energy is zero by definition
  {
    TorsionPotential torsion({0, 1, 2, 3}, TorsionType::CVFFBlocked, {1.0, 1000.0, 2.0, 0.5, 1.5});
    EXPECT_EQ(torsion.calculateEnergy(posA, posB, posC, posD), 0.0);
  }
}

TEST(internal_potentials, bond_bond_forms_match_RASPA2)
{
  double r_ab = distance(posA, posB);
  double r_cb = distance(posC, posB);
  double tol = 1e-8;

  // CVFF/CFF: p0*(rab-p1)*(rbc-p2)
  {
    BondBondPotential bondBond({0, 1, 2}, BondBondType::CVFF, {10000.0, 1.1, 1.5});
    double ref = K2E(10000.0) * (r_ab - 1.1) * (r_cb - 1.5);
    EXPECT_NEAR(bondBond.calculateEnergy(posA, posB, posC), ref, tol * std::abs(ref));
  }
}

TEST(internal_potentials, bond_bend_forms_match_RASPA2)
{
  double r_ab = distance(posA, posB);
  double r_cb = distance(posC, posB);
  double theta = bendAngle(posA, posB, posC);
  double tol = 1e-8;

  // CVFF/CFF: (theta-p0)*(p1*(rab-p2)+p3*(rbc-p4))
  {
    BondBendPotential bondBend({0, 1, 2}, BondBendType::CVFF, {110.0, 5000.0, 1.1, 6000.0, 1.5});
    double ref = (theta - 110.0 * DEG2RAD) * (K2E(5000.0) * (r_ab - 1.1) + K2E(6000.0) * (r_cb - 1.5));
    EXPECT_NEAR(bondBend.calculateEnergy(posA, posB, posC), ref, tol * std::abs(ref));
  }

  // MM3: p0*((rab-p1)+(rbc-p2))*(theta-p3), with theta difference in degrees, p0 in mdyne/rad
  {
    BondBendPotential bondBend({0, 1, 2}, BondBendType::MM3, {0.1, 1.1, 1.5, 110.0});
    double p0 = 0.1 * 2.51118 * Units::KCalPerMolToEnergy;
    double ref = p0 * ((r_ab - 1.1) + (r_cb - 1.5)) * RAD2DEG * (theta - 110.0 * DEG2RAD);
    EXPECT_NEAR(bondBend.calculateEnergy(posA, posB, posC), ref, tol * std::abs(ref));
  }

  // TRUNCATED_HARMONIC
  {
    BondBendPotential bondBend({0, 1, 2}, BondBendType::TruncatedHarmonic, {40000.0, 110.0, 2.0});
    double dt = theta - 110.0 * DEG2RAD;
    double ref = 0.5 * K2E(40000.0) * dt * dt *
                 std::exp(-(std::pow(r_ab, 8) + std::pow(r_cb, 8)) / std::pow(2.0, 8));
    EXPECT_NEAR(bondBend.calculateEnergy(posA, posB, posC), ref, tol * std::abs(ref));
  }

  // SCREENED_HARMONIC
  {
    BondBendPotential bondBend({0, 1, 2}, BondBendType::ScreenedHarmonic, {40000.0, 110.0, 2.0, 2.5});
    double dt = theta - 110.0 * DEG2RAD;
    double ref = 0.5 * K2E(40000.0) * dt * dt * std::exp(-(r_ab / 2.0 + r_cb / 2.5));
    EXPECT_NEAR(bondBend.calculateEnergy(posA, posB, posC), ref, tol * std::abs(ref));
  }

  // SCREENED_VESSAL
  {
    BondBendPotential bondBend({0, 1, 2}, BondBendType::ScreenedVessal, {40000.0, 110.0, 2.0, 2.5});
    double p1 = 110.0 * DEG2RAD;
    double t1 = (p1 - std::numbers::pi) * (p1 - std::numbers::pi) -
                (theta - std::numbers::pi) * (theta - std::numbers::pi);
    double ref = (K2E(40000.0) / (8.0 * (theta - std::numbers::pi) * (theta - std::numbers::pi))) * t1 * t1 *
                 std::exp(-(r_ab / 2.0 + r_cb / 2.5));
    EXPECT_NEAR(bondBend.calculateEnergy(posA, posB, posC), ref, tol * std::abs(ref));
  }

  // TRUNCATED_VESSAL
  {
    BondBendPotential bondBend({0, 1, 2}, BondBendType::TruncatedVessal, {40000.0, 110.0, 2.0, 2.5});
    double p1 = 110.0 * DEG2RAD;
    double p2 = 2.0;
    double ref = K2E(40000.0) *
                 (std::pow(theta, p2) * std::pow(theta - p1, 2) * std::pow(theta + p1 - 2.0 * std::numbers::pi, 2) -
                  0.5 * p2 * std::pow(std::numbers::pi, p2 - 1.0) * std::pow(theta - p1, 2) *
                      std::pow(std::numbers::pi - p1, 3.0)) *
                 std::exp(-(std::pow(r_ab, 8) + std::pow(r_cb, 8)) / std::pow(2.5, 8));
    EXPECT_NEAR(bondBend.calculateEnergy(posA, posB, posC), ref, tol * std::abs(ref));
  }
}

TEST(internal_potentials, bend_bend_forms_match_RASPA2)
{
  // Theta1 is the angle A-B-C, Theta2 is the angle A-B-D (atom B is the central atom)
  double theta1 = bendAngle(posA, posB, posC);
  double theta2 = bendAngle(posA, posB, posD);
  double tol = 1e-8;

  // CVFF/CFF: p0*(theta1-p1)*(theta2-p2)
  {
    BendBendPotential bendBend({0, 1, 2, 3}, BendBendType::CVFF, {10000.0, 110.0, 115.0});
    double ref = K2E(10000.0) * (theta1 - 110.0 * DEG2RAD) * (theta2 - 115.0 * DEG2RAD);
    EXPECT_NEAR(bendBend.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }

  // MM3: -p0*(theta1-p1)*(theta2-p2), theta differences in degrees, p0 in mdyne A/rad^2
  {
    BendBendPotential bendBend({0, 1, 2, 3}, BendBendType::MM3, {0.24, 110.0, 115.0});
    double p0 = 0.24 * 0.02191418 * Units::KCalPerMolToEnergy;
    double ref = -p0 * (RAD2DEG * RAD2DEG) * (theta1 - 110.0 * DEG2RAD) * (theta2 - 115.0 * DEG2RAD);
    EXPECT_NEAR(bendBend.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }
}

TEST(internal_potentials, bond_torsion_forms_match_RASPA2)
{
  double r_bc = distance(posC, posB);
  double phi = dihedralAngle(posA, posB, posC, posD);
  double cos_phi = std::cos(phi);
  double tol = 1e-8;

  // MM3: (1/2)*(rbc-p3)*[p0*(1+cos(phi))+p1*(1+cos(2phi))+p2*(1+cos(3phi))], p_i in kcal/mol/A. (RASPA2 before
  // 2.1.0 had p0*(rbc-p3)*cos(phi)+..., without the half and the ones, and this test held it to be the right one.)
  {
    BondTorsionPotential bondTorsion({0, 1, 2, 3}, BondTorsionType::MM3, {0.1, 0.2, 0.3, 1.5});
    double temp = r_bc - 1.5;
    double p0 = 0.1 * Units::KCalPerMolToEnergy;
    double p1 = 0.2 * Units::KCalPerMolToEnergy;
    double p2 = 0.3 * Units::KCalPerMolToEnergy;
    double ref = 0.5 * temp *
                 (p0 * (1.0 + cos_phi) + p1 * (1.0 + std::cos(2.0 * phi)) + p2 * (1.0 + std::cos(3.0 * phi)));
    EXPECT_NEAR(bondTorsion.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
    EXPECT_NEAR(std::get<0>(bondTorsion.potentialEnergyGradientStrain(posA, posB, posC, posD)), ref,
                tol * std::abs(ref));

    // the coupling of MM3 itself is the threefold term: nothing in a staggered conformation, whatever the length of
    // the bond, and the whole of p2 (r - p3) in the eclipsed one
    BondTorsionPotential threefold({0, 1, 2, 3}, BondTorsionType::MM3, {0.0, 0.0, 0.3, 1.5});
    const double3 a(1.0, 0.0, 0.0), b(0.0, 0.0, 0.0), c(0.0, 0.0, 1.6);
    EXPECT_NEAR(threefold.calculateEnergy(a, b, c, double3(-1.0, 0.0, 1.6)), 0.0, 1e-12 * p2);
    EXPECT_NEAR(threefold.calculateEnergy(a, b, c, double3(1.0, 0.0, 1.6)), 0.1 * p2, 1e-10 * p2);

    EXPECT_NE(bondTorsion.print().find("p_3=1.5 [A]"), std::string::npos) << bondTorsion.print();
  }
}

TEST(internal_potentials, bend_torsion_forms_match_RASPA2)
{
  // Theta1 is the bend angle A-B-C, Theta2 the bend angle B-C-D, phi the dihedral.
  double3 Dab = posA - posB;
  double r_ab = std::sqrt(double3::dot(Dab, Dab));
  double3 Dbc = (posC - posB).normalized();
  double3 Dcd = posD - posC;
  double r_cd = std::sqrt(double3::dot(Dcd, Dcd));

  double theta1 = std::acos(std::clamp(double3::dot(Dab, Dbc) / r_ab, -1.0, 1.0));
  double theta2 = std::acos(std::clamp(-double3::dot(Dcd, Dbc) / r_cd, -1.0, 1.0));
  double phi = dihedralAngle(posA, posB, posC, posD);
  double cos_phi = std::cos(phi);
  double cos_phi2 = cos_phi * cos_phi;
  double tol = 1e-8;

  // CVFF/CFF cross: p0*(theta1-p1)*(theta2-p2)*cos(phi)
  {
    BendTorsionPotential bendTorsion({0, 1, 2, 3}, BendTorsionType::CVFF, {10000.0, 110.0, 115.0});
    double ref = K2E(10000.0) * (theta1 - 110.0 * DEG2RAD) * (theta2 - 115.0 * DEG2RAD) * cos_phi;
    EXPECT_NEAR(bendTorsion.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }

  // SMOOTHED: S(theta1)*p0*(1+cos(p1*phi-p2))*S(theta2)
  {
    BendTorsionPotential bendTorsion({0, 1, 2, 3}, BendTorsionType::Smoothed, {1000.0, 3.0, 30.0});
    double ref = K2E(1000.0) * (1.0 + std::cos(3.0 * phi - 30.0 * DEG2RAD)) * smoothing(theta1) * smoothing(theta2);
    EXPECT_NEAR(bendTorsion.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }

  // SMOOTHED_THREE_COSINE
  {
    BendTorsionPotential bendTorsion({0, 1, 2, 3}, BendTorsionType::SmoothedThreeCosine, {700.0, -200.0, 300.0});
    double ref = (0.5 * K2E(700.0) * (1.0 + cos_phi) + K2E(-200.0) * (1.0 - cos_phi2) +
                  0.5 * K2E(300.0) * (1.0 - 3.0 * cos_phi + 4.0 * cos_phi * cos_phi2)) *
                 smoothing(theta1) * smoothing(theta2);
    EXPECT_NEAR(bendTorsion.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }

  // NICHOLAS: like SMOOTHED_THREE_COSINE, but smoothed on theta1 only
  {
    BendTorsionPotential bendTorsion({0, 1, 2, 3}, BendTorsionType::Nicholas, {700.0, -200.0, 300.0});
    double ref = (0.5 * K2E(700.0) * (1.0 + cos_phi) + K2E(-200.0) * (1.0 - cos_phi2) +
                  0.5 * K2E(300.0) * (1.0 - 3.0 * cos_phi + 4.0 * cos_phi * cos_phi2)) *
                 smoothing(theta1);
    EXPECT_NEAR(bendTorsion.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }

  // SMOOTHED_CFF
  {
    BendTorsionPotential bendTorsion({0, 1, 2, 3}, BendTorsionType::SmoothedCFF, {700.0, -200.0, 300.0});
    double ref = (K2E(700.0) * (1.0 - std::cos(phi)) + K2E(-200.0) * (1.0 - std::cos(2.0 * phi)) +
                  K2E(300.0) * (1.0 - std::cos(3.0 * phi))) *
                 smoothing(theta1) * smoothing(theta2);
    EXPECT_NEAR(bendTorsion.calculateEnergy(posA, posB, posC, posD), ref, 1e-6 * std::abs(ref));
  }

  // SMOOTHED_CFF2
  {
    BendTorsionPotential bendTorsion({0, 1, 2, 3}, BendTorsionType::SmoothedCFF2, {700.0, -200.0, 300.0});
    double ref = (K2E(700.0) * (1.0 + std::cos(phi)) + K2E(-200.0) * (1.0 + std::cos(2.0 * phi)) +
                  K2E(300.0) * (1.0 + std::cos(3.0 * phi))) *
                 smoothing(theta1) * smoothing(theta2);
    EXPECT_NEAR(bendTorsion.calculateEnergy(posA, posB, posC, posD), ref, 1e-6 * std::abs(ref));
  }

  // SMOOTHED_CFF_BEND_TORSION_CROSS
  {
    BendTorsionPotential bendTorsion({0, 1, 2, 3}, BendTorsionType::SmoothedCFF3, {10000.0, 110.0, 115.0});
    double ref = K2E(10000.0) * (theta1 - 110.0 * DEG2RAD) * (theta2 - 115.0 * DEG2RAD) * cos_phi *
                 smoothing(theta1) * smoothing(theta2);
    EXPECT_NEAR(bendTorsion.calculateEnergy(posA, posB, posC, posD), ref, tol * std::abs(ref));
  }
}

// The HARMONIC_COSINE torsion stores cos(p_1); the status line must report p_1 itself in degrees.
TEST(internal_potentials, harmonic_cosine_torsion_prints_the_reference_angle_in_degrees)
{
  TorsionPotential torsion({0, 1, 2, 3}, TorsionType::HarmonicCosine, {5000.0, 120.0});
  const std::string line = torsion.print();
  EXPECT_NE(line.find("p_0/k_B=5000"), std::string::npos) << line;
  EXPECT_NE(line.find("p_1=120 [degrees]"), std::string::npos) << line;
}

// The MM3 bends store p_0 in internal energy units after the mdyne A/rad^2 -> kcal/mol -> energy conversion of the
// constructor; the status line must undo both factors and report the force constant as it was given.
TEST(internal_potentials, mm3_bends_print_their_force_constant_in_mdyne_per_angstrom)
{
  const std::string bend = BendPotential({0, 1, 2}, BendType::MM3, {0.8, 109.5}).print();
  EXPECT_NE(bend.find("MM3 p_0/k_B=0.8 [mdyne A/rad^2], p_1=109.5 [degrees]\n"), std::string::npos) << bend;
  const std::string inversion = InversionBendPotential({0, 1, 2, 3}, InversionBendType::MM3, {0.05, 0.0}).print();
  EXPECT_NE(inversion.find("MM3 p_0/k_B=0.05 [mdyne A/rad^2], p_1=0 [degrees]\n"), std::string::npos) << inversion;
}

// A linear bend (sin theta = 0) leaves dtheta/dcos undefined. At its own equilibrium of 180 degrees the derivative
// factor was 0 times -inf: NaN in the gradient, the strain derivative and the Hessian of a linear molecule or a
// linear metal-linker angle. Bounded as the bond-bend and bend-bend terms are, the derivatives are finite and zero.
TEST(internal_potentials, linear_bend_at_its_equilibrium_has_finite_derivatives)
{
  const double3 a(0.0, 0.0, 0.0), b(1.5, 0.0, 0.0), c(3.0, 0.0, 0.0);
  auto finite = [](double x)
  { return std::to_string(x).find("nan") == std::string::npos && std::to_string(x).find("inf") == std::string::npos; };
  for (const BendType type : {BendType::Harmonic, BendType::Quartic, BendType::Cosine})
  {
    SCOPED_TRACE(static_cast<int>(type));
    const std::vector<double> parameters =
        type == BendType::Harmonic ? std::vector<double>{62500.0, 180.0}
        : type == BendType::Quartic
            ? std::vector<double>{62500.0, 180.0, 10.0, 5.0}
            : std::vector<double>{100.0, 1.0, 0.0};  // p0 (1 + cos(theta)): its minimum at 180 degrees
    const BendPotential bend({0, 1, 2}, type, parameters);
    const auto [energy, gradient, strain] = bend.potentialEnergyGradientStrain(a, b, c);
    EXPECT_TRUE(finite(energy));
    EXPECT_NEAR(energy, 0.0, 1e-12);
    for (const double3& g : gradient)
    {
      EXPECT_TRUE(finite(g.x) && finite(g.y) && finite(g.z)) << g.x << " " << g.y << " " << g.z;
      EXPECT_NEAR(g.length(), 0.0, 1e-9);
    }
    EXPECT_TRUE(finite(strain.ax) && finite(strain.by) && finite(strain.cz) && finite(strain.bx));

    const auto [energyH, gradientH, strainH, geometry] =
        Potentials::Internal::bendPotentialEnergyGradientHessianStrain(type, bend.parameters, a, b, c);
    EXPECT_TRUE(finite(energyH));
    for (const double3& g : gradientH) EXPECT_TRUE(finite(g.x) && finite(g.y) && finite(g.z));
    EXPECT_TRUE(finite(strainH.ax) && finite(strainH.by) && finite(strainH.cz) && finite(strainH.bx));
  }

  // bent by a millionth of a radian: finite derivatives that stay close to the linear limit
  const double3 cTilted(3.0, 1.5e-6, 0.0);
  const BendPotential harmonic({0, 1, 2}, BendType::Harmonic, {62500.0, 180.0});
  const auto [energyNear, gradientNear, strainNear] = harmonic.potentialEnergyGradientStrain(a, b, cTilted);
  EXPECT_TRUE(finite(energyNear) && finite(gradientNear[0].y) && finite(gradientNear[2].y));
  EXPECT_LT(gradientNear[2].length(), 1.0);
}

// The dihedral angle follows the IUPAC sign convention of AMBER, CHARMM and LAMMPS: positive when, looking from B to
// C, A turns clockwise onto D. The geometry below has an IUPAC dihedral of +60 degrees; the phase-dependent forms
// reach their minimum (harmonic) and maximum (CVFF) there, and not at -60 degrees as with the opposite sign.
TEST(internal_potentials, torsion_angle_follows_the_iupac_sign_convention)
{
  const double angle = 60.0 * std::numbers::pi / 180.0;
  const double3 A(1.0, 0.0, 0.0);
  const double3 B(0.0, 0.0, 0.0);
  const double3 C(0.0, 0.0, 1.5);
  const double3 D(std::cos(angle), std::sin(angle), 1.5);
  const double3 mirroredD(std::cos(angle), -std::sin(angle), 1.5);

  const TorsionPotential harmonic({0, 1, 2, 3}, TorsionType::Harmonic, {1000.0, 60.0});
  EXPECT_NEAR(harmonic.calculateEnergy(A, B, C, D), 0.0, 1e-9);
  EXPECT_GT(harmonic.calculateEnergy(A, B, C, mirroredD), 1.0);
  EXPECT_NEAR(std::get<0>(harmonic.potentialEnergyGradientStrain(A, B, C, D)), 0.0, 1e-9);

  const TorsionPotential cvff({0, 1, 2, 3}, TorsionType::CVFF, {100.0, 1.0, 60.0});
  const double top = cvff.calculateEnergy(A, B, C, D);
  EXPECT_GT(top, cvff.calculateEnergy(A, B, C, mirroredD));
  EXPECT_NEAR(std::get<0>(cvff.potentialEnergyGradientStrain(A, B, C, D)), top, 1e-9 * std::abs(top));
}

// The modified TraPPE torsion without a phase is the TraPPE torsion: the constant 2 p2 of p2 (1 - cos 2 phi) was
// missing, which shifted every energy by -2 p2.
TEST(internal_potentials, modified_trappe_without_a_phase_equals_trappe)
{
  const double3 A(1.2, 0.3, -0.1), B(0.0, 0.0, 0.0), C(0.0, 0.0, 1.5), D(-0.7, 1.1, 1.9);
  const TorsionPotential trappe({0, 1, 2, 3}, TorsionType::TraPPE, {12.0, 355.03, -68.19, 791.32});
  const TorsionPotential modified({0, 1, 2, 3}, TorsionType::ModifiedTraPPE, {12.0, 355.03, -68.19, 791.32, 0.0});
  const double expected = trappe.calculateEnergy(A, B, C, D);
  EXPECT_NEAR(modified.calculateEnergy(A, B, C, D), expected, 1e-9 * std::abs(expected));
  EXPECT_NEAR(std::get<0>(modified.potentialEnergyGradientStrain(A, B, C, D)), expected, 1e-9 * std::abs(expected));
}


// A bend whose minimum is the linear geometry has a limit for dU/dcos(theta) there, which is U''(180 degrees), and
// that limit is the whole of its Hessian on the line. It came out nought (nought times the bounded 1/sin), so a
// linear molecule had no bending curvature.
TEST(internal_potentials, a_linear_bend_at_its_minimum_keeps_its_curvature)
{
  const double3 b(1.5, 0.0, 0.0), c(3.0, 0.0, 0.0);
  for (const double lift : {0.0, 1.0e-9, 1.0e-6})
  {
    SCOPED_TRACE(lift);
    const double3 a(0.0, lift, 0.0);
    {
      const BendPotential bend({0, 1, 2}, BendType::Harmonic, {62500.0, 180.0});
      const auto [energy, gradient, strain, geometry] =
          Potentials::Internal::bendPotentialEnergyGradientHessianStrain(BendType::Harmonic, bend.parameters, a, b, c);
      EXPECT_NEAR(geometry.DF, bend.parameters[0], 1.0e-6 * bend.parameters[0]);
      EXPECT_NEAR(geometry.DDF, bend.parameters[0] / 3.0, 1.0e-5 * bend.parameters[0]);
    }
    {
      // p0 (1 + cos(theta)): linear in the cosine, so dU/dcos is p0 and the second derivative nought
      const BendPotential bend({0, 1, 2}, BendType::Cosine, {100.0, 1.0, 0.0});
      const auto [energy, gradient, strain, geometry] =
          Potentials::Internal::bendPotentialEnergyGradientHessianStrain(BendType::Cosine, bend.parameters, a, b, c);
      EXPECT_NEAR(geometry.DF, bend.parameters[0], 1.0e-6 * bend.parameters[0]);
      EXPECT_NEAR(geometry.DDF, 0.0, 1.0e-5 * bend.parameters[0]);
    }
  }

  // and the gradient just off the line is U'(theta) and not a step of the arc cosine: k delta / r_ab
  const BendPotential bend({0, 1, 2}, BendType::Harmonic, {62500.0, 180.0});
  const double lift = 1.0e-9;
  const auto [energy, gradient, strain] = bend.potentialEnergyGradientStrain(double3(0.0, lift, 0.0), b, c);
  // delta = lift / 1.5, and dU/dy of A = k delta / 1.5
  EXPECT_NEAR(gradient[0].y, bend.parameters[0] * lift / (1.5 * 1.5), 1.0e-6 * bend.parameters[0] * lift);
}

// The smoothed bend-torsion is written in phi. With a phase that is no multiple of 180 degrees its slope in phi
// is not nought at a planar dihedral, and the gradient is that slope times the gradient of phi; taken through
// cos(phi), whose gradient vanishes there, it came out nought.
TEST(internal_potentials, the_smoothed_bend_torsion_has_its_gradient_at_a_planar_dihedral)
{
  const BendTorsionPotential term({0, 1, 2, 3}, BendTorsionType::Smoothed, {1000.0, 1.0, 90.0});
  const std::array<double3, 4> planar{double3(1.0, 1.0, 0.0), double3(0.0, 0.0, 0.0), double3(1.5, 0.0, 0.0),
                                      double3(0.5, -1.0, 0.0)};
  const auto [energy, gradient, strain] = term.potentialEnergyGradientStrain(planar[0], planar[1], planar[2], planar[3]);

  const double step = 1.0e-5;
  double largest = 0.0;
  for (std::size_t atom = 0; atom < 4; ++atom)
  {
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
      std::array<double3, 4> forward = planar;
      std::array<double3, 4> backward = planar;
      (&forward[atom].x)[axis] += step;
      (&backward[atom].x)[axis] -= step;
      const double reference = (term.calculateEnergy(forward[0], forward[1], forward[2], forward[3]) -
                                term.calculateEnergy(backward[0], backward[1], backward[2], backward[3])) /
                               (2.0 * step);
      largest = std::max(largest, std::abs(reference));
      EXPECT_NEAR((&gradient[atom].x)[axis], reference, 1.0e-6 * term.parameters[0]) << atom << ", " << axis;
    }
  }
  EXPECT_GT(largest, 0.1 * term.parameters[0]);  // the slope is there to be found
}

// The out-of-plane angle of an inversion bend near a planar centre is as small as the lift out of the plane, and the
// gradient of a harmonic form about the plane is in proportion to it. Taken from the arc cosine the angle came in
// steps of 1.5e-8 rad, and the gradient was nought for a lift of 1e-8.
TEST(internal_potentials, the_inversion_bend_gradient_follows_a_small_lift_out_of_the_plane)
{
  const InversionBendPotential term({0, 1, 2, 3}, InversionBendType::Harmonic, {60000.0, 0.0});
  const double3 b(0.0, 0.0, 0.0), c(1.54, 0.0, 0.0), d(-0.6, -1.2, 0.0);
  const auto liftGradient = [&](double lift)
  {
    const auto [energy, gradient, strain] = term.potentialEnergyGradientStrain(double3(-0.5, 1.4, lift), b, c, d);
    return gradient[0].z;
  };
  const double reference = liftGradient(1.0e-5);
  ASSERT_GT(std::abs(reference), 0.0);
  EXPECT_NEAR(liftGradient(1.0e-8) / reference, 1.0e-3, 1.0e-7);
  EXPECT_NEAR(liftGradient(1.0e-10) / reference, 1.0e-5, 1.0e-9);
}

// An inversion angle of 90 degrees (A on the normal of the plane B-C-D): |r_AB|^2 - e^2 / c is zero there and comes
// out a roundoff either side. The energy took its root unclamped (NaN, which the clamp of cos(chi) after it does not
// catch) and the gradient divided by the root of it; chi has a cusp there, and the gradient is taken as zero.
TEST(internal_potentials, inversion_bend_at_ninety_degrees_is_finite)
{
  std::size_t trials = 0;
  for (std::size_t k = 0; k < 400; ++k)
  {
    const double phase = 0.0137 * static_cast<double>(k);
    const double3 B(0.3 * std::sin(3.1 * phase), -0.7 + 0.2 * std::cos(phase), 1.1 * std::sin(phase));
    const double3 C = B + double3(1.0 + 0.3 * std::cos(2.0 * phase), 0.2 * std::sin(5.0 * phase), 0.4 * phase);
    const double3 D = B + double3(0.1 * std::sin(phase), 1.3 + 0.2 * std::cos(7.0 * phase), -0.3 * std::cos(phase));
    const double3 normal = double3::normalize(double3::cross(C - B, D - B));
    const double3 A = B + (1.0 + 0.37 * std::sin(11.0 * phase)) * normal;
    for (const InversionBendType type : {InversionBendType::Harmonic, InversionBendType::HarmonicCosine,
                                         InversionBendType::Planar, InversionBendType::MM3})
    {
      const std::vector<double> parameters =
          type == InversionBendType::Planar ? std::vector<double>{30000.0} : std::vector<double>{30000.0, 10.0};
      const InversionBendPotential inversion({0, 1, 2, 3}, type, parameters);
      EXPECT_EQ(std::to_string(inversion.calculateEnergy(A, B, C, D)).find("nan"), std::string::npos) << k;
      const auto [energy, gradient, strain] = inversion.potentialEnergyGradientStrain(A, B, C, D);
      EXPECT_EQ(std::to_string(energy).find("nan"), std::string::npos) << k;
      for (const double3& g : gradient)
      {
        for (const double value : {g.x, g.y, g.z})
        {
          EXPECT_EQ(std::to_string(value).find("nan"), std::string::npos) << k;
          EXPECT_EQ(std::to_string(value).find("inf"), std::string::npos) << k;
        }
      }
      ++trials;
    }
  }
  EXPECT_EQ(trials, 1600uz);
}

// An attractive bend far deeper than seven hundred kT: the Boltzmann factor at its minimum is beyond a double. The
// rejection sampler had an infinite envelope (every finite proposal rejected, inf/inf accepted) and the cone
// normalization was the logarithm of infinity. Cosine p_0 (1 + cos theta) with p_0 < 0 has its minimum at theta = 0;
// with a = -beta p_0 the cone integral is 2 pi (exp(2a) - 1) / a and the angle is Rayleigh with sigma = 1/sqrt(a).
TEST(internal_potentials, deep_attractive_bend_samples_and_normalizes_without_overflow)
{
  const double temperature = 300.0;
  const double beta = 1.0 / (temperature * Units::KelvinToEnergy);
  const BendPotential bend({0, 1, 2}, BendType::Cosine, {-300000.0, 1.0, 0.0});
  const double a = 300000.0 / temperature;  // 1000: exp(2a) overflows a double

  const double logNormalization = bend.logBoltzmannConeNormalization(beta);
  const double expected = std::log(2.0 * std::numbers::pi) + 2.0 * a - std::log(a);
  EXPECT_EQ(std::to_string(logNormalization).find("n"), std::string::npos);  // neither nan nor inf
  EXPECT_NEAR(logNormalization, expected, 1e-3);

  RandomNumber random(29);
  double sum = 0.0;
  constexpr std::size_t numberOfSamples = 2000;
  for (std::size_t i = 0; i != numberOfSamples; ++i)
  {
    const double theta = bend.generateBendAngle(random, beta);
    ASSERT_EQ(std::to_string(theta).find("n"), std::string::npos) << i;
    ASSERT_GE(theta, 0.0) << i;
    ASSERT_LE(theta, std::numbers::pi) << i;
    sum += theta;
  }
  const double sigma = 1.0 / std::sqrt(a);
  EXPECT_NEAR(sum / static_cast<double>(numberOfSamples), sigma * std::sqrt(0.5 * std::numbers::pi), 0.1 * sigma);
}
