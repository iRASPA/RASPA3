#include <gtest/gtest.h>

#include "irmof_fixtures.hpp"

import std;

import atom;
import atom_dynamics;
import int3;
import bend_potential;
import bond_potential;
import bond_bend_potential;
import component;
import connectivity_table;
import double3;
import forcefield;
import framework;
import inversion_bend_potential;
import json;
import lammps_io;
import lammps_reader;
import lammps_styles;
import lammps_topology;
import molecule;
import simd_quatd;
import mc_moves_move_types;
import mc_moves_probabilities;
import simulationbox;
import system;
import torsion_potential;
import units;
import vdwparameters;
import intra_molecular_potentials;
import van_der_waals_potential;
import coulomb_potential;
import polymer_links;
import reactive_group;
import polymer_reactions;

// Every LAMMPS functional form is re-implemented here, straight from the LAMMPS documentation, and evaluated
// on random geometries against RASPA's own calculateEnergy of the term that was mapped onto it.

namespace
{
constexpr double kDegrees = std::numbers::pi / 180.0;

std::vector<double> numbers(std::string_view text)
{
  std::vector<double> values;
  std::istringstream stream{std::string(text)};
  std::string word;
  while (stream >> word)
  {
    try
    {
      values.push_back(std::stod(word));
    }
    catch (...)
    {
    }
  }
  return values;
}

double kcal(double internalEnergy) { return internalEnergy * Units::EnergyToKCalPerMol; }

struct Geometry
{
  double3 a, b, c, d;
};

Geometry randomGeometry(std::mt19937 &rng)
{
  std::uniform_real_distribution<double> unit(-1.0, 1.0);
  auto point = [&] { return double3(unit(rng), unit(rng), unit(rng)); };
  // chain-like: keep consecutive atoms 1.2 - 1.8 apart so all angles are well defined
  double3 a = point();
  auto next = [&](const double3 &from)
  {
    double3 direction = point();
    direction = direction / std::sqrt(double3::dot(direction, direction));
    return from + direction * (1.2 + 0.6 * (unit(rng) + 1.0) * 0.5);
  };
  double3 b = next(a), c = next(b), d = next(c);
  return {a, b, c, d};
}

double distance(const double3 &a, const double3 &b)
{
  double3 r = a - b;
  return std::sqrt(double3::dot(r, r));
}

double angle(const double3 &a, const double3 &b, const double3 &c)
{
  double3 u = a - b, v = c - b;
  return std::acos(std::clamp(double3::dot(u, v) / std::sqrt(double3::dot(u, u) * double3::dot(v, v)), -1.0, 1.0));
}

// LAMMPS dihedral: angle between planes ABC and BCD, trans = 180 degrees
double dihedral(const double3 &a, const double3 &b, const double3 &c, const double3 &d)
{
  double3 b1 = b - a, b2 = c - b, b3 = d - c;
  double3 n1 = double3::cross(b1, b2), n2 = double3::cross(b2, b3);
  double3 m = double3::cross(n1, b2 / std::sqrt(double3::dot(b2, b2)));
  double x = double3::dot(n1, n2), y = double3::dot(m, n2);
  return std::atan2(y, x);
}

// LAMMPS improper umbrella: omega is the angle between the I-L axis and the I-J-K plane
double umbrellaAngle(const double3 &i, const double3 &j, const double3 &k, const double3 &l)
{
  double3 axis = l - i;
  double3 normal = double3::cross(j - i, k - i);
  double s = double3::dot(axis, normal) / std::sqrt(double3::dot(axis, axis) * double3::dot(normal, normal));
  return std::asin(std::clamp(s, -1.0, 1.0));
}

double lammpsBond(std::string_view style, std::span<const double> c, double r)
{
  if (style == "harmonic") return c[0] * (r - c[1]) * (r - c[1]);
  if (style == "class2")
  {
    double dr = r - c[0];
    return c[1] * dr * dr + c[2] * dr * dr * dr + c[3] * dr * dr * dr * dr;
  }
  if (style == "morse") return c[0] * std::pow(1.0 - std::exp(-c[1] * (r - c[2])), 2.0);
  if (style == "zero") return 0.0;
  throw std::runtime_error(std::format("no evaluator for bond style {}", style));
}

double lammpsAngle(std::string_view style, std::span<const double> c, double theta)
{
  if (style == "harmonic") return c[0] * std::pow(theta - c[1] * kDegrees, 2.0);
  if (style == "cosine/squared") return c[0] * std::pow(std::cos(theta) - std::cos(c[1] * kDegrees), 2.0);
  if (style == "quartic")
  {
    double dt = theta - c[0] * kDegrees;
    return c[1] * dt * dt + c[2] * dt * dt * dt + c[3] * dt * dt * dt * dt;
  }
  if (style == "charmm") return c[0] * std::pow(theta - c[1] * kDegrees, 2.0);  // plus K_ub (r13 - r_ub)^2, tested separately
  if (style == "zero") return 0.0;
  throw std::runtime_error(std::format("no evaluator for angle style {}", style));
}

double lammpsDihedral(std::string_view style, std::span<const double> c, double phi)
{
  if (style == "nharmonic")
  {
    std::size_t n = static_cast<std::size_t>(std::lround(c[0]));
    double energy = 0.0, power = 1.0;
    for (std::size_t i = 0; i < n; ++i)
    {
      energy += c[1 + i] * power;
      power *= std::cos(phi);
    }
    return energy;
  }
  if (style == "quadratic")
  {
    double dphi = phi - c[1] * kDegrees;
    // periodic image of the difference, as RASPA's harmonic torsion does
    dphi = std::remainder(dphi, 2.0 * std::numbers::pi);
    return c[0] * dphi * dphi;
  }
  if (style == "charmm") return c[0] * (1.0 + std::cos(c[1] * phi - c[2] * kDegrees));
  if (style == "zero") return 0.0;
  throw std::runtime_error(std::format("no evaluator for dihedral style {}", style));
}

double lammpsUmbrella(std::span<const double> c, double omega)
{
  double omega0 = c[1] * kDegrees;
  if (std::abs(omega0) < 1e-12) return c[0] * (1.0 - std::cos(omega));
  return 0.5 * c[0] / std::pow(std::sin(omega0), 2.0) * std::pow(std::cos(omega) - std::cos(omega0), 2.0);
}

ForceField chainForceField()
{
  return ForceField({{"C", false, 12.0, 0.0, 0.0, 6, true}, {"O", false, 16.0, -0.4, 0.0, 8, true}},
                    {{120.0, 3.4}, {80.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, false,
                    false, true);
}

class TemporaryDirectory
{
 public:
  TemporaryDirectory()
  {
    static std::size_t counter{};
    path = std::filesystem::temp_directory_path() /
           std::format("raspa3-lammps-test-{}-{}", std::random_device{}(), counter++);
    std::filesystem::create_directories(path);
  }
  ~TemporaryDirectory()
  {
    std::error_code ignored;
    std::filesystem::remove_all(path, ignored);
  }
  std::filesystem::path path;
};

Component readComponent(const ForceField &forceField, const nlohmann::json &definition, const std::string &name)
{
  TemporaryDirectory directory;
  std::filesystem::path file = directory.path / (name + ".json");
  {
    std::ofstream stream(file);
    stream << definition.dump(2);
  }
  std::filesystem::path stem = file;
  stem.replace_extension();
  return Component(Component::Type::Adsorbate, 0, forceField, name, stem.string(), 5, 21);
}

nlohmann::json chainDefinition()
{
  return nlohmann::json::parse(R"({
    "CriticalTemperature": 500.0, "CriticalPressure": 4.0e6, "AcentricFactor": 0.3,
    "PseudoAtoms": [
      ["C", [0.0, 0.0, 0.0]], ["C", [1.5, 0.0, 0.0]], ["O", [2.2, 1.2, 0.0]], ["C", [3.7, 1.2, 0.0]], ["C", [4.4, 2.4, 0.3]]
    ],
    "Connectivity": [[0, 1], [1, 2], [2, 3], [3, 4]],
    "Intra14ChargeChargeScalingValue": 0.5,
    "Bonds": [
      [[0, 1], "HARMONIC", [301931.64, 1.54]],
      [[1, 2], "HARMONIC", [250000.0, 1.41]],
      [[2, 3], "HARMONIC", [250000.0, 1.41]],
      [[3, 4], "HARMONIC", [301931.64, 1.54]]
    ],
    "Bends": [
      [[0, 1, 2], "HARMONIC", [62500.0, 112.0]],
      [[1, 2, 3], "HARMONIC", [60400.0, 112.0]],
      [[2, 3, 4], "HARMONIC", [62500.0, 112.0]]
    ],
    "Torsions": [
      [[0, 1, 2, 3], "TRAPPE_EXTENDED", [1078.16, 355.03, 68.19, 791.32, 0.0]],
      [[1, 2, 3, 4], "TRAPPE", [0.0, 355.03, -68.19, 791.32]]
    ]
  })");
}
}  // namespace

// ---------------------------------------------------------------------------------------------------
// Functional forms
// ---------------------------------------------------------------------------------------------------

TEST(lammps_export, bond_styles_match_raspa_energies)
{
  std::mt19937 rng(7);
  struct Case
  {
    BondType type;
    std::vector<double> parameters;
    std::string expectedStyle;
  };
  std::vector<Case> cases{{BondType::Harmonic, {300000.0, 1.52}, "harmonic"},
                          {BondType::Quartic, {300000.0, 1.52, -8000.0, 2000.0}, "class2"},
                          {BondType::CFF_Quartic, {300000.0, 1.52, -8000.0, 2000.0}, "class2"}};
  for (const Case &testCase : cases)
  {
    BondPotential bond({0, 1}, testCase.type, testCase.parameters);
    LAMMPS::Term term = LAMMPS::bondTerm(bond);
    ASSERT_EQ(term.style, testCase.expectedStyle);
    EXPECT_TRUE(term.exact);
    std::vector<double> c = numbers(term.coefficients);
    for (int sample = 0; sample < 20; ++sample)
    {
      Geometry g = randomGeometry(rng);
      double expected = kcal(bond.calculateEnergy(g.a, g.b));
      double actual = lammpsBond(term.style, c, distance(g.a, g.b));
      EXPECT_NEAR(actual, expected, 1e-6 * std::max(1.0, std::abs(expected))) << term.style << " " << term.coefficients;
    }
  }
}

TEST(lammps_export, bend_styles_match_raspa_energies)
{
  std::mt19937 rng(11);
  struct Case
  {
    BendType type;
    std::vector<double> parameters;
    std::string expectedStyle;
  };
  std::vector<Case> cases{{BendType::Harmonic, {62500.0, 114.0}, "harmonic"},
                          {BendType::HarmonicCosine, {40000.0, 109.5}, "cosine/squared"},
                          {BendType::Quartic, {62500.0, 114.0, -3000.0, 500.0}, "quartic"},
                          {BendType::CFF_Quartic, {62500.0, 114.0, -3000.0, 500.0}, "quartic"}};
  for (const Case &testCase : cases)
  {
    BendPotential bend({0, 1, 2}, testCase.type, testCase.parameters);
    LAMMPS::Term term = LAMMPS::bendTerm(bend);
    ASSERT_EQ(term.style, testCase.expectedStyle);
    EXPECT_TRUE(term.exact);
    std::vector<double> c = numbers(term.coefficients);
    for (int sample = 0; sample < 20; ++sample)
    {
      Geometry g = randomGeometry(rng);
      double expected = kcal(bend.calculateEnergy(g.a, g.b, g.c, std::nullopt));
      double actual = lammpsAngle(term.style, c, angle(g.a, g.b, g.c));
      EXPECT_NEAR(actual, expected, 1e-6 * std::max(1.0, std::abs(expected))) << term.style << " " << term.coefficients;
    }
  }
}

TEST(lammps_export, torsion_styles_match_raspa_energies)
{
  std::mt19937 rng(13);
  struct Case
  {
    TorsionType type;
    std::vector<double> parameters;
    std::string expectedStyle;
  };
  std::vector<Case> cases{
      {TorsionType::TraPPE_Extended, {1078.16, 355.03, 68.19, 791.32, -51.27}, "nharmonic"},
      {TorsionType::TraPPE, {0.0, 355.03, -68.19, 791.32}, "nharmonic"},
      {TorsionType::RyckaertBellemans, {1116.0, 1462.0, -1578.0, -368.0, 3156.0, -3788.0}, "nharmonic"},
      {TorsionType::OPLS, {0.0, 355.03, -68.19, 791.32}, "nharmonic"},
      {TorsionType::FourierSeries, {100.0, 200.0, 300.0, 400.0, 500.0, 600.0}, "nharmonic"},
      {TorsionType::HarmonicCosine, {5000.0, 60.0}, "nharmonic"},
      {TorsionType::ThreeCosine, {100.0, 200.0, 300.0}, "nharmonic"},
      {TorsionType::CVFF, {800.0, 3.0, 0.0}, "charmm"},
      {TorsionType::CVFF, {800.0, 2.0, 180.0}, "charmm"},
      {TorsionType::Harmonic, {5000.0, 180.0}, "quadratic"},
      {TorsionType::Polynomial, {10.0, 20.0, 30.0, 40.0, 50.0, 60.0}, "nharmonic"},
  };
  for (const Case &testCase : cases)
  {
    TorsionPotential torsion({0, 1, 2, 3}, testCase.type, testCase.parameters);
    LAMMPS::Term term = LAMMPS::torsionTerm(torsion);
    ASSERT_EQ(term.style, testCase.expectedStyle) << std::to_underlying(testCase.type);
    EXPECT_TRUE(term.exact) << term.note;
    std::vector<double> c = numbers(term.coefficients);
    for (int sample = 0; sample < 30; ++sample)
    {
      Geometry g = randomGeometry(rng);
      double expected = kcal(torsion.calculateEnergy(g.a, g.b, g.c, g.d));
      double actual = lammpsDihedral(term.style, c, dihedral(g.a, g.b, g.c, g.d));
      EXPECT_NEAR(actual, expected, 1e-6 * std::max(1.0, std::abs(expected)))
          << std::to_underlying(testCase.type) << ": " << term.style << " " << term.coefficients;
    }
  }
}

TEST(lammps_export, inversion_bends_map_onto_improper_umbrella)
{
  std::mt19937 rng(17);
  struct Case
  {
    InversionBendType type;
    std::vector<double> parameters;
  };
  std::vector<Case> cases{{InversionBendType::Planar, {2000.0}}, {InversionBendType::HarmonicCosine, {3000.0, 30.0}}};
  for (const Case &testCase : cases)
  {
    InversionBendPotential inversion({0, 1, 2, 3}, testCase.type, testCase.parameters);
    LAMMPS::Term term = LAMMPS::inversionBendTerm(inversion);
    ASSERT_EQ(term.style, "umbrella");
    EXPECT_TRUE(term.exact);
    std::vector<double> c = numbers(term.coefficients);
    for (int sample = 0; sample < 30; ++sample)
    {
      Geometry g = randomGeometry(rng);
      std::array<double3, 4> raspaOrder{g.a, g.b, g.c, g.d};
      double expected = kcal(inversion.calculateEnergy(g.a, g.b, g.c, g.d));
      // LAMMPS I J K L = RASPA identifiers permuted by term.atomOrder
      double omega = umbrellaAngle(raspaOrder[term.atomOrder[0]], raspaOrder[term.atomOrder[1]],
                                   raspaOrder[term.atomOrder[2]], raspaOrder[term.atomOrder[3]]);
      double actual = lammpsUmbrella(c, omega);
      EXPECT_NEAR(actual, expected, 1e-6 * std::max(1.0, std::abs(expected))) << term.coefficients;
    }
  }
}

TEST(lammps_export, polynomial_torsion_equals_cosine_series_and_gradient)
{
  std::mt19937 rng(19);
  TorsionPotential trappe({0, 1, 2, 3}, TorsionType::TraPPE_Extended, {1078.16, 355.03, 68.19, 791.32, -51.27});
  std::optional<std::vector<double>> fourier = LAMMPS::torsionFourierCoefficients(trappe);
  ASSERT_TRUE(fourier.has_value());
  std::vector<double> polynomial = LAMMPS::chebyshevToPolynomial(*fourier);
  ASSERT_EQ(polynomial.size(), 5u);
  for (double &value : polynomial) value *= Units::EnergyToKelvin;
  TorsionPotential poly({0, 1, 2, 3}, TorsionType::Polynomial, polynomial);

  for (int sample = 0; sample < 30; ++sample)
  {
    Geometry g = randomGeometry(rng);
    EXPECT_NEAR(poly.calculateEnergy(g.a, g.b, g.c, g.d), trappe.calculateEnergy(g.a, g.b, g.c, g.d), 1e-9);

    auto [energy, gradient, strain] = poly.potentialEnergyGradientStrain(g.a, g.b, g.c, g.d);
    EXPECT_NEAR(energy, trappe.calculateEnergy(g.a, g.b, g.c, g.d), 1e-9);
    // finite-difference check of the gradient of atom A and D
    const double h = 1e-5;
    for (std::size_t k = 0; k < 3; ++k)
    {
      double3 plus = g.a, minus = g.a;
      plus[k] += h;
      minus[k] -= h;
      double numerical = (poly.calculateEnergy(plus, g.b, g.c, g.d) - poly.calculateEnergy(minus, g.b, g.c, g.d)) / (2.0 * h);
      EXPECT_NEAR(gradient[0][k], numerical, 1e-5 * std::max(1.0, std::abs(numerical)));
      double3 dplus = g.d, dminus = g.d;
      dplus[k] += h;
      dminus[k] -= h;
      numerical = (poly.calculateEnergy(g.a, g.b, g.c, dplus) - poly.calculateEnergy(g.a, g.b, g.c, dminus)) / (2.0 * h);
      EXPECT_NEAR(gradient[3][k], numerical, 1e-5 * std::max(1.0, std::abs(numerical)));
    }
  }
}

TEST(lammps_export, pair_lennard_jones_round_trip)
{
  ForceField forceField = chainForceField();
  LAMMPS::PairTerm term = LAMMPS::pairTerm(forceField, 0, 1);
  EXPECT_EQ(term.style, "lj/cut");
  EXPECT_TRUE(term.exact);
  std::vector<double> c = numbers(term.coefficients);
  ASSERT_EQ(c.size(), 2u);
  // Lorentz-Berthelot: epsilon = sqrt(120 * 80) K, sigma = 3.2
  EXPECT_NEAR(c[0], std::sqrt(120.0 * 80.0) * Units::KelvinToEnergy * Units::EnergyToKCalPerMol, 1e-9);
  EXPECT_NEAR(c[1], 3.2, 1e-12);

  std::optional<std::array<double, 2>> back = LAMMPS::lennardJonesFromLammps("lj/cut", c);
  ASSERT_TRUE(back.has_value());
  EXPECT_NEAR((*back)[0], std::sqrt(120.0 * 80.0), 1e-6);
  EXPECT_NEAR((*back)[1], 3.2, 1e-12);
}

TEST(lammps_export, reader_inverses_recover_raspa_parameters)
{
  BondPotential bond({0, 1}, BondType::Harmonic, {301931.64, 1.54});
  LAMMPS::Term bondTerm = LAMMPS::bondTerm(bond);
  std::optional<LAMMPS::RaspaTerm> bondBack = LAMMPS::bondFromLammps(bondTerm.style, numbers(bondTerm.coefficients));
  ASSERT_TRUE(bondBack.has_value());
  EXPECT_EQ(bondBack->type, "HARMONIC");
  EXPECT_NEAR(bondBack->parameters[0], 301931.64, 1e-3);
  EXPECT_NEAR(bondBack->parameters[1], 1.54, 1e-9);

  BendPotential bend({0, 1, 2}, BendType::Harmonic, {62500.0, 114.0});
  LAMMPS::Term bendTerm = LAMMPS::bendTerm(bend);
  std::optional<LAMMPS::RaspaTerm> bendBack = LAMMPS::bendFromLammps(bendTerm.style, numbers(bendTerm.coefficients));
  ASSERT_TRUE(bendBack.has_value());
  EXPECT_EQ(bendBack->type, "HARMONIC");
  EXPECT_NEAR(bendBack->parameters[0], 62500.0, 1e-3);
  EXPECT_NEAR(bendBack->parameters[1], 114.0, 1e-9);

  std::mt19937 rng(23);
  TorsionPotential torsion({0, 1, 2, 3}, TorsionType::TraPPE_Extended, {1078.16, 355.03, 68.19, 791.32, -51.27});
  LAMMPS::Term torsionTerm = LAMMPS::torsionTerm(torsion);
  std::optional<LAMMPS::RaspaTerm> torsionBack =
      LAMMPS::torsionFromLammps(torsionTerm.style, numbers(torsionTerm.coefficients));
  ASSERT_TRUE(torsionBack.has_value());
  EXPECT_EQ(torsionBack->type, "POLYNOMIAL");
  TorsionPotential recovered({0, 1, 2, 3}, TorsionType::Polynomial, torsionBack->parameters);
  for (int sample = 0; sample < 20; ++sample)
  {
    Geometry g = randomGeometry(rng);
    EXPECT_NEAR(recovered.calculateEnergy(g.a, g.b, g.c, g.d), torsion.calculateEnergy(g.a, g.b, g.c, g.d), 1e-6);
  }

  // the authors' custom 'trappe' style stores (1/2) K_n
  std::optional<LAMMPS::RaspaTerm> trappe = LAMMPS::torsionFromLammps("trappe", std::array{4.0, 2.0, 0.0, 0.0, 0.0});
  ASSERT_TRUE(trappe.has_value());
  EXPECT_EQ(trappe->type, "TRAPPE_EXTENDED");
  EXPECT_NEAR(trappe->parameters[0], 2.0 * Units::KCalPerMolToEnergy * Units::EnergyToKelvin, 1e-6);
  EXPECT_NEAR(trappe->parameters[1], 1.0 * Units::KCalPerMolToEnergy * Units::EnergyToKelvin, 1e-6);
}

// The LAMMPS atom id is the persistent tag plus one: an atom keeps its id across frames whatever is deleted or
// inserted around it, and the bonded terms name the atoms by those ids.
TEST(lammps_export, atom_ids_are_the_persistent_tags)
{
  ForceField forceField = chainForceField();
  Component chain = readComponent(forceField, chainDefinition(), "chain");
  const SimulationBox box(20.0, 20.0, 20.0);
  System system(forceField, box, false, 300.0, 1e5, 1.0, {}, {chain}, {}, {3}, 5);
  ASSERT_EQ(system.atomData.size(), 15u);

  auto expectIdsAreTags = [&](const LAMMPS::Topology& topology)
  {
    ASSERT_EQ(topology.atoms.size(), system.atomData.size());
    for (std::size_t i = 0; i < topology.atoms.size(); ++i)
    {
      EXPECT_EQ(topology.atoms[i].id, static_cast<std::size_t>(system.atomTags[i]) + 1) << "atom " << i;
    }
    // every bonded term names exported atoms
    std::set<std::size_t> ids{};
    for (const LAMMPS::AtomEntry& atom : topology.atoms) ids.insert(atom.id);
    for (const LAMMPS::BondedEntry& bond : topology.bondList)
    {
      EXPECT_TRUE(ids.contains(bond.atoms[0]) && ids.contains(bond.atoms[1]));
    }
  };

  // the first molecule leaves: the others keep their ids (6..15), the first bond is between 6 and 7
  system.deleteMolecule(0, 0, system.spanOfMolecule(0, 0));
  const LAMMPS::Topology afterDeletion = LAMMPS::buildTopology(
      system.components, system.atomData, system.atomTags, system.atomDynamics, system.moleculeData,
      system.simulationBox, system.forceField, system.numberOfIntegerMoleculesPerComponent, system.framework);
  expectIdsAreTags(afterDeletion);
  EXPECT_EQ(afterDeletion.atoms.front().id, 6u);
  EXPECT_EQ(afterDeletion.atoms.back().id, 15u);
  ASSERT_FALSE(afterDeletion.bondList.empty());
  EXPECT_EQ(afterDeletion.bondList.front().atoms[0], 6u);
  EXPECT_EQ(afterDeletion.bondList.front().atoms[1], 7u);

  // a new molecule takes the freed tags: it is last in storage but has the ids 1..5
  std::vector<Atom> atoms(system.spanOfMolecule(0, 0).begin(), system.spanOfMolecule(0, 0).end());
  for (Atom& atom : atoms) atom.position += double3(0.0, 0.0, 6.0);
  system.insertMolecule(0, Molecule{}, atoms);
  const LAMMPS::Topology afterInsertion = LAMMPS::buildTopology(
      system.components, system.atomData, system.atomTags, system.atomDynamics, system.moleculeData,
      system.simulationBox, system.forceField, system.numberOfIntegerMoleculesPerComponent, system.framework);
  expectIdsAreTags(afterInsertion);
  EXPECT_EQ(afterInsertion.atoms.back().id, 5u);
  EXPECT_EQ(afterInsertion.atoms[afterInsertion.atoms.size() - 5].id, 1u);

  // mismatched tags are refused
  EXPECT_THROW(LAMMPS::buildTopology(system.components, system.atomData,
                                     std::span<const std::uint32_t>(system.atomTags).subspan(1), system.atomDynamics,
                                     system.moleculeData, system.simulationBox, system.forceField,
                                     system.numberOfIntegerMoleculesPerComponent, system.framework),
               std::runtime_error);
}

// The molecule id of an atom counts over all components, and the fractional molecules of a component come first
// in storage: every whole molecule of every component is exported, numbered by its place in its component, and
// no fractional molecule is.
TEST(lammps_export, whole_molecules_of_every_component_are_exported_and_fractional_ones_are_not)
{
  ForceField forceField = chainForceField();
  Component first = readComponent(forceField, chainDefinition(), "chain");
  Component second = readComponent(forceField, chainDefinition(), "chain-b");
  const SimulationBox box(20.0, 20.0, 20.0);
  {
    // two components: the second one's molecule ids start where the first one's end
    System system(forceField, box, false, 300.0, 1e5, 1.0, {}, {first, second}, {}, {2, 3}, 5);
    ASSERT_EQ(system.atomData.size(), 25u);
    ASSERT_EQ(system.atomData[10].moleculeId, 2u);
    const LAMMPS::Topology topology = LAMMPS::buildTopology(
        system.components, system.atomData, system.atomTags, system.atomDynamics, system.moleculeData,
        system.simulationBox, system.forceField, system.numberOfIntegerMoleculesPerComponent, system.framework);
    for (const std::string &warning : topology.warnings)
    {
      EXPECT_TRUE(warning.find("skipped") == std::string::npos && warning.find("not exported") == std::string::npos)
          << warning;
    }
    ASSERT_EQ(topology.atoms.size(), 25u);
    EXPECT_EQ(topology.atoms[10].molecule, 3u);
    EXPECT_EQ(topology.atoms.back().molecule, 5u);
    EXPECT_EQ(topology.bondList.size(), 5u * 4u);
    ASSERT_EQ(topology.groups.size(), 2u);
    EXPECT_EQ(topology.groups[1].firstMolecule, 3u);
    EXPECT_EQ(topology.groups[1].lastMolecule, 5u);
  }
  {
    // a grand-canonical fractional molecule: the first molecule of its component, not exported
    first.mc_moves_probabilities.setProbability(Move::Types::SwapCFCMC, 1.0);
    System system(forceField, box, false, 300.0, 1e5, 1.0, {}, {first}, {}, {3}, 5);
    ASSERT_EQ(system.numberOfFractionalMoleculesPerComponent[0], 1u);
    ASSERT_EQ(system.numberOfIntegerMoleculesPerComponent[0], 3u);
    ASSERT_TRUE(system.atomData[0].isFractional);
    const LAMMPS::Topology topology = LAMMPS::buildTopology(
        system.components, system.atomData, system.atomTags, system.atomDynamics, system.moleculeData,
        system.simulationBox, system.forceField, system.numberOfIntegerMoleculesPerComponent, system.framework);
    for (const std::string &warning : topology.warnings)
    {
      EXPECT_TRUE(warning.find("skipped") == std::string::npos && warning.find("not exported") == std::string::npos)
          << warning;
    }
    ASSERT_EQ(topology.atoms.size(), 15u);
    // the whole molecules hold the tags 5..19, so their ids are 6..20
    EXPECT_EQ(topology.atoms.front().id, 6u);
    EXPECT_EQ(topology.atoms.back().id, 20u);
    EXPECT_EQ(topology.bondList.size(), 3u * 4u);
  }
}

// ---------------------------------------------------------------------------------------------------
// Topology, writer and reader on a small chain system
// ---------------------------------------------------------------------------------------------------

TEST(lammps_export, chain_system_export_and_read_back)
{
  ForceField forceField = chainForceField();
  Component chain = readComponent(forceField, chainDefinition(), "chain");
  ASSERT_FALSE(chain.rigid);

  const SimulationBox box(20.0, 20.0, 20.0);
  System system(forceField, box, false, 300.0, 1e5, 1.0, {}, {chain}, {}, {2}, 5);
  ASSERT_EQ(system.atomData.size(), 10u);

  // place the two molecules (component positions are centred); the second one straddles the boundary in x
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  for (std::size_t m = 0; m < 2; ++m)
  {
    double3 offset = m == 0 ? double3(5.0, 5.0, 5.0) : double3(20.0, 12.0, 8.0);
    for (std::size_t i = 0; i < 5; ++i)
    {
      atoms[m * 5 + i].position = offset + chain.atoms[i].position;
    }
  }

  LAMMPS::ExportOptions options{};
  options.dataFile = "chain.data";
  LAMMPS::ExportFiles files = LAMMPS::exportSystem(
      system.components, system.atomData, system.atomTags, system.atomDynamics, system.moleculeData,
      system.simulationBox, system.forceField, system.numberOfIntegerMoleculesPerComponent, system.framework, options);

  // header and deduplicated types
  EXPECT_NE(files.data.find("10 atoms\n"), std::string::npos);
  EXPECT_NE(files.data.find("8 bonds\n"), std::string::npos);
  EXPECT_NE(files.data.find("6 angles\n"), std::string::npos);
  EXPECT_NE(files.data.find("4 dihedrals\n"), std::string::npos);
  EXPECT_NE(files.data.find("2 bond types\n"), std::string::npos);
  EXPECT_NE(files.data.find("2 angle types\n"), std::string::npos);
  // the two torsions are the same cosine series -> one nharmonic type
  EXPECT_NE(files.data.find("1 dihedral types\n"), std::string::npos);
  EXPECT_NE(files.data.find("Bond Coeffs"), std::string::npos);
  EXPECT_NE(files.data.find("PairIJ Coeffs"), std::string::npos);
  EXPECT_NE(files.data.find("Atoms # full"), std::string::npos);

  // molecule ids start at 1 and the second molecule carries an image flag in x
  EXPECT_NE(files.data.find("\n1 1 1 "), std::string::npos);
  EXPECT_NE(files.data.find("\n6 2 1 "), std::string::npos);
  {
    std::istringstream stream(files.data);
    std::string line;
    bool inAtoms = false;
    int imageX = 0;
    while (std::getline(stream, line))
    {
      if (line.starts_with("Atoms")) { inAtoms = true; continue; }
      if (inAtoms && line.starts_with("Velocities")) break;
      if (!inAtoms || line.empty()) continue;
      std::vector<double> v = numbers(line);
      ASSERT_EQ(v.size(), 10u) << line;
      EXPECT_GE(v[4], 0.0);
      EXPECT_LT(v[4], 20.0);
      if (v[0] >= 6) imageX += static_cast<int>(v[7]) != 0;
    }
    EXPECT_GT(imageX, 0);
  }

  // input script
  EXPECT_NE(files.input.find("bond_style harmonic"), std::string::npos);
  EXPECT_NE(files.input.find("angle_style harmonic"), std::string::npos);
  EXPECT_NE(files.input.find("dihedral_style nharmonic"), std::string::npos);
  EXPECT_NE(files.input.find("special_bonds lj 0.0 0.0 0 coul 0.0 0.0 0.5"), std::string::npos);
  EXPECT_NE(files.input.find("read_data chain.data"), std::string::npos);
  EXPECT_NE(files.input.find("run 0"), std::string::npos);
  EXPECT_TRUE(files.table.empty());
  EXPECT_TRUE(files.pairList.empty());

  // read back
  TemporaryDirectory directory;
  std::filesystem::path dataPath = directory.path / "chain.data";
  std::filesystem::path inputPath = directory.path / "chain.in";
  std::ofstream(dataPath) << files.data;
  std::ofstream(inputPath) << files.input;

  LAMMPS::ReadResult read = LAMMPS::readDataFile(dataPath, inputPath);
  ASSERT_EQ(read.components.size(), 1u);
  EXPECT_EQ(read.components[0].count, 2u);
  EXPECT_EQ(read.components[0].atomsPerMolecule, 5u);
  EXPECT_EQ(read.positions.size(), 10u);
  EXPECT_NEAR(read.boxLengths[0], 20.0, 1e-9);
  EXPECT_EQ(read.forceField["MixingRule"], "Lorentz-Berthelot");
  EXPECT_NEAR(read.forceField["CutOffVDW"].get<double>(), 12.0, 1e-9);

  const nlohmann::json &definition = read.components[0].definition;
  ASSERT_EQ(definition["Bonds"].size(), 4u);
  EXPECT_EQ(definition["Bonds"][0][1], "HARMONIC");
  EXPECT_NEAR(definition["Bonds"][0][2][0].get<double>(), 301931.64, 0.05);
  EXPECT_NEAR(definition["Bonds"][0][2][1].get<double>(), 1.54, 1e-6);
  ASSERT_EQ(definition["Bends"].size(), 3u);
  EXPECT_NEAR(definition["Bends"][0][2][0].get<double>(), 62500.0, 0.05);
  ASSERT_EQ(definition["Torsions"].size(), 2u);
  EXPECT_EQ(definition["Torsions"][0][1], "POLYNOMIAL");
  EXPECT_NEAR(definition["Intra14ChargeChargeScalingValue"].get<double>(), 0.5, 1e-12);
  EXPECT_FALSE(definition.contains("Intra14VanDerWaalsScalingValue"));

  // pseudo-atoms keep their names, masses and charges
  bool foundOxygen = false;
  for (const auto &pseudoAtom : read.forceField["PseudoAtoms"])
  {
    if (pseudoAtom["name"] == "O")
    {
      foundOxygen = true;
      EXPECT_NEAR(pseudoAtom["mass"].get<double>(), 16.0, 1e-6);
      EXPECT_NEAR(pseudoAtom["charge"].get<double>(), -0.4, 1e-6);
    }
  }
  EXPECT_TRUE(foundOxygen);

  // the converted torsion reproduces RASPA's TRAPPE_EXTENDED energy
  std::mt19937 rng(29);
  std::vector<double> polynomial = definition["Torsions"][0][2].get<std::vector<double>>();
  TorsionPotential recovered({0, 1, 2, 3}, TorsionType::Polynomial, polynomial);
  TorsionPotential original({0, 1, 2, 3}, TorsionType::TraPPE_Extended, {1078.16, 355.03, 68.19, 791.32, 0.0});
  for (int sample = 0; sample < 20; ++sample)
  {
    Geometry g = randomGeometry(rng);
    EXPECT_NEAR(recovered.calculateEnergy(g.a, g.b, g.c, g.d), original.calculateEnergy(g.a, g.b, g.c, g.d), 1e-5);
  }

  // and the converted component can be read by RASPA again
  Component reread = readComponent(forceField, definition, "chain-reread");
  EXPECT_EQ(reread.atoms.size(), 5u);
  EXPECT_EQ(reread.intraMolecularPotentials.bonds.size(), 4u);
  EXPECT_EQ(reread.intraMolecularPotentials.torsions.size(), 2u);
}

TEST(lammps_export, reader_keeps_one_pseudo_atom_per_type_with_per_atom_charges)
{
  // one LAMMPS type (1) with two different charges in a 3-atom chain, and a type (2) with one charge
  const std::string data = R"(LAMMPS data file

3 atoms
2 bonds
1 angles
2 atom types
1 bond types
1 angle types

0.0 20.0 xlo xhi
0.0 20.0 ylo yhi
0.0 20.0 zlo zhi

Masses

1 12.0
2 16.0

Pair Coeffs # lj/cut/coul/long

1 0.1 3.4
2 0.2 3.0

Bond Coeffs # harmonic

1 300.0 1.5

Angle Coeffs # harmonic

1 60.0 110.0

Atoms # full

1 1 1 -0.3 5.0 5.0 5.0
2 1 2  0.6 6.5 5.0 5.0
3 1 1 -0.3 8.0 5.0 5.0

Bonds

1 1 1 2
2 1 2 3

Angles

1 1 1 2 3
)";
  const std::string input = R"(units real
atom_style full
pair_style lj/cut/coul/long 12.0
bond_style harmonic
angle_style harmonic
kspace_style pppm 1e-5
read_data mixed.data
)";
  TemporaryDirectory directory;
  std::filesystem::path dataPath = directory.path / "mixed.data";
  std::filesystem::path inputPath = directory.path / "mixed.in";
  std::ofstream(dataPath) << data;
  std::ofstream(inputPath) << input;

  // first: every atom of a type carries the same charge -> pseudo-atom charge, no per-atom entries
  {
    LAMMPS::ReadResult read = LAMMPS::readDataFile(dataPath, inputPath);
    ASSERT_EQ(read.forceField["PseudoAtoms"].size(), 2u);
    EXPECT_NEAR(read.forceField["PseudoAtoms"][0]["charge"].get<double>(), -0.3, 1e-9);
    EXPECT_NEAR(read.forceField["PseudoAtoms"][1]["charge"].get<double>(), 0.6, 1e-9);
    ASSERT_EQ(read.components.size(), 1u);
    for (const auto &atom : read.components[0].definition["PseudoAtoms"]) EXPECT_EQ(atom.size(), 2u);
  }

  // second: the two type-1 atoms carry different charges -> still one pseudo-atom (charge 0), charges per atom
  std::string mixed = data;
  mixed.replace(mixed.find("3 1 1 -0.3"), std::string("3 1 1 -0.3").size(), "3 1 1 -0.1");
  std::ofstream(dataPath, std::ios::trunc) << mixed;
  LAMMPS::ReadResult read = LAMMPS::readDataFile(dataPath, inputPath);

  ASSERT_EQ(read.forceField["PseudoAtoms"].size(), 2u);
  EXPECT_NEAR(read.forceField["PseudoAtoms"][0]["charge"].get<double>(), 0.0, 1e-12);
  EXPECT_NEAR(read.forceField["PseudoAtoms"][1]["charge"].get<double>(), 0.6, 1e-9);
  EXPECT_TRUE(std::any_of(read.warnings.begin(), read.warnings.end(),
                          [](const std::string &w) { return w.contains("different charges"); }));

  ASSERT_EQ(read.components.size(), 1u);
  const nlohmann::json &definition = read.components[0].definition;
  ASSERT_EQ(definition["PseudoAtoms"].size(), 3u);
  ASSERT_EQ(definition["PseudoAtoms"][0].size(), 3u);
  EXPECT_NEAR(definition["PseudoAtoms"][0][2].get<double>(), -0.3, 1e-9);
  EXPECT_EQ(definition["PseudoAtoms"][1].size(), 2u);  // equals the pseudo-atom charge
  ASSERT_EQ(definition["PseudoAtoms"][2].size(), 3u);
  EXPECT_NEAR(definition["PseudoAtoms"][2][2].get<double>(), -0.1, 1e-9);

  // the converted input reads back into RASPA with the per-atom charges
  EXPECT_EQ(read.forceField["PseudoAtoms"][0]["name"], "T1");
  EXPECT_EQ(read.forceField["PseudoAtoms"][1]["name"], "T2");
  ForceField forceField({{"T1", false, 12.0, 0.0, 0.0, 6, true}, {"T2", false, 16.0, 0.6, 0.0, 8, true}},
                        {{50.0, 3.4}, {100.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0,
                        false, false, true);
  Component reread = readComponent(forceField, definition, "mixed-reread");
  ASSERT_EQ(reread.atoms.size(), 3u);
  EXPECT_NEAR(reread.atoms[0].charge, -0.3, 1e-9);
  EXPECT_NEAR(reread.atoms[1].charge, 0.6, 1e-9);
  EXPECT_NEAR(reread.atoms[2].charge, -0.1, 1e-9);
  EXPECT_EQ(reread.atoms[0].type, reread.atoms[2].type);
  EXPECT_NEAR(reread.netCharge, 0.2, 1e-9);
}

// A quadratic dihedral read in another unit system: the force constant is converted, the equilibrium angle (degrees)
// is not an energy and stays.
TEST(lammps_export, reader_scales_only_the_energy_of_a_quadratic_dihedral)
{
  const std::string data = R"(LAMMPS data file

4 atoms
3 bonds
2 angles
1 dihedrals
1 atom types
1 bond types
1 angle types
1 dihedral types

0.0 20.0 xlo xhi
0.0 20.0 ylo yhi
0.0 20.0 zlo zhi

Masses

1 14.0

Pair Coeffs # lj/cut

1 0.01 3.9

Bond Coeffs # harmonic

1 10.0 1.54

Angle Coeffs # harmonic

1 2.0 114.0

Dihedral Coeffs # quadratic

1 0.5 120.0

Atoms # molecular

1 1 1 5.0 5.0 5.0
2 1 1 6.5 5.0 5.0
3 1 1 7.0 6.4 5.0
4 1 1 8.5 6.6 5.6

Bonds

1 1 1 2
2 1 2 3
3 1 3 4

Angles

1 1 1 2 3
2 1 2 3 4

Dihedrals

1 1 1 2 3 4
)";
  const std::string input = R"(units metal
atom_style molecular
pair_style lj/cut 9.0
bond_style harmonic
angle_style harmonic
dihedral_style quadratic
read_data quadratic.data
)";
  TemporaryDirectory directory;
  std::filesystem::path dataPath = directory.path / "quadratic.data";
  std::filesystem::path inputPath = directory.path / "quadratic.in";
  std::ofstream(dataPath) << data;
  std::ofstream(inputPath) << input;

  LAMMPS::ReadResult read = LAMMPS::readDataFile(dataPath, inputPath);
  ASSERT_EQ(read.components.size(), 1u);
  const nlohmann::json &definition = read.components[0].definition;
  ASSERT_EQ(definition["Torsions"].size(), 1u);
  EXPECT_EQ(definition["Torsions"][0][1], "HARMONIC");
  const std::vector<double> parameters = definition["Torsions"][0][2].get<std::vector<double>>();
  ASSERT_EQ(parameters.size(), 2u);
  // (1/2) p_0 (phi - phi_0)^2 = K (phi - phi_0)^2: p_0 = 2 K, K = 0.5 eV = 0.5 * 23.060548 kcal/mol
  EXPECT_NEAR(parameters[0], 2.0 * 0.5 * 23.060548 * 503.219488, 1.0);
  EXPECT_NEAR(parameters[1], 120.0, 1e-9);
  // the angle of the bend is not scaled either
  EXPECT_NEAR(definition["Bends"][0][2][1].get<double>(), 114.0, 1e-9);
}

// A FIXED bond and angle (bond_style zero, angle_style zero) hold a length and an angle and no energy: under
// 'units metal' the reader multiplied them by the eV-to-kcal/mol factor (a 1.54 A bond became 35.5 A, 114 degrees
// became 2629 degrees).
TEST(lammps_export, reader_leaves_fixed_lengths_and_angles_unscaled)
{
  const std::string data = R"(LAMMPS data file

3 atoms
2 bonds
1 angles
1 atom types
1 bond types
1 angle types

0.0 20.0 xlo xhi
0.0 20.0 ylo yhi
0.0 20.0 zlo zhi

Masses

1 14.0

Pair Coeffs # lj/cut

1 0.01 3.9

Bond Coeffs # zero

1 1.54

Angle Coeffs # zero

1 114.0

Atoms # molecular

1 1 1 5.0 5.0 5.0
2 1 1 6.54 5.0 5.0
3 1 1 7.2 6.4 5.0

Bonds

1 1 1 2
2 1 2 3

Angles

1 1 1 2 3
)";
  const std::string input = R"(units metal
atom_style molecular
pair_style lj/cut 9.0
bond_style zero
angle_style zero
read_data fixed.data
)";
  TemporaryDirectory directory;
  std::filesystem::path dataPath = directory.path / "fixed.data";
  std::filesystem::path inputPath = directory.path / "fixed.in";
  std::ofstream(dataPath) << data;
  std::ofstream(inputPath) << input;

  LAMMPS::ReadResult read = LAMMPS::readDataFile(dataPath, inputPath);
  ASSERT_EQ(read.components.size(), 1u);
  const nlohmann::json& definition = read.components[0].definition;
  ASSERT_FALSE(definition["Bonds"].empty());
  for (const nlohmann::json& bond : definition["Bonds"])
  {
    EXPECT_EQ(bond[1], "FIXED");
    EXPECT_NEAR(bond[2][0].get<double>(), 1.54, 1e-12);
  }
  ASSERT_FALSE(definition["Bends"].empty());
  for (const nlohmann::json& bend : definition["Bends"])
  {
    EXPECT_EQ(bend[1], "FIXED");
    EXPECT_NEAR(bend[2][0].get<double>(), 114.0, 1e-12);
  }
}

TEST(lammps_export, rigid_molecule_gets_fragment_ids_and_rigid_small)
{
  ForceField forceField = chainForceField();
  nlohmann::json definition = nlohmann::json::parse(R"({
    "CriticalTemperature": 300.0, "CriticalPressure": 7.0e6, "AcentricFactor": 0.2,
    "PseudoAtoms": [["O", [-1.16, 0.0, 0.0]], ["C", [0.0, 0.0, 0.0]], ["O", [1.16, 0.0, 0.0]]]
  })");
  Component rigid = readComponent(forceField, definition, "rigid3");
  ASSERT_TRUE(rigid.rigid);

  const SimulationBox box(15.0, 15.0, 15.0);
  System system(forceField, box, false, 300.0, 1e5, 1.0, {}, {rigid}, {}, {3}, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  for (std::size_t m = 0; m < 3; ++m)
    for (std::size_t i = 0; i < 3; ++i)
      atoms[m * 3 + i].position = double3(3.0 + 4.0 * static_cast<double>(m), 7.0, 7.0) + rigid.atoms[i].position;

  LAMMPS::Topology topology = LAMMPS::buildTopology(
      system.components, system.atomData, system.atomTags, system.atomDynamics, system.moleculeData,
      system.simulationBox, system.forceField, system.numberOfIntegerMoleculesPerComponent, system.framework);
  EXPECT_EQ(topology.numberOfFragments, 3u);
  EXPECT_EQ(topology.atoms.size(), 9u);
  EXPECT_EQ(topology.atoms[0].fragment, 1u);
  EXPECT_EQ(topology.atoms[8].fragment, 3u);
  EXPECT_TRUE(topology.bondList.empty());

  std::string data = LAMMPS::writeDataFile(topology);
  std::string input = LAMMPS::writeInputScript(topology);
  EXPECT_NE(data.find("Fragments"), std::string::npos);
  EXPECT_NE(input.find("fix fragments all property/atom i_fragment"), std::string::npos);
  EXPECT_NE(input.find("rigid/small custom i_fragment"), std::string::npos);
  EXPECT_NE(input.find("neigh_modify exclude molecule/intra"), std::string::npos);
  EXPECT_NE(input.find("read_data raspa.data fix fragments NULL Fragments"), std::string::npos);
}

// Monte Carlo moves change the atoms only: the stored states of the rigid fragments of semi-flexible molecules lag
// behind them (after a hybrid MC or smart MC move). The velocity of a fragment atom is taken about the centre of
// mass of the fragment as the atoms have it, so a translation of the atoms alone leaves the exported velocities
// unchanged; about the stored centre of mass they picked up omega x (R_current - R_stored).
TEST(lammps_export, rigid_fragment_velocities_follow_the_current_atoms)
{
  ForceField forceField({{"O", false, 16.0, 0.0, 0.0, 8, false}}, {{80.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 8.0, 8.0, 8.0, false, false, false);
  ConnectivityTable connectivityTable(4);
  for (const auto [a, b] : {std::pair{0uz, 1uz}, std::pair{1uz, 2uz}, std::pair{2uz, 3uz}})
  {
    connectivityTable[a, b] = true;
    connectivityTable[b, a] = true;
  }
  Potentials::IntraMolecularPotentials potentials;
  potentials.bonds.emplace_back(std::array<std::size_t, 2>{2, 3}, BondType::Harmonic, std::vector<double>{1500.0, 0.85});
  const std::uint16_t type = static_cast<std::uint16_t>(*forceField.findPseudoAtom("O"));
  Component component(forceField, "semi-flexible", 64.0, 1.0e6, 0.02,
                      {Atom({-0.6, 0.25, 0.0}, 0.0, 1.0, 0, type, 0, false, false),
                       Atom({0.0, -0.35, 0.0}, 0.0, 1.0, 0, type, 0, false, false),
                       Atom({0.6, 0.25, 0.0}, 0.0, 1.0, 0, type, 0, false, false),
                       Atom({1.2, -0.25, 0.35}, 0.0, 1.0, 0, type, 0, false, false)},
                      connectivityTable, potentials, 0, 0);
  component.buildFragmentGraph({{0, 1, 2}});
  System system(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {component},
                {{double3(5.0, 5.0, 5.0), double3(5.6, 4.4, 5.0), double3(6.2, 5.0, 5.0), double3(6.8, 4.5, 5.35)}},
                {0}, 5);
  ASSERT_TRUE(system.components[0].isSemiFlexible());
  system.initializeGroupData();
  ASSERT_EQ(system.groupData.size(), 1uz);
  system.groupData[0].velocity = double3(0.1, -0.2, 0.3);
  system.groupData[0].orientationMomentum = simd_quatd(0.3, -0.2, 0.5, 0.1);

  const auto exportVelocities = [&]()
  {
    const LAMMPS::Topology topology = LAMMPS::buildTopology(
        system.components, system.atomData, system.atomTags, system.atomDynamics, system.moleculeData,
        system.simulationBox, system.forceField, system.numberOfIntegerMoleculesPerComponent, system.framework, {},
        nullptr, system.groupData);
    std::vector<double3> velocities{};
    for (const LAMMPS::AtomEntry& atom : topology.atoms) velocities.push_back(atom.velocity);
    return velocities;
  };
  const std::vector<double3> before = exportVelocities();
  ASSERT_EQ(before.size(), 4uz);
  // the fragment atoms rotate about their centre of mass: their velocities differ
  ASSERT_GT((before[0] - before[2]).length(), 1.0e-8);

  // an MC translation: the atoms move, the stored state does not
  for (Atom& atom : system.spanOfMoleculeAtoms()) atom.position += double3(1.5, -0.75, 0.5);
  const std::vector<double3> after = exportVelocities();
  ASSERT_EQ(after.size(), 4uz);
  for (std::size_t i = 0; i != 3; ++i)
  {
    EXPECT_NEAR(after[i].x, before[i].x, 1.0e-10) << "atom " << i;
    EXPECT_NEAR(after[i].y, before[i].y, 1.0e-10) << "atom " << i;
    EXPECT_NEAR(after[i].z, before[i].z, 1.0e-10) << "atom " << i;
  }
}

// ---------------------------------------------------------------------------------------------------
// Polymer overlay
// ---------------------------------------------------------------------------------------------------

namespace
{
/// Two five-bead vinyl monomers (head 0, tail 1 with the side group 4) with a polymer-bond template for every
/// type combination (parameters depending on the number of backbone types in the term), the first propagated
/// into the second: one polymer bond, the heads and tails of both retyped to CH2_bb / CH_bb.
/// The two 1-4 pairs of a monomer are listed with a scaling of a half; 'scaling14' is the 1-4 scaling of the
/// component, which is that of the 1-4 pairs across a polymer bond.
System polymerSystem(double scaling14 = 0.5)
{
  ForceField forceField = ForceField(
      {{"CH3", false, 15.03452, 0.25, 0.0, 6, false},
       {"CH2", false, 14.02658, -0.25, 0.0, 6, false},
       {"CH2_bb", false, 14.02658, 0.35, 0.0, 6, false},
       {"CH_bb", false, 13.01864, -0.35, 0.0, 6, false}},
      {{98.0, 3.75}, {46.0, 3.95}, {60.0, 3.85}, {20.0, 4.30}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0,
      9.0, false, false, true);

  ConnectivityTable connectivityTable(5);
  Potentials::IntraMolecularPotentials potentials{};
  for (const auto [a, b] : {std::pair{0uz, 1uz}, std::pair{1uz, 2uz}, std::pair{2uz, 3uz}, std::pair{1uz, 4uz}})
  {
    connectivityTable[a, b] = true;
    connectivityTable[b, a] = true;
    potentials.bonds.push_back(BondPotential({a, b}, BondType::Harmonic, {96500.0, 1.54}));
  }
  for (const auto [a, b, c] : {std::tuple{0uz, 1uz, 2uz}, std::tuple{0uz, 1uz, 4uz}, std::tuple{2uz, 1uz, 4uz},
                               std::tuple{1uz, 2uz, 3uz}})
  {
    potentials.bends.push_back(BendPotential({a, b, c}, BendType::Harmonic, {62500.0, 112.0}));
  }
  potentials.torsions = {TorsionPotential({0, 1, 2, 3}, TorsionType::TraPPE, {0.0, 355.03, -68.19, 791.32}),
                         TorsionPotential({4, 1, 2, 3}, TorsionType::TraPPE, {0.0, 355.03, -68.19, 791.32})};
  potentials.vanDerWaals = {VanDerWaalsPotential({0, 3}, VDWParameters::Type::LennardJones, {98.0, 3.75}, 0.5),
                            VanDerWaalsPotential({4, 3}, VDWParameters::Type::LennardJones, {98.0, 3.75}, 0.5)};
  potentials.coulombs = {CoulombPotential({0, 3}, CoulombType::Coulomb, 0.25, 0.25, 0.5),
                         CoulombPotential({4, 3}, CoulombType::Coulomb, 0.0, 0.25, 0.5)};
  const std::vector<Atom> beads{Atom({-1.26, -0.89, 0.0}, 0.25, 1.0, 0, 0, 0, false, false),
                                Atom({0.0, 0.0, 0.0}, -0.25, 1.0, 0, 1, 0, false, false),
                                Atom({1.26, -0.89, 0.0}, -0.25, 1.0, 0, 1, 0, false, false),
                                Atom({2.52, 0.0, 0.0}, 0.25, 1.0, 0, 0, 0, false, false),
                                Atom({0.0, 0.77, 1.33}, 0.0, 1.0, 0, 0, 0, false, false)};
  Component monomer =
      Component(forceField, "vinyl", 425.0, 3796000.0, 0.199, beads, connectivityTable, potentials, 5, 21);
  monomer.intra14VanDerWaalsScaling = scaling14;
  monomer.intra14ChargeChargeScaling = scaling14;
  monomer.reactiveGroups.push_back(
      ReactiveGroup{.type = "vinyl", .atoms = {{"head", 0}, {"tail", 1}, {"side", 4}}, .initialState = "monomer"});

  System system = System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {monomer}, {}, {2}, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  for (std::size_t m = 0; m < 2; ++m)
  {
    const double3 offset = m == 0 ? double3(10.0, 10.0, 10.0) : double3(11.0, 7.5, 9.0);
    for (std::size_t i = 0; i < 5; ++i) atoms[m * 5 + i].position = offset + beads[i].position;
  }

  const std::array<std::string, 4> names{"CH3", "CH2", "CH2_bb", "CH_bb"};
  const auto backbone = [](const std::string& name) { return name.ends_with("_bb") ? 1.0 : 0.0; };
  PolymerLinkTable& table = system.polymerLinks;
  for (std::size_t a = 0; a < 4; ++a)
  {
    for (std::size_t b = a; b < 4; ++b)
    {
      const double n = backbone(names[a]) + backbone(names[b]);
      table.templates.bonds.push_back(
          {.types = {names[a], names[b]}, .type = BondType::Harmonic, .parameters = {96500.0 + 5000.0 * n, 1.54 - 0.01 * n}});
    }
  }
  for (std::size_t a = 0; a < 4; ++a)
  {
    for (std::size_t b = 0; b < 4; ++b)
    {
      for (std::size_t c = a; c < 4; ++c)
      {
        const double n = backbone(names[a]) + backbone(names[b]) + backbone(names[c]);
        table.templates.bends.push_back(
            {.types = {names[a], names[b], names[c]}, .type = BendType::Harmonic, .parameters = {62500.0 + 2000.0 * n, 112.0 - 1.5 * n}});
      }
    }
  }
  for (std::size_t a = 0; a < 4; ++a)
  {
    for (std::size_t b = 0; b < 4; ++b)
    {
      for (std::size_t c = 0; c < 4; ++c)
      {
        for (std::size_t d = 0; d < 4; ++d)
        {
          if (std::array<std::size_t, 4>{d, c, b, a} < std::array<std::size_t, 4>{a, b, c, d}) continue;
          const double n = backbone(names[a]) + backbone(names[b]) + backbone(names[c]) + backbone(names[d]);
          table.templates.torsions.push_back({.types = {names[a], names[b], names[c], names[d]},
                                              .type = TorsionType::TraPPE,
                                              .parameters = {0.0, 355.03 + 10.0 * n, -68.19, 791.32 + 20.0 * n}});
        }
      }
    }
  }
  table.templates.resolve(forceField);

  // the chain growth: initiation (monomer -> radical, head and tail retyped) and propagation (radical tail -
  // monomer head, the monomer becomes the radical and is retyped, a stereocentre on the radical's tail)
  ReactionRule initiation{};
  initiation.name = "initiation";
  initiation.reactants = {{.label = "A", .type = "vinyl", .state = "monomer"}};
  initiation.products = {{.state = "radical", .retype = {{"head", "CH2_bb"}, {"tail", "CH_bb"}}}};
  ReactionRule propagation{};
  propagation.name = "propagation";
  propagation.reactants = {{.label = "R", .type = "vinyl", .state = "radical"},
                           {.label = "M", .type = "vinyl", .state = "monomer"}};
  propagation.products = {{.state = "dead"}, {.state = "radical", .retype = {{"head", "CH2_bb"}, {"tail", "CH_bb"}}}};
  propagation.capture = std::array<RoleRef, 2>{RoleRef{"R", "tail"}, RoleRef{"M", "head"}};
  propagation.formBonds = {{RoleRef{"R", "tail"}, RoleRef{"M", "head"}}};
  propagation.stereo = {{.centre = {"R", "tail"},
                         .substituents = {RoleRef{"R", "head"}, RoleRef{"M", "head"}, RoleRef{"R", "side"}},
                         .next = "M"}};
  table.scheme.rules = {initiation, propagation};
  table.scheme.resolve(system.components, forceField);

  table.activate(system.components, system.numberOfMoleculesPerComponent);
  table.relaxationSteps = 100;
  table.currentStep = 1000;
  const std::array<std::size_t, 1> first{0};
  table.apply(0, first, {}, {}, forceField, system.components, atoms, std::span<Molecule>(system.moleculeData),
              system.simulationBox, 0);
  const std::array<std::size_t, 2> pair{0, 1};
  const std::array<std::int8_t, 1> chirality{1};
  const std::array<std::int8_t, 1> next{0};
  table.apply(1, pair, chirality, next, forceField, system.components, atoms,
              std::span<Molecule>(system.moleculeData), system.simulationBox, 0);
  table.rebuild(forceField, system.components, system.numberOfMoleculesPerComponent, atoms);
  return system;
}

/// Two epoxy-amine monomers (a three-membered ring C_ep 0, CH2_ep 1, O_ep 2, a linker CH2 3 and an amine N 4) with
/// a product template for every type combination; the amine of the second opens the ring of the first: the bond
/// C1-N forms, the ring bond C1-O breaks, C1, O and N are retyped.
System ringOpeningSystem(double scaling14 = 0.5)
{
  const std::array<std::string, 8> names{"C_ep", "CH2_ep", "O_ep", "CH2", "N", "C_op", "O_op", "NH"};
  ForceField forceField = ForceField(
      {{"C_ep", false, 13.01864, 0.20, 0.0, 6, false},
       {"CH2_ep", false, 14.02658, 0.20, 0.0, 6, false},
       {"O_ep", false, 15.9994, -0.40, 0.0, 8, false},
       {"CH2", false, 14.02658, 0.30, 0.0, 6, false},
       {"N", false, 16.0226, -0.30, 0.0, 7, false},
       {"C_op", false, 13.01864, 0.25, 0.0, 6, false},
       {"O_op", false, 17.0073, -0.45, 0.0, 8, false},
       {"NH", false, 15.0146, -0.30, 0.0, 7, false}},
      {{50.0, 3.90}, {46.0, 3.95}, {60.0, 3.00}, {46.0, 3.95}, {80.0, 3.30}, {55.0, 3.85}, {90.0, 3.05}, {85.0, 3.35}},
      ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, false, false, true);

  ConnectivityTable connectivityTable(5);
  Potentials::IntraMolecularPotentials potentials{};
  for (const auto [a, b] : {std::pair{0uz, 1uz}, std::pair{1uz, 2uz}, std::pair{2uz, 0uz}, std::pair{0uz, 3uz}, std::pair{3uz, 4uz}})
  {
    connectivityTable[a, b] = true;
    connectivityTable[b, a] = true;
    potentials.bonds.push_back(BondPotential({a, b}, BondType::Harmonic, {96500.0, 1.47}));
  }
  for (const auto [a, b, c] : {std::tuple{0uz, 1uz, 2uz}, std::tuple{1uz, 2uz, 0uz}, std::tuple{2uz, 0uz, 1uz},
                               std::tuple{3uz, 0uz, 1uz}, std::tuple{3uz, 0uz, 2uz}, std::tuple{0uz, 3uz, 4uz}})
  {
    potentials.bends.push_back(BendPotential({a, b, c}, BendType::Harmonic, {62500.0, 112.0}));
  }
  potentials.torsions = {TorsionPotential({4, 3, 0, 1}, TorsionType::TraPPE, {0.0, 355.03, -68.19, 791.32}),
                         TorsionPotential({4, 3, 0, 2}, TorsionType::TraPPE, {0.0, 355.03, -68.19, 791.32}),
                         TorsionPotential({3, 0, 1, 2}, TorsionType::TraPPE, {0.0, 355.03, -68.19, 791.32}),
                         TorsionPotential({3, 0, 2, 1}, TorsionType::TraPPE, {0.0, 355.03, -68.19, 791.32})};
  potentials.vanDerWaals = {VanDerWaalsPotential({1, 4}, VDWParameters::Type::LennardJones, {46.0, 3.95}, 0.5),
                            VanDerWaalsPotential({2, 4}, VDWParameters::Type::LennardJones, {60.0, 3.00}, 0.5)};
  potentials.coulombs = {CoulombPotential({1, 4}, CoulombType::Coulomb, 0.20, -0.30, 0.5),
                         CoulombPotential({2, 4}, CoulombType::Coulomb, -0.40, -0.30, 0.5)};
  const double3 linker = 1.52 * double3::normalize(double3(-0.45, -0.35, 0.82));
  const double3 amine = linker + 1.47 * double3::normalize(double3(-0.9, 0.3, 0.3));
  const std::vector<Atom> beads{Atom({0.0, 0.0, 0.0}, 0.20, 1.0, 0, 0, 0, false, false),
                                Atom({1.47, 0.0, 0.0}, 0.20, 1.0, 0, 1, 0, false, false),
                                Atom({0.735, 1.273, 0.0}, -0.40, 1.0, 0, 2, 0, false, false),
                                Atom(linker, 0.30, 1.0, 0, 3, 0, false, false),
                                Atom(amine, -0.30, 1.0, 0, 4, 0, false, false)};
  Component monomer =
      Component(forceField, "epoxyamine", 400.0, 3000000.0, 0.2, beads, connectivityTable, potentials, 5, 21);
  monomer.intra14VanDerWaalsScaling = scaling14;
  monomer.intra14ChargeChargeScaling = scaling14;
  monomer.reactiveGroups.push_back(
      ReactiveGroup{.type = "epoxide", .atoms = {{"C1", 0}, {"C2", 1}, {"O", 2}}, .initialState = "closed"});
  monomer.reactiveGroups.push_back(ReactiveGroup{.type = "amine", .atoms = {{"N", 4}}, .initialState = "primary"});

  System system = System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {monomer}, {}, {2}, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  for (std::size_t m = 0; m < 2; ++m)
  {
    const double3 offset = m == 0 ? double3(10.0, 10.0, 10.0) : double3(10.0 - amine.x - 1.5, 10.0 - amine.y, 10.0 - amine.z);
    for (std::size_t i = 0; i < 5; ++i) atoms[m * 5 + i].position = offset + beads[i].position;
  }

  const auto product = [](const std::string& name) { return (name == "C_op" || name == "O_op" || name == "NH") ? 1.0 : 0.0; };
  PolymerLinkTable& table = system.polymerLinks;
  for (std::size_t a = 0; a < 8; ++a)
  {
    for (std::size_t b = a; b < 8; ++b)
    {
      const double n = product(names[a]) + product(names[b]);
      table.templates.bonds.push_back(
          {.types = {names[a], names[b]}, .type = BondType::Harmonic, .parameters = {96500.0 + 5000.0 * n, 1.47 - 0.01 * n}});
    }
  }
  for (std::size_t a = 0; a < 8; ++a)
  {
    for (std::size_t b = 0; b < 8; ++b)
    {
      for (std::size_t c = a; c < 8; ++c)
      {
        const double n = product(names[a]) + product(names[b]) + product(names[c]);
        table.templates.bends.push_back(
            {.types = {names[a], names[b], names[c]}, .type = BendType::Harmonic, .parameters = {62500.0 + 2000.0 * n, 112.0 - 1.5 * n}});
      }
    }
  }
  for (std::size_t a = 0; a < 8; ++a)
  {
    for (std::size_t b = 0; b < 8; ++b)
    {
      for (std::size_t c = 0; c < 8; ++c)
      {
        for (std::size_t d = 0; d < 8; ++d)
        {
          if (std::array<std::size_t, 4>{d, c, b, a} < std::array<std::size_t, 4>{a, b, c, d}) continue;
          const double n = product(names[a]) + product(names[b]) + product(names[c]) + product(names[d]);
          table.templates.torsions.push_back({.types = {names[a], names[b], names[c], names[d]},
                                              .type = TorsionType::TraPPE,
                                              .parameters = {0.0, 355.03 + 10.0 * n, -68.19, 791.32 + 20.0 * n}});
        }
      }
    }
  }
  table.templates.resolve(forceField);

  ReactionRule opening{};
  opening.name = "opening";
  opening.reactants = {{.label = "E", .type = "epoxide", .state = "closed"},
                       {.label = "A", .type = "amine", .state = "primary"}};
  opening.products = {{.state = "opened", .retype = {{"C1", "C_op"}, {"O", "O_op"}}},
                      {.state = "secondary", .retype = {{"N", "NH"}}}};
  opening.capture = std::array<RoleRef, 2>{RoleRef{"E", "C1"}, RoleRef{"A", "N"}};
  opening.formBonds = {{RoleRef{"E", "C1"}, RoleRef{"A", "N"}}};
  opening.breakBonds = {{RoleRef{"E", "C1"}, RoleRef{"E", "O"}}};
  table.scheme.rules = {opening};
  table.scheme.resolve(system.components, forceField);

  table.activate(system.components, system.numberOfMoleculesPerComponent);
  table.relaxationSteps = 100;
  table.currentStep = 1000;
  const std::array<std::size_t, 2> groups{table.groupIndex(0, 0, 0), table.groupIndex(0, 1, 1)};
  table.apply(0, groups, {}, {}, forceField, system.components, atoms, std::span<Molecule>(system.moleculeData),
              system.simulationBox, 0);
  table.rebuild(forceField, system.components, system.numberOfMoleculesPerComponent, atoms);
  return system;
}

std::vector<std::vector<double>> section(const std::string& data, std::string_view title)
{
  std::vector<std::vector<double>> rows{};
  std::istringstream stream(data);
  std::string line;
  bool inside = false;
  while (std::getline(stream, line))
  {
    if (line.starts_with(title)) { inside = true; continue; }
    if (!inside) continue;
    if (line.empty()) { if (!rows.empty()) break; continue; }
    if (std::isalpha(static_cast<unsigned char>(line.front()))) break;
    rows.push_back(numbers(line.substr(0, line.find('#'))));
  }
  return rows;
}
}  // namespace

TEST(lammps_export, polymer_overlay_is_merged_into_the_topology)
{
  System system = polymerSystem();
  const PolymerLinkTable& table = system.polymerLinks;
  ASSERT_EQ(table.numberOfBonds(), 1u);
  ASSERT_EQ(table.linkBonds.size(), 1u);
  ASSERT_FALSE(table.linkBends.empty());
  ASSERT_FALSE(table.linkTorsions.empty());
  ASSERT_FALSE(table.overrideBonds.empty());

  LAMMPS::ExportOptions options{};
  options.comment = "event frame test";
  const LAMMPS::Topology plain = LAMMPS::buildTopology(
      system.components, system.atomData, system.atomTags, system.atomDynamics, system.moleculeData, system.simulationBox,
      system.forceField, system.numberOfIntegerMoleculesPerComponent, system.framework, options);
  const LAMMPS::Topology merged =
      LAMMPS::buildTopology(system.components, system.atomData, system.atomTags, system.atomDynamics,
                            system.moleculeData, system.simulationBox, system.forceField,
                            system.numberOfIntegerMoleculesPerComponent, system.framework, options, &table);

  // the component topology is unchanged without the overlay; the overlay appends the link terms
  EXPECT_EQ(plain.bondList.size(), 8u);
  EXPECT_EQ(plain.angleList.size(), 8u);
  EXPECT_EQ(plain.dihedralList.size(), 4u);
  EXPECT_EQ(plain.polymerBonds, 0u);
  EXPECT_EQ(merged.bondList.size(), 8u + table.linkBonds.size());
  EXPECT_EQ(merged.angleList.size(), 8u + table.linkBends.size());
  EXPECT_EQ(merged.dihedralList.size(), 4u + table.linkTorsions.size());
  EXPECT_EQ(merged.polymerBonds, 1u);
  EXPECT_EQ(merged.polymerOverrides,
            table.overrideBonds.size() + table.overrideBends.size() + table.overrideTorsions.size());

  // the polymer bond joins the tail of the first molecule (atom 2) to the head of the second (atom 6), with the
  // CH_bb - CH2_bb template (r0 = 1.52); the retyped head-tail bond of the first molecule took the same template
  const LAMMPS::BondedEntry& link = merged.bondList.back();
  EXPECT_EQ(std::min(link.atoms[0], link.atoms[1]), 2u);
  EXPECT_EQ(std::max(link.atoms[0], link.atoms[1]), 6u);
  const LAMMPS::Term& linkTerm = merged.bonds.types[link.type - 1];
  EXPECT_EQ(linkTerm.style, "harmonic");
  const std::vector<double> linkCoefficients = numbers(linkTerm.coefficients);
  ASSERT_EQ(linkCoefficients.size(), 2u);
  EXPECT_NEAR(linkCoefficients[0], 0.5 * 106500.0 * Units::KelvinToEnergy * Units::EnergyToKCalPerMol, 1e-5);
  EXPECT_NEAR(linkCoefficients[1], 1.52, 1e-9);
  EXPECT_EQ(merged.bondList[0].type, link.type);
  EXPECT_NE(plain.bondList[0].type, link.type);
  // the retyped 1-2-3 bend of the first molecule (CH_bb central, one backbone type) took its product parameters
  const std::vector<double> plainBend = numbers(plain.angles.types[plain.angleList[0].type - 1].coefficients);
  const std::vector<double> mergedBend = numbers(merged.angles.types[merged.angleList[0].type - 1].coefficients);
  ASSERT_EQ(mergedBend.size(), 2u);
  EXPECT_NEAR(plainBend[1], 112.0, 1e-9);
  EXPECT_NEAR(mergedBend[1], 112.0 - 1.5 * 2.0, 1e-9);  // atoms 0-1-2: CH2_bb, CH_bb, CH2

  // the data file: the reacted atoms carry their product types, the bond count includes the polymer bond
  const std::string data = LAMMPS::writeDataFile(merged);
  EXPECT_NE(data.find("event frame test"), std::string::npos);
  EXPECT_NE(data.find(std::format("{} bonds\n", merged.bondList.size())), std::string::npos);
  const std::vector<std::vector<double>> atomRows = section(data, "Atoms");
  ASSERT_EQ(atomRows.size(), 10u);
  EXPECT_EQ(static_cast<int>(atomRows[0][2]), 3);  // molecule 1 head: CH2_bb
  EXPECT_EQ(static_cast<int>(atomRows[1][2]), 4);  // molecule 1 tail: CH_bb
  EXPECT_EQ(static_cast<int>(atomRows[5][2]), 3);  // molecule 2 head: CH2_bb
  EXPECT_EQ(static_cast<int>(atomRows[6][2]), 4);  // molecule 2 tail: CH_bb
  EXPECT_EQ(static_cast<int>(atomRows[2][2]), 2);  // untouched: CH2
  const std::vector<std::vector<double>> bondRows = section(data, "Bonds");
  ASSERT_EQ(bondRows.size(), merged.bondList.size());
  EXPECT_EQ(static_cast<std::size_t>(bondRows.back()[2]), link.atoms[0]);
  EXPECT_EQ(static_cast<std::size_t>(bondRows.back()[3]), link.atoms[1]);

  // the input script reports the merge; the ramp of the fresh bond is finished (no ramp note)
  const std::string input = LAMMPS::writeInputScript(merged);
  EXPECT_NE(input.find("polymer overlay merged: 1 polymer bonds"), std::string::npos);
  EXPECT_EQ(input.find("still ramped in"), std::string::npos);

  // with the ramp in progress the input script says so
  system.polymerLinks.currentStep = 50;
  const LAMMPS::Topology ramping =
      LAMMPS::buildTopology(system.components, system.atomData, system.atomTags, system.atomDynamics,
                            system.moleculeData, system.simulationBox, system.forceField,
                            system.numberOfIntegerMoleculesPerComponent, system.framework, options, &table);
  EXPECT_NE(LAMMPS::writeInputScript(ramping).find("still ramped in"), std::string::npos);
}

// A bond broken by a reaction ('BreakBonds'): the bond and the monomer angles and dihedrals through it leave the
// exported topology (LAMMPS derives the special neighbours from the bond list, so the exclusions follow), the
// polymer bond with its bends and torsions is appended as usual.
TEST(lammps_export, polymer_broken_bonds_are_removed_from_the_topology)
{
  System system = ringOpeningSystem();
  const PolymerLinkTable& table = system.polymerLinks;
  ASSERT_EQ(table.numberOfBonds(), 1u);
  ASSERT_EQ(table.numberOfBrokenBonds(), 1u);
  ASSERT_EQ(table.linkBonds.size(), 1u);

  LAMMPS::ExportOptions options{};
  const LAMMPS::Topology plain = LAMMPS::buildTopology(
      system.components, system.atomData, system.atomTags, system.atomDynamics, system.moleculeData,
      system.simulationBox, system.forceField, system.numberOfIntegerMoleculesPerComponent, system.framework, options);
  const LAMMPS::Topology merged =
      LAMMPS::buildTopology(system.components, system.atomData, system.atomTags, system.atomDynamics,
                            system.moleculeData, system.simulationBox, system.forceField,
                            system.numberOfIntegerMoleculesPerComponent, system.framework, options, &table);

  // two monomers: 5 bonds, 6 angles, 4 dihedrals each; the ring opening removes the bond 0-2, the angles 1-2-0,
  // 2-0-1, 3-0-2 and the dihedrals 3-0-2-1, 4-3-0-2 of the first
  EXPECT_EQ(plain.bondList.size(), 10u);
  EXPECT_EQ(plain.angleList.size(), 12u);
  EXPECT_EQ(plain.dihedralList.size(), 8u);
  EXPECT_EQ(merged.bondList.size(), 10u - 1u + table.linkBonds.size());
  EXPECT_EQ(merged.angleList.size(), 12u - 3u + table.linkBends.size());
  EXPECT_EQ(merged.dihedralList.size(), 8u - 2u + table.linkTorsions.size());
  EXPECT_EQ(merged.polymerBonds, 1u);
  EXPECT_EQ(merged.polymerBrokenTerms, 6u);

  // the broken bond (LAMMPS ids 1 and 3) is in neither the bond list nor any angle or dihedral as adjacent atoms
  const auto adjacent = [](const LAMMPS::BondedEntry& entry, std::size_t arity)
  {
    for (std::size_t i = 0; i + 1 < arity; ++i)
    {
      if ((entry.atoms[i] == 1u && entry.atoms[i + 1] == 3u) || (entry.atoms[i] == 3u && entry.atoms[i + 1] == 1u))
        return true;
    }
    return false;
  };
  for (const LAMMPS::BondedEntry& entry : merged.bondList) EXPECT_FALSE(adjacent(entry, 2));
  for (const LAMMPS::BondedEntry& entry : merged.angleList) EXPECT_FALSE(adjacent(entry, 3));
  for (const LAMMPS::BondedEntry& entry : merged.dihedralList) EXPECT_FALSE(adjacent(entry, 4));
  // the new bond C1 (id 1) - N of the second molecule (id 10) is present
  const LAMMPS::BondedEntry& link = merged.bondList.back();
  EXPECT_EQ(std::min(link.atoms[0], link.atoms[1]), 1u);
  EXPECT_EQ(std::max(link.atoms[0], link.atoms[1]), 10u);

  const std::string data = LAMMPS::writeDataFile(merged);
  EXPECT_NE(data.find(std::format("{} bonds\n", merged.bondList.size())), std::string::npos);
  const std::vector<std::vector<double>> bondRows = section(data, "Bonds");
  ASSERT_EQ(bondRows.size(), merged.bondList.size());
  const std::string input = LAMMPS::writeInputScript(merged);
  EXPECT_NE(input.find("6 monomer bonds, angles and dihedrals through broken bonds removed"), std::string::npos);
}

// Two components whose 1-4 van der Waals scalings differ cannot share one special_bonds factor: the global factor
// becomes zero and every 1-4 pair of every component goes into the pair list with its own scaling, the pairs of a
// component with the plain scaling pattern included.
TEST(lammps_export, non_uniform_14_scalings_put_every_14_pair_into_the_pair_list)
{
  ForceField forceField = chainForceField();
  nlohmann::json halfScaled = chainDefinition();
  halfScaled["Intra14VanDerWaalsScalingValue"] = 0.5;
  nlohmann::json fullScaled = chainDefinition();
  fullScaled["Intra14VanDerWaalsScalingValue"] = 1.0;
  Component half = readComponent(forceField, halfScaled, "half-chain");
  Component full = readComponent(forceField, fullScaled, "full-chain");

  const SimulationBox box(30.0, 30.0, 30.0);
  System system(forceField, box, false, 300.0, 1e5, 1.0, {}, {half, full}, {}, {1, 1}, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  for (std::size_t m = 0; m < 2; ++m)
  {
    const double3 offset = m == 0 ? double3(5.0, 5.0, 5.0) : double3(15.0, 15.0, 15.0);
    for (std::size_t i = 0; i < 5; ++i) atoms[m * 5 + i].position = offset + half.atoms[i].position;
  }

  LAMMPS::ExportOptions options{};
  options.dataFile = "mixture.data";
  LAMMPS::ExportFiles files = LAMMPS::exportSystem(
      system.components, system.atomData, system.atomTags, system.atomDynamics, system.moleculeData,
      system.simulationBox, system.forceField, system.numberOfIntegerMoleculesPerComponent, system.framework, options);

  EXPECT_NE(files.input.find("special_bonds lj 0.0 0.0 0"), std::string::npos) << files.input;
  // a five-bead chain has two 1-4 pairs; both molecules list theirs
  std::size_t pairLines = 0;
  std::size_t halfScaledLines = 0;
  std::istringstream stream(files.pairList);
  for (std::string line; std::getline(stream, line);)
  {
    if (line.empty() || line.starts_with("#")) continue;
    ++pairLines;
    if (line.starts_with("1 4 ") || line.starts_with("2 5 ")) ++halfScaledLines;
  }
  EXPECT_EQ(pairLines, 4uz) << files.pairList;
  EXPECT_EQ(halfScaledLines, 2uz) << files.pairList;
}

// A data file of one bonded pair that straddles the periodic boundary without image flags, with a Wolf pair style:
// the pair is joined across the boundary (it was left 19 Angstrom apart), the damping alpha that comes first in
// 'lj/cut/coul/wolf alpha rvdw rc' is the damping parameter and not the VDW cut-off, and unit systems whose lengths
// are not Angstrom are refused rather than converted in their energies only.
TEST(lammps_export, reader_joins_unflagged_molecules_and_reads_wolf_alpha)
{
  constexpr std::string_view data = R"(LAMMPS data

2 atoms
1 bonds
2 atom types
1 bond types

0.0 20.0 xlo xhi
0.0 20.0 ylo yhi
0.0 20.0 zlo zhi

Masses

1 12.0
2 16.0

Atoms # full

1 1 1 0.4 0.5 5.0 5.0 0 0 0
2 1 2 -0.4 19.5 5.0 5.0 0 0 0

Bonds

1 1 1 2
)";
  auto script = [](std::string_view units)
  {
    return std::format(R"(units {}
atom_style full
pair_style lj/cut/coul/wolf 0.2 10.0 12.0
pair_coeff 1 1 0.1 3.0
pair_coeff 2 2 0.2 3.1
pair_modify mix arithmetic
bond_style harmonic
bond_coeff 1 300.0 1.0
read_data pair.data
)",
                       units);
  };
  TemporaryDirectory directory;
  const std::filesystem::path dataPath = directory.path / "pair.data";
  const std::filesystem::path inputPath = directory.path / "pair.in";
  std::ofstream(dataPath) << data;
  std::ofstream(inputPath) << script("real");

  const LAMMPS::ReadResult read = LAMMPS::readDataFile(dataPath, inputPath);
  ASSERT_EQ(read.positions.size(), 2u);
  const double dx = read.positions[1][0] - read.positions[0][0];
  EXPECT_NEAR(std::abs(dx), 1.0, 1e-9);
  EXPECT_NEAR(read.forceField["CutOffVDW"].get<double>(), 10.0, 1e-12);
  EXPECT_NEAR(read.forceField["CutOffCoulomb"].get<double>(), 12.0, 1e-12);
  EXPECT_EQ(read.simulation["Systems"][0]["ChargeMethod"], "Wolf");
  EXPECT_NEAR(read.forceField["EwaldParameters"][0].get<double>(), 0.2, 1e-12);

  std::ofstream(inputPath) << script("si");
  EXPECT_THROW(static_cast<void>(LAMMPS::readDataFile(dataPath, inputPath)), std::runtime_error);
}

// A charged system whose VDW style has no fused coul variant (here morse) runs under pair_style hybrid/overlay: the
// pair coefficients need their sub-style and go to the input script. The data file used to carry PairIJ Coeffs
// without it, and read_data stopped with "Pair coeff for hybrid has invalid style".
TEST(lammps_export, hybrid_overlay_keeps_the_pair_coefficients_out_of_the_data_file)
{
  LAMMPS::Topology topology{};
  topology.masses = {{"C", 12.0}};
  topology.pairs.push_back(LAMMPS::PairEntry{1, 1, LAMMPS::PairTerm{"morse", "0.1 1.5 3.0"}, ""});
  topology.useCharge = true;
  topology.chargeMethod = ForceField::ChargeMethod::Ewald;

  const std::string data = LAMMPS::writeDataFile(topology);
  const std::string script = LAMMPS::writeInputScript(topology);
  EXPECT_EQ(data.find("PairIJ Coeffs"), std::string::npos);
  EXPECT_NE(script.find("pair_style hybrid/overlay"), std::string::npos);
  EXPECT_NE(script.find("pair_coeff 1 1 morse 0.1 1.5 3.0"), std::string::npos);

  // a fused style keeps them in the data file
  topology.pairs.front().term = LAMMPS::PairTerm{"lj/cut", "0.1 3.0"};
  EXPECT_NE(LAMMPS::writeDataFile(topology).find("PairIJ Coeffs"), std::string::npos);
}

// The reader's bonded and pair-style edge cases:
// - a 'zero' bond without r0 is a FIXED bond at the length of the coordinates (it was FIXED at 0 A);
// - the Urey-Bradley part of a charmm angle becomes a Urey-Bradley potential (it was dropped), and a charmm angle
//   with K = 0 (how RASPA exports a Urey-Bradley term) adds no second bend on the triple;
// - two dihedral types on one quadruple are summed into one cosine series (the component refused the second as an
//   ambiguous definition);
// - under hybrid/overlay the damping alpha of coul/wolf is not read as the VDW cut-off.
TEST(lammps_export, reader_handles_zero_styles_urey_bradley_multi_term_dihedrals_and_hybrid_wolf)
{
  constexpr std::string_view data = R"(LAMMPS data

4 atoms
3 bonds
3 angles
2 dihedrals
1 atom types
1 bond types
2 angle types
2 dihedral types

0.0 20.0 xlo xhi
0.0 20.0 ylo yhi
0.0 20.0 zlo zhi

Masses

1 12.0

Atoms # full

1 1 1 0.1 5.0 5.0 5.0 0 0 0
2 1 1 -0.1 6.5 5.0 5.0 0 0 0
3 1 1 0.1 7.0 6.4 5.0 0 0 0
4 1 1 -0.1 8.5 6.4 5.5 0 0 0

Bonds

1 1 1 2
2 1 2 3
3 1 3 4

Angles

1 1 1 2 3
2 2 1 2 3
3 1 2 3 4

Dihedrals

1 1 1 2 3 4
2 2 1 2 3 4
)";
  constexpr std::string_view script = R"(units real
atom_style full
pair_style hybrid/overlay coul/wolf 0.25 12.0 lj/cut 10.0
pair_coeff 1 1 lj/cut 0.1 3.0
pair_modify mix arithmetic
bond_style zero
bond_coeff 1
angle_style charmm
angle_coeff 1 50.0 109.5 0.0 0.0
angle_coeff 2 0.0 0.0 20.0 2.5
dihedral_style charmm
dihedral_coeff 1 1.0 1 0 0.0
dihedral_coeff 2 0.5 3 180 0.0
read_data chain.data
)";
  TemporaryDirectory directory;
  const std::filesystem::path dataPath = directory.path / "chain.data";
  const std::filesystem::path inputPath = directory.path / "chain.in";
  std::ofstream(dataPath) << data;
  std::ofstream(inputPath) << script;

  const LAMMPS::ReadResult read = LAMMPS::readDataFile(dataPath, inputPath);
  EXPECT_NEAR(read.forceField["CutOffVDW"].get<double>(), 10.0, 1e-12);
  EXPECT_NEAR(read.forceField["CutOffCoulomb"].get<double>(), 12.0, 1e-12);
  EXPECT_EQ(read.simulation["Systems"][0]["ChargeMethod"], "Wolf");
  EXPECT_NEAR(read.forceField["EwaldParameters"][0].get<double>(), 0.25, 1e-12);

  ASSERT_EQ(read.components.size(), 1u);
  const nlohmann::json& definition = read.components[0].definition;
  ASSERT_EQ(definition["Bonds"].size(), 3u);
  EXPECT_EQ(definition["Bonds"][0][1], "FIXED");
  EXPECT_NEAR(definition["Bonds"][0][2][0].get<double>(), 1.5, 1e-9);

  EXPECT_EQ(definition["Bends"].size(), 2u);
  ASSERT_TRUE(definition.contains("UreyBradleys"));
  ASSERT_EQ(definition["UreyBradleys"].size(), 1u);
  EXPECT_EQ(definition["UreyBradleys"][0][1], "HARMONIC");
  EXPECT_NEAR(definition["UreyBradleys"][0][2][1].get<double>(), 2.5, 1e-12);

  ASSERT_EQ(definition["Torsions"].size(), 1u);
  EXPECT_EQ(definition["Torsions"][0][1], "TRAPPE_EXTENDED");
  const std::vector<double> c = definition["Torsions"][0][2].get<std::vector<double>>();
  ASSERT_EQ(c.size(), 5u);
  EXPECT_NEAR(c[1] / c[0], 1.0 / 1.5, 1e-12);
  EXPECT_NEAR(c[3] / c[0], -0.5 / 1.5, 1e-12);
  EXPECT_NEAR(c[2], 0.0, 1e-12);
}

// A multi-term charmm dihedral with an n = 0 (constant) and an n = 5 term is summed into one cosine series (a
// POLYNOMIAL, beyond the n <= 4 of TRAPPE_EXTENDED); terms that are no cosine series (n = 6, a general phase) are
// kept as improper torsions on the same atoms instead of being dropped. A plain cut-off Coulomb pair style
// (lj/cut/coul/cut, no kspace_style) is RASPA's 'Coulomb', not an Ewald sum.
TEST(lammps_export, reader_keeps_every_dihedral_term_and_reads_cut_off_coulomb)
{
  constexpr std::string_view data = R"(LAMMPS data

4 atoms
3 bonds
4 dihedrals
1 atom types
1 bond types
4 dihedral types

0.0 20.0 xlo xhi
0.0 20.0 ylo yhi
0.0 20.0 zlo zhi

Masses

1 12.0

Atoms # full

1 1 1 0.1 5.0 5.0 5.0 0 0 0
2 1 1 -0.1 6.5 5.0 5.0 0 0 0
3 1 1 0.1 7.0 6.4 5.0 0 0 0
4 1 1 -0.1 8.5 6.4 5.5 0 0 0

Bonds

1 1 1 2
2 1 2 3
3 1 3 4

Dihedrals

1 1 1 2 3 4
2 2 1 2 3 4
3 3 1 2 3 4
4 4 1 2 3 4
)";
  constexpr std::string_view script = R"(units real
atom_style full
pair_style lj/cut/coul/cut 10.0 12.0
pair_coeff 1 1 0.1 3.0
pair_modify mix arithmetic
bond_style harmonic
bond_coeff 1 300.0 1.5
dihedral_style charmm
dihedral_coeff 1 1.0 0 0 0.0
dihedral_coeff 2 1.0 5 0 0.0
dihedral_coeff 3 0.5 6 0 0.0
dihedral_coeff 4 0.2 2 60 0.0
read_data chain.data
)";
  TemporaryDirectory directory;
  const std::filesystem::path dataPath = directory.path / "chain.data";
  const std::filesystem::path inputPath = directory.path / "chain.in";
  std::ofstream(dataPath) << data;
  std::ofstream(inputPath) << script;

  const LAMMPS::ReadResult read = LAMMPS::readDataFile(dataPath, inputPath);
  EXPECT_EQ(read.simulation["Systems"][0]["ChargeMethod"], "Coulomb");
  EXPECT_FALSE(read.forceField.contains("EwaldPrecision"));

  ASSERT_EQ(read.components.size(), 1u);
  const nlohmann::json& definition = read.components[0].definition;
  ASSERT_EQ(definition["Torsions"].size(), 1u);
  EXPECT_EQ(definition["Torsions"][0][1], "POLYNOMIAL");
  // 2K (n = 0) + K [1 + cos(5 phi)] = 3K + K T_5(cos phi) = K (3 + 5x - 20x^3 + 16x^5)
  const std::vector<double> p = definition["Torsions"][0][2].get<std::vector<double>>();
  ASSERT_EQ(p.size(), 6u);
  EXPECT_NEAR(p[0] / p[5], 3.0 / 16.0, 1e-12);
  EXPECT_NEAR(p[1] / p[5], 5.0 / 16.0, 1e-12);
  EXPECT_NEAR(p[2], 0.0, 1e-9);
  EXPECT_NEAR(p[3] / p[5], -20.0 / 16.0, 1e-12);
  EXPECT_NEAR(p[4], 0.0, 1e-9);

  ASSERT_TRUE(definition.contains("ImproperTorsions"));
  ASSERT_EQ(definition["ImproperTorsions"].size(), 2u);
  EXPECT_EQ(definition["ImproperTorsions"][0][1], "CVFF");
  EXPECT_NEAR(definition["ImproperTorsions"][0][2][1].get<double>(), 6.0, 1e-12);
  EXPECT_EQ(definition["ImproperTorsions"][1][1], "CVFF");
  EXPECT_NEAR(definition["ImproperTorsions"][1][2][2].get<double>(), 60.0, 1e-12);
}

// With kspace_style ewald the long-range Coulomb style is an Ewald sum with the kspace accuracy as its precision.
TEST(lammps_export, reader_takes_kspace_long_range_coulomb_as_ewald)
{
  constexpr std::string_view data = R"(LAMMPS data

2 atoms
1 atom types

0.0 20.0 xlo xhi
0.0 20.0 ylo yhi
0.0 20.0 zlo zhi

Masses

1 12.0

Atoms # full

1 1 1 0.1 5.0 5.0 5.0
2 2 1 -0.1 9.0 5.0 5.0
)";
  constexpr std::string_view script = R"(units real
atom_style full
pair_style lj/cut/coul/long 12.0
pair_coeff 1 1 0.1 3.0
kspace_style ewald 1e-6
read_data pair.data
)";
  TemporaryDirectory directory;
  const std::filesystem::path dataPath = directory.path / "pair.data";
  const std::filesystem::path inputPath = directory.path / "pair.in";
  std::ofstream(dataPath) << data;
  std::ofstream(inputPath) << script;

  const LAMMPS::ReadResult read = LAMMPS::readDataFile(dataPath, inputPath);
  EXPECT_EQ(read.simulation["Systems"][0]["ChargeMethod"], "Ewald");
  ASSERT_TRUE(read.forceField.contains("EwaldPrecision"));
  EXPECT_NEAR(read.forceField["EwaldPrecision"].get<double>(), 1e-6, 1e-18);
}

// 'fix shake' names the bonds and angles LAMMPS holds as constraints: they are read as FIXED terms at the
// equilibrium values of their harmonic styles (not at the lengths of the geometry), which the dynamics of RASPA
// hold with SHAKE/RATTLE. A bond is named by its type, or by the type or mass of one of its atoms; an angle is
// constrained only between two constrained bonds.
TEST(lammps_export, reader_turns_fix_shake_into_fixed_bonds_and_bends)
{
  const std::string data = R"(LAMMPS data file

4 atoms
3 bonds
3 angles
3 atom types
2 bond types
2 angle types

0.0 20.0 xlo xhi
0.0 20.0 ylo yhi
0.0 20.0 zlo zhi

Masses

1 15.9994
2 1.008
3 12.011

Pair Coeffs # lj/cut

1 0.15 3.15
2 0.0 1.0
3 0.1 3.5

Bond Coeffs # harmonic

1 450.0 0.9572
2 320.0 1.43

Angle Coeffs # harmonic

1 55.0 104.52
2 50.0 108.5

Atoms # molecular

1 1 1 5.0 5.0 5.0
2 1 2 6.0 5.0 5.0
3 1 2 4.7 5.95 5.0
4 1 3 5.0 5.0 6.43

Bonds

1 1 1 2
2 1 1 3
3 2 1 4

Angles

1 1 2 1 3
2 2 2 1 4
3 2 3 1 4
)";
  const auto read = [&](const std::string& fix)
  {
    TemporaryDirectory directory;
    const std::filesystem::path dataPath = directory.path / "shake.data";
    const std::filesystem::path inputPath = directory.path / "shake.in";
    std::ofstream(dataPath) << data;
    std::ofstream(inputPath) << "units real\natom_style molecular\npair_style lj/cut 9.0\nbond_style harmonic\n"
                                "angle_style harmonic\nread_data shake.data\n"
                             << fix << "\n";
    return LAMMPS::readDataFile(dataPath, inputPath);
  };
  const auto fixedBonds = [](const nlohmann::json& definition)
  {
    std::size_t count{};
    for (const nlohmann::json& bond : definition["Bonds"])
    {
      if (bond[1] != "FIXED") continue;
      ++count;
      EXPECT_NEAR(bond[2][0].get<double>(), 0.9572, 1e-12);
    }
    return count;
  };

  // by bond and angle type
  {
    const LAMMPS::ReadResult result = read("fix constraints all shake 1.0e-6 50 0 b 1 a 1 2");
    ASSERT_EQ(result.components.size(), 1u);
    const nlohmann::json& definition = result.components[0].definition;
    ASSERT_EQ(definition["Bonds"].size(), 3u);
    EXPECT_EQ(fixedBonds(definition), 2u);
    // the angle between the two constrained bonds is held; those of type 2 have the free C-O bond as an arm
    std::size_t fixedBends{};
    for (const nlohmann::json& bend : definition["Bends"])
    {
      if (bend[1] != "FIXED") continue;
      ++fixedBends;
      EXPECT_NEAR(bend[2][0].get<double>(), 104.52, 1e-12);
    }
    EXPECT_EQ(fixedBends, 1u);
    EXPECT_EQ(definition["Bends"].size(), 3u);
    const nlohmann::json& entry = result.simulation["Components"][0];
    EXPECT_DOUBLE_EQ(entry["ConstraintTolerance"].get<double>(), 1.0e-6);
    EXPECT_EQ(entry["ConstraintMaximumIterations"].get<std::size_t>(), 50u);
  }
  // by the mass of the hydrogen atoms, and by their type
  for (const std::string fix : {"fix constraints all shake 1.0e-4 20 0 m 1.0", "fix constraints all rattle 1.0e-4 20 0 t 2"})
  {
    const LAMMPS::ReadResult result = read(fix);
    ASSERT_EQ(result.components.size(), 1u);
    const nlohmann::json& definition = result.components[0].definition;
    EXPECT_EQ(fixedBonds(definition), 2u) << fix;
    for (const nlohmann::json& bend : definition["Bends"]) EXPECT_NE(bend[1], "FIXED") << fix;
  }
  // without the fix nothing is constrained
  EXPECT_EQ(fixedBonds(read("").components[0].definition), 0u);
}

// The run of a LAMMPS script is read with its force field: 'timestep', 'run' and the fixes that integrate and hold
// the temperature and the pressure become the molecular-dynamics keys of the simulation, in the units of RASPA
// (picoseconds and Pascal from the femtoseconds and atmospheres of 'real', the picoseconds and bar of 'metal').
TEST(lammps_export, reader_turns_the_integrating_fixes_into_the_ensemble_of_the_simulation)
{
  const std::string data = R"(LAMMPS data file

2 atoms
1 atom types

0.0 30.0 xlo xhi
0.0 30.0 ylo yhi
0.0 30.0 zlo zhi

Masses

1 39.948

Pair Coeffs # lj/cut

1 0.238 3.405

Atoms # molecular

1 1 1 5.0 5.0 5.0
2 2 1 15.0 15.0 15.0
)";
  const auto read = [&](const std::string& units, const std::string& commands)
  {
    TemporaryDirectory directory;
    const std::filesystem::path dataPath = directory.path / "run.data";
    const std::filesystem::path inputPath = directory.path / "run.in";
    std::ofstream(dataPath) << data;
    std::ofstream(inputPath) << "units " << units << "\natom_style molecular\npair_style lj/cut 9.0\n"
                             << "read_data run.data\n"
                             << commands << "\n";
    return LAMMPS::readDataFile(dataPath, inputPath);
  };

  // Nose-Hoover NVT, the temperature through a variable, an equilibration run before the production
  {
    const LAMMPS::ReadResult result = read(
        "real", "variable T equal 350.0\ntimestep 2.0\nfix 1 all nvt temp ${T} v_T 100.0 tchain 3\nrun 5000\nrun 20000");
    const nlohmann::json& system = result.simulation["Systems"][0];
    EXPECT_EQ(result.simulation["SimulationType"], "MolecularDynamics");
    EXPECT_EQ(result.simulation["NumberOfEquilibrationCycles"].get<std::size_t>(), 5000u);
    EXPECT_EQ(result.simulation["NumberOfProductionCycles"].get<std::size_t>(), 20000u);
    EXPECT_EQ(system["Ensemble"], "NVT");
    EXPECT_DOUBLE_EQ(system["ExternalTemperature"].get<double>(), 350.0);
    EXPECT_NEAR(system["TimeStep"].get<double>(), 0.002, 1e-15);
    EXPECT_NEAR(system["TimeScaleParameterThermostat"].get<double>(), 0.1, 1e-15);
    EXPECT_EQ(system["ThermostatChainLength"].get<std::size_t>(), 3u);
    EXPECT_FALSE(system.contains("Thermostat"));
  }
  // fix nve with fix langevin: the 'damp' time is the inverse of the friction
  {
    const LAMMPS::ReadResult result =
        read("real", "fix integrate all nve\nfix bath all langevin 300.0 300.0 500.0 48279\nrun 1000");
    const nlohmann::json& system = result.simulation["Systems"][0];
    EXPECT_EQ(system["Ensemble"], "NVT");
    EXPECT_EQ(system["Thermostat"], "Langevin");
    EXPECT_NEAR(system["LangevinFriction"].get<double>(), 2.0, 1e-12);
    EXPECT_DOUBLE_EQ(system["ExternalTemperature"].get<double>(), 300.0);
    // the default time step of 'real' units is one femtosecond
    EXPECT_NEAR(system["TimeStep"].get<double>(), 0.001, 1e-15);
  }
  // fix nve alone is the microcanonical ensemble; 'run 0' is no run
  {
    const LAMMPS::ReadResult result = read("real", "fix 1 all nve\nrun 0");
    EXPECT_EQ(result.simulation["Systems"][0]["Ensemble"], "NVE");
    EXPECT_FALSE(result.simulation.contains("NumberOfEquilibrationCycles"));
  }
  // fix npt in 'metal' units: bar and picoseconds
  {
    const LAMMPS::ReadResult result = read("metal", "fix 1 all npt temp 300 300 0.1 iso 1.0 1.0 1.0 pchain 2\nrun 100");
    const nlohmann::json& system = result.simulation["Systems"][0];
    EXPECT_EQ(system["Ensemble"], "NPT");
    EXPECT_NEAR(system["ExternalPressure"].get<double>(), 1.0e5, 1e-6);
    EXPECT_NEAR(system["TimeScaleParameterBarostat"].get<double>(), 1.0, 1e-15);
    EXPECT_EQ(system["BarostatChainLength"].get<std::size_t>(), 2u);
    EXPECT_NEAR(system["TimeStep"].get<double>(), 0.001, 1e-15);
  }
  // what is not converted is said: a temperature ramp, a group, another thermostat
  {
    const LAMMPS::ReadResult result =
        read("real", "fix 1 mobile nvt temp 100.0 300.0 100.0\nfix 2 all temp/berendsen 300 300 100\nrun 10");
    EXPECT_DOUBLE_EQ(result.simulation["Systems"][0]["ExternalTemperature"].get<double>(), 300.0);
    const auto warned = [&](std::string_view text)
    {
      return std::ranges::any_of(result.warnings, [&](const std::string& warning) { return warning.contains(text); });
    };
    EXPECT_TRUE(warned("ramp"));
    EXPECT_TRUE(warned("group 'mobile'"));
    EXPECT_TRUE(warned("temp/berendsen is not converted"));
  }
  // a script without an integrating fix stays the Monte Carlo input it was
  {
    const LAMMPS::ReadResult result = read("real", "timestep 2.0\nrun 100");
    EXPECT_EQ(result.simulation["SimulationType"], "MonteCarlo");
    EXPECT_FALSE(result.simulation["Systems"][0].contains("Ensemble"));
  }
}

// The configuration of the data file is what the converted simulation starts from: the positions of every
// component, molecule after molecule in the atom order of its template, each molecule in one piece (also one that
// the file has wrapped across the boundary, with image flags or without), relative to the origin of the box.
TEST(lammps_export, reader_keeps_the_configuration_of_the_data_file_as_the_start_of_the_simulation)
{
  // two dimers and two single atoms, the molecules interleaved; the second dimer lies across the x boundary
  const std::string data = R"(LAMMPS data file

6 atoms
2 bonds
2 atom types
1 bond types

-5.0 15.0 xlo xhi
0.0 20.0 ylo yhi
0.0 20.0 zlo zhi

Masses

1 15.0
2 39.948

Pair Coeffs # lj/cut

1 0.2 3.75
2 0.238 3.405

Bond Coeffs # harmonic

1 300.0 1.54

Atoms # molecular

1 1 1 2.0 3.0 4.0
5 3 2 9.0 9.0 9.0
2 1 1 3.54 3.0 4.0
3 2 1 14.5 10.0 10.0
6 4 2 1.0 12.0 3.0
4 2 1 -3.96 10.0 10.0

Bonds

1 1 1 2
2 1 3 4
)";
  TemporaryDirectory directory;
  const std::filesystem::path dataPath = directory.path / "start.data";
  const std::filesystem::path inputPath = directory.path / "start.in";
  std::ofstream(dataPath) << data;
  std::ofstream(inputPath) << "units real\natom_style molecular\npair_style lj/cut 9.0\nbond_style harmonic\n"
                              "read_data start.data\n";
  const LAMMPS::ReadResult result = LAMMPS::readDataFile(dataPath, inputPath);
  ASSERT_EQ(result.components.size(), 2u);

  const nlohmann::json& system = result.simulation["Systems"][0];
  EXPECT_EQ(system["RestartFileName"], "initial_configuration");
  for (const nlohmann::json& entry : result.simulation["Components"])
  {
    EXPECT_EQ(entry["CreateNumberOfMolecules"].get<std::size_t>(), 0u);
  }

  const auto positionsOf = [&](std::size_t atomsPerMolecule)
  {
    for (const LAMMPS::ReadComponent& component : result.components)
    {
      if (component.atomsPerMolecule == atomsPerMolecule)
        return result.configuration[component.name].get<std::vector<std::array<double, 3>>>();
    }
    return std::vector<std::array<double, 3>>{};
  };
  const auto expectPosition = [](const std::array<double, 3>& position, double x, double y, double z)
  {
    EXPECT_NEAR(position[0], x, 1e-12);
    EXPECT_NEAR(position[1], y, 1e-12);
    EXPECT_NEAR(position[2], z, 1e-12);
  };

  // the dimers: atoms 1-2, then 3-4, shifted by the origin of the box (x from -5)
  const std::vector<std::array<double, 3>> dimers = positionsOf(2);
  ASSERT_EQ(dimers.size(), 4u);
  expectPosition(dimers[0], 7.0, 3.0, 4.0);
  expectPosition(dimers[1], 8.54, 3.0, 4.0);
  expectPosition(dimers[2], 19.5, 10.0, 10.0);
  // atom 4 was wrapped to the other side of the box: it is put back next to atom 3
  expectPosition(dimers[3], 21.04, 10.0, 10.0);

  // the single atoms, in the order of their molecule ids
  const std::vector<std::array<double, 3>> atoms = positionsOf(1);
  ASSERT_EQ(atoms.size(), 2u);
  expectPosition(atoms[0], 14.0, 9.0, 9.0);
  expectPosition(atoms[1], 6.0, 12.0, 3.0);

  // the files of the converted input
  LAMMPS::writeRaspaInput(result, directory.path / "converted");
  EXPECT_TRUE(std::filesystem::exists(directory.path / "converted" / "initial_configuration.json"));
}

TEST(lammps_export, reader_carries_the_velocities_of_the_data_file_next_to_the_positions)
{
  // a dimer and a single atom, the atoms out of order; velocities in Angstrom per femtosecond ('real')
  const std::string data = R"(LAMMPS data file

3 atoms
1 bonds
2 atom types
1 bond types

0.0 20.0 xlo xhi
0.0 20.0 ylo yhi
0.0 20.0 zlo zhi

Masses

1 15.0
2 39.948

Pair Coeffs # lj/cut

1 0.2 3.75
2 0.238 3.405

Bond Coeffs # harmonic

1 300.0 1.54

Atoms # molecular

1 1 1 2.0 3.0 4.0
3 2 2 9.0 9.0 9.0
2 1 1 3.54 3.0 4.0

Velocities

3 0.007 0.008 0.009
1 0.001 0.002 0.003
2 -0.004 0.005 -0.006

Bonds

1 1 1 2
)";
  TemporaryDirectory directory;
  const std::filesystem::path dataPath = directory.path / "start.data";
  const std::filesystem::path inputPath = directory.path / "start.in";
  std::ofstream(dataPath) << data;
  const std::string script = "atom_style molecular\npair_style lj/cut 9.0\nbond_style harmonic\nread_data start.data\n";
  const auto velocitiesOf = [](const LAMMPS::ReadResult& result, std::size_t atomsPerMolecule)
  {
    for (const LAMMPS::ReadComponent& component : result.components)
    {
      if (component.atomsPerMolecule == atomsPerMolecule)
        return result.configuration["Velocities"][component.name].get<std::vector<std::array<double, 3>>>();
    }
    return std::vector<std::array<double, 3>>{};
  };
  const auto expectVelocity = [](const std::array<double, 3>& velocity, double x, double y, double z)
  {
    EXPECT_NEAR(velocity[0], x, 1e-12);
    EXPECT_NEAR(velocity[1], y, 1e-12);
    EXPECT_NEAR(velocity[2], z, 1e-12);
  };

  // 'real': Angstrom per femtosecond, a thousand times that per picosecond; one velocity per position
  {
    std::ofstream(inputPath) << "units real\n" << script;
    const LAMMPS::ReadResult result = LAMMPS::readDataFile(dataPath, inputPath);
    ASSERT_TRUE(result.configuration.contains("Velocities"));
    const std::vector<std::array<double, 3>> dimer = velocitiesOf(result, 2);
    ASSERT_EQ(dimer.size(), 2u);
    expectVelocity(dimer[0], 1.0, 2.0, 3.0);
    expectVelocity(dimer[1], -4.0, 5.0, -6.0);
    const std::vector<std::array<double, 3>> atom = velocitiesOf(result, 1);
    ASSERT_EQ(atom.size(), 1u);
    expectVelocity(atom[0], 7.0, 8.0, 9.0);
    for (const LAMMPS::ReadComponent& component : result.components)
    {
      EXPECT_EQ(result.configuration["Velocities"][component.name].size(), result.configuration[component.name].size());
    }
  }
  // 'metal': Angstrom per picosecond already
  {
    std::ofstream(inputPath) << "units metal\n" << script;
    const LAMMPS::ReadResult result = LAMMPS::readDataFile(dataPath, inputPath);
    expectVelocity(velocitiesOf(result, 1)[0], 0.007, 0.008, 0.009);
  }
  // a script that draws its velocities does not start from those of the file
  {
    std::ofstream(inputPath) << "units real\n" << script << "velocity all create 300.0 4928459\n";
    const LAMMPS::ReadResult result = LAMMPS::readDataFile(dataPath, inputPath);
    EXPECT_FALSE(result.configuration.contains("Velocities"));
    EXPECT_TRUE(std::ranges::any_of(result.warnings, [](const std::string& warning)
                                    { return warning.contains("velocity ... create"); }));
  }
}

// A molecular data file without an Atoms style comment takes the columns of the script's 'atom_style' (it was read
// as 'full', the molecule id as a charge, every coordinate one column off); a variable whose value names itself is
// expanded once (it was expanded forever); and the angles and dihedrals that the file leaves out, which LAMMPS
// evaluates as no force, get potentials without energy: without them the component was refused by RASPA.
TEST(lammps_export, reader_takes_the_atom_style_of_the_script_and_completes_the_bond_graph)
{
  const std::string data = R"(LAMMPS data file

4 atoms
3 bonds
2 atom types
1 bond types

0.0 20.0 xlo xhi
0.0 20.0 ylo yhi
0.0 20.0 zlo zhi

Masses

1 12.0
2 16.0

Pair Coeffs

1 0.1 3.4
2 0.2 3.0

Bond Coeffs

1 300.0 1.5

Atoms

1 1 1 5.0 5.0 5.0 0 0 0
2 1 1 6.5 5.0 5.0 0 0 0
3 1 2 7.2 6.2 5.0 0 0 0
4 1 1 8.7 6.2 5.0 0 0 0

Bonds

1 1 1 2
2 1 2 3
3 1 3 4
)";
  const std::string input = R"(units real
atom_style molecular
variable a string ${a}/out
variable s equal 2.0
pair_style lj/cut 12.0
bond_style harmonic
timestep $s
read_data chain.data
)";
  TemporaryDirectory directory;
  const std::filesystem::path dataPath = directory.path / "chain.data";
  const std::filesystem::path inputPath = directory.path / "chain.in";
  std::ofstream(dataPath) << data;
  std::ofstream(inputPath) << input;

  const LAMMPS::ReadResult read = LAMMPS::readDataFile(dataPath, inputPath);
  ASSERT_EQ(read.positions.size(), 4u);
  EXPECT_NEAR(read.positions[1][0], 6.5, 1e-9);
  EXPECT_NEAR(read.positions[2][1], 6.2, 1e-9);
  ASSERT_EQ(read.components.size(), 1u);
  const nlohmann::json &definition = read.components[0].definition;
  ASSERT_EQ(definition["Bends"].size(), 2u);
  ASSERT_EQ(definition["Torsions"].size(), 1u);

  // (the pseudo atoms are named after the LAMMPS types)
  const ForceField forceField({{"T1", false, 12.0, 0.0, 0.0, 6, true}, {"T2", false, 16.0, 0.0, 0.0, 8, true}},
                              {{120.0, 3.4}, {80.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0,
                              false, false, false);
  Component reread = readComponent(forceField, definition, "chain-without-angles");
  EXPECT_EQ(reread.intraMolecularPotentials.bends.size(), 2u);
  EXPECT_EQ(reread.intraMolecularPotentials.torsions.size(), 1u);
}

// The class2 bond-angle coefficients of a term that names its angle from the other end: N1 and r1 belong to the
// first bond of the angle as it is written, so the two bonds change places.
TEST(lammps_export, class2_bond_bend_named_from_the_other_end_exchanges_its_bonds)
{
  const BondBendPotential bondBend({2, 1, 0}, BondBendType::CVFF, {109.5, 4000.0, 1.0, 9000.0, 1.5});
  const std::optional<std::string> forward = LAMMPS::bondBendClass2(bondBend, 109.5);
  const std::optional<std::string> reversed = LAMMPS::bondBendClass2(bondBend, 109.5, true);
  ASSERT_TRUE(forward.has_value());
  ASSERT_TRUE(reversed.has_value());
  const auto values = [](const std::string& text)
  {
    std::istringstream stream(text);
    std::vector<double> numbers{};
    for (double value; stream >> value;) numbers.push_back(value);
    return numbers;
  };
  const std::vector<double> f = values(*forward), r = values(*reversed);
  ASSERT_EQ(f.size(), 4uz);
  ASSERT_EQ(r.size(), 4uz);
  EXPECT_DOUBLE_EQ(r[0], f[1]);
  EXPECT_DOUBLE_EQ(r[1], f[0]);
  EXPECT_DOUBLE_EQ(r[2], f[3]);
  EXPECT_DOUBLE_EQ(r[3], f[2]);
  EXPECT_NE(f[0], f[1]);
}

// 'dihedral_style harmonic' takes any multiplicity, and GAFF and CHARMM decks have terms of 0 and 6: only 1 to 4
// were read, and the others refused. They are CVFF terms, K [1 + cos(n phi - delta)], delta = 180 degrees for d = -1.
TEST(lammps_export, harmonic_dihedrals_of_every_multiplicity_are_read)
{
  const double K = Units::KCalPerMolToEnergy * Units::EnergyToKelvin;
  for (const auto& [d, n, delta] : {std::tuple{1.0, 6.0, 0.0}, std::tuple{-1.0, 6.0, 180.0},
                                    std::tuple{1.0, 0.0, 0.0}, std::tuple{-1.0, 5.0, 180.0}})
  {
    std::optional<LAMMPS::RaspaTerm> term = LAMMPS::torsionFromLammps("harmonic", std::array{1.5, d, n});
    ASSERT_TRUE(term.has_value()) << n;
    EXPECT_EQ(term->type, "CVFF");
    ASSERT_EQ(term->parameters.size(), 3uz);
    EXPECT_NEAR(term->parameters[0], 1.5 * K, 1e-9);
    EXPECT_DOUBLE_EQ(term->parameters[1], n);
    EXPECT_DOUBLE_EQ(term->parameters[2], delta);
  }
  std::optional<LAMMPS::RaspaTerm> two = LAMMPS::torsionFromLammps("harmonic", std::array{1.5, -1.0, 2.0});
  ASSERT_TRUE(two.has_value());
  EXPECT_EQ(two->type, "TRAPPE_EXTENDED");
}

// 'dihedral_style charmmfsw' and 'charmmfsh' (CHARMM36 decks) are the dihedral term of 'charmm', K [1 + cos(n phi - d)]
// with a 1-4 weight: they had no conversion, and every dihedral of such a deck became a term without energy.
TEST(lammps_export, force_switched_charmm_dihedrals_are_the_charmm_dihedral)
{
  const std::array<double, 4> coefficients{1.25, 3.0, 180.0, 1.0};
  const std::optional<LAMMPS::RaspaTerm> plain = LAMMPS::torsionFromLammps("charmm", coefficients);
  ASSERT_TRUE(plain.has_value());
  EXPECT_EQ(plain->type, "CVFF");
  for (const std::string_view style : {"charmmfsw", "charmmfsh"})
  {
    const std::optional<LAMMPS::RaspaTerm> term = LAMMPS::torsionFromLammps(style, coefficients);
    ASSERT_TRUE(term.has_value()) << style;
    EXPECT_EQ(term->type, plain->type) << style;
    EXPECT_EQ(term->parameters, plain->parameters) << style;
  }
}

namespace
{
// two atoms of two types, each a molecule of its own, read with the given script (which reads 'pair.data')
LAMMPS::ReadResult readTwoTypes(const std::string& script, double chargeOfFirst = 0.0)
{
  const std::string data = std::format(R"(LAMMPS data

2 atoms
2 atom types

0.0 30.0 xlo xhi
0.0 30.0 ylo yhi
0.0 30.0 zlo zhi

Masses

1 12.0
2 16.0

Atoms # full

1 1 1 {} 5.0 5.0 5.0 0 0 0
2 2 2 {} 9.0 5.0 5.0 0 0 0
)",
                                       chargeOfFirst, -chargeOfFirst);
  TemporaryDirectory directory;
  const std::filesystem::path dataPath = directory.path / "pair.data";
  const std::filesystem::path inputPath = directory.path / "pair.in";
  std::ofstream(dataPath) << data;
  std::ofstream(inputPath) << script;
  return LAMMPS::readDataFile(dataPath, inputPath);
}

bool warnedOf(const LAMMPS::ReadResult& result, std::string_view text)
{
  return std::ranges::any_of(result.warnings, [&](const std::string& warning) { return warning.contains(text); });
}
}  // namespace

// A pair the deck sets to no interaction ('pair_coeff i j zero', which is also how RASPA exports such a pair) or to
// a style that is not converted was left out of the binary interactions, and the mixing rule gave it the mixed
// Lennard-Jones interaction of its two types. It is a binary interaction of type "none".
TEST(lammps_export, reader_keeps_a_pair_without_interaction_out_of_the_mixing_rule)
{
  // the 'zero' style: no interaction, and nothing to warn of
  {
    const LAMMPS::ReadResult read = readTwoTypes(R"(units real
atom_style full
pair_style hybrid lj/cut 10.0 zero 10.0
pair_coeff 1 1 lj/cut 0.1 3.0
pair_coeff 2 2 lj/cut 0.2 3.2
pair_coeff 1 2 zero
pair_modify mix arithmetic
read_data pair.data
)");
    ASSERT_TRUE(read.forceField.contains("BinaryInteractions"));
    ASSERT_EQ(read.forceField["BinaryInteractions"].size(), 1uz);
    const nlohmann::json& entry = read.forceField["BinaryInteractions"][0];
    EXPECT_EQ(entry["type"], "none");
    EXPECT_FALSE(entry.contains("parameters"));
    EXPECT_FALSE(warnedOf(read, "types 1 and 2"));

    // the force field that is read from it has no interaction between the two types, and keeps those of each
    TemporaryDirectory directory;
    std::ofstream(directory.path / "force_field.json") << read.forceField.dump(2);
    const ForceField forceField((directory.path / "force_field.json").string());
    const std::size_t a = forceField.findPseudoAtom(entry["names"][0].get<std::string>()).value();
    const std::size_t b = forceField.findPseudoAtom(entry["names"][1].get<std::string>()).value();
    ASSERT_NE(a, b);
    EXPECT_EQ(forceField(a, b).type, VDWParameters::Type::None);
    EXPECT_EQ(forceField(b, a).type, VDWParameters::Type::None);
    EXPECT_EQ(forceField(a, a).type, VDWParameters::Type::LennardJones);
    EXPECT_EQ(forceField(b, b).type, VDWParameters::Type::LennardJones);
  }
  // a style that is not converted: no interaction as well, with a warning
  {
    const LAMMPS::ReadResult read = readTwoTypes(R"(units real
atom_style full
pair_style hybrid lj/cut 10.0 morse 10.0
pair_coeff 1 1 lj/cut 0.1 3.0
pair_coeff 2 2 lj/cut 0.2 3.2
pair_coeff 1 2 morse 0.5 2.0 3.0
read_data pair.data
)");
    ASSERT_TRUE(read.forceField.contains("BinaryInteractions"));
    ASSERT_EQ(read.forceField["BinaryInteractions"].size(), 1uz);
    EXPECT_EQ(read.forceField["BinaryInteractions"][0]["type"], "none");
    EXPECT_TRUE(warnedOf(read, "pair style 'morse' for types 1 and 2"));
  }
  // an explicit Lennard-Jones pair is read as before
  {
    const LAMMPS::ReadResult read = readTwoTypes(R"(units real
atom_style full
pair_style lj/cut 10.0
pair_coeff 1 1 0.1 3.0
pair_coeff 2 2 0.2 3.2
pair_coeff 1 2 0.3 3.4
read_data pair.data
)");
    ASSERT_EQ(read.forceField["BinaryInteractions"].size(), 1uz);
    EXPECT_EQ(read.forceField["BinaryInteractions"][0]["type"], "lennard-jones");
    EXPECT_NEAR(read.forceField["BinaryInteractions"][0]["parameters"][1].get<double>(), 3.4, 1e-12);
  }
}

// Under 'hybrid/overlay' with the Coulomb sub-style set for every pair ('pair_coeff * * coul/cut', as RASPA exports
// a charged system with a pair without interaction), LAMMPS mixes no pair: one without a Van der Waals line of its
// own has none. Without that line the pair is mixed, as before.
TEST(lammps_export, reader_mixes_no_pair_when_the_coulomb_style_is_set_for_every_pair)
{
  const std::string styles = R"(units real
atom_style full
pair_style hybrid/overlay coul/cut 10.0 lj/cut 10.0
)";
  const std::string selfPairs = R"(pair_coeff 1 1 lj/cut 0.1 3.0
pair_coeff 2 2 lj/cut 0.2 3.2
read_data pair.data
)";
  {
    const LAMMPS::ReadResult read = readTwoTypes(styles + "pair_coeff * * coul/cut\n" + selfPairs, 0.4);
    ASSERT_TRUE(read.forceField.contains("BinaryInteractions"));
    ASSERT_EQ(read.forceField["BinaryInteractions"].size(), 1uz);
    EXPECT_EQ(read.forceField["BinaryInteractions"][0]["type"], "none");
    EXPECT_FALSE(warnedOf(read, "wildcard"));
  }
  {
    const LAMMPS::ReadResult read = readTwoTypes(styles + selfPairs, 0.4);
    EXPECT_FALSE(read.forceField.contains("BinaryInteractions"));
  }
  // a pair with a line of its own keeps it
  {
    const LAMMPS::ReadResult read =
        readTwoTypes(styles + "pair_coeff * * coul/cut\npair_coeff 1 2 lj/cut 0.3 3.4\n" + selfPairs, 0.4);
    ASSERT_EQ(read.forceField["BinaryInteractions"].size(), 1uz);
    EXPECT_EQ(read.forceField["BinaryInteractions"][0]["type"], "lennard-jones");
  }
}

// A line of a data section with fewer columns than the section has was read past its end. It is refused.
TEST(lammps_export, reader_refuses_a_data_line_with_too_few_columns)
{
  const auto read = [](std::string_view masses, std::string_view atoms, std::string_view extraSection)
  {
    const std::string data = std::format(R"(LAMMPS data

2 atoms
2 atom types

0.0 30.0 xlo xhi
0.0 30.0 ylo yhi
0.0 30.0 zlo zhi

Masses

1 12.0
{}
{}
Atoms # full

1 1 1 0.0 5.0 5.0 5.0 0 0 0
{}
)",
                                         masses, extraSection, atoms);
    TemporaryDirectory directory;
    const std::filesystem::path dataPath = directory.path / "short.data";
    const std::filesystem::path inputPath = directory.path / "short.in";
    std::ofstream(dataPath) << data;
    std::ofstream(inputPath) << "units real\natom_style full\npair_style lj/cut 10.0\npair_coeff 1 1 0.1 3.0\n"
                                "pair_coeff 2 2 0.2 3.2\nread_data short.data\n";
    return LAMMPS::readDataFile(dataPath, inputPath);
  };
  const std::string_view completeAtom = "2 2 2 0.0 9.0 5.0 5.0 0 0 0";
  EXPECT_NO_THROW(static_cast<void>(read("2 16.0", completeAtom, "")));
  EXPECT_THROW(static_cast<void>(read("2", completeAtom, "")), std::runtime_error);
  EXPECT_THROW(static_cast<void>(read("2 16.0", "2 2", "")), std::runtime_error);
  EXPECT_THROW(static_cast<void>(read("2 16.0", "2 2 2 0.0 9.0 5.0", "")), std::runtime_error);
  EXPECT_THROW(static_cast<void>(read("2 16.0", completeAtom, "\nPairIJ Coeffs\n\n1\n")), std::runtime_error);
}

// 'fix shake' holds a bond at the r0 and an angle at the theta0 of its coefficients, whatever the style: only a
// harmonic term gave its equilibrium value, and a Morse bond or a cosine/squared angle was held at the value the
// configuration of the data file happened to have. A charmm angle with K = 0 has no bend, and its constraint went
// with it.
TEST(lammps_export, reader_constrains_at_the_equilibrium_values_of_every_style)
{
  // a bent triatomic that is not at its equilibrium geometry: bonds of 1.0 A at a right angle
  const auto read = [](std::string_view bondStyle, std::string_view bondCoefficients, std::string_view angleStyle,
                       std::string_view angleCoefficients)
  {
    const std::string data = std::format(R"(LAMMPS data file

3 atoms
2 bonds
1 angles
2 atom types
1 bond types
1 angle types

0.0 20.0 xlo xhi
0.0 20.0 ylo yhi
0.0 20.0 zlo zhi

Masses

1 15.9994
2 1.008

Pair Coeffs # lj/cut

1 0.15 3.15
2 0.0 1.0

Bond Coeffs

1 {}

Angle Coeffs

1 {}

Atoms # molecular

1 1 1 5.0 5.0 5.0
2 1 2 6.0 5.0 5.0
3 1 2 5.0 6.0 5.0

Bonds

1 1 1 2
2 1 1 3

Angles

1 1 2 1 3
)",
                                         bondCoefficients, angleCoefficients);
    TemporaryDirectory directory;
    const std::filesystem::path dataPath = directory.path / "shake.data";
    const std::filesystem::path inputPath = directory.path / "shake.in";
    std::ofstream(dataPath) << data;
    std::ofstream(inputPath) << "units real\natom_style molecular\npair_style lj/cut 9.0\nbond_style " << bondStyle
                             << "\nangle_style " << angleStyle
                             << "\nread_data shake.data\nfix constraints all shake 1.0e-6 50 0 b 1 a 1\n";
    return LAMMPS::readDataFile(dataPath, inputPath);
  };
  const auto expectHeld = [](const LAMMPS::ReadResult& result, double length, double angle, std::string_view what)
  {
    ASSERT_EQ(result.components.size(), 1u) << what;
    const nlohmann::json& definition = result.components[0].definition;
    ASSERT_EQ(definition["Bonds"].size(), 2u) << what;
    for (const nlohmann::json& bond : definition["Bonds"])
    {
      EXPECT_EQ(bond[1], "FIXED") << what;
      EXPECT_NEAR(bond[2][0].get<double>(), length, 1e-12) << what;
    }
    std::size_t fixedBends{};
    for (const nlohmann::json& bend : definition["Bends"])
    {
      if (bend[1] != "FIXED") continue;
      ++fixedBends;
      EXPECT_NEAR(bend[2][0].get<double>(), angle, 1e-12) << what;
    }
    EXPECT_EQ(fixedBends, 1u) << what;
  };

  expectHeld(read("harmonic", "450.0 0.9572", "harmonic", "55.0 104.52"), 0.9572, 104.52, "harmonic");
  expectHeld(read("morse", "100.0 2.0 0.9572", "cosine/squared", "55.0 104.52"), 0.9572, 104.52, "morse");
  expectHeld(read("class2", "0.9572 300.0 -500.0 600.0", "quartic", "104.52 50.0 -10.0 5.0"), 0.9572, 104.52,
             "class2");
  // a charmm angle without a bend (K = 0) that carries a Urey-Bradley term
  {
    const LAMMPS::ReadResult result = read("harmonic", "450.0 0.9572", "charmm", "0.0 104.52 20.0 1.5139");
    expectHeld(result, 0.9572, 104.52, "charmm");
    EXPECT_TRUE(result.components[0].definition.contains("UreyBradleys"));
  }
}

// 'coul/wolf 0.0' and 'coul/dsf 0.0' (no damping) are values of LAMMPS, and 'pchain 0' is a barostat without a
// thermostat of its own: the force field and the simulation they were converted to could not be read (an Ewald alpha
// of zero, a barostat chain of no length). A chain length that is no count is not converted.
TEST(lammps_export, reader_writes_readable_input_for_undamped_wolf_and_a_barostat_without_chain)
{
  for (const auto& [style, method] : {std::pair<std::string, std::string>{"lj/cut/coul/wolf", "Wolf"},
                                      std::pair<std::string, std::string>{"lj/cut/coul/dsf", "DampedShiftedForce"}})
  {
    const LAMMPS::ReadResult read = readTwoTypes(std::format(R"(units real
atom_style full
pair_style {} 0.0 10.0 12.0
pair_coeff 1 1 0.1 3.0
pair_coeff 2 2 0.2 3.2
read_data pair.data
)",
                                                              style),
                                                 0.4);
    EXPECT_EQ(read.simulation["Systems"][0]["ChargeMethod"], method);
    EXPECT_EQ(read.forceField["ChargeMethod"], method);
    EXPECT_DOUBLE_EQ(read.forceField["EwaldParameters"][0].get<double>(), 0.0);

    TemporaryDirectory directory;
    std::ofstream(directory.path / "force_field.json") << read.forceField.dump(2);
    std::optional<ForceField> forceField{};
    ASSERT_NO_THROW(forceField.emplace((directory.path / "force_field.json").string())) << style;
    EXPECT_DOUBLE_EQ(forceField->EwaldAlpha, 0.0);
    EXPECT_TRUE(forceField->useCharge);
    // (the same alpha is no Ewald summation)
    forceField->chargeMethod = ForceField::ChargeMethod::Ewald;
    EXPECT_THROW(forceField->initializeEwaldParameters(SimulationBox(30.0, 30.0, 30.0)), std::runtime_error);
  }

  const auto dynamics = [](const std::string& fix)
  {
    return readTwoTypes("units real\natom_style full\npair_style lj/cut 10.0\npair_coeff 1 1 0.1 3.0\n"
                        "pair_coeff 2 2 0.2 3.2\nread_data pair.data\n" +
                        fix + "\nrun 100\n");
  };
  {
    const LAMMPS::ReadResult read = dynamics("fix 1 all npt temp 300 300 100 iso 1.0 1.0 1000 pchain 0");
    EXPECT_EQ(read.simulation["Systems"][0]["BarostatChainLength"].get<std::size_t>(), 1u);
    EXPECT_TRUE(warnedOf(read, "pchain 0"));
  }
  {
    const LAMMPS::ReadResult read = dynamics("fix 1 all npt temp 300 300 100 iso 1.0 1.0 1000 tchain -2 pchain 1e30");
    EXPECT_FALSE(read.simulation["Systems"][0].contains("ThermostatChainLength"));
    EXPECT_FALSE(read.simulation["Systems"][0].contains("BarostatChainLength"));
    EXPECT_TRUE(warnedOf(read, "tchain -2"));
    EXPECT_TRUE(warnedOf(read, "pchain 1e30"));
  }
}

// A flexible framework with bonds has 1-4 pairs with the 1-4 scalings of its definition. The export looked at the
// components only: a framework alone got no special_bonds line (the 'lj/coul 0 0 0' of LAMMPS, which switches its
// 1-4 interactions off).
TEST(lammps_export, a_flexible_framework_brings_its_own_14_scalings_to_special_bonds)
{
  TemporaryDirectory directory;
  std::ofstream(directory.path / "force_field.json") << irmof_fixtures::kFlexibleIrmofForceFieldJson;
  ForceField forceField = ForceField::readForceField(directory.path.string(), "force_field.json").value();
  const std::size_t carbon = forceField.findPseudoAtom("C3").value();
  const std::size_t hydrogen = forceField.findPseudoAtom("H1").value();
  const auto site = [](double x, std::size_t type)
  { return Atom(double3(x, 0.5, 0.5), 0.0, 1.0, 0, static_cast<std::uint16_t>(type), 0, 0, true); };
  std::vector<Atom> atoms{site(0.100, carbon), site(0.165, hydrogen), site(0.230, carbon), site(0.295, hydrogen)};
  const SimulationBox box(20.0, 20.0, 20.0);
  Framework framework(forceField, "scaled-chain", box, 1, atoms, atoms, int3(1, 1, 1));
  std::ofstream(directory.path / "chain.json") << R"({"Type": "Flexible",
          "Intra14VanDerWaalsScalingValue": 0.5,
          "Intra14ChargeChargeScalingValue": 0.75,
          "Bonds": [[["C3", "H1"], "HARMONIC", [100.0, 1.3]]]})";
  framework.readFrameworkDefinition(forceField, (directory.path / "chain.json").string());
  ASSERT_FALSE(framework.rigid);
  ASSERT_EQ(framework.connectivityTable.findAllTorsions().size(), 1uz);

  std::vector<std::uint32_t> tags(framework.atoms.size());
  std::iota(tags.begin(), tags.end(), 0u);
  const std::optional<Framework> host{framework};
  const LAMMPS::Topology topology = LAMMPS::buildTopology(
      std::span<const Component>{}, framework.atoms, tags, std::span<const AtomDynamics>{}, std::span<const Molecule>{},
      box, forceField, std::span<const std::size_t>{}, host);
  EXPECT_TRUE(topology.special.present);
  EXPECT_TRUE(topology.special.uniform);
  EXPECT_DOUBLE_EQ(topology.special.vdw14, 0.5);
  EXPECT_DOUBLE_EQ(topology.special.coul14, 0.75);
  EXPECT_TRUE(topology.pairList.empty());

  const LAMMPS::ExportFiles files = LAMMPS::exportSystem(
      std::span<const Component>{}, framework.atoms, tags, std::span<const AtomDynamics>{}, std::span<const Molecule>{},
      box, forceField, std::span<const std::size_t>{}, host);
  EXPECT_NE(files.input.find("special_bonds lj 0.0 0.0 0.5 coul 0.0 0.0 0.75"), std::string::npos) << files.input;
}

// The 1-4 pairs that are listed (components of different 1-4 scalings) take the pair parameters of the types the
// atoms have now. The types of the definition of the component were used, which are not those of an atom that a
// polymerization has retyped.
TEST(lammps_export, listed_14_pairs_take_the_types_the_atoms_have_now)
{
  ForceField forceField = chainForceField();
  nlohmann::json halfScaled = chainDefinition();
  halfScaled["Intra14VanDerWaalsScalingValue"] = 0.5;
  nlohmann::json fullScaled = chainDefinition();
  fullScaled["Intra14VanDerWaalsScalingValue"] = 1.0;
  Component half = readComponent(forceField, halfScaled, "half-chain");
  Component full = readComponent(forceField, fullScaled, "full-chain");

  const SimulationBox box(30.0, 30.0, 30.0);
  System system(forceField, box, false, 300.0, 1e5, 1.0, {}, {half, full}, {}, {1, 1}, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  for (std::size_t m = 0; m < 2; ++m)
  {
    const double3 offset = m == 0 ? double3(5.0, 5.0, 5.0) : double3(15.0, 15.0, 15.0);
    for (std::size_t i = 0; i < 5; ++i) atoms[m * 5 + i].position = offset + half.atoms[i].position;
  }
  // the first bead of the first chain, a 'C' in the definition, is an 'O' now
  atoms[0].type = static_cast<std::uint16_t>(forceField.findPseudoAtom("O").value());

  LAMMPS::ExportOptions options{};
  options.dataFile = "retyped.data";
  LAMMPS::ExportFiles files = LAMMPS::exportSystem(
      system.components, system.atomData, system.atomTags, system.atomDynamics, system.moleculeData,
      system.simulationBox, system.forceField, system.numberOfIntegerMoleculesPerComponent, system.framework, options);

  bool found = false;
  std::istringstream stream(files.pairList);
  for (std::string line; std::getline(stream, line);)
  {
    if (!line.starts_with("1 4 ")) continue;
    found = true;
    // id id lj126 epsilon sigma cut-off: the Lorentz-Berthelot pair of 'O' (80 K, 3.0 A) and 'C' (120 K, 3.4 A)
    const std::vector<double> values = numbers(line);
    ASSERT_EQ(values.size(), 5uz) << line;
    EXPECT_NEAR(values[3], 3.2, 1e-9) << line;
    EXPECT_NEAR(values[2], 0.5 * std::sqrt(80.0 * 120.0) * Units::KelvinToEnergy * Units::EnergyToKCalPerMol,
                1e-9)
        << line;
  }
  EXPECT_TRUE(found) << files.pairList;
}

// ---------------------------------------------------------------------------------------------------
// 1-4 pairs that special_bonds cannot scale: the 1-4 table of a framework, the pairs across polymer bonds
// ---------------------------------------------------------------------------------------------------

namespace
{
/// The lines of the pair list by the two atom ids (the lower first): epsilon [kcal/mol], sigma and cut-off.
std::map<std::array<std::size_t, 2>, std::array<double, 3>> listedPairs(const LAMMPS::Topology& topology)
{
  std::map<std::array<std::size_t, 2>, std::array<double, 3>> listed{};
  for (const std::string& line : topology.pairList)
  {
    // id id lj126 epsilon sigma cut-off
    const std::vector<double> values = numbers(line);
    EXPECT_EQ(values.size(), 5uz) << line;
    if (values.size() != 5uz) continue;
    const std::size_t a = static_cast<std::size_t>(values[0]);
    const std::size_t b = static_cast<std::size_t>(values[1]);
    EXPECT_TRUE(listed.emplace(std::array{std::min(a, b), std::max(a, b)}, std::array{values[2], values[3], values[4]})
                    .second)
        << "listed twice: " << line;
  }
  return listed;
}

/// The pairs of atom ids within three bonds of the exported bond list, with their number of bonds.
std::map<std::array<std::size_t, 2>, std::size_t> pairsWithinThreeBonds(const LAMMPS::Topology& topology)
{
  std::map<std::size_t, std::vector<std::size_t>> bondedTo{};
  for (const LAMMPS::BondedEntry& bond : topology.bondList)
  {
    bondedTo[bond.atoms[0]].push_back(bond.atoms[1]);
    bondedTo[bond.atoms[1]].push_back(bond.atoms[0]);
  }
  std::map<std::array<std::size_t, 2>, std::size_t> result{};
  for (const auto& [start, _] : bondedTo)
  {
    std::map<std::size_t, std::size_t> bonds{{start, 0uz}};
    std::vector<std::size_t> frontier{start};
    for (std::size_t depth = 1; depth <= 3; ++depth)
    {
      std::vector<std::size_t> next{};
      for (std::size_t atom : frontier)
      {
        for (std::size_t neighbour : bondedTo[atom])
        {
          if (bonds.try_emplace(neighbour, depth).second) next.push_back(neighbour);
        }
      }
      frontier = std::move(next);
    }
    for (const auto& [other, depth] : bonds)
    {
      if (other > start) result[{start, other}] = depth;
    }
  }
  return result;
}

LAMMPS::Topology reactedTopology(const System& system)
{
  return LAMMPS::buildTopology(system.components, system.atomData, system.atomTags, system.atomDynamics,
                               system.moleculeData, system.simulationBox, system.forceField,
                               system.numberOfIntegerMoleculesPerComponent, system.framework, {},
                               &system.polymerLinks);
}
}  // namespace

// When the 1-4 pairs are listed, special_bonds lj is zero and LAMMPS computes no pair within three bonds of the
// bond list it reads: each of them has to be in the list with what RASPA computes for it. The 1-4 pairs across a
// polymer bond, between atoms of two molecules, are ordinary pairs in full when the 1-4 scaling is one: the polymer
// table has no entry for them, since the bond changed nothing about them, and only the 1-4 pairs of the monomers
// and the pairs the table scales were listed. Those pairs had no Van der Waals interaction in LAMMPS.
TEST(lammps_export, pairs_across_a_polymer_bond_are_listed_in_full_when_their_scaling_is_one)
{
  // with one 1-4 scaling for all there is nothing to list
  {
    const System uniform = polymerSystem();
    const LAMMPS::Topology topology = reactedTopology(uniform);
    EXPECT_TRUE(topology.special.uniform);
    EXPECT_TRUE(topology.pairList.empty());
  }

  // a 1-4 scaling of one for the component, next to the two 1-4 pairs each monomer lists at a half
  const System system = polymerSystem(1.0);
  ASSERT_EQ(system.polymerLinks.numberOfBonds(), 1u);
  const LAMMPS::Topology topology = reactedTopology(system);
  ASSERT_TRUE(topology.special.present);
  ASSERT_FALSE(topology.special.uniform);
  EXPECT_DOUBLE_EQ(topology.special.vdw14, 0.0);
  ASSERT_EQ(topology.polymerBonds, 1u);

  const std::map<std::array<std::size_t, 2>, std::array<double, 3>> listed = listedPairs(topology);
  const std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  const auto expectListed = [&](std::size_t a, std::size_t b, double scaling)
  {
    const std::array<std::size_t, 2> ids{static_cast<std::size_t>(system.atomTags[a]) + 1,
                                         static_cast<std::size_t>(system.atomTags[b]) + 1};
    const auto found = listed.find({std::min(ids[0], ids[1]), std::max(ids[0], ids[1])});
    ASSERT_NE(found, listed.end()) << "atoms " << a << " and " << b << " are not listed";
    // (the types the atoms have now: the heads and tails are retyped)
    const VDWParameters& vdw = system.forceField(static_cast<std::size_t>(atoms[a].type),
                                                 static_cast<std::size_t>(atoms[b].type));
    EXPECT_NEAR(found->second[0], scaling * vdw.parameters.x * Units::EnergyToKCalPerMol, 1e-9) << a << " " << b;
    EXPECT_NEAR(found->second[1], vdw.parameters.y, 1e-9) << a << " " << b;
    EXPECT_NEAR(found->second[2], system.forceField.cutOffMoleculeVDW, 1e-9) << a << " " << b;
  };
  // the 1-4 pairs of the two monomers (head 0, tail 1, 2, 3 and the side group 4; the second from 5 on)
  expectListed(0, 3, 0.5);
  expectListed(4, 3, 0.5);
  expectListed(5, 8, 0.5);
  expectListed(9, 8, 0.5);
  // the pairs three bonds apart through the polymer bond, tail 1 of the first to head 5 of the second
  for (const auto [a, b] : {std::pair{0uz, 6uz}, std::pair{2uz, 6uz}, std::pair{4uz, 6uz}, std::pair{3uz, 5uz},
                            std::pair{1uz, 7uz}, std::pair{1uz, 9uz}})
  {
    expectListed(a, b, 1.0);
  }
  EXPECT_EQ(listed.size(), 10uz);
}

// No pair is listed that is not within three bonds of the exported bond list: LAMMPS computes such a pair itself,
// and a line of the list would be added to it. This holds with a broken bond as well (the ring opening moves a 1-4
// pair of the monomer to four bonds), and the pairs of two molecules three bonds apart are all there.
TEST(lammps_export, listed_pairs_of_a_reacted_system_are_three_exported_bonds_apart)
{
  for (const System& system : {polymerSystem(1.0), ringOpeningSystem(1.0)})
  {
    const LAMMPS::Topology topology = reactedTopology(system);
    ASSERT_FALSE(topology.special.uniform);
    const std::map<std::array<std::size_t, 2>, std::array<double, 3>> listed = listedPairs(topology);
    const std::map<std::array<std::size_t, 2>, std::size_t> near = pairsWithinThreeBonds(topology);
    ASSERT_FALSE(listed.empty());
    for (const auto& [pair, values] : listed)
    {
      const auto found = near.find(pair);
      ASSERT_NE(found, near.end()) << pair[0] << " " << pair[1] << " is beyond three exported bonds";
      EXPECT_EQ(found->second, 3uz) << pair[0] << " " << pair[1];
    }
    // five atoms a molecule, the ids in the order of the atoms: a pair of two molecules three bonds apart
    std::size_t acrossTheBond = 0;
    for (const auto& [pair, bonds] : near)
    {
      if (bonds != 3uz || (pair[0] - 1) / 5 == (pair[1] - 1) / 5) continue;
      ++acrossTheBond;
      EXPECT_TRUE(listed.contains(pair)) << pair[0] << " " << pair[1];
    }
    EXPECT_GT(acrossTheBond, 0uz);
  }
}

// The 1-4 pairs of a flexible framework that keeps its pairs implicitly take the 1-4 table of the force field when
// it has one. That is no scaling of the regular pair, which is all special_bonds can do: the framework was exported
// with 'special_bonds lj 0 0 <its 1-4 factor>', the regular Lennard-Jones pair times the factor. Its 1-4 pairs are
// listed with the pair of the 1-4 table.
TEST(lammps_export, a_flexible_framework_with_a_14_table_has_its_14_pairs_listed)
{
  TemporaryDirectory directory;
  std::ofstream(directory.path / "force_field.json") << irmof_fixtures::kFlexibleIrmofForceFieldJson;
  std::ofstream(directory.path / "chain.json") << R"({"Type": "Flexible",
          "Intra14VanDerWaalsScalingValue": 0.5,
          "Intra14ChargeChargeScalingValue": 0.75,
          "Bonds": [[["C3", "H1"], "HARMONIC", [100.0, 1.3]]]})";
  // a chain of atoms along x, carbon and hydrogen in turn, 1.3 Angstrom apart: of 130 atoms (from 128 atoms on
  // the pairs of a framework are implicit) and of 20, whose explicit pairs are evaluated with the 1-4 table too
  const SimulationBox box(200.0, 20.0, 20.0);

  for (const auto& [numberOfAtoms, with14Table] :
       std::vector<std::pair<std::size_t, bool>>{{130uz, false}, {130uz, true}, {20uz, true}})
  {
    ForceField forceField = ForceField::readForceField(directory.path.string(), "force_field.json").value();
    const std::size_t carbon = forceField.findPseudoAtom("C3").value();
    const std::size_t hydrogen = forceField.findPseudoAtom("H1").value();
    if (with14Table)
    {
      forceField.setPair14SelfInteraction(carbon, VDWParameters(40.0, 3.0));
      forceField.setPair14SelfInteraction(hydrogen, VDWParameters(10.0, 2.0));
      forceField.applyMixingRule();
      forceField.preComputeDerivedParameters();
      forceField.preComputePotentialShift();
      forceField.preComputeTailCorrection();
    }
    std::vector<Atom> atoms{};
    for (std::size_t i = 0; i < numberOfAtoms; ++i)
    {
      atoms.push_back(Atom(double3((1.0 + 1.3 * static_cast<double>(i)) / 200.0, 0.5, 0.5), 0.0, 1.0, 0,
                           static_cast<std::uint16_t>(i % 2 == 0 ? carbon : hydrogen), 0, 0, true));
    }
    Framework framework(forceField, "long-chain", box, 1, atoms, atoms, int3(1, 1, 1));
    framework.readFrameworkDefinition(forceField, (directory.path / "chain.json").string());
    ASSERT_FALSE(framework.rigid);
    ASSERT_EQ(framework.usesImplicitPairs(), numberOfAtoms >= 128uz);
    ASSERT_EQ(framework.connectivityTable.findAllTorsions().size(), numberOfAtoms - 3);

    std::vector<std::uint32_t> tags(framework.atoms.size());
    std::iota(tags.begin(), tags.end(), 0u);
    const std::optional<Framework> host{framework};
    const LAMMPS::Topology topology = LAMMPS::buildTopology(
        std::span<const Component>{}, framework.atoms, tags, std::span<const AtomDynamics>{},
        std::span<const Molecule>{}, box, forceField, std::span<const std::size_t>{}, host);
    ASSERT_TRUE(topology.special.present);
    EXPECT_DOUBLE_EQ(topology.special.coul14, 0.75);
    if (!with14Table)
    {
      EXPECT_TRUE(topology.special.uniform);
      EXPECT_DOUBLE_EQ(topology.special.vdw14, 0.5);
      EXPECT_TRUE(topology.pairList.empty());
      continue;
    }

    EXPECT_FALSE(topology.special.uniform);
    EXPECT_DOUBLE_EQ(topology.special.vdw14, 0.0);
    // every 1-4 pair is a carbon and a hydrogen: half the pair of the 1-4 table, which is not the regular one
    const VDWParameters& pair14 = forceField.pair14(carbon, hydrogen);
    ASSERT_GT(std::abs(pair14.parameters.y - forceField(carbon, hydrogen).parameters.y), 0.01);
    const std::map<std::array<std::size_t, 2>, std::array<double, 3>> listed = listedPairs(topology);
    ASSERT_EQ(listed.size(), numberOfAtoms - 3);
    for (std::size_t i = 0; i + 3 < numberOfAtoms; ++i)
    {
      const auto found = listed.find({i + 1, i + 4});
      ASSERT_NE(found, listed.end()) << i;
      EXPECT_NEAR(found->second[0], 0.5 * pair14.parameters.x * Units::EnergyToKCalPerMol, 1e-9) << i;
      EXPECT_NEAR(found->second[1], pair14.parameters.y, 1e-9) << i;
      EXPECT_NEAR(found->second[2], forceField.cutOffFrameworkVDW, 1e-9) << i;
    }

    const LAMMPS::ExportFiles files = LAMMPS::exportSystem(
        std::span<const Component>{}, framework.atoms, tags, std::span<const AtomDynamics>{},
        std::span<const Molecule>{}, box, forceField, std::span<const std::size_t>{}, host);
    EXPECT_NE(files.input.find("special_bonds lj 0.0 0.0 0 coul 0.0 0.0 0.75"), std::string::npos) << files.input;
    EXPECT_FALSE(files.pairList.empty());
  }
}

// The pairs inside a rigid group of a framework have no interaction in RASPA. The group is exported as a rigid
// body, which excludes nothing in LAMMPS: that was said of the rigid fragments of a component only.
TEST(lammps_export, the_pairs_inside_a_rigid_group_of_a_framework_are_reported)
{
  TemporaryDirectory directory;
  std::ofstream(directory.path / "force_field.json") << irmof_fixtures::kFlexibleIrmofForceFieldJson;
  ForceField forceField = ForceField::readForceField(directory.path.string(), "force_field.json").value();
  const std::size_t carbon = forceField.findPseudoAtom("C3").value();
  const std::size_t hydrogen = forceField.findPseudoAtom("H1").value();
  const auto site = [](double x, std::size_t type)
  { return Atom(double3(x, 0.5, 0.5), 0.0, 1.0, 0, static_cast<std::uint16_t>(type), 0, 0, true); };
  const std::vector<Atom> atoms{site(0.100, carbon), site(0.165, hydrogen), site(0.230, carbon),
                                site(0.295, hydrogen)};
  const SimulationBox box(20.0, 20.0, 20.0);
  const auto warningsOf = [&](const std::string& groups)
  {
    Framework framework(forceField, "grouped-chain", box, 1, atoms, atoms, int3(1, 1, 1));
    std::ofstream(directory.path / "chain.json")
        << R"({"Type": "Flexible", "Bonds": [[["C3", "H1"], "HARMONIC", [100.0, 1.3]]])" << groups << "}";
    framework.readFrameworkDefinition(forceField, (directory.path / "chain.json").string());
    std::vector<std::uint32_t> tags(framework.atoms.size());
    std::iota(tags.begin(), tags.end(), 0u);
    const std::optional<Framework> host{framework};
    return LAMMPS::buildTopology(std::span<const Component>{}, framework.atoms, tags,
                                 std::span<const AtomDynamics>{}, std::span<const Molecule>{}, box, forceField,
                                 std::span<const std::size_t>{}, host)
        .warnings;
  };
  const auto reports = [](const std::vector<std::string>& warnings, std::string_view text)
  { return std::ranges::any_of(warnings, [&](const std::string& warning) { return warning.contains(text); }); };

  // the first three atoms are one rigid group: three pairs, none of them within two of the bonds that are left
  // (the one of the last atom to the group)
  const std::vector<std::string> grouped =
      warningsOf(R"(, "Groups": [{"Type": "Rigid", "Atoms": [0, 1, 2]}, {"Type": "Flexible", "Atoms": [3]}])");
  EXPECT_TRUE(reports(grouped, "framework: 3 pairs inside the rigid groups")) << grouped.size();
  // without a rigid group there is nothing to say
  EXPECT_FALSE(reports(warningsOf(""), "rigid groups"));
}

// The 1-4 pairs through a polymer bond are pairs of atoms of two molecules: no component has them, and what
// special_bonds can do for the 1-4 pairs was decided from the components alone. With 1-4 parameters in the force
// field those pairs take them, which no factor of special_bonds expresses: the scaling was "uniform", nothing was
// listed, and LAMMPS computed them with the regular parameters of their types. They are listed with their own.
TEST(lammps_export, pairs_through_a_polymer_bond_with_14_parameters_of_their_own_are_listed)
{
  System system = polymerSystem();
  {
    const LAMMPS::Topology topology = reactedTopology(system);
    ASSERT_TRUE(topology.special.uniform);
    ASSERT_TRUE(topology.pairList.empty());
  }

  // 1-4 parameters for the backbone carbon, and the polymer table made again with them
  ForceField& forceField = system.forceField;
  forceField.setPair14SelfInteraction(forceField.findPseudoAtom("CH2_bb").value(), VDWParameters(30.0, 3.5));
  forceField.applyMixingRule();
  forceField.preComputeDerivedParameters();
  forceField.preComputePotentialShift();
  forceField.preComputeTailCorrection();
  ASSERT_TRUE(forceField.hasPair14Parameters());
  system.polymerLinks.rebuild(forceField, system.components, system.numberOfMoleculesPerComponent,
                              system.spanOfMoleculeAtoms());

  const LAMMPS::Topology topology = reactedTopology(system);
  ASSERT_TRUE(topology.special.present);
  EXPECT_FALSE(topology.special.uniform);
  EXPECT_DOUBLE_EQ(topology.special.vdw14, 0.0);

  const std::map<std::array<std::size_t, 2>, std::array<double, 3>> listed = listedPairs(topology);
  const std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  const auto expectListed = [&](std::size_t a, std::size_t b, bool with14Parameters)
  {
    const std::array<std::size_t, 2> ids{static_cast<std::size_t>(system.atomTags[a]) + 1,
                                         static_cast<std::size_t>(system.atomTags[b]) + 1};
    const auto found = listed.find({std::min(ids[0], ids[1]), std::max(ids[0], ids[1])});
    ASSERT_NE(found, listed.end()) << "atoms " << a << " and " << b << " are not listed";
    const VDWParameters& vdw = forceField.pair(static_cast<std::size_t>(atoms[a].type),
                                               static_cast<std::size_t>(atoms[b].type), with14Parameters);
    EXPECT_NEAR(found->second[0], 0.5 * vdw.parameters.x * Units::EnergyToKCalPerMol, 1e-9) << a << " " << b;
    EXPECT_NEAR(found->second[1], vdw.parameters.y, 1e-9) << a << " " << b;
  };
  // the 1-4 pairs that the monomers list themselves, with the parameters of their types
  expectListed(0, 3, false);
  expectListed(4, 3, false);
  expectListed(5, 8, false);
  expectListed(9, 8, false);
  // the pairs three bonds apart through the polymer bond, tail 1 of the first to head 5 of the second
  for (const auto [a, b] : {std::pair{0uz, 6uz}, std::pair{2uz, 6uz}, std::pair{4uz, 6uz}, std::pair{3uz, 5uz},
                            std::pair{1uz, 7uz}, std::pair{1uz, 9uz}})
  {
    expectListed(a, b, true);
  }
  EXPECT_EQ(listed.size(), 10uz);
  // (the head 5 of the second monomer is a backbone carbon now: its pair with a methyl group differs)
  const std::size_t backbone = forceField.findPseudoAtom("CH2_bb").value();
  const std::size_t methyl = forceField.findPseudoAtom("CH3").value();
  EXPECT_NE(forceField.pair(backbone, methyl, true).parameters.y, forceField.pair(backbone, methyl, false).parameters.y);
}

// A term that cannot be written exactly says so in a note. For a bond, a bend and a torsion the note is a warning
// of the export; for an inversion bend, a bend-bend term and a Urey-Bradley term it was a comment in the data file
// only, which nobody is told to read.
TEST(lammps_export, an_inversion_bend_that_is_not_written_exactly_is_a_warning)
{
  const ForceField forceField = chainForceField();
  ASSERT_FALSE(LAMMPS::inversionBendTerm(InversionBendPotential({0, 1, 2, 3}, InversionBendType::Harmonic, {20000.0, 10.0})).exact);

  ConnectivityTable connectivityTable(4);
  Potentials::IntraMolecularPotentials potentials{};
  for (const std::size_t outer : {0uz, 2uz, 3uz})
  {
    connectivityTable[1, outer] = true;
    connectivityTable[outer, 1] = true;
    potentials.bonds.push_back(BondPotential({1, outer}, BondType::Harmonic, {96500.0, 1.4}));
  }
  potentials.inversionBends = {InversionBendPotential({0, 1, 2, 3}, InversionBendType::Harmonic, {20000.0, 10.0})};
  const std::vector<Atom> atoms{Atom({1.4, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false),
                                Atom({0.0, 0.0, 0.2}, 0.0, 1.0, 0, 0, 0, false, false),
                                Atom({-0.7, 1.2, 0.0}, 0.0, 1.0, 0, 0, 0, false, false),
                                Atom({-0.7, -1.2, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)};
  const Component pyramid(forceField, "pyramid", 425.0, 3796000.0, 0.199, atoms, connectivityTable, potentials, 5, 21);
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {pyramid}, {}, {1}, 5);
  std::span<Atom> placed = system.spanOfMoleculeAtoms();
  for (std::size_t i = 0; i < placed.size(); ++i) placed[i].position = double3(10.0, 10.0, 10.0) + atoms[i].position;

  const LAMMPS::Topology topology = reactedTopology(system);
  ASSERT_EQ(topology.improperList.size(), 1uz);
  EXPECT_TRUE(std::ranges::any_of(topology.warnings, [](const std::string& warning)
                                  { return warning.contains("inversion bend") && warning.contains("inversion/harmonic"); }))
      << topology.warnings.size();
}

// A box that is skewed by more than half a box length is written with the tilt factors it has, which LAMMPS before
// 2023 does not read and later versions run inefficiently. The export said nothing of it.
TEST(lammps_export, a_box_skewed_by_more_than_half_a_box_length_is_named_in_the_warnings)
{
  ForceField forceField = chainForceField();
  Component chain = readComponent(forceField, chainDefinition(), "chain");
  const auto warningsOf = [&](double gammaDegrees)
  {
    const double rightAngle = 0.5 * std::numbers::pi;
    const SimulationBox box(20.0, 20.0, 20.0, rightAngle, rightAngle, gammaDegrees * std::numbers::pi / 180.0);
    System system(forceField, box, false, 300.0, 1e5, 1.0, {}, {chain}, {}, {1}, 5);
    const LAMMPS::Topology topology = LAMMPS::buildTopology(
        system.components, system.atomData, system.atomTags, system.atomDynamics, system.moleculeData,
        system.simulationBox, system.forceField, system.numberOfIntegerMoleculesPerComponent, system.framework);
    EXPECT_TRUE(topology.triclinic);
    // the tilt factor is the one of the cell: not reduced
    EXPECT_NEAR(topology.xy, 20.0 * std::cos(gammaDegrees * std::numbers::pi / 180.0), 1.0e-9);
    return std::ranges::count_if(topology.warnings, [](const std::string& warning)
                                 { return warning.contains("skewed by more than half a box length"); });
  };
  // xy = 15.3 of lx = 20
  EXPECT_EQ(warningsOf(40.0), 1);
  EXPECT_EQ(warningsOf(140.0), 1);
  // xy = 6.8 of lx = 20
  EXPECT_EQ(warningsOf(70.0), 0);
  EXPECT_EQ(warningsOf(110.0), 0);
}
