// Tests of the guest Ewald sum (src/raspakit/mbx/guest_ewald.h) against MBX. The tests call MBX through
// bblock::System. They do not use a RASPA System.
//
// Each test compares one item that the guest Ewald block reference takes from MBX:
//   - the constant COULOMB and the function Q(a, x) of the damped real-space kernel (elec::gammq),
//   - the co2 site charges and polarizability factors that the adapter gets from a probe system,
//   - the guest-guest permanent energy E_gg and its change for a move, against MBX Electrostatics(false) with PME,
//   - the host-guest energy: 2 Eperm_ext of MBX against C sum_i q_i phi_ext,i for a given external potential.
//
// Units: lengths in A, charges in e, polarizability factors in A^3, potentials in e/A, energies in kcal/mol.

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <span>
#include <sstream>
#include <string>
#include <vector>

#include "../../src/raspakit/mbx/guest_ewald.h"
#include "bblock/system.h"
#include "potential/electrostatics/gammq.h"
#include "tools/constants.h"

namespace
{
using Vec3 = std::array<double, 3>;
using Box = std::array<double, 9>;

// MBX co2 sites in the input order C, O, O (MBX bblock/sys_tools.cpp, SetCharges and SetPolfac).
constexpr std::array<MBXGuestEwald::SiteParameters, 3> co2Sites{
    {{0.502742, 1.2046}, {-0.251371, 0.6722}, {-0.251371, 0.6722}}};
// The adapter accepts the learned values with this tolerance (e and A^3).
constexpr double siteTolerance = 1.0e-12;
constexpr double bondLength = 1.16;  // C-O distance in A

// x-aligned triclinic cell. The rows are the lattice vectors a, b, c in A, in the layout of MBX SetPBC. The
// perpendicular heights are 22.9, 22.8 and 22.5 A. They are more than two times the real-space cutoff of 9 A.
constexpr Box cell{24.0, 0.0, 0.0, -7.0, 23.0, 0.0, 2.5, -3.0, 22.5};

struct Molecule
{
  Vec3 carbon;  // A
  Vec3 axis;    // Direction from C to the first O. The code makes it a unit vector.
};

// Nine co2. Three pairs have a close contact: C-O 1.55 A (molecules 0 and 1), O-O 1.70 A (2 and 3) and C-C 1.90 A
// (4 and 5). The damping of these pairs changes E_gg by approximately 0.09 kcal/mol. Molecule 6 is outside the
// cell; the lattice translation c - a moves it into the cell. The sites of molecule 8 are on the two sides of the
// cell faces at the fractional coordinates s_a = 0 and s_c = 1.
const std::vector<Molecule> molecules{
    {{3.0000, 4.0000, 5.0000}, {0.303046, -0.505076, 0.808122}},
    {{2.4163, 6.1402, 6.5565}, {-0.215387, 0.789754, 0.574367}},
    {{14.0000, 9.0000, 4.0000}, {0.928279, 0.206284, -0.309426}},
    {{17.6955, 8.1245, 3.3597}, {0.915631, -0.389792, -0.098396}},
    {{-1.2000, 17.0000, 15.0000}, {0.101015, 0.909137, 0.404061}},
    {{0.6884, 16.7902, 15.0000}, {0.242851, -0.416385, 0.876154}},
    {{29.5000, 18.0000, -8.5000}, {-0.401529, 0.401529, 0.823134}},
    {{1.5000, 10.0000, 17.5000}, {0.703526, -0.703526, 0.100504}},
    {{-0.5925, 7.4250, 21.9375}, {0.5, 0.0, 0.866}},
};
// The move of the second configuration: molecule 7 goes near molecule 2. E_gg changes by approximately 0.39 kcal/mol.
constexpr std::size_t movedIndex = 7;
const Molecule movedMolecule{{12.2, 11.4, 6.6}, {0.2, 0.9, 0.38}};

// Site coordinates in A: C, O, O for each molecule, molecules in list order.
std::vector<double> siteCoordinates(const std::vector<Molecule>& list)
{
  std::vector<double> xyz;
  xyz.reserve(9 * list.size());
  for (const Molecule& molecule : list)
  {
    const Vec3& u = molecule.axis;
    const double norm = std::sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
    for (const double sign : {0.0, 1.0, -1.0})
    {
      for (std::size_t k = 0; k < 3; ++k) xyz.push_back(molecule.carbon[k] + sign * bondLength * u[k] / norm);
    }
  }
  return xyz;
}

// The MBX settings of the unit tests: alpha 0.6 1/A, grid density 2.5 1/A, spline order 6, cutoff 9 A.
std::string readSettings()
{
  std::ifstream input(MBX_SETTINGS_FILE, std::ios::binary);
  std::ostringstream buffer;
  buffer << input.rdbuf();
  return buffer.str();
}

// Returns the settings text with other values of the electrostatic PME mesh.
std::string withMesh(const std::string& text, double gridDensity, int splineOrder)
{
  nlohmann::json settings = nlohmann::json::parse(text);
  settings["MBX"]["grid_density_elec"] = gridDensity;
  settings["MBX"]["spline_order_elec"] = splineOrder;
  return settings.dump();
}

// Adds one co2 monomer for each 9 coordinates of xyz (A), then sets up MBX in the sequence of the adapter:
// SetUpFromJson, then SetPBC with the cell.
void setUp(bblock::System& mbx, const std::string& settings, std::span<const double> xyz)
{
  int tag = 1;
  for (std::size_t first = 0; first + 9 <= xyz.size(); first += 9)
  {
    const std::span<const double> monomer = xyz.subspan(first, 9);
    mbx.AddMonomer(std::vector<double>(monomer.begin(), monomer.end()), {"C", "O", "O"}, "co2", 1, tag);
    tag += 3;
  }
  mbx.SetUpFromJson(settings);
  mbx.SetPBC(std::vector<double>(cell.begin(), cell.end()));
}

struct PermanentEnergy
{
  double total{};     // MBX GetPermanentElectrostaticEnergy, kcal/mol
  double external{};  // MBX GetPermanentElectrostaticEnergyExternalFieldContribution (Eperm_ext), kcal/mol
};

// The permanent energy does not depend on the induced dipoles. The iterative dipole solver with a very large
// tolerance stops at once, as in the legacy block reference of the adapter.
PermanentEnergy permanentEnergy(bblock::System& mbx)
{
  mbx.SetDipoleMethod("iter");
  mbx.SetDipoleTol(1.0e60);
  mbx.Electrostatics(false);
  return {mbx.GetPermanentElectrostaticEnergy(), mbx.GetPermanentElectrostaticEnergyExternalFieldContribution()};
}

// Settings of the guest Ewald sum from the values that MBX reports, as the adapter makes them.
MBXGuestEwald::Settings sumSettings(bblock::System& mbx, double precision)
{
  double alpha{};
  double gridDensity{};
  std::size_t splineOrder{};
  mbx.GetEwaldParamsElectrostatics(alpha, gridDensity, splineOrder);
  MBXGuestEwald::Settings settings{};
  std::copy(cell.begin(), cell.end(), settings.box.begin());
  settings.alpha = alpha;
  settings.cutoff = mbx.GetRealspaceCutoff();
  settings.precision = precision;
  return settings;
}

std::vector<MBXGuestEwald::SiteParameters> co2Molecule() { return {co2Sites.begin(), co2Sites.end()}; }
}  // namespace

// The header gives the constant of MBX tools/constants.h as a literal.
TEST(mbx_guest_ewald, Coulomb_constant_matches_MBX)
{
  EXPECT_NEAR(MBXGuestEwald::coulomb, constants::COULOMB, 1.0e-15 * constants::COULOMB);
  std::printf("[ guest Ewald ] coulomb %.17g, MBX COULOMB %.17g kcal A/(mol e^2)\n", MBXGuestEwald::coulomb,
              constants::COULOMB);
}

// Q(a, x) for a = 3/4 is the damping function of the kernel. The other values of a test the general function. Both
// codes calculate exp(-x + a ln x - ln Gamma(a)). The rounding of the argument gives a relative error of
// approximately 1e-16 (x + 1). The tolerance is 2e-15 (x + 10), relative.
TEST(mbx_guest_ewald, GammaQ_matches_elec_gammq)
{
  double largest = 0.0;  // largest ratio of the difference to the tolerance
  std::size_t points = 0;
  for (const double a : {0.5, 0.75, 1.0, 1.5, 2.5})
  {
    // A logarithmic grid from 1e-12 to 700, the point x = 0 and points at the change from the series to the continued
    // fraction (x = a + 1).
    std::vector<double> values{0.0, a + 1.0, std::nextafter(a + 1.0, 0.0), std::nextafter(a + 1.0, 100.0)};
    constexpr int steps = 600;
    const double decades = std::log10(700.0) + 12.0;
    for (int i = 0; i <= steps; ++i) values.push_back(1.0e-12 * std::pow(10.0, decades * i / steps));
    for (const double x : values)
    {
      const double reference = elec::gammq(a, x);
      const double value = MBXGuestEwald::gammaQ(a, x);
      const double tolerance = 2.0e-15 * (x + 10.0) * std::fabs(reference);
      EXPECT_NEAR(value, reference, tolerance) << "a = " << a << ", x = " << x;
      if (tolerance > 0.0) largest = std::max(largest, std::fabs(value - reference) / tolerance);
      ++points;
    }
  }
  std::printf("[ guest Ewald ] gammaQ against elec::gammq at %zu points: largest difference %.3f of the tolerance\n",
              points, largest);
}

// The adapter learns the site values from a probe system with one monomer in the geometry of the component
// definition, then it compares them with the co2 constants. This test makes the same probe.
TEST(mbx_guest_ewald, Learned_co2_sites_match_constants)
{
  const std::string settings = readSettings();
  bblock::System probe;
  // Geometry of examples/raspa3_mbx/6_gcmc_co2_mg_mof74/co2.json (A).
  probe.AddMonomer({3.821676, 15.605912, 4.899919, 4.848782, 15.094770, 4.979208, 2.794570, 16.117053, 4.820629},
                   {"C", "O", "O"}, "co2", 1, 1);
  probe.SetUpFromJson(settings);
  const std::vector<double> charges = probe.GetCharges();
  const std::vector<double> polarizabilityFactors = probe.GetPolarizabilityFactors();
  ASSERT_EQ(charges.size(), co2Sites.size());
  ASSERT_EQ(polarizabilityFactors.size(), co2Sites.size());
  std::vector<MBXGuestEwald::SiteParameters> learned;
  double netCharge = 0.0;
  for (std::size_t i = 0; i < co2Sites.size(); ++i)
  {
    EXPECT_NEAR(charges[i], co2Sites[i].charge, siteTolerance) << "site " << i;
    EXPECT_NEAR(polarizabilityFactors[i], co2Sites[i].polfac, siteTolerance) << "site " << i;
    learned.push_back({charges[i], polarizabilityFactors[i]});
    netCharge += charges[i];
  }
  EXPECT_NEAR(netCharge, 0.0, siteTolerance);

  // The settings file gives alpha 0.6 1/A and the two-body cutoff 9 A. MBX uses the two-body cutoff as the
  // real-space cutoff when the file has no realspace_cutoff.
  double alpha{};
  double gridDensity{};
  std::size_t splineOrder{};
  probe.GetEwaldParamsElectrostatics(alpha, gridDensity, splineOrder);
  EXPECT_DOUBLE_EQ(alpha, 0.6);
  EXPECT_DOUBLE_EQ(gridDensity, 2.5);
  EXPECT_EQ(splineOrder, 6u);
  EXPECT_DOUBLE_EQ(probe.GetRealspaceCutoff(), 9.0);

  MBXGuestEwald::Settings sum{};
  std::copy(cell.begin(), cell.end(), sum.box.begin());
  sum.alpha = alpha;
  sum.cutoff = probe.GetRealspaceCutoff();
  EXPECT_NO_THROW(MBXGuestEwald::Sum(sum, learned));
  std::printf("[ guest Ewald ] learned co2 charges %.9g %.9g %.9g e, polarizability factors %.9g %.9g %.9g A^3\n",
              charges[0], charges[1], charges[2], polarizabilityFactors[0], polarizabilityFactors[1],
              polarizabilityFactors[2]);
}

// MBX calculates the reciprocal part of E_gg with PME on a mesh, the guest Ewald sum with a direct sum over wave
// vectors. The real-space and constant parts use the same formulas. The precision 1e-14 makes the truncation of the
// direct sum negligible (below 1e-10 kcal/mol), so the difference is the PME error. A textbook smooth PME model of
// this configuration (not helPME) gives these PME errors (kcal/mol): mesh 2.5 1/A and order 6: 2.0e-4 in E_gg and
// 2.5e-5 in the change of the move; mesh 5 1/A and order 8: 1.3e-8 and 2.7e-9. The tolerances are larger by a
// factor of 20 or more. The damping of the close contacts (0.09 kcal/mol) is larger than each tolerance by a factor
// of 18 or more.
TEST(mbx_guest_ewald, Guest_guest_energy_matches_MBX_PME)
{
  struct Mesh
  {
    double gridDensity;  // 1/A
    int splineOrder;
    double energyTolerance;      // kcal/mol
    double differenceTolerance;  // kcal/mol
  };
  const std::array<Mesh, 2> meshes{{{2.5, 6, 5.0e-3, 5.0e-4}, {5.0, 8, 2.0e-6, 2.0e-7}}};
  constexpr double precision = 1.0e-14;

  const std::vector<double> before = siteCoordinates(molecules);
  std::vector<Molecule> movedList = molecules;
  movedList[movedIndex] = movedMolecule;
  const std::vector<double> after = siteCoordinates(movedList);
  const std::span<const double> added = std::span<const double>(after).subspan(9 * movedIndex, 9);
  const std::string base = readSettings();

  for (const Mesh& mesh : meshes)
  {
    const std::string settings = withMesh(base, mesh.gridDensity, mesh.splineOrder);
    bblock::System first;
    setUp(first, settings, before);
    const double pmeBefore = permanentEnergy(first).total;
    bblock::System second;
    setUp(second, settings, after);
    const double pmeAfter = permanentEnergy(second).total;

    MBXGuestEwald::Sum sum(sumSettings(first, precision), co2Molecule());
    const double directBefore = sum.rebuild(before);
    const double directAfter = sum.trial(before, movedIndex, added);
    // The incremental energy agrees with a full evaluation to the rounding of the full sums.
    EXPECT_NEAR(sum.evaluate(after), directAfter, 1.0e-10);

    std::printf(
        "[ guest Ewald ] mesh %.1f 1/A, order %d, %zu wave vectors: E_gg PME %.12f direct %.12f (difference "
        "%.3e); after the move PME %.12f direct %.12f (difference %.3e); change PME %.12f direct %.12f "
        "(difference %.3e) kcal/mol\n",
        mesh.gridDensity, mesh.splineOrder, sum.numberOfWaveVectors(), pmeBefore, directBefore,
        directBefore - pmeBefore, pmeAfter, directAfter, directAfter - pmeAfter, pmeAfter - pmeBefore,
        directAfter - directBefore, (directAfter - directBefore) - (pmeAfter - pmeBefore));
    EXPECT_NEAR(directBefore, pmeBefore, mesh.energyTolerance);
    EXPECT_NEAR(directAfter, pmeAfter, mesh.energyTolerance);
    EXPECT_NEAR(directAfter - directBefore, pmeAfter - pmeBefore, mesh.differenceTolerance);
  }

  // Without the damping (polarizability factors 0), E_gg changes by much more than the tolerances. Thus the test
  // is sensitive to the damping terms.
  bblock::System probe;
  setUp(probe, base, before);
  std::vector<MBXGuestEwald::SiteParameters> undamped = co2Molecule();
  for (MBXGuestEwald::SiteParameters& site : undamped) site.polfac = 0.0;
  const MBXGuestEwald::Settings settings = sumSettings(probe, precision);
  const double damped = MBXGuestEwald::Sum(settings, co2Molecule()).evaluate(before);
  const double damping = damped - MBXGuestEwald::Sum(settings, undamped).evaluate(before);
  std::printf("[ guest Ewald ] damping part of E_gg: %.6f kcal/mol\n", damping);
  EXPECT_GT(std::fabs(damping), 0.05);
}

// MB-pol water has four electrostatic sites: O, H, H and the M site, which carries the charge of the oxygen (the
// oxygen itself has none). MBX places the M site and takes the charges from the geometry of the molecule; with
// rigid molecules of one geometry they are the same for all of them, as the adapter requires. The test makes the
// probe of the adapter for the site values and compares E_gg and the change of a move with the PME of MBX, as the
// test of co2 above does. The pairs within a molecule are excluded; the nearest molecules have O-O at 2.8 A.
TEST(mbx_guest_ewald, Water_with_its_M_site_matches_MBX_PME)
{
  struct Mesh
  {
    double gridDensity;  // 1/A
    int splineOrder;
    double energyTolerance;      // kcal/mol
    double differenceTolerance;  // kcal/mol
  };
  const std::array<Mesh, 2> meshes{{{2.5, 6, 5.0e-3, 5.0e-4}, {5.0, 8, 2.0e-6, 2.0e-7}}};
  constexpr double precision = 1.0e-14;
  constexpr double bond = 0.9572;                               // O-H in A
  const double angle = 104.52 * std::acos(-1.0) / 180.0;        // H-O-H

  // O, H, H of a molecule with the oxygen at 'center', turned by the angles a (about z) and b (about x).
  const auto water = [&](const Vec3& center, double a, double b)
  {
    const std::array<Vec3, 2> hydrogens{
        {{bond, 0.0, 0.0}, {bond * std::cos(angle), bond * std::sin(angle), 0.0}}};
    std::array<double, 9> sites{};
    std::copy(center.begin(), center.end(), sites.begin());
    for (std::size_t h = 0; h < 2; ++h)
    {
      const Vec3& r = hydrogens[h];
      const Vec3 z{std::cos(a) * r[0] - std::sin(a) * r[1], std::sin(a) * r[0] + std::cos(a) * r[1], r[2]};
      const Vec3 x{z[0], std::cos(b) * z[1] - std::sin(b) * z[2], std::sin(b) * z[1] + std::cos(b) * z[2]};
      for (std::size_t k = 0; k < 3; ++k) sites[3 * (h + 1) + k] = center[k] + x[k];
    }
    return sites;
  };
  // Eight molecules. Two pairs are at the distance of a hydrogen bond (O-O 2.8 A); molecule 6 is outside the cell.
  std::vector<std::array<double, 9>> list{
      water({3.0, 4.0, 5.0}, 0.3, 1.1),     water({5.8, 4.0, 5.0}, 2.0, 0.4),    water({14.0, 9.0, 4.0}, 4.1, 2.2),
      water({14.0, 11.8, 4.0}, 1.2, 5.0),   water({-1.2, 17.0, 15.0}, 0.7, 3.3), water({8.0, 16.0, 12.0}, 5.5, 0.9),
      water({29.5, 18.0, -8.5}, 2.9, 1.7),  water({1.5, 10.0, 17.5}, 3.6, 4.4)};
  constexpr std::size_t moved = 7;
  const std::array<double, 9> movedWater = water({11.6, 10.2, 6.1}, 0.9, 2.6);

  const auto setUpWater = [&](bblock::System& mbx, const std::string& settings,
                              const std::vector<std::array<double, 9>>& molecules)
  {
    int tag = 1;
    for (const std::array<double, 9>& sites : molecules)
    {
      mbx.AddMonomer(std::vector<double>(sites.begin(), sites.end()), {"O", "H", "H"}, "h2o", 1, tag);
      tag += 3;
    }
    mbx.SetUpFromJson(settings);
    mbx.SetPBC(std::vector<double>(cell.begin(), cell.end()));
  };
  const std::string base = readSettings();

  // the probe of the adapter: one molecule
  bblock::System probe;
  probe.AddMonomer(std::vector<double>(list[0].begin(), list[0].end()), {"O", "H", "H"}, "h2o", 1, 1);
  probe.SetUpFromJson(base);
  const std::vector<double> charges = probe.GetCharges();
  const std::vector<double> factors = probe.GetPolarizabilityFactors();
  ASSERT_EQ(charges.size(), 4uz);
  ASSERT_EQ(factors.size(), 4uz);
  EXPECT_EQ(charges[0], 0.0);
  EXPECT_LT(charges[3], -0.5);
  EXPECT_NEAR(charges[0] + charges[1] + charges[2] + charges[3], 0.0, siteTolerance);
  std::vector<MBXGuestEwald::SiteParameters> sites;
  for (std::size_t i = 0; i < 4; ++i) sites.push_back({charges[i], factors[i]});
  std::printf("[ guest Ewald ] learned h2o charges %.9g %.9g %.9g %.9g e, polarizability factors %.9g %.9g %.9g "
              "%.9g A^3\n",
              charges[0], charges[1], charges[2], charges[3], factors[0], factors[1], factors[2], factors[3]);

  std::vector<std::array<double, 9>> movedList = list;
  movedList[moved] = movedWater;
  for (const Mesh& mesh : meshes)
  {
    const std::string settings = withMesh(base, mesh.gridDensity, mesh.splineOrder);
    bblock::System first;
    setUpWater(first, settings, list);
    bblock::System second;
    setUpWater(second, settings, movedList);
    // the four sites of every molecule, in the order they were given, with the charges of the probe
    const std::vector<double> before = first.GetXyz();
    const std::vector<double> after = second.GetXyz();
    ASSERT_EQ(before.size(), 12 * list.size());
    ASSERT_EQ(after.size(), 12 * list.size());
    const std::vector<double> allCharges = first.GetCharges();
    ASSERT_EQ(allCharges.size(), 4 * list.size());
    for (std::size_t m = 0; m < list.size(); ++m)
    {
      // MBX gives the molecules in the order they came in, each in the cell: O, H, H as they were (the bond
      // lengths), and the molecules that did not move at the same place in the two systems.
      for (std::size_t h = 1; h < 3; ++h)
      {
        double r2 = 0.0;
        for (std::size_t k = 0; k < 3; ++k)
          r2 += (before[12 * m + 3 * h + k] - before[12 * m + k]) * (before[12 * m + 3 * h + k] - before[12 * m + k]);
        ASSERT_NEAR(std::sqrt(r2), bond, 1.0e-10) << "molecule " << m;
      }
      for (std::size_t k = 0; k < 12; ++k)
      {
        if (m != moved) ASSERT_EQ(before[12 * m + k], after[12 * m + k]) << "molecule " << m;
      }
      for (std::size_t i = 0; i < 4; ++i)
        EXPECT_NEAR(allCharges[4 * m + i], charges[i], 1.0e-10) << "molecule " << m << " site " << i;
    }
    const double pmeBefore = permanentEnergy(first).total;
    const double pmeAfter = permanentEnergy(second).total;

    MBXGuestEwald::Sum sum(sumSettings(first, precision), sites);
    ASSERT_EQ(sum.sitesPerMolecule(), 4uz);
    const double directBefore = sum.rebuild(before);
    const double directAfter = sum.trial(before, moved, std::span<const double>(after).subspan(12 * moved, 12));
    EXPECT_NEAR(sum.evaluate(after), directAfter, 1.0e-10);
    std::printf("[ guest Ewald ] h2o, mesh %.1f 1/A, order %d: E_gg PME %.12f direct %.12f (difference %.3e); "
                "change PME %.12f direct %.12f (difference %.3e) kcal/mol\n",
                mesh.gridDensity, mesh.splineOrder, pmeBefore, directBefore, directBefore - pmeBefore,
                pmeAfter - pmeBefore, directAfter - directBefore,
                (directAfter - directBefore) - (pmeAfter - pmeBefore));
    EXPECT_NEAR(directBefore, pmeBefore, mesh.energyTolerance);
    EXPECT_NEAR(directAfter, pmeAfter, mesh.energyTolerance);
    EXPECT_NEAR(directAfter - directBefore, pmeAfter - pmeBefore, mesh.differenceTolerance);
    EXPECT_GT(std::fabs(directAfter - directBefore), 0.05);
  }
}

// In host-field mode the adapter gives MBX the framework potential and field at each guest site. MBX adds the
// potential to the site potentials. Thus GetPermanentElectrostaticEnergy() = E_gg + Eperm_ext with
// Eperm_ext = 0.5 C sum_i q_i phi_ext,i, and the host-guest energy is 2 Eperm_ext. The guest Ewald reference
// calculates the host-guest energy as C sum_i q_i phi_ext,i with the learned charges.
TEST(mbx_guest_ewald, External_potential_gives_host_guest_energy)
{
  const std::string settings = readSettings();
  const std::vector<double> xyz = siteCoordinates(molecules);
  const std::size_t sites = xyz.size() / 3;

  bblock::System plain;
  setUp(plain, settings, xyz);
  const PermanentEnergy withoutPotential = permanentEnergy(plain);
  EXPECT_EQ(withoutPotential.external, 0.0);

  bblock::System host;
  setUp(host, settings, xyz);
  // GetXyz gives the sites in the input order, as the adapter uses them for the framework field cache.
  const std::vector<double> positions = host.GetXyz();
  const std::vector<double> charges = host.GetCharges();
  ASSERT_EQ(positions.size(), xyz.size());
  ASSERT_EQ(charges.size(), sites);

  // A potential in e/A that changes over approximately 2 A, and its field -grad(phi) in e/A^2.
  std::vector<double> phi(sites), field(3 * sites);
  double withMBXCharges = 0.0;  // e^2/A
  double withConstants = 0.0;   // e^2/A
  double scale = 0.0;           // sum_i |q_i phi_i| in e^2/A
  for (std::size_t i = 0; i < sites; ++i)
  {
    const double x = positions[3 * i];
    const double y = positions[3 * i + 1];
    const double z = positions[3 * i + 2];
    phi[i] = 0.3 * std::sin(2.7 * x) + 0.2 * std::cos(3.1 * y + 0.4) + 0.1 * std::sin(1.9 * z - 0.7) - 0.05;
    field[3 * i] = -0.3 * 2.7 * std::cos(2.7 * x);
    field[3 * i + 1] = 0.2 * 3.1 * std::sin(3.1 * y + 0.4);
    field[3 * i + 2] = -0.1 * 1.9 * std::cos(1.9 * z - 0.7);
    withMBXCharges += charges[i] * phi[i];
    withConstants += co2Sites[i % co2Sites.size()].charge * phi[i];
    scale += std::fabs(charges[i] * phi[i]);
  }
  host.SetExternalElectrostaticPotentialAndFieldInSites(phi, field);
  const PermanentEnergy withPotential = permanentEnergy(host);

  const double hostGuestMBX = 2.0 * withPotential.external;
  const double hostGuestReference = MBXGuestEwald::coulomb * withConstants;
  const double tolerance = 1.0e-10 * MBXGuestEwald::coulomb * scale;
  std::printf(
      "[ guest Ewald ] host-guest energy: 2 Eperm_ext %.12f, C sum q phi %.12f (difference %.3e, tolerance "
      "%.1e) kcal/mol\n",
      hostGuestMBX, hostGuestReference, hostGuestMBX - hostGuestReference, tolerance);
  EXPECT_NEAR(hostGuestMBX, hostGuestReference, tolerance);
  EXPECT_NEAR(MBXGuestEwald::coulomb * withMBXCharges, hostGuestReference, tolerance);
  // The guest-guest part is the energy without the external potential: E_gg = permanent - Eperm_ext. The two MBX
  // evaluations differ only in the sum order of the site energies. Its rounding is below 1e-9 kcal/mol.
  EXPECT_NEAR(withPotential.total - withPotential.external, withoutPotential.total, 1.0e-9);
  std::printf("[ guest Ewald ] E_gg without the potential %.12f, permanent - Eperm_ext with it %.12f kcal/mol\n",
              withoutPotential.total, withPotential.total - withPotential.external);
}
