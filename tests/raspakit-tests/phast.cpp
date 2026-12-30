#include <gtest/gtest.h>

import std;
import archive;
import atom;
import double3;
import double3x3;
import units;
import pseudo_atom;
import forcefield;
import simulationbox;
import vdwparameters;
import potential_pair_vdw;
import potential_pair_derivatives;
import interactions_phast;
import running_energy;
import energy_status;
import component;
import framework;
import system;
import mc_moves_move_types;

namespace
{
ForceField pairField(bool shifted = false)
{
  // Intentionally request a different LJ mixing rule.
  return ForceField({{"Kr", false, 83.798, 0.0, 2.497, 36, true}, {"Xe", false, 131.293, 0.0, 4.026, 54, true}},
                    {VDWParameters(VDWParameters::stringToEnum("PHAST"), {3.52894, 4.03477, 130.1, 3981, 149225}),
                     VDWParameters(VDWParameters::stringToEnum("PHAHST"), {3.24691, 4.47518, 288.4, 11390, 551047})},
                    ForceField::MixingRule::SixthPower, 12.0, 12.0, 12.0, shifted, true, false);
}

TEST(phast, pair_reference_and_smith_mixing)
{
  const ForceField ff = pairField();
  EXPECT_EQ(ff(0, 1), ff(1, 0));
  // Independent MPMC reference in K. Rows are Kr-Kr, Kr-Xe and Xe-Xe.
  constexpr double r[] = {3.4, 4.2, 6.0};
  constexpr double energy[][3] = {{409.07097736078765, -186.56832458849857, -25.100798066927716},
                                  {1318.333523694895, -233.04678879601227, -38.62558561124644},
                                  {3090.5402560756165, -260.434918952925, -59.55967839992613}};
  for (std::size_t i = 0; i <= 1; ++i)
    for (std::size_t j = i; j <= 1; ++j)
      for (std::size_t k = 0; k < 3; ++k)
      {
        const auto& p = ff(i, j);
        const double rr = r[k] * r[k];
        EXPECT_NEAR(p.potentialEnergyAtFullCoupling(rr) * Units::EnergyToKelvin, energy[i + j][k], 1e-8);
        EXPECT_NEAR(Potentials::potentialVDW<0>(ff, 1.0, 1.0, rr, i, j).energy * Units::EnergyToKelvin,
                    energy[i + j][k], 1e-8);
      }
  const auto& p = ff(0, 1);
  EXPECT_LT(p.tailCorrectionEnergy, 0.0);
  EXPECT_GT(p.tailCorrectionPressure, 0.0);
  EXPECT_NEAR(Potentials::potentialVDW<0>(pairField(true), 1.0, 1.0, 144.0, 0, 1).energy, 0.0, 1e-9);
}

TEST(phast, near_overlap_and_derivatives)
{
  const auto ff = pairField();
  const auto& p = ff(0, 1);
  for (double rr : {0.0, 1e-16, 1e-10, 1e-4, 0.01})
  {
    const double e = Potentials::potentialVDW<0>(ff, 1.0, 1.0, rr, 0, 1).energy;
    EXPECT_GT(e, 0.5 * p.parameters.x);
    EXPECT_NEAR(e, p.potentialEnergyAtFullCoupling(rr), 1e-9 * p.parameters.x);
  }
  const auto energy = [&](double r, double s)
  { return Potentials::potentialVDW<0>(ff, s, 1.0, r * r, 0, 1).energy * Units::EnergyToKelvin; };
  for (double s : {0.65, 1.0})
  {
    const double r = 4.35, h = 1e-4;
    const auto d = Potentials::potentialVDW<2>(ff, s, 1.0, r * r, 0, 1);
    EXPECT_NEAR(d.firstDerivativeFactor * r * Units::EnergyToKelvin, (energy(r + h, s) - energy(r - h, s)) / (2 * h),
                1e-4);
    EXPECT_NEAR((d.firstDerivativeFactor + r * r * d.secondDerivativeFactor) * Units::EnergyToKelvin,
                (energy(r + h, s) + energy(r - h, s) - 2 * energy(r, s)) / (h * h), 1e-3);
    if (s < 1.0)
      EXPECT_NEAR(d.dUdlambda * Units::EnergyToKelvin, (energy(r, s + h) - energy(r, s - h)) / (2 * h), 1e-4);
  }
}

TEST(phast, reject_bad_parameters)
{
  using Type = VDWParameters::Type;
  EXPECT_THROW(VDWParameters(Type::PHAST, {3.2, 4.5}), std::invalid_argument);
  EXPECT_THROW(VDWParameters(Type::PHAST, {0, 4, 5, 6, 7}), std::invalid_argument);
  EXPECT_THROW(VDWParameters(Type::PHAST, {3, 4, 5, -1, 7}), std::invalid_argument);
  EXPECT_THROW(VDWParameters(Type::PHAST, {300, 4, 5, 6, 7}), std::invalid_argument);
}

TEST(phast, binary_restart_retains_cross_parameters_and_induction)
{
  auto ff = pairField(true);
  ff.phastMutualPolarization = true;
  const auto path = std::filesystem::temp_directory_path() / "raspa3_phast_round_trip.bin";
  {
    std::ofstream file(path, std::ios::binary);
    Archive<std::ofstream> output(file);
    output << ff;
  }
  ForceField restored;
  {
    std::ifstream file(path, std::ios::binary);
    Archive<std::ifstream> input(file);
    input >> restored;
  }
  std::filesystem::remove(path);
  EXPECT_TRUE(restored.phastMutualPolarization);
  EXPECT_EQ(restored(0, 1), ff(0, 1));
  EXPECT_EQ(restored.pseudoAtoms, ff.pseudoAtoms);
}

TEST(phast, full_dipole_solve_and_mc_differences)
{
  ForceField ff = pairField();
  ff.pseudoAtoms.push_back({"Cu", true, 63.5463, 0.6, 0.29252, 29, true});
  ff.pseudoAtoms.push_back({"O", true, 15.999, -0.6, 1.68064, 8, true});
  const SimulationBox box(30.0, 30.0, 30.0);
  std::vector<Atom> host{Atom(double3(0, 0, 0), 0.6, 1.0, 0, 2, 0, 0, 0),
                         Atom(double3(1.7, 1.4, -0.8), -0.6, 1.0, 0, 3, 0, 0, 0)};
  std::vector<Atom> gas{Atom(double3(3.1, -0.8, 0.5), 0.0, 1.0, 0, 1, 0, 0, 0),
                        Atom(double3(1.6, 3.5, 2.9), 0.0, 1.0, 1, 0, 1, 0, 0)};
  const auto first = std::span(gas).first(1);
  const auto last = std::span(gas).last(1);
  const double k = Units::CoulombicConversionFactor;
  EXPECT_EQ(Interactions::phastInduction(ff, box, host, {}), 0.0);
  EXPECT_EQ(Interactions::phastInduction(ff, box, {}, gas), 0.0);

  // Independently solved by Gauss-Jordan elimination on the entire 9x9 / 12x12 dipole matrices.
  const double e1 = Interactions::phastInduction(ff, box, host, first);
  EXPECT_NEAR(e1 / k, -0.00459885714077756, 1e-13);
  double3x3 strain{};
  const double e2 = Interactions::phastInduction(ff, box, host, gas, &strain);
  EXPECT_NEAR(e2 / k, -0.004810614964273521, 1e-13);
  auto add = Interactions::phastInductionDifference(ff, box, host, first, last, {}, e1);
  auto del = Interactions::phastInductionDifference(ff, box, host, gas, {}, last, e2);
  ASSERT_TRUE(add && del);
  EXPECT_NEAR(*add, e2 - e1, 1e-10);
  EXPECT_NEAR(*del, e1 - e2, 1e-10);
  auto moved = gas[0];
  moved.position.x += 0.6;
  auto translate = Interactions::phastInductionDifference(ff, box, host, gas, {&moved, 1}, first, e2);
  ASSERT_TRUE(translate);
  EXPECT_NEAR((e2 + *translate) / k, -0.00244656901070521, 1e-13);
  EXPECT_NEAR(Interactions::phastInduction(ff, box, host, gas), e2, 1e-10);

  // All separations are inside the primary image. A homogeneous strain also moves the host.
  const auto strained = [&](double dx, double dy)
  {
    auto a = host, b = gas;
    for (auto* list : {&a, &b})
      for (auto& site : *list) site.position.x += dx * site.position.x + dy * site.position.y;
    return Interactions::phastInduction(ff, box, a, b);
  };
  constexpr double h = 1e-5;
  EXPECT_NEAR(strain.ax / k, (strained(h, 0) - strained(-h, 0)) / (2 * h * k), 1e-9);
  EXPECT_NEAR(strain.ay / k, (strained(0, h) - strained(0, -h)) / (2 * h * k), 1e-9);
  gas[0].position.x += 30;
  EXPECT_NEAR(Interactions::phastInduction(ff, box, host, gas) / k, e2 / k, 1e-13);
  // The x separation of the two host sites is exactly half the cell. Rewrapping
  // one coordinate must not change the induced energy through the xy/xz blocks.
  host[1].position.x = 15;
  const double boundary = Interactions::phastInduction(ff, box, host, gas);
  host[1].position.x = -15;
  EXPECT_NEAR(Interactions::phastInduction(ff, box, host, gas), boundary, 1e-10);
  ff.pseudoAtoms[1].polarizability = 0;
  EXPECT_THROW(Interactions::phastInduction(ff, box, host, gas), std::invalid_argument);
}
Atom noble(double3 position, std::uint16_t type) { return Atom(position, 0.0, 1.0, 0, type, 0, 0, 0); }

TEST(phast, cdm_replaces_c6_and_preserves_the_empty_host_reference)
{
  auto ff = pairField();
  const SimulationBox box(32, 32, 32);
  std::vector<Atom> gas{noble(double3(0, 0, 0), 0), noble(double3(4.2, 0, 0), 1),
                        noble(double3(2.1, 3.637306695894642, 0), 1)};
  const auto energy = [&](std::span<const Atom> host, std::span<const Atom> guests)
  { return Units::EnergyToKelvin * Interactions::phastDispersion(ff, box, host, guests); };
  const auto pair = std::span(gas).first(2);
  EXPECT_EQ(energy(pair, {}), 0.0);
  EXPECT_EQ(energy({}, std::span(gas).first(1)), 0.0);
  // MPMC bab2c062 at 4.2 A. CDM = -243.72651493 K and the replaced
  // damped Kr-Xe C6 term = -241.62436845 K. The original C8/C10 terms stay in the pair kernel.
  EXPECT_NEAR(energy({}, pair), -2.102146477706, 1e-8);
  EXPECT_NEAR(energy({}, gas), 0.538001744905, 1e-8);
  EXPECT_NEAR(energy(pair, std::span(gas).last(1)), energy({}, gas) - energy({}, pair), 1e-8);
  std::swap(gas[0], gas[2]);
  EXPECT_NEAR(energy({}, gas), 0.538001744905, 1e-8);
  EXPECT_NEAR(energy({}, pair), -6.555451526979, 1e-8);
  gas[2].type = 1;
  EXPECT_NEAR(energy({}, gas), -2.733520317687, 1e-8);
  gas[0].type = gas[1].type = 0;
  EXPECT_NEAR(energy({}, pair), -1.166516956197, 1e-8);
  EXPECT_NEAR(energy({}, gas), 2.190176980128, 1e-8);
  gas[0].type = gas[1].type = 1;
  gas[0].position = double3(0, 0, 0);
  gas[1].position.x = 13.2;  // No pair subtraction beyond the 12 A cutoff.
  EXPECT_NEAR(energy({}, pair), -0.3780384116046, 1e-8);
  gas[1].position.x += 32.0;
  EXPECT_NEAR(energy({}, pair), -0.3780384116046, 1e-8);
  gas[1].position.x = 1.6;
  EXPECT_THROW(energy({}, pair), std::runtime_error);
  EXPECT_FALSE(Interactions::phastDispersionDifference(ff, box, {}, pair.first(1), pair.last(1), {}, 0.0));
}

TEST(phast, screened_trial_matches_full_spectrum_after_rejected_moves_and_changes_of_host)
{
  auto ff = pairField();
  const SimulationBox box(32, 32, 32);
  std::vector<Atom> host{noble(double3(0, 0, 0), 1), noble(double3(3.9, 1.0, 0), 0)};
  std::vector<Atom> gas{noble(double3(2.1, -3.8, 0.4), 1), noble(double3(1.8, 3.9, 1.4), 0),
                        noble(double3(0.4, 0.3, 4.2), 1)};
  const auto solve = [&](std::span<const Atom> sites) { return Interactions::phastDispersion(ff, box, host, sites); };
  for (double damping : {3.042, 2.1304, 2.342, 2.554})
  {
    ff.phastMBDDamping = damping;
    host[1].position.x += 0.3;
    const auto first = std::span(gas).first(2);
    const auto third = std::span(gas).last(1);
    const double base = solve(first);
    const double all = solve(gas);
    auto move = gas[0];
    move.position.y -= 1.2;
    auto changed = gas;
    changed[0] = move;
    const auto delta = [&](std::span<const Atom> now, std::span<const Atom> added, std::span<const Atom> old,
                           double current, double expected)
    {
      auto trial = Interactions::phastDispersionDifference(ff, box, host, now, added, old, current);
      ASSERT_TRUE(trial);
      EXPECT_NEAR(Units::EnergyToKelvin * (*trial + current - expected), 0.0, 1e-7);
    };
    delta(first, third, {}, base, all);
    delta(gas, {&move, 1}, first.first(1), all, solve(changed));  // Leave translation uncommitted.
    delta(gas, {}, third, all, base);
    delta(gas, {}, first.last(1), all, solve(std::vector<Atom>{gas[0], gas[2]}));
    auto overlap = gas[0];
    overlap.position = double3(1.0, 0, 0);
    EXPECT_FALSE(Interactions::phastDispersionDifference(ff, box, host, gas, {&overlap, 1}, third, all));
    delta(first, third, {}, base, all);
  }
}

TEST(phast, dispersion_strain_includes_screening_and_pair_subtraction)
{
  const auto ff = pairField();
  const SimulationBox box(32, 32, 32);
  const std::vector<Atom> host{noble(double3(0, 0, 0), 1), noble(double3(4.1, 0.5, 0), 0)};
  const std::vector<Atom> gas{noble(double3(1.9, -3.0, -1.1), 0), noble(double3(1.3, 3.9, 1.8), 1)};
  double3x3 strain{};
  Interactions::phastDispersion(ff, box, host, gas, &strain);
  const auto deformed = [&](double dx, double dy)
  {
    auto a = host, b = gas;
    for (auto* list : {&a, &b})
      for (auto& site : *list) site.position.x += dx * site.position.x + dy * site.position.y;
    return Interactions::phastDispersion(ff, box, a, b) * Units::EnergyToKelvin;
  };
  constexpr double h = 2e-5;
  EXPECT_NEAR(strain.ax * Units::EnergyToKelvin, (deformed(h, 0) - deformed(-h, 0)) / (2 * h), 5e-5);
  EXPECT_NEAR(strain.ay * Units::EnergyToKelvin, (deformed(0, h) - deformed(0, -h)) / (2 * h), 5e-5);
}

TEST(phast, dispersion_restart_and_energy_accounting)
{
  auto ff = pairField();
  ff.phastMBD = ff.phastGPU = true;
  ff.phastMBDDamping = 2.342;
  RunningEnergy e;
  e.phastMBD = -3.75;
  e.polarization = -1.25;
  e.frameworkMoleculeVDW = -8.0;
  EnergyStatus status;
  EXPECT_EQ(status.numberOfComponents, 0u);
  EXPECT_EQ(status.numberOfFrameworks, 0u);
  EXPECT_EQ(status.numberOfExternalFields, 0u);
  status.phastMBD.energy = e.phastMBD;
  status.polarizationEnergy.energy = e.polarization;
  const auto path = std::filesystem::temp_directory_path() / "raspa3_phast_mbd_round_trip.bin";
  {
    std::ofstream file(path, std::ios::binary);
    Archive<std::ofstream> output(file);
    output << ff << e << status;
  }
  ForceField restored;
  RunningEnergy loaded;
  EnergyStatus averages;
  {
    std::ifstream file(path, std::ios::binary);
    Archive<std::ifstream> input(file);
    input >> restored >> loaded >> averages;
  }
  std::filesystem::remove(path);
  EXPECT_TRUE(restored.phastMBD && restored.phastGPU);
  EXPECT_DOUBLE_EQ(restored.phastMBDDamping, ff.phastMBDDamping);
  EXPECT_DOUBLE_EQ(loaded.potentialEnergy(), -13.0);
  EXPECT_DOUBLE_EQ(loaded.VanDerWaalsEnergy(), -11.75);
  EXPECT_DOUBLE_EQ((loaded - e).phastMBD, 0.0);
  EXPECT_DOUBLE_EQ((averages + status).phastMBD.energy, -7.5);
  auto cpuCopy = restored;
  cpuCopy.phastGPU = false;
  EXPECT_EQ(cpuCopy, restored);
}

TEST(phast, triclinic_wigner_seitz_minimum_image_symmetry_and_strain)
{
  ForceField ff = pairField();
  ff.pseudoAtoms.push_back({"Cu", true, 63.5463, 0.6, 0.29252, 29, true});
  ff.pseudoAtoms.push_back({"O", true, 15.999, -0.6, 1.68064, 8, true});
  ff.data.clear();
  ff = ForceField(ff.pseudoAtoms,
                  {VDWParameters(VDWParameters::Type::PHAST, {3.52894, 4.03477, 130.1, 3981, 149225}),
                   VDWParameters(VDWParameters::Type::PHAST, {3.24691, 4.47518, 288.4, 11390, 551047}),
                   VDWParameters(VDWParameters::Type::PHAST, {8.82345, 2.73851, 6.96956, 262.82938, 13951.4974}),
                   VDWParameters(VDWParameters::Type::PHAST, {3.89544, 3.23867, 27.70093, 709.36452, 19820.89339})},
                  ForceField::MixingRule::Lorentz_Berthelot, 11.0, 11.0, 11.0, false, false, false);
  ff.phastMutualPolarization = true;
  ff.phastMBD = true;

  const double angle = 60.0 * Units::DegreesToRadians;
  const SimulationBox box(32.0, 32.0, 32.0, angle, angle, angle, SimulationBox::Type::Triclinic);
  // Place sites at fractional deltas (0.49, 0.45, 0.0) and (0.49, 0.44, 0.0) inside the Wigner-Seitz cell
  // where naive fractional rounding gives ~26.1 A instead of the true ~15.5 A periodic image (-1, 0, 0).
  const std::vector<Atom> host{Atom(box.cell * double3(0.02, 0.03, 0.01), 0.6, 1.0, 0, 2, 0, 0, 0),
                               Atom(box.cell * double3(0.51, 0.48, 0.01), -0.6, 1.0, 0, 3, 0, 0, 0)};
  std::vector<Atom> gas{Atom(box.cell * double3(0.18, 0.21, 0.14), 0.0, 1.0, 0, 1, 0, 0, 0),
                        Atom(box.cell * double3(0.67, 0.65, 0.14), 0.0, 1.0, 1, 0, 1, 0, 0)};

  double3x3 indStrain{}, mbdStrain{};
  const double indBase = Interactions::phastInduction(ff, box, host, gas, &indStrain);
  const double mbdBase = Interactions::phastDispersion(ff, box, host, gas, &mbdStrain);

  // Rewrapping by arbitrary Bravais lattice vectors (and at Wigner-Seitz boundary ties) must preserve energy.
  auto shiftedGas = gas;
  shiftedGas[0].position += box.cell * double3(1.0, -2.0, 1.0);
  shiftedGas[1].position += box.cell * double3(-1.0, 1.0, 0.0);
  EXPECT_NEAR(Interactions::phastInduction(ff, box, host, shiftedGas), indBase, 1e-11);
  EXPECT_NEAR(Interactions::phastDispersion(ff, box, host, shiftedGas), mbdBase, 1e-9);

  std::vector<Atom> tieHost{Atom(double3(0.0, 0.0, 0.0), 0.6, 1.0, 0, 2, 0, 0, 0),
                            Atom(box.cell * double3(0.5, 0.0, 0.0), -0.6, 1.0, 0, 3, 0, 0, 0)};
  const double tieInd1 = Interactions::phastInduction(ff, box, tieHost, gas);
  const double tieMbd1 = Interactions::phastDispersion(ff, box, tieHost, gas);
  tieHost[1].position = box.cell * double3(-0.5, 0.0, 0.0);
  EXPECT_NEAR(Interactions::phastInduction(ff, box, tieHost, gas), tieInd1, 1e-11);
  EXPECT_NEAR(Interactions::phastDispersion(ff, box, tieHost, gas), tieMbd1, 1e-9);

  // Homogeneous cell + site deformation F = I + eps in a triclinic box with periodic image wraps.
  const auto deform = [&](double exx, double exy, bool dispersion)
  {
    double3x3 F(double3(1.0 + exx, 0.0, 0.0), double3(exy, 1.0, 0.0), double3(0.0, 0.0, 1.0));
    SimulationBox defBox(F * box.cell, SimulationBox::Type::Triclinic);
    auto defHost = host, defGas = gas;
    for (auto* list : {&defHost, &defGas})
      for (auto& site : *list) site.position = F * site.position;
    return dispersion ? Interactions::phastDispersion(ff, defBox, defHost, defGas)
                      : Interactions::phastInduction(ff, defBox, defHost, defGas);
  };
  constexpr double h = 2e-5;
  EXPECT_NEAR(indStrain.ax * Units::EnergyToKelvin,
              (deform(h, 0.0, false) - deform(-h, 0.0, false)) / (2.0 * h) * Units::EnergyToKelvin, 1e-5);
  EXPECT_NEAR(indStrain.ay * Units::EnergyToKelvin,
              (deform(0.0, h, false) - deform(0.0, -h, false)) / (2.0 * h) * Units::EnergyToKelvin, 1e-5);
  EXPECT_NEAR(mbdStrain.ax * Units::EnergyToKelvin,
              (deform(h, 0.0, true) - deform(-h, 0.0, true)) / (2.0 * h) * Units::EnergyToKelvin, 5e-5);
  EXPECT_NEAR(mbdStrain.ay * Units::EnergyToKelvin,
              (deform(0.0, h, true) - deform(0.0, -h, true)) / (2.0 * h) * Units::EnergyToKelvin, 5e-5);
}

TEST(phast, trial_moves_reject_coincident_sites_and_system_guards_hold)
{
  ForceField ff = pairField();
  ff.pseudoAtoms.push_back({"Cu", true, 63.5463, 0.6, 0.29252, 29, true});
  ff.pseudoAtoms.push_back({"O", true, 15.999, -0.6, 1.68064, 8, true});
  ff = ForceField(ff.pseudoAtoms,
                  {VDWParameters(VDWParameters::Type::PHAST, {3.52894, 4.03477, 130.1, 3981, 149225}),
                   VDWParameters(VDWParameters::Type::PHAST, {3.24691, 4.47518, 288.4, 11390, 551047}),
                   VDWParameters(VDWParameters::Type::PHAST, {8.82345, 2.73851, 6.96956, 262.82938, 13951.4974}),
                   VDWParameters(VDWParameters::Type::PHAST, {3.89544, 3.23867, 27.70093, 709.36452, 19820.89339})},
                  ForceField::MixingRule::Lorentz_Berthelot, 10.0, 10.0, 14.0, false, false, false);
  ff.phastMutualPolarization = true;
  ff.phastMBD = true;

  const SimulationBox box(32.0, 32.0, 32.0);
  const std::vector<Atom> host{Atom(double3(0.0, 0.0, 0.0), 0.6, 1.0, 0, 2, 0, 0, 0),
                               Atom(double3(3.8, 1.1, -0.5), -0.6, 1.0, 0, 3, 0, 0, 0)};
  const std::vector<Atom> gas{noble(double3(4.5, -3.2, 1.4), 1), noble(double3(-3.9, 4.1, 2.0), 0)};
  const double ind0 = Interactions::phastInduction(ff, box, host, gas);
  const double mbd0 = Interactions::phastDispersion(ff, box, host, gas);

  // Coincident trial insertions (on host, on existing guest, and on periodic image) reject cleanly with nullopt.
  for (const double3 pos : {host[0].position, gas[0].position, gas[0].position + double3(32.0, 0.0, 0.0)})
  {
    const Atom overlap = noble(pos, 1);
    EXPECT_FALSE(Interactions::phastInductionDifference(ff, box, host, gas, {&overlap, 1}, {}, ind0));
    EXPECT_FALSE(Interactions::phastDispersionDifference(ff, box, host, gas, {&overlap, 1}, {}, mbd0));
  }
  // Cache must remain uncorrupted for subsequent valid trials.
  const Atom valid = noble(double3(0.5, 4.8, -3.7), 1);
  auto all = gas;
  all.push_back(valid);
  const auto dInd = Interactions::phastInductionDifference(ff, box, host, gas, {&valid, 1}, {}, ind0);
  const auto dMbd = Interactions::phastDispersionDifference(ff, box, host, gas, {&valid, 1}, {}, mbd0);
  ASSERT_TRUE(dInd && dMbd);
  EXPECT_NEAR(ind0 + *dInd, Interactions::phastInduction(ff, box, host, all), 1e-10);
  EXPECT_NEAR(mbd0 + *dMbd, Interactions::phastDispersion(ff, box, host, all), 1e-7);

  // ChargeMethod None (useCharge=false) with PHASTMutualPolarization still enforces 2 * cutOffCoulomb <= width.
  Component xe = Component::makeSphericalProbe(ff, 0, "Xe");
  xe.mc_moves_probabilities.setProbability(Move::Types::Translation, 1.0);
  System narrow(ff, SimulationBox(22.0, 22.0, 22.0), false, 298.15, 1e5, 1.0, std::nullopt, {xe}, {}, {0}, 5);
  EXPECT_THROW(narrow.checkMinimumImageCutOffs(), std::runtime_error);

  // Initial molecule creation under PHAST-MBD produces a stable positive-definite configuration.
  auto bulkFF = pairField();
  bulkFF.tailCorrections.assign(bulkFF.tailCorrections.size(), false);
  bulkFF.preComputeTailCorrection();
  bulkFF.phastMBD = true;
  Component xeBulk = Component::makeSphericalProbe(bulkFF, 0, "Xe");
  xeBulk.mc_moves_probabilities.setProbability(Move::Types::Translation, 1.0);
  System created(bulkFF, SimulationBox(25.0, 25.0, 25.0), false, 298.15, 1e5, 1.0, std::nullopt, {xeBulk}, {}, {6}, 5);
  EXPECT_NO_THROW(created.validatePHASTConfiguration(true));
  EXPECT_TRUE(std::isfinite(created.computeTotalEnergies().potentialEnergy()));

  auto badOmit = bulkFF;
  badOmit.omitInterInteractions = true;
  System omitSys(badOmit, SimulationBox(25.0, 25.0, 25.0), false, 298.15, 1e5, 1.0, std::nullopt, {xeBulk}, {}, {0}, 5);
  EXPECT_THROW(omitSys.validatePHASTConfiguration(true), std::runtime_error);

  Component badMoveComp = xeBulk;
  badMoveComp.mc_moves_probabilities.setProbability(Move::Types::RandomTranslation, 0.2);
  System badMoveSys(bulkFF, SimulationBox(25.0, 25.0, 25.0), false, 298.15, 1e5, 1.0, std::nullopt, {badMoveComp}, {},
                    {0}, 5);
  EXPECT_THROW(badMoveSys.validatePHASTConfiguration(true), std::runtime_error);
}
// The damped dipole tensor at short separations. Its two damping functions were formed as differences from one,
// which hold none of the digits of what is left when the sites are close: with a damping of 2.1304 per Angstrom the
// diagonal a was 10 % off at 1e-5 Angstrom, 0 at 1e-6 and 1e8 at 1e-8, and b had the wrong sign from 1e-5 on. The
// references are the same expressions with fifty digits; the last three separations are on both sides of the
// point where the sums give way to the closed forms, and in the range where nothing was wrong.
TEST(phast, damped_dipole_tensor_of_two_close_sites)
{
  struct Case
  {
    double r, a, b, db;
  };
  const double damping = 2.1304;
  for (const Case& test : {Case{1.0e-4, 1.6112495857548314, -25744.27164541945, 257486592.61965805},
                           Case{1.0e-5, 1.6114813019704337, -257482.20815800869, 25748659647.566247},
                           Case{1.0e-6, 1.6115044755468957, -2574861.5767544969, 2574865965142.2678},
                           Case{1.0e-8, 1.6115070246620072, -257486592.1262208, 25748659651461628.0},
                           Case{0.3, 1.0057775642144855, -5.1764669640994118, 25.878777195222921},
                           Case{0.9, 0.41285097551589278, -0.6517343586737852, 1.7516542102061128},
                           Case{0.94, 0.39011205466377282, -0.58594175453598931, 1.5432677726140883}})
  {
    const PhastDetail::Tensor tensor(test.r, damping);
    EXPECT_NEAR(tensor.a / test.a, 1.0, 1.0e-13) << test.r;
    EXPECT_NEAR(tensor.b / test.b, 1.0, 1.0e-13) << test.r;
    EXPECT_NEAR(tensor.da / (test.b * test.r), 1.0, 1.0e-13) << test.r;
    EXPECT_NEAR(tensor.db / test.db, 1.0, 1.0e-13) << test.r;
  }
}

// A trial position that is not a number is a move that is refused, in a skewed cell as in a rectangular one: the
// tests that hold it were written with std::isfinite, which the flags of the build make true of everything.
TEST(phast, a_trial_site_that_is_not_a_number_is_refused_in_a_skewed_cell)
{
  ForceField ff = pairField();
  ff.pseudoAtoms.push_back({"Cu", true, 63.5463, 0.6, 0.29252, 29, true});
  ff.pseudoAtoms.push_back({"O", true, 15.999, -0.6, 1.68064, 8, true});
  ff = ForceField(ff.pseudoAtoms,
                  {VDWParameters(VDWParameters::Type::PHAST, {3.52894, 4.03477, 130.1, 3981, 149225}),
                   VDWParameters(VDWParameters::Type::PHAST, {3.24691, 4.47518, 288.4, 11390, 551047}),
                   VDWParameters(VDWParameters::Type::PHAST, {8.82345, 2.73851, 6.96956, 262.82938, 13951.4974}),
                   VDWParameters(VDWParameters::Type::PHAST, {3.89544, 3.23867, 27.70093, 709.36452, 19820.89339})},
                  ForceField::MixingRule::Lorentz_Berthelot, 11.0, 11.0, 11.0, false, false, false);
  ff.phastMutualPolarization = true;
  ff.phastMBD = true;

  const double notANumber = std::bit_cast<double>(std::uint64_t{0x7FF8000000000000ull});
  const double angle = 60.0 * Units::DegreesToRadians;
  for (const SimulationBox& box :
       {SimulationBox(32.0, 32.0, 32.0), SimulationBox(32.0, 32.0, 32.0, angle, angle, angle, SimulationBox::Type::Triclinic)})
  {
    const std::vector<Atom> host{Atom(box.cell * double3(0.02, 0.03, 0.01), 0.6, 1.0, 0, 2, 0, 0, 0),
                                 Atom(box.cell * double3(0.51, 0.48, 0.01), -0.6, 1.0, 0, 3, 0, 0, 0)};
    const std::vector<Atom> gas{noble(box.cell * double3(0.18, 0.21, 0.14), 1),
                                noble(box.cell * double3(0.67, 0.65, 0.14), 0)};
    const double induction = Interactions::phastInduction(ff, box, host, gas);
    const double dispersion = Interactions::phastDispersion(ff, box, host, gas);
    const Atom lost = noble(double3(notANumber, 1.0, 2.0), 1);
    EXPECT_FALSE(Interactions::phastInductionDifference(ff, box, host, gas, {&lost, 1}, {}, induction));
    EXPECT_FALSE(Interactions::phastDispersionDifference(ff, box, host, gas, {&lost, 1}, {}, dispersion));

    // and the trial after it is taken as any other
    const Atom valid = noble(box.cell * double3(0.33, 0.71, 0.52), 1);
    auto all = gas;
    all.push_back(valid);
    const auto difference = Interactions::phastInductionDifference(ff, box, host, gas, {&valid, 1}, {}, induction);
    ASSERT_TRUE(difference.has_value());
    EXPECT_NEAR(induction + *difference, Interactions::phastInduction(ff, box, host, all), 1.0e-10);
  }
}

}  // namespace
