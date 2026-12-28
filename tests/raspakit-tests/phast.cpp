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
}  // namespace
