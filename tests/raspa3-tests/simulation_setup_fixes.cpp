#include <gtest/gtest.h>

#include "../test_support.hpp"
#include "molecule_fixtures.hpp"

import std;

import double3;
import double3x3;
import atom;
import pseudo_atom;
import vdwparameters;
import forcefield;
import component;
import fragment;
import simulationbox;
import system;
import mc_cell_list;
import archive;
import thermobarostat;
import minimization_cell_layout;
import simd_quatd;
import molecule;
import mc_moves_probabilities;
import mc_moves_move_types;
import minimization;
import minimization_options;
import monte_carlo;
import simulation_schedule;
import molecular_dynamics;
import thermostat;
import property_elastic_constants_fluctuation;
import write_lammps_data;
import int3;
import framework;
import reaction;
import randomnumbers;
import running_energy;
import mc_moves_gibbs_swap_cfcmc;
import mc_moves_gibbs_conventional_cfcmc;
import monte_carlo_transition_matrix;
import molecular_dynamics_spatial_decomposition;
import property_msd;
import property_widom;
import property_gibbs_widom;
import potential_coulomb_real_space;
import scanner;
import characterset;
import units;
import property_loading;
import elastic_tensor;
import sksymmetrycell;
import mc_moves_gibbs_swap_multi_trial_cbmc;
import mc_moves_gibbs_identity_change;
import mc_moves_lambda_exchange;
import potential_intra_pair;
import potential_pair_derivatives;
import interpolation_energy_grid;
import forcefield_settings;
import energy_status;
import averages;
import uint3;
import spatial_decomposition_cell_list;
import property_molecule_properties;
import cif_reader;
import json;
import coulomb_potential;
import mc_moves_statistics;
import mc_moves_cputime;
import bond_potential;
import bend_bend_potential;
import potential_correction_vdw;
import potential_correction_pressure;
import double4;
import property_energy_histogram;
import property_number_of_molecules_histogram;
import mc_void_fraction;
import double2;

// A light rigid body whose moments lie between the zero thresholds of the two counts: the inverse inertia zeroes an
// axis below max(1e-2, S) * 1e-5, and the degrees of freedom were counted against S * 1e-5, or against 1e-5 when the
// sum S of the moments is below 1e-5. A diatomic with I = 1e-6 about its two transverse axes rotated about both
// (their inverse inertia is not zero) while it counted no rotational degree of freedom at all.
TEST(SIMULATION_SETUP_FIXES, rotational_degrees_of_freedom_count_the_axes_the_integrator_rotates_about)
{
  const double a = std::sqrt(5.0e-7);
  const std::vector<double3> positions{double3(-a, 0.0, 0.0), double3(a, 0.0, 0.0)};
  const std::vector<double> masses{1.0, 1.0};

  Fragment fragment(std::vector<std::size_t>{0, 1});
  fragment.computeRigidProperties(positions, masses);
  const std::size_t rotatedAxes = (fragment.inverseInertiaVector.x != 0.0) +
                                  (fragment.inverseInertiaVector.y != 0.0) + (fragment.inverseInertiaVector.z != 0.0);
  EXPECT_EQ(rotatedAxes, 2uz);
  EXPECT_EQ(fragment.rotationalDegreesOfFreedom, rotatedAxes);

  const ForceField forceField({{"H", false, 1.0, 0.0, 0.0, 1, false}}, {VDWParameters(10.0, 2.0)},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, false, false, false);
  const Component diatomic(forceField, "diatomic", 33.0, 1.3e6, 0.0,
                           {Atom(positions[0], 0.0, 1.0, 0, 0, 0, false, false),
                            Atom(positions[1], 0.0, 1.0, 0, 0, 0, false, false)},
                           {}, {}, 5, 21);
  const std::size_t componentAxes = (diatomic.inverseInertiaVector.x != 0.0) +
                                    (diatomic.inverseInertiaVector.y != 0.0) +
                                    (diatomic.inverseInertiaVector.z != 0.0);
  EXPECT_EQ(componentAxes, 2uz);
  EXPECT_EQ(diatomic.rotationalDegreesOfFreedom, componentAxes);
}

// An automatic cut-off follows the cell: under a barostat the energy then depends on the volume through the cut-off,
// which the virial leaves out. Refused, except the automatic Coulomb cut-off of Ewald with automatic parameters (whose
// energy does not depend on the cut-off within the precision).
TEST(SIMULATION_SETUP_FIXES, a_barostat_refuses_cut_offs_that_follow_the_cell)
{
  ForceField forceField({{"Ar", false, 39.948, 0.0, 0.0, 18, false}}, {VDWParameters(119.8, 3.4)},
                        ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, true);
  const Component argon(forceField, "argon", 150.86, 4.898e6, -0.00219,
                        {Atom(double3(0.0, 0.0, 0.0), 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21);

  const auto reason = [&](const ForceField& field)
  {
    System system(field, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {argon}, {}, {0}, 5);
    system.thermobarostat =
        Thermobarostat(MolecularDynamicsEnsemble::NPT, CellMinimizationType::Isotropic, MonoclinicAngleType::Beta,
                       300.0, system.pressure, 0.0005, system.translationalDegreesOfFreedom);
    return system.thermobarostatUnsupportedReason();
  };

  EXPECT_FALSE(reason(forceField).has_value());

  ForceField automaticVDW = forceField;
  automaticVDW.cutOffMoleculeVDWAutomatic = true;
  EXPECT_TRUE(reason(automaticVDW).has_value());

  ForceField automaticEwald = forceField;
  automaticEwald.cutOffCoulombAutomatic = true;
  automaticEwald.automaticEwald = true;
  EXPECT_FALSE(reason(automaticEwald).has_value());

  ForceField automaticWolf = automaticEwald;
  automaticWolf.chargeMethod = ForceField::ChargeMethod::Wolf;
  EXPECT_TRUE(reason(automaticWolf).has_value());
}

// United-atom butane with a rigid, linear CH2-CH2 middle: the orientation of a linear group is fixed by its atoms up
// to a rotation about its axis.
constexpr std::string_view kButaneWithLinearMiddleJson = R"({
  "CriticalTemperature" : 425.12,
  "CriticalPressure" : 3796000.0,
  "AcentricFactor" : 0.2,
  "pseudoAtoms" : [["CH3", [0.0, 0.0, 0.0]], ["CH2", [0.0, 0.0, 0.0]], ["CH2", [1.54, 0.0, 0.0]], ["CH3", [0.0, 0.0, 0.0]]],
  "Connectivity" : [[0, 1], [1, 2], [2, 3]],
  "RigidBodies" : [[1, 2]],
  "Bonds" : [[["CH3", "CH2"], "HARMONIC", [96500.0, 1.54]], [["CH2", "CH2"], "FIXED", [1.54]]],
  "Bends" : [[["CH3", "CH2", "CH2"], "HARMONIC", [62500.0, 114]]],
  "Torsions" : [[["CH3", "CH2", "CH2", "CH3"], "TRAPPE", [0.0, 355.03, -68.19, 791.32]]],
  "VanDerWaals" : "auto"
}
)";

// The group states are fitted to the atoms again when production starts; the stored orientation of a linear group
// can differ from the fit by a rotation about its axis, and its momentum has to follow the fitted orientation, or
// the angular velocity in the laboratory frame turns about the axis of the group by that angle.
TEST(SIMULATION_SETUP_FIXES, refitted_linear_group_keeps_its_angular_momentum)
{
  const ForceField forceField({{"CH3", false, 15.04, 0.0, 0.0, 6, false}, {"CH2", false, 14.03, 0.0, 0.0, 6, false}},
                              {{98.0, 3.75}, {46.0, 3.95}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0,
                              12.0, true, false, false);
  TemporaryFile file("butane-linear-middle.json", kButaneWithLinearMiddleJson);
  const Component butane(Component::Type::Adsorbate, 0, forceField, "butane", file.stemPath().string(), 5, 21,
                         MCMoveProbabilities(), std::nullopt, false);
  ASSERT_TRUE(butane.isSemiFlexible());
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {butane}, {}, {1}, 5);
  system.initializeGroupData();
  ASSERT_EQ(system.groupData.size(), 1uz);

  const auto rotate = [](const simd_quatd& q, const double3& v)
  {
    const simd_quatd r = q * simd_quatd(0.0, v) * simd_quatd(-q.ix, -q.iy, -q.iz, q.r);
    return double3(r.ix, r.iy, r.iz);
  };
  // the angular momentum in the laboratory frame of a group state, from L_body = Im(p~ q) / 2 with p~ = (-p_r, p)
  const auto laboratoryAngularMomentum = [&](const GroupState& state)
  {
    const simd_quatd& p = state.orientationMomentum;
    const simd_quatd pq = simd_quatd(p.ix, p.iy, p.iz, -p.r) * state.orientation;
    return rotate(state.orientation, 0.5 * double3(pq.ix, pq.iy, pq.iz));
  };

  // the axis of the group is its body axis without moment of inertia
  const Fragment& group = *std::ranges::find_if(system.components[0].fragmentGraph.fragments,
                                                [](const Fragment& f) { return f.isRigidBody(); });
  const double3 inertia = group.inertiaVector;
  const std::size_t axis = inertia.x < inertia.y ? (inertia.x < inertia.z ? 0 : 2) : (inertia.y < inertia.z ? 1 : 2);
  double3 axialDirection{};
  axialDirection[axis] = 1.0;
  double3 transverse{};
  transverse[(axis + 1) % 3] = 1.0;

  // a stored orientation that differs from the fit by a rotation of one radian about the axis, spinning about a
  // transverse body axis
  GroupState& state = system.groupData[0];
  const simd_quatd fitted = state.orientation;
  const double angle = 1.0;
  const simd_quatd gauge(std::cos(0.5 * angle), -std::sin(0.5 * angle) * axialDirection);
  state.orientation = fitted * gauge;
  const double3 bodyAngularMomentum = 25.0 * transverse;
  state.orientationMomentum = 2.0 * (state.orientation * simd_quatd(0.0, bodyAngularMomentum));
  const double3 before = laboratoryAngularMomentum(state);

  system.initializeGroupData();
  const double3 after = laboratoryAngularMomentum(system.groupData[0]);
  EXPECT_NEAR((after - before).length(), 0.0, 1.0e-9 * before.length());
  EXPECT_NEAR(system.groupData[0].orientation.r * fitted.r + system.groupData[0].orientation.ix * fitted.ix +
                  system.groupData[0].orientation.iy * fitted.iy + system.groupData[0].orientation.iz * fitted.iz,
              1.0, 1.0e-12);
}

// A fractional molecule pinned at a lambda is created switched off, where it feels nothing and may sit on top of
// another molecule; at the pinned lambda it is a full molecule there (above lambda = 0.5 without soft core). It was
// grown anew only from inside a blocked pocket, and an overlap stayed.
TEST(SIMULATION_SETUP_FIXES, pinned_fractional_molecule_is_regrown_out_of_an_overlap)
{
  const ForceField forceField({{"Ar", false, 39.948, 0.0, 0.0, 18, false}}, {VDWParameters(119.8, 3.4)},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Translation, 1.0);
  Component argon(forceField, "argon", 150.86, 4.898e6, -0.00219,
                  {Atom(double3(0.0, 0.0, 0.0), 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21, probabilities);
  argon.fixedLambdaCoordinate = Component::FixedLambdaCoordinate::GC;
  argon.fixedLambdaBin = 18;
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {argon}, {}, {20}, 5);

  const std::size_t fractional = system.indexOfGCFractionalMoleculesPerComponent_CFCMC(0);
  const std::size_t other = fractional == 0 ? 1 : 0;
  std::span<Atom> molecule = system.spanOfMolecule(0, fractional);
  ASSERT_GT(molecule[0].scalingVDW, 0.5);
  const double3 occupied = system.spanOfMolecule(0, other)[0].position;
  molecule[0].position = occupied + double3(0.1, 0.0, 0.0);

  system.initializeFixedLambdaFractionalMolecules();
  const double3 separation = system.simulationBox.applyPeriodicBoundaryConditions(
      system.spanOfMolecule(0, fractional)[0].position - occupied);
  EXPECT_GT(separation.length(), 2.0);
  EXPECT_GT(system.spanOfMolecule(0, fractional)[0].scalingVDW, 0.5);
}

// The pinning changes the scaling and the group id of the atoms in place: the cell list of the Monte Carlo moves
// holds copies of both, which kept the switched-off values the slot was created with (and every query through the
// list saw the fractional molecule decoupled) until something else invalidated it.
TEST(SIMULATION_SETUP_FIXES, pinned_fractional_molecule_refreshes_the_cell_list)
{
  // a 7 A cut-off in a 30 A box: four cells along every direction, so that the cell list is in use
  const ForceField forceField({{"Ar", false, 39.948, 0.0, 0.0, 18, false}}, {VDWParameters(119.8, 3.4)},
                              ForceField::MixingRule::Lorentz_Berthelot, 7.0, 7.0, 7.0, true, false, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Translation, 1.0);
  Component argon(forceField, "argon", 150.86, 4.898e6, -0.00219,
                  {Atom(double3(0.0, 0.0, 0.0), 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21, probabilities);
  argon.fixedLambdaCoordinate = Component::FixedLambdaCoordinate::GC;
  argon.fixedLambdaBin = 18;
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {argon}, {}, {20}, 5);

  // the slot as it is created: switched off, and the cell list built from it
  std::span<Atom> molecule = system.spanOfMolecule(0, system.indexOfGCFractionalMoleculesPerComponent_CFCMC(0));
  const double pinned = molecule[0].scalingVDW;
  ASSERT_GT(pinned, 0.5);
  molecule[0].setScalingToFractional(0.0, molecule[0].groupId);
  system.invalidateCellList();
  ASSERT_TRUE(system.cellList().enabled);
  ASSERT_TRUE(system.verifyCellList());

  system.initializeFixedLambdaFractionalMolecules();
  EXPECT_EQ(molecule[0].scalingVDW, pinned);
  EXPECT_TRUE(system.verifyCellList());
}

// A system read from a binary restart into one that was in use: the cell list of the Monte Carlo moves is current by
// its atom count, cut-off and box alone, and with as many atoms in the same box the list of the old positions stood.
TEST(SIMULATION_SETUP_FIXES, a_system_read_into_one_in_use_rebuilds_its_cell_list)
{
  const ForceField forceField({{"Ar", false, 39.948, 0.0, 0.0, 18, false}}, {VDWParameters(119.8, 3.4)},
                              ForceField::MixingRule::Lorentz_Berthelot, 7.0, 7.0, 7.0, true, false, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Translation, 1.0);
  Component argon(forceField, "argon", 150.86, 4.898e6, -0.00219,
                  {Atom(double3(0.0, 0.0, 0.0), 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21, probabilities);
  const System saved(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {argon}, {}, {20}, 5);
  System inUse = saved;
  for (Atom& atom : inUse.spanOfMoleculeAtoms()) atom.position += double3(7.3, -4.1, 2.9);
  inUse.invalidateCellList();
  ASSERT_TRUE(inUse.cellList().enabled);
  ASSERT_TRUE(inUse.verifyCellList());

  const std::filesystem::path path = std::filesystem::temp_directory_path() /
                                     std::format("raspa3_cell_list_restart_{}.bin", test_support::uniqueSuffix());
  {
    std::ofstream stream(path, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << saved;
  }
  {
    std::ifstream stream(path, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> inUse;
  }
  std::filesystem::remove(path);
  EXPECT_EQ(inUse.spanOfMoleculeAtoms()[0].position.x, saved.spanOfMoleculeAtoms()[0].position.x);
  EXPECT_TRUE(inUse.verifyCellList());
}

// A FIXED bond between flexible atoms has no energy, gradient or Hessian: the dynamics holds it with SHAKE/RATTLE.
// The minimizer moved its atoms freely, pulled the bond apart along the other forces, and the normal modes counted it
// as a mode of zero frequency; refused.
TEST(SIMULATION_SETUP_FIXES, minimization_refuses_fixed_bonds_between_flexible_atoms)
{
  const ForceField forceField({{"CH3", false, 15.04, 0.0, 0.0, 6, false}, {"CH2", false, 14.03, 0.0, 0.0, 6, false}},
                              {{98.0, 3.75}, {46.0, 3.95}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0,
                              12.0, true, false, false);
  TemporaryFile file("propane-fixed-bonds.json", molecule_fixtures::kPropaneJson);
  const Component propane(Component::Type::Adsorbate, 0, forceField, "propane", file.stemPath().string(), 5, 21,
                          MCMoveProbabilities(), std::nullopt, false);
  ASSERT_FALSE(propane.distanceConstraints.empty());
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {propane}, {}, {2}, 5);

  Minimization minimization(MinimizationOptions{}, {system});
  EXPECT_THROW(minimization.setup(), std::runtime_error);
}

// The stress-fluctuation property keeps blocks as the averages of the system do: one made with another number of
// blocks was taken as it was, and the sampling of a block past its last wrote past its end; the system now reports
// it as not sized and sizes it with the rest.
TEST(SIMULATION_SETUP_FIXES, elastic_constants_property_follows_the_blocks_of_the_system)
{
  const ForceField forceField({{"Ar", false, 39.948, 0.0, 0.0, 18, false}}, {VDWParameters(119.8, 3.4)},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  const Component argon(forceField, "argon", 150.86, 4.898e6, -0.00219,
                        {Atom(double3(0.0, 0.0, 0.0), 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 8, 21);
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {argon}, {}, {2}, 8);
  ASSERT_TRUE(system.hasNumberOfBlocks(8));
  system.propertyElasticConstantsFluctuation = PropertyElasticConstantsFluctuation(5);
  EXPECT_FALSE(system.hasNumberOfBlocks(8));
  system.setNumberOfBlocks(8);
  EXPECT_EQ(system.propertyElasticConstantsFluctuation->numberOfBlocks, 8uz);
  EXPECT_TRUE(system.hasNumberOfBlocks(8));
}

// The thermostat, the barostat and the correlation functions keep a copy of the time step: set on the system alone,
// the chains were integrated with another time step than the particles.
TEST(SIMULATION_SETUP_FIXES, the_time_step_of_a_system_is_that_of_its_thermostat_and_barostat)
{
  const ForceField forceField({{"Ar", false, 39.948, 0.0, 0.0, 18, false}}, {VDWParameters(119.8, 3.4)},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  const Component argon(forceField, "argon", 150.86, 4.898e6, -0.00219,
                        {Atom(double3(0.0, 0.0, 0.0), 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21);
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {argon}, {}, {2}, 5);
  system.setThermostat(Thermostat(300.0, system.timeStep, 3, 0, 5, 5, 0.15));
  system.setThermobarostat(Thermobarostat(MolecularDynamicsEnsemble::NPT, CellMinimizationType::Isotropic,
                                          MonoclinicAngleType::Beta, 300.0, 1e5, system.timeStep, 3));
  system.setTimeStep(0.002);
  EXPECT_EQ(system.timeStep, 0.002);
  EXPECT_EQ(system.thermostat->timeStep, 0.002);
  EXPECT_EQ(system.thermobarostat->timeStep, 0.002);
  EXPECT_THROW(system.setTimeStep(0.0), std::invalid_argument);
}

// A driver without systems reads the components of the first one at every stage, and a LAMMPS writer every zero
// cycles divides by zero: both are refused when they are made.
TEST(SIMULATION_SETUP_FIXES, drivers_without_systems_and_writers_without_an_interval_are_refused)
{
  const SimulationSchedule schedule{20, 0, 3, 3, 1000, 10000, 5000, 5000};
  EXPECT_THROW((MonteCarlo(schedule, std::vector<System>{}, 47uz, 5, false)), std::invalid_argument);
  EXPECT_THROW((MolecularDynamics(schedule, std::vector<System>{}, 47uz, 5, false)), std::invalid_argument);
  EXPECT_THROW(WriteLammpsData(0, 0), std::invalid_argument);
}

namespace
{
class ScopedCurrentPath
{
 public:
  explicit ScopedCurrentPath(const std::filesystem::path& path) : original_(std::filesystem::current_path())
  {
    std::filesystem::current_path(path);
  }
  ~ScopedCurrentPath() { std::filesystem::current_path(original_); }

 private:
  std::filesystem::path original_;
};

System makeGibbsTestSystem(std::vector<Move::Types> movesPerComponent, std::size_t numberOfLambdaBins = 21uz)
{
  const ForceField forceField({{"CH4", false, 16.04246, 0.0, 0.0, 6, false}}, {VDWParameters(158.5, 3.72)},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  std::vector<Component> components;
  std::vector<std::size_t> initialNumberOfMolecules;
  for (std::size_t componentId = 0uz; componentId < movesPerComponent.size(); ++componentId)
  {
    MCMoveProbabilities probabilities;
    probabilities.setProbability(Move::Types::Translation, 1.0);
    if (movesPerComponent[componentId] != Move::Types::Translation)
    {
      probabilities.setProbability(movesPerComponent[componentId], 1.0);
    }
    components.push_back(Component(forceField, std::format("methane{}", componentId), 190.564, 4599200, 0.01142,
                                   {Atom({0, 0, 0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5,
                                   numberOfLambdaBins, probabilities, std::nullopt, false));
    initialNumberOfMolecules.push_back(3uz);
  }
  return System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, components, {},
                initialNumberOfMolecules, 5);
}
}  // namespace

// The serial Gibbs CFCMC swap of a component indexes the fractional molecule of that component in both boxes. Enabled
// on component 0 in the first box and on component 1 in the second, the second box held no fractional molecule of
// component 0 (and the first none of component 1): the move read past the molecules of the box. The driver refuses
// the setup, and the move itself leaves such a pair alone.
TEST(SIMULATION_SETUP_FIXES, gibbs_swap_cfcmc_needs_the_fractional_molecule_in_both_boxes)
{
  std::vector<System> systems{makeGibbsTestSystem({Move::Types::GibbsSwapCFCMC, Move::Types::Translation}),
                              makeGibbsTestSystem({Move::Types::Translation, Move::Types::GibbsSwapCFCMC})};
  ASSERT_EQ(systems[0].numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[0], 1uz);
  ASSERT_EQ(systems[1].numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[0], 0uz);

  {
    MonteCarlo mc(SimulationSchedule{1, 0, 0, 0, 1000, 10000, 5000, 5000}, systems, 7uz, 5, false);
    EXPECT_THROW(mc.setup(), std::runtime_error);
  }

  systems[1].setContainsTheFractionalMolecules(false);
  const std::size_t moleculesA = systems[0].numberOfMoleculesPerComponent[0];
  const std::size_t moleculesB = systems[1].numberOfMoleculesPerComponent[0];
  RandomNumber random(11);
  std::size_t fractionalMoleculeSystem = 0uz;
  for (std::size_t attempt = 0uz; attempt < 50uz; ++attempt)
  {
    EXPECT_FALSE(MC_Moves::GibbsSwapMove_CFCMC(random, systems[0], systems[1], 0uz, fractionalMoleculeSystem)
                     .has_value());
  }
  EXPECT_EQ(systems[0].numberOfMoleculesPerComponent[0], moleculesA);
  EXPECT_EQ(systems[1].numberOfMoleculesPerComponent[0], moleculesB);

  // consistent boxes are accepted by the driver
  std::vector<System> consistent{makeGibbsTestSystem({Move::Types::GibbsSwapCFCMC, Move::Types::Translation}),
                                 makeGibbsTestSystem({Move::Types::GibbsSwapCFCMC, Move::Types::Translation})};
  MonteCarlo mc(SimulationSchedule{1, 0, 0, 0, 1000, 10000, 5000, 5000}, consistent, 7uz, 5, false);
  EXPECT_NO_THROW(mc.setup());
}

// Among three boxes the serial swap starts its active fractional molecule in the first: enabled on the component in
// the second and third box only, no box held it and the move never did anything.
TEST(SIMULATION_SETUP_FIXES, gibbs_swap_cfcmc_among_three_boxes_needs_the_fractional_molecule_in_every_box)
{
  std::vector<System> systems{makeGibbsTestSystem({Move::Types::Translation}),
                              makeGibbsTestSystem({Move::Types::GibbsSwapCFCMC}),
                              makeGibbsTestSystem({Move::Types::GibbsSwapCFCMC})};
  MonteCarlo mc(SimulationSchedule{1, 0, 0, 0, 1000, 10000, 5000, 5000}, systems, 7uz, 5, false);
  EXPECT_THROW(mc.setup(), std::runtime_error);
}

// The conventional Gibbs CFCMC move keeps a fractional molecule in each box. On a single lambda bin both bins are zero
// and the sum rule of the pair holds whether or not the second box has the molecule: without it the move indexed it
// past the molecules of the box.
TEST(SIMULATION_SETUP_FIXES, gibbs_conventional_cfcmc_needs_the_fractional_molecule_in_both_boxes)
{
  std::vector<System> systems{makeGibbsTestSystem({Move::Types::GibbsConventionalCFCMC}, 1uz),
                              makeGibbsTestSystem({Move::Types::Translation}, 1uz)};
  ASSERT_EQ(systems[0].numberOfGibbsFractionalMoleculesPerComponent_CFCMC[0], 1uz);
  ASSERT_EQ(systems[1].numberOfGibbsFractionalMoleculesPerComponent_CFCMC[0], 0uz);

  {
    MonteCarlo mc(SimulationSchedule{1, 0, 0, 0, 1000, 10000, 5000, 5000}, systems, 7uz, 5, false);
    EXPECT_THROW(mc.setup(), std::runtime_error);
  }

  const std::size_t moleculesA = systems[0].numberOfMoleculesPerComponent[0];
  const std::size_t moleculesB = systems[1].numberOfMoleculesPerComponent[0];
  RandomNumber random(13);
  for (std::size_t attempt = 0uz; attempt < 20uz; ++attempt)
  {
    EXPECT_FALSE(MC_Moves::GibbsConventionalCFCMCMove(random, systems[0], systems[1], 0uz).has_value());
    EXPECT_FALSE(MC_Moves::GibbsConventionalCFCMCMove(random, systems[1], systems[0], 0uz).has_value());
  }
  EXPECT_EQ(systems[0].numberOfMoleculesPerComponent[0], moleculesA);
  EXPECT_EQ(systems[1].numberOfMoleculesPerComponent[0], moleculesB);
}

// A cation that takes part in a reaction changes its count with the reaction moves: it is part of the adsorbed
// phase, not of the framework ('swappable' leaves reaction participants out, and the cation counted in the mass).
TEST(SIMULATION_SETUP_FIXES, reacting_cations_are_not_framework_mass)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  const Framework itq29 = Framework::makeITQ29(forceField, int3(1, 1, 1));
  Component reactant = Component::makeMethane(forceField, 0);
  reactant.type = Component::Type::Cation;
  Component product = Component::makeMethane(forceField, 1);
  product.name = "product";
  product.type = Component::Type::Cation;

  System system(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {itq29}, {reactant, product}, {}, {2, 0}, 5);
  ASSERT_TRUE(system.framework.has_value());
  const double bareMass = system.framework->mass;
  ASSERT_TRUE(system.frameworkMass().has_value());
  // fixed cations belong to the framework
  EXPECT_NEAR(system.frameworkMass().value(), bareMass + 2.0 * system.components[0].totalMass, 1e-8 * bareMass);

  system.reactions.list.push_back(Reaction(0, {1, 0}, {0, 1}));
  system.mc_moves_probabilities.setProbability(Move::Types::ReactionCBMC, 1.0);
  ASSERT_TRUE(system.frameworkMass().has_value());
  EXPECT_NEAR(system.frameworkMass().value(), bareMass, 1e-8 * bareMass);
}

// The transition-matrix driver takes the checks of MonteCarlo for systems put together in code: no systems, a number
// of blocks that differs from that of the systems, a Gibbs move with one box, and a Gibbs CFCMC component without its
// fractional molecule in the other box.
TEST(SIMULATION_SETUP_FIXES, the_transition_matrix_driver_refuses_what_monte_carlo_refuses)
{
  const SimulationSchedule schedule{1, 0, 0, 0, 1000, 10000, 5000, 5000};
  RandomNumber random(7);
  {
    std::vector<System> none{};
    EXPECT_THROW((MonteCarloTransitionMatrix(schedule, none, random, 5)), std::invalid_argument);
  }
  {
    std::vector<System> systems{makeGibbsTestSystem({Move::Types::Translation})};
    EXPECT_THROW((MonteCarloTransitionMatrix(schedule, systems, random, 4)), std::invalid_argument);
  }
  {
    std::vector<System> systems{makeGibbsTestSystem({Move::Types::GibbsSwapCFCMC})};
    MonteCarloTransitionMatrix tmmc(schedule, systems, random, 5);
    EXPECT_THROW(tmmc.setup(), std::runtime_error);
  }
  {
    std::vector<System> systems{makeGibbsTestSystem({Move::Types::GibbsSwapCFCMC, Move::Types::Translation}),
                                makeGibbsTestSystem({Move::Types::Translation, Move::Types::GibbsSwapCFCMC})};
    MonteCarloTransitionMatrix tmmc(schedule, systems, random, 5);
    EXPECT_THROW(tmmc.setup(), std::runtime_error);
  }
}

// The Monte Carlo steps of the (pre-)initialization of the spatial-decomposition driver pair two systems and address
// the component of both by one index, as in MolecularDynamics: systems with different components are refused.
TEST(SIMULATION_SETUP_FIXES, the_spatial_decomposition_driver_needs_the_same_components_in_every_system)
{
  MolecularDynamicsSpatialDecomposition driver;
  driver.systems = {makeGibbsTestSystem({Move::Types::Translation}),
                    makeGibbsTestSystem({Move::Types::Translation, Move::Types::Translation})};
  EXPECT_THROW(driver.setup(), std::runtime_error);
}

// The energies per component of a run are computed at intervals of their own, and the status report prints them at every
// 'printEvery' cycles: where the two do not coincide, the report had the energies of an earlier configuration.
TEST(SIMULATION_SETUP_FIXES, the_status_of_the_spatial_decomposition_driver_is_that_of_the_printed_cycle)
{
  MolecularDynamicsSpatialDecomposition driver;
  driver.outputToFiles = false;
  driver.systems = {makeGibbsTestSystem({Move::Types::Translation, Move::Types::Translation})};
  // close enough together to have an energy that changes
  System& system = driver.systems[0];
  for (std::size_t i = 0; i < system.moleculeData.size(); ++i)
  {
    const double3 position(10.0 + 4.1 * static_cast<double>(i % 2uz), 10.0 + 4.2 * static_cast<double>(i / 2uz), 10.0);
    system.moleculeData[i].centerOfMassPosition = position;
    system.spanOfMoleculeAtoms()[i].position = position;
  }
  // samples every sixth cycle (a tenth of a block), prints every tenth: the last cycle, 340, is a printed one only
  driver.numberOfProductionCycles = 341;
  driver.printEvery = 10;
  driver.estimation = BlockErrorEstimation(5, 341);
  driver.run();
  const System& result = driver.systems[0];
  ASSERT_LT(result.runningEnergies.potentialEnergy(), -1.0);
  EXPECT_NEAR(result.currentEnergyStatus.totalEnergy.energy / result.runningEnergies.potentialEnergy(), 1.0, 1.0e-8);
}

// The restart file is written after every so many cycles of the stage, by the cycle that the test is given.
TEST(SIMULATION_SETUP_FIXES, the_binary_restart_file_of_molecular_dynamics_goes_by_the_cycle_that_was_done)
{
  const std::filesystem::path directory = std::filesystem::current_path() / "md_restart_interval";
  std::filesystem::remove_all(directory);
  std::filesystem::create_directories(directory);
  {
    ScopedCurrentPath scratch(directory);
    MolecularDynamics driver;
    driver.systems = {makeGibbsTestSystem({Move::Types::Translation})};
    driver.outputToFiles = true;
    driver.writeRestartEvery = 0;
    driver.writeBinaryRestartEvery = 5;
    driver.currentCycle = 4;
    driver.checkpointIfDue(3uz);
    EXPECT_TRUE(std::filesystem::is_empty(directory));
    driver.currentCycle = 0;
    driver.checkpointIfDue(4uz);
    EXPECT_FALSE(std::filesystem::is_empty(directory));
  }
  std::filesystem::remove_all(directory);
}

// A set-up followed by a run sets up twice: the output files are opened once more, and the streams of the first time
// are not kept beside the new ones.
TEST(SIMULATION_SETUP_FIXES, a_second_set_up_of_the_minimization_replaces_the_output_files)
{
  const std::filesystem::path directory = std::filesystem::current_path() / "minimization_second_setup";
  std::filesystem::remove_all(directory);
  std::filesystem::create_directories(directory);
  {
    ScopedCurrentPath scratch(directory);
    Minimization minimization(MinimizationOptions{}, {makeGibbsTestSystem({Move::Types::Translation})}, true);
    minimization.setup();
    ASSERT_EQ(minimization.streams.size(), 1uz);
    minimization.setup();
    EXPECT_EQ(minimization.streams.size(), 1uz);
  }
  std::filesystem::remove_all(directory);
}

// The MSD follows the molecules by their index: a system put together in code is held by the driver to the moves the
// input reader allows. In Monte Carlo the moves are the trajectory of the MSD, and a reinsertion makes it jump.
TEST(SIMULATION_SETUP_FIXES, monte_carlo_refuses_the_msd_with_moves_that_relocate_or_renumber_molecules)
{
  const SimulationSchedule schedule{1, 0, 0, 0, 1000, 10000, 5000, 5000};
  for (const Move::Types move : {Move::Types::ReinsertionCBMC, Move::Types::RandomTranslation, Move::Types::Swap})
  {
    std::vector<System> systems{makeGibbsTestSystem({move})};
    systems[0].setPropertyMSD(PropertyMeanSquaredDisplacement(1uz, std::nullopt));
    EXPECT_TRUE(systems[0].timeCorrelationUnsupportedReason(true).has_value());
    MonteCarlo mc(schedule, systems, 7uz, 5, false);
    EXPECT_THROW(mc.setup(), std::runtime_error);
  }
  // the molecular-dynamics drivers make their Monte Carlo moves before the sampling: a reinsertion is allowed there
  System reinserted = makeGibbsTestSystem({Move::Types::ReinsertionCBMC});
  reinserted.setPropertyMSD(PropertyMeanSquaredDisplacement(1uz, std::nullopt));
  EXPECT_FALSE(reinserted.timeCorrelationUnsupportedReason(false).has_value());

  std::vector<System> translated{makeGibbsTestSystem({Move::Types::Translation})};
  translated[0].setPropertyMSD(PropertyMeanSquaredDisplacement(1uz, std::nullopt));
  MonteCarlo mc(schedule, translated, 7uz, 5, false);
  EXPECT_NO_THROW(mc.setup());
}

// The Monte Carlo samples are cycles apart: with a time step of zero (the Monte Carlo drivers) the lags of the MSD are
// in cycles, otherwise in picoseconds.
// A barostat or a volume move scales the centres of mass with the cell, about the origin: that affine motion is no
// displacement of a molecule. One that only follows the breathing cell has no mean-squared displacement, however far
// from the origin it is (it had (L(t) / L(0) - 1)^2 r^2), and one that also moves has that of its own motion.
TEST(SIMULATION_SETUP_FIXES, the_msd_leaves_out_the_affine_motion_of_the_cell)
{
  for (const double drift : {0.0, 0.25})
  {
    PropertyMeanSquaredDisplacement msd({1uz}, 1uz, 0.5, 25uz, 1uz, std::nullopt);
    std::vector<Molecule> molecules(1);
    double3 position(150.0, -80.0, 40.0);
    double length = 20.0;
    for (std::size_t cycle = 0uz; cycle <= 6uz; ++cycle)
    {
      molecules[0].centerOfMassPosition = position;
      msd.addSample(cycle, molecules, double3x3(length, length, length));
      // the cell breathes by a few percent and takes the molecule along; the molecule steps along x besides
      const double newLength = 20.0 * (1.0 + 0.03 * std::sin(1.7 * static_cast<double>(cycle + 1)));
      position = (newLength / length) * position + double3(drift, 0.0, 0.0);
      length = newLength;
    }
    const auto result = msd.result();
    ASSERT_FALSE(result[0].empty());
    EXPECT_NEAR(result[0][0].xyz, drift * drift, 1.0e-9);
  }
}

TEST(SIMULATION_SETUP_FIXES, the_msd_reports_its_lags_in_cycles_without_a_time_step)
{
  for (const double timeStep : {0.0, 0.5})
  {
    PropertyMeanSquaredDisplacement msd({1uz}, 1uz, timeStep, 25uz, 2uz, std::nullopt);
    EXPECT_EQ(msd.usesCycles(), timeStep == 0.0);
    std::vector<Molecule> molecules(1);
    for (std::size_t cycle = 0uz; cycle <= 4uz; cycle += 2uz)
    {
      molecules[0].centerOfMassPosition = double3(static_cast<double>(cycle), 0.0, 0.0);
      msd.addSample(cycle, molecules, double3x3(20.0, 20.0, 20.0));
    }
    const auto result = msd.result();
    ASSERT_FALSE(result[0].empty());
    EXPECT_DOUBLE_EQ(result[0][0].time, timeStep == 0.0 ? 2.0 : 1.0);
  }
}

// phi_1(A) = A^-1 (e^A - 1) by its plain series adds terms far larger than its sum for a matrix of large norm.
TEST(SIMULATION_SETUP_FIXES, matrix_phi1_is_scaled_and_squared)
{
  const double3x3 phi = matrixPhi1(-25.0 * double3x3::identity());
  const double expected = (1.0 - std::exp(-25.0)) / 25.0;
  EXPECT_NEAR(phi.ax, expected, 1.0e-14);
  EXPECT_NEAR(phi.by, expected, 1.0e-14);
  EXPECT_NEAR(phi.cz, expected, 1.0e-14);
  EXPECT_NEAR(phi.bx, 0.0, 1.0e-14);

  // unchanged for the small arguments of a time step
  const double3x3 small = matrixPhi1(1.0e-3 * double3x3::identity());
  EXPECT_NEAR(small.ax, std::expm1(1.0e-3) / 1.0e-3, 1.0e-15);
}

// Rounding the fractional coordinates gives the shortest image only within half the perpendicular width of the
// cell: 2.2 A for a hexagonal cell of 5 A, less than a contact radius.
TEST(SIMULATION_SETUP_FIXES, shortest_image_of_a_skewed_cell_beyond_half_its_width)
{
  const SimulationBox box(5.0, 5.0, 10.0, 0.5 * std::numbers::pi, 0.5 * std::numbers::pi,
                          120.0 * std::numbers::pi / 180.0);
  const double3 dr(1.35, 2.05, 0.0);
  const double3 rounded = box.applyPeriodicBoundaryConditions(dr);
  EXPECT_NEAR(rounded.length(), 4.186, 1.0e-3);

  const double range = box.minimumImageRangeSquared();
  EXPECT_NEAR(std::sqrt(range), 0.25 * std::sqrt(3.0) * 5.0, 1.0e-12);
  EXPECT_NEAR(std::sqrt(box.shortestImageDistanceSquared(dr, range)), std::sqrt(1.35 * 1.35 + 2.05 * 2.05), 1.0e-12);

  // within the range the rounded image is the shortest one
  const double3 near(0.3, -0.4, 1.0);
  EXPECT_DOUBLE_EQ(box.shortestImageDistanceSquared(near, range), double3::dot(near, near));
}

// A cell that is not reduced (a cubic lattice of 5 A with b given as b + 5 a): the shortest image is several cells
// away from the rounded one along a, beyond the shell of nearest neighbours that was searched.
TEST(SIMULATION_SETUP_FIXES, shortest_image_of_a_cell_that_is_not_reduced)
{
  const SimulationBox box(double3x3(double3(5.0, 0.0, 0.0), double3(25.0, 5.0, 0.0), double3(0.0, 0.0, 5.0)),
                          SimulationBox::Type::Triclinic);
  const double range = box.minimumImageRangeSquared();
  for (const double3& dr : {double3(2.4, 2.4, 0.0), double3(-2.4, 2.4, 1.0), double3(2.0, -2.45, -2.3)})
  {
    EXPECT_GT(box.applyPeriodicBoundaryConditions(dr).length(), dr.length() + 1.0);
    EXPECT_NEAR(box.shortestImageDistanceSquared(dr, range), double3::dot(dr, dr), 1.0e-10);
  }
}

// <N / V> / (beta <W>) is the fugacity of an ideal gas whether or not the box runs empty; <V W / N> over the
// non-empty samples went to 1 / (beta V) for a box that is nearly always empty.
TEST(SIMULATION_SETUP_FIXES, gibbs_widom_fugacity_of_a_box_that_runs_empty)
{
  const double beta = 1.0 / (Units::KB * 300.0);
  const double volume = 1000.0;
  PropertyGibbsWidom widom(1);
  for (std::size_t sample = 0; sample < 3; ++sample) widom.addWidomSample(0, 1.0, 0, volume, 1.0);
  widom.addWidomSample(0, 1.0, 1, volume, 1.0);
  EXPECT_NEAR(widom.averagedFugacity(beta), 0.25 / (beta * volume), 1.0e-12 / (beta * volume));

  // an empty box has no fugacity
  PropertyGibbsWidom empty(1);
  empty.addWidomSample(0, 1.0, 0, volume, 1.0);
  EXPECT_EQ(empty.averagedFugacity(beta), 0.0);
}

// The Henry coefficient of a box of fluctuating volume goes by <V W>, not by the last volume times <W>.
TEST(SIMULATION_SETUP_FIXES, henry_coefficient_takes_the_volume_inside_the_average)
{
  PropertyWidom widom(1);
  widom.addWidomSample(0, 0.0, 0, 800.0, 1.0);   // closed pore: no room
  widom.addWidomSample(0, 1.0, 0, 1600.0, 1.0);  // open pore
  EXPECT_NEAR(widom.henryVolumeWeight(0, 800.0), 800.0, 1.0e-10);
  EXPECT_NEAR(widom.henryVolumeWeightResult(800.0).first, 800.0, 1.0e-10);
  EXPECT_NEAR(widom.averagedRosenbluthWeight(), 0.5, 1.0e-12);
}

// The completion V(r) - 1/r of a shifted pair sum is finite on one point, where the two poles were subtracted
// from each other, and is the same function as before away from it.
TEST(SIMULATION_SETUP_FIXES, real_space_completion_of_an_excluded_pair_has_no_pole)
{
  ForceField forceField({{"C", true, 12.0, 0.0, 0.0, 6, true}}, {{80.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, false, false, true);
  forceField.EwaldAlpha = 0.25;
  for (const ForceField::ChargeMethod method :
       {ForceField::ChargeMethod::Wolf, ForceField::ChargeMethod::DampedShiftedForce,
        ForceField::ChargeMethod::ModifiedShiftedForce, ForceField::ChargeMethod::ZeroDipole})
  {
    forceField.chargeMethod = method;
    ASSERT_TRUE(forceField.usesRealSpaceChargeCorrections());

    const Potentials::CoulombRealSpaceFactors atZero = Potentials::coulombRealSpaceCompletionFactors(forceField, 0.0);
    const Potentials::CoulombRealSpaceFactors nearZero =
        Potentials::coulombRealSpaceCompletionFactors(forceField, 1.0e-7);
    EXPECT_TRUE(std::isfinite(atZero.potential));
    EXPECT_TRUE(std::isfinite(atZero.firstDerivativeFactor));
    EXPECT_TRUE(std::isfinite(atZero.secondDerivativeFactor));
    EXPECT_LT(atZero.potential, 0.0);
    EXPECT_NEAR(atZero.potential, nearZero.potential, 1.0e-6);

    for (const double r : {0.5, 2.0, 7.0})
    {
      const Potentials::CoulombRealSpaceFactors whole = Potentials::coulombRealSpaceFactors(forceField, r);
      const Potentials::CoulombRealSpaceFactors completion =
          Potentials::coulombRealSpaceCompletionFactors(forceField, r);
      EXPECT_NEAR(completion.potential, whole.potential - 1.0 / r, 1.0e-12);
      EXPECT_NEAR(completion.firstDerivativeFactor, whole.firstDerivativeFactor + 1.0 / (r * r * r), 1.0e-11);
      EXPECT_NEAR(completion.secondDerivativeFactor, whole.secondDerivativeFactor - 3.0 / (r * r * r * r * r),
                  1.0e-10);
    }
  }
}

// The settings of a thermostat are a thermostat too: its chain is sized, and a chain of no length is refused.
TEST(SIMULATION_SETUP_FIXES, thermostat_settings_hold_a_sized_chain)
{
  const Thermostat thermostat(3, 5, 0.15);
  EXPECT_EQ(thermostat.thermostatMassTranslation.size(), 3uz);
  EXPECT_EQ(thermostat.thermostatVelocityRotation.size(), 3uz);
  EXPECT_EQ(thermostat.w.size(), 5uz);
  EXPECT_THROW(Thermostat(0, 5, 0.15), std::runtime_error);
  EXPECT_THROW(Thermostat(3, 4, 0.15), std::runtime_error);
}

// A carriage return alone ends a line, as a newline and the pair of them do.
TEST(SIMULATION_SETUP_FIXES, scanner_reads_lines_ended_by_a_carriage_return)
{
  Scanner scanner("first\rsecond\r\nthird\nfourth", CharacterSet());
  std::vector<std::string> lines{};
  std::string line{};
  while (scanner.scanLine(line)) lines.push_back(line);
  EXPECT_EQ(lines, (std::vector<std::string>{"first", "second", "third", "fourth"}));
}

// One system paired with itself is not a pair of boxes: both ends of a cross-system move would act on the same
// molecule storage (the single-box drivers pass the pair (system, system)).
TEST(SIMULATION_SETUP_FIXES, cross_system_moves_leave_a_system_paired_with_itself_alone)
{
  RandomNumber random(5);
  {
    System system = makeGibbsTestSystem({Move::Types::GibbsSwapMultiTrialCBMC});
    const std::size_t molecules = system.numberOfMoleculesPerComponent[0];
    for (std::size_t attempt = 0uz; attempt < 20uz; ++attempt)
    {
      EXPECT_FALSE(MC_Moves::GibbsSwapMoveMultiTrialCBMC(random, system, system, 0uz).has_value());
    }
    EXPECT_EQ(system.numberOfMoleculesPerComponent[0], molecules);
  }
  {
    System system = makeGibbsTestSystem({Move::Types::GibbsIdentityChangeCBMC, Move::Types::GibbsIdentityChangeCBMC});
    EXPECT_FALSE(MC_Moves::GibbsIdentityChangeMove_CBMC(random, system, system, 0uz).has_value());
  }
  {
    // an odd number of sample points: at the middle bin the complementarity of the two lambdas held for the
    // system with itself
    System system = makeGibbsTestSystem({Move::Types::GibbsConventionalCFCMC});
    EXPECT_FALSE(MC_Moves::GibbsConventionalCFCMCMove(random, system, system, 0uz).has_value());
  }
  {
    System system = makeGibbsTestSystem({Move::Types::Translation});
    EXPECT_FALSE(MC_Moves::LambdaExchange(random, system, system).has_value());
  }
}

// The three-argument constructor holds the Yoshida-Suzuki weights (left at zero, every sub-step of the chain was
// multiplied by zero), and refuses a time scale that is not positive.
TEST(SIMULATION_SETUP_FIXES, thermostat_settings_hold_their_yoshida_suzuki_weights)
{
  for (const std::size_t steps : {1uz, 3uz, 5uz, 7uz, 9uz})
  {
    const Thermostat thermostat(3, steps, 0.15);
    double sum = 0.0;
    for (const double weight : thermostat.w) sum += weight;
    EXPECT_NEAR(sum, 1.0, 1.0e-12);
  }
  EXPECT_THROW(Thermostat(3, 5, 0.0), std::runtime_error);
  EXPECT_THROW(Thermostat(3, 5, -1.0), std::runtime_error);
}

// The size of a pair is where its potential crosses zero: for the 9-6 and exp-6 forms, whose length is the position
// of the minimum, a fixed fraction of that length.
TEST(SIMULATION_SETUP_FIXES, size_parameter_is_the_zero_crossing_of_the_potential)
{
  EXPECT_NEAR(VDWParameters(100.0, 3.0).sizeParameter(), 3.0, 1.0e-12);
  const double cff = VDWParameters(100.0, 4.0, VDWParameters::Type::CFFEpsilonSigma).sizeParameter();
  EXPECT_NEAR(2.0 * std::pow(4.0 / cff, 9) - 3.0 * std::pow(4.0 / cff, 6), 0.0, 1.0e-10);
  const double mm3 = VDWParameters(100.0, 4.0, VDWParameters::Type::MM3).sizeParameter();
  EXPECT_NEAR(1.84e5 * std::exp(-12.0 * mm3 / 4.0) - 2.25 * std::pow(4.0 / mm3, 6), 0.0, 1.0e-8);
}

// An average without samples has no fluid in it: its excess loading is zero.
TEST(SIMULATION_SETUP_FIXES, excess_molecules_of_an_empty_average_are_zero)
{
  PropertyLoading loading(5, 1);
  loading.excessReferenceVolume = 1000.0;
  LoadingData empty(1);
  EXPECT_EQ(loading.excessMolecules(2.5, empty), 0.0);
  LoadingData sampled(1);
  sampled.volume = 500.0;
  EXPECT_NEAR(loading.excessMolecules(2.5, sampled), 1.25, 1.0e-12);
  EXPECT_THROW(static_cast<void>(loading.averageExcessLoadingNumberOfMolecules(3, 2.5)), std::out_of_range);
}

// An indefinite stiffness is invertible, and its compliance can have a zero where a modulus divides by it.
TEST(SIMULATION_SETUP_FIXES, elastic_moduli_of_an_indefinite_stiffness_are_finite)
{
  std::array<double, 36> stiffness{};
  // C11 = C22 = 0 with C12 = 1: the compliance has S11 = S22 = 0
  elasticAt(stiffness, 0, 1) = 1.0;
  elasticAt(stiffness, 1, 0) = 1.0;
  for (std::size_t i = 2; i < 6; ++i) elasticAt(stiffness, i, i) = 1.0;
  const ElasticDerivedProperties properties = deriveElasticProperties(stiffness);
  ASSERT_TRUE(properties.complianceAvailable);
  for (const double modulus : properties.youngModuli) EXPECT_TRUE(std::isfinite(modulus));
  for (const double ratio : properties.poissonRatios) EXPECT_TRUE(std::isfinite(ratio));
  EXPECT_TRUE(std::isfinite(properties.bulkModulusReuss));
  EXPECT_TRUE(std::isfinite(properties.shearModulusReuss));
  EXPECT_EQ(properties.youngModuli[0], 0.0);
  EXPECT_NEAR(properties.youngModuli[2], 1.0, 1.0e-12);
}

// The free angle of a monoclinic cell is that of the unique axis of its setting.
TEST(SIMULATION_SETUP_FIXES, idealized_monoclinic_cell_keeps_the_angle_of_its_unique_axis)
{
  const double angle = 100.0 * std::numbers::pi / 180.0;
  const double right = 0.5 * std::numbers::pi;
  // point group 5 (2/m) has the monoclinic holohedry
  SKSymmetryCell uniqueC =
      SKSymmetryCell::createFromUnitCell(double3x3::fromCellParameters(5.0, 6.0, 7.0, right, right, angle));
  EXPECT_NEAR(uniqueC.idealized(5, "c1").gamma(), angle, 1.0e-10);
  EXPECT_NEAR(uniqueC.idealized(5, "-c2").gamma(), angle, 1.0e-10);
  SKSymmetryCell uniqueA =
      SKSymmetryCell::createFromUnitCell(double3x3::fromCellParameters(5.0, 6.0, 7.0, angle, right, right));
  EXPECT_NEAR(uniqueA.idealized(5, "a1").alpha(), angle, 1.0e-10);
  SKSymmetryCell uniqueB =
      SKSymmetryCell::createFromUnitCell(double3x3::fromCellParameters(5.0, 6.0, 7.0, right, angle, right));
  EXPECT_NEAR(uniqueB.idealized(5, "b1").beta(), angle, 1.0e-10);
  EXPECT_NEAR(uniqueB.idealized(5, "").beta(), angle, 1.0e-10);
}

// A coordinate a rounding error below zero (or on a lattice point) wraps to exactly zero: the cell it is filed
// under is then the first one, not the last (the stored position and its cell were on opposite faces of the box,
// and the pairs across that face were missed).
TEST(SIMULATION_SETUP_FIXES, cell_list_files_a_wrapped_position_under_its_own_cell)
{
  for (const double length : {40.0, 49.0, 98.0})
  {
    const SimulationBox box(length, length, length);
    std::vector<Atom> atoms{Atom(double3(1.0, 1.0, 1.0), 0.0, 1.0, 0, 0, 0, false, false)};
    MCCellList list;
    list.build(atoms, box, 9.0);
    ASSERT_GT(list.numberOfCells.x, 1);
    for (const double x : {-2.22e-16, -1.0e-18, length, 2.0 * length, 3.0 * length, -length, 0.0,
                           std::nextafter(length, 0.0), 0.5 * length})
    {
      const double3 position(x, x, x);
      const double3 wrapped = list.wrappedPosition(position);
      EXPECT_GE(wrapped.x, 0.0);
      EXPECT_LT(wrapped.x, length);
      EXPECT_EQ(list.cellIndexOf(position), list.cellIndexOf(wrapped)) << length << " " << x;
      // the cell the position is filed under is the cell its stored coordinate lies in (to a rounding error at a
      // boundary between two cells, not to a box length)
      const double cellWidth = length / static_cast<double>(list.numberOfCells.x);
      const std::size_t cellsPerPlane =
          static_cast<std::size_t>(list.numberOfCells.y) * static_cast<std::size_t>(list.numberOfCells.z);
      const double cellX = static_cast<double>(list.cellIndexOf(position) / cellsPerPlane);
      EXPECT_GE(wrapped.x, cellX * cellWidth - 1.0e-9) << length << " " << x;
      EXPECT_LE(wrapped.x, (cellX + 1.0) * cellWidth + 1.0e-9) << length << " " << x;
    }
  }
}

// A pair of zero scaling is carried for its exclusion term alone and may sit at r = 0; the completion of the
// shifted methods is taken in its pole-free form.
TEST(SIMULATION_SETUP_FIXES, intramolecular_coulomb_of_a_zero_scaled_pair_is_finite_at_zero_distance)
{
  ForceField forceField({{"C", true, 12.0, 0.0, 0.0, 6, true}}, {{80.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, false, false, true);
  forceField.EwaldAlpha = 0.25;
  for (const ForceField::ChargeMethod method :
       {ForceField::ChargeMethod::Ewald, ForceField::ChargeMethod::Wolf, ForceField::ChargeMethod::DampedShiftedForce,
        ForceField::ChargeMethod::ModifiedShiftedForce, ForceField::ChargeMethod::ZeroDipole})
  {
    forceField.chargeMethod = method;
    const Potentials::PairDerivatives<2> atZero =
        Potentials::intraMolecularCoulomb<2>(forceField, 0.0, 1.0, 1.0, 0.0, 1.0, -1.0);
    EXPECT_TRUE(std::isfinite(atZero.energy));
    EXPECT_TRUE(std::isfinite(atZero.firstDerivativeFactor));
    EXPECT_TRUE(std::isfinite(atZero.secondDerivativeFactor));
    EXPECT_GT(atZero.energy, 0.0);
    const auto coincident = Potentials::intraMolecularCoulomb<2>(forceField, 0.5, 1.0, 1.0, 0.0, 1.0, -1.0);
    EXPECT_LT(std::abs(coincident.energy), 1.e20);
    EXPECT_LT(std::abs(coincident.firstDerivativeFactor), 1.e20);
    EXPECT_LT(std::abs(coincident.secondDerivativeFactor), 1.e20);
    const Potentials::PairDerivatives<2> nearZero =
        Potentials::intraMolecularCoulomb<2>(forceField, 0.0, 1.0, 1.0, 1.0e-7, 1.0, -1.0);
    EXPECT_NEAR(atZero.energy, nearZero.energy, 1.0e-3);

    // a scaled pair at an ordinary distance: the bare pair and the exclusion term, as before
    if (method != ForceField::ChargeMethod::Ewald)
    {
      const double r = 2.0;
      const Potentials::CoulombRealSpaceFactors whole = Potentials::coulombRealSpaceFactors(forceField, r);
      const Potentials::PairDerivatives<2> pair =
          Potentials::intraMolecularCoulomb<2>(forceField, 0.5, 1.0, 1.0, r, 1.0, -1.0);
      const double prefactor = -Units::CoulombicConversionFactor;
      EXPECT_NEAR(pair.energy, prefactor * (0.5 / r + whole.potential - 1.0 / r), 1.0e-9 * std::fabs(prefactor));
      EXPECT_NEAR(pair.secondDerivativeFactor,
                  prefactor * (1.5 / std::pow(r, 5) + whole.secondDerivativeFactor - 3.0 / std::pow(r, 5)),
                  1.0e-9 * std::fabs(prefactor));
    }
  }
}

// A grid that is not periodic and has fewer planes than the stencil: the polynomial runs through its own planes
// (it wrapped, and took the far wall for a copy of the near one).
TEST(SIMULATION_SETUP_FIXES, small_non_periodic_grid_keeps_its_far_wall)
{
  InterpolationEnergyGrid grid(SimulationBox(4.0, 4.0, 4.0), double3(0.0, 0.0, 0.0), uint3(4, 4, 4),
                               ForceFieldSettings::InterpolationScheme::Polynomial);
  grid.periodic = false;
  const auto field = [](double3 r) { return r.x * r.x + r.y * r.y + r.z * r.z; };
  for (std::size_t k = 0; k < 4; ++k)
    for (std::size_t j = 0; j < 4; ++j)
      for (std::size_t i = 0; i < 4; ++i)
        grid.data[i + 4 * (j + 4 * k)] = field(double3(4.0 * static_cast<double>(i) / 3.0,
                                                       4.0 * static_cast<double>(j) / 3.0,
                                                       4.0 * static_cast<double>(k) / 3.0));
  for (const double3 position : {double3(4.0, 0.0, 0.0), double3(4.0, 4.0, 4.0), double3(0.0, 0.0, 0.0),
                                 double3(1.7, 0.3, 3.9), double3(2.0, 2.0, 2.0)})
  {
    EXPECT_NEAR(grid.interpolate(position), field(position), 1.0e-10);
  }
}

// Without a list cut-off there is one cell (the quotient was infinite, and held at 1024 cells per axis).
TEST(SIMULATION_SETUP_FIXES, cell_list_without_a_list_cutoff_has_one_cell)
{
  CellList list;
  list.setup(SimulationBox(30.0, 30.0, 30.0), 0.0, 0.0, 1uz, std::nullopt);
  EXPECT_EQ(list.numberOfCells, int3(1, 1, 1));

  // and a grid of more cells than the 32-bit stencil offsets hold is coarsened
  CellList fine;
  fine.setup(SimulationBox(300.0, 300.0, 300.0), 0.9, 0.0, 1uz, std::nullopt);
  EXPECT_LE(static_cast<std::int64_t>(fine.numberOfCells.x) * fine.numberOfCells.y * fine.numberOfCells.z,
            std::int64_t{1} << 24);
}

// A property that is written by block and has fewer blocks than the system is not "the blocks of the system".
TEST(SIMULATION_SETUP_FIXES, molecule_properties_follow_the_blocks_of_the_system)
{
  const ForceField forceField({{"Ar", false, 39.948, 0.0, 0.0, 18, false}}, {VDWParameters(119.8, 3.4)},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  const Component argon(forceField, "argon", 150.86, 4.898e6, -0.00219,
                        {Atom(double3(0.0, 0.0, 0.0), 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21);
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {argon}, {}, {2}, 5);
  ASSERT_TRUE(system.hasNumberOfBlocks(5));
  system.propertyMoleculeProperties = PropertyMoleculeProperties(3, system.components);
  EXPECT_FALSE(system.hasNumberOfBlocks(5));
  system.setNumberOfBlocks(5);
  EXPECT_EQ(system.propertyMoleculeProperties->numberOfBlocks, 5uz);
  EXPECT_TRUE(system.hasNumberOfBlocks(5));
}

// The pair and group CFCMC moves need their fractional molecules as the swaps do: enabled on a component of a
// system that was built without them, the moves indexed an empty slot.
TEST(SIMULATION_SETUP_FIXES, pair_and_group_cfcmc_moves_need_their_fractional_molecules)
{
  const ForceField forceField({{"Ar", false, 39.948, 0.0, 0.0, 18, false}}, {VDWParameters(119.8, 3.4)},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  const Component first(forceField, "first", 150.86, 4.898e6, -0.00219,
                        {Atom(double3(0.0, 0.0, 0.0), 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21);
  const Component second(forceField, "second", 150.86, 4.898e6, -0.00219,
                         {Atom(double3(0.0, 0.0, 0.0), 0.0, 1.0, 0, 0, 1, false, false)}, {}, {}, 5, 21);
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {first, second}, {}, {2, 2},
                5);
  ASSERT_FALSE(system.missingFractionalMoleculeReason().has_value());

  system.components[0].pairComponentId = 1uz;
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::PairSwapCFCMC, 1.0);
  EXPECT_TRUE(system.missingFractionalMoleculeReason().has_value());
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::PairSwapCFCMC, 0.0);
  ASSERT_FALSE(system.missingFractionalMoleculeReason().has_value());

  system.components[0].groupComponentIds = {1uz};
  system.components[0].mc_moves_probabilities.setProbability(Move::Types::GroupSwapCBCFCMC, 1.0);
  EXPECT_TRUE(system.missingFractionalMoleculeReason().has_value());
}

// The Van der Waals and Coulomb sums are every term of that kind of the potential energy: the tail correction, the
// external field and the intramolecular pairs were left out of them.
TEST(SIMULATION_SETUP_FIXES, van_der_waals_and_coulomb_sums_hold_every_term_of_their_kind)
{
  RunningEnergy energy{};
  energy.externalFieldVDW = 1.0;
  energy.frameworkMoleculeVDW = 2.0;
  energy.moleculeMoleculeVDW = 4.0;
  energy.intraVDW = 8.0;
  energy.tail = 16.0;
  energy.externalFieldCharge = 32.0;
  energy.frameworkMoleculeCharge = 64.0;
  energy.moleculeMoleculeCharge = 128.0;
  energy.ewald_fourier = 256.0;
  energy.ewald_self = 512.0;
  energy.ewald_exclusion = 1024.0;
  energy.intraCoul = 2048.0;
  EXPECT_DOUBLE_EQ(energy.VanDerWaalsEnergy(), 31.0);
  EXPECT_DOUBLE_EQ(energy.CoulombEnergy(), 4064.0);
  EXPECT_DOUBLE_EQ(energy.VanDerWaalsEnergy() + energy.CoulombEnergy(), energy.potentialEnergy());
}

// An exponential term without strength is commonly given a decay of zero: 0 / 0^3 made the tail correction NaN.
// With strength and no decay the tail does not converge.
TEST(SIMULATION_SETUP_FIXES, tail_corrections_of_exponential_terms_without_strength)
{
  const double cutOff = 12.0;
  const VDWParameters dispersionOnly(double4(0.0, 0.0, 100.0, 0.0), 0.0, 0.0, 0.0, VDWParameters::Type::BuckingHam);
  EXPECT_DOUBLE_EQ(Potentials::potentialCorrectionVDW(dispersionOnly, cutOff), -100.0 / (3.0 * cutOff * cutOff * cutOff));
  EXPECT_DOUBLE_EQ(Potentials::potentialCorrectionPressure(dispersionOnly, cutOff),
                   200.0 / (cutOff * cutOff * cutOff));

  const VDWParameters oneTerm(double4(1000.0, 3.0, 0.0, 0.0), 0.0, 0.0, 0.0,
                              VDWParameters::Type::MatsuokaClementiYoshimine);
  const double energyTail = Potentials::potentialCorrectionVDW(oneTerm, cutOff);
  EXPECT_EQ(energyTail, energyTail);
  EXPECT_GT(energyTail, 0.0);
  const double pressureTail = Potentials::potentialCorrectionPressure(oneTerm, cutOff);
  EXPECT_EQ(pressureTail, pressureTail);

  const VDWParameters noDecay(double4(1000.0, 0.0, 100.0, 0.0), 0.0, 0.0, 0.0, VDWParameters::Type::BuckingHam);
  EXPECT_THROW((void)Potentials::potentialCorrectionVDW(noDecay, cutOff), std::runtime_error);
  EXPECT_THROW((void)Potentials::potentialCorrectionPressure(noDecay, cutOff), std::runtime_error);
}

// A harmonic bond without strength has no width: 1 / (beta * 0) was compared with a bound, which the finite-math
// build is free to fold either way.
TEST(SIMULATION_SETUP_FIXES, a_harmonic_bond_without_strength_samples_its_interval)
{
  const BondPotential bond({0, 1}, BondType::Harmonic, {0.0, 1.5});
  RandomNumber random(17);
  for (std::size_t i = 0; i < 100; ++i)
  {
    const double length = bond.generateBondLength(random, 1.0 / 300.0);
    EXPECT_GE(length, 0.0);
    EXPECT_LE(length, 4.5);
  }
}

// The angles of a bend-bend term from atan2: acos returned pi itself within 1.5e-8 rad of a straight bend, so the
// energy did not change there at all (and the Hessian, which takes atan2, was of another angle).
TEST(SIMULATION_SETUP_FIXES, bend_bend_energy_resolves_the_angle_near_a_straight_bend)
{
  const BendBendPotential term({0, 1, 2, 3}, BendBendType::CVFF, {50000.0, 109.5, 109.5});
  const double3 center(0.0, 0.0, 0.0);
  const double3 a(1.0, 0.0, 0.0);
  const double3 d(0.0, 1.0, 0.0);
  const auto energyAt = [&](double delta)
  { return term.calculateEnergy(a, center, double3(-std::cos(delta), 0.0, std::sin(delta)), d); };
  const double straight = energyAt(0.0);
  const double near = energyAt(1.0e-9);
  const double twice = energyAt(2.0e-9);
  EXPECT_NE(near, straight);
  EXPECT_NEAR((near - straight) / (twice - straight), 0.5, 1.0e-3);
}

// A data block without atoms is no part of the structure: its cell was kept for the block that followed.
TEST(SIMULATION_SETUP_FIXES, cif_cell_of_an_atomless_block_is_not_carried_over)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  const std::string cif = R"(data_global
_cell_angle_alpha 60.0
_cell_angle_beta 70.0
_cell_angle_gamma 80.0
data_structure
_cell_length_a ' 10.0 '
_cell_length_b '11.0'
_cell_length_c 12.0
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Si1 Si 0.1 0.2 0.3
O1  O  0.4 0.5 0.6
)";
  const auto parsed = CIFReader::readCIFString(cif, forceField, CIFReader::UseChargesFrom::CIF_File);
  ASSERT_TRUE(parsed.has_value());
  const auto& [simulationBox, spaceGroupHallNumber, definedAtoms, unitCellAtoms] = parsed.value();
  // (the quoted lengths are read whole, blanks inside the quotes included)
  EXPECT_NEAR(simulationBox.lengthA, 10.0, 1.0e-12);
  EXPECT_NEAR(simulationBox.lengthB, 11.0, 1.0e-12);
  EXPECT_NEAR(simulationBox.volume, 10.0 * 11.0 * 12.0, 1.0e-9);
}

// The charges of a file that gives them per atom type are those of its sites; a site with its own keeps it.
TEST(SIMULATION_SETUP_FIXES, cif_charges_per_atom_type_are_used)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  const std::string cif = R"(data_structure
_cell_length_a 10.0
_cell_length_b 11.0
_cell_length_c 12.0
loop_
_atom_type_symbol
_atom_type_partial_charge
Si 2.05
O -1.025
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Si1 Si 0.1 0.2 0.3
O1  O  0.4 0.5 0.6
)";
  const auto parsed = CIFReader::readCIFString(cif, forceField, CIFReader::UseChargesFrom::CIF_File);
  ASSERT_TRUE(parsed.has_value());
  const auto& [simulationBox, spaceGroupHallNumber, definedAtoms, unitCellAtoms] = parsed.value();
  ASSERT_EQ(definedAtoms.size(), 2uz);
  EXPECT_NEAR(definedAtoms[0].charge, 2.05, 1.0e-12);
  EXPECT_NEAR(definedAtoms[1].charge, -1.025, 1.0e-12);
}

// A move of two systems that is booked on both is in a sum over the systems twice: the sum lists it once.
TEST(SIMULATION_SETUP_FIXES, paired_moves_are_counted_once_in_the_sum_over_the_systems)
{
  MCMoveStatistics first{}, second{};
  for (MCMoveStatistics* statistics : {&first, &second})
  {
    statistics->addAllCounts(Move::Types::GibbsVolume);
    statistics->addTrial(Move::Types::GibbsVolume);
    statistics->addAllCounts(Move::Types::VolumeChange);
  }
  MCMoveStatistics sum{};
  sum += first;
  sum += second;
  sum.countPairedMovesOnce({Move::Types::GibbsVolume});
  const auto allCounts = [&](Move::Types move)
  { return std::visit([](const auto& s) { return s.allCounts; }, sum[move]); };
  EXPECT_EQ(allCounts(Move::Types::GibbsVolume), 1uz);
  EXPECT_EQ(allCounts(Move::Types::VolumeChange), 2uz);

  MCMoveCpuTime time{};
  time[Move::Types::GibbsVolume][Move::Timing::Total] = std::chrono::duration<double>(4.0);
  time[Move::Types::VolumeChange][Move::Timing::Total] = std::chrono::duration<double>(4.0);
  time.countPairedMovesOnce({Move::Types::GibbsVolume});
  EXPECT_DOUBLE_EQ(time[Move::Types::GibbsVolume][Move::Timing::Total].count(), 2.0);
  EXPECT_DOUBLE_EQ(time[Move::Types::VolumeChange][Move::Timing::Total].count(), 4.0);
}

// The timings of a component in JSON are those of the moves of a component, as its text report: the moves between
// systems were written there too. The moves of the system carry their overhead, as those of the components do.
TEST(SIMULATION_SETUP_FIXES, component_json_timings_hold_the_moves_of_a_component)
{
  MCMoveCpuTime time{};
  time[Move::Types::Translation][Move::Timing::Total] = std::chrono::duration<double>(1.0);
  time[Move::Types::GibbsSwapCBMC][Move::Timing::Total] = std::chrono::duration<double>(2.0);
  time[Move::Types::VolumeChange][Move::Timing::Total] = std::chrono::duration<double>(3.0);

  const nlohmann::json component = time.jsonComponentMCMoveCPUTimeStatistics();
  EXPECT_TRUE(component.contains(Move::moveNames[std::to_underlying(Move::Types::Translation)]));
  EXPECT_FALSE(component.contains(Move::moveNames[std::to_underlying(Move::Types::GibbsSwapCBMC)]));
  EXPECT_FALSE(component.contains(Move::moveNames[std::to_underlying(Move::Types::VolumeChange)]));

  const nlohmann::json system = time.jsonSystemMCMoveCPUTimeStatistics();
  const std::string volumeChange = Move::moveNames[std::to_underlying(Move::Types::VolumeChange)];
  ASSERT_TRUE(system.contains(volumeChange));
  EXPECT_TRUE(system[volumeChange].contains("Overhead"));
  EXPECT_TRUE(system.contains(Move::moveNames[std::to_underlying(Move::Types::GibbsSwapCBMC)]));
}

// Two grids of one size and order are read through one cell only when they are laid out alike: one with another
// origin was read at the cell of the first.
TEST(SIMULATION_SETUP_FIXES, paired_grids_with_different_origins_are_read_each_on_its_own)
{
  const uint3 size(8, 8, 8);
  InterpolationEnergyGrid first(SimulationBox(8.0, 8.0, 8.0), double3(0.0, 0.0, 0.0), size,
                                ForceFieldSettings::InterpolationScheme::Tricubic);
  InterpolationEnergyGrid second(SimulationBox(8.0, 8.0, 8.0), double3(1.5, 0.0, 0.0), size,
                                 ForceFieldSettings::InterpolationScheme::Tricubic);
  EXPECT_TRUE(first.sharesLatticeWith(first));
  EXPECT_FALSE(first.sharesLatticeWith(second));
  for (std::size_t i = 0; i < second.data.size(); ++i)
  {
    first.data[i] = std::sin(0.37 * static_cast<double>(i));
    second.data[i] = std::cos(0.11 * static_cast<double>(i));
  }
  const double3 position(2.3, 4.1, 5.7);
  const auto [valueFirst, valueSecond] = first.interpolate(second, position);
  EXPECT_DOUBLE_EQ(valueFirst, first.interpolate(position));
  EXPECT_DOUBLE_EQ(valueSecond, second.interpolate(position));
  const auto [gradientFirst, gradientSecond] = first.interpolateGradient(second, position);
  EXPECT_DOUBLE_EQ(gradientSecond.first, second.interpolateGradient(position).first);
  EXPECT_DOUBLE_EQ(gradientSecond.second.x, second.interpolateGradient(position).second.x);
}

// Two bonded atoms on one point: the terms stay numbers (1/0 and 0/0 are not, in the finite-math build).
TEST(SIMULATION_SETUP_FIXES, bonded_terms_of_coincident_atoms_are_numbers)
{
  const double3 point(1.0, 2.0, 3.0);
  const auto isNumber = [](double value) { return value == value && std::abs(value) < 1.0e300; };

  const BondPotential harmonic({0, 1}, BondType::Harmonic, {50000.0, 1.5});
  const auto [bondEnergy, bondGradient, bondStrain] = harmonic.potentialEnergyGradientStrain(point, point);
  EXPECT_TRUE(isNumber(bondEnergy));
  EXPECT_TRUE(isNumber(bondGradient[0].x) && isNumber(bondGradient[1].z));

  const BondPotential dispersion({0, 1}, BondType::LJ_12_6, {1.0e6, 1.0e3});
  EXPECT_TRUE(isNumber(dispersion.calculateEnergy(point, point)));

  const CoulombPotential charges({0, 1}, CoulombType::Coulomb, 1.0, -1.0, 1.0);
  const auto [chargeEnergy, chargeGradient, chargeStrain] = charges.potentialEnergyGradientStrain(point, point);
  EXPECT_TRUE(isNumber(chargeEnergy));
  EXPECT_TRUE(isNumber(chargeGradient[0].x) && isNumber(chargeStrain.ax));
}

// A / r^12 - B / r^6 is a Lennard-Jones pair, of epsilon = B^2 / (4 A) and sigma = (A / B)^(1/6): it was handed to
// the structural analyses with no strength and no size, as no interaction at all. The 9-6 and exp-6 forms have a
// zero crossing and a well depth to hand over, but are not the 12-6 pair of those two.
TEST(SIMULATION_SETUP_FIXES, a_twelve_six_pair_has_the_size_and_strength_of_its_lennard_jones_form)
{
  const double epsilon = 119.8, sigma = 3.4;
  const double sigma6 = std::pow(sigma, 6);
  const VDWParameters pair(double4(4.0 * epsilon * sigma6 * sigma6, 4.0 * epsilon * sigma6, 0.0, 0.0), 0.0, 0.0, 0.0,
                           VDWParameters::Type::Potential12_6);
  EXPECT_NEAR(pair.strengthParameter(), epsilon, 1.0e-10 * epsilon);
  EXPECT_NEAR(pair.sizeParameter(), sigma, 1.0e-12 * sigma);
  EXPECT_TRUE(pair.isLennardJonesTwelveSix());
  EXPECT_TRUE(VDWParameters(epsilon, sigma).isLennardJonesTwelveSix());

  const VDWParameters nineSix(double4(epsilon, sigma, 0.0, 0.0), 0.0, 0.0, 0.0, VDWParameters::Type::CFFEpsilonSigma);
  EXPECT_FALSE(nineSix.isLennardJonesTwelveSix());
  const VDWParameters buckingham(double4(1.0e5, 3.0, 500.0, 0.0), 0.0, 0.0, 0.0, VDWParameters::Type::BuckingHam);
  EXPECT_FALSE(buckingham.isLennardJonesTwelveSix());
}

// The bulk vapour-liquid analysis of the reweighting drivers is that of a box of one component: no framework, no
// external field, no molecule of another component. It was run for every box without a framework.
TEST(SIMULATION_SETUP_FIXES, the_bulk_fluid_of_a_component_is_a_box_with_nothing_else_in_it)
{
  const ForceField forceField({{"A", false, 16.0, 0.0, 0.0, 8, false}, {"B", false, 16.0, 0.0, 0.0, 8, false}},
                              {{50.0, 3.0}, {50.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0,
                              true, false, false);
  MCMoveProbabilities probabilities{};
  probabilities.setProbability(Move::Types::Translation, 1.0);
  const Component a(forceField, "A", 64.0, 1.0e6, 0.02, {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {},
                    {}, 5, 21, probabilities, std::nullopt, false);
  const Component b(forceField, "B", 64.0, 1.0e6, 0.02, {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 1, 0, false, false)}, {},
                    {}, 5, 21, probabilities, std::nullopt, false);
  {
    System system(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {a, b}, {}, {4, 0}, 5);
    EXPECT_TRUE(system.isBulkFluidOfComponent(0));
    // seen from B, the box holds molecules of A
    EXPECT_FALSE(system.isBulkFluidOfComponent(1));
  }
  {
    System system(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {a, b}, {}, {4, 2}, 5);
    EXPECT_FALSE(system.isBulkFluidOfComponent(0));
    EXPECT_FALSE(system.isBulkFluidOfComponent(1));
  }
  {
    System system(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {a}, {}, {4}, 5);
    EXPECT_TRUE(system.isBulkFluidOfComponent(0));
    system.hasExternalField = true;
    EXPECT_FALSE(system.isBulkFluidOfComponent(0));
  }
}

// The size and the strength of the framework atoms that the geometric analyses read are the zero crossing and the
// well depth of the pair, whatever form it is written in. The two parameters as stored were returned: for a 12-6
// pair of A / r^12 - B / r^6 those are A and B, and the diameter of the atom was B.
TEST(SIMULATION_SETUP_FIXES, the_size_of_a_framework_atom_is_the_zero_crossing_of_its_pair)
{
  const double epsilon = 60.0;
  const double sigma = 3.3;
  const double A = 4.0 * epsilon * std::pow(sigma, 12);
  const double B = 4.0 * epsilon * std::pow(sigma, 6);
  const ForceField forceField({{"X", true, 28.0, 0.0, 0.0, 14, false}, {"Y", true, 16.0, 0.0, 0.0, 8, false}},
                              {VDWParameters(VDWParameters::Type::Potential12_6, {A, B}), VDWParameters(40.0, 3.1)},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  const Framework framework(forceField, "two-forms", SimulationBox(20.0, 20.0, 20.0), 1,
                            {Atom(double3(0.25, 0.25, 0.25), 0.0, 1.0, 0, 0, 0, false, false),
                             Atom(double3(0.75, 0.75, 0.75), 0.0, 1.0, 0, 1, 0, false, false)},
                            int3(1, 1, 1));
  const std::vector<double2> parameters = framework.atomUnitCellLennardJonesPotentialParameters(forceField);
  ASSERT_EQ(parameters.size(), 2uz);
  EXPECT_NEAR(parameters[0].y, sigma, 1.0e-12 * sigma);
  EXPECT_NEAR(parameters[0].x, forceField(0, 0).strengthParameter(), 1.0e-12 * epsilon);
  EXPECT_NEAR(parameters[1].y, 3.1, 1.0e-12);
  EXPECT_NEAR(parameters[1].x, forceField(1, 1).parameters.x, 1.0e-12);
}

// The shifted-force and the Taylor-shifted Lennard-Jones forms are zero from the cut-off on. Their expressions
// are not: beyond the cut-off the terms that take the force (and its derivative) to zero at the cut-off grow, and
// the energy at full coupling of a pair past the cut-off (what the grids and the overlap tests ask for) was that.
TEST(SIMULATION_SETUP_FIXES, shifted_force_lennard_jones_is_zero_beyond_its_cut_off)
{
  const double cutOff = 12.0;
  for (const VDWParameters::Type type :
       {VDWParameters::Type::LennardJonesShiftedForce, VDWParameters::Type::LennardJonesSecondOrderTaylorShifted})
  {
    VDWParameters pair(type, {120.0, 3.4});
    pair.computeDerivedParameters(cutOff, 300.0);
    // inside the cut-off the pair has an energy that goes to zero at it
    EXPECT_LT(pair.potentialEnergyAtFullCoupling(4.0 * 4.0), 0.0);
    EXPECT_NEAR(pair.potentialEnergyAtFullCoupling((cutOff - 1.0e-6) * (cutOff - 1.0e-6)), 0.0, 1.0e-6);
    for (const double r : {cutOff, cutOff + 1.0e-9, 13.0, 20.0, 100.0})
    {
      EXPECT_EQ(pair.potentialEnergyAtFullCoupling(r * r), 0.0) << "r " << r;
    }
  }
}

// A driver made without a schedule has one: no cycles, and the reporting every 5000 cycles of the input reader.
// The eight members had no initial value, so that a default driver that was given systems and run read
// indeterminate counts.
TEST(SIMULATION_SETUP_FIXES, a_default_monte_carlo_driver_has_a_schedule)
{
  // (in storage filled with something else than zeros)
  alignas(MonteCarlo) static std::array<std::byte, sizeof(MonteCarlo)> storage;
  storage.fill(std::byte{0xA5});
  MonteCarlo* mc = new (storage.data()) MonteCarlo;
  EXPECT_EQ(mc->numberOfProductionCycles, 0uz);
  EXPECT_EQ(mc->numberOfPreInitializationCycles, 0uz);
  EXPECT_EQ(mc->numberOfInitializationCycles, 0uz);
  EXPECT_EQ(mc->numberOfEquilibrationCycles, 0uz);
  EXPECT_EQ(mc->printEvery, 5000uz);
  EXPECT_EQ(mc->writeBinaryRestartEvery, 5000uz);
  EXPECT_EQ(mc->rescaleWangLandauEvery, 5000uz);
  EXPECT_EQ(mc->optimizeMCMovesEvery, 5000uz);
  mc->~MonteCarlo();
}

// A void fraction of no insertions is no number: the sum over no points was divided by zero and written as the
// void fraction.
TEST(SIMULATION_SETUP_FIXES, a_void_fraction_of_no_insertions_is_refused)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const std::size_t typeSi = forceField.findPseudoAtom("Si").value();
  const Framework framework(forceField, "one-atom", SimulationBox(25.0, 25.0, 25.0), 1,
                            {Atom(double3(0.5, 0.5, 0.5), 0.0, 1.0, 0, static_cast<std::uint16_t>(typeSi), 0, false,
                                  false)},
                            int3(1, 1, 1));
  MC_VoidFraction voidFraction;
  EXPECT_THROW(voidFraction.run(forceField, framework, 1.0, "probe-He", 0uz), std::runtime_error);
}

// A histogram of the number of molecules sampled every zero cycles is asked for a remainder by zero at the first
// cycle. The constructors refuse it, as the input reader does for the file.
TEST(SIMULATION_SETUP_FIXES, a_number_of_molecules_histogram_sampled_every_zero_cycles_is_refused)
{
  const std::pair<std::size_t, std::size_t> range{0uz, 10uz};
  EXPECT_THROW(PropertyNumberOfMoleculesHistogram(5uz, range, 0uz, std::nullopt), std::invalid_argument);
  EXPECT_THROW(PropertyNumberOfMoleculesHistogram(5uz, 2uz, range, 0uz, std::nullopt), std::invalid_argument);
  EXPECT_NO_THROW(PropertyNumberOfMoleculesHistogram(5uz, range, 1uz, std::nullopt));
  EXPECT_NO_THROW(PropertyNumberOfMoleculesHistogram(5uz, 2uz, range, 1uz, std::nullopt));
}

// A box that holds no molecule of another component at the moment is still the box of a mixture where that
// component is exchanged with a reservoir: it is no bulk fluid of the one component.
TEST(SIMULATION_SETUP_FIXES, a_box_with_another_swappable_component_is_no_bulk_fluid_of_one)
{
  const ForceField forceField({{"A", false, 16.0, 0.0, 0.0, 8, false}, {"B", false, 16.0, 0.0, 0.0, 8, false}},
                              {{50.0, 3.0}, {50.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0,
                              true, false, false);
  MCMoveProbabilities fixed{};
  fixed.setProbability(Move::Types::Translation, 1.0);
  MCMoveProbabilities swapped{};
  swapped.setProbability(Move::Types::Translation, 1.0);
  swapped.setProbability(Move::Types::Swap, 1.0);
  const auto component = [&](const std::string& name, std::uint16_t type, const MCMoveProbabilities& probabilities)
  {
    return Component(forceField, name, 64.0, 1.0e6, 0.02, {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, type, 0, false, false)},
                     {}, {}, 5, 21, probabilities, std::nullopt, false);
  };
  {
    System system(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {},
                  {component("A", 0, swapped), component("B", 1, fixed)}, {}, {4, 0}, 5);
    ASSERT_FALSE(system.components[1].swappable);
    EXPECT_TRUE(system.isBulkFluidOfComponent(0));
  }
  {
    System system(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {},
                  {component("A", 0, swapped), component("B", 1, swapped)}, {}, {4, 0}, 5);
    ASSERT_TRUE(system.components[1].swappable);
    EXPECT_FALSE(system.isBulkFluidOfComponent(0));
  }
}

// The other drivers have a schedule without one being given as well (see 'a_default_monte_carlo_driver_has_a_schedule').
TEST(SIMULATION_SETUP_FIXES, default_drivers_have_a_schedule)
{
  const auto filled = []<typename Driver>(auto&& check)
  {
    alignas(Driver) static std::array<std::byte, sizeof(Driver)> storage;
    storage.fill(std::byte{0xA5});
    Driver* driver = new (storage.data()) Driver;
    check(*driver);
    driver->~Driver();
  };
  const auto check = [](const auto& driver)
  {
    EXPECT_EQ(driver.numberOfProductionCycles, 0uz);
    EXPECT_EQ(driver.numberOfPreInitializationCycles, 0uz);
    EXPECT_EQ(driver.numberOfInitializationCycles, 0uz);
    EXPECT_EQ(driver.numberOfEquilibrationCycles, 0uz);
    EXPECT_EQ(driver.printEvery, 5000uz);
    EXPECT_EQ(driver.writeBinaryRestartEvery, 5000uz);
    EXPECT_EQ(driver.rescaleWangLandauEvery, 5000uz);
    EXPECT_EQ(driver.optimizeMCMovesEvery, 5000uz);
  };
  filled.operator()<MonteCarloTransitionMatrix>(check);
  filled.operator()<MolecularDynamics>(check);
}

// An energy histogram sampled every zero cycles is never sampled: refused, as that of the number of molecules.
TEST(SIMULATION_SETUP_FIXES, an_energy_histogram_sampled_every_zero_cycles_is_refused)
{
  EXPECT_THROW(PropertyEnergyHistogram(5, 128, {-5000.0, -1000.0}, 0, std::nullopt), std::invalid_argument);
  EXPECT_NO_THROW(PropertyEnergyHistogram(5, 128, {-5000.0, -1000.0}, 1, std::nullopt));
}
